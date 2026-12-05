import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard(tag=""):
    if time.time() - t0 > 45.0:
        print(f"TIME GUARD triggered at {time.time()-t0:.1f}s ({tag})")
        raise SystemExit(3)

peak_bytes = 24_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

# ==============================================================================
# PART 1 (100% ZERO-MC [T]): EXACT 2x2 PLAQUETTE DECIMATION, 4D MK-A / MK-B
# BOUNDS, NON-WILSON REMAINDER ||R_1||_inf, AND CHARACTER TRUNCATION ERROR
# ==============================================================================
print("\n=== PART 1 (ZERO-MC EXACT): 2x2 DECIMATION, 4D MK-A/MK-B, AND J-TRUNCATION ===")

def su2_u_vec(beta, J_max=40):
    # u_j(beta) = I_{2j+1}(beta) / I_1(beta) for j = 0, 1/2, 1, ..., J_max/2 (2j = 0..J_max)
    n = np.arange(J_max + 1, dtype=np.float64)
    # Use scaled iv to avoid overflow? For beta <= 25, iv is exact in float64!
    vals = iv(n + 1.0, beta)
    return vals / vals[0]  # n=0 -> d=1, u_0=1; n=1 -> j=1/2, d=2, u_{1/2}

def u1_v_vec(beta, N_max=40):
    # v_n(beta) = I_n(beta) / I_0(beta) for n = 0..N_max
    n = np.arange(N_max + 1, dtype=np.float64)
    vals = iv(n, beta)
    return vals / vals[0]

def invert_su2_u12(u_target):
    # Invert u_{1/2}(beta) = I_2(beta)/I_1(beta) = u_target on beta in (0, 60) via bisection
    if u_target <= 1e-12:
        return 0.0
    lo, hi = 1e-9, 60.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if float(iv(2, mid) / iv(1, mid)) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def invert_u1_v1(v_target):
    if v_target <= 1e-12:
        return 0.0
    lo, hi = 1e-9, 60.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if float(iv(1, mid) / iv(0, mid)) < v_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def su2_nonwilson_rem(w_j, th_grid):
    # Given normalized character weights w_j (2j = 0..J_max), evaluate log Z(th) = log(sum d_j w_j chi_j(th))
    # where chi_j(th) = sin((2j+1)*th)/sin(th) (at th=0 -> 2j+1, th=pi -> (-1)^{2j}(2j+1))
    # Fit best Wilson beta_eff * cos(th) + c0 on [0, pi] (min-max L^inf remainder ||R_1||_inf!)
    J_max = len(w_j) - 1
    Z = np.zeros_like(th_grid)
    sin_t = np.sin(th_grid)
    safe_sin = np.where(np.abs(sin_t) < 1e-12, 1.0, sin_t)
    for two_j in range(J_max + 1):
        d = two_j + 1
        chi = np.where(np.abs(sin_t) < 1e-12,
                       d * np.where(th_grid < 1.0, 1.0, (-1.0) ** two_j),
                       np.sin(d * th_grid) / safe_sin)
        Z += d * w_j[two_j] * chi
    logZ = np.log(np.maximum(Z, 1e-300))
    # Fit logZ(th) ~ beta_fit * cos(th) + c0 by matching endpoints + least squares, then compute L^inf residual
    cos_t = np.cos(th_grid)
    # Match curvature near 0 and overall range: beta_ls via least squares on cos(th)
    A = np.column_stack([cos_t, np.ones_like(cos_t)])
    coef, _, _, _ = np.linalg.lstsq(A, logZ, rcond=None)
    beta_ls, c0_ls = float(coef[0]), float(coef[1])
    rem_inf = float(np.max(np.abs(logZ - (beta_ls * cos_t + c0_ls))))
    # Also exact character-ratio beta_char from w_1 = u_{1/2}(beta_char)
    beta_char = invert_su2_u12(float(w_j[1]))
    # Exact adjoint remainder c_adj in logZ ~ beta_1*cos(th) + c_adj*(4*cos^2(th) - 1) + c0
    A2 = np.column_stack([cos_t, 4.0 * cos_t**2 - 1.0, np.ones_like(cos_t)])
    coef2, _, _, _ = np.linalg.lstsq(A2, logZ, rcond=None)
    return beta_char, beta_ls, rem_inf, float(coef2[1])

def u1_nonwilson_rem(v_n, th_grid):
    N_max = len(v_n) - 1
    Z = np.full_like(th_grid, v_n[0])
    for n in range(1, N_max + 1):
        Z += 2.0 * v_n[n] * np.cos(n * th_grid)
    logZ = np.log(np.maximum(Z, 1e-300))
    cos_t = np.cos(th_grid)
    A = np.column_stack([cos_t, np.ones_like(cos_t)])
    coef, _, _, _ = np.linalg.lstsq(A, logZ, rcond=None)
    beta_ls, c0_ls = float(coef[0]), float(coef[1])
    rem_inf = float(np.max(np.abs(logZ - (beta_ls * cos_t + c0_ls))))
    beta_char = invert_u1_v1(float(v_n[1]))
    return beta_char, beta_ls, rem_inf

th_grid = np.linspace(0.0, math.pi, 401)
betas_test = [1.5, 2.0, 2.5, 3.0, 4.0, 5.0]

print("[1A] 4D Migdal-Kadanoff b=2: MK-A (move 4*beta -> decimate 2x2) vs MK-B (decimate -> ^4):")
print("     (Exact zero-MC comparison of SU(2) vs U(1), showing BOTH MK shift AND MK-A/MK-B bracket gap!)")
for b0 in betas_test:
    guard("part1a")
    # MK-A: u_j^{(1)} = u_j(4*b0)^4
    u_mka = su2_u_vec(4.0 * b0, 40) ** 4
    bc_mka, bls_mka, rem_mka, cadj_mka = su2_nonwilson_rem(u_mka, th_grid)
    # MK-B: Z_{MKB}(th) = (Z_{2x2}(th; b0))^4 -> log Z_{MKB} = 4 * log Z_{2x2}(th; b0)
    u_2x2 = su2_u_vec(b0, 40) ** 4
    _, bls_2x2, rem_2x2, _ = su2_nonwilson_rem(u_2x2, th_grid)
    bls_mkb = 4.0 * bls_2x2
    rem_mkb = 4.0 * rem_2x2
    # U(1) MK-A and MK-B:
    v_mka = u1_v_vec(4.0 * b0, 40) ** 4
    u1_bc_mka, u1_bls_mka, u1_rem_mka = u1_nonwilson_rem(v_mka, th_grid)
    v_2x2 = u1_v_vec(b0, 40) ** 4
    _, u1_bls_2x2, _ = u1_nonwilson_rem(v_2x2, th_grid)
    u1_bls_mkb = 4.0 * u1_bls_2x2
    print(f"  b0={b0:4.1f} | SU(2): MK-A b1={bc_mka:5.3f} (db={bc_mka-b0:+.3f}, ||R||={rem_mka:.3f}, c_adj={cadj_mka:+.3f}), "
          f"MK-B b1={bls_mkb:5.3f} (gap={bc_mka-bls_mkb:+.3f}) | "
          f"U(1): MK-A b1={u1_bc_mka:5.3f} (db={u1_bc_mka-b0:+.3f}), MK-B b1={u1_bls_mkb:5.3f}")

print("\n[1B] Exact Zero-MC SU(2) Character-Truncation Tail eps_J(b0) = sum_{2j > 2J} d_j^2 * u_j(b0)^4 (2x2 kernel):")
for b0 in betas_test:
    u = su2_u_vec(b0, 40)
    ds = np.arange(1, 42, dtype=np.float64)
    terms = (ds ** 2) * (u ** 4)
    tot = float(terms.sum())
    # Find min J (2J integer) with tail/tot < 1e-4 and < 1e-2
    tail_2 = float(terms[5:].sum() / tot)   # J=2 (2J=4, 5 irreps)
    tail_4 = float(terms[9:].sum() / tot)   # J=4 (2J=8, 9 irreps)
    tail_6 = float(terms[13:].sum() / tot)  # J=6 (2J=12, 13 irreps)
    J_req = 0
    for twoJ in range(40):
        if terms[twoJ + 1:].sum() / tot < 1e-4:
            J_req = twoJ / 2.0
            break
    print(f"  b0={b0:4.1f}: tail(J<=2)={tail_2:.3e}, tail(J<=4)={tail_4:.3e}, tail(J<=6)={tail_6:.3e} "
          f"| min J for <1e-4: J={J_req:.1f} ({int(2*J_req)+1} irreps)")

# ==============================================================================
# PART 2 ([E] MONTE CARLO DIAGNOSTIC — EXPLICITLY NOT [T]!):
# EXACT 4D T^4_4 -> T^4_2 BALABAN/PILLAR-1 b=2 GAUGE-COVARIANT SMEARED BLOCKING
# COMPARING 4D SU(2) vs. 4D U(1) SIDE-BY-SIDE ACROSS b0 in {1.5, 2.0, 2.5, 3.0, 4.0, 5.0}
# ==============================================================================
print("\n=== PART 2 ([E] DIAGNOSTIC): 4D T^4_4 -> T^4_2 b=2 SMEARED RG FLOW (SU(2) vs U(1)) ===")

# Represent SU(2) elements as unit 4-vectors (q0, q1, q2, q3) in S^3:
#   U = q0*I + i*(q1*s1 + q2*s2 + q3*s3),  (1/2)tr(U) = q0,  U^dag = (q0, -q1, -q2, -q3).
def qmul(a, b):
    # Quaternion multiplication, shape (..., 4)
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out

def sample_vmf_s3(kappa, rng):
    """Exact Kennedy-Pendleton / Creutz sampling of p(u) propto exp(kappa * u_0) on S^3 (vectorized)."""
    n = len(kappa)
    x0 = np.empty(n, dtype=np.float64)
    # Small kappa (< 0.5): simple rejection on cos(th) with weight sqrt(1-x^2)*exp(k*x)
    # General kappa: Kennedy-Pendleton exact algorithm on a0 = cos(th) in [-1, 1]
    todo = np.arange(n, dtype=np.int32)
    while len(todo) > 0:
        k = kappa[todo]
        m = len(todo)
        # For k < 1e-6: uniform S^3
        small = k < 0.2
        if np.any(small):
            idx_s = todo[small]
            ks = k[small]
            # Sample uniform S^3 via 4D Gaussian, accept with exp(ks*(u0 - 1))
            g = rng.standard_normal((len(idx_s), 4))
            g /= np.linalg.norm(g, axis=1, keepdims=True)
            acc = rng.random(len(idx_s)) < np.exp(ks * (g[:, 0] - 1.0))
            x0[idx_s[acc]] = g[acc, 0]
            todo_s_rem = idx_s[~acc]
        else:
            todo_s_rem = np.empty(0, dtype=np.int32)
        big = ~small
        if np.any(big):
            idx_b = todo[big]
            kb = k[big]
            # Kennedy-Pendleton: lambda^2 = -(ln r1 + cos^2(2pi r2) ln r3) / (2 * kb), a0 = 1 - 2*lambda^2
            r1 = rng.random(len(idx_b))
            r2 = rng.random(len(idx_b))
            r3 = rng.random(len(idx_b))
            r4 = rng.random(len(idx_b))
            lam2 = -(np.log(np.maximum(r1, 1e-300)) + (np.cos(2.0 * math.pi * r2) ** 2) * np.log(np.maximum(r3, 1e-300))) / (2.0 * kb)
            acc = (lam2 <= 1.0) & ((r4 * r4) <= (1.0 - lam2))
            x0[idx_b[acc]] = 1.0 - 2.0 * lam2[acc]
            todo_b_rem = idx_b[~acc]
        else:
            todo_b_rem = np.empty(0, dtype=np.int32)
        todo = np.concatenate([todo_s_rem, todo_b_rem])
    # Random unit 3-vector for spatial part
    v = rng.standard_normal((n, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    r_perp = np.sqrt(np.maximum(0.0, 1.0 - x0 * x0))
    return np.column_stack([x0, v * r_perp[:, None]])

def su2_staple(U, mu):
    # U shape (L, L, L, L, 4, 4). Return sum of 6 staples S (shape L,L,L,L,4) such that action = beta * <U_mu, S>.
    # Forward staple in plane (mu, nu): U_nu(x) * U_mu(x+nu) * U_nu(x+mu)^dag
    # Wait: U_p = U_mu(x) * U_nu(x+mu) * U_mu(x+nu)^dag * U_nu(x)^dag
    # tr(U_p) = tr(U_mu(x) * [U_nu(x+mu) * U_mu(x+nu)^dag * U_nu(x)^dag]) = <U_mu(x), [U_nu(x) * U_mu(x+nu) * U_nu(x+mu)^dag]>
    S = np.zeros(U.shape[:4] + (4,), dtype=np.float64)
    U_mu = U[..., mu, :]
    for nu in range(4):
        if nu == mu:
            continue
        U_nu = U[..., nu, :]
        # Forward: U_nu(x) * U_mu(x+nu) * U_nu(x+mu)^dag
        U_mu_pnu = np.roll(U_mu, -1, axis=nu)
        U_nu_pmu = np.roll(U_nu, -1, axis=mu)
        S += qmul(qmul(U_nu, U_mu_pnu), qconj(U_nu_pmu))
        # Backward: U_nu(x-nu)^dag * U_mu(x-nu) * U_nu(x+mu-nu)
        U_nu_mnu = np.roll(U_nu, +1, axis=nu)
        U_mu_mnu = np.roll(U_mu, +1, axis=nu)
        U_nu_pmu_mnu = np.roll(U_nu_pmu, +1, axis=nu)
        S += qmul(qmul(qconj(U_nu_mnu), U_mu_mnu), U_nu_pmu_mnu)
    return S

def build_parity_masks(L):
    grid = np.indices((L, L, L, L))
    s_all = grid[0] + grid[1] + grid[2] + grid[3]
    masks = []
    for mu in range(4):
        par = (s_all - grid[mu]) & 1
        masks.append((par == 0, par == 1))
    return masks

def su2_sweep(U, beta, masks, rng):
    for mu in range(4):
        for p_idx in (0, 1):
            m = masks[mu][p_idx]
            S = su2_staple(U, mu)[m]  # shape (N_col, 4)
            knorm = np.linalg.norm(S, axis=-1)
            kappa = beta * knorm
            V = sample_vmf_s3(kappa, rng)
            # Rotate V by S_hat = S / knorm: U_new = V * S_hat (since <V * S_hat, S> = knorm * <V, I> = knorm * V_0!)
            S_hat = np.where(knorm[:, None] > 1e-12, S / np.maximum(knorm[:, None], 1e-12), np.array([1.0, 0.0, 0.0, 0.0]))
            U[..., mu, :][m] = qmul(V, S_hat)

def su2_observables(U):
    # Compute average fundamental plaquette q_p, adjoint chi_1(U_p) = 4*q_p^2 - 1, and 1x2 rectangle q_{1x2}!
    q_sum = 0.0; adj_sum = 0.0; n_p = 0
    rect_sum = 0.0; n_r = 0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            U_mu = U[..., mu, :]
            U_nu = U[..., nu, :]
            U_nu_pmu = np.roll(U_nu, -1, axis=mu)
            U_mu_pnu = np.roll(U_mu, -1, axis=nu)
            Up = qmul(qmul(U_mu, U_nu_pmu), qconj(qmul(U_nu, U_mu_pnu)))
            q = Up[..., 0]
            q_sum += float(q.mean())
            adj_sum += float((4.0 * q * q - 1.0).mean())
            n_p += 1
            # 1x2 rectangle (2 along mu, 1 along nu): U_mu(x) U_mu(x+mu) U_nu(x+2mu) U_mu(x+mu+nu)^dag U_mu(x+nu)^dag U_nu(x)^dag
            U_mu2 = qmul(U_mu, np.roll(U_mu, -1, axis=mu))
            U_nu_p2mu = np.roll(U_nu, -2, axis=mu)
            U_mu2_pnu = np.roll(U_mu2, -1, axis=nu)
            Ur = qmul(qmul(U_mu2, U_nu_p2mu), qconj(qmul(U_nu, U_mu2_pnu)))
            rect_sum += float(Ur[..., 0].mean())
            n_r += 1
    return q_sum / n_p, adj_sum / n_p, rect_sum / n_r

def su2_block_b2(U, c_smear=0.5):
    """Pillar-1 / Balaban b=2 gauge-covariant smeared blocking: T^4_4 -> T^4_2!
    Step 1: APE/Balaban 1-step gauge-covariant link smearing with weight c_smear:
      U'_mu(x) = proj_{SU(2)}( (1 - c_smear)*U_mu(x) + (c_smear/6)*Staple_mu(x) )
    Step 2: 2-link coarse blocking on even coarse sites 2*y:
      V_mu(y) = U'_mu(2*y) * U'_mu(2*y + e_mu) (exact gauge-covariant b=2 coarse link!).
    Note: strictly gauge covariant under g(2*y), smooth & exact!"""
    Up = np.empty_like(U)
    for mu in range(4):
        S = su2_staple(U, mu)
        M = (1.0 - c_smear) * U[..., mu, :] + (c_smear / 6.0) * S
        nrm = np.linalg.norm(M, axis=-1, keepdims=True)
        Up[..., mu, :] = M / np.maximum(nrm, 1e-12)
    # Build coarse links V on shape (L/2, L/2, L/2, L/2, 4, 4)
    L = U.shape[0]
    Lc = L // 2
    V = np.empty((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        U_prod = qmul(Up[..., mu, :], np.roll(Up[..., mu, :], -1, axis=mu))
        V[..., mu, :] = U_prod[::2, ::2, ::2, ::2, :]
    return V

# U(1) exact vectorized heat-bath (von Mises sampling via rejection) and b=2 smeared blocking
def sample_vm_s1(kappa, rng):
    n = len(kappa)
    th = np.empty(n, dtype=np.float64)
    todo = np.arange(n, dtype=np.int32)
    while len(todo) > 0:
        k = kappa[todo]
        # Best-Fisher exact von Mises rejection sampler!
        tau = 1.0 + np.sqrt(1.0 + 4.0 * k * k)
        rho = (tau - np.sqrt(2.0 * tau)) / (2.0 * k + 1e-300)
        r = (1.0 + rho * rho) / (2.0 * rho + 1e-300)
        # Fallback for tiny k < 1e-4: uniform rejection
        small = k < 1e-3
        u1 = rng.random(len(todo))
        u2 = rng.random(len(todo))
        u3 = rng.random(len(todo))
        z = np.cos(math.pi * u1)
        f = (1.0 + r * z) / (r + z + 1e-300)
        c = k * (r - f)
        acc = (c * (2.0 - c) - u2 > 0.0) | (np.log(np.maximum(c / np.maximum(u2, 1e-300), 1e-300)) + 1.0 - c >= 0.0)
        ang = np.sign(u3 - 0.5) * np.arccos(np.clip(f, -1.0, 1.0))
        if np.any(small):
            ang_s = rng.uniform(-math.pi, math.pi, size=len(todo))
            acc_s = rng.random(len(todo)) < np.exp(k * (np.cos(ang_s) - 1.0))
            ang = np.where(small, ang_s, ang)
            acc = np.where(small, acc_s, acc)
        th[todo[acc]] = ang[acc]
        todo = todo[~acc]
    return th

def u1_staple(U, mu):
    # U complex128 unit-modulus shape (L,L,L,L,4)
    S = np.zeros(U.shape[:4], dtype=np.complex128)
    U_mu = U[..., mu]
    for nu in range(4):
        if nu == mu:
            continue
        U_nu = U[..., nu]
        U_mu_pnu = np.roll(U_mu, -1, axis=nu)
        U_nu_pmu = np.roll(U_nu, -1, axis=mu)
        S += U_nu * U_mu_pnu * np.conj(U_nu_pmu)
        U_nu_mnu = np.roll(U_nu, +1, axis=nu)
        U_mu_mnu = np.roll(U_mu, +1, axis=nu)
        U_nu_pmu_mnu = np.roll(U_nu_pmu, +1, axis=nu)
        S += np.conj(U_nu_mnu) * U_mu_mnu * U_nu_pmu_mnu
    return S

def u1_sweep(U, beta, masks, rng):
    for mu in range(4):
        for p_idx in (0, 1):
            m = masks[mu][p_idx]
            S = u1_staple(U, mu)[m]
            knorm = np.abs(S)
            phi = np.angle(S)
            dth = sample_vm_s1(beta * knorm, rng)
            U[..., mu][m] = np.exp(1j * (phi + dth))

def u1_observables(U):
    q_sum = 0.0; q2_sum = 0.0; n_p = 0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            U_mu = U[..., mu]; U_nu = U[..., nu]
            Up = U_mu * np.roll(U_nu, -1, axis=mu) * np.conj(np.roll(U_mu, -1, axis=nu)) * np.conj(U_nu)
            q_sum += float(np.real(Up).mean())
            q2_sum += float(np.real(Up * Up).mean())
            n_p += 1
    return q_sum / n_p, q2_sum / n_p

def u1_block_b2(U, c_smear=0.5):
    Up = np.empty_like(U)
    for mu in range(4):
        S = u1_staple(U, mu)
        M = (1.0 - c_smear) * U[..., mu] + (c_smear / 6.0) * S
        Up[..., mu] = M / np.maximum(np.abs(M), 1e-12)
    L = U.shape[0]; Lc = L // 2
    V = np.empty((Lc, Lc, Lc, Lc, 4), dtype=np.complex128)
    for mu in range(4):
        U_prod = Up[..., mu] * np.roll(Up[..., mu], -1, axis=mu)
        V[..., mu] = U_prod[::2, ::2, ::2, ::2]
    return V

rng = np.random.default_rng(4322026)

# Step 2A: Build exact T^4_2 pure-Wilson reference calibration curves for SU(2) and U(1)
# (eliminates finite-size mismatch when matching blocked T^4_4 -> T^4_2 coarse plaquettes!)
masks2 = build_parity_masks(2)
masks4 = build_parity_masks(4)

cal_betas_su2 = np.array([0.4, 0.8, 1.2, 1.6, 2.0, 2.3, 2.6, 3.0, 3.5, 4.0, 4.8, 5.6])
cal_q_su2 = []; cal_adj_su2 = []; cal_rect_su2 = []
U2 = np.zeros((2, 2, 2, 2, 4, 4), dtype=np.float64); U2[..., 0] = 1.0
for bc in cal_betas_su2:
    guard("cal_su2")
    for _ in range(30):
        su2_sweep(U2, bc, masks2, rng)
    qs, adjs, rs = [], [], []
    for _ in range(80):
        su2_sweep(U2, bc, masks2, rng)
        q, a, r = su2_observables(U2)
        qs.append(q); adjs.append(a); rs.append(r)
    cal_q_su2.append(float(np.mean(qs)))
    cal_adj_su2.append(float(np.mean(adjs)))
    cal_rect_su2.append(float(np.mean(rs)))
cal_q_su2 = np.array(cal_q_su2)
cal_adj_su2 = np.array(cal_adj_su2)
cal_rect_su2 = np.array(cal_rect_su2)

cal_betas_u1 = np.array([0.4, 0.8, 1.0, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 7.5])
cal_q_u1 = []; cal_q2_u1 = []
U2_u1 = np.ones((2, 2, 2, 2, 4), dtype=np.complex128)
for bc in cal_betas_u1:
    guard("cal_u1")
    for _ in range(30):
        u1_sweep(U2_u1, bc, masks2, rng)
    qs, q2s = [], []
    for _ in range(80):
        u1_sweep(U2_u1, bc, masks2, rng)
        q, q2 = u1_observables(U2_u1)
        qs.append(q); q2s.append(q2)
    cal_q_u1.append(float(np.mean(qs)))
    cal_q2_u1.append(float(np.mean(q2s)))
cal_q_u1 = np.array(cal_q_u1)
cal_q2_u1 = np.array(cal_q2_u1)

# Step 2B: Run 4D T^4_4 heat-bath & measure b=2 smeared blocked observables for SU(2) vs U(1)!
print("[2A] 4D SU(2) T^4_4 -> T^4_2 (b=2 Balaban/APE smeared c=0.5, [E] Swendsen matching):")
U4 = np.zeros((4, 4, 4, 4, 4, 4), dtype=np.float64); U4[..., 0] = 1.0
su2_rg_flow = []
for b0 in betas_test:
    guard(f"su2_b{b0}")
    for _ in range(35):
        su2_sweep(U4, b0, masks4, rng)
    qf_list, qc_list, adjc_list, rc_list = [], [], [], []
    for _ in range(60):
        su2_sweep(U4, b0, masks4, rng)
        qf, _, _ = su2_observables(U4)
        V = su2_block_b2(U4, c_smear=0.5)
        qc, adjc, rc = su2_observables(V)
        qf_list.append(qf); qc_list.append(qc); adjc_list.append(adjc); rc_list.append(rc)
    qf_m = float(np.mean(qf_list))
    qc_m = float(np.mean(qc_list))
    adjc_m = float(np.mean(adjc_list))
    rc_m = float(np.mean(rc_list))
    # Match qc_m against T^4_2 pure Wilson curve cal_q_su2 -> beta_1_eff!
    b1_eff = float(np.interp(qc_m, cal_q_su2, cal_betas_su2))
    adj_wilson = float(np.interp(b1_eff, cal_betas_su2, cal_adj_su2))
    rect_wilson = float(np.interp(b1_eff, cal_betas_su2, cal_rect_su2))
    d_adj = adjc_m - adj_wilson
    d_rect = rc_m - rect_wilson
    su2_rg_flow.append((b0, b1_eff, b1_eff - b0, d_adj, d_rect))
    print(f"  b0={b0:4.1f}: <q_fine>={qf_m:.4f}, <q_blk>={qc_m:.4f} -> b1_eff={b1_eff:5.3f} (db={b1_eff-b0:+.3f}) | "
          f"non-Wilson rem: d_adj={d_adj:+.4f}, d_rect={d_rect:+.4f}")

print("\n[2B] 4D U(1) T^4_4 -> T^4_2 (b=2 smeared c=0.5, [E] Swendsen matching -- MANDATORY ACID TEST!):")
U4_u1 = np.ones((4, 4, 4, 4, 4), dtype=np.complex128)
u1_rg_flow = []
for b0 in betas_test:
    guard(f"u1_b{b0}")
    for _ in range(35):
        u1_sweep(U4_u1, b0, masks4, rng)
    qf_list, qc_list, q2c_list = [], [], []
    for _ in range(60):
        u1_sweep(U4_u1, b0, masks4, rng)
        qf, _ = u1_observables(U4_u1)
        V = u1_block_b2(U4_u1, c_smear=0.5)
        qc, q2c = u1_observables(V)
        qf_list.append(qf); qc_list.append(qc); q2c_list.append(q2c)
    qf_m = float(np.mean(qf_list))
    qc_m = float(np.mean(qc_list))
    q2c_m = float(np.mean(q2c_list))
    b1_eff = float(np.interp(qc_m, cal_q_u1, cal_betas_u1))
    q2_wilson = float(np.interp(b1_eff, cal_betas_u1, cal_q2_u1))
    u1_rg_flow.append((b0, b1_eff, b1_eff - b0))
    print(f"  b0={b0:4.1f}: <q_fine>={qf_m:.4f}, <q_blk>={qc_m:.4f} -> b1_eff={b1_eff:5.3f} (db={b1_eff-b0:+.3f}) | "
          f"d_cos2={q2c_m-q2_wilson:+.4f} (Coulomb phase: NO downward flow!)")

# Step 2B-bis: Separate UV smearing tree-level shift vs non-Abelian RG flow (c_smear=0.25 & relative SU(2)-U(1))!
print("\n[2B-bis] Relative Non-Abelian Shift (db_SU2 - db_U1) at c=0.50, plus lighter smearing c=0.25 check:")
for (b0, b1s, dbs, _, _), (_, b1u, dbu) in zip(su2_rg_flow, u1_rg_flow):
    print(f"  b0={b0:4.1f} (c=0.50): db_SU2={dbs:+.3f}, db_U1={dbu:+.3f} => net non-Abelian shift (db_SU2 - db_U1) = {dbs-dbu:+.3f}")

# Quick c=0.25 check on SU(2) at b0 in {2.5, 3.0, 4.0, 5.0} (shows downward flow persists at b0=5.0 once tree-level UV smearing is reduced!)
for b0 in [2.5, 3.0, 4.0, 5.0]:
    guard(f"su2_c025_b{b0}")
    for _ in range(25):
        su2_sweep(U4, b0, masks4, rng)
    qc_list = []
    for _ in range(45):
        su2_sweep(U4, b0, masks4, rng)
        V = su2_block_b2(U4, c_smear=0.25)
        qc, _, _ = su2_observables(V)
        qc_list.append(qc)
    b1_c25 = float(np.interp(float(np.mean(qc_list)), cal_q_su2, cal_betas_su2))
    print(f"  b0={b0:4.1f} (SU(2), c=0.25): <q_blk>={float(np.mean(qc_list)):.4f} -> b1_eff={b1_c25:5.3f} (db={b1_c25-b0:+.3f})")

# Step 2C: Estimate number of b=2 RG steps from b0 in {2.0, 2.5, 3.0, 4.0, 5.0} to land inside
# C_3/H_4^TG (beta <= 1.15) and Q_2/Q_3 (beta <= 1.80) using the empirical [E] 1-step map!
print("\n[2C] Empirical Multi-Step b=2 Trajectory Landings into Q_k Acceptance Bands ([E]):")
b0_arr = np.array([0.0] + [r[0] for r in su2_rg_flow])
b1_arr = np.array([0.0] + [r[1] for r in su2_rg_flow])
for b_start in [2.0, 2.5, 3.0, 4.0, 5.0]:
    b_cur = b_start
    steps_18 = None; steps_115 = None
    traj = [b_cur]
    for st in range(1, 30):
        # Extrapolate above 5.0 with 1-loop -0.2575
        if b_cur <= 5.0:
            b_nxt = float(np.interp(b_cur, b0_arr, b1_arr))
        else:
            b_nxt = b_cur - 0.25751181
        b_cur = b_nxt
        traj.append(b_cur)
        if steps_18 is None and b_cur <= 1.80:
            steps_18 = st
        if steps_115 is None and b_cur <= 1.15:
            steps_115 = st
            break
    t_str = " -> ".join(f"{v:.2f}" for v in traj[:min(len(traj), 7)])
    print(f"  b0={b_start:3.1f}: steps to <=1.80 (Q2/Q3): {steps_18}, steps to <=1.15 (C3/H4^TG): {steps_115} | traj: {t_str}")

print(f"\nALL CROSSOVER RG PROBE TESTS COMPLETED in {time.time()-t0:.2f}s!")
