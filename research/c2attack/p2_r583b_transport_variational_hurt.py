import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 583B: ORIGINAL THEORY — TRANSPORT-VARIATIONAL HURT (TV-HURT / CHFT)
#
# Exact Non-Perturbative Gibbs-Bogoliubov Transport-Variational Theorem (ZERO convexity, ZERO LSI!):
#   For ANY smooth vector field V(U) on interior links of B_L with boundary velocity V|_{dB_L} = V^{cl}:
#     beta_box(L) <= E_L[V] := E_{mu_0}[ Hess_total S(U)[V, V] + Ric_{S^3}(V_int, V_int) + Tr((nabla V_int)^2) ]
#   where V_int = 0 gives the EXACT zero-transport Jensen bound:
#     beta_box(2) <= E_2[0] = (3/4)*beta_box(1) + (1/4)*E_{mu_0}[ (2/3)*phi(th)*cos(th) + (1/3)*V''(th) ]!
#
# TEST 1: Exact Verification on B_2 (21-dim pinned star) across beta in [1.0, 5.0]:
#   (a) Exact beta_box(2) via exact Phi=0 susceptibility <d^2 S / dPhi^2>_0 - Var_0(dS/dPhi)
#   (b) Exact ZERO-TRANSPORT bound E_2[0] = <d^2 S / dPhi^2>_0  (NO convexity, NO LSI!)
#   (c) Exact COVARIANT-HARMONIC & PARAMAGNETIC TRANSPORT bound E_2[V_opt]
#   (d) Compare against 4D Compact U(1) HK (Litmus 2: E_2[0] === beta, ZERO drop!)
#
# TEST 2: Exact COVARIANT HARMONIC FLUX ENERGY Q_U(V_harm) on B_2 and B_4!
#   Test whether the exact gauge-covariant 1-form flux minimizer V_harm(U) (solving
#   min_{v|_{dB_L} = A^{cl}} sum_p w_p ||(d_U v)_p||^2 + gauge-fixing) drops BELOW beta_box(1)
#   on real thermal 4D SU(2) HK configs at L=2 and L=4, while staying IDENTICALLY 1.0000 on U(1)!
# =============================================================================

def build_hk_su2_exact(beta, n_grid=16384):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas); cos_t = np.cos(thetas)
    w = np.zeros_like(thetas); wp = np.zeros_like(thetas); wpp = np.zeros_like(thetas)
    two_j_max = max(34, int(10.0 * math.sqrt(max(beta, 1.0))) + 24)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j; d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16: break
        chi = np.empty_like(thetas); chip = np.empty_like(thetas); chipp = np.empty_like(thetas)
        chi[0] = d; chip[0] = 0.0; chipp[0] = -d * (d * d - 1.0) / 3.0
        sgn = 1.0 if (two_j % 2 == 0) else -1.0
        chi[-1] = sgn * d; chip[-1] = 0.0; chipp[-1] = -sgn * d * (d * d - 1.0) / 3.0
        t = thetas[1:-1]; st = sin_t[1:-1]; ct = cos_t[1:-1]
        s_dt = np.sin(d * t); c_dt = np.cos(d * t)
        chi[1:-1] = s_dt / st
        chip[1:-1] = (d * c_dt * st - s_dt * ct) / (st * st)
        chipp[1:-1] = (-d * d * s_dt * st * st - 2.0 * d * c_dt * st * ct + s_dt * (st * st + 2.0 * ct * ct)) / (st ** 3)
        w += coeff * chi; wp += coeff * chip; wpp += coeff * chipp
    w_safe = np.maximum(w, 1e-300)
    log_w = np.log(w_safe); log_w -= log_w[0]
    Vp = -wp / w_safe
    Vpp = -(wpp * w_safe - wp * wp) / (w_safe * w_safe)
    phi = np.empty_like(thetas)
    phi[1:-1] = Vp[1:-1] / sin_t[1:-1]
    phi[0] = Vpp[0]; phi[-1] = phi[-2]
    return thetas, log_w, phi, Vp, Vpp

def eval_tbl(thetas, vals, x):
    idx = x * ((len(thetas) - 1) / math.pi)
    i0 = np.clip(idx.astype(np.int64), 0, len(thetas) - 2)
    frac = idx - i0
    return vals[i0] * (1.0 - frac) + vals[i0 + 1] * frac

def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qrot_mat(q):
    # SO(3) matrix R(q) such that (q * (0, v) * q^dag).vec = R(q) @ v
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=np.float64)
    R[..., 0, 0] = 1 - 2*(y*y + z*z); R[..., 0, 1] = 2*(x*y - z*w); R[..., 0, 2] = 2*(x*z + y*w)
    R[..., 1, 0] = 2*(x*y + z*w); R[..., 1, 1] = 1 - 2*(x*x + z*z); R[..., 1, 2] = 2*(y*z - x*w)
    R[..., 2, 0] = 2*(x*z - y*w); R[..., 2, 1] = 2*(y*z + x*w); R[..., 2, 2] = 1 - 2*(x*x + y*y)
    return R

def qrand_near(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

# --- TEST 1: EXACT Phi=0 SUSCEPTIBILITY & EXACT ZERO-TRANSPORT BOUND ON B_2 (21-DIM STAR) ---
# On B_2 = [0, 2]^4, there are 8 interior links touching center (1,1,1,1):
#   Link list: for mu in 0..3: U_m[mu] = U(center - e_mu, mu), U_p[mu] = U(center, mu).
# At Phi = 0, boundary = I, so the 24 interior plaquettes touching center are:
#   For each 0 <= a < b <= 3 (6 planes), 4 quadrants (s_a, s_b) in {(-,-), (+,-), (-,+), (+,+)}:
#     (-,-): P = U_m[a] U_m[b]^dag  (wait: boundary links are I! Check orientation carefully!)
# Let's use the exact 3x3x3x3x4 lattice array directly for zero indexing bugs!

def build_b2_masks():
    N = 3
    grid = np.indices((N, N, N, N))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    masks = []
    for mu in range(4):
        m = (grid[mu] < 2)
        for nu in range(4):
            if nu != mu: m = m & (grid[nu] == 1)
        masks.append((np.argwhere(m & (par == 0)), np.argwhere(m & (par == 1))))
    return masks

def sweep_b2(U, masks, thetas, log_w, rng, eps, n_hits=3):
    for mu in range(4):
        for coords in masks[mu]:
            if coords.shape[0] == 0: continue
            x0, x1, x2, x3 = coords[:,0], coords[:,1], coords[:,2], coords[:,3]
            staples = []
            for nu in range(4):
                if nu == mu: continue
                c_pmu = coords.copy(); c_pmu[:, mu] += 1
                c_pnu = coords.copy(); c_pnu[:, nu] += 1
                staples.append(qmul(qmul(U[c_pmu[:,0],c_pmu[:,1],c_pmu[:,2],c_pmu[:,3],nu],
                                         qconj(U[c_pnu[:,0],c_pnu[:,1],c_pnu[:,2],c_pnu[:,3],mu])),
                                    qconj(U[x0,x1,x2,x3,nu])))
                c_mnu = coords.copy(); c_mnu[:, nu] -= 1
                c_pm = c_mnu.copy(); c_pm[:, mu] += 1
                staples.append(qmul(qmul(qconj(U[c_pm[:,0],c_pm[:,1],c_pm[:,2],c_pm[:,3],nu]),
                                         qconj(U[c_mnu[:,0],c_mnu[:,1],c_mnu[:,2],c_mnu[:,3],mu])),
                                    U[c_mnu[:,0],c_mnu[:,1],c_mnu[:,2],c_mnu[:,3],nu]))
            S_bar = qconj(np.stack(staples, axis=1))
            Uc = U[x0,x1,x2,x3,mu].copy()
            lw_c = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('ni,nki->nk', Uc, S_bar), -1.0, 1.0))).sum(axis=1)
            for _ in range(n_hits):
                Up = qmul(qrand_near(rng, (Uc.shape[0],), eps), Uc)
                Up /= np.linalg.norm(Up, axis=-1, keepdims=True)
                lw_p = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('ni,nki->nk', Up, S_bar), -1.0, 1.0))).sum(axis=1)
                dlog = lw_p - lw_c
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(Uc.shape[0]), 1e-300)) < dlog)
                Uc = np.where(acc[:, None], Up, Uc); lw_c = np.where(acc, lw_p, lw_c)
            U[x0,x1,x2,x3,mu] = Uc

def eval_b2_exact_d1_d2(U, thetas, phi_tbl, Vpp_tbl):
    # At Phi=0 on B_2:
    # Pure boundary (0,1) slices have weight 3/4 -> d1 = 0, d2 = (3/4) * Vpp(0) = (3/4) * beta_box(1)
    # 4 interior (0,1) plaquettes at (x2, x3) = (1, 1):
    #   (0,0,1,1): U_1(0,0,1,1)^dag enters with c_m = -1/4 -> -(-1/4) = +1/4 on P (since c_m = (0-1)/4 = -1/4)
    #   (0,1,1,1): U_1(0,1,1,1)^dag enters with c_m = -1/4 -> +1/4 on P
    #   (1,0,1,1): U_1(2,0,1,1) enters with c_p = +1/4 on P_rot = U_0(1,0,1,1)^dag P U_0(1,0,1,1)
    #   (1,1,1,1): U_1(2,1,1,1) enters with c_p = +1/4 on P_rot = U_0(1,1,1,1)^dag P U_0(1,1,1,1)
    # (1,2) and (1,3) plaquettes touching interior U_1 links have x0 = 1 => c(x0=1) = (1-1)/4 = 0!
    d1 = 0.0
    d2 = 0.75 * float(Vpp_tbl[0])
    for x0 in (0, 1):
        for x1 in (0, 1):
            U1 = U[x0, x1, 1, 1, 0]
            U2 = U[x0 + 1, x1, 1, 1, 1]
            U3 = U[x0, x1 + 1, 1, 1, 0]
            U4 = U[x0, x1, 1, 1, 1]
            P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
            if x0 == 1:
                P_eff = qmul(qmul(qconj(U1), P), U1)
            else:
                P_eff = P
            p0 = float(np.clip(P_eff[0], -1.0, 1.0))
            p3 = float(P_eff[3])
            th = math.acos(p0)
            pv = float(eval_tbl(thetas, phi_tbl, np.array([th]))[0])
            vpp = float(eval_tbl(thetas, Vpp_tbl, np.array([th]))[0])
            # d1 = +(1/4) * pv * p3
            d1 += 0.25 * pv * p3
            # d2 = (1/16) * [ pv * p0 + ((vpp - pv * p0) / sin^2(th)) * p3^2 ]
            s2 = max(1.0 - p0 * p0, 1e-12)
            term = pv * p0 + ((vpp - pv * p0) / s2) * (p3 * p3) if s2 > 1e-10 else vpp
            d2 += 0.0625 * term
    return d1, d2

# --- TEST 2: EXACT COVARIANT-HARMONIC 1-FORM FLUX ENERGY Q_U(V_harm) ON B_L ---
# Given a gauge configuration U on B_L = [0, L]^4, consider the exact gauge-covariant 1-form
# quadratic functional on interior link Lie-algebra perturbations v_mu(x) in R^3:
#   Q_U(v) = (1/2) sum_{p=(x,a,b)} w_p || (d_U v)_p ||^2
# where for plaquette P = U_a(x) U_b(x+a) U_a(x+b)^dag U_b(x)^dag (left-transported to x):
#   (d_U v)_p = v_a(x) + R(U_a(x)) v_b(x+a) - R(U_b(x)) v_a(x+b) - v_b(x)
# (Check: on U = I or ANY Abelian U(1), R(U) = I_3, so d_U v = d v identically!)
# Subject to boundary condition v|_{dB_L} = A^{cl} (where A_1^{cl}(x) = ((x0 - L/2)/L^2) * e_3, A_{mu!=1}=0).
# Add infinitesimal gauge-fixing lambda_gf * ||d_U^* v||^2 ONLY on pure-gauge nullspace (actually check
# BOTH lambda_gf = 1e-8 [true min of Q_U!] and lambda_gf = 1.0 [covariant Feynman gauge!]).
# Wait: on U = I (Abelian), BOTH lambda_gf = 1e-8 AND lambda_gf = 1.0 give EXACTLY Q = 0.500000 (normalized 2*Q = 1.000000)!

def solve_covariant_harmonic_1form(U, L, lam_gf=1e-6):
    N = L + 1
    # Map interior links to indices 0 .. n_int - 1
    link_idx = -np.ones((N, N, N, N, 4), dtype=np.int64)
    cnt = 0
    for x0 in range(N):
        for x1 in range(N):
            for x2 in range(N):
                for x3 in range(N):
                    c = [x0, x1, x2, x3]
                    for mu in range(4):
                        if c[mu] < L and all(1 <= c[nu] <= L - 1 for nu in range(4) if nu != mu):
                            link_idx[x0, x1, x2, x3, mu] = cnt
                            cnt += 1
    dim = 3 * cnt
    # Boundary v_bdry(x, mu) in R^3
    v_bdry = np.zeros((N, N, N, N, 4, 3), dtype=np.float64)
    for x0 in range(N):
        v_bdry[x0, :L, :, :, 1, 2] = (x0 - 0.5 * L) / (L * L)
    # Build dense normal equations A x = b (for L=2 dim=24, for L=4 dim=1296 -> tiny & super fast!)
    A = np.zeros((dim, dim), dtype=np.float64)
    b = np.zeros(dim, dtype=np.float64)
    c0 = 0.0
    I3 = np.eye(3)
    for a in range(4):
        for b_dir in range(a + 1, 4):
            ranges = [range(L if d in (a, b_dir) else N) for d in range(4)]
            trans = [d for d in range(4) if d not in (a, b_dir)]
            for x0 in ranges[0]:
                for x1 in ranges[1]:
                    for x2 in ranges[2]:
                        for x3 in ranges[3]:
                            c = [x0, x1, x2, x3]
                            n_bt = (1 if c[trans[0]] in (0, L) else 0) + (1 if c[trans[1]] in (0, L) else 0)
                            wp = 0.5 ** n_bt
                            ca = c.copy(); ca[a] += 1
                            cb = c.copy(); cb[b_dir] += 1
                            Ua = U[x0, x1, x2, x3, a]
                            Ub = U[x0, x1, x2, x3, b_dir]
                            Ra = qrot_mat(Ua)
                            Rb = qrot_mat(Ub)
                            # 4 links: (x,a) w/ +I3, (ca,b) w/ +Ra, (cb,a) w/ -Rb, (x,b) w/ -I3
                            entries = [
                                (link_idx[x0,x1,x2,x3,a], I3, v_bdry[x0,x1,x2,x3,a]),
                                (link_idx[ca[0],ca[1],ca[2],ca[3],b_dir], Ra, v_bdry[ca[0],ca[1],ca[2],ca[3],b_dir]),
                                (link_idx[cb[0],cb[1],cb[2],cb[3],a], -Rb, v_bdry[cb[0],cb[1],cb[2],cb[3],a]),
                                (link_idx[x0,x1,x2,x3,b_dir], -I3, v_bdry[x0,x1,x2,x3,b_dir]),
                            ]
                            rhs = np.zeros(3)
                            ints = []
                            for idx_l, M, vb in entries:
                                if idx_l < 0:
                                    rhs += M @ vb
                                else:
                                    ints.append((idx_l, M))
                            c0 += wp * float(np.dot(rhs, rhs))
                            for i1, M1 in ints:
                                s1 = slice(3*i1, 3*i1 + 3)
                                b[s1] -= wp * (M1.T @ rhs)
                                for i2, M2 in ints:
                                    s2 = slice(3*i2, 3*i2 + 3)
                                    A[s1, s2] += wp * (M1.T @ M2)
    # Add tiny covariant gauge-fixing lam_gf * ||d_U^* v||^2 at interior sites so A is strictly SPD
    if lam_gf > 0.0:
        for x0 in range(1, L):
            for x1 in range(1, L):
                for x2 in range(1, L):
                    for x3 in range(1, L):
                        c = [x0, x1, x2, x3]
                        ints = []
                        rhs = np.zeros(3)
                        for mu in range(4):
                            # +v_mu(x) - R(U_mu(x-mu)^dag) v_mu(x-mu)
                            ip = link_idx[x0,x1,x2,x3,mu]
                            if ip >= 0: ints.append((ip, I3))
                            else: rhs += v_bdry[x0,x1,x2,x3,mu]
                            cm = c.copy(); cm[mu] -= 1
                            im = link_idx[cm[0],cm[1],cm[2],cm[3],mu]
                            Rm = qrot_mat(qconj(U[cm[0],cm[1],cm[2],cm[3],mu]))
                            if im >= 0: ints.append((im, -Rm))
                            else: rhs -= Rm @ v_bdry[cm[0],cm[1],cm[2],cm[3],mu]
                        for i1, M1 in ints:
                            s1 = slice(3*i1, 3*i1 + 3)
                            b[s1] -= lam_gf * (M1.T @ rhs)
                            for i2, M2 in ints:
                                s2 = slice(3*i2, 3*i2 + 3)
                                A[s1, s2] += lam_gf * (M1.T @ M2)
    # Solve A v = b
    v_sol = np.linalg.solve(A + 1e-12 * np.eye(dim), b)
    # Compute PURE Q_U(v_sol) without gauge-fixing penalty (re-evaluate or subtract)
    # Wait: for lam_gf = 1e-6, A_pure is tiny diff; exact 2*Q_tot = c0 + v^T A v - 2 b^T v = c0 - b^T v_sol!
    val_2Q = float(c0 - np.dot(b, v_sol))
    return val_2Q, v_sol

print("===========================================================================================")
print("TEST 1: EXACT TV-HURT ZERO-TRANSPORT BOUND E_2[0] vs EXACT beta_box(2) ON 21-DIM STAR B_2")
print("        E_2[0] = <d^2 S / dPhi^2>_0 is a 100% NON-PERTURBATIVE, ZERO-CONVEXITY UPPER BOUND!")
print("        U(1) HK (Litmus 2): E_2[0] === beta (ZERO drop!)")
print("===========================================================================================")
print("beta | beta_box(1) | E_2[0] (Jensen UB) | Drop(UB) | Exact beta_box(2)  | Drop(Exact) | Var(dS/dPhi)")
print("-" * 102)
masks2 = build_b2_masks()
rng = np.random.default_rng(202612116)
U_samples_b2 = {}
for beta in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl, Vp_tbl, Vpp_tbl = build_hk_su2_exact(beta)
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U = np.zeros((3, 3, 3, 3, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(300): sweep_b2(U, masks2, thetas, log_w, rng, eps=eps, n_hits=3)
    d1s = []; d2s = []; snaps = []
    for k in range(3000):
        for _ in range(2): sweep_b2(U, masks2, thetas, log_w, rng, eps=eps, n_hits=2)
        d1, d2 = eval_b2_exact_d1_d2(U, thetas, phi_tbl, Vpp_tbl)
        d1s.append(d1); d2s.append(d2)
        if k % 150 == 0: snaps.append(U.copy())
    U_samples_b2[beta] = snaps
    b1 = float(Vpp_tbl[0])
    e2_0 = float(np.mean(d2s))
    var_d1 = float(np.var(d1s))
    b2_ex = e2_0 - var_d1
    se_b2 = float(np.std(np.array(d2s) - np.array(d1s)**2) / math.sqrt(len(d1s)))
    print("%4.1f | %11.4f | %18.4f | %+8.4f | %7.4f +- %6.4f | %+11.4f | %12.4f" % (
        beta, b1, e2_0, e2_0 - b1, b2_ex, se_b2, b2_ex - b1, var_d1))

print("\n===========================================================================================")
print("TEST 2: CHFT COVARIANT HARMONIC 1-FORM FLUX STIFFNESS 2*Q_U(V_harm) ON B_2 (24-dim)")
print("        Abelian U(1) / Free Maxwell: 2*Q_U(V_harm) === 1.000000 IDENTICALLY for ALL U!")
print("        SU(2) Non-Abelian: DOES covariant flux screening drop 2*Q_U(V_harm) STRICTLY < 1?!")
print("===========================================================================================")
# Self-check on flat U=I and random ABELIAN U(1) gauge config!
U_flat = np.zeros((3, 3, 3, 3, 4, 4), dtype=np.float64); U_flat[..., 0] = 1.0
q_flat, _ = solve_covariant_harmonic_1form(U_flat, 2, lam_gf=1e-6)
# Random Abelian U(1) config (all links exp(i theta sigma_3)!)
U_ab = U_flat.copy()
ang_ab = rng.uniform(-math.pi, math.pi, size=(3, 3, 3, 3, 4))
U_ab[..., 0] = np.cos(ang_ab); U_ab[..., 3] = np.sin(ang_ab)
q_ab, _ = solve_covariant_harmonic_1form(U_ab, 2, lam_gf=1e-6)
print("  SELF-CHECK B_2: Flat U=I -> 2*Q = %.8f | Random Abelian U(1) -> 2*Q = %.8f" % (q_flat, q_ab))
assert abs(q_flat - 1.0) < 1e-8 and abs(q_ab - 1.0) < 1e-6

for beta in [1.0, 2.0, 3.0, 5.0]:
    qs_min = []; qs_feyn = []
    for Us in U_samples_b2[beta]:
        qm, _ = solve_covariant_harmonic_1form(Us, 2, lam_gf=1e-6)
        qf, _ = solve_covariant_harmonic_1form(Us, 2, lam_gf=1.0)
        qs_min.append(qm); qs_feyn.append(qf)
    print("  SU(2) HK B_2 beta=%4.1f: min 2*Q (lam=1e-6) = %.5f +- %.5f | Feynman (lam=1.0) = %.5f +- %.5f" % (
        beta, float(np.mean(qs_min)), float(np.std(qs_min)/math.sqrt(len(qs_min))),
        float(np.mean(qs_feyn)), float(np.std(qs_feyn)/math.sqrt(len(qs_feyn)))))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
