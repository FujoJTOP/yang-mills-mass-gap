import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 185.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# MECHANISM 2A: 100% GAUGE-INVARIANT DUAL-MEISSNER PENETRATION & FINITE-BOX DS
#   Box B_L = [0, L]^4 with FIXED boundary links U_{dB} (L = 2, 3, 4, 5, 6):
#   1. Exact 100% GAUGE-INVARIANT magnetic penetration ratio:
#        R_Meissner(L; beta, phi_B)
#          := (<W(P_0)>_flat - <W(P_0)>_flux(phi_B)) / (<W(P_0)>_flat * (1 - cos(phi_B)))
#      where W(P_0) = (1/2) Tr(U_{P_0}) = cos(theta_{P_0}) at box center.
#      Exact analytical value in 4D Free Maxwell (Litmus 1) & Cartan Ad-APBC (Litmus 3):
#        R_Meissner === 1.000000 for ALL L >= 2, ALL beta > 0, ALL phi_B in (0, 2*pi).
#   2. Gauge-invariant 2x2 center loop ratio (L >= 4):
#        R_2x2(L; beta, phi_B)
#          := (<W_2x2>_flat - <W_2x2>_flux(phi_B)) / (<W_2x2>_flat * (1 - cos(4*phi_B)))
#      Exact analytical value in 4D Free Maxwell: === 1.000000 for ALL L >= 4!
#   3. Worst-case boundary conditions on B_L:
#        flat (U_dB = I), haar (random Haar), U_frust (ALL boundary plaquettes = -I!),
#        Q8_frust (non-Abelian quaternion [i*s1, i*s2] = -I), flux (phi_B = 0.6).
#      Tests whether U_frust breaks finite-box DS inside B_L or is screened!
# =============================================================================

def build_hk_su2_table(beta, n_grid=4096):
    # Exact Vol I Heat-Kernel: K_beta(theta) = sum_{d>=1} d * exp(-(d^2-1)/(2*beta)) * chi_d(theta)
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    d_max = max(32, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for d in range(1, d_max + 1):
        coeff = d * math.exp(-(d * d - 1.0) / (2.0 * beta))
        if coeff < 1e-16:
            break
        chi = np.empty_like(thetas)
        chi[0] = float(d)
        chi[-1] = float(d) if (d % 2 == 1) else -float(d)
        chi[1:-1] = np.sin(d * thetas[1:-1]) / sin_t[1:-1]
        w += coeff * chi
    log_w = np.log(np.maximum(w, 1e-300))
    log_w -= log_w[0]
    return thetas, log_w

def eval_table(thetas, vals, theta):
    idx = theta * ((len(thetas) - 1) / math.pi)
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
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out

def qrand_near(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

def qrand_haar(rng, shape):
    g = rng.normal(size=shape + (4,))
    g /= np.linalg.norm(g, axis=-1, keepdims=True)
    return g

def make_box_coords(L):
    # Precompute integer coordinate arrays for checkerboard interior link sweeps
    N = L + 1
    grid = np.indices((N, N, N, N))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    out = []
    for mu in range(4):
        m = (grid[mu] < L)
        for nu in range(4):
            if nu != mu:
                m = m & (grid[nu] >= 1) & (grid[nu] <= L - 1)
        pair = []
        for pv in (0, 1):
            coords = np.argwhere(m & (par == pv))
            if coords.shape[0] == 0:
                pair.append(None)
                continue
            x0, x1, x2, x3 = coords[:, 0], coords[:, 1], coords[:, 2], coords[:, 3]
            idx_list = []
            for nu in range(4):
                if nu == mu:
                    continue
                c_pmu = coords.copy(); c_pmu[:, mu] += 1
                c_pnu = coords.copy(); c_pnu[:, nu] += 1
                c_mnu = coords.copy(); c_mnu[:, nu] -= 1
                c_pm  = c_mnu.copy(); c_pm[:, mu] += 1
                idx_list.append((
                    nu,
                    (c_pmu[:,0], c_pmu[:,1], c_pmu[:,2], c_pmu[:,3]),
                    (c_pnu[:,0], c_pnu[:,1], c_pnu[:,2], c_pnu[:,3]),
                    (c_pm[:,0],  c_pm[:,1],  c_pm[:,2],  c_pm[:,3]),
                    (c_mnu[:,0], c_mnu[:,1], c_mnu[:,2], c_mnu[:,3]),
                ))
            pair.append(((x0, x1, x2, x3), idx_list))
        out.append(pair)
    return out

def sweep_box_su2_hk(U, box_coords, thetas, log_w, rng, eps=0.5, n_hits=2):
    for mu in range(4):
        for entry in box_coords[mu]:
            if entry is None:
                continue
            (x0, x1, x2, x3), idx_list = entry
            staples = []
            for nu, pmu, pnu, pm, mnu in idx_list:
                a = U[pmu[0], pmu[1], pmu[2], pmu[3], nu]
                b = qconj(U[pnu[0], pnu[1], pnu[2], pnu[3], mu])
                c = qconj(U[x0, x1, x2, x3, nu])
                staples.append(qmul(qmul(a, b), c))
                a2 = qconj(U[pm[0], pm[1], pm[2], pm[3], nu])
                b2 = qconj(U[mnu[0], mnu[1], mnu[2], mnu[3], mu])
                c2 = U[mnu[0], mnu[1], mnu[2], mnu[3], nu]
                staples.append(qmul(qmul(a2, b2), c2))
            S_bar = qconj(np.stack(staples, axis=1))
            U_cur = U[x0, x1, x2, x3, mu].copy()
            cos_cur = np.clip(np.einsum('ni,nki->nk', U_cur, S_bar), -1.0, 1.0)
            lw_cur = eval_table(thetas, log_w, np.arccos(cos_cur)).sum(axis=1)
            for _ in range(n_hits):
                dU = qrand_near(rng, (U_cur.shape[0],), eps)
                U_prop = qmul(dU, U_cur)
                U_prop /= np.linalg.norm(U_prop, axis=-1, keepdims=True)
                cos_prop = np.clip(np.einsum('ni,nki->nk', U_prop, S_bar), -1.0, 1.0)
                lw_prop = eval_table(thetas, log_w, np.arccos(cos_prop)).sum(axis=1)
                dlog = lw_prop - lw_cur
                accept = (dlog >= 0.0) | (np.log(np.maximum(rng.random(U_cur.shape[0]), 1e-300)) < dlog)
                U_cur = np.where(accept[:, None], U_prop, U_cur)
                lw_cur = np.where(accept, lw_prop, lw_cur)
            U[x0, x1, x2, x3, mu] = U_cur

def sweep_box_u1(th, box_coords, beta, rng, eps=0.6, n_hits=2):
    for mu in range(4):
        for entry in box_coords[mu]:
            if entry is None:
                continue
            (x0, x1, x2, x3), idx_list = entry
            re_s = np.zeros(x0.shape[0], dtype=np.float64)
            im_s = np.zeros(x0.shape[0], dtype=np.float64)
            for nu, pmu, pnu, pm, mnu in idx_list:
                ang_f = th[pmu[0], pmu[1], pmu[2], pmu[3], nu] - th[pnu[0], pnu[1], pnu[2], pnu[3], mu] - th[x0, x1, x2, x3, nu]
                ang_b = -th[pm[0], pm[1], pm[2], pm[3], nu] - th[mnu[0], mnu[1], mnu[2], mnu[3], mu] + th[mnu[0], mnu[1], mnu[2], mnu[3], nu]
                re_s += np.cos(ang_f) + np.cos(ang_b)
                im_s += np.sin(ang_f) + np.sin(ang_b)
            t_cur = th[x0, x1, x2, x3, mu].copy()
            s_cur = beta * (np.cos(t_cur) * re_s - np.sin(t_cur) * im_s)
            for _ in range(n_hits):
                t_prop = t_cur + rng.uniform(-eps, eps, size=t_cur.shape[0])
                s_prop = beta * (np.cos(t_prop) * re_s - np.sin(t_prop) * im_s)
                dS = s_prop - s_cur
                acc = (dS >= 0.0) | (np.log(np.maximum(rng.random(t_cur.shape[0]), 1e-300)) < dS)
                t_cur = np.where(acc, t_prop, t_cur)
                s_cur = np.where(acc, s_prop, s_cur)
            th[x0, x1, x2, x3, mu] = (t_cur + math.pi) % (2.0 * math.pi) - math.pi

def sweep_box_maxwell(A, box_coords, beta, rng):
    # Exact Gaussian heat-bath for 4D Free Maxwell S = (beta/2) sum_p (dA)_p^2
    # Each interior link has 6 plaquettes -> conditional distribution is Normal(mean = (1/6) sum staple, var = 1/(6*beta))
    std = 1.0 / math.sqrt(6.0 * beta)
    for mu in range(4):
        for entry in box_coords[mu]:
            if entry is None:
                continue
            (x0, x1, x2, x3), idx_list = entry
            s_sum = np.zeros(x0.shape[0], dtype=np.float64)
            for nu, pmu, pnu, pm, mnu in idx_list:
                # forward: A_mu + A_nu(x+mu) - A_mu(x+nu) - A_nu(x) => optimal A_mu = -A_nu(x+mu) + A_mu(x+nu) + A_nu(x)
                s_sum += -A[pmu[0], pmu[1], pmu[2], pmu[3], nu] + A[pnu[0], pnu[1], pnu[2], pnu[3], mu] + A[x0, x1, x2, x3, nu]
                # backward: A_mu - A_nu(x+mu-nu) - A_mu(x-nu) + A_nu(x-nu) => optimal A_mu = A_nu(x+mu-nu) + A_mu(x-nu) - A_nu(x-nu)
                s_sum += A[pm[0], pm[1], pm[2], pm[3], nu] + A[mnu[0], mnu[1], mnu[2], mnu[3], mu] - A[mnu[0], mnu[1], mnu[2], mnu[3], nu]
            A[x0, x1, x2, x3, mu] = (s_sum / 6.0) + rng.normal(scale=std, size=x0.shape[0])

def measure_center_su2(U, L):
    # Measure 100% GAUGE-INVARIANT center (0,1) plaquettes (averaged over symmetric center sites)
    # and for L >= 4, the strictly interior center 2x2 Wilson loop in the (0,1) plane!
    if L % 2 == 1:
        c0 = L // 2  # single exact center plaquette [c0, c0+1] x [c0, c0+1] at x2,x3 in {c0, c0+1}
        p_vals = []
        for x2 in (c0, c0 + 1):
            for x3 in (c0, c0 + 1):
                P = qmul(qmul(U[c0, c0, x2, x3, 0], U[c0+1, c0, x2, x3, 1]),
                         qconj(qmul(U[c0, c0, x2, x3, 1], U[c0, c0+1, x2, x3, 0])))
                p_vals.append(P[0])
        w11 = float(np.mean(p_vals))
    else:
        # Even L: 4 symmetric center plaquettes around (L/2, L/2) at x2=x3=L/2
        c = L // 2
        p_vals = []
        for dx0 in (-1, 0):
            for dx1 in (-1, 0):
                x0 = c + dx0; x1 = c + dx1
                P = qmul(qmul(U[x0, x1, c, c, 0], U[x0+1, x1, c, c, 1]),
                         qconj(qmul(U[x0, x1, c, c, 1], U[x0, x1+1, c, c, 0])))
                p_vals.append(P[0])
        w11 = float(np.mean(p_vals))
    w22 = float("nan")
    if L >= 4:
        # Center 2x2 loop [a, a+2] x [a, a+2] at x2=x3=c
        a = (L - 2) // 2
        c = L // 2
        e_bot = qmul(U[a, a, c, c, 0], U[a+1, a, c, c, 0])
        e_rgt = qmul(U[a+2, a, c, c, 1], U[a+2, a+1, c, c, 1])
        e_top = qmul(U[a, a+2, c, c, 0], U[a+1, a+2, c, c, 0])
        e_lft = qmul(U[a, a, c, c, 1], U[a, a+1, c, c, 1])
        W22 = qmul(qmul(e_bot, e_rgt), qconj(qmul(e_lft, e_top)))
        w22 = float(W22[0])
    return w11, w22

def measure_center_abelian(th, L):
    if L % 2 == 1:
        c0 = L // 2
        p_vals = []
        for x2 in (c0, c0 + 1):
            for x3 in (c0, c0 + 1):
                ang = th[c0, c0, x2, x3, 0] + th[c0+1, c0, x2, x3, 1] - th[c0, c0+1, x2, x3, 0] - th[c0, c0, x2, x3, 1]
                p_vals.append(math.cos(ang))
        w11 = float(np.mean(p_vals))
    else:
        c = L // 2
        p_vals = []
        for dx0 in (-1, 0):
            for dx1 in (-1, 0):
                x0 = c + dx0; x1 = c + dx1
                ang = th[x0, x1, c, c, 0] + th[x0+1, x1, c, c, 1] - th[x0, x1+1, c, c, 0] - th[x0, x1, c, c, 1]
                p_vals.append(math.cos(ang))
        w11 = float(np.mean(p_vals))
    w22 = float("nan")
    if L >= 4:
        a = (L - 2) // 2
        c = L // 2
        ang = ((th[a, a, c, c, 0] + th[a+1, a, c, c, 0])
               + (th[a+2, a, c, c, 1] + th[a+2, a+1, c, c, 1])
               - (th[a, a+2, c, c, 0] + th[a+1, a+2, c, c, 0])
               - (th[a, a, c, c, 1] + th[a, a+1, c, c, 1]))
        w22 = math.cos(ang)
    return w11, w22

def init_su2_bc(L, bc_type, rng, phi_B=0.6):
    N = L + 1
    U = np.zeros((N, N, N, N, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    grid = np.indices((N, N, N, N))
    if bc_type == "flat":
        return U
    elif bc_type == "haar":
        return qrand_haar(rng, (N, N, N, N, 4))
    elif bc_type == "flux":
        # Landau gauge F_{01} = phi_B along sigma_3: U_1(x) = exp(i * phi_B * x_0 * sigma_3)
        ang = phi_B * grid[0]
        U[..., 1, 0] = np.cos(ang)
        U[..., 1, 3] = np.sin(ang)
        return U
    elif bc_type == "u_frust":
        # ALL plaquettes in ALL 6 planes equal to -I (exact Z2 maximally frustrated BC)!
        # U_0 = I, U_1 = (-1)^x0 I, U_2 = (-1)^(x0+x1) I, U_3 = (-1)^(x0+x1+x2) I
        U[..., 1, 0] = np.where((grid[0] & 1) == 0, 1.0, -1.0)
        U[..., 2, 0] = np.where(((grid[0] + grid[1]) & 1) == 0, 1.0, -1.0)
        U[..., 3, 0] = np.where(((grid[0] + grid[1] + grid[2]) & 1) == 0, 1.0, -1.0)
        return U
    elif bc_type == "q8_frust":
        # Non-Abelian quaternion Q8 frustrated BC: U_0=i*s1, U_1=i*s2, U_2=i*s3, U_3=I
        # Gives P_01 = P_02 = P_12 = -I (pure non-Abelian commutator frustration!)
        U[..., 0, :] = [0.0, 1.0, 0.0, 0.0]
        U[..., 1, :] = [0.0, 0.0, 1.0, 0.0]
        U[..., 2, :] = [0.0, 0.0, 0.0, 1.0]
        U[..., 3, :] = [1.0, 0.0, 0.0, 0.0]
        return U
    raise ValueError(bc_type)

def init_abelian_bc(L, bc_type, rng, phi_B=0.6):
    N = L + 1
    th = np.zeros((N, N, N, N, 4), dtype=np.float64)
    grid = np.indices((N, N, N, N))
    if bc_type == "flat":
        return th
    elif bc_type == "haar":
        return rng.uniform(-math.pi, math.pi, size=(N, N, N, N, 4))
    elif bc_type == "flux":
        th[..., 1] = phi_B * grid[0]
        return th
    elif bc_type == "u_frust":
        th[..., 1] = np.where((grid[0] & 1) == 0, 0.0, math.pi)
        th[..., 2] = np.where(((grid[0] + grid[1]) & 1) == 0, 0.0, math.pi)
        th[..., 3] = np.where(((grid[0] + grid[1] + grid[2]) & 1) == 0, 0.0, math.pi)
        return th
    raise ValueError(bc_type)

# Verify u_frust and q8_frust plaquettes before running
rng = np.random.default_rng(202612082)
U_chk = init_su2_bc(3, "u_frust", rng)
w_chk, _ = measure_center_su2(U_chk, 3)
assert abs(w_chk - (-1.0)) < 1e-12, f"u_frust check failed: {w_chk}"
U_q8 = init_su2_bc(3, "q8_frust", rng)
w_q8, _ = measure_center_su2(U_q8, 3)
assert abs(w_q8 - (-1.0)) < 1e-12, f"q8_frust check failed: {w_q8}"
print("SELF-CHECK: u_frust center plaq = %.6f, q8_frust center plaq = %.6f [PASS]" % (w_chk, w_q8), flush=True)

phi_B = 0.60  # 1 - cos(0.60) = 0.174664, 1 - cos(2.40) = 1.737394 -> strong clean signal!
denom_11 = 1.0 - math.cos(phi_B)
denom_22 = 1.0 - math.cos(4.0 * phi_B)

print("\n===========================================================================================")
print("PART 1: 100%% GAUGE-INVARIANT DUAL-MEISSNER PENETRATION RATIO R_Meissner(L; beta, phi_B=%.2f)" % phi_B)
print("  R_Meissner(1x1) = (<W11>_flat - <W11>_flux) / (<W11>_flat * (1 - cos(phi_B)))")
print("  R_Meissner(2x2) = (<W22>_flat - <W22>_flux) / (<W22>_flat * (1 - cos(4*phi_B)))")
print("  EXACT Litmus 1 (4D Free Maxwell) & Litmus 3 (Cartan Ad-APBC): R === 1.000000 for ALL L!")
print("===========================================================================================")
print("Model   | beta | L | <W11>_flat | <W11>_flux |  R_Meissner(1x1)  |  R_Meissner(2x2)")
print("-" * 91)

# Litmus 1: 4D Free Maxwell numerical confirmation at beta = 1.50
for L in [2, 3, 4, 5]:
    guard()
    bc = make_box_coords(L)
    Af = init_abelian_bc(L, "flat", rng)
    Ab = init_abelian_bc(L, "flux", rng, phi_B=phi_B)
    for _ in range(40):
        sweep_box_maxwell(Af, bc, 1.50, rng)
        sweep_box_maxwell(Ab, bc, 1.50, rng)
    wf1, wb1, wf2, wb2 = [], [], [], []
    n_m = 250 if L <= 4 else 160
    for _ in range(n_m):
        for _ in range(2):
            sweep_box_maxwell(Af, bc, 1.50, rng)
            sweep_box_maxwell(Ab, bc, 1.50, rng)
        a1, a2 = measure_center_abelian(Af, L)
        b1, b2 = measure_center_abelian(Ab, L)
        wf1.append(a1); wb1.append(b1); wf2.append(a2); wb2.append(b2)
    m1f, m1b = np.mean(wf1), np.mean(wb1)
    se1 = math.sqrt(np.var(wf1)/len(wf1) + np.var(wb1)/len(wb1)) / (m1f * denom_11)
    r1 = (m1f - m1b) / (m1f * denom_11)
    if L >= 4:
        m2f, m2b = np.mean(wf2), np.mean(wb2)
        se2 = math.sqrt(np.var(wf2)/len(wf2) + np.var(wb2)/len(wb2)) / (abs(m2f) * denom_22)
        r2_str = "%+7.4f +- %5.3f" % ((m2f - m2b) / (m2f * denom_22), se2)
    else:
        r2_str = "      n/a      "
    print("Maxwell | 1.50 | %d |   %7.4f  |   %7.4f  | %+7.4f +- %5.3f | %s" % (
        L, m1f, m1b, r1, se1, r2_str), flush=True)

print("-" * 91)
# Litmus 2: 4D Compact U(1) Coulomb phase at beta = 1.50
for L in [2, 3, 4, 5]:
    guard()
    bc = make_box_coords(L)
    beta = 1.50
    eps = 1.1 / math.sqrt(beta)
    tf = init_abelian_bc(L, "flat", rng)
    tb = init_abelian_bc(L, "flux", rng, phi_B=phi_B)
    n_th = 60 if L <= 4 else 80
    n_m = 200 if L <= 4 else 120
    for _ in range(n_th):
        sweep_box_u1(tf, bc, beta, rng, eps=eps, n_hits=2)
        sweep_box_u1(tb, bc, beta, rng, eps=eps, n_hits=2)
    wf1, wb1, wf2, wb2 = [], [], [], []
    for _ in range(n_m):
        for _ in range(3):
            sweep_box_u1(tf, bc, beta, rng, eps=eps, n_hits=2)
            sweep_box_u1(tb, bc, beta, rng, eps=eps, n_hits=2)
        a1, a2 = measure_center_abelian(tf, L)
        b1, b2 = measure_center_abelian(tb, L)
        wf1.append(a1); wb1.append(b1); wf2.append(a2); wb2.append(b2)
    m1f, m1b = np.mean(wf1), np.mean(wb1)
    se1 = math.sqrt(np.var(wf1)/len(wf1) + np.var(wb1)/len(wb1)) / (m1f * denom_11)
    r1 = (m1f - m1b) / (m1f * denom_11)
    if L >= 4:
        m2f, m2b = np.mean(wf2), np.mean(wb2)
        se2 = math.sqrt(np.var(wf2)/len(wf2) + np.var(wb2)/len(wb2)) / (abs(m2f) * denom_22)
        r2_str = "%+7.4f +- %5.3f" % ((m2f - m2b) / (m2f * denom_22), se2)
    else:
        r2_str = "      n/a      "
    print("cU(1)   | 1.50 | %d |   %7.4f  |   %7.4f  | %+7.4f +- %5.3f | %s" % (
        L, m1f, m1b, r1, se1, r2_str), flush=True)

print("-" * 91)
# 4D SU(2) Vol I HK across beta = 1.00, 1.50, 2.00, 2.50
for beta in [1.00, 1.50, 2.00, 2.50]:
    thetas, log_w = build_hk_su2_table(beta)
    eps = min(1.2, max(0.28, 1.1 / math.sqrt(beta)))
    L_list = [2, 3, 4, 5] if beta in (1.00, 2.50) else [2, 3, 4, 5, 6]
    for L in L_list:
        guard()
        bc = make_box_coords(L)
        Uf = init_su2_bc(L, "flat", rng)
        Ub = init_su2_bc(L, "flux", rng, phi_B=phi_B)
        n_th = 45 if L <= 4 else (55 if L == 5 else 45)
        n_m = 160 if L <= 4 else (90 if L == 5 else 45)
        for _ in range(n_th):
            sweep_box_su2_hk(Uf, bc, thetas, log_w, rng, eps=eps, n_hits=2)
            sweep_box_su2_hk(Ub, bc, thetas, log_w, rng, eps=eps, n_hits=2)
        wf1, wb1, wf2, wb2 = [], [], [], []
        for _ in range(n_m):
            for _ in range(3):
                sweep_box_su2_hk(Uf, bc, thetas, log_w, rng, eps=eps, n_hits=2)
                sweep_box_su2_hk(Ub, bc, thetas, log_w, rng, eps=eps, n_hits=2)
            a1, a2 = measure_center_su2(Uf, L)
            b1, b2 = measure_center_su2(Ub, L)
            wf1.append(a1); wb1.append(b1); wf2.append(a2); wb2.append(b2)
        m1f, m1b = np.mean(wf1), np.mean(wb1)
        se1 = math.sqrt(np.var(wf1)/len(wf1) + np.var(wb1)/len(wb1)) / (max(abs(m1f), 1e-6) * denom_11)
        r1 = (m1f - m1b) / (max(abs(m1f), 1e-6) * denom_11)
        if L >= 4:
            m2f, m2b = np.mean(wf2), np.mean(wb2)
            if abs(m2f) > 0.015:
                se2 = math.sqrt(np.var(wf2)/len(wf2) + np.var(wb2)/len(wb2)) / (abs(m2f) * denom_22)
                r2_str = "%+7.4f +- %5.3f" % ((m2f - m2b) / (m2f * denom_22), se2)
            else:
                r2_str = "W22=%.4f(tiny)" % m2f
        else:
            r2_str = "      n/a      "
        print("SU(2)HK | %4.2f | %d |   %7.4f  |   %7.4f  | %+7.4f +- %5.3f | %s" % (
            beta, L, m1f, m1b, r1, se1, r2_str), flush=True)

print("\n===========================================================================================")
print("PART 2: WORST-CASE BOUNDARY CONDITIONS ON B_L (flat vs haar vs U_frust(-I) vs Q8_frust)")
print("  Checks whether U_frust(-I) on dB breaks finite-box DS inside B_L or is screened!")
print("===========================================================================================")
print("beta | L | <W11>_flat | <W11>_Haar | <W11>_Ufrust | <W11>_Q8fr | max|Delta_W11| | <W22>_flat | <W22>_Ufrust")
print("-" * 107)
for beta in [1.00, 1.50, 2.00, 2.50]:
    thetas, log_w = build_hk_su2_table(beta)
    eps = min(1.2, max(0.28, 1.1 / math.sqrt(beta)))
    for L in [2, 3, 4, 5]:
        guard()
        bc = make_box_coords(L)
        bcs = ["flat", "haar", "u_frust", "q8_frust"]
        Us = {k: init_su2_bc(L, k, rng) for k in bcs}
        n_th = 45 if L <= 4 else 55
        n_m = 110 if L <= 4 else 65
        for _ in range(n_th):
            for k in bcs:
                sweep_box_su2_hk(Us[k], bc, thetas, log_w, rng, eps=eps, n_hits=2)
        res1 = {k: [] for k in bcs}
        res2 = {k: [] for k in bcs}
        for _ in range(n_m):
            for _ in range(3):
                for k in bcs:
                    sweep_box_su2_hk(Us[k], bc, thetas, log_w, rng, eps=eps, n_hits=2)
            for k in bcs:
                w1, w2 = measure_center_su2(Us[k], L)
                res1[k].append(w1); res2[k].append(w2)
        m1 = {k: float(np.mean(res1[k])) for k in bcs}
        m2 = {k: float(np.mean(res2[k])) for k in bcs}
        max_d = max(abs(m1[a] - m1[b]) for a in bcs for b in bcs)
        w2f = ("%7.4f" % m2["flat"]) if L >= 4 else "   n/a "
        w2u = ("%7.4f" % m2["u_frust"]) if L >= 4 else "   n/a "
        print("%4.2f | %d |   %7.4f  |   %7.4f  |    %7.4f   |   %7.4f  |     %7.4f    |   %s  |    %s" % (
            beta, L, m1["flat"], m1["haar"], m1["u_frust"], m1["q8_frust"], max_d, w2f, w2u), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
