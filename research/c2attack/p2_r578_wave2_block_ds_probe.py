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
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# TEST B: EXACT FINITE-BOX BOUNDARY-TO-CENTER SENSITIVITY (BLOCK DS)
#   Box B_L = {0, ..., L}^4 with FIXED boundary links U_{dB}:
#   Compare coherent magnetic flux B_ext imposed on dB (constant Abelian
#   magnetic field F_{01} = phi_B on dB, so in Free Maxwell <F_{01}(center)>
#   is IDENTICALLY phi_B => ratio R(L) = <F_01(center)>/phi_B === 1.0000 for ALL L!)
#   against:
#     1. 4D Free Maxwell (exact R(L) === 1.0000)
#     2. 4D Compact U(1) Coulomb phase beta = 1.50 (R(L) stays O(1)!)
#     3. 4D SU(2) Vol I HK at beta = 1.00, 1.50, 2.00, 2.50:
#        - Does coherent flux penetration R(L) decay exponentially to 0?!
#        - What about FLAT (U_dB = I) vs RANDOM (U_dB = Haar) vs FRUSTRATED
#          (U_dB = U_frust) boundary difference at the center plaquette
#          Delta_P(L) = <P_center>_{flat} - <P_center>_{Haar}?
# =============================================================================

def build_hk_su2_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    two_j_max = max(30, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j
        d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16:
            break
        chi = np.empty_like(thetas)
        chi[0] = d
        chi[-1] = d if (two_j % 2 == 0) else -d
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

def make_box_masks(L):
    # Box sites are 0..L (shape (L+1, L+1, L+1, L+1)).
    # Link (x, mu) exists for x[mu] in 0..L-1 and x[nu] in 0..L for nu != mu.
    # A link (x, mu) is INTERIOR (dynamical) iff for ALL nu != mu, 1 <= x[nu] <= L-1!
    # (If x[nu] == 0 or L for any nu != mu, the link lies on the 3D boundary dB and is FROZEN!)
    # Note: every interior link has ALL 6 staples well-defined inside [0..L]^4!
    N = L + 1
    masks = []
    grid = np.indices((N, N, N, N))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for mu in range(4):
        m = (grid[mu] < L)
        for nu in range(4):
            if nu != mu:
                m = m & (grid[nu] >= 1) & (grid[nu] <= L - 1)
        masks.append((m & (par == 0), m & (par == 1)))
    return masks

def sweep_box_su2_hk(U, masks, thetas, log_w, rng, eps=0.5, n_hits=3):
    # U has shape (L+1, L+1, L+1, L+1, 4, 4)
    # Only updates strictly interior links where all 6 staples lie inside [0..L]^4
    for mu in range(4):
        for mask in masks[mu]:
            coords = np.argwhere(mask)
            if coords.shape[0] == 0:
                continue
            x0, x1, x2, x3 = coords[:, 0], coords[:, 1], coords[:, 2], coords[:, 3]
            staples = []
            for nu in range(4):
                if nu == mu:
                    continue
                # forward: U_nu(x+mu) * U_mu(x+nu)^dag * U_nu(x)^dag
                c_pmu = coords.copy(); c_pmu[:, mu] += 1
                c_pnu = coords.copy(); c_pnu[:, nu] += 1
                a = U[c_pmu[:,0], c_pmu[:,1], c_pmu[:,2], c_pmu[:,3], nu]
                b = qconj(U[c_pnu[:,0], c_pnu[:,1], c_pnu[:,2], c_pnu[:,3], mu])
                c = qconj(U[x0, x1, x2, x3, nu])
                staples.append(qmul(qmul(a, b), c))
                # backward: U_nu(x+mu-nu)^dag * U_mu(x-nu)^dag * U_nu(x-nu)
                c_mnu = coords.copy(); c_mnu[:, nu] -= 1
                c_pm  = c_mnu.copy(); c_pm[:, mu] += 1
                a2 = qconj(U[c_pm[:,0], c_pm[:,1], c_pm[:,2], c_pm[:,3], nu])
                b2 = qconj(U[c_mnu[:,0], c_mnu[:,1], c_mnu[:,2], c_mnu[:,3], mu])
                c2 = U[c_mnu[:,0], c_mnu[:,1], c_mnu[:,2], c_mnu[:,3], nu]
                staples.append(qmul(qmul(a2, b2), c2))
            S_bar = qconj(np.stack(staples, axis=1))  # (K, 6, 4)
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

def sweep_box_u1(th, masks, beta, rng, eps=0.6, n_hits=3):
    for mu in range(4):
        for mask in masks[mu]:
            coords = np.argwhere(mask)
            if coords.shape[0] == 0:
                continue
            x0, x1, x2, x3 = coords[:, 0], coords[:, 1], coords[:, 2], coords[:, 3]
            re_s = np.zeros(coords.shape[0], dtype=np.float64)
            im_s = np.zeros(coords.shape[0], dtype=np.float64)
            for nu in range(4):
                if nu == mu:
                    continue
                c_pmu = coords.copy(); c_pmu[:, mu] += 1
                c_pnu = coords.copy(); c_pnu[:, nu] += 1
                ang_f = (th[c_pmu[:,0], c_pmu[:,1], c_pmu[:,2], c_pmu[:,3], nu]
                         - th[c_pnu[:,0], c_pnu[:,1], c_pnu[:,2], c_pnu[:,3], mu]
                         - th[x0, x1, x2, x3, nu])
                c_mnu = coords.copy(); c_mnu[:, nu] -= 1
                c_pm  = c_mnu.copy(); c_pm[:, mu] += 1
                ang_b = (-th[c_pm[:,0], c_pm[:,1], c_pm[:,2], c_pm[:,3], nu]
                         - th[c_mnu[:,0], c_mnu[:,1], c_mnu[:,2], c_mnu[:,3], mu]
                         + th[c_mnu[:,0], c_mnu[:,1], c_mnu[:,2], c_mnu[:,3], nu])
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

def center_plaq_su2(U, L):
    # Average over central 2x2x2x2 plaquettes (or center plaquette) for low variance!
    # Specifically, take (0,1) plaquette at center c = L//2 (and average over c-1..c if even)
    c = L // 2
    # Single center plaquette at (c-1, c-1, c, c) in (0,1) plane — maximally far from dB!
    p0 = c - 1 if L >= 2 else 0
    U1 = U[p0, p0, c, c, 0]
    U2 = U[p0 + 1, p0, c, c, 1]
    U3 = U[p0, p0 + 1, c, c, 0]
    U4 = U[p0, p0, c, c, 1]
    P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
    return float(P[0]), float(P[3])  # cos(theta), sin(theta)*n_z (Abelian flux along sigma_3!)

def center_plaq_u1(th, L):
    c = L // 2
    p0 = c - 1 if L >= 2 else 0
    ang = (th[p0, p0, c, c, 0] + th[p0 + 1, p0, c, c, 1]
           - th[p0, p0 + 1, c, c, 0] - th[p0, p0, c, c, 1])
    return math.cos(ang), math.sin(ang)

def init_box_su2_bc(L, bc_type, rng, phi_B=0.5):
    N = L + 1
    U = np.zeros((N, N, N, N, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    if bc_type == "flat":
        return U
    elif bc_type == "haar":
        return qrand_haar(rng, (N, N, N, N, 4))
    elif bc_type == "flux":
        # Landau gauge constant magnetic field F_{01} = phi_B along sigma_3:
        #   A_1(x) = phi_B * x_0 => U_1(x) = exp(i * phi_B * x_0 * sigma_3) = (cos(phi_B*x_0), 0, 0, sin(phi_B*x_0))
        # Every (0,1) plaquette has U_p = exp(i * phi_B * sigma_3), all other plaquettes = I!
        grid = np.indices((N, N, N, N))
        ang = phi_B * grid[0]
        U[..., 1, 0] = np.cos(ang)
        U[..., 1, 3] = np.sin(ang)
        return U
    raise ValueError(bc_type)

def init_box_u1_bc(L, bc_type, rng, phi_B=0.5):
    N = L + 1
    th = np.zeros((N, N, N, N, 4), dtype=np.float64)
    if bc_type == "flat":
        return th
    elif bc_type == "haar":
        return rng.uniform(-math.pi, math.pi, size=(N, N, N, N, 4))
    elif bc_type == "flux":
        grid = np.indices((N, N, N, N))
        th[..., 1] = ((phi_B * grid[0]) + math.pi) % (2.0 * math.pi) - math.pi
        return th
    raise ValueError(bc_type)

rng = np.random.default_rng(202612081)
phi_B = 0.45  # sin(phi_B) = 0.43497 -> clean signal with small nonlinearity!
sin_phi = math.sin(phi_B)

print("\n===============================================================================")
print("TEST B1: FINITE-BOX BOUNDARY-TO-CENTER SENSITIVITY (FLAT vs HAAR & FLUX PENETRATION)")
print("  B_L = [0, L]^4, center plaq at distance L/2 from dB.")
print("  1. Delta_BC(L) = <cos(theta_P0)>_flat - <cos(theta_P0)>_Haar (disorder penetration)")
print("  2. Flux_ratio(L) = <sin(theta_P0)*n_z>_flux / sin(phi_B)  (Free Maxwell === 1.000)")
print("===============================================================================")
print("Model | beta |  L | <P0>_flat | <P0>_Haar |  Delta_BC(L)  |  Flux_ratio(L)")
print("-" * 86)

# 1. Compact U(1) Coulomb phase (Litmus 2: beta = 1.50)
for L in [2, 3, 4, 5]:
    guard()
    masks = make_box_masks(L)
    beta = 1.50
    eps = 1.1 / math.sqrt(beta)
    n_th = 60 if L <= 4 else 80
    n_m = 120 if L <= 4 else 90
    th_f = init_box_u1_bc(L, "flat", rng)
    th_h = init_box_u1_bc(L, "haar", rng)
    th_b = init_box_u1_bc(L, "flux", rng, phi_B=phi_B)
    for _ in range(n_th):
        sweep_box_u1(th_f, masks, beta, rng, eps=eps, n_hits=2)
        sweep_box_u1(th_h, masks, beta, rng, eps=eps, n_hits=2)
        sweep_box_u1(th_b, masks, beta, rng, eps=eps, n_hits=2)
    pf, ph, sb = [], [], []
    for _ in range(n_m):
        for _ in range(3):
            sweep_box_u1(th_f, masks, beta, rng, eps=eps, n_hits=2)
            sweep_box_u1(th_h, masks, beta, rng, eps=eps, n_hits=2)
            sweep_box_u1(th_b, masks, beta, rng, eps=eps, n_hits=2)
        pf.append(center_plaq_u1(th_f, L)[0])
        ph.append(center_plaq_u1(th_h, L)[0])
        sb.append(center_plaq_u1(th_b, L)[1])
    mf, mh, ms = np.mean(pf), np.mean(ph), np.mean(sb)
    se_d = math.sqrt(np.var(pf)/len(pf) + np.var(ph)/len(ph))
    se_s = math.sqrt(np.var(sb)/len(sb)) / sin_phi
    print("cU(1) | 1.50 | %2d |  %7.4f  |  %7.4f  | %+7.4f+-%5.3f | %+7.4f+-%5.3f" % (
        L, mf, mh, mf - mh, se_d, ms / sin_phi, se_s))

print("-" * 86)
# 2. 4D SU(2) Vol I HK across deep crossover beta = 1.00, 1.50, 2.00, 2.50
for beta in [1.00, 1.50, 2.00, 2.50]:
    thetas, log_w = build_hk_su2_table(beta)
    eps = min(1.2, max(0.28, 1.1 / math.sqrt(beta)))
    for L in [2, 3, 4, 5]:
        guard()
        masks = make_box_masks(L)
        n_th = 50 if L <= 4 else 65
        n_m = 100 if L <= 4 else 70
        U_f = init_box_su2_bc(L, "flat", rng)
        U_h = init_box_su2_bc(L, "haar", rng)
        U_b = init_box_su2_bc(L, "flux", rng, phi_B=phi_B)
        for _ in range(n_th):
            sweep_box_su2_hk(U_f, masks, thetas, log_w, rng, eps=eps, n_hits=2)
            sweep_box_su2_hk(U_h, masks, thetas, log_w, rng, eps=eps, n_hits=2)
            sweep_box_su2_hk(U_b, masks, thetas, log_w, rng, eps=eps, n_hits=2)
        pf, ph, sb = [], [], []
        for _ in range(n_m):
            for _ in range(3):
                sweep_box_su2_hk(U_f, masks, thetas, log_w, rng, eps=eps, n_hits=2)
                sweep_box_su2_hk(U_h, masks, thetas, log_w, rng, eps=eps, n_hits=2)
                sweep_box_su2_hk(U_b, masks, thetas, log_w, rng, eps=eps, n_hits=2)
            pf.append(center_plaq_su2(U_f, L)[0])
            ph.append(center_plaq_su2(U_h, L)[0])
            sb.append(center_plaq_su2(U_b, L)[1])
        mf, mh, ms = np.mean(pf), np.mean(ph), np.mean(sb)
        se_d = math.sqrt(np.var(pf)/len(pf) + np.var(ph)/len(ph))
        se_s = math.sqrt(np.var(sb)/len(sb)) / sin_phi
        print("SU(2) | %4.2f | %2d |  %7.4f  |  %7.4f  | %+7.4f+-%5.3f | %+7.4f+-%5.3f" % (
            beta, L, mf, mh, mf - mh, se_d, ms / sin_phi, se_s))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
