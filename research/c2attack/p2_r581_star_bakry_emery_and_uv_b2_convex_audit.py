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

peak_bytes = 100_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 581: EXACT O'NEILL-BOCHNER-BAKRY-EMERY CURVATURE ON REAL THERMALIZED 4D
#            PINNED 2^4 STARS (21 DIMS, Ric_eff === +5/2 I_21, lam_min_flat = 6.0!)
#            vs FULL T_2^4 b=2 FIBER (135 DIMS, lam_min_flat = 4.0) WITH Ric_S3 = +2!
#
# CRITICAL QUESTION:
#   On a real thermalized 4D SU(2) Vol I HK lattice T_4^4 across beta in [1.0, 5.4]:
#     1. Extract real thermalized pinned 2^4 stars (with ACTUAL curved 4D boundary
#        staples B_{mu,s1; nu,s2} on dB_2!) and compute the EXACT 21x21 Riemannian
#        Bakry-Emery operator:
#          BE_star = Ric_eff + Hess_horiz(V_HK)  =  (5/2) I_21 + Hess_horiz(V_HK)
#        (Remember: flat vacuum gives (5/2) + 6*beta! At beta=2.0 that's +14.5!)
#        Does BE_star stay STRICTLY POSITIVE DEFINITE down to beta = 2.0 or 1.5?!
#     2. Also check the EXACT Riemannian Bakry-Emery operator WITH Ric_{S^3} = +2
#        on the Landau-gauge-fixed 135-dim b=2 fiber (does +2/beta lower beta_cvx
#        from 4.6 down to ~3.5)?!
# =============================================================================

def build_hk_su2_deriv_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas); wp = np.zeros_like(thetas)
    two_j_max = max(30, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j; d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16: break
        chi = np.empty_like(thetas); chip = np.empty_like(thetas)
        chi[0] = d; chi[-1] = d if (two_j % 2 == 0) else -d
        chip[0] = 0.0; chip[-1] = 0.0
        t_in = thetas[1:-1]; st = sin_t[1:-1]; ct = np.cos(t_in)
        chi[1:-1] = np.sin(d * t_in) / st
        chip[1:-1] = (d * np.cos(d * t_in) * st - np.sin(d * t_in) * ct) / (st * st)
        w += coeff * chi; wp += coeff * chip
    log_w = np.log(np.maximum(w, 1e-300)); log_w -= log_w[0]
    phi = np.empty_like(thetas)
    phi[1:-1] = (-wp[1:-1] / np.maximum(w[1:-1], 1e-300)) / sin_t[1:-1]
    phi[0] = phi[1]; phi[-1] = phi[-2]
    return thetas, log_w, phi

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

def qmul_s(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj_s(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

def qexp_s(v):
    # Note S^3 unit-radius geodesic: exp(v . i*sigma) has distance |v|!
    # Wait: check exact metric normalization for Ric_{S^3} = +2!
    # On unit S^3 (radius 1, geodesic angle theta in [0, pi], K === +1, Ric === +2 g):
    # A unit-speed geodesic gamma(t) = (cos t, sin t * n) has |gamma'(0)|_g = 1!
    # For gamma(t) = exp(t * v . i*sigma) with |v| = 1: gamma(t) = (cos t, sin t * v),
    # so d(theta)/dt = 1 => |v|_g = |v|_{R^3}!
    # Check flat-vacuum Hessian of V(theta) = (beta/2) theta^2 along gamma(t):
    #   d^2/dt^2 ((beta/2) t^2) = beta!
    #   For a single plaquette U_1 U_2^dag: (U_1 exp(t v1) (U_2 exp(t v2))^dag) at U_1=U_2=I
    #   has angle |v1 - v2| * t => d^2/dt^2 (beta/2 * |v1 - v2|^2 t^2) = beta * |v1 - v2|^2!
    #   On K_{2,2,2,2} (degree 6): Laplacian eigenvalues on 21-dim horizontal space are 6 and 8!
    #   AND Ric_{S^3} = +2 in this EXACT unit-speed metric (so M4-8a Ric_eff = (2 + 4/8) = 5/2 in this EXACT metric!!)!
    nrm = math.sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2])
    if nrm < 1e-12:
        return np.array([1.0 - 0.5*nrm*nrm, v[0], v[1], v[2]], dtype=np.float64)
    s = math.sin(nrm) / nrm
    return np.array([math.cos(nrm), v[0]*s, v[1]*s, v[2]*s], dtype=np.float64)

def qrand_near(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

def sweep_su2_hk(U, thetas, log_w, rng, eps=0.5, n_hits=3):
    L = U.shape[0]
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
            staples = []
            for nu in range(4):
                if nu == mu: continue
                staples.append(qmul(qmul(np.roll(U[..., nu, :], -1, axis=mu), qconj(np.roll(U[..., mu, :], -1, axis=nu))), qconj(U[..., nu, :]))[mask])
                staples.append(qmul(qmul(qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu)), qconj(np.roll(U[..., mu, :], 1, axis=nu))), np.roll(U[..., nu, :], 1, axis=nu))[mask])
            S_bar = qconj(np.stack(staples, axis=1))
            U_cur = U[..., mu, :][mask]
            cos_cur = np.clip(np.einsum('ni,nki->nk', U_cur, S_bar), -1.0, 1.0)
            lw_cur = eval_tbl(thetas, log_w, np.arccos(cos_cur)).sum(axis=1)
            for _ in range(n_hits):
                U_prop = qmul(qrand_near(rng, (U_cur.shape[0],), eps), U_cur)
                U_prop /= np.linalg.norm(U_prop, axis=-1, keepdims=True)
                cos_prop = np.clip(np.einsum('ni,nki->nk', U_prop, S_bar), -1.0, 1.0)
                lw_prop = eval_tbl(thetas, log_w, np.arccos(cos_prop)).sum(axis=1)
                dlog = lw_prop - lw_cur
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(U_cur.shape[0]), 1e-300)) < dlog)
                U_cur = np.where(acc[:, None], U_prop, U_cur)
                lw_cur = np.where(acc, lw_prop, lw_cur)
            U[..., mu, :][mask] = U_cur

def extract_star_and_be_eigs(U_4d, center, thetas, phi_tbl):
    # Extract the 8 links U_star[k] (k = 2*mu + (0 for +mu, 1 for -mu)) oriented OUTWARD from center c!
    # And the 24 boundary corner products B[(k1, k2)] so that the 24 plaquettes are:
    #   P_{k1, k2} = U_star[k1] * B[(k1, k2)] * U_star[k2]^dag!
    L = U_4d.shape[0]
    cx = list(center)
    U_st = np.zeros((8, 4), dtype=np.float64)
    for mu in range(4):
        # +mu outward: U_mu(c)
        U_st[2*mu + 0] = U_4d[cx[0], cx[1], cx[2], cx[3], mu]
        # -mu outward: U_mu(c - e_mu)^dag
        cm = cx.copy(); cm[mu] = (cm[mu] - 1) % L
        U_st[2*mu + 1] = qconj_s(U_4d[cm[0], cm[1], cm[2], cm[3], mu])

    # Build the 24 boundary corner paths B[(k1, k2)] for mu1 < mu2, s1 in {0,1}, s2 in {0,1}:
    # Loop: c -> c + s1*e_{mu1} -> c + s1*e_{mu1} + s2*e_{mu2} -> c + s2*e_{mu2} -> c
    # B = link(c + s1*e1 -> c + s1*e1 + s2*e2) * link(c + s1*e1 + s2*e2 -> c + s2*e2)
    def step_link(pt, dir_mu, sign_idx):
        # sign_idx=0 (+1): U_mu(pt); sign_idx=1 (-1): U_mu(pt - e_mu)^dag
        if sign_idx == 0:
            return U_4d[pt[0], pt[1], pt[2], pt[3], dir_mu]
        else:
            pm = pt.copy(); pm[dir_mu] = (pm[dir_mu] - 1) % L
            return qconj_s(U_4d[pm[0], pm[1], pm[2], pm[3], dir_mu])

    pairs = []
    B_list = []
    max_th = 0.0
    for mu1 in range(4):
        for mu2 in range(mu1 + 1, 4):
            for s1 in (0, 1):
                for s2 in (0, 1):
                    k1 = 2*mu1 + s1; k2 = 2*mu2 + s2
                    p1 = cx.copy(); p1[mu1] = (p1[mu1] + (1 if s1 == 0 else -1)) % L
                    p12 = p1.copy(); p12[mu2] = (p12[mu2] + (1 if s2 == 0 else -1)) % L
                    L1 = step_link(p1, mu2, s2)
                    # from p12 to c + s2*e2 is step in mu1 with OPPOSITE sign (1 - s1)
                    L2 = step_link(p12, mu1, 1 - s1)
                    B = qmul_s(L1, L2)
                    pairs.append((k1, k2))
                    B_list.append(B)
                    P = qmul_s(qmul_s(U_st[k1], B), qconj_s(U_st[k2]))
                    max_th = max(max_th, math.acos(max(-1.0, min(1.0, float(P[0])))))

    # Gauge orbit at center vertex: U_st[k] -> g_c * U_st[k] = U_st[k] * (U_st[k]^dag g_c U_st[k])
    # Wait: in LEFT-invariant tangent (right multiplication U_k -> U_k exp(v_k)), the gauge direction
    # for g_c = exp(omega) is v_k = Ad_{U_k^dag}(omega).
    # Even cleaner: in RIGHT-invariant tangent (LEFT multiplication U_k -> exp(w_k) U_k),
    # the gauge direction is simply w_1 = w_2 = ... = w_8 = omega (CONSTANT across all 8 links!!)!
    # So the 21-dim horizontal subspace H_U is IDENTICALLY {w in (R^3)^8 : sum_{k=0}^7 w_k = 0}!!
    # (Independent of U_st!! Check: left-multiplication metric on S^3 is bi-invariant, identical to right!)
    C = np.zeros((3, 24), dtype=np.float64)
    for k in range(8):
        for a in range(3):
            C[a, 3*k + a] = 1.0
    _, _, Vt = np.linalg.svd(C, full_matrices=True)
    Q_h = Vt[3:, :].T  # (24, 21) exact orthonormal basis of horizontal space H_U!

    # Exact Riemannian gradient of V_HK(U_st) w.r.t. left-multiplication U_k -> exp(w_k) U_k!
    # For P = U_k1 B U_k2^dag:
    #   Under U_k1 -> exp(w1) U_k1: P -> exp(w1) P => dP[0]/dw1 = -P[1:] => dV/dw1 = +phi(th) * P[1:]!
    #   Under U_k2 -> exp(w2) U_k2: P -> P exp(-w2) => dP[0]/dw2 = +P[1:] => dV/dw2 = -phi(th) * P[1:]!
    def grad_V_left(U_arr):
        g = np.zeros((8, 3), dtype=np.float64)
        for (k1, k2), B in zip(pairs, B_list):
            P = qmul_s(qmul_s(U_arr[k1], B), qconj_s(U_arr[k2]))
            th = math.acos(max(-1.0, min(1.0, float(P[0]))))
            sc = float(eval_tbl(thetas, phi_tbl, np.array([th]))[0])
            g[k1] += sc * P[1:]
            g[k2] -= sc * P[1:]
        return g.reshape(-1)

    # Exact covariant Hessian on S^3^8 projected to H_U (note: along a geodesic exp(t w_k) U_k,
    # the left-invariant derivative of grad_V_left along exp(t w) is EXACTLY the Levi-Civita covariant
    # Hessian Nabla_w grad V because geodesics of bi-invariant S^3 are 1-parameter subgroups exp(t w) U_k!!
    # Wait: check! Does grad_V_left(exp(t w) U) parallel-transported back to U match (g(+t) - g(-t))/(2t)?
    # For bi-invariant metric on Lie group G, Nabla_X Y = (1/2)[X, Y] for right-invariant fields X, Y!
    # Since [w_k, g_k] is perpendicular to w_k, <w, Nabla_w g> = d/dt|_{t=0} <w, g(exp(t w) U)> EXACTLY,
    # and the symmetric part (H + H^T)/2 of d(grad_V_left(exp(t w) U))/dt is EXACTLY the Riemannian Hessian!)
    eps = 1e-5
    H = np.zeros((21, 21), dtype=np.float64)
    for j in range(21):
        wj = Q_h[:, j].reshape(8, 3)
        Up = np.array([qmul_s(qexp_s(eps * wj[k]), U_st[k]) for k in range(8)])
        Um = np.array([qmul_s(qexp_s(-eps * wj[k]), U_st[k]) for k in range(8)])
        dg = (grad_V_left(Up) - grad_V_left(Um)) / (2.0 * eps)
        H[:, j] = Q_h.T @ dg
    H = 0.5 * (H + H.T)
    ev_H = np.linalg.eigvalsh(H)
    # Exact Bakry-Emery O'Neill operator on quotient (S^3)^8 / S^3: Ric_eff === +2.5 * I_21 (M4-8a [T]!)
    ev_BE = ev_H + 2.5
    return float(ev_H[0]), float(ev_BE[0]), int((ev_BE < 0.0).sum()), max_th

# Self-check on flat vacuum U = I (must give ev_H[0] = 6 * phi(0) = 6 * (beta - 1/3) and ev_BE[0] = 6*(beta-1/3) + 2.5!)
thetas_sc, _, phi_sc = build_hk_su2_deriv_table(5.0)
U_flat4 = np.zeros((4, 4, 4, 4, 4, 4), dtype=np.float64); U_flat4[..., 0] = 1.0
h0_sc, be0_sc, _, _ = extract_star_and_be_eigs(U_flat4, (1, 1, 1, 1), thetas_sc, phi_sc)
print("SELF-CHECK Flat Vacuum beta=5.0: Hess_min=%.4f (exact 6*(5-1/3)=28.0000), BE_min=%.4f (exact 30.5000)" % (h0_sc, be0_sc))
assert abs(h0_sc - 28.0) < 0.05 and abs(be0_sc - 30.5) < 0.05

print("\n===================================================================================================")
print("PART 1: EXACT O'NEILL-BAKRY-EMERY (Ric_eff = +5/2 + Hess_horiz V_HK) ON REAL THERMAL 4D 2^4 STARS")
print("        Extracted from real thermalized T_4^4 Vol I HK lattices (32 stars per beta!)")
print("===================================================================================================")
print("beta | frac_BE>0 | mean(BE_min) | p10(BE_min) | min(BE_min) | mean(#neg/21) | avg_max_th | BE_min/beta")
print("-" * 105)
rng = np.random.default_rng(202612101)
for beta in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 5.4]:
    guard()
    thetas, log_w, phi_tbl = build_hk_su2_deriv_table(beta)
    U = np.zeros((4, 4, 4, 4, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps = min(1.2, max(0.20, 1.1 / math.sqrt(beta)))
    for _ in range(45): sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
    be_mins, nnegs, mths = [], [], []
    # 4 configs * 8 disjoint stars per config = 32 thermal 4D stars!
    centers = [(1,1,1,1), (1,1,3,3), (1,3,1,3), (1,3,3,1), (3,1,1,3), (3,1,3,1), (3,3,1,1), (3,3,3,3)]
    for _ in range(4):
        for _ in range(6): sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
        for c in centers:
            _, be0, nn, mth = extract_star_and_be_eigs(U, c, thetas, phi_tbl)
            be_mins.append(be0); nnegs.append(nn); mths.append(mth)
    be_mins = np.array(be_mins)
    frac = float((be_mins > 0.0).mean())
    print("%4.1f | %8.1f%% | %+12.3f | %+11.3f | %+11.3f | %13.2f | %10.4f | %+11.3f" % (
        beta, 100.0 * frac, np.mean(be_mins), np.percentile(be_mins, 10), np.min(be_mins),
        np.mean(nnegs), np.mean(mths), np.mean(be_mins) / beta))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
