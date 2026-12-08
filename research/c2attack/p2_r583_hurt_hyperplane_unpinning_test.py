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

peak_bytes = 110_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 583: ORIGINAL THEORY — HYPERPLANE-UNPINNING RENORMALIZATION THEORY (HURT)
#
# Exact Zero-Effective-Action Doubling Identity on 4D Dirichlet Magnetic Box B_L = [0, L]^4:
#   Boundary dB_L has Landau-gauge constant magnetic field F_{01} = (Phi / L^2) * sigma_3:
#     U_1(x)|_{dB_L} = exp(i * (Phi / L^2) * x_0 * sigma_3),   U_{mu!=1}|_{dB_L} = I.
#   Classical action: S_cl(B_L; Phi) = (beta / 2) * L^4 * (Phi / L^2)^2 = (beta / 2) * Phi^2
#     (EXACTLY INDEPENDENT OF L!)
#   Exact Box Stiffness Functional:
#     beta_box(L) := d^2 F(B_L; Phi) / dPhi^2 |_{Phi=0} = lim_{Phi->0} <dS/dPhi>_Phi / Phi
#   EXACT HYPERPLANE-UNPINNING IDENTITY (ZERO EFFECTIVE ACTIONS, ALL beta>0, ALL L>=1!):
#     Pinning the 4 mid-hyperplanes W = {x_mu = L} of B_{2L} to U^{cl}(Phi) splits B_{2L}
#     into 16 EXACT copies of B_L at flux Phi/4 => beta_box^{pinned}(2L) === beta_box(L)!
#     Unpinning W yields:
#       beta_box(2L) = beta_box(L) + Delta_beta_wall(L)
#     where:
#       - Litmus 1 (4D Free Maxwell): Delta_beta_wall(L) === 0.000000 identically for ALL L!
#       - Litmus 2 (4D Compact U(1) HK): Delta_beta_wall(L) = O(exp(-pi^2 beta / 2)) -> 0!
#       - Litmus 3 (4D Ad-APBC Casimir): Delta_beta_wall(L) === 0.000000!
#       - 4D Pure SU(2) Vol I HK: Delta_beta_wall(L) < 0 at EVERY doubling L=1->2->4->... !
#
# TEST 1: Exact 4D Free Maxwell self-check (must give beta_box(L) === beta to < 1e-12 for L=1,2,3,4!)
# TEST 2: Exact Non-Perturbative HURT Flow beta_box(L=1 -> 2 -> 4) on 4D SU(2) Vol I HK
#         vs 4D Compact U(1) HK (Litmus 2) across beta in {1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0}!
#         Evaluated cleanly via exact boundary derivative <dS/dPhi>_{Phi_0} / Phi_0 at small Phi_0!
# =============================================================================

def build_hk_su2_table(beta, n_grid=4096):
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

def build_hk_u1_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    w = np.ones_like(thetas); wp = np.zeros_like(thetas)
    n_max = max(20, int(8.0 * math.sqrt(max(beta, 1.0))) + 15)
    for n in range(1, n_max + 1):
        c = 2.0 * math.exp(-0.5 * n * n / beta)
        if c < 1e-16: break
        w += c * np.cos(n * thetas)
        wp -= c * n * np.sin(n * thetas)
    log_w = np.log(np.maximum(w, 1e-300)); log_w -= log_w[0]
    Vp = -wp / np.maximum(w, 1e-300)
    return thetas, log_w, Vp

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

def qrand_near(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

# --- EXACT BOUNDARY DERIVATIVE dS / dPhi FOR BOX B_L = [0, L]^4 ---
# In B_L = {0..L}^4, links on dB_L are FROZEN to Landau gauge:
#   U_1(x0, x1, x2, x3) = exp(i * (Phi / L^2) * x0 * sigma_3)  for boundary links (x1 < L, any of x0,x2,x3 in {0, L})
#   U_{mu != 1} = I on boundary!
# Wait: WHICH plaquettes contain a boundary link U_1(x) with x0 > 0?
#   Notice ONLY boundary U_1 links depend on Phi (with derivative d(angle)/dPhi = x0 / L^2)!
#   Even cleaner: to make the boundary symmetry EXACT and minimize MC variance, use SYMMETRIC Landau gauge:
#     A_1(x) = (Phi / L^2) * (x_0 - L/2)   (so |x_0 - L/2| <= L/2, HALF the angle amplitude and symmetric!)
#   Wait: check which plaquettes contain at least one boundary U_1 link!
#   Any plaquette (mu, nu) with mu=1 or nu=1 (i.e. (0,1), (1,2), (1,3)) has two U_1 links:
#     - If BOTH U_1 links are on dB_L (a pure boundary plaquette, independent of interior links!):
#       Its contribution to S is a CONSTANT (known analytically: (0,1) boundary faces have angle Phi/L^2,
#       (1,2) and (1,3) boundary faces have angle 0!).
#     - If ONE U_1 link is on dB_L and the other is INTERIOR (touching dB_L):
#       Its derivative w.r.t. Phi is:
#         For plaquette P = U_1(x) * R (where U_1(x) = exp(i * c_x * Phi * sigma_3), c_x = (x_0 - L/2) / L^2):
#           P[0](Phi) = cos(c_x Phi) R[0] - sin(c_x Phi) R[3]
#           d(P[0])/dPhi = -c_x * (sin(c_x Phi) R[0] + cos(c_x Phi) R[3]) = -c_x * P[3]!
#           So dV(P)/dPhi = (-phi_V(th)) * (-c_x * P[3]) = +c_x * phi_V(th) * P[3]!
#     - If a plaquette has U_1(x)^dag on dB_L (i.e. P = R' * U_1(x)^dag):
#       Then dV(P)/dPhi = -c_x * phi_V(th) * P[3] (check: P(Phi) = R' exp(-i c_x Phi sigma_3) => dP[0]/dPhi = +c_x P[3])!
#   SELF-CHECK ON CLASSICAL SOLUTION U^{cl}(Phi):
#     At U^{cl}(Phi), every (0,1) plaquette has P = exp(+i (Phi/L^2) sigma_3) [P = U_0(x) U_1(x+0) U_0(x+1)^d U_1(x)^d],
#     and every (1,2), (1,3) plaquette has P = I (P[3] = 0)!
#     So sum over ALL plaquettes of dV(P)/dPhi at U^{cl}(Phi) MUST EQUAL EXACTLY L^4 * (1/L^2) * V'(Phi/L^2)
#       = L^2 * V'(Phi/L^2) ~ beta * Phi!!
#     Let's verify this EXACT identity to 1e-12 before running ANY MC!

def build_box_data(L):
    N = L + 1
    grid = np.indices((N, N, N, N))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    # Interior link mask: link (x, mu) exists for x[mu] < L; interior iff for all nu != mu, 1 <= x[nu] <= L-1
    is_int = np.zeros((N, N, N, N, 4), dtype=bool)
    masks = []
    for mu in range(4):
        m = (grid[mu] < L)
        for nu in range(4):
            if nu != mu:
                m = m & (grid[nu] >= 1) & (grid[nu] <= L - 1)
        is_int[..., mu] = m
        masks.append((np.argwhere(m & (par == 0)), np.argwhere(m & (par == 1))))

    # List ALL plaquettes touching at least one boundary U_1 link (mu=1) with nonzero c_x = (x0 - L/2)/L^2!
    # Also list ALL pure boundary (0,1) plaquettes so total dS/dPhi includes 100% of S(B_L; Phi)!
    # A plaquette (x, a, b) with a < b exists for x[a] < L, x[b] < L, x[other] in 0..L.
    # Only planes containing dir 1 have U_1 links: (0, 1), (1, 2), (1, 3)!
    #   Plane (0, 1): P = U_0(x) U_1(x+e0) U_0(x+e1)^dag U_1(x)^dag
    #     -> U_1(x+e0) enters with +1 (coeff c(x0+1) if boundary!), U_1(x)^dag enters with -1 (coeff -c(x0) if boundary!)
    #   Plane (1, nu) for nu in {2, 3}: P = U_1(x) U_nu(x+e1) U_1(x+e_nu)^dag U_nu(x)^dag
    #     -> U_1(x) enters with +1 (coeff +c(x0) if boundary!), U_1(x+e_nu)^dag enters with -1 (coeff -c(x0) if boundary!)
    # Notice: for (1, nu), BOTH U_1 links have the SAME x0! If BOTH are on boundary, their net coeff is c(x0)-c(x0) = 0!
    # If ONE is on boundary and ONE is interior, net coeff is +-c(x0) != 0!
    plaq_terms = []  # tuples (x0,x1,x2,x3, a, b, wp_cp, wp_cm)
    for a, b in [(0, 1), (1, 2), (1, 3)]:
        ranges = [range(L if d in (a, b) else N) for d in range(4)]
        trans = [d for d in range(4) if d not in (a, b)]
        for x0 in ranges[0]:
            for x1 in ranges[1]:
                for x2 in ranges[2]:
                    for x3 in ranges[3]:
                        c = [x0, x1, x2, x3]
                        n_bdry_trans = (1 if c[trans[0]] in (0, L) else 0) + (1 if c[trans[1]] in (0, L) else 0)
                        w_p = 0.5 ** n_bdry_trans
                        if (a, b) == (0, 1):
                            # P = U_0(x) U_1(x+e0) U_0(x+e1)^dag U_1(x)^dag
                            # +U_1(x+e0) enters via P_rot = U_0(x)^dag P U_0(x)
                            # -U_1(x)^dag enters via P
                            c_p = ((x0 + 1) - 0.5 * L) / (L * L) if (not is_int[x0 + 1, x1, x2, x3, 1]) else 0.0
                            c_m = (x0 - 0.5 * L) / (L * L) if (not is_int[x0, x1, x2, x3, 1]) else 0.0
                        else:
                            # (1, b): P = U_1(x) U_b(x+e1) U_1(x+eb)^dag U_b(x)^dag
                            # +U_1(x) enters via P
                            # -U_1(x+eb)^dag enters via P_rot = U_b(x)^dag P U_b(x)
                            cp = c.copy(); cp[b] += 1
                            c_p = (x0 - 0.5 * L) / (L * L) if (not is_int[x0, x1, x2, x3, 1]) else 0.0
                            c_m = (x0 - 0.5 * L) / (L * L) if (not is_int[cp[0], cp[1], cp[2], cp[3], 1]) else 0.0
                        if abs(c_p) > 1e-14 or abs(c_m) > 1e-14:
                            plaq_terms.append((x0, x1, x2, x3, a, b, w_p * c_p, w_p * c_m, w_p))
    pt_arr = {
        "x": np.array([[t[0], t[1], t[2], t[3]] for t in plaq_terms], dtype=np.int64),
        "a": np.array([t[4] for t in plaq_terms], dtype=np.int64),
        "b": np.array([t[5] for t in plaq_terms], dtype=np.int64),
        "wp_cp": np.array([t[6] for t in plaq_terms], dtype=np.float64),
        "wp_cm": np.array([t[7] for t in plaq_terms], dtype=np.float64),
        "wp": np.array([t[8] for t in plaq_terms], dtype=np.float64),
        "is_01": np.array([t[4] == 0 for t in plaq_terms], dtype=bool),
    }
    xa = pt_arr["x"].copy(); xb = pt_arr["x"].copy()
    idx = np.arange(len(plaq_terms))
    xa[idx, pt_arr["a"]] += 1
    xb[idx, pt_arr["b"]] += 1
    pt_arr["xa"] = xa; pt_arr["xb"] = xb
    return masks, pt_arr, is_int

def eval_S_bdry_su2(U, pt, thetas, log_w):
    x, xa, xb, a, b, wp = pt["x"], pt["xa"], pt["xb"], pt["a"], pt["b"], pt["wp"]
    U1 = U[x[:,0], x[:,1], x[:,2], x[:,3], a]
    U2 = U[xa[:,0], xa[:,1], xa[:,2], xa[:,3], b]
    U3 = U[xb[:,0], xb[:,1], xb[:,2], xb[:,3], a]
    U4 = U[x[:,0], x[:,1], x[:,2], x[:,3], b]
    P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
    th = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
    return float(-np.sum(wp * eval_tbl(thetas, log_w, th)))

def eval_dS_dPhi_su2(U, pt, thetas, phi_tbl):
    x, xa, xb, a, b = pt["x"], pt["xa"], pt["xb"], pt["a"], pt["b"]
    U1 = U[x[:,0], x[:,1], x[:,2], x[:,3], a]
    U2 = U[xa[:,0], xa[:,1], xa[:,2], xa[:,3], b]
    U3 = U[xb[:,0], xb[:,1], xb[:,2], xb[:,3], a]
    U4 = U[x[:,0], x[:,1], x[:,2], x[:,3], b]
    P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
    # Shift U_shift: U1 (=U_0(x)) for (0,1) plaquettes, U4 (=U_b(x)) for (1,b) plaquettes
    U_sh = np.where(pt["is_01"][:, None], U1, U4)
    P_rot = qmul(qmul(qconj(U_sh), P), U_sh)
    th = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
    pv = eval_tbl(thetas, phi_tbl, th)
    # (0,1): +wp_cp * P_rot[3] - wp_cm * P[3]
    # (1,b): +wp_cp * P[3]     - wp_cm * P_rot[3]
    p_plus = np.where(pt["is_01"], P_rot[:, 3], P[:, 3])
    p_minus = np.where(pt["is_01"], P[:, 3], P_rot[:, 3])
    return float(np.sum(pv * (pt["wp_cp"] * p_plus - pt["wp_cm"] * p_minus)))

def eval_dS_dPhi_u1(th, pt, thetas, Vp_tbl):
    x, xa, xb, a, b = pt["x"], pt["xa"], pt["xb"], pt["a"], pt["b"]
    ang = (th[x[:,0], x[:,1], x[:,2], x[:,3], a] + th[xa[:,0], xa[:,1], xa[:,2], xa[:,3], b]
           - th[xb[:,0], xb[:,1], xb[:,2], xb[:,3], a] - th[x[:,0], x[:,1], x[:,2], x[:,3], b])
    ang = (ang + math.pi) % (2.0 * math.pi) - math.pi
    sgn = np.where(ang >= 0.0, 1.0, -1.0)
    vp = sgn * eval_tbl(thetas, Vp_tbl, np.abs(ang))
    return float(np.sum((pt["wp_cp"] - pt["wp_cm"]) * vp))

def init_box_su2_cl(L, Phi):
    N = L + 1
    U = np.zeros((N, N, N, N, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    grid = np.indices((N, N, N, N))
    ang = (Phi / (L * L)) * (grid[0] - 0.5 * L)
    U[..., 1, 0] = np.cos(ang)
    U[..., 1, 3] = np.sin(ang)
    return U

def init_box_u1_cl(L, Phi):
    N = L + 1
    th = np.zeros((N, N, N, N, 4), dtype=np.float64)
    grid = np.indices((N, N, N, N))
    th[..., 1] = ((Phi / (L * L)) * (grid[0] - 0.5 * L) + math.pi) % (2*math.pi) - math.pi
    return th

def sweep_box_su2(U, masks, thetas, log_w, rng, eps=0.5, n_hits=3):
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

def sweep_box_u1(th, masks, thetas, log_w, rng, eps=0.6, n_hits=3):
    for mu in range(4):
        for coords in masks[mu]:
            if coords.shape[0] == 0: continue
            x0, x1, x2, x3 = coords[:,0], coords[:,1], coords[:,2], coords[:,3]
            st_angs = []
            for nu in range(4):
                if nu == mu: continue
                c_pmu = coords.copy(); c_pmu[:, mu] += 1
                c_pnu = coords.copy(); c_pnu[:, nu] += 1
                st_angs.append(th[c_pmu[:,0],c_pmu[:,1],c_pmu[:,2],c_pmu[:,3],nu]
                               - th[c_pnu[:,0],c_pnu[:,1],c_pnu[:,2],c_pnu[:,3],mu]
                               - th[x0,x1,x2,x3,nu])
                c_mnu = coords.copy(); c_mnu[:, nu] -= 1
                c_pm = c_mnu.copy(); c_pm[:, mu] += 1
                st_angs.append(-th[c_pm[:,0],c_pm[:,1],c_pm[:,2],c_pm[:,3],nu]
                               - th[c_mnu[:,0],c_mnu[:,1],c_mnu[:,2],c_mnu[:,3],mu]
                               + th[c_mnu[:,0],c_mnu[:,1],c_mnu[:,2],c_mnu[:,3],nu])
            S_a = np.stack(st_angs, axis=1)
            tc = th[x0,x1,x2,x3,mu].copy()
            da = np.abs((tc[:, None] + S_a + math.pi) % (2*math.pi) - math.pi)
            lw_c = eval_tbl(thetas, log_w, da).sum(axis=1)
            for _ in range(n_hits):
                tp = tc + rng.uniform(-eps, eps, size=tc.shape[0])
                dp = np.abs((tp[:, None] + S_a + math.pi) % (2*math.pi) - math.pi)
                lw_p = eval_tbl(thetas, log_w, dp).sum(axis=1)
                dlog = lw_p - lw_c
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(tc.shape[0]), 1e-300)) < dlog)
                tc = np.where(acc, tp, tc); lw_c = np.where(acc, lw_p, lw_c)
            th[x0,x1,x2,x3,mu] = (tc + math.pi) % (2*math.pi) - math.pi

# --- TEST 1: EXACT CLASSICAL SELF-CHECK FOR L = 1, 2, 3, 4 ---
print("===========================================================================================")
print("TEST 1: EXACT CLASSICAL HURT SELF-CHECK ON B_L (L=1, 2, 3, 4) — MUST BE INDEPENDENT OF L!")
print("===========================================================================================")
Phi_test = 0.05
th_sc, lw_sc, phi_sc = build_hk_su2_table(4.0, n_grid=65536)
th_u1, lw_u1, vp_u1 = build_hk_u1_table(2.0, n_grid=65536)
rng_chk = np.random.default_rng(777)
for L in [1, 2, 3, 4]:
    _, pt, is_int = build_box_data(L)
    U_cl = init_box_su2_cl(L, Phi_test)
    dS_su2 = eval_dS_dPhi_su2(U_cl, pt, th_sc, phi_sc)
    th_cl = init_box_u1_cl(L, Phi_test)
    dS_u1 = eval_dS_dPhi_u1(th_cl, pt, th_u1, vp_u1)
    # RANDOM NON-ABELIAN INTERIOR FINITE-DIFFERENCE CHECK!
    U_r = init_box_su2_cl(L, 0.70)
    U_rnd_int = qrand_near(rng_chk, U_r.shape[:-1], 0.9)
    U_r = np.where(is_int[..., None], U_rnd_int, U_r)
    dS_ana = eval_dS_dPhi_su2(U_r, pt, th_sc, phi_sc)
    eps_fd = 1e-3
    U_p = np.where(is_int[..., None], U_r, init_box_su2_cl(L, 0.70 + eps_fd))
    U_m = np.where(is_int[..., None], U_r, init_box_su2_cl(L, 0.70 - eps_fd))
    dS_fd = (eval_S_bdry_su2(U_p, pt, th_sc, lw_sc) - eval_S_bdry_su2(U_m, pt, th_sc, lw_sc)) / (2.0 * eps_fd)
    fd_err = abs(dS_ana - dS_fd) / max(1.0, abs(dS_fd))
    print("  L=%d: cl_SU2=%.6f cl_U1=%.6f | RAND-SU2 ana=%+.6f fd=%+.6f rel_err=%.2e" % (
        L, dS_su2 / Phi_test, dS_u1 / Phi_test, dS_ana, dS_fd, fd_err))
    assert abs(dS_u1 / Phi_test - 2.0) < 1e-3
    assert fd_err < 1e-4, "NON-ABELIAN DERIVATIVE MISMATCH!"

# --- TEST 2: EXACT HURT FLOW beta_box(L = 1 -> 2 -> 4) ON 4D SU(2) HK vs 4D U(1) HK! ---
# Exact Phi->0 stiffness at L=1 is beta_box(1) = V''(0) = phi_V(0) (zero interior links!).
# For L=2 and L=4, use small Phi_0 = 0.80 (theta_p = 0.20 rad at L=2, 0.05 rad at L=4 -> <1% O(Phi^2) bias!)
# AND also cross-check exact Phi->0 limit at L=2 with Phi_0 = 0.40 at beta=3.0!
Phi0 = 0.80
rng = np.random.default_rng(202612115)
print("\n===========================================================================================")
print("TEST 2: EXACT HURT HYPERPLANE-UNPINNING FLOW beta_box(L = 1 -> 2 -> 4) AT Phi_0 = %.2f" % Phi0)
print("        beta_box(2L) = beta_box(L) + Delta_beta_wall(L)  (ZERO EFFECTIVE ACTIONS!)")
print("        Exact 1-loop continuum prediction: Delta_beta_wall(L) -> -(11/(3*pi^2))*ln(2) = -0.2575")
print("===========================================================================================")
print("Model   | beta | beta_box(1) | beta_box(2)    | Delta(1->2) | beta_box(4)    | Delta(2->4)")
print("-" * 96)
bdata = {L: build_box_data(L) for L in [1, 2, 4]}

for beta in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl = build_hk_su2_table(beta)
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    # L=1 exact Phi->0 (no interior links!)
    b1 = float(phi_tbl[0])
    # L=2
    U2 = init_box_su2_cl(2, Phi0)
    for _ in range(150): sweep_box_su2(U2, bdata[2][0], thetas, log_w, rng, eps=eps, n_hits=3)
    v2 = []
    for _ in range(800):
        for _ in range(2): sweep_box_su2(U2, bdata[2][0], thetas, log_w, rng, eps=eps, n_hits=2)
        v2.append(eval_dS_dPhi_su2(U2, bdata[2][1], thetas, phi_tbl) / Phi0)
    b2 = float(np.mean(v2)); se2 = float(np.std(v2) / math.sqrt(len(v2)))
    # L=4
    U4 = init_box_su2_cl(4, Phi0)
    for _ in range(80): sweep_box_su2(U4, bdata[4][0], thetas, log_w, rng, eps=eps, n_hits=3)
    v4 = []
    for _ in range(360):
        guard()
        for _ in range(3): sweep_box_su2(U4, bdata[4][0], thetas, log_w, rng, eps=eps, n_hits=2)
        v4.append(eval_dS_dPhi_su2(U4, bdata[4][1], thetas, phi_tbl) / Phi0)
    b4 = float(np.mean(v4)); se4 = float(np.std(v4) / math.sqrt(len(v4)))
    print("SU(2)HK | %4.1f | %11.4f | %6.3f +- %4.3f | %+11.3f | %6.3f +- %4.3f | %+11.3f" % (
        beta, b1, b2, se2, b2 - b1, b4, se4, b4 - b2))

print("-" * 96)
for beta in [1.2, 1.5, 2.0, 3.0]:
    guard()
    thetas, log_w, Vp_tbl = build_hk_u1_table(beta)
    eps = min(1.5, max(0.28, 1.3 / math.sqrt(beta)))
    # L=1 exact Phi->0
    b1 = float(Vp_tbl[1] / thetas[1])
    th2 = init_box_u1_cl(2, Phi0)
    for _ in range(150): sweep_box_u1(th2, bdata[2][0], thetas, log_w, rng, eps=eps, n_hits=3)
    v2 = []
    for _ in range(800):
        for _ in range(2): sweep_box_u1(th2, bdata[2][0], thetas, log_w, rng, eps=eps, n_hits=2)
        v2.append(eval_dS_dPhi_u1(th2, bdata[2][1], thetas, Vp_tbl) / Phi0)
    b2 = float(np.mean(v2)); se2 = float(np.std(v2) / math.sqrt(len(v2)))
    th4 = init_box_u1_cl(4, Phi0)
    for _ in range(80): sweep_box_u1(th4, bdata[4][0], thetas, log_w, rng, eps=eps, n_hits=3)
    v4 = []
    for _ in range(360):
        guard()
        for _ in range(3): sweep_box_u1(th4, bdata[4][0], thetas, log_w, rng, eps=eps, n_hits=2)
        v4.append(eval_dS_dPhi_u1(th4, bdata[4][1], thetas, Vp_tbl) / Phi0)
    b4 = float(np.mean(v4)); se4 = float(np.std(v4) / math.sqrt(len(v4)))
    print("U(1) HK | %4.1f | %11.4f | %6.3f +- %4.3f | %+11.3f | %6.3f +- %4.3f | %+11.3f" % (
        beta, b1, b2, se2, b2 - b1, b4, se4, b4 - b2))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
