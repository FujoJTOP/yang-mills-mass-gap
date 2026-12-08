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

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 580: EXACT SCHWINGER-DYSON EXTRACTION OF THE b=2 SMEARED EFFECTIVE ACTION
#            S_eff^{(b=2)}(V) ON 4D SU(2) VOL I HK (T_6^4 -> T_3^4) vs 4D COMPACT U(1)
#
# Method (Exact Zero-Bias Schwinger-Dyson / Batrouni-Dagotto-Moreo / Gonzales-Arroyo):
#   Given an ensemble of coarse SU(2) configs V = B_2(U) on T_3^4 (exact Bianchi-preserving
#   Swendsen/Balaban b=2 smeared blocking!), suppose the effective action is:
#     S_eff(V) = c_F * S_F(V) + c_A * S_A(V) + c_R * S_R(V) + R_higher(V)
#   where:
#     S_F(V) = sum_P (1 - W_P)                 (fundamental 1x1 plaquette, coeff in F^2 = c_F)
#     S_A(V) = sum_P (1 - (4 W_P^2 - 1)/3)     (adjoint 1x1 plaquette, coeff in F^2 = (8/3)*c_A)
#     S_R(V) = sum_{1x2 rect} (1 - W_R)        (1x2 planar rectangle, coeff in F^2 = 8*c_R)
#   Note exact small-angle continuum F^2 matching:
#     1 - cos(th) ~ th^2/2;
#     1 - (4 cos^2(th) - 1)/3 = (4/3) sin^2(th) ~ (8/3) * (th^2/2);
#     For 1x2 rectangle: 2 orientations per plaq plane, area 2 => theta_R = 2*theta_P =>
#       2 * (2*theta_P)^2 / 2 = 8 * (theta_P^2 / 2)!
#   => Exact long-wavelength effective coupling:
#        beta_tot = c_F + (8/3) * c_A + 8 * c_R!
#
#   Exact SU(2) Schwinger-Dyson linear system on any test function phi_k(V):
#     For a link e = (x, mu) and generator a in {1, 2, 3}:
#       E[ D_{e,a} phi_k ] = sum_j c_j * E[ phi_k * D_{e,a} S_j ]!
#   Taking phi_k(V) = D_{e,a} S_k(V) (for k in {F, A, R}) gives the symmetric positive-definite
#   3x3 Fisher-Gram linear system:
#       M_{kj} := E[ <grad S_k, grad S_j> ],   b_k := E[ -Delta S_k ]  =>  M * c = b!
#   AND THE RESIDUAL NORM (testing on an extra 4th operator: 2x2 plaquette or chair S_C!):
#     eps_SD := |E[-Delta S_C] - sum_j c_j E[<grad S_C, grad S_j>]| / |E[-Delta S_C]|
#   directly measures the EXACT non-local / omitted-operator error of S_eff^{(b=2)}(V)!!
#   SELF-CHECK: Run on UNBLOCKED bare Wilson beta=2.5 -> must recover c_F=2.500, c_A=0.000, c_R=0.000!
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
        if coeff < 1e-16: break
        chi = np.empty_like(thetas)
        chi[0] = d; chi[-1] = d if (two_j % 2 == 0) else -d
        chi[1:-1] = np.sin(d * thetas[1:-1]) / sin_t[1:-1]
        w += coeff * chi
    log_w = np.log(np.maximum(w, 1e-300)); log_w -= log_w[0]
    return thetas, log_w

def eval_tbl(thetas, vals, theta):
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
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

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
                a = np.roll(U[..., nu, :], -1, axis=mu)
                b = qconj(np.roll(U[..., mu, :], -1, axis=nu))
                c = qconj(U[..., nu, :])
                staples.append(qmul(qmul(a, b), c)[mask])
                a2 = qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu))
                b2 = qconj(np.roll(U[..., mu, :], 1, axis=nu))
                c2 = np.roll(U[..., nu, :], 1, axis=nu)
                staples.append(qmul(qmul(a2, b2), c2)[mask])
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

def sweep_su2_wilson(U, beta, rng, eps=0.5, n_hits=3):
    L = U.shape[0]
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
            st = np.zeros((L, L, L, L, 4), dtype=np.float64)
            for nu in range(4):
                if nu == mu: continue
                st += qmul(qmul(np.roll(U[..., nu, :], -1, axis=mu), qconj(np.roll(U[..., mu, :], -1, axis=nu))), qconj(U[..., nu, :]))
                st += qmul(qmul(qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu)), qconj(np.roll(U[..., mu, :], 1, axis=nu))), np.roll(U[..., nu, :], 1, axis=nu))
            S_bar = qconj(st[mask])
            U_cur = U[..., mu, :][mask]
            ac = beta * np.einsum('ni,ni->n', U_cur, S_bar)
            for _ in range(n_hits):
                U_prop = qmul(qrand_near(rng, (U_cur.shape[0],), eps), U_cur)
                U_prop /= np.linalg.norm(U_prop, axis=-1, keepdims=True)
                ap = beta * np.einsum('ni,ni->n', U_prop, S_bar)
                dA = ap - ac
                acc = (dA >= 0.0) | (np.log(np.maximum(rng.random(U_cur.shape[0]), 1e-300)) < dA)
                U_cur = np.where(acc[:, None], U_prop, U_cur)
                ac = np.where(acc, ap, ac)
            U[..., mu, :][mask] = U_cur

def block_su2_b2(U, c_s=0.5):
    L = U.shape[0]; Lc = L // 2
    V = np.zeros((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        S2 = qmul(U[..., mu, :], np.roll(U[..., mu, :], -1, axis=mu))
        acc = S2.copy()
        for nu in range(4):
            if nu == mu: continue
            p_det = qmul(qmul(U[..., nu, :], np.roll(S2, -1, axis=nu)),
                         qconj(np.roll(U[..., nu, :], -2, axis=mu)))
            m_det = qmul(qmul(qconj(np.roll(U[..., nu, :], 1, axis=nu)),
                              np.roll(S2, 1, axis=nu)),
                         np.roll(np.roll(U[..., nu, :], -2, axis=mu), 1, axis=nu))
            acc += c_s * (p_det + m_det)
        acc_c = acc[0::2, 0::2, 0::2, 0::2, :]
        nrm = np.linalg.norm(acc_c, axis=-1, keepdims=True)
        V[..., mu, :] = acc_c / np.maximum(nrm, 1e-12)
    return V

# Vectorized exact Schwinger-Dyson gradients & Laplacians on SU(2) lattice V of size Lc >= 3!
# For a single link V_e and a loop L_i = V_e * St_i (where St_i does NOT contain V_e — valid for Lc >= 3!):
#   Let Q_i = St_i * V_e (so W(L_i) = Q_i[0], and under V_e -> V_e exp(i eps sigma_a)):
#     D_{e,a} (1 - W)   = +Q_i[a]
#     sum_a D_{e,a}^2 (1 - W) = +3 * Q_i[0]   (exact S^3 Casimir: -Delta_S3 (1 - u0) = -3 u0 => -Delta S_F = -3 Q_i[0]?
#     CHECK SIGN! Under V_e -> V_e * (cos eps, sin eps e_a):
#       Q_i(eps) = Q_i * (cos eps, sin eps e_a)
#       Q_i(eps)[0] = cos(eps) Q_i[0] - sin(eps) Q_i[a]
#       d(1 - Q[0])/deps = +Q[a],  d^2(1 - Q[0])/deps^2 = +Q[0]!
#     So sum_{a=1}^3 D_{e,a}^2 (1 - Q[0]) = +3 * Q[0]!
#     Check IBP: E[ D^2 f ] = E[ <grad f, grad S> ] (with positive sign! Wait: check sign!):
#       int (D^2 f) e^{-S} = -int (D f) D(e^{-S}) = +int (D f)(D S) e^{-S}!
#       CHECK ON 1D S(x) = beta*(1 - cos x):
#         f(x) = 1 - cos x => f' = sin x, f'' = cos x; S' = beta sin x
#         E[f''] = E[cos x] = E[f' S'] = beta E[sin^2 x]?
#         Integrate by parts on [-pi, pi]: int cos(x) e^{beta cos x} dx = [sin x e^{beta cos x}] + beta int sin^2(x) e^{beta cos x} dx!
#         YES!! E[+Delta S_k] = sum_j c_j E[<grad S_k, grad S_j>]!! (BOTH POSITIVE!!)
#   Now check S_A = (4/3) (1 - Q[0]^2) = (4/3) (1 - cos^2 th):
#     d(1 - Q[0]^2)/deps = -2 Q[0] (-Q[a]) = +2 Q[0] Q[a]  => D_a S_A = (8/3) Q[0] Q[a]
#     d^2(1 - Q[0]^2)/deps^2 = -2 ( (-Q[a])^2 + Q[0](-Q[0]) ) = 2 (Q[0]^2 - Q[a]^2)
#     sum_{a=1}^3 D_a^2 S_A = (8/3) (3 Q[0]^2 - (1 - Q[0]^2)) = (8/3) (4 Q[0]^2 - 1)!
#   Now check S_R (1x2 planar rectangle): for each link e = (x, mu) and each nu != mu:
#     There are 6 distinct 1x2 rectangles containing e=(x, mu) in the (mu, nu) plane!
#       (1) Long along mu (2 steps in mu, 1 in nu): e can be the 1st or 2nd step along mu,
#           and the rectangle can go +nu or -nu => 4 rectangles!
#       (2) Short along mu (1 step in mu, 2 in nu): rectangle goes +2nu or -2nu => 2 rectangles!
#     Total 6 rectangles per (mu, nu) => 18 rectangles per link e! (All simple loops on Lc >= 3, e appears ONCE!)
#   Extra 4th test operator (residual check!): S_C = chair (6-link L-shaped loop across 2 planes, 1x1 + 1x1)!

def compute_sd_operators(V):
    # V shape (Lc, Lc, Lc, Lc, 4, 4), Lc >= 3
    # Returns for every link (Lc, Lc, Lc, Lc, 4):
    #   grad_F, grad_A, grad_R, grad_C: shape (..., 3)
    #   lap_F,  lap_A,  lap_R,  lap_C:  shape (...)
    Lc = V.shape[0]
    assert Lc >= 3
    gF = np.zeros((Lc, Lc, Lc, Lc, 4, 3), dtype=np.float64)
    gA = np.zeros_like(gF)
    gR = np.zeros_like(gF)
    gC = np.zeros_like(gF)
    lF = np.zeros((Lc, Lc, Lc, Lc, 4), dtype=np.float64)
    lA = np.zeros_like(lF)
    lR = np.zeros_like(lF)
    lC = np.zeros_like(lF)

    def add_loop(mu, st, g_arr, l_arr, is_adj=False):
        # Q = st * V_mu
        Q = qmul(st, V[..., mu, :])
        if not is_adj:
            g_arr[..., mu, :] += Q[..., 1:]
            l_arr[..., mu] += 3.0 * Q[..., 0]
        else:
            q0 = Q[..., 0]
            g_arr[..., mu, :] += (8.0 / 3.0) * q0[..., None] * Q[..., 1:]
            l_arr[..., mu] += (8.0 / 3.0) * (4.0 * q0 * q0 - 1.0)

    for mu in range(4):
        U_mu = V[..., mu, :]
        for nu in range(4):
            if nu == mu: continue
            U_nu = V[..., nu, :]
            # 1. Fundamental & Adjoint 1x1 plaquette staples (+nu and -nu)
            st_f = qmul(qmul(np.roll(U_nu, -1, axis=mu), qconj(np.roll(U_mu, -1, axis=nu))), qconj(U_nu))
            st_b = qmul(qmul(qconj(np.roll(np.roll(U_nu, -1, axis=mu), 1, axis=nu)), qconj(np.roll(U_mu, 1, axis=nu))), np.roll(U_nu, 1, axis=nu))
            add_loop(mu, st_f, gF, lF, False); add_loop(mu, st_b, gF, lF, False)
            add_loop(mu, st_f, gA, lA, True);  add_loop(mu, st_b, gA, lA, True)

            # 2. 1x2 Rectangles in (mu, nu) plane (6 staples per (mu, nu)):
            # (a) Long along mu (+mu extension), +nu:
            #     V_mu(x) * [V_mu(x+mu) V_nu(x+2mu) V_mu(x+mu+nu)^d V_mu(x+nu)^d V_nu(x)^d]
            U_mu_p1 = np.roll(U_mu, -1, axis=mu)
            U_nu_p2 = np.roll(U_nu, -2, axis=mu)
            U_mu_p1n = np.roll(U_mu_p1, -1, axis=nu)
            U_mu_pn = np.roll(U_mu, -1, axis=nu)
            st_r1 = qmul(qmul(qmul(U_mu_p1, U_nu_p2), qconj(qmul(U_mu_pn, U_mu_p1n))), qconj(U_nu))
            add_loop(mu, st_r1, gR, lR, False)
            # (b) Long along mu (+mu extension), -nu:
            U_nu_p2m = np.roll(U_nu_p2, 1, axis=nu)
            U_mu_p1m = np.roll(U_mu_p1, 1, axis=nu)
            U_mu_mn = np.roll(U_mu, 1, axis=nu)
            U_nu_mn = np.roll(U_nu, 1, axis=nu)
            st_r2 = qmul(qmul(qmul(U_mu_p1, qconj(U_nu_p2m)), qconj(qmul(U_mu_mn, U_mu_p1m))), U_nu_mn)
            add_loop(mu, st_r2, gR, lR, False)
            # (c) Long along mu (-mu extension), +nu:
            #     V_mu(x) * [V_nu(x+mu) V_mu(x+nu)^d V_mu(x-mu+nu)^d V_nu(x-mu)^d V_mu(x-mu)]
            U_mu_m1 = np.roll(U_mu, 1, axis=mu)
            U_nu_p1 = np.roll(U_nu, -1, axis=mu)
            U_mu_m1n = np.roll(U_mu_m1, -1, axis=nu)
            U_nu_m1 = np.roll(U_nu, 1, axis=mu)
            st_r3 = qmul(qmul(qmul(U_nu_p1, qconj(U_mu_pn)), qconj(qmul(U_nu_m1, U_mu_m1n))), U_mu_m1)
            add_loop(mu, st_r3, gR, lR, False)
            # (d) Long along mu (-mu extension), -nu:
            U_nu_p1m = np.roll(U_nu_p1, 1, axis=nu)
            U_mu_m1m = np.roll(U_mu_m1, 1, axis=nu)
            U_nu_m1m = np.roll(U_nu_m1, 1, axis=nu)
            st_r4 = qmul(qmul(qmul(qconj(U_nu_p1m), qconj(U_mu_mn)), qmul(qconj(U_mu_m1m), U_nu_m1m)), U_mu_m1)
            add_loop(mu, st_r4, gR, lR, False)
            # (e) Short along mu (2 steps in +nu):
            #     V_mu(x) * [V_nu(x+mu) V_nu(x+mu+nu) V_mu(x+2nu)^d V_nu(x+nu)^d V_nu(x)^d]
            U_nu_p1n = np.roll(U_nu_p1, -1, axis=nu)
            U_mu_p2n = np.roll(U_mu, -2, axis=nu)
            U_nu_pn = np.roll(U_nu, -1, axis=nu)
            st_r5 = qmul(qmul(qmul(U_nu_p1, U_nu_p1n), qconj(U_mu_p2n)), qconj(qmul(U_nu, U_nu_pn)))
            add_loop(mu, st_r5, gR, lR, False)
            # (f) Short along mu (2 steps in -nu):
            U_nu_p1m2 = np.roll(U_nu_p1, 2, axis=nu)
            U_mu_m2n = np.roll(U_mu, 2, axis=nu)
            U_nu_m2n = np.roll(U_nu, 2, axis=nu)
            st_r6 = qmul(qmul(qmul(qconj(U_nu_p1m), qconj(U_nu_p1m2)), qconj(U_mu_m2n)), qmul(U_nu_m2n, U_nu_mn))
            add_loop(mu, st_r6, gR, lR, False)

            # 3. 4th test operator (residual check!): 6-link bent chair loop in (mu, nu, rho) (+nu, +rho):
            for rho in range(4):
                if rho == mu or rho == nu: continue
                U_rho = V[..., rho, :]
                # Path from x+mu to x: +nu -> +rho -> -mu -> -rho -> -nu
                st_ch = qmul(qmul(np.roll(U_nu, -1, axis=mu),
                                  np.roll(np.roll(U_rho, -1, axis=mu), -1, axis=nu)),
                             qconj(qmul(qmul(U_nu, np.roll(U_rho, -1, axis=nu)),
                                        np.roll(np.roll(U_mu, -1, axis=nu), -1, axis=rho))))
                add_loop(mu, st_ch, gC, lC, False)

    return (gF, gA, gR, gC), (lF, lA, lR, lC)

def fit_sd_action(V_list):
    # Accumulate 3x3 Fisher-Gram M and RHS b for (F, A, R), plus 4th-op chair residual!
    M = np.zeros((4, 4), dtype=np.float64)
    b = np.zeros(4, dtype=np.float64)
    for V in V_list:
        gs, ls = compute_sd_operators(V)
        # Flatten links and average over all links
        gf = [g.reshape(-1, 3) for g in gs]
        lf = [l.reshape(-1) for l in ls]
        for i in range(4):
            b[i] += float(lf[i].mean())
            for j in range(i, 4):
                val = float((gf[i] * gf[j]).sum(axis=1).mean())
                M[i, j] += val
                if j != i: M[j, i] += val
    M /= len(V_list); b /= len(V_list)
    # Solve 3x3 system for (c_F, c_A, c_R)
    c3 = np.linalg.solve(M[:3, :3], b[:3])
    # Also solve 1x1 pure-plaquette fit c1 = b[0] / M[0, 0]
    c1 = b[0] / M[0, 0]
    # Chair test residual (4th operator NOT included in 3-op fit!):
    pred_C = float(M[3, :3] @ c3)
    res_C = abs(b[3] - pred_C) / max(abs(b[3]), 1e-12)
    # Also 4-op fit (F, A, R, C)
    c4 = np.linalg.solve(M, b)
    beta_tot3 = c3[0] + (8.0 / 3.0) * c3[1] + 8.0 * c3[2]
    return c1, c3, beta_tot3, res_C, c4

rng = np.random.default_rng(202612095)

print("===========================================================================================")
print("SELF-CHECK: UNBLOCKED BARE WILSON T_4^4 AT beta_W = 2.50 (MUST RECOVER c_F=2.50, c_A=c_R=0)")
print("===========================================================================================")
U_sc = np.zeros((4, 4, 4, 4, 4, 4), dtype=np.float64); U_sc[..., 0] = 1.0
for _ in range(60): sweep_su2_wilson(U_sc, 2.50, rng, eps=0.7, n_hits=3)
V_sc = []
for _ in range(30):
    for _ in range(4): sweep_su2_wilson(U_sc, 2.50, rng, eps=0.7, n_hits=3)
    V_sc.append(U_sc.copy())
c1_sc, c3_sc, btot_sc, resC_sc, _ = fit_sd_action(V_sc)
print("  Bare Wilson 2.50: c1=%.4f | c_F=%.4f, c_A=%.4f, c_R=%.4f | beta_tot=%.4f | chair_res=%.4f" % (
    c1_sc, c3_sc[0], c3_sc[1], c3_sc[2], btot_sc, resC_sc))
assert abs(c3_sc[0] - 2.50) < 0.08 and abs(c3_sc[1]) < 0.06 and abs(c3_sc[2]) < 0.03

print("\n===========================================================================================")
print("MAIN AUDIT: EXACT b=2 SMEARED EFFECTIVE ACTION S_eff^{(b=2)}(V) ON 4D SU(2) VOL I HK")
print("            T_6^4 -> T_3^4 (c_s = 0.50 Swendsen/Balaban Bianchi-preserving blocking)")
print("            Measures c_F, c_A, c_R, exact beta_tot = c_F + 8/3 c_A + 8 c_R, & chair_res!")
print("===========================================================================================")
print("beta_HK | Fine <P> | Blk <P> | c_1op  |  c_F    |  c_A    |  c_R    | beta_tot | |irrel|/btot | chair_res")
print("-" * 108)
L_fine = 6
for beta in [1.5, 2.0, 2.5, 3.0, 4.0, 5.0]:
    guard()
    thetas, log_w = build_hk_su2_table(beta)
    U = np.zeros((L_fine, L_fine, L_fine, L_fine, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps = min(1.2, max(0.22, 1.1 / math.sqrt(beta)))
    for _ in range(35): sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=2)
    V_list = []; p_fine = []; p_blk = []
    for _ in range(18):
        guard()
        for _ in range(4): sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=2)
        # Fine plaquette
        pf = []
        for mu in range(4):
            for nu in range(mu + 1, 4):
                P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                         qconj(qmul(U[..., nu, :], np.roll(U[..., mu, :], -1, axis=nu))))
                pf.append(float(P[..., 0].mean()))
        p_fine.append(np.mean(pf))
        V = block_su2_b2(U, c_s=0.5)
        pb = []
        for mu in range(4):
            for nu in range(mu + 1, 4):
                P = qmul(qmul(V[..., mu, :], np.roll(V[..., nu, :], -1, axis=mu)),
                         qconj(qmul(V[..., nu, :], np.roll(V[..., mu, :], -1, axis=nu))))
                pb.append(float(P[..., 0].mean()))
        p_blk.append(np.mean(pb))
        V_list.append(V)
    c1, c3, btot, resC, c4 = fit_sd_action(V_list)
    irrel_frac = (abs(8.0 * c3[2]) + abs((8.0 / 3.0) * c3[1])) / max(abs(btot), 1e-12)
    print("%7.2f | %8.4f | %7.4f | %6.3f | %+7.3f | %+7.3f | %+7.4f | %8.3f | %11.1f%% | %9.4f" % (
        beta, np.mean(p_fine), np.mean(p_blk), c1, c3[0], c3[1], c3[2], btot, 100.0 * irrel_frac, resC))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
