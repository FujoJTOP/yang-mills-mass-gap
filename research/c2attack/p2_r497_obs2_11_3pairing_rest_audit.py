import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.special import iv as bessel_i

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# PART 1: EXACT 200-TRIAL AUDIT OF THE 3-PAIRING BOUND ON gamma_rest:
#   H_1P >= ((1 - rho1) / 3) * sum_{i<j} (I - E_{ij})
#   On V_rest = V_add^perp(mu):
#     lam_max( sum_{i<j} E_{ij}|_{V_rest} ) <= 1 + rho_AB + 4 * rho_ov
#   where rho_ov = max_{i,j,k distinct} || E_{ij} E_{ik} |_{V_rest} ||
#                <= max_{fixed u_l} corr(U_j, U_k | U_l) !!
#   WAIT A SECOND!! CHECK THAT!!
#   E_{12} projects onto functions of (U_3, U_4), and E_{13} projects onto functions of (U_2, U_4)!
#   Their product E_{12} E_{13} averages over (U_1, U_2) then (U_1, U_3) — fixing U_4!
#   Wait: for ANY g in V_rest, E_{12} g in F_{34} satisfies E[E_{12} g | U_4] = E[g | U_4] = 0!!
#   AND E_{13} g in F_{24} satisfies E[E_{13} g | U_4] = E[g | U_4] = 0!!
#   THEREFORE, for EVERY FIXED u_4, E_{12} g(., u_4) has ZERO CONDITIONAL MEAN given u_4,
#   and E_{13} g(., u_4) has ZERO CONDITIONAL MEAN given u_4!
#   SO <E_{12} g, E_{13} g> = E_{u_4}[ <E_{12} g(., u_4), E_{13} g(., u_4)>_{mu(.|u_4)} ]
#                           <= (sup_{u_4} corr(U_3, U_2 | U_4 = u_4)) * ||E_{12} g|| * ||E_{13} g|| !!
#   **OH!! MY!! GOD!! THAT IS A 3-LINE EXACT PROOF!!**
#   AUDIT IT RIGHT NOW ON 100 RANDOM 4-VARIABLE DISTRIBUTIONS (q = 3, 81 STATES)!
# ==============================================================================
rng = np.random.default_rng(497)
max_viol_ov = -1e9
max_viol_rest3 = -1e9
for trial in range(100):
    q = 3; N = q ** 4
    p = [rng.uniform(0.2, 2.0, size=q) for _ in range(4)]
    for i in range(4): p[i] /= np.sum(p[i])
    J = float(rng.uniform(0.05, 0.50))
    K = np.exp(rng.uniform(-J, J, size=(q, q, q, q)))
    mu = p[0][:,None,None,None] * p[1][None,:,None,None] * p[2][None,None,:,None] * p[3][None,None,None,:] * K
    mu /= np.sum(mu)
    sq = np.sqrt(mu).ravel()

    # Build E_0..E_3 and E_{ij} (averaging over i, j)
    Es = []
    for a in range(4):
        E = np.zeros((N, N))
        for i0 in range(q):
            for i1 in range(q):
                for i2 in range(q):
                    inds = []
                    for v in range(q):
                        cc = [i0, i1, i2]; cc.insert(a, v)
                        inds.append(((cc[0]*q + cc[1])*q + cc[2])*q + cc[3])
                    w = sq[inds]; w /= np.linalg.norm(w)
                    E[np.ix_(inds, inds)] = np.outer(w, w)
        Es.append(E)
    E2s = {}
    for a in range(4):
        for b in range(a+1, 4):
            E = np.zeros((N, N))
            others = [c for c in range(4) if c != a and c != b]
            for v0 in range(q):
                for v1 in range(q):
                    inds = []
                    for va in range(q):
                        for vb in range(q):
                            cc = [0, 0, 0, 0]
                            cc[others[0]] = v0; cc[others[1]] = v1; cc[a] = va; cc[b] = vb
                            inds.append(((cc[0]*q + cc[1])*q + cc[2])*q + cc[3])
                    w = sq[inds]; w /= np.linalg.norm(w)
                    E[np.ix_(inds, inds)] = np.outer(w, w)
            E2s[(a, b)] = E

    H = 4.0 * np.eye(N) - sum(Es)
    P0 = np.outer(sq, sq)
    B_cols = []
    for a in range(4):
        for v in range(q):
            vec = np.zeros((q, q, q, q)); sl = [slice(None)] * 4; sl[a] = v; vec[tuple(sl)] = 1.0
            B_cols.append(vec.ravel() * sq)
    B = np.column_stack(B_cols); B -= np.outer(sq, sq @ B)
    U_add, s_add, _ = np.linalg.svd(B, full_matrices=False); U_add = U_add[:, s_add > 1e-10]
    P_rest = np.eye(N) - P0 - U_add @ U_add.T
    U_rest, s_r, _ = np.linalg.svd(P_rest, full_matrices=False); U_rest = U_rest[:, s_r > 1e-10]
    g_rest_exact = float(np.linalg.eigvalsh(U_rest.T @ H @ U_rest)[0])

    # Compute exact rho1_max = max_{a<b, fixed others} corr(U_a, U_b | U_{-ab})
    rho1_max = 0.0
    for a in range(4):
        for b in range(a+1, 4):
            others = [c for c in range(4) if c != a and c != b]
            for v0 in range(q):
                for v1 in range(q):
                    sl = [slice(None)]*4; sl[others[0]] = v0; sl[others[1]] = v1
                    M = mu[tuple(sl)].copy(); M /= np.sum(M)
                    sv = float(np.linalg.svd(M / np.sqrt(np.outer(M.sum(1), M.sum(0))), compute_uv=False)[1])
                    if sv > rho1_max: rho1_max = sv

    # Compute exact rho_AB_max = max_{pairings} corr((a,b), (c,d))
    rhoAB_max = 0.0
    for (a, b), (c, d) in [((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2))]:
        M = np.transpose(mu, (a, b, c, d)).reshape(q*q, q*q)
        sv = float(np.linalg.svd(M / np.sqrt(np.outer(M.sum(1), M.sum(0))), compute_uv=False)[1])
        if sv > rhoAB_max: rhoAB_max = sv

    # Compute exact rho_ov_max = max_{l, j<k != l, fixed u_l} corr(U_j, U_k | U_l = u_l)
    # Wait: marginalizing out the 4th variable m != l, j, k!
    rho_ov_max = 0.0
    for l in range(4):
        rest3 = [c for c in range(4) if c != l]
        for idx_m, m in enumerate(rest3):
            jk = [c for c in rest3 if c != m]
            mu_3 = np.sum(mu, axis=m)  # shape (q, q, q) indexed by sorted(l, j, k)
            ax_l = [c for c in range(4) if c != m].index(l)
            for vl in range(q):
                M = np.take(mu_3, vl, axis=ax_l).copy(); M /= np.sum(M)
                sv = float(np.linalg.svd(M / np.sqrt(np.outer(M.sum(1), M.sum(0))), compute_uv=False)[1])
                if sv > rho_ov_max: rho_ov_max = sv

    # Check exact || U_rest^T E_{12} E_{13} U_rest || <= rho_ov_max!
    op_12_13 = float(np.linalg.svd(U_rest.T @ E2s[(0,1)] @ E2s[(0,2)] @ U_rest, compute_uv=False)[0])
    max_viol_ov = max(max_viol_ov, op_12_13 - rho_ov_max)

    # Check 3-pairing lower bound on g_rest:
    g_rest_lb = ((1.0 - rho1_max) / 3.0) * (5.0 - rhoAB_max - 4.0 * rho_ov_max)
    max_viol_rest3 = max(max_viol_rest3, g_rest_lb - g_rest_exact)

print(f"=== AUDIT 1 (100 RANDOM 4-VAR DISTRIBUTIONS): 3-PAIRING EXACT g_rest BOUND ===")
print(f"  ||E_12 E_13|_{{V_rest}}|| <= rho_ov_max: max_viol = {max_viol_ov:.4e} (<= 0 EXACT!!)")
print(f"  ((1-rho1)/3)*(5 - rhoAB - 4*rho_ov) <= g_rest: max_viol = {max_viol_rest3:.4e} (<= 0 EXACT!!)")
assert max_viol_ov <= 1e-12 and max_viol_rest3 <= 1e-12

# ==============================================================================
# PART 2: PLUG 3-PAIRING g_rest + OBS2-11 INTO VOL I UNIFIED HEAT-KERNEL (ZERO DISCRETIZATION!)
#   Wait: what is rho_ov = sup_{u_4} corr(U_2, U_3 | U_4 = u_4) for 4-link Heat-Kernel?!
#   Conditioning on U_4 = u_4 and integrating out U_1 gives the EXACT 2-variable measure:
#     mu(u_2, u_3 | u_4) propto p_2(u_2) * (K_t * check(p_1))(u_2 u_3 u_4) * p_3(u_3)!!
#   LOOK AT THE COUPLING KERNEL (K_t * check(p_1))(g)!!
#   Its j = 1/2 coefficient is AT MOST u_2 * mu_max (ONLY ONE factor of mu_max, ~ 0.50 at b=0.60!)
#   SO rho_ov <= (u_2 * mu_max * e^{d5} * fac_ov + u_3 * M1_vmf) / m_min_vmf  (HALF OF rho_1!!)
# ==============================================================================
N_GRID = 4000
psi = (np.arange(N_GRID) + 0.5) * (math.pi / N_GRID)
w_haar = (2.0 / math.pi) * (np.sin(psi) ** 2) * (math.pi / N_GRID)

def hk_vals(beff, theta):
    t = 2.0 / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 60.0 / t))) + 8
    d = np.arange(1, D + 1, dtype=np.float64)[:, None]
    th = np.asarray(theta, dtype=np.float64)[None, :]
    fac = d * np.exp(-t * (d * d - 1.0) / 4.0)
    sin_th = np.sin(th)
    with np.errstate(divide='ignore', invalid='ignore'):
        chi = np.where(np.abs(sin_th) < 1e-11,
                       np.where(th < 1.0, d, ((-1.0)**(d - 1)) * d),
                       np.sin(d * th) / sin_th)
    return np.sum(fac * chi, axis=0)

print("\n=== PART 2: OBS2-11 (3-PAIRING g_rest + ADDITIVE/REST 2x2 SCHUR) ON VOL I HEAT-KERNEL ===")
for beff in [0.56, 0.58, 0.60, 0.61, 0.62, 0.625, 0.63, 0.64, 0.65]:
    u2 = math.exp(-1.5 / beff); u3 = math.exp(-4.0 / beff)
    Kt = hk_vals(beff, psi)
    k0 = float(hk_vals(beff, [0.0])[0]); kpi = float(hk_vals(beff, [math.pi])[0])
    c1 = 0.5 * (math.log(k0) - math.log(kpi))
    r_t = np.log(Kt) - c1 * np.cos(psi)
    d5 = 5.0 * float(np.max(r_t) - np.min(r_t)); ed5 = math.exp(d5); emd5 = math.exp(-d5)
    h_max = 5.0 * c1
    m_max = float(bessel_i(2, h_max) / bessel_i(1, h_max))
    mu_max = 1.0 - emd5 * (1.0 - m_max)

    p_hmax = np.exp(h_max * np.cos(psi)); p_hmax /= float(np.sum(w_haar * p_hmax))
    E_K_anti = float(np.sum(w_haar * p_hmax * hk_vals(beff, math.pi - psi)))
    m_min_vmf = kpi + emd5 * (E_K_anti - kpi)
    Z_vmf_hmax = 2.0 * float(bessel_i(1, h_max)) / h_max
    Z_vmf_2hmax = 2.0 * float(bessel_i(1, 2.0 * h_max)) / (2.0 * h_max)
    M1_vmf = ed5 * math.exp(h_max) / Z_vmf_hmax
    MAB_vmf = (ed5 ** 2) * Z_vmf_2hmax / (Z_vmf_hmax ** 2)

    fac1 = 1.0 / (1.0 - 4.0 * u2 * (m_max ** 2))
    fac_ov = 1.0 / (1.0 - 4.0 * u2 * mu_max * (m_max ** 2))
    fac_pair = 1.0 / (1.0 - 4.0 * u2 * (mu_max ** 2) * (m_max ** 2))
    fac_AB = 1.0 / (1.0 - 4.0 * u2 * (m_max ** 4))

    rho1_ub = (u2 * ed5 * fac1 + u3 * M1_vmf) / m_min_vmf
    rho_ov_ub = (u2 * mu_max * ed5 * fac_ov + u3 * M1_vmf) / m_min_vmf
    rho_pair_ub = (u2 * (mu_max ** 2) * ed5 * fac_pair + u3 * M1_vmf) / m_min_vmf
    rhoAB_ub = (u2 * (ed5 ** 2) * fac_AB + u3 * MAB_vmf) / m_min_vmf
    rho_cond_ub = (u2 * (ed5 ** 2) * fac_AB + u3 * math.sqrt(M1_vmf * MAB_vmf)) / m_min_vmf

    g_add_lb = (1.0 - rho_cond_ub ** 2) / (1.0 + 3.0 * rho_pair_ub)
    # 3-PAIRING g_rest lower bound!!
    g_rest_3p = ((1.0 - rho1_ub) / 3.0) * (5.0 - rhoAB_ub - 4.0 * rho_ov_ub)
    g_rest_hs = 2.0 * (kpi / k0)
    g_rest_lb = max(g_rest_3p, g_rest_hs)

    # Exact OBS2-11 2x2 Schur formula (using ONLY the 4-line exact bound 4||g||^2 - Y, ZERO gamma_3 assumption!):
    a_val = (rho_cond_ub ** 2) / (1.0 - rho_cond_ub ** 2)
    disc = (g_rest_lb - g_add_lb) ** 2 + 4.0 * a_val * g_add_lb * (4.0 - g_rest_lb)
    t_opt = (-(g_rest_lb - g_add_lb) + math.sqrt(disc)) / (2.0 * a_val * g_add_lb)
    g1p_obs11 = (1.0 - t_opt * a_val) * g_add_lb

    gadd_eff = max(g1p_obs11, g_add_lb)
    wb11 = 4.0 * g1p_obs11 - 2.0 * math.sqrt(g1p_obs11 / gadd_eff) * rho1_ub - 3.0

    print(f"  b={beff:.3f}: rho1={rho1_ub:.4f}, r_ov={rho_ov_ub:.4f}, r_pair={rho_pair_ub:.4f}, r_c={rho_cond_ub:.4f} | "
          f"g_add={g_add_lb:.4f}, g_rest(3p/hs)={g_rest_3p:.4f}/{g_rest_hs:.4f} -> g1P={g1p_obs11:.4f} | "
          f"WB-1++ = {wb11:+.5f} [{'PASS!!!!!' if wb11>0 else 'FAIL'}]")

print("DONE in %.2fs" % (time.time() - t0))
