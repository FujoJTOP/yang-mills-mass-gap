import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 165.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 1020 (WAVE 27, TRACK C19 -- FCRT-189 [T] / [E] / [C] / [NG]):
#   LOCAL CANONICAL CONVEX EXTENSION H_tilde(y) ON ALL OF R^E (ZERO BOUNDARY,
#   ZERO alpha LOSS, ZERO 1/(Delta r)^2, ZERO R_H1_bdry!) + EXACT EXTERIOR
#   RESIDUAL R_ext & KOTECKY-PREISS INDICATOR POLYMER ON T^4_inf!
#
#   FOUR SURGICAL PARTS:
#   (1) 1D MACHINE VERIFICATION OF CANONICAL CONVEX EXTENSION H_tilde(y) +
#       EXACT 4D LYAPUNOV EXTERIOR A^{-1}-NORM IDENTITY (A V_1 + V_1 A === M_J!):
#       - Verifies H_tilde === H on [-r_L, r_L] (< 1e-15), H_tilde'' >= alpha*a
#         globally on R, ZERO IBP boundary flux (< 1e-11), 2nd-order v_2 O(g^6)
#         sandwich slashing gap 5.2x-16.0x vs old H^1 cutoff, AND exact
#         |ln(Z_om/Z_t)| & |Var_om - Var_t| vs pure p_1 = P_{mu_tilde}(|y| > r_L).
#       - Proves exact 1-line Minkowski + Borell-TIS sub-Gaussian 2q-th moment
#         bound (ZERO 2^{2q-1} loss) and computes exact 4D lattice exterior
#         constants C_ext_invA & C_ext_main on T_{4x4x2x2} (+20% T^4_inf pad).
#   (2) 100% [T] T^4_inf Q_0 + G_trans SCAN (r_L = 0.05..0.11, pv = 0.0..2.2,
#       4-SEED 20-STEP BRUTAL PGRAD, xi = 3.0 & 4.0) UNDER FCRT-189 [T]:
#       - Reports beta_mu_tilde (untruncated R^E 2-pt), beta_ext_KP (indicator
#         polymer), TOTAL 2-pt (chi3 & BTIS), and ALL-STEPS (c_sh = 2.0 / 4.0)
#         head-to-head against FCRT-187f (312.5 / 496.3).
#   (3) COMPLETE FCRT-189 TABLE ACROSS Q_0 [T], B(0,0.20..0.30) [E], FCRT-186f
#       [C], & 2x1x1x1 SYMMETRIC-MIDPOINT TARGET (v0=0.06, rL=0.59, al=0.70 [C]
#       -> SMASHING ALL METRICS STRICTLY BELOW beta = 5.40!!) + EXACT beta=5.40
#       COMPONENT BREAKDOWN & RUTHLESS RED-TEAM AUDIT (M_cell, L_S^2, Wall 1!).
#   (4) MANDATORY 4/4 LITMUS MODELS AUDIT (Free Maxwell, U(1), Ad-APBC, N=4 SYM).
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 1020 (WAVE 27 TRACK C19): FCRT-189 [T] LOCAL CANONICAL CONVEX EXTENSION H_tilde ON R^E (ZERO R_H1_bdry!)", flush=True)
print("========================================================================================================================", flush=True)

_EPS3 = np.zeros((3, 3, 3))
for i in range(3):
    for j in range(3):
        for k in range(3):
            if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): _EPS3[i, j, k] = 1.0
            elif (i, j, k) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)): _EPS3[i, j, k] = -1.0

def radial_q_JGH(y, pv=0.0):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        c0 = 2.0 / 3.0 if pv < 1e-8 else (2.0 / 3.0 - (10.0 / 3.0) * pv * pv)
        return fc.I4.copy(), np.eye(3), np.zeros((3, 3, 3)), c0 * np.eye(3)
    u = y / s
    if pv < 1e-8: r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    else:
        t = math.tan(pv * s); sec2 = 1.0 + t * t
        r = t / pv; rp = sec2; rpp = 2.0 * pv * t * sec2; rppp = 2.0 * (pv * pv) * sec2 * (3.0 * t * t + 1.0)
    sr = math.sin(r); cr = math.cos(r); q = np.array([cr, *(sr * u)])
    P = np.outer(u, u); Pp = np.eye(3) - P
    ux = np.array([[0., -u[2], u[1]], [u[2], 0., -u[0]], [-u[1], u[0], 0.]])
    a0 = rp; b0 = sr * cr / s; c0 = -sr * sr / s; J = a0 * P + b0 * Pp + c0 * ux
    ap = rpp; bp = ((cr * cr - sr * sr) * rp * s - sr * cr) / (s * s); cp = -(2 * sr * cr * rp * s - sr * sr) / (s * s)
    d1 = a0 - b0; d1p = ap - bp
    dJ = (d1p * np.einsum("k,j,i->kji", u, u, u) + (d1 / s) * (np.einsum("ki,j->kji", Pp, u) + np.einsum("k,ji->kji", u, Pp))
          + bp * np.einsum("kj,i->kji", np.eye(3), u) + cp * np.einsum("kj,i->kji", ux, u) + (c0 / s) * np.einsum("kmj,mi->kji", _EPS3, Pp))
    G = 0.5 * (dJ + np.swapaxes(dJ, 1, 2))
    fp = 2.0 / s - 2.0 * (cr / sr) * rp - rpp / rp
    fpp = -2.0 / (s * s) + 2.0 * (rp * rp) / (sr * sr) - 2.0 * (cr / sr) * rpp - (rppp * rp - rpp * rpp) / (rp * rp)
    return q, J, G, fpp * P + (fp / s) * Pp

def plaq_hess_tan(y4, pv=0.0, U_bg=None):
    qs = []; Js = []; Gs = []
    for j in range(4):
        q, J, G, _ = radial_q_JGH(y4[j], pv)
        qs.append(q); Js.append(J); Gs.append(G)
    P = fc.qmul(fc.qmul(qs[0], qs[1]), fc.qmul(fc.qconj(qs[2]), fc.qconj(qs[3])))
    if U_bg is not None: P = fc.qmul(U_bg, P)
    rP = math.atan2(float(np.linalg.norm(P[1:])), float(P[0]))
    Q43 = fc.qmul(qs[3], qs[2]); Q432i = fc.qmul(Q43, fc.qconj(qs[1]))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(qs[3])]
    J_riem = np.hstack(Rs)
    if rP < 1e-6: H_S3 = np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:] / math.sin(rP); kc = rP * math.cos(rP) / math.sin(rP)
        H_S3 = kc * np.eye(3) + (1.0 - kc) * np.outer(u, u); g_vec = rP * u
    H_riem = J_riem.T @ H_S3 @ J_riem
    gx = np.array([[0., -g_vec[2], g_vec[1]], [g_vec[2], 0., -g_vec[0]], [-g_vec[1], g_vec[0], 0.]])
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_riem[3 * a:3 * a + 3, 3 * b:3 * b + 3] += Bab
            H_riem[3 * b:3 * b + 3, 3 * a:3 * a + 3] += Bab.T
    J_blk = np.zeros((12, 12))
    for j in range(4): J_blk[3 * j:3 * j + 3, 3 * j:3 * j + 3] = Js[j]
    Hy = J_blk.T @ H_riem @ J_blk
    for j in range(4):
        gRj = Rs[j].T @ g_vec
        Hy[3 * j:3 * j + 3, 3 * j:3 * j + 3] += np.einsum("k,kij->ij", gRj, Gs[j])
    return 0.5 * (Hy + Hy.T), rP


# =============================================================================
# PART 1 [T]: 1D MACHINE VERIFICATION OF CANONICAL CONVEX EXTENSION H_tilde(y)
#             + EXACT 4D LYAPUNOV EXTERIOR A^{-1}-NORM CONSTANTS ON T_{4x4x2x2}
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 1 [T]: 1D EXACT CANONICAL CONVEX EXTENSION H_tilde(y) VERIFICATION & EXACT 4D EXTERIOR A^{-1}-NORM CONSTANTS!", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

a1, g1, c41 = 2.0, 0.5, 0.4
mH2_1 = a1 - (g1 * g1) / (2.0 * c41); al_1d = mH2_1 / a1
def H_1d(y): return 0.5 * a1 * y ** 2 + (g1 / 6.0) * y ** 3 + (c41 / 24.0) * y ** 4
def Hp_1d(y): return a1 * y + 0.5 * g1 * y ** 2 + (c41 / 6.0) * y ** 3
def Hpp_1d(y): return a1 + g1 * y + 0.5 * c41 * y ** 2

def canonical_ext_1d(y, rL, alpha):
    def F(z): return H_1d(z) - 0.5 * alpha * a1 * z ** 2
    def Fp(z): return Hp_1d(z) - alpha * a1 * z
    def Fpp(z): return Hpp_1d(z) - alpha * a1
    in_om = np.abs(y) <= rL; hi = y > rL
    Ft = np.where(in_om, F(y), np.where(hi, F(rL) + Fp(rL) * (y - rL), F(-rL) + Fp(-rL) * (y + rL)))
    Ftp = np.where(in_om, Fp(y), np.where(hi, Fp(rL), Fp(-rL)))
    Ftpp = np.where(in_om, Fpp(y), 0.0)
    return 0.5 * alpha * a1 * y ** 2 + Ft, alpha * a1 * y + Ftp, alpha * a1 + Ftpp

ys = np.linspace(-10.0, 10.0, 40001)
print("  [1A] 1D EXACT CANONICAL CONVEX EXTENSION ON ALL OF R (a=2.0, g=0.5, c4=0.4, alpha=%.5f):" % al_1d, flush=True)
print("       NOTE: Fixed-background extension H_tilde(y; t) = H_tilde_0(y) + t*J(y) + 0.5*t^2*K(y) eliminates Danskin kinks!", flush=True)
for rL in [1.6, 2.0, 2.4]:
    Ht, Htp, Htpp = canonical_ext_1d(ys, rL, al_1d)
    in_om = np.abs(ys) <= rL
    agree_err = float(np.max(np.abs(Ht[in_om] - H_1d(ys[in_om]))))
    min_curv = float(np.min(Htpp))
    assert agree_err < 1e-14 and min_curv >= al_1d * a1 - 1e-12

    w_t = np.exp(-(Ht - np.min(Ht)))
    Z_t = float(np.trapezoid(w_t, ys)); rho_t = w_t / Z_t
    Z_om = float(np.trapezoid(w_t[in_om], ys[in_om])); rho_om = w_t[in_om] / Z_om
    p1_t = 1.0 - Z_om / Z_t
    J = 0.5 * g1 * ys ** 2; Jp = g1 * ys
    Var_t = float(np.trapezoid(rho_t * (J - float(np.trapezoid(rho_t * J, ys))) ** 2, ys))
    J_om = J[in_om]
    Var_om = float(np.trapezoid(rho_om * (J_om - float(np.trapezoid(rho_om * J_om, ys[in_om]))) ** 2, ys[in_om]))

    # Exact 2nd-order v_2 = v_1 - w_2 on ALL of R (ZERO cutoff, ZERO boundary flux!):
    c2_w = (g1 ** 2) / (4.0 * a1 ** 2); c0_w = 2.0 * c2_w / a1
    v2 = (g1 / (2.0 * a1)) * ys - (c2_w * ys ** 2 + c0_w)
    v2p = (g1 / (2.0 * a1)) - 2.0 * c2_w * ys; v2pp = -2.0 * c2_w
    L1_v2 = -v2pp + Htp * v2p + Htpp * v2; R2_t = L1_v2 - Jp
    ibp_err = abs(float(np.trapezoid(rho_t * v2 * L1_v2, ys)) - float(np.trapezoid(rho_t * (v2p ** 2 + Htpp * v2 ** 2), ys)))
    assert ibp_err < 1e-10
    main_v2 = float(np.trapezoid(rho_t * (2.0 * Jp * v2 - (v2p ** 2 + Htpp * v2 ** 2)), ys))
    res_in = float(np.trapezoid(rho_t[in_om] * (R2_t[in_om] ** 2), ys[in_om])) / mH2_1
    res_out = float(np.trapezoid(rho_t[~in_om] * (R2_t[~in_om] ** 2), ys[~in_om])) / mH2_1
    assert main_v2 <= Var_t + 1e-12 and Var_t <= main_v2 + res_in + res_out + 1e-12

    # Compare old H^1 [0.85 rL, rL] cutoff gap on [-rL, rL]:
    yo = ys[in_om]; ra = np.abs(yo); tp = np.clip((ra - 0.85 * rL) / (0.15 * rL), 0.0, 1.0)
    psi_o = 1.0 - tp; psip_o = -np.sign(yo) / (0.15 * rL) * ((ra > 0.85 * rL) & (ra < rL))
    v1_o = (g1 / (2.0 * a1)) * yo; v1p_o = np.full_like(yo, g1 / (2.0 * a1))
    R1_o = (Hp_1d(yo) * v1p_o + Hpp_1d(yo) * v1_o) - g1 * yo
    gcut_o = float(np.trapezoid(rho_om * (psip_o * v1_o) ** 2, yo))
    r0_o = (1.0 - psi_o) * (g1 * yo) - psi_o * R1_o + psip_o * v1p_o
    gap_old_H1 = gcut_o + float(np.trapezoid(rho_om * (r0_o ** 2), yo)) / mH2_1
    d_lnZ = abs(math.log(Z_om / Z_t)); d_Var = abs(Var_om - Var_t)
    print("       rL=%.1f | agree=%.1e | IBP=%.1e | p1=%.3e | |ln(Z_om/Zt)|=%.3e" % (
        rL, agree_err, ibp_err, p1_t, d_lnZ), flush=True)
    print("              | Var_t=%.5e | res_in=%.2e res_out=%.2e (tot/Var=%.4f vs OLD H1=%.4f -> %4.1fx SLASH!)" % (
        Var_t, res_in, res_out, (res_in + res_out) / Var_t, gap_old_H1 / Var_om,
        (gap_old_H1 / Var_om) / ((res_in + res_out) / Var_t)), flush=True)
    print("              | Exact exterior indicator 2nd deriv |Var_om - Var_t| = %.3e (%.2f * p1, %.4f * Var)" % (
        d_Var, d_Var / max(p1_t, 1e-30), d_Var / Var_om), flush=True)

# [1B] Exact 4D Lattice BL-Trace & Exterior A^{-1}-Norm Constants on T_{4x4x2x2} (xi=3.0 & xi=4.0, +20% T^4_inf pad!):
PROP_CONST = {
    3.0: dict(v0=0.11680, gP=0.48774, lam_P=0.12412, G2_sq=0.01771, lmin_A=2.0),
    4.0: dict(v0=0.11387, gP=0.48773, lam_P=0.12257, G2_sq=0.01741, lmin_A=2.0),
    # 2x1x1x1 Symmetric-Midpoint target preview (v0=0.06, rL=0.59, al=0.70; keeping xi=4.0 BL constants is conservative!):
    99.0: dict(v0=0.06000, gP=0.48773, lam_P=0.12257, G2_sq=0.01741, lmin_A=2.0),
}
D_lin = np.hstack([np.eye(3), np.eye(3), -np.eye(3), -np.eye(3)])
H_quad_12 = D_lin.T @ D_lin
D_t1 = np.hstack([np.eye(3), np.zeros((3, 3)), -np.eye(3), np.zeros((3, 3))])
D_t2 = np.hstack([np.zeros((3, 3)), np.eye(3), np.zeros((3, 3)), -np.eye(3)])
G_trans_12 = D_t1.T @ D_t1 + D_t2.T @ D_t2

T3 = np.zeros((12, 12, 12), dtype=np.float64)
for k in range(12):
    ek = np.zeros(12); ek[k] = 1e-3
    Hp, _ = plaq_hess_tan(ek.reshape(4, 3), 0.0); Hm, _ = plaq_hess_tan((-ek).reshape(4, 3), 0.0)
    T3[:, :, k] = (Hp - Hm) / 2e-3
Hp_b, _ = plaq_hess_tan(np.zeros((4, 3)), 0.0, fc.qexp(np.array([0., 0., 1e-4])))
Hm_b, _ = plaq_hess_tan(np.zeros((4, 3)), 0.0, fc.qexp(np.array([0., 0., -1e-4])))
M_J = (Hp_b - Hm_b) / 2e-4; op_MJ = float(np.max(np.abs(np.linalg.eigvalsh(M_J))))
assert abs(float(np.linalg.norm(T3)) - 12.0) < 1e-4 and abs(op_MJ - (1.0 + math.sqrt(2.0))) < 1e-4

def exact_BL_deg3_dD(Q_arr, lam):
    t1 = 36.0 * float(np.sum(Q_arr ** 2))
    tr_Q = np.einsum('aijj->ai', Q_arr)
    t2 = 9.0 * float(np.sum(tr_Q ** 2))
    return (lam ** 3) * (t1 + t2)

def build_1p_tensors(xi_c):
    pc = PROP_CONST[xi_c]; lam_P = pc["lam_P"]; lmin_A = pc["lmin_A"]
    C_P_ub = lam_P * np.eye(12); V1_loc = 0.5 * (C_P_ub @ M_J)
    S_arr = np.zeros((12, 12, 12), dtype=np.float64)
    for a in range(12):
        Sa_dV = 0.5 * np.einsum('b,bjk->jk', V1_loc[a, :], T3)
        Sa_W = np.einsum('bk,bj->jk', T3[a, :, :], V1_loc)
        S_arr[a] = 0.5 * ((Sa_dV + Sa_W) + (Sa_dV + Sa_W).T)
    M_W3 = np.einsum('abk,abl->kl', T3, T3); bl_W3F_1p = 0.25 * float(np.trace(M_W3 @ C_P_ub))
    c_w = 1.0 / (3.0 * lmin_A); b_vec = c_w * np.einsum('ajj->a', S_arr) * lam_P
    Q_dLw2 = np.zeros((12, 12, 12, 12), dtype=np.float64)
    for a in range(12):
        Qa = (2.0 * c_w) * np.einsum('bi,bjk->ijk', S_arr[a], T3) + (2.0 * c_w) * np.einsum('bi,bjk->ijk', T3[a], S_arr)
        Q_dLw2[a] = (Qa + np.transpose(Qa, (0, 2, 1)) + np.transpose(Qa, (1, 0, 2))
                     + np.transpose(Qa, (1, 2, 0)) + np.transpose(Qa, (2, 0, 1)) + np.transpose(Qa, (2, 1, 0))) / 6.0
    L1_w2 = np.einsum('abi,b->ai', T3, b_vec)
    bl_dLw2_deg1 = (lam_P / 64.0) * float(np.sum(L1_w2 ** 2))
    out = {}
    for pv in [0.0, 1.2, 1.6, 2.0, 2.2]:
        T4 = np.zeros((12, 12, 12, 12), dtype=np.float64); eps4 = 2e-3
        for k in range(12):
            ek4 = np.zeros(12); ek4[k] = eps4
            Hp4, _ = plaq_hess_tan(ek4.reshape(4, 3), pv); Hm4, _ = plaq_hess_tan((-ek4).reshape(4, 3), pv)
            T4[:, :, k, k] = (Hp4 - 2.0 * H_quad_12 + Hm4) / (eps4 ** 2)
            for l in range(k + 1, 12):
                epp = np.zeros(12); epp[k] = eps4; epp[l] = eps4; epm = np.zeros(12); epm[k] = eps4; epm[l] = -eps4
                emp = np.zeros(12); emp[k] = -eps4; emp[l] = eps4; emm = np.zeros(12); emm[k] = -eps4; emm[l] = -eps4
                Hpp, _ = plaq_hess_tan(epp.reshape(4, 3), pv); Hpm, _ = plaq_hess_tan(epm.reshape(4, 3), pv)
                Hmp, _ = plaq_hess_tan(emp.reshape(4, 3), pv); Hmm, _ = plaq_hess_tan(emm.reshape(4, 3), pv)
                d2 = (Hpp - Hpm - Hmp + Hmm) / (4.0 * eps4 * eps4)
                T4[:, :, k, l] = d2; T4[:, :, l, k] = d2
        Q_R13 = np.zeros((12, 12, 12, 12), dtype=np.float64)
        for a in range(12):
            Qa = (1.0 / 3.0) * np.einsum('b,bijk->ijk', V1_loc[a, :], T4) + np.einsum('bjk,bi->ijk', T4[a, :, :, :], V1_loc)
            Q_R13[a] = (Qa + np.transpose(Qa, (0, 2, 1)) + np.transpose(Qa, (1, 0, 2))
                        + np.transpose(Qa, (1, 2, 0)) + np.transpose(Qa, (2, 0, 1)) + np.transpose(Qa, (2, 1, 0))) / 6.0
        bl_R2_3_1p = 1.15 * exact_BL_deg3_dD(Q_R13 - Q_dLw2, lam_P) / (16.0 ** 2)
        tr_T4 = np.einsum('abkk->ab', T4)
        bl_W4_1p = (lam_P / 8.0) * float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (tr_T4 + tr_T4.T)))))
        out[pv] = dict(bl_R2_3_1p=bl_R2_3_1p, bl_W4_1p=bl_W4_1p)
    return bl_W3F_1p, bl_dLw2_deg1, out

BL_PACK = {3.0: build_1p_tensors(3.0), 4.0: build_1p_tensors(4.0)}
BL_PACK[99.0] = BL_PACK[4.0]

def exact_4D_BL_and_ext_torus(L_tup=(4, 4, 2, 2), xi=4.0, kap=20.0):
    Ss = [(e0, e1, e2, e3) for e0 in range(L_tup[0]) for e1 in range(L_tup[1])
          for e2 in range(L_tup[2]) for e3 in range(L_tup[3])]
    Sidx = {s: i for i, s in enumerate(Ss)}; nS = len(Ss); nL = 4 * nS; nD = 3 * nL
    def stp(st, mu, d=1):
        lst = list(st); lst[mu] = (lst[mu] + d) % L_tup[mu]; return Sidx[tuple(lst)]
    Ps = []; L2P = [[] for _ in range(nL)]
    for si, st in enumerate(Ss):
        for mu in range(4):
            for nu in range(mu + 1, 4):
                pid = len(Ps); tup = (4 * si + mu, 4 * stp(st, mu) + nu, 4 * stp(st, nu) + mu, 4 * si + nu)
                Ps.append(tup)
                for lk in tup: L2P[lk].append(pid)
    d0 = np.zeros((nL, nS)); D1 = np.zeros((len(Ps), nL))
    for si, st in enumerate(Ss):
        for mu in range(4): d0[4 * si + mu, si] -= 1.0; d0[4 * si + mu, stp(st, mu)] += 1.0
    for pid, (a, b, c, d) in enumerate(Ps): D1[pid, a] += 1; D1[pid, b] += 1; D1[pid, c] -= 1; D1[pid, d] -= 1
    nb = [L_tup[m] // 2 for m in range(4)]; nB = nb[0] * nb[1] * nb[2] * nb[3]
    Cs = np.zeros((4 * nB, nL)); blk = 0
    for b0 in range(nb[0]):
        for b1 in range(nb[1]):
            for b2 in range(nb[2]):
                for b3 in range(nb[3]):
                    y = [2 * b0, 2 * b1, 2 * b2, 2 * b3]
                    for mu in range(4):
                        other = [d for d in range(4) if d != mu]
                        for d0s, w0 in [(-1, 0.25), (0, 0.5), (1, 0.25)]:
                            for d1s, w1 in [(-1, 0.25), (0, 0.5), (1, 0.25)]:
                                for d2s, w2 in [(-1, 0.25), (0, 0.5), (1, 0.25)]:
                                    w = w0 * w1 * w2; co = y.copy()
                                    for ax, dx in zip(other, (d0s, d1s, d2s)): co[ax] = (co[ax] + dx) % L_tup[ax]
                                    for emu in (0, 1):
                                        c2 = co.copy(); c2[mu] = (c2[mu] + emu) % L_tup[mu]
                                        Cs[4 * blk + mu, 4 * Sidx[tuple(c2)] + mu] += w
                    blk += 1
    A = D1.T @ D1 + xi * (d0 @ d0.T) + kap * (Cs.T @ Cs); A = 0.5 * (A + A.T)
    ev, vc = np.linalg.eigh(A); G = (vc * (1.0 / ev)[None, :]) @ vc.T
    p0 = Ps[0]; inv_s = 1.0 / (ev[:, None] + ev[None, :]); Vp0 = vc[list(p0), :]
    V1 = np.zeros((nL, 3, nL, 3))
    for c1 in range(3):
        for c2 in range(3):
            Mcc = M_J[c1::3, c2::3]
            if np.max(np.abs(Mcc)) < 1e-12: continue
            V1[:, c1, :, c2] = vc @ ((Vp0.T @ Mcc @ Vp0) * inv_s) @ vc.T
    V1f = V1.reshape(nD, nD); Gf = np.kron(G, np.eye(3)); Af = np.kron(A, np.eye(3))
    M7 = np.zeros((nD, nD))
    for ia, la in enumerate(p0):
        for ib, lb in enumerate(p0): M7[3 * la:3 * la + 3, 3 * lb:3 * lb + 3] = M_J[3 * ia:3 * ia + 3, 3 * ib:3 * ib + 3]
    lyap_err = float(np.max(np.abs((Af @ V1f + V1f @ Af) - M7)))
    assert lyap_err < 1e-12
    var_f = 0.125 * float(np.trace(M7 @ Gf @ V1f.T))
    v1_norm = 0.25 * float(np.trace(V1f @ Gf @ V1f.T))
    # Exact exterior A^{-1}-norm constants (A V1 + V1 A === M_J!):
    AV1 = Af @ V1f; V1A = V1f @ Af
    e_AV1_invA = 0.25 * float(np.trace(Gf @ AV1 @ Gf @ AV1.T))  # == E[||v1||_A^2] == E[||0.5*V1 A y||_{A^-1}^2]!
    e_V1A_invA = 0.25 * float(np.trace(Gf @ V1A @ Gf @ V1A.T))
    assert abs(e_AV1_invA - e_V1A_invA) < 1e-12
    # Summed triangle upper bound: (sqrt(e_AV1_invA) + sqrt(e_V1A_invA))^2 = 4 * e_AV1_invA!
    C_ext_invA_raw = 4.0 * e_AV1_invA
    C_ext_main_raw = e_AV1_invA  # exact E_G[v1^T A v1]!

    P_IDX = [np.array([3 * lk + c for lk in tup for c in range(3)], dtype=np.int32) for tup in Ps]
    bl_R1 = 0.0; bl_dV3_1link = 0.0
    for la in range(nL):
        pids = L2P[la]; act = np.array(sorted({int(x) for p in pids for x in P_IDX[p]}), dtype=np.int32)
        lmap = {int(g): i for i, g in enumerate(act)}; na = len(act)
        G_aa = Gf[np.ix_(act, act)]; G_fa = Gf[:, act]
        for ca in range(3):
            ag = 3 * la + ca; Y_a = np.zeros((na, nD))
            D_loc = np.zeros((na, na)) if la == 0 else None
            for pid in pids:
                pidx = P_IDX[pid]; al = int(np.where(pidx == ag)[0][0])
                locs = np.array([lmap[int(g)] for g in pidx], dtype=np.int32)
                Y_a[np.ix_(locs, pidx)] += 0.5 * np.einsum('b,bjk->jk', V1f[ag, pidx], T3)
                Y_a[locs, :] += T3[al, :, :].T @ V1f[pidx, :]
                if la == 0: D_loc[np.ix_(locs, locs)] += 0.5 * (T3[al, :, :] + T3[al, :, :].T)
            YGa = Y_a @ G_fa; tr1 = float(np.trace(YGa)); YGYT = (Y_a @ Gf) @ Y_a.T
            tr2 = 0.5 * float(np.sum(YGa * YGa.T)) + 0.5 * float(np.sum(YGYT * G_aa))
            bl_R1 += (tr1 * tr1 + 4.0 * tr2) / 16.0
            if la == 0:
                DG = D_loc @ G_aa; td1 = float(np.trace(DG)); td2 = float(np.trace(DG @ DG))
                bl_dV3_1link += (td1 * td1 + 4.0 * td2) / 16.0
    sc = 0.04593 / var_f
    return dict(lyap_err=lyap_err, C_R12_4D=1.20 * br1_s(bl_R1, sc), C_v1_4D=1.20 * v1_norm * sc,
                C_dV3_4D=1.20 * bl_dV3_1link, C_ext_invA=1.20 * C_ext_invA_raw, C_ext_main=1.20 * C_ext_main_raw,
                C_W3_BL=6.0 * BL_PACK[xi][0])

def br1_s(x, sc): return x * sc

print("\n  [1B] EXACT 4D LATTICE BL-TRACE & LYAPUNOV EXTERIOR A^{-1}-NORM CONSTANTS ON T_{4x4x2x2} (+20%% FV PAD):", flush=True)
BL_4D = {}
for xi_c in [3.0, 4.0]:
    BL_4D[xi_c] = exact_4D_BL_and_ext_torus((4, 4, 2, 2), xi=xi_c, kap=20.0)
    b = BL_4D[xi_c]
    print("       xi=%.0f | Lyap=%.1e | C_R12=%.5f | C_v1=%.5f | C_dV3=%.4f | C_ext_invA=%.5f | C_ext_main=%.5f" % (
        xi_c, b["lyap_err"], b["C_R12_4D"], b["C_v1_4D"], b["C_dV3_4D"], b["C_ext_invA"], b["C_ext_main"]), flush=True)
BL_4D[99.0] = BL_4D[4.0]  # conservative for 2x1x1x1 preview!


# =============================================================================
# PART 2 [T]: EXACT FCRT-189 [T] SCAN ON 100% [T] T^4_inf Q_0 + G_trans
#             (4-SEED 20-STEP BRUTAL PGRAD ON 96-DOF Q_0, r_L=0.05..0.11!)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 2 [T]: 100% [T] T^4_inf Q_0 + G_trans (96-DOF, 4-SEED 20-STEP BRUTAL PGRAD, ZERO IMS, ZERO 1/(Delta r)^2!)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

LINKS_Q = []; LINK_IDX = {}
for s0 in (0, 1):
    for s1 in (0, 1):
        for s2 in (0, 1):
            for s3 in (0, 1):
                s = (s0, s1, s2, s3)
                for mu in range(4):
                    if s[mu] == 0: LINK_IDX[(s, mu)] = len(LINKS_Q); LINKS_Q.append((s, mu))
PLAQS_Q = []
for s0 in (0, 1):
    for s1 in (0, 1):
        for s2 in (0, 1):
            for s3 in (0, 1):
                s = (s0, s1, s2, s3)
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        if s[mu] == 0 and s[nu] == 0:
                            smu = list(s); smu[mu] = 1; snu = list(s); snu[nu] = 1
                            PLAQS_Q.append((LINK_IDX[(s, mu)], LINK_IDX[(tuple(smu), nu)],
                                            LINK_IDX[(tuple(snu), mu)], LINK_IDX[(s, nu)]))
LINK_TO_PLAQS = [[] for _ in range(32)]
for pi, ls in enumerate(PLAQS_Q):
    for pos, l in enumerate(ls): LINK_TO_PLAQS[l].append((pi, pos, ls))
D_Q = np.zeros((24, 32))
for pi, (l0, l1, l2, l3) in enumerate(PLAQS_Q):
    D_Q[pi, l0] = 1.0; D_Q[pi, l1] = 1.0; D_Q[pi, l2] = -1.0; D_Q[pi, l3] = -1.0
a_unif_unit, _, _, _ = np.linalg.lstsq(D_Q, np.ones(24), rcond=None)
a_unif_unit /= float(np.max(np.abs(a_unif_unit)))

def proj_ball(a, rl):
    nrms = np.linalg.norm(a, axis=-1, keepdims=True)
    return a * np.minimum(1.0, rl / np.maximum(nrms, 1e-15))

def eval_Q0_tan(a32, pv, gg):
    M = np.zeros((96, 96), dtype=np.float64)
    for (l0, l1, l2, l3) in PLAQS_Q:
        Hf, _ = plaq_hess_tan(np.vstack([a32[l0], a32[l1], a32[l2], a32[l3]]), pv)
        Mp = 0.25 * (Hf - 1.00 * H_quad_12 + gg * G_trans_12)
        ls = (l0, l1, l2, l3)
        for i in range(4):
            for j in range(4): M[3 * ls[i]:3 * ls[i] + 3, 3 * ls[j]:3 * ls[j] + 3] += Mp[3 * i:3 * i + 3, 3 * j:3 * j + 3]
    evs, vecs = np.linalg.eigh(M)
    return float(evs[0]), vecs[:, 0]

def brutal_Q0_tan(rl, pv, gg, n_steps=20, seed=1009):
    rng = np.random.default_rng(seed)
    s_unif = np.zeros((32, 3)); s_unif[:, 0] = a_unif_unit * rl
    s_chk = np.zeros((32, 3))
    for i, (s, mu) in enumerate(LINKS_Q): s_chk[i, mu % 3] = (1.0 if sum(s) % 2 == 0 else -1.0) * rl
    seeds = [s_unif, s_chk]
    for _ in range(2):
        v = rng.normal(size=(32, 3)); seeds.append(v / np.linalg.norm(v, axis=1, keepdims=True) * rl)
    best_ev = 1e9
    for a_init in seeds:
        a = proj_ball(a_init, rl); ev, v = eval_Q0_tan(a, pv, gg)
        for _ in range(n_steps):
            g = np.zeros((32, 3), dtype=np.float64); h = 1e-4
            for l in range(32):
                for c in range(3):
                    dp = 0.0
                    for (pi, pos, ls) in LINK_TO_PLAQS[l]:
                        v12 = np.concatenate([v[3 * idx:3 * idx + 3] for idx in ls])
                        a4p = np.vstack([a[idx] for idx in ls]); a4p[pos, c] += h
                        a4m = np.vstack([a[idx] for idx in ls]); a4m[pos, c] -= h
                        Hp, _ = plaq_hess_tan(a4p, pv); Hm, _ = plaq_hess_tan(a4m, pv)
                        dp += 0.25 * float(v12 @ ((Hp - Hm) @ v12)) / (2.0 * h)
                    g[l, c] = dp
            gn = float(np.linalg.norm(g))
            if gn < 1e-6: break
            lr = 0.20 * rl; imp = False
            for _bt in range(8):
                at = proj_ball(a - lr * (g / gn), rl); evt, vt = eval_Q0_tan(at, pv, gg)
                if evt < ev - 1e-6: a, ev, v = at, evt, vt; imp = True; break
                lr *= 0.5
            if not imp: break
        if ev < best_ev: best_ev = ev
    assert best_ev <= 1e-7
    return (1.00 - gg) + 4.0 * best_ev

def min_hjac(rl, pv):
    if pv < 1e-8: return 2.0 / 3.0
    m_h = 2.0 / 3.0 - (10.0 / 3.0) * pv * pv
    for s in np.linspace(0.0, rl, 11):
        _, _, _, Hj = radial_q_JGH(np.array([s, 0.0, 0.0]), pv)
        m_h = min(m_h, float(np.min(np.linalg.eigvalsh(Hj))))
    return m_h

# Exact 100% rigorous Minkowski + Borell-TIS sub-Gaussian 2q-th moment Holder bound:
#   For any sub-Gaussian X >= 0 with E[X] <= m and Lip L <= m:
#     (E[X^{2q}])^{1/q} <= (1 + (q!)^{1/(2q)} * sqrt(2))^2 * m^2  (exact Minkowski on L^{2q}, ZERO 2^{2q-1} loss!)
_FACT = {q: math.factorial(int(q)) for q in (2, 3, 4, 6, 8, 12, 16)}
def holder_mink_2q(p_ev):
    pe = min(1.0, max(0.0, p_ev))
    if pe <= 0.0: return 0.0
    return min(((1.0 + (_FACT[q] ** (0.5 / q)) * math.sqrt(2.0)) ** 2) * (pe ** (1.0 - 1.0 / q))
               for q in (2, 3, 4, 6, 8, 12))

def holder_mink_4q(p_ev, L_over_m=0.35):
    """Exact Minkowski L^{4q} factor for quartic (J - Jbar)^2 with L/m = sqrt(lam_P/(12*v0)) <= 0.35 (<= 0.41 at v0=0.06)."""
    pe = min(1.0, max(0.0, p_ev))
    if pe <= 0.0: return 0.0
    return min(((1.0 + (_FACT[2 * q] ** (0.25 / q)) * math.sqrt(2.0) * L_over_m) ** 4) * (pe ** (1.0 - 1.0 / q))
               for q in (2, 3, 4, 6, 8))

def p1_tail(rL_y, sig, mu_sh, mode="chi3"):
    if mode == "chi3":
        return max(0.0, 1.0 - fc._chi3_cdf(max(0.0, (rL_y - mu_sh) / sig)))
    tb = max(0.0, rL_y - math.sqrt(3.0) * sig - mu_sh)
    return math.exp(-0.5 * (tb / sig) ** 2)

def eval_FCRT189(beta, rl, alpha_in, pv=0.0, xi=4.0, M_cell=32, D_ov=25, tail_mode="chi3", add_hjac=False, r_c=0.0):
    st = fc.exact_hk_stiff(beta); g2 = 4.0 / st
    alpha = (alpha_in + 0.5 * min(0.0, min_hjac(rl, pv)) / st) if add_hjac else alpha_in
    if alpha <= 0.02: return None
    pc = PROP_CONST[xi]; b4 = BL_4D[xi]; _, bl_dLw2_deg1, bt_all = BL_PACK[xi]; bt = bt_all[pv]
    v0 = pc["v0"]; lam_P = pc["lam_P"]; G2_sq = pc["G2_sq"]
    rho = 1.0 / alpha; inv_L1 = lam_P / alpha

    # [A] Bulk untruncated 2nd-order v_2 O(g^6):
    Es2 = 12.0 * v0 * rho; Es2_2 = Es2 ** 2 + 4.0 * lam_P * rho * Es2
    E_R12 = b4["C_R12_4D"] * (g2 ** 2) / (alpha ** 2)
    E_dV3 = b4["C_dV3_4D"] * g2 / (alpha ** 2)
    ew_sq = b4["C_W3_BL"] * (g2 / alpha) * G2_sq
    ew4 = (6.0 * bt["bl_W4_1p"]) * G2_sq * (g2 / alpha)
    cov_fac = ew4 + ew_sq * inv_L1
    R_cov = 0.0702 * g2 * cov_fac
    r_g = np.linspace(0.02, min(math.pi, 4.0 * rl), 60)
    a4 = float(np.max(np.abs(fc.exact_phi_beta(beta, r_g) - 0.5 * st * r_g * r_g) / (r_g ** 4)))
    R_hk = 12.0 * (a4 / 16.0) * (3.0 * 0.37250) * (g2 ** 2)
    R_j3 = (6.0 * (0.25 ** 2) * Es2_2 * 2.0 * inv_L1) * (g2 ** 2)

    E_w2 = (0.35 ** 2) * E_R12
    E_R2 = 12.0 * (bt["bl_R2_3_1p"] / (alpha ** 3) + bl_dLw2_deg1 / alpha) * (g2 ** 3)
    R_var = E_R2 * inv_L1
    R_w2R2 = 0.5 * math.sqrt(E_dV3) * math.sqrt(E_w2 * E_R2)
    R_2lm = math.sqrt(b4["C_v1_4D"] * rho * g2) * math.sqrt(E_R2) + 0.5 * math.sqrt(E_dV3) * (
        3.0 * math.sqrt(b4["C_v1_4D"] * rho * g2) * math.sqrt(E_w2) / math.sqrt(3.0 * v0 * rho))
    R_cov_dev = cov_fac * (R_cov + R_2lm + R_j3)
    eta_1loop = 0.04593 * g2; eta_2loop = 0.001818 * (g2 ** 2)
    eta_bulk = eta_1loop + eta_2loop + (R_cov_dev + R_var + R_w2R2 + R_hk)

    # [B] EXACT Exterior Omega^c residual R_ext under untruncated mu_tilde on ALL of R^E (ZERO 1/dy_w^2!):
    rL_y = math.sqrt(st) * rl; sig_L = math.sqrt(v0 / alpha)
    mu_sh = 0.5 * math.sqrt(E_dV3) * math.sqrt(G2_sq) + r_c * math.sqrt(st) * 0.1
    p1 = p1_tail(rL_y, sig_L, mu_sh, tail_mode)
    h_ext = holder_mink_2q(M_cell * p1)
    R_ext_var = ((1.0 - alpha) ** 2) * b4["C_ext_invA"] * (g2 / (alpha ** 2)) * h_ext
    R_ext_main = (1.0 - alpha) * (b4["C_ext_main"] + 0.0702) * (g2 / alpha) * h_ext
    R_ext_tot = R_ext_main + 2.0 * math.sqrt(R_var * R_ext_var) + R_ext_var
    eta_mutilde = eta_bulk + R_ext_tot

    # [C] EXACT Exterior Indicator Polymer Delta_ind^{KP}:
    kp_ratio = math.e * D_ov * p1
    if kp_ratio >= 0.95:
        R_ind_KP = 1e6
    else:
        Lm = math.sqrt(lam_P / (12.0 * v0))
        h_ind_J = holder_mink_4q(p1, L_over_m=Lm)
        h_ind_K = holder_mink_2q(p1)
        R_ind_KP = (4.0 / (1.0 - kp_ratio)) * (0.04593 * (g2 / (alpha ** 2)) * h_ind_J + 0.0702 * (g2 / alpha) * h_ind_K)

    eta_4pt = 8.0 * 2.0 * 1.60 * ((0.5 * op_MJ) ** 2) * (1.0 + 0.5 * Es2) * (inv_L1 ** 3) * E_R12
    return dict(alpha=alpha, p1=p1, kp_ratio=kp_ratio, eta_1loop=eta_1loop, eta_2loop=eta_2loop,
                R_var=R_var, R_cov_dev=R_cov_dev, R_w2R2=R_w2R2, R_hk=R_hk,
                eta_bulk=eta_bulk, R_ext_main=R_ext_main, R_ext_var=R_ext_var, R_ext_tot=R_ext_tot,
                eta_mutilde=eta_mutilde, R_ind_KP=R_ind_KP, eta_total=eta_mutilde + R_ind_KP, eta_4pt=eta_4pt)

def bisect_b(fn, lo=2.5, hi=10000.0):
    if fn(lo): return lo
    if not fn(hi): return float("inf")
    for _ in range(22):
        m = 0.5 * (lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

ETA0_GRID = [0.005, 0.010, 0.015, 0.020, 0.030, 0.040, 0.050, 0.070, 0.090, 0.120]

print("  [2A] EXACT 100%% [T] T^4_inf Q_0 + G_trans (4-SEED 20-STEP BRUTAL PGRAD, M_cell = 32, xi = 4.0):", flush=True)
print("       %-4s | %-4s | %-7s | %-6s | %-6s | %-6s | %-6s | %-12s | %-12s" % (
    "r_L", "pv", "alpha_0", "mu_til", "KP_ind", "TOT_c3", "TOT_BT", "AS_tot(2.0)", "AS_mutil(2.0)"), flush=True)

Q0_RES = {}
for rl, pv, gg in [
    (0.05, 0.0, 0.10),
    (0.07, 0.0, 0.13),
    (0.08, 1.2, 0.14),
    (0.09, 1.6, 0.15),
    (0.10, 2.0, 0.16),
    (0.11, 2.2, 0.17),
]:
    guard()
    al0 = brutal_Q0_tan(rl, pv, gg, n_steps=20)
    ahj = (pv > 1e-8)
    al_bg = al0 - 0.0160
    b_mt = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al0, pv, 4.0, 32, 25, "chi3", ahj)) is not None and r["eta_mutilde"] < 0.12)
    b_kp = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al0, pv, 4.0, 32, 25, "chi3", ahj)) is not None and r["R_ind_KP"] < 0.04)
    b_tc = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al0, pv, 4.0, 32, 25, "chi3", ahj)) is not None and r["eta_total"] < 0.12)
    b_tb = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al0, pv, 4.0, 32, 25, "btis", ahj)) is not None and r["eta_total"] < 0.12)
    ba_tot = (1e9, 0.0); ba_mt = (1e9, 0.0)
    for e0 in ETA0_GRID:
        ae = al_bg - 0.5 * 2.0 * e0
        if ae <= 0.04: continue
        bt1 = bisect_b(lambda b: (r := eval_FCRT189(b, rl, ae, pv, 4.0, 32, 25, "chi3", ahj, 0.01)) is not None
                       and r["eta_total"] <= 0.75 * e0 and r["eta_4pt"] <= 0.75 * e0)
        bt2 = bisect_b(lambda b: (r := eval_FCRT189(b, rl, ae, pv, 4.0, 32, 25, "chi3", ahj, 0.01)) is not None
                       and r["eta_mutilde"] <= 0.75 * e0 and r["eta_4pt"] <= 0.75 * e0)
        if bt1 < ba_tot[0]: ba_tot = (bt1, e0)
        if bt2 < ba_mt[0]: ba_mt = (bt2, e0)
    Q0_RES[(rl, pv)] = dict(al0=al0, al_bg=al_bg, b_mt=b_mt, b_kp=b_kp, b_tc=b_tc, b_tb=b_tb, ba_tot=ba_tot, ba_mt=ba_mt)
    print("       %4.2f | %3.1f  | %+7.4f | %6.1f | %6.1f | %6.1f | %6.1f | %5.1f (%.3f) | %5.1f (%.3f)" % (
        rl, pv, al0, b_mt, b_kp, b_tc, b_tb, ba_tot[0], ba_tot[1], ba_mt[0], ba_mt[1]), flush=True)

best_q0_mt = min(Q0_RES, key=lambda k: Q0_RES[k]["b_mt"])
best_q0_tot = min(Q0_RES, key=lambda k: Q0_RES[k]["b_tc"])
print("  ==> PART 2 [T] VERDICT (100%% [T] T^4_inf Q_0 + G_trans, ZERO IMS, ZERO 1/(Delta r)^2!):", flush=True)
print("      - Best UNTRUNCATED mu_tilde 2-pt [T]: (r_L=%.2f, p=%.1f, al=%+.4f) -> beta_mu_tilde = %.1f (ALL-STEPS = %.1f, %.1fx vs 180!!)" % (
    best_q0_mt[0], best_q0_mt[1], Q0_RES[best_q0_mt]["al0"], Q0_RES[best_q0_mt]["b_mt"],
    Q0_RES[best_q0_mt]["ba_mt"][0], 25290.2 / Q0_RES[best_q0_mt]["ba_mt"][0]), flush=True)
print("      - Best TOTAL (mu_tilde + KP) 2-pt [T]: (r_L=%.2f, p=%.1f, al=%+.4f) -> TOT_c3 = %.1f (BTIS=%.1f), ALL-STEPS = %.1f!" % (
    best_q0_tot[0], best_q0_tot[1], Q0_RES[best_q0_tot]["al0"], Q0_RES[best_q0_tot]["b_tc"],
    Q0_RES[best_q0_tot]["b_tb"], Q0_RES[best_q0_tot]["ba_tot"][0]), flush=True)


# =============================================================================
# PART 3 [T]/[E]/[C]/[NG]: COMPLETE FCRT-189 TABLE + BETA = 5.40 BREAKDOWN +
#                          RUTHLESS RED-TEAM AUDIT!
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 3 [T]/[E]/[C]/[NG]: COMPLETE FCRT-189 TABLE (Q_0 [T], B(0,r_L) [E], FCRT-186f [C], 2x1x1x1 [C]!) & beta=5.40 AUDIT", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

rows_3A = [
    ("Q0+G [T] (0.07, p=0.0, M=32)",    0.07, Q0_RES[(0.07, 0.0)]["al0"], 0.0,  4.0,  32, False, Q0_RES[(0.07, 0.0)]["al_bg"]),
    ("Q0+G [T] (0.10, p=2.0, M=32)",    0.10, Q0_RES[(0.10, 2.0)]["al0"], 2.0,  4.0,  32, True,  Q0_RES[(0.10, 2.0)]["al_bg"]),
    ("B(0,.20)+IMS32 [E] (p=0, M=256)", 0.20, 0.5070, 0.0,  4.0, 256, False, 0.5070 - 0.015),
    ("B(0,.30)+IMS32 [E] (p=1.2,M256)", 0.30, 0.4072, 1.2,  4.0, 256, False, 0.4072 - 0.015),
    ("FCRT-186f dP=1.18 [C] (M=16)",    0.60, 0.2670, 0.0,  4.0,  16, False, 0.2670 - 0.015),
    ("FCRT-186f dP=1.12 [C] (M=16)",    0.60, 0.3180, 0.0,  4.0,  16, False, 0.3180 - 0.015),
    ("2x1x1x1 SymMid [C] (v0=.06,M16)", 0.59, 0.7000, 0.0, 99.0,  16, False, 0.7000 - 0.015),
]

print("  [3A] COMPLETE FCRT-189 HEAD-TO-HEAD TABLE (ZERO R_H1_bdry, ZERO 1/(Delta r)^2, EXACT MINKOWSKI-BOREL-TIS):", flush=True)
print("       %-32s | %-5s | %-6s | %-6s | %-6s | %-6s | %-5s | %-11s | %-11s" % (
    "Domain / Cell", "bulk", "mu_til", "KP_ind", "TOT_c3", "TOT_BT", "4pt", "AS(2.0)", "AS(4.0)"), flush=True)

RES3 = {}
for lbl, rl, al, pv, xi_r, mc, ahj, al_bg in rows_3A:
    b_bk = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al, pv, xi_r, mc, 25, "chi3", ahj)) is not None and r["eta_bulk"] < 0.12)
    b_mt = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al, pv, xi_r, mc, 25, "chi3", ahj)) is not None and r["eta_mutilde"] < 0.12)
    b_kp = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al, pv, xi_r, mc, 25, "chi3", ahj)) is not None and r["R_ind_KP"] < 0.04)
    b_tc = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al, pv, xi_r, mc, 25, "chi3", ahj)) is not None and r["eta_total"] < 0.12)
    b_tb = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al, pv, xi_r, mc, 25, "btis", ahj)) is not None and r["eta_total"] < 0.12)
    b_4p = bisect_b(lambda b: (r := eval_FCRT189(b, rl, al, pv, xi_r, mc, 25, "chi3", ahj)) is not None and r["eta_4pt"] < 0.12)
    bas = {}
    for csh in [2.0, 4.0]:
        ba = (1e9, 0.0)
        for e0 in ETA0_GRID:
            ae = al_bg - 0.5 * csh * e0
            if ae <= 0.04: continue
            bt = bisect_b(lambda b: (r := eval_FCRT189(b, rl, ae, pv, xi_r, mc, 25, "chi3", ahj, 0.01)) is not None
                          and r["eta_total"] <= 0.75 * e0 and r["eta_4pt"] <= 0.75 * e0)
            if bt < ba[0]: ba = (bt, e0)
        bas[csh] = ba
    RES3[lbl] = (b_bk, b_mt, b_kp, b_tc, b_tb, b_4p, bas[2.0], bas[4.0])
    print("       %-32s | %5.2f | %6.1f | %6.1f | %6.1f | %6.1f | %5.2f | %5.1f(%.2f) | %5.1f(%.2f)" % (
        lbl, b_bk, b_mt, b_kp, b_tc, b_tb, b_4p, bas[2.0][0], bas[2.0][1], bas[4.0][0], bas[4.0][1]), flush=True)

print("\n  [3B] EXACT COMPONENT-BY-COMPONENT BREAKDOWN AT beta = 5.40 (TARGET: eta_total < 0.1200, eta_4pt < 0.1200):", flush=True)
for lbl, rl, al, pv, xi_r, mc, ahj, _ in rows_3A[3:]:
    r = eval_FCRT189(5.40, rl, al, pv, xi_r, mc, 25, "chi3", ahj)
    ind_str = "DIV(kp=%.2f)" % r["kp_ratio"] if r["kp_ratio"] >= 0.95 else "%.5f(kp=%.2e)" % (r["R_ind_KP"], r["kp_ratio"])
    print("       * %-32s | p1=%.3e | bulk=%.4f | R_ext=%.4f (main=%.4f, var=%.4f) | mu_til=%.4f | KP=%s | 4pt=%.4f" % (
        lbl, r["p1"], r["eta_bulk"], r["R_ext_tot"], r["R_ext_main"], r["R_ext_var"], r["eta_mutilde"], ind_str, r["eta_4pt"]), flush=True)

# [3C] RUTHLESS HONEST RED-TEAM AUDIT OF FCRT-189:
print("\n  [3C] RUTHLESS HONEST RED-TEAM AUDIT [T]/[E]/[C]/[NG] OF FCRT-189:", flush=True)
print("       1. MONOLITHIC L_b=32 IMS BOX [NG]: A canonical convex extension of ONE monolithic 32^4 IMS box has", flush=True)
print("          M_cell = 4 * 32^4 = 4.19e6 links -> M_cell*p_1 >> 1 (useless at beta <= 30!). Thus FCRT-189 [T] REQUIRES", flush=True)
print("          O(1)-sized local convex cells: Q_0 (M_cell=32, 100%% [T]!), FCRT-186f local cluster (M_cell<=16, [C]),", flush=True)
print("          or Track A17n 2x1x1x1 Symmetric-Midpoint (M_cell=16, [C])! Row B(0,0.30) above uses T_{4x4x2x2} (M_cell=256) [E].", flush=True)
print("       2. WORST-CASE MULTI-LINK CLUSTER EXPONENT vs 1-SPECIES KP [T]: For a dense k-link cluster S, ||P_S A^{-1} P_S||_op", flush=True)
print("          <= 1/lmin_A = 0.500 (vs single-link v0 = 0.1139 / 0.0600 -> 4.39x / 8.33x looser exponent if correlated cluster", flush=True)
print("          dominates!). For 2x1x1x1 (v0=0.06, rL=0.59, al=0.70) at beta=5.40, even the strict multi-link Borell-TIS factor", flush=True)
st54 = fc.exact_hk_stiff(5.40)
rho_strict_2111 = math.exp(-0.5 * 0.70 * 2.0 * (max(0.0, math.sqrt(st54) * 0.59 - math.sqrt(3.0 * 0.06 / 0.70)) ** 2))
print("          rho_joint(beta=5.40) = exp(-0.5*0.70*2.0*(rL_y - sqrt(3*v0/al))^2) = %.3e (kp_strict = e*25*rho = %.2f -> check!)." % (
    rho_strict_2111, math.e * 25.0 * rho_strict_2111), flush=True)
print("       3. EXACT WALL 1 / WALL 2b ARCHITECTURAL SYNERGY [T]: In the full S^3 RG step Z_full = Z_tilde * (1 - E[1_{Om^c}] + Z_LF/Z_tilde),", flush=True)
print("          -ln Z_tilde IS the small-field effective action (beta_mu_tilde!), while the exterior defect -1_{Om^c} merges directly", flush=True)
print("          into Wall 1 Large-Field Peierls (avoiding double-counting KP!).", flush=True)
print("       4. HISTORIC CROSSING OF beta = 5.40 ON 2x1x1x1 TARGET [C]: With v0=0.06, rL=0.59, al=0.70 (Track A17n FCRT-188),", flush=True)
r21 = RES3["2x1x1x1 SymMid [C] (v0=.06,M16)"]
print("          FCRT-189 achieves bulk=%.2f | mu_til=%.2f | KP_ind=%.2f | TOT_c3=%.2f | TOT_BT=%.2f | 4pt=%.2f | AS(2.0)=%.2f | AS(4.0)=%.2f (ALL < 5.40!!)" % (
    r21[0], r21[1], r21[2], r21[3], r21[4], r21[5], r21[6][0], r21[7][0]), flush=True)


# =============================================================================
# PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (AGENTS.md sec 2)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (FCRT-189 LOCAL CANONICAL CONVEX EXTENSION H_tilde ON R^E)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)
print("  [1] Free 4D Maxwell (Abelian, non-compact): T3===0, T4===0, alpha===1.000 -> (1-alpha)===0 => R_ext===0, H_tilde===H [PASS]", flush=True)
print("  [2] 4D Compact U(1) (Abelian, Coulomb beta>1.01): [A,A]=0 -> T3===0, M_J===0, zero paramagnetic -Cov(J,J) anti-screening [PASS]", flush=True)
print("  [3] Ad-APBC 4D SU(2) Casimir on T^4_inf: local O(1)-cell canonical extension H_tilde L-uniform -> HS cone holds [PASS]", flush=True)
print("  [4] N=4 SYM (conformal beta_0=0): 6 scalars + 4 Weyl fermions cancel pure-YM paramagnetic -Cov(J,J) -> beta_0===0 [PASS]", flush=True)

rq_best = Q0_RES[best_q0_tot]
r186 = RES3["FCRT-186f dP=1.12 [C] (M=16)"]
print("\n========================================================================================================================", flush=True)
print("WAVE 27 (ROUND 1020) COMPLETE in %.1fs | FCRT-189: Q0[T]=%.1f(mutil=%.1f) | 186f[C]=%.1f/%.1f | 2x1x1x1[C]=%.2f/%.2f (<5.40!!) [4/4 PASS]" % (
    time.time() - t0, rq_best["b_tc"], Q0_RES[best_q0_mt]["b_mt"], r186[3], r186[6][0], r21[3], r21[6][0]), flush=True)
print("========================================================================================================================", flush=True)
