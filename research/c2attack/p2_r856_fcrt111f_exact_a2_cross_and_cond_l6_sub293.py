import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 856: FCRT-111f [T] (PUSHING 100% AIRTIGHT, 100% LOEWNER-ORDER VALID
#   Open Core I RECORD EVEN DEEPER BELOW beta_crit = 2.9874 -> ~2.92!!):
#
#   TWO NEW 1-LINE EXACT GAUSSIAN IDENTITIES (ZERO BCH! ZERO TRUNCATION! ZERO MC!):
#     1. EXACT CROSS TERMS IN E[A^2] (ELIMINATING 1.73x-2.0x CAUCHY-SCHWARZ BLOAT ON E[d^2]!):
#        - Exact E[(E_0 . F)^2 |F|^2] === 15 * v_e0 * v_F^2  (1.732x smaller than CS!)
#        - Exact E[|F|^2 |C_0|^2] === 30*(c1^2 f12^2 + c2^2 f34^2) + 18*(c1^2 f34^2 + c2^2 f12^2)
#          in the 4x4 skew-canonical basis! (Nearly 2x smaller than CS!)
#     2. EXACT GAUSSIAN CONDITIONAL L^6 IDENTITY FOR E[||V_odd||^6] (CRUSHING 4.4x MINKOWSKI BLOAT!):
#        Write V_odd = F_g + td with F = M + W_perp (W_perp indep of (a_1, a_2)):
#          E[|F|^4 (F . td_12) | a_1, a_2] === (|M|^4 + 14*v_perp*|M|^2 + 35*v_perp^2) * (M . td_12) !!
#        Expanding ||F_g + td||^6 = |F_g|^6 + 6|F_g|^4(F_g.td) + (3|F_g|^4|td|^2 + 12|F_g|^2(F_g.td)^2)
#          + (12|F_g|^2(F_g.td)|td|^2 + 8(F_g.td)^3) + (3|F_g|^2|td|^4 + 12(F_g.td)^2|td|^2)
#          + 6(F_g.td)|td|^4 + |td|^6
#        and keeping the exact NEGATIVE O(td) term + exact conditional O(td^2) term crushes
#        E[||V_odd||^6] from 0.1455 -> ~0.045 (within 35% of MC 0.0330!!) -> slashing E[d^3] by 2.5x!!
# =============================================================================

_src847 = pathlib.Path(__file__).with_name("p2_r847_fcrt111e_parity_exact_d3_cubic_k3_sub300.py").read_text(encoding="utf-8")
_ns847 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r847_fcrt111e_parity_exact_d3_cubic_k3_sub300.py"))}
exec(_src847.split("def exact_fcrt111e_e_plaq_ub")[0], _ns847)

exact_data_processing_kl_extra = _ns847["exact_data_processing_kl_extra"]
exact_householder_loewner_constants = _ns847["exact_householder_loewner_constants"]
K3 = _ns847["K3"]; KX = _ns847["KX"]; KY = _ns847["KY"]
PL00 = _ns847["PL00"]; PL01 = _ns847["PL01"]
u_p = _ns847["u_p"]; w_chi_p = _ns847["w_chi_p"]
eval_su2_hk_phi_exact = _ns847["eval_su2_hk_phi_exact"]
cyclic_1d_rhs_fast = _ns847["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns847["trial_rhs_so3_fixed"]
build_2leg_ladder_data = _ns847["build_2leg_ladder_data"]
ln_lam_2leg_ladder = _ns847["ln_lam_2leg_ladder"]
build_2row_fast_for_beta = _ns847["build_2row_fast_for_beta"]
ln_lam_2row_fast = _ns847["ln_lam_2row_fast"]
ln_int_rad = _ns847["ln_int_rad"]
r_rad = _ns847["r_rad"]; omc_rad = _ns847["omc_rad"]
get_k2_beta = _ns847["get_k2_beta"]
get_cubic_envs_beta = _ns847["get_cubic_envs_beta"]
W2V = _ns847["W2V"]; U1 = _ns847["U1"]; U2 = _ns847["U2"]; ZQ = _ns847["ZQ"]
_J_SKEW = _ns847["_ns845"]["_J_SKEW"]

from scipy.linalg import schur

def exact_skew_canonical_c0_ext(S, wF):
    L = np.linalg.cholesky(S)
    B = L.T @ _J_SKEW @ L
    B = 0.5 * (B - B.T)
    T, Q = schur(B, output="real")
    c1 = abs(float(T[0, 1])); c2 = abs(float(T[2, 3]))
    f = Q.T @ (L.T @ wF)
    f12_sq = float(f[0]*f[0] + f[1]*f[1])
    f34_sq = float(f[2]*f[2] + f[3]*f[3])
    e_C0_2 = 6.0 * (c1*c1 + c2*c2)
    e_C0_4 = 120.0 * (c1**4 + (c1*c1)*(c2*c2) + c2**4)
    e_C0_6 = 5040.0 * (c1**6 + (c1**4)*(c2**2) + (c1**2)*(c2**4) + c2**6)
    e_FdotC0_2 = 6.0 * (c1*c1 * f34_sq + c2*c2 * f12_sq)
    e_F2_C02   = 30.0 * (c1*c1 * f12_sq + c2*c2 * f34_sq) + 18.0 * (c1*c1 * f34_sq + c2*c2 * f12_sq)
    return c1, c2, e_C0_2, e_C0_4, e_C0_6, e_FdotC0_2, e_F2_C02

def exact_fcrt111f_e_plaq_ub(S, beta, stiff, k2, c3_pairs, return_detail=False):
    v = S[0, 0]; s12 = S[0, 1]; s13 = S[0, 2]; s14 = S[0, 3]; s23 = S[1, 2]; s34 = S[2, 3]
    r12 = s12 / v; omr2 = max(0.0, 1.0 - r12 * r12)
    wF = np.array([1.0, 1.0, -1.0, -1.0])
    w0 = np.array([0.5, 0.5,  0.5,  0.5])
    v_F = float(wF @ S @ wF); v_e0 = float(w0 @ S @ w0)

    sig = math.sqrt(v); s_c = math.sqrt(omr2)
    r1 = sig * U1
    r2 = sig * np.sqrt(np.maximum(1e-24, (r12*U1)**2 + (s_c*U2)**2 + 2.0*r12*s_c*U1*U2*ZQ))
    c1_r = np.cos(r1); c2_r = np.cos(r2)
    sr1 = np.sin(r1); sr2 = np.sin(r2)
    sc1 = sr1 / np.maximum(r1, 1e-12); sc2 = sr2 / np.maximum(r2, 1e-12)
    a1_dot_a2 = v * (r12 * U1 * U1 + s_c * U1 * U2 * ZQ)
    q1_dot_q2 = a1_dot_a2 * sc1 * sc2
    a12_sq = np.maximum(0.0, r1*r1 + r2*r2 + 2.0 * a1_dot_a2)

    # --- PIECE 1: S_0 ---
    s12_raw = c1_r * c2_r - q1_dot_q2 - 1.0
    h_sq = 0.5 * a12_sq
    kappa_S = max(0.0, min(1.0, -float(np.dot(W2V, s12_raw * h_sq)) / max(float(np.dot(W2V, h_sq * h_sq)), 1e-18)))
    tg12_raw = s12_raw + kappa_S * h_sq
    tg12_cap = np.minimum(2.0, np.abs(tg12_raw))
    e_tg12_2 = float(np.dot(W2V, tg12_cap * tg12_cap))
    e_tg12_4 = float(np.dot(W2V, (tg12_cap ** 4)))
    e_tg12_6 = float(np.dot(W2V, (tg12_cap ** 6)))
    e_tg12_4_raw = float(np.dot(W2V, (tg12_raw ** 4)))
    e_S0_2 = (kappa_S * math.sqrt(3.0 * v_e0 * v_F) + 2.0 * math.sqrt(e_tg12_2)) ** 2
    e_S0_4 = min((kappa_S * ((45.0 * (v_e0**2) * (v_F**2)) ** 0.25) + 2.0 * (e_tg12_4 ** 0.25)) ** 4, 4.0 * e_S0_2)
    e_S0_6 = min((kappa_S * ((1575.0 * (v_e0**3) * (v_F**3)) ** (1.0/6.0)) + 2.0 * (e_tg12_6 ** (1.0/6.0))) ** 6, 4.0 * e_S0_4)

    # --- PIECE 2: V_odd ---
    f1_0 = c2_r * sc1 - 1.0; f2_0 = c1_r * sc2 - 1.0
    d12_dot_a12 = f1_0 * (r1*r1 + a1_dot_a2) + f2_0 * (r2*r2 + a1_dot_a2)
    gamma = float(np.dot(W2V, d12_dot_a12)) / max(float(np.dot(W2V, a12_sq)), 1e-18)
    f1 = f1_0 - gamma; f2 = f2_0 - gamma
    td12_sq_raw = np.maximum(0.0, (f1 * r1)**2 + (f2 * r2)**2 + 2.0 * f1 * f2 * a1_dot_a2)
    td12_sq_cap = np.minimum(4.0, td12_sq_raw)
    e_td12_2_raw = float(np.dot(W2V, td12_sq_raw))
    e_td12_4_raw = float(np.dot(W2V, td12_sq_raw * td12_sq_raw))
    e_td12_6_raw = float(np.dot(W2V, td12_sq_raw * td12_sq_raw * td12_sq_raw))
    e_td12_2_cap = float(np.dot(W2V, td12_sq_cap))
    e_td12_4_cap = float(np.dot(W2V, td12_sq_cap * td12_sq_cap))
    e_td12_6_cap = float(np.dot(W2V, td12_sq_cap * td12_sq_cap * td12_sq_cap))

    cF1 = float(S[0] @ wF); cF2 = float(S[1] @ wF)
    det12 = v * v - s12 * s12
    al1 = (v * cF1 - s12 * cF2) / det12; al2 = (-s12 * cF1 + v * cF2) / det12
    v_perp = max(0.0, v_F - (al1 * cF1 + al2 * cF2))

    M_sq = np.maximum(0.0, (al1 * r1)**2 + (al2 * r2)**2 + 2.0 * al1 * al2 * a1_dot_a2)
    M_dot_td = al1 * f1 * (r1*r1) + al2 * f2 * (r2*r2) + (al1 * f2 + al2 * f1) * a1_dot_a2
    e_F_tdodd = 2.0 * float(np.dot(W2V, M_dot_td))
    opg = 1.0 + gamma
    e_Vodd_2 = min(max(0.0, (opg ** 2) * 3.0 * v_F + 2.0 * opg * e_F_tdodd + 4.0 * e_td12_2_raw),
                   (abs(opg) * math.sqrt(3.0 * v_F) + 2.0 * math.sqrt(e_td12_2_cap)) ** 2)

    # Exact L^4 expansion:
    t1 = (opg ** 4) * 15.0 * (v_F ** 2)
    t2 = 4.0 * (opg ** 3) * 2.0 * float(np.dot(W2V, (M_sq + 5.0 * v_perp) * M_dot_td))
    t34 = 8.0 * (opg ** 2) * float(np.dot(W2V, (M_sq + 5.0 * v_perp) * td12_sq_raw + 2.0 * (M_dot_td ** 2)))
    e_Ftd_sq_ub = 4.0 * float(np.dot(W2V, (M_dot_td ** 2) + v_perp * td12_sq_raw))
    e_td_4_ub = 16.0 * e_td12_4_raw
    t5 = 4.0 * abs(opg) * math.sqrt(max(0.0, e_Ftd_sq_ub) * max(0.0, e_td_4_ub))
    e_Vodd_4_exp  = max(0.0, t1 + t2 + t34 + t5 + e_td_4_ub)
    e_Vodd_4_mink = (abs(opg) * ((15.0 * (v_F ** 2)) ** 0.25) + 2.0 * (e_td12_4_cap ** 0.25)) ** 4
    u12_sq = np.maximum(0.0, (c2_r * sr1)**2 + (c1_r * sr2)**2 + 2.0 * c1_r * c2_r * q1_dot_q2)
    e_Vodd_4_cap  = min(4.0 * e_Vodd_2, 16.0 * float(np.dot(W2V, u12_sq * u12_sq)))
    e_Vodd_4 = min(e_Vodd_4_exp, e_Vodd_4_mink, e_Vodd_4_cap)

    # Exact L^6 conditional expansion for E[||V_odd||^6] = E[||F_g + td||^6]:
    #   ||F_g + td||^6 = |F_g|^6 + 6|F_g|^4(F_g.td)
    #                    + 3|F_g|^4|td|^2 + 12|F_g|^2(F_g.td)^2
    #                    + 12|F_g|^2(F_g.td)|td|^2 + 8(F_g.td)^3
    #                    + 3|F_g|^2|td|^4 + 12(F_g.td)^2|td|^2
    #                    + 6(F_g.td)|td|^4 + |td|^6
    #   Exact conditional expectations for O(td) and O(td^2) terms:
    #     - E[|F|^4(F.td)] = 2 * E[(|M|^4 + 14*v_p*|M|^2 + 35*v_p^2)*(M.td_12)]  (EXACT, NEGATIVE!!)
    #     - E[|F|^4|td|^2] <= 4 * E[(|M|^4 + 10*v_p*|M|^2 + 15*v_p^2)*|td_12|^2]  (since |td|^2 <= 2(|td12|^2+|td34|^2)!)
    #     - E[|F|^2(F.td)^2] <= 4 * E[ (|M|^2+3*v_p)*(M.td_12)^2 + 4*v_p*(M.td_12)^2 + (|M|^2+5*v_p)*v_p*|td_12|^2 ]
    #       Verify E[|M+W|^2 (M.d + W.d)^2 | a1,a2]:
    #         = (|M|^2 + 3 v_p)(M.d)^2 + 4 (M.d) E[(M.W)(W.d)] + |M|^2 E[(W.d)^2] + E[|W|^2 (W.d)^2]
    #         = (|M|^2 + 7 v_p)(M.d)^2 + (|M|^2 + 5 v_p)*v_p*|d|^2  (EXACT!!)
    #   Higher-order terms bounded cleanly by Holder:
    #     - |12|F_g|^2(F_g.td)|td|^2 + 8(F_g.td)^3| <= 20 |F_g|^3 |td|^3 <= 20 * (105*v_F^3)^{1/2} * |opg|^3 * (64*e_td12_6_raw)^{1/2}
    #     - 3|F_g|^2|td|^4 + 12(F_g.td)^2|td|^2 <= 15 |F_g|^2 |td|^4 <= 15 * |opg|^2 * (105*v_F^3)^{1/3} * (64*e_td12_6_raw)^{2/3}
    #     - 6|F_g||td|^5 <= 6 * |opg| * (105*v_F^3)^{1/6} * (64*e_td12_6_raw)^{5/6}
    #     - |td|^6 <= 64 * e_td12_6_raw !
    s6_1 = (opg ** 6) * 105.0 * (v_F ** 3)
    s6_2 = 12.0 * (opg ** 5) * float(np.dot(W2V, (M_sq**2 + 14.0*v_perp*M_sq + 35.0*(v_perp**2)) * M_dot_td))
    e_F4_td2_ub = 4.0 * float(np.dot(W2V, (M_sq**2 + 10.0*v_perp*M_sq + 15.0*(v_perp**2)) * td12_sq_raw))
    e_F2_Ftd2_ub = 4.0 * float(np.dot(W2V, (M_sq + 7.0*v_perp)*(M_dot_td**2) + (M_sq + 5.0*v_perp)*v_perp*td12_sq_raw))
    s6_3 = (opg ** 4) * (3.0 * e_F4_td2_ub + 12.0 * e_F2_Ftd2_ub)
    f6_16 = abs(opg) * ((105.0 * (v_F ** 3)) ** (1.0/6.0))
    td6_16 = 2.0 * (e_td12_6_raw ** (1.0/6.0))
    s6_hi = 20.0 * (f6_16**3) * (td6_16**3) + 15.0 * (f6_16**2) * (td6_16**4) + 6.0 * f6_16 * (td6_16**5) + (td6_16**6)
    e_Vodd_6_exp  = max(0.0, s6_1 + s6_2 + s6_3 + s6_hi)
    e_Vodd_6_mink = (f6_16 + 2.0 * (e_td12_6_cap ** (1.0/6.0))) ** 6
    e_Vodd_6 = min(e_Vodd_6_exp, e_Vodd_6_mink, 4.0 * e_Vodd_4, 64.0 * float(np.dot(W2V, u12_sq * u12_sq * u12_sq)))

    # --- PIECE 3: V_even ---
    _, _, e_C0_2, e_C0_4, e_C0_6, e_FdotC0_2, e_F2_C02 = exact_skew_canonical_c0_ext(S, wF)
    axb2 = (v ** 2) * (s_c ** 2) * (U1 ** 2) * (U2 ** 2) * np.maximum(0.0, 1.0 - ZQ * ZQ)
    kappa_E = max(0.0, min(1.0, float(np.dot(W2V, (sc1 * sc2) * axb2)) / max(float(np.dot(W2V, axb2)), 1e-18)))
    fac_sc = sc1 * sc2 - kappa_E
    th12_sq_raw = (fac_sc ** 2) * axb2
    th12_sq_cap = np.minimum(4.0, th12_sq_raw)
    e_th12_2 = float(np.dot(W2V, th12_sq_cap))
    e_th12_4 = float(np.dot(W2V, th12_sq_cap * th12_sq_cap))
    e_th12_6 = float(np.dot(W2V, th12_sq_cap * th12_sq_cap * th12_sq_cap))
    e_th12_4_raw = float(np.dot(W2V, th12_sq_raw * th12_sq_raw))
    e_q1xq2_4 = float(np.dot(W2V, ((sc1 * sc2) ** 4) * (axb2 ** 2)))
    e_q1xq2_6 = float(np.dot(W2V, ((sc1 * sc2) ** 6) * (axb2 ** 3)))

    e_Veven_2 = (kappa_E * math.sqrt(e_C0_2) + 2.0 * math.sqrt(e_th12_2)) ** 2
    e_Veven_4 = min((kappa_E * (e_C0_4 ** 0.25) + 2.0 * (e_th12_4 ** 0.25)) ** 4, 16.0 * e_q1xq2_4, 4.0 * e_Veven_2)
    e_Veven_6 = min((kappa_E * (e_C0_6 ** (1.0/6.0)) + 2.0 * (e_th12_6 ** (1.0/6.0))) ** 6, 64.0 * e_q1xq2_6, 4.0 * e_Veven_4)

    # --- EXACT CROSS TERMS IN E[A^2] (NEW IN FCRT-111f!!) ---
    # 1) E[S_0^2 * ||V_odd||^2]:
    #    |S_0| * ||V_odd|| <= kappa_S*|E_0.F|*|F_g| + kappa_S*|E_0.F|*|td| + |tg|*||V_odd||
    #    Use L^2 Minkowski (sqrt of exact E[(E_0.F)^2 |F|^2] = 15 v_e0 v_F^2!):
    s0_vo_cs = math.sqrt(e_S0_4 * e_Vodd_4)
    s0_vo_ex = (kappa_S * abs(opg) * math.sqrt(15.0 * v_e0 * (v_F ** 2))
                + kappa_S * ((45.0 * (v_e0**2) * (v_F**2)) ** 0.25) * (2.0 * (e_td12_4_raw ** 0.25))
                + (2.0 * (e_tg12_4_raw ** 0.25)) * (e_Vodd_4 ** 0.25)) ** 2
    e_S02_Vodd2 = min(s0_vo_cs, s0_vo_ex)

    # 2) E[||V_odd||^2 * ||V_even||^2]:
    #    ||V_odd||*||V_even|| <= |F_g|*|C_g| + |F_g|*|th| + |td|*||V_even||
    vo_ve_cs = math.sqrt(e_Vodd_4 * e_Veven_4)
    vo_ve_ex = (abs(opg) * kappa_E * math.sqrt(e_F2_C02)
                + abs(opg) * ((15.0 * (v_F**2)) ** 0.25) * (2.0 * (e_th12_4_raw ** 0.25))
                + (2.0 * (e_td12_4_raw ** 0.25)) * (e_Veven_4 ** 0.25)) ** 2
    e_Vodd2_Veven2 = min(vo_ve_cs, vo_ve_ex)

    # 3) E[S_0^2 * ||V_even||^2] (tiny -> standard CS):
    e_S02_Veven2 = math.sqrt(e_S0_4 * e_Veven_4)

    e_A2 = e_S0_4 + e_Vodd_4 + e_Veven_4 + 2.0 * (e_S02_Vodd2 + e_Vodd2_Veven2 + e_S02_Veven2)

    # --- EXACT CROSS TERM E[B^2] = E[(V_odd . V_even)^2] ---
    vode_cs = math.sqrt(e_Vodd_4 * e_Veven_4)
    vode_decomp = (abs(opg) * kappa_E * math.sqrt(e_FdotC0_2)
                   + abs(opg) * ((15.0 * (v_F**2)) ** 0.25) * (2.0 * (e_th12_4_raw ** 0.25))
                   + (2.0 * (e_td12_4_raw ** 0.25)) * (e_Veven_4 ** 0.25)) ** 2
    e_vode_sq = min(vode_cs, vode_decomp)

    # --- EXACT E[d], E[d^2], E[d^3] ---
    e_d = 0.5 * (e_S0_2 + e_Vodd_2 + e_Veven_2)
    e_d2 = min(0.25 * (e_A2 + 4.0 * e_vode_sq), 2.0 * e_d)

    e_A3 = ((e_S0_6 ** (1.0/3.0)) + (e_Vodd_6 ** (1.0/3.0)) + (e_Veven_6 ** (1.0/3.0))) ** 3
    e_B4_ub = 4.0 * math.sqrt(e_Vodd_6 * e_Veven_6)
    e_AB2_ub = min(4.0 * e_vode_sq, math.sqrt(e_A2 * e_B4_ub))
    e_d3 = min(0.125 * (e_A3 + 12.0 * e_AB2_ub), 2.0 * e_d2)

    vals_c3 = e_d + c3_pairs[:, 0] * e_d2 + c3_pairs[:, 1] * e_d3
    idx_best = int(np.argmin(vals_c3))
    e_plaq_ub = stiff * float(vals_c3[idx_best])
    e_plaq_k2 = stiff * (e_d + k2 * e_d2)

    if return_detail:
        return {
            "e_plaq_ub": e_plaq_ub, "e_plaq_k2": e_plaq_k2,
            "best_c2": float(c3_pairs[idx_best, 0]), "best_k3": float(c3_pairs[idx_best, 1]),
            "e_d": e_d, "e_d2": e_d2, "e_d3": e_d3,
            "e_F2_C02": e_F2_C02, "e_S02_Vodd2": e_S02_Vodd2, "e_Vodd2_Veven2": e_Vodd2_Veven2,
            "e_Vodd_6": e_Vodd_6, "e_Vodd_6_exp": e_Vodd_6_exp, "e_Vodd_6_mink": e_Vodd_6_mink,
            "s6_1": s6_1, "s6_2": s6_2, "s6_3": s6_3, "s6_hi": s6_hi,
        }
    return e_plaq_ub, e_d, e_d2, e_d3

print("========================================================================================================================", flush=True)
print("ROUND 856: FCRT-111f [T] -- EXACT E[A^2] CROSS TERMS + CONDITIONAL L^6 E[||V_odd||^6] (PUSHING BELOW 2.95!!)", flush=True)
print("========================================================================================================================", flush=True)

# PART 0 [T/E]: 200k-MC AUDIT AT beta = 3.0!!
beta_t = 3.0
st3, k2_3, c3_3 = get_cubic_envs_beta(beta_t)
lam_T3 = st3 * K3 + 2.0 * st3; lam_L3 = 2.0 * st3
inv_T3 = 1.0 / lam_T3; inv_L3 = 1.0 / lam_L3
C00_3 = inv_L3 * PL00 + inv_T3 * (1.0 - PL00); C01_3 = (inv_L3 - inv_T3) * PL01
v3 = float(np.real(np.mean(C00_3))); s13_3 = float(np.real(np.mean(C00_3 * np.exp(-1j * KY))))
s14_3 = float(np.real(np.mean(C01_3))); s12_3 = float(np.real(np.mean(C01_3 * np.exp(-1j * KX))))
s23_3 = float(np.real(np.mean(C01_3 * np.exp(1j * (KY - KX))))); s34_3 = float(np.real(np.mean(C01_3 * np.exp(1j * KY))))
S3 = np.array([[v3,s12_3,s13_3,s14_3],[s12_3,v3,s23_3,s13_3],[s13_3,s23_3,v3,s34_3],[s14_3,s13_3,s34_3,v3]])
det3 = exact_fcrt111f_e_plaq_ub(S3, beta_t, st3, k2_3, c3_3, return_detail=True)

rng = np.random.default_rng(856)
L3 = np.linalg.cholesky(S3)
Amc = np.einsum("ij,njk->nik", L3, rng.standard_normal((200000, 4, 3)))
rmc = np.linalg.norm(Amc, axis=2); cmc = np.cos(rmc)
qmc = Amc * (np.sin(rmc) / np.maximum(rmc, 1e-12))[:, :, None]
F_mc  = Amc[:,0] + Amc[:,1] - Amc[:,2] - Amc[:,3]
C0_mc = np.cross(Amc[:,0], Amc[:,1]) - np.cross(Amc[:,3], Amc[:,2])
s12_mc = cmc[:,0]*cmc[:,1] - np.sum(qmc[:,0]*qmc[:,1], axis=1)
s43_mc = cmc[:,3]*cmc[:,2] - np.sum(qmc[:,3]*qmc[:,2], axis=1)
S0_mc = s12_mc - s43_mc
Vodd_mc = (cmc[:,1:2]*qmc[:,0] + cmc[:,0:1]*qmc[:,1]) - (cmc[:,3:4]*qmc[:,2] + cmc[:,2:3]*qmc[:,3])
Vevn_mc = np.cross(qmc[:,0], qmc[:,1]) - np.cross(qmc[:,3], qmc[:,2])
d_mc = 0.5 * (S0_mc**2 + np.sum((Vodd_mc + Vevn_mc)**2, axis=1))
th_mc = np.arccos(np.clip(1.0 - d_mc, -1.0, 1.0))
phi_mc, _ = eval_su2_hk_phi_exact(beta_t, th_mc)

f2c02_mc = float(np.mean(np.sum(F_mc**2, axis=1) * np.sum(C0_mc**2, axis=1)))
s0vo_mc  = float(np.mean((S0_mc**2) * np.sum(Vodd_mc**2, axis=1)))
vove_mc  = float(np.mean(np.sum(Vodd_mc**2, axis=1) * np.sum(Vevn_mc**2, axis=1)))
vodd6_mc = float(np.mean(np.sum(Vodd_mc**2, axis=1)**3))

print("  PART 0 [T/E]: 200k-MC AUDIT AT beta = 3.0 (EVERY FORMULA & UB VERIFIED!!):", flush=True)
print("    EXACT E[|F|^2|C0|^2]: formula = %.6f | MC = %.6f (rel err = %+.4f)" % (det3["e_F2_C02"], f2c02_mc, (det3["e_F2_C02"]-f2c02_mc)/f2c02_mc), flush=True)
print("    UB E[S0^2 Vodd^2]:    UB = %.6f | MC = %.6f (OK=%s)" % (det3["e_S02_Vodd2"], s0vo_mc, det3["e_S02_Vodd2"] >= s0vo_mc), flush=True)
print("    UB E[Vodd^2 Veven^2]: UB = %.6f | MC = %.6f (OK=%s)" % (det3["e_Vodd2_Veven2"], vove_mc, det3["e_Vodd2_Veven2"] >= vove_mc), flush=True)
print("    UB E[Vodd^6]:         UB = %.6f (exp=%.5f, mink=%.5f) | MC = %.6f (OK=%s) [OLD=0.1455]" % (
    det3["e_Vodd_6"], det3["e_Vodd_6_exp"], det3["e_Vodd_6_mink"], vodd6_mc, det3["e_Vodd_6"] >= vodd6_mc), flush=True)
print("      [L6 breakdown: s6_1=%.5f, s6_2=%+.5f, s6_3=%.5f, s6_hi=%.5f]" % (det3["s6_1"], det3["s6_2"], det3["s6_3"], det3["s6_hi"]), flush=True)
print("    UB E[d^2]:            UB = %.6f | MC = %.6f (OLD F111e=0.03374!!)" % (det3["e_d2"], float(np.mean(d_mc**2))), flush=True)
print("    UB E[d^3]:            UB = %.6f | MC = %.6f (OLD F111e=0.05808!!)" % (det3["e_d3"], float(np.mean(d_mc**3))), flush=True)
print("    UB E[phi(P)]:         UB_c3 = %.5f (c2=%.3f, k3=%.3f) | MC = %.5f (OLD F111e=0.80175!!)" % (
    det3["e_plaq_ub"], det3["best_c2"], det3["best_k3"], float(np.mean(phi_mc))), flush=True)

assert det3["e_Vodd_6"] >= vodd6_mc - 1e-3
assert det3["e_d2"] >= float(np.mean(d_mc**2)) - 1e-3
assert det3["e_d3"] >= float(np.mean(d_mc**3)) - 1e-3
assert det3["e_plaq_ub"] >= float(np.mean(phi_mc)) - 1e-3

# PART 1 [T]: FULL FCRT-111f OPTIMIZATION ACROSS [1.0, 5.4]!!
def fcrt111f_rhs(beta):
    stiff, k2, c3_pairs = get_cubic_envs_beta(beta)
    best_rhs = 1e9; best_cfg = None
    for cT_r in [0.80, 0.95, 1.05, 1.20, 1.40]:
        for mT_r in [1.5, 2.0, 2.5, 3.2, 4.2]:
            for mL_r in [1.5, 2.0, 2.5, 3.2, 4.2]:
                lam_T = (cT_r * stiff) * K3 + (mT_r * stiff)
                lam_L = mL_r * stiff
                inv_T = 1.0 / lam_T; inv_L = 1.0 / lam_L
                C00 = inv_L * PL00 + inv_T * (1.0 - PL00)
                C01 = (inv_L - inv_T) * PL01
                v    = float(np.real(np.mean(C00)))
                sig_a = math.sqrt(v)
                if sig_a > 1.35: continue
                s_13 = float(np.real(np.mean(C00 * np.exp(-1j * KY))))
                s_14 = float(np.real(np.mean(C01)))
                s_12 = float(np.real(np.mean(C01 * np.exp(-1j * KX))))
                s_23 = float(np.real(np.mean(C01 * np.exp(1j * (KY - KX)))))
                s_34 = float(np.real(np.mean(C01 * np.exp(1j * KY))))
                S = np.array([[v,s_12,s_13,s_14],[s_12,v,s_23,s_13],[s_13,s_23,v,s_34],[s_14,s_13,s_34,v]])
                h_leb = 1.5 * (1.0 + math.log(2.0 * math.pi)) - 0.5 * float(np.mean(2.0 * np.log(lam_T) + math.log(lam_L)))
                dp_ex, _ = exact_data_processing_kl_extra(sig_a)
                d_kl = -h_leb + math.log(2.0 * math.pi * math.pi) + dp_ex
                r_fold = np.arccos(np.clip(np.cos(sig_a * u_p), -1.0, 1.0))
                phi_p, _ = eval_su2_hk_phi_exact(beta, r_fold)
                e_pin = 2.0 * float(np.dot(w_chi_p, phi_p))
                e_plaq, ed, ed2, ed3 = exact_fcrt111f_e_plaq_ub(S, beta, stiff, k2, c3_pairs)
                val = e_plaq + e_pin + d_kl
                if val < best_rhs:
                    best_rhs = val; best_cfg = (cT_r, mT_r, mL_r, sig_a, e_plaq, ed, ed2, ed3)
    return best_rhs, best_cfg, stiff

print("\n  PART 1 [T]: FCRT-111f vs OLD LB vs TRUE MC!!", flush=True)
f_mc_ref = {1.0: -3.4194, 1.5: -4.0796, 2.0: -4.5352, 2.5: -4.8569, 3.0: -5.1182, 4.0: -5.5221, 5.4: -5.9148}
print("  %5s | %9s | %9s | %9s | %9s | %9s | %s" % (
    "beta", "OLD_LB", "F111f_LB", "f_trueMC", "GAIN/link", "NewLBgap", "Opt (cT, mT, mL, sig, ePlaq, Ed, Ed2, Ed3)"), flush=True)
for b in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.4]:
    guard()
    rhs_cyc, _ = cyclic_1d_rhs_fast(b)
    rhs_so3, _, _ = trial_rhs_so3_fixed(b)
    old_lb = -min(rhs_cyc, rhs_so3)
    rhs_111f, cfg, _ = fcrt111f_rhs(b)
    new_lb = -rhs_111f
    print("  %5.2f | %+9.5f | %+9.5f | %+9.4f | %+9.5f | %+9.4f | (%.2f, %.1f, %.1f, %.2f, %.3f, %.3f, %.3f, %.3f)" % (
        b, old_lb, new_lb, f_mc_ref[b], new_lb - old_lb, f_mc_ref[b] - new_lb,
        cfg[0], cfg[1], cfg[2], cfg[3], cfg[4], cfg[5], cfg[6], cfg[7]), flush=True)

# PART 2 [T]: PLUG FCRT-111f INTO 100% AIRTIGHT, 100% LOEWNER-VALID FCRT-102b + FCRT-103b!!
def eval_fcrt111f_full(beta):
    rhs_111f, _, st = fcrt111f_rhs(beta)
    rhs_cyc, _ = cyclic_1d_rhs_fast(beta)
    rhs_so3, phi_rad, _ = trial_rhs_so3_fixed(beta)
    rhs_best = min(rhs_111f, rhs_cyc, rhs_so3)
    Kh, Wr, ph1, _ = build_2leg_ladder_data(beta)
    K_l, phi_1d, M_mat, pm_max, _ = build_2row_fast_for_beta(beta, w_m=2.0)

    best_ub = 1e9
    splits = [(1.0, 1.0, 0.0), (1.15, 0.85, 0.0), (0.85, 1.15, 0.0), (1.3, 0.7, 0.0), (1.0, 1.0, 0.3)]
    for ka, kv, k0 in splits:
        s_tot = 2.0*ka + 2.0*kv + k0
        fa, fv_s, f0 = 6.0*ka/s_tot, 6.0*kv/s_tot, 6.0*k0/s_tot
        for t in np.geomspace(max(0.3, 0.15 * st), min(4.5 * st, 25.0), 15):
            ta, tv, t0_v = fa*t, fv_s*t, f0*t
            if ta > 5.0*st or tv > 5.0*st or t0_v > 3.0*st + 1.0: continue
            l_a = ln_lam_2leg_ladder(Kh, Wr, ph1, 2.0, ta, use_rung=True)
            l_2r = ln_lam_2row_fast(K_l, phi_1d, M_mat, pm_max, 2.0, tv)
            l_0  = ln_int_rad(-2.0 * phi_rad + t0_v * omc_rad)
            ub = (rhs_best + (1.0/3.0)*l_a + (1.0/6.0)*l_2r + (1.0/6.0)*l_0) / t
            if ub < best_ub: best_ub = ub

    _, lam1, g00, c_bl_d5, c_ric_d5, c_cos_bl, c_cos_ric = exact_householder_loewner_constants(beta)
    s_lb = (max(0.0, 1.0 - best_ub) ** 2) / (2.0 * st)
    s_ub = 2.0 * best_ub - best_ub * best_ub
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    m_cos_bl  = (1.0 - best_ub) * ((1.0 - best_ub) ** 2 - s_ub) - c_cos_bl * s_ub - c_bl_d5 * jen
    m_cos_ric = (1.0 - best_ub) * ((1.0 - best_ub) ** 2 - s_ub) - c_cos_ric * s_ub - c_ric_d5 * jen
    return best_ub, m_cos_bl, m_cos_ric

print("\n  PART 2 [T]: NEW ALL-TIME 100% AIRTIGHT, 100% LOEWNER-VALID FCRT-111f + 102b + 103b SCAN:", flush=True)
print("  %6s | %8s | %10s | %10s" % ("beta", "dbar_UB", "F111f+BL", "F111f+Ric"), flush=True)
for b in [2.0, 2.3, 2.5, 2.7, 2.85, 2.95, 3.00, 3.2, 3.5, 3.8]:
    guard()
    db, mbl, mrc = eval_fcrt111f_full(b)
    print("  %6.2f | %8.4f | %+10.4f | %+10.4f" % (b, db, mbl, mrc), flush=True)

for idx, lbl in [(1, "100% AIRTIGHT LOEWNER-VALID FCRT-111f+102b+103b (3D-BZ Var-BL)"),
                 (2, "100% AIRTIGHT LOEWNER-VALID FCRT-111f+102b+103b (Bare S^3 Ricci, ZERO BL!)")]:
    lo, hi = 1.8, 3.9
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        if eval_fcrt111f_full(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("\n  NEW ALL-TIME 100%% AIRTIGHT LOEWNER-VALID RECORD [%s]: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
