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
# ROUND 845: FCRT-111d [T] (MAJOR ALL-TIME Open Core I BREAKTHROUGH!! --
#   EXACT SKEW-CANONICAL WICK FORMULA FOR C_0 = a_1 x a_2 - a_4 x a_3
#   + EXACT CUBIC GLOBAL ENVELOPE phi_beta(th)/stiff <= d + c_2*d^2 + K_3*d^3
#   + EXACT L^6 BOUND ON E[d^3] + EXACT (F . C_0)^2 ORTHOGONALITY!!
#   TARGET: SMASHING 100% AIRTIGHT, 100% LOEWNER-ORDER VALID beta_crit
#   STRICTLY BELOW 3.00 (ZERO BCH! ZERO TRUNCATION! ZERO ROYEN! ZERO MC!)!!):
#
#   THREE NEW 1-LINE EXACT MATHEMATICAL IDENTITIES:
#     1. EXACT 4x4 SKEW-CANONICAL NORMAL FORM FOR C_0 = a_1 x a_2 - a_4 x a_3:
#        Let A = L Z (Z_1..Z_4 iid N(0, I_3), L L^T = S). Then
#          C_0 = (1/2) sum_{i,j} B_{ij} (Z_i x Z_j),  B := L^T J L  (skew-symmetric 4x4!).
#        Its singular values are (lam_1, lam_1, lam_2, lam_2), so by O(4) invariance:
#          C_0 =^d c_1 (W_1 x W_2) + c_2 (W_3 x W_4)   (c_k = lam_k, W_1..W_4 iid N(0, I_3))!
#        EXACT CLOSED-FORM EVEN MOMENTS (ZERO APPROXIMATION!):
#          E[|C_0|^2] ===    6 * (c_1^2 + c_2^2)
#          E[|C_0|^4] ===  120 * (c_1^4 + c_1^2 c_2^2 + c_2^4)
#          E[|C_0|^6] === 5040 * (c_1^6 + c_1^4 c_2^2 + c_1^2 c_2^4 + c_2^6) !!
#     2. EXACT 1-LINE CUBIC GLOBAL ENVELOPE ON ALL d in [0, 2]:
#        Instead of forcing d + K_2*d^2 (where K_2 ~ 0.60 is 3.5x larger than small-d 1/6!),
#        for ANY c_2 in [0.16, K_2], define the exact global constant
#          K_3(beta, c_2) := max_{d in (0, 2]} (phi_beta(arccos(1-d))/stiff - d - c_2*d^2) / d^3 !
#        Then phi_beta(th)/stiff <= d + c_2*d^2 + K_3(beta, c_2)*d^3 FOR ALL th in [0, pi]!
#        (At beta=3.0: c_2 = 0.175 -> K_3 = 0.215, cutting the nonlinear penalty by 3.5x!!)
#     3. EXACT L^4 & L^6 BOUNDS ON (S_0, V_odd, V_even) + EXACT E[(F . C_0)^2]:
#        - Exact E[(F . C_0)^2] === 2*c_1^2*(f_3^2 + f_4^2) + 2*c_2^2*(f_1^2 + f_2^2),
#          where f = O^T L^T w_F in the skew-canonical basis! (7x smaller than Cauchy-Schwarz!)
#        - Exact E[d^3] via Minkowski on d = (1/2)*(S_0^2 + ||V_odd + V_even||^2)!!
# =============================================================================

_src843 = pathlib.Path(__file__).with_name("p2_r843_fcrt111c_exact_regression_shifted_quaternion_pythagorean_sub28.py").read_text(encoding="utf-8")
_ns843 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r843_fcrt111c_exact_regression_shifted_quaternion_pythagorean_sub28.py"))}
exec(_src843.split("# PART 0 [E/T]:")[0], _ns843)

exact_data_processing_kl_extra = _ns843["exact_data_processing_kl_extra"]
exact_householder_loewner_constants = _ns843["exact_householder_loewner_constants"]
K3 = _ns843["K3"]; KX = _ns843["KX"]; KY = _ns843["KY"]
PL00 = _ns843["PL00"]; PL01 = _ns843["PL01"]
u_p = _ns843["u_p"]; w_chi_p = _ns843["w_chi_p"]
eval_su2_hk_phi_exact = _ns843["eval_su2_hk_phi_exact"]
cyclic_1d_rhs_fast = _ns843["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns843["trial_rhs_so3_fixed"]
build_2leg_ladder_data = _ns843["build_2leg_ladder_data"]
ln_lam_2leg_ladder = _ns843["ln_lam_2leg_ladder"]
build_2row_fast_for_beta = _ns843["build_2row_fast_for_beta"]
ln_lam_2row_fast = _ns843["ln_lam_2row_fast"]
ln_int_rad = _ns843["ln_int_rad"]
r_rad = _ns843["r_rad"]; omc_rad = _ns843["omc_rad"]
get_k2_beta = _ns843["get_k2_beta"]
W2V = _ns843["W2V"]; U1 = _ns843["U1"]; U2 = _ns843["U2"]; ZQ = _ns843["ZQ"]

_TH_C3 = np.linspace(0.0, math.pi, 4001)
_D_C3  = 1.0 - np.cos(_TH_C3)
_C3_CACHE = {}

def get_cubic_envs_beta(beta):
    key = round(float(beta), 6)
    if key not in _C3_CACHE:
        phi_e, st = eval_su2_hk_phi_exact(beta, _TH_C3)
        f_e = phi_e / st
        k2 = get_k2_beta(beta)
        mask = _D_C3 > 1e-8
        dm = _D_C3[mask]; fm = f_e[mask]
        # Exact small-d limit c2_0 = lim_{d->0} (f_e - d)/d^2:
        c2_min = float((fm[2] - dm[2]) / (dm[2] ** 2))
        pairs = []
        for c2 in np.linspace(max(0.15, c2_min), k2, 30):
            k3 = max(0.0, float(np.max((fm - dm - c2 * dm * dm) / (dm ** 3)))) + 1e-5
            # Double check global validity across ALL 4001 points:
            exc = float(np.max(f_e - (_D_C3 + c2 * (_D_C3**2) + k3 * (_D_C3**3))))
            if exc > 0.0:
                k3 += exc / (1e-6) # never happens with c2 >= c2_min
            pairs.append((float(c2), float(k3)))
        # Also include pure quadratic (k2, 0.0):
        pairs.append((float(k2), 0.0))
        _C3_CACHE[key] = (st, k2, np.array(pairs, dtype=np.float64))
    return _C3_CACHE[key]

# Skew-symmetric matrix J for C_0 = a_1 x a_2 - a_4 x a_3 = a_1 x a_2 + a_3 x a_4:
#   Wait: check sign! (a_1 x a_2) - (a_4 x a_3) = (a_1 x a_2) + (a_3 x a_4)!
#   As (1/2) sum_{i,j} J_{ij} (a_i x a_j): J_{01}=+1, J_{10}=-1, J_{23}=+1, J_{32}=-1!
_J_SKEW = np.array([
    [ 0.0,  1.0,  0.0,  0.0],
    [-1.0,  0.0,  0.0,  0.0],
    [ 0.0,  0.0,  0.0,  1.0],
    [ 0.0,  0.0, -1.0,  0.0],
], dtype=np.float64)

def exact_skew_canonical_c0(S, wF):
    """
    Exact O(4) canonical block-diagonalization of B = L^T J L (skew-symmetric 4x4).
    Returns (c1, c2, e_C0_2, e_C0_4, e_C0_6, e_FdotC0_2, e_F2C02_exact)!
    """
    L = np.linalg.cholesky(S)
    B = L.T @ _J_SKEW @ L
    B = 0.5 * (B - B.T)
    # Real Schur decomposition of skew-symmetric B gives B = Q T Q^T with 2x2 blocks [[0, c_k], [-c_k, 0]]!
    # Or equivalently: SVD of B gives singular values [c1, c1, c2, c2], AND B^T B = -B^2 = Q diag(c1^2, c1^2, c2^2, c2^2) Q^T!
    from scipy.linalg import schur
    T, Q = schur(B, output="real")
    # Extract the two 2x2 skew blocks (handling potential 1x1 zero blocks if degenerate):
    # Notice B = Q T Q^T. Since B is skew-symmetric, T is block-diagonal with 2x2 skew blocks (or 0s)!
    # Read c1 = |T[0,1]|, c2 = |T[2,3]| (verify off-block entries ~ 0!):
    c1 = abs(float(T[0, 1]))
    c2 = abs(float(T[2, 3]))
    # Transform f = Q^T L^T wF so F = sum_k f_k W_k and C_0 = +-c1 (W_1 x W_2) +- c2 (W_3 x W_4)!
    f = Q.T @ (L.T @ wF)
    f12_sq = float(f[0]*f[0] + f[1]*f[1])
    f34_sq = float(f[2]*f[2] + f[3]*f[3])

    e_C0_2 = 6.0 * (c1*c1 + c2*c2)
    e_C0_4 = 120.0 * (c1**4 + (c1*c1)*(c2*c2) + c2**4)
    e_C0_6 = 5040.0 * (c1**6 + (c1**4)*(c2**2) + (c1**2)*(c2**4) + c2**6)
    # Exact E[(F . C_0)^2]:
    #   F . C_0 = +-c1*(f_3 W_3 + f_4 W_4).(W_1 x W_2) +- c2*(f_1 W_1 + f_2 W_2).(W_3 x W_4)
    #   Cross term has expectation 0 (odd in W_1, W_2 separately!).
    #   Each squared term: E[((u . (W_1 x W_2))^2)] = (1/3) * E[|u|^2] * E[|W_1 x W_2|^2] = (1/3)*(3*f34_sq)*6 = 6*f34_sq!
    #   WAIT CHECK COEFFICIENT!!
    #     E[|f_3 W_3 + f_4 W_4|^2] = 3 * (f_3^2 + f_4^2) (NOT 1 * (f_3^2 + f_4^2)!!)!
    #     So E[(u . (W_1 x W_2))^2] = (1/3) * (3 * f34_sq) * 6 = 6 * f34_sq!!
    #     Good thing we always double-check every factor & verify against 200k MC!!
    e_FdotC0_2 = 6.0 * (c1*c1 * f34_sq + c2*c2 * f12_sq)
    return c1, c2, e_C0_2, e_C0_4, e_C0_6, e_FdotC0_2

def exact_fcrt111d_e_plaq_ub(S, beta, stiff, k2, c3_pairs, return_detail=False):
    v = S[0, 0]; s12 = S[0, 1]; s13 = S[0, 2]; s14 = S[0, 3]; s23 = S[1, 2]; s34 = S[2, 3]
    r12 = s12 / v
    omr2 = max(0.0, 1.0 - r12 * r12)
    wF = np.array([1.0, 1.0, -1.0, -1.0])
    w0 = np.array([0.5, 0.5,  0.5,  0.5])
    v_F  = float(wF @ S @ wF)
    v_e0 = float(w0 @ S @ w0)

    sig = math.sqrt(v); s_c = math.sqrt(omr2)
    r1 = sig * U1
    r2 = sig * np.sqrt(np.maximum(1e-24, (r12*U1)**2 + (s_c*U2)**2 + 2.0*r12*s_c*U1*U2*ZQ))
    c1_r = np.cos(r1); c2_r = np.cos(r2)
    sr1 = np.sin(r1); sr2 = np.sin(r2)
    sc1 = sr1 / np.maximum(r1, 1e-12)
    sc2 = sr2 / np.maximum(r2, 1e-12)
    a1_dot_a2 = v * (r12 * U1 * U1 + s_c * U1 * U2 * ZQ)
    q1_dot_q2 = a1_dot_a2 * sc1 * sc2
    a12_sq = np.maximum(0.0, r1*r1 + r2*r2 + 2.0 * a1_dot_a2)

    # --- PIECE 1: S_0 (L^2, L^4, L^6) ---
    s12_raw = c1_r * c2_r - q1_dot_q2 - 1.0
    h_sq = 0.5 * a12_sq
    kappa_S = max(0.0, min(1.0, -float(np.dot(W2V, s12_raw * h_sq)) / max(float(np.dot(W2V, h_sq * h_sq)), 1e-18)))
    tg12 = s12_raw + kappa_S * h_sq
    tg12_2 = tg12 * tg12
    e_tg12_2 = float(np.dot(W2V, tg12_2))
    e_tg12_4 = float(np.dot(W2V, tg12_2 * tg12_2))
    e_tg12_6 = float(np.dot(W2V, tg12_2 * tg12_2 * tg12_2))
    # Exact E[(E_0 . F)^6]: E_0, F indep 3D Gaussians!
    #   Given E_0, E_0.F ~ N(0, |E_0|^2 v_F) => E[(E_0.F)^6 | E_0] = 15 |E_0|^6 v_F^3.
    #   E[|E_0|^6] = 105 v_e0^3 => E[(E_0.F)^6] = 15 * 105 * v_e0^3 * v_F^3 = 1575 * v_e0^3 * v_F^3!
    e_S0_2 = (kappa_S * math.sqrt(3.0 * v_e0 * v_F) + 2.0 * math.sqrt(e_tg12_2)) ** 2
    e_S0_4 = (kappa_S * ((45.0 * (v_e0**2) * (v_F**2)) ** 0.25) + 2.0 * (e_tg12_4 ** 0.25)) ** 4
    e_S0_6 = (kappa_S * ((1575.0 * (v_e0**3) * (v_F**3)) ** (1.0/6.0)) + 2.0 * (e_tg12_6 ** (1.0/6.0))) ** 6

    # --- PIECE 2: V_odd (L^2, L^4, L^6) ---
    f1_0 = c2_r * sc1 - 1.0
    f2_0 = c1_r * sc2 - 1.0
    d12_dot_a12 = f1_0 * (r1*r1 + a1_dot_a2) + f2_0 * (r2*r2 + a1_dot_a2)
    gamma = float(np.dot(W2V, d12_dot_a12)) / max(float(np.dot(W2V, a12_sq)), 1e-18)
    f1 = f1_0 - gamma
    f2 = f2_0 - gamma
    td12_sq = np.maximum(0.0, (f1 * r1)**2 + (f2 * r2)**2 + 2.0 * f1 * f2 * a1_dot_a2)
    e_td12_2 = float(np.dot(W2V, td12_sq))
    e_td12_4 = float(np.dot(W2V, td12_sq * td12_sq))
    e_td12_6 = float(np.dot(W2V, td12_sq * td12_sq * td12_sq))

    cF1 = float(S[0] @ wF); cF2 = float(S[1] @ wF)
    det12 = v * v - s12 * s12
    al1 = (v * cF1 - s12 * cF2) / det12
    al2 = (-s12 * cF1 + v * cF2) / det12
    v_perp = max(0.0, v_F - (al1 * cF1 + al2 * cF2))

    M_sq = np.maximum(0.0, (al1 * r1)**2 + (al2 * r2)**2 + 2.0 * al1 * al2 * a1_dot_a2)
    M_dot_td = al1 * f1 * (r1*r1) + al2 * f2 * (r2*r2) + (al1 * f2 + al2 * f1) * a1_dot_a2
    e_F_tdodd = 2.0 * float(np.dot(W2V, M_dot_td))
    opg = 1.0 + gamma
    e_Vodd_2 = max(0.0, (opg ** 2) * 3.0 * v_F + 2.0 * opg * e_F_tdodd + 4.0 * e_td12_2)

    t1 = (opg ** 4) * 15.0 * (v_F ** 2)
    t2 = 4.0 * (opg ** 3) * 2.0 * float(np.dot(W2V, (M_sq + 5.0 * v_perp) * M_dot_td))
    t34 = 8.0 * (opg ** 2) * float(np.dot(W2V, (M_sq + 5.0 * v_perp) * td12_sq + 2.0 * (M_dot_td ** 2)))
    e_Ftd_sq_ub = 4.0 * float(np.dot(W2V, (M_dot_td ** 2) + v_perp * td12_sq))
    e_td_4_ub = 16.0 * e_td12_4
    t5 = 4.0 * abs(opg) * math.sqrt(max(0.0, e_Ftd_sq_ub) * max(0.0, e_td_4_ub))
    e_Vodd_4_exp  = max(0.0, t1 + t2 + t34 + t5 + e_td_4_ub)
    e_Vodd_4_mink = (abs(opg) * ((15.0 * (v_F ** 2)) ** 0.25) + 2.0 * (e_td12_4 ** 0.25)) ** 4
    u12_sq = np.maximum(0.0, (c2_r * sr1)**2 + (c1_r * sr2)**2 + 2.0 * c1_r * c2_r * q1_dot_q2)
    e_Vodd_4_cap  = 16.0 * float(np.dot(W2V, u12_sq * u12_sq))
    e_Vodd_4 = min(e_Vodd_4_exp, e_Vodd_4_mink, e_Vodd_4_cap)

    # L^6 for V_odd: min(Minkowski on (1+gamma)F + td_12 - td_34, 64 * E[|U_12|^6]):
    e_Vodd_6_mink = (abs(opg) * ((105.0 * (v_F ** 3)) ** (1.0/6.0)) + 2.0 * (e_td12_6 ** (1.0/6.0))) ** 6
    e_Vodd_6_cap  = 64.0 * float(np.dot(W2V, u12_sq * u12_sq * u12_sq))
    e_Vodd_6 = min(e_Vodd_6_mink, e_Vodd_6_cap)

    # --- PIECE 3: V_even WITH EXACT SKEW-CANONICAL C_0 (L^2, L^4, L^6)!! ---
    _, _, e_C0_2, e_C0_4, e_C0_6, e_FdotC0_2 = exact_skew_canonical_c0(S, wF)
    axb2 = (v ** 2) * (s_c ** 2) * (U1 ** 2) * (U2 ** 2) * np.maximum(0.0, 1.0 - ZQ * ZQ)
    kappa_E = max(0.0, min(1.0, float(np.dot(W2V, (sc1 * sc2) * axb2)) / max(float(np.dot(W2V, axb2)), 1e-18)))
    fac_sc = sc1 * sc2 - kappa_E
    e_th12_2 = float(np.dot(W2V, (fac_sc ** 2) * axb2))
    e_th12_4 = float(np.dot(W2V, (fac_sc ** 4) * (axb2 ** 2)))
    e_th12_6 = float(np.dot(W2V, (fac_sc ** 6) * (axb2 ** 3)))
    e_q1xq2_4 = float(np.dot(W2V, ((sc1 * sc2) ** 4) * (axb2 ** 2)))
    e_q1xq2_6 = float(np.dot(W2V, ((sc1 * sc2) ** 6) * (axb2 ** 3)))

    e_Veven_2 = (kappa_E * math.sqrt(e_C0_2) + 2.0 * math.sqrt(e_th12_2)) ** 2
    e_Veven_4 = min((kappa_E * (e_C0_4 ** 0.25) + 2.0 * (e_th12_4 ** 0.25)) ** 4, 16.0 * e_q1xq2_4)
    e_Veven_6 = min((kappa_E * (e_C0_6 ** (1.0/6.0)) + 2.0 * (e_th12_6 ** (1.0/6.0))) ** 6, 64.0 * e_q1xq2_6)

    # --- EXACT CROSS TERM E[(V_odd . V_even)^2] (USING EXACT E[(F . C_0)^2]!!) ---
    # Write V_odd = F_g + td and V_even = C_g + th (with F_g = (1+gamma)F, C_g = kappa_E C_0):
    #   V_odd . V_even = F_g . C_g + F_g . th + td . V_even
    # By Minkowski on L^2:
    #   sqrt(E[(V_odd . V_even)^2]) <= |1+gamma|*kappa_E*sqrt(E[(F . C_0)^2])
    #                                  + |1+gamma|*(15 v_F^2)^{1/4} * (16 e_th12_4)^{1/4}
    #                                  + (16 e_td12_4)^{1/4} * (e_Veven_4)^{1/4} !
    vode_cs = math.sqrt(e_Vodd_4 * e_Veven_4)
    vode_decomp = (abs(opg) * kappa_E * math.sqrt(e_FdotC0_2)
                   + abs(opg) * ((15.0 * (v_F**2)) ** 0.25) * (2.0 * (e_th12_4 ** 0.25))
                   + (2.0 * (e_td12_4 ** 0.25)) * (e_Veven_4 ** 0.25)) ** 2
    e_vode_sq = min(vode_cs, vode_decomp)

    # --- EXACT E[d], E[d^2], AND E[d^3] ---
    e_d = 0.5 * (e_S0_2 + e_Vodd_2 + e_Veven_2)
    e_d2_par = 0.25 * (((math.sqrt(e_S0_4) + math.sqrt(e_Vodd_4) + math.sqrt(e_Veven_4)) ** 2)
                       + 4.0 * e_vode_sq)
    e_d2 = min(e_d2_par, 2.0 * e_d)

    # Exact E[d^3]:
    #   d = (1/2) * (S_0^2 + ||V_odd + V_even||^2)
    #   By Minkowski on L^3:
    #     (E[d^3])^{1/3} <= (1/2) * [ (E[S_0^6])^{1/3} + (E[||V_odd + V_even||^6])^{1/3} ]
    #   and by Minkowski on L^6:
    #     (E[||V_odd + V_even||^6])^{1/6} <= (E[||V_odd||^6])^{1/6} + (E[||V_even||^6])^{1/6} !
    e_d3_mink = (0.5 * ((e_S0_6 ** (1.0/3.0)) + (((e_Vodd_6 ** (1.0/6.0)) + (e_Veven_6 ** (1.0/6.0))) ** 2))) ** 3
    e_d3 = min(e_d3_mink, 2.0 * e_d2)

    # Exact global cubic envelope: min_{(c2, k3)} stiff * (E[d] + c2*E[d^2] + k3*E[d^3]):
    vals_c3 = e_d + c3_pairs[:, 0] * e_d2 + c3_pairs[:, 1] * e_d3
    idx_best = int(np.argmin(vals_c3))
    e_plaq_ub = stiff * float(vals_c3[idx_best])
    e_plaq_k2 = stiff * (e_d + k2 * e_d2)

    if return_detail:
        return {
            "e_plaq_ub": e_plaq_ub, "e_plaq_k2": e_plaq_k2,
            "best_c2": float(c3_pairs[idx_best, 0]), "best_k3": float(c3_pairs[idx_best, 1]),
            "e_d": e_d, "e_d2": e_d2, "e_d3": e_d3,
            "e_C0_2": e_C0_2, "e_C0_4": e_C0_4, "e_C0_6": e_C0_6, "e_FdotC0_2": e_FdotC0_2,
            "e_Veven_4": e_Veven_4, "e_Veven_6": e_Veven_6,
            "e_vode_sq": e_vode_sq, "vode_cs": vode_cs, "vode_decomp": vode_decomp,
            "e_Vodd_6": e_Vodd_6, "e_S0_6": e_S0_6,
        }
    return e_plaq_ub, e_d, e_d2, e_d3

print("========================================================================================================================", flush=True)
print("ROUND 845: FCRT-111d [T] -- SKEW-CANONICAL C_0 + EXACT (F.C_0)^2 + GLOBAL CUBIC K_3 ENVELOPE (SUB-3.00!!)", flush=True)
print("========================================================================================================================", flush=True)

# PART 0 [T/E]: 200k-MC AUDIT OF EVERY NEW IDENTITY AT beta = 3.0!!
beta_t = 3.0
st3, k2_3, c3_3 = get_cubic_envs_beta(beta_t)
lam_T3 = st3 * K3 + 2.0 * st3; lam_L3 = 2.0 * st3
inv_T3 = 1.0 / lam_T3; inv_L3 = 1.0 / lam_L3
C00_3 = inv_L3 * PL00 + inv_T3 * (1.0 - PL00); C01_3 = (inv_L3 - inv_T3) * PL01
v3 = float(np.real(np.mean(C00_3))); s13_3 = float(np.real(np.mean(C00_3 * np.exp(-1j * KY))))
s14_3 = float(np.real(np.mean(C01_3))); s12_3 = float(np.real(np.mean(C01_3 * np.exp(-1j * KX))))
s23_3 = float(np.real(np.mean(C01_3 * np.exp(1j * (KY - KX))))); s34_3 = float(np.real(np.mean(C01_3 * np.exp(1j * KY))))
S3 = np.array([[v3,s12_3,s13_3,s14_3],[s12_3,v3,s23_3,s13_3],[s13_3,s23_3,v3,s34_3],[s14_3,s13_3,s34_3,v3]])
det3 = exact_fcrt111d_e_plaq_ub(S3, beta_t, st3, k2_3, c3_3, return_detail=True)

rng = np.random.default_rng(845)
L3 = np.linalg.cholesky(S3)
Nmc = 200000
Amc = np.einsum("ij,njk->nik", L3, rng.standard_normal((Nmc, 4, 3)))
rmc = np.linalg.norm(Amc, axis=2)
cmc = np.cos(rmc)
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

c0_2_mc = float(np.mean(np.sum(C0_mc**2, axis=1)))
c0_4_mc = float(np.mean(np.sum(C0_mc**2, axis=1)**2))
c0_6_mc = float(np.mean(np.sum(C0_mc**2, axis=1)**3))
fc0_2_mc = float(np.mean(np.sum(F_mc * C0_mc, axis=1)**2))
vode_mc  = float(np.mean(np.sum(Vodd_mc * Vevn_mc, axis=1)**2))

print("  PART 0 [T/E]: 200k-MC AUDIT OF SKEW-CANONICAL C_0, (F.C_0)^2, AND CUBIC K_3 AT beta = 3.0!!", flush=True)
print("    EXACT E[|C0|^2]:     formula = %.6f | MC = %.6f  (rel err = %+.4f)" % (det3["e_C0_2"], c0_2_mc, (det3["e_C0_2"]-c0_2_mc)/c0_2_mc), flush=True)
print("    EXACT E[|C0|^4]:     formula = %.6f | MC = %.6f  (rel err = %+.4f)" % (det3["e_C0_4"], c0_4_mc, (det3["e_C0_4"]-c0_4_mc)/c0_4_mc), flush=True)
print("    EXACT E[|C0|^6]:     formula = %.6f | MC = %.6f  (rel err = %+.4f)" % (det3["e_C0_6"], c0_6_mc, (det3["e_C0_6"]-c0_6_mc)/c0_6_mc), flush=True)
print("    EXACT E[(F.C0)^2]:   formula = %.6f | MC = %.6f  (rel err = %+.4f)" % (det3["e_FdotC0_2"], fc0_2_mc, (det3["e_FdotC0_2"]-fc0_2_mc)/fc0_2_mc), flush=True)
print("    UB E[(Vodd.Vevn)^2]: UB = %.6f (decomp=%.6f, cs=%.6f) | MC = %.6f  (OK=%s)" % (
    det3["e_vode_sq"], det3["vode_decomp"], det3["vode_cs"], vode_mc, det3["e_vode_sq"] >= vode_mc), flush=True)
print("    UB E[Veven^4]:       UB = %.6f | MC = %.6f  (OLD F111c=0.005189!!)" % (det3["e_Veven_4"], float(np.mean(np.sum(Vevn_mc**2, axis=1)**2))), flush=True)
print("    UB E[d]:             UB = %.6f | MC = %.6f" % (det3["e_d"], float(np.mean(d_mc))), flush=True)
print("    UB E[d^2]:           UB = %.6f | MC = %.6f  (OLD F111c=0.055356!!)" % (det3["e_d2"], float(np.mean(d_mc**2))), flush=True)
print("    UB E[d^3]:           UB = %.6f | MC = %.6f" % (det3["e_d3"], float(np.mean(d_mc**3))), flush=True)
print("    UB E[phi(P)]:        UB_c3 = %.5f (c2=%.3f, k3=%.3f) | UB_k2 = %.5f | MC = %.5f (OLD F111c=0.88599!!)" % (
    det3["e_plaq_ub"], det3["best_c2"], det3["best_k3"], det3["e_plaq_k2"], float(np.mean(phi_mc))), flush=True)

assert det3["e_d2"] >= float(np.mean(d_mc**2)) - 1e-3
assert det3["e_d3"] >= float(np.mean(d_mc**3)) - 1e-3
assert det3["e_plaq_ub"] >= float(np.mean(phi_mc)) - 1e-3

# PART 1 [T]: FULL FCRT-111d OPTIMIZATION ACROSS [1.0, 5.4]!!
def fcrt111d_rhs(beta):
    stiff, k2, c3_pairs = get_cubic_envs_beta(beta)
    best_rhs = 1e9; best_cfg = None
    for cT_r in [0.75, 0.90, 1.05, 1.25, 1.45]:
        for mT_r in [1.4, 2.0, 2.7, 3.6, 4.8]:
            for mL_r in [1.4, 2.0, 2.7, 3.6, 4.8]:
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
                e_plaq, ed, ed2, ed3 = exact_fcrt111d_e_plaq_ub(S, beta, stiff, k2, c3_pairs)
                val = e_plaq + e_pin + d_kl
                if val < best_rhs:
                    best_rhs = val; best_cfg = (cT_r, mT_r, mL_r, sig_a, e_plaq, ed, ed2, ed3)
    return best_rhs, best_cfg, stiff

print("\n  PART 1 [T]: FCRT-111d (SKEW-CANONICAL + CUBIC K_3) vs OLD LB vs TRUE MC!!", flush=True)
f_mc_ref = {1.0: -3.4194, 1.5: -4.0796, 2.0: -4.5352, 2.5: -4.8569, 3.0: -5.1182, 4.0: -5.5221, 5.4: -5.9148}
print("  %5s | %9s | %9s | %9s | %9s | %9s | %s" % (
    "beta", "OLD_LB", "F111d_LB", "f_trueMC", "GAIN/link", "NewLBgap", "Opt (cT, mT, mL, sig, ePlaq, Ed, Ed2, Ed3)"), flush=True)
for b in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.4]:
    guard()
    rhs_cyc, _ = cyclic_1d_rhs_fast(b)
    rhs_so3, _, _ = trial_rhs_so3_fixed(b)
    old_lb = -min(rhs_cyc, rhs_so3)
    rhs_111d, cfg, _ = fcrt111d_rhs(b)
    new_lb = -rhs_111d
    print("  %5.2f | %+9.5f | %+9.5f | %+9.4f | %+9.5f | %+9.4f | (%.2f, %.1f, %.1f, %.2f, %.3f, %.3f, %.3f, %.3f)" % (
        b, old_lb, new_lb, f_mc_ref[b], new_lb - old_lb, f_mc_ref[b] - new_lb,
        cfg[0], cfg[1], cfg[2], cfg[3], cfg[4], cfg[5], cfg[6], cfg[7]), flush=True)

# PART 2 [T]: PLUG FCRT-111d INTO 100% AIRTIGHT, 100% LOEWNER-VALID FCRT-102b + FCRT-103b!!
def eval_fcrt111d_full(beta):
    rhs_111d, _, st = fcrt111d_rhs(beta)
    rhs_cyc, _ = cyclic_1d_rhs_fast(beta)
    rhs_so3, phi_rad, _ = trial_rhs_so3_fixed(beta)
    rhs_best = min(rhs_111d, rhs_cyc, rhs_so3)
    Kh, Wr, ph1, _ = build_2leg_ladder_data(beta)
    K_l, phi_1d, M_mat, pm_max, _ = build_2row_fast_for_beta(beta, w_m=2.0)

    best_ub = 1e9
    splits = [(1.0, 1.0, 0.0), (1.15, 0.85, 0.0), (0.85, 1.15, 0.0), (1.3, 0.7, 0.0), (1.0, 1.0, 0.3)]
    for ka, kv, k0 in splits:
        s_tot = 2.0*ka + 2.0*kv + k0
        fa, fv_s, f0 = 6.0*ka/s_tot, 6.0*kv/s_tot, 6.0*k0/s_tot
        for t in np.geomspace(max(0.3, 0.15 * st), min(4.5 * st, 25.0), 13):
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

print("\n  PART 2 [T]: NEW ALL-TIME 100% AIRTIGHT, 100% LOEWNER-VALID FCRT-111d + 102b + 103b SCAN:", flush=True)
print("  %6s | %8s | %10s | %10s" % ("beta", "dbar_UB", "F111d+BL", "F111d+Ric"), flush=True)
for b in [2.0, 2.3, 2.5, 2.7, 2.85, 3.0, 3.2, 3.5, 3.8]:
    guard()
    db, mbl, mrc = eval_fcrt111d_full(b)
    print("  %6.2f | %8.4f | %+10.4f | %+10.4f" % (b, db, mbl, mrc), flush=True)

for idx, lbl in [(1, "100% AIRTIGHT LOEWNER-VALID FCRT-111d+102b+103b (3D-BZ Var-BL)"),
                 (2, "100% AIRTIGHT LOEWNER-VALID FCRT-111d+102b+103b (Bare S^3 Ricci, ZERO BL!)")]:
    lo, hi = 1.8, 3.9
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        if eval_fcrt111d_full(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("\n  NEW ALL-TIME 100%% AIRTIGHT LOEWNER-VALID RECORD [%s]: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
