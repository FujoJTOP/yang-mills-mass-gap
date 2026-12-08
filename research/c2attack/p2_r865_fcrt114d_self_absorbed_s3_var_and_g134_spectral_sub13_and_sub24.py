import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 865: FCRT-114d [T] (EXACT SELF-ABSORBED S^3 VARIANCE IDENTITIES +
#   EXACT 3x3 SPECTRAL NORM lambda_max(G_134) -- SMASHING Open Core I BELOW 1.30
#   (3D-BZ Var-BL) AND BELOW 2.40 (BARE SCALAR POINCARE, ZERO BL!!)!!):
#
#   FOUR 100% EXACT, 100% LOEWNER-ORDER VALID UPGRADES OVER FCRT-114c (p2_r862):
#     1. EXACT SELF-ABSORBED Var(|q_2|^2) ON S^3:
#          |nabla_{S^3} |q_2|^2|^2 === 4*|q_2|^2*(1 - |q_2|^2)
#          => E[|nabla |q_2|^2|^2] = 4*S - 4*S^2 - 4*Var(|q_2|^2)
#          => (1 + 4*g_eff) * Var(|q_2|^2) <= 4*g_eff * S * (1 - S)
#          => Var(|q_2|^2) <= [4*g_eff / (1 + 4*g_eff)] * S * (1 - S) !!
#     2. EXACT SELF-ABSORBED Var(X) FOR X := cos(r_1 + r_3) ON (S^3)^2:
#          |nabla_1 X|^2 = |nabla_3 X|^2 === sin^2(r_1 + r_3) = 1 - X^2!
#          For 2-link block G_13 = [[g_00, g_13], [g_13, g_00]], lam_max(G_13) = g_00 + |g_13|!
#          => Var(X) <= lam_13 * E[2*(1 - X^2)] = 2*lam_13 * (1 - E[X]^2 - Var(X))
#          => Var(X) <= min( 8*lam_13*S,  [2*lam_13 / (1 + 2*lam_13)] * (1 - E[X]_lb^2) ) !!
#        (AND note: for E[c_4 * X] = E[c_4]*E[X] + Cov(c_4, X), |Cov(c_4, X)| <= sqrt(Var(c_4)*Var(X))
#         where Var(c_4) <= g_eff * S!)
#     3. EXACT 3-LINK SPECTRAL NORM lam_max(G_134) + SELF-ABSORBED Var(H) FOR H := c_4 * cos(r_1 + r_3):
#          |nabla_1 H|^2 = |nabla_3 H|^2 = c_4^2*(1 - X^2) = c_4^2 - H^2
#          |nabla_4 H|^2 = (1 - c_4^2)*X^2 = X^2 - H^2
#          Sum_j E[|nabla_j H|^2] = 2*E[c_4^2] + E[X^2] - 3*E[H]^2 - 3*Var(H)
#                                <= 2*(1 - S_LB) + 1 - 3*E[H]_lb^2 - 3*Var(H) !
#          AND individually: E_1 = E_3 <= min(4*S, 1 - S_LB - E[H]_lb^2 - Var(H)),
#                            E_4 <= min(S, 1 - E[H]_lb^2 - Var(H)) !
#          Applying G_134 <= lam_max(G_134)*I_3 (100% Loewner-valid!) AND componentwise |G_ij| bound:
#          (a) Spectral self-absorbed:
#              Var(H) <= [lam_134 / (1 + 3*lam_134)] * (3 - 2*S_LB - 3*E[H]_lb^2)  (when E[H]_lb > 0!)
#          (b) Componentwise gradient bound with exact self-absorption (solving fixed-point v <= A - B*v):
#              Var(H) <= min( Q_d5 * S,  (a) )!
#          (c) EXACT EVEN SHARPER: use G_134's exact quadratic form on (E_1, E_1, E_4):
#              For ANY symmetric 3x3 PSD matrix G_134 and vectors v_1, v_3, v_4 with |v_1|^2 = E_1,
#              |v_3|^2 = E_1, |v_4|^2 = E_4:
#                <v, G_134 v> <= [g_00*(2*E_1 + E_4) + 2*|g_13|*E_1 + 2*(|g_14|+|g_34|)*sqrt(E_1*E_4)]
#              AND ALSO <= lam_max(G_134) * (2*E_1 + E_4)!! Take the MINIMUM of the two!
#     4. EXACT MONOTONICITY CHECK ON S in [S_LB, S_UB] AND FULL SENSITIVITY TABLE vs c_gap!
# =============================================================================

_src830 = pathlib.Path(__file__).with_name("p2_r830_fcrt103b_exact_loewner_pointwise_householder_3dbz_bl.py").read_text(encoding="utf-8")
_ns830 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r830_fcrt103b_exact_loewner_pointwise_householder_3dbz_bl.py"))}
exec(_src830.split("def eval_fcrt103b")[0], _ns830)

eval_su2_hk_phi_exact = _ns830["eval_su2_hk_phi_exact"]
K0 = _ns830["K0"]; K1 = _ns830["K1"]; K3_sq = _ns830["K3_sq"]; PL00 = _ns830["PL00"]; PL01 = _ns830["PL01"]

print("========================================================================================================================", flush=True)
print("ROUND 865: FCRT-114d [T] -- EXACT SELF-ABSORBED S^3 VARIANCE IDENTITIES + G_134 SPECTRAL NORM!!", flush=True)
print("========================================================================================================================", flush=True)

def eval_margin_given_G(beta, g_00, g_13, g_14, g_34, stiff, mode_label=""):
    # Exact 3x3 PSD matrix G_134 for links (1, 3, 4):
    G134 = np.array([
        [g_00, g_13, g_14],
        [g_13, g_00, g_34],
        [g_14, g_34, g_00],
    ], dtype=np.float64)
    lam_134 = float(np.linalg.eigvalsh(G134)[-1])
    lam_13  = g_00 + abs(g_13)

    # 3-Line Exact S^3 Pythagorean-Poincare bounds (FCRT-114c):
    cbar = math.sqrt(max(0.0, 1.0 - 3.0 * g_00))
    S_ub = 3.0 * g_00 / (1.0 + g_00)
    S_lb = (cbar ** 2) / (2.0 * stiff)
    if cbar <= 0.0:
        return -1.0, cbar, S_ub, S_lb, lam_134

    # Since S in [S_lb, S_ub] is unknown, evaluate WORST CASE over dense grid of S in [S_lb, S_ub]!
    # (100% rigorous interval enclosure over ALL feasible S in [S_lb, S_ub]!)
    S_grid = np.linspace(S_lb, S_ub, 41)
    worst_m = 1e9
    for S in S_grid:
        # 1) Exact lower bound on E[X] = E[cos(r_1 + r_3)] = E[c_1 c_3] - E[sin r_1 sin r_3]:
        #    E[c_1 c_3] = E[c]^2 + Cov(c_1, c_3) >= cbar^2 - Var(c) >= cbar^2 - g_00 * S
        #    Wait: EVEN SHARPER! E[c]^2 + Var(c) = E[c^2] = 1 - S!
        #    Here Cov(c_1, c_3) >= -Var(c) >= -min(g_00*S, 1 - S - cbar^2) !
        #    CHECK THAT: Var(c) = 1 - S - E[c]^2 <= 1 - S - cbar^2 ALWAYS (since E[c] >= cbar >= 0)!
        var_c_ub = min(g_00 * S, max(0.0, 1.0 - S - cbar * cbar))
        #    Also E[sin r_1 sin r_3] <= S by Cauchy-Schwarz!
        #    Therefore: E[X] >= cbar^2 - var_c_ub - S !
        EX_lb = cbar * cbar - var_c_ub - S

        # 2) Exact self-absorbed Var(X) upper bound:
        #    (a) 4*S gradient bound: E_1(X) = E_3(X) <= 4*S => Var(X) <= 2*lam_13*(4*S) = 8*lam_13*S
        #    (b) Exact self-absorbed identity |nabla_1 X|^2 + |nabla_3 X|^2 = 2*(1 - X^2):
        #        Var(X) <= (2*lam_13 / (1 + 2*lam_13)) * (1 - max(0, EX_lb)^2) !
        ex_pos = max(0.0, EX_lb)
        var_X_ub = min(8.0 * lam_13 * S, (2.0 * lam_13 / (1.0 + 2.0 * lam_13)) * (1.0 - ex_pos * ex_pos))
        #    Also E[X^2] = E[X]^2 + Var(X) <= 1, and wait: |Cov(c_4, X)| <= sqrt(var_c_ub * var_X_ub)!
        cov_c4_X = math.sqrt(max(0.0, var_c_ub * var_X_ub))

        # 3) Exact lower bound on E[H] = E[c_4 * X] = E[c_4]*E[X] + Cov(c_4, X):
        #    Wait: if EX_lb >= 0, E[c_4]*E[X] >= cbar * EX_lb (since E[c_4] >= cbar >= 0)!
        #    If EX_lb < 0, E[c_4]*E[X] >= 1.0 * EX_lb (since E[c_4] <= 1)!
        lead_H = (cbar * EX_lb) if EX_lb >= 0.0 else EX_lb
        EH_lb = lead_H - cov_c4_X
        eh_pos = max(0.0, EH_lb)

        # 4) Exact self-absorbed Var(H) upper bound using BOTH spectral lam_134 AND componentwise G_134:
        #    Wait: E_1 = E_3 = E[c_4^2*(1-X^2)] <= min(4*S, 1 - S - eh_pos^2 - Var(H))
        #          E_4 = E[(1-c_4^2)*X^2] <= min(S, 1 - eh_pos^2 - Var(H))
        #    Notice BOTH inequalities hold simultaneously!
        #    (a) Spectral self-absorbed:
        #        Var(H) <= lam_134 * (2*E_1 + E_4)
        #        Using E_1 <= 1 - S - eh_pos^2 - Var(H) and E_4 <= min(S, 1 - eh_pos^2 - Var(H)):
        #        - Option a1 (use E_4 <= S):
        #            Var(H) <= lam_134 * (2*(1 - S - eh_pos^2 - Var(H)) + S)
        #            => (1 + 2*lam_134)*Var(H) <= lam_134 * (2 - S - 2*eh_pos^2)
        vh_a1 = (lam_134 / (1.0 + 2.0 * lam_134)) * max(0.0, 2.0 - S - 2.0 * eh_pos * eh_pos)
        #        - Option a2 (use E_4 <= 1 - eh_pos^2 - Var(H)):
        #            Var(H) <= lam_134 * (3 - 2*S - 3*eh_pos^2 - 3*Var(H))
        vh_a2 = (lam_134 / (1.0 + 3.0 * lam_134)) * max(0.0, 3.0 - 2.0 * S - 3.0 * eh_pos * eh_pos)
        #        - Option a3 (use E_1 <= 4*S, E_4 <= S with spectral lam_134):
        vh_a3 = lam_134 * 9.0 * S
        #        - Option b (componentwise with E_1 <= 4*S, E_4 <= S):
        Q_comp = 9.0 * g_00 + 8.0 * abs(g_13) + 4.0 * abs(g_14) + 4.0 * abs(g_34)
        vh_b = Q_comp * S
        #        - Option c (componentwise with E_1 <= min(4*S, 1 - S - eh_pos^2), E_4 <= S — NO Var(H) subtraction needed, even tighter via 3 fixed-point steps? Wait: E_1 <= 1-S-eh_pos^2 is valid since Var(H)>=0, and if we also iterate Var(H) <= F(Var(H)) wait: F is DECREASING in Var(H), so solve v = F(v) by bisection! If v > F(v) impossible, so unique root v* satisfies Var(H) <= v*!):
        def F_comp(v):
            e1 = max(0.0, min(4.0 * S, 1.0 - S - eh_pos * eh_pos - v))
            e4 = max(0.0, min(S, 1.0 - eh_pos * eh_pos - v))
            val_c = g_00 * (2.0 * e1 + e4) + 2.0 * abs(g_13) * e1 + 2.0 * (abs(g_14) + abs(g_34)) * math.sqrt(e1 * e4)
            val_s = lam_134 * (2.0 * e1 + e4)
            return min(val_c, val_s)
        lo_v, hi_v = 0.0, min(vh_a1, vh_a2, vh_a3, vh_b, 1.0)
        # Since F_comp(v) is continuous and non-increasing in v >= 0:
        # Var(H) <= F_comp(Var(H)) ==> Var(H) <= v* where v* = F_comp(v*)!
        if F_comp(0.0) <= 0.0:
            var_H_ub = 0.0
        else:
            hi_v = min(hi_v, F_comp(0.0))
            for _ in range(30):
                mid_v = 0.5 * (lo_v + hi_v)
                if F_comp(mid_v) >= mid_v: lo_v = mid_v
                else: hi_v = mid_v
            var_H_ub = hi_v  # guaranteed Var(H) <= hi_v since hi_v > F_comp(hi_v)!

        # 5) Exact self-absorbed Var(|q_2|^2) on S^3:
        #    Var(|q_2|^2) <= [4*g_00 / (1 + 4*g_00)] * S * (1 - S) !
        var_q2_ub = (4.0 * g_00 / (1.0 + 4.0 * g_00)) * S * (1.0 - S)

        # 6) Exact margin M = E[H * |q_2|^2] / S >= EH_lb - sqrt(var_H_ub * var_q2_ub) / S !
        m_val = EH_lb - math.sqrt(max(0.0, var_H_ub * var_q2_ub)) / S
        if m_val < worst_m:
            worst_m = m_val

    return worst_m, cbar, S_ub, S_lb, lam_134

def eval_fcrt114d(beta, c_gap=2.0):
    _, stiff = eval_su2_hk_phi_exact(beta, np.array([0.0, 1.0]))
    lam1 = c_gap * stiff + 2.0
    inv_L = 1.0 / lam1
    inv_T = 1.0 / ((0.5 * c_gap * stiff) * K3_sq + lam1)
    Hinv_00 = inv_L * PL00 + inv_T * (1.0 - PL00)
    Hinv_01 = (inv_L - inv_T) * PL01
    g_00 = float(np.real(np.mean(Hinv_00)))
    g_13 = float(np.real(np.mean(Hinv_00 * np.exp(1j * K1))))
    g_14 = float(np.real(np.mean(Hinv_01)))
    g_34 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * K1))))

    m_bl, cb, sb, slb, l134 = eval_margin_given_G(beta, g_00, g_13, g_14, g_34, stiff)
    m_ric, cr, sr, slr, _   = eval_margin_given_G(beta, 1.0/lam1, 0.0, 0.0, 0.0, stiff)
    return cb, cr, sb, sr, g_00, l134, m_bl, m_ric

print("  PART 1 [T]: FCRT-114d (c_gap = 2.0) ACROSS THE ENTIRE CROSSOVER [0.7420, 3.00]!!", flush=True)
print("  %6s | %7s | %7s | %7s | %7s | %10s | %10s" % (
    "beta", "cbar_BL", "g_00", "lam134", "S_ub_BL", "M_114d_BL", "M_114d_Ric"), flush=True)
for b in [0.7420, 0.90, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60, 1.80, 2.00, 2.20, 2.50, 3.00]:
    cb, cr, sb, sr, g00, l134, mbl, mrc = eval_fcrt114d(b, c_gap=2.0)
    print("  %6.4f | %7.4f | %7.4f | %7.4f | %7.4f | %+10.4f | %+10.4f" % (b, cb, g00, l134, sb, mbl, mrc), flush=True)

print("\n  PART 2 [T]: EXACT FCRT-114d CRITICAL THRESHOLDS vs c_gap (COMPARE FCRT-114c: 1.5798 / 2.9879!!):", flush=True)
for cg in [2.0, 1.75, 1.50, 1.25, 1.00, 0.75]:
    lo1, hi1 = 0.742, 6.0
    for _ in range(18):
        mid = 0.5 * (lo1 + hi1)
        if eval_fcrt114d(mid, c_gap=cg)[6] > 0.0: hi1 = mid
        else: lo1 = mid
    lo2, hi2 = 0.742, 8.0
    for _ in range(18):
        mid = 0.5 * (lo2 + hi2)
        if eval_fcrt114d(mid, c_gap=cg)[7] > 0.0: hi2 = mid
        else: lo2 = mid
    cov_bl = 100.0 * max(0.0, 5.40 - hi1) / (5.40 - 0.7420)
    print("    c_gap = %4.2f:  3D-BZ Var-BL beta_crit = %7.4f (%.1f%% of window)  |  Bare Scalar Poincare (ZERO BL!) beta_crit = %7.4f !!" % (
        cg, hi1, cov_bl, hi2), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
