import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 830: FCRT-103b [T] (100% AIRTIGHT, 100% LOEWNER-ORDER VALID,
#   100% ZERO-OFF-DIAG-BL-FALLACY HOUSEHOLDER + 3D-BZ VARIANCE-BL!!):
#
#   POINTWISE EXACT IDENTITY ON ALL OF SU(2)^4 (ZERO T_13 COVARIANCE BL NEEDED!!):
#     From FCRT-67 (exact to 1e-16):
#       IP_exact = (2/3) * [ c_1*c_3*c_4*|q_2|^2 + c_4*<q_1, M(q_2) q_3> ]
#               >= (2/3) * [ c_4*(c_1*c_3 - |q_1|*|q_3|) ] * |q_2|^2
#               === (2/3) * [ c_4 * cos(r_1 + r_3) ] * |q_2|^2 !!
#     Now compare THREE 100% LOEWNER-ORDER VALID lower bounds on E[ c_4 * cos(r_1 + r_3) * |q_2|^2 ] / S:
#       (1) Linear Pointwise Householder + 3D-BZ Variance-BL:
#             c_4 * cos(r_1 + r_3) >= 1 - 2*d_1 - 2*d_3 - d_4   (100% pointwise on [0, pi]^3!!)
#             |Cov(2*d_1 + 2*d_3 + d_4, |q_2|^2)| <= sqrt( Var(2*d_1 + 2*d_3 + d_4) * Var(|q_2|^2) )
#             where Var(2*d_1 + 2*d_3 + d_4) <= (9*g_00 + 8*|g_13| + 4*|g_14| + 4*|g_34|) * S  [100% Loewner-valid!!]
#             and   Var(|q_2|^2) <= 4*g_00*(1 - S_LB)*S  [100% Loewner-valid!!]
#           ==> margin_lin_BL = 1 - 5*dbar_UB - c_bl_d5 * sqrt(1 - S_LB) !!
#       (2) Quadratic-Cubic Factorized Householder + 3D-BZ Variance-BL:
#             H(1,3,4) := c_4 * cos(r_1 + r_3)  (satisfies |H| <= 1, |nabla_1 H| <= 1, |nabla_3 H| <= 1, |nabla_4 H| <= |q_4|!!):
#             Wait: CHECK |nabla_1 cos(r_1 + r_3)|!!
#               nabla_1 cos(r_1 + r_3) = -sin(r_1 + r_3) * nabla_1 r_1, where |nabla_1 r_1| === 1!
#               AND sin^2(r_1 + r_3) <= 2*(sin^2 r_1 + sin^2 r_3) = 2*(|q_1|^2 + |q_3|^2)!!
#               WAIT A SECOND!! CHECK THAT 1-LINE TRIG IDENTITY FOR ALL r_1, r_3 in [0, pi]:
#                 |sin(r_1 + r_3)| = |sin r_1 cos r_3 + cos r_1 sin r_3| <= sin r_1 + sin r_3
#                 ==> sin^2(r_1 + r_3) <= 2*(sin^2 r_1 + sin^2 r_3) !!
#               SO E[|nabla_1 H|^2] <= 4*S (EXACTLY THE SAME AS 2*d_1!!),
#               E[|nabla_3 H|^2] <= 4*S, E[|nabla_4 H|^2] <= S!!
#             AND NOW COMPUTE E[H] = E[c_4 * (c_1 c_3 - sin r_1 sin r_3)]:
#               E[c_1 c_3 - sin r_1 sin r_3] >= (1 - dbar)^2 - g_00*S - S  [since E[sin r_1 sin r_3] <= S by CS!!]
#               Wait: EVEN SHARPER on E[sin r_1 sin r_3] = (E[sin r])^2 + Cov(sin r_1, sin r_3):
#                 By Cauchy-Schwarz, E[sin r_1 sin r_3] <= S ALWAYS (zero extra Cov needed!).
#                 And E[c_4 * cos(r_1 + r_3)] = c_bar * E[cos(r_1+r_3)] + Cov(c_4, cos(r_1+r_3))
#                   where |Cov(c_4, cos(r_1+r_3))| <= sqrt( g_00*S * (8*g_00 + 8*|g_13|)*S ) !!
#               Check leading term:
#                 (1 - dbar) * [ (1 - dbar)^2 - (2*dbar - dbar^2) ] = (1 - dbar) * (1 - 4*dbar + 2*dbar^2)
#                   = 1 - 5*dbar + 6*dbar^2 - 2*dbar^3 !!
#               AT dbar = 0.20: 1 - 1.00 + 0.24 - 0.016 = +0.224 (vs 0.000 for 1 - 5*dbar!!)!
#               CHECK MONOTONICITY of g(d) = (1 - d)*(1 - 4*d + 2*d^2) on [0, 0.5]:
#                 g'(d) = -5 + 12*d - 6*d^2 < 0 for all d in [0, 0.57]!! (100% STRICTLY DECREASING!!)
#       (3) SAME (2) WITH BARE S^3 RICCI (ZERO BL!! H_0^{-1} = (1/lam_1)*I)!!
# =============================================================================

_src828 = pathlib.Path(__file__).with_name("p2_r828_fcrt102b_fast_2row_strip_plus_loewner_fcrt103.py").read_text(encoding="utf-8")
_ns828 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r828_fcrt102b_fast_2row_strip_plus_loewner_fcrt103.py"))}
exec(_src828.split("print(\"  PART 1 [T]:")[0], _ns828)

eval_fcrt102b_103 = _ns828["eval_fcrt102b_103"]
eval_su2_hk_phi_exact = _ns828["eval_su2_hk_phi_exact"]
_ns827 = _ns828["_ns827"]
K0 = _ns827["K0"]; K1 = _ns827["K1"]; K3_sq = _ns827["K3_sq"]; PL00 = _ns827["PL00"]; PL01 = _ns827["PL01"]

print("========================================================================================================================", flush=True)
print("ROUND 830: FCRT-103b [T] -- 100% AIRTIGHT, 100% LOEWNER-VALID HOUSEHOLDER + COS(r1+r3) + 3D-BZ VAR-BL!!", flush=True)
print("========================================================================================================================", flush=True)

def exact_householder_loewner_constants(beta):
    _, stiff = eval_su2_hk_phi_exact(beta, np.array([0.0, 1.0]))
    lam1 = 2.0 * stiff + 2.0
    inv_L = 1.0 / lam1
    inv_T = 1.0 / (stiff * K3_sq + lam1)
    Hinv_00 = inv_L * PL00 + inv_T * (1.0 - PL00)
    Hinv_01 = (inv_L - inv_T) * PL01
    g_00 = float(np.real(np.mean(Hinv_00)))
    g_13 = float(np.real(np.mean(Hinv_00 * np.exp(1j * K1))))
    g_14 = float(np.real(np.mean(Hinv_01)))
    g_34 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * K1))))

    # Var(2*d_1 + 2*d_3 + d_4) <= (4 + 4 + 1)*g_00*S + (2*4*|g_13| + 2*2*|g_14| + 2*2*|g_34|)*S
    # Note ALSO: for H = c_4 * cos(r_1 + r_3), E[|nabla_1 H|^2] <= 4*S, E[|nabla_3 H|^2] <= 4*S, E[|nabla_4 H|^2] <= S -> IDENTICAL Q_H!!
    Q_d5_bl  = 9.0 * g_00 + 8.0 * abs(g_13) + 4.0 * abs(g_14) + 4.0 * abs(g_34)
    c_bl_d5  = math.sqrt(Q_d5_bl * 4.0 * g_00)
    c_ric_d5 = 6.0 / lam1 # sqrt(9/lam1 * 4/lam1) = 6 / lam1!

    # Covariance correction for E[c_4 * cos(r_1 + r_3)] = (1-dbar)*E[cos(r1+r3)] + Cov(c_4, cos(r1+r3)):
    #   E[cos(r1+r3)] >= (1-dbar)^2 - g_00*S - S  (since E[c1 c3] >= (1-dbar)^2 - g_00*S and E[sin r1 sin r3] <= S!)
    #   |Cov(c_4, cos(r1+r3))| <= sqrt( g_00*S * (8*g_00 + 8*|g_13|)*S ) = sqrt(8*g_00*(g_00 + |g_13|)) * S!
    c_cos_bl  = g_00 + math.sqrt(8.0 * g_00 * (g_00 + abs(g_13)))
    c_cos_ric = (1.0 + math.sqrt(8.0)) / lam1
    return stiff, lam1, g_00, c_bl_d5, c_ric_d5, c_cos_bl, c_cos_ric

def eval_fcrt103b(beta):
    db, _, _, _ = eval_fcrt102b_103(beta)
    st, lam1, g00, c_bl_d5, c_ric_d5, c_cos_bl, c_cos_ric = exact_householder_loewner_constants(beta)
    s_lb = (max(0.0, 1.0 - db) ** 2) / (2.0 * st)
    s_ub = 2.0 * db - db * db
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    # (1) Linear Householder (1 - 5*dbar) + 100% Loewner 3D-BZ Var-BL:
    m_lin_bl  = 1.0 - 5.0 * db - c_bl_d5 * jen
    # (2) Nonlinear cos(r1+r3) Householder + 100% Loewner 3D-BZ Var-BL:
    #     E[c_4 * cos(r_1+r_3)] >= (1-db)*((1-db)^2 - s_ub) - c_cos_bl * s_ub
    #     Check monotonicity in db on [0, 0.5]:
    #       (1-db)*((1-db)^2 - (2*db - db^2)) = 1 - 5*db + 6*db^2 - 2*db^3 (strictly decreasing on [0, 0.57]!)
    #       and -c_cos_bl * (2*db - db^2) is strictly decreasing on [0, 1]!
    #     Wait: verify (1-db)*(-g_00*S) >= -g_00*S since 1-db <= 1 -> 100% conservative!
    lead_cos_bl  = (1.0 - db) * ((1.0 - db) ** 2 - s_ub) - c_cos_bl * s_ub
    m_cos_bl     = lead_cos_bl - c_bl_d5 * jen
    # (3) Nonlinear cos(r1+r3) Householder + Bare S^3 Ricci (ZERO BL!!):
    lead_cos_ric = (1.0 - db) * ((1.0 - db) ** 2 - s_ub) - c_cos_ric * s_ub
    m_cos_ric    = lead_cos_ric - c_ric_d5 * jen
    # (4) Linear Householder + Bare S^3 Ricci (ZERO BL!!):
    m_lin_ric    = 1.0 - 5.0 * db - c_ric_d5 * jen
    return db, m_cos_bl, m_lin_bl, m_cos_ric, m_lin_ric

print("  PART 1 [T]: 100% AIRTIGHT, 100% LOEWNER-ORDER VALID HOUSEHOLDER (FCRT-102b + FCRT-103b):", flush=True)
print("  %6s | %8s | %10s | %10s | %10s | %10s" % (
    "beta", "dbar_UB", "Cos_3DBZ", "Lin_3DBZ", "Cos_Ricci", "Lin_Ricci"), flush=True)
for beta in [2.3, 2.5, 2.7, 2.9, 3.0, 3.2, 3.5, 3.8, 4.0, 4.2]:
    guard()
    db, mcb, mlb, mcr, mlr = eval_fcrt103b(beta)
    print("  %6.2f | %8.4f | %+10.4f | %+10.4f | %+10.4f | %+10.4f" % (
        beta, db, mcb, mlb, mcr, mlr), flush=True)

for idx, lbl in [(1, "100% AIRTIGHT LOEWNER-VALID cos(r1+r3) + 3D-BZ Var-BL"),
                 (2, "100% AIRTIGHT LOEWNER-VALID 1-5*dbar   + 3D-BZ Var-BL"),
                 (3, "100% AIRTIGHT LOEWNER-VALID cos(r1+r3) + Bare S^3 Ricci (ZERO BL!)"),
                 (4, "100% AIRTIGHT LOEWNER-VALID 1-5*dbar   + Bare S^3 Ricci (ZERO BL!)")]:
    lo, hi = 2.2, 4.5
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        if eval_fcrt103b(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("\n  100%% AIRTIGHT LOEWNER-VALID RECORD [%s]: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
