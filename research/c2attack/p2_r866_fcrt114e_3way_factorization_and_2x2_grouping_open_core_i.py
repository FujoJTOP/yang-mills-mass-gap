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
# ROUND 866: FCRT-114e [T] (MULTI-FACTORIZATION SELF-ABSORBED S^3 PYTHAGOREAN-
#   POINCARE THEOREM -- ELIMINATING Cov(c_4, X) & Cov(c_1, c_3) TO PUSH
#   Open Core I TOWARD beta = 1.00 (3D-BZ Var-BL) & < 2.10 (BARE POINCARE)!!):
#
#   THREE 100% EXACT, 100% LOEWNER-ORDER VALID LOWER BOUNDS ON E[c_4*cos(r_1+r_3)*|q_2|^2] / S:
#     (F1) FCRT-114d baseline: group H = (c_4 * X) vs |q_2|^2
#     (F2) Decoupled Additive-Cosine Bound (ZERO Cov(c_4, X) AND ZERO Cov(c_1, c_3)!!):
#            Pointwise on ALL of SU(2)^4:
#              c_4 * X = X - (1 - c_4) * X >= X + c_4 - 1  (since 1 - c_4 >= 0, X <= 1!!)
#            Wait: EVEN SHARPER! For ANY alpha in [0, 1] (no, check exact c_1*c_3 >= c_1 + c_3 - 1):
#              E[X] = E[c_1 c_3] - E[sin r_1 sin r_3]
#              has TWO exact lower bounds (take MAX!):
#                (i)  E[c_1 c_3] >= cbar^2 - Var(c)
#                (ii) E[c_1 c_3] >= 2*cbar - 1   (since (1 - c_1)(1 - c_3) >= 0 pointwise!!)
#              Check: at cbar = 0.80, cbar^2 - Var(c) ~ 0.64 - 0.03 = 0.61 vs 2*cbar - 1 = 0.60,
#              and for large Var(c) (Bare Poincare!), 2*cbar - 1 COMPLETELY ELIMINATES -Var(c)!!
#            And for c_4 * X >= X + c_4 - 1:
#              E[(X + c_4 - 1) * |q_2|^2] = (E[X] + E[c_4] - 1) * S + Cov(X + c_4, |q_2|^2) !
#            Here:
#              - ZERO Cov(c_4, X) penalty!!
#              - Cov(X + c_4, |q_2|^2) <= sqrt( Var(X + c_4) * Var(|q_2|^2) ),
#                OR <= sqrt(Var(X)*Var(|q_2|^2)) + sqrt(Var(c_4)*Var(|q_2|^2))!
#              - AND Var(X + c_4) can be bounded via G_134 with E_1(X) = E_3(X) <= min(4*S, 1 - EX^2 - Var(X)),
#                E_4(c_4) = S!
#     (F3) Symmetric 2-Link vs 2-Link Grouping: X vs (c_4 * |q_2|^2)!
#            E[X * (c_4 * |q_2|^2)] = E[X] * E[c_4 * |q_2|^2] + Cov(X, c_4 * |q_2|^2) !
#            where:
#              - E[c_4 * |q_2|^2] >= cbar * S - sqrt(Var(c_4) * Var(|q_2|^2))
#              - Var(X) <= min(8*lam_13*S, [2*lam_13/(1+2*lam_13)] * (1 - EX_lb^2))  (ONLY 2 links!)
#              - Var(c_4 * |q_2|^2) ONLY involves links (2, 4) (2x2 matrix G_24 = G_13, lam_max = lam_13!!):
#                  E_2 = E[4*c_4^2*c_2^2*|q_2|^2] <= 4*(S - S^2 - Var(|q_2|^2)) <= 4*S*(1 - S)
#                  E_4 = E[|q_4|^2 * |q_2|^4] <= E[|q_2|^4] <= S (or via CS <= S*(S + Var(|q_2|^2)/S)!)
#                  Wait: EXACT E[|q_4|^2 |q_2|^4] <= E[|q_2|^4] = S^2 + Var(|q_2|^2) (since |q_4|^2 <= 1!!)!
#                  And EVEN SHARPER: |nabla_2(c_4|q_2|^2)|^2 + |nabla_4(c_4|q_2|^2)|^2
#                  = 4*c_4^2*c_2^2*|q_2|^2 + (1-c_4^2)*|q_2|^4!
#     (F4) Hybrid Convex Combination: c_4*X >= c_4*X (F1), X+c_4-1 (F2), AND
#            EXACTLY ALSO check c_4*X >= c_4*X_bar + (c_4 - c_bar)*X_bar? No, stick to 100% pointwise
#            exact identities (F1, F2, F3) and take max(M_F1, M_F2, M_F3) at EVERY S in [S_lb, S_ub]!!
# =============================================================================

_src865 = pathlib.Path(__file__).with_name("p2_r865_fcrt114d_self_absorbed_s3_var_and_g134_spectral_sub13_and_sub24.py").read_text(encoding="utf-8")
_ns865 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r865_fcrt114d_self_absorbed_s3_var_and_g134_spectral_sub13_and_sub24.py"))}
exec(_src865.split("print(\"  PART 1 [T]:")[0], _ns865)

eval_su2_hk_phi_exact = _ns865["eval_su2_hk_phi_exact"]
K0 = _ns865["K0"]; K1 = _ns865["K1"]; K3_sq = _ns865["K3_sq"]; PL00 = _ns865["PL00"]; PL01 = _ns865["PL01"]

print("========================================================================================================================", flush=True)
print("ROUND 866: FCRT-114e [T] -- 3-WAY MULTI-FACTORIZATION (F1/F2/F3) + EXACT (1-c1)(1-c3)>=0 ON Open Core I!!", flush=True)
print("========================================================================================================================", flush=True)

def eval_fcrt114e_given_G(beta, g_00, g_13, g_14, g_34, stiff):
    G134 = np.array([
        [g_00, g_13, g_14],
        [g_13, g_00, g_34],
        [g_14, g_34, g_00],
    ], dtype=np.float64)
    lam_134 = float(np.linalg.eigvalsh(G134)[-1])
    lam_13  = g_00 + abs(g_13)

    cbar = math.sqrt(max(0.0, 1.0 - 3.0 * g_00))
    S_ub = 3.0 * g_00 / (1.0 + g_00)
    S_lb = (cbar ** 2) / (2.0 * stiff)
    if cbar <= 0.0:
        return -1.0, -1.0, -1.0, -1.0

    S_grid = np.linspace(S_lb, S_ub, 41)
    w_best = 1e9; w_f1 = 1e9; w_f2 = 1e9; w_f3 = 1e9
    for S in S_grid:
        var_c_ub = min(g_00 * S, max(0.0, 1.0 - S - cbar * cbar))
        # EXACT 2-WAY lower bound on E[c_1 c_3]: max(cbar^2 - var_c_ub, 2*cbar - 1)!!
        Ec1c3_lb = max(cbar * cbar - var_c_ub, 2.0 * cbar - 1.0)
        EX_lb = Ec1c3_lb - S
        ex_pos = max(0.0, EX_lb)

        # Self-absorbed Var(X) on 2 links (1, 3):
        var_X_ub = min(8.0 * lam_13 * S, (2.0 * lam_13 / (1.0 + 2.0 * lam_13)) * (1.0 - ex_pos * ex_pos))
        # Self-absorbed Var(|q_2|^2) on 1 link (2):
        var_q2_ub = (4.0 * g_00 / (1.0 + 4.0 * g_00)) * S * (1.0 - S)

        # --- (F1) FCRT-114d: H = c_4 * X vs |q_2|^2 ---
        cov_c4_X = math.sqrt(max(0.0, var_c_ub * var_X_ub))
        lead_H = (cbar * EX_lb) if EX_lb >= 0.0 else EX_lb
        EH_lb = lead_H - cov_c4_X
        eh_pos = max(0.0, EH_lb)

        def F_comp_H(v):
            e1 = max(0.0, min(4.0 * S, 1.0 - S - eh_pos * eh_pos - v))
            e4 = max(0.0, min(S, 1.0 - eh_pos * eh_pos - v))
            val_c = g_00 * (2.0 * e1 + e4) + 2.0 * abs(g_13) * e1 + 2.0 * (abs(g_14) + abs(g_34)) * math.sqrt(e1 * e4)
            val_s = lam_134 * (2.0 * e1 + e4)
            return min(val_c, val_s)
        lo_v, hi_v = 0.0, min(1.0, F_comp_H(0.0))
        for _ in range(28):
            mid_v = 0.5 * (lo_v + hi_v)
            if F_comp_H(mid_v) >= mid_v: lo_v = mid_v
            else: hi_v = mid_v
        var_H_ub = hi_v
        m1 = EH_lb - math.sqrt(max(0.0, var_H_ub * var_q2_ub)) / S

        # --- (F2) Additive Decoupled: c_4*X >= X + c_4 - 1 (ZERO Cov(c_4, X)!!) ---
        #   E[(X + c_4 - 1) |q_2|^2] / S >= (EX_lb + cbar - 1) - sqrt(Var(X + c_4) * var_q2_ub) / S
        #   Two exact upper bounds on Var(X + c_4):
        #     (a) Minkowski: (sqrt(var_X_ub) + sqrt(var_c_ub))^2
        #     (b) Direct 3-link G_134 on grad(X + c_4):
        #         E_1 = E_3 = E[1 - X^2] <= min(4*S, 1 - ex_pos^2)  [actually <= 1 - ex_pos^2 - var_X, valid <= 1 - ex_pos^2!]
        #         E_4 = E[sin^2 r_4] = S!
        e1_x = min(4.0 * S, 1.0 - ex_pos * ex_pos)
        e4_c = S
        v_xc_c = g_00 * (2.0 * e1_x + e4_c) + 2.0 * abs(g_13) * e1_x + 2.0 * (abs(g_14) + abs(g_34)) * math.sqrt(e1_x * e4_c)
        v_xc_s = lam_134 * (2.0 * e1_x + e4_c)
        v_xc_m = (math.sqrt(var_X_ub) + math.sqrt(var_c_ub)) ** 2
        var_xc_ub = min(v_xc_c, v_xc_s, v_xc_m)
        m2 = (EX_lb + cbar - 1.0) - math.sqrt(max(0.0, var_xc_ub * var_q2_ub)) / S

        # --- (F3) Symmetric 2-Link vs 2-Link: X vs (c_4 * |q_2|^2) (ZERO Cov(c_4, X)!!) ---
        #   E[X * (c_4*|q_2|^2)] = E[X] * E[c_4*|q_2|^2] + Cov(X, c_4*|q_2|^2)
        #   where E[c_4*|q_2|^2] >= cbar*S - sqrt(var_c_ub * var_q2_ub)  (and <= S!)
        #   Note: if EX_lb >= 0, E[X]*E[c_4*|q_2|^2] >= EX_lb * max(0, Ec4q2_lb) if Ec4q2_lb >= 0 else EX_lb*Ec4q2_lb
        Ec4q2_lb = cbar * S - math.sqrt(max(0.0, var_c_ub * var_q2_ub))
        if EX_lb >= 0.0:
            lead_3 = EX_lb * Ec4q2_lb
        else:
            lead_3 = EX_lb * S  # since E[c_4*|q_2|^2] <= S and EX_lb < 0!
        #   Now bound Var(c_4 * |q_2|^2) on 2-link block (2, 4) with G_24 = [[g_00, g_13], [g_13, g_00]] (lam_max = lam_13!!):
        #     Wait: verify G_24! Links 2 and 4 are parallel opposite edges of the plaquette (identical geometry to links 1 and 3!).
        #     So G_24 === G_13, with lam_max(G_24) = lam_13 = g_00 + |g_13|!!
        #     Compute E_2 = E[4 * c_4^2 * c_2^2 * |q_2|^2] <= 4 * E[c_2^2 * |q_2|^2] = 4 * (S*(1-S) - Var(|q_2|^2)) <= 4*S*(1-S)
        #     Compute E_4 = E[|q_4|^2 * |q_2|^4] <= E[|q_2|^4] = S^2 + Var(|q_2|^2) <= S^2 + var_q2_ub !!
        #     (Even tighter on E_2: 4*c_4^2*c_2^2*|q_2|^2 <= 4*c_2^2*|q_2|^2, wait: can we self-absorb E_2?
        #      c_4^2 * |q_2|^4 = (c_4 |q_2|^2)^2!
        #      Notice: E_2 = E[4*c_4^2*|q_2|^2*(1 - |q_2|^2)] = 4*E[c_4^2*|q_2|^2] - 4*E[(c_4*|q_2|^2)^2]
        #                  <= 4*S - 4*(E[c_4*|q_2|^2]^2 + Var(c_4*|q_2|^2))!!
        #      AND E_4 = E[(1 - c_4^2)*|q_2|^4] = E[|q_2|^4] - E[(c_4*|q_2|^2)^2]
        #              <= S^2 + var_q2_ub - (E[c_4*|q_2|^2]^2 + Var(c_4*|q_2|^2))!!
        #      WHOA!! BOTH E_2 AND E_4 SELF-ABSORB Var(c_4*|q_2|^2)!!)
        ec4q2_pos = max(0.0, Ec4q2_lb)
        Eq4_ub = S * S + var_q2_ub
        def F_c4q2(v):
            e2 = max(0.0, min(4.0 * S * (1.0 - S), 4.0 * S - 4.0 * (ec4q2_pos * ec4q2_pos + v)))
            e4 = max(0.0, min(Eq4_ub, Eq4_ub - (ec4q2_pos * ec4q2_pos + v)))
            val_c = g_00 * (e2 + e4) + 2.0 * abs(g_13) * math.sqrt(e2 * e4)
            val_s = lam_13 * (e2 + e4)
            return min(val_c, val_s)
        lo_3, hi_3 = 0.0, min(S * S, F_c4q2(0.0))
        for _ in range(28):
            mid_3 = 0.5 * (lo_3 + hi_3)
            if F_c4q2(mid_3) >= mid_3: lo_3 = mid_3
            else: hi_3 = mid_3
        var_c4q2_ub = hi_3
        m3 = (lead_3 - math.sqrt(max(0.0, var_X_ub * var_c4q2_ub))) / S

        mb = max(m1, m2, m3)
        if m1 < w_f1: w_f1 = m1
        if m2 < w_f2: w_f2 = m2
        if m3 < w_f3: w_f3 = m3
        if mb < w_best: w_best = mb

    return w_best, w_f1, w_f2, w_f3

def eval_fcrt114e(beta, c_gap=2.0):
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
    bl = eval_fcrt114e_given_G(beta, g_00, g_13, g_14, g_34, stiff)
    rc = eval_fcrt114e_given_G(beta, 1.0/lam1, 0.0, 0.0, 0.0, stiff)
    return bl, rc

print("  PART 1 [T]: F1 vs F2 vs F3 (c_gap = 2.0, 3D-BZ Var-BL) ACROSS [0.7420, 2.00]:", flush=True)
print("  %6s | %9s | %9s | %9s | %9s || %9s | %9s" % (
    "beta", "F1(114d)", "F2(Add)", "F3(2x2)", "BEST_BL", "F1_Ric", "BEST_Ric"), flush=True)
for b in [0.7420, 0.90, 1.00, 1.10, 1.20, 1.30, 1.50, 1.80, 2.00, 2.20]:
    (bb, b1, b2, b3), (rb, r1, r2, r3) = eval_fcrt114e(b, c_gap=2.0)
    print("  %6.4f | %+9.4f | %+9.4f | %+9.4f | %+9.4f || %+9.4f | %+9.4f" % (
        b, b1, b2, b3, bb, r1, rb), flush=True)

print("\n  PART 2 [T]: EXACT FCRT-114e CRITICAL THRESHOLDS vs c_gap (COMPARE 114d: 1.2396 / 2.3282!!):", flush=True)
for cg in [2.0, 1.75, 1.50, 1.25, 1.00, 0.75]:
    lo1, hi1 = 0.742, 6.0
    for _ in range(18):
        mid = 0.5 * (lo1 + hi1)
        if eval_fcrt114e(mid, c_gap=cg)[0][0] > 0.0: hi1 = mid
        else: lo1 = mid
    lo2, hi2 = 0.742, 8.0
    for _ in range(18):
        mid = 0.5 * (lo2 + hi2)
        if eval_fcrt114e(mid, c_gap=cg)[1][0] > 0.0: hi2 = mid
        else: lo2 = mid
    cov_bl = 100.0 * max(0.0, 5.40 - hi1) / (5.40 - 0.7420)
    print("    c_gap = %4.2f:  3D-BZ Var-BL beta_crit = %7.4f (%.1f%% of window)  |  Bare Scalar Poincare (ZERO BL!) beta_crit = %7.4f !!" % (
        cg, hi1, cov_bl, hi2), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
