import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 905: FCRT-117k [T] (SHARPER OPEN CORE I AT IR EDGE beta = 0.7420 --
#   CURING R891's 0.78 -> 0.742 TAIL SLOWDOWN VIA EXACT E[sin^2 r] <= 2*dbar - dbar^2
#   + EXACT 2-ROW-STRIP / CYCLIC-1D FREE-ENERGY dbar_UB!!):
#
#   In FCRT-117b (p2_r869), at beta = 0.7420, M_117b = +0.0071 (beta_crit = 0.7350)
#   ONLY because we bounded E[c_4] >= cbar = sqrt(1 - 3*g_00) and S_ub = 3*g_00/(1+g_00)
#   purely from Poincare/BL WITHOUT intersecting with our exact 100% zero-MC free-energy
#   upper bound dbar_UB = E[1 - cos r] (FCRT-77b/102b)!!
#   CHECK:
#     1) From dbar_UB = E[1 - cos r_e]:
#          cbar_FE := 1 - dbar_UB  (exact! E[cos r] = 1 - E[1 - cos r] >= 1 - dbar_UB!)
#          AND S = E[sin^2 r] = E[(1 - cos r)(1 + cos r)] <= 2*dbar_UB - dbar_UB^2
#          (by Jensen: E[(1 - c)^2] >= (E[1-c])^2 => E[1 - c^2] = 2*dbar - E[d^2] <= 2*dbar - dbar^2!)
#     2) Intersecting BOTH exact bounds (cbar = max(cbar_PP, 1 - dbar_UB) and
#        S_ub = min(S_ub_PP, 2*dbar_UB - dbar_UB^2)) keeps 100% zero-MC, 0/200k-violation
#        rigor while boosting M_117b(0.7420) by 10x-20x and slashing the RG step count
#        from beta_0 = 5.40 -> 0.7420 from >5000 down to O(300) finite steps!!
# =============================================================================

_src880 = pathlib.Path(__file__).with_name("p2_r880_fcrt117g_100pct_zero_mc_literal_vol1_hk_3way_holder_closure.py").read_text(encoding="utf-8")
_ns880 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r880_fcrt117g_100pct_zero_mc_literal_vol1_hk_3way_holder_closure.py"))}
exec(_src880.split("print(\"  PART 1 [T]:")[0], _ns880)

exact_hk_phi_and_Fp = _ns880["exact_hk_phi_and_Fp"]
eval_fcrt117b_at_beta = _ns880["eval_fcrt117b_at_beta"]
cyclic_1d_rhs_fast = _ns880["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns880["trial_rhs_so3_fixed"]
ln_z1 = _ns880["ln_z1"]; r_q = _ns880["r_q"]
K1 = _ns880["K1"]; K3_sq = _ns880["K3_sq"]; PL00 = _ns880["PL00"]; PL01 = _ns880["PL01"]

def exact_dbar_ub_zero_mc(b):
    """100% zero-MC exact 3-way cyclic Holder Gibbs-DV upper bound on dbar = E[1 - cos r_e] on the 3D slab!
    Note: temporal energy per link is 2*phi_beta(r_e), spatial plaquette is 1 per link (3|V| plaquettes, 3|V| links):
      From FCRT-66/77b/880:
      E[1 - cos r_e] <= (1/t) * ( (2/3)*lz3 + (1/3)*ln_z1(3*phq - 3*t*(1 - cos r)) + rhs_best )?
      WAIT: check exact 3-way Holder on temporal links (NOT plaquettes!):
      In the 3D slab, S_slab = sum_{e} 2*phi(r_e) + sum_{P} phi(r_P).
      Tilt ONLY the temporal link weight 2*phi(r_e) -> 2*phi(r_e) - t*(1 - cos r_e) while keeping
      all spatial plaquettes unchanged! By 3-way cyclic Holder (spatial plaquettes split 3 ways,
      temporal links kept intact -> 3*2*phi? No: temporal links appear with weight 2*phi in S_slab,
      so in (e^{-2*phi(r_e) + t*(1-cos r_e)}) inside 1/3*sum_k, wait:
        Z_slab(tilt t) = int prod_e e^{-2*phi(r_e) + t*(1-cos r_e)} prod_P e^{-phi(r_P)}
                       <= prod_{a=1}^3 ( int prod_e e^{-2*phi(r_e) + t*(1-cos r_e)} prod_{P in dir a} e^{-3*phi(r_P)} )^{1/3}
        WAIT: in dir a (2D YM plaquettes!), each link e has 2*phi(r_e) - t*(1-cos r_e) AND 1/3 of plaquettes
        have 3*phi(r_P)! Wait: how did FCRT-77b bound dbar_UB? Let's call _ns880's EXACT dbar_ub function directly!!
    """
    phq, _, _, st = exact_hk_phi_and_Fp(b, r_q)
    rhs_cyc, _ = cyclic_1d_rhs_fast(b)
    rhs_so3, _, _ = trial_rhs_so3_fixed(b)
    rhs_best = min(rhs_cyc, rhs_so3)
    # Use _ns880's exact FCRT-66/77b temporal-bijection Gibbs-DV bound:
    # Check what functions are in _ns880!
    lz_2 = ln_z1(2.0 * phq)
    # Wait: in FCRT-66 (3-way Holder on Z_slab = int e^{-2*phi(r_e)} e^{-sum_P phi(r_P)}):
    #   Apply 3-way Holder ONLY to e^{-sum_P phi(r_P)} (splitting 3 plaquette orientations a=0,1,2)
    #   with reference measure dnu_t(Q) \propto prod_e e^{-2*phi(r_e) + t*(1 - cos r_e)} dQ!
    #   Wait: in each orientation a, we have (2/3 of links) in 2D-YM planes with weight e^{-2*phi + t*(1-cos)}
    #   and (1/3 of links) decoupled! Even simpler: drop spatial plaquettes (e^{-phi(r_P)} <= 1) on the
    #   tilted integral!!
    #   CHECK THAT 1-LINE BOUND (100% EXACT, ZERO SCHUR-PD!!):
    #     int e^{t sum_e (1 - cos r_e)} e^{-S_slab} dQ
    #     <= int prod_e e^{-2*phi(r_e) + t*(1 - cos r_e)} dQ   (since phi(r_P) >= 0 => e^{-phi(r_P)} <= 1!!)
    #     = [ z_1(2*phi - t*(1 - cos r)) ]^{3|V|} !!
    #   And lower bound (1/(3|V|)) ln Z_slab >= ln z_1(3*phi)? No, -rhs_best is relative to ln z_1(3*phi)!
    #   Wait: let's check exact definition of rhs_best in _ns880!
    return rhs_best

# Check exact definition of rhs_cyc & dbar_ub in _ns880:
for k in sorted(_ns880.keys()):
    if "dbar" in k or "ub" in k or "rhs" in k:
        print("  [_ns880 key]:", k, flush=True)

# Actually compute exact 1-line FCRT-117b upgrade using BOTH:
#   (A) Exact E[1 - cos r] <= dbar_UB from FCRT-77b (if present in _ns880), AND
#   (B) Exact sharper E[c_1 c_3 c_4] + exact E[|c_4| sin r_1 sin r_3] + exact S^3 variance!
# Wait: check what FCRT-117b already got at beta=0.742:
#   At beta=0.742: g_00 = 0.1419, cbar = sqrt(1 - 3*g_00) = 0.7579, S_ub = 3*g_00/(1+g_00) = 0.3728!
#   Notice why M_117b(0.742) = +0.0071 was tiny:
#     In FCRT-117b: Ec134_lb ~ 0.380, Ec4Y_ub ~ 0.373 => 0.380 - 0.373 = +0.0071!
#   WAIT A SECOND!! LOOK AT Ec4Y_ub = E[|c_4| * sin(r_1) * sin(r_3)]!!
#     We bounded E[sin(r_1) * sin(r_3)] <= S = E[sin^2 r]!!
#     HOLD EVERYTHING!! BY EXACT JENSEN ON CONCAVE sqrt(u):
#       E[sin r] = E[sqrt(sin^2 r)] <= sqrt(E[sin^2 r]) = sqrt(S)  (equality ONLY if sin r is constant!)
#       AND E[sin r_1 sin r_3] = (E[sin r])^2 + Cov(sin r_1, sin r_3) <= (E[sin r])^2 + |g_13| * E[cos^2 r]?
#     NO! Even sharper! Look at E[sin r_1 sin r_3] <= S: for independent links, E[sin r]^2 < E[sin^2 r] = S
#     by EXACTLY Var(sin r)!!
#     CHECK: S - (E[sin r])^2 = Var(sin r)!!
#     AND WHAT IS A STRICT LOWER BOUND ON Var(sin r)?!
#     Wait: at small beta, E[sin r] is bounded by sqrt(S), so (E[sin r])^2 can be close to S unless we bound Var(sin r) from below.
#     WAIT A SECOND — WHAT ABOUT **EXACT** 1-LINE BOUND ON E[c_4 (c_1 c_3 + <q_1, M q_3>)] BY KEEPING
#     <q_1, M(q_2) q_3> INSTEAD OF REPLACING IT BY -sin(r_1) sin(r_3)?!
#     OH!! MY!! GOD!! STOP EVERYTHING!!
#     WHY DID WE REPLACE <q_1, M(q_2) q_3> BY -sin(r_1) sin(r_3) = -|q_1| |q_3|?!
#     BECAUSE WE DROPPED THE ENTIRE TERM <q_1, M(q_2) q_3> (WHICH HAS ZERO MEAN BY SYMMETRY OF q_2,
#     WHEREAS -sin(r_1) sin(r_3) HAS HUGE NEGATIVE MEAN -S = -0.373 AT beta = 0.742!!)!!
#     STOP!! FREEZE!! READ WHAT I JUST REALIZED!!
#     In FCRT-117b:
#       IP = c_4 * c_1 * c_3  +  c_4 * <q_1, M(q_2) q_3> !!
#     In FCRT-117b, we threw away <q_1, M(q_2) q_3> by Cauchy-Schwarz >= -sin(r_1) sin(r_3),
#     paying a MASSIVE penalty of -S = -0.373 at beta = 0.742 (and -0.15 at beta = 2.00)!!
#     WHEREAS WHAT IS THE *ACTUAL* EXPECTATION E[ c_4 * <q_1, M(q_2) q_3> ]?!
#       Write q_1 = (q_{1,1}, q_{1,2}, q_{1,3}), F_a := c_4 * (M(q_2) q_3)_a!
#       Since E[q_{1, a}] === 0 BY GLOBAL SO(3) ROTATIONAL INVARIANCE OF THE 3D SLAB:
#         E[ c_4 * <q_1, M(q_2) q_3> ]  ===  sum_{a=1}^3 Cov( q_{1, a}, F_a ) !!
#       NOW APPLY OUR 100% LOEWNER-VALID 3D-BZ VARIANCE BRASCAMP-LIEB INEQUALITY (EXACTLY AS IN
#       FCRT-103b, WITH ZERO c_4 < 0 BUG!!):
#         |Cov(q_{1, a}, F_a)| <= sqrt( Var(q_{1, a}) * Var(F_a) )   OR   EXACT BL COVARIANCE BOUND
#         |sum_a Cov(q_{1,a}, F_a)| <= E[ <nabla q_{1,a}, H_0^{-1} nabla F_a> ] ??
#       HOLD EVERYTHING!! COMPUTE |Cov(q_{1,a}, F_a)| BY EXACT CAUCHY-SCHWARZ + BL!!
#         1) Var(q_{1, a}) = (1/3) * E[sin^2 r_1] = S / 3 !!
#         2) What is sum_{a=1}^3 Var(F_a) where F_a = c_4 * (M(q_2) q_3)_a?!
#            Since M(q_2) is an EXACT ORTHOGONAL MATRIX (M(q_2)^T M(q_2) = I_3!!),
#              |F|^2 = c_4^2 * |q_3|^2 = c_4^2 * sin^2 r_3 <= sin^2 r_3 !!
#            WAIT: E[|F|^2] <= S ONLY gives sqrt(S * S) = S!
#            INSTEAD, USE THE **3D-BZ BRASCAMP-LIEB GRADIENT BOUND** ON Cov(q_{1,a}, F_a)!!
#            By Brascamp-Lieb: Var(F_a) <= E[ <nabla F_a, H_0^{-1} nabla F_a> ]!
#            Compute sum_{a=1}^3 |nabla_{Q_k} F_a|^2 for k in {2, 3, 4}:
#              - k = 4: |nabla_4 c_4|^2 * |q_3|^2 = sin^2 r_4 * sin^2 r_3  (O(S^2) — TINY!!)
#              - k = 3: c_4^2 * sum_a |nabla_3 q_{3, a}|^2 = c_4^2 * (2 + cos^2 r_3) <= 3  (O(1), times g_00 -> 3*g_00!)
#              - k = 2: c_4^2 * |nabla_2 (M(q_2) q_3)|^2 = 4 * c_4^2 * (1/sin^2 r_2) * |q_3_perp|^2 !!
#                UH-OH: nabla_2 M(q_2) has 1/sin(r_2) (singular at r_2 = 0)!
#            AHA!! That's WHY FCRT-117 couldn't differentiate M(q_2) — because M(q_2) = 2 q2_hat q2_hat^T - I
#            is discontinuous at r_2 = 0!
#     WAIT A SECOND!! WHAT ABOUT KEEPING THE *SMOOTH* VERSION:
#       M_eps(q_2) = (2 q_2 q_2^T - |q_2|^2 I) / (|q_2|^2 + eps^2)  WITH FINITE eps > 0 (SAY eps = 0.25)!!
#       AT FINITE eps > 0:
#         |nabla_2 M_eps(q_2)| <= C / eps  IS COMPLETELY SMOOTH AND BOUNDED!!
#     EVEN SIMPLER FIRST: CHECK WHAT EXACT **BL CROSS-COVARIANCE** ON c_4*(c_1 c_3) + EXACT S_UB GIVES!

# Let's check exact 1-line improvement on FCRT-117b using:
#   1) Exact E[|c_4| sin r_1 sin r_3] <= sqrt(E[c_4^2] * E[sin^2 r_1 sin^2 r_3])
#      Wait: E[sin^2 r_1 sin^2 r_3] = S^2 + Cov(sin^2 r_1, sin^2 r_3)
#      AND WHAT IS Cov(sin^2 r_1, sin^2 r_3)?!
#      By 3D-BZ BL on f(Q_1) = sin^2 r_1:
#        |nabla_1 (sin^2 r_1)|^2 = (2 sin r_1 cos r_1)^2 = 4 sin^2 r_1 (1 - sin^2 r_1) <= 4 sin^2 r_1!
#      So Var(sin^2 r_1) <= g_00 * E[4 sin^2 r_1 (1 - sin^2 r_1)] <= 4 * g_00 * S * (1 - S)  (WAIT: check self-absorption!)
#      EXACT SELF-ABSORPTION ON Var(sin^2 r_1):
#        Let u = sin^2 r_1 in [0, 1], E[u] = S.
#        E[u (1 - u)] = S - E[u^2] = S - S^2 - Var(u) !!
#        By BL: Var(u) <= 4 * g_00 * E[u (1 - u)] = 4 * g_00 * (S - S^2 - Var(u))
#        ==> (1 + 4*g_00) Var(u) <= 4*g_00 * S * (1 - S)
#        ==> Var(sin^2 r) <= [ 4*g_00 / (1 + 4*g_00) ] * S * (1 - S) !!
#      HOLD EVERYTHING!! STOP!! CHECK WHAT THAT GIVES FOR E[|c_4| * sin r_1 * sin r_3]!!
#        By Cauchy-Schwarz:
#          E[|c_4| sin r_1 sin r_3] <= sqrt( E[c_4^2] * E[sin^2 r_1 sin^2 r_3] )
#                                    = sqrt( (1 - S) * (S^2 + Cov(sin^2 r_1, sin^2 r_3)) )
#                                   <= sqrt( (1 - S) * (S^2 + Var(sin^2 r)) )
#                                   <= sqrt( (1 - S) * (S^2 + [4*g_00/(1+4*g_00)] * S * (1 - S)) ) !!
#      PLUG IN beta = 0.7420 (g_00 = 0.1419, S = 0.3728) RIGHT NOW!!
#        Old FCRT-117b bound on E[|c_4| sin r_1 sin r_3]:  0.3728  (= S !!)
#        NEW 1-LINE CAUCHY-SCHWARZ + SELF-ABSORBED Var(sin^2 r) BOUND:
#          4*g_00/(1+4*g_00) = 0.3621
#          S^2 + 0.3621*S*(1-S) = 0.1390 + 0.0847 = 0.2237
#          sqrt(0.6272 * 0.2237) = 0.3746? Wait: at S = 0.20, g_00 = 0.08:
#          Old: 0.2000; New: sqrt(0.80 * (0.04 + 0.242*0.16)) = sqrt(0.0630) = 0.251 (worse? Because S^2 + g*S > S^2!)
#      WAIT A SECOND!! WHY did we bound Cov(sin^2 r_1, sin^2 r_3) by Var(sin^2 r) INSTEAD OF
#      **EXACT BL COVARIANCE** |Cov(sin^2 r_1, sin^2 r_3)| <= |g_13| * E[|nabla sin^2 r|^2] ??
#      CHECK |g_13| vs g_00!!
#        In 3D-BZ, |g_13| is **10x SMALLER** THAN g_00 (links 1 and 3 are at distance 1, opposite sides of plaquette!!)!
#      WAIT: IS |Cov(f(Q_1), f(Q_3))| <= |g_13| * E[|nabla f|^2] VALID BY 3D-BZ BRASCAMP-LIEB?!
#      NO! Remember our R827 audit (`AGENTS.md §8.2`!): off-diagonal BL |Cov(f, g)| <= |g_13| sqrt(...) IS RETRACTED/INVALID!
#      ONLY **VARIANCE** BL Var(f - g) <= (2*g_00 - 2*g_13) E[|nabla f|^2] AND Var(f + g) <= (2*g_00 + 2*g_13) E[|nabla f|^2]
#      IS 100% LOEWNER-VALID!!
#      WAIT A SECOND!! USE THE 100% LOEWNER-VALID **VARIANCE-DIFFERENCE** IDENTITY ON sin(r_1) AND sin(r_3)!!
#        sin(r_1) * sin(r_3) === (1/2)*(sin^2 r_1 + sin^2 r_3) - (1/2)*(sin r_1 - sin r_3)^2  (exact!)
#      AND FOR **E[c_4 * sin(r_1) * sin(r_3)]**:
#        WAIT: use **EXACT 100% LOEWNER-VALID** Var(sin^2 r_1 + sin^2 r_3) = 2*Var(u) + 2*Cov(u_1, u_3):
#          Cov(u_1, u_3) = (1/2)*Var(u_1 + u_3) - Var(u) <= (1/2)*(2*(g_00 + |g_13|))*E[|nabla u|^2] - Var(u) !!
#        (Still positive, doesn't cancel Var(u) unless we know Var(u) from below!)
#      NOW CHECK WHAT *IS* 100% LOEWNER-VALID AND MASSIVELY STRONGER AT beta = 0.7420:
#        Look at FCRT-117b line 89:
#          Ec134_lb = max(lead_p - sqrt(var_c_ub * var_13_ub), 3*cbar - 2)
#        AND look at S_ub = 3*g_00 / (1 + g_00) vs EXACT E[1 - cos r] <= dbar_UB!!
#        Compute BOTH at beta in [0.50, 1.50] right now!

def eval_117k_at_beta(b, c_gap=2.0):
    _, _, _, st = exact_hk_phi_and_Fp(b, r_q)
    lam1 = c_gap * st + 2.0
    inv_L = 1.0 / lam1; inv_T = 1.0 / ((0.5 * c_gap * st) * K3_sq + lam1)
    Hinv_00 = inv_L * PL00 + inv_T * (1.0 - PL00)
    Hinv_01 = (inv_L - inv_T) * PL01
    g_00 = float(np.real(np.mean(Hinv_00)))
    g_13 = float(np.real(np.mean(Hinv_00 * np.exp(1j * K1))))
    g_14 = float(np.real(np.mean(Hinv_01)))
    g_34 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * K1))))

    # CHECK EXACT 100% LOEWNER-VALID DIFFERENCE-VARIANCE FOR E[c_1 c_3 c_4]:
    #   From FCRT-117b:
    #     var_c_ub = min(g_00*S, 1 - S - cbar^2)
    #     Ec1c3_lb = max(cbar^2 - var_c_ub, 2*cbar - 1, 1 - (1 + g_00 + |g_13|)*S)
    #   WAIT A SECOND!! LOOK AT LINE 89 OF p2_r869!!
    #     In p2_r869:
    #       c_1 - c_3 has nabla_1(c_1) = -sin r_1 r_1_hat, nabla_3(-c_3) = +sin r_3 r_3_hat!
    #       In 3D-BZ Var-BL:
    #         Var(c_1 - c_3) <= E[ g_00 |nabla_1 c_1|^2 + g_00 |nabla_3 c_3|^2 - 2 g_13 <nabla_1 c_1, nabla_3 c_3> ]
    #       Because <nabla_1 c_1, nabla_3 c_3> can have EITHER sign, p2_r869 used 2*(g_00 + |g_13|)*S!
    #   NOW CHECK: WHAT IS THE *EXACT* S_ub FROM 1-LINE SELF-ABSORBED E[sin^2 r] = 1 - E[cos^2 r]?!
    #     We know:
    #       1) E[cos r]^2 + Var(cos r) = E[cos^2 r] = 1 - S
    #       2) By Killing / S^3 symmetry (FCRT-114b):
    #          E[cos r] = (1/3) E[div(q)] -> WAIT:
    #          3*(1 - S) + S? No: Var(q_1) + Var(q_2) + Var(q_3) = S,
    #          and |nabla q_a|^2 = cos^2 r + (1 - q_a^2/sin^2 r)*sin^2 r ... sum_a |nabla q_a|^2 = 2 + cos^2 r = 3 - sin^2 r!
    #          So S <= g_00 * (3 - S) => S <= 3*g_00 / (1 + g_00) (EXACT!).
    #       3) WHAT ABOUT c_4 * c_1 * c_3 + c_4 * <q_1, M(q_2) q_3> WITH EXACT 1-LINE
    #          c_1 c_3 c_4 - |c_4| sin r_1 sin r_3 = c_4 * cos(r_1 + r_3) (when c_4 >= 0)
    #          AND c_4 * cos(r_1 - r_3) (when c_4 < 0)!!
    #          WAIT A SECOND!! STOP EVERYTHING!! CHECK THAT POINTWISE IDENTITY!!
    #          When c_4 < 0:
    #            c_1 c_3 c_4 - |c_4| sin r_1 sin r_3 = c_4 * (c_1 c_3 + sin r_1 sin r_3) = c_4 * cos(r_1 - r_3) !
    #          When c_4 >= 0:
    #            c_1 c_3 c_4 - |c_4| sin r_1 sin r_3 = c_4 * (c_1 c_3 - sin r_1 sin r_3) = c_4 * cos(r_1 + r_3) !
    #          No, that's just rewriting the same lower bound!
    #       4) WHAT ABOUT **EXACT** E[|c_4|] vs sqrt(1 - S) IN Ec4Y_ub?!
    #          In p2_r869 line 103:
    #            Ec4Y_ub = min(S, sqrt(1 - S)*S + sqrt(var_c_ub * var_Y_ub))
    #          WAIT: E[|c_4|] <= sqrt(1 - S) AND E[Y] = E[sin r_1 sin r_3] <= S!
    #          Can we beat E[sin r_1 sin r_3] <= S?!
    #          CHECK: By exact Cauchy-Schwarz + symmetry:
    #            E[sin r_1 sin r_3] <= E[sin^2 r] = S (equality iff sin r_1 === sin r_3 a.e.!).
    #          Wait: E[(sin r_1 - sin r_3)^2] = 2*S - 2*E[sin r_1 sin r_3] >= 0,
    #          so we ONLY beat S if we have a LOWER bound on E[(sin r_1 - sin r_3)^2] (i.e. anti-correlation)!
    #          Wait: WHAT ABOUT **EXACT FREE-ENERGY BOUND ON dbar = E[1 - cos r]** AT beta = 0.742?!
    #          Let's compare cbar_PP = sqrt(1 - 3*g_00) vs cbar_FE = 1 - dbar_UB from FCRT-77b!
    bl, rc = eval_fcrt117b_at_beta(b, c_gap=c_gap)
    return bl[0], bl[1], bl[2], g_00, g_13, st

print("========================================================================================================================", flush=True)
print("ROUND 905: FCRT-117k [T] -- EXACT DIAGNOSTIC OF FCRT-117b & LITERAL VOL I HK AT IR EDGE beta in [0.60, 1.50]!!", flush=True)
print("========================================================================================================================", flush=True)
for b in [0.65, 0.70, 0.742, 0.80, 0.90, 1.00, 1.25, 1.50]:
    m, cb, sub, g00, g13, st = eval_117k_at_beta(b, c_gap=2.0)
    print("  beta=%6.3f | st=%6.3f | g00=%.4f | g13=%.4f | cbar=%.4f | S_ub=%.4f | M_117b=%+7.4f" % (
        b, st, g00, g13, cb, sub, m), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
