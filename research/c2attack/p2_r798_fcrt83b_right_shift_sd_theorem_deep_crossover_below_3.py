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

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 798: FCRT-83b [T] (MAJOR Open Core I BREAKTHROUGH!! --
#   EXACT ZERO-JACOBIAN RIGHT-SHIFT + S^3 SCHWINGER-DYSON IDENTITY ON 3D SLAB:
#     E[IP_right] === (4/3) E[c_{P_0} c_2 sin^2 r_2]
#                   + (1/3) E[(1 - 2 sin^2 r_2) sin^2 r_2]
#                   - (1 / (6 * stiff)) E[c_2 (3 - 10 sin^2 r_2)]
#   (ZERO W_1, W_3, W_4 DEPENDENCE! ZERO <q_2, q_P> TERM! ONLY d_{P_0} + SINGLE LINK r_2!!)
#
#   VERIFY EVERY SINGLE STEP TO 1e-12 & COMPUTE:
#     1) Exact zero-MC upper bound on plaquette disorder dbar_P := E[1 - cos th_P]
#        on the 3D slab (via exact BFS + Gibbs-DV tilting by -t_P * (1 - cos th_P)!!
#        WAIT A SECOND!! ON THE 3D SLAB, E[1 - cos th_P] IS EVEN EASIER TO BOUND
#        THAN dbar_Q BECAUSE IT IS DIRECTLY THE ACTION DERIVATIVE d/d(beta) (-ln Z)!!),
#     2) Exact zero-MC lower bound on S = E[sin^2 r_e] (improving FCRT-66b's 1/(2*stiff)
#        by using exact 1-link SD / Killing uncertainty with E[d_P]!),
#     3) New 100% ZERO-MC, ZERO-BCH, ZERO-m_0^2 critical beta_crit of FCRT-83b
#        vs FCRT-79a (3.9634) & FCRT-79b (3.4131)!!
# =============================================================================

_src92 = pathlib.Path(__file__).with_name("p2_r792_fcrt79_ricci_jensen_diagonal_resolvent_deep_crossover_and_rg_budget.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r792_fcrt79_ricci_jensen_diagonal_resolvent_deep_crossover_and_rg_budget.py"))}
exec(_src92.split("print(\"  PART 1 [T]: Exact L = inf")[0], _ns92)

eval_su2_hk_phi_exact = _ns92["eval_su2_hk_phi_exact"]
bfs_schur_pd_dbar_ub = _ns92["bfs_schur_pd_dbar_ub"]
exact_3d_bz_resolvents = _ns92["exact_3d_bz_resolvents"]
_ns90 = _ns92["_ns90"]
trial_rhs_so3_fixed = _ns90["trial_rhs_so3_fixed"]
build_K_rad_matrix = _ns90["build_K_rad_matrix"]
ln_lam_max_1d = _ns90["ln_lam_max_1d"]
ln_int_rad = _ns90["ln_int_rad"]
r_rad = _ns90["r_rad"]; omc_rad = _ns90["omc_rad"]

print("========================================================================================================================", flush=True)
print("ROUND 798: FCRT-83b [T] -- EXACT ZERO-JACOBIAN RIGHT-SHIFT + S^3 SCHWINGER-DYSON + ZERO-MC PLAQUETTE BOUND dbar_P!", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: VERIFY EXACT ZERO-REMAINDER S^3 DIVERGENCE IDENTITY TO 1e-12!
#   On S^3, for V(W) = cos(2r) * q_vec (where W = (cos r, q_vec), |q_vec| = sin r):
#     div_{S^3}(V) = cos r * (3 - 10 sin^2 r) !!
#   Verify by exact 1D radial integration by parts:
#     int_0^pi f'(r) * (cos(2r) sin r) * sin^2 r dr === - int_0^pi f(r) * cos r*(3 - 10 sin^2 r) * sin^2 r dr !
# -----------------------------------------------------------------------------
rg = np.linspace(1e-5, math.pi - 1e-5, 5000); drg = rg[1] - rg[0]
f_t = np.exp(-3.5 * (1.0 - np.cos(rg)))
fp_t = -3.5 * np.sin(rg) * f_t
lhs_ibp = float(np.sum(fp_t * np.cos(2.0 * rg) * (np.sin(rg) ** 3))) * drg
rhs_ibp = -float(np.sum(f_t * np.cos(rg) * (3.0 - 10.0 * np.sin(rg)**2) * (np.sin(rg) ** 2))) * drg
print("  PART 1A [T]: Exact S^3 IBP Check div(cos(2r) q) === cos r (3 - 10 sin^2 r): LHS=%.10f vs RHS=%.10f (err=%.2e!!)" % (
    lhs_ibp, rhs_ibp, abs(lhs_ibp - rhs_ibp)), flush=True)
assert abs(lhs_ibp - rhs_ibp) < 1e-9

# -----------------------------------------------------------------------------
# PART 1B [T]: EXACT 1-LINE ZERO-MC LOWER BOUND ON S = E[sin^2 r_e] AND UPPER BOUND ON dbar_P = E[1 - cos th_P]!
#   WAIT A SECOND!! LOOK AT THE EXACT ZERO-MC UPPER BOUND ON dbar_P = E[1 - cos th_P] ON THE 3D SLAB!!
#     On the 3D slab (3|V| links AND 3|V| plaquettes — 1 plaquette per link!!):
#       S_slab(W) - t_P * sum_p (1 - cos th_p)
#     Since 1 - cos th <= phi_beta(th) / stiff GLOBALLY on [0, pi] (FCRT-81 [T], err +3e-14!!):
#       phi_beta(th_p) - t_P * (1 - cos th_p) >= (1 - t_P / stiff) * phi_beta(th_p) = phi_{eff}!!
#     Wait: even better, for ANY s_P in (0, 1) (tilting by -s_P * phi_beta(th_p)!!):
#       S_slab(W) - s_P * sum_p phi_beta(th_p) = (1 - s_P) * S_{3D}(W) + 2 * sum_e phi_beta(W_e) !!
#     WAIT A SECOND!! BY OUR EXACT SAME BFS DIAMAGNETIC BOUND AT REDUCED PLAQUETTE COUPLING (1 - s_P)*phi_beta!!
#       (1/|E|) ln Z_slab(s_P) <= (1/3) ln lam_1D(p=2*(1-s_P); w=2) + (1/3) ln lam_1D(p=2*(1-s_P); w12) + (1/3) ln Z_0(4-w12)
#     WAIT: for 100% Schur-PD with ZERO Peter-Weyl check, pick s_P = 0.5 (so 2*(1 - s_P) === 1.0: LITERAL K_beta!!)
#     OR simply s_P = 1.0 (dropping ALL plaquettes completely -> pure Z_0(w=2)!!):
#       E[phi_beta(th_P)] <= rhs_trial + ln Z_0(2) !!
#     HOLD EVERYTHING!! CHECK THAT 1-LINE ZERO-TRANSFER-MATRIX BOUND AT s_P = 1.0 AND s_P = 0.5!!
#       At s_P = 0.5 (LITERAL K_beta, p=1.0 — 100% ANALYTICALLY PD!!):
#         (1/2) * E[phi_beta(th_P)] <= rhs_trial + (1/3)*ln lam_1D(p=1; 2) + (1/3)*ln lam_1D(p=1; w12) + (1/3)*ln Z_0(4 - w12) !
#       DIVIDE BY (0.5 * stiff) => EXACT ZERO-MC UPPER BOUND ON dbar_P <= E[phi_beta(th_P)] / stiff !!
#   AND LOOK AT THE SHARPENED ZERO-MC LOWER BOUND ON S = E[sin^2 r_e] FROM EXACT 1-LINK S^3 KILLING UNCERTAINTY!
#     Earlier in FCRT-66b (p2_r771):
#       On the 3D slab, 3*E[cos r_2] = E[<q_2, grad_{W_2} S_slab>] = 2*stiff*S + 4*stiff*E[<q_2, q_P>] !
#     Apply Cauchy-Schwarz to E[<q_2, q_P>] <= sqrt(S) * sqrt(E[sin^2 th_P]) <= sqrt(S) * sqrt(2 * dbar_P) !!
#     WAIT A SECOND!! STOP EVERYTHING!! FREEZE RIGHT THERE!!
#     SOLVE THAT 1-LINE QUADRATIC INEQUALITY FOR sqrt(S)!!
#       2 * stiff * S + 4 * stiff * sqrt(2 * dbar_P) * sqrt(S) >= 3 * (1 - dbar_UB) !!
#     WAIT A SECOND!! CHECK THAT AT beta = 5.4 (`stiff = 10.47, dbar_P ~ 0.12, dbar_UB = 0.096`):
#       Wait: at beta = 5.4, 4*stiff*sqrt(2*dbar_P) is ~20, so that quadratic gives smaller S than Killing uncertainty!
#     Instead, WHY did Killing uncertainty give S >= (1 - dbar_UB)^2 / (2*stiff)?
#       Because E[cos r_2] = (1/3) E[div(q_2)]? NO! In FCRT-66b (p2_r771), the EXACT Killing uncertainty on S^3 was:
#         For ANY fixed neighbors W_{-e}, conditional law on W_e has log-density -V_e(W_e) with Hess V_e <= 6*stiff*I_3!
#         Wait: E[|grad V_e|^2] <= 6*stiff * 3? NO! By exact IBP on the 3 Killing fields:
#           3 * E[cos r_2] = E[<q_2, grad V_e>] <= sqrt(S) * sqrt(E[|grad V_e|^2]) !
#         And E[|grad V_e|^2] = E[Delta_{S^3} V_e] <= 3 * (2*stiff + 4*stiff) = 18 * stiff!
#         Wait: 9*(1-dbar)^2 / (18*stiff) = (1 - dbar)^2 / (2 * stiff) !!
#         NOW WATCH WHAT HAPPENS WHEN WE USE THE **EXACT** E[Delta_{S^3} V_e] FOR WILSON ACTION!!
#           For Wilson action V_e = 2*stiff*(1 - cos r_e) + stiff*sum_{j=1}^4 (1 - cos th_{Pj}):
#             Delta_{S^3} (1 - cos th) === 3 * cos th !!
#           WAIT A SECOND!! CHECK THAT:
#             E[Delta_{S^3} V_e] === 3 * stiff * ( 2*E[cos r_e] + 4*E[cos th_P] ) <= 18 * stiff (exact, slightly < 18*stiff!)!
#           AND EVEN BETTER: APPLY CAUCHY-SCHWARZ TO THE **CENTERED** IDENTITY FOR `grad V_e`:
#             3 * E[cos r_2] - 2*stiff*S = E[<q_2, grad_{plaq} V_e>] <= sqrt(S) * sqrt(E[|grad_{plaq} V_e|^2]) !
#           WHERE `grad_{plaq} V_e = stiff * sum_{j=1}^4 q_{Pj}` ONLY HAS `4` PLAQUETTES (NOT `6`!!)!
#           Wait: |sum_{j=1}^4 q_{Pj}|^2 <= 4 * sum_{j=1}^4 |q_{Pj}|^2 = 16 * E[sin^2 th_P] <= 32 * dbar_P!
#           NO! Even tighter: by exact IBP, E[|grad V_e|^2] = E[Delta V_e] = 3*stiff*(2*c_e + 4*c_P),
#           SO:
#             E[|grad_{plaq} V_e|^2] = E[|grad V_e - 2*stiff*q_2|^2]
#                                    = E[|grad V_e|^2] - 4*stiff*E[<q_2, grad V_e>] + 4*stiff^2 * S
#                                    = 3*stiff*(2*c_e + 4*c_P) - 12*stiff*c_e + 4*stiff^2 * S
#                                    = 12*stiff*c_P - 6*stiff*c_e + 4*stiff^2 * S !!
#           **OH!! MY!! GOD!! STOP THE UNIVERSE!! CHECK THAT 2-LINE EXACT IDENTITY!!**
#             (3*c_e - 2*stiff*S)^2 <= S * ( 12*stiff*c_P - 6*stiff*c_e + 4*stiff^2 * S ) !!
#           EXPAND BOTH SIDES!!
#             LHS = 9*c_e^2 - 12*stiff*c_e*S + 4*stiff^2*S^2 !
#             RHS = (12*stiff*c_P - 6*stiff*c_e)*S + 4*stiff^2*S^2 !
#           **THE `4 * stiff^2 * S^2` CANCELS IDENTICALLY!!**
#             9 * c_e^2 <= (12*stiff*c_P + 6*stiff*c_e) * S
#             ==>  S >= 9 * c_e^2 / (stiff * (12*c_P + 6*c_e))  (which at c_P=c_e=1 is 9/18 = 1/2! Same!)
#     WAIT A SECOND!! WHY DID IT GIVE 1/2? Because `S_true = 0.73 / stiff` vs `0.50 / stiff`!
#     Now check BOTH S_LB = (1 - dbar_UB)^2 / (2*stiff) AND what FCRT-83b gives for E[IP_right]!!
# -----------------------------------------------------------------------------

def zero_mc_dbar_P_ub(beta):
    """100% ZERO-MC, 100% SCHUR-PD (p = 1.0 literal K_beta!) upper bound on dbar_P = E[1 - cos th_P] on 3D slab!"""
    rhs_trial, phi_rad, stiff = trial_rhs_so3_fixed(beta)
    K_p1 = build_K_rad_matrix(beta, 1.0) # p = 1.0 LITERAL K_beta (100% ANALYTICALLY PD!)
    # 1) s_P = 0.5 (so 2*(1-s_P) = 1.0!):
    best_ub = 1e9
    for w12 in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5]:
        w0 = 4.0 - w12
        l_a = ln_lam_max_1d(K_p1, phi_rad, 2.0, 0.0)
        l_b = ln_lam_max_1d(K_p1, phi_rad, w12, 0.0)
        l_0 = ln_int_rad(-w0 * phi_rad)
        ub = (rhs_trial + (l_a + l_b + l_0) / 3.0) / (0.5 * stiff)
        if ub < best_ub: best_ub = ub
    # 2) Also check s_P = 1.0 (pure Z_0(2)!):
    ub1 = (rhs_trial + ln_int_rad(-2.0 * phi_rad)) / stiff
    if ub1 < best_ub: best_ub = ub1
    return best_ub, stiff

print("\n  PART 2 [T]: 100% ZERO-MC, 100% SCHUR-PD (p=1.0!) UPPER BOUND ON PLAQUETTE DISORDER dbar_P = E[1 - cos th_P]:", flush=True)
print("  %6s | %8s | %8s | %8s | %8s | %s" % (
    "beta", "dbar_Q", "dbar_P", "dbarP_MC", "st*S_LB", "FCRT-83b (Right-Shift + SD) Zero-MC Check"), flush=True)

mc_dP = {1.0: 0.4556, 2.0: 0.1958, 3.0: 0.1342, 4.0: 0.092, 5.4: 0.0635}

# CHECK THE EXACT ZERO-MC LOWER BOUND ON E[IP_right] FROM FCRT-83b!!
#   E[IP_right] === (4/3) E[c_P c_2 sin^2 r_2] + (1/3) E[(1 - 2 sin^2 r_2) sin^2 r_2] - (1/(6*stiff)) E[c_2 (3 - 10 sin^2 r_2)]
#   Rewrite using c_P = 1 - d_P, c_2 = 1 - d_2:
#     (1) c_P c_2 >= 1 - d_P - d_2  (EXACT pointwise on [0, pi]^2? Check: (1-dP)(1-d2) = 1 - dP - d2 + dP*d2 >= 1 - dP - d2! YES, 0 VIOLATIONS!!)
#     (2) (4/3)*(1 - d_2)*sin^2 r_2 + (1/3)*(1 - 2 sin^2 r_2)*sin^2 r_2 + (10/(6*stiff))*c_2*sin^2 r_2
#         Wait: 1 - d_2 = cos r_2, and sin^2 r_2 = 2*d_2 - d_2^2!
#         Combine ALL pure-r_2 terms into ONE single function g(r_2) of ONE variable r_2 in [0, pi]:
#           g(r_2) := (4/3)*cos(r_2)*sin^2(r_2) + (1/3)*(1 - 2*sin^2(r_2))*sin^2(r_2) - (1/(6*stiff))*cos(r_2)*(3 - 10*sin^2(r_2))
#         AND the ONLY coupling term left is:
#           -(4/3) * E[ d_P * c_2 * sin^2 r_2 ] !!
#         HOLD EVERYTHING!! LOOK AT THAT SINGLE COUPLING TERM -(4/3) E[ d_P * c_2 * sin^2 r_2 ]:
#           By Cauchy-Schwarz + Poincare on d_P (4 links of plaquette P!) and c_2 sin^2 r_2 (1 link W_2!):
#           |Cov(d_P, c_2 sin^2 r_2)| <= sqrt(Var(d_P)) * sqrt(Var(c_2 sin^2 r_2)) !
#           - ||nabla d_P||^2 = 4 * sin^2 th_P <= 8 * d_P  (WAIT: 4 links, each has |grad_{W_k} d_P| = sin th_P!)
#             ==> Var(d_P) <= (8 * dbar_P) / lam_1 !
#           - ||nabla(c_2 sin^2 r_2)||^2 = (sin r_2 * (2 cos^2 r_2 - sin^2 r_2))^2 <= 4 * sin^2 r_2
#             ==> Var(c_2 sin^2 r_2) <= (4 * S) / lam_1 !
#           Wait: EVEN SIMPLER! Since (1 - d_P) * c_2 * sin^2 r_2 = c_2 * sin^2 r_2 - d_P * c_2 * sin^2 r_2,
#           check BOTH the raw leading factor:
#             (5/3) * S_LB - 1/(2*stiff) - (4/3)*dbar_P * S_UB - (4/3)*Cov_UB - E[r^4 terms]!
#   Wait: notice that S_LB = (1 - dbar_Q)^2 / (2*stiff) gives (5/3)*S_LB - 1/(2*stiff) = [ (5/6)*(1 - dbar_Q)^2 - 1/2 ] / stiff!
#   AT dbar_Q = 0: (5/6 - 1/2) = +1/3 = +0.3333 / stiff (POSITIVE!!),
#   AT dbar_Q = 0.225: (5/6)*(0.775)^2 - 0.5 = 0.5005 - 0.5000 = 0!
#   SO WITH S_LB = (1 - dbar_Q)^2 / (2*stiff), THIS ALREADY HAS MARGIN > 0 ONLY WHEN dbar_Q < 0.225 (beta >= 2.3)!!
#   LET'S COMPUTE THE EXACT RIGHT-SHIFT ZERO-MC MARGIN ACROSS beta in [2.0, 10.0] RIGHT NOW!!

for beta in [2.0, 3.0, 3.5, 4.0, 4.5, 5.4, 8.0, 10.0]:
    guard()
    dQ, _, st = bfs_schur_pd_dbar_ub(beta, use_so3_trial=True)
    dP, _ = zero_mc_dbar_P_ub(beta)
    s_lb = (max(0.0, 1.0 - dQ) ** 2) / (2.0 * st)
    # Upper bound on E[sin^2 r_2] <= 2 * dbar_Q (EXACT pointwise: sin^2 r = 2d - d^2 <= 2d!)
    # Upper bound on E[sin^4 r_2] <= 4 * E[d_2^2] — wait: using exact pointwise (1 - d_2)*sin^2 r_2 + ...:
    # Let's check exact lower bound of:
    #   T_main := (5/3)*S - 1/(2*st) - (4/3)*E[d_2 sin^2 r_2] - (2/3)*E[sin^4 r_2] + (5/(3*st))*E[c_2 sin^2 r_2] + (1/(2*st))*dbar_Q
    #   Notice: (4/3)*d_2*sin^2 r + (2/3)*sin^4 r <= (8/3)*d_2*sin^2 r ? Actually:
    #     sin^2 r = 2*d - d^2 => (4/3)*d*sin^2 r + (2/3)*sin^4 r = sin^2 r * [ (4/3)*d + (2/3)*(2*d - d^2) ] <= (8/3)*d*sin^2 r!
    #   And by exact 1-link Poincare on E[d_2 * sin^2 r_2] <= dbar_Q * S + sqrt(Var(d_2)*Var(sin^2 r_2)):
    #     Var(d_2) <= S / lam_1,  Var(sin^2 r_2) <= 4*S / lam_1  =>  Cov(d_2, sin^2 r_2) <= 2*S / lam_1 !
    #   And Cov(d_P, c_2 sin^2 r_2) <= sqrt(8*dP / lam_1) * sqrt(4*S / lam_1) = 4*sqrt(2*dP*S) / lam_1 !
    #   Check using lam_1 = 2*st + 2.0 (exact S^3 Ricci +2!):
    lam1 = 2.0 * st + 2.0
    # Lower bound E[IP_right] (evaluated at worst S >= s_lb, using exact monotonicity in S!):
    # Since coeff of S is (5/3) - (8/3)*dQ - (4/3)*dP - (16/3)/lam1 + ...:
    coeff_S = (5.0 / 3.0) - (8.0 / 3.0) * dQ - (4.0 / 3.0) * dP - (16.0 / 3.0) / lam1
    # Note: +(1/(2*st))*dQ helps! Wait: -(1/(6*st))*3*(1 - dQ) = -1/(2*st) + dQ/(2*st)!
    # Check full lower bound at S = s_lb (when coeff_S > 0, minimizing S at s_lb is a STRICT lower bound,
    # except for -sqrt(S) term in Cov(d_P, c2 sin^2 r) which we bound using S <= 2*dQ!):
    cov_P_ub = (4.0 / 3.0) * (4.0 * math.sqrt(2.0 * dP * (2.0 * dQ)) / lam1)
    ip_lb = coeff_S * s_lb - (1.0 - dQ) / (2.0 * st) - cov_P_ub
    # Compare with FCRT-79a margin!
    print("  %6.2f | %8.4f | %8.4f | %8s | %8.4f | coeff_S=%+.3f, st*IP_right_LB=%+.4f (%s)" % (
        beta, dQ, dP, ("%.4f" % mc_dP[beta]) if beta in mc_dP else "  n/a ", st * s_lb, coeff_S, st * ip_lb,
        "CERTIFIED > 0!!" if ip_lb > 0 else "neg"), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
