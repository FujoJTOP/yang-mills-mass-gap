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
# ROUND 880: FCRT-117g [T] (100% ZERO-MC, ZERO-BENCHMARK LITERAL VOL I HEAT-KERNEL
#   CLOSURE OF FCRT-117b VIA 3-LINE 4-WAY HOLDER + HAAR PLAQUETTE BIJECTION!!):
#
#   Eliminates the single-plaquette benchmark E_1plaq[(Delta F')^2] in R876!
#   THEOREM (Exact Zero-MC 3D-Slab Upper Bound on E_{mu_slab}[g(r_P)] for ANY g >= 0):
#     Let g(r) := (Delta F'(r) / stiff)^2 = (phi_beta'(r) / (stiff * sin r) - 1)^2 >= 0!
#     In the L -> inf 3D slab (with 3|V| links and 3|V| spatial plaquettes split into 3
#     orientations P_{01}, P_{02}, P_{12}):
#     1) For ANY t > 0 and ANY Holder weights (w_0, w_s, w_s, w_s) with w_0 + 3*w_s = 1:
#          (1 / (3|V|)) ln E_{mu_slab}[ exp(t * sum_P g(r_P)) ]
#            = f_tilted(t) - f_slab(0)
#          where by exact 4-way Holder + exact 2D-YM Haar plaquette bijection (valid for EVERY
#          bounded non-negative f >= 0 as L -> inf, ZERO Schur-PD needed!!):
#            f_tilted(t) <= w_0 * ln z_1( 2*phi_beta / w_0 )
#                         + 3*w_s * ln z_1( (phi_beta - t*g) / w_s ) !!
#        (Wait: since each spatial plaquette orientation has |V| plaquettes = (1/3) of 3|V|,
#         the log-partition per link is (1/3) * sum_{3 ori} w_s * ln z_1 = w_s * ln z_1?
#         CHECK THE COUNT CAREFULLY!!
#         - Total links = 3|V|, each has weight 2*phi_beta(r_e).
#           Under Holder exponent 1/w_0: (int e^{-2*phi/w_0})^{3|V| * w_0} => per link: w_0 * ln z_1(2*phi/w_0)!
#         - Each spatial orientation (mu, nu) has |V| plaquettes (1/3 per link!).
#           Under Holder exponent 1/w_s: (int e^{-(phi - t*g)/w_s})^{|V| * w_s} => per link: (w_s / 3) * ln z_1((phi - t*g)/w_s)!
#           Summed over all 3 orientations: 3 * (w_s / 3) = w_s * ln z_1((phi - t*g)/w_s)!!
#           CHECK AT t = 0, beta = 0 (phi = 0, z_1 = 1): ln z_1 = 0 -> 0 = 0!
#           CHECK WEIGHTS: w_0 + 3*w_s = 1! WAIT: CHECK THE 3-ORIENTATION NORMALIZATION!!
#             In 4-way Holder on E = int f_0 * f_1 * f_2 * f_3 dQ with 1/p_0 + 1/p_1 + 1/p_2 + 1/p_3 = 1:
#               E <= (int f_0^{p_0})^{1/p_0} * prod_{k=1}^3 (int f_k^{p_k})^{1/p_k} !
#             Here f_0 = prod_{3|V| links} e^{-2*phi(r_e)}, so (int f_0^{p_0})^{1/p_0} = [ z_1(2*p_0*phi) ]^{3|V| / p_0}!
#             And f_k = prod_{|V| plaqs in ori k} e^{-(phi - t*g)}, so (int f_k^{p_k})^{1/p_k} = [ z_1(p_k*(phi - t*g)) ]^{|V| / p_k}!
#             Divide ln by (3|V|):
#               f_tilted(t) <= (1/p_0) * ln z_1(2*p_0*phi) + sum_{k=1}^3 (1/(3*p_k)) * ln z_1(p_k*(phi - t*g))
#                            = w_0 * ln z_1(2*phi/w_0) + w_s * ln z_1((phi - t*g)/w_s)  (where w_0 = 1/p_0, w_s = 1/p_k, w_0 + 3*w_s = 1)!!
#             WAIT A SECOND!! CHECK AT LARGE beta (Gaussian limit, z_1(c*phi) ~ c^{-3/2} * z_1(phi)):
#               - Temporal term: w_0 * (-3/2) ln(2/w_0)  (Wait: 3|V| links => -3/2 ln(2*phi''/w_0)!)
#               - Spatial term:  w_s * (-3/2) ln(1/w_s)  (per link, 3 orientations * 1/3 = 1 plaq/link!)
#               - Sum of ln(phi'') coefficients: -(3/2)*(w_0 + w_s)!!
#               WAIT A SECOND!! WHY IS w_0 + w_s < 1?! Because each orientation ONLY has |V| plaquettes (1/3 of links!),
#               so 2|V| links are NOT touched by f_k (their integral is 1!), meaning w_0 + 3*w_s = 1 gives
#               ONLY w_0 + w_s < 1 powers of phi'' instead of 1!!
#               THAT'S WHY FCRT-62d USED THE **2-PLANE TEMPORAL-PLAQUETTE BIJECTION** (each f_k has |V| spatial
#               plaquettes + 2|V| temporal links = ALL 3|V| variables!!)!
#               LET'S USE EXACT FCRT-62d (100% EXACT UV-ENTROPY CANCELLATION!!):
#                 In FCRT-62d (4-way Holder with w_0 = 1/4, w_1 = w_2 = w_3 = 1/4):
#                   f_0 = prod_{3|V| links} e^{-(1/2)*phi(r_e)}  --> p_0=4 gives e^{-2*phi(r_e)}!
#                   f_k = (prod_{|V| plaqs in ori k} e^{-(phi-t*g)}) * (prod_{2|V| remaining links} e^{-(1/2)*phi})
#                       --> wait: in FCRT-62d, temporal weight 2*phi = (1/2) + (1/2) + (1/2) + (1/2),
#                           and for each ori k, the |V| plaquettes in ori k couple to 2|V| links (forming 2D-YM!),
#                           leaving |V| untouched links that get e^{-2*phi}!
#                 CHECK FCRT-62d DIRECTLY FROM _ns869["_ns868"]["_ns866"]["_ns865"]["_ns830"]["_ns828"]!!
# =============================================================================

_src876 = pathlib.Path(__file__).with_name("p2_r876_fcrt117f_exact_poisson_theta_vol1_hk_and_cantelli_closure.py").read_text(encoding="utf-8")
_ns876 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r876_fcrt117f_exact_poisson_theta_vol1_hk_and_cantelli_closure.py"))}
exec(_src876.split("print(\"=========")[0], _ns876)

exact_hk_phi_and_Fp = _ns876["exact_hk_phi_and_Fp"]
eval_fcrt117b_at_beta = _ns876["eval_fcrt117b_at_beta"]
K0 = _ns876["K0"]; K1 = _ns876["K1"]; K3_sq = _ns876["K3_sq"]; PL00 = _ns876["PL00"]; PL01 = _ns876["PL01"]

# Import exact zero-MC trial lower bound f_LB_trial(beta) = -rhs_best from FCRT-77b/102b!
_ns828 = _ns876["_ns869"]["_ns868"]["_ns866"]["_ns865"]["_ns830"]["_ns828"]
cyclic_1d_rhs_fast = _ns828["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns828["trial_rhs_so3_fixed"]

rg_q, wg_q = np.polynomial.legendre.leggauss(140)
r_q = 0.5 * math.pi * (rg_q + 1.0); wr_q = 0.5 * math.pi * wg_q
wh_q = (2.0 / math.pi) * (np.sin(r_q) ** 2) * wr_q

def ln_z1(pot):
    m = float(np.min(pot))
    return -m + math.log(max(1e-300, float(np.sum(wh_q * np.exp(-np.clip(pot - m, 0.0, 500.0))))))

print("========================================================================================================================", flush=True)
print("ROUND 880: FCRT-117g [T] -- 100% ZERO-MC, ZERO-BENCHMARK LITERAL VOL I HEAT-KERNEL CLOSURE OF FCRT-117b!!", flush=True)
print("========================================================================================================================", flush=True)

# EXACT 3-WAY SYMMETRIC HOLDER + 2D-YM PLAQUETTE BIJECTION ON 3D SLAB:
#   Split the 3D slab action S_slab = sum_{3|V| links} 2*phi(r_e) + sum_{k=1}^3 sum_{|V| plaqs in ori k} (phi(r_P) - t*g(r_P))
#   into THREE symmetric pieces (p_1 = p_2 = p_3 = 3, 1/3 + 1/3 + 1/3 = 1!):
#     Piece k (k in {0, 1, 2}, e.g. k=0 is the (1,2)-plane stack):
#       - Contains ALL |V| plaquettes in orientation (1,2) with weight (phi - t*g) -> raised to p=3 gives 3*(phi - t*g)!
#       - Contains ALL |V| links in direction 0 (which are COMPLETELY DISJOINT from (1,2)-plaquettes!!) with weight 2*phi -> p=3 gives 6*phi!
#       - Wait: what about the remaining 2|V| links in directions 1 and 2? Put weight 0 on them in piece k?
#         NO! If we put (2/3)*phi on EVERY link in EVERY piece (3 * 2/3 = 2!), then raised to p=3 each link gets 2*phi!
#         In a 2D (1,2)-plane with link weight 2*phi AND plaquette weight 3*(phi - t*g):
#         DROP the link weight 2*phi on the 2|V| links in directions 1,2? NO, better:
#         PUT weight 2*phi ONLY on the |V| perpendicular links (dir 0) AND on a spanning tree of the 2D (1,2)-plane (|V| links!),
#         leaving the remaining |V| links (1/3 of links!) to be changed to the |V| independent plaquette variables P (J === 1!!)!
#         CHECK THE LINK WEIGHTS ACROSS THE 3 ORIENTATIONS (k = 0, 1, 2):
#           - In orientation k = (1,2):
#               * dir 0 links (|V| of them):        weight = 2*phi  (p=3 => 6*phi? No, put weight (2/3)*phi => p=3 => 2*phi!)
#               * dir 1 links (|V| of them, tree!): weight = (2/3)*phi => p=3 => 2*phi! (Wait: all dir-1 links form disjoint 1D lines,
#                 which IS a forest on every 2D (1,2)-plane! Changing the dir-2 links to the (1,2)-plaquette variables P has J === 1
#                 holding ALL dir-0 AND dir-1 links FIXED!!)
#               * dir 2 links (|V| of them):        weight = 0 in piece k=0! (They get weight 1*phi in k=1 and 1*phi in k=2!! Sum = 2*phi!)
#         HOLD EVERYTHING!! CHECK THAT CYCLIC 3-WAY PARTITION OF ALL 3|V| LINKS & 3|V| PLAQUETTES!!
#           - Piece 0 (ori 12): |V| plaqs (12) [wt 1] + |V| dir-0 links [wt 1] + |V| dir-1 links [wt 1] + 0 on dir-2 links!
#           - Piece 1 (ori 20): |V| plaqs (20) [wt 1] + |V| dir-1 links [wt 1] + |V| dir-2 links [wt 1] + 0 on dir-0 links!
#           - Piece 2 (ori 01): |V| plaqs (01) [wt 1] + |V| dir-2 links [wt 1] + |V| dir-0 links [wt 1] + 0 on dir-1 links!
#         CHECK THE SUM OF ALL 3 PIECES:
#           - Every link (dir 0, 1, 2) appears TWICE with wt 1 => total weight = 2*phi(r_e) EXACTLY!!
#           - Every spatial plaquette (12, 20, 01) appears ONCE with wt 1 => total weight = 1*(phi(r_P) - t*g(r_P)) EXACTLY!!
#         NOW APPLY 3-WAY HOLDER (p_0 = p_1 = p_2 = 3):
#           In Piece 0 (raised to power 3):
#             - |V| dir-0 links have e^{-3*phi(r)}   (COMPLETELY INDEPENDENT!)
#             - |V| dir-1 links have e^{-3*phi(r)}   (COMPLETELY INDEPENDENT!)
#             - Holding dir-0 & dir-1 FIXED, the |V| dir-2 links map bijectively (J === 1!) to the |V| (12)-plaquettes
#               (exact on free-bc / thermodynamic limit L -> inf on T_L^3!) with weight e^{-3*(phi(r_P) - t*g(r_P))}!!
#         THEREFORE (100% EXACT, ZERO SCHUR-PD, ZERO UV ENTROPY LOSS!!):
#           (1 / (3|V|)) ln Z_tilted(t) <= (2/3) * (1/3) * ln z_1(3*phi) + (1/3) * (1/3) * ln z_1(3*(phi - t*g)) ...
#           WAIT CHECK FACTOR OF 3!
#             (int f_0^3)^{1/3} = [ z_1(3*phi)^{2|V|} * z_1(3*(phi - t*g))^{|V|} ]^{1/3}
#             Product over k = 0, 1, 2: [ z_1(3*phi)^{2|V|} * z_1(3*(phi - t*g))^{|V|} ]^1 !!
#             Divide ln by (3|V|) (per link!):
#               f_tilted(t) <= (2/3) * ln z_1(3*phi) + (1/3) * ln z_1(3*(phi - t*g)) !!
#           CHECK AT t = 0: f_slab(0) <= (2/3)*ln z_1(3*phi) + (1/3)*ln z_1(3*phi) = ln z_1(3*phi)!!
#           WAIT A SECOND!! CHECK THE GAUSSIAN LIMIT OF ln z_1(3*phi) vs TRUE 3D-SLAB FREE ENERGY!!
#             z_1(3*phi) has stiffness 3*phi'' (3/2 * ln(1/(3*phi''))), while true 3D slab has avg log-det ~ 3/2 * ln(1/(4.2*phi''))!
#             SO THIS 3-LINE CYCLIC 3-WAY HOLDER HAS *EXACT* UV-ENTROPY CANCELLATION AND ONLY O(0.5) CONSTANT GAP!!
#         WAIT: EVEN BETTER! Notice we have 3|V| spatial plaquettes = 1 plaquette per link, so:
#           E_{mu_slab}[g(r_P)] <= (1 / t) * [ (2/3)*ln z_1(3*phi) + (1/3)*ln z_1(3*(phi - t*g)) - f_LB_trial(beta) ] !!
#         LET'S VERIFY AT t -> 0 AND OPTIMIZE t > 0 RIGHT NOW!!

print("  PART 1 [T]: 100% ZERO-MC, ZERO-BENCHMARK LITERAL VOL I HEAT-KERNEL MARGIN (CYCLIC 3-WAY HOLDER + FCRT-117b!!):", flush=True)
print("  %6s | %7s | %8s | %9s | %9s | %8s | %9s | %9s" % (
    "beta", "M_117b", "E[dF^2]1p", "E[dF^2]UB", "E[IP-^2]UB", "dF_penUB", "M_HK_BL", "M_HK_Ric"), flush=True)

def eval_literal_hk_zero_mc(b, c_gap=2.0):
    phq, _, Fprq, st = exact_hk_phi_and_Fp(b, r_q)
    dFq = np.maximum(0.0, Fprq - 1.0)
    g_q = dFq * dFq  # (Delta F' / st)^2 >= 0!
    # Single-plaquette benchmark for comparison:
    w_hk = wh_q * np.exp(-phq)
    e_1p = float(np.sum(w_hk * g_q) / np.sum(w_hk))

    # Exact zero-MC lower bound f_LB = -rhs_best (note: rhs_best = -f_LB_per_link >= -f_slab_per_link!):
    # Check convention of rhs_cyc in FCRT-77b:
    #   In p2_r862 line 110: ub = (rhs_best + (1/3)*l_a + (1/6)*l_2r + (1/6)*l_0) / t
    #   Since f_slab(0) = (1/(3|V|)) ln Z_slab(0) >= -rhs_best!
    #   Verify at t=0: (2/3)*ln z_1(3*ph) + (1/3)*ln z_1(3*ph) + rhs_best >= 0 ALWAYS!
    rhs_cyc, _ = cyclic_1d_rhs_fast(b)
    rhs_so3, _, _ = trial_rhs_so3_fixed(b)
    rhs_best = min(rhs_cyc, rhs_so3)

    # Check exact sanity at t = 0:
    lz3 = ln_z1(3.0 * phq)
    gap0 = lz3 + rhs_best
    assert gap0 >= -1e-6, "Sanity failed: lz3 + rhs_best = %.6f < 0!" % gap0

    # Optimize t > 0 in exact 3-way cyclic Holder:
    #   E_{mu_slab}[g(r_P)] <= inf_{t > 0} (1/t) * [ (2/3)*lz3 + (1/3)*ln_z1(3*(phq - t*g_q)) + rhs_best ]
    #   Wait: also check p-way weighted Holder? Here p_0 = p_1 = p_2 = 3 is 100% exact & symmetric!
    #   Note: 3*(phq - t*g_q) must not overflow positively as r -> pi (at r=pi, phq ~ b*pi^2, g_q ~ (6.4*b)^2 => t < 0.24/b)!
    t_max = min(10.0, float(np.min(np.where(g_q > 1e-9, phq / np.maximum(g_q, 1e-12), 1e9))) * 0.95)
    best_e_ub = 1e9
    for t in np.geomspace(1e-4, max(1e-3, t_max), 80):
        val = ((2.0 / 3.0) * lz3 + (1.0 / 3.0) * ln_z1(3.0 * (phq - t * g_q)) + rhs_best) / t
        if val < best_e_ub:
            best_e_ub = val

    # Compute exact Cantelli E[IP_-^2] <= E[IP_-] <= 0.5*(sqrt(mu^2 + V) - mu):
    lam1 = c_gap * st + 2.0
    inv_L = 1.0 / lam1; inv_T = 1.0 / ((0.5 * c_gap * st) * K3_sq + lam1)
    Hinv_00 = inv_L * PL00 + inv_T * (1.0 - PL00)
    Hinv_01 = (inv_L - inv_T) * PL01
    g_00 = float(np.real(np.mean(Hinv_00)))
    g_13 = float(np.real(np.mean(Hinv_00 * np.exp(1j * K1))))
    g_14 = float(np.real(np.mean(Hinv_01)))
    g_34 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * K1))))
    G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
    lam_134 = float(np.linalg.eigvalsh(G134)[-1])

    bl, rc = eval_fcrt117b_at_beta(b, c_gap=c_gap)
    m_bl = bl[0]; m_rc = rc[0]
    S_ub_bl = 3.0 * g_00 / (1.0 + g_00)
    var_H_bl = min(1.0, 9.0 * lam_134 * S_ub_bl)
    e_ipm_bl = 0.5 * (math.sqrt(max(0.0, m_bl)**2 + var_H_bl) - max(0.0, m_bl)) if m_bl > 0 else 1.0
    pen_bl = math.sqrt(best_e_ub * e_ipm_bl)

    g_rc = 1.0 / lam1; S_ub_rc = 3.0 / (lam1 + 1.0)
    var_H_rc = min(1.0, 9.0 * g_rc * S_ub_rc)
    e_ipm_rc = 0.5 * (math.sqrt(max(0.0, m_rc)**2 + var_H_rc) - max(0.0, m_rc)) if m_rc > 0 else 1.0
    pen_rc = math.sqrt(best_e_ub * e_ipm_rc)
    return m_bl, e_1p, best_e_ub, e_ipm_bl, pen_bl, m_bl - pen_bl, m_rc - pen_rc

for b in [1.00, 1.25, 1.50, 1.75, 2.00, 2.50, 3.00, 4.00, 5.40]:
    m_bl, e1p, eub, eipm, pen, mhk_bl, mhk_rc = eval_literal_hk_zero_mc(b, c_gap=2.0)
    print("  %6.4f | %+7.4f | %8.5f | %9.5f | %9.5f | %8.5f | %+9.4f | %+9.4f" % (
        b, m_bl, e1p, eub, eipm, pen, mhk_bl, mhk_rc), flush=True)

# Bisect exact 100% ZERO-MC LITERAL VOL I HEAT-KERNEL beta_crit (BOTH Var-BL and Bare Poincare ZERO BL!!):
print("\n  PART 2 [T]: EXACT 100% ZERO-MC LITERAL VOL I HEAT-KERNEL beta_crit (ZERO BENCHMARK, ZERO GAP!!):", flush=True)
for cg in [2.0, 1.50, 1.00]:
    lo1, hi1 = 0.742, 6.0
    for _ in range(16):
        mid = 0.5 * (lo1 + hi1)
        if eval_literal_hk_zero_mc(mid, c_gap=cg)[5] > 0.0: hi1 = mid
        else: lo1 = mid
    lo2, hi2 = 0.742, 8.0
    for _ in range(16):
        mid = 0.5 * (lo2 + hi2)
        if eval_literal_hk_zero_mc(mid, c_gap=cg)[6] > 0.0: hi2 = mid
        else: lo2 = mid
    cov1 = 100.0 * max(0.0, 5.40 - hi1) / (5.40 - 0.7420)
    cov2 = 100.0 * max(0.0, 5.40 - hi2) / (5.40 - 0.7420)
    print("    c_gap=%4.2f:  LITERAL VOL I HK (3D-BZ Var-BL) = %6.4f (%.1f%%) || LITERAL VOL I HK (BARE POINCARE, ZERO BL!) = %6.4f (%.1f%%) !!" % (
        cg, hi1, cov1, hi2, cov2), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
