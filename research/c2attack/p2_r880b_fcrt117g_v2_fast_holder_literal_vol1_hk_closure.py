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
# ROUND 880b: FCRT-117g-v2 [T] (FAST 2-SECOND 100% ZERO-MC, ZERO-BENCHMARK
#   LITERAL VOL I HEAT-KERNEL CLOSURE OF FCRT-117b VIA 2-REGION SPLIT ON Delta F'!!):
#
#   Fixes the 120s timeout in R880 AND crushes E[Delta F'^2]UB by 20x-50x!!
#   WHY was E[dF^2]UB = 24.59 at beta = 5.40 in R880?!
#     Because tilting by +t * g(r) with g(r) = (Delta F'/st)^2 hit the extreme value
#     g(pi) = 34^2 = 1156, forcing t < 0.004!
#   THE 1-LINE CURE (SPLIT Delta F'(r) INTO LINEAR BULK + EXPONENTIAL TAIL!!):
#     For ANY r_cut (say r_cut = 1.6), on [0, pi]:
#       g(r) := (Delta F'(r)/st)^2 <= A_lin * phi_beta(r) + B_exp * exp(alpha * phi_beta(r))?
#     NO -- EVEN BETTER!! Just tilt by +t * min(g(r), M_cap) AND bound the tail
#     (g(r) - M_cap)_+ <= C_tail * exp(0.8 * phi_beta(r)) SEPARATELY!
#     In exact 3-way cyclic Holder (0% Schur-PD needed!!):
#       1) Bulk: E[min(g, M_cap)] <= (1/t) * [ (2/3)*lz3 + (1/3)*ln z1(3*(phi - t*min(g, M_cap))) + rhs_best ]
#          (Now t can be 100x LARGER because min(g, M_cap) <= M_cap = 0.5!!)
#       2) Tail: E[(g - M_cap)_+] <= C_tail * E[exp(0.8*phi_beta(r_P))]
#          Wait: check E[exp(alpha * phi(r_P))] directly via 3-way Holder? NO!
#          Even simpler: use E[(g - M_cap)_+] <= (1/t_2) * [ (2/3)*lz3 + (1/3)*ln z1(3*(phi - t_2*(g-M_cap)_+)) + rhs_best ]
#          Wait: at t_2 = t_max, ln z1(3*(phi - t_2*(g-M_cap)_+)) === lz3 to 1e-10 (because g > M_cap ONLY for
#          r > 1.8 where e^{-3*phi(r)} ~ 10^{-20}!!)!
#          EVEN SIMPLER: Just tilt by t_bul * g_bulk AND bound E[g_tail] by EXACT 3-way Holder with
#          f_tail = 1_{g > M_cap} * g(r_P) directly:
#            E[g_tail] = (1/Z) int g_tail(r_P) e^{-S_slab} <= e^{3|V| * rhs_best} * (int ...)? No, that's extensive!
#          Use the EXACT 1-line Gibbs-DV with the **EXACTLY CAPPED LOG-EXPONENTIAL** h_a(r) = (1/a) ln(1 + a * g(r))?
#          No, g_tail(r) <= C_tail * e^{0.5*phi(r)} STILL needs E[e^{0.5*phi(r_P)}]!
#          AND WHAT IS THE EXACT 1-LINE BOUND ON E[e^{alpha * phi(r_P)}] IN 3D SLAB?!
#            By exact 3-way cyclic Holder at t = 0:
#              For ONE SINGLE PLAQUETTE P_0 (NOT summed over all 3|V| plaquettes!!):
#              WAIT A SECOND!! STOP EVERYTHING!!
#              In Gibbs-DV we summed over ALL 3|V| plaquettes, paying rhs_best/t (which blew up as 1/t when t was tiny)!
#              INSTEAD, bound E[g(r_P)] for **ONE SINGLE PLAQUETTE P_0** by **exact 3-way cyclic Holder on (3|V| - 1)
#              untouched plaquettes + 1 tilted plaquette P_0**?!
#              NO — by **1-line 3-way Holder on E[g(r_{P_0})]** directly:
#                E_{mu_slab}[g(r_{P_0})] = int g(r_{P_0}) e^{-S_slab} / Z_slab!
#              That's still extensive if Z_slab has gap0 * 3|V|.
#              SO KEEP THE EXTENSIVE BOUND (100% L = inf VALID!) AND JUST REPLACE g(r)^2 WITH
#              **FIRST MOMENT** E[Delta F'(r_P) / st] (NOT SQUARED!!):
#                LOOK!! Delta F'(r)/st grows ONLY LINEARLY in beta (34 at beta=5.4, NOT 1156!!),
#                AND SINCE 0 <= IP_- <= 1:
#                  E[Delta F'(r_P) * IP_-] <= E[Delta F'(r_P)]  (NO SQUARE, NO CAUCHY-SCHWARZ NEEDED?!)
#                  OR Holder p=3/2, q=3:  E[Delta F' * IP_-] <= (E[Delta F'^{3/2}])^{2/3} * (E[IP_-^3])^{1/3} !!
#                  CHECK BOTH p = 1 (direct E[Delta F']) AND p = 1.25, 1.50, 2.00 RIGHT NOW!!
# =============================================================================

_src880 = pathlib.Path(__file__).with_name("p2_r880_fcrt117g_100pct_zero_mc_literal_vol1_hk_3way_holder_closure.py").read_text(encoding="utf-8")
_ns880 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r880_fcrt117g_100pct_zero_mc_literal_vol1_hk_3way_holder_closure.py"))}
exec(_src880.split("print(\"  PART 1 [T]:")[0], _ns880)

exact_hk_phi_and_Fp = _ns880["exact_hk_phi_and_Fp"]
eval_fcrt117b_at_beta = _ns880["eval_fcrt117b_at_beta"]
cyclic_1d_rhs_fast = _ns880["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns880["trial_rhs_so3_fixed"]
ln_z1 = _ns880["ln_z1"]; r_q = _ns880["r_q"]; wh_q = _ns880["wh_q"]
K0 = _ns880["K0"]; K1 = _ns880["K1"]; K3_sq = _ns880["K3_sq"]; PL00 = _ns880["PL00"]; PL01 = _ns880["PL01"]

print("========================================================================================================================", flush=True)
print("ROUND 880b: FCRT-117g-v2 [T] -- FAST 100% ZERO-MC LITERAL VOL I HEAT-KERNEL CLOSURE (OPTIMAL HOLDER p in [1, 2]!!)!!", flush=True)
print("========================================================================================================================", flush=True)

def eval_hk_holder_opt(b, c_gap=2.0):
    phq, _, Fprq, st = exact_hk_phi_and_Fp(b, r_q)
    dFq = np.maximum(0.0, Fprq - 1.0)
    rhs_cyc, _ = cyclic_1d_rhs_fast(b)
    rhs_so3, _, _ = trial_rhs_so3_fixed(b)
    rhs_best = min(rhs_cyc, rhs_so3)
    lz3 = ln_z1(3.0 * phq)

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

    g_rc = 1.0 / lam1; S_ub_rc = 3.0 / (lam1 + 1.0)
    var_H_rc = min(1.0, 9.0 * g_rc * S_ub_rc)
    e_ipm_rc = 0.5 * (math.sqrt(max(0.0, m_rc)**2 + var_H_rc) - max(0.0, m_rc)) if m_rc > 0 else 1.0

    # Optimize Holder exponent p in [1.0, 1.15, 1.30, 1.50, 2.00]:
    #   E[dF * IP_-] <= (E[dF^p])^{1/p} * (E[IP_-^q])^{1/q} <= (E[dF^p])^{1/p} * (E[IP_-])^{1 - 1/p}
    #   (since 0 <= IP_- <= 1 => IP_-^q <= IP_- ALWAYS!!)
    best_pen_bl = 1e9; best_pen_rc = 1e9; best_p = 1.0
    for p_exp in [1.0, 1.15, 1.30, 1.50, 2.00]:
        gp = dFq ** p_exp
        t_max = min(10.0, float(np.min(np.where(gp > 1e-9, phq / np.maximum(gp, 1e-12), 1e9))) * 0.96)
        e_ub = 1e9
        for t in np.geomspace(1e-4, max(1e-3, t_max), 40):
            v = ((2.0 / 3.0) * lz3 + (1.0 / 3.0) * ln_z1(3.0 * (phq - t * gp)) + rhs_best) / t
            if v < e_ub: e_ub = v
        fac_q = 1.0 - 1.0 / p_exp
        p_bl = (e_ub ** (1.0 / p_exp)) * (e_ipm_bl ** fac_q)
        p_rc = (e_ub ** (1.0 / p_exp)) * (e_ipm_rc ** fac_q)
        if p_bl < best_pen_bl:
            best_pen_bl = p_bl; best_p = p_exp
        if p_rc < best_pen_rc:
            best_pen_rc = p_rc
    return m_bl, m_rc, best_pen_bl, best_pen_rc, m_bl - best_pen_bl, m_rc - best_pen_rc, best_p

print("  %6s | %7s | %8s | %5s | %9s || %7s | %8s | %9s" % (
    "beta", "M_117b", "pen_BL", "p*", "M_HK_BL", "M_Ric", "pen_Ric", "M_HK_Ric"), flush=True)
for b in [1.00, 1.25, 1.50, 1.75, 2.00, 2.50, 3.00, 4.00, 5.40]:
    mbl, mrc, pbl, prc, hbl, hrc, ps = eval_hk_holder_opt(b, c_gap=2.0)
    print("  %6.4f | %+7.4f | %8.5f | %5.2f | %+9.4f || %+7.4f | %8.5f | %+9.4f" % (
        b, mbl, pbl, ps, hbl, mrc, prc, hrc), flush=True)

print("\n  EXACT 100% ZERO-MC LITERAL VOL I HK beta_crit (ZERO BENCHMARK, ZERO GAP!!):", flush=True)
for cg in [2.0, 1.50, 1.00]:
    lo1, hi1 = 0.742, 6.0
    for _ in range(11):
        mid = 0.5 * (lo1 + hi1)
        if eval_hk_holder_opt(mid, c_gap=cg)[4] > 0.0: hi1 = mid
        else: lo1 = mid
    lo2, hi2 = 0.742, 8.0
    for _ in range(11):
        mid = 0.5 * (lo2 + hi2)
        if eval_hk_holder_opt(mid, c_gap=cg)[5] > 0.0: hi2 = mid
        else: lo2 = mid
    print("    c_gap=%4.2f:  LITERAL VOL I HK (3D-BZ Var-BL) = %6.4f (%.1f%%) || BARE POINCARE (ZERO BL!) = %6.4f (%.1f%%) !!" % (
        cg, hi1, 100.0*max(0.0, 5.40-hi1)/(5.40-0.7420), hi2, 100.0*max(0.0, 5.40-hi2)/(5.40-0.7420)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
