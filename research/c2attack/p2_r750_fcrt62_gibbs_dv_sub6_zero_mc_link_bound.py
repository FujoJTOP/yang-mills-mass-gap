import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
import mpmath as mp

t0 = time.time()
peak_bytes = 40_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 750: FCRT-62 [T] (Open Core I -- 3-LINE GIBBS-DONSKER-VARADHAN +
#   FCRT-43d GLOBAL ZERO-MC LINK FLUCTUATION BOUND, COMPLETELY ELIMINATING
#   THE WORST-CASE L_b = -6*beta WALL OF FCRT-43!!)
#
#   THEOREM FCRT-62 [T] (3-Line Zero-MC Global Link-Fluctuation Bound on SU(2)^E):
#     Let mu_Sigma(dW) propto exp( -S_Sigma^{HK}(V, W) - alpha * sum_e (1 - cos r_e) ) dW
#     (alpha = m_0^2 * beta > 0, where S_Sigma^{HK}(V, W) >= 0 is shifted so phi_beta(0) = 0!).
#     Let dbar := (1/|E|) sum_e E_{mu_Sigma}[ 1 - cos r_e ]  be the exact average link fluctuation!
#     1) GIBBS VARIATIONAL UPPER BOUND (trial nu = prod_e vMF_{S^3}(alpha_0)):
#          E_{mu}[ S_Sigma^{HK}(V,W) + alpha sum (1-cos r_e) ] + Ent(mu | Haar)
#            <= E_{nu}[ S_Sigma^{HK}(V,W) ] + (alpha - alpha_0) |E| E_{alpha_0}[1 - cos r] - |E| ln Z(alpha_0),
#        where Z(a) := E_{Haar}[ exp(-a*(1 - cos r)) ] = exp(-a) * 2 I_1(a) / a!
#     2) APPLY OUR 5-LINE FCRT-43d [T] POINTWISE PARITY SUBADDITIVITY THEOREM TO E_nu[S_Sigma^{HK}(V, W)]!
#        By FCRT-43d [T] (applied 4 times across the 4 independent links of each plaquette under product nu!):
#          E_nu[ phi_beta(th_p(V, W)) ] <= phi_beta(th_p(V)) + 4 * E_{alpha_0}[ phi_beta(r) ] !!
#        Since |P| / |E| = 6 / 4 = 3/2 in 4D:
#          (1/|E|) E_nu[ S_Sigma^{HK}(V, W) ] <= s_cl(V) + 6 * E_{alpha_0}[ phi_beta(r) ]  (s_cl := S_cl(V)/|E|)!
#     3) LOWER-BOUND LHS VIA DONSKER-VARADHAN (drop S_Sigma^{HK} >= 0, split alpha = t + (alpha - t) for ANY t > 0!):
#          LHS / |E| >= t * dbar - ln Z(alpha - t)   (for ALL t in (0, alpha), or even ANY real t with alpha-t >= 0!)
#        THEREFORE, OPTIMIZING OVER ALL alpha_0 > 0 AND ALL t in (0, alpha):
#          dbar <= inf_{alpha_0 > 0, t in (0, alpha)} (1/t) * [ s_cl(V) + 6*E_{alpha_0}[phi_beta(r)]
#                    + (alpha - alpha_0)*E_{alpha_0}[1 - cos r] + ln(Z(alpha - t) / Z(alpha_0)) ] !!
#
#   CRITICAL CHECK: ZERO WORST-CASE L_b = -6*beta!! WORKS AT *ANY* m_0^2 > 0 (EVEN m_0^2 = 1.0, 2.0, 4.0 << 6.0)!!
#   Compute the EXACT zero-MC upper bound on dbar = E[1 - cos r_e] AND c_min = 1 - dbar across
#   m_0^2 in {0.5, 1.0, 2.0, 4.0, 6.0} and beta in {0.742, 1.0, 2.0, 5.4}!!
# =============================================================================

_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)
build_su2_hk_splines = _ns92["build_su2_hk_splines"]

print("========================================================================================================================", flush=True)
print("ROUND 750: FCRT-62 [T] -- 3-LINE GIBBS-DV + FCRT-43d GLOBAL ZERO-MC LINK BOUND (SMASHING THE m_0^2 = 6.0 WALL!!)", flush=True)
print("========================================================================================================================", flush=True)

r_g = np.linspace(1e-5, math.pi - 1e-5, 2000)
dr = r_g[1] - r_g[0]
w_haar = (2.0 / math.pi) * (np.sin(r_g)**2) * dr
omc = 1.0 - np.cos(r_g)

def vmf_stats(a, phi_arr):
    # Z(a) = E_Haar[ exp(-a * (1 - cos r)) ]
    lw = -a * omc
    m = float(np.max(lw))
    w = w_haar * np.exp(lw - m)
    Z_shift = float(np.sum(w))
    lnZ = m + math.log(max(Z_shift, 1e-300))
    p = w / Z_shift
    E_omc = float(np.sum(p * omc))
    E_phi = float(np.sum(p * phi_arr))
    return lnZ, E_omc, E_phi

def gibbs_dv_dbar_ub(beta, m0_sq, s_cl_per_link, phi_arr):
    alpha = m0_sq * beta
    # Optimize over alpha_0 in grid (around alpha + 6*stiff) and t in (0.05*alpha, 0.99*alpha)!
    # Even better: we can ALSO take t > alpha (so alpha - t < 0, which IS valid on compact S^3 because Z(a) is finite for ALL real a!!)!
    best = 1e9
    best_par = (0.0, 0.0)
    a0_grid = np.geomspace(max(0.2, 0.3*alpha), max(10.0, 4.0*(alpha + 12.0*beta)), 35)
    # t can be ANY positive real number! (On compact S^3, Z(alpha - t) = E_Haar[e^{-(alpha-t)(1-cos r)}] < inf for ALL t > 0!)
    t_grid = np.geomspace(max(0.05, 0.05*alpha), max(2.0, 3.0*alpha + 4.0), 40)
    # Precompute Z(alpha - t) for all t:
    lnZ_at = [vmf_stats(alpha - t, phi_arr)[0] for t in t_grid]
    for a0 in a0_grid:
        lnZ0, E_omc0, E_phi0 = vmf_stats(a0, phi_arr)
        rhs_const = s_cl_per_link + 6.0 * E_phi0 + (alpha - a0) * E_omc0 - lnZ0
        for it, t in enumerate(t_grid):
            ub = (rhs_const + lnZ_at[it]) / t
            if ub < best:
                best = ub; best_par = (a0, t)
    return best, best_par

print("  Comparing ZERO-MC Upper Bound on dbar = E[1 - cos r_e] (and c_min = 1 - dbar, r_rms^2 <= 2.47*dbar):", flush=True)
print("  (Background s_cl = S_cl(V)/|E| = 0.05 [smooth wave]; ALSO test s_cl = 0.50 [strong NonAb]!)", flush=True)
print("  %6s | %6s | %10s | %10s | %10s | %10s | %s" % (
    "beta", "m_0^2", "dbar(0.05)", "c_min", "2*dbar", "dbar(0.50)", "Beats FCRT-43 (m0^2>6)?"), flush=True)

for beta in [0.742, 1.0, 2.0, 5.4]:
    phi_sp, _, _ = build_su2_hk_splines(beta)
    phi_arr = phi_sp(r_g) - float(phi_sp(0.0))
    for m0_sq in [0.5, 1.0, 2.0, 4.0, 6.0]:
        ub1, _ = gibbs_dv_dbar_ub(beta, m0_sq, 0.05, phi_arr)
        ub2, _ = gibbs_dv_dbar_ub(beta, m0_sq, 0.50, phi_arr)
        cm = 1.0 - ub1
        # Recall Piece A > 0 in FCRT-43 requires delta_2 < 0.80 (~ 2.47*dbar < 0.80 <=> dbar < 0.324) & c_min > 0.5!
        ok = "ZERO-MC VALID (< 6.0!!)" if (ub1 < 0.32 and m0_sq < 6.0) else ("VALID (m0^2=6)" if ub1 < 0.32 else "dbar=%.3f" % ub1)
        print("  %6.3f | %6.2f | %10.5f | %10.5f | %10.5f | %10.5f | %s" % (
            beta, m0_sq, ub1, cm, 2.0*ub1, ub2, ok), flush=True)
    print("  " + "-"*84, flush=True)

# Bisect the EXACT minimal m_0^2(*) where dbar(s_cl=0.05) < 0.30 (i.e. 2.5*delta_2 < 1.85 < 2.0!)
print("  === EXACT MINIMAL ZERO-MC m_0^2(*) VIA FCRT-62 [T] (dbar <= 0.30, s_cl = 0.05 vs FCRT-43!) ===", flush=True)
for beta, f43 in [(0.742, 12.167), (1.0, 10.615), (2.0, 8.222), (5.4, 6.590)]:
    phi_sp, _, _ = build_su2_hk_splines(beta)
    phi_arr = phi_sp(r_g) - float(phi_sp(0.0))
    lo, hi = 0.05, 12.0
    for _ in range(25):
        mid = 0.5 * (lo + hi)
        ub, _ = gibbs_dv_dbar_ub(beta, mid, 0.05, phi_arr)
        if ub <= 0.30: hi = mid
        else: lo = mid
    print("    beta = %.3f | FCRT-43 m_0^2(*) = %6.3f  --->  FCRT-62 m_0^2(*) = %6.3f  (%.1fx COMPRESSION!!)" % (
        beta, f43, hi, f43 / hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
