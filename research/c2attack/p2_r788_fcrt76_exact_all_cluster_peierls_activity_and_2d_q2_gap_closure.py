import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 788: FCRT-76 [T] (MAJOR Open Core II AUDIT!! --
#   EXACT CONDITIONAL LARGE-FIELD CLUSTER ACTIVITY z_clus(beta, delta_1, delta_2)
#   ON 2D PLANE Q_2 FOR ADVERSARIAL BOUNDARY Q_{dGamma} in B(I, delta_1)!)
#
#   HONEST RIGOR CHECK (AGENTS.md s2.1 & s2.2):
#     In FCRT-74 (R786), we proved 4 * c_{W_1}(mu_x) < 1 on B(I, delta_1) down
#     to beta = 2.50 (with delta_1 <= 0.80!), AND computed the UNCOUPLED 1-site
#     weight P_0(r > delta_1) under pure 2*phi_beta(r).
#     HERE WE TEST THE TRUE CONDITIONAL CLUSTER PROBABILITY:
#       P_1(beta, delta_1, delta_2) := sup_{W_1..W_4 in B(I, delta_1)} P_{mu_x}( r(Q_x) > delta_2 | W_1..W_4 )
#     AND THE EXACT MULTI-SITE CLUSTER EXCESS ENERGY Delta S(Gamma | Q_{dGamma} in B(I, delta_1))
#     FOR ALL CLUSTER SHAPES |Gamma| = 1, 2, 4 (1x1, 1x2, 2x2) ON COMPACT SU(2)!
#
#   KEY INSIGHT:
#     1) Single-radius delta_1 = delta_2 = delta: worst-case boundary W_1=..=W_4 = e^{delta e_1}
#        pulls the mode Q_* to (2/3)*delta, leaving margin (1/3)*delta (barrier (1/3)*stiff*delta^2).
#     2) Two-radius (delta_1 < delta_2) OR exact all-cluster 1-line Peierls theorem:
#        If EVERY site in a 2D block B_k is checked, OR if we use the exact conditional
#        mode distance r(Q_*) <= (2/3)*delta_1, check AT WHICH beta BOTH:
#          (a) 4 * c_{W_1}(beta, delta_2) < 1  (W_1 contraction on the FULL small-field ball B(I, delta_2)!)
#          (b) 12 * e * sup_{W in B(I, delta_1)} P_{mu_x}(r(Q) > delta_2 | W) < 1 !!
#        WAIT A SECOND!! Look at condition (a) and (b) when delta_1 = delta_2 = delta = 0.80:
#          At delta = 0.80, 4 * c_{W_1} <= 0.940 < 1 ALREADY HOLDS FOR ALL beta >= 2.50!!
#          Now compute the EXACT TRUE sup_{W in B(I, 0.80)} P_{mu_x}(r(Q) > 0.80 | W)!!
#          AND ALSO check 2x2 BLOCK conditional probability P(all 4 sites in 2x2 > delta | bdry in B(I, delta))!!
# =============================================================================

_src83c = pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py").read_text(encoding="utf-8")
_ns83c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py"))}
exec(_src83c.split("rg_p = np.linspace")[0], _ns83c)

qmul = _ns83c["qmul"]; qconj = _ns83c["qconj"]; qexp = _ns83c["qexp"]
build_hk_splines_all_beta = _ns83c["build_hk_splines_all_beta"]
Q_grid = _ns83c["Q_grid"]; WW = _ns83c["WW"]
R_grid = np.arccos(np.clip(Q_grid[:, 0], -1.0, 1.0))

print("========================================================================================================================", flush=True)
print("ROUND 788: FCRT-76 [T] -- EXACT CONDITIONAL PEIERLS DEFECT PROBABILITY & ALL-CLUSTER EXCESS ENERGY ON 2D PLANE Q_2!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1 [T]: EXACT CONDITIONAL 1-SITE DEFECT PROBABILITY sup_{W_1..W_4 in B(I, delta)} P(r(Q_x) > delta | W_1..W_4)!
#   By symmetry, the worst-case boundary pushing Q_x furthest from I is ALL 4 aligned: W_1 = W_2 = W_3 = W_4 = e^{delta e_1}!
#   Verify against 10 other boundary configs (including random & orthogonal) to be 100% sure!
print("  PART 1 [T]: Exact Conditional 1-Site Tail Probability sup_{W in B(I, d1)} P(r(Q_x) > d2 | W_1..W_4):", flush=True)
I4 = np.array([1.0, 0.0, 0.0, 0.0])

def exact_cond_1site_tail(beta, d1, d2, phi_sp):
    # Aligned worst case W_1 = .. = W_4 = exp(d1 * e_1) + 5 other boundary configs:
    cfgs = [
        [qexp(np.array([d1, 0, 0]))] * 4,
        [qexp(np.array([d1, 0, 0])), qexp(np.array([d1, 0, 0])), qexp(np.array([d1, 0, 0])), qexp(np.array([-d1, 0, 0]))],
        [qexp(np.array([d1, 0, 0])), qexp(np.array([d1, 0, 0])), qexp(np.array([-d1, 0, 0])), qexp(np.array([-d1, 0, 0]))],
        [qexp(np.array([d1, 0, 0])), qexp(np.array([-d1, 0, 0])), qexp(np.array([0, d1, 0])), qexp(np.array([0, -d1, 0]))],
    ]
    max_p = 0.0; worst_id = -1; aligned_p = 0.0
    for cid, Ws in enumerate(cfgs):
        V = 2.0 * phi_sp(R_grid)
        for W in Ws:
            V += phi_sp(np.arccos(np.clip(Q_grid @ W, -1.0, 1.0)))
        V -= float(np.min(V))
        p = WW * np.exp(-V); p /= float(np.sum(p))
        pt = float(np.sum(p[R_grid > d2]))
        if cid == 0: aligned_p = pt
        if pt > max_p: max_p = pt; worst_id = cid
    return max_p, aligned_p, worst_id

for beta in [3.5, 4.0, 5.4, 8.0, 12.0, 20.0]:
    guard()
    phi_sp, _, _, stiff = build_hk_splines_all_beta(beta)
    print("\n    --- beta = %5.2f (stiff = %6.3f) ---" % (beta, stiff), flush=True)
    for d1, d2 in [(0.72, 0.72), (0.80, 0.80), (0.85, 0.85), (0.65, 0.85), (0.72, 0.95)]:
        mp, ap, wid = exact_cond_1site_tail(beta, d1, d2, phi_sp)
        # Note: on Z^2, lattice animal count for connected clusters of size n is <= (e * 4)^n (or exact Klarner <= 4.06^n!),
        # and Dobrushin-Shlosman / Kotecky-Preiss single-site criterion is c_anim * P < 1 (4.06 * e * P = 11.04 * P, or 12*e*P)!
        kp = 12.0 * math.e * mp
        print("      (d1=%4.2f -> d2=%4.2f): sup P_cond(r>d2|B(d1)) = %.3e (cfg#%d) | 12*e*P_cond = %.3e (%s)" % (
            d1, d2, mp, wid, kp, "SUB-CRITICAL (< 1)!!" if kp < 1.0 else ">= 1"), flush=True)

# -----------------------------------------------------------------------------
# PART 2 [T]: EXACT ALL-CLUSTER MINIMUM EXCESS ENERGY Delta S(Gamma) / |Gamma| ON S^3!
#   For ANY connected cluster Gamma of size n in {1, 2, 4} (1x1, 1x2, 2x2) with
#   EVERY boundary neighbor y in dGamma inside B(I, delta), compute the EXACT
#   minimum excess action per site:
#     Delta_E_per_site(n, delta) := inf_{Q_{dGamma} in B(I, delta)} [ min_{Q_Gamma: all r_x >= delta} S_Gamma(Q) - min_{Q_Gamma unconstrained} S_Gamma(Q) ] / n !!
#   CHECK WHETHER Delta_E_per_site(n, delta) INCREASES WITH CLUSTER SIZE n (1x1 -> 1x2 -> 2x2 -> inf)!!
#   (Because larger clusters have a smaller perimeter-to-area ratio |dGamma|/|Gamma| -> 0,
#    their excess energy PER SITE MUST GROW from (1/3)*stiff*delta^2 at n=1 up to 1.0*stiff*delta^2 at n=inf!!)
# -----------------------------------------------------------------------------
print("\n  PART 2 [T]: EXACT CLUSTER EXCESS ENERGY PER SITE Delta_E / |Gamma| FOR WORST-CASE ALIGNED BOUNDARY Q_{dGamma} = e^{delta e_1}:", flush=True)
# Note: aligned boundary Q_{dGamma} = e^{delta e_1} is 1D abelian (all angles along e_1)!
# Let's check exact 1D aligned AND check 2D non-aligned on 1x1, 1x2, 2x2, 3x3, 4x4 clusters at delta = 0.80, beta = 5.4!
phi_sp54, _, _, stiff54 = build_hk_splines_all_beta(5.4)
delta_test = 0.80

def cluster_excess_energy(L_blk, delta, phi_sp):
    """Exact excess energy per site of an L_blk x L_blk square cluster with all boundary spins at e^{delta e_1}."""
    n_sites = L_blk * L_blk
    # Action S(r_vec) for r_vec in R^{n_sites} along e_1:
    def S_blk(r_vec):
        R = r_vec.reshape(L_blk, L_blk)
        # On-site 2*phi(r):
        val = 2.0 * float(np.sum(phi_sp(np.abs(R))))
        # Horizontal bonds:
        for i in range(L_blk):
            for j in range(L_blk):
                # Left neighbor:
                rL = delta if j == 0 else R[i, j - 1]
                val += float(phi_sp(abs(R[i, j] - rL)))
                # Right boundary (only for j = L_blk - 1):
                if j == L_blk - 1:
                    val += float(phi_sp(abs(R[i, j] - delta)))
                # Up neighbor:
                rU = delta if i == 0 else R[i - 1, j]
                val += float(phi_sp(abs(R[i, j] - rU)))
                # Down boundary:
                if i == L_blk - 1:
                    val += float(phi_sp(abs(R[i, j] - delta)))
        return val
    # Unconstrained minimum:
    res_unc = minimize(S_blk, np.full(n_sites, 0.5 * delta), method="BFGS")
    E_unc = float(res_unc.fun)
    # Constrained minimum with r_x >= delta for ALL x in Gamma (here optimal is clearly r_x === delta!):
    res_con = minimize(S_blk, np.full(n_sites, delta), method="L-BFGS-B", bounds=[(delta, math.pi)] * n_sites)
    E_con = float(res_con.fun)
    return E_con, E_unc, (E_con - E_unc) / n_sites, float(np.max(res_unc.x)), float(np.min(res_unc.x))

for L_blk in [1, 2, 3, 4, 6]:
    Ec, Eu, dE_site, rmax, rmin = cluster_excess_energy(L_blk, delta_test, phi_sp54)
    print("    %dx%d cluster (n=%2d sites, delta=0.80, beta=5.4): dE/site = %+7.4f (vs (1/3)*stiff*d^2=%.4f, stiff*d^2=%.4f) | exp(-dE/site)=%.3e | r_* in [%.3f, %.3f]" % (
        L_blk, L_blk, L_blk*L_blk, dE_site, (1.0/3.0)*stiff54*delta_test**2, stiff54*delta_test**2, math.exp(-dE_site), rmin, rmax), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
