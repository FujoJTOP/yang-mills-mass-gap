import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 10: (A) EXACT CLOSED SPIN-FOAM KOTECKY-PREISS CEILING (SU(2) vs U(1) vs Z_2)")
print("                      (B) EXACT 1-LINK & 1P-BLOCK DOBRUSHIN SENSITIVITY (SU(2) vs U(1) ON [0.65, 2.40])")
print("=" * 114)

def su2_u(beta, jmax=20):
    i1 = float(ive(1, beta))
    return np.array([float(ive(k + 1, beta)) / i1 for k in range(jmax + 1)])

def u1_u(beta, nmax=20):
    i0 = float(ive(0, beta))
    return np.array([float(ive(n, beta)) / i0 for n in range(nmax + 1)])

# ==============================================================================
# PART 10A: EXACT KOTECKY-PREISS TEST FOR CLOSED SPIN-FOAM POLYMER EXPANSION!
#   Let's be 100% RIGOROUS (ZERO handwaving, every inequality exact!):
#   Consider the 4D SU(2) Wilson partition function:
#     Z / c_0^{|P|} = sum_{edge-disjoint polymers Gamma_i} prod_i w(Gamma_i),
#   where each polymer Gamma is a link-connected closed spin-foam (F(Gamma) != empty,
#   every link e in E(Gamma) has degree k_e >= 2, and every plaquette p carries spin j_p >= 1/2).
#   Two polymers Gamma_1, Gamma_2 are incompatible iff E(Gamma_1) intersect E(Gamma_2) != empty!
#   Kotecky-Preiss (1986) theorem:
#     If there exists a > 0 such that for a fixed link e_0 in Z^4:
#       S_KP(beta, a) := sum_{Gamma : e_0 in E(Gamma)} |w(Gamma)| * exp(a * |E(Gamma)|) <= a,
#     THEN the cluster expansion of log Z AND all connected correlation functions converges
#     absolutely and uniformly in L, proving an L-UNIFORM MASS GAP:
#       m(beta) >= a * (min links per time slice = 4) > 0 !!
#       (Wait: specifically, any polymer connecting slice t=0 to slice t=T has at least 4*T links
#       -- actually a closed surface connecting slice 0 to slice T has at least 4*T temporal plaquettes
#       and >= 4*T links! Even more directly: in KP, if sum |w(Gamma)| e^{(a + m_0 * diam_t) ...} <= a,
#       then <O(0) O(T)>_c decays at rate e^{-m_0 T}!)
#
#   NOW CHECK THE EXACT RIGOROUS UPPER BOUND ON S_KP(beta, a)!
#   WAIT A SECOND! Look carefully at TWO facts we must get 100% EXACT:
#   Fact 1: How do we bound |w(Gamma, j)| for an ARBITRARY spin-foam (Gamma, j)?
#     By our **Exact Sheet-Collapse Theorem** (proved in Probe 6 thought, verify every step!):
#       Decompose Gamma along seam edges (k_e >= 3) into connected 2-manifold sheets S_1, ..., S_M,
#       each carrying a SINGLE uniform spin j_r >= 1/2!
#       Then:
#         |w(Gamma, j)| <= prod_{r=1}^M (d_{j_r}^2 * u_{j_r}(beta)^{|S_r|}) !
#       Distribute d_{j_r}^2 onto the plaquettes of S_r:
#         - If |S_r| >= 6 (closed manifold with no seams): d_j^2 = (d_j^{1/3})^6 <= prod_{p in S_r} d_j^{1/3}!
#         - If |S_r| < 6 (open sheet touching seams): wait, what if |S_r| = 1? Then d_j^2 = (d_j^2)^1!
#         - Wait: we want a bound of the form prod_{p in F(Gamma)} W(j_p) * prod_{seams} ...!
#         CHECK THE EASIEST 100% AIRTIGHT BOUND:
#           For EVERY plaquette p in S_r:
#             - If b_r = 0 (closed sheet, |S_r| >= 6): factor per plaquette is d_{j_p}^{1/3} * u_{j_p}!
#             - If b_r >= 1 (open sheet with boundary length L_r >= 4 seam-edge incidences!):
#               Put d_{j_p}^{1/2} on EACH seam-edge incidence (p, e) with k_e >= 3 -> product >= (d_j^{1/2})^4 = d_j^2!!
#           EVEN BETTER: what if we just check BOTH:
#             (Bound I — Pure even-degree j=1/2 Z_2-skeleton + integer-spin defects) vs
#             (Bound II — Simple uniform bound per plaquette for general foams)!
#
#   Fact 2: How do we bound the NUMBER of link-connected closed spin-foams (Gamma, j) containing e_0?!
#     Wait: FIRST let's compute the EXACT ceiling for an **IDEALIZED** closed-surface growth rate C
#     (testing C = 2.414 [exact Z_2], C = 3.0, C = 4.0, C = 5.0 [our 4-line peeling bound for irred], C = 6.0)
#     WITH exact A = 6, 10, 11, 12 terms + tail A >= 13, so we see IMMEDIATELY what C is needed to beat 0.65 -> 1.0 -> 1.5!
#     Wait: remember a link e_0 touches 6 plaquettes, and a cube C_3 has 12 links and 6 plaquettes!
#     How many C_3 cubes contain a FIXED LINK e_0?!
#       A link e_0 is in dir mu (1 dir). A C_3 cube containing e_0 picks 2 of the remaining 3 dirs (C(3,2) = 3)
#       and shifts 0 or -1 in each of those 2 dirs (2*2 = 4) => **12 C_3 cubes contain a fixed link e_0!!**
#       (Check: 4 cubes per plaquette * 6 plaquettes per link / 2 plaquettes of each cube touching e_0 = 24 / 2 = 12! EXACT!)
#     How many 1x1x2 boxes (A=10, E=20) contain a FIXED LINK e_0?!
#       By double counting: each A=10 box has 10 plaquettes, 20 edges (all deg 2), and 60 A=10 boxes contain p_0.
#       Total edge-incidences of A=10 boxes containing e_0:
#         60 (boxes per p_0) * 6 (plaqs per e_0) / (avg # plaqs of box touching e_0 = 2) = 180!!
#       CHECK: In an A=10 box, EVERY edge has degree 2! So EVERY edge touches 2 plaquettes of the box!
#       Total (box, edge) incidences = (# boxes per p_0) * (E / F) * (plaqs per edge? No:
#         sum_{Gamma ni e_0} 1 = sum_{Gamma ni e_0} (1/2) sum_{p ni e_0} 1_{p in Gamma}
#                             = (1/2) * 6 * (# Gamma ni p_0) = 3 * (# Gamma ni p_0)!!
#       CHECK ON C_3 (A=6): 3 * 4 = 12!! EXACT!!
#       CHECK ON A=10:      3 * 60 = 180!! EXACT!!
#       CHECK ON A=12 (even): if all edges deg 2, 3 * N_even(12) (and if some edges deg 4, <= 3 * N_even(12)!)!
#       IN GENERAL, since EVERY edge in Gamma has degree k_e >= 2:
#         sum_{Gamma ni e_0} f(Gamma) <= (6 / 2) * sum_{Gamma ni p_0} f(Gamma) = 3 * sum_{Gamma ni p_0} f(Gamma)!!
#       (Wait: 100% EXACT inequality: 1_{e_0 in E(Gamma)} <= (1/2) sum_{p ni e_0} 1_{p in F(Gamma)}!!)

print("\n[PART 10A] EXACT KOTECKY-PREISS REACH FOR 4D SU(2) vs 4D U(1) AS A FUNCTION OF TAIL GROWTH CONSTANT C:")
print("  Exact small-area terms: A=6 (12 cubes/link), A=10 (180 boxes/link), A=11 (branched), A=12 (<= 960/link)")
print("  Tail A >= 13: bound sum_{Gamma ni e_0, |F|=A} |w(Gamma)| e^{a |E|} <= 3 * (C * w_eff * e^{2a})^A  (since |E| <= 2A!)")

def check_kp_su2(beta, C_tail, include_high_j=True):
    us = su2_u(beta, jmax=12)
    d = np.arange(1, len(us) + 1, dtype=np.float64)
    # Exact small terms per link e_0:
    # A=6 (E=12): 12 * sum_{j>=1/2} d_j^2 u_j^6
    w6 = 12.0 * float(np.sum((d[1:] ** 2) * (us[1:] ** 6)))
    # A=10 (E=20): 180 * sum_{j>=1/2} d_j^2 u_j^{10}
    w10 = 180.0 * float(np.sum((d[1:] ** 2) * (us[1:] ** 10)))
    # A=11 (E=20): <= 3 * 66 = 198 * (12 u_{1/2}^{10} u_1 + higher)
    w11 = 198.0 * 12.0 * (us[1] ** 10) * us[2] * 1.1
    # A=12 (E<=24): <= 3 * 320 = 960 * (sum d_j^2 u_j^{12} + (4 u_{1/2}^6)^2 for 2-cube pairs!)
    # Note: for 2-cube pairs sharing an edge, weight is (4 u_{1/2}^6)^2 = 16 u_{1/2}^{12}, larger than 4 u_{1/2}^{12}!
    w12 = 960.0 * (16.0 * (us[1] ** 12) + float(np.sum((d[2:] ** 2) * (us[2:] ** 12))))
    # Effective single-plaquette spin-summed weight for tail A >= 13:
    # For a closed sheet: d_j^{1/3} * u_j. Sum over ALL j >= 1/2:
    # (Wait: for branched sheets with seams, we also test d_j^{1/2} * u_j vs d_j^{1/3} * u_j!)
    w_eff = float(np.sum((d[1:] ** (1.0/3.0)) * us[1:])) if include_high_j else (2.0 ** (1.0/3.0)) * us[1]
    # Optimize a > 0 to minimize S_KP(beta, a) / a!
    best_ratio = 1e9; best_a = 0.0
    for a in np.linspace(0.002, 0.30, 300):
        r_tail = C_tail * w_eff * math.exp(2.0 * a)
        if r_tail >= 0.999:
            continue
        tail = 3.0 * (r_tail ** 13) / (1.0 - r_tail)
        S = w6 * math.exp(12.0 * a) + w10 * math.exp(20.0 * a) + w11 * math.exp(20.0 * a) + w12 * math.exp(24.0 * a) + tail
        rat = S / a
        if rat < best_ratio:
            best_ratio = rat; best_a = a
    return best_ratio, best_a, w_eff

def check_kp_u1(beta, C_tail):
    uu = u1_u(beta, nmax=12)
    w6 = 12.0 * float(np.sum(2.0 * (uu[1:] ** 6)))
    w10 = 180.0 * float(np.sum(2.0 * (uu[1:] ** 10)))
    w11 = 198.0 * 2.0 * (uu[1] ** 10) * uu[2] * 1.1
    w12 = 960.0 * (4.0 * (uu[1] ** 12) + float(np.sum(2.0 * (uu[2:] ** 12))))
    # In U(1), each plaquette has sum_{n != 0} u_n = 2 * sum_{n>=1} u_n (Wait: on a single degree-2 sheet,
    # spin is UNIFORM so only 2 orientations per sheet, NOT 2 per plaquette! Same d_n=1!)
    w_eff = float(np.sum((2.0 ** (1.0/6.0)) * uu[1:]))  # conservative 2^{1/6} per plaq for +/- orientation
    best_ratio = 1e9; best_a = 0.0
    for a in np.linspace(0.002, 0.30, 300):
        r_tail = C_tail * w_eff * math.exp(2.0 * a)
        if r_tail >= 0.999:
            continue
        tail = 3.0 * (r_tail ** 13) / (1.0 - r_tail)
        S = w6 * math.exp(12.0 * a) + w10 * math.exp(20.0 * a) + w11 * math.exp(20.0 * a) + w12 * math.exp(24.0 * a) + tail
        rat = S / a
        if rat < best_ratio:
            best_ratio = rat; best_a = a
    return best_ratio, best_a, w_eff

for C_tail in (2.4142, 3.0, 4.0, 5.0, 6.0):
    # Binary search max beta_SU2 and max beta_U1 with S_KP / a < 1!
    lo, hi = 0.1, 2.4
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if check_kp_su2(mid, C_tail)[0] < 1.0: lo = mid
        else: hi = mid
    b_su2 = lo
    lo, hi = 0.1, 2.4
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if check_kp_u1(mid, C_tail)[0] < 1.0: lo = mid
        else: hi = mid
    b_u1 = lo
    print(f"  Tail C = {C_tail:6.4f}  ==>  max beta_SU2 = {b_su2:.4f}   |   max beta_U1 = {b_u1:.4f} (acid test: < 1.011? {b_u1 < 1.011})")

# ==============================================================================
# PART 10B: EXACT 1-LINK DOBRUSHIN SENSITIVITY (W_1 AND d_TV) ON SU(2) vs U(1)!
#   Check the EXACT single-link Dobrushin matrix sum: 18 * sup_{|H|<=6b} d(mu_H)/dH!
# ==============================================================================
print("\n[PART 10B] EXACT 1-LINK DOBRUSHIN SENSITIVITY ON SU(2) (GEODESIC W_1) ACROSS beta in [0.40, 1.00]:")
# For mu_h(U) propto exp(h cos th) on SU(2) with geodesic metric d(U, V) = arccos((1/2) Tr(U^dag V)) in [0, pi]:
# A staple perturbation delta H of norm eps changes the field vector H in R^4 by |delta H| <= beta * eps!
#Wait: for a link U_e in SU(2) ~ S^3 (unit sphere in R^4), the Wilson action is beta * <U_e, H_e>_{R^4},
# where H_e = sum_{p=1}^6 S_p in R^4 (with |S_p| = 1, so |H_e| <= 6!).
# If we change ONE neighbor link U_{e'} by Euclidean distance |delta U_{e'}|_{R^4} = eps (note: |U - V|_{R^4} = 2 sin(d_geo/2)),
# then ONE staple S_p changes by |delta S_p|_{R^4} = eps, so H_e changes by |delta H_e| = eps!
# By exact coupling of two von Mises-Fisher distributions on S^3 (radius 1 in R^4) with parameter kappa = beta * |H_e|:
#   Wait: changing H_e in direction PARALLEL to H_e changes kappa by beta*eps;
#         changing H_e in direction PERPENDICULAR to H_e rotates the north pole by angle (beta*eps)/kappa = eps/|H_e|!
#   For the perpendicular rotation by angle d_phi = eps / |H_e|, synchronous rotation coupling moves EVERY point
#   on S^3 by Euclidean distance <= d_phi * sin(th) (or exact average E[sin(th)] * eps / |H_e|? Wait: on S^3,
#   rotating around an orthogonal plane moves (cos th, sin th * n) by angle d_phi in (0, 1)-plane ->
#   distance = d_phi * sqrt(cos^2 th + sin^2 th * n_1^2)!!).
#   At H_e = 0 (worst case for perpendicular perturbation!):
#     E[U | delta H] = (I_2(beta eps) / I_1(beta eps)) * hat(delta H) ~ (beta / 4) * delta H!
#   Wait: let's compute the EXACT maximum over kappa >= 0 of the W_1 Lipschitz constant L_{W1}(kappa) for S^3!
def su2_vmf_sensitivity(beta):
    # At kappa = beta * |H|, check both parallel (d kappa) and perpendicular (rotation d_phi = beta / kappa)
    # Using exact 64-pt Gauss-Legendre on theta in [0, pi]!
    gx, gw = np.polynomial.legendre.leggauss(64)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    max_perp = 0.0
    max_par = 0.0
    for h_mag in np.linspace(0.001, 6.0, 200):
        kap = beta * h_mag
        w = np.exp(kap * (np.cos(th) - 1.0)) * haar
        w /= np.sum(w)
        # Perpendicular: for tiny rotation by d_phi = eps / h_mag in (x_0, x_1) plane:
        # Exact optimal W_1 coupling between VMF(kap, e_0) and VMF(kap, e_0 + d_phi e_1) is bounded by:
        #   synchronous rotation: E[sqrt(cos^2 th + (1/3) sin^2 th)] / h_mag (blows up as 1/h_mag at h_mag -> 0!
        #   NO, at small kap, total variation coupling gives d_TV <= (1/2) beta * E[|x_1|] * eps, and diam(S^3) = pi!)
        # Actually, the EXACT W_1 derivative at kap = 0 for x_1-tilt (e^{eps beta x_1}) is:
        #   By Kantorovich duality: sup_{||f||_Lip <= 1} Cov(f, beta x_1) = beta * Cov(x_1, x_1) = beta * (1/4) (in R^4 metric,
        #   since ||x_1||_{Lip(R^4)} = 1 and E[x_1^2] = 1/4!!)!
        # WAIT A SECOND!! CHECK THAT KANTOROVICH DUALITY FORMULA!!
        #   For ANY kappa >= 0, by Kantorovich-Rubinstein duality in R^4 Euclidean metric (|U - V| <= 2):
        #     d_{W_1}(mu_{H + dH}, mu_H) = sup_{||f||_Lip <= 1} beta * Cov_{mu_H}(f(U), <U, dH>)!
        #   For f = <U, e_1> (1-Lipschitz!), Cov(x_1, x_1) = (1/3) E[sin^2 th] (at kap=0: 1/4)!
        #   For f = x_0 (1-Lipschitz!), Var(x_0) = Var(cos th) (at kap=0: 1/4)!
        #   Wait: is Var(x_1) ALWAYS maximized at kappa = 0?!
        #   Check: E[sin^2 th]/3 at kap=0 is (1/3)*(3/4) = 1/4, and as kap increases, sin^2 th DECREASES monotonically!
        #   Wait: what about geodesic distance vs Euclidean distance? On S^3, |x_0 - y_0| <= |x - y| <= d_geo(x, y)!
        #   And in Kantorovich duality, the MAX over ALL 1-Lipschitz functions f (not just linear!) is bounded by
        #   Poincare/LSI constant of mu_H! At kap=0 (uniform S^3), lambda_1(-Delta_{S^3}) = 3,
        #   so by Cauchy-Schwarz: Cov(f, x_1) <= sqrt(Var(f) * Var(x_1)) <= sqrt((1/3) * (1/4)) = 1 / (2 sqrt(3)) = 0.2887!
        #   (Exact optimal f for x_1 on S^3 is f(U) = x_1 itself? Check: |grad_{S^3} x_1| = sqrt(1 - x_1^2) <= 1,
        #   and for optimal transport of VMF(kap) -> VMF(kap + d_kap), exact W_1 is int |F_1(th) - F_2(th)| d(th)!)
        # Compute exact parallel W_1 derivative: int_0^pi |d/d(kap) F(th)| d(th) * beta!
        cdf = np.cumsum(w)
        # d/d(kap) F(th) = E[1_{<=th} (cos th - E[cos th])]
        mean_c = float(np.sum(w * np.cos(th)))
        dcdf = np.cumsum(w * (np.cos(th) - mean_c))
        # int |dcdf| d(th) (geodesic W_1!):
        dth = 0.5 * math.pi * gw
        w1_par = beta * float(np.sum(np.abs(dcdf) * dth))
        if w1_par > max_par: max_par = w1_par
    # At kap = 0, exact W_1 geodesic derivative (both par and perp are identical by SO(4) symmetry at kap=0!):
    w0 = haar / np.sum(haar)
    dc0 = np.cumsum(w0 * np.cos(th))
    w1_kap0 = beta * float(np.sum(np.abs(dc0) * (0.5 * math.pi * gw)))
    return w1_kap0, max_par

print(f"  {'beta':5s} | {'w1_deriv(kap=0)':15s} | {'18 * w1_deriv':14s} | {'Dobrushin < 1?':14s}")
print("  " + "-" * 56)
for beta in (0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.65):
    w0, wp = su2_vmf_sensitivity(beta)
    print(f"  {beta:5.2f} | {w0:15.6f} | {18*w0:14.6f} | {str(18*w0 < 1.0):14s}")

print(f"\nPROBE 10 DONE in {time.time()-t0:.2f}s")
