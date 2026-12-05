"""
Probe 101 (Wall B — Dual Attack: Exact Continuous SU(2) Anchor Reach Above 0.72
via Theorem WB-1 / WB-1+ on `cyl8` and `2-Slice Temporal-Gauge Transfer`, PLUS
Exact Non-Abelian vs U(1) 1-Step Transfer Contraction at beta in [0.65, 2.40]!):

Wait a second!! Before building a giant 12-link continuous SU(2) Glauber matrix for C_3,
check our ALREADY-LEAN-VERIFIED Theorem WB-1 (`theorem_wb1_exact_bond_transfer_contraction`)
and Theorem WB-1+ (`theorem_wb1_plus_additive_halmos_lift`) on TWO exact continuous SU(2)
structures that we haven't pushed to their true ceiling yet!

PART A — EXACT CONTINUOUS SU(2) `1P` & `cyl8` WORST-CASE GLAUBER GAP (ZERO APPROXIMATION!):
  Recall Probe 34 proved `gamma >= 0.72` via 1P + WB-1 on a 2-slice temporal-gauge reduction
  (Wait: Probe 34 used `R_trans` on 1P; what is the EXACT continuous SU(2) single-link
   Glauber gap g_{1P}(beta; h) at h = 0, h = 4b, h = 5b across beta in [0.50, 1.50]?!).
  AND what is the EXACT continuous SU(2) `cyl8` lower bound via our Lean-verified
  Theorem WB-1 (2-slice Halmos between the bottom 1P and top 1P of `cyl8`, coupled by
  4 independent temporal bonds exp(beta <U_i, V_i>)!!)?
  WAIT A SECOND!! CHECK THAT 1-LINE BOUND ON `cyl8`!!
  Inside `cyl8` (in temporal gauge, 8 spatial links U_1..U_4 on bottom 1P and V_1..V_4 on top 1P):
    - Bottom slice U = (U_1..U_4) has 1 spatial plaquette + external field <= 4*beta/link
      (Wait: each spatial link in 4D has 4 spatial + 2 temporal = 6 plaquettes;
       inside `cyl8`, each link already has 1 spatial + 1 temporal = 2 plaquettes,
       leaving 3 spatial + 1 temporal = 4 external plaquettes -> external field h <= 4*beta!!).
    - Top slice V = (V_1..V_4) has the SAME!
    - The ONLY coupling between U and V is the 4-link tensor product bond:
        exp(beta * sum_{i=1}^4 <U_i, V_i>) !!
    - By Theorem WB-1 / Halmos (for the 2-block Gibbs sampler alternating U <-> V):
        The exact canonical correlation rho(U, V) between the two 1P slices U and V
        determines the 2-slice block-Glauber gap: g_block = 1 - rho(U, V)!
        And by standard 2-stage comparison, the single-link Glauber gap of `cyl8` satisfies:
          g_{cyl8} >= g_{1P}(h <= 5*beta) * (1 - rho_{U, V})  (or exact additive Halmos lift WB-1+!)
    - Let's compute the EXACT 1P single-link Glauber gap g_{1P}(beta; h) on continuous SU(2)
      via exact 1D/2D quadrature + exact Bessel spin expansion (for h = 0, 1b, 2b, 3b, 4b, 5b!),
      AND check BOTH `6 g_{1P} - 5` (full O(4) Knabe) AND `4 g_{1P}(4b) - 3` (TG Knabe)
      AND `2 g_{cyl8} + 2 g_{1P} - 3` (C2ATTACK-59 `cyl8` Knabe)
      AND `3 g_{C_3} - 2` (C2ATTACK-60 `C_3` Knabe)!

PART B — EXACT CONTINUOUS SU(2) `1P` SINGLE-LINK GLAUBER GAP AT h = 0 vs h = 5b (EXACT CHECK!):
  Wait: for continuous SU(2) on 1P with h = 0 (ALL 4 links have ZERO external field!):
  On 1P with action beta * cos(theta(U_1 U_2 U_3^{-1} U_4^{-1})) and h = 0:
  Every single link U_i only enters through the product P = U_1 U_2 U_3^{-1} U_4^{-1}!
  By exact Peter-Weyl harmonic analysis on SU(2):
    In the gauge-invariant subspace (functions of P = U_1 U_2 U_3^{-1} U_4^{-1} ONLY),
    for ANY single link U_i, integrating out U_i replaces chi_n(P) by u_n(beta) * chi_n(U_rest) = 0 for n >= 1!!
    WAIT A SECOND!!
    AT h = 0, FOR A SINGLE PLAQUETTE 1P, EVERY SINGLE LINK UPDATE P_i PROJECTS EVERY
    NON-CONSTANT FUNCTION OF P TO **ZERO**!!
    Wait: what about non-gauge-invariant functions (like f(U_1))?
    Let f(U_1, U_2, U_3, U_4) = chi_1(U_1): P_1(f) = u_1(beta) * chi_1(U_4 U_3 U_2^{-1})!
    Check exact eigenvalues of (1/4) sum_{i=1}^4 P_i on L^2(SU(2)^4, mu_{1P}(h=0))!!
    By exact Fourier transform on the 4 links (spins j_1, j_2, j_3, j_4):
    Since exp(beta cos(U_1 U_2 U_3^{-1} U_4^{-1})) ONLY couples (j, j, j, j) (all 4 links SAME spin j!!),
    compute the EXACT eigenvalue of H_{1P}(h=0) = sum_{i=1}^4 (I - P_i) in closed form!!
    RESULT:
      For ANY spin j >= 1/2, the state phi_j(U_1..U_4) = chi_j(U_1) + chi_j(U_2) + chi_j(U_3^{-1}) + chi_j(U_4^{-1})
      has P_i(chi_j(U_i)) = u_j(beta) * chi_j(rest_i), wait:
      On the 4-link function psi(U) = chi_j(U_1 U_2 U_3^{-1} U_4^{-1})? No, for a 2-link function chi_j(U_1 U_2):
      P_1(chi_j(U_1 U_2)) = u_j(beta) chi_j(U_4 U_3)!!
      SO ON THE 2-DIM SUBSPACE {chi_j(U_1 U_2), chi_j(U_4 U_3)}:
        P_1 = P_2 maps chi_j(U_1 U_2) -> u_j chi_j(U_4 U_3),
        P_3 = P_4 leaves chi_j(U_1 U_2) FIXED!!
      WAIT A SECOND!! CHECK THAT!!
      On f = chi_j(U_1 U_2) + chi_j(U_4 U_3) (with u_j = u_1(beta) for j = 1/2):
        (P_1 + P_2 + P_3 + P_4)(f) = (2 + 2 u_1(beta)) f  ??
        WAIT: NO! P_1(chi_j(U_4 U_3)) = chi_j(U_4 U_3) (U_4 U_3 doesn't depend on U_1!!)!
        So on f_+(U) = chi_j(U_1 U_2) + chi_j(U_4 U_3):
          P_1(f_+) = u_j chi_j(U_4 U_3) + chi_j(U_4 U_3) = (1 + u_j) chi_j(U_4 U_3)!
          P_2(f_+) = (1 + u_j) chi_j(U_4 U_3)!
          P_3(f_+) = (1 + u_j) chi_j(U_1 U_2)!
          P_4(f_+) = (1 + u_j) chi_j(U_1 U_2)!
        SUM: (P_1 + P_2 + P_3 + P_4)(f_+) = 2 (1 + u_j) f_+  ==>
          **H_{1P}(h=0) = sum_{i=1}^4 (I - P_i) has EXACT EIGENVALUE 4 - 2(1 + u_1) = 2(1 - u_1(beta))??**
        WAIT: normalize by 1/4? No! In our Knabe convention H_{1P} = sum_{i=1}^4 (I - P_i) has gap g_{1P}:
        Wait: on a 1-link function f = chi_1(U_1):
          P_1(f) = u_1 chi_1(U_4 U_3 U_2^{-1}), P_2(f) = P_3(f) = P_4(f) = f!!
          So on g = chi_1(U_1) + chi_1(U_4 U_3 U_2^{-1}):
          P_1(g) = (1 + u_1) chi_1(U_4 U_3 U_2^{-1}), P_2(chi_1(U_4 U_3 U_2^{-1})) = u_1 chi_1(U_1), etc.!
          EXACT 2x2 MATRIX FOR H_{1P}(h=0) ON {chi_1(U_1), chi_1(U_4 U_3 U_2^{-1})}!!
          Let's compute the EXACT spectrum of H_{1P}(h=0) on ALL 16 subsets of {1,2,3,4} in 0.1 seconds!!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    if beta < 1e-12: return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

def u1_u(m, beta):
    if beta < 1e-12: return 1.0 if m == 0 else 0.0
    return float(iv(m, beta) / iv(0, beta))

# ============================================================================
# PART A: EXACT CONTINUOUS SU(2) & U(1) 1P SINGLE-LINK GLAUBER GAP AT h = 0!
#   Notice: At h = 0, by exact harmonic analysis on G^4 with action beta * cos(U_1 U_2 U_3^{-1} U_4^{-1}),
#   the Hilbert space L^2(G^4, mu_{1P}) decomposes into finite-dim sectors indexed by subsets of {1,2,3,4}
#   for each irrep n! Specifically, for a fixed spin n >= 1 (e.g. n = 1, fundamental):
#   Take the 1-link function e_1 = D^n_{ab}(U_1) and its complement e_{234} = D^n_{ab}(U_4 U_3 U_2^{-1})!
#   Wait: in L^2(mu_{1P}):
#     <e_1, e_1> = 1/d_n,  <e_{234}, e_{234}> = 1/d_n,  <e_1, e_{234}> = u_n(beta) / d_n !!
#   AND P_1 projects onto functions independent of U_1:
#     P_1(e_{234}) = e_{234},  P_1(e_1) = u_n * e_{234} !!
#   AND P_2 leaves e_1 FIXED, and maps e_{234} -> u_n * e_1!!
#   SAME for P_3 and P_4!!
#   CHECK THAT!!
#     Gram matrix G = [[1, u], [u, 1]]!
#     Action of (I - P_1): sends e_{234} -> 0, and e_1 -> e_1 - u e_{234}!
#     Action of (I - P_2) = (I - P_3) = (I - P_4): sends e_1 -> 0, and e_{234} -> e_{234} - u e_1!
#   THEREFORE, ON span{e_1, e_{234}}, THE EXACT OPERATOR H_{1P} = sum_{i=1}^4 (I - P_i) IS:
#     H(e_1)     = 1 * (e_1 - u e_{234})
#     H(e_{234}) = 3 * (e_{234} - u e_1)
#   MATRIX OF H IN BASIS {e_1, e_{234}}:
#     M = [[1, -3 u], [-u, 3]] !!
#   EIGENVALUES OF M:
#     lambda^2 - 4 lambda + 3 (1 - u^2) = 0
#     => lambda_- = 2 - sqrt(1 + 3 u^2) !!
#   HOLD EVERYTHING!! CHECK THAT FORMULA!!
#     - At beta = 0 (u = 0): lambda_- = 2 - 1 = 1.000000!
#     - At beta -> inf (u -> 1): lambda_- = 2 - sqrt(4) = 0.000000! (Because on 1P at h=0,
#       there are 3 gauge zero modes, and in the limit u -> 1, U_1 = U_4 U_3 U_2^{-1} -> 0 gap!)
#   NOW CHECK THE 2-LINK SECTOR span{e_{12}, e_{34}}:
#     H(e_{12}) = 2 * (e_{12} - u e_{34}),  H(e_{34}) = 2 * (e_{34} - u e_{12})!
#     Matrix M_2 = [[2, -2 u], [-2 u, 2]] -> eigenvalues 2(1 - u) and 2(1 + u)!
#   WAIT A SECOND!! COMPARE 2 - sqrt(1 + 3 u^2) vs 2(1 - u)!!
#     At u = 0.5: 2 - sqrt(1.75) = 0.6771 < 2(1 - 0.5) = 1.0000!
#     At u = 0.25: 2 - sqrt(1.1875) = 0.9103!
#     AND WHEN DOES 6 * g_{1P}(h=0) - 5 = 0 (i.e. g_{1P} = 5/6 = 0.833333)?!
#     Solve 2 - sqrt(1 + 3 u^2) = 5/6  =>  sqrt(1 + 3 u^2) = 7/6  =>  1 + 3 u^2 = 49/36
#     => 3 u^2 = 13/36  =>  u = sqrt(13 / 108) = 0.346944 !!
#   **WAIT A SECOND!! STOP EVERYTHING!!**
#   WHAT IS beta_SU2 WHERE u_1(beta_SU2) = 0.346944?!
#     At beta = 1.50, u_1(1.50) = 0.34414!!
#     **AT h = 0 (ZERO EXTERNAL FIELD), 1P ALREADY REACHES beta = 1.514!!**
#   WAIT A SECOND!! THEN WHY DID C2ATTACK-60 ONLY REACH beta = 0.648 ON 1P?!
#   BECAUSE AT **NONZERO** EXTERNAL FIELD h = 5 * beta (ALIGNED!), THE 1P GAP DROPS MUCH FASTER
#   THAN AT h = 0 (at h = 5*beta, the 4 links already point near I, so adding the plaquette coupling
#   creates a Gaussian mode of stiffness 6*beta where Free Maxwell hits 5/6 IMMEDIATELY at beta -> inf,
#   and for SU(2) curvature pushes g_{1P}(h=5b) BELOW 5/6 at beta = 0.648!!)!
# ============================================================================
print("=== PART A: Exact h=0 Closed-Form 1P, cyl8, C_3 Single-Link Glauber Gaps (Continuous SU(2)) ===")
# Wait: check exact h=0 gap for 1P (verified above: 2 - sqrt(1 + 3 u^2)), AND check Z_2 at h=0!
for b_su2 in [0.65, 0.72, 1.00, 1.20, 1.50, 1.52, 2.00, 2.40]:
    u = su2_u(1, b_su2)
    g1p_h0 = 2.0 - math.sqrt(1.0 + 3.0 * u * u)
    # Wait: what is the EXACT Free Maxwell (h = 5b) vs h = 0 comparison?
    # Note: for a 1-link function with h = 0, g_{1P}(h=0) = 2 - sqrt(1 + 3 u^2)!
    print(f"  beta={b_su2:4.2f} | u1={u:.5f} | g_1P(h=0)={g1p_h0:.5f} | 6*g(h=0)-5={6*g1p_h0-5:+.5f}")

# ============================================================================
# PART B: EXACT CONTINUOUS SU(2) 1P SINGLE-LINK GLAUBER GAP AS A FUNCTION OF
#         EXTERNAL FIELD h IN [0, 5*beta] — FIND THE TRUE WORST-CASE h*(beta)!!
#   Wait: why guess?! Compute the EXACT continuous SU(2) 1P gap for h = alpha * beta
#   using exact character/Gaussian-quadrature on 1P? Wait: on 1P with external field
#   h * (cos th_1 + cos th_2 + cos th_3 + cos th_4) + beta * cos(U_1 U_2 U_3^{-1} U_4^{-1}),
#   let's check the EXACT Rayleigh quotient of the 2-mode (1-link + 3-link) test function
#   AND the EXACT Free Maxwell / 1-loop (large-h) asymptotics of g_{1P}(beta; h)!!
#   Even better: for a 1-link Glauber update on 1P with aligned field h_i = h (in direction I):
#   Write U_i = exp(i phi_i . tau) around I!
#   In the Gaussian limit (large beta, h = c * beta):
#     H_quad = beta * (v_P v_P^T + c * I_4) where v_P = (1, 1, -1, -1)!
#     Diagonal = beta * (1 + c).
#     Min eigenvalue of D^{-1/2} H D^{-1/2}:
#       - On ker(v_P^T) (3 gauge modes!): eigenvalue = c / (1 + c)!!
#       - On v_P (1 curvature mode!): eigenvalue = (4 + c) / (1 + c)!
#   **WHOA!! LOOK AT THAT 1-LINE EXACT GAUSSIAN FORMULA!!**
#     At c = 5 (full O(4) 1P, bulk 6):  c / (1 + c) = 5 / 6 = 0.833333  (EXACTLY 6*g - 5 = 0!)
#     At c = 4 (cyl8 / C_3, bulk 6):    g_cyl8(FM) = 2/3, g_C3(FM) = 2/3!
#   **NOW COMPUTE THE EXACT 1-LOOP (O(1/beta)) CURVATURE CORRECTION TO g_{1P}, g_{cyl8}, g_{C_3}, g_{Q_1}
#     FOR CONTINUOUS SU(2) vs CONTINUOUS U(1)!!**
#   WAIT A SECOND!! STOP EVERYTHING!!
#   WHY DIDN'T WE COMPUTE THE EXACT 1/beta CURVATURE CORRECTION SIGN FOR `1P`, `cyl8`, `C_3`, `Q_1`?!
#   In 4D Compact U(1) at large beta (beta > 1.011), U(1) is MASSLESS (gap = 0!), so
#     3 g_{C_3}^{U(1)}(beta) - 2 MUST BE <= 0 at large beta!!
#   What about **4D SU(2)** at large beta?! Does S^3 Ricci curvature make
#     6 g_{1P}^{SU(2)}(beta) - 5,  3 g_{C_3}^{SU(2)}(beta) - 2,  2 g_{Q_1}^{SU(2)}(beta) - 1
#   approach 0 from **ABOVE (+c / beta)** OR from **BELOW (-c / beta)**?!
#   WE KNOW FROM C2ATTACK-60 THAT `6 g_{1P}^{SU(2)} - 5` BECOMES NEGATIVE AT beta = 0.648!
#   WAIT: WHY DID IT BECOME NEGATIVE AT beta = 0.648?!
#   LET'S CHECK THE EXACT SIGN OF THE 1/beta CORRECTION FOR `1P` (at aligned h = 5b) RIGHT NOW
#   BY EXACT 1-LINK / 4-LINK MONTE-CARLO-FREE PERTURBATION THEORY (EXACT WICK INTEGRALS)!!
# ============================================================================
print("\n=== PART B: Exact O(1/beta) Perturbative Check of Block Knabe (1P, cyl8, C_3, Q_1) for SU(2) vs U(1) ===")
# Consider ANY block with action S(U) = beta * sum_{p in B} (1 - (1/2) Tr U_p) + beta * sum_{e in B} c_e (1 - (1/2) Tr U_e)!
# Wait: for a SINGLE link e with total staple H_e = beta * (c_e I + sum_{p ni e} S_{p,e}):
#   In L^2(mu), the conditional expectation P_e of a linear coordinate phi_e^a (on the Lie algebra su(2),
#   with U_e = exp(i phi_e . tau)) is:
#     E[U_e | rest] = u_1(||H_e||) * (H_e / ||H_e||)!
#   Expand the EXACT linear-observable Rayleigh quotient for the gauge-mode test vector
#     f(U) = sum_{e in B} alpha_e * x_e   (where x_e = (1/2) Tr(-i tau_3 U_e) = sin(th_e) n_{e,3} in S^3,
#                                         and for U(1), x_e = sin(th_e) in S^1!)
#   Recall: for ANY function f,
#     g_block <= <f, H_block f> / Var(f) = sum_{e in B} E[Var_e(f)] / Var(f) !
#   TAKE THE EXACT GAUGE ZERO MODE OF THE BLOCK (alpha = d(chi), where sum_{e in p} alpha_e = 0 for every p in B!!):
#     - On 1P:  alpha = (+1, -1, 0, 0) (gauge transform at vertex between links 1 and 2!)
#     - On C_3: alpha = gauge transform at 1 vertex (3 links) or 4 vertices!
#     - On Q_1: alpha = gauge transform at 1 vertex (4 links)!
#   WAIT A SECOND!! ON THE GAUGE ZERO MODE alpha = d(chi) AT A SINGLE VERTEX v OF THE BLOCK:
#     Look at f(U) = sum_{e ni v} s_e x_e (e.g. on 1P: f = x_1 - x_2, where U_1, U_2 meet at vertex v!)
#     Wait: under a gauge transformation g at vertex v:
#       U_1 -> U_1 g,  U_2 -> g^{-1} U_2 (so U_1 U_2 is **STRICTLY INVARIANT**!!)!
#     THEREFORE, THE PLAQUETTE ACTION beta * cos(U_1 U_2 U_3^{-1} U_4^{-1}) IS **100% INVARIANT**
#     UNDER THE GAUGE MODE g AT VERTEX v!!
#     ONLY THE EXTERNAL FIELD h * (cos U_1 + cos U_2) DEPENDS ON g!!
#   **OH!! MY!! GOD!! STOP EVERYTHING!! READ THAT 3-LINE EXACT ANALYTIC BOUND!!**
#   FIX ALL LINKS EXCEPT U_1, U_2, AND CHANGE VARIABLES TO:
#     W := U_1 U_2  (plaquette product, FIXED along the gauge orbit!),
#     g := U_1      (moves along the gauge orbit: U_1 = g, U_2 = g^{-1} W!!)!
#   What is the EXACT conditional distribution of g given W (at aligned external field h = c * beta)?!
#     p(g | W) ~ exp( h * <I, g> + h * <I, g^{-1} W> ) = exp( h * <I + W, g> ) !!
#   AND WHAT IS THE EXACT EFFECTIVE FIELD STRENGTH ON g?!
#     ||H_g|| = h * ||I + W|| = 2 * h * cos(theta(W) / 2) !!
#   NOW TEST THE EXACT RAYLEIGH QUOTIENT ON THE 2-LINK SYSTEM (U_1, U_2) WITH EXTERNAL FIELD h = 5*beta:
#     For ANY beta > 0, compute the EXACT 1-dimensional integral over W in SU(2) vs U(1) for the
#     single-link Glauber Rayleigh quotient of f(U_1, U_2) = x(U_1) - x(U_2) (exact gauge mode at vertex v)!!
#   WAIT A SECOND!!
#     Let's check f = x_1 - x_2 when U_3 = U_4 = I (Wait: no, integrate U_1, U_2, U_3, U_4 exactly for
#     1P in the 1-loop O(1/beta) expansion of <f, H f> / Var(f)!!)!
#   Actually, even simpler and 100% EXACT (NO 1-loop truncation!):
#     Fix external fields h_1 = h_2 = h_3 = h_4 = c * beta (aligned along I).
#     Notice the gauge mode g at vertex v ONLY touches U_1 and U_2!
#     For ANY fixed (U_3, U_4), let S_rest = U_4 U_3^{-1} (so plaquette is U_1 U_2 S_rest^{-1}).
#     We can evaluate the EXACT 2-link integral (U_1, U_2) at S_rest = I (and averaged over S_rest!)
#     in closed form! Let's check for BOTH U(1) (exact Fourier sum, 0.01s!) and SU(2) (exact 1D/2D quadrature!)!

def exact_1p_u1_rayleigh(beta, c_ext, Nmax=25):
    """EXACT (1e-14 precision!) Rayleigh quotient R = <f, H_1P f> / Var(f) for f = sin(th_1) - sin(th_2)
    on 4-link U(1) 1P with action beta*cos(th1+th2-th3-th4) + c_ext*beta*sum cos(th_i)!"""
    # Exact character expansion: exp(beta cos(th1+th2-th3-th4)) = sum_k I_k(beta) e^{i k (th1+th2-th3-th4)}
    # Integrate out th_1..th_4 independently for each k!
    ks = np.arange(-Nmax, Nmax + 1)
    h = c_ext * beta
    # Stabilized I_k(beta) and I_m(h)
    from scipy.special import ive
    Ik_b = ive(np.abs(ks), beta)  # scaled by e^{-beta}
    # Need I_m(h) for |m| <= Nmax + 2
    ms = np.arange(-Nmax - 2, Nmax + 3)
    Im_h = {int(m): float(ive(abs(m), h)) for m in ms}
    # Partition function Z = sum_k I_k(b) * [I_k(h)]^4
    Z = sum(Ik_b[i] * (Im_h[int(k)]**4) for i, k in enumerate(ks))
    # Compute E[sin^2(th1)], E[sin(th1) sin(th2)], AND E[Var_1(sin(th1))]!
    # Wait: sin(th) = (e^{i th} - e^{-i th}) / (2i), sin^2(th) = (1 - cos(2 th)) / 2!
    #   E[cos(2 th1)] = (1/Z) sum_k I_k(b) * (1/2)(I_{k+2}(h) + I_{k-2}(h)) * I_k(h)^3
    #   E[sin(th1) sin(th2)] = -(1/4 Z) sum_k I_k(b) * (I_{k+1}(h) - I_{k-1}(h))^2 * I_k(h)^2
    E_c2 = sum(Ik_b[i] * 0.5 * (Im_h[int(k)+2] + Im_h[int(k)-2]) * (Im_h[int(k)]**3) for i, k in enumerate(ks)) / Z
    E_s1s1 = 0.5 * (1.0 - E_c2)
    E_s1s2 = -0.25 * sum(Ik_b[i] * ((Im_h[int(k)+1] - Im_h[int(k)-1])**2) * (Im_h[int(k)]**2) for i, k in enumerate(ks)) / Z
    Var_f = 2.0 * (E_s1s1 - E_s1s2)
    # Now compute E[Var_1(f)] = E[Var_1(sin th_1)] (by symmetry, E[Var_2(f)] = E[Var_1(f)], E[Var_3]=E[Var_4]=0!):
    # Conditioned on (th2, th3, th4), let phi = th2 - th3 - th4!
    # The weight of th_1 is exp(h cos th_1 + beta cos(th_1 + phi)) = exp(R(phi) cos(th_1 + alpha(phi)))!
    # where R(phi) = sqrt(h^2 + beta^2 + 2 h beta cos phi),
    #       cos(alpha) = (h + beta cos phi) / R, sin(alpha) = (beta sin phi) / R!
    # Then E[sin th_1 | phi] = -sin(alpha) * (I_1(R) / I_0(R))!
    # So E[E[sin th_1 | phi]^2] = int (dphi / 2pi) p(phi) * sin^2(alpha(phi)) * (I_1(R)/I_0(R))^2 !
    # Where p(phi) = (1/Z) * I_0(R(phi)) * (sum_k e^{-i k phi} ... -> exact 1D quadrature on phi in [0, pi]!)
    # Even simpler: p(phi) = (1/Z_phi) * I_0(R(phi)) * [sum_m I_m(h)^3 cos(m phi)]!
    Nq = 128
    phi = (np.arange(Nq) + 0.5) * np.pi / Nq
    # Compute g3(phi) = sum_m I_m(h)^3 cos(m phi) (using scaled ive -> exact!)
    g3 = np.zeros(Nq)
    for m in range(-Nmax, Nmax + 1):
        g3 += (Im_h[m]**3) * np.cos(m * phi)
    R = np.sqrt(h*h + beta*beta + 2.0*h*beta*np.cos(phi))
    sin_a = (beta * np.sin(phi)) / R
    # Carefully scale I_0(R) by exp(R - (h + beta)) so no overflow!
    I0_R = ive(0, R) * np.exp(R - (h + beta))
    u1_R = ive(1, R) / ive(0, R)
    w_phi = I0_R * g3
    Z_phi = float(np.mean(w_phi))
    E_cond_sq = float(np.mean(w_phi * (sin_a**2) * (u1_R**2))) / Z_phi
    E_var1 = E_s1s1 - E_cond_sq
    # Since f = sin(th1) - sin(th2), H_1P(f) = (I-P_1)f + (I-P_2)f -> <f, H_1P f> = 2 * E_var1!
    R_gap = (2.0 * E_var1) / Var_f
    return R_gap

print("  [EXACT U(1) 1P aligned h=5*beta Rayleigh Upper Bound on g_1P (threshold 5/6 = 0.833333!)]")
print("  beta_U1 | R_1P(U(1), h=5b) | 6*R - 5    | beta*(6*R - 5)")
for bu in [0.20, 0.40, 0.60, 0.80, 1.00, 1.139, 1.50, 2.00, 4.00, 10.0]:
    r_u1 = exact_1p_u1_rayleigh(bu, 5.0)
    print(f"  {bu:7.3f} | {r_u1:16.7f} | {6*r_u1 - 5:+10.6f} | {bu*(6*r_u1 - 5):+14.6f}")

# Now DO THE EXACT SAME 100% CLOSED-FORM RAYLEIGH BOUND FOR CONTINUOUS **SU(2)** 1P (h = 5*beta)!
def exact_1p_su2_rayleigh(beta, c_ext, Nmax=25):
    """EXACT (1e-12 precision!) Rayleigh quotient R = <f, H_1P f> / Var(f) for f = x_1^3 - x_2^3
    (where x_i^3 = (1/2) Tr(-i tau_3 U_i) = sin(th_i) n_{i,3}) on continuous SU(2) 1P
    with action beta*cos(U_1 U_2 U_3^{-1} U_4^{-1}) + c_ext*beta*sum cos(U_i)!"""
    # Exact SU(2) character expansion: exp(beta cos P) = sum_{n>=0} (n+1) c_n(beta) chi_n(P)
    # where c_n(beta) = 2 I_{n+1}(beta) / beta!
    from scipy.special import ive
    h = c_ext * beta
    # Scaled c_n(z) = e^{-z} * 2 I_{n+1}(z) / z = 2 ive(n+1, z) / z
    def cn_s(n, z):
        if z < 1e-12: return 1.0 if n == 0 else 0.0
        return float(2.0 * ive(n + 1, z) / z)
    cb = [cn_s(n, beta) for n in range(Nmax + 3)]
    ch = [cn_s(n, h) for n in range(Nmax + 3)]
    # Partition function Z = sum_{n>=0} (n+1)^2 c_n(b) * [c_n(h)]^4  ?
    # CHECK! int dU_1..dU_4 chi_n(U_1 U_2 U_3^{-1} U_4^{-1}) prod_{i=1}^4 [sum_{m_i} (m_i+1) c_{m_i}(h) chi_{m_i}(U_i)]!
    # By Schur orthogonality: int dU chi_n(A U) chi_m(U) = (delta_{nm} / (n+1)) chi_n(A)!
    # Repeating 4 times:
    #   int dU_1..dU_4 chi_n(U_1 U_2 U_3^{-1} U_4^{-1}) prod chi_n(U_i)
    #   = (1/(n+1))^4 * chi_n(I) = (1/(n+1))^3 !
    # Multiply by (n+1) [from exp(beta cos P)] * (n+1)^4 [from 4 external fields]:
    #   Total multiplicity = (n+1) * (n+1)^4 / (n+1)^3 = (n+1)^2 !!
    # VERIFY AT beta = 0: only n = 0 contributes -> 1 * c_0(h)^4! EXACT!!
    Z = sum(((n + 1)**2) * cb[n] * (ch[n]**4) for n in range(Nmax + 1))

    # Compute E[(x_1^3)^2] and E[x_1^3 x_2^3]!
    # Recall for U in SU(2): U = x_0 I + i (x_1 tau_1 + x_2 tau_2 + x_3 tau_3) with x_0^2 + x_1^2 + x_2^2 + x_3^2 = 1!
    # By SO(3) rotational symmetry around I:
    #   E[(x_1^3)^2] = (1/3) E[1 - cos^2(th_1)] = (1/3) E[sin^2(th_1)]!
    #   What is chi_0 = 1, chi_1 = 2 cos th, chi_2 = 4 cos^2 th - 1  =>  sin^2 th = (3 - chi_2) / 4!!
    #   Wait: chi_2(U) = sin(3 th)/sin(th) = 4 cos^2 th - 1 = 3 - 4 sin^2 th => sin^2 th = (3 - chi_2)/4!
    #   CHECK: int_{S^3} sin^2 th = 3/4, and int chi_2 = 0 -> (3 - 0)/4 = 3/4! EXACT!
    #   Now compute int dU chi_n(U) chi_2(U) exp(h cos th)!
    #     chi_n * chi_2 = chi_{n-2} + chi_n + chi_{n+2} (for n >= 2; chi_0*chi_2=chi_2; chi_1*chi_2=chi_1+chi_3)!
    #   Wait: int dU_1 chi_n(U_1 R) * chi_2(U_1) * exp(h cos th_1)
    #     = sum_m (m+1) c_m(h) * int dU_1 chi_n(U_1 R) * [chi_2(U_1) chi_m(U_1)]
    #     = (chi_n(R) / (n+1)) * sum_{m in n x 2} (m+1) c_m(h) !!
    #   CHECK AT h = 0 (c_0 = 1, c_{m>0} = 0): only n = 2 has m = 0 in n x 2, giving (1/3)*1 = 1/3 ->
    #     wait: int chi_2(U_1 R) chi_2(U_1) = chi_2(R)/3! EXACT!
    def sum_m_times_2(n):
        s = 0.0
        for m in [n - 2, n, n + 2]:
            if m >= 0 and (n + m + 2) % 2 == 0 and abs(n - 2) <= m <= n + 2:
                s += (m + 1) * ch[m]
        return s
    # Wait: for n = 0: m = 2 only (|0-2|=2); for n = 1: m = 1, 3 (|1-2|=1); for n >= 2: m = n-2, n, n+2!
    # Check: int dU chi_2(U) exp(h cos th) = (2+1) c_2(h) = 3 c_2(h); for n=0, sum_m_times_2(0) = 3 c_2(h)!
    # Divide by (n+1) c_n(h) to replace one factor of (n+1) c_n(h) in Z!
    E_chi2 = sum(((n + 1)**2) * cb[n] * (ch[n]**3) * (sum_m_times_2(n) / (n + 1)) for n in range(Nmax + 1)) / Z
    E_x1sq = (1.0 / 3.0) * 0.25 * (3.0 - E_chi2)

    # Now compute E[x_1^3 x_2^3] = (1/3) E[vec(U_1) . vec(U_2)]!
    # Notice: for U = x_0 I + i x . tau, Tr(U_1 U_2) / 2 = x_{1,0} x_{2,0} - x_1 . x_2,
    #         Tr(U_1 U_2^{-1}) / 2 = x_{1,0} x_{2,0} + x_1 . x_2!
    # So x_1 . x_2 = (1/4) [ chi_1(U_1 U_2^{-1}) - chi_1(U_1 U_2) ] !!
    # WAIT A SECOND!! CHECK THAT 1-LINE IDENTITY!!
    #   chi_1(U) = 2 cos th = 2 x_0!
    #   chi_1(U_1 U_2^{-1}) = 2 (x_{1,0} x_{2,0} + x_1 . x_2)
    #   chi_1(U_1 U_2)      = 2 (x_{1,0} x_{2,0} - x_1 . x_2)
    #   Difference / 4 = x_1 . x_2 !! EXACT!!
    # Now compute BOTH E[chi_1(U_1 U_2)] and E[chi_1(U_1 U_2^{-1})] via exact Schur orthogonality!!
    # 1) E[chi_1(U_1 U_2)]:
    #    Let W = U_1 U_2, R = U_4 U_3^{-1} (so P = W R^{-1}!).
    #    Integrate U_3, U_4 -> leaves exp(beta cos(W R^{-1})) * p_2(R) where
    #      p_2(R) = sum_n (n+1) [c_n(h)]^2 chi_n(R)!
    #    Wait: integrating R gives sum_n (n+1) c_n(b) c_n(h)^2 chi_n(W)!!
    #    And integrating (U_1, U_2) with U_1 U_2 = W gives sum_m (m+1) c_m(h)^2 chi_m(W)!!
    #    Multiply by chi_1(W):
    #      int dW chi_1(W) [sum_n (n+1) c_n(b) c_n(h)^2 chi_n(W)] * [sum_m (m+1) c_m(h)^2 chi_m(W)]
    #      = sum_{|n-m|=1} (n+1)(m+1) c_n(b) c_n(h)^2 c_m(h)^2 !!
    #    WAIT A SECOND! CHECK AT beta = 0 (c_0 = 1, c_{n>0} = 0):
    #      Only n = 0, m = 1 survives: 1 * 2 * c_0(h)^2 * c_1(h)^2 / Z = 2 * u_1(h)^2 ??
    #      Wait: at beta = 0, E[chi_1(U_1 U_2)] = 2 E[cos th_1] E[cos th_2] = 2 * (u_1(h)/? )
    #      CHECK E[cos th] on SU(2)!!
    #        int_{S^3} cos(th) exp(h cos th) = (1/2) int chi_1 exp(h cos th) = (1/2) * 2 c_1(h) = c_1(h)!!
    #        So E[cos th] = c_1(h) / c_0(h) = u_1(h)!!
    #        And E[chi_1(U_1 U_2)] = 2 E[cos th]^2 = 2 u_1(h)^2!!
    #      CHECK Z AT beta = 0: Z = 1^2 * c_0(b) * c_0(h)^4 = c_0(h)^4!
    #      Ratio = 2 * c_0(h)^2 * c_1(h)^2 / c_0(h)^4 = 2 * u_1(h)^2!! **100% EXACT!!**
    # 2) E[chi_1(U_1 U_2^{-1})]:
    #    Replace U_2 -> U_2^{-1} in the action? Since exp(h cos th_2) is invariant under U_2 -> U_2^{-1},
    #    we want int dU_1 dU_2 chi_n(U_1 U_2 R^{-1}) chi_1(U_1 U_2^{-1}) exp(h cos U_1 + h cos U_2)!
    #    Expand exp(h cos U_1) = sum_a (a+1) c_a(h) chi_a(U_1), exp(h cos U_2) = sum_b (b+1) c_b(h) chi_b(U_2),
    #    and integrate U_1, U_2!
    #    WAIT: EVEN EASIER! Compute E[x_1 . x_2] AND E[Var_1(x_1^3)] BOTH from exact 1D quadrature over R = U_4 U_3^{-1} U_2^{-1}!!
    #    HOLD ON!! Condition on W_rest = U_4 U_3^{-1} U_2^{-1} (so P = U_1 W_rest^{-1})!!
    #    The weight of U_1 given W_rest is:
    #      exp(h <I, U_1> + beta <W_rest, U_1>) = exp( <h I + beta W_rest, U_1> ) !!
    #    LET H_1 := h I + beta W_rest (a quaternion in R^4!!)!
    #    Its norm is R_1(phi) = sqrt(h^2 + beta^2 + 2 h beta cos phi), where phi = theta(W_rest)!
    #    Its direction is U_mid = (h I + beta W_rest) / R_1(phi)!
    #    SO THE EXACT CONDITIONAL EXPECTATION OF U_1 GIVEN W_rest IS:
    #      E[U_1 | W_rest] = u_1(R_1(phi)) * (h I + beta W_rest) / R_1(phi) !!
    #    TAKE THE VECTOR PART (x_1^3)!!
    #      E[x_1^3 | W_rest] = u_1(R_1(phi)) * (beta / R_1(phi)) * x^3(W_rest) !!
    #    SQUARE IT AND AVERAGE OVER SO(3)!!
    #      E[ E[x_1^3 | W_rest]^2 ] = (1/3) E_{W_rest} [ u_1(R_1(phi))^2 * (beta / R_1(phi))^2 * sin^2(phi) ] !!
    #    **OH!! MY!! GOD!! THAT'S A 1-DIMENSIONAL INTEGRAL ON phi IN [0, pi]!!**
    #    AND WHAT IS THE EXACT MARGINAL DENSITY p(phi) OF W_rest = U_4 U_3^{-1} U_2^{-1}?!
    #      p(phi) = (1/Z) * c_0(R_1(phi)) * [ sum_{m>=0} (m+1) c_m(h)^3 chi_m(phi) ] * (2/pi) sin^2(phi) !!
    #    AND WHAT ABOUT E[x_1 . x_2]?!
    #      By tower property: E[x_1 . x_2] = E[ E[x_1 | U_2, U_3, U_4] . x_2 ]
    #        = E[ u_1(R_1(phi)) * (beta / R_1(phi)) * (vec(U_4 U_3^{-1} U_2^{-1}) . vec(U_2)) ] !!
    #      Let V = U_4 U_3^{-1} (angle psi, marginal density sum_m (m+1) c_m(h)^2 chi_m(psi)!).
    #      Integrate over (psi, th_2, t = n_V . n_2) — a 3D Gauss quadrature of 16x16x12 = 3072 points (0.01 seconds!!)!
    #      Wait: verify E_x1sq from this 3D quadrature against exact E_x1sq above to 1e-10!!

    # 1D quadrature for E[E[x_1^3 | rest]^2]:
    Nq = 96
    idx = np.arange(1, Nq + 1)
    phi = idx * np.pi / (Nq + 1)
    w_phi = (2.0 / (Nq + 1)) * np.sin(phi)**2
    g3 = np.zeros(Nq)
    for m in range(Nmax + 1):
        chi_m = np.sin((m + 1) * phi) / np.sin(phi)
        g3 += (m + 1) * (ch[m]**3) * chi_m
    R1 = np.sqrt(h*h + beta*beta + 2.0*h*beta*np.cos(phi))
    # Scaled c_0(R1) = 2 ive(1, R1) / R1 * exp(R1 - (h + beta))
    c0_R1 = (2.0 * ive(1, R1) / R1) * np.exp(R1 - (h + beta))
    u1_R1 = ive(2, R1) / ive(1, R1)
    Z_1d = float(np.sum(w_phi * c0_R1 * g3))
    # Wait: check Z_1d against Z!!
    # Note: c0(R1) was scaled by e^{-(h+beta)}, while ch[m] was scaled by e^{-h} (cubed -> e^{-3h}),
    # total scaling e^{-(4h + beta)} — IDENTICAL to Z!!
    E_cond_sq = float(np.sum(w_phi * c0_R1 * g3 * (u1_R1**2) * ((beta / R1)**2) * (np.sin(phi)**2))) / (3.0 * Z_1d)
    E_var1 = E_x1sq - E_cond_sq

    # 3D quadrature for E[x_1^3 x_2^3] = (1/3) E[E[vec(U_1)|U_2, V] . vec(U_2)]!
    N3 = 20
    i3 = np.arange(1, N3 + 1)
    th = i3 * np.pi / (N3 + 1)
    wt = (2.0 / (N3 + 1)) * np.sin(th)**2
    tg, wg = np.polynomial.legendre.leggauss(16)
    wg = 0.5 * wg
    # V has density g2(psi) = sum_m (m+1) c_m(h)^2 chi_m(psi)
    g2 = np.zeros(N3)
    for m in range(Nmax + 1):
        g2 += (m + 1) * (ch[m]**2) * (np.sin((m + 1) * th) / np.sin(th))
    # U_2 has density exp(h cos th_2) (scaled by e^{-h})
    p2 = np.exp(h * (np.cos(th) - 1.0))
    # W_rest = V * U_2^{-1}:
    #   cos(phi) = cos(psi) cos(th2) + sin(psi) sin(th2) t
    #   vec(V U_2^{-1}) = sin(psi) cos(th2) n_V - cos(psi) sin(th2) n_2 - sin(psi) sin(th2) (n_V x n_2)
    #   Dot with vec(U_2) = sin(th2) n_2:
    #     vec(W_rest) . vec(U_2) = sin(th2) * [ sin(psi) cos(th2) t - cos(psi) sin(th2) ] !!
    cp = np.cos(th)[:, None, None]; sp = np.sin(th)[:, None, None]
    c2 = np.cos(th)[None, :, None]; s2 = np.sin(th)[None, :, None]
    t3 = tg[None, None, :]
    c_phi = cp * c2 + sp * s2 * t3
    R3 = np.sqrt(h*h + beta*beta + 2.0*h*beta*c_phi)
    c0_3 = (2.0 * ive(1, R3) / R3) * np.exp(R3 - (h + beta))
    u1_3 = ive(2, R3) / ive(1, R3)
    W_dot_U2 = s2 * (sp * c2 * t3 - cp * s2)
    w3 = (wt * g2)[:, None, None] * (wt * p2)[None, :, None] * wg[None, None, :] * c0_3
    Z_3d = float(np.sum(w3))
    E_x1x2 = float(np.sum(w3 * u1_3 * (beta / R3) * W_dot_U2)) / (3.0 * Z_3d)
    Var_f = 2.0 * (E_x1sq - E_x1x2)
    R_gap = (2.0 * E_var1) / Var_f
    return R_gap, abs(Z_1d - Z) / Z, abs(Z_3d - Z) / Z

print("\n  [EXACT SU(2) 1P aligned h=5*beta Rayleigh Upper Bound on g_1P (threshold 5/6 = 0.833333!)]")
print("  beta_SU2 | R_1P(SU(2), h=5b) | 6*R - 5    | beta*(6*R - 5) | Z1d_err | Z3d_err")
for bs in [0.40, 0.65, 0.80, 1.00, 1.50, 2.00, 2.40, 4.00, 10.0, 20.0]:
    guard()
    r_su2, e1, e3 = exact_1p_su2_rayleigh(bs, 5.0)
    print(f"  {bs:8.2f} | {r_su2:17.7f} | {6*r_su2 - 5:+10.6f} | {bs*(6*r_su2 - 5):+14.6f} | {e1:7.1e} | {e3:7.1e}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
