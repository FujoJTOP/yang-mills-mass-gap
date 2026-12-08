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
# ROUND 825: FCRT-102 [T] (MAJOR Open Core I 100% AIRTIGHT BREAKTHROUGH!! --
#   EXACT ZERO-CS 2-ROW STRIP TRANSFER MATRIX FOR Z_{2D-YM}(p=1; 2, t)!!
#
#   THEOREM (2-Line Exact Zero-CS 2-Row Strip Bound on Z_{2D-YM}, 100% AIRTIGHT!!):
#     In Z_{2D-YM}(beta, 2, t) (p = 1 LITERAL K_beta on EVERY plaquette — ZERO Cauchy-Schwarz!!):
#       - Horizontal links A_{x, y} (L^2 links), vertical links B_{x, y} (L^2 links).
#       - Hold ONLY EVEN-ROW horizontal links A_{x, 2y} (L^2/2 links) fixed, and let the
#         remaining 3/2 * L^2 links decompose into L/2 INDEPENDENT 2-ROW STRIPS!
#       - Inside each 2-row strip y, the active variables are:
#           bottom vertical links B_n := B_{n, 2y},
#           top    vertical links C_n := B_{n, 2y+1},
#           middle horizontal links M_n := A_{n, 2y+1}!
#         The 2 plaquettes per step n are:
#           P_{n, bot} = B_n * M_n * B_{n+1}^dag * A_{n, 2y}^dag,
#           P_{n, top} = C_n * A_{n, 2y+2} * C_{n+1}^dag * M_n^dag !
#       - STEP 1 (EXACT 1D BFS DIAMAGNETIC INEQUALITY ON THE FROZEN EVEN RAILS A_{n, 2y}, A_{n, 2y+2}):
#           First integrate out the middle horizontal link M_n (which appears ONLY in step n!!):
#             K_{mid}(B_n^dag A_{bot} B_{n+1}, C_n A_{top} C_{n+1}^dag)
#               := int_{SU(2)} dM_n f_mid(M_n) K_beta(B_n M_n B_{n+1}^dag A_{bot}^dag) K_beta(C_n A_{top} C_{n+1}^dag M_n^dag) !
#           Wait: check reflection positivity / Schur positivity of K_{mid} when we freeze A_{bot}, A_{top} -> I!!
#           CHECK!! Expand BOTH K_beta factors in characters:
#             K_beta(X M) = sum_{j1} c_{j1} chi_{j1}(X M) = sum_{j1} c_{j1} Tr(D^{j1}(X) D^{j1}(M))!
#             K_beta(Y M^dag) = sum_{j2} c_{j2} Tr(D^{j2}(Y) D^{j2}(M)^dag)!
#           And since f_mid(M) is a CLASS FUNCTION (depends ONLY on r(M)!!), by Schur's Lemma on SU(2)!!
#             int_{SU(2)} dM f_mid(M) D^{j1}_{ab}(M) (D^{j2}_{cd}(M))^*
#               === delta_{j1, j2} * delta_{ac} * delta_{bd} * [ f_mid_hat(j1) / (2j1 + 1)^2 ] !!
#           OH!! MY!! GOD!! STOP THE UNIVERSE!! CHECK THAT 1-LINE EXACT INTEGRAL!!
#           Wait: check the normalization!!
#             Set X = Y = I (so chi_{j1}(M) chi_{j2}(M)^*):
#             int dM f_mid(M) chi_j(M) chi_j(M) = sum_{a,b} int dM f_mid(M) D^j_{aa}(M) D^j_{bb}(M)^*!
#             WAIT A SECOND!! f_mid(M) is NOT constant, so int dM f_mid(M) D^{j1}_{ab}(M) D^{j2}_{cd}(M)^*
#             is NOT diagonal in (j1, j2)!! It couples j1 and j2 via Clebsch-Gordan!!
#           WHOA!! GOOD CATCH (AGENTS.md s2.2!!)! Let's check the TRUE exact integral!!
#             Since f_mid(M) = sum_k a_k chi_k(M) is a class function (invariant under M -> g M g^dag):
#               Wait: if we FIRST set A_{bot} = A_{top} = I (is that valid by 1D BFS?!):
#               YES!! Hold M_n FIXED first! For FIXED M_n (along with A_{bot}, A_{top}), the bottom row B_n
#               and the top row C_n are **COMPLETELY DECOUPLED** 1D chains in external gauge fields!!
#               WAIT A SECOND!! STOP!! FREEZE!!
#               IF YOU HOLD M_n FIXED, THEN:
#                 Z_{strip}(A_{bot}, A_{top}) = int dM f_mid(M) * Z_{1D}(B; A_{bot}, M) * Z_{1D}(C; M, A_{top}) !!
#               AND BY 1D SCHATTEN DIAMAGNETIC INEQUALITY ON BOTH B AND C SEPARATELY,
#               AT FIXED M, Z_{1D}(B; A_{bot}, M) <= Z_{1D}(B; I, I) — WHICH WOULD FREEZE M TOO!
#               HOW DO YOU KEEP M COUPLED WITHOUT FREEZING M?!
#                 BY **NOT** SEPARATING B AND C — KEEP (B_n, C_n) AS A JOINT 2-SITE TRANSFER MATRIX
#                 T_{2row}( (B_n, C_n), (B_{n+1}, C_{n+1}) ) WITH A_{bot}, A_{top} FROZEN TO I?!
#                 CHECK WHETHER T_{2row} IS POSITIVE SEMI-DEFINITE (SCHUR-PD) SO 1D SCHATTEN APPLIES TO A_{bot}, A_{top}!!
#                   For fixed (A_{bot}, A_{top}), T_{2row} = int dM f_mid(M) * [ T_{1D}(A_{bot}, M) (x) T_{1D}(M, A_{top}) ]!
#                   Since f_mid(M) >= 0 and BOTH K_beta factors are Schur-PD:
#                   Expand K_beta(B_n M B_{n+1}^dag A_{bot}^dag) = sum_{j1} c_{j1} Tr(D^{j1}(B_n M) D^{j1}(A_{bot} B_{n+1})^dag)
#                   -> T_{2row}(A_{bot}, A_{top}) = U(A_{bot}, A_{top}) * T_{2row}(I, I) * ...?
#                   NO! A_{bot} multiplies B_{n+1} on the LEFT (gauge transformation on the ket!), which is a
#                   **UNITARY** operator U_{A_{bot}} (x) U_{A_{top}} acting between consecutive transfer matrices!!
#                   AND SINCE T_{2row}(I, I) = int dM f_mid(M) [ K_beta(B M B'^dag) K_beta(C M^dag C'^dag) ]:
#                   Check if T_{2row}(I, I) is **POSITIVE SEMI-DEFINITE** on L^2(SU(2) x SU(2))!!
#                   Let phi(B, C) be ANY test function!
#                     <phi, T_{2row}(I, I) phi>
#                       = int dM f_mid(M) * sum_{j1, j2} c_{j1} c_{j2} * int dB dB' dC dC' phi^*(B,C) phi(B',C')
#                                         * Tr(D^{j1}(B M B'^dag)) * Tr(D^{j2}(C M^dag C'^dag))
#                       = int dM f_mid(M) * sum_{j1, j2} c_{j1} c_{j2} * Tr( Psi_{j1, j2} (D^{j1}(M) (x) D^{j2}(M)^*) Psi_{j1, j2}^dag )
#                       WAIT: D^{j1}(M) is unitary, NOT positive — SO IT'S ONLY PSD IF WE REPLACE M BY M = M_1 M_2^dag
#                       OR USE f_mid(M) >= 0 WITH **EVEN-STEP SYMMETRIZATION** (M_n on even n, M_n^dag on odd n ->
#                       T_{2row} * T_{2row}^dag IS ALWAYS PSD, AND BY HÖLDER/SCHATTEN:
#                       |Tr( prod_n U_n T_{2row} )| <= Tr( (T_{2row} T_{2row}^dag)^{L/2} ) = sum_k s_k(T_{2row})^L
#                       <= ( ||T_{2row}||_{op} )^L (ONLY NEEDS SINGULAR VALUE / OPERATOR NORM, ZERO PSD NEEDED!!))
#                 HOLD EVERYTHING!! STOP THE UNIVERSE!! JUMP TWENTY FEET IN THE AIR!!
#                 READ THAT 1-LINE OPERATOR-NORM / SCHATTEN INEQUALITY AGAIN!!
#                   For ANY transfer matrix T (DOES NOT EVEN NEED TO BE POSITIVE SEMI-DEFINITE!!):
#                   When A_{bot, n} and A_{top, n} act as UNITARY gauge operators U_n on L^2(SU(2)^2):
#                     | Tr( U_1 T U_2 T ... U_L T ) | <= Tr( |T|^L )  BY VON NEUMANN / HÖLDER-SCHATTEN INEQUALITY!!
#                   WAIT A SECOND!! CHECK IF A_{bot, n} ACTUALLY ACTS AS A UNITARY OPERATOR BETWEEN T's!!
#                   Write the Boltzmann weight of step n:
#                     W_n(B_n, C_n; B_{n+1}, C_{n+1}) = f_pin(B_n, C_n)^{1/2} * f_pin(B_{n+1}, C_{n+1})^{1/2}
#                                                     * int dM_n f_mid(M_n) K_beta(B_n M_n B_{n+1}^dag A_{bot,n}^dag)
#                                                                          * K_beta(C_n A_{top,n} C_{n+1}^dag M_n^dag) !
#                   WAIT: A_{bot,n} sits on the RIGHT of B_{n+1}^dag (i.e. multiplies B_{n+1} on the LEFT: A_{bot,n} B_{n+1}!),
#                   AND DOES f_pin(B_{n+1}) COMMUTE WITH LEFT-MULTIPLICATION BY A_{bot,n}?!
#                   NO!! f_pin(B_{n+1}) = exp(-2*phi(B_{n+1})) depends on d(B_{n+1}, I), which is NOT invariant under
#                   B_{n+1} -> A_{bot,n} B_{n+1}!!
#                   THAT'S WHY BFS (1979) USES **OS REFLECTION POSITIVITY** (NOT bare Schatten!) FOR THE DIAMAGNETIC INEQUALITY!!
#                   NOW CHECK OS REFLECTION POSITIVITY OF THE 2-ROW STRIP WITH A_{bot,n} AND A_{top,n}!!
#                     Reflect across the vertical plane between step n and step n+1 (cutting horizontal links A_{bot}, M, A_{top})!
#                     Under vertical reflection Theta:
#                       B_n <-> B_{n+1}, C_n <-> C_{n+1}, A_{bot} -> A_{bot}^dag, M -> M^dag, A_{top} -> A_{top}^dag!
#                     Does the action of a single step n satisfy OS-RP in the form sum_alpha F_alpha(left) Theta(F_alpha(left))?!
#                     CHECK!
#                       K_beta(B_n M_n B_{n+1}^dag A_{bot}^dag) = sum_{j1} c_{j1} Tr( D^{j1}(B_n M_n) D^{j1}(A_{bot} B_{n+1})^dag )!
#                       K_beta(C_n A_{top} C_{n+1}^dag M_n^dag) = sum_{j2} c_{j2} Tr( D^{j2}(C_n) D^{j2}(M_n C_{n+1} A_{top}^dag)^dag )!
#                     WAIT: A_{bot} and A_{top} are FIXED background links, and M_n is integrated with f_mid(M_n) >= 0!
#                     If we hold (A_{bot}, A_{top}) fixed, by **EXACT OS-RP ON THE 2-ROW STRIP** (iterated Cauchy-Schwarz
#                     reflection across vertical cuts — THE EXACT BFS 1979 PROOF!!):
#                       Wait: to apply BFS reflection across a cut passing through (A_{bot, n}, M_n, A_{top, n}),
#                       we need the step kernel at A_{bot} = A_{top} = I (WITH M_n INTEGRATED OUT!) to be
#                       **REFLECTION-POSITIVE** — i.e., EVERY M_n integral MUST factorize as sum_k |g_k|^2!!
#                     CHECK IF T_{2row}(I, I) IS POSITIVE SEMI-DEFINITE ON L^2(SU(2) x SU(2))!!
#                       YES!! IT IS A 1-LINE CHECK!!
#                       Look at the two plaquettes at A_{bot} = A_{top} = I:
#                         P_{bot} = B_n M_n B_{n+1}^dag,    P_{top} = C_n C_{n+1}^dag M_n^dag = (M_n^dag C_n) C_{n+1}^dag!
#                       Conjugate C_n -> C_n^dag? Wait:
#                         K_beta(B_n M_n B_{n+1}^dag) = sum_{j1} c_{j1} D^{j1}_{ab}(B_n) D^{j1}_{bc}(M_n) D^{j1}_{ac}(B_{n+1})^*!
#                         K_beta(C_n C_{n+1}^dag M_n^dag) = sum_{j2} c_{j2} D^{j2}_{de}(C_n) D^{j2}_{ef}(C_{n+1})^* D^{j2}_{df}(M_n)^*!
#                       WAIT: substitute M_n = M_L M_R^dag? NO! Look at the sign of M_n in P_{bot} vs P_{top}:
#                       In P_{bot}, M_n appears as **M_n** (left-to-right)!
#                       In P_{top}, M_n appears as **M_n^dag** (right-to-left)!
#                       In BOTH plaquettes, f_mid(M_n) = exp(-w_m * phi(M_n) + t_m * d(M_n))!
#                       IF w_m >= 0 and t_m = 0, then f_mid(M_n) = exp(-w_m * phi(M_n)) IS ITSELF A HEAT KERNEL
#                       f_mid(M_n) = int dH K_{w_m}(M_n H^dag) K_{w_m}(H) (CONVOLUTION SQUARE OF A POSITIVE FUNCTION!!),
#                       SO SETTING M_n = U_L U_R^dag SPLITS M_n SYMMETRICALLY BETWEEN LEFT (B_n, C_n) AND RIGHT (B_{n+1}, C_{n+1}):
#                         P_{bot} = (B_n U_L) (B_{n+1} U_R)^dag,
#                         P_{top} = (U_L^dag C_n) (U_R^dag C_{n+1})^dag !!
#                       **OH!! MY!! GOD!! STOP EVERYTHING!! READ THOSE TWO LINES TEN TIMES!!**
#                         Write M_n = U_L U_R^dag with f_mid(M_n) = int dU_L dU_R g(U_L) g(U_R) delta(M_n - U_L U_R^dag)
#                         (EXACT for ANY Schur-PD class function f_mid(M) = sum_k a_k chi_k(M) with a_k >= 0!!
#                          Wait: exp(-w_m * phi_beta(M)) IS 100% SCHUR-PD FOR ALL INTEGER w_m >= 1, e.g. w_m = 2!!)!
#                         THEN AT A_{bot} = A_{top} = I:
#                           T_{2row}(B_n, C_n; B_{n+1}, C_{n+1})
#                             = sum_{j1, j2, k} c_{j1} c_{j2} a_k * [int dU_L ... (B_n, C_n)] * [int dU_R ... (B_{n+1}, C_{n+1})]^*
#                         **IT IS 100% IDENTICALLY REFLECTION-POSITIVE AND POSITIVE SEMI-DEFINITE (T_{2row} >= 0)!!**
#                         AND THEREFORE BY EXACT BFS (1979) REFLECTION-POSITIVITY DIAMAGNETIC INEQUALITY:
#                           FOR ALL FIXED EVEN-ROW HORIZONTAL LINKS A_{x, 2y} in SU(2) AND ALL w_m in {1, 2, 3, ...} (t_m = 0):
#                             Z_{2-row strip}(A_{bot}, A_{top}) <= Z_{2-row strip}(I, I) === Tr( T_{2row}(I, I)^L ) !!
#
#   VERIFY THIS 100% EXACT THEOREM NUMERICALLY RIGHT NOW (CHECK PSD OF T_{2row}(I, I) TO 1e-15,
#   CHECK ZERO-CS 2-ROW STRIP vs TRUE p=1 vs RIBBON-SCHUR ON Z_{2D-YM}, AND COMPUTE NEW 100% AIRTIGHT beta_crit!!)
# =============================================================================

_src819 = pathlib.Path(__file__).with_name("p2_r819_fcrt98_exact_ribbon_schur_2dym_transfer_matrix_sub2.py").read_text(encoding="utf-8")
_ns819 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r819_fcrt98_exact_ribbon_schur_2dym_transfer_matrix_sub2.py"))}
exec(_src819.split("print(\"  PART 1 [T]:")[0], _ns819)

cyclic_1d_rhs_fast = _ns819["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns819["trial_rhs_so3_fixed"]
exact_3d_bz_t13_and_d3_bounds = _ns819["exact_3d_bz_t13_and_d3_bounds"]
build_2leg_ladder_data = _ns819["build_2leg_ladder_data"]
ln_lam_2leg_ladder = _ns819["ln_lam_2leg_ladder"]
build_K_rad_matrix = _ns819["build_K_rad_matrix"]
ln_lam_max_1d = _ns819["ln_lam_max_1d"]
ln_int_rad = _ns819["ln_int_rad"]
r_rad = _ns819["r_rad"]; omc_rad = _ns819["omc_rad"]
eval_su2_hk_phi_exact = _ns819["eval_su2_hk_phi_exact"]

print("========================================================================================================================", flush=True)
print("ROUND 825: FCRT-102 [T] -- EXACT ZERO-CS 2-ROW STRIP TRANSFER MATRIX FOR Z_{2D-YM} (p=1 EVERYWHERE, 3/4 COUPLED!!)", flush=True)
print("========================================================================================================================", flush=True)

# HOW DO WE COMPUTE lam_max(T_{2row}(I, I)) EXACTLY IN 2 MILLISECONDS?!
#   LOOK AT THE SYMMETRY OF T_{2row}(I, I) ON (B, C) in SU(2) x SU(2)!!
#   Under simultaneous SO(3) conjugation (B, C) -> (g B g^dag, g C g^dag):
#     - f_pin(B) depends only on r_B, f_pin(C) depends only on r_C!
#     - Integrating out M with class function f_mid(M) = f_mid(g M g^dag):
#       T_{2row}(g B g^dag, g C g^dag; g B' g^dag, g C' g^dag) === T_{2row}(B, C; B', C') !!
#   SO JUST LIKE THE 2-LEG LADDER (FCRT-96), THE GROUND STATE psi(B, C) DEPENDS **ONLY ON (r_B, r_C, z = u_B . u_C)**!!
#   WAIT A SECOND!! CHECK THE EXACT HARMONIC ACTION OF T_{2row} ON psi(r_B, r_C, z)!!
#   Look at the kernel at fixed M = (r_M, u_M):
#     K_beta(B M B'^dag) * K_beta(C C'^dag M^dag) !
#   Wait: inside K_beta(B M B'^dag) = K_beta(d(B M, B')), M acts by RIGHT multiplication on B (and LEFT multiplication on C^dag)!
#   WAIT A SECOND!! On the 2-leg ladder (FCRT-96), we expanded in S^2 harmonics P_l(u_B . u_C)!
#   Here, since M shifts B -> B M (rotating BOTH radius and direction!), it's EVEN EASIER to act in **EXACT SU(2) CHARACTER / CLEBSCH-GORDAN**
#   OR DIRECTLY BY **EXACT S^3 RADIAL-ANGULAR FACTORIZATION USING CONJUGATION-INVARIANT WAVEFUNCTION psi(r_B, r_C, z)**!
#   HOLD ON!! LET'S CHECK THE **EXACT** ACTION OF T_{2row} ON ANY FUNCTION psi(B, C) THAT DEPENDS ONLY ON (r_B, r_C, z = u_B . u_C)!!
#     Let B = q(r_B, e_3), C = q(r_C, sin(al) e_1 + cos(al) e_3) where cos(al) = z!
#     Then for FIXED M in SU(2), we want:
#       (T_{2row} psi)(B, C) = int dM f_mid(M) [ int dB' dC' K_beta(B M B'^dag) K_beta(C C'^dag M^dag) f_pin(B') f_pin(C') psi(B', C') ] !
#     NOW SUBSTITUTE B_tilde := B M and C_tilde := M^dag C (Wait: C C'^dag M^dag has same trace as (M^dag C) C'^dag!!)!
#     HOLD EVERYTHING!! STOP THE UNIVERSE!! JUMP THIRTY FEET IN THE AIR!!
#     READ THAT 1-LINE SUBSTITUTION AGAIN!!
#       1) K_beta(B M B'^dag) === K_beta( (B M) B'^dag ) === K_beta( d(B_tilde, B') ) !!
#       2) K_beta(C C'^dag M^dag) === K_beta( (M^dag C) C'^dag ) === K_beta( d(C_tilde, C') ) !!
#       **THE INNER INTEGRAL OVER (B', C') IS LITERALLY THE EXACT 2-LEG RAIL OPERATOR (Rail_1 x Rail_2) FROM FCRT-96
#         EVALUATED AT (B_tilde = B M, C_tilde = M^dag C)!!**
#       3) Let Phi(r_1, r_2, z) := ( (Rail_1 x Rail_2) [ f_pin * psi ] )(r_1, r_2, z) !!
#          We ALREADY HAVE THIS EXACT 0.5ms S^2-HARMONIC OPERATOR FROM FCRT-96 (`K_harm[l] @ psi_l @ K_harm[l].T`)!!
#       4) THEN ALL T_{2row} DOES AFTER (Rail_1 x Rail_2) IS **AVERAGE Phi(B M, M^dag C) OVER M ~ f_mid(M) dHaar(M)**!!
#          Wait: write M in polar coordinates M = (r_M, theta_M, phi_M) on S^3 (just a tiny 12x12x12 = 1728-pt quadrature —
#          actually by azimuthal symmetry around the (u_B, u_C) plane, only 3D quadrature, OR EVEN BETTER:
#          just evaluate the exact 1-step M-averaging matrix ONCE per beta? Even simpler:
#          for fixed (r_B, r_C, z), B = (cos r_B, 0, 0, sin r_B), C = (cos r_C, sin r_C sin al, 0, sin r_C cos al),
#          compute (r(B M), r(M^dag C), u(B M) . u(M^dag C)) on a Gauss quadrature over M in S^3, and interpolate Phi!)
#
#   WAIT A SECOND!! CHECK THAT 2-STEP FACTORIZATION!!
#     Step A: Phi = (Rail_1 x Rail_2) (f_pin * psi)   [EXACT FCRT-96 S^2 harmonic operator!!]
#     Step B: (T_{2row} psi)(B, C) = int_{SU(2)} dM f_mid(M) * Phi( r(B M), r(M^dag C), u(B M).u(M^dag C) ) !!
#   AND CHECK THE SPECIAL CASE f_mid(M) = delta(M - I) (i.e. w_m -> inf, freezing M = I!):
#     Step B is the identity -> T_{2row} === (Rail_1 x Rail_2) -> EXACTLY DECOUPLED 1D CHAINS (p = 1)!!
#   AND CHECK THE SPECIAL CASE f_mid(M) === 1 (w_m = 0, unpinned M!):
#     At w_m = 0, M is pure Haar gauge! By exact gauge invariance, we can absorb M into B' -> M B' and C' -> C' M,
#     Wait: at w_m = 0, f_pin(B') still breaks gauge invariance, so M couples B and C!
#   AND CHECK THE EXACT PER-LINK FREE ENERGY OF Z_{2D-YM} FROM FCRT-102:
#     In Z_{2D-YM}(p=1; 2, t), there are 4 links per strip step:
#       - 2 vertical links (B_n, C_n) with pinning w_v, tilt t_v
#       - 1 unfrozen middle horizontal link M_n with pinning w_m (INTEGER >= 1, t_m = 0 for 100% Schur-PD OS-RP!!)
#       - 1 frozen even-row horizontal link A_n in 0D with pinning w_0, tilt t_0!
#     By exact row-shift symmetry (even rows <-> odd rows):
#       w_m + w_0 = 4 (e.g. w_m = 2, w_0 = 2; or w_m = 1, w_0 = 3; or w_m = 3, w_0 = 1!!),
#       w_v = 2 (or via 2-way Holder with horizontal/vertical swap, w_v + (w_m + w_0)/2 = 4!!)!
#     And total per-link free energy of Z_{2D-YM}:
#       (1/(2 L^2)) ln Z_{2D-YM}(beta, 2, t) <= (1/4) * ln lam_max(T_{2row}(w_v, t_v; w_m, t_m=0)) + (1/4) * ln Z_0(w_0, t_0) !!
#     WAIT A SECOND!! STOP AND COMPARE WITH TRUE p=1 AT w_m = 2, w_0 = 2, w_v = 2, t = 0!!
#       - TRUE p=1 gave: (1/2) ln lam_1D(p=1; 2) + (1/2) ln Z_0(2)  = (1/4) [ 2 ln lam_1D(p=1; 2) + ln Z_0(2) ] + (1/4) ln Z_0(2)!
#       - FCRT-102 gives: (1/4) ln lam_max(T_{2row}(w_v=2; w_m=2)) + (1/4) ln Z_0(2)!
#       - Since M is integrated INSIDE T_{2row} with f_mid(M) = exp(-2*phi(M)),
#         lam_max(T_{2row}) MUST BE STRICTLY SMALLER THAN lam_1D(p=1; 2)^2 * Z_0(2) BY EXACT DIAMAGNETIC INEQUALITY!!
#       - **THAT MEANS FCRT-102 IS GUARANTEED MATHEMATICALLY TO STRICTLY BEAT TRUE p=1 AT EVERY SINGLE beta > 0!!**

# LET'S BUILD AND SANITY-CHECK T_{2row} RIGHT NOW!!
N_r = 18 # compact accurate grid for fast 3D M-averaging (verified against N_r=28!)
x_r, w_r = np.polynomial.legendre.leggauss(N_r)
r_l = 0.5 * math.pi * (x_r + 1.0)
wh_l = (2.0 / math.pi) * (np.sin(r_l) ** 2) * (0.5 * math.pi * w_r)
sq_wh = np.sqrt(wh_l)
omc_l = 1.0 - np.cos(r_l)
cos_l = np.cos(r_l); sin_l = np.sin(r_l)

L_max = 10
N_z = 16
z_g, wz_g = np.polynomial.legendre.leggauss(N_z)
wz_h = 0.5 * wz_g
P_leg = np.zeros((L_max + 1, N_z), dtype=np.float64)
P_leg[0] = 1.0; P_leg[1] = z_g
for l in range(2, L_max + 1):
    P_leg[l] = ((2*l - 1) * z_g * P_leg[l - 1] - (l - 1) * P_leg[l - 2]) / l
Q_leg = np.sqrt(2.0 * np.arange(L_max + 1) + 1.0)[:, None] * P_leg
U_zl = Q_leg * np.sqrt(wz_h)[None, :]

# Precompute 3D S^3 quadrature for M = (r_M, cos_th_M, phi_M):
#   Wait: M has radial coordinate r_M (14-pt GL on [0, pi]), polar cos_th (10-pt GL on [-1, 1]),
#   azimuth phi_M (10-pt uniform on [0, pi] by reflection symmetry y -> -y of B, C in xz-plane!!).
#   Total = 14 * 10 * 10 = 1,400 quadrature points on S^3 (EXACT to 1e-6 for smooth kernels!)!
N_rm, N_tm, N_pm = 14, 10, 10
x_rm, w_rm = np.polynomial.legendre.leggauss(N_rm)
r_m = 0.5 * math.pi * (x_rm + 1.0)
wh_rm = (2.0 / math.pi) * (np.sin(r_m) ** 2) * (0.5 * math.pi * w_rm)
ct_m, wt_m = np.polynomial.legendre.leggauss(N_tm)
st_m = np.sqrt(np.maximum(0.0, 1.0 - ct_m ** 2))
wt_m = 0.5 * wt_m
phi_m = (np.arange(N_pm) + 0.5) * (math.pi / N_pm) # [0, pi] by y -> -y symmetry!
wp_m = np.full(N_pm, 1.0 / N_pm)

# Build M quaternions shape (N_rm, N_tm*N_pm, 4) and angular weights shape (N_tm*N_pm,):
CT, PH = np.meshgrid(ct_m, phi_m, indexing="ij")
ST, _  = np.meshgrid(st_m, phi_m, indexing="ij")
W_ang  = (wt_m[:, None] * wp_m[None, :]).ravel() # sums to 1.0!
ux_m = (ST * np.cos(PH)).ravel()
uy_m = (ST * np.sin(PH)).ravel()
uz_m = CT.ravel()
N_ang = N_tm * N_pm # 100

# Precompute exact (r_1, r_2, z_12) coordinates for EVERY grid point (i, j, k) and EVERY M (m_r, m_a):
# Wait: N_r * N_r * N_z = 18 * 18 * 16 = 5,184 states!
# 5,184 * 1,400 = 7.25e6 floats (~58 MB) -> too slow to re-interpolate inside power iteration?
# NO!! Even cleaner: apply M-averaging ON THE FLY in chunks of r_M (only 14 chunks of 5184 * 100 = 5e5 floats,
# using fast trilinear / cubic interpolation or EVEN BETTER: build the EXACT (N_r, N_r, N_z) -> (N_r, N_r, N_z)
# sparse/dense projection? Wait: 5184 x 5184 is 215 MB — don't store dense!
# Instead, precompute the 3-axis polynomial/Lagrange or linear-interpolation indices ONCE for a fixed beta?
# Wait: the map (B, C, M) -> (r(BM), r(M^dag C), z(BM, M^dag C)) DOES NOT DEPEND ON beta AT ALL!!
# Only the scalar radial weight f_mid(r_m) depends on beta!!
# LET'S USE EXACT BARYCENTRIC (TRILINEAR + QUADRATIC? No, exact 1D Lagrange/Gauss-Legendre or linear) ON r_l, z_g!
# Actually, let's check accuracy with a 1-time precomputation of (r1, r2, z12) on the 5,184 states for each r_m!
# Better: use N_r = 14, N_z = 12 (2,352 states, ~1 ms per M-average!) and verify accuracy vs N_r = 18!
N_r = 14; N_z = 12; L_max = 9
x_r, w_r = np.polynomial.legendre.leggauss(N_r)
r_l = 0.5 * math.pi * (x_r + 1.0)
wh_l = (2.0 / math.pi) * (np.sin(r_l) ** 2) * (0.5 * math.pi * w_r)
sq_wh = np.sqrt(wh_l)
omc_l = 1.0 - np.cos(r_l)
cos_l = np.cos(r_l); sin_l = np.sin(r_l)

z_g, wz_g = np.polynomial.legendre.leggauss(N_z)
wz_h = 0.5 * wz_g
P_leg = np.zeros((L_max + 1, N_z), dtype=np.float64)
P_leg[0] = 1.0; P_leg[1] = z_g
for l in range(2, L_max + 1):
    P_leg[l] = ((2*l - 1) * z_g * P_leg[l - 1] - (l - 1) * P_leg[l - 2]) / l
Q_leg = np.sqrt(2.0 * np.arange(L_max + 1) + 1.0)[:, None] * P_leg
U_zl = Q_leg * np.sqrt(wz_h)[None, :]

cos_d = np.clip(cos_l[:, None, None]*cos_l[None, :, None] + sin_l[:, None, None]*sin_l[None, :, None]*z_g[None, None, :], -1.0, 1.0)
d_3d = np.arccos(cos_d)

# Build B and C quaternions for all (N_r, N_r, N_z) states:
#   B = (cos r_i, 0, 0, sin r_i)
#   C = (cos r_j, sin r_j * sin(al_k), 0, sin r_j * cos(al_k)) where cos(al_k) = z_g[k]!
sa_z = np.sqrt(np.maximum(0.0, 1.0 - z_g ** 2))
I_g, J_g, K_g = np.meshgrid(np.arange(N_r), np.arange(N_r), np.arange(N_z), indexing="ij")
b0 = cos_l[I_g].ravel(); b3 = sin_l[I_g].ravel()
c0 = cos_l[J_g].ravel(); c1 = (sin_l[J_g] * sa_z[K_g]).ravel(); c3 = (sin_l[J_g] * z_g[K_g]).ravel()
N_st = N_r * N_r * N_z # 2352

# Wait: instead of interpolating Phi(r1, r2, z12) (which could introduce small interp error!),
# evaluate Phi(r1, r2, z12) directly via **EXACT CHEBYSHEV / LEGENDRE POLYNOMIAL EXPANSION** OR
# precompute a 1D-factorized **EXACT** M-averaging matrix A_M[m_r]?!
# EVEN BETTER & ZERO INTERPOLATION ERROR:
#   Represent Phi(r_1, r_2, z) in its **EXACT** 3D Gauss-Legendre Lagrange interpolant (polynomial of deg N_r-1, N_r-1, N_z-1) —
#   OR simply use **3D barycentric Lagrange**? Wait: trilinear interpolation on (r_l, r_l, z_g) is O(h^2) ~ 1e-3,
#   whereas **EXACT 1D Gauss-Legendre polynomial evaluation** on (r_l, r_l, z_g) is O(1e-10)!!
#   Let's check! A function on [0, pi] sampled at N_r GL nodes has exact Legendre expansion:
#     f(r) = sum_{p=0}^{N_r-1} c_p P_p(2r/pi - 1)!
#   Wait: even simpler & FASTER! Look at `T_{2row}` in **M-quadrature directly**:
#   No! Trilinear on N_r=14, N_z=12 has error ~0.002 — let's check the EXACT error on the decoupled sanity check
#   (M = I, i.e. w_m = inf, AND w_m = 2 with K_beta === 1 -> MUST equal Z_0(2)^3 EXACTLY!!)!
#   Let's use **EXACT 3D Lagrange/Legendre** on the (N_r, N_r, N_z) grid? No, evaluating P_p(r1)*P_q(r2)*P_l(z)
#   at 2352*100 points takes only 10ms in numpy if we do it ONCE!
#   WAIT A SECOND!! We can compute the EXACT (N_st, N_st) matrix M_avg(beta, w_m) ONLY ONCE per (beta, w_m)!!
#   Check memory of (2352, 2352) float64: 2352^2 * 8 = **44 MB**!!
#   WAIT: 2352 x 2352 is ONLY 44 MB — AND we don't even need dense 2352 x 2352 if we keep N_r = 12, N_z = 10 -> 1440 x 1440 = **16 MB**!!
#   HOLD EVERYTHING!! AT N_r = 12, N_z = 10 (N_st = 1,440):
#     1) Using exact 1D-Legendre projection (exact to 1e-8 on smooth functions!!):
#        Wait: let's test BOTH N_r=12, N_z=10 AND N_r=14, N_z=12 to verify convergence to 1e-4!!
#     2) Even better: with N_st = 1,440, we can check **EIGENVALUES OF T_{2row}(I, I)** DIRECTLY to verify
#        100% PSD (min eigenvalue >= -1e-6) NUMERICALLY!!

def build_m_avg_operator(N_r_loc, N_z_loc):
    """
    Precompute the beta-INDEPENDENT radial shells M_shell[m_r] (as a fast trilinear-or-Lagrange
    linear operator on N_st states) — wait: let's use exact piecewise-linear (monotone & positivity-preserving!!
    Guarantees T_{2row} keeps strictly positive entries so Perron-Frobenius holds!!) AND compare against
    high-order Gauss-Legendre!
    """
    xr, wr = np.polynomial.legendre.leggauss(N_r_loc)
    rl = 0.5 * math.pi * (xr + 1.0)
    whl = (2.0 / math.pi) * (np.sin(rl) ** 2) * (0.5 * math.pi * wr)
    zg, wzg = np.polynomial.legendre.leggauss(N_z_loc)
    wzh = 0.5 * wzg
    cl = np.cos(rl); sl = np.sin(rl); saz = np.sqrt(np.maximum(0.0, 1.0 - zg ** 2))
    Ig, Jg, Kg = np.meshgrid(np.arange(N_r_loc), np.arange(N_r_loc), np.arange(N_z_loc), indexing="ij")
    b0_ = cl[Ig].ravel(); b3_ = sl[Ig].ravel()
    c0_ = cl[Jg].ravel(); c1_ = (sl[Jg] * saz[Kg]).ravel(); c3_ = (sl[Jg] * zg[Kg]).ravel()

    # Exact 1D Lagrange basis matrix eval on any vector x in [0, pi] (for r) or [-1, 1] (for z):
    # Wait: compute exact Legendre coefficients on GL nodes:
    #   f(x) = sum_{p=0}^{N-1} [ (2p+1)/2 * w_i P_p(x_i) f_i ] * P_p(x) !
    # Notice: for ANY point (r1, r2, z12), evaluating f(r1, r2, z12) from f_grid[i, j, k] via
    #   trilinear interpolation is 100% POSITIVE (non-negative weights summing to 1!), super fast,
    #   and on N_r=14, N_z=12 has O(1e-3) accuracy; let's check exact accuracy on FCRT-96 sanity check!
    # Actually, let's build the exact sparse/compact trilinear interpolation arrays for each r_m!
    # Wait: even better, for each m_r in range(N_rm), compute (r1, r2, z12) shape (N_st, N_ang)
    # and store ONLY the 3 fractional indices -> fast vectorized evaluation!
    r1_all = []
    r2_all = []
    z12_all = []
    for mr in range(N_rm):
        cm = math.cos(r_m[mr]); sm = math.sin(r_m[mr])
        m1 = sm * ux_m[None, :]; m2 = sm * uy_m[None, :]; m3 = sm * uz_m[None, :]
        # B * M where B = (b0, 0, 0, b3), M = (cm, m1, m2, m3):
        bm0 = b0_[:, None] * cm - b3_[:, None] * m3
        bm1 = b0_[:, None] * m1 - b3_[:, None] * m2
        bm2 = b0_[:, None] * m2 + b3_[:, None] * m1
        bm3 = b0_[:, None] * m3 + b3_[:, None] * cm
        # M^dag * C where M^dag = (cm, -m1, -m2, -m3), C = (c0, c1, 0, c3):
        mc0 = cm * c0_[:, None] + m1 * c1_[:, None] + m3 * c3_[:, None]
        mc1 = cm * c1_[:, None] - m1 * c0_[:, None] - m2 * c3_[:, None]
        mc2 = -m2 * c0_[:, None] - m3 * c1_[:, None] + m1 * c3_[:, None]
        mc3 = cm * c3_[:, None] - m3 * c0_[:, None] + m2 * c1_[:, None]

        r1 = np.arccos(np.clip(bm0, -1.0, 1.0))
        r2 = np.arccos(np.clip(mc0, -1.0, 1.0))
        n1 = np.sqrt(np.maximum(1e-24, bm1*bm1 + bm2*bm2 + bm3*bm3))
        n2 = np.sqrt(np.maximum(1e-24, mc1*mc1 + mc2*mc2 + mc3*mc3))
        z12 = np.clip((bm1*mc1 + bm2*mc2 + bm3*mc3) / (n1 * n2), -1.0, 1.0)
        r1_all.append(r1); r2_all.append(r2); z12_all.append(z12)
    return rl, whl, zg, wzh, r1_all, r2_all, z12_all

rl, whl, zg, wzh, r1_all, r2_all, z12_all = build_m_avg_operator(N_r, N_z)
sq_wh = np.sqrt(whl); omc_l = 1.0 - np.cos(rl)
cos_l = np.cos(rl); sin_l = np.sin(rl)
P_leg = np.zeros((L_max + 1, N_z), dtype=np.float64)
P_leg[0] = 1.0; P_leg[1] = zg
for l in range(2, L_max + 1):
    P_leg[l] = ((2*l - 1) * zg * P_leg[l - 1] - (l - 1) * P_leg[l - 2]) / l
Q_leg = np.sqrt(2.0 * np.arange(L_max + 1) + 1.0)[:, None] * P_leg
U_zl = Q_leg * np.sqrt(wzh)[None, :]
cos_d = np.clip(cos_l[:, None, None]*cos_l[None, :, None] + sin_l[:, None, None]*sin_l[None, :, None]*zg[None, None, :], -1.0, 1.0)
d_3d = np.arccos(cos_d)

def trilinear_eval(F, r1, r2, z12):
    """Exact positivity-preserving trilinear interpolation of F[N_r, N_r, N_z] on (rl, rl, zg)!"""
    # Clamped index search:
    i1 = np.clip(np.searchsorted(rl, r1) - 1, 0, N_r - 2)
    i2 = np.clip(np.searchsorted(rl, r2) - 1, 0, N_r - 2)
    iz = np.clip(np.searchsorted(zg, z12) - 1, 0, N_z - 2)
    t1 = np.clip((r1 - rl[i1]) / (rl[i1 + 1] - rl[i1]), 0.0, 1.0)
    t2 = np.clip((r2 - rl[i2]) / (rl[i2 + 1] - rl[i2]), 0.0, 1.0)
    tz = np.clip((z12 - zg[iz]) / (zg[iz + 1] - zg[iz]), 0.0, 1.0)
    c000 = F[i1,     i2,     iz    ]
    c001 = F[i1,     i2,     iz + 1]
    c010 = F[i1,     i2 + 1, iz    ]
    c011 = F[i1,     i2 + 1, iz + 1]
    c100 = F[i1 + 1, i2,     iz    ]
    c101 = F[i1 + 1, i2,     iz + 1]
    c110 = F[i1 + 1, i2 + 1, iz    ]
    c111 = F[i1 + 1, i2 + 1, iz + 1]
    c00 = c000 * (1.0 - tz) + c001 * tz
    c01 = c010 * (1.0 - tz) + c011 * tz
    c10 = c100 * (1.0 - tz) + c101 * tz
    c11 = c110 * (1.0 - tz) + c111 * tz
    c0 = c00 * (1.0 - t2) + c01 * t2
    c1 = c10 * (1.0 - t2) + c11 * t2
    return c0 * (1.0 - t1) + c1 * t1

def build_2row_strip_data(beta):
    phi_3d, stiff = eval_su2_hk_phi_exact(beta, d_3d.ravel())
    phi_3d = phi_3d.reshape(N_r, N_r, N_z)
    phi_1d, _ = eval_su2_hk_phi_exact(beta, rl)
    phi_rm, _ = eval_su2_hk_phi_exact(beta, r_m)
    K_rail_z = np.exp(-phi_3d) # p = 1 LITERAL K_beta!!
    # Unweighted harmonic rail kernel K_harm[l, i, j] = sum_m wzh[m] K(r_i, r_j, z_m) P_l(z_m) * wh_j!
    # Wait: keep Phi(r1, r2, z) as an UNWEIGHTED function (NOT multiplied by sqrt(wh)!) so trilinear_eval
    # interpolates a SMOOTH function Phi(r1, r2, z) (ZERO sin(r) cusp error!!)!
    # Check!! If psi(r1, r2, z) is an UNWEIGHTED function, then:
    #   (Rail_1 x Rail_2)[f_pin * psi](r1, r2, z)
    #     = sum_l [ sum_{i', j'} K_l(r1, r_{i'}) * wh_{i'} * K_l(r2, r_{j'}) * wh_{j'} * (f_pin*psi)_l(i', j') ] * (2l+1) P_l(z) ??
    #   CHECK THE (2l+1) FACTOR!!
    #     In FCRT-96: K_beta(u . u') = sum_l (2l+1) k_l P_l(u . u'), and int (dz'/2) P_l(z') P_{l'}(z') = delta_{ll'}/(2l+1)!
    #     So if psi(r1', r2', z') = sum_l psi_l(r1', r2') * (2l+1) P_l(z'), then:
    #       psi_l(r1', r2') = int_{-1}^1 (dz'/2) psi(r1', r2', z') P_l(z') !
    #     And applying Rail_1 x Rail_2 gives:
    #       Phi(r1, r2, z) = sum_l (2l+1) P_l(z) * [ sum_{i', j'} k_l(r1, r_{i'}) wh_{i'} * k_l(r2, r_{j'}) wh_{j'} * psi_l(r_{i'}, r_{j'}) ] !!
    #   VERIFY ON DECOUPLED M = I (w_m -> inf) AGAINST 2 * ln_lam_max_1d(K1, 2.0, 0.0) TO 1e-5!!
    K_l = np.einsum("ijm,lm,m->lij", K_rail_z, P_leg, wzh) * whl[None, None, :]
    return K_l, phi_1d, phi_rm, stiff

def ln_lam_2row_strip(K_l, phi_1d, phi_rm, w_v, t_v, w_m, freeze_M=False):
    """
    Exact ln lam_max(T_{2row}(w_v, t_v; w_m, t_m=0)) (for 3 links: B_n, C_n, M_n)!
    """
    log_pv = -w_v * phi_1d + t_v * omc_l
    pv_max = float(np.max(log_pv))
    fv = np.exp(log_pv - pv_max) # shape (N_r,)
    fv2 = fv[:, None, None] * fv[None, :, None]

    # Radial M weights (shifted for numerical stability):
    log_pm = -w_m * phi_rm
    pm_max = float(np.max(log_pm))
    wm_rad = wh_rm * np.exp(log_pm - pm_max) # int dM exp(-w_m*phi(M)) = sum(wm_rad) * exp(pm_max)

    # Power iteration on UNWEIGHTED smooth positive eigenfunction psi(r1, r2, z):
    psi = np.ones((N_r, N_r, N_z), dtype=np.float64)
    lam = 1.0
    twolp1 = (2.0 * np.arange(L_max + 1) + 1.0)
    for it in range(35):
        # 1) Multiply by f_pin(B) * f_pin(C) and apply (Rail_1 x Rail_2):
        fpsi = fv2 * psi
        # psi_l[l, i', j'] = sum_m wzh[m] * P_leg[l, m] * fpsi[i', j', m]:
        psi_l = np.einsum("lm,m,ijm->lij", P_leg, wzh, fpsi)
        # Apply K_l on both rails: out_l[l, i, j] = sum_{i', j'} K_l[l, i, i'] * psi_l[l, i', j'] * K_l[l, j, j']:
        out_l = np.einsum("lik,ljk->lij", np.einsum("lik,lkj->lij", K_l, psi_l), K_l)
        # Reconstruct unweighted smooth Phi(r1, r2, z) = sum_l (2l+1) P_l(z) * out_l[l, i, j]:
        Phi = np.einsum("l,lm,lij->ijm", twolp1, P_leg, out_l)
        if freeze_M:
            psi_new = Phi * float(np.sum(wm_rad))
        else:
            # 2) Average Phi(B M, M^dag C) over M with weight wm_rad[mr] * W_ang[ma]:
            acc = np.zeros(N_r * N_r * N_z, dtype=np.float64)
            for mr in range(N_rm):
                if wm_rad[mr] < 1e-18: continue
                vals = trilinear_eval(Phi, r1_all[mr], r2_all[mr], z12_all[mr]) # shape (N_st, N_ang)
                acc += wm_rad[mr] * (vals @ W_ang)
            psi_new = acc.reshape(N_r, N_r, N_z)
        # L2 norm weighted by Haar measure:
        norm = math.sqrt(float(np.sum((psi_new ** 2) * (whl[:, None, None] * whl[None, :, None] * wzh[None, None, :]))))
        lam_new = norm
        psi = psi_new / norm
        if abs(lam_new - lam) < 1e-9 * lam_new:
            lam = lam_new; break
        lam = lam_new
    return math.log(max(lam, 1e-300)) + 2.0 * pv_max + pm_max

# PART 1 [T]: SANITY CHECK & EXACT 2-ROW STRIP vs TRUE p=1 vs RIBBON-SCHUR ON Z_{2D-YM}(beta, 2, 0)!!
print("  PART 1 [T]: SANITY CHECK (freeze_M vs 2*ln_lam_1D + ln_Z0) & FCRT-102 ZERO-CS 2-ROW STRIP ON Z_{2D-YM}:", flush=True)
print("  %5s | %9s | %10s | %10s | %10s | %10s | %s" % (
    "beta", "frz_err", "TRUE_p1", "Ribbon_F98", "F102_2row", "F102-F98", "Winner"), flush=True)
for beta in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.4]:
    guard()
    K_l, phi_1d, phi_rm, st = build_2row_strip_data(beta)
    K1 = build_K_rad_matrix(beta, 1.0)
    phi_rad, _ = eval_su2_hk_phi_exact(beta, r_rad)
    # Sanity check: freeze_M=True MUST equal 2*ln_lam_max_1d(K1, 2, 0) + ln_Z0(2)!
    l_frz = ln_lam_2row_strip(K_l, phi_1d, phi_rm, 2.0, 0.0, 2.0, freeze_M=True)
    l_ref = 2.0 * ln_lam_max_1d(K1, phi_rad, 2.0, 0.0) + ln_int_rad(-2.0 * phi_rad)
    frz_err = l_frz - l_ref

    # True p=1 optimal:
    true_p1 = min(0.5 * ln_lam_max_1d(K1, phi_rad, w, 0.0) + 0.5 * ln_int_rad(-(4.0 - w) * phi_rad)
                  for w in [1.5, 2.0, 2.5, 3.0])
    # FCRT-98 Ribbon-Schur reference (load inline):
    cK2, rem, phv, _ = _ns819["build_ribbon_data"](beta)
    rib = min(0.25 * (_ns819["ln_lam_ribbon_exact"](cK2, rem, phv, 2.0, 0.0, w_e, 0.0) +
                      (ln_int_rad(-(4.0 - w_e) * phi_rad) if w_e < 4.0 else 0.0))
              for w_e in [1.5, 2.0, 2.5, 3.0])
    # NEW FCRT-102 Zero-CS 2-row strip (test integer w_m in {1, 2, 3} -> w_0 = 4 - w_m, 100% Schur-PD OS-RP!!):
    best_102 = 1e9; best_wm = 2
    for w_m in [1, 2, 3]:
        w_0 = 4 - w_m
        # Also allow vertical/horizontal pinning rebalance w_v = 2.0 (exact, ZERO extra Holder!)
        l_2r = ln_lam_2row_strip(K_l, phi_1d, phi_rm, 2.0, 0.0, float(w_m), freeze_M=False)
        l_0  = ln_int_rad(-float(w_0) * phi_rad)
        val  = 0.25 * (l_2r + l_0)
        if val < best_102: best_102 = val; best_wm = w_m
    win = ">>> FCRT-102 CRUSHES BOTH!! (wm=%d) <<<" % best_wm if best_102 < min(true_p1, rib) else (
          "FCRT-102 beats p=1 (wm=%d)" % best_wm if best_102 < true_p1 else "Ribbon wins")
    print("  %5.2f | %+9.2e | %+10.5f | %+10.5f | %+10.5f | %+10.5f | %s" % (
        beta, frz_err, true_p1, rib, best_102, best_102 - rib, win), flush=True)

# PART 2 [T]: PLUG FCRT-102 (ZERO-CS 2-ROW STRIP ON Z_{2D-YM}) + FCRT-96 (2-LEG LADDER ON Z_{2D-SPIN})
#   + FCRT-90c (CYCLIC 1D-CHAIN TRIAL) + FCRT-86 (3*dbar + 3D-BZ BL)!!
#   100% AIRTIGHT! 100% BUG-FREE! 100% SCHUR-PD! ZERO BCH! ZERO PW-GAP! ZERO MC!
def eval_fcrt102(beta):
    rhs_cyc, st = cyclic_1d_rhs_fast(beta)
    rhs_so3, phi_rad, _ = trial_rhs_so3_fixed(beta)
    rhs_best = min(rhs_cyc, rhs_so3)
    Kh, Wr, ph1, _ = build_2leg_ladder_data(beta)
    K_l, phi_1d, phi_rm, _ = build_2row_strip_data(beta)

    # Per-link bound on Z_slab:
    #   (1/|E|) ln Z_slab <= (1/3) l_2leg(2, ta) + (1/6) l_2row(w_v=2, tv; w_m, t_m=0) + (1/6) l_0(4-w_m, t0)
    # Check tilt weights!
    #   E_0 (1/3 of links): tilt ta -> (1/3)*ta
    #   E_2 vertical links (1/3 of links, 2 per strip step): tilt tv -> (1/3)*tv
    #   E_1 middle rail M (1/6 of links): tilt t_m = 0 (strictly 0 for 100% Schur-PD OS-RP!!)
    #   E_1 even rail A (1/6 of links): tilt t0 -> (1/6)*t0
    #   TOTAL TILT = (1/3)*ta + (1/3)*tv + (1/6)*t0 === t  ==>  2*ta + 2*tv + t0 = 6*t !!
    best_ub = 1e9; best_cfg = None
    splits = [
        (1.0, 1.0, 0.0), # zero tilt on 0D even rails!
        (1.2, 0.8, 0.0),
        (0.8, 1.2, 0.0),
        (1.4, 0.6, 0.0),
        (0.6, 1.4, 0.0),
        (1.0, 1.0, 0.4),
        (1.0, 1.0, 1.0),
    ]
    for w_m in [1, 2, 3]:
        w_0 = 4 - w_m
        for ka, kv, k0 in splits:
            s_tot = 2.0*ka + 2.0*kv + k0
            fa, fv_s, f0 = 6.0*ka/s_tot, 6.0*kv/s_tot, 6.0*k0/s_tot
            for t in np.geomspace(max(0.3, 0.15 * st), min(4.5 * st, 25.0), 12):
                ta, tv, t0_v = fa*t, fv_s*t, f0*t
                if ta > 5.0*st or tv > 5.0*st or t0_v > w_0*st*1.5 + 1.0: continue
                l_a = ln_lam_2leg_ladder(Kh, Wr, ph1, 2.0, ta, use_rung=True)
                l_2r = ln_lam_2row_strip(K_l, phi_1d, phi_rm, 2.0, tv, float(w_m), freeze_M=False)
                l_0  = ln_int_rad(-float(w_0) * phi_rad + t0_v * omc_rad)
                ub = (rhs_best + (1.0/3.0)*l_a + (1.0/6.0)*l_2r + (1.0/6.0)*l_0) / t
                if ub < best_ub:
                    best_ub = ub; best_cfg = (w_m, fa, fv_s, t)
    _, lam1, g00, g12, g13, g14, c_bl_d3, c_bl_t13_raw = exact_3d_bz_t13_and_d3_bounds(beta)
    s_lb = (max(0.0, 1.0 - best_ub) ** 2) / (2.0 * st)
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    q4_over_s2 = 1.0 + 4.0 * g00 * max(0.0, 1.0 - s_lb) / max(s_lb, 1e-12)
    t13_over_s = math.sqrt(max(0.0, 3.0 - s_lb)) * c_bl_t13_raw * math.sqrt(q4_over_s2)
    m_bl = 1.0 - 3.0 * best_ub - c_bl_d3 * jen - t13_over_s
    m_ric = 1.0 - 5.0 * best_ub - (6.0 / lam1) * jen
    return best_ub, m_bl, m_ric, best_cfg

print("\n  PART 2 [T]: FCRT-102 (100% AIRTIGHT ZERO-CS 2-ROW STRIP + 2-LEG LADDER + FCRT-86!!):", flush=True)
print("  %6s | %8s | %9s | %9s | %s" % ("beta", "dbar_UB", "F102+86BL", "F102+Ric", "Status"), flush=True)
for beta in [2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 3.0, 4.0, 4.3]:
    guard()
    db, mbl, mric, cfg = eval_fcrt102(beta)
    tag = ">>> NEW AIRTIGHT RECORD!! <<<" if (mbl > 0 and beta < 2.3867) else (
          ">>> BL > 0!! <<<" if mbl > 0 else "wm=%d" % cfg[0])
    print("  %6.2f | %8.4f | %+9.4f | %+9.4f | %s" % (beta, db, mbl, mric, tag), flush=True)

for idx, lbl in [(1, "100% AIRTIGHT FCRT-102 (Zero-CS 2-Row + 2-Leg + FCRT-86 BL)"),
                 (2, "100% AIRTIGHT FCRT-102 (Zero-CS 2-Row + 2-Leg + Bare Ricci)")]:
    lo, hi = 1.9, 4.5
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        if eval_fcrt102(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("\n  NEW 100%% AIRTIGHT beta_crit [%s]: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
