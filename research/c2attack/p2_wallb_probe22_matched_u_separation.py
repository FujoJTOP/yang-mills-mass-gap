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

peak_bytes = 256 * 256 * 8 * 16
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 22: SMOKING-GUN SEPARATION DIAGNOSTIC — SU(2) vs U(1) AT MATCHED u_fund!")
print("  At beta_SU2 = 2.40, u_{1/2} = 0.49351  <==>  beta_U1 = 1.13911 (MASSLESS Coulomb phase of 4D U(1)!)")
print("  We test WHERE finite-block real-axis observables separate SU(2)@2.40 from U(1)@1.139!")
print("=" * 114)

def matched_u1_beta(bs):
    us = float(ive(2, bs) / ive(1, bs))
    lo, hi = 0.0, 6.0
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        if float(ive(1, mid) / ive(0, mid)) < us: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi), us

# ==============================================================================
# PART 22A: EXACT 1-PLAQUETTE TUBE TRANSFER MATRIX T_{1P} (1x1xL) MASS GAP: SU(2) vs MATCHED-u U(1)
#   On a 1x1xL tube (periodic or open spatial 1P, temporal links = I):
#   Gauge-fixing 3 of the 4 spatial links to I on each slice? No, in temporal gauge you CANNOT
#   gauge-fix every slice independently! The 4 links U_1,U_2,U_3,U_4 on slice t propagate to
#   U'_1,U'_2,U'_3,U'_4 on slice t+1 via prod_{i=1}^4 K_beta(U_i, U'_i).
#   The gauge-invariant subspace on 1 plaquette is spanned by class functions of P = U_1 U_2 U_3^dag U_4^dag,
#   namely the characters chi_j(P)!
#   Under K_beta^{\otimes 4}, chi_j(P) is an EXACT eigenfunction with eigenvalue u_j(beta)^4!
#   Wait: check! Integral dU'_1..dU'_4 prod K(U_i, U'_i) chi_j(U'_1 U'_2 U'_3^dag U'_4^dag)
#         = u_j(beta)^4 * chi_j(U_1 U_2 U_3^dag U_4^dag)!! (EXACT for BOTH SU(2) and U(1)!)
#   So in the orthonormal character basis {|j>}:
#     (T_{1P})_{j, j'} = u_j(beta)^2 * <j | exp(beta chi_fund(P)) | j'> * u_{j'}(beta)^2!
#   Let's compute the EXACT mass gap m_{1P} = -log(lambda_1 / lambda_0) for SU(2) vs MATCHED-u U(1)!!
# ==============================================================================
def exact_T1P_gap_su2(beta, jmax=12):
    # Matrix elements <j | exp(beta chi_{1/2}) | j'> on class functions of SU(2):
    # chi_j(th) = sin((2j+1) th) / sin(th), Haar = (2/pi) sin^2(th) dth ->
    # sin((2j+1)th) * sin((2j'+1)th) * (2/pi) dth on [0, pi]!
    gx, gw = np.polynomial.legendre.leggauss(64)
    th = 0.5 * math.pi * (gx + 1.0)
    w = (2.0 / math.pi) * (0.5 * math.pi * gw)
    n = 2 * jmax + 1  # two_j = 0, 1, ..., 2*jmax
    Phi = np.array([np.sin((k + 1) * th) for k in range(n)])  # orthonormal wrt w!
    V = np.exp(beta * (np.cos(th) - 1.0))  # note: Wilson action beta * (1/2) tr U = beta cos th!
    # WAIT A SECOND!! CHECK NORMALIZATION OF WILSON ACTION!!
    # In our convention (C2ATTACK-70 / Probes 1-21):
    #   S_W = beta * sum_p (1/2) tr U_p = beta * sum_p cos(theta_p),
    #   where chi_{1/2}(theta) = 2 cos(theta) -> exp(beta cos th) has character ratio u_{1/2} = I_2(beta)/I_1(beta)!
    # Check: int_0^pi (2/pi) sin^2(th) exp(beta cos th) cos(th) dth / int (...) = I_2(beta) / I_1(beta)!!
    # WAIT: check! I_1(beta) = (beta/2) * (2/pi) int_0^pi sin^2(th) exp(beta cos th) dth!
    # Differentiate: d/db [2 I_1(b)/b] = 2 (I_2(b)/b) -> ratio = I_2(b)/I_1(b)!! YES, EXACT!!
    M_V = (Phi * (w * V)[None, :]) @ Phi.T
    u = np.array([float(ive(k + 1, beta) / ive(1, beta)) for k in range(n)])
    # T_{1P} = diag(u^2) @ M_V @ diag(u^2)
    T = (u[:, None] ** 2) * M_V * (u[None, :] ** 2)
    ev = np.sort(np.linalg.eigvalsh(T))[::-1]
    return float(ev[1] / ev[0]), -math.log(float(ev[1] / ev[0]))

def exact_T1P_gap_u1(beta, qmax=16):
    # Even (charge-conjugation C=+1) sector: 1, sqrt(2) cos(q th) for q=1..qmax
    # Odd (C=-1) sector: sqrt(2) sin(q th) for q=1..qmax
    gx, gw = np.polynomial.legendre.leggauss(64)
    th = 0.5 * math.pi * (gx + 1.0)
    w = (1.0 / math.pi) * (0.5 * math.pi * gw) * 2.0  # integral on [0, pi] * 2 / (2pi) = 1/pi
    V = np.exp(beta * (np.cos(th) - 1.0))
    # Even basis:
    Phi_e = np.vstack([np.ones((1, len(th))), np.sqrt(2.0) * np.array([np.cos(q * th) for q in range(1, qmax + 1)])])
    M_Ve = (Phi_e * (w * V)[None, :]) @ Phi_e.T
    ue = np.array([1.0] + [float(ive(q, beta) / ive(0, beta)) for q in range(1, qmax + 1)])
    Te = (ue[:, None] ** 2) * M_Ve * (ue[None, :] ** 2)
    eve = np.sort(np.linalg.eigvalsh(Te))[::-1]
    # Odd basis:
    Phi_o = np.sqrt(2.0) * np.array([np.sin(q * th) for q in range(1, qmax + 1)])
    M_Vo = (Phi_o * (w * V)[None, :]) @ Phi_o.T
    uo = np.array([float(ive(q, beta) / ive(0, beta)) for q in range(1, qmax + 1)])
    To = (uo[:, None] ** 2) * M_Vo * (uo[None, :] ** 2)
    evo = np.sort(np.linalg.eigvalsh(To))[::-1]
    lam1 = max(float(eve[1]), float(evo[0]))
    return lam1 / float(eve[0]), -math.log(lam1 / float(eve[0])), float(eve[1] / eve[0]), float(evo[0] / eve[0])

print("\n[PART 22A] EXACT 1-PLAQUETTE TUBE TRANSFER MATRIX T_{1P}: SU(2) vs MATCHED-u U(1)!")
print(f"  {'beta_S':6s} | {'beta_U':6s} | {'u_fund':7s} || {'SU2 lam1/0':10s} | {'SU2 m_1P':8s} || {'U1 lam1/0':10s} | {'U1(C+)':8s} | {'U1(C-)':8s} | {'U1 m_1P':8s}")
print("  " + "-" * 96)
for bs in (0.65, 1.00, 1.50, 2.00, 2.20, 2.40):
    bu, uf = matched_u1_beta(bs)
    ls, ms = exact_T1P_gap_su2(bs)
    lu, mu, lue, luo = exact_T1P_gap_u1(bu)
    print(f"  {bs:6.2f} | {bu:6.3f} | {uf:7.5f} || {ls:10.6f} | {ms:8.5f} || {lu:10.6f} | {lue:8.5f} | {luo:8.5f} | {mu:8.5f}")

# ==============================================================================
# PART 22B: EXACT 1-PLAQUETTE (1P) GLAUBER GAP g_{1P}(ext=5, phi=0 AND phi=pi): SU(2) vs MATCHED-u U(1)!
#   Remember: at h = 5*beta, phi = 0 vs phi = pi!
# ==============================================================================
def exact_1P_gap_su2(beta, h, phi=0.0, n_quad=36):
    # Class sector (j=0) + vector sector (j=1/2) on 1P (4 links, 1 plaquette + external field h on each link):
    # Wait: by Probe 5A, the exact 1P Glauber gap of 4 links U_1..U_4 with
    #   w(U_1..U_4) = exp(beta cos(th(U_1 U_2 U_3^dag U_4^dag)) + h sum_{i=1}^4 cos(th(U_i)))
    # for phi = 0 (all external staples aligned) and phi = pi (1 external staple flipped, i.e. -beta on plaq!)
    # Wait: let's compute the EXACT 1P Glauber gap via the 1-plaquette heat-bath transfer matrix!
    # Wait: on 1P with 4 links, H_{1P} = sum_{i=1}^4 (I - P_i).
    # In the character basis on the 1 plaquette, or using exact 1D/2D representation?
    # Even simpler: use the EXACT 1-link conditional kernel P_1 P_2 P_3 P_4? No, remember Probe 5A!
    # Let's compute the EXACT 1-plaquette expectation <cos th_p> and susceptibility on 1P with 4 external fields h!
    # Exact 1P partition function for sgn*beta plaquette + 4 external fields h:
    #   Z(sgn*beta, h) = sum_{j>=0} d_j * u_j(sgn*beta) * (u_j(h))^4  [times normalizing factors]!
    # Check! int dU1..dU4 exp(sgn*beta cos(U1 U2 U3^dag U4^dag)) prod exp(h cos U_i)
    #   = c_0(beta) * c_0(h)^4 * sum_{j>=0} d_j^2 * u_j(sgn*beta) * (u_j(h))^4!
    # Wait: check sign for sgn = -1: u_j(-beta) = (-1)^{2j} u_j(beta) (since chi_j(-U) = (-1)^{2j} chi_j(U))!
    Z_p = sum(((k+1)**2) * float(ive(k+1, beta)/ive(1, beta)) * (float(ive(k+1, h)/ive(1, h))**4) for k in range(25))
    Z_m = sum(((k+1)**2) * ((-1)**k) * float(ive(k+1, beta)/ive(1, beta)) * (float(ive(k+1, h)/ive(1, h))**4) for k in range(25))
    return Z_p, Z_m

def exact_1P_Z_u1(beta, h):
    Z_p = 1.0 + 2.0 * sum(float(ive(q, beta)/ive(0, beta)) * (float(ive(q, h)/ive(0, h))**4) for q in range(1, 30))
    Z_m = 1.0 + 2.0 * sum(((-1)**q) * float(ive(q, beta)/ive(0, beta)) * (float(ive(q, h)/ive(0, h))**4) for q in range(1, 30))
    return Z_p, Z_m

print("\n[PART 22B] EXACT 1P FRUSTRATION RATIO Z(phi=pi) / Z(phi=0) AT h = 5*beta (SU(2) vs MATCHED-u U(1)):")
print("  (Measures the exact energetic penalty of a frustrated plaquette / magnetic vortex!)")
print(f"  {'beta_S':6s} | {'beta_U':6s} | {'u_fund':7s} || {'SU2 Z-/Z+':10s} | {'SU2 -ln(Z-/Z+)':14s} || {'U1 Z-/Z+':10s} | {'U1 -ln(Z-/Z+)':13s}")
print("  " + "-" * 86)
for bs in (0.65, 1.00, 1.50, 2.00, 2.20, 2.40):
    bu, uf = matched_u1_beta(bs)
    zps, zms = exact_1P_gap_su2(bs, 5*bs)
    zpu, zmu = exact_1P_Z_u1(bu, 5*bu)
    print(f"  {bs:6.2f} | {bu:6.3f} | {uf:7.5f} || {zms/zps:10.6f} | {-math.log(zms/zps):14.5f} || {zmu/zpu:10.6f} | {-math.log(zmu/zpu):13.5f}")

# ==============================================================================
# PART 22C: EXACT 1-STEP REAL-AXIS 2x2 PLAQUETTE EFFECTIVE ACTION (4 PLAQUETTES WITH SHARED CENTER VERTEX!)
#   Wait: take a 2x2 planar plaquette (4 unit plaquettes sharing 4 internal links & 1 center vertex;
#   8 boundary links forming a single 2x2 Wilson loop W_{2x2}!).
#   In 2D, integrating out the 4 internal links gives EXACTLY:
#     Z_{2x2}(W_{2x2}) = sum_j d_j * u_j(beta)^4 * chi_j(W_{2x2})!
#   Now add ONE 3rd dimension: a 1x1x1 UNIT CUBE C_3 WITH 1 OPEN FACE (5 plaquettes forming a cap!)
#   OR TWO ADJACENT PLAQUETTES IN A 3D STACK (1x1x2)!
#   WAIT A SECOND!! Look at the EXACT 2-PLAQUETTE STACK (a 1x2xL tube, 2 spatial plaquettes sharing 1 link!)
#   In a 1x2xL tube (2 spatial plaquettes P_1, P_2 sharing 1 link e_0, 7 spatial links total):
#     - For U(1), gauge-invariant states are |q_1, q_2> (charge q_1 on P_1, q_2 on P_2; shared link carries q_1 - q_2!).
#       Kinetic eigenvalue of |q_1, q_2> is: u_{q_1}^3 * u_{q_2}^3 * u_{q_1 - q_2}!!
#     - For SU(2), gauge-invariant states are |j_1, j_2; j_0> where j_0 in |j_1 - j_2| .. j_1 + j_2 is the spin
#       on the SHARED LINK e_0!!
#       Kinetic eigenvalue of |j_1, j_2; j_0> is: u_{j_1}^3 * u_{j_2}^3 * u_{j_0}!!
#   HOLD EVERYTHING!! STOP AND LOOK AT THE STATE |1/2, 1/2; 0> (TWO ADJACENT PLAQUETTES FUSING TO j_0 = 0!)
#   vs THE U(1) STATE |+1, +1; 0> (TWO ADJACENT PLAQUETTES CANCELING ON THE SHARED LINK!)!
#     * In BOTH SU(2) and U(1), the perimeter loop (1x2 rectangle!) has kinetic weight u_fund^6!
#     * WHAT ABOUT THE MATRIX ELEMENT <0, 0 | V_1 V_2 | 1/2, 1/2; 0>?!
#       In U(1): there are TWO ways to cancel (+1, +1) and (-1, -1) -> amplitude = 2 * (1/2) = ...
#       In SU(2): the Clebsch-Gordan / 3j normalization of fusing (1/2, 1/2 -> 0) gives 1/d_{1/2} = 1/2!!
#   LET'S COMPUTE THE EXACT 1x2xL TUBE TRANSFER MATRIX T_{2P} MASS GAP FOR SU(2) vs MATCHED-u U(1)!!
#   THIS IS THE SMALLEST SYSTEM WHERE NON-ABELIAN FUSION / CLEBSCH-GORDAN ENTERS!
# ==============================================================================
print("\n[PART 22C] EXACT 1x2xL (2-PLAQUETTE) TUBE TRANSFER MATRIX T_{2P}: SU(2) vs MATCHED-u U(1)!")
# Let's compute T_{2P} EXACTLY in the spin-network basis |j_1, j_2; j_0> for SU(2) and |q_1, q_2> for U(1)!
# Wait: for SU(2), an orthonormal basis on 2 plaquettes sharing 1 link e_0 (gauge-fixed to 2 independent
# group elements g_1 = loop 1, g_2 = loop 2, modulo simultaneous conjugation g_i -> h g_i h^dag!):
# Wait: on 2 loops sharing a basepoint (bouquet of 2 circles = 1x2 plaquettes after gauge-fixing the tree!),
#   P_1 = g_1, P_2 = g_2, and the shared link e_0 is NOT gauge-fixed to I!
#   Wait: in temporal gauge on 7 links (3 outer on P_1, 3 outer on P_2, 1 shared e_0):
#   The kinetic operator K^{\otimes 7} acts on |j_1, j_2; j_0> with EXACT eigenvalue u_{j_1}^3 * u_{j_2}^3 * u_{j_0}!
#   What is the EXACT orthonormal spin-network wave function Psi_{j1, j2; j0}(g_1, g_2)?!
#   Write g_1 = A e_0, g_2 = e_0^dag B (so A = product of 3 outer links of P_1, B = 3 outer links of P_2).
#   The spin network |j_1, j_2; j_0> contracts D^{j_1}(A) with D^{j_2}(B) and D^{j_0}(e_0) via 3j-symbols at the 2 trivalent vertices!
#   AND because V = exp(beta cos th(g_1)) * exp(beta cos th(g_2)) depends ONLY on the conjugacy classes of g_1 and g_2:
#   V is DIAGONAL in the (g_1, g_2) angle variables, wait:
#     exp(beta cos th(g_1)) = sum_{k1} d_{k1} c_{k1} chi_{k1}(g_1)
#     exp(beta cos th(g_2)) = sum_{k2} d_{k2} c_{k2} chi_{k2}(g_2)!
#   WAIT A SECOND!! How does multiplication by chi_{k1}(g_1) * chi_{k2}(g_2) act on |j_1, j_2; j_0>?!
#   Since g_1 = A e_0, chi_{k1}(g_1) acts on (A, e_0) by recoupling (j_1, k_1 -> j'_1) and (j_0, k_1 -> j'_0) via a 6j-symbol!
#   EVEN EASIER (zero 6j bug risk!): integrate directly over (g_1, g_2)?? No, even simpler:
#   On the 2-plaquette bouquet, the gauge-invariant state |j_1, j_2; j_0> as a function of (g_1, g_2) is:
#     Psi_{j1,j2;j0}(g_1, g_2) = sqrt(d_{j1} d_{j2} d_{j0}) * sum_{m,n} (3j)(3j) D^{j1}_{..}(g_1) D^{j2}_{..}(g_2)
#   WAIT: at e_0 = I (fixing the shared link e_0 = I by gauge invariance on the 2-vertex tree!),
#   the 3-variable integral over (A, B, e_0) reduces to (g_1, g_2) = (A, B) with e_0 = I!!
#   Let's check the EXACT orthonormal basis on SU(2) x SU(2) / Ad(SU(2)) (conjugation-invariant functions of (g_1, g_2)):
#   In the basis |j_1, j_2; j_0> = (1/sqrt(d_{j0})) * sum_{m0} |j_1, j_2; j_0, m_0> (coupled via CG to total spin j_0 on e_0?):
#   WAIT: check! For g_1 = A e_0, g_2 = e_0^dag B:
#     <g_1, g_2 | j_1, j_2; j_0> = Tr_{j_1 x j_2}( P_{j_0} (D^{j_1}(g_1) x D^{j_2}(g_2^dag)) ) * sqrt(d_{j_1} d_{j_2} / d_{j_0})!!
#   CHECK ORTHONORMALITY OF THAT FORMULA!!
#     Let Psi_{j1,j2;j0}(g_1, g_2) = sqrt(d_{j1} d_{j2} / d_{j0}) * Tr( P_{j0} (D^{j1}(g_1) x D^{j2}(g_2^dag)) ).
#     Integrate |Psi|^2 over dg_1 dg_2 using Schur orthogonality int dg D^j_{ab}(g) D^{j'*}_{cd}(g) = delta_{jj'} delta_{ac} delta_{bd} / d_j:
#     int |Psi|^2 = (d_{j1} d_{j2} / d_{j0}) * (1/d_{j1}) * (1/d_{j2}) * Tr(P_{j0}^2) = (1/d_{j0}) * d_{j0} = 1!! EXACT!!
#   CHECK GAUGE INVARIANCE under g_1 -> h g_1 h^dag, g_2 -> h g_2 h^dag:
#     Since P_{j0} commutes with D^{j1}(h) x D^{j2}(h), the trace is 100% INVARIANT!! EXACT!!
#   CHECK KINETIC EIGENVALUE under K^{\otimes 7}:
#     Under A -> A', B -> B', e_0 -> e'_0, we have g_1 = A e_0, g_2^dag = B^dag e_0!
#     Then D^{j1}(A e_0) x D^{j2}(B^dag e_0) = (D^{j1}(A) x D^{j2}(B^dag)) * (D^{j1}(e_0) x D^{j2}(e_0)).
#     Multiplying on the left by P_{j0} projects D^{j1}(e_0) x D^{j2}(e_0) onto the IRREP D^{j0}(e_0)!!
#     Therefore K^{\otimes 7} acts with EXACT eigenvalue u_{j1}^3 * u_{j2}^3 * u_{j0}!!
#   OH!! WHAT A GORGEOUS 3-LINE EXACT IDENTITY!!
#   AND WHAT IS <j1', j2'; j0' | V(g_1) V(g_2) | j1, j2; j0>?!
#   By Schur's Lemma + the fact that V(g_1) depends ONLY on the conjugacy class of g_1 (angle th_1),
#   and g_2 depends ONLY on th_2 and the angle alpha between the 3D axes n_1, n_2 of g_1, g_2!
#   Specifically, Tr(P_{j0} (D^{j1}(g_1) x D^{j2}(g_2^dag))) depends ONLY on (th_1, th_2, cos(alpha) = n_1 . n_2)!!
#   AND WE CAN COMPUTE IT TO MACHINE PRECISION BY 3D GAUSS-LEGENDRE QUADRATURE (OR EXACT CHARACTER PRODUCT)!!
#   WAIT: EVEN SIMPLER! Since V(g_1) V(g_2) does NOT depend on cos(alpha), INTEGRATING OVER cos(alpha) FIRST
#   makes |j1, j2; j0> ONLY couple to j0'?! Wait: NO, V(g_1) is a class function of g_1, so
#   int d(n_1 . n_2) Psi^*_{j1',j2';j0'}(g_1, g_2) Psi_{j1,j2;j0}(g_1, g_2) IS STILL NONZERO FOR j0' != j0!
#   Wait: let's just integrate over (th_1, th_2, alpha) with exact SU(2) rotation matrices D^j(th, n)!
#   Wait: with j <= 3 (2j <= 6), dim of basis (j1, j2, j0) is tiny (~ 40 states!), and quadrature 16x16x12 takes 0.05s!!

from scipy.linalg import expm

def su2_rep_mats(two_j, th_arr):
    # D^j(exp(i th sigma_z)) is diagonal: diag(exp(i * 2m * th)) for m = -j..j, i.e. 2m = -2j, -2j+2, ..., 2j
    # Wait: in our convention, g = cos(th) I + i sin(th) (n . sigma), so eigenvalues of g in j=1/2 are exp(+/- i th).
    # In spin j, eigenvalues of exp(i th n.sigma) are exp(i * (2m) * th) for m = -j, -j+1, ..., j!
    d = two_j + 1
    ms = np.arange(-two_j, two_j + 1, 2, dtype=np.float64)  # 2m
    return np.exp(1j * np.outer(th_arr, ms))  # shape (N_th, d)

def su2_Jy(two_j):
    # Generator J_y for spin j (so rotation by angle alpha around y-axis is exp(-i alpha J_y),
    # rotating n = e_z to (sin alpha, 0, cos alpha))!
    # J_+ |j, m> = sqrt((j-m)(j+m+1)) |j, m+1>, J_y = (J_+ - J_-) / (2i)
    d = two_j + 1
    j = 0.5 * two_j
    Jy = np.zeros((d, d), dtype=np.complex128)
    for idx in range(d - 1):
        m = -j + idx
        c = math.sqrt((j - m) * (j + m + 1.0))
        Jy[idx + 1, idx] = c / (2j)
        Jy[idx, idx + 1] = -c / (2j)
    return Jy

def cg_projector(two_j1, two_j2, two_j0):
    # Build exact Clebsch-Gordan projector P_{j0} in C^{d1} x C^{d2} using J^2 eigendecomposition!
    d1, d2 = two_j1 + 1, two_j2 + 1
    j1, j2, j0 = 0.5 * two_j1, 0.5 * two_j2, 0.5 * two_j0
    def J_ops(tj):
        d = tj + 1; jj = 0.5 * tj
        Jz = np.diag(np.arange(-jj, jj + 0.5, 1.0))
        Jp = np.zeros((d, d))
        for i in range(d - 1):
            m = -jj + i
            Jp[i + 1, i] = math.sqrt((jj - m) * (jj + m + 1.0))
        Jx = 0.5 * (Jp + Jp.T)
        Jy = (Jp - Jp.T) / (2j)
        return Jx, Jy, Jz
    Jx1, Jy1, Jz1 = J_ops(two_j1)
    Jx2, Jy2, Jz2 = J_ops(two_j2)
    I1, I2 = np.eye(d1), np.eye(d2)
    Jx = np.kron(Jx1, I2) + np.kron(I1, Jx2)
    Jy = np.kron(Jy1, I2) + np.kron(I1, Jy2)
    Jz = np.kron(Jz1, I2) + np.kron(I1, Jz2)
    J2 = np.real(Jx @ Jx + Jy @ Jy + Jz @ Jz)
    ev, vec = np.linalg.eigh(J2)
    target = j0 * (j0 + 1.0)
    mask = np.abs(ev - target) < 1e-6
    V0 = vec[:, mask]
    assert V0.shape[1] == two_j0 + 1
    return V0 @ V0.T  # real symmetric projector P_{j0}

def exact_T2P_su2(beta, max_2j=4):
    # States (2j1, 2j2, 2j0) with 2j1, 2j2 <= max_2j, |2j1-2j2| <= 2j0 <= 2j1+2j2, 2j0 <= max_2j+2, parity match
    states = []
    for t1 in range(max_2j + 1):
        for t2 in range(max_2j + 1):
            for t0 in range(abs(t1 - t2), min(t1 + t2, max_2j + 2) + 1, 2):
                states.append((t1, t2, t0))
    n_st = len(states)
    # Quadrature over th1 in [0,pi], th2 in [0,pi], cos(alpha) in [-1, 1]
    n_th = 20; n_a = 14
    gx, gw = np.polynomial.legendre.leggauss(n_th)
    th = 0.5 * math.pi * (gx + 1.0)
    w_th = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    ga, gwa = np.polynomial.legendre.leggauss(n_a)
    alphas = np.arccos(ga)
    w_a = 0.5 * gwa

    # Precompute D^{j1}(th1, e_z) (diag) and D^{j2}(th2, n(alpha)) = R(alpha) D^{j2}(th2, e_z)^dag R(alpha)^dag
    D_diag = {tj: su2_rep_mats(tj, th) for tj in range(max_2j + 1)}
    R_mat = {}
    for tj in range(max_2j + 1):
        Jy = su2_Jy(tj)
        R_mat[tj] = [expm(-1j * a * Jy) for a in alphas]

    # Precompute D2_rot[tj][ia, ith2] = R(a) diag(conj(D(th2))) R(a)^dag  (shape (d2, d2))
    D2_rot = {}
    for tj in range(max_2j + 1):
        d = tj + 1
        arr = np.zeros((n_a, n_th, d, d), dtype=np.complex128)
        for ia in range(n_a):
            R = R_mat[tj][ia]
            for it2 in range(n_th):
                arr[ia, it2] = (R * np.conj(D_diag[tj][it2])[None, :]) @ R.conj().T
        D2_rot[tj] = arr

    # Evaluate Psi[s, ia, it1, it2] = sqrt(d1 d2 / d0) * sum_{m1, m2} P_{j0}[(m1,m2),(m1,m2')] D1[m1] D2[m2, m2']?
    # Wait: D1 is diagonal in m1! So Tr(P (D1 x D2)) = sum_{m1, m2, m2'} P[(m1,m2), (m1,m2')] * D1[m1] * D2[m2', m2]!
    N_pts = n_a * n_th * n_th
    Psi = np.zeros((n_st, N_pts), dtype=np.float64)
    for si, (t1, t2, t0) in enumerate(states):
        d1, d2, d0 = t1 + 1, t2 + 1, t0 + 1
        P = cg_projector(t1, t2, t0).reshape(d1, d2, d1, d2)
        # Contract over m1 == m1': P_diag1[m1, m2, m2'] = P[m1, m2, m1, m2']
        P_d1 = np.einsum('ijik->ijk', P)  # shape (d1, d2, d2)
        # First contract with D2_rot[t2][ia, it2, m2', m2]:
        # C[ia, it2, m1] = sum_{m2, m2'} P_d1[m1, m2, m2'] * D2_rot[ia, it2, m2', m2]
        C = np.einsum('ijk,abkj->abi', P_d1, D2_rot[t2])  # (n_a, n_th, d1)
        # Multiply by D1[it1, m1] and sum over m1 -> (n_a, n_th1, n_th2)
        val = np.einsum('abi,ci->acb', C, D_diag[t1])
        # Imaginary part should be ~0 because Tr(P (D1 x D2^dag)) is real for SU(2) pseudoreal irreps!
        assert np.max(np.abs(np.imag(val))) < 1e-10, f"imag={np.max(np.abs(np.imag(val)))}"
        Psi[si] = math.sqrt(d1 * d2 / d0) * np.real(val).reshape(N_pts)

    # Verify orthonormality!
    W_haar = np.einsum('a,b,c->abc', w_a, w_th, w_th).reshape(N_pts)
    G_orth = (Psi * W_haar[None, :]) @ Psi.T
    err_orth = float(np.max(np.abs(G_orth - np.eye(n_st))))
    assert err_orth < 1e-9, f"orthonormality err={err_orth}"

    # Build V = exp(beta (cos th1 + cos th2 - 2))
    V_pts = np.einsum('a,b,c->abc', np.ones(n_a), np.exp(beta*(np.cos(th)-1.0)), np.exp(beta*(np.cos(th)-1.0))).reshape(N_pts)
    M_V = (Psi * (W_haar * V_pts)[None, :]) @ Psi.T
    # Kinetic eigenvalue: u_{t1}^3 * u_{t2}^3 * u_{t0}
    u_tab = {k: float(ive(k + 1, beta) / ive(1, beta)) for k in range(max_2j + 3)}
    K_half = np.array([math.sqrt((u_tab[t1]**3) * (u_tab[t2]**3) * u_tab[t0]) for (t1, t2, t0) in states])
    T = (K_half[:, None] * M_V) * K_half[None, :]
    ev = np.sort(np.linalg.eigvalsh(T))[::-1]
    return float(ev[1] / ev[0]), -math.log(float(ev[1] / ev[0])), n_st

def exact_T2P_u1(beta, qmax=4):
    # States (q1, q2) with -qmax <= q1, q2 <= qmax, kinetic eigenvalue u_{|q1|}^3 * u_{|q2|}^3 * u_{|q1 - q2|}!
    # V(th1, th2) = exp(beta cos th1) * exp(beta cos th2) -> matrix element is I_{|q1-q1'|}(b) * I_{|q2-q2'|}(b) / I_0(b)^2!
    qs = [(q1, q2) for q1 in range(-qmax, qmax + 1) for q2 in range(-qmax, qmax + 1)]
    n = len(qs)
    u_tab = {q: float(ive(q, beta) / ive(0, beta)) for q in range(3 * qmax + 2)}
    M_V = np.zeros((n, n))
    for i, (q1, q2) in enumerate(qs):
        for j, (r1, r2) in enumerate(qs):
            M_V[i, j] = u_tab[abs(q1 - r1)] * u_tab[abs(q2 - r2)]
    K_half = np.array([math.sqrt((u_tab[abs(q1)]**3) * (u_tab[abs(q2)]**3) * u_tab[abs(q1 - q2)]) for (q1, q2) in qs])
    T = (K_half[:, None] * M_V) * K_half[None, :]
    ev = np.sort(np.linalg.eigvalsh(T))[::-1]
    return float(ev[1] / ev[0]), -math.log(float(ev[1] / ev[0])), n

print(f"  {'beta_S':6s} | {'beta_U':6s} | {'u_fund':7s} || {'SU2 lam1/0':10s} | {'SU2 m_2P':8s} || {'U1 lam1/0':10s} | {'U1 m_2P':8s} | {'SU2 > U1 gap?':13s}")
print("  " + "-" * 94)
for bs in (0.65, 1.00, 1.50, 2.00, 2.20, 2.40):
    guard(f"t2p_{bs}")
    bu, uf = matched_u1_beta(bs)
    ls, ms, ns = exact_T2P_su2(bs, max_2j=4)
    lu, mu, nu = exact_T2P_u1(bu, qmax=4)
    print(f"  {bs:6.2f} | {bu:6.3f} | {uf:7.5f} || {ls:10.6f} | {ms:8.5f} || {lu:10.6f} | {mu:8.5f} | {str(ms > mu):13s}")

print(f"\nPROBE 22 DONE in {time.time()-t0:.2f}s")
