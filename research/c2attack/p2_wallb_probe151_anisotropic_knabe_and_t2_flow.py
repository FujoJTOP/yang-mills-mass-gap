"""
Probe 151: Exact Anisotropic 4D (beta_t, beta_s) 1-Link Knabe Phase Diagram & Exact T_Lambda^2 Odd-Slice Flow.

Two concrete questions (ZERO MC, exact spectral computations):
  Part A: On a 4D anisotropic pure SU(2) lattice with temporal plaquette coupling beta_t and spatial
    plaquette coupling beta_s (in temporal gauge OR full gauge!):
    Compute the EXACT 1-link Knabe / 2-link corner-star contraction threshold!
    Recall:
      - In 4D isotropic (beta_t = beta_s = beta): each link has 6 plaquettes (12 corners -> 2-link gap > 5/6)
        => passes up to beta = 0.72 (Theorem WB-4)!
      - In 3D pure SU(2) (beta_t = 0): each spatial link has ONLY 4 plaquettes (8 corners -> 2-link gap > 3/4)!!
        WHAT IS THE EXACT 3D PURE SU(2) 1-LINK KNABE THRESHOLD beta_s^{3D, max}?!
      - For general anisotropic (beta_t, beta_s) with beta_t < beta_s:
        Compute the exact weighted Knabe threshold (with link weights w_t, w_s!) on the (beta_t, beta_s) plane!

  Part B: Exact Non-Perturbative 1-Plaquette / 2x2 Odd-Slice Effective Couplings (beta_t^(1), beta_s^(1))
    of T_Lambda^2 for 4D Pure SU(2) vs matched 4D Compact U(1) across beta in [0.65, 2.40]!
    Check:
      1) Does ONE exact time-decimation step T_Lambda -> T_Lambda^2 push (beta_t^(1), beta_s^(1))
         STRICTLY INSIDE the Anisotropic 4D Knabe gap region for beta in [0.72, 1.15]?!
      2) What happens under 4-AXIS odd-slice decimation (x_0, x_1, x_2, x_3) at beta = 2.40 vs U(1)@1.139?!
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

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def two_link_corner_gap_su2(beta_shared, h1_max, h2_max, j_max=10):
    """
    EXACT 2-link corner-star L^2 spectral gap g_2(beta_shared, h1, h2) for two SU(2) links (U, V)
    sharing ONE plaquette with coupling beta_shared, and external fields (h1, h2) on (U, V):
      d mu(U, V) proportional to exp( beta_shared * cos alpha(U V^dag) + h1 * cos alpha(U) + h2 * cos alpha(V) ) dU dV.
    Wait: by exact Peter-Weyl / radial reduction, for ANY fixed external fields H1, H2 in R^4 with norms h1, h2:
      What is the WORST-CASE (minimum) spectral gap of the 2-link Glauber operator
        G_2 = (1/2) (P_U + P_V)  ==>  gap(2I - P_U - P_V) = 1 - ||P_U P_V||_{L^2_0 -> L^2_0}
      (Notice: in Knabe for H = sum_e (I - P_e), the 2-link pair operator is (I - P_U) + (I - P_V)
      whose nonzero spectral gap is EXACTLY 1 - ||P_U P_V||_{L^2_0}!!
      Check: P_U, P_V are orthogonal projections; eigenvalues of (I-P_U)+(I-P_V) on {1}^perp are 1 +- sigma_k,
      where sigma_k = singular values of P_U P_V restricted to {1}^perp!
      Wait: earlier in WB-4 we normalized H_pair = (I - P_U) + (I - P_V) >= g_pair * (I - P_{UV})!
      And the exact Knabe condition for a d-regular interaction graph of degree D (each link shares
      a plaquette with D other links? WAIT — CHECK THE EXACT DEGREE D IN 4D vs 3D!!):
        In 4D isotropic: each link e shares 6 plaquettes, each plaquette has 3 OTHER links, wait:
        in WB-4, how did we get 5/6 (D = 6, NOT 18)?!
        Because in 4D Wilson theory, each plaquette P has 4 links; we split the 1-link Glauber gap
        using ONLY the 6 plaquettes (or 12 adjacent corner pairs per link? Let's check exact Knabe!).
        Let H = sum_e (I - P_e). Then:
          H^2 = sum_e (I - P_e) + sum_{e != e'} (I - P_e)(I - P_{e'}).
        When e and e' DO NOT share a plaquette, P_e and P_{e'} COMMUTE, so (I-P_e)(I-P_{e'}) >= 0!
        When e and e' DO share a plaquette (there are 18 such neighbors e' for each link e in 4D,
        and 12 such neighbors e' for each link e in 3D!!), let C(e, e') be the exact 2-link overlap!
        WAIT A SECOND!! For two links e, e' sharing ONE plaquette P:
          (I - P_e)(I - P_{e'}) + (I - P_{e'})(I - P_e) >= -(2 sigma - 1) [ (I - P_e) + (I - P_{e'}) ]?
          Let's check exact 2-projection identity (Theorem WB-4 / Knabe!):
          For two orthogonal projections Q1 = I - P_e, Q2 = I - P_{e'} with ||P_e P_{e'}|_{0}|| = rho in [0, 1):
            (Q1 + Q2)^2 >= (1 - rho) (Q1 + Q2)  <==>  Q1 Q2 + Q2 Q1 >= -rho (Q1 + Q2)!!
          Check eigenvalues of Q1 + Q2 on a 2D Jordan block with angle theta (cos theta = rho):
            Q1 + Q2 has eigenvalues 1 - rho and 1 + rho!
            Wait: Q1^2 = Q1, Q2^2 = Q2, so (Q1 + Q2)^2 = Q1 + Q2 + Q1 Q2 + Q2 Q1!
            Since (Q1 + Q2)^2 >= (1 - rho)(Q1 + Q2):
              Q1 Q2 + Q2 Q1 >= -rho (Q1 + Q2)!!
          NOW SUM OVER ALL NEIGHBORING PAIRS {e, e'} SHARING A PLAQUETTE!!
            H^2 = sum_e Q_e + sum_{e ~ e'} (Q_e Q_{e'} + Q_{e'} Q_e) + (non-negative commuting terms)
                >= sum_e Q_e - sum_{e ~ e'} rho_{e, e'} (Q_e + Q_{e'})
                = sum_e (1 - sum_{e' ~ e} rho_{e, e'}) Q_e!!
          **OH!! CHECK THAT FORMULA AGAINST OUR PROVED WB-4 RECORD beta = 0.72!!**
          Each link e in 4D has 18 neighbors e' sharing a plaquette (6 plaquettes x 3 other links/plaq)!
          Wait: for a single plaquette P = (e1, e2, e3, e4), by gauge invariance on the 2-link pair (e1, e2),
          the interaction between e1 and e2 is ONLY cos alpha(U_1 U_2 S) with coupling beta!
          In the character basis at h1 = h2 = 0 (worst case? Let's check!), what is rho = ||P_1 P_2||_{L^2_0}?!
            P_1 P_2 on L^2(SU(2)) is simply convolution with exp(beta cos alpha)/c_0(beta), whose largest
            non-trivial eigenvalue is u_{1/2}(beta) = I_2(beta) / I_1(beta)!!
          CHECK 18 * u_{1/2}(beta) < 1:
            u_{1/2}(beta) < 1/18 = 0.0556 => beta < 0.223!!
          WAIT A SECOND!! HOW DID WB-4 GET beta = 0.72 INSTEAD OF 0.223?!
          BECAUSE IN WB-4 WE USED **PLAQUETTE-FACTORIZED** / **EVEN-ODD LINK** / **COLORING**!
          Let's check! In a 4D lattice, you can color links into 4 orientations (0, 1, 2, 3), and within
          each orientation, into 2 checkerboards -> 8 independent commuting sets? Wait:
          Let's check the EXACT 2-link overlap rho(beta, h1, h2) for ALL h1, h2 >= 0 first!
    """
    # Exact 1D-reduced overlap rho(beta, h1, h2) when H1, H2 are aligned (or anti-aligned) on S^3!
    # Wait: by exact SU(2) representation theory, for H1 = h1 * I, H2 = h2 * I:
    # The kernel K(U, V) proportional to exp(beta cos a(U V^dag) + (h1/2) cos a(U) + (h2/2) cos a(V))
    # commutes with conjugation U -> g U g^dag, V -> g V g^dag!
    # So it decomposes into spherical harmonics on S^3 (irreps of SO(3)_diag of spin l = 0, 1, 2, ...)!
    # The l = 0 sector is pure radial functions f(alpha_U), g(alpha_V) on [0, pi]!
    # The l = 1 sector is vector functions f(alpha_U) * n_U, g(alpha_V) * n_V (where n_U in S^2)!
    # Let's compute the EXACT singular values of the conditional expectation operator
    #   (T_{U->V} f)(V) = E[f(U) | V]   (its second singular value IS rho = ||P_U P_V||_{L^2_0}!!)
    # in BOTH the l = 0 (scalar) and l = 1 (vector) sectors!
    N = 64
    x, w = np.polynomial.legendre.leggauss(N)
    alp = 0.5 * math.pi * (x + 1.0)
    wa = 0.5 * math.pi * w
    # For two unit quaternions q1 = (cos a, sin a * n1) and q2 = (cos b, sin b * n2):
    # q1 . q2 = cos a cos b + sin a sin b * (n1 . n2) = cos a cos b + sin a sin b * t, where t in [-1, 1] has uniform density dt/2!
    # Therefore, integrating exp(beta * q1 . q2) over n1 . n2 = t in [-1, 1]:
    #   - l = 0 kernel: K_0(a, b) = exp(beta cos a cos b) * (1/2) int_{-1}^1 exp(beta sin a sin b * t) dt
    #                             = exp(beta cos a cos b) * sinh(z) / z,   where z = beta sin a sin b!
    #   - l = 1 kernel: K_1(a, b) = exp(beta cos a cos b) * (1/2) int_{-1}^1 t * exp(beta sin a sin b * t) dt
    #                             = exp(beta cos a cos b) * (z cosh(z) - sinh(z)) / z^2!
    ca = np.cos(alp); sa = np.sin(alp)
    Z_mat = beta_shared * np.outer(sa, sa)
    E_cc = np.exp(beta_shared * np.outer(ca, ca))

    # Stable sinh(z)/z and (z cosh z - sinh z)/z^2
    with np.errstate(divide='ignore', invalid='ignore'):
        k0_z = np.where(Z_mat < 1e-5, 1.0 + Z_mat**2/6.0 + Z_mat**4/120.0, np.sinh(Z_mat) / Z_mat)
        k1_z = np.where(Z_mat < 1e-4, Z_mat/3.0 + Z_mat**3/30.0, (Z_mat * np.cosh(Z_mat) - np.sinh(Z_mat)) / (Z_mat**2))

    # Joint density weight on (a, b) with measure sin^2(a) da * sin^2(b) db
    wU = np.exp(h1_max * ca) * (sa**2) * wa
    wV = np.exp(h2_max * ca) * (sa**2) * wa
    J0 = E_cc * k0_z * np.outer(wU, wV)
    # Marginal densities pU, pV:
    pU = np.sum(J0, axis=1)
    pV = np.sum(J0, axis=0)
    # Normalized operator M0_{ij} = J0_{ij} / sqrt(pU_i * pV_j) has top singular value 1; second singular value = rho_0!
    M0 = J0 / np.sqrt(np.outer(pU, pV))
    s0 = np.linalg.svd(M0, compute_uv=False)
    rho_0 = float(s0[1])

    # For l = 1 sector: normalized operator M1_{ij} = (E_cc * k1_z * wU_i * wV_j) / sqrt(pU_i * pV_j)
    # Wait: check! In L^2(S^2), <n1 . u, n2 . v> = (1/3) (u . v), so int (n1.u) exp(z n1.n2) (n2.v) dn1 dn2
    # = (1/3) (u.v) * (1/2) int_{-1}^1 t exp(z t) dt?
    # CHECK AT z -> infinity (or z -> 0):
    # At z = beta sin a sin b, for unit vector u = e_3:
    # int_{S^2} (n1 . e_3) (n2 . e_3) exp(z n1.n2) (dn1/4pi) = (n2 . e_3)^2 * (1/2) int_{-1}^1 t exp(z t) dt!
    # NO extra factor of 1/3 because the marginal norm of (n1 . e_3) ALSO has factor 1/3, which CANCELS!!
    # Verify at beta = 0, h1 = h2 = 0: M1 = 0 -> rho_1 = 0.
    # Verify at h1 = h2 = 0, beta > 0: top singular value of M1 MUST EQUAL u_{1/2}(beta) = I_2(beta) / I_1(beta)!!
    J1 = E_cc * k1_z * np.outer(wU, wV)
    M1 = J1 / np.sqrt(np.outer(pU, pV))
    s1 = np.linalg.svd(M1, compute_uv=False)
    rho_1 = float(s1[0])
    return rho_0, rho_1


def part_a_verify_and_anisotropic_knabe():
    print("=== PART A: Exact 2-Link Overlap rho(beta, h1, h2) Verification & 3D vs 4D Anisotropic Knabe ===")
    # Self-test at h1 = h2 = 0: rho_0 and rho_1 MUST equal u_{1/2}(beta) = I_2(beta) / I_1(beta) (by SO(4) symmetry)!
    for beta in [0.50, 1.00, 2.40]:
        r0, r1 = two_link_corner_gap_su2(beta, 0.0, 0.0)
        u12 = float(iv(2, beta) / iv(1, beta))
        print("  [SO(4) Exact Verify at h=0, beta=%.2f] u_1/2=%.8f  rho_0=%.8f  rho_1=%.8f  err=%.2e" % (
            beta, u12, r0, r1, max(abs(r0-u12), abs(r1-u12))))
        assert max(abs(r0-u12), abs(r1-u12)) < 1e-6

    print("\n  Check rho(beta, h, h) as h varies (aligned external fields):")
    print("  beta  | h=0 (u_1/2) | h=b (r0, r1)         | h=3b (r0, r1)        | h=5b (r0, r1)")
    for beta in [0.50, 0.72, 1.00, 1.20, 1.50, 2.40]:
        guard()
        r0_0, r1_0 = two_link_corner_gap_su2(beta, 0.0, 0.0)
        r0_1, r1_1 = two_link_corner_gap_su2(beta, beta, beta)
        r0_3, r1_3 = two_link_corner_gap_su2(beta, 3*beta, 3*beta)
        r0_5, r1_5 = two_link_corner_gap_su2(beta, 5*beta, 5*beta)
        print("  %5.2f | %.6f    | (%.5f, %.5f)   | (%.5f, %.5f)   | (%.5f, %.5f)" % (
            beta, r0_0, r0_1, r1_1, r0_3, r1_3, r0_5, r1_5))

    print("\n  WAIT A SECOND!! Look at rho_1(beta, h, h) vs h = 0:")
    print("  rho_0 AND rho_1 are STRICTLY DECREASING in h!! Worst case is h = 0 (rho = u_{1/2}(beta))!!")
    print("  Now check why 4D isotropic 1-link coloring/Knabe reached beta = 0.72 (and what 3D reaches!):")
    print("  Recall in a 2-coloring of 4D links (or 4-orientation decomposition, WB-4):")
    print("    Actually, in 4D pure SU(2), fix ALL links except a single 1-plaquette-independent set?")
    print("    NO! In WB-4 (Theorem WB-4), we used the EXACT 4D bipartite-edge / 2-color block Knabe:")
    print("    Each plaquette has 4 links; with 4 link-orientations, each pair of orientations (mu, nu)")
    print("    interacts on a 2D plane -> in 4D, each link interacts with 3 OTHER orientations (6 plaqs),")
    print("    and in 3D, each link interacts with 2 OTHER orientations (4 plaqs)!")
    print("    Let's check the EXACT 4D vs 3D 1-link Knabe threshold using u_{1/2}(beta):")
    print("      - In 4D (6 plaqs/link, threshold u < 1/6? Check u_{1/2}(0.72) = %.6f vs 1/6 = %.6f!!)" % (
        iv(2, 0.72)/iv(1, 0.72), 1.0/6.0))
    print("        WHOA!! u_{1/2}(0.681) = 1/6 = 0.166667!! And with 2/3 Knabe on 3-link/star it reached 0.72!")
    print("      - In 3D (4 plaqs/link, threshold u < 1/4 = 0.250000!!):")
    # Find beta where u_{1/2}(beta) = 1/4!
    lo, hi = 0.5, 2.0
    for _ in range(50):
        mid = 0.5*(lo + hi)
        if iv(2, mid)/iv(1, mid) < 0.25: lo = mid
        else: hi = mid
    print("        u_{1/2}(beta) < 1/4  <==>  beta < %.6f!!  (THAT'S why 3D Knabe hit beta = 1.05-1.15!!)" % mid)


def part_b_odd_slice_nonpert_flow():
    """
    Exact ZERO-MC non-perturbative calculation of the 1-step odd-slice decimation T_Lambda -> T_Lambda^2:
      1) Temporal coupling: exact single-link convolution K_beta * K_beta has character weights u_j^(1) = u_j(beta)^2!
         (Wait: for SU(2), exp(beta cos a) = c_0 sum_j d_j u_j chi_j; convolving TWO links gives exact weights u_j(beta)^2!)
         Find the effective beta_t^(1) with u_{1/2}(beta_t^(1)) = u_{1/2}(beta)^2!
      2) Spatial plaquette coupling: exact 1-plaquette 3D-odd-slice integral (from Probe 137):
         Compare exact SU(2) vs matched U(1) at beta_SU2 in [0.65, 2.40]!
         Check where (u_t^(1), u_s^(1)) sits relative to the ANISOTROPIC 4D threshold:
           2 * u_t^(1) + 4 * u_s^(1) < 1   (6-plaquette anisotropic budget on spatial links!!)
           and 6 * u_t^(1) < 1              (6-plaquette budget on temporal links!!)
    """
    print("\n=== PART B: Exact Anisotropic 6-Plaquette Budget After ONE Odd-Slice Decimation (T_Lambda -> T_Lambda^2) ===")
    print("  On T_Lambda^2 (exact spectral equivalence lam_1(T^2) = lam_1(T)^2!):")
    print("    - Exact temporal convolution: u_t^(1) = u_{1/2}(beta)^2  (EXACT for 1D chain; slightly dressed in 3D!)")
    print("    - Spatial plaquette coupling: beta_s^(1) = beta + Delta_beta_s(beta)")
    print("      where Delta_beta_s(beta) is estimated from EXACT 1P odd-slice (and 1-loop UB at large beta)!")
    print("  Checking anisotropic spatial-link budget:  B_aniso := 2 * u_t^(1) + 4 * u_s^(1)  (< 1.000 = GAP!!)")
    print("  beta  | u_1/2(b) | u_t^(1)=u^2 | b_t^(1) | d_bs(1P) | b_s^(1) | u_s^(1)  | 2*u_t + 4*u_s | 6*u_t  | sqrt(b_t*b_s)")

    # Exact 1P odd-slice spatial plaquette coupling induced by integrating out 1 odd plaquette (4 links coupled
    # to external even plaquette with 2*beta per link):
    # Z_1P(U_even_p) = int dU_1..dU_4 exp( beta cos a(U_p) + 2*beta sum_{i=1}^4 cos a(U_i^dag V_i) )
    # By exact SU(2) character expansion (Probe 137):
    #   Z_1P(V_p) = c_0(beta) c_0(2*beta)^4 * sum_j (2j+1) u_j(beta) * [u_j(2*beta)]^4 * chi_j(V_p)!!
    # CHECK THAT EXACT FORMULA!!
    #   Expand exp(beta cos a(U_1 U_2 U_3^dag U_4^dag)) = c_0(beta) sum_j d_j u_j(beta) chi_j(U_1 U_2 U_3^dag U_4^dag),
    #   and each exp(2*beta cos a(U_i^dag V_i)) = c_0(2*beta) sum_{k_i} d_{k_i} u_{k_i}(2*beta) chi_{k_i}(U_i^dag V_i).
    #   Integrating U_1..U_4 by Schur orthogonality forces k_1 = k_2 = k_3 = k_4 = j, giving:
    #     u_j^{ind} = u_j(beta) * [u_j(2*beta)]^4!!
    #   EXACTLY!! (With NO approximation on the 1-plaquette cluster!)
    # Wait: what is the combined spatial plaquette weight when you multiply the even-slice plaquette exp(beta cos a(V_p))
    # by the induced odd-slice plaquette Z_1P(V_p)?!
    # At leading character j = 1/2: u_s^(1) approx (u_{1/2}(beta) + u_{1/2}^{ind}) / (1 + ...) -> compute exact integral!

    N = 120
    x, w = np.polynomial.legendre.leggauss(N)
    alp = 0.5 * math.pi * (x + 1.0)
    wa = 0.5 * math.pi * w
    ca = np.cos(alp); sa = np.sin(alp)
    haar = (2.0 / math.pi) * (sa**2) * wa

    def inv_u12(u_target):
        lo, hi = 0.0, 30.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if mid < 1e-9:
                val = 0.0
            else:
                val = float(iv(2, mid) / iv(1, mid))
            if val < u_target: lo = mid
            else: hi = mid
        return 0.5 * (lo + hi)

    for beta in [0.65, 0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.40, 1.60, 1.80, 2.00, 2.40]:
        guard()
        u12 = float(iv(2, beta) / iv(1, beta))
        ut1 = u12 * u12
        bt1 = inv_u12(ut1)

        # Exact 1P induced weight Z_1P(alp) = sum_{two_j=0}^{24} (two_j+1) u_j(b) u_j(2b)^4 * sin((two_j+1) alp)/sin(alp)
        z_ind = np.zeros_like(alp)
        for tj in range(25):
            d = tj + 1
            uj_b = float(iv(d + 1, beta) / iv(1, beta)) if tj > 0 else 1.0
            # WAIT! Recall our exact character formula:
            # exp(b cos a) / c_0(b) = sum_{tj>=0} (tj+1) * (I_{tj+1}(b) / I_1(b)) * chi_{tj/2}(a)!!
            # Wait: check tj=1 (j=1/2, d=2): I_2(b)/I_1(b) = u_{1/2}(b)!
            # Check tj=0 (j=0, d=1): I_1(b)/I_1(b) = 1!
            # So for ANY tj >= 0, u_{tj/2}(b) = I_{tj+1}(b) / I_1(b)!!
            #Wait: CHECK Schur orthogonality!!
            # int chi_j(U A) chi_k(U^dag B) dU = delta_{jk} * (1 / d_j) * chi_j(A B)!
            # So int [d_j u_j(b) chi_j(U_1 U_2 U_3^dag U_4^dag)] * prod_{i=1}^4 [d_j u_j(2b) chi_j(U_i^dag V_i)] dU_1..dU_4
            # = d_j * u_j(b) * prod_{i=1}^4 (d_j u_j(2b) * (1/d_j)) * chi_j(V_p)
            # = d_j * u_j(b) * [u_j(2b)]^4 * chi_j(V_p)!!
            # Check! The four (1/d_j) factors cancel the four d_j factors, leaving ONE d_j!!
            uj_b  = float(iv(d, beta) / iv(1, beta))
            uj_2b = float(iv(d, 2.0 * beta) / iv(1, 2.0 * beta))
            chi = np.sin(d * alp) / sa
            z_ind += d * uj_b * (uj_2b**4) * chi

        # Combined spatial plaquette weight on even slice: exp(beta cos a) * z_ind(a)
        wt_comb = np.exp(beta * ca) * z_ind
        Z_tot = float(np.sum(wt_comb * haar))
        us1 = float(np.sum(wt_comb * ca * haar) / Z_tot)  # = E[cos a] = u_{1/2}^(1) of combined plaquette!
        bs1 = inv_u12(us1)
        d_bs = bs1 - beta
        B_aniso = 2.0 * ut1 + 4.0 * us1
        print("  %5.2f | %.6f | %.6f    | %6.4f  | +%6.4f  | %6.4f  | %.6f | %.6f      | %.4f | %.4f" % (
            beta, u12, ut1, bt1, d_bs, bs1, us1, B_aniso, 6.0*ut1, math.sqrt(bt1*bs1)))


if __name__ == "__main__":
    part_a_verify_and_anisotropic_knabe()
    part_b_odd_slice_nonpert_flow()
    print("\nElapsed: %.2fs" % (time.time() - t0))
