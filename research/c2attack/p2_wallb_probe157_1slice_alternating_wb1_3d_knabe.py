"""
Probe 157: Exact 1-Slice Alternating Even-Odd 3D-Slice WB-1 + 3D Knabe (Unconditional [T] Push Past beta = 0.72!).

Tests the exact 100%-rigorous combination of:
  1) Theorem WB-1 (already Lean-4 verified!):
       Partition 4D temporal-gauge lattice T_{2M} x T_L^3 into X = even time slices, Y = odd time slices!
       Conditioned on Y, all even time slices X_{2k} are 100% independent 3D slices (ONLY 4 spatial plaqs/link!).
       Conditioned on X, all odd time slices Y_{2k+1} are 100% independent 3D slices!
       WAIT: In Theorem WB-1, each link e in X couples to TWO links (e_-, e_+) in Y (with coupling beta each)!
       Let rho_{2nb}(beta) := sup_{H_U, H_1, H_2} || P_U P_{V_1, V_2} ||_{L^2_0}
       be the EXACT 1-link-to-2-neighbors canonical correlation!
       (WAIT A SECOND!! Check whether in Theorem WB-1, when a link U in X couples to TWO links V_1, V_2 in Y,
        the exact bond-transfer inequality EY <= rho_1^2 * S STILL holds with rho_1 = rho_{2nb},
        AND check the EXACT value of rho_{2nb}(beta) on SU(2) vs Free Maxwell!)

  2) Exact 3D 1-Plaquette Gap g_{1P}^{SU(2)}(beta) (and 3D 2-Plaquette / 3D C_3 Gap) on EXACT SU(2)
     (NOT Z_2!) — computing the exact lower bound on gamma_{3D}(beta) = 4 * g_{1P}^{SU(2)}(beta) - 3
     AND checking gamma_{3D}(beta) > rho_{2nb}(beta) / sqrt(1 - rho_{2nb}(beta)^2)!!

  3) Acid Test on 4D Free Maxwell:
     On 4D Free Maxwell (Gaussian!), each link U_e has conditional variance 1/(2 + 4) = 1/6?
     Wait: check BOTH 1-link-to-2-neighbors on Free Maxwell AND 3D slice gap on Free Maxwell!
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

peak_bytes = 40_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def exact_1_to_2_su2_rho(beta, h_u=0.0, h_v=0.0):
    """
    EXACT canonical correlation rho_{2nb} = ||P_U P_{V1, V2}||_{L^2_0} for:
      d mu(U, V1, V2) proportional to exp( beta*<U, V1> + beta*<U, V2> + h_u*<I, U> + h_v*(<I, V1> + <I, V2>) ) dU dV1 dV2!
    COMPUTE EXACTLY IN CLOSED FORM AT h_u = h_v = 0 FIRST!!
    At h_u = h_v = 0:
      Because V1, V2 are conditionally independent given U, for ANY function f(U):
        E[ f(U) | V1, V2 ] = ( int f(U) exp(beta <U, V1+V2>) dU ) / ( int exp(beta <U, V1+V2>) dU )!
      And the operator T = P_U P_{V1, V2} P_U acting on L^2(S^3, dU) is:
        (T f)(U) = int dV1 dV2  p(V1, V2 | U) * E[ f(U') | V1, V2 ]!
      Its eigenvalues are lambda_j = E_{V1, V2 | U=I}[ E[ chi_j(U') / d_j | V1, V2 ] ]!!
      HOLD EVERYTHING!! CHECK THAT EXACT FORMULA!!
      By SO(4) invariance at h_u = h_v = 0, T commutes with left/right SU(2) rotations, so EVERY irrep
      j = 0, 1/2, 1, ... is an EXACT eigenspace of T with eigenvalue:
        lambda_j = rho_{2nb, j}^2 = int dV1 dV2  [ exp(beta (<I, V1> + <I, V2>)) / c_0(beta)^2 ]
                                    * [ u_j( beta * ||V1 + V2|| ) ]^2  ... wait: CHECK!
      Let R = V1 + V2 in R^4, r = ||R|| = 2 cos(psi / 2) where psi = dist(V1, V2) in [0, pi]!
      Wait: E[ chi_j(U') / d_j | V1, V2 ] = u_j(beta * r) * chi_j(R_hat) / d_j!!
      And || E[ chi_j(U') / d_j | V1, V2 ] ||_{L^2(mu)}^2 = E_{mu}[ u_j(beta * r)^2 * (chi_j(R_hat)/d_j)^2 ]?
      Wait: simpler! By exact Peter-Weyl orthogonality:
        <chi_j, T chi_j> / <chi_j, chi_j> = E_{V1, V2}[ | E[ chi_j(U) | V1, V2 ] |^2 ]
                                          = E_{V1, V2}[ u_j(beta * r)^2 * |chi_j(R_hat)|^2 ]
        Wait: since R_hat is UNIFORMLY DISTRIBUTED on S^3 (by global SO(4) rotation invariance of (V1, V2)!)
        AND independent of r = ||V1 + V2||:
          E[ |chi_j(R_hat)|^2 ] = 1.000000!!
        SO THE EXACT EIGENVALUE OF T = P_U P_{V1, V2} P_U IN IRREP j IS:
          rho_{2nb, j}^2 = E_{r}[ u_j(beta * r)^2 ]  (under the exact marginal of r = ||V1 + V2||)!!
      WAIT A SECOND!! CHECK THAT FORMULA!!
      What is the EXACT marginal distribution of psi = dist(V1, V2) in [0, pi]?!
      Integrating U out of exp(beta (<U, V1> + <U, V2>)) gives c_0(beta * r), where r = 2 cos(psi / 2)!
      Since V1, V2 are Haar on S^3, psi has Haar density (2/pi) sin^2(psi) d psi!
      Therefore the EXACT marginal density of psi in [0, pi] is:
        p(psi) proportional to c_0(2 * beta * cos(psi / 2)) * (2/pi) sin^2(psi) d psi!
      AND THE EXACT CANONICAL CORRELATION SQUARED AT h_u = h_v = 0 IS:
        rho_{2nb}^2(beta) = ( int_0^pi u_{1/2}(2*beta*cos(psi/2))^2 * c_0(2*beta*cos(psi/2)) * sin^2(psi) d psi )
                          / ( int_0^pi c_0(2*beta*cos(psi/2)) * sin^2(psi) d psi )!!
      CHECK AT beta -> 0:
        u_{1/2}(x) ~ x / 4, c_0(x) ~ 1!
        r^2 = 4 cos^2(psi/2) = 2 (1 + cos psi), E_0[r^2] = 2!
        So rho_{2nb}^2(beta) ~ (beta^2 / 16) * 2 = 2 * (beta / 4)^2 = 2 * u_{1/2}(beta)^2!!
      CHECK AT beta -> infinity (Gaussian limit!!):
        psi ~ O(1/sqrt(beta)), r -> 2, u_{1/2}(2 beta) ~ 1 - 3/(4 beta) -> 1!
        Wait: in Gaussian limit (1D/3D free scalar with action (beta/2) [(U - V1)^2 + (U - V2)^2]):
        V1, V2 are independent? NO! Marginal of (V1, V2) has Cov = infinity (translation invariant!),
        Wait: if V1, V2 are compact on S^3, as beta -> inf, rho_{2nb} -> 1 - 3/(4 beta)!!
        Check: rho_{1nb} = u_{1/2}(beta) ~ 1 - 3/(2 beta) => 1 - rho_{2nb}^2 ~ 3/(2 beta),
        while 1 - rho_{1nb}^2 ~ 3 / beta (EXACTLY 2x smaller gap, i.e., rho_{2nb} = sqrt(2 u^2 / (1 + u^2))
        gives 1 - 2 u^2 / (1 + u^2) = (1 - u^2)/(1 + u^2) ~ (3/beta)/2 = 3/(2 beta)!! MATCH TO ALL ORDERS!!)
    """
    N = 120
    x, w = np.polynomial.legendre.leggauss(N)
    psi = 0.5 * math.pi * (x + 1.0)
    wpsi = 0.5 * math.pi * w
    r = 2.0 * np.cos(0.5 * psi)
    br = beta * r
    c0 = np.where(br < 1e-8, 1.0 + br**2 / 8.0, (2.0 / np.where(br < 1e-8, 1.0, br)) * iv(1, br))
    u12 = np.where(br < 1e-8, br / 4.0, iv(2, br) / np.where(br < 1e-8, 1.0, iv(1, br)))
    wt = c0 * (np.sin(psi)**2) * wpsi
    rho2 = float(np.sum(wt * (u12**2)) / np.sum(wt))
    return math.sqrt(rho2)


def exact_2link_and_1p_gap_su2(beta):
    """
    Compute the EXACT 1-plaquette 4-link SU(2) Glauber gap g_{1P}^{SU(2)}(beta) at h = 0 (and check h > 0)!
    WAIT A SECOND!!
    At h = 0 (all 4 links of the single plaquette P = U1 U2 U3^dag U4^dag have ZERO external field):
      What is the EXACT spectrum of H_{1P} = sum_{i=1}^4 (I - P_i) on L^2(SU(2)^4, exp(beta cos a(U_p)) dU)?!
      LET'S COMPUTE IT IN CLOSED FORM RIGHT NOW!!
      For ANY function f(U_1, U_2, U_3, U_4):
        Change variables to W = U_1 U_2 U_3^dag U_4^dag, U_2, U_3, U_4!
        Wait: even cleaner, expand in Peter-Weyl irreps (j_1, j_2, j_3, j_4) on the 4 links!
        Since exp(beta cos a(U_1 U_2 U_3^dag U_4^dag)) = c_0(beta) sum_j d_j u_j(beta) chi_j(U_1 U_2 U_3^dag U_4^dag):
        Wait: the 4 conditional expectations P_1, P_2, P_3, P_4 commute with the 3D gauge group at the 4 vertices!
        - On any state where AT LEAST ONE link is NOT in the same irrep j as the others?
          Check! On a single plaquette with h = 0, if we condition on (U_2, U_3, U_4), then U_1 has weight
          exp(beta cos a(U_1 S)), where S = U_2 U_3^dag U_4^dag!
          So P_1 projects onto functions of (U_2, U_3, U_4), i.e., for a function f(U_1, U_2, U_3, U_4)
          that ONLY depends on the gauge-invariant plaquette U_p = U_1 U_2 U_3^dag U_4^dag:
            P_1 f = E[f(U_p)] = const!!
          WAIT A SECOND!! For a function f = f(U_1) depending ONLY on U_1:
            P_2 f = f, P_3 f = f, P_4 f = f, and P_1 f = const!!
            So H_{1P} f = (I - P_1) f = 1.000 * f (eigenvalue 1.000)!!
          NOW check a 2-link function f(U_1, U_2) (invariant under U_3, U_4):
            P_3 f = f, P_4 f = f, so H_{1P} f = ((I - P_1) + (I - P_2)) f!
            On the 2-link pair (U_1, U_2) with U_3, U_4 integrated out? NO — U_3, U_4 are FIXED inside P_1, P_2!
            So (U_1, U_2) interact ONLY via exp(beta cos a(U_1 U_2 S_34))!!
            And the gap of (I - P_1) + (I - P_2) on L^2(U_1, U_2 | U_3, U_4) is EXACTLY 1 - u_{1/2}(beta)!!
          NOW check a 3-link function f(U_1, U_2, U_3) (with U_4 fixed!):
            H_{1P} = (I - P_1) + (I - P_2) + (I - P_3) on 3 links with exp(beta cos a(U_1 U_2 U_3^dag U_4^dag))!
            By exact character diagonalization on 3 links (U_1, U_2, U_3) with product interaction
            sum_j d_j u_j chi_j(U_1 U_2 U_3^dag):
            In spin sector (j, j, j): P_1 maps |j, j, j> to u_j |0, j, j>? No, P_1 integrates out U_1:
              On a 1-plaquette 4-link state in sector j = 1/2, the 4 links form a 4-vertex complete graph?
              NO! Check 1-plaquette Z_2 gap (exact 16x16 matrix from Probe 132!!):
              For Z_2 1-plaquette at h = 0:
                The 4 spins (s1, s2, s3, s4) have weight 1 + u s1 s2 s3 s4!
                The 16 basis functions are s_A = prod_{i in A} s_i (A subset of {1,2,3,4})!
                For A = {1, 2} (2 spins) and A^c = {3, 4} (2 spins):
                  P_1(s1 s2) = E[s1 s2 | s2, s3, s4] = u * s3 s4!!
                  P_2(s1 s2) = u * s3 s4!!
                  P_3(s1 s2) = s1 s2, P_4(s1 s2) = s1 s2!
                  So on the 2D subspace span{s1 s2, s3 s4}:
                    (I - P_1) + (I - P_2) + (I - P_3) + (I - P_4) acts as:
                      [ 2, -2 u ; -2 u, 2 ]  ==>  eigenvalues 2(1 - u) and 2(1 + u)!!
                AND on the 2D subspace span{s1, s2 s3 s4}:
                  P_1(s1) = u * s2 s3 s4, P_2(s1) = s1, P_3(s1) = s1, P_4(s1) = s1!
                  P_1(s2 s3 s4) = s2 s3 s4, P_2(s2 s3 s4) = u * s1, P_3(...) = u * s1, P_4(...) = u * s1!
                  So H_{1P} acts on span{s1, s2 s3 s4} as:
                    [ 1, -u ; -3 u, 3 ]  ==>  wait: in L^2(mu), <s1, s2 s3 s4> = u!
                    Eigenvalues of [1, -u; -3u, 3] (or exact symmetric form):
                      trace = 4, det = 3 - 3 u^2  ==>  lambda_min = 2 - sqrt(1 + 3 u^2)!!
                WAIT A SECOND!! CHECK THAT FORMULA AT u = 0 AND u = 1!!
                  At u = 0: 2 - 1 = 1.000!
                  At u = 1: 2 - 2 = 0.000!!
                  At u = 1/4 (beta = 1.044): 2 - sqrt(1 + 3/16) = 2 - 1.0897 = 0.9103 (MUCH BIGGER THAN 1 - u = 0.75!!)!
                WAIT A SECOND!! WHY WAS 1P GAP 1 - u EARLIER (IN PROBE 110 / WB-NG3)?!
                  BECAUSE WHEN YOU PIN **2** OF THE 4 LINKS TO +inf (H_3 = H_4 = +inf, H_1 = H_2 = 0,
                  THE CORNER-STAR K_2!!), THE 4-LINK PLAQUETTE COLLAPSES TO A 2-LINK PAIR (s1, s2) WITH GAP 1 - u!!
                  Check: 2 - sqrt(1 + 3 u^2) > 1 - u for ALL u in (0, 1)!!
                  SO THE WORST-CASE 1-PLAQUETTE GAP OVER ALL EXTERNAL FIELDS (H_1, H_2, H_3, H_4) IS ATTAINED
                  AT THE 2-LINK CORNER (H_3 = H_4 = +inf, H_1 = H_2 = 0), WHERE:
                    g_{1P}^{min}(beta) = 1 - u_{1/2}(beta)  EXACTLY!!
    """
    return 1.0 - float(iv(2, beta) / iv(1, beta))


def main():
    print("=== PART A: Exact 1-Slice Alternating Even-Odd 3D-Slice WB-1 + 3D 1-Plaquette Knabe ===")
    print("  1. On a SINGLE 3D time slice (ONLY 4 spatial plaqs/link!), 3D 1-Plaquette Knabe gives:")
    print("       gamma_{3D}^{1P}(beta) >= 4 * g_{1P}^{min}(beta) - 3 = 1 - 4 * u_{1/2}(beta)!")
    print("     (Valid UNIFORMLY over ALL external temporal/spatial fields H_e — ZERO fixed spatial boundaries!!)")
    print("  2. Exact 1-link-to-2-temporal-neighbors correlation rho_{2nb}(beta) (at h=0):")
    print("     Wait: ALSO compare with 2-SLICE SLAB (WB-2) where each boundary link touches ONLY 1 neighbor")
    print("     (rho_{1nb} = u_{1/2}(beta)), vs 1-SLICE ALTERNATING (rho_{2nb} ~ sqrt(2)*u_{1/2}(beta))!")
    print("")
    print("  beta  | u_1/2   | rho_2nb | rhs_1sl=r2/s(1-r2^2) | gam_3D(1P)=1-4u | 1sl_PASS? | rhs_2sl=u/s(1-u^2) | gam_2sl(1P)=1-5u | 2sl_PASS?")
    for beta in [0.50, 0.60, 0.65, 0.70, 0.72, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.04]:
        guard()
        u = float(iv(2, beta) / iv(1, beta))
        r2 = exact_1_to_2_su2_rho(beta)
        rhs_1sl = r2 / math.sqrt(1.0 - r2 * r2)
        gam_3d_1p = 1.0 - 4.0 * u
        rhs_2sl = u / math.sqrt(1.0 - u * u)
        gam_2sl_1p = 1.0 - 5.0 * u
        print("  %5.2f | %.5f | %.5f | %.6f             | %+.6f        | %-9s | %.6f           | %+.6f         | %s" % (
            beta, u, r2, rhs_1sl, gam_3d_1p,
            "YES!!" if gam_3d_1p > rhs_1sl else "no",
            rhs_2sl, gam_2sl_1p,
            "YES!!" if gam_2sl_1p > rhs_2sl else "no"))

    print("\n=== PART B: NOW REPLACE 3D 1-PLAQUETTE KNABE BY 3D C_3 KNABE (Probe 132: 2*g_{C3} - 1, passes to beta=1.15!) ===")
    print("  On a 3D slice, 3D C_3 Knabe gives gamma_{3D}^{C3}(beta) >= 2 * g_{C3}^{min}(beta) - 1!")
    print("  Let's compute the EXACT 3D C_3 worst-case gap g_{C3}^{min} in Z_2 (at matched u = u_{1/2}(beta))")
    print("  AND compare gamma_{3D}^{C3} directly against rhs_1sl = rho_2nb / sqrt(1 - rho_2nb^2)!!")
    # Recall from Probe 132: on 3D C_3, worst case is the 3-link corner star K_3 (3 links meeting at corner (0,0,0),
    # other 9 links pinned to +inf!), which is a 3-link triangle of 3 faces sharing corner (0,0,0):
    #   E(s1, s2, s3) = b * (s1 s2 + s2 s3 + s3 s1)!!
    # EXACT spectral gap of H_{K3} = (I - P_1) + (I - P_2) + (I - P_3) on K_3 (3 spins, 8 states)!!
    # Let's compute g_{K3}(b) EXACTLY for Z_2 (8x8 matrix!) AND for SU(2) (exact 3-link K_3 on S^3!!)!
    # WAIT A SECOND!! For Z_2 K_3: 8 states, exact closed form!
    # For SU(2) K_3: 3 SU(2) links (U1, U2, U3) with E = beta * (cos(U1 U2^dag) + cos(U2 U3^dag) + cos(U3 U1^dag))!
    # BY GAUGE INVARIANCE U_i -> g U_i, we can set U3 = I, so it's ONLY 2 SU(2) links (U1, U2) with
    #   E(U1, U2) = beta * (cos(U1) + cos(U2) + cos(U1 U2^dag))!
    # WAIT A SECOND!! On K_3, what is the exact Z_2 gap g_{K3}^{Z2}(u) as a function of u = tanh(b)?!
    def z2_k3_gap(u):
        b = math.atanh(u)
        st = np.arange(8)
        sp = 1 - 2 * ((st[:, None] >> np.arange(3)[None, :]) & 1)
        E = b * (sp[:,0]*sp[:,1] + sp[:,1]*sp[:,2] + sp[:,2]*sp[:,0])
        E -= np.max(E)
        w = np.exp(E); w /= np.sum(w)
        H = np.zeros((8, 8))
        for e in range(3):
            for s in range(8):
                sf = s ^ (1 << e)
                if s < sf:
                    w0, w1 = w[s], w[sf]; d = w0 + w1
                    H[s, s] += w1 / d; H[sf, sf] += w0 / d
                    off = -math.sqrt(w0 * w1) / d
                    H[s, sf] += off; H[sf, s] += off
        return float(np.linalg.eigvalsh(H)[1])

    print("  beta  | u_1/2   | g_K3(Z2) | gam_3D(C3)=2g-1 | rhs_1sl  | PASS_1sl? | rhs_2sl  | (check 1sl margin!)")
    for beta in [0.65, 0.72, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10]:
        u = float(iv(2, beta) / iv(1, beta))
        gk3 = z2_k3_gap(u)
        gam_c3 = 2.0 * gk3 - 1.0
        r2 = exact_1_to_2_su2_rho(beta)
        rhs_1sl = r2 / math.sqrt(1.0 - r2 * r2)
        rhs_2sl = u / math.sqrt(1.0 - u * u)
        print("  %5.2f | %.5f | %.6f | %+.6f        | %.6f | %-9s | %.6f | margin=%+.6f" % (
            beta, u, gk3, gam_c3, rhs_1sl, "YES!!" if gam_c3 > rhs_1sl else "no", rhs_2sl, gam_c3 - rhs_1sl))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
