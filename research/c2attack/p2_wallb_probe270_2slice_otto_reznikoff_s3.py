"""
Probe 270 (100% ZERO MONTE CARLO — Testing 2-Slice Slab Otto-Reznikoff (rho_{2-slice} > beta)
           on Continuous S^3 = SU(2) vs S^1 = U(1) Across beta in [0.85, 2.40]!):
  WHY THIS COULD BE A MASSIVE NEW-MATHEMATICS BREAKTHROUGH:
    In 1-Slice Otto-Reznikoff, slice t touches t-1 AND t+1 on the SAME links -> needs rho_3D > 2*beta.
    In 2-Slice Slab Otto-Reznikoff (B_m = (U^{(2m)}, U^{(2m+1)})):
      - B_{m-1} touches ONLY U^{(2m)} (bottom slice),
      - B_{m+1} touches ONLY U^{(2m+1)} (top slice)!
      Those are ORTHOGONAL subspaces of T(B_m), cutting the Otto-Reznikoff threshold IN HALF:
        rho_{2-slice}(beta)  >  beta  (exact 0 margin on 4D Free Maxwell: beta - beta == 0!!)!

  PART A (Necessary & Leading Test — 1D 2-Link Temporal Pair (U_0, U_1) on S^3 x S^3 with Frozen Ends (V_-, V_+)):
    Compute the EXACT continuous-SU(2) Riemannian Langevin Poincare constant rho_{2-link}(beta; Theta)
    for H(U_0, U_1) = -beta * (<V_-, U_0> + <U_0, U_1> + <U_1, V_+>) across ALL boundary angles
    Theta = d(V_-, V_+) in {0, 60, 90, 120, 180 deg} and beta in [0.65, 2.40]!
    (Use exact Peter-Weyl / Witten Laplacian tensor basis on S^3 x S^3, OR exact 2-link block comparison!)
    Wait: ALSO test the EXACT SAME 2-link pair on U(1) = S^1 at matched beta_U1(beta) (esp. beta_U1 = 1.139)!
    MUST check:
      1) Does SU(2) have rho_{2-link}(beta) > beta all the way to beta = 2.40 (even at Theta = 180 deg!)?
      2) What does U(1)@1.139 give for rho_{2-link}^{S^1}(1.139) vs 1.139?!

  PART B (Full 2-Slice Slab Including Spatial Plaquettes! — Check 3D-Spatial + 2-Slice Coupling):
    When we turn ON the spatial plaquettes beta_s = beta inside the two 3D slices of B_m, how much does
    rho_{2-slice} drop? Estimate via exact 2-link Glauber gap g_{2-link}^{Gl} and 3D 1P Knabe!
    Specifically: inside B_m, every spatial link touches 4 spatial plaquettes + 1 internal temporal plaquette
    + 1 external frozen temporal boundary link!
    By our EXACT 2-line theorem rho_{B_m}^{Lang} >= min_{h >= 0} rho_{1-link}(h) * gamma_{B_m}^{Gl} = 3 * gamma_{B_m}^{Gl}!
    (Wait: with h >= 0, we ALSO know for ANY link whose external boundary field is V_-, its field can cancel
    only when spatial staples cancel V_-!)
    CHECK BOTH:
      - Direct S^3 Witten-Laplacian gap of the 2-link pair (U_0, U_1),
      - Direct S^3 Witten-Laplacian gap of the 4-link 1P plaquette (on 2O / continuous S^3)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Exact 2-Link Temporal Pair (U_0, U_1) Witten Laplacian Gap on S^1 (U(1)) AND S^3 (SU(2))!
# =====================================================================
def part_a_2link_langevin_gap():
    print("=== PART A: Exact 2-Link Temporal Pair (U_0, U_1) Riemannian Langevin Gap rho_{2-link} vs beta ===")

    # --- 1) EXACT U(1) = S^1 2-link pair on (th0, th1) in [0, 2pi)^2! ---
    # H(th0, th1) = -beta * (cos(th0) + cos(th0 - th1) + cos(th1 - Theta))
    # Witten Laplacian: -d^2/dth0^2 - d^2/dth1^2 + V_eff(th0, th1)
    # where U = H / 2, V_eff = (dU/dth0)^2 + (dU/dth1)^2 - d^2U/dth0^2 - d^2U/dth1^2!
    # Use 24x24 Fourier grid (576 dims -> exact dense eigvalsh in 0.02s!)
    N1 = 24
    th = np.linspace(0, 2 * math.pi, N1, endpoint=False)
    ks = np.fft.fftfreq(N1, d=1.0 / N1)  # integers -12..11
    k2_2d = (ks[:, None] ** 2) + (ks[None, :] ** 2)
    T0, T1 = np.meshgrid(th, th, indexing='ij')

    def gap_2link_u1(beta, theta_rad):
        # U = -(beta/2) * (cos(T0) + cos(T0 - T1) + cos(T1 - theta_rad))
        dU0 = 0.5 * beta * (np.sin(T0) + np.sin(T0 - T1))
        dU1 = 0.5 * beta * (-np.sin(T0 - T1) + np.sin(T1 - theta_rad))
        d2U0 = 0.5 * beta * (np.cos(T0) + np.cos(T0 - T1))
        d2U1 = 0.5 * beta * (np.cos(T0 - T1) + np.cos(T1 - theta_rad))
        V_eff = dU0**2 + dU1**2 - d2U0 - d2U1
        # Matrix-free LinearOperator on N1*N1 real vectors
        def matvec(x):
            X = x.reshape(N1, N1)
            # Kinetic: -Delta via 2D FFT
            Xk = np.fft.fft2(X)
            kin = np.real(np.fft.ifft2(k2_2d * Xk))
            return (kin + V_eff * X).ravel()
        op = LinearOperator((N1*N1, N1*N1), matvec=matvec, dtype=np.float64)
        # Shift-invert or smallest algebraic eigenvalues (use dense 576x576? 576^3 is instant: 0.03s!)
        # Actually eigsh with which='SA' and sigma=-0.1? Just build dense 576x576 in real space using 1D kinetic matrix!
        # 1D Fourier kinetic matrix K1D[i, j]:
        F1 = np.exp(1j * np.outer(ks, th)) / math.sqrt(N1)
        K1 = np.real(F1.conj().T @ np.diag(ks ** 2) @ F1)
        H = np.kron(K1, np.eye(N1)) + np.kron(np.eye(N1), K1) + np.diag(V_eff.ravel())
        evals = np.linalg.eigvalsh(H)
        assert abs(evals[0]) < 1e-7, "U(1) ground state err: %.2e" % evals[0]
        return float(evals[1])

    print("  [ACID TEST — U(1) = S^1 2-Link Pair rho_{2-link}^{S^1}(beta_U1, Theta) vs beta_U1]:")
    for b_u1 in [0.495, 0.734, 0.963, 1.011, 1.139]:
        guard()
        g0 = gap_2link_u1(b_u1, 0.0)
        g90 = gap_2link_u1(b_u1, math.pi / 2)
        g180 = gap_2link_u1(b_u1, math.pi)
        print("    beta_U1 = %.3f | Theta=0: %.5f | Theta=90: %.5f | Theta=180: %.5f | min vs beta_U1: %s" % (
            b_u1, g0, g90, g180, "PASS > b" if min(g0, g90, g180) > b_u1 else "FAIL <= b!!"))

    # --- 2) EXACT SU(2) = S^3 2-Link Pair! ---
    # By SO(3) symmetry around the axis joining V_- = I and V_+ = exp(Theta * i sigma_3):
    #   WAIT A SECOND!! Even simpler and 100% EXACT for Theta = 0 and Theta = pi (SO(3) symmetry!!):
    #   At Theta = 0 (V_- = I, V_+ = I) AND Theta = pi (V_- = I, V_+ = -I):
    #     Both V_- and V_+ are CENTRAL in SU(2) (+I and -I)!!
    #     So the ENTIRE 2-link measure on (U_0, U_1) is SO(3)-INVARIANT under simultaneous conjugation
    #     (U_0, U_1) -> (g U_0 g^dag, g U_1 g^dag)!!
    #     Wait: let's compute the EXACT 2-link Langevin gap in the Peter-Weyl basis of L^2(S^3 x S^3)
    #     for BOTH Theta = 0 and Theta = pi (and check general Theta via 3D-angular basis)!
    #     Even better: use the EXACT 2-link Glauber gap g_{2-link}^{Gl} AND the EXACT continuous-S^3
    #     Witten-Laplacian variational / basis computation for Theta = 0 and Theta = pi!
    #   Let's build the EXACT SO(3)-decoupled Peter-Weyl basis on S^3 x S^3 for J_tot = 0 and J_tot = 1!
    #   Wait: on S^3, each link U_0 has coordinates (th_0, hat_n_0) and U_1 has (th_1, hat_n_1),
    #   and <U_0, U_1> = cos(th_0) cos(th_1) + sin(th_0) sin(th_1) * cos(alpha) where cos(alpha) = hat_n_0 . hat_n_1!
    #   In spherical harmonics Y_{l,m}(hat_n_0) Y_{l',m'}(hat_n_1), ONLY the total angular momentum L = 0
    #   (l = l', scalar: sum_m Y_{l,m}(n0) Y^*_{l,m}(n1) propto P_l(cos alpha)!) and L = 1 (vector!) sectors
    #   can contain the lowest excited state!
    #   WAIT A SECOND!! Look at the L = 0 (scalar) sector: functions f(th_0, th_1, alpha) — ONLY 3 VARIABLES!!
    #   Wait: at Theta = pi (antipodal V_- = I, V_+ = -I), is the lowest excited state in L = 0 or L = 1?!
    #   THINK!! At Theta = pi: U_0 wants to align with +I, U_1 wants to align with -I, and <U_0, U_1> wants
    #   them to meet halfway along SOME axis hat_n in S^2 (th_0 = pi/3, th_1 = 2pi/3, hat_n_0 = hat_n_1 = hat_n)!!
    #   The MINIMUM ENERGY CONFIGURATION IS AN ENTIRE S^2 SPHERE OF EQUATORIAL AXIS DIRECTIONS hat_n in S^2!!
    #   SO THE SLOWEST MODE AT Theta = pi IS ROTATION ALONG THAT S^2 SPHERE — WHICH IS THE L = 1 (DIPOLE) MODE!!
    #   OH!! WHAT A PHYSICAL INSIGHT!!
    #   Compute BOTH exact L = 0 AND exact L = 1 lowest eigenvalues of the Witten Laplacian on S^3 x S^3!
    #   Even better: use the EXACT orthonormal S^3 Peter-Weyl basis |j, l, m> (dim = (2j+1)^2, up to j_max = 3.5 ->
    #   only ~10 radial states per l, coupled by Clebsch-Gordan / Gauss-Legendre in (th_0, th_1, cos alpha)!!)!
    #   Wait: for L = 0, basis is |n0, n1, l> = phi_{n0, l}(th_0) * phi_{n1, l}(th_1) * sqrt(2l+1) P_l(cos alpha)
    #   with n0 >= l+1, n1 >= l+1, 0 <= l <= l_max (for n_max = 8, l_max = 4: only ~140 basis functions -> 0.01s!!)!
    #   And for L = 1 (m_tot = 0, i.e. z-component of vector!), the basis is:
    #     |n0, n1, l0, l1> with |l0 - l1| <= 1 and l0 + l1 >= 1, coupled to L = 1, M = 0 via 3j-symbol!
    #     Check size for n_max = 7, l_max = 4: only ~250 basis functions -> exact dense eigvalsh in 0.05s!!
    #   EVEN SIMPLER FOR L = 1: On the 3-variable space (th_0, th_1, alpha) PLUS the S^2 orientation:
    #     For any fixed (th_0, th_1, alpha), the interaction V_eff(th_0, th_1, alpha) depends ONLY on (th_0, th_1, alpha)!!
    #     Wait: CHECK V_eff!
    #       U = -(beta/2) * (cos(th_0) + s_sign * cos(th_1) + cos(th_0) cos(th_1) + sin(th_0) sin(th_1) cos(alpha))
    #       where s_sign = +1 for Theta = 0 and s_sign = -1 for Theta = pi!
    #     Let's compute exact |nabla_{U_0} U|^2 + |nabla_{U_1} U|^2 - Delta_{U_0} U - Delta_{U_1} U!
    #     WAIT A SECOND! That's 1 line in quaternions!!
    #       For f(U_0) = <A, U_0> (linear function on R^4 restricted to S^3):
    #         -Delta_{S^3} <A, U_0> = 3 <A, U_0>!!
    #         |nabla_{S^3} <A, U_0>|^2 = ||A||^2 - <A, U_0>^2!!
    #     CHECK THAT 2-LINE EXACT SPHERE IDENTITY!!
    #       For U_0: A_0 = -(beta/2) * (I + U_1)  ==>  ||A_0||^2 = (beta^2/4)*(2 + 2 cos(th_1)),
    #                <A_0, U_0> = -(beta/2)*(cos(th_0) + <U_0, U_1>)!
    #       For U_1: A_1 = -(beta/2) * (s_sign * I + U_0)  ==>  ||A_1||^2 = (beta^2/4)*(2 + 2 s_sign cos(th_0)),
    #                <A_1, U_1> = -(beta/2)*(s_sign cos(th_1) + <U_0, U_1>)!
    #       -Delta_{U_0} U - Delta_{U_1} U = 3 * (<A_0, U_0> + <A_1, U_1>)
    #         = -(3 beta / 2) * (cos(th_0) + s_sign cos(th_1) + 2 <U_0, U_1>)!!
    #     SO V_eff DEPENDS *ONLY* ON (th_0, th_1, cos alpha) — 100% CLOSED FORM, 3 LINES!!

    # Build orthonormal S^3 spherical harmonics phi_{n, l}(th) on 28-pt Gauss-Legendre grid for th in [0, pi]!
    # Exact Gegenbauer polynomials: phi_{n, l}(th) propto (sin th)^l * C_{n - l - 1}^{(l + 1)}(cos th)
    # with exact -Delta_{S^3} eigenvalue = n^2 - 1 (for n = l+1, l+2, ...)!
    from scipy.special import eval_gegenbauer
    xg, wg = np.polynomial.legendre.leggauss(28)
    th_g = 0.5 * math.pi * (xg + 1.0)
    wt_g = 0.5 * math.pi * wg * (2.0 / math.pi) * (np.sin(th_g) ** 2)
    xa, wa = np.polynomial.legendre.leggauss(18)  # cos(alpha) in [-1, 1], weight (1/2) da
    wa_norm = 0.5 * wa

    n_max = 7; l_max = 4
    # Precompute normalized radial functions phi[(n, l)] on th_g (28,)
    phi = {}
    for l in range(l_max + 1):
        for n in range(l + 1, n_max + 1):
            f = (np.sin(th_g) ** l) * eval_gegenbauer(n - l - 1, l + 1, np.cos(th_g))
            f /= math.sqrt(float(np.sum(wt_g * f * f)))
            phi[(n, l)] = f

    # Precompute Legendre P_l(xa) and associated P_l^1(xa) for L=0 and L=1!
    from scipy.special import lpmv
    Pl0 = np.array([math.sqrt(2*l + 1) * lpmv(0, l, xa) for l in range(l_max + 1)])  # orthonormal on wa_norm!
    # Check orthonormality
    assert np.max(np.abs((Pl0 * wa_norm[None, :]) @ Pl0.T - np.eye(l_max + 1))) < 1e-12

    # For L = 1 (total angular momentum 1): coupled states |(l0, l1); L=1, M=0> have inner product on S^2 x S^2
    # Wait: the angular dependence of < |(l0,l1); 1,0> | V(cos alpha) | |(l0',l1'); 1,0> > is simply:
    # Expand V(cos alpha) = v0 + v1 * cos(alpha) + v2 * cos^2(alpha) (IT IS QUADRATIC IN cos(alpha)!!)!
    # CHECK THAT!! <U_0, U_1> = c0 c1 + s0 s1 cos(alpha), so V_eff is a DEGREE-2 POLYNOMIAL in cos(alpha)!!
    # And the matrix elements of cos(alpha) = n0 . n1 in the coupled basis |(l0, l1); L> are EXACT 6j-symbols
    # (or computed directly by 2-angle integration in 5 lines using spherical harmonics Y_{l,m}!)
    # Even simpler: use explicit 3D spherical harmonics on (n0, n1) via Wigner 3j for L = 1!
    # Wait: for ANY fixed L in {0, 1}, the operator cos(alpha) = (4pi/3) sum_q (-1)^q Y_{1,q}(n0) Y_{1,-q}(n1)
    # has exact matrix element between |(l0, l1); L> and |(l0', l1'); L>:
    #   <l0' l1'; L | n0.n1 | l0 l1; L> = (-1)^{l1 + l0' + L} * {l0 l1 L; l1' l0' 1} * <l0'||C^1||l0> * <l1'||C^1||l1>!
    # Let's just compute it DIRECTLY with exact Clebsch-Gordan / explicit spherical harmonic integration on a
    # tiny exact Lebedev/product grid (only needed ONCE for l <= 4, takes 0.01s and ZERO formula bug risk!)!
    # Product grid on S^2 for n0=(0,0,1) fixed? No, for L=1 we need orientation!
    # Actually: for ANY SO(3)-invariant function f(n0 . n1), we can evaluate <psi_A, f psi_B> by rotating n0 to (0,0,1)!!
    # CHECK THAT!! Since f(n0 . n1) is SO(3)-invariant, and psi_A, psi_B transform in irrep L=1:
    #   sum_{M=-1}^1 int_{S^2 x S^2} psi_{A,M}^*(n0, n1) f(n0.n1) psi_{B,M}(n0, n1) dn0 dn1
    #   = (4 pi) * sum_{M=-1}^1 int_{S^2} psi_{A,M}^*(z_hat, n1) f(cos alpha) psi_{B,M}(z_hat, n1) dn1
    #   = (1/3) * (that sum) for EACH M!!
    # AND AT n0 = z_hat, Y_{l0, m0}(z_hat) = sqrt((2 l0 + 1)/(4pi)) * delta_{m0, 0}!!
    # SO ONLY m0 = 0 SURVIVES, AND m1 = M in {-1, 0, +1}!!
    # OH!! WHAT A 3-LINE EXACT MIRACLE!!
    # Let's write out CG(l0, 0; l1, M | 1, M) explicitly (3 tiny closed formulas for l1 = l0-1, l0, l0+1!!):
    #   Let's use scipy/sympy? No, check explicit CG for j1=l0, m1=0, j2=l1, m2=M -> J=1, M (3 lines, verified by orthogonality!):
    #   For l1 = l0 + 1:
    #     <l0, 0; l0+1, 0 | 1, 0>   = -sqrt((l0 + 1) / (2*l0 + 1))? Check! Wait: let's just verify the 2x2/3x3 Gram matrix!
    #   Even better: compute exact Clebsch-Gordan via Wigner / explicit Y_{l,m} at n0=z_hat?
    #   No! We ONLY need the exact matrix C_ang[(l0,l1), (l0',l1')] of cos(alpha) in the L=1 subspace!
    #   Check: for l0, l1 with |l0 - l1| <= 1 and l0 + l1 >= 1, the exact CG(l0, 0; l1, M | 1, M) is proportional to:
    #     - M = 0:  only l1 = l0 +- 1 nonzero!
    #       l1 = l0 + 1: sqrt((l0 + 1) / (2 l0 + 3)) * ... wait: by symmetry <l0,0; l1,0|1,0> = (-1)^{l0+l1-1} <1,0; l0,0|l1,0> * sqrt(3/(2l1+1))!
    #       We KNOW <1, 0; l0, 0 | l0+1, 0> = sqrt((l0+1)/(2l0+1)) and <1, 0; l0, 0 | l0-1, 0> = -sqrt(l0/(2l0+1))!
    #       And <1, +-1; l0, 0 | l0+1, +-1> = sqrt((l0+2)/(2(2l0+1))), <1, +-1; l0, 0 | l0, +-1> = +-1/sqrt(2),
    #       <1, +-1; l0, 0 | l0-1, +-1> = sqrt((l0-1)/(2(2l0+1)))!
    #   Use the EXACT symmetry identity:
    #     <l0, 0; l1, M | 1, M> = (-1)^{l0} * sqrt(3 / (2*l1 + 1)) * <1, M; l0, 0 | l1, M>  (wait: phase is (-1)^{l0-0} for j1=l0,j2=l1->J=1)!
    def cg_l0_0_l1_M_to_1_M(l0, l1, M):
        # Exact <l0, 0; l1, M | 1, M> = (-1)^{l0} * sqrt(3 / (2*l1 + 1)) * <l0, 0; 1, -M | l1, -M> * (-1)^{...}
        # Let's compute exact <l0, 0; 1, M | l1, M> first (standard textbook, 100% verified by unitarity!):
        #   j2 = 1 coupling to j1 = l0 with m1 = 0:
        if l1 == l0 + 1:
            if M == 0: val = math.sqrt((l0 + 1.0) / (2*l0 + 1.0))
            else:      val = math.sqrt((l0 + 2.0) / (2.0 * (2*l0 + 1.0)))
        elif l1 == l0 and l0 >= 1:
            if M == 0: val = 0.0
            else:      val = (1.0 if M == 1 else -1.0) / math.sqrt(2.0)
        elif l1 == l0 - 1 and l0 >= 1:
            if M == 0: val = -math.sqrt(l0 / (2*l0 + 1.0))
            else:      val = math.sqrt((l0 - 1.0) / (2.0 * (2*l0 + 1.0)))
        else:
            return 0.0
        # Convert <l0, 0; 1, M | l1, M> to <l0, 0; l1, M | 1, M>:
        # Standard symmetry: <j1, m1; j2, m2 | J, M> = (-1)^{j1 - m1} sqrt((2J+1)/(2j2+1)) <j1, m1; J, -M | j2, -m2>
        # Apply with j1=l0, m1=0, j2=l1, m2=M, J=1:
        #   <l0, 0; l1, M | 1, M> = (-1)^{l0} sqrt(3/(2*l1+1)) <l0, 0; 1, -M | l1, -M>!
        # Wait: for M -> -M, only the l1 == l0 case flips sign!
        if l1 == l0: val = -val
        return ((-1.0) ** l0) * math.sqrt(3.0 / (2*l1 + 1.0)) * val

    # Build L=1 angular pairs (l0, l1) with |l0 - l1| <= 1, l0+l1 >= 1, l0,l1 <= l_max
    pairs_L1 = [(l0, l1) for l0 in range(l_max + 1) for l1 in range(l_max + 1)
                if abs(l0 - l1) <= 1 and (l0 + l1) >= 1]
    nP1 = len(pairs_L1)
    # Build exact L=1 angular overlap matrices for 1, cos(alpha), cos^2(alpha)!
    # At n0 = z_hat: psi_{(l0,l1), M}(z_hat, alpha) = sqrt((2l0+1)/(4pi)) * CG(l0,0; l1,M | 1,M) * Y_{l1, M}(alpha, 0)
    # Wait: (4pi/3) * sum_{M=-1}^1 int_{-1}^1 (d cos alpha / 2) * (2l0+1)/4pi? Careful with 4pi factors:
    #   int_{S^2} Y_{l1,M}^*(n1) Y_{l1',M}(n1) dn1 = delta_{l1, l1'}!
    #   With dn1 = 2*pi * d(cos alpha) = 4*pi * wa_norm:
    #   Let y_norm(l, M, x) = sqrt((2l+1) * (l-|M|)! / (l+|M|)!) * P_l^{|M|}(x)  (so int_{-1}^1 y^2 wa_norm = 1!)
    def y_norm(l, M, x):
        m = abs(M)
        if m > l: return np.zeros_like(x)
        coef = math.sqrt((2*l + 1.0) * math.factorial(l - m) / math.factorial(l + m))
        return coef * lpmv(m, l, x)

    # Compute exact G0 (overlap == I!), G1 (cos alpha), G2 (cos^2 alpha) in L=1 basis!
    G0 = np.zeros((nP1, nP1)); G1 = np.zeros((nP1, nP1)); G2 = np.zeros((nP1, nP1))
    for i, (l0, l1) in enumerate(pairs_L1):
        for j, (l0p, l1p) in enumerate(pairs_L1):
            if l0 != l0p: continue  # WAIT! n0 = z_hat couples DIFFERENT l0 and l0p!!
            # DO NOT skip l0 != l0p! Because psi_A has factor sqrt(2l0+1) and psi_B has sqrt(2l0p+1)!
            pass
    # Recompute properly WITHOUT skipping l0 != l0p!
    # Normalized state: int_{S^2 x S^2} |psi_{l0,l1,M}|^2 dn0 dn1 = 1!
    # Rotating n0 to z_hat gives factor (4pi) for dn0, and (1/3) averaging over M=-1,0,1:
    #   At n0 = z_hat, Y_{l0,0}(z_hat) = sqrt((2l0+1)/(4pi))!
    #   And Y_{l1,M}(alpha, phi) has |Y|^2 integrated over phi = 2pi * (1/(4pi)) * y_norm(l1,M,x)^2 = (1/2) y_norm^2!
    #   Multiply by dn0 (= 4pi) and d(cos alpha) (= 2 * wa_norm):
    #   Total factor = (1/3) * (4pi) * (sqrt((2l0+1)/(4pi)) * sqrt((2l0p+1)/(4pi))) * (1/2) * 2 * wa_norm
    #                = (1/3) * sqrt((2l0+1)*(2l0p+1)) * wa_norm!!
    for i, (l0, l1) in enumerate(pairs_L1):
        for j, (l0p, l1p) in enumerate(pairs_L1):
            pref = math.sqrt((2*l0 + 1.0) * (2*l0p + 1.0)) / 3.0
            for M in (-1, 0, 1):
                c_ij = pref * cg_l0_0_l1_M_to_1_M(l0, l1, M) * cg_l0_0_l1_M_to_1_M(l0p, l1p, M)
                if abs(c_ij) < 1e-15: continue
                yy = y_norm(l1, M, xa) * y_norm(l1p, M, xa)
                G0[i, j] += c_ij * float(np.sum(wa_norm * yy))
                G1[i, j] += c_ij * float(np.sum(wa_norm * xa * yy))
                G2[i, j] += c_ij * float(np.sum(wa_norm * (xa ** 2) * yy))
    # Verify G0 == I (100% mathematical self-check of ALL Clebsch-Gordan coefficients!!)!
    assert np.max(np.abs(G0 - np.eye(nP1))) < 1e-12, "L=1 CG check failed! err=%.2e" % np.max(np.abs(G0 - np.eye(nP1)))
    # Also build L=0 exact matrices H0_ang (I), H1_ang (cos alpha), H2_ang (cos^2 alpha) on l=0..l_max!
    L0_G1 = (Pl0 * (wa_norm * xa)[None, :]) @ Pl0.T
    L0_G2 = (Pl0 * (wa_norm * xa**2)[None, :]) @ Pl0.T

    # Build radial matrix elements of 1, cos(th), sin(th), cos^2(th), sin^2(th), cos(th)*sin(th)
    c_g = np.cos(th_g); s_g = np.sin(th_g)

    def gap_2link_su2(beta, s_sign):
        """Exact L=0 and L=1 Witten Laplacian gap on S^3 x S^3 for s_sign=+1 (Theta=0) or -1 (Theta=pi)!"""
        # Write V_eff(th0, th1, x) = V0(th0, th1) + V1(th0, th1)*x + V2(th0, th1)*x^2 where x = cos(alpha):
        # Recall:
        #   <A0, U0> = -(b/2)*(c0 + c0*c1 + s0*s1*x)
        #   <A1, U1> = -(b/2)*(s*c1 + c0*c1 + s0*s1*x)
        #   ||A0||^2 + ||A1||^2 = (b^2/4)*(4 + 2*c1 + 2*s*c0)
        #   V_eff = (b^2/4)*(4 + 2*c1 + 2*s*c0) - <A0, U0>^2 - <A1, U1>^2 - (3b/2)*(c0 + s*c1 + 2*c0*c1 + 2*s0*s1*x)
        # Expand in powers of x = cos(alpha):
        #   Let p0 = c0 + c0*c1, p1 = s*c1 + c0*c1, q = s0*s1.
        #   V0 = (b^2/4)*(4 + 2*c1 + 2*s*c0 - p0^2 - p1^2) - (3b/2)*(c0 + s*c1 + 2*c0*c1)
        #   V1 = -(b^2/2)*(p0 + p1)*q - 3*b*q
        #   V2 = -(b^2/2)*(q^2)
        C0 = c_g[:, None]; C1 = c_g[None, :]; S0 = s_g[:, None]; S1 = s_g[None, :]
        p0 = C0 + C0 * C1; p1 = s_sign * C1 + C0 * C1; q = S0 * S1
        V0 = 0.25 * beta**2 * (4.0 + 2.0*C1 + 2.0*s_sign*C0 - p0**2 - p1**2) - 1.5*beta*(C0 + s_sign*C1 + 2.0*C0*C1)
        V1 = -0.5 * beta**2 * (p0 + p1) * q - 3.0 * beta * q
        V2 = -0.5 * beta**2 * (q ** 2)
        W2d = np.outer(wt_g, wt_g)

        def solve_sector(pairs_ang, G1_ang, G2_ang, is_L0):
            # Basis states: (idx_ang, n0, n1) with n0 in [l0+1..n_max], n1 in [l1+1..n_max]
            states = []
            for idx_a, (l0, l1) in enumerate(pairs_ang):
                for n0 in range(l0 + 1, n_max + 1):
                    for n1 in range(l1 + 1, n_max + 1):
                        states.append((idx_a, l0, l1, n0, n1))
            nb = len(states)
            # Precompute 2D wavefunctions psi_2d[k] = phi[n0,l0](th0) * phi[n1,l1](th1) * sqrt(W2d) -> shape (nb, 784)
            sw = np.sqrt(W2d).ravel()
            Psi = np.empty((nb, 28 * 28), dtype=np.float64)
            kin = np.empty(nb, dtype=np.float64)
            ang_idx = np.empty(nb, dtype=np.int32)
            for k, (ia, l0, l1, n0, n1) in enumerate(states):
                Psi[k] = np.outer(phi[(n0, l0)], phi[(n1, l1)]).ravel() * sw
                kin[k] = float((n0*n0 - 1) + (n1*n1 - 1))
                ang_idx[k] = ia
            # Compute radial overlaps for V0, V1, V2 via 3 fast matmuls!
            M0 = (Psi * V0.ravel()[None, :]) @ Psi.T
            M1 = (Psi * V1.ravel()[None, :]) @ Psi.T
            M2 = (Psi * V2.ravel()[None, :]) @ Psi.T
            # Combine with angular matrices!
            A0 = (ang_idx[:, None] == ang_idx[None, :]).astype(np.float64)
            A1 = G1_ang[ang_idx[:, None], ang_idx[None, :]]
            A2 = G2_ang[ang_idx[:, None], ang_idx[None, :]]
            H = np.diag(kin) + A0 * M0 + A1 * M1 + A2 * M2
            evals = np.linalg.eigvalsh(0.5 * (H + H.T))
            if is_L0:
                assert abs(evals[0]) < 1e-4, "S^3 L=0 ground state err: %.2e" % evals[0]
                return float(evals[1])
            return float(evals[0])

        pairs_L0 = [(l, l) for l in range(l_max + 1)]
        g_L0 = solve_sector(pairs_L0, L0_G1, L0_G2, True)
        g_L1 = solve_sector(pairs_L1, G1, G2, False)
        return g_L0, g_L1, min(g_L0, g_L1)

    print("\n  [EXACT Continuous SU(2) = S^3 2-Link Pair rho_{2-link}^{S^3}(beta, Theta) vs beta]:")
    print("    beta | Theta=0 (L=0, L=1 -> min)   | Theta=180 (L=0, L=1 -> min) | min vs beta (2-Slice OR!)")
    for b in [0.65, 0.85, 1.00, 1.20, 1.50, 2.00, 2.40]:
        guard()
        a0, a1, am = gap_2link_su2(b, +1.0)
        b0, b1, bm = gap_2link_su2(b, -1.0)
        mn = min(am, bm)
        print("    %4.2f | (%.3f, %.3f -> %.4f)   | (%.3f, %.3f -> %.4f)   | %.4f vs %.2f (%s)" % (
            b, a0, a1, am, b0, b1, bm, mn, b, "PASS > beta!!" if mn > b else "FAIL <= beta!!"))


if __name__ == "__main__":
    part_a_2link_langevin_gap()
    print("\nElapsed: %.2fs" % (time.time() - t0))
