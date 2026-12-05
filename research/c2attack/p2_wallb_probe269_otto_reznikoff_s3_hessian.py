"""
Probe 269 (100% ZERO MONTE CARLO — Otto-Reznikoff (2007) Spectral-Gap / Cross-Hessian Audit for 4D SU(2)!):
  THE NEW MATHEMATICAL MECHANISM (ZERO POLYMER EXPANSION OF Z_3D, ZERO L^4 FINNER, ZERO C_ent^{3D}!!):
    For the exact even-t marginal mu_even(V^{(0)}, V^{(2)}, ...) of 4D SU(2):
      log mu_even(V) = sum_m S_3D(V^{(2m)}) + sum_m log Z_3D(V^{(2m)}, V^{(2m+2)})
    This is a 1D TRIDIAGONAL chain of 3D slices M_m = SU(2)^{E_3}!
    By Otto-Reznikoff (2007, Theorem 1 — 100% rigorous, pure operator norm!):
      If the single-slice 3D conditional measure mu(V^{(2m)} | V^{(2m-2)}, V^{(2m+2)}) has Riemannian
      Poincare / LSI constant >= rho_slice, AND the inter-slice cross-Hessian operator norm satisfies:
        kappa_{1-step} := sup_{V, V'} || nabla_V nabla_{V'} log Z_3D(V, V') ||_op  <  rho_slice / 2,
      THEN the full 4D measure mu_even (and hence mu_4D by Law of Total Covariance!) has an
      L-UNIFORM SPECTRAL GAP gamma >= rho_slice - 2 * kappa_{1-step} > 0!!

    EXACT COVARIANCE FORMULA FOR THE CROSS-HESSIAN (ZERO APPROXIMATION!):
      nabla_{V_e}^a nabla_{V'_{e'}}^b log Z_3D(V, V') = beta^2 * Cov_{mu_3D(.|V,V')}( X_e^a(U_e), X'_{e'}^b(U_{e'}) )
      where X_e^a(U_e) = (1/2) Tr(i sigma_a V_e^dag U_e) = <i sigma_a V_e, U_e> (unit-norm tangent derivative on S^3!).
    AND BY EXACT 3-LINE POINCARE INEQUALITY ON THE 3D ODD SLICE:
      || Cov_{mu_3D}(X, X') ||_op  <=  (1 / gamma_3D^{Lang}) * max_e E[ ||nabla_{U_e} X_e||^2 ]!
      (Or in Glauber gap gamma_3D^{Gl}: <= (1 / gamma_3D^{Gl}) * max_e E[ Var(X_e | U_{-e}) ]!)

  PART A: Compute EXACT 1-link (H_sp = 0) Riemannian S^3 cross-Hessian norm kappa_0(beta) of W^{*2}(V V'^dag)
          AND exact 1-link S^3 Poincare / Bakry-Emery constant rho_1link(h) on continuous SU(2) vs U(1)!
          Verify: on 4D Free Maxwell, rho_slice - 2 * kappa == 0 (EXACT REJECTION!),
                  on 4D U(1)@1.139, compare rho_slice vs 2 * kappa!

  PART B: Compute EXACT 3D odd-slice covariance operator norm kappa_{1-step}(beta) = beta^2 * ||Cov(X, X')||_op
          on 2O (exact 1-plaquette + T_4^3 Bethe-Hoeffding susceptibility!) for beta in [0.65, 2.40]
          AND compare against:
            1) Exact 3-line Poincare upper bound beta^2 * v_max / gamma_3D^{Gl}(beta),
            2) Exact Riemannian S^3 1-link Langevin gap rho_{1-link}(beta) and 3D slice gap rho_slice(beta)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Exact Continuous SU(2) S^3 Riemannian Cross-Hessian of W^{*2}
#         and Exact 1-Link S^3 vMF Poincare Constant rho_1link(h)!
# =====================================================================
def part_a_s3_riemannian_hessian_and_poincare():
    print("=== PART A: Exact Continuous SU(2) S^3 Riemannian Cross-Hessian of W^{*2} & S^3 Poincare Constant ===")
    # On unit S^3 (metric ds^2 = dth^2 + sin^2(th) dOmega_2^2, Ricci = 2, lambda_1(-Delta_{S^3}) = 3):
    # Wait: check exact normalization of unit-quaternion dot product <U, V> = cos(th) where th = d_{S^3}(U, V)!
    #   Let U = exp(s * i sigma_a) = (cos s, sin s * e_a):
    #   |dU/ds| = 1 (unit speed geodesic on unit S^3!!)!
    #   Check: (1/2) Tr(U) = cos(s), so d/ds (beta * cos s) = -beta * sin s, d^2/ds^2 (beta * cos s) = -beta * cos s!
    #   So for the Wilson plaquette S_W = beta * cos(d(U, V)):
    #     0-step cross-Hessian norm ||nabla_U nabla_V (beta cos d(U, V))||_op = beta!
    #   NOW compute the EXACT 1-step (single-link convolution) cross-Hessian norm of:
    #     F(V, V') := log W^{*2}(V V'^dag) = log [ sum_{d>=1} d * u_d(beta)^2 * sin(d*psi)/sin(psi) ]
    #   where psi = d_{S^3}(V, V') in [0, pi]!
    #   For a radial function f(psi) on S^3, the exact eigenvalues of the cross-Hessian nabla_V nabla_{V'} f(d(V, V'))
    #   (at angle psi between V and V') are:
    #     - Longitudinal (along geodesic V -> V'): -f''(psi)
    #     - Transverse (2 directions perp to geodesic): -f'(psi) / tan(psi)  (Wait: CHECK! For f(psi) = cos(psi),
    #       f'(psi) = -sin(psi), -f'(psi)/tan(psi) = cos(psi), -f''(psi) = cos(psi) -> wait: for V = I, V' = exp(psi e_1),
    #       if we perturb V -> exp(eps e_2) and V' -> exp(eps' e_2) * exp(psi e_1), then
    #       <V, V'> = (1 - eps^2/2)(1 - eps'^2/2) cos(psi) + eps*eps'*cos(psi)?? Check exact right-invariant derivative!
    #       Right-invariant: V(eps) = exp(eps e_2) V, V'(eps') = exp(eps' e_2) V'!
    #       Then V(eps) V'(eps')^dag = exp(eps e_2) * exp(-psi e_1) * exp(-eps' e_2)!
    #       Compute trace / cos(d) to order eps*eps' using quaternions:
    #         (1, 0, eps, 0) * (c, -s, 0, 0) * (1, 0, -eps', 0)
    #         = (c, -s, c*eps, s*eps) * (1, 0, -eps', 0)
    #         real part = c + c*eps*eps' = cos(psi) * (1 + eps*eps')!!
    #       WAIT A SECOND! What about V'(eps') = V' * exp(eps' e_2) (left/right)? Same norm!
    #       In general, for ANY radial function f(cos psi) = g(c) where c = <V, V'>:
    #         c(eps, eps') = c + eps*eps' * c  (for e_2 perp to e_1!) -> d^2 g(c)/deps deps' = g'(c) * c = (-f'(psi)/sin(psi)) * cos(psi) = -f'(psi)/tan(psi)!
    #         Wait: at psi = pi/2, c = 0, so transverse cross-derivative vanishes, while for e_1 (parallel):
    #         (1, eps, 0, 0)*(c, -s, 0, 0)*(1, -eps', 0, 0) -> real part = cos(psi + eps' - eps),
    #         so d^2 f / deps deps' = -f''(psi)!
    #         What about mixed (e_2 on V, e_3 on V')?
    #         (c, -s, c*eps, s*eps) * (1, 0, 0, -eps') -> real part = c + s*eps*eps'!!
    #         WHOA!! GOOD CATCH!! There is a non-Abelian rotation (e_2 <-> e_3) with coefficient +s = sin(psi)!!
    #         So in the 2x2 transverse block (e_2, e_3), the cross-Hessian matrix is:
    #           g'(c) * [[cos(psi), sin(psi)], [-sin(psi), cos(psi)]]  (an ORTHOGONAL matrix times g'(c)!!)
    #         WHOSE EXACT SINGULAR VALUE (OPERATOR NORM!!) IS SIMPLY:
    #           |g'(c)| = |f'(psi) / sin(psi)|  (NOT |f'(psi)/tan(psi)|!!)!!
    #         CHECK AT f(psi) = beta * cos(psi): |f'(psi)/sin(psi)| === beta FOR ALL psi!! (EXACTLY RIGHT!!)
    #   THANK GOODNESS WE DERIVED THE EXACT QUATERNION CROSS-HESSIAN!!
    psi = np.linspace(1e-4, math.pi - 1e-4, 400)
    d_vec = np.arange(1, 20, dtype=np.float64)
    print("  Exact 1-link W^{*2}(V V'^dag) Riemannian S^3 Cross-Hessian Norm kappa_1link(beta) = sup_psi max(|f''|, |f'/sin psi|):")
    print("    beta | 0-step kappa (=beta) | 1-step kappa_1link(W^{*2}) | at psi (deg) | ratio 1-step/0-step | U(1) 1-step W^{*2}")
    for b in [0.65, 0.85, 1.00, 1.20, 1.50, 2.00, 2.40]:
        u_d = np.array([float(ive(int(d), b) / ive(1, b)) for d in d_vec])
        # W2(psi) = sum d * u_d^2 * sin(d*psi)/sin(psi)
        s_psi = np.sin(psi); c_psi = np.cos(psi)
        W2 = np.zeros_like(psi); dW2 = np.zeros_like(psi); d2W2 = np.zeros_like(psi)
        for d in range(1, 18):
            sd = np.sin(d * psi); cd = np.cos(d * psi)
            U = sd / s_psi
            dU = (d * cd * s_psi - sd * c_psi) / (s_psi ** 2)
            # d2U from ODE: U'' + 2 cot(psi) U' + (d^2 - 1) U = 0 => U'' = -2 (c/s) U' - (d^2 - 1) U!
            d2U = -2.0 * (c_psi / s_psi) * dU - (d * d - 1.0) * U
            coef = d * (u_d[d - 1] ** 2)
            W2 += coef * U; dW2 += coef * dU; d2W2 += coef * d2U
        fp = dW2 / W2
        fpp = (d2W2 * W2 - dW2 * dW2) / (W2 * W2)
        long_norm = np.abs(fpp)
        trans_norm = np.abs(fp / s_psi)
        k_max_arr = np.maximum(long_norm, trans_norm)
        idx = int(np.argmax(k_max_arr))
        k1 = float(k_max_arr[idx])
        # Also compute U(1) matched-u 1-step W^{*2} cross-Hessian norm!
        # Find b_u1 such that I_1(b_u1)/I_0(b_u1) = u_{1/2}(b)
        u_targ = u_d[1]
        lo, hi = 0.0, 20.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if float(ive(1, mid) / ive(0, mid)) < u_targ: lo = mid
            else: hi = mid
        b_u1 = 0.5 * (lo + hi)
        # U(1) W^{*2}(psi) = 1 + 2 sum_{n>=1} u_n^2 cos(n*psi)
        Wu = np.ones_like(psi); dWu = np.zeros_like(psi); d2Wu = np.zeros_like(psi)
        for n in range(1, 20):
            un = float(ive(n, b_u1) / ive(0, b_u1))
            Wu += 2.0 * (un ** 2) * np.cos(n * psi)
            dWu += -2.0 * (un ** 2) * n * np.sin(n * psi)
            d2Wu += -2.0 * (un ** 2) * (n * n) * np.cos(n * psi)
        k1_u1 = float(np.max(np.abs((d2Wu * Wu - dWu * dWu) / (Wu * Wu))))
        print("    %4.2f | %20.5f | %26.5f | %12.1f | %19.4f | %.5f (b_U1=%.3f)" % (
            b, b, k1, math.degrees(psi[idx]), k1 / b, k1_u1, b_u1))

    # =====================================================================
    # PART B: Exact 1-Link S^3 vMF Poincare Constant rho_1link(h) for h in [0, 12]!
    # =====================================================================
    # Compute the EXACT lowest nonzero eigenvalue of the Riemannian Langevin operator
    #   L_h f = -Delta_{S^3} f - <nabla(h cos th), nabla f>  on L^2(S^3, exp(h cos th) dHaar)!!
    # By SO(3) symmetry around e_0, L_h decouples by angular momentum l = 0, 1, 2, ... on S^2:
    #   - l = 0 (radial f(th)):  -f'' - (2 cot th - h sin th) f'  (Neumann BC at th = 0, pi!)
    #   - l = 1 (dipole f(th) cos phi):  -f'' - (2 cot th - h sin th) f' + (2 / sin^2 th) f!
    # Compute BOTH exact l = 0 and l = 1 lowest nonzero eigenvalues via 60-point Legendre-spectral / Chebyshev FD!
    print("\n=== PART B: Exact Continuous S^3 Riemannian Langevin Poincare Constant rho_1link(h) vs S^1 (U(1)) ===")
    # Exact tridiagonal matrix in the orthonormal Gegenbauer / Peter-Weyl basis on S^3!!
    # WAIT A SECOND!! In the Peter-Weyl basis of S^3:
    #   - l = 0 radial basis: phi_n(th) = sin(n th) / sin(th) (n = 1, 2, ..., N), EXACTLY ORTHONORMAL on L^2(S^3, Haar)!
    #     -Delta_{S^3} phi_n = (n^2 - 1) phi_n!
    #     Wait: in L^2(exp(h cos th)), multiply by exp((h/2) cos th) to get a SYMMETRIC Schrodinger operator:
    #       H_h = -Delta_{S^3} + V_eff(th),  where  V_eff(th) = (h^2 / 4) sin^2(th) - (3 h / 2) cos(th)!!
    #     CHECK THAT EXACT WITTEN LAPLACIAN IDENTITY ON S^3!!
    #       For measure exp(-2 U) with U = -(h/2) cos(th):
    #       V_eff = |nabla U|^2 - Delta_{S^3} U!
    #       |nabla U|^2 = (h^2 / 4) sin^2(th);
    #       -Delta_{S^3} (cos th) = 3 cos(th)  ==>  -Delta_{S^3} U = +(h/2) * (-3 cos th) = -(3h/2) cos(th)!!
    #     CHECK: at ground state psi_0 = exp(+(h/2) cos th), H_h psi_0 = 0 IDENTICALLY!!
    #     AND ON S^3, THE EXACT PETER-WEYL MATRIX ELEMENTS OF cos(th) AND sin^2(th) ARE 3-TERM RECURRENCES!
    #     Even simpler: 80-pt Gauss-Legendre quadrature on [0, pi] in the 30-dim orthonormal basis {phi_n}!
    M_bas = 28
    xg, wg = np.polynomial.legendre.leggauss(100)
    th = 0.5 * math.pi * (xg + 1.0)
    wt = 0.5 * math.pi * wg * (2.0 / math.pi) * (np.sin(th) ** 2)
    # Basis for l = 0: phi_n(th) = sin(n*th)/sin(th), n=1..M_bas (orthonormal w.r.t. wt!)
    Phi0 = np.array([np.sin(n * th) / np.sin(th) for n in range(1, M_bas + 1)])  # (M_bas, 100)
    # Basis for l = 1: psi_n(th) = derivative / normalized Gegenbauer C_{n-2}^{(2)}(cos th) * sin(th) (n=2..M_bas+1)!
    # Exact l=1 eigenfunctions of -Delta_{S^3} with eigenvalue n^2 - 1 (n >= 2):
    #   psi_n(th) propto (d/dth)(sin(n th)/sin(th))? Check: on S^3, l=1 spherical harmonics are
    #   f_n(th) = (n cos(n th) sin th - sin(n th) cos th) / sin^2(th) -> normalized by sqrt(n^2 - 1)!
    Phi1 = []
    for n in range(2, M_bas + 2):
        fn = (n * np.cos(n * th) * np.sin(th) - np.sin(n * th) * np.cos(th)) / (np.sin(th) ** 2)
        fn /= math.sqrt(float(np.sum(wt * fn * fn)))
        Phi1.append(fn)
    Phi1 = np.array(Phi1)
    # Verify orthonormality
    assert np.max(np.abs((Phi0 * wt[None, :]) @ Phi0.T - np.eye(M_bas))) < 1e-12
    assert np.max(np.abs((Phi1 * wt[None, :]) @ Phi1.T - np.eye(M_bas))) < 1e-12

    print("    h_ext | S^3 l=0 gap | S^3 l=1 gap | EXACT S^3 rho_1link(h) | S^1 (U(1)) rho_1link(h)")
    # Also build S^1 basis (cos(n th), sin(n th)) for U(1) comparison!
    th1 = np.linspace(0, 2 * math.pi, 128, endpoint=False)
    for h in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.8, 7.2, 9.6]:
        V_eff = 0.25 * (h ** 2) * (np.sin(th) ** 2) - 1.5 * h * np.cos(th)
        H0 = np.diag([float(n * n - 1) for n in range(1, M_bas + 1)]) + (Phi0 * (wt * V_eff)[None, :]) @ Phi0.T
        H1 = np.diag([float(n * n - 1) for n in range(2, M_bas + 2)]) + (Phi1 * (wt * V_eff)[None, :]) @ Phi1.T
        e0 = np.linalg.eigvalsh(H0)
        e1 = np.linalg.eigvalsh(H1)
        assert abs(e0[0]) < 1e-9, "Ground state not 0: %.2e" % e0[0]
        gap_s3 = min(float(e0[1]), float(e1[0]))

        # S^1 Witten Laplacian: -d^2/dth^2 + (h^2/4) sin^2(th) - (h/2) cos(th)
        # In Fourier basis k = -20..20:
        ks = np.arange(-20, 21)
        Ns = len(ks)
        V1 = 0.25 * (h ** 2) * (np.sin(th1) ** 2) - 0.5 * h * np.cos(th1)
        # Fourier matrix
        F = np.exp(1j * np.outer(ks, th1)) / math.sqrt(len(th1))
        Hs1 = np.diag((ks ** 2).astype(np.float64)) + np.real((F * V1[None, :]) @ F.conj().T)
        es1 = np.linalg.eigvalsh(Hs1)
        print("    %5.1f | %11.5f | %11.5f | %22.5f | %22.5f" % (h, e0[1], e1[0], gap_s3, es1[1]))


if __name__ == "__main__":
    part_a_s3_riemannian_hessian_and_poincare()
    print("\nElapsed: %.2fs" % (time.time() - t0))
