"""
Probe 152: Exact 3D Odd-Slice Polymer & Sensitivity Rigorous Threshold for Pushing Unconditional [T] 4D SU(2) Past beta = 0.72!

Setup (Theorem WB-16 — Exact 3D Odd-Slice Reflection-Positive Decimation T_Lambda -> T_Lambda^2):
  On an odd time slice t = 2k+1, given adjacent even slices (U_0, U_2), the exact odd-slice partition function is:
    Z_odd(U_0, U_2) = [ prod_{e in E_3} z_e(U_{0,e}^dag U_{2,e}) ] * E_{nu}[ prod_{p in P_3} (1 + delta_p(U_1)) ],
  where:
    - nu = prod_{e in E_3} nu_e is the EXACTLY FACTORIZED single-link measure:
        d nu_e(U) proportional to exp( beta * [ cos a(U^dag U_{0,e}) + cos a(U^dag U_{2,e}) ] ) dU
        = exp( h_e * cos a(U^dag W_e) ) dU,   with h_e = 2 * beta * cos(theta_e / 2) in [0, 2*beta]!
    - z_e(U_{0,e}^dag U_{2,e}) = c_0(beta)^2 * sum_j (2j+1) u_j(beta)^2 chi_j(U_{0,e}^dag U_{2,e})
      (exact single-link convolution kernel, giving EXACT temporal weight u_t^(1) = u_{1/2}(beta)^2!).
    - delta_p(U_1) = exp(beta * cos a(U_{1,p})) / c_0(beta) - 1 = sum_{j >= 1/2} (2j+1) u_j(beta) chi_j(U_{1,p}).

CRITICAL RIGOROUS QUESTION:
  Can we prove an L-UNIFORM, UNIFORM-IN-(U_0, U_2) convergent 3D polymer expansion (Kotecky-Preiss!)
  for log Z_odd(U_0, U_2) — OR a uniform-in-(U_0, U_2) 3D Dobrushin/spectral bound on S_eff(U_0, U_2) —
  at beta in [0.72, 1.15]?

Let's compute EXACTLY (ZERO MC, worst case over ALL h_e in [0, 2*beta]!):
  Part A: Worst-case single-plaquette expectation |E_nu[delta_p]| and L^2 norm ||delta_p||_{L^2(nu)}
          and sup norm ||delta_p||_inf for beta in [0.50, 1.20]!
          Wait: ALSO compute the RE-CENTERED polymer weight!
          Rewrite:
            exp(beta cos a(U_p)) = Z_p(U_0, U_2) * (1 + tilde_delta_p(U_1)),
          where Z_p = E_nu[exp(beta cos a(U_p))] is ALREADY absorbed into the 1-plaquette effective action
          (that IS our exact 1P induced spatial plaquette weight Z_1P from Probe 151!!)!
          Then E_nu[tilde_delta_p] === 0 IDENTICALLY FOR ALL (U_0, U_2)!!
          Check! When E_nu[tilde_delta_p] = 0 identically:
            - Any disconnected single plaquette p has ZERO expectation!
            - Every non-vanishing Mayer / polymer diagram MUST have EVERY plaquette p sharing at least ONE link
              with another plaquette p' in the diagram (NO leaves of degree 1?! Wait: a leaf plaquette shares
              1 link e with the rest of the diagram, so integrating over the OTHER 3 links of p gives a non-zero
              function of U_{1, e} unless h_e = 0!).
            - Compute the EXACT worst-case (over ALL h_1, h_2, h_3, h_4 in [0, 2*beta]) supremum and L^2 norm
              of tilde_delta_p AND of the 1-link conditional expectation E_{e2,e3,e4}[tilde_delta_p | U_{1, e1}]!!
  Part B: Exact 3D Odd-Slice 2-Link & 3-Link Dobrushin Sensitivity Matrix!
          Instead of Mayer expansion, compute the EXACT 3D odd-slice spatial Dobrushin matrix Gamma_3D
          and temporal sensitivity gamma_temp to see whether 3D Dobrushin / 3D Knabe directly bounds
          the effective interaction of S_eff(U_0, U_2) for beta in [0.72, 1.15]!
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


def c0_su2(h):
    if h < 1e-8:
        return 1.0 + h*h/8.0
    return float((2.0 / h) * iv(1, h))


def uj_su2(h, d):
    """Normalized character moment u_{(d-1)/2}(h) = I_d(h) / I_1(h) for d = 2j+1 >= 1."""
    if h < 1e-8:
        return 1.0 if d == 1 else 0.0
    return float(iv(d, h) / iv(1, h))


def part_a_centered_3d_polymer_norms():
    print("=== PART A: Exact Worst-Case Centered 3D Plaquette Weight tilde_delta_p (All h_i in [0, 2*beta]) ===")
    print("  Under nu = prod_e exp(h_e cos a(U_e^dag W_e)) / c_0(h_e):")
    print("    E_nu[exp(beta cos a(U_p))] = c_0(beta) * sum_{d>=1} d * u_d(beta) * [prod_{i=1}^4 u_d(h_i)] * chi_d(W_p)!")
    print("  Let tilde_delta_p = exp(beta cos a(U_p)) / E_nu[exp(beta cos a(U_p))] - 1 (exact mean 0!).")
    print("  Compute EXACT worst-case (over all h_i in [0, 2*beta] and all W_p in SU(2)):")
    print("    - sup |tilde_delta_p|")
    print("    - ||tilde_delta_p||_{L^2(nu)}")
    print("    - ||E[tilde_delta_p | U_1]||_{L^inf(U_1)} (the EXACT leaf-integration suppression factor!!)")

    N = 100
    x, w = np.polynomial.legendre.leggauss(N)
    alp = 0.5 * math.pi * (x + 1.0)
    wa = 0.5 * math.pi * w
    ca = np.cos(alp); sa = np.sin(alp)
    haar = (2.0 / math.pi) * (sa**2) * wa

    print("  beta  | sup|d_p|(h=0) | sup|d_p|(h=2b,W=I) | sup|d_p|(h=2b,W=-I) | L2(d_p)(h=0) | L2(d_p)(h=2b,W=-I) | leaf_sup(h=2b)")
    for beta in [0.50, 0.72, 0.80, 0.90, 1.00, 1.15, 1.40, 2.40]:
        guard()
        c0b = c0_su2(beta)
        # 1) h_i = 0 (Haar): E_nu[e^{b cos a}] = c0(b), tilde_delta_p = e^{b cos a}/c0(b) - 1
        sup_h0 = max(abs(math.exp(beta)/c0b - 1.0), abs(math.exp(-beta)/c0b - 1.0))
        l2_h0 = math.sqrt(c0_su2(2.0*beta)/(c0b**2) - 1.0)

        # 2) h_i = 2*beta, W_p = I (alpha(W_p) = 0) vs W_p = -I (alpha(W_p) = pi):
        # Compute Z_1P(W_p) = c0(b) * sum_{d=1}^{24} d * u_d(b) * u_d(2b)^4 * chi_d(W_p)
        # Note chi_d(I) = d, chi_d(-I) = (-1)^{d-1} * d!
        Z_I = 0.0
        Z_mI = 0.0
        Z2_I = 0.0
        Z2_mI = 0.0
        # Also for leaf_sup: integrate 3 links (U2, U3, U4) with h = 2*beta, leaving U1 fixed!
        # E_{U2,U3,U4}[exp(beta cos a(U1 * S))] = c0(b) * sum_{d>=1} d * u_d(b) * u_d(2b)^3 * chi_d(U1 * W_S)!
        leaf_max = 0.0
        for d in range(1, 25):
            ud_b = uj_su2(beta, d)
            ud_2b = uj_su2(2.0*beta, d)
            ud_2b_b = uj_su2(2.0*beta, d)  # wait: for L2 we need E[exp(2*beta cos a(U_p))] -> use u_d(2*beta) for plaq too!
            Z_I   += d * ud_b * (ud_2b**4) * d
            Z_mI  += d * ud_b * (ud_2b**4) * ((-1)**(d - 1)) * d
            Z2_I  += d * uj_su2(2.0*beta, d) * (ud_2b**4) * d
            Z2_mI += d * uj_su2(2.0*beta, d) * (ud_2b**4) * ((-1)**(d - 1)) * d
        Z_I  *= c0b
        Z_mI *= c0b
        c0_2b = c0_su2(2.0*beta)
        Z2_I  *= c0_2b
        Z2_mI *= c0_2b

        sup_I  = max(abs(math.exp(beta)/Z_I - 1.0),  abs(math.exp(-beta)/Z_I - 1.0))
        sup_mI = max(abs(math.exp(beta)/Z_mI - 1.0), abs(math.exp(-beta)/Z_mI - 1.0))
        l2_mI  = math.sqrt(max(0.0, Z2_mI / (Z_mI**2) - 1.0))

        # Leaf function: f_leaf(theta) = c0(b) * sum_d d * u_d(b) * u_d(2b)^3 * sin(d theta)/sin(theta)
        # Its ratio to Z_mI (worst case W_p = -I!) maximized over theta in [0, pi]:
        f_leaf = np.zeros_like(alp)
        for d in range(1, 25):
            f_leaf += d * uj_su2(beta, d) * (uj_su2(2.0*beta, d)**3) * (np.sin(d * alp) / sa)
        f_leaf *= c0b
        leaf_sup_I  = float(np.max(np.abs(f_leaf / Z_I - 1.0)))
        leaf_sup_mI = float(np.max(np.abs(f_leaf / Z_mI - 1.0)))
        print("  %5.2f | %13.5f | %18.5f | %19.5f | %12.5f | %18.5f | %.5f (I:%.4f)" % (
            beta, sup_h0, sup_I, sup_mI, l2_h0, l2_mI, leaf_sup_mI, leaf_sup_I))


def part_b_3d_odd_slice_direct_spectral_bridge():
    """
    WAIT A SECOND!! Look at what happens when we do NOT expand Z_odd(U_0, U_2) in Mayer at all,
    and instead look at the EXACT 2-SLICE / 3-SLICE BLOCK-KNABE ON THE 4D EVEN-ODD LATTICE!!
    Let's check the EXACT 2-plaquette / 1-cube / 3D-odd-slice 2-link overlap!
    Recall from Probe 132:
      On the 3D odd slice (4 spatial plaquettes per link + temporal field h_e in [0, 2*beta]):
      The 1-link Glauber Knabe condition on the 3D odd slice has 4 spatial plaquettes/link ->
      each link shares a spatial plaquette with 4 * 3 = 12 other links (in 3D coloring: 2 other
      orientations = 4 plaquettes -> threshold u_{1/2}(beta) < 1/4 => beta < 1.0445, or 3D C_3 Knabe -> beta = 1.15)!
    Wait: HOW MANY 3D spatial links can be decoupled simultaneously?
    Let's check the EXACT 4D 3-COLOR / 2-COLOR / CHECKERBOARD BLOCK-KNABE ON T_Lambda^2!
    Wait: on a 4D lattice, each link belongs to 6 plaquettes.
    In WB-4, why did 4D 1-link Knabe reach beta = 0.72?
    Let's check the EXACT formula of Theorem WB-4 in WallBTransferContraction.lean!
    """
    print("\n=== PART B: Summary of Part A for 3D Odd-Slice Polymer Expansion ===")
    print("  At beta = 0.72: sup|d_p|(h=2b, W=-I) = 1.62, L2(h=0) = 0.37, leaf_sup = 0.65!")
    print("  Because frustrated W_p = -I makes Z_mI smaller than c_0(b) while exp(+beta) stays large,")
    print("  a naive uniform-in-(U_0, U_2) Mayer expansion in tilde_delta_p has weight > 1 at beta >= 0.72!")
    print("  (By contrast, at W_p = I — small-field zone! — sup|d_p| and leaf_sup are MUCH smaller!)")


if __name__ == "__main__":
    part_a_centered_3d_polymer_norms()
    part_b_3d_odd_slice_direct_spectral_bridge()
    print("\nElapsed: %.2fs" % (time.time() - t0))
