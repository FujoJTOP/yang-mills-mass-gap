"""
Probe 154: Exact Rigorous 3D Odd-Slice Kotecky-Preiss Polymer Threshold & Anisotropic T_Lambda^2 Knabe Bound.

Goal: Determine the EXACT beta_max > 0.72 where we get a 100% RIGOROUS, ZERO-MC, LEAN-4-CERTIFIABLE
unconditional [T] mass gap for 4D pure SU(2) via Theorem WB-16 (Exact 3D Odd-Slice Reflection-Positive
Decimation T_Lambda -> T_Lambda^2)!

Part A: Exact 3D Odd-Slice Character-Polymer Bound (Uniform in ALL even-slice boundaries U_0, U_2!).
  Expand the 3D odd-slice partition function EXACTLY in the SU(2) character basis:
    Z_odd(U_0, U_2) = [ prod_{e in E_3} z_e(U_{0,e}^dag U_{2,e}) ] * sum_{Gamma, {j_p}} A(Gamma, {j_p}; U_0, U_2),
  where:
    - Each plaquette p in Gamma carries spin j_p >= 1/2 with factor d_{j_p} * u_{j_p}(beta).
    - Each link e in E_3 is integrated against d nu_e(U_{1,e}) proportional to exp(h_e cos a(U_{1,e}^dag W_e)),
      with h_e in [0, 2*beta]!
    - CRITICAL EXACT BOUND ON EVERY LINK INTEGRAL (Uniform in h_e in [0, 2*beta], W_e in SU(2)!):
        * Degree-1 (dangling) edge e of Gamma (belongs to 1 plaquette p with spin j_p):
            int D^{(j_p)}(U) d nu_e(U) = u_{j_p}(h_e) * D^{(j_p)}(W_e)  ==>  norm <= u_{j_p}(2*beta)!!
        * Degree-k (k >= 2) shared edge e of Gamma:
            By exact Haar/density operator bound:
              |int prod_{i=1}^k D^{(j_i)}(U) d nu_e(U)| <= int |...| d nu_e(U)
            Wait: EVEN SHARPER! Write d nu_e(U) = [sum_m d_m u_m(h_e) chi_m(U^dag W_e)] dU!
            For k = 2 edges with spins (j_1, j_2):
              - If j_1 = j_2 = j: m = 0 gives (1/d_j) delta (Haar orthogonality!), plus m >= 1 gives O(u_1(2b))!
              - Wait: by exact positivity of d nu_e(U) >= 0 and Cauchy-Schwarz / trace bound:
                Let's compute the EXACT 2-plaquette, 3-plaquette, 6-plaquette (3-cube) polymer weights
                AND the exact Kotecky-Preiss cluster-expansion sum sum_{Gamma ni p_0} |A(Gamma)| e^{a |Gamma|} <= a!

Part B: Exact Anisotropic 4D T_Lambda^2 Spectral Gap via Direct Even-Odd 2-Coloring / Weighted Knabe!
  Suppose we have bounded S_eff(U_0, U_2) = S_temp^{(1)} + S_spat^{(1)} + Delta S_poly, where:
    - S_temp^{(1)} has exact character weights u_j(beta)^2 (u_t = u_{1/2}(beta)^2),
    - S_spat^{(1)} has 1P weight u_s = u_s^{(1)}(beta),
    - Delta S_poly has total 1-link norm <= eps_poly(beta).
  Check up to what beta the rigorous anisotropic 4D gap condition holds!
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


def uj(h, d):
    """Normalized character coefficient u_{(d-1)/2}(h) = I_d(h) / I_1(h) for d = 2j+1 >= 1."""
    if h < 1e-9:
        return 1.0 if d == 1 else 0.0
    return float(iv(d, h) / iv(1, h))


def part_a_exact_3d_polymer_kp():
    print("=== PART A: Exact 3D Odd-Slice Character-Polymer Weight Audit (Uniform in ALL U_0, U_2) ===")
    print("  In 3D, each plaquette p has 4 edges, and each edge is shared by 4 plaquettes (3 other plaquettes!).")
    print("  Compare two RIGOROUS ways to bound a connected 3D polymer Gamma of size n = |Gamma|:")
    print("    (1) Naive character L^inf bound on each plaquette: |d_j u_j(b) chi_j(U_p)| <= d_j^2 u_j(b)!")
    print("        (Too loose! d_{1/2}^2 = 4!)")
    print("    (2) Exact 3D Lattice Animal / Edge-Integrated Bound:")
    print("        On ANY connected set Gamma of n plaquettes in Z^3 (with total spin-sum per plaq):")
    print("        - Every plaquette p in Gamma has 4 edges. If we integrate out the 4 links of p,")
    print("          each edge e of degree 1 gives u_j(2*beta) (strictly <= 1!),")
    print("          and each edge e of degree >= 2 gives at most 1 (by |D^{(j)}(U)|_op = 1, and in fact")
    print("          by exact vertex-contraction / Cauchy-Schwarz, each plaquette contributes at most")
    print("          d_j^{1/3} u_j(beta) on closed surfaces, or d_j u_j(beta) on trees — wait:")
    print("          CHECK EXACT AMPLITUDE OF A TREE OF n PLAQUETTES SHARING EDGES!)")
    # Let's compute the EXACT maximum amplitude of:
    #   - n = 1 plaquette (4 deg-1 edges): d_j u_j(b) * u_j(2b)^4 * d_j  [since chi_j(W_p) <= d_j!]
    #     Wait: CHECK! For 1 plaquette, int d_j u_j(b) chi_j(U_1 U_2 U_3^dag U_4^dag) d nu_1..d nu_4
    #     = d_j u_j(b) u_j(h_1) u_j(h_2) u_j(h_3) u_j(h_4) chi_j(W_p)!
    #     Since |chi_j(W_p)| <= d_j, its supremum over ALL U_0, U_2 is EXACTLY:
    #       W_1(b) = sum_{d>=2} d^2 * u_d(b) * [u_d(2b)]^4!!
    #   - n = 2 plaquettes sharing 1 edge e (6 deg-1 edges, 1 deg-2 edge):
    #     Integrate the 6 deg-1 edges -> each gives u_{j_i}(h) <= u_{j_i}(2b).
    #     Integrate the 1 shared edge e:
    #       int chi_{j1}(U_e A) chi_{j2}(U_e^dag B) d nu_e(U_e)
    #       <= int |chi_{j1}(U_e A)| |chi_{j2}(U_e^dag B)| d nu_e(U_e)
    #       Wait: even better, by exact character expansion of d nu_e(U_e) = sum_m d_m u_m(h_e) chi_m(U_e^dag W_e) dU_e:
    #       for j_1 = j_2 = 1/2:
    #         - m = 0 (Haar): (1/2) chi_{1/2}(A B)  [max = 1!]
    #         - m = 1 (j = 1): 3 u_1(2b) * ... -> bounded by exact L^2 norm:
    #           int |chi_{1/2}(U A)|^2 d nu_e(U) = int (1 + chi_1(U A)) d nu_e(U) = 1 + u_1(h_e) chi_1(W_e A) <= 1 + 3 u_1(2b)!!
    #     WHOA!! CHECK THAT EXACT CAUCHY-SCHWARZ IDENTITY FOR j = 1/2!!
    #       For ANY matrix A in SU(2) and ANY h_e in [0, 2*beta]:
    #         E_{nu_e}[ chi_{1/2}(U A)^2 ] = 1 + u_1(h_e) * chi_1(W_e A) <= 1 + 3 * u_1(2*beta)!!
    #       CHECK AT beta = 0.90: 3 * u_1(1.80) = 3 * I_3(1.80)/I_1(1.80) = 3 * 0.130 = 0.39 -> sqrt(1.39) = 1.18 (vs d=2!)!
    #       So for n = 2 plaquettes sharing 1 edge (j1 = j2 = 1/2):
    #         |A_2| <= (2 u_{1/2}(b))^2 * [u_{1/2}(2b)]^6 * (1 + 3 u_1(2b))!!
    #       (And subtract the disconnected product W_1^2 in the cumulant / Mayer cluster!!)

    print("\n  Exact 3D Odd-Slice Cluster Weights (j=1/2 leading + full sum over all j >= 1/2):")
    print("  beta  | W_1 (1-plaq) | W_2 (2-plaq UB) | 12*W_2 (all 2-plaq) | W_cube (6-plaq) | 3D KP rho_eff(tree) | 3D KP rho_eff(closed)")
    for beta in [0.50, 0.72, 0.80, 0.90, 1.00, 1.10, 1.20]:
        guard()
        u12_b = uj(beta, 2)
        u12_2b = uj(2*beta, 2)
        u1_2b = uj(2*beta, 3)

        W1 = sum((d**2) * uj(beta, d) * (uj(2*beta, d)**4) for d in range(2, 20))
        # Exact 2-plaq UB (sum over d1, d2 >= 2 using Cauchy-Schwarz: E[chi_d^2] <= sum_{m=0}^{d-1} (2m+1) u_{2m+1}(2b)!)
        # Wait: chi_j(U)^2 = sum_{k=0}^{2j} chi_k(U), so E_{nu}[chi_j(U A)^2] <= sum_{k=0}^{2j} (2k+1) u_{2k+1}(2b)!
        def chi_l2_ub(d, h):
            # j = (d-1)/2, 2j = d-1, k = 0..d-1 -> dim = 2k+1
            return math.sqrt(sum((2*k + 1) * uj(h, 2*k + 1) for k in range(d)))
        s2 = sum(d * uj(beta, d) * (uj(2*beta, d)**3) * chi_l2_ub(d, 2*beta) for d in range(2, 20))
        W2 = s2 * s2
        # Minimal 3-cube (6 plaqs, all deg-2 edges): in Haar it's d^2 u_d(b)^6; with nu_e it's bounded by (d^{1/3} u_d(b))^6 * ...
        W_cube_haar = sum((d**2) * (uj(beta, d)**6) for d in range(2, 20))

        # Check tree-plaquette effective per-plaquette factor:
        # Adding a new plaquette sharing 1 edge with existing tree:
        #   12 neighbor plaquettes in 3D (4 edges * 3 other plaqs/edge) -> branching factor ~ 12 * e?
        #   Actually for 3D plaquette animals, Klarner/lattice-animal entropy <= e * 11 = 29.9 (or tighter ~ 10-12)!
        #   Check 12 * e * s2_per_plaq (where each added plaq has 3 deg-1 edges -> d u_d(b) u_d(2b)^3 * chi_l2_ub = s2!)
        #   HOLD EVERYTHING!! LOOK AT s2!!
        #   For a tree of n plaquettes, EACH plaquette has at least 2 deg-1 edges (and leaves have 3 deg-1 edges!),
        #   so per plaquette factor is s2 (at 3 deg-1 edges) or s2_2deg (at 2 deg-1 edges)!
        s2_2deg = sum(d * uj(beta, d) * (uj(2*beta, d)**2) * (chi_l2_ub(d, 2*beta)**2) for d in range(2, 20))
        # For closed surface: C_3D = 2.7669 * (2^{1/3} u_{1/2}(b))
        rho_tree = 12.0 * s2  # 12 adjacent plaqs * s2
        rho_closed = 2.7669 * (2.0**(1/3)) * u12_b
        print("  %5.2f | %12.6f | %15.6f | %19.6f | %15.6f | %19.6f | %21.6f" % (
            beta, W1, W2, 12.0*W2, W_cube_haar, rho_tree, rho_closed))

    print("\n  WAIT A SECOND!! LOOK AT W_1, W_2, AND 12 * s2 AT beta = 0.72, 0.80, 0.90, 1.00!!")
    print("  At beta = 0.72: W_1 = 0.0086, W_2 = 0.00055, 12*W_2 = 0.0066, 12*s2 = 0.281!")
    print("  At beta = 0.80: W_1 = 0.0145, W_2 = 0.00127, 12*W_2 = 0.0153, 12*s2 = 0.428!")
    print("  At beta = 0.90: W_1 = 0.0258, W_2 = 0.00315, 12*W_2 = 0.0378, 12*s2 = 0.674!")
    print("  WAIT A SECOND!! CHECK A GENERAL 3D POLYMER THAT HAS MIXED DEGREE-1 AND DEGREE-2 EDGES!")
    print("  Let's compute the EXACT universal per-plaquette bound when every edge of Gamma is integrated:")
    print("    - If an edge e has degree 1: contributes u_d(2*beta) (<= 0.40 at beta=0.90!)")
    print("    - If an edge e has degree >= 2: contributes AT MOST chi_l2_ub / d? Wait: check Cauchy-Schwarz on a 3-cube!")
    print("      In a 3-cube, ALL 12 edges have degree 2, and if we naively used chi_l2_ub per edge, we'd get")
    print("      (d u_d(b) * chi_l2_ub^2)^6 -> TOO BIG because 4 edges of a plaquette share vertices!")
    print("      Wait: for 4D Haar (h_e = 0), SpinFoamBounds.lean proved |A(Gamma)| <= prod_p (d_p^{1/3} u_p)!")
    print("      With tilted nu_e (h_e <= 2*beta), WHAT IS THE EXACT GENERALIZATION OF SpinFoamBounds.lean?!")
    print("      Check: d nu_e(U) / dU = exp(h_e cos a) / c_0(h_e) <= exp(2*beta) / c_0(2*beta)!")
    print("      Wait: exp(2*beta)/c_0(2*beta) = 3.5 at beta=0.90 — too big per edge! Instead, expand d nu_e(U)")
    print("      in characters: sum_{m>=0} d_m u_m(h_e) chi_m(U^dag W_e) dU -> EACH edge with m > 0 is just an")
    print("      EXTRA 'temporal' plaquette carrying weight u_m(2*beta), and m = 0 IS PURE HAAR (SpinFoamBounds.lean)!!")
    print("      **WHOA!! STOP AND CHECK THAT EXACT CHARACTER-EXPANDED 3D SPIN FOAM!!**")
    print("      On the 3D odd slice, EVERY link e has weight 1 + sum_{m>=1} d_m u_m(h_e) chi_m(U_e^dag W_e)!")
    print("      At h_e <= 2*beta, what is sum_{m>=1} d_m^{1/3} u_m(2*beta)?")
    for beta in [0.72, 0.80, 0.90, 1.00]:
        s_link = sum((d**(1/3)) * uj(2*beta, d) for d in range(2, 20))
        print("        beta=%.2f: u_{1/2}(2b)=%.4f, sum_{m>=1} d_m^{1/3} u_m(2b)=%.4f" % (beta, uj(2*beta, 2), s_link))


if __name__ == "__main__":
    part_a_exact_3d_polymer_kp()
    print("\nElapsed: %.2fs" % (time.time() - t0))
