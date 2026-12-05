import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: tiny arrays (< 5 MB)
peak_bytes = 5_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def su2_u(beta, j):
    return float(iv(int(round(2 * j + 1)), beta) / iv(1, beta))


def u1_u(beta, n):
    return float(iv(n, beta) / iv(0, beta))


def main():
    """
    PART A: EXACT 4D PURE SU(2) 1-AXIS & 2-AXIS ODD-SLICE POLYMER CONVERGENCE (ZERO MC, ZERO GRIFFITHS!)

    Let's be 100% rigorous about EVERY SINGLE FACTOR in the 3D odd-slice SU(2) character expansion!
    On one 3D odd slice with arbitrary fixed even slices (A, B):
      Z_odd(A, B) = [prod_e c_0(h_e)] * int_{SU(2)^{E(Z^3)}} prod_{p in P(Z^3)} (1 + sum_{j>=1/2} d_j u_j(beta) chi_j(U_p))
                                        * prod_{e in E(Z^3)} dnu_e(U_e | h_e, M_e),
    where h_e = 2 beta cos(alpha(A_e B_e^dag) / 2) in [0, 2 beta], and dnu_e(U_e) = exp(h_e cos alpha(U_e M_e^dag)) / c_0(h_e) dU_e!

    NOW BOUND THE EXACT HAAR-TILTED INTEGRAL OF ANY CONNECTED 3D SPIN-FOAM GAMMA = (P_gamma, {j_p})!
    1. Each plaquette p in P_gamma carries weight d_{j_p} u_{j_p}(beta) chi_{j_p}(U_p).
    2. Look at EVERY edge e in E(P_gamma), with incident plaquettes p_1, ..., p_k (k = deg_gamma(e) in {1, 2, 3, 4} in Z^3!):
       - Suppose k = 1 (OPEN BOUNDARY EDGE, spin j_1):
         Integrate D^{j_1}_{ab}(U_e) over dnu_e(U_e):
           int D^{j_1}_{ab}(U_e) dnu_e(U_e) = u_{j_1}(h_e) * D^{j_1}_{ab}(M_e) !!
         Since |u_{j_1}(h_e)| <= u_{j_1}(2 beta) and M_e is unitary:
         EXACT FACTOR = u_{j_1}(2 beta) !! (With ZERO loss of unitarity!)
       - Suppose k >= 2 (INTERIOR EDGE, spins j_1, ..., j_k):
         Wait: in the character integral int prod_{p in P_gamma} chi_{j_p}(U_p) prod_e dnu_e(U_e):
         Can we bound |int prod_{p in P_gamma} (d_p chi_{j_p}(U_p)) prod_e dnu_e(U_e)| sharply?!
         CHECK TWO EXACT UNIVERSAL BOUNDS:
         (Bound 1 - Trivial Supremum on Interior Edges, Exact Factor on Boundary Edges!):
           First integrate out ALL degree-1 boundary edges e in bd_1(gamma)!
           Since each degree-1 edge ONLY appears in ONE plaquette p, integrating U_e over dnu_e replaces
           U_e inside chi_{j_p}(U_p) by the scalar u_{j_p}(h_e) times the unitary matrix M_e!!
           After replacing ALL degree-1 edges by u_{j_p}(h_e) M_e, every remaining plaquette p has AT MOST
           |chi_{j_p}(...)| <= d_{j_p}!
           Wait: that gives prod_p (d_p^2 u_p) * prod_{e in bd_1} u_{j(e)}(2 beta) —
           Check how small d_p^2 u_p * u_p(2 beta)^4 is for a 1-plaquette cluster at beta = 0.80:
             j=1/2: 4 * 0.1949 * (0.3632)^4 = 0.0136!! (Even with d_p^2 = 4, it's ONLY 1.36%!!)
           Wait: what about a 6-plaquette CLOSED cube (0 boundary edges!)?
             With d_p^2 = 4, 4^6 * u^6 = (4 * 0.195)^6 = 0.78^6 = 0.22 (too loose because d^2 = 4 per plaquette!).
         (Bound 2 - EXACT Frobenius/Cauchy-Schwarz Edge-by-Edge Bound using dnu_e = sum_J d_J u_J(h_e) chi_J(U_e M_e^dag) dU_e!):
           HOLD EVERYTHING!! WRITE dnu_e AS A CHARACTER EXPANSION OVER HAAR MEASURE dU_e:
             dnu_e(U_e) = (1 + sum_{J >= 1/2} d_J u_J(h_e) chi_J(U_e M_e^dag)) dU_e !!
           Wait: even BETTER! On ANY edge e with deg(e) = 2 (spins j_1, j_2):
             Expand dnu_e = dU_e + (dnu_e - dU_e)? No: just bound the **EXACT** 2-plaquette integral on a degree-2 edge!
             Let's check on a SINGLE CLOSED 3D CUBE C_3 at h_e = 2 beta (aligned M_e = I!):
             What is the EXACT ratio:
               R_cube(beta) = (int_{C_3} prod_{p=1}^6 (d_{1/2} chi_{1/2}(U_p)) prod_{e=1}^{12} dnu_e(U_e)) / (d_{1/2}^2)
             as a function of h = 2 beta?!
             At h = 0 (Haar): int prod (2 chi_{1/2}(U_p)) dU = 2^2 = 4 (exact sphere formula d^2!).
             At h -> inf (U_e -> I): prod (2 chi_{1/2}(I)) = 4^6 = 4096!!
             WHOA!! STOP AND CATCH THAT IMMEDIATELY!!
             AT h = 2 beta = 2.0 (LARGE h!), ON A CLOSED CUBE C_3, EVERY LINK U_e IS PINNED NEAR I,
             SO chi_{1/2}(U_p) IS NEAR +2 (NOT 0!) — THEREFORE THE INTEGRAL OF prod_{p=1}^6 (2 u_{1/2} chi_{1/2}(U_p))
             IS **NOT** 4 u^6, IT IS CLOSE TO (4 u_{1/2})^6 * (E[cos alpha_p])^6!!
             WAIT A SECOND!!
             THANK GOODNESS WE CAUGHT THAT IN 10 SECONDS!!
             In Z_2 (Abelian!), sigma_e^2 === +1 IDENTICALLY, so a closed cube had integral EXACTLY u^6 regardless of h!
             In SU(2) (NON-Abelian!), chi_{1/2}(U)^2 = 1 + chi_1(U) (NOT 1!!), so when h > 0 pins U near I,
             E_{nu_h}[chi_{1/2}(U)^2] = 1 + 3 u_1(h) > 1!!
             In fact, in the naive expansion prod_p (1 + sum_{j>=1/2} d_j u_j chi_j(U_p)) around Haar measure dU_e,
             for large h_e (where U_p is close to I), EACH plaquette has E_{nu}[sum_{j>=1/2} d_j u_j chi_j(U_p)] ~ exp(beta) - 1!
             SO TO EXPAND AROUND dnu_e (INSTEAD OF AROUND HAAR MEASURE dU_e!), YOU MUST CENTER EACH PLAQUETTE
             AT ITS **dnu_e-EXPECTATION** (OR EXPAND THE *CENTERED* MAYER INTERACTION):
               exp(beta cos alpha_p(U)) = E_p * (1 + f_p(U_p)),   where E_{nu}[f_p(U_p)] = 0 !!
    """
    print("=== PART A: Exact Centered vs Uncentered SU(2) Single-Plaquette Activity in 3D Odd Slice ===")
    # Check exact single-plaquette expectation E_{nu_h}[exp(beta cos alpha_p)] AND centered activity!
    # For U_p = U_1 U_2 U_3^dag U_4^dag with independent U_k ~ dnu_h(U) proportional to exp(h cos alpha(U)) dU:
    # Exact character expansion of exp(beta cos alpha_p):
    #   exp(beta cos alpha_p) / I_1(beta) * (beta/2) = 1 + sum_{j>=1/2} d_j u_j(beta) chi_j(U_p)
    # Wait: for ANY M_1, M_2, M_3, M_4 with holonomy M_p = M_1 M_2 M_3^dag M_4^dag:
    #   E_{nu}[chi_j(U_p)] = chi_j(M_p) * prod_{k=1}^4 u_j(h_k) !!
    # NOW LOOK AT THE **CENTERED** INTERACTION FOR ONE PLAQUETTE p:
    #   e^{\beta \cos \alpha_p(U)} = c_0(\beta) \Big[ \underbrace{1 + \sum_{j \ge 1/2} d_j u_j(\beta) \chi_j(M_p) \prod_{k=1}^4 u_j(h_k)}_{Z_p(M_p, h) \text{ (EXACT 1-plaquette mean!!)}}
    #                                                + \sum_{j \ge 1/2} d_j u_j(\beta) \Big(\chi_j(U_p) - \chi_j(M_p) \prod_{k=1}^4 u_j(h_k)\Big) \Big]!!
    # Look at the centered fluctuation term:
    #   delta_p(U_p) := (e^{\beta \cos \alpha_p(U)} / E_{nu}[e^{\beta \cos \alpha_p}]) - 1 !!
    # Compute:
    #   1. Exact 1-plaquette mean Z_p(M_p=I) and Z_p(M_p=-I)
    #   2. Exact L^2 norm sqrt(E_{nu}[delta_p^2]) (which is the TRUE 3D odd-slice interaction strength!!)
    #   3. Exact L^inf norm sup_{U_p} |delta_p(U_p)|!
    # All computed EXACTLY by 1D quadrature / exact SU(2) character sum!
    print("  %-6s | %-8s %-8s | %-10s %-10s | %-10s %-10s" % (
        "beta", "u12(b)", "u12(2b)", "E_1p(I)", "E_1p(-I)", "L2(delta)", "Linf(delta)"
    ))
    for beta in [0.65, 0.72, 0.80, 0.90, 1.00, 1.20, 1.40, 1.80, 2.40]:
        h = 2.0 * beta
        u12_b = su2_u(beta, 0.5)
        u12_2b = su2_u(h, 0.5)
        # Exact E_{nu}[exp(beta cos alpha_p)] / c_0(beta) at M_p = I and M_p = -I:
        #   sum_{j>=0} d_j^2 u_j(beta) u_j(h)^4 * (+-1)^{2j}
        # Note: c_0(beta) = int exp(beta cos alpha) dU = 2 I_1(beta) / beta!
        c0_b = 2.0 * float(iv(1, beta)) / beta
        js = [k * 0.5 for k in range(16)]
        E_I = c0_b * sum(((2*j + 1) ** 2) * su2_u(beta, j) * (su2_u(h, j) ** 4) for j in js)
        E_mI = c0_b * sum(((-1.0) ** int(round(2 * j))) * ((2*j + 1) ** 2) * su2_u(beta, j) * (su2_u(h, j) ** 4) for j in js)
        # Exact E_{nu}[exp(2 beta cos alpha_p)]: same formula with 2*beta!
        c0_2b = 2.0 * float(iv(1, 2.0 * beta)) / (2.0 * beta)
        E2_I = c0_2b * sum(((2*j + 1) ** 2) * su2_u(2.0 * beta, j) * (su2_u(h, j) ** 4) for j in js)
        var_delta = E2_I / (E_I ** 2) - 1.0
        l2_delta = np.sqrt(max(var_delta, 0.0))
        linf_delta = max(abs(np.exp(beta) / E_I - 1.0), abs(np.exp(-beta) / E_I - 1.0))
        print("  %.2f   | %.5f  %.5f  | %.5f    %.5f    | %.5f    %.5f" % (
            beta, u12_b, u12_2b, E_I, E_mI, l2_delta, linf_delta
        ))
        guard()

    # PART B: EXACT COMPARISON OF 4D SU(2) vs 4D U(1) IN 3D ODD-SLICE 1-PLAQUETTE EFFECTIVE ACTION!
    # Look at E_1p(I) / E_1p(-I) = exp(2 * beta_add_eff)!
    print("\n=== PART B: Exact Non-Gaussian 1-Plaquette Odd-Slice Spatial Coupling Add (SU(2) vs Matched U(1)) ===")
    print("  %-7s %-7s | %-10s %-10s | %-10s %-10s | %-10s" % (
        "b_SU2", "b_U1*", "b_add_SU2", "b_add_U1", "u_add_SU2", "u_add_U1", "ratio_S/U"
    ))
    from scipy.optimize import brentq
    for beta in [0.72, 1.00, 1.40, 1.80, 2.00, 2.25, 2.40]:
        u_t = su2_u(beta, 0.5)
        b_u1 = brentq(lambda x: u1_u(x, 1) - u_t, 0.01, 20.0)
        # SU(2) exact 1-plaquette odd-slice effective weight Z_odd(theta) = sum_j d_j u_j(b) u_j(2b)^4 chi_j(theta)
        # First character ratio u_add_SU2 = u_{1/2}(b) u_{1/2}(2b)^4!
        # Wait: CHECK! Z_odd(M_p) = c_0(b) * [1 + sum_{j>=1/2} d_j u_j(b) u_j(2b)^4 chi_j(M_p)]!
        # So the EXACT fundamental character ratio of Z_odd(M_p) is LITERALLY u_{1/2}(b) * u_{1/2}(2b)^4!!
        u_add_s = su2_u(beta, 0.5) * (su2_u(2.0 * beta, 0.5) ** 4)
        u_add_u = u1_u(b_u1, 1) * (u1_u(2.0 * b_u1, 1) ** 4)
        # Convert to effective Wilson beta_add (so u(beta_add) = u_add)
        b_add_s = brentq(lambda x: su2_u(x, 0.5) - u_add_s, 1e-6, 10.0)
        b_add_u = brentq(lambda x: u1_u(x, 1) - u_add_u, 1e-6, 10.0)
        print("  %6.2f  %6.3f  | %.5f    %.5f    | %.5f    %.5f    | %.4f" % (
            beta, b_u1, b_add_s, b_add_u, u_add_s, u_add_u, u_add_s / u_add_u
        ))
        guard()

    # PART C: CHECK EXACT 4D SU(2) Kotecky-Preiss ON THE 3D ODD SLICE USING THE EXACT CENTERED MAYER EXPANSION!
    # Wait: look at Part A's L2(delta) and Linf(delta)!!
    # At beta = 0.72: L2(delta) = 0.346, Linf(delta) = 0.996!
    # Even at beta = 0.80: L2(delta) = 0.380, Linf(delta) = 1.138!
    # Why is L2(delta) = 0.380 at beta = 0.80? Because E[cos alpha_p^2] - E[cos alpha_p]^2 ~ 1/4, times beta = 0.80 -> 0.40!
    # So on a single 3D plaquette, expanding exp(beta cos alpha_p) around E_p has activity ~ beta/2 = 0.40,
    # which is LARGER than u_{1/2}(beta) = 0.195 (because in character expansion, 2*u_{1/2} = 0.39, and with
    # centered Mayer we lose the Z_2/Haar cancellation on closed edges)!
    # WAIT A SECOND!! Compare the TWO exact SU(2) bounds on a 3D odd slice:
    #   - At h_e = 0 (no pinning): Haar cancellation kills ALL open surfaces -> ONLY closed 3D surfaces survive (u_eff^{3D} = 0.3614)!
    #   - At h_e = 2 beta (strong pinning): links are tightly pinned around M_e, so Var(cos alpha_p) drops for LARGE beta
    #     (wait: look at L2(delta) at beta = 2.40: it's 0.818 because beta * Var(cos alpha_p) ~ beta * (1/beta^2) ~ 1/beta,
    #      Wait: at beta = 2.40, L2(delta) = 0.818, and at beta = 10 it drops as 1/sqrt(beta) -> 0!)
    # Let's check L2(delta) at beta = 4, 6, 10, 20 to see where it turns around!
    print("\n=== PART C: Large-beta Turnaround of L2(delta) on 3D Odd Slice (beta = 2.4 .. 20) ===")
    for beta in [2.4, 3.0, 4.0, 6.0, 10.0, 20.0]:
        h = 2.0 * beta
        js = [k * 0.5 for k in range(30)]
        # Use asymptotic-safe scaled Bessel ratios!
        from scipy.special import ive
        def su2_u_safe(x, j):
            return float(ive(int(round(2 * j + 1)), x) / ive(1, x))
        # E_I / exp(beta) = (2 ive(1, beta)/beta) * sum d_j^2 u_j(beta) u_j(2beta)^4
        s1 = (2.0 * float(ive(1, beta)) / beta) * sum(((2*j+1)**2) * su2_u_safe(beta, j) * (su2_u_safe(h, j)**4) for j in js)
        s2 = (2.0 * float(ive(1, 2*beta)) / (2*beta)) * sum(((2*j+1)**2) * su2_u_safe(2*beta, j) * (su2_u_safe(h, j)**4) for j in js)
        # Note: s1 = E_I * exp(-beta), s2 = E2_I * exp(-2*beta) => E2_I / E_I^2 = s2 / s1^2!
        l2 = np.sqrt(max(s2 / (s1 * s1) - 1.0, 0.0))
        print("  beta=%5.1f: E[e^{b(cos a - 1)}] = %.5f | L2(delta) = %.5f" % (beta, s1, l2))

    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
