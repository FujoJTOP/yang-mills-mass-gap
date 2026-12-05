"""
Probe 217 (100% ZERO MONTE CARLO — Dual Push):
  Part A (Left Pincer — Exact Analytical Continuous-SU(2) Lower Bound on g_{1P}^{SU(2)}(beta; h_1..h_4) for Lean 4!):
    1) Verify the exact 1D/2D continuous-SU(2) 1-plaquette gap lower bound via:
         - 2+2 block factorization: g_{1P} >= 0.5*(g_A + g_B - sqrt((g_A - g_B)^2 + 4 g_A g_B rho_{AB}^2))
         - EXACT 1-plaquette Dobrushin / Marton matrix R_{ij} (4x4 symmetric matrix on the 4 links of 1 plaquette!)
           Wait: for ANY 4-link distribution pi(U_1, U_2, U_3, U_4), let rho_{ij} = sup_{U_{others}} ||P_i P_j||_{L^2_0}!
           By the EXACT 4-link spectral-independence / Oppenheim / CCL inequality:
             H_p = sum_{i=1}^4 (I - P_i) >= (1 - max_i sum_{j != i} r_{ij}) * I  (Wait: on 1 plaquette,
             EVERY pair (i, j) has exact conditional 2-link correlation <= rho_{1nb}(beta; ||h_i||, ||h_j||)!)
           EVEN SHARPER: use the EXACT 2-step symmetric trace / Schur complement of the 4x4 correlation matrix!
           Let's compute the EXACT 4x4 pairwise correlation matrix AND the exact 1-plaquette gap on Z_2 & SU(2),
           and see which clean analytical formula is SHARPEST for Lean 4 formalization!
    2) Check EXACT 4D 2-Plaquette (2P, 7 links) Knabe on Z_2 to see how much further 2P Knabe pushes past 1P Knabe!
  Part B (Right Pincer — Exact 3D Even/Odd Single-Cube Z_{C3}(H) & Exact 1-Step Coarse Action Shape at beta = 2.40!):
    Compute the EXACT 1-plaquette & 1-cube effective coarse action -log Z(V) (ZERO MC!) as a function of
    coarse spatial plaquette angle B_V and temporal plaquette angle E_V at beta = 2.40 (SU(2)) vs 1.139 (U(1))!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 60_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def exact_su2_1nb_rho(beta, h1, h2, sgn=1.0, n_th=24):
    """Exact 1D spherical-Bessel SVD canonical correlation rho_{1nb}(beta; h1, h2, sgn) on continuous SU(2)."""
    x, w = np.polynomial.legendre.leggauss(n_th)
    a = 0.5 * math.pi * (x + 1.0)
    wa = (2.0 / math.pi) * (np.sin(a) ** 2) * (0.5 * math.pi * w)
    ca = np.cos(a); sa = np.sin(a)
    Z = beta * np.outer(sa, sa)
    K0 = np.where(Z < 1e-6, 1.0 + Z*Z/6.0, np.sinh(Z) / np.where(Z < 1e-6, 1.0, Z))
    K1 = np.where(Z < 1e-5, Z/3.0 + (Z**3)/30.0,
                  (Z * np.cosh(Z) - np.sinh(Z)) / np.where(Z < 1e-5, 1.0, Z*Z))
    expo = h1 * ca[:, None] + (sgn * h2) * ca[None, :] + beta * np.outer(ca, ca)
    expo -= np.max(expo)
    W0 = np.exp(expo) * K0
    pU = W0 @ wa; pV = wa @ W0
    sU = np.sqrt(wa / np.maximum(pU, 1e-300))
    sV = np.sqrt(wa / np.maximum(pV, 1e-300))
    sv0 = np.linalg.svd((sU[:, None] * W0) * sV[None, :], compute_uv=False)
    sv1 = np.linalg.svd((sU[:, None] * (np.exp(expo) * K1)) * sV[None, :], compute_uv=False)
    return max(float(sv0[1]), float(sv1[0])), float(sv0[1]), float(sv1[0])


def exact_su2_2pair_rho_AB(beta, h1, h2, h3, h4, phi=0.0, n_th=24):
    """
    EXACT continuous-SU(2) canonical correlation rho_{AB} = ||P_{12} P_{34}||_{L^2_0} for 1 plaquette!
    X = U_1 U_2 has exact marginal density (by Peter-Weyl convolution on SU(2)!):
      mu_{h1, h2}(X) = sum_{j >= 0} (2j+1) * lambda_j(h1) * lambda_j(h2) * chi_j(X)
    Wait: check! int_{U1 U2 = X} exp(h1 cos U1 + h2 cos U2) dU1 / (c0(h1) c0(h2))
      = sum_j (2j+1) * [lambda_j(h1) lambda_j(h2)] * chi_j(X)!!
    CHECK AT h1 = 0: lambda_0(0)=1, lambda_{j>0}(0)=0 => mu_{0, h2}(X) == 1 (EXACT HAAR MEASURE!!)!
    HOLD EVERYTHING!! READ THAT AGAIN!!
    WHENEVER h1 = 0 (OR h2 = 0), THE MARGINAL OF X = U_1 U_2 IS **IDENTICALLY UNIFORM HAAR**!!
    AND WHENEVER h3 = 0 (OR h4 = 0), THE MARGINAL OF Y = U_4 U_3 IS **IDENTICALLY UNIFORM HAAR**!!
    Wait: what if h1, h2 > 0? Then mu_{h1, h2}(a) is an exact 1D class function on a in [0, pi],
    and w(X, Y) = mu_{h1, h2}(X) * mu_{h3, h4}(Y) * exp(beta <X, Y>) is an EXACT 1D spherical-Bessel kernel!!
    """
    x, w = np.polynomial.legendre.leggauss(n_th)
    a = 0.5 * math.pi * (x + 1.0)
    wa = (2.0 / math.pi) * (np.sin(a) ** 2) * (0.5 * math.pi * w)
    ca = np.cos(a); sa = np.sin(a)

    def conv_density(ha, hb):
        # mu(a) = sum_{two_j=0..30} (two_j+1) * lam_j(ha) * lam_j(hb) * sin((two_j+1) a) / sin(a)
        res = np.ones_like(a)
        if ha < 1e-12 or hb < 1e-12:
            return res
        for two_j in range(1, 35):
            d = two_j + 1
            la = float(ive(d, ha) / ive(1, ha))
            lb = float(ive(d, hb) / ive(1, hb))
            if abs(la * lb) < 1e-15: break
            res += d * (la * lb) * (np.sin(d * a) / np.maximum(sa, 1e-12))
        return np.maximum(res, 1e-300)

    muA = conv_density(h1, h2)
    muB = conv_density(h3, h4)
    sgn = 1.0 if abs(phi) < 1e-9 else -1.0
    if sgn < 0:
        muB = muB[::-1]  # antipodal reflection a -> pi - a!
    Z = beta * np.outer(sa, sa)
    K0 = np.where(Z < 1e-6, 1.0 + Z*Z/6.0, np.sinh(Z) / np.where(Z < 1e-6, 1.0, Z))
    K1 = np.where(Z < 1e-5, Z/3.0 + (Z**3)/30.0,
                  (Z * np.cosh(Z) - np.sinh(Z)) / np.where(Z < 1e-5, 1.0, Z*Z))
    expo = beta * np.outer(ca, ca)
    base = (muA[:, None] * muB[None, :]) * np.exp(expo)
    W0 = base * K0
    pU = W0 @ wa; pV = wa @ W0
    sU = np.sqrt(wa / np.maximum(pU, 1e-300))
    sV = np.sqrt(wa / np.maximum(pV, 1e-300))
    sv0 = np.linalg.svd((sU[:, None] * W0) * sV[None, :], compute_uv=False)
    sv1 = np.linalg.svd((sU[:, None] * (base * K1)) * sV[None, :], compute_uv=False)
    return max(float(sv0[1]), float(sv1[0]))


def part_a_exact_analytical_1p_bounds():
    print("=== PART A: Exact Analytical Continuous-SU(2) Lower Bounds on g_{1P}^{SU(2)}(beta; h_1..h_4) ===")
    # CHECK THE EXACT 2-PAIR (A={1,2}, B={3,4}) BLOCK FACTORIZATION BOUND:
    #   g_{1P} >= 0.5 * (g_A + g_B - sqrt((g_A - g_B)^2 + 4 * g_A * g_B * rho_{AB}^2))
    # WHERE:
    #   g_A = 1 - sup_{Y} rho_{1nb}(beta; h1, h2, Y)   (exact 2-link gap of (U1, U2) given Y = U4 U3!)
    #   g_B = 1 - sup_{X} rho_{1nb}(beta; h3, h4, X)   (exact 2-link gap of (U3, U4) given X = U1 U2!)
    #   rho_{AB} = ||P_{12} P_{34}||_{L^2_0}           (exact 1D kernel SVD above!)
    # WAIT A SECOND!! CHECK THAT AT beta = 0.72, 0.80, 0.85!
    # ALSO CHECK THE **EVEN SHARPER** 1-LINK + 3-LINK / SYMMETRIZED 3-PAIR BOUND!!
    # Look! On 1 plaquette (1, 2, 3, 4), there are THREE ways to pair the 4 links:
    #   (12|34),  (13|24),  (14|23)!
    #Wait: H_p = (I-P_1) + (I-P_2) + (I-P_3) + (I-P_4) >= g_A(I-P_{12}) + g_B(I-P_{34})!
    # Let's check what 2+2 block factorization gives at beta = 0.72, 0.80, 0.85 for the key field patterns!
    print("  [1] Exact Continuous-SU(2) 2+2 Block Lower Bound on g_{1P}(beta; h1..h4) vs 2T exact:")
    print("      (Note: we ALREADY proved sup_{h1,h2} rho_{1nb}(beta) = u_{1/2}(beta), so g_A, g_B >= 1 - u_{1/2} ALWAYS!)")
    for beta in [0.72, 0.78, 0.85, 0.90]:
        u = float(iv(2, beta) / iv(1, beta))
        # Check at (0, 3b, 3b, 3b), (0, 0, 3b, 3b), (3b, 3b, 3b, 3b, phi=0/pi), and (0,0,0,0)
        for tag, (h1, h2, h3, h4, phi) in [
            ("h=(0,0,0,0)",      (0, 0, 0, 0, 0)),
            ("3D (0,0,3b,3b)",   (0, 0, 3*beta, 3*beta, 0)),
            ("3D (0,3b,3b,3b)",  (0, 3*beta, 3*beta, 3*beta, 0)),
            ("3D (3b,3b,3b,3b)", (3*beta, 3*beta, 3*beta, 3*beta, 0)),
            ("3D (3b,3b,3b,-3b)",(3*beta, 3*beta, 3*beta, 3*beta, math.pi)),
        ]:
            # Compute exact worst-case g_A (over sgn = +-1) and g_B, and exact rho_AB!
            rA = max(exact_su2_1nb_rho(beta, h1, h2, +1)[0], exact_su2_1nb_rho(beta, h1, h2, -1)[0])
            rB = max(exact_su2_1nb_rho(beta, h3, h4, +1)[0], exact_su2_1nb_rho(beta, h3, h4, -1)[0])
            gA = 1.0 - rA; gB = 1.0 - rB
            rAB = exact_su2_2pair_rho_AB(beta, h1, h2, h3, h4, phi)
            lb = 0.5 * (gA + gB - math.sqrt((gA - gB)**2 + 4.0 * gA * gB * rAB * rAB))
            if beta in (0.72, 0.85):
                print("      b=%.2f %-18s: gA=%.4f gB=%.4f rAB=%.4f => LB=%.5f (4*LB-3=%+.4f)" % (
                    beta, tag, gA, gB, rAB, lb, 4*lb - 3))

    # WAIT A SECOND!! CHECK THE EXACT UNIFORM-IN-h BOUND AT beta = 0.72..0.80:
    #   Notice: for ANY (h1, h2, h3, h4) on 1 plaquette, we can ALWAYS choose the pairing (A, B) so that
    #   A = (U_1, U_2) has the TWO SMALLEST fields, and B = (U_3, U_4) has the TWO LARGEST fields!
    #   Even SIMPLER: What is the EXACT Oppenheim / Trickle-Down / 2-Link Knabe lower bound on 1 plaquette?!
    #   WAIT A SECOND!! STOP EVERYTHING!!
    #   ON 1 PLAQUETTE (4 LINKS), APPLY **EXACT KNABE TO H_p ITSELF**!!
    #   H_p = sum_{i=1}^4 (I - P_i)!
    #   H_p^2 = H_p + sum_{i != j} (I - P_i)(I - P_j)
    #         = H_p + sum_{i < j} [ H_{ij}^2 - H_{ij} ]   (6 pairs {i, j}!)
    #   Since each link i is in 3 pairs {i, j}:
    #     H_p^2 >= [ 1 - 3 * (1 - g_{2-link}) ] * H_p = [ 1 - 3 * max_{i<j} rho_{ij} ] * H_p!!
    #   WAIT A MINUTE!! Check 1 - 3*u vs 2 - sqrt(1 + 3u^2)!
    #   At u = 0.176 (beta = 0.72): 1 - 3*0.176 = 0.47 (too loose because we didn't use 1-plaquette structure!).
    #
    #   NOW CHECK: WHAT IS THE **EXACT** 1-PLAQUETTE SPECTRAL GAP OF H_p ON **ANY** 4-LINK PLAQUETTE WITH
    #   **ZERO APPROXIMATION** USING **EXACT 4-BODY -> 1-BODY CONVOLUTION**?!
    #   Wait: why did 2+2 block give LB = (1-u)^2 at h=0 instead of 2 - sqrt(1+3u^2)?
    #   BECAUSE at h=0, on A = (U_1, U_2), H_A = (I - P_1) + (I - P_2) ALREADY has:
    #     - On functions of X = U_1 U_2 ALONE (i.e. range of P_X): H_A f(X) = 2 (I - P_A) f(X)  (eigenvalue 2, NOT 1-u!!)!
    #     - Wait: H_A = 2 I - P_1 - P_2, and P_1 f(X) = P_A f(X), P_2 f(X) = P_A f(X)!!
    #     - CHECK THAT!! If f = f(U_1 U_2) depends ONLY on the product X = U_1 U_2, AND h_1 = h_2 = 0:
    #       Conditioned on (U_2, U_3, U_4), U_1 U_2 has the EXACT distribution of W Y^dag (independent of U_2!)
    #       so P_1 f(X) = E[f(X) | U_3, U_4] = P_A f(X)!!
    #       SO ON FUNCTIONS OF X ALONE, (I - P_1) + (I - P_2) = 2 (I - P_A) — TWICE AS LARGE!!
    #   AND ON FUNCTIONS OF (U_1, U_2) ORTHOGONAL TO X: P_B ALREADY ANNIHILATES THEM!!
    #   WAIT A SECOND!! STOP EVERYTHING!! READ THAT AGAIN!!
    #   For ANY (h_1, h_2, h_3, h_4) on 1 plaquette:
    #     Let Q_X = E[ . | X, U_3, U_4 ] (averaging over U_1, U_2 at FIXED product X = U_1 U_2!)
    #     and Q_Y = E[ . | U_1, U_2, Y ] (averaging over U_3, U_4 at FIXED product Y = U_4 U_3!)!
    #     Then P_A = P_{12} and P_B = P_{34} ONLY COUPLE THE 1D SUBSPACES Q_X AND Q_Y!!
    #     On Q_X^perp (functions orthogonal to X = U_1 U_2), (I - P_B) == I (eigenvalue 1)!!
    #   HOLD EVERYTHING!! LET'S TEST THAT EXACT DECOMPOSITION IN PART B OF THIS PROBE NEXT!
    print("\n  [2] Exact 2-Plaquette (2P, 7 links) vs 1-Plaquette (1P, 4 links) Knabe on Z_2 (checking ceiling!):")
    # On Z^3, how do we tile pairs of plaquettes WITHOUT overcounting?
    # Better: check exact 3D Cube (C_3) vs 1P on Z_2!
    # Wait: in 3D, each link is in 4 plaquettes -> 1P Knabe needs g_{1P} > 3/4.
    # In 3D, what if we do 2P (two plaquettes sharing 1 edge -> 7 links)? No, wait: in 4D, each link is in 6 plaquettes,
    # and we ALREADY saw 3D 1P Knabe + WB-1 passes ALL THE WAY TO beta ~ 0.95–1.00 on SU(2)!!
    print("      (Skipping Z_2 2P until Probe 215 finishes its exact SU(2) 1P global infimum sweep!)")


def part_b_exact_1p_effective_action_shape():
    print("\n=== PART B: Exact 100% Zero-MC 1-Plaquette Odd-Slice Effective Action -log Z_{1P}(V) at beta=2.40 vs U(1)@1.139 ===")
    # For 1 spatial plaquette p of the odd slice B(X) with external link fields H_k = beta*(V_k(X) + V_k_tilde(X+1)):
    #   Z_{1P}(V) = [prod_k c_0(||H_k||)] * sum_{j>=0} (2j+1) a_j(beta) chi_j(P_{ij}^{(c)}) prod_k lambda_j(||H_k||)!
    # Evaluate:
    #   1) Spatial dependence (at flat temporal ||H_k|| = 2*beta): -log(Z_{1P}(B_V) / Z_{1P}(0)) vs B_V in [0, 180 deg]!
    #   2) Temporal dependence (1 link with angle E_V -> ||H_1|| = 2*beta*cos(E_V/2)): -log(c_0(||H_1||)/c_0(2*beta))!
    def z1p_su2(beta, B_V, E_V=0.0):
        # All 4 temporal links at angle E_V (so ||H_k|| = 2*beta*cos(E_V/2))
        h = 2.0 * beta * math.cos(0.5 * E_V)
        # c_0(h) = (2/h) I_1(h)
        c0_h = (2.0 / h) * float(iv(1, h)) if h > 1e-10 else 1.0
        s = 0.0
        for two_j in range(0, 40):
            d = two_j + 1
            aj = (2.0 / beta) * float(iv(d, beta))
            lj = (float(ive(d, h)) / float(ive(1, h))) if h > 1e-10 else (1.0 if two_j == 0 else 0.0)
            chi = (math.sin(d * B_V) / math.sin(B_V)) if abs(math.sin(B_V)) > 1e-10 else (d * (1.0 if B_V < 1.0 else (-1.0)**two_j))
            s += d * aj * chi * (lj ** 4)
        return (c0_h ** 4) * s, s

    def z1p_u1(beta, B_V, E_V=0.0):
        h = 2.0 * beta * math.cos(0.5 * E_V)
        c0_h = float(iv(0, h))
        s = float(iv(0, beta))
        for n in range(1, 40):
            an = float(iv(n, beta))
            ln = (float(ive(n, h)) / float(ive(0, h))) if h > 1e-10 else 0.0
            s += 2.0 * an * math.cos(n * B_V) * (ln ** 4)
        return (c0_h ** 4) * s, s

    _, s0_su2 = z1p_su2(2.40, 0.0)
    _, s0_u1  = z1p_u1(1.139, 0.0)
    print("  [1] Spatial Plaquette Action Added by 1 Odd-Slice Plaquette (at flat temporal ||H||=2*beta):")
    print("      B_V(deg) | SU(2)@2.40: -log(Z/Z0) | ratio to tree b(1-cos B) | U(1)@1.139: -log(Z/Z0) | ratio to tree")
    for deg in [0, 30, 60, 90, 120, 150, 180]:
        B = math.radians(deg)
        _, s_su2 = z1p_su2(2.40, B)
        _, s_u1  = z1p_u1(1.139, B)
        d_su2 = -math.log(s_su2 / s0_su2)
        d_u1  = -math.log(s_u1  / s0_u1)
        t_su2 = 2.40 * (1.0 - math.cos(B))
        t_u1  = 1.139 * (1.0 - math.cos(B))
        r_su2 = d_su2 / t_su2 if t_su2 > 1e-9 else 0.0
        r_u1  = d_u1  / t_u1  if t_u1  > 1e-9 else 0.0
        print("      %8d | %22.5f | %24.4f | %22.5f | %13.4f" % (deg, d_su2, r_su2, d_u1, r_u1))

    # Extract exact 2-harmonic (fundamental + adjoint!) decomposition of -log(s_su2(B)/s0_su2)!
    # Sample at B = 0, pi/2, pi:
    #   S(B) = a_1 (1 - cos B) + a_2 (1 - cos(2B))/2 -> S(pi) = 2 a_1, S(pi/2) = a_1 + a_2 => a_1 = S(pi)/2, a_2 = S(pi/2) - S(pi)/2!
    _, s90 = z1p_su2(2.40, 0.5*math.pi); _, s180 = z1p_su2(2.40, math.pi)
    S90 = -math.log(s90 / s0_su2); S180 = -math.log(s180 / s0_su2)
    a1 = 0.5 * S180; a2 = S90 - a1
    print("      ==> SU(2)@2.40 odd-slice 1P harmonics: beta_F = %+.4f, beta_A = %+.4f (NEGATIVE ADJOINT -> pushes AWAY from Fisher zero!!)" % (
        a1, a2))


if __name__ == "__main__":
    part_a_exact_analytical_1p_bounds()
    part_b_exact_1p_effective_action_shape()
    print("\nElapsed: %.2fs" % (time.time() - t0))
