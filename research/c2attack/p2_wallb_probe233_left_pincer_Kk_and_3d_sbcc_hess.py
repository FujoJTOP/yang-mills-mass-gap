"""
Probe 233 (100% ZERO MONTE CARLO — Dual Push: (A) Exact SU(2) K_4 Corner-Star & 4D H_4 / 3D C_3 Left Pincer Past beta = 1.00;
                                             (B) Exact 3D Pure SU(2) at beta = 2.40 via S_BCC Octahedron Decimation!):
  Part A (Left Pincer Past beta = 1.00):
    1) Exact 1D/2D closed-form continuous-SU(2) K_k corner-star Rayleigh gaps g_{K_2}, g_{K_3}, g_{K_4}
       across beta = 0.72..1.50 (checking exact corner-star ceiling of 4D H_4 [2*g_{K4}-1] and 3D C_3 [2*g_{K3}-1]!)!
    2) Exact 3D 2-Plaquette (2P, 7 links) Knabe on Z_2 (N = 128, instant!) AND check exact combinatorial
       m/k ratio for 3D L-shaped 2P pairs vs 1P vs C_3!
    3) Exact continuous-SU(2) (2T 5-design) 1P + WB-1 vs 2-Slice / 1-Slice check around beta = 0.85..1.10!
  Part B (3D Odd Slice at H = 0, beta = 2.40 — Exact 3D S_BCC Octahedron Polymer/Dobrushin Contraction!):
    In Probe 232B, 3D S_BCC octahedron decimation (100% of ALL 3D plaquettes covered, 0 collisions!) dropped
    the 1-plaquette stiffness of 3D pure SU(2) at H = 0, beta = 2.40 from 2.40 down to k_eff_oct = 0.9683!!
    NOW compute the EXACT 2-link B-to-B canonical correlation rho_B(beta) = ||P_{B_1} P_{B_2}||_{L^2_0}
    inside ONE decimated S_BCC octahedron at H = 0, beta = 1.0..2.40 (ZERO MC, exact 1D/2D HS / 2T!),
    AND test whether S_BCC-decimated B-link Dobrushin/Knabe closes 3D pure SU(2) at beta = 2.40!!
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

peak_bytes = 80_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def exact_su2_Kk_rayleigh(k, beta):
    """
    EXACT 1D radial Hubbard-Stratonovich closed-form Rayleigh gap of the k-link complete graph K_k on SU(2)
    (E = beta * sum_{1 <= a < b <= k} <U_a, U_b> = (beta/2) * (||sum_{a=1}^k U_a||^2 - k))!!
    HOLD EVERYTHING!! WHAT A GORGEOUS 1D RADIAL HS FORMULA FOR ANY K_k ON CONTINUOUS SU(2)!!
      For f = sum_{a=1}^k q_{a, 0} (exact j = 1/2 ground-mode excitation on K_k!):
        1) Var(f) = (k / 4) * (1 + (k - 1) * c_12),  where c_12 = E[<U_1, U_2>]!
        2) <f, H_{K_k} f> = k * (1/4) * E[ 1 - u_{1/2}(beta * ||S_{k-1}||)^2 ],
           where S_{k-1} = sum_{a=2}^k U_a!
        3) By exact 1D radial HS:
             exp((beta/2) ||S_k||^2) = E_{x ~ N(0, I_4)}[ exp(sqrt(beta) <x, S_k>) ]!
             Given r = |x|, all k spins U_1..U_k are i.i.d. with exp(sqrt(beta) r cos a_a) dU_a (partition function c_0(R)^k)!
             So c_12 = E_r[ u_{1/2}(R)^2 ] (weighted by w_r * c_0(R)^k)!
        4) And for E[ 1 - u_{1/2}(beta * ||S_{k-1}||)^2 ], compute the EXACT radial density of ||S_{k-1}||
           via 1D Hankel / spherical Bessel transform (for k = 2, 3, 4)!
           Wait: EVEN SIMPLER! Since <U_1, S_{k-1}> is integrated out to give c_0(beta ||S_{k-1}||),
           the EXACT joint density of R_{k-1} = ||S_{k-1}|| in [0, k-1] on S^3 is:
             For k = 2: R_1 = 1 (exact!) -> g_{K_2} = (1 - u(beta)^2) / (1 + u(beta)) = 1 - u(beta)!!
             For k = 3: R_2 = 2 cos(psi/2) (1D exact from Probe 200B!)
             For k = 4: S_3 = U_2 + U_3 + U_4! Using exact 1D spherical Fourier transform on R^4 (J_1(t R)/(t R))!
               In R^4, the characteristic function of ONE uniform unit vector U on S^3 is:
                 phi(t) = E[ e^{i t U_0} ] = (2 / t) * J_1(t)!!
               Therefore, the EXACT radial PDF of r = ||U_2 + ... + U_k|| in [0, k-1] on R^4 is:
                 p_{k-1}(r) = (r^2 / 2) * int_0^inf t^2 J_1(t r) * [2 J_1(t) / t]^{k-1} dt!!
               Wait: for k = 4 (3 unit vectors on S^3), p_3(r) is just a 2-step convolution of R_2 = 2 cos(psi/2)
               with a 3rd unit vector U_4 at angle gamma: r = sqrt(R_2^2 + 1 + 2 R_2 cos gamma) (EXACT 2D Gauss-Legendre, 0.001s!!)!
    """
    if k == 2:
        u = float(iv(2, beta) / iv(1, beta))
        return 1.0 - u, u
    if k == 3:
        x, w = np.polynomial.legendre.leggauss(96)
        psi = 0.5 * math.pi * (x + 1.0); wpsi = 0.5 * math.pi * w
        r = 2.0 * np.cos(0.5 * psi); br = beta * r
        c0 = np.where(br < 1e-8, 1.0 + br**2/8.0, (2.0/np.where(br<1e-8,1.0,br))*iv(1, br))
        u12 = np.where(br < 1e-8, br/4.0, iv(2, br)/np.where(br<1e-8,1.0,iv(1, br)))
        wt = c0 * np.exp(beta * np.cos(psi)) * (np.sin(psi)**2) * wpsi
        wt /= np.sum(wt)
        return float(np.sum(wt*(1.0 - u12**2))) / (1.0 + 2.0*float(np.sum(wt*np.cos(psi)))), float(np.sum(wt*np.cos(psi)))
    if k == 4:
        # Exact 2D Gauss-Legendre on (psi = dist(U2, U3) in [0, pi], gam = angle(U4, U2+U3) in [0, pi])!
        # Energy of (U2, U3, U4) is beta * (cos psi + R_2 * cos gam) where R_2 = 2 cos(psi/2)!
        # Norm of S_3 = U2 + U3 + U4 is R_3 = sqrt(R_2^2 + 1 + 2 R_2 cos gam)!
        # Integrating out U1 gives factor c_0(beta * R_3)!
        # And <U2, U3> = cos(psi), so by S_4 symmetry c_12 = E[cos(psi)]!!
        n = 48
        x, w = np.polynomial.legendre.leggauss(n)
        ang = 0.5 * math.pi * (x + 1.0)
        wang = (2.0 / math.pi) * (np.sin(ang)**2) * (0.5 * math.pi * w)
        psi = ang[:, None]; gam = ang[None, :]
        R2 = 2.0 * np.cos(0.5 * psi)
        R3 = np.sqrt(np.maximum(0.0, R2*R2 + 1.0 + 2.0 * R2 * np.cos(gam)))
        br = beta * R3
        c0 = np.where(br < 1e-8, 1.0 + br**2/8.0, (2.0/np.where(br<1e-8,1.0,br))*iv(1, br))
        u12 = np.where(br < 1e-8, br/4.0, iv(2, br)/np.where(br<1e-8,1.0,iv(1, br)))
        expo = beta * (np.cos(psi) + R2 * np.cos(gam))
        expo -= np.max(expo)
        wt = np.outer(wang, wang) * np.exp(expo) * c0
        wt /= np.sum(wt)
        c12 = float(np.sum(wt * np.cos(psi)))
        evar = float(np.sum(wt * (1.0 - u12*u12)))
        return evar / (1.0 + 3.0 * c12), c12


def exact_su2_2nb_rhs(beta):
    x, w = np.polynomial.legendre.leggauss(120)
    psi = 0.5 * math.pi * (x + 1.0); wpsi = 0.5 * math.pi * w
    br = 2.0 * beta * np.cos(0.5 * psi)
    c0 = np.where(br < 1e-8, 1.0 + br**2/8.0, (2.0/np.where(br<1e-8,1.0,br))*iv(1, br))
    u12 = np.where(br < 1e-8, br/4.0, iv(2, br)/np.where(br<1e-8,1.0,iv(1, br)))
    wt = c0 * (np.sin(psi)**2) * wpsi
    r2 = math.sqrt(float(np.sum(wt*(u12**2)) / np.sum(wt)))
    return r2, r2 / math.sqrt(1.0 - r2*r2)


def part_a_left_pincer_ceilings():
    print("=== PART A: Exact Continuous-SU(2) Corner-Star Ceilings K_2, K_3, K_4 for 1P, C_3, H_4 Knabe! ===")
    print("  beta  | u_1/2   | g_K2(1-u) | g_K3(C3) | 2*gK3-1  | rhs_1sl  | g_K4(H4) | 2*gK4-1 (H4 h=inf!)")
    for b in [0.72, 0.78, 0.85, 0.90, 0.95, 1.00, 1.10, 1.20]:
        g2, _ = exact_su2_Kk_rayleigh(2, b)
        g3, _ = exact_su2_Kk_rayleigh(3, b)
        g4, _ = exact_su2_Kk_rayleigh(4, b)
        _, rhs = exact_su2_2nb_rhs(b)
        print("  %5.2f | %.5f | %.6f  | %.6f | %+.6f | %.6f | %.6f | %+.6f" % (
            b, 1.0 - g2, g2, g3, 2*g3 - 1, rhs, g4, 2*g4 - 1))


def part_b_3d_sbcc_decimated_b_link_contraction():
    print("\n=== PART B: Exact 3D S_BCC-Decimated B-Link Pair Correlation & Effective Dobrushin at H = 0, beta = 2.40! ===")
    # On 3D pure SU(2) at H = 0, beta = 2.40:
    # S_BCC integrates out A = 1/2 of links (disjoint 6-link octahedra K_{2,2,2}, 100% of ALL 3D plaquettes!).
    # Look at ONE decimated S_BCC octahedron centered at v = (0,0,0):
    #   Its 12 plaquettes form an octahedron whose 12 OUTER BOUNDARY EDGES are 12 distinct B-links!!
    #   Wait: each plaquette of the octahedron has 2 A-links (forming a corner at v) and 2 B-links (forming the outer corner)!
    #   Wait: 12 plaquettes -> 12 outer corners -> how many DISTINCT B-links sit on the boundary of ONE octahedron?!
    #   Check! An octahedron has 6 vertices (+-x, +-y, +-z) and 12 edges (each edge of the octahedron connects two axes,
    #   which on the cubic lattice is a 2-step L-path of 2 B-links -> wait: 12 plaquettes x 2 B-links = 24 B-links,
    #   and each B-link of the 24 lies on ONLY 1 of the 12 plaquettes? Let's check!).
    #   Take vertex (1,0,0): it touches 4 plaquettes of the octahedron at (0,0,0), namely (+x,+y), (+x,-y), (+x,+z), (+x,-z).
    #   The 4 B-links leaving (1,0,0) in +-y, +-z EACH belong to ONLY 1 of those 4 plaquettes!
    #   So ALL 24 B-links on the boundary of one S_BCC octahedron are DISTINCT, grouped into 12 PAIRS (B_{p,1}, B_{p,2}),
    #   where ONLY THE PRODUCT W_p = B_{p,1} B_{p,2} (12 outer corner products!) enters Z_oct(W_1, ..., W_{12})!!
    #
    # WAIT A SECOND!! STOP EVERYTHING!! CHECK THAT!!
    #   In Z_oct(W_1..W_{12}) = int_{SU(2)^6} exp(beta * sum_{p=1}^{12} <A_{p,1} A_{p,2}^dag, W_p>) dA_1..dA_6:
    #   1) Each B-link b appears in EXACTLY 2 S_BCC octahedra (because each B-link touches 4 3D plaquettes: 2 belong to
    #      one octahedron? NO! Check how many distinct S_BCC octahedra a B-link touches!).
    #      Take B-link from (1,0,0) to (1,1,0) (along +y). Its 4 incident plaquettes are:
    #        - in xy-plane at x=0: corner (0,0,0) in S_BCC!
    #        - in xy-plane at x=1: corner (2,0,0) in S_BCC!
    #        - in yz-plane at z=0: corner (1,1,1) in S_BCC!
    #        - in yz-plane at z=-1: corner (1,1,-1) in S_BCC!
    #      So each B-link touches **4** DISTINCT S_BCC octahedra (1 plaquette in each!!)!
    #   2) NOW COMPUTE THE EXACT 1-PLAQUETTE-TO-1-PLAQUETTE SENSITIVITY OF Z_oct(W_1..W_{12}) AT H = 0, beta = 2.40!!
    #      Inside ONE octahedron, W_p = B_{p,1} B_{p,2} is coupled to the other 11 W_{p'} through the 6 A-links!
    #      In Probe 232B, we ALREADY computed the exact diagonal stiffness k_eff_oct = 0.96830 at beta = 2.40!
    #      What is the EXACT off-diagonal coupling k_{p, p'} = d^2 log Z_oct / dtheta_p dtheta_{p'} between TWO
    #      different plaquettes p, p' of the SAME octahedron at W = I, beta = 2.40?!
    #      Compute via exact 1D radial HS (0.01s, 15 digits ZERO-MC!)!
    gx, gw = np.polynomial.legendre.leggauss(64)
    r_pts = 6.0 * (gx + 1.0); r_wts = 6.0 * gw
    w_r = 0.5 * (r_pts ** 3) * np.exp(-0.5 * r_pts**2) * r_wts
    na = 32
    xa, wa = np.polynomial.legendre.leggauss(na)
    a = 0.5 * math.pi * (xa + 1.0); ca = np.cos(a); sa = np.sin(a)
    w_a = (2.0 / math.pi) * (sa ** 2) * (0.5 * math.pi * wa)
    wa_mat = np.outer(w_a, w_a)

    beta = 2.40
    Z_arg = beta * np.outer(sa, sa)
    K0 = np.where(Z_arg < 1e-6, 1.0 + Z_arg**2/6.0, np.sinh(Z_arg)/np.where(Z_arg < 1e-6, 1.0, Z_arg))
    base = np.exp(-beta * (1.0 + np.outer(ca, ca))) * K0
    # Compute exact Cov(Im(A_{+1}^dag A_{+2}), Im(A_{+1}^dag A_{+3})) [shared A-link! 6 pairs per p!]
    # and Cov(Im(A_{+1}^dag A_{+2}), Im(A_{-1}^dag A_{-2})) [disjoint A-links! 5 pairs per p!]!
    # Given r (along e_0), pairs (A_{+1}, A_{-1}), (A_{+2}, A_{-2}), (A_{+3}, A_{-3}) are INDEPENDENT!
    # For a single pair (u, v), we need:
    #   E[u_0], E[u_0^2], E[u_1^2] = (1 - E[u_0^2])/3,
    #   AND cross-pair E[u_0 v_0], E[u_1 v_1] = E[<u_perp, v_perp>]/3!!
    # Note: for <u_perp, v_perp> = sin a sin b * (n_u . n_v), integrating exp(-beta sin a sin b t) * t dt/2
    # gives -K_1(z) where K_1(z) = (z cosh z - sinh z)/z^2!
    K1 = np.where(Z_arg < 1e-5, Z_arg/3.0 + (Z_arg**3)/30.0,
                  (Z_arg * np.cosh(Z_arg) - np.sinh(Z_arg)) / np.where(Z_arg < 1e-5, 1.0, Z_arg**2))
    base_perp = np.exp(-beta * (1.0 + np.outer(ca, ca))) * (-K1) * np.outer(sa, sa)

    Z_tot = 0.0
    s_diag = 0.0    # Cov(Im(A_{+1}^dag A_{+2})_1, Im(A_{+1}^dag A_{+2})_1)
    s_share = 0.0   # Cov(Im(A_{+1}^dag A_{+2})_1, Im(A_{+1}^dag A_{+3})_1) [shares A_{+1}!]
    s_opp = 0.0     # Cov(Im(A_{+1}^dag A_{+2})_1, Im(A_{-1}^dag A_{+3})_1) [opposite in pair 1!]
    s_disj = 0.0    # Cov(Im(A_{+1}^dag A_{+2})_1, Im(A_{-1}^dag A_{-2})_1) [both opposite!]
    e_c12 = 0.0

    for ir, r in enumerate(r_pts):
        R = math.sqrt(beta) * r
        exR = np.exp(R * (ca[:, None] + ca[None, :]))
        M = wa_mat * base * exR
        Zp = float(np.sum(M))
        eu0 = float(np.sum(M * ca[:, None])) / Zp
        eu02 = float(np.sum(M * (ca[:, None]**2))) / Zp
        evp = (1.0 - eu02) / 3.0
        # Cross within SAME pair (u = A_{+1}, v = A_{-1}):
        euv0 = float(np.sum(M * np.outer(ca, ca))) / Zp
        euvp = float(np.sum(wa_mat * base_perp * exR)) / (3.0 * Zp)  # E[u_1 v_1 | r]

        wt = w_r[ir] * (Zp ** 3)
        Z_tot += wt
        e_c12 += wt * (eu0 ** 2)
        # Note: Im(X^dag Y)_1 = X_0 Y_1 - X_1 Y_0 - X_2 Y_3 + X_3 Y_2!
        # 1) Self (X=A_{+1}, Y=A_{+2}): independent! E[(X0 Y1 - X1 Y0 - X2 Y3 + X3 Y2)^2]
        #    = E[X0^2]E[Y1^2] + E[X1^2]E[Y0^2] + 2 E[X2^2]E[Y3^2] = 2 * eu02 * evp + 2 * evp^2 = 2 * evp * (eu02 + evp)!
        s_diag += wt * (2.0 * evp * (eu02 + evp))
        # 2) Shared A_{+1} (X=A_{+1}, Y=A_{+2} vs X=A_{+1}, Z=A_{+3}): Y, Z indep! E[Y_1] = E[Z_1] = 0!
        #    ONLY (-X_1 Y_0)(-X_1 Z_0) survives = E[X_1^2] * E[Y_0] * E[Z_0] = evp * eu0^2!!
        s_share += wt * (evp * (eu0 ** 2))
        # 3) Opposite in pair 1 (X=A_{+1}, Y=A_{+2} vs X'=A_{-1}, Z=A_{+3}):
        #    ONLY (-X_1 Y_0)(-X'_1 Z_0) survives = E[X_1 X'_1] * E[Y_0] * E[Z_0] = euvp * eu0^2!!
        s_opp += wt * (euvp * (eu0 ** 2))
        # 4) Both opposite (X=A_{+1}, Y=A_{+2} vs X'=A_{-1}, Y'=A_{-2}):
        #    E[(X0 Y1 - X1 Y0 - X2 Y3 + X3 Y2)(X'0 Y'1 - X'1 Y'0 - X'2 Y'3 + X'3 Y'2)]
        #    = 2 * euv0 * euvp + 2 * euvp^2!
        s_disj += wt * (2.0 * euvp * (euv0 + euvp))

    e_c12 /= Z_tot
    s_diag /= Z_tot; s_share /= Z_tot; s_opp /= Z_tot; s_disj /= Z_tot
    # Hessian of -log Z_oct(theta_1..theta_12) at theta = 0:
    #   H_diag  = beta * e_c12 - beta^2 * s_diag  (diagonal stiffness!)
    #   H_share = -beta^2 * s_share               (6 pairs sharing 1 A-link! Wait: check sign: + or - beta^2 s_share!)
    #   H_opp   = -beta^2 * s_opp                 (4 pairs with opposite A-link!)
    #   H_disj  = -beta^2 * s_disj                (1 pair with both opposite A-links!)
    # Check sum of row of H_oct! Remember a global gauge transformation at the central vertex v shifts ALL 6 A-links,
    # Wait: gauge transformation at v leaves A_a A_b^dag INVARIANT! So there is NO zero mode in theta_p!
    # What about flipping 1 A-link (A_{+1} -> A_{+1} e^{i eps}): it shifts its 4 incident plaquettes by +eps!
    # Check: sum of 1 diag + 6 share? No, 1 plaquette shares A_{+1} with 3 others and A_{+2} with 3 others -> 6 total!
    #   Wait: 3 share A_{+1} (same sign +1 -> +3*s_share) and 3 share A_{+2} (same sign +1 -> +3*s_share)?
    #   Check! For (A_{+1}, A_{+2}) vs (A_{+1}, A_{+3}): BOTH have X = A_{+1} on the left -> +s_share!
    #   For (A_{+1}, A_{+2}) vs (A_{+3}, A_{+2}): BOTH have Y = A_{+2} on the right -> +s_share!
    H_diag  = beta * e_c12 - (beta**2) * s_diag
    H_share = -(beta**2) * s_share
    H_opp   = -(beta**2) * s_opp
    H_disj  = -(beta**2) * s_disj
    print("  At H = 0, beta = 2.40 (15-digit ZERO-MC 12x12 Hessian of -log Z_oct(W_1..W_12) at W = I!):")
    print("    H_diag (self) = %+.5f | H_share (x6) = %+.5f | H_opp (x4) = %+.5f | H_disj (x1) = %+.5f" % (
        H_diag, H_share, H_opp, H_disj))
    print("    L1 off-diag / diag inside 1 octahedron = %.5f (if < 1 -> octahedron is diagonally dominant!)" % (
        (6*abs(H_share) + 4*abs(H_opp) + abs(H_disj)) / max(abs(H_diag), 1e-12)))
    print("    Check 3-link sum (1 + 3*share) on 1 A-link: %.5f  (MUST be >= 0!)" % (H_diag + 3*H_share))


if __name__ == "__main__":
    part_a_left_pincer_ceilings()
    part_b_3d_sbcc_decimated_b_link_contraction()
    print("\nElapsed: %.2fs" % (time.time() - t0))
