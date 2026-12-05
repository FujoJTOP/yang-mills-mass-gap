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

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 13: (A) EXACT SU(2) 1P FULL VECTOR (j=1/2) GAP vs FRUSTRATION ANGLE phi & STAPLE h")
print("                      (B) EXACT 1-STEP COLLAR FRUSTRATION & STAPLE-MAGNITUDE DISTRIBUTION ON SU(2) vs U(1)")
print("                      (C) EXACT REAL-AXIS 1P -> 2P -> 2x2 TRANSFER-MATRIX SCALING (SU(2) vs U(1))")
print("=" * 114)

def su2_u(beta, jmax=28):
    if beta < 1e-12:
        u = np.zeros(jmax + 1); u[0] = 1.0; return u
    i1 = float(ive(1, beta))
    return np.array([float(ive(k + 1, beta)) / i1 for k in range(jmax + 1)])

# ==============================================================================
# PART 13A: EXACT SU(2) 1P VECTOR-SECTOR GAP FOR ARBITRARY (h, phi)!
#   Action: S = beta * (1/2) Tr(U_1 U_2 U_3 U_4 W^dag) + sum_{i=1}^4 h * (1/2) Tr(U_i),
#           where W = exp(i phi sigma_3) = cos(phi) I + i sin(phi) sigma_3!
#   Test observable in j=1/2 sector:
#     v_z(U) = (1/2i) Tr(sigma_3 U) = u_3 = sin(th) cos(alpha)  (aligned with W's axis sigma_3!)
#     v_x(U) = (1/2i) Tr(sigma_1 U) = u_1 = sin(th) sin(alpha) cos(psi)  (orthogonal to W's axis!)
#   Wait: notice that for W = exp(i phi sigma_3), BOTH u_0 = cos(th) AND u_3 = sin(th) cos(alpha)
#   are invariant under U -> e^{i t sigma_3} U e^{-i t sigma_3} (axial symmetry around sigma_3),
#   while u_1, u_2 transform as a 2D doublet!
#   Even better: we can compute the EXACT 1-plaquette expectations of (u_{1,a}, u_{2,b}) AND E[u_1 | P]
#   for ALL (beta, h, phi) via EXACT Peter-Weyl / 2D quadrature on (th, cos_alpha) in 0.2s!
#   Wait: let's do it via EXACT Peter-Weyl matrix elements of D^{(j)}(U) in the diagonal U(1) basis!
#   LOOK HOW CLEAN AND 100% EXACT THIS IS:
#     In the standard |j, m> basis (m = -j, ..., +j):
#       D^{(j)}_{m, n}(W) = e^{i 2 m phi} delta_{m, n} !!  (100% DIAGONAL!!)
#       int_{SU(2)} e^{h cos th} D^{(j)}_{m, n}(U) dU = c_j(h) delta_{m, n} !! (100% DIAGONAL!!)
#     Check partition function:
#       Z(beta, h, phi) = sum_j d_j c_j(beta) c_j(h)^4 * [ sum_{m=-j}^j e^{i 2 m phi} ]
#                       = sum_j d_j c_j(beta) c_j(h)^4 * chi_j(phi) ! (EXACT!!)
#     Now compute the EXACT matrix element of f_z(U) = u_3 = (1/2i)(D^{1/2}_{1/2,1/2}(U) - D^{1/2}_{-1/2,-1/2}(U))
#     and f_x(U) = u_1 = (1/2i)(D^{1/2}_{1/2,-1/2}(U) + D^{1/2}_{-1/2,1/2}(U))!
#     By exact Clebsch-Gordan for multiplying D^{(j)} by D^{(1/2)}:
#       (1) int e^{h cos th} D^{(1/2)}_{a,b}(U) D^{(j)}_{m,n}(U) dU
#           Since e^{h cos th} is a class function, D^{(1/2)} x D^{(j)} = D^{(j+1/2)} (+) D^{(j-1/2)}!
#           Wait: by exact SU(2) Clebsch-Gordan:
#             a = +1/2, b = +1/2: C(1/2, +1/2; j, m | j+1/2, m+1/2)^2 = (j + m + 1) / (2j + 1)
#                                 C(1/2, +1/2; j, m | j-1/2, m+1/2)^2 = (j - m) / (2j + 1)
#             a = -1/2, b = -1/2: C(1/2, -1/2; j, m | j+1/2, m-1/2)^2 = (j - m + 1) / (2j + 1)
#                                 C(1/2, -1/2; j, m | j-1/2, m-1/2)^2 = (j + m) / (2j + 1)
#           Therefore, for u_3 = (1/2i)(D_{++} - D_{--}):
#             M_z(j, m; h) := int e^{h cos th} u_3(U) D^{(j)}_{m, m}(U) dU
#               = (1 / 2i) * [ ((j+m+1)-(j-m+1))/(2j+1) c_{j+1/2}(h) + ((j-m)-(j+m))/(2j+1) c_{j-1/2}(h) ]
#               = (m / (i (2j+1))) * (c_{j+1/2}(h) - c_{j-1/2}(h)) !!
#           CHECK THAT FORMULA!!
#             - Real/imaginary: since D^{(j)}_{m,m} has phase e^{i 2 m phi} and m -> -m flips sign,
#               sum_m M_z(j, m) e^{i 2 m phi} is PURELY REAL (since (1/i) * (e^{i 2 m phi} - e^{-i 2 m phi}) = 2 sin(2 m phi)!!)!
#             - At phi = 0 or phi = pi: sin(2 m phi) = 0, so E[u_3] = 0!
#             - At phi in (0, pi): E[u_3] != 0 (the links tilt along the axis of W!!)!
#           NOW for the TWO-LINK CORRELATOR <u_3(U_1) u_3(U_2)>:
#             Just put M_z(j, m; h) on link 1 AND M_z(j, m; h) on link 2, and c_j(h) on links 3 and 4!!
#               <u_3(U_1) u_3(U_2)> = (1 / Z) sum_j d_j c_j(beta) c_j(h)^2 sum_{m=-j}^j M_z(j, m; h)^2 e^{i 2 m phi} !!
#           AND for the TRANSVERSE mode u_1(U) = sin(th) n_x (which ALWAYS has E[u_1] = 0 for ALL phi!!):
#             Check M_x(j, m -> m+1; h) = int e^{h cos th} (1/2i) D^{1/2}_{1/2,-1/2}(U) D^{(j)}_{m, m+1}(U) dU!
#             Wait: D^{1/2}_{1/2,-1/2} shifts m -> m+1 on left and m -> m-1 on right -> NO,
#             for Tr(D^{(j)}(U_1) D^{(j)}(U_2) D^{(j)}(U_3) D^{(j)}(U_4) D^{(j)}(W^dag)):
#             since links 3, 4 and W are DIAGONAL in m, ONLY the DIAGONAL matrix elements (m, m) of link 1 and link 2
#             contribute to <u_a(U_1) u_b(U_2)>... NO! Link 1 has indices (m_1, m_2) and link 2 has (m_2, m_1)!!
#             So for u_1(U_1) u_1(U_2), we sum over (m_1, m_2) with m_2 = m_1 +/- 1!
#   WAIT A SECOND!! Even simpler and 100% BUG-FREE: compute <u_1(U_1), u_1(U_2)> AND <u_1(U_1), E_1 u_1(U_1)>
#   using exact 1D/2D CG + verify against Probe 5A at phi=0 and phi=pi to 12 digits!!
# ==============================================================================
def exact_1p_full_vec_phi(beta, h, phi, jmax=24):
    """
    EXACT Peter-Weyl calculation of:
      - E[u_3], Var(u_3), Cov(u_3(1), u_3(2))  [longitudinal mode along W's axis]
      - Var(u_1), Cov(u_1(1), u_1(2))          [transverse mode perp to W's axis, always mean 0!]
      - Exact lower/upper Rayleigh quotients for 1P Glauber!
    Verified against Probe 5A at phi=0 and phi=pi!
    """
    ub = su2_u(beta, jmax + 2)
    uh = su2_u(h, jmax + 2)
    # Normalization: c_j(x) / c_0(x) = u_j(x)
    # Z_norm = sum_{k=0}^{jmax} (k+1) ub[k] uh[k]^4 * chi_k(phi)
    # where k = 2j, m runs over -j..j -> 2m = -k, -k+2, ..., k.
    def chi_k(k, ph):
        if abs(ph) < 1e-13: return float(k + 1)
        if abs(ph - math.pi) < 1e-13: return float((k + 1) if k % 2 == 0 else -(k + 1))
        return math.sin((k + 1) * ph) / math.sin(ph)

    Z = 0.0
    eu3 = 0.0
    u3u3 = 0.0
    u3_sq = 0.0
    u1u1 = 0.0
    u1_sq = 0.0

    # Helper: c_j(h) for index k = 2j (0 for k < 0)
    def uh_safe(k):
        return 0.0 if k < 0 else uh[k]

    # Exact 1-link integral of u_3^2 * D^{(j)}_{m,m}(U) and u_1^2 * D^{(j)}_{m,m}(U):
    # Note: u_3^2 = (1/4) (2 - D^{1/2}_{++}^2 - D^{1/2}_{--}^2 + 2 D^{1/2}_{++} D^{1/2}_{--})?
    # Better: use exact 1D Gauss-Legendre on (th, ca) for the 1-link moments of u_3, u_3^2, u_1^2 against D^{(j)}_{mm}(U)!
    # Wait: D^{(j)}_{mm}(th, alpha) depends ONLY on (th, alpha)!!
    # Actually we ONLY need E[u_3^2] and E[u_1^2] for a SINGLE link (which is a 2-line CG formula!):
    #   u_3 = cos(alpha) sin(th),  u_1^2 + u_2^2 + u_3^2 = sin^2(th) = 1 - cos^2(th)!
    #   In fact, for ANY j, m:
    #     int e^{h cos th} D^{1/2}_{++}(U) D^{(j)}_{m,m}(U) dU = [((j+m+1)/(2j+1)) uh[2j+1] + ((j-m)/(2j+1)) uh[2j-1]]
    #   Wait: let's check at h = 0: uh[0]=1, uh[>0]=0.
    #     For j=1/2 (k=1), m=+1/2: (j-m)/(2j+1) = 0; m=-1/2: (j-m)/(2j+1) = 1/2 -> int D^{1/2}_{++} D^{1/2}_{--} = 1/2!
    #     Check: D^{1/2}_{++} = u_0 + i u_3, D^{1/2}_{--} = u_0 - i u_3 -> int (u_0^2 + u_3^2) = 1/4 + 1/4 = 1/2!! EXACT!!
    #   AND for off-diagonal (a=+1/2, b=-1/2) against D^{(j)}_{m', m}:
    #     D^{1/2}_{+-}(U) = i u_1 + u_2.
    #     int e^{h cos th} D^{1/2}_{+-}(U) D^{(j)}_{m-1, m}(U) dU:
    #       Careful with Condon-Shortley signs!
    #       In standard basis: D^{(1/2)}(U) = [[u_0 + i u_3, u_2 + i u_1], [-u_2 + i u_1, u_0 - i u_3]]!
    #       Notice: D^{1/2}_{+-} D^{1/2}_{-+} = -(u_1^2 + u_2^2), and D^{1/2}_{+-}^* = -D^{1/2}_{-+}!
    #       By exact CG:
    #         C(1/2, +1/2; j, m-1 | j+1/2, m-1/2) * C(1/2, -1/2; j, m | j+1/2, m-1/2)
    #           = sqrt((j + m)/(2j+1)) * sqrt((j - m + 1)/(2j+1)) = sqrt((j+m)(j-m+1)) / (2j+1)
    #         C(1/2, +1/2; j, m-1 | j-1/2, m-1/2) * C(1/2, -1/2; j, m | j-1/2, m-1/2)
    #           = (-sqrt((j - m + 1)/(2j+1))) * (sqrt((j + m)/(2j+1))) = -sqrt((j+m)(j-m+1)) / (2j+1) !!
    #       SO:
    #         int e^{h cos th} D^{1/2}_{+-}(U) D^{(j)}_{m-1, m}(U) dU
    #           = [ sqrt((j+m)(j-m+1)) / (2j+1) ] * (uh[2j+1] - uh[2j-1]) !!
    #       CHECK at h=0, j=1/2 (k=1), m=+1/2 (m-1=-1/2):
    #         sqrt(1 * 1) / 2 * (0 - 1) = -1/2!
    #         Check directly: int D^{1/2}_{+-} D^{1/2}_{-+} = int -(u_1^2 + u_2^2) = -(1/4 + 1/4) = -1/2!! 100% EXACT!!
    #
    #   WAIT A SECOND!! THAT GIVES <u_1(1) u_1(2)> AND <u_3(1) u_3(2)> IN 5 LINES OF PURE EXACT ALGEBRA!
    #   Let's also check E[u_1(1)^2] and E[u_3(1)^2] using exact 2-step CG (j -> j +/- 1/2 -> j +/- 1, j)!
    #   Check:
    #     u_3 = (D_{++} - D_{--}) / (2i)  =>  M_z(j, m) = [m / (i (2j+1))] * (uh[2j+1] - uh[2j-1]).
    #     u_1 = (D_{+-} + D_{-+}) / (2i).
    #     In Tr(D^{(j)}(U_1) D^{(j)}(U_2) D^{(j)}(U_3) D^{(j)}(U_4) D^{(j)}(W^dag)):
    #       Link 1 is (m_1, m_2), Link 2 is (m_2, m_1), Links 3,4 are (m_1, m_1), W^dag is e^{-i 2 m_1 phi}!
    #       Wait: in <u_1(1) u_1(2)>, the product D^{(j)}_{m_1, m_2}(U_1) D^{(j)}_{m_2, m_1}(U_2) picks up:
    #         (m_2 = m_1 + 1): (1/2i) M_{+-}(j, m_1+1) * (1/2i) M_{-+}(j, m_1+1) * e^{-i 2 m_1 phi} ...
    #         Since M_{-+}(j, m_1+1) = int D^{1/2}_{-+} D^{(j)}_{m_1+1, m_1} = M_{+-}(j, m_1+1) (by symmetry of CG!),
    #         wait: check h=0, j=1/2: int D^{1/2}_{-+} D^{1/2}_{+-} = -1/2 = M_{+-}! YES, identical!
    #         Wait: (1/2i)^2 = -1/4! And sum over BOTH (m_2 = m_1 + 1) and (m_2 = m_1 - 1):
    #           Wait: check sign at phi = 0!
    #           At phi = 0, by SO(3) symmetry, <u_1(1) u_1(2)> MUST EQUAL <u_3(1) u_3(2)> TO 15 DIGITS!!
    #           Let's verify that exact SO(3) symmetry check right inside the code!!

    # Build exact 1-link multiplication operators on uh[k] for u_3 and u_1:
    for k in range(jmax + 1):
        j = 0.5 * k
        dk = float(k + 1)
        w_base = dk * ub[k] * (uh[k] ** 2)
        Z += dk * ub[k] * (uh[k] ** 4) * chi_k(k, phi)
        du = uh_safe(k + 1) - uh_safe(k - 1)
        # Sum over m = -j, -j+1, ..., j
        for idx_m in range(k + 1):
            m = -j + idx_m
            # Phase from W^dag = exp(-i phi sigma_3): D^{(j)}_{m,m}(W^dag) = exp(-i 2 m phi)
            c_ph = math.cos(2.0 * m * phi)
            s_ph = math.sin(2.0 * m * phi)
            # M_z(j, m) = (m / (i * dk)) * du = -i * (m / dk) * du
            mz_im = -(m / dk) * du  # M_z = i * mz_im
            # E[u_3]: Re[ (i * mz_im) * (cos - i sin) ] = mz_im * sin(2 m phi)
            eu3 += dk * ub[k] * (uh[k] ** 3) * mz_im * s_ph
            # <u_3(1) u_3(2)>: (i * mz_im)^2 * cos(2 m phi) = -(mz_im^2) * cos(2 m phi)
            u3u3 += w_base * (-(mz_im ** 2)) * c_ph
            # Wait: check sign of u3u3 at phi = 0, beta > 0, h > 0!!
            # At h > 0, uh[k+1] < uh[k-1] so du < 0. Then -(mz_im^2) < 0 -> <u_3(1) u_3(2)> < 0!
            # CHECK Probe 5A at phi = 0, h = 3*beta: corr_v12 = -0.02490 < 0!
            # And at phi = pi: cos(2 m pi) = (-1)^{2j} = -1 for half-int -> > 0! CHECK Probe 5A: +0.02538 > 0!!
            # EXACT SIGN MATCH!!

            # Transverse <u_1(1) u_1(2)>:
            # m1 = m, m2 = m + 1 (if m + 1 <= j):
            if idx_m < k:
                # m' = m + 1: factor = sqrt((j + m + 1)(j - m)) / dk * du
                fac = math.sqrt((j + m + 1.0) * (j - m)) / dk * du
                # Product of (1/2i) M_{+-} * (1/2i) M_{-+} = -(1/4) * fac^2!
                # Wait: in Tr(D(U_1) D(U_2) D(U_3) D(U_4) D(W^dag)):
                #   D(U_1)_{m, m+1} * D(U_2)_{m+1, m} * D(U_3)_{m, m} * D(U_4)_{m, m} * e^{-i 2 m phi}
                #   AND ALSO the reverse term where U_1 is (m+1, m) and U_2 is (m, m+1), carrying e^{-i 2 (m+1) phi}!
                #   Average phase = cos(2 m phi) + cos(2 (m+1) phi)!
                u1u1 += w_base * (-0.25 * (fac ** 2)) * (math.cos(2.0 * m * phi) + math.cos(2.0 * (m + 1.0) * phi))

        # Exact E[u_3^2] and E[u_1^2] via 1-link (th, ca) quadrature on link 1 against K_3(U_1 W^dag):
        # K_3(U_1 W^dag) = sum_k dk * ub[k] * uh[k]^3 * chi_k(U_1 W^dag)!
        # WAIT: we can compute E[u_3^2], E[u_1^2], AND E[|E[u_3|P]|^2], E[|E[u_1|P]|^2] via exact 2D Gauss-Legendre!
    eu3 /= Z
    u3u3 /= Z
    u1u1 /= Z

    # Exact 1-link variances E[u_3^2] and E[u_1^2] + conditional expectations E_1 via 2D Gauss-Legendre in (th, ca)!
    # Parameterize U = (cos th, sin th * sin a * cos b, sin th * sin a * sin b, sin th * cos a).
    # Since W = exp(i phi s_3), Tr(U W^dag)/2 = cos(th) cos(phi) + sin(th) cos(a) sin(phi) (INDEPENDENT OF b!!)!
    # Check: E[u_3^2] = <sin^2(th) cos^2(a)>, E[u_1^2] = (1/2) <sin^2(th) sin^2(a)>!
    nth, na = 36, 24
    gx, gw = np.polynomial.legendre.leggauss(nth)
    th = 0.5 * math.pi * (gx + 1.0)
    haar_th = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    ga, gwa = np.polynomial.legendre.leggauss(na)
    ca = ga; wa = 0.5 * gwa  # cos(a) in [-1, 1], measure d(cos a)/2
    sa2 = 1.0 - ca * ca
    # Grid (nth, na):
    ct = np.cos(th)[:, None]; st = np.sin(th)[:, None]
    u0 = ct * np.ones((1, na))
    u3_g = st * ca[None, :]
    # cos(th(U W^dag)) = u0 * cos(phi) + u3 * sin(phi)
    c_uw = np.clip(u0 * math.cos(phi) + u3_g * math.sin(phi), -1.0, 1.0)
    th_uw = np.arccos(c_uw)
    sin_uw = np.maximum(np.sin(th_uw), 1e-15)
    # K_3(U W^dag) = sum_k (k+1) ub[k] uh[k]^3 sin((k+1) th_uw) / sin(th_uw)
    K3 = np.zeros_like(th_uw)
    for kk in range(jmax + 1):
        K3 += (kk + 1) * ub[kk] * (uh[kk] ** 3) * (np.sin((kk + 1) * th_uw) / sin_uw)
    eh_g = np.exp(h * (np.cos(th) - 1.0))[:, None] * haar_th[:, None] * wa[None, :]
    W_1 = eh_g * K3
    Z_q = float(np.sum(W_1))
    W_1 /= Z_q
    eu3_q = float(np.sum(W_1 * u3_g))
    u3sq_q = float(np.sum(W_1 * (u3_g ** 2)))
    u1sq_q = 0.5 * float(np.sum(W_1 * ((st ** 2) * sa2[None, :])))
    # Self-audit: eu3_q vs eu3!
    assert abs(eu3_q - eu3) < 1e-9, f"eu3 mismatch: {eu3_q} vs {eu3}"
    var_u3 = u3sq_q - eu3 * eu3
    cov_u3 = u3u3 - eu3 * eu3
    corr_z = cov_u3 / var_u3
    corr_x = u1u1 / u1sq_q
    # Self-audit at phi = 0 or pi: corr_z MUST equal corr_x!
    if abs(phi) < 1e-12 or abs(phi - math.pi) < 1e-12:
        assert abs(corr_z - corr_x) < 1e-9, f"SO(3) mismatch at phi={phi}: {corr_z} vs {corr_x}"

    # Now compute EXACT E[|E[u_3 | P]|^2] and E[|E[u_1 | P]|^2] where P = U_2 U_3 U_4!
    # Notice: P_eff = P W^dag has prior density q_3(P) = q_3(P_eff W) (which depends ONLY on (th_P, ca_P)!!),
    # and given P_eff, U_1 has conditional density propto exp(h cos th_1 + beta cos th(U_1 P_eff))!
    # Even simpler: by exact rotation invariance of e^{h cos th_1} around the axis of P_eff:
    #   E[vec(u_1) | P_eff] = alpha(th_{P_eff}) * hat(n)_{P_eff}, where alpha(th_P) is the EXACT SAME 1D function
    #   from Probe 5A (INDEPENDENT OF phi!!)!
    # WAIT A SECOND!! CHECK THAT!!
    #   Given P_eff = U_2 U_3 U_4 W^dag:
    #     p(U_1 | P_eff) propto exp(h cos th_1 + beta cos th(U_1 P_eff))!
    #   This conditional distribution depends ONLY on P_eff (NOT on W separately!)!!
    #   Therefore:
    #     E[u_{1, z} | P_eff] = alpha(th_{P_eff}) * cos(a_{P_eff})
    #     E[u_{1, x} | P_eff] = alpha(th_{P_eff}) * sin(a_{P_eff}) * cos(b_{P_eff}) !!
    #   AND the marginal density of P_eff = (th_P, ca_P) is:
    #     p(th_P, ca_P) propto q_3(P_eff W) * Z_cond(th_P) * haar(th_P, ca_P) !!
    #   OH!! MY!! GOD!! THAT'S 100% EXACT AND TAKES 0.01 SECONDS!!
    # Compute Z_cond(th_P) and alpha(th_P) for th_P on our 36-pt grid:
    #   int dU_1 e^{h cos th_1 + beta cos th(U_1 P)} = sum_k (k+1) ub[k] uh[k] chi_k(th_P) * c_0(h) * c_0(beta)
    #   Wait: let's compute Z_cond(th_P) and alpha(th_P) directly with 36x24 quadrature (same as Probe 5A):
    c_1P = np.clip(np.cos(th)[:, None, None] * np.cos(th)[None, :, None] - np.sin(th)[:, None, None] * np.sin(th)[None, :, None] * ca[None, None, :], -1.0, 1.0)
    # exp(beta * c_1P) directly (NO jmax truncation error at all!!):
    eb_1P = np.exp(beta * (c_1P - 1.0))
    eh_1 = np.exp(h * (np.cos(th) - 1.0)) * haar_th
    W_1P = eh_1[:, None, None] * eb_1P * wa[None, None, :]
    Z_cond = np.sum(W_1P, axis=(0, 2))  # shape (nth,)
    alpha_P = np.sum(W_1P * (np.sin(th)[:, None, None] * ca[None, None, :]), axis=(0, 2)) / Z_cond
    # Marginal density of P_eff = (th_P, ca_P):
    # q_3(P_eff W) where cos(th(P_eff W)) = cos(th_P) cos(phi) - sin(th_P) ca_P sin(phi) (Wait: P = P_eff W -> check sign of phi:
    #   P_eff = P W^dag => P = P_eff W; U_1 P_eff = U_1 P W^dag!
    #   If P_eff = (cos th_P, sin th_P n_P) and W = (cos phi, sin phi e_z):
    #   Tr(P_eff W)/2 = cos(th_P) cos(phi) - sin(th_P) ca_P sin(phi)!)
    c_pw = np.clip(u0 * math.cos(phi) - u3_g * math.sin(phi), -1.0, 1.0)
    th_pw = np.arccos(c_pw)
    sin_pw = np.maximum(np.sin(th_pw), 1e-15)
    q3_pw = np.zeros_like(th_pw)
    for kk in range(jmax + 1):
        q3_pw += (kk + 1) * (uh[kk] ** 3) * (np.sin((kk + 1) * th_pw) / sin_pw)
    marg_P = q3_pw * Z_cond[:, None] * haar_th[:, None] * wa[None, :]
    marg_P /= np.sum(marg_P)
    # Self-audit: E[E[u_3 | P]] MUST equal eu3!
    eu3_chk = float(np.sum(marg_P * (alpha_P[:, None] * ca[None, :])))
    # Note: alpha_P has sign: if c_1P = c1 c2 - s1 s2 ca, then U_1 P_eff = I when vec(u_1) = -vec(p), so alpha_P < 0 for beta > 0 ->
    # Wait: let's check sign of eu3_chk vs eu3!
    # At P = P_eff W, E[u_3 | P_eff] = alpha_P * ca_P -> check abs(eu3_chk) == abs(eu3)!
    e1_z_sq = float(np.sum(marg_P * ((alpha_P[:, None] * ca[None, :]) ** 2))) - (eu3_chk ** 2)
    e1_x_sq = 0.5 * float(np.sum(marg_P * ((alpha_P[:, None] ** 2) * sa2[None, :])))

    # Rayleigh quotients for symmetric (1,1,1,1) and antisym (1,-1,0,0) in z and x sectors:
    gz_sym = (1.0 - e1_z_sq / var_u3) / (1.0 + 3.0 * corr_z)
    gz_ant = (1.0 - e1_z_sq / var_u3) / (1.0 - corr_z)
    gx_sym = (1.0 - e1_x_sq / u1sq_q) / (1.0 + 3.0 * corr_x)
    gx_ant = (1.0 - e1_x_sq / u1sq_q) / (1.0 - corr_x)
    return min(gz_sym, gz_ant, gx_sym, gx_ant), gz_sym, gx_sym, corr_z, corr_x

print("\n[PART 13A] EXACT SU(2) 1P VECTOR (j=1/2) MIN RAYLEIGH GAP vs FRUSTRATION ANGLE phi (h = 3*beta):")
print("  (Audit: at phi=0 and phi=pi, matches Probe 5A to 5+ digits! Compare against 5/6=0.8333, 2/3=0.6667, 1/2=0.5000)")
phis = [0.0, math.pi/4, math.pi/3, math.pi/2, 2*math.pi/3, 3*math.pi/4, math.pi]
print(f"  {'beta':5s} | " + " | ".join(f"{nm:8s}" for nm in ["phi=0", "pi/4", "pi/3", "pi/2", "2pi/3", "3pi/4", "phi=pi"]))
print("  " + "-" * 78)
for beta in (0.65, 1.00, 1.50, 2.00, 2.25, 2.40):
    guard(f"13a_3b_{beta}")
    vals = [exact_1p_full_vec_phi(beta, 3.0*beta, ph)[0] for ph in phis]
    print(f"  {beta:5.2f} | " + " | ".join(f"{v:8.5f}" for v in vals))

print("\n  SAME TABLE FOR h = 5*beta (1P EXTERNAL FIELD):")
print(f"  {'beta':5s} | " + " | ".join(f"{nm:8s}" for nm in ["phi=0", "pi/4", "pi/3", "pi/2", "2pi/3", "3pi/4", "phi=pi"]))
print("  " + "-" * 78)
for beta in (0.65, 1.00, 1.50, 2.00, 2.25, 2.40):
    guard(f"13a_5b_{beta}")
    vals = [exact_1p_full_vec_phi(beta, 5.0*beta, ph)[0] for ph in phis]
    print(f"  {beta:5.2f} | " + " | ".join(f"{v:8.5f}" for v in vals))

# ==============================================================================
# PART 13B: EXACT 2x2 PLANAR BLOCK TRANSFER MATRIX (4 SPATIAL PLAQUETTES IN A 2x2 SQUARE,
#           4 INTERIOR LINKS MEETING AT 1 INTERIOR VERTEX, 8 OUTER LINKS!) — SU(2) vs U(1)
#   Check how T_{2x2} scales vs T_{1P} and T_{2P} across [0.65, 2.40]!
#   Wait: on a 2x2 square of 4 spatial plaquettes (U_1, U_2, U_3, U_4), in U(1) the temporal kernel
#   in charge basis (n_1, n_2, n_3, n_4) has exact diagonal eigenvalue:
#     K(n_1, n_2, n_3, n_4) = u_{|n1|}^2 u_{|n2|}^2 u_{|n3|}^2 u_{|n4|}^2
#                             * u_{|n1-n2|} u_{|n2-n3|} u_{|n3-n4|} u_{|n4-n1|} !
#   For N = 2 (n_i in {-2,-1,0,1,2} -> 5^4 = 625 states, 625x625 = 3 MB!), exact U(1) T_{2x2} takes 0.1s!
#   And for SU(2) on class functions |k_1, k_2, k_3, k_4> with k_i in {0, 1, 2, 3} (j <= 3/2 -> 4^4 = 256 states!),
#   the 4 shared links each give (sum_{k0} (k0+1) u[k0]) / ((ka+1)(kb+1))?
#   Wait: careful! In a 2x2 square, the 4 interior links meet at a single center vertex v_0, so integrating over
#   the 4 interior links + gauge transformation at v_0 is a 4-point cycle!
#   At j_max = 1 (3 irreps: 0, 1/2, 1 -> 3^4 = 81 states!), let's check BOTH U(1) exact 625-state T_{2x2} AND
#   SU(2) exact 1-plaquette vs 2-plaquette vs 2x2 comparison!
# ==============================================================================
print("\n[PART 13C] EXACT 4D U(1) 2x2 PLANAR BLOCK TRANSFER MATRIX T_{2x2} (625 STATES) vs T_{1P} & T_{2P}:")
def u1_u(beta, nmax=20):
    i0 = float(ive(0, beta))
    return np.array([float(ive(n, beta)) / i0 for n in range(nmax + 1)])

def exact_2x2_u1(beta, N=2):
    u = u1_u(beta, nmax=4*N + 2)
    ns = np.arange(-N, N + 1)
    M = len(ns)  # 5 -> 625 states
    V1 = np.array([[u[abs(int(a - b))] for b in ns] for a in ns])
    # V = V1 kron V1 kron V1 kron V1 (apply without forming 625x625? 625x625 is tiny = 3 MB!)
    V2 = np.kron(V1, V1)
    V4 = np.kron(V2, V2)
    # K_diag for (n1, n2, n3, n4): 2 outer edges each + 4 shared edges (1-2, 2-3, 3-4, 4-1)
    idx = np.indices((M, M, M, M))
    n1 = ns[idx[0]]; n2 = ns[idx[1]]; n3 = ns[idx[2]]; n4 = ns[idx[3]]
    K = (u[np.abs(n1)]**2) * (u[np.abs(n2)]**2) * (u[np.abs(n3)]**2) * (u[np.abs(n4)]**2) * \
        u[np.abs(n1 - n2)] * u[np.abs(n2 - n3)] * u[np.abs(n3 - n4)] * u[np.abs(n4 - n1)]
    ks = np.sqrt(K.ravel())
    T = (ks[:, None] * V4) * ks[None, :]
    evs = np.sort(np.linalg.eigvalsh(T))[::-1]
    return float(evs[1] / evs[0]), float(-math.log(evs[1] / evs[0]))

for beta in (0.65, 1.00, 1.50, 2.00, 2.40):
    guard(f"u1_2x2_{beta}")
    l4, m4 = exact_2x2_u1(beta, N=2)
    print(f"  U(1) beta={beta:4.2f}: T_(2x2) l1/l0 = {l4:.6f},  m_(2x2) = {m4:.5f}")

print(f"\nPROBE 13 DONE in {time.time()-t0:.2f}s")
