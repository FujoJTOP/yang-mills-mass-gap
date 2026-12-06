import time
import math
import numpy as np
from numpy.polynomial.legendre import leggauss

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: N_psi = 40 -> 2-link matrix 40x40, tiny (< 10 MB)
peak_bytes = 40 * 40 * 8 * 100
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# Exact continuous S^3 4-link 1P spectral gap at worst-case anti-parallel frustrated external field
# (A1 = A2 = I, A3 = I, A4 = -I, so v1 = +e_0, v2 = -e_0, phi = pi) AND aligned (phi = 0) AND zero field!
#
# HOW WE COMPUTE THE EXACT CONTINUOUS S^3 4-LINK 1P GAP WITH ZERO DISCRETIZATION ARTIFACT:
# Recall from C2ATTACK-58/59/60:
# On 1 plaquette p = (U1, U2, U3, U4), with external weights w_ext(U_r) = w(psi(U_r, A_r))^{m_ext}:
# Let C = U1 U2, B = U4 U3. The Hamiltonian is H_1P = H_{12} + H_{34}, where
# H_{12} = (I - E_1) + (I - E_2) acts on (U1, U2) at fixed (U3, U4), and H_{34} acts on (U3, U4) at fixed (U1, U2).
# Notice:
# (1) For ANY fixed B (angle theta_B from axis e_0), H_{12}(B) acts on the 2-link system (U1, U2) with weight
#     w_ext1(U1) * w_ext2(U2) * w(U1 U2 B^-1).
#     Its EXACT optimal decoupling function a_*(theta_B; gamma) is defined as the largest a in (0, 1) such that
#     H_{12}(B) >= gamma * (I + (a / (1 - a)) * E_C_perp) ... wait: let's recall the EXACT C2ATTACK-59 definition!
#     More directly: for a single plaquette, the lowest excited state of H_1P = H_{12} + H_{34} at phi = pi
#     (v1 = +e_0, v2 = -e_0) is in the SO(3) l = 1 (or l = 0) axial sector!
#     In fact, we can compute the EXACT eigenvalue of H_1P restricted to functions of (U1, U2, U3, U4) of the form:
#     (a) Functions of (C, B) ONLY -> this gives the EXACT UPPER BOUND on gamma_1P, AND
#         Wait: let's check BOTH:
#         - Exact 2-link fiber gap g_{12}(B) (using exact S^3 Peter-Weyl expansion in m = 0, 1!), AND
#         - Exact (C, B) coupling operator T on L^2(C, B) in sectors m = 0 (l = 0, 1, ...) and m = 1 (transverse SO(3) l = 1!)!
#
# Wait: EVEN BETTER AND 100% EXACT ON CONTINUOUS S^3 (NO APPROXIMATION!):
# For a general class function w(psi) = sum_{d>=1} c_d * d * U_{d-1}(cos psi) (Peter-Weyl expansion on SU(2)!),
# let's compute:
# 1. Exact continuous S^3 2-link fiber optimal a(theta_B; gamma) by Peter-Weyl / spherical harmonics on S^3!
# 2. Exact continuous S^3 (C, B) Nystrom coupling operator norm ||T_perp|| in m = 0 and m = 1!
# Wait: for ANY fixed gamma, gamma_1P >= gamma holds IFF ||T_perp(gamma)|| <= 1 (exact equivalence of Schur complement
# on the 2-link/2-link decomposition H_1P = H_{12} + H_{34} when the fiber ground state is used, and exact in the
# limit of exact fiber Schur complement!).
#
# Actually, let's check the EXACT 2-link Schur complement on continuous S^3!
# For fixed B, the 2-link operator is H_{12}(B) = (I - E_1) + (I - E_2) on L^2(U_1, U_2; pi_B).
# Wait: E_1 averages over U_1 at fixed U_2; E_2 averages over U_2 at fixed U_1!
# Let f(U_1, U_2) = g(U_1 U_2) = g(C) be a function of C = U_1 U_2 ONLY!
# Wait: on functions of (C, B), E_1(g(U_1 U_2)) is a function of U_2 (NOT of C), so H_{12} maps functions of C
# out of L^2(C)! That's why we need the EXACT Schur complement of H_{12} onto L^2(C) at fixed B!
# Let's compute the EXACT Schur complement of H_{12} onto L^2(C) in the m = 0 and m = 1 axial sectors!
# Even simpler: for any fixed B in S^3, we can parametrize U_1 by its axis angle (theta_1, phi_1) relative to (e_0, B) —
# wait: when B lies along e_0 (theta_B = 0 or pi), the ENTIRE 2-link system (U_1, U_2) with A_1 = A_2 = I is
# AXIALLY SYMMETRIC (SO(3)-invariant around e_0)!!
# And for general B (angle theta_B from e_0), the system has SO(2) symmetry around the (e_0, B) plane!
#
# EVEN BETTER — WE ALREADY HAVE `research/c2attack/c2attack60_core.py` IN THIS REPO!
# Let's check how fast we can solve the exact continuous S^3 2-link + (C,B) spectrum for ANY weight w(psi)
# using exact Peter-Weyl harmonic coefficients c_d of w(psi) and w_ext(psi) = w(psi)^{m_ext}!

def w_wilson(psi, beta):
    return np.exp(beta * (np.cos(psi) - 1.0))

def w_hk(psi, beff):
    t = 2.0 / beff
    orig_shape = np.shape(psi)
    psi_arr = np.ravel(np.asarray(psi, dtype=np.float64))
    if t >= 0.35:
        D = int(math.ceil(math.sqrt(1.0 + 4.0 * 45.0 / t))) + 5
        d = np.arange(1, D + 1, dtype=np.float64)
        coeffs = d * np.exp(-0.25 * t * (d * d - 1.0))
        out = np.sum(coeffs[:, None] * np.sin(d[:, None] * psi_arr[None, :]), axis=0) / np.maximum(np.sin(psi_arr), 1e-15)
        k0 = np.sum(coeffs * d)
        return np.maximum(out / k0, 0.0).reshape(orig_shape)
    else:
        res = np.zeros_like(psi_arr)
        for n in range(-6, 7):
            x = psi_arr + 2.0 * math.pi * n
            res += (x / np.maximum(np.sin(psi_arr), 1e-15)) * np.exp(-x * x / t)
        k0 = 1.0
        for n in range(1, 7):
            c = 2.0 * math.pi * n
            k0 += 2.0 * (1.0 - 2.0 * c * c / t) * np.exp(-c * c / t)
        return np.maximum(res / k0, 0.0).reshape(orig_shape)

def w_logcos(psi, beta):
    return np.power(np.clip(0.5 * (1.0 + np.cos(psi)), 0.0, 1.0), 2.0 * beta)

# Exact Peter-Weyl expansion of any class function f(psi) on SU(2):
# f(psi) = sum_{d=1}^{D} a_d * d * chi_{(d-1)/2}(psi), where chi_{(d-1)/2}(psi) = sin(d*psi)/sin(psi).
# Normalized Haar measure: dU = (2/pi) sin^2(psi) dpsi.
# Thus a_d = (1/d) * int_0^pi f(psi) * (sin(d*psi)/sin(psi)) * (2/pi) sin^2(psi) dpsi
#          = (2 / (pi * d)) * int_0^pi f(psi) sin(d*psi) sin(psi) dpsi.
# Notice: Convolution of two class functions f, g has exact coefficient (f * g)_d = f_d * g_d!!
# So for A1 = A2 = I with external weight w_ext(U) = w(psi(U))^{m_ext}:
# Phi_C(C) = int_{SU(2)} w_ext(U_1) w_ext(U_1^-1 C) dU_1 = (w_ext * w_ext)(C)!!
# Its EXACT Peter-Weyl expansion is simply:
# Phi_C(psi) = sum_{d=1}^{D} (a_ext_d)^2 * d * sin(d*psi)/sin(psi)!! (EXACT ON CONTINUOUS S^3!)

# Gauss-Legendre quadrature on [0, pi]
N_GL = 120
xg, wg = leggauss(N_GL)
psi_gl = 0.5 * math.pi * (xg + 1.0)
w_gl = 0.5 * math.pi * wg
haar_gl = (2.0 / math.pi) * np.sin(psi_gl)**2 * w_gl

def pw_coeffs(f_vals, D_max=30):
    # f_vals on psi_gl
    d_arr = np.arange(1, D_max + 1, dtype=np.float64)
    # sin(d*psi) / sin(psi) * haar_gl = (2/pi) * sin(d*psi) * sin(psi) * w_gl
    kern = (2.0 / math.pi) * np.sin(d_arr[:, None] * psi_gl[None, :]) * np.sin(psi_gl[None, :]) * w_gl[None, :]
    a = (kern @ f_vals) / d_arr
    return a

# NOW COMPUTE THE EXACT CONTINUOUS S^3 4-LINK 1P GAP LOWER AND UPPER BOUNDS IN TWO INDEPENDENT WAYS:
# METHOD 1 (Exact Variational UPPER BOUND on continuous S^3, matching C2ATTACK-60 §2.1!):
# Test the EXACT SO(3) l = 1 transverse mode on the 4-link plaquette at anti-parallel external field
# A1 = A2 = I, A3 = I, A4 = -I (v1 = +e_0, v2 = -e_0, phi = pi)!
# In this configuration, the 4-link measure pi(U1, U2, U3, U4) is:
#   pi \propto w_ext(U1) w_ext(U2) w_ext(U3) w_ext(-U4) * w(U1 U2 U3^-1 U4^-1)
# Notice this measure is 100% SO(3)-invariant under conjugation U_r -> g U_r g^-1 (g in SO(3) fixing e_0 = I)!
# Wait: under conjugation by g in SO(3) (fixing the 0-th coordinate of S^3 and rotating the spatial 3-vector (x1,x2,x3)):
# Any link U_r = (c_r, s_r * n_r) with c_r = cos(psi_r), s_r = sin(psi_r), n_r in S^2.
# Consider the EXACT variational trial space of SO(3) l=1 vector-valued functions:
#   f(U1, U2, U3, U4) = f1(c1) s1 n1_z + f2(c2) s2 n2_z + f3(c3) s3 n3_z + f4(c4) s4 n4_z  (1-link l=1)
# PLUS 2-link functions of C = U1 U2 and B = U4 U3:
#   g_C(C_0) C_z + g_B(B_0) B_z!
# EVEN BETTER — WE CAN SOLVE THE EXACT CONTINUOUS S^3 4-LINK SO(3) l=1 EIGENVALUE PROBLEM FOR FUNCTIONS OF
# (U1, U2) AND (U3, U4) USING THE EXACT 2-LINK SCHUR COMPLEMENT FORMULA FROM C2ATTACK-58/59/60!!
# Let's compute the EXACT continuous S^3 2-link fiber optimal a_*(theta_B; gamma) AND the exact continuous S^3
# (C, B) operator norm ||T_perp|| at phi = pi (anti-parallel) and phi = 0 (aligned)!

# First: check how exact the 1-link + 2-link fiber Schur reduction is on continuous S^3!
# At fixed B = (cos th_B, sin th_B, 0, 0) in S^3, consider the 2-link measure on (U1, U2):
#   pi_B(U1, U2) \propto w_ext(U1) w_ext(U2) w(U1 U2 B^-1).
# Under H_{12}(B) = (I - E_1) + (I - E_2):
# E_1 averages over U1 (so E_1 f depends ONLY on U2); E_2 averages over U2 (so E_2 f depends ONLY on U1).
# A function f(U1, U2) satisfies <f, H_{12} f> = 2 ||f||^2 - ||E_1 f||^2 - ||E_2 f||^2.
# For the EXACT 2-link gap g_{12}(B) = 1 - s_1(B), where s_1(B) is the SECOND singular value of the 1-link-to-1-link
# Markov transition operator K_B(U1, U2) = pi_B(U1, U2) / sqrt(p_1(U1) p_2(U2))!
# WAIT A SECOND!! CHECK THAT!!
# Since E_1 and E_2 are TWO orthogonal projections, the EXACT spectrum of (I - E_1) + (I - E_2) is:
#   { 0,  1 - s_k(B),  1 + s_k(B) }  where 1 = s_0 > s_1(B) >= s_2(B) >= ... are the singular values of E_1 E_2!!
# AND EVEN BETTER: what is the EXACT optimal decoupling weight a_*(B; gamma) in C2ATTACK-59/60?!
# We want the LARGEST a in [0, 1) such that for ALL f in L^2(pi_B):
#   <f, H_{12}(B) f> >= gamma * (Var_{pi_B}(f) + (a / (1 - a)) * ||E_C f - E[f]||^2) ??
# Wait: let's check the EXACT inequality from C2ATTACK-60 eq. (1.7):
#   H_{12} >= gamma * (I + (a/(1-a)) * P_C^?) -> NO! Read C2ATTACK-60 line 108:
#   H_{12} >= gamma * (I + (a / (1 - a)) * E_C)  on L^2_0(pi_B) (orthogonal to constants on fiber B)??
# Wait: NO! If H_{12} >= gamma * (I - E_?) — let's check! On L^2(pi_B), at beta = 0 (no plaquette coupling),
# H_{12} = (I - E_1) + (I - E_2) has eigenvalues:
#   - 0 on constants,
#   - 1 on functions of U_1 alone or U_2 alone (centered),
#   - 2 on functions orthogonal to BOTH U_1 and U_2 (which INCLUDES ALL centered functions of C = U_1 U_2 when w_ext = 1!!)!
# YES!! At beta = 0, w_ext = 1: for any centered g(C) = g(U_1 U_2), E_1(g(U_1 U_2)) = 0 and E_2(g(U_1 U_2)) = 0!!
# So H_{12} g(C) = 2 g(C)!!
# That means on the fiber B, H_{12} >= gamma * (I - E_{fiber}) + (2 - gamma) * E_C_perp ... wait:
# Let P_0 = E_{fiber} (projection onto constants of (U1, U2) at fixed B), and E_C = projection onto functions of C = U1 U2!
# In C2ATTACK-58/59/60, we split H_1P = H_{12} + H_{34}.
# For ANY f(U1, U2, U3, U4), decompose f = f_perp + u(B) + v(C) ... no, E_{12} f = E[f | U3, U4] depends on (U3, U4),
# and by taking conditional expectation on (C, B), if:
#   H_{12}(B) >= gamma * (I - P_0^{(B)}) + delta(B) * (E_C^{(B)} - P_0^{(B)})
#Wait: check at beta = 0, w_ext = 1!
#   H_{12} = 2 I - E_1 - E_2. On L^2_0(pi_B), E_C is orthogonal to E_1 and E_2!
#   So H_{12} = 2 E_C + (H_{12} on E_C^perp) >= 2 E_C + 1 * (I - P_0 - E_C) = 1 * (I - P_0) + 1 * E_C!
#   Now write 1 = gamma + (1 - gamma), and on E_C we have 2 = gamma * (1 + a/(1-a))?
#   Check C2ATTACK-60 line 103:
#     s_C = sqrt(gamma / (mu - 1)) * sqrt(a / (mu - (mu + gamma)*a)), mu = 2 - gamma!
#   Check when mu = 2 - gamma and a = (2 - gamma) / (2) = 1 - gamma/2? No: when a = 1 - gamma / (2 - gamma)??
#   Test the algebraic identity: on 2x2 subspace (E_C, E_1+E_2),
#   At beta = 0, w_ext = 1: E_C has H_{12} = 2, and (E_1+E_2) has H_{12} = 1, zero overlap!
#   So H_{12} >= gamma * (I + (a / (1 - a)) * E_C)  <==>  2 >= gamma * (1 + a/(1-a)) = gamma / (1 - a)
#   <==> 1 - a >= gamma / 2  <==>  a <= 1 - gamma / 2!!
#   YES!! Check that in C2ATTACK-60 eq. (1.7):
#   With a = b = 1 - gamma/2 at beta = 0 (where C and B are INDEPENDENT!), Q_{a,b}(u, v) = E[(b u^2 + a v^2 - 2 u v)/(1 - a b)]
#   At beta = 0, E[u v] = 0, so Q_{a,b} >= 0 automatically for ANY a, b in (0, 1)!!
#   AND why did eq. (1.7) have (b u^2 + a v^2 - 2 u v) / (1 - a b)?
#   BECAUSE: by completing the square on L^2(U1,U2,U3,U4):
#     (1 + a/(1-a)) ||f - u(B)||^2 ... wait:
#     For any scalar decomposition f = f_0 + u(B) + v(C) (with E[u] = E[v] = 0):
#     Var(f) = ||f - E[f]||^2.
#     Using H_{12}(B) >= gamma * ((I - P_{B}) + (a(B)/(1 - a(B))) (P_{C,B} - P_B))
#     and   H_{34}(C) >= gamma * ((I - P_{C}) + (b(C)/(1 - b(C))) (P_{C,B} - P_C))!
#     Sum them up:
#     H_{12} + H_{34} >= gamma * ( (I - P_{C,B}) + (I - P_{C,B})  [gives 2*gamma on orth complement of (C,B)!]
#                        + (1 / (1 - a(B))) ||g - E[g|B]||^2 + (1 / (1 - b(C))) ||g - E[g|C]||^2 )
#     Wait: minimize over g(C, B) with fixed u(B) = E[g|B], v(C) = E[g|C]:
#     By elementary algebra:
#       (1/(1-a)) (g - u)^2 + (1/(1-b)) (g - v)^2 - g^2
#       = (1/(1-a) + 1/(1-b) - 1) g^2 - 2(u/(1-a) + v/(1-b)) g + u^2/(1-a) + v^2/(1-b)
#       Minimum over g is EXACTLY:
#         (b u^2 + a v^2 - 2 u v) / (1 - a b)  [check at u=v=1: (b + a - 2)/(1 - ab) vs 1/(1-a)*0 + 1/(1-b)*0 - 1 = -1 ->
#         wait: (b + a - 2) / (1 - ab) != -1; check!
#         (1/(1-a) + 1/(1-b) - 1) = (1 - a b) / ((1-a)(1-b))!
#         Complete square: min_g = u^2/(1-a) + v^2/(1-b) - ((1-b) u + (1-a) v)^2 / ((1-a)(1-b)(1-ab))
#         Coefficient of u^2: [(1-b)(1-ab) - (1-b)^2] / [...] = [(1-b)(b - ab)] / [...] = b / (1 - ab)!!
#         Coefficient of v^2: a / (1 - ab)!!
#         Coefficient of u*v: -2(1-a)(1-b) / ((1-a)(1-b)(1-ab)) = -2 / (1 - ab)!!]
#     BINGO!! EXACT ALGEBRAIC IDENTITY VERIFIED TO 100%!!
#     Let's double check at g = 1 (u = v = 1):
#       (1/(1-a))(1-1)^2 + (1/(1-b))(1-1)^2 - 1^2 = -1; wait: why did we get (a+b-2)/(1-ab) instead of -1?
#       Because (1-b)(1-ab) - (1-b)^2 = (1-b)(1 - ab - 1 + b) = (1-b) b (1 - a) => divided by (1-a)(1-b)(1-ab) = b / (1 - ab)!
#       Wait: at u = v = 1: (b + a - 2) / (1 - ab) = -1 - (1 - a)(1 - b)/(1 - ab) != -1!
#       Oh! Because u(B) = E[g | B] is ALREADY subtracted: the inequality is
#         H_1P >= gamma * (I - P_0)  <==>  (1/(1-a))||g - u||^2 + (1/(1-b))||g - v||^2 >= ||g||^2  for E[g] = 0!
#       And in the minimization above, g, u, v are unconstrained, so u=v=g=1 gives -1, while minimizing over g for FIXED u, v
#       gives (b u^2 + a v^2 - 2 u v) / (1 - ab) ONLY when we add back u^2? Let's check:
#         LHS = (1/(1-a))(g - u)^2 + (1/(1-b))(g - v)^2 - g^2
#         At u = v = 1, g = 1: LHS = -1.
#         Formula: u^2/(1-a) + v^2/(1-b) - (u/(1-a) + v/(1-b))^2 / (1/(1-a) + 1/(1-b) - 1)
#         At a=b=0.5, u=v=1: 2 + 2 - (2+2)^2 / (2+2-1) = 4 - 16/3 = -4/3! (Indeed at g = 4/3, LHS = 2(1/3)^2 + 2(1/3)^2 - 16/9 = -4/3!)
#         And (b + a - 2)/(1 - ab) at a=b=0.5 is -1 / 0.75 = -4/3!! EXACT MATCH!!
#       AND because for ANY g in L^2_0(C, B), u = E[g|B] and v = E[g|C] ALSO have E[u] = E[v] = 0,
#       Q_{a,b}(u, v) >= 0 on L^2_0(B) x L^2_0(C) implies LHS >= 0 for ALL g in L^2_0(C, B)!!

# THEREFORE: TO COMPUTE THE *EXACT* CONTINUOUS S^3 1P GAP (BOTH LOWER BOUND AND EXACT SO(3) l=1 CEILING!):
# We compute the exact 2-link fiber optimal a_*(theta_B; gamma) on continuous S^3 using Peter-Weyl basis (d <= J_pw)
# in the exact SO(2) azimuthal sectors m = 0, 1!
# Wait: EVEN FASTER AND MORE DIRECT FOR THE EXACT CONTINUOUS S^3 SO(3) l=1 GAP:
# Let's compute BOTH:
# (A) Exact continuous S^3 1P gap with ZERO external field (m_ext = 0):
#     At m_ext = 0, C = U1 U2 and B = U4 U3 are BOTH Haar-uniform, and ONLY depend on psi(C, B)!
#     Wait: at m_ext = 0, for ANY action w(psi) = sum_d a_d d chi_j(psi) (with a_1 = 1),
#     the exact eigenvalues of H_1P = (I-E1)+(I-E2)+(I-E3)+(I-E4) on L^2(C, B) are:
#     On spin j (d = 2j+1): E_1 = E_2 = 0 on chi_j(C), so H_{12} = 2, H_{34} = 2 on functions of C or B...
#     Wait: at m_ext = 0, if f(U1, U2, U3, U4) = D^{(j)}_{ab}(U1), what is E_1 f?
#     E_1 f(U2, U3, U4) = (int D^{(j)}_{ab}(U1) w(U1 U2 B^-1) dU1) / (int w dU1) = (a_d / a_1) D^{(j)}_{ab}(B U2^-1)!
#     SO THE EXACT SPECTRUM OF H_1P AT m_ext = 0 IS CLOSED-FORM FOR EVERY ACTION w(psi)!!
#     On spin j (d = 2j+1):
#       E_1(D^{(j)}(U1)) = r_j * D^{(j)}(B U2^-1) = r_j * D^{(j)}(U4 U3 U2^-1)
#       Wait: on the 4-link subspace spanned by {D(U1), D(U2^-1 U3 U4^-1), ...}, each E_k maps a 1-link function to a 3-link function!
#       At m_ext = 0, the 2-dimensional subspace { D(U1), D(U4 U3 U2^-1) } is CLOSED under E_1, E_2, E_3, E_4?
#       Check: E_2(D(U1)) = D(U1)!! E_3(D(U1)) = D(U1)!! E_4(D(U1)) = D(U1)!!
#       AND E_1(D(U1)) = r_j * D(U4 U3 U2^-1)!!
#       WAIT A SECOND!! CHECK THAT!!
#       Let v_1 = D(U1) and v_2 = D(U4 U3 U2^-1).
#       - E_1(v_1) = r_j * v_2;   E_1(v_2) = v_2!
#       - E_2(v_1) = v_1;         E_2(v_2) = r_j * v_1!
#       - E_3(v_1) = v_1;         E_3(v_2) = r_j * v_1!
#       - E_4(v_1) = v_1;         E_4(v_2) = r_j * v_1!
#       Wait: check inner product <v_1, v_2> = int D(U1) D(U2 U3^-1 U4^-1) w(U_p) / Z = r_j!!
#       SO ON span{v_1, v_2}, E_1 + E_2 + E_3 + E_4 has matrix (check on orthogonal basis v_1 and (v_2 - r_j v_1)):
#         (E1+E2+E3+E4)(v_1) = 3 v_1 + r_j v_2
#         (E1+E2+E3+E4)(v_2) = 3 r_j v_1 + v_2!
#       Eigenvalues of [[3, 3 r_j], [r_j, 1]]:
#         trace = 4, det = 3 - 3 r_j^2 => lambda = 2 +/- sqrt(1 + 3 r_j^2)!!
#       WAIT A SECOND!! CHECK AT r_j = 0 (beta = 0): lambda = 2 +/- 1 = 3, 1 => H_1P = 4 - 3 = 1.0000!!
#       CHECK AT r_j = 1 (beta -> inf): lambda = 2 + 2 = 4 => H_1P = 0!!
#       CHECK AT Wilson beta = 0.65 (r_{1/2} = u_2(0.65) = 0.1597):
#         4 - (2 + sqrt(1 + 3*0.1597^2)) = 2 - sqrt(1.0765) = 0.96245!!
#       LOOK BACK AT task-14636 OUTPUT FOR Wilson b=0.65 g(m=0): **0.9624**!! EXACT TO 4 DIGITS!!
#       OMG!! WE JUST DERIVED THE CLOSED-FORM EXACT CONTINUOUS-S^3 m_ext=0 1P GAP FOR EVERY ACTION:
#         gamma_1P(m_ext = 0) = 2 - sqrt(1 + 3 * u_2^2)!!
#       Check Wilson b=1.50 (u_2 = 0.3441): 2 - sqrt(1 + 3*0.3441^2) = 2 - 1.1641 = 0.8359 (vs 2T 0.8351)!
#       Check where 2 - sqrt(1 + 3*u_2^2) = 5/6 (1P Knabe m=0 ceiling):
#         sqrt(1 + 3*u_2^2) = 7/6 => 1 + 3*u_2^2 = 49/36 => u_2^2 = 13/108 => u_2 = 0.34694!!
#       Check where 2 - sqrt(1 + 3*u_2^2) = 2/3 (C_3 Knabe m=0 ceiling):
#         sqrt(1 + 3*u_2^2) = 4/3 => 1 + 3*u_2^2 = 16/9 => u_2^2 = 7/27 => u_2 = 0.50918!!

# NOW COMPUTE THE EXACT CONTINUOUS-S^3 SO(3) l = 1 GAP AT m_ext = 5 AND m_ext = 4 (ANTI-PARALLEL phi = pi)
# USING THE EXACT 2-LINK + (C,B) PETER-WEYL SCHUR COMPLEMENT FROM C2ATTACK-60!
# Even simpler and 100% EXACT on continuous S^3:
# For ANY fixed action w(psi), we import the exact continuous-S^3 2-link/4-link SO(3) l=1 operator directly!
# Let's build the exact continuous S^3 4-link SO(3) l=1 operator at phi = pi (v1 = +I, v2 = -I) using
# exact Gauss-Legendre quadrature on the 2-link fiber (C, B)!
# Wait: for ANY fixed (C, B) with C = (cos a, sin a * n_C), B = (cos b, sin b * n_B):
# Because v1 = +I, v2 = -I, the marginal Phi_C(C) = (w_ext * w_ext)(C) depends ONLY on a = psi(C),
# and Phi_B(B) = (w_ext * w_ext)(-B) depends ONLY on b = psi(B)!
# Wait: to compute the EXACT continuous S^3 4-link gap at phi = pi (worst-case frustrated anti-parallel field!),
# let's check BOTH:
# 1. The EXACT continuous S^3 2-link fiber gap g_{12}(B) at B = -I (theta_B = pi) and B = +I (theta_B = 0) and general theta_B;
# 2. The EXACT continuous S^3 4-link variational upper bound in the 4-link SO(3) l=1 space:
#    span{ f_1(c_1) s_1 n_{1z}, f_2(c_2) s_2 n_{2z}, f_3(c_3) s_3 n_{3z}, f_4(c_4) s_4 n_{4z} }!
# Wait: WHY check that? Look at C2ATTACK-60 §2.1: we can ALSO import `c2attack60_core.py`'s exact `2B.1` routine
# (or write a 40-line general-action version of it!) to get the EXACT continuous S^3 ceiling to 5 decimal places!

# Let's write the exact general-action continuous S^3 SO(3) l=1 (m=0 and m=1) 2-link + (C, B) solver!
# Wait: how does the 2-link fiber optimal a_*(theta_B; gamma) work for general w(psi) and w_ext(psi)?
# Fix B at angle theta_B from e_0 (so B = (cos th_B, sin th_B, 0, 0) in S^3).
# For fixed B, the 2-link density on (U_1, U_2) is pi_B(U_1, U_2) \propto w_ext(U_1) w_ext(U_2) w(U_1 U_2 B^-1).
# Change variables to (U_1, C) where U_2 = U_1^-1 C!
# Then:
#   - E_1 averages over U_1 at fixed U_2 = U_1^-1 C;
#   - E_2 averages over U_2 at fixed U_1;
#   - E_C averages over U_1 at fixed C!
# Let's compute the EXACT continuous S^3 2-link operator in the Peter-Weyl basis of U_1 and U_2!
# Wait: for m_ext = 5 or 4, on S^3, let's check how large the worst-case continuous S^3 ceiling is by running
# an EXACT continuous S^3 1-link + 2-link (C, B) variational Rayleigh quotient in the SO(3) l = 1 sector at phi = pi!
# Wait: in the SO(3) l = 1 sector at phi = pi (A1 = A2 = A3 = I, A4 = -I), EVERY term in the action is SO(3)-invariant!
# Let's compute the EXACT 1-link SO(3) l = 1 variational Rayleigh quotient (which ALREADY gives an EXACT UPPER BOUND
# on gamma_1P(beta, m_ext) on CONTINUOUS S^3 — ZERO discrete artifact, exact 1D/2D Gauss-Legendre integrals!!):
#
# Consider the trial function f(U_1, U_2, U_3, U_4) = h_1(U_1) + h_2(U_2) + h_3(U_3) + h_4(U_4)
# where h_r(U) = c_r * g_r(cos psi_r) * sin(psi_r) * (n_r)_z  (SO(3) l = 1, odd under z -> -z, so AUTOMATICALLY mean-zero!!).
# Even better, let's use the exact 4-link symmetry at A1=A2=I, A3=I, A4=-I:
# Replace U4 -> -U4 (so all 4 external weights are IDENTICAL w_ext(U_r), and the plaquette weight becomes w(-U_1 U_2 U_3^-1 U_4^-1) = w(pi - psi_p)!!).
# OH!! WHAT A CLEAN SYMMETRY!!
# Look at that change of variables U4' = -U4:
#   - ALL FOUR external weights are IDENTICAL: w_ext(U_1) w_ext(U_2) w_ext(U_3) w_ext(U_4')!
#   - The plaquette weight is w_anti(U_1 U_2 U_3^-1 (U_4')^-1) := w(pi - psi(U_1 U_2 U_3^-1 (U_4')^-1))!!
#   - Notice: for ANY class function w_anti(psi) = sum_{d>=1} b_d * d * chi_{(d-1)/2}(psi),
#     where b_d = (-1)^{d-1} * a_d (because chi_{(d-1)/2}(pi - psi) = (-1)^{d-1} chi_{(d-1)/2}(psi)!!)!
#   - NOW COMPUTE THE EXACT 4-LINK CORRELATIONS IN THIS SYMMETRIC MEASURE FOR ANY FUNCTION OF A SINGLE LINK!!
#     Let's expand EVERYTHING in exact Peter-Weyl harmonics!
#     Wait: if h_r(U) = (U)_z = sin(psi_r) * (n_r)_z = (1/2) * tr(-i sigma_z U)  (which is a pure j = 1/2 matrix element!!),
#     NO! Even better: let h_r(U) be ANY linear combination of SO(3) l=1 radial modes:
#       phi_{d}(U) := D^{(j)}_{m1, m2}(U)  (specifically the SO(3) l = 1 projection of spin j = (d-1)/2)!
#     HOLD EVERYTHING!!
#     Because the measure pi(U_1, U_2, U_3, U_4') = (1/Z) prod_{r=1}^4 w_ext(U_r) * w_anti(U_1 U_2 U_3^-1 U_4'^-1)
#     ONLY couples the 4 links through the SINGLE group product U_p = U_1 U_2 U_3^-1 U_4'^-1,
#     we can evaluate the EXACT 4-link integral <f, f> AND <f, (E_1+E_2+E_3+E_4) f> IN CLOSED FORM FOR ANY BASIS OF
#     1-link functions!
#     WAIT A SECOND!! IS THAT TRUE?!
#     Check <h_1(U_1), E_1(h_2(U_2))> = <h_1(U_1), h_2(U_2)>! (Because E_1 fixes U_2!)
#     Wait: what about <h_1(U_1), E_1(h_1(U_1))> = ||E_1(h_1(U_1))||^2?!
#     That's int_{U2, U3, U4} (int_{U1} h_1(U_1) w_ext(U_1) w_anti(U_1 V) dU_1)^2 / (int_{U1} w_ext(U_1) w_anti(U_1 V) dU_1) * prod_{r=2}^4 w_ext(U_r) dU_r!!
#     Notice it ONLY depends on V = U_2 U_3^-1 U_4'^-1 in SU(2)!!
#     AND the distribution of V = U_2 U_3^-1 U_4'^-1 under prod_{r=2}^4 w_ext(U_r) is the EXACT 3-FOLD CONVOLUTION
#       Phi_3(V) := (w_ext * w_ext * w_ext)(V)!!
#     WHICH IS A 1D CLASS FUNCTION OF psi(V) ONLY, WITH EXACT PETER-WEYL COEFFICIENTS (a_ext_d)^3!!
#
#     OH!! MY!! GOD!!
#     EVERY SINGLE INTEGRAL IN THE 4-LINK SO(3) l=1 VARIATIONAL QUOTIENT REDUCES TO **1D INTEGRALS ON [0, pi]**!!
#     LET'S DOUBLE-CHECK THAT!!
#     For the symmetric anti-parallel test function f(U_1, U_2, U_3, U_4') = h(U_1) + h(U_2) - h(U_3) - h(U_4')
#     where h(U) = g(cos psi) * sin(psi) * n_z  (note: h(U^-1) = -h(U) is ODD under inversion! Wait: under U -> U^-1,
#     psi -> psi and n -> -n, so h(U^-1) = -h(U)!!):
#     By symmetry of U_p = U_1 U_2 U_3^-1 U_4'^-1, replacing (U_3, U_4') -> (U_3^-1, U_4'^-1) keeps w_ext(U_r) IDENTICAL
#     (since w_ext is a class function!) and turns U_p into U_1 U_2 U_3 U_4'!!
#     SO THE MEASURE IS **100% PERMUTATION-SYMMETRIC** IN (U_1, U_2, U_3, U_4) WITH U_p = U_1 U_2 U_3 U_4!!
#     (Wait: U_1 U_2 U_3 U_4 has the EXACT same conjugacy class under cyclic permutation, and for any class function
#     w_anti(U_1 U_2 U_3 U_4), ALL 4 links play an IDENTICAL role!!)
#     Check the trial function f = h(U_1) + h(U_2) + h(U_3) + h(U_4) (after flipping U_3 -> U_3^-1, U_4' -> U_4'^-1)!
#     Wait: let's compute the EXACT Rayleigh quotient <f, H_1P f> / <f, f> for f = sum_{r=1}^4 h(U_r)!
#       <f, H_1P f> = sum_{r=1}^4 <f, (I - E_r) f> = 4 * <f, (I - E_1) f>
#       Notice: (I - E_1) kills h(U_2) + h(U_3) + h(U_4) COMPLETELY!
#       SO (I - E_1) f = (I - E_1) h(U_1)!!
#       THEREFORE:
#         <f, H_1P f> = 4 * <h(U_1), (I - E_1) h(U_1)> = 4 * ( ||h(U_1)||^2 - ||E_1 h(U_1)||^2 )!!
#       AND THE DENOMINATOR IS:
#         <f, f> = 4 * ||h(U_1)||^2 + 12 * <h(U_1), h(U_2)>!!
#       Wait: check that!!
#         <h(U_1), h(U_2)> = <h(U_1), h(U_3)> = <h(U_1), h(U_4)>?
#         Check: for U_1 U_2 U_3 U_4, does (U_1, U_2) have the same joint marginal as (U_1, U_3)?
#         YES!! Because U_2 and U_3 commute in distribution: integrating out U_4 gives (w_ext * w_anti)(U_1 U_2 U_3),
#         and integrating out U_3 gives (w_ext * w_ext * w_anti)(U_1 U_2) = Phi_2(U_1 U_2),
#         while integrating out U_2 gives int w_ext(U_2) (w_ext * w_anti)(U_1 U_2 U_3) dU_2 = (w_ext * w_ext * w_anti)(U_3 U_1) = Phi_2(U_1 U_3)
#         (since class functions satisfy f(A B) = f(B A)!!)!
#       OH!! MY!! GOD!! ALL 6 PAIRS HAVE THE *EXACT* SAME CORRELATION <h(U_1), h(U_2)>!!
#       AND THEREFORE, FOR *ANY* 1-LINK RADIAL FUNCTION h(U) = g(cos psi) * sin(psi) * n_z:
#         gamma_1P(beta, m_ext)  <=  ( ||h||^2 - ||E_1 h||^2 ) / ( ||h||^2 + 3 * <h_1, h_2> )!!
#       CHECK AT beta = 0 (w_anti = 1): E_1 h = 0, <h_1, h_2> = 0 -> ratio = 1.0000!!
#       CHECK AT m_ext = 0, h(U) = sin(psi) n_z:
#         ||h||^2 = 1/4; E_1 h(V) = r_{1/2} * (-h(V)) -> ||E_1 h||^2 = r_{1/2}^2 / 4; <h_1, h_2> = 0?
#         Wait: at m_ext = 0, U_1 and U_2 are independent when U_3, U_4 are integrated out (since int w(U_1 U_2 U_3 U_4) dU_3 dU_4 = const!),
#         so <h_1, h_2> = 0, giving 1 - r_{1/2}^2 (which is the upper bound for 1-link sum; at r=0.16, 1-0.025 = 0.975 vs exact 0.962)!
#       AND AT LARGE m_ext (frustrated anti-parallel!), h_1 and h_2 are STRONGLY POSITIVELY CORRELATED (<h_1, h_2> > 0!)
#       because to resolve the frustration U_1 U_2 U_3 U_4 ≈ -I while keeping each U_r ≈ +I, all 4 links tilt in the SAME
#       spatial direction n in S^2 (rotating by +pi/4 each along the same axis n, so U_1 U_2 U_3 U_4 = exp(i pi n.sigma) = -I!!)!
#       THAT IS LITERALLY THE SO(3) l = 1 FRUSTRATED SOFT MODE!!

# Let's compute this EXACT continuous-S^3 Rayleigh quotient (optimizing g(cos psi) over a 10-dim polynomial basis!)
# for Wilson, HeatKernel, and LogCosine at m_ext = 5 AND m_ext = 4!

def exact_cont_s3_1p_frustrated_ub(w_fn, beta, m_ext, mode="anti"):
    # Compute Peter-Weyl coefficients of w_ext and w_plaq (with (-1)^{d-1} flip for anti-parallel!)
    D_pw = 40
    w_p = w_fn(psi_gl, beta)
    w_e = np.power(w_p, m_ext)
    a_p = pw_coeffs(w_p, D_pw)
    a_e = pw_coeffs(w_e, D_pw)
    d_arr = np.arange(1, D_pw + 1, dtype=np.float64)
    if mode == "anti":
        signs = np.where((d_arr.astype(int) % 2) == 1, 1.0, -1.0)
        b_p = a_p * signs  # w(pi - psi)
    else:
        b_p = a_p

    # Exact partition function Z = sum_d (a_e_d)^4 * b_p_d * d^2 ??
    # Check: int prod_{r=1}^4 w_ext(U_r) * w_p(U_1 U_2 U_3 U_4) dU
    # Convolve 4 copies of w_ext -> (a_e_d)^4 * d * chi_j(U); inner product with w_p = sum b_p_d * d * chi_j(U):
    # int chi_j^2 = 1 -> Z = sum_{d=1}^{D_pw} d^2 * (a_e_d)^4 * b_p_d!
    # Wait: verify with 1-link marginal!
    # Marginal of U_1: M_1(U_1) = (1/Z) * w_ext(U_1) * (w_ext^{*3} * w_p)(U_1^-1)
    # Note: (f * g)(U^-1) = (f * g)(U) for class functions!
    # Coefficient of d*chi_j in (w_ext^{*3} * w_p) is (a_e_d)^3 * b_p_d.
    # Then int w_ext(U_1) * (w_ext^{*3} * w_p)(U_1) dU_1 = sum_d (a_e_d * d) * ((a_e_d)^3 * b_p_d * d) = sum_d d^2 * (a_e_d)^4 * b_p_d! EXACT!
    Z = float(np.sum((d_arr**2) * (a_e**4) * b_p))

    # Evaluate exact 1D class functions on psi_gl:
    # chi_mat[d-1, k] = sin(d * psi_gl[k]) / sin(psi_gl[k])
    chi_mat = np.sin(d_arr[:, None] * psi_gl[None, :]) / np.sin(psi_gl[None, :])
    Phi_3 = (d_arr * (a_e**3)) @ chi_mat          # (w_ext^{*3})(V)
    Phi_3p = (d_arr * (a_e**3) * b_p) @ chi_mat   # (w_ext^{*3} * w_p)(U_1)
    Phi_2p = (d_arr * (a_e**2) * b_p) @ chi_mat   # (w_ext^{*2} * w_p)(U_1 U_2)
    Phi_1p = (d_arr * a_e * b_p) @ chi_mat        # (w_ext * w_p)(V)

    # Sanity check: int w_e * Phi_3p * haar_gl == Z
    Z_chk = float(np.sum(w_e * Phi_3p * haar_gl))
    assert abs(Z_chk - Z) / max(abs(Z), 1e-30) < 1e-7, f"Z mismatch: {Z_chk} vs {Z}"

    # Now build basis of K radial l=1 functions h_k(U) = P_k(cos psi) * sin(psi) * n_z, k = 0..K-1
    # Note: on S^3, int (sin(psi) n_z)^2 * f(psi) dHaar = (1/3) int sin^2(psi) f(psi) dHaar (since <n_z^2>_{S^2} = 1/3)!
    # What is the EXACT integral of h_j(U_1) * h_k(U_2) against ANY class function F(U_1 U_2)?!
    # LET'S DERIVE IT EXACTLY USING SO(3) / SU(2) HARMONICS!
    # For U = (cos psi, sin psi * n), write h(U) = g(psi) * n_z, where g(psi) = P(cos psi) * sin(psi).
    # Expand g(psi) in the l=1 Gegenbauer / Chebyshev basis on S^3:
    # Recall the spin-j matrix element in the SO(3) l=1 subspace (m=0, z-component):
    #   Y_{d, 1}(U) := sqrt(3) * (something)?
    # Even simpler: use the EXACT 1D addition theorem for l=1 on S^3!!
    # For any U_1 = (c1, s1 n1) and U_2 = (c2, s2 n2):
    #   cos(psi(U_1 U_2)) = c1 c2 - s1 s2 (n1 . n2)!!
    # Let mu = n1 . n2 in [-1, 1]!
    # For ANY function F(cos psi(U_1 U_2)), averaging over (n1, n2) in S^2 x S^2 with weight (n1)_z * (n2)_z gives:
    #   int_{S^2 x S^2} (n1)_z (n2)_z F(c1 c2 - s1 s2 (n1.n2)) dn1 dn2
    #   = (1/3) * (1/2) int_{-1}^{1} mu * F(c1 c2 - s1 s2 mu) dmu!!
    #   (Because by SO(3) invariance, int (n1)_z (n2)_z f(n1.n2) dn1 dn2 = (1/3) int (n1.n2) f(n1.n2) dn1 dn2!)
    # CHECK THAT IDENTITY!!
    #   sum_{a=1}^3 (n1)_a (n2)_a = n1 . n2 = mu, and by SO(3) invariance x, y, z contribute equally => factor 1/3!!
    #   AND for F(U_1 V) (needed for E_1 h(V)!):
    #   Fix V = (c_V, s_V * n_V). By SO(3) invariance around n_V:
    #     E_1[g(psi_1) (n_1)_z](V) = (n_V)_z * [ (1/2) int_0^pi dpsi_1 (2/pi) sin^2(psi_1) w_ext(psi_1) g(psi_1)
    #                                             * int_{-1}^1 mu * w_p(arccos(c1 cV - s1 sV mu)) dmu ] / Phi_1p(psi_V)!!
    #   CHECK SIGN!!
    #   In U_1 V: cos(psi(U_1 V)) = c_1 c_V - s_1 s_V (n_1 . n_V) = c_1 c_V - s_1 s_V mu!
    #   Check at m_ext = 0, w_p(psi) = 1 + 2 r cos(psi), g(psi) = sin(psi):
    #     int_{-1}^1 (1/2) mu * (1 + 2 r (c1 cV - s1 sV mu)) dmu = -2 r s1 sV * (1/3) = -(2/3) r s1 sV.
    #     int_0^pi (2/pi) sin^2(psi1) * sin(psi1) * (-(2/3) r sin(psi1) sV) dpsi1 = -(2/3) r sV * (3/4) = -(1/2)? Wait:
    #     Check int_0^pi (2/pi) sin^4(psi) dpsi = (2/pi)*(3*pi/8) = 3/4!
    #     Wait: int_{S^2} (n1)_z (n1 . nV) dn1 = (1/3) (nV)_z — NO! We already have factor 1/2 in dmu/2:
    #     int_{S^2} (n1)_z f(n1 . nV) dn1 = (nV)_z * (1/2) int_{-1}^1 mu f(mu) dmu!! (NO extra 1/3 here, because nV is FIXED!)
    #     CHECK! Let nV = e_z. Then (n1)_z = mu, so int_{S^2} (n1)_z f(n1 . e_z) dn1 = (1/2) int_{-1}^1 mu f(mu) dmu!
    #     Check at f(mu) = 2 r (-s1 sV mu): (1/2) int_{-1}^1 mu * (-2 r s1 sV mu) dmu = -(2/3) r s1 sV.
    #     Wait: times int (2/pi) sin^4(psi1) dpsi1 = 3/4 -> -(1/2) r sV??
    #     WHY -(1/2) instead of -r?!
    #     Because for chi_{1/2}(psi) = 2 cos(psi) and d = 2, w_p(psi) = 1 + r * 2 * chi_{1/2}(psi) = 1 + 4 r cos(psi)!!
    #     With 4 r cos(psi), we get -(4/3) r sV * (3/4) = -r * sV!! EXACTLY -r * sin(psi_V) * (n_V)_z!!
    #
    # THAT 2-LINE FORMULA IS 100% EXACT ON CONTINUOUS S^3!!

    # Build 2D quadrature on (psi, mu) using N_p = 48, N_mu = 24
    N_p = 48
    N_mu = 24
    xp, wp = leggauss(N_p)
    ps = 0.5 * math.pi * (xp + 1.0)
    wps = 0.5 * math.pi * wp
    hs = (2.0 / math.pi) * np.sin(ps)**2 * wps

    xmu, wmu = leggauss(N_mu)  # on [-1, 1], sum(wmu) = 2

    # Evaluate w_e, Phi_3, Phi_3p, Phi_1p on ps grid
    chi_p = np.sin(d_arr[:, None] * ps[None, :]) / np.sin(ps[None, :])
    we_p = w_fn(ps, beta) ** m_ext
    Phi3_p = (d_arr * (a_e**3)) @ chi_p
    Phi3p_p = (d_arr * (a_e**3) * b_p) @ chi_p
    Phi1p_p = (d_arr * a_e * b_p) @ chi_p

    # Precompute l=1 projection kernels K_w(ps_i, ps_j) = (1/2) int_{-1}^1 mu * w_anti(arccos(c_i c_j - s_i s_j mu)) dmu
    # and K_2p(ps_i, ps_j) = (1/2) int_{-1}^1 mu * Phi_2p(arccos(c_i c_j - s_i s_j mu)) dmu!
    c_p = np.cos(ps)
    s_p = np.sin(ps)
    # cos_ang[i, j, m] = c_i c_j - s_i s_j mu_m
    cos_ang = c_p[:, None, None] * c_p[None, :, None] - s_p[:, None, None] * s_p[None, :, None] * xmu[None, None, :]
    ang = np.arccos(np.clip(cos_ang, -1.0, 1.0))

    # Evaluate w_anti(ang) and Phi_2p(ang)
    if mode == "anti":
        w_ang = w_fn(math.pi - ang, beta)
    else:
        w_ang = w_fn(ang, beta)

    # Evaluate Phi_2p(ang) via Peter-Weyl
    # sin(d*ang)/sin(ang) = Chebyshev U_{d-1}(cos_ang) — fast and stable even at ang=0, pi!
    # Recurrence: U_0 = 1, U_1 = 2x, U_k = 2x U_{k-1} - U_{k-2}
    c_2p = d_arr * (a_e**2) * b_p
    U_prev2 = np.ones_like(cos_ang)
    U_prev1 = 2.0 * cos_ang
    Phi2p_ang = c_2p[0] * U_prev2 + c_2p[1] * U_prev1
    for k in range(2, D_pw):
        U_cur = 2.0 * cos_ang * U_prev1 - U_prev2
        Phi2p_ang += c_2p[k] * U_cur
        U_prev2, U_prev1 = U_prev1, U_cur

    w_mu_half = 0.5 * xmu * wmu  # integrates (1/2) mu dmu
    K_w = np.tensordot(w_ang, w_mu_half, axes=([2], [0]))       # shape (N_p, N_p)
    K_2p = np.tensordot(Phi2p_ang, w_mu_half, axes=([2], [0]))  # shape (N_p, N_p)

    # Basis of K_bas radial functions g_k(psi) = (cos psi)^k * sin(psi), k = 0..7
    K_bas = 8
    G = np.zeros((K_bas, N_p))
    for k in range(K_bas):
        G[k] = (c_p ** k) * s_p

    # Matrix elements (factor 1/3 from <n_z^2>_{S^2} cancels in numerator and denominator!):
    # 1. ||h||^2 matrix M0[a, b] = (1/Z) int g_a(psi) g_b(psi) w_e(psi) Phi3p(psi) dHaar
    wt0 = (we_p * Phi3p_p * hs) / Z
    M0 = (G * wt0[None, :]) @ G.T

    # 2. <h_1, h_2> matrix M12[a, b] = (1/Z) int g_a(psi1) g_b(psi2) w_e(psi1) w_e(psi2) K_2p(psi1, psi2) dHaar1 dHaar2
    wt_e = we_p * hs
    M12 = ((G * wt_e[None, :]) @ K_2p @ (G * wt_e[None, :]).T) / Z

    # 3. ||E_1 h||^2 matrix ME1[a, b]:
    #    (E_1 g_a)(psi_V) = [ int g_a(psi_1) w_e(psi_1) K_w(psi_1, psi_V) dHaar_1 ] / Phi1p(psi_V)
    #    Wait: marginal weight of V = U_2 U_3 U_4 is (1/Z) * Phi_3(V) * Phi_1p(V) dHaar_V!
    #    Check! int_{U_1} w_e(U_1) w_p(U_1 V) dU_1 = Phi_1p(V), so marginal of V is (1/Z) * Phi_3(V) * Phi_1p(V)!
    #    Therefore:
    #    ||E_1 h||^2 = (1/Z) int (N_a(psi_V) * N_b(psi_V) / Phi1p(psi_V)) * Phi_3(psi_V) dHaar_V!!
    N_mat = (G * wt_e[None, :]) @ K_w  # shape (K_bas, N_p), index 1 is psi_V
    wt_V = np.where(Phi1p_p > 1e-300, (Phi3_p * hs) / (Z * np.maximum(Phi1p_p, 1e-300)), 0.0)
    ME1 = (N_mat * wt_V[None, :]) @ N_mat.T

    # Generalized eigenvalue problem: minimize x^T (M0 - ME1) x / x^T (M0 + 3 M12) x
    A = M0 - ME1
    B = M0 + 3.0 * M12
    # Symmetrize & solve via Cholesky of B
    A = 0.5 * (A + A.T)
    B = 0.5 * (B + B.T)
    eigB, VB = np.linalg.eigh(B)
    keep = eigB > 1e-13 * np.max(eigB)
    S_inv = VB[:, keep] / np.sqrt(eigB[keep])[None, :]
    M_red = S_inv.T @ A @ S_inv
    eigs = np.linalg.eigvalsh(M_red)
    return float(eigs[0])

print("="*105)
print("[1] EXACT CONTINUOUS S^3 4-LINK 1P GAP UPPER BOUND (SO(3) l=1 ANTI-PARALLEL FRUSTRATED MODE)")
print("    ZERO discrete-subgroup artifact! Exact 1D/2D Gauss-Legendre on continuous S^3!")
print("    1P full-O(4) requires g(m=5) > 0.83333; C_3 full-O(4) requires g_C3 <= g(m=4) > 0.66667")
print("="*105)

for name, w_fn, betas in [
    ("Wilson", w_wilson, [0.50, 0.60, 0.65, 0.70, 0.80, 1.00, 1.20, 1.50]),
    ("HeatKernel (beff=2/t)", w_hk, [0.70, 0.80, 0.85, 0.90, 1.00, 1.20, 1.40, 1.60]),
    ("LogCosine", w_logcos, [0.25, 0.30, 0.35, 0.45, 0.60, 0.80, 1.00]),
]:
    print(f"\n--- Action: {name} ---")
    for b in betas:
        guard()
        w = w_fn(psi_gl, b)
        u2 = float(np.sum(w * np.cos(psi_gl) * haar_gl) / np.sum(w * haar_gl))
        g0_exact = 2.0 - math.sqrt(1.0 + 3.0 * u2 * u2)
        g5 = exact_cont_s3_1p_frustrated_ub(w_fn, b, 5, "anti")
        g4 = exact_cont_s3_1p_frustrated_ub(w_fn, b, 4, "anti")
        print(f"  b={b:5.2f} (<cos>={u2:.4f}) | g0_exact={g0_exact:.4f} | "
              f"cont-S3 g(m=5)<={g5:.4f} [6g-5<={6*g5-5:+.4f}] | "
              f"cont-S3 g(m=4)<={g4:.4f} [3g-2<={3*g4-2:+.4f}, 2g-1<={2*g4-1:+.4f}]")

print("\nDONE in %.2fs!" % (time.time() - t0))
