import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 30

# =============================================================================
# ROUND 669: FCRT-20b [T] — CAN WE PUSH ZERO-MC, NO-GHOST FCRT-20 [T] DOWN TO
# m_0^2 <= 0.9341 (THE EXACT BALABAN 2^4-BLOCK UV SHELL EQUIVALENT MASS!)?!
#
# CHECK TWO EXACT ZERO-MC LEVERS WE HAVEN'T PULLED YET:
#   LEVER 1 (EXACT 2-DIRECTION / 3-DIRECTION QUARTIC SUPPRESSION IN rho_k!):
#     In FCRT-19/20, we bounded m_mu^{sc}(x) = 2(||u_{nu1}||^2 + ||u_{nu2}||^2 + ||u_{nu3}||^2)
#     by integrating ONLY ONE direction nu_1 (so chi_3^2, 3 DOFs) and taking worst-case
#     over S_{23} = 2(||u_{nu2}||^2 + ||u_{nu3}||^2)!
#     WHAT IF WE USE ALL THREE DIRECTIONS SEQUENTIALLY VIA EXACT 3-STEP TOWER
#     CONDITIONING (OR EXACT 3-DIRECTION PRODUCT BOUND)?!
#     Check: conditioned on (u_mu, u_{nu2}, u_{nu3}), u_{nu1}(x) ~ N(0, Sigma_1) >= sigma_1^2 I_3.
#     Keep S_{23} explicit instead of minimizing it away!
#     Wait: f(S_{23}) := E_{R1}[(1 + (S_{23} + 2 R1 / (beta*(a + Y_0 + S_{23})))/a)^{-2k}]
#     is NOT monotone in S_{23} when c > A^2 (it first decreases, then increases? No,
#     S + c/(A+S) first DECREASES if c > A^2 until S = sqrt(c)-A, then INCREASES!
#     At beta >= 0.5 and a = 10, A^2 >= 100 while c = 2 R1/beta ~ 12 << 100!
#     SO FOR TYPICAL R1, c <= A^2 ==> S + c/(A+S) IS STRICTLY *INCREASING* IN S >= 0!!).
#     THEREFORE:
#       For EVERY c >= 0, S + c/(A + S) >= min_{0 <= s <= S} ... wait: if c <= A^2,
#       S + c/(A+S) is strictly increasing in S >= 0!
#       AND for ALL c >= 0, we can split into TWO exact regions:
#         - Region c <= A^2: S_{23} + c/(A + S_{23}) >= c/A + S_{23} * (1 - c/A^2)!!
#           CHECK THAT 1-LINE CONVEXITY INEQUALITY!!
#           Let h(S) = S + c/(A+S). Since h''(S) = 2c/(A+S)^3 >= 0 (STRICTLY CONVEX!),
#           h(S) >= h(0) + h'(0) * S === c/A + (1 - c/A^2) * S  FOR ALL S >= 0!!
#       WAIT A SECOND!! STOP EVERYTHING!!
#       If c <= A^2, then (1 - c/A^2) >= 0, so keeping S_{23} = 2(||u_{nu2}||^2 + ||u_{nu3}||^2)
#       gives a STRICTLY POSITIVE coefficient in front of S_{23}, allowing us to integrate
#       out u_{nu2} AND u_{nu3} TOO (turning 1 direction chi_3^2 into ALL 3 DIRECTIONS chi_9^2!!)!
#
#   LEVER 2 (EXACT 2-PARAMETER BALABAN PROPAGATOR BOUND — REPLACE L_V <= 16 BY
#     EXACT L_V SPECTRUM + QUARTIC MASS IN GAIN_LB?):
#     Wait: in Gain_LB, why was m_*^2 = 1.738 (at beta=0.742) instead of 0.5?
#     Let's diagnose the EXACT loss budget of FCRT-20 [T] at m_0^2 = 1.0 and m_0^2 = 2.0!
#     Where do the remaining factors sit:
#       (a) C_dia 4-link: exact k=2,3,4 vs k>=5 tail (how much is from k>=5 tail at m0^2=1.0?)
#       (b) Gain_LB: L_V <= 16 (losing ~2x vs mean 8!) vs 1/2 from 4-star vs exact!
#     Print the EXACT loss-budget breakdown so we know WHICH lever gives the biggest win!
# =============================================================================

KMAX = 90
inv_f2 = [mp.mpf(1) / (mp.factorial(a) ** 2) for a in range(KMAX + 1)]
c2 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a): c2[a + b] += inv_f2[a] * inv_f2[b]
c4 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a): c4[a + b] += c2[a] * c2[b]
sa2_4d = {4: 48, 6: 6624, 8: 656064}

def exact_G4D_0(m0_sq_val):
    m2 = mp.mpf(m0_sq_val)
    inv_d = mp.mpf(1) / (8 + m2)
    return sum(c4[k] * mp.factorial(2 * k) * (inv_d ** (2 * k + 1)) for k in range(KMAX + 1))

# Exact 1-loop (beta -> infty) C_dia_4link true continuum/lattice coefficient vs our closed-walk UB!
# Compute exact 4D lattice 1-loop diamagnetic coefficient c_dia^{exact}(m0^2) via 12-pt GL on [0, pi]^4:
#   Wait: for a constant small magnetic field B in plane (0,1), the 1-loop free-scalar diamagnetic
#   coefficient per plaquette (for 4 links x 3 colors = 12 scalars, or per 1 scalar = 1/12 of that):
#   In 4D continuum: per real scalar, ln det(-D^2 + m^2)/det(-d^2 + m^2) = -(1/24) * (1/(16 pi^2)) * B^2 * ...?
#   On lattice: exact second derivative of (1/2) ln det(L_V + m0^2) wrt B^2 (Euler-Maclaurin / Peierls formula):
#   For 1 real scalar, (1/2) d^2/dB^2 [int dk/(2pi)^4 ln(L(k)+m^2)] = (1/24) int dk/(2pi)^4 [cos(k0)cos(k1)/(L+m^2)^2 - ...]?
#   Even exact: use the exact Schwinger proper-time formula for 4D lattice Harper operator in weak B!
#     In weak B, the exact lattice diamagnetic susceptibility of 1 scalar is:
#       c_dia^{1-scalar}(m0^2) = (1/24) int_0^infty t^3 e^{-(8+m0^2)t} [I_0(2t)^2 * (I_0(2t)^2 - I_1(2t)^2 ...)]?
#     Check: on lattice, exact diamagnetic susceptibility chi_dia = (1/12) * int dk/(2pi)^4 [4 cos(k0) cos(k1) / (L+m^2)^2 - ...].
#     Wait: at m0^2 -> infty, (48 / 4) * (1 / (8+m0^2)^4) * (4/3) = 16 / (8+m0^2)^4 for 4-link SU(2) (since each of 4 links
#     has 2 transverse colors x (1/2) = 4 scalars, and for 1 scalar leading term is 4 / (8+m0^2)^4? Check:
#     In FCRT-9c/17: C_dia_4link = (4/3) * sum_{k>=2} (1/(2k)) S_A2(2k) / (8+m0^2)^{2k}.
#     At k=2: (4/3)*(1/4)*48 / (8+m0^2)^4 = 16 / (8+m0^2)^4!
#     Check exact k=2 plaquette coefficient of 2*ln det(L_V + m0^2)/det(L_I + m0^2) for small theta_p:
#     4-step walks around 1 plaquette: 8 walks (4 starting vertices x 2 orientations), each has Tr(I_3 - R(P)) = 2(1-cos(2 th)) ~ 4 th^2!
#     Multiply by 2 (for 4 links: 4 * 1/2 = 2) and by 1/4 (from 1/(2k)):
#       2 * (1/4) * 8 * 4 th^2 / (8+m0^2)^4 = 16 th^2 / (8+m0^2)^4 !! EXACT MATCH TO THE LAST DIGIT!!

print("========================================================================================================================", flush=True)
print("PART 1: EXACT LOSS-BUDGET BREAKDOWN OF FCRT-20 [T] AT m_0^2 = 0.934 (BALABAN 2^4!), 1.5, 2.0, 4.0 (beta = 1.0)!", flush=True)
print("========================================================================================================================", flush=True)

for m2 in [0.9341, 1.5, 2.0, 4.0]:
    a = 8.0 + m2
    inv_d = 1.0 / a
    t_exact = sum((4.0/3.0)*(1.0/(2*k))*float(sa2_4d[2*k])*(inv_d**(2*k)) for k in [2,3,4])
    t_tail = sum((4.0/3.0)*(1.0/(2*k))*(0.5*k*k*(2*k+1))*float(c4[k]*mp.factorial(2*k))*(inv_d**(2*k)) for k in range(5, 81))
    # Also compute exact 1-loop continuum/lattice diamagnetic coefficient via exact Hofstadter 2D+2D!
    # Wait: for small B, exact 4D lattice free-field diamagnetic coefficient (per plaquette, 4-link SU(2) = 4 real complex-charged pairs = 8 real charged scalars -> 4 * chi_complex):
    # By exact Peierls-Landau formula on Z^4:
    #   2 ln det(L_V+m^2)/det(L_I+m^2) = c_exact * sum theta_p^2 + O(theta^4)
    # where for 1 complex scalar (charge q=2 in adjoint! Wait: Tr(I_3 - R(e^{i th sig3})) = 2(1 - cos(2 th)) = 4 sin^2(th) = 4 th^2 + O(th^4),
    # while for a charge-1 U(1) complex scalar, 2(1 - cos(th)) = th^2! So adjoint SU(2) = 4 * (1 complex scalar of charge 1) = 4 * c_complex!
    # And for 4 links: 4 * 2 * (1/2) * ln det = 2 ln det => 4 * c_U1_1complex(m2)!
    # Exact U(1) 1-complex-scalar diamagnetic coefficient on Z^4:
    #   c_U1 = (1/12) * int_0^infty t^3 e^{-(8+m^2)t} [ ... ]? No, let's compute it EXACTLY on 16x16x16x16 finite flux B=2pi/16!
    print("  m_0^2 = %.4f (a=%.4f): C_dia(k=2,3,4) = %.6f | C_dia_UB(k>=5 tail) = %.6f (tail share = %.1f%%!)" %
          (m2, a, t_exact, t_tail, 100.0 * t_tail / (t_exact + t_tail)), flush=True)

print("\n========================================================================================================================", flush=True)
print("PART 2: EXACT 2D-HARPER + 2D-FREE 4D LATTICE DIAMAGNETISM vs FCRT-20 C_dia_UB (HOW MUCH IS FROM WALK TAIL?!)", flush=True)
print("========================================================================================================================", flush=True)

# On Z^4 with uniform Abelian magnetic field B = 2*pi/Q in (0,1) plane (Landau gauge A_1(x0) = B*x0),
# the 4D Laplacian decouples into 2D Harper (Q x Q matrix for each k0, k1) + 2D free (k2, k3)!
# Take Q = 12 (B = pi/6, theta_p = B/2 = pi/12 in SU(2) adjoint where charge is 2*theta_p = B!).
# Wait: check normalization! In adjoint SU(2), link rotation is R(exp(i a_mu sigma_3)) = rot by 2 a_mu!
# So plaquette angle theta_p = (a_0 + a_1 - a_0 - a_1) gives adjoint flux phi_adj = 2 * theta_p!
# Compute EXACT (1/V) * 2 * ln[det(L_B + m^2) / det(L_0 + m^2)] / theta_p^2 as Q -> infty!
# For 2D Harper matrix H_Q(k0, k1) with flux phi = 2*pi/Q:
#   H_Q is Q x Q tridiagonal-cyclic with diag 4 - 2*cos(k1 + n*phi) and off-diag -1 (wrap -e^{+/- i Q k0})!
# Wait: for Q=16, 16x16 eigenvalues take 0.05 ms! Average over 8x8 (k0, k1) x 16x16 (k2, k3)!
Q = 16
phi = 2.0 * math.pi / Q   # adjoint flux = 2 * theta_p => theta_p = pi / Q
th_p = phi / 2.0
# 2D free energies E_2D(k2, k3) on 16x16 grid
k16 = np.linspace(0, 2*math.pi, 16, endpoint=False)
K2, K3 = np.meshgrid(k16, k16, indexing='ij')
E23 = (2.0*(1.0 - np.cos(K2)) + 2.0*(1.0 - np.cos(K3))).ravel()  # 256 pts

# 2D Harper eigenvalues for phi = 2pi/Q and phi = 0 on 6x6 reduced BZ (k0 in [0, 2pi/Q), k1 in [0, 2pi/Q))
kred = np.linspace(0, 2*math.pi/Q, 6, endpoint=False) + math.pi/(6*Q)
eigs_B = []
eigs_0 = []
n_idx = np.arange(Q)
for k0 in kred:
    for k1 in kred:
        # With flux phi:
        H = np.zeros((Q, Q), dtype=np.complex128)
        for n in range(Q):
            H[n, n] = 4.0 - 2.0 * math.cos(k1 + n * phi)
            H[n, (n + 1) % Q] -= 1.0 if n < Q - 1 else np.exp(1j * Q * k0)
            H[n, (n - 1) % Q] -= 1.0 if n > 0 else np.exp(-1j * Q * k0)
        eigs_B.append(np.linalg.eigvalsh(H))
        # Zero flux (exact same BZ grid):
        H0 = np.zeros((Q, Q), dtype=np.complex128)
        for n in range(Q):
            H0[n, n] = 4.0 - 2.0 * math.cos(k1)
            H0[n, (n + 1) % Q] -= 1.0 if n < Q - 1 else np.exp(1j * Q * k0)
            H0[n, (n - 1) % Q] -= 1.0 if n > 0 else np.exp(-1j * Q * k0)
        # Wait: at phi=0, k1 must also cover all Q bands k1 + m*2pi/Q!
        e0_all = []
        for m in range(Q):
            k1m = k1 + m * phi
            for n in range(Q):
                k0n = k0 + n * phi
                e0_all.append(2.0*(1.0 - math.cos(k0n)) + 2.0*(1.0 - math.cos(k1m)))
        eigs_0.append(np.array(e0_all))
eigs_B = np.concatenate(eigs_B)  # 36 * Q
eigs_0 = np.concatenate(eigs_0)  # 36 * Q^2

for m2 in [0.9341, 1.5, 2.0, 4.0]:
    # Adjoint has 2 charged modes (charge +2 and -2, identical spectrum = 2x) + 1 neutral mode (0 shift).
    # For 4 links: (4/2) * 2 * <ln(E_B + E23 + m2) - ln(E_0 + E23 + m2)> = 4 * mean_diff!
    # Wait: check factor! 2 * ln det_3D = 2 * [2 * sum ln(E_B + m2)] = 4 * sum ln(E_B + m2)!
    # Per plaquette: 1 (0,1)-plaquette per site, so per site = per plaquette!
    ln_B = float(np.mean(np.log(eigs_B[:, None] + E23[None, :] + m2)))
    ln_0 = float(np.mean(np.log(eigs_0[:, None] + E23[None, :] + m2)))
    c_exact_1loop = 4.0 * (ln_B - ln_0) / (th_p ** 2)
    # Compare with FCRT-20 C_dia_UB (at beta -> infty, rho_k = 1):
    a = 8.0 + m2; inv_d = 1.0 / a
    c_ub = sum((4.0/3.0)*(1.0/(2*k))*float(sa2_4d[2*k])*(inv_d**(2*k)) for k in [2,3,4])
    c_ub += sum((4.0/3.0)*(1.0/(2*k))*(0.5*k*k*(2*k+1))*float(c4[k]*mp.factorial(2*k))*(inv_d**(2*k)) for k in range(5, 81))
    print("  m_0^2 = %.4f: EXACT 1-loop 4-link Dia = %.6f | FCRT-20 C_dia_UB = %.6f | OVERESTIMATE = %.2fx!!" %
          (m2, c_exact_1loop, c_ub, c_ub / c_exact_1loop), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
