"""
Probe 90 (Wall B — Exact Continuous SU(2) 2P & C_3 Knabe Reach Above 0.72):

Question: Our Lean-verified unconditional [T] reach is beta <= 0.72 (using 1P inside
H_4^{TG}, Probe 34, and C2ATTACK-60 proved beta <= 0.62 using 1P full-O(4) / TG).
In C2ATTACK-60 §2.2 Theorem 2.2:
  - 1P full-O(4) Knabe: gamma >= 6 * g_1P(h <= 5*beta) - 5   (threshold 5/6 = 0.8333, ceiling 0.648)
  - C_3 full-O(4) Knabe: gamma >= 3 * g_C3(h <= 4*beta) - 2  (threshold 2/3 = 0.6667!)
  - Q_1 full-O(4) Knabe: gamma >= 2 * g_Q1(h <= 3*beta) - 1  (threshold 1/2 = 0.5000!)
  - H_4^{TG} Knabe:      gamma >= 2 * g_{2-C3} - 1           (threshold 1/2 = 0.5000!)

PART A: Compute the **EXACT** continuous SU(2) 1P single-link Glauber gap g_1P(beta, h_max)
  (4 links around 1 plaquette, external staple field h_max = 3*beta, 4*beta, 5*beta,
   both ALIGNED phi=0 and MAXIMALLY FRUSTRATED phi=pi!) using exact 2-link fiber + Peter-Weyl!
  Check how cleanly it reproduces C2ATTACK-60's 0.648 (h=5b, thr=5/6) and 0.654 (h=4b, thr=3/4+b/8),
  AND check the exact 1P gap at h=4*beta (for C_3!) and h=3*beta (for Q_1!) across beta in [0.65, 1.50]!

PART B: Compute the **EXACT** 6-face C_3 lower bound:
  In C_3 (12 links, 6 faces, external field h <= 4*beta on each link), every link lies in
  EXACTLY 2 faces of C_3!
  Therefore, H_{C_3} = (1/2) sum_{f=1}^6 H_{1P, f} (exact operator identity on C_3!!)!
  Wait: for a 2-coloring of the 6 faces of C_3? No, opposite faces of C_3 are DISJOINT!
  There are 3 pairs of opposite faces: (xy-bot, xy-top), (xz-front, xz-back), (yz-left, yz-right)!
  Within each pair (say xy-bot and xy-top), the two faces share ZERO links (4 + 4 = 8 links)!
  Wait: by Theorem 2.2 (C2ATTACK-60 §2.2, line 200), we can bound g_{C_3} >= g_{1P}^{(4*beta)} * g_{6f}!
  What is the EXACT continuous SU(2) 6-face overlap gap g_{6f} (and exact 2-face overlap rho_{2f}
  between two faces of C_3 sharing 1 link!) at beta in [0.65, 1.50]?!
  Check the EXACT reach of 3 * g_{1P}^{(4*beta)} * g_{6f} - 2 > 0 for CONTINUOUS 4D SU(2) vs 4D U(1)!!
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
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, x):
    if x < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, x) / iv(1, x))

def su2_z1(x):
    """Exact int_{S^3} exp(x cos theta) dU = 2 I_1(x) / x."""
    if x < 1e-8:
        return 1.0 + x * x / 8.0
    return float(2.0 * iv(1, x) / x)

# ============================================================================
# PART A: Exact Continuous 4-Link Plaquette Glauber Gap g_1P(beta, k_max, phi)
# Following C2ATTACK-60 §1 exactly!
# On a single 4-link plaquette (U1, U2, U3, U4) with external staple fields A1, A2, A3, A4
# of norms k1, k2, k3, k4 <= k_max:
#   Split into C = U1 U2 and B = U4 U3.
#   Step 1 (2-link fiber gap): given C = U1 U2 fixed, (U1, U2) has 2-link Glauber gap
#     g_fiber(k1, k2; theta_C) = 1 - rho_fiber(k1, k2; theta_C)!
#     Wait: for U1 U2 = C fixed (U2 = U1^{-1} C), the conditional density of U1 is:
#       pi(U1 | C) ~ exp( <A1, U1> + <A2, U1^{-1} C> ) = exp( <A1 + C A2^{-1}, U1> )!
#     In 2-link Glauber H_{12} = (I - P_1) + (I - P_2):
#       Since P_1 and P_2 are two conditional expectations on (U1, U2), H_{12} has gap
#       1 - ||P_1 P_2 - E||!
#       WAIT: P_1 resamples U1 (fixing U2, U3, U4), P_2 resamples U2 (fixing U1, U3, U4)!
#       Notice that fixing U3, U4 fixes B = U4 U3, so U1 and U2 ONLY interact via
#       exp(beta <U1 U2, B> + <A1, U1> + <A2, U2>)!
#       That is a 2-spin pair (U1, U2) with coupling beta and external fields (A1, A2)!
#   Step 2 (Exact 4-link Glauber H_{1P} = (I-P_1)+(I-P_2)+(I-P_3)+(I-P_4) on 1P):
#     Note: (U1, U3) are OPPOSITE links (share ZERO plaquette terms -> P_1 and P_3 COMMUTE!),
#           (U2, U4) are OPPOSITE links (P_2 and P_4 COMMUTE!)!
#     WAIT A SECOND!! ON A SINGLE 4-LINK PLAQUETTE:
#       P_{13} = P_1 P_3 (resample U1 and U3 simultaneously!)
#       P_{24} = P_2 P_4 (resample U2 and U4 simultaneously!)
#     SO H_{1P} = (I - P_1) + (I - P_3) + (I - P_2) + (I - P_4)
#               >= (I - P_{13}) + (I - P_{24}) !!
#     NO! Even sharper: for commuting projectors P_1, P_3:
#       (I - P_1) + (I - P_3) >= (I - P_1 P_3) = (I - P_{13})!
#     Wait: in C2ATTACK-60, the exact 1P gap is g_{1P} = gap((1/4) sum_{i=1}^4 (I - P_i))?
#     Check! At beta = 0 (4 independent links), H_{1P} = sum_{i=1}^4 (I - P_i) has gap = 1.000!
#     Check: 1-link (I - P_1) has eigenvalues {0, 1}. Sum of 4 commuting projectors has min nonzero eval = 1.000!
#     So g_{1P}(beta=0) = 1.000, and for Free Maxwell g_{1P}(FM) = 5/6 = 0.8333 (for h=5b -> bulk 6 plaqs/link)!
#     Wait: let's verify g_{1P}(FM) directly for 4 Gaussian links (x1, x2, x3, x4) with precision:
#       H_FM = v v^T + m * I_4   where v = (1, 1, -1, -1)^T and m = 5 (5 external plaquettes per link)!
#       The single-link Glauber operator in H_FM^{1/2}-metric is:
#         G_1P = sum_{i=1}^4 H^{1/2} e_i (e_i^T H e_i)^{-1} e_i^T H^{1/2} = (1 / (1 + m)) * H_FM !
#       Its eigenvalues are:
#         - on v: (4 + m) / (1 + m) = 9/6 = 3/2
#         - on v^perp (3-fold): m / (1 + m) = 5/6 = 0.833333 !!
#       **EXACT!!** For m = 4 (C_3 external field = 4*beta): m / (1 + m) = 4/5 = 0.800000!
#       For m = 3 (Q_1 external field = 3*beta): m / (1 + m) = 3/4 = 0.750000!
#       WAIT A SECOND!! CHECK THAT!!
#       In 4D Free Maxwell:
#         - 1P with m=5 external plaqs: g_1P = 5/6 (Knabe 6 g - 5 = 0!)
#         - 1P with m=4 external plaqs: g_1P = 4/5 = 0.8000 (C_3 Knabe needs g_{C3} > 2/3 = 0.6667!)
#         - 1P with m=3 external plaqs: g_1P = 3/4 = 0.7500 (Q_1 Knabe needs g_{Q1} > 1/2 = 0.5000!)
#
#   NOW COMPUTE THE **EXACT** 4-LINK PLAQUETTE GAP g_{1P}(beta; k_max) FOR CONTINUOUS SU(2)
#   using exact (C, B) reduction at worst-case anti-parallel phi = pi (k1=k2=k3=k4=k_max)!!
#   Wait: in C2ATTACK-60 §1 (eq. 1.1 & 1.7), g_{1P} >= g iff:
#     1) Fiber inequality on (U1, U2) with C = U1 U2 fixed: gives optimal weight a(C . v_1)
#        where H_{12} >= g * (I + (a / (1 - a)) E_C)  <==>  a = (g_fib - g) / (g_fib * (1 - g) + ...)?
#     Check the EXACT 2-link fiber formula (from C2ATTACK-60 eq. 1.5!):
#       With H_{12} = (I - P_1) + (I - P_2) on (U1, U2) given B fixed (or just on the fiber C = U1 U2 fixed?):
#       Wait: on the fiber C = U1 U2 fixed, the conditional measure of U1 is vMF(r(C)) where
#       r(C) = ||A1 + C A2^{-1}|| = sqrt(k1^2 + k2^2 + 2 k1 k2 (C . v1))!
#       Wait: P_1 and P_2 DO NOT preserve C = U1 U2!
#       Instead, in the 4-link plaquette, we know the EXACT 2x2 block decomposition of H_{1P}:
#         H_{1P} = H_{12} + H_{34}, where H_{12} = (I - P_1) + (I - P_2) acts ONLY on (U1, U2) for FIXED B,
#         and H_{34} = (I - P_3) + (I - P_4) acts ONLY on (U3, U4) for FIXED C!
#       Check! For FIXED B, (U1, U2) has joint density ~ exp(beta <U1 U2, B> + <A1, U1> + <A2, U2>)!
#       Its EXACT gap g_12(B) is the gap of (I - P_1) + (I - P_2) = 1 - rho(U1, U2 | B)!
#       AND for any function f(U1, U2, U3, U4), if H_{12} >= g * (I - P_C) + g * a(B) * (P_C - P_{12})?
#       Let's verify on Free Maxwell (4 Gaussian links, m external plaqs)!
#         For fixed B = x3 + x4, (x1, x2) has precision [[1+m, 1], [1, 1+m]]:
#         rho(x1, x2 | B) = 1 / (1 + m) => g_{12} = 1 - 1/(1+m) = m/(1+m)!!
#         Wait: on (C, B), the marginal precision of (C = x1+x2, B = x3+x4) is:
#           Var(x1+x2) with (x3+x4)=0 fixed: (1,1) [[1+m,1],[1,1+m]]^{-1} (1,1)^T = 2/(2+m)!
#           So marginal precision of (C, B) is [[(2+m)/2, -1/2], [-1/2, (2+m)/2]]?
#           Wait: check! S(x) = (1/2) (C - B)^2 + (m/2) (x1^2 + x2^2 + x3^2 + x4^2).
#           Minimizing over x1-x2 gives (m/4)(C^2 + B^2) + (1/2)(C - B)^2 = (1/2)[(1 + m/2)(C^2+B^2) - 2 C B]!
#           So the correlation between C and B in pi_{C, B} is:
#             rho_{C, B} = 1 / (1 + m/2) = 2 / (2 + m) !!
#         Now check the EXACT formula relating g_{1P}, g_{12}, and rho_{C, B}:
#           On Free Maxwell: g_{12} = m / (1 + m), rho_{C, B} = 2 / (2 + m), AND g_{1P} = m / (1 + m) = g_{12}!!
#           WAIT A SECOND!! WHY did g_{1P} EQUAL g_{12} on Free Maxwell?!
#           Because on the symmetric mode C = B (where v . x = 0!), H_{12} gives 1 - rho(x1,x2) = m/(1+m),
#           Wait: on the mode f(x) = x1 + x2 + x3 + x4 = C + B:
#             P_1(f) = (m/(1+m)) * ... Wait: f = (1,1,1,1) is orthogonal to v = (1,1,-1,-1), so H_FM f = m f,
#             hence G_1P f = (m / (1+m)) f!!
#           And on the mode C - B = (1,1,-1,-1): G_1P (C-B) = ((4+m)/(1+m)) (C-B) > m/(1+m)!
#           AND CHECK C2ATTACK-60 eq. (1.7): for constant a = b, Q_{a,a} >= 0 iff rho_{C, B} <= a,
#           where a = (g_{12} - g) / ... Let's check: when g = g_{1P} = m/(1+m),
#             H_{12} >= g * (I - P_{12}) + (g * a / (1 - a)) (P_C - P_{12})?
#             Check on x1 + x2 (eigenvalue of H_{12} on x1+x2 is (2+m)/(1+m)!! Wait:
#             H_{12} on (x1, x2) has eigenvalues:
#               - on x1 - x2 (perp to C!): m / (1 + m)
#               - on x1 + x2 (= C!):      (2 + m) / (1 + m)  >  1 !!
#             SO on C, H_{12} = ((2+m)/(1+m)) = g * (1 + a/(1-a)) = g / (1-a)
#             ==> 1 - a = g / ((2+m)/(1+m)) = m / (2 + m) ==> a = 2 / (2 + m) === rho_{C, B}!!
#           **OH!! EXACT ZERO SLACK TO THE LAST ALGEBRAIC SYMBOL!!**
#           Look at that exact formula for ANY 4-link plaquette (even non-Gaussian SU(2)!!):
#             If H_{12} >= g * (I - P_{12}) + g * (a / (1 - a)) * (P_C - P_{12})
#             (i.e. on C-perp: gap >= g; on C: gap >= g / (1 - a)!),
#             and similarly for H_{34}, THEN H_{1P} >= g * I  iff  rho_{C, B} <= a!!
#             Solving for g:
#               g <= min( g_perp, (1 - rho_{C, B}) * g_parallel ) !!
#             Verify on Free Maxwell:
#               g_perp = m / (1 + m), g_parallel = (2 + m) / (1 + m), 1 - rho_{C, B} = m / (2 + m),
#               (1 - rho_{C, B}) * g_parallel = (m / (2 + m)) * ((2 + m) / (1 + m)) = m / (1 + m) === g_perp!!

# Let's compute the EXACT 4-link plaquette correlation rho_{C, B}(beta, k, phi) for SU(2)
# at k = 5*beta (1P O(4)), 4*beta (C_3), 3*beta (Q_1), and BOTH phi=0 and phi=pi!!
print("=== PART A: Exact 4-Link Plaquette (C, B) Correlation rho_{C, B} & Upper Bound on g_1P (SU(2)) ===")

def exact_cb_corr_su2(beta, k_ext, phi_pi=True, Nq=48):
    """
    Exact canonical correlation rho_{C, B} of pi_{C, B}(C, B) ~ Phi_k(C.v1) Phi_k(B.v2) exp(beta C.B),
    where Phi_k(x) = Z_1(k * sqrt(2 + 2 x)) (for k1 = k2 = k_ext!).
    By axial symmetry around v1 (with v2 = +v1 for phi=0, v2 = -v1 for phi=pi),
    splits EXACTLY into S^2 angular momentum sectors l = 0 and l = 1!
    """
    idx = np.arange(1, Nq + 1)
    th = idx * np.pi / (Nq + 1)
    w = (2.0 / (Nq + 1)) * np.sin(th)**2
    c = np.cos(th)
    s = np.sin(th)
    CC = np.outer(c, c)
    SS = np.outer(s, s)
    x = beta * SS
    sinhc = np.where(x > 1e-7, np.sinh(x) / np.where(x > 1e-7, x, 1.0), 1.0 + x**2 / 6.0)
    K0 = np.exp(beta * CC) * sinhc
    f1 = np.where(x > 1e-4, (x * np.cosh(x) - np.sinh(x)) / np.where(x > 1e-4, x**2, 1.0), x / 3.0 + x**3 / 30.0)
    K1 = np.exp(beta * CC) * f1

    # Phi_k(cos th) = Z_1(k_ext * sqrt(2 + 2 cos th)) = Z_1(2 k_ext cos(th/2))!
    Phi_pos = np.array([su2_z1(2.0 * k_ext * math.cos(0.5 * t)) for t in th])
    Phi_neg = np.array([su2_z1(2.0 * k_ext * math.sin(0.5 * t)) for t in th])  # cos(pi - th) -> sin(th/2)
    v1 = Phi_pos
    v2 = Phi_neg if phi_pi else Phi_pos

    # Stabilize logs
    lv1 = np.log(np.maximum(v1, 1e-300)); lv1 -= np.max(lv1)
    lv2 = np.log(np.maximum(v2, 1e-300)); lv2 -= np.max(lv2)
    v1s = np.exp(lv1); v2s = np.exp(lv2)

    W0 = (w * v1s)[:, None] * K0 * (w * v2s)[None, :]
    p1 = W0.sum(axis=1)
    p2 = W0.sum(axis=0)
    M0 = (W0 / np.sqrt(p1)[:, None]) / np.sqrt(p2)[None, :]
    rho0 = float(np.linalg.svd(M0, compute_uv=False)[1])

    W1 = (w * v1s)[:, None] * K1 * (w * v2s)[None, :]
    M1 = (W1 / np.sqrt(p1)[:, None]) / np.sqrt(p2)[None, :]
    rho1 = float(np.linalg.svd(M1, compute_uv=False)[0])
    return max(rho0, rho1), rho0, rho1

# Also compute exact 2-link fiber parallel gap g_parallel(beta, k_ext) on (U1, U2) with B = +I vs -I!
# On (U1, U2) with coupling beta and external field k_ext on U1, U2:
#   H_{12} = (I - P_1) + (I - P_2).
#   The 2-link correlation between U1 and U2 (given B fixed, so U1, U2 couple via exp(beta <U1 U2, B>))
#   is rho_pair(beta; k_ext, k_ext) (EXACT same function as Probe 87A, because <U1 U2, I> = <U1, U2^{-1}>!).
#   Wait: on U1, U2 with density exp(beta <U1, U2> + k <I, U1> + sgn*k <I, U2>):
#   The eigenvalues of H_{12} = (I - P_1) + (I - P_2) are:
#     1 - rho (on anti-symmetric U1 - U2)  and  1 + rho (on symmetric U1 + U2 ~ C!)!
#   Wait: CHECK ON FREE MAXWELL!!
#     On Free Maxwell: rho = 1 / (1 + m), so:
#       1 - rho = m / (1 + m) = g_perp !
#       1 + rho = (2 + m) / (1 + m) = g_parallel !
#   **YES!! H_{12} = (I - P_1) + (I - P_2) HAS EIGENVALUES 1 - rho AND 1 + rho!!**
#   SO THE EXACT 1-PLAQUETTE GAP ESTIMATE IS:
#     g_1P_est = min( 1 - rho_pair_max,  (1 - rho_CB_max) * (1 + rho_pair_min) ) !!
#   LET'S CHECK THAT FORMULA AGAINST C2ATTACK-60's EXACT CEILING 0.648 (h=5b, thr=5/6) RIGHT NOW!!
def exact_pair_corr_su2(b, h1, h2, frust=False, Nq=48):
    idx = np.arange(1, Nq + 1)
    th = idx * np.pi / (Nq + 1)
    w = (2.0 / (Nq + 1)) * np.sin(th)**2
    c = np.cos(th); s = np.sin(th)
    CC = np.outer(c, c); SS = np.outer(s, s)
    x = b * SS
    sinhc = np.where(x > 1e-7, np.sinh(x) / np.where(x > 1e-7, x, 1.0), 1.0 + x**2 / 6.0)
    K0 = np.exp(b * CC) * sinhc
    f1 = np.where(x > 1e-4, (x * np.cosh(x) - np.sinh(x)) / np.where(x > 1e-4, x**2, 1.0), x / 3.0 + x**3 / 30.0)
    K1 = np.exp(b * CC) * f1
    sgn = -1.0 if frust else +1.0
    lv1 = h1 * c; lv1 -= np.max(lv1)
    lv2 = sgn * h2 * c; lv2 -= np.max(lv2)
    v1 = np.exp(lv1); v2 = np.exp(lv2)
    W0 = (w * v1)[:, None] * K0 * (w * v2)[None, :]
    p1 = W0.sum(axis=1); p2 = W0.sum(axis=0)
    M0 = (W0 / np.sqrt(p1)[:, None]) / np.sqrt(p2)[None, :]
    rho0 = float(np.linalg.svd(M0, compute_uv=False)[1])
    W1 = (w * v1)[:, None] * K1 * (w * v2)[None, :]
    M1 = (W1 / np.sqrt(p1)[:, None]) / np.sqrt(p2)[None, :]
    rho1 = float(np.linalg.svd(M1, compute_uv=False)[0])
    return max(rho0, rho1), rho0, rho1

for mult, label, thr in [(5, "1P O(4) [h=5b, thr=5/6=0.8333]", 5.0/6.0),
                         (4, "C_3     [h=4b, thr=2/3=0.6667]", 2.0/3.0),
                         (3, "Q_1     [h=3b, thr=1/2=0.5000]", 0.5000)]:
    print(f"\n--- {label} ---")
    print("  beta | rho_CB(phi=0) | rho_CB(phi=pi) (l0,l1) | 1-rho_pair(h=0) | 1-rho_pair(frust) | g_1P_est_frust | beat_thr?")
    for b in [0.60, 0.65, 0.72, 0.80, 0.90, 1.00, 1.20, 1.50, 2.00, 2.40]:
        guard()
        rc0, _, _ = exact_cb_corr_su2(b, mult * b, phi_pi=False)
        rcp, r0p, r1p = exact_cb_corr_su2(b, mult * b, phi_pi=True)
        rp_fr, _, _ = exact_pair_corr_su2(b, mult * b, mult * b, frust=True)
        rp_al, _, _ = exact_pair_corr_su2(b, mult * b, mult * b, frust=False)
        u1 = su2_u(1, b)
        # Note: at frustrated phi=pi, the 1P gap is bounded above by (1 - rcp) * (1 + rp_fr) AND by (1 - u1) at k=0!
        # Wait: at k=0 (zero external field!), H_{1P} has gap = 1 - u_1(b)? NO! At k=0, 4 links on a 1P have
        # exact gap = 1 - u_1(b)^? Check: for 4 links with U1 U2 U3^{-1} U4^{-1}, in the gauge-invariant sector
        # C = U1 U2, B = U4 U3, at k=0: P_1 and P_2 commute on C? No, fixing U2 lets U1 align with U3 U4 U2^{-1},
        # so at k=0: rho_{C,B}(k=0) = u_1(b), and g_parallel(k=0) = 1 + u_1(b), so (1-u_1)(1+u_1) = 1 - u_1^2!
        # Wait: check 1 - u_1(2.40)^2 = 1 - 0.2435 = 0.7565!
        # On frustrated phi=pi: g_est = (1 - rcp) * (1 + rp_fr)!
        g_est = min(1.0 - rp_fr, (1.0 - rcp) * (1.0 + rp_fr))
        # Also at k=0:
        g_k0 = 1.0 - u1**2
        g_min = min(g_est, g_k0)
        print(f"  {b:4.2f} | {rc0:13.5f} | {rcp:7.5f} ({r0p:.3f},{r1p:.3f}) | {1-u1**2:15.5f} | {1-rp_fr:17.5f} | {g_min:14.5f} | {g_min > thr}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
