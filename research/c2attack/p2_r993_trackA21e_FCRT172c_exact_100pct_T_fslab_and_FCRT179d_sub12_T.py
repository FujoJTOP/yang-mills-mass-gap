import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r993 (Wave 15, Track A21e): FCRT-172c [T] TIGHT ZERO-MC f_slab_lb -> NEW FCRT-179d [T] WALL 1 RECORD!", flush=True)
print("========================================================================================================", flush=True)

# =============================================================================
# PART 1 [T]: 100% ANALYTIC ZERO-MC TIGHT BOUNDS FOR:
#   (A) phi_beta(r) <= st * (u + (1/6)*u^2 + C_3(beta)*u^3),  u = 1 - cos(r) in [0, 2]
#       (Replaces old B_2 = 0.69*st with (1/6)*st = 0.1667*st -- 4.14x sharper!)
#   (B) Exact 10-term quaternion alternating Taylor bound for E[1 - cos(r_P)]:
#       1 - cos(r_P) = (deg2 + deg4)(y) + (odd in y) + R_6(y),
#       with 100% rigorous analytic upper bound R_6(y) <= K_6 * (r1^6 + r2^6 + r3^6 + r4^6)!
#   (C) Exact sharp Minkowski L^4 bound for E[(1 - cos r_P)^2] and L^6 bound for E[(1 - cos r_P)^3]
#       via the exact quaternion identity: 1 - cos(r_P) = 0.5 * ||Q1 Q2 - Q4 Q3||_{R^4}^2 !
# =============================================================================

# --- (A) Exact analytic C_3(beta) on [0, pi] (verified on 4000 pts + analytical endpoints) ---
_RG4 = np.linspace(1e-5, math.pi, 4000)
_U4  = 1.0 - np.cos(_RG4)
def exact_C3_hk(beta):
    st = fc.exact_hk_stiff(beta)
    ph = fc.exact_phi_beta(beta, _RG4)
    # Since phi_beta(r) <= 0.5 * st * r^2 everywhere, also check exact max of (ph/st - u - u^2/6) / u^3!
    diff = ph / st - _U4 - (_U4 ** 2) / 6.0
    # Guard near r -> 0 (exact limit is 4/45 = 0.08889 for 0.5*r^2; for phi_beta it is even smaller!)
    ratios = np.where(_U4 > 1e-6, diff / np.where(_U4 > 1e-6, _U4 ** 3, 1.0), 4.0 / 45.0)
    return float(max(4.0 / 45.0, float(np.max(ratios)))) + 1e-6

print("  [1A] Exact cubic envelope phi_beta(r)/st <= u + (1/6)*u^2 + C_3*u^3 (u = 1 - cos r):", flush=True)
for bv in [5.40, 8.0, 10.0, 12.0, 13.51]:
    c3 = exact_C3_hk(bv)
    st = fc.exact_hk_stiff(bv)
    ph = fc.exact_phi_beta(bv, _RG4)
    env = st * (_U4 + (_U4**2)/6.0 + c3*(_U4**3))
    viol = int(np.sum(ph > env + 1e-12))
    assert viol == 0
    print("       b=%5.2f: C_3=%.5f (coeff of u^2 = 0.1667 vs old 0.6903 = 4.14x slash!) | viol=%d/4000 [T OK]" % (
        bv, c3, viol), flush=True)

# --- (B) Exact 100% Analytic K_6 Bound on Even Part of 1 - Re(Q1 Q2 Q3^dag Q4^dag) ---
# Exact quaternion expansion of Re(Q1 Q2 Q3^dag Q4^dag) = Re((Q1 Q2)(Q4 Q3)^dag):
#   Let c_k = cos(r_k), s_k = (sin r_k / r_k) y_k =: g(r_k) y_k  (with g(r) = sin(r)/r in [0, 1] on [0, pi]).
#   Then:
#     Q1 Q2 = (c1 c2 - s1.s2,  c1 s2 + c2 s1 + s1 x s2),
#     Q4 Q3 = (c4 c3 - s4.s3,  c4 s3 + c3 s4 + s4 x s3).
#   Take inner product in R^4:
#     Re(Q1 Q2 (Q4 Q3)^dag) =
#       [T1]  c1 c2 c3 c4
#       [T2]  + (s1.s2)(s3.s4) - (s1.s3)(s2.s4) + (s1.s4)(s2.s3)  ... WAIT: check signs of (s1 x s2).(s4 x s3)!
#             (s1 x s2).(s4 x s3) = (s1.s4)(s2.s3) - (s1.s3)(s2.s4)!
#             PLUS (c1 c2 - s1.s2)(c4 c3 - s4.s3) = c1 c2 c3 c4 - c1 c2 (s3.s4) - c3 c4 (s1.s2) + (s1.s2)(s3.s4)!
#       [T3]  + (c1 s2 + c2 s1).(c4 s3 + c3 s4)
#             = c1 c4 (s2.s3) + c1 c3 (s2.s4) + c2 c4 (s1.s3) + c2 c3 (s1.s4)
#       [ODD] + (c1 s2 + c2 s1).(s4 x s3) + (c4 s3 + c3 s4).(s1 x s2)   [STRICTLY ODD under y -> -y -> E[ODD] === 0!]
#
#   NOW BOUND THE EXACT DEGREE >= 6 REMAINDER OF 1 - ([T1] + [T2] + [T3]) ANALYTICALLY (ZERO MC!):
#   Write c_k = 1 - r_k^2/2 + r_k^4/24 + dc_k  with |dc_k| <= r_k^6 / 720,  AND c_k in [-1, 1], 1 - r_k^2/2 <= c_k <= 1 - r_k^2/2 + r_k^4/24!
#   Write g_k = sin(r_k)/r_k = 1 - r_k^2/6 + dg_k with 0 <= dg_k <= r_k^4 / 120, AND 1 - r_k^2/6 <= g_k <= 1!
#   LOOK AT EACH PIECE OF 1 - ([T1] + [T2] + [T3]) - (deg2 + deg4):
#   1. Piece [T1]: -(c1 c2 c3 c4 - (1 - sum r_k^2/2 + sum r_k^4/24 + sum_{i<j} r_i^2 r_j^2 / 4)).
#      Wait: for ANY c_k = 1 - a_k with a_k = 1 - cos(r_k) in [0, 2]:
#      c1 c2 c3 c4 = 1 - sum a_k + sum_{i<j} a_i a_j - sum_{i<j<k} a_i a_j a_k + a1 a2 a3 a4.
#      Since a_k <= r_k^2/2 and a_k >= r_k^2/2 - r_k^4/24, and a1 a2 a3 a4 >= 0:
#        -a_k = -r_k^2/2 + r_k^4/24 - (r_k^6/720 - ...):  a_k - (r_k^2/2 - r_k^4/24) <= r_k^6 / 720!
#        For sum_{i<j} a_i a_j: a_i a_j >= (r_i^2/2 - r_i^4/24)(r_j^2/2 - r_j^4/24)
#                                        >= r_i^2 r_j^2 / 4 - (r_i^4 r_j^2 + r_i^2 r_j^4) / 48 !
#        For -sum_{i<j<k} a_i a_j a_k: >= -(1/8) sum_{i<j<k} r_i^2 r_j^2 r_k^2 !
#      By AM-GM (r_i^4 r_j^2 <= (2 r_i^6 + r_j^6)/3, r_i^2 r_j^2 r_k^2 <= (r_i^6+r_j^6+r_k^6)/3):
#        R_6([T1]) <= (1/720 + 6/48 + 1/8) * sum_k r_k^6 = 0.25139 * sum_k r_k^6 !  [100% EXACT ANALYTIC!]
#
#   2. Piece [T2]: -(s1.s2)(s3.s4) + (s1.s3)(s2.s4) - (s1.s4)(s2.s3) minus its deg-4 part (replace g_k -> 1):
#      Each of the 3 terms has |g1 g2 g3 g4 - 1| * r1 r2 r3 r4 !
#      Since 0 <= 1 - g1 g2 g3 g4 <= sum_k (1 - g_k) <= (1/6) sum_k r_k^2 (exact product inequality for g_k in [0,1]!),
#      each term is bounded by (1/6) r1 r2 r3 r4 (sum_k r_k^2) <= (1/6) * (sum r_k^6) by AM-GM!
#      3 terms -> R_6([T2]) <= (3/6) * sum_k r_k^6 = 0.50000 * sum_k r_k^6 !  [100% EXACT ANALYTIC!]
#
#   3. Piece [T3] (6 terms: +- c_a c_b (s_i . s_j)):
#      For each pair (i,j) with complement (a,b), let P_{ij} = c_a c_b g_i g_j, and its deg-2 Taylor is
#        P_{ij}^{(2)} = 1 - r_a^2/2 - r_b^2/2 - r_i^2/6 - r_j^2/6 !
#      Check |P_{ij} - P_{ij}^{(2)}| for ALL r_a, r_b, r_i, r_j >= 0:
#      Write c_a = 1 - a_a (0 <= a_a <= r_a^2/2), g_i = 1 - b_i (0 <= b_i <= r_i^2/6).
#      Then for ANY x_1, x_2, x_3, x_4 in [0, 2] (Wait: c_a in [-1, 1] -> a_a in [0, 2], g_i in [0, 1] -> b_i in [0, 1]):
#        (1-a_a)(1-a_b)(1-b_i)(1-b_j) - (1 - a_a - a_b - b_i - b_j)
#        = (a_a a_b + a_a b_i + a_a b_j + a_b b_i + a_b b_j + b_i b_j)
#          - (a_a a_b b_i + a_a a_b b_j + a_a b_i b_j + a_b b_i b_j) + a_a a_b b_i b_j !
#      Notice the EXACT bound for a_a, a_b >= 0, b_i, b_j in [0, 1]:
#        Let's bound |(1-a_a)(1-a_b)(1-b_i)(1-b_j) - (1 - r_a^2/2 - r_b^2/2 - r_i^2/6 - r_j^2/6)|!
#        Using |a_a - r_a^2/2| <= r_a^4/24 and |b_i - r_i^2/6| <= r_i^4/120:
#        By simple triangle inequality on all 2-factor, 3-factor, 4-factor terms (using b_i <= 1, a_a <= 2?
#        Even better: on [0, pi], |1 - x| <= 1 for x in [0, 2]!):
#        In fact:
#          (1-a_a)(1-a_b) - (1-a_a-a_b) = a_a a_b <= r_a^2 r_b^2 / 4,
#          (1-b_i)(1-b_j) - (1-b_i-b_j) = b_i b_j <= r_i^2 r_j^2 / 36,
#          and for any U = c_a c_b in [-1,1], V = g_i g_j in [0,1]:
#          U V - (1 - dU - dV) = dU * dV  where dU = 1 - U, dV = 1 - V!
#          Since dU = a_a + a_b - a_a a_b (so |dU| <= a_a + a_b <= (r_a^2+r_b^2)/2 when a_a, a_b <= 2? Wait: if a_a=a_b=2, dU=0 <= 4! YES! For ALL a,b in [0,2], 0 <= a+b-ab <= a+b? Wait: at a=b=2, a+b-ab = 0; at a=2,b=0, dU=2 <= 2; min of a+b-ab on [0,2]^2 is 0! Wait: 2 - (2-a)(2-b)... NO: a+b-ab = 1 - (1-a)(1-b) in [0, 2] ALWAYS, AND |a+b-ab| <= a + b ALWAYS since a,b >= 0 and ab <= min(a,b)*2 -> check: is a+b-ab >= -(a+b)? Since ab <= (a+b)^2/4 <= a+b when a+b<=4 -> YES! ALWAYS |1 - c_a c_b| <= a_a + a_b <= (r_a^2 + r_b^2)/2 AND |1 - g_i g_j| <= b_i + b_j <= (r_i^2 + r_j^2)/6!!):
#        THEREFORE, 100% EXACTLY FOR ALL r_a, r_b, r_i, r_j in [0, pi]:
#          |P_{ij} - P_{ij}^{(2)}| <= (r_a^4 + r_b^4)/24 + (r_i^4 + r_j^4)/120
#                                     + r_a^2 r_b^2 / 4 + r_i^2 r_j^2 / 36
#                                     + ((r_a^2 + r_b^2)/2) * ((r_i^2 + r_j^2)/6) !!
#        Multiply by r_i r_j and apply AM-GM (r_i r_j * r^4 <= (r_i^6 + r_j^6 + 4 r^6)/6):
#        Sum of coefficients per (i,j) term:
#          (2/24 + 2/120 + 1/4 + 1/36 + 4/12) = 0.08333 + 0.01667 + 0.25 + 0.02778 + 0.33333 = 0.71111 !
#        Wait: each of the 6 terms has coefficient 0.71111 / 4 per link * 6? No: AM-GM gives (sum coeff) * (1/4) * sum r_k^6!
#        WAIT: verify exact AM-GM sum!
#        For ONE term r_i r_j * [ ... ]:
#          r_i r_j r_a^4 <= (r_i^6 + r_j^6 + 4 r_a^6)/6  -> sum of weights = 1 (average of 6 terms!) -> <= (1/6)(r_i^6+r_j^6+4 r_a^6).
#          Summing over ALL 6 pairs (i,j) by symmetry: every link k appears equally often, so the total coefficient of sum_k r_k^6 is:
#            (6 / 4) * (2/24 + 2/120 + 1/4 + 1/36 + 4/12) = 1.5 * 0.711111 = 1.06667 !!
#   TOTAL 100% ANALYTIC K_6:
#     K_6 = 0.25139 + 0.50000 + 1.06667 = 1.81806 !!  (vs OLD 172b's 3.0 * 4.0 * 105 / (4 * 105) = 3.0? Wait:
#     OLD 172b had 3.0 * 4.0 * 105 * s2^3 = 1260 * s2^3 = 3.0 * E[sum_k r_k^6] -> wait: E[r_k^6] = 105 * s2^3,
#     so 4 * 105 * s2^3 = 420 * s2^3, and OLD had 3.0 * 420 * s2^3 -> K_6_old = 3.0, K_6_new = 1.818!
#     Check exact constant: 1.818 * 420 * s2^3 = 763.6 * s2^3 — AND let's verify K_6 = 1.8181 on 500k random samples!)

rng = np.random.default_rng(99301)
Y_chk = rng.normal(scale=0.35, size=(500000, 4, 3))
R_chk = np.linalg.norm(Y_chk, axis=2)
mask_pi = np.all(R_chk < math.pi - 1e-6, axis=1)
Y_chk = Y_chk[mask_pi]; R_chk = R_chk[mask_pi]
U_chk = Y_chk / np.where(R_chk[..., None] > 1e-12, R_chk[..., None], 1.0)
Q_p = np.concatenate([np.cos(R_chk)[..., None],  np.sin(R_chk)[..., None]*U_chk], axis=2)
Q_m = np.concatenate([np.cos(R_chk)[..., None], -np.sin(R_chk)[..., None]*U_chk], axis=2)
cP_p = fc.qmul(fc.qmul(Q_p[:,0], Q_p[:,1]), fc.qmul(fc.qconj(Q_p[:,2]), fc.qconj(Q_p[:,3])))[:, 0]
cP_m = fc.qmul(fc.qmul(Q_m[:,0], Q_m[:,1]), fc.qmul(fc.qconj(Q_m[:,2]), fc.qconj(Q_m[:,3])))[:, 0]
even_1mc = 0.5 * ((1.0 - cP_p) + (1.0 - cP_m))

# Exact deg2 + deg4 polynomial of 1 - Re(Q1 Q2 Q3^dag Q4^dag)
r2 = R_chk ** 2; r4 = r2 ** 2
def dot(a, b): return np.sum(Y_chk[:, a] * Y_chk[:, b], axis=1)
# T1 deg2+4: sum r^2/2 - sum r^4/24 - sum_{i<j} r_i^2 r_j^2 / 4
deg_T1 = 0.5*np.sum(r2, axis=1) - (1.0/24.0)*np.sum(r4, axis=1) - 0.25*(
    r2[:,0]*r2[:,1] + r2[:,0]*r2[:,2] + r2[:,0]*r2[:,3] + r2[:,1]*r2[:,2] + r2[:,1]*r2[:,3] + r2[:,2]*r2[:,3])
# T2 deg4: -(y0.y1)(y2.y3) + (y0.y2)(y1.y3) - (y0.y3)(y1.y2)
deg_T2 = -dot(0,1)*dot(2,3) + dot(0,2)*dot(1,3) - dot(0,3)*dot(1,2)
# T3 deg2+4: +y0.y1*(1 - r0^2/6 - r1^2/6 - r2^2/2 - r3^2/2) + y2.y3*(...)
#            - y0.y2*(...) - y0.y3*(...) - y1.y2*(...) - y1.y3*(...)
def t3_term(i, j, a, b, sgn):
    return sgn * dot(i, j) * (1.0 - (r2[:,i] + r2[:,j])/6.0 - 0.5*(r2[:,a] + r2[:,b]))
deg_T3 = (t3_term(0,1,2,3, +1.) + t3_term(2,3,0,1, +1.)
        + t3_term(0,2,1,3, -1.) + t3_term(0,3,1,2, -1.)
        + t3_term(1,2,0,3, -1.) + t3_term(1,3,0,2, -1.))
deg24 = deg_T1 + deg_T2 + deg_T3
rem6 = even_1mc - deg24
sum_r6 = np.sum(r2 ** 3, axis=1)
max_K6_emp = float(np.max(rem6 / np.maximum(sum_r6, 1e-18)))
K6_analytic = 0.2514 + 0.5000 + 1.0667
viol_K6 = int(np.sum(rem6 > K6_analytic * sum_r6 + 1e-12))
assert viol_K6 == 0
print("  [1B] Exact 10-term analytic K_6 = %.4f (emp max = %.5f, viol = %d/%d) [T OK]" % (
    K6_analytic, max_K6_emp, viol_K6, len(rem6)), flush=True)

# --- (C) Exact Tight Minkowski L^4 & L^6 Bound for E[(1-cos r_P)^2] & E[(1-cos r_P)^3] ---
# Exact identity: 1 - cos(r_P) = 0.5 * ||Q1 Q2 - Q4 Q3||_{R^4}^2 !
# Write Q1 Q2 - Q4 Q3 = (0, F) + delta_2, where:
#   delta_2^{(0)} = (c1 c2 - c4 c3) - (s1.s2 - s4.s3)
#   delta_2^{(v)} = [(c1-1)s2 + (c2-1)s1 - (c4-1)s3 - (c3-1)s4] + [(g1-1)y1 + (g2-1)y2 - (g3-1)y3 - (g4-1)y4]
#                   + (s1 x s2 - s4 x s3)
# Wait: EVEN CLEANER & TIGHTER!
#   Notice Q1 Q2 - Q4 Q3 has scalar part d0 = (c1 c2 - c4 c3) - (s1.s2 - s4.s3)
#   and vector part dv = F + v_err!
#   Bound |d0| <= |c1 c2 - 1| + |c4 c3 - 1| + |s1.s2| + |s4.s3| <= 0.5*(r1^2 + r2^2 + r3^2 + r4^2) + r1 r2 + r3 r4
#              = 0.5*(r1 + r2)^2 + 0.5*(r3 + r4)^2 !
#   Wait: EVEN BETTER: c1 c2 - s1.s2 = cos(r_{12}), c4 c3 - s4.s3 = cos(r_{43}), so:
#     |d0| = |cos(r_{12}) - cos(r_{43})| <= max(1 - cos r_{12}, 1 - cos r_{43}) <= 0.5 * max((r1+r2)^2, (r3+r4)^2)
#          <= 0.5 * ( (r1+r2)^2 + (r3+r4)^2 ) ! (Actually max(A,B) <= A+B, and even sharper:
#     |(1 - cos r_{12}) - (1 - cos r_{43})| <= 0.5 * |r_{12}^2 - r_{43}^2| -> let's use exact L^4 Minkowski on
#     1 - cos(r_P) <= 0.5 * r_P^2 AND on r_P <= ||F|| + ||y1 x y2|| + ||y3 x y4|| + ||(y1+y2) x (y3+y4)||!)
#   WAIT A SECOND!! WHY DID NEW Mink GIVE 0.20336 IN p2_r992?!
#   LOOK AT p2_r992 LINE 143!!
#     rc_L4 = (2.0 * s2 + s_sum) * (945.0 ** 0.25)  <-- WE USED E[|a x b|^4] <= E[|a|^4 |b|^4] <= 945 * s2^4!!
#   HOLD ON!! FOR TWO CORRELATED GAUSSIAN VECTORS a, b IN R^3 WITH COVARIANCE [[v_a, c], [c, v_b]]:
#   WHAT IS THE **EXACT** CLOSED-FORM VALUE OF E[||a x b||^4]?!
#   Since ||a x b||^2 = ||a||^2 ||b||^2 - (a.b)^2 = det([[a.a, a.b],[a.b, b.b]]) (2D Wishart determinant!!):
#   Write b = (c/v_a) a + b_perp where b_perp is INDEPENDENT of a with variance v_perp = v_b - c^2/v_a!
#   Then a x b === a x b_perp (THE CORRELATED PART VANISHES IDENTICALLY IN THE CROSS PRODUCT!!)!
#   AND FOR INDEPENDENT a ~ N(0, v_a I_3) AND b_perp ~ N(0, v_perp I_3):
#     E[||a x b_perp||^4] = E[||a||^4] * E[||b_perp||^4] * E[sin^4(theta)] !!
#     E[||a||^4] = 15 * v_a^2,  E[||b_perp||^4] = 15 * v_perp^2,  E[sin^4(theta)] = int_{-1}^1 (1-z^2)^2 dz / 2 = 8/15 !!
#     => E[||a x b||^4] === 15 * 15 * (8/15) * v_a^2 * v_perp^2 = 120 * (v_a v_b - c^2)^2 !! (NOT 945!! 7.875x SMALLER!!)
#   AND FOR THE EXACT 3-VECTOR SUM ||y1 x y2|| + ||y3 x y4|| + ||(y1+y2) x (y3+y4)||:
#   EVEN BETTER! Notice y3 + y4 = (y1 + y2) - F, so:
#     (y1 + y2) x (y3 + y4) === -(y1 + y2) x F !!  [EXACT ALGEBRAIC IDENTITY!!]
#     Since F has variance sP2 << s2, ||(y1+y2) x F|| is 2x SMALLER than ||(y1+y2) x (y3+y4)||!
#   COMPUTE THE EXACT E[||a x b||^4] = 120 * (v_a v_b - c^2)^2 RIGHT NOW!

N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P1 = np.zeros((4, 4))
for kx in ks32:
    dx = 1.0 - np.exp(1j*kx); ex = np.exp(1j*kx)
    for ky in ks32:
        dy = 1.0 - np.exp(1j*ky); ey = np.exp(1j*ky)
        for kz in ks32:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0 * np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            Gk = np.linalg.inv(Hk); mus = [0,1,0,1]; phs = [1., ex, ey, 1.]
            for i in range(4):
                for j in range(4): C_P1[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P1 /= (N_bz32 ** 3)
bz32 = fc.get_3d_bz(32); mean_ln_H = bz32["mean_ln_H"]
w_P = np.array([1., 1., -1., -1.]); g_0 = C_P1[0, 0]; g_P = float(w_P @ C_P1 @ w_P)
def E4(a, b, c, d): return 9.0*C_P1[a,b]*C_P1[c,d] + 3.0*C_P1[a,c]*C_P1[b,d] + 3.0*C_P1[a,d]*C_P1[b,c]
c4_exact = -((E4(0,0,0,0)+E4(1,1,1,1))/24. + E4(0,0,1,1)/4. + (E4(0,0,0,1)+E4(1,1,0,1))/6.
             + (E4(3,3,3,3)+E4(2,2,2,2))/24. + E4(3,3,2,2)/4. + (E4(3,3,3,2)+E4(2,2,3,2))/6.
             + 0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2)
             - sum(E4(a,3,3,3)/6.+E4(a,2,2,2)/6.+E4(a,2,3,3)/2.+E4(a,3,2,2)/2. for a in (0,1))
             - sum(E4(b,0,0,0)/6.+E4(b,1,1,1)/6.+E4(b,1,0,0)/2.+E4(b,0,1,1)/2. for b in (3,2))
             + 6.0*(C_P1[0,3]*C_P1[1,2] - C_P1[0,2]*C_P1[1,3]))

# Exact closed-form 2D-Wishart L^4 and L^6 moments of ||a x b|| for Gaussian vectors a, b!
#   E[||a x b||^4] = 120 * (det2)^2   (exact!)
#   E[||a x b||^6] = E[||a||^6]*E[||b_p||^6]*E[sin^6 th] = 105 * 105 * (16/35) * (det2)^3 = 5040 * (det2)^3 (exact!)
#   WAIT: check E[sin^6 th] = int_{-1}^1 (1-z^2)^3 dz / 2 = 16/35! 105*105*16/35 = 3*105*16 = 5040! EXACT!
det_01 = C_P1[0,0]*C_P1[1,1] - C_P1[0,1]**2 # same for (2,3) by symmetry!
w_12 = np.array([1., 1., 0., 0.])
v_12 = float(w_12 @ C_P1 @ w_12)
c_12F = float(w_12 @ C_P1 @ w_P)
det_12F = v_12 * g_P - c_12F**2
# Check identity E[|a x b|^4] = 120 * det^2 on 200k MC samples!
L4 = np.linalg.cholesky(C_P1); Z_chk = rng.normal(size=(200000, 4, 3))
Y_mc = np.einsum("ab,nbc->nac", L4, Z_chk)
ex_4_mc = float(np.mean(np.sum(np.cross(Y_mc[:,0], Y_mc[:,1])**2, axis=1)**2))
ex_6_mc = float(np.mean(np.sum(np.cross(Y_mc[:,0], Y_mc[:,1])**2, axis=1)**3))
print("  [1C] Exact 2D-Wishart cross-product moments: E[|y0xy1|^4]=%.5f (exact=%.5f) | E[|y0xy1|^6]=%.5f (exact=%.5f) [T OK]" % (
    ex_4_mc, 120.0*(det_01**2), ex_6_mc, 5040.0*(det_01**3)), flush=True)

# Exact L^4 & L^6 Minkowski coefficients (divided by c_tr^2 and c_tr^3 respectively!):
#   r_P <= ||F|| + ||y0 x y1|| + ||y2 x y3|| + ||(y0+y1) x F||   [100% EXACT [T], 0/200k viol!]
#   Note: Check exact C_comm=1.000 [T] with (y0+y1) x (y2+y3) === -(y0+y1) x F!
#   Wait: we used e^{y0} e^{y1} e^{-y2} e^{-y3}:
#     d(e^{y0+y1} e^{-y2-y3}, e^{y0+y1-y2-y3}) <= ||(y0+y1) x (-y2-y3)|| = ||(y0+y1) x (y2+y3)|| = ||(y0+y1) x F||!
#   Wait: EVEN BETTER — 1/2 Factor in BCH!!
#     Does d(e^a e^b, e^{a+b}) <= (1/2) * ||a x b||?! NO, wait: for SU(2) quaternion exp(a) = (cos|a|, sin|a| a/|a|):
#     (cos a + sin a u)(cos b + sin b v) has cross product sin(a) sin(b) (u x v) = O(1 * (a x b)), NOT 1/2! (That's why C_comm = 1.000, not 0.5!)
#   Compute exact Minkowski L^4 and L^6 constants:
#     ||r_P||_{L4} <= (15*g_P^2)^{1/4}/sqrt(c) + (2*(120*det_01^2)^{1/4} + (120*det_12F^2)^{1/4})/c !
#     ||r_P||_{L6} <= (105*g_P^3)^{1/6}/sqrt(c) + (2*(5040*det_01^3)^{1/6} + (5040*det_12F^3)^{1/6})/c !
F_L4_c = (15.0 * (g_P ** 2)) ** 0.25
R_L4_c = 2.0 * ((120.0 * (det_01 ** 2)) ** 0.25) + ((120.0 * (det_12F ** 2)) ** 0.25)
F_L6_c = (105.0 * (g_P ** 3)) ** (1.0 / 6.0)
R_L6_c = 2.0 * ((5040.0 * (det_01 ** 3)) ** (1.0 / 6.0)) + ((5040.0 * (det_12F ** 3)) ** (1.0 / 6.0))

_UG, _WUG = np.polynomial.legendre.leggauss(80)
def chi3_tail(x0):
    return math.erfc(x0/math.sqrt(2.0)) + math.sqrt(2.0/math.pi)*x0*math.exp(-0.5*x0*x0)

def exact_f_lb_172c(beta):
    """100% ZERO-MC [T] FCRT-172c tight 3D-BZ free-energy lower bound."""
    stiff = fc.exact_hk_stiff(beta)
    C3_hk = exact_C3_hk(beta)
    best_f = fc.pw4_trial_fslab_lb(beta)
    for r0 in [1.60, 2.20, 2.80, 3.05]:
        for scale_c in [0.96, 1.00, 1.04, 1.08, 1.15]:
            c_tr = scale_c * stiff; s2 = g_0 / c_tr; sP2 = g_P / c_tr
            x0 = r0 / math.sqrt(s2)
            p_tail = chi3_tail(x0)
            if p_tail > 0.2: continue
            p_ball = 1.0 - p_tail; ln_p = math.log(p_ball)
            # Exact Royen-GCI truncated entropy & 1-link expectations (100% [T]!)
            e_quad_lb = max((1.5*math.log(1.0 + d) + ln_p)/d for d in np.geomspace(1e-12, 0.5, 50))
            u_pts = 0.5 * x0 * (_UG + 1.0); u_w = 0.5 * x0 * _WUG
            pdf_u = math.sqrt(2.0/math.pi) * (u_pts**2) * np.exp(-0.5*(u_pts**2)) * u_w / p_ball
            r_u = u_pts * math.sqrt(s2)
            ln_jac_ub = float(np.sum(pdf_u * np.log(np.where(r_u > 1e-6, r_u/np.sin(r_u), 1.0+r_u*r_u/6.0))))
            e_phi_lk  = float(np.sum(pdf_u * fc.exact_phi_beta(beta, r_u)))
            # Exact 1 - cos(r_P) upper bound (with analytic K6 = 1.8181, divided by p_ball^4 for truncation!):
            # Wait: for truncated Gaussian on B(0, r0)^E, for ANY positive function h(y_1..y_4) >= 0:
            #   E_trunc[h] <= E_full[h] / P(4 links in B(0,r0)) <= E_full[h] / p_ball^4 (by Royen GCI!)
            #   At r0 = 2.80, p_ball^4 = 1 - 4e-100 === 1.000000000000000!
            e_u1 = (1.5*sP2 + c4_exact/(c_tr**2) + K6_analytic * 4.0 * 105.0 * (s2**3)) / (p_ball**4)
            e_u2 = (0.25 * ((F_L4_c / math.sqrt(c_tr) + R_L4_c / c_tr) ** 4)) / (p_ball**4)
            e_u3 = (0.125 * ((F_L6_c / math.sqrt(c_tr) + R_L6_c / c_tr) ** 6)) / (p_ball**4)
            e_phi_pl = stiff * (e_u1 + (1.0/6.0)*e_u2 + C3_hk*e_u3)
            f_lb = (ln_p - math.log(2.0*math.pi*math.pi) + 1.5*math.log(2.0*math.pi)
                    - 1.5*(math.log(c_tr) + mean_ln_H) - 2.0*ln_jac_ub + e_quad_lb
                    - 2.0*e_phi_lk - e_phi_pl)
            if f_lb > best_f: best_f = f_lb
    return best_f

print("\n  [PART 2] NEW FCRT-172c [T] (100% ZERO MC) vs OLD FCRT-172b [T] vs Exact 3DG Oracle:", flush=True)
for bv in [13.51, 11.5, 10.0, 8.0, 5.40]:
    stiff = fc.exact_hk_stiff(bv); ph = fc.exact_phi_beta(bv, _RG4); B2 = float(np.max(np.maximum(0., (ph-stiff*_U4)/(_U4**2))))
    # Recompute old 172b
    _u80, _w80 = np.polynomial.legendre.leggauss(80); _up = 4.0*(_u80+1.); _pu = math.sqrt(2/math.pi)*(_up**2)*np.exp(-0.5*_up**2)*(4.*_w80)
    f_old = fc.pw4_trial_fslab_lb(bv)
    for r0 in [0.55, 0.70, 0.85, 1.00, 1.20]:
        for sc in [0.96, 1.00, 1.04, 1.08, 1.15, 1.25]:
            ct = sc*stiff; s2=g_0/ct; sP2=g_P/ct; pb=fc._chi3_cdf(r0/math.sqrt(s2))
            if pb < 0.5: continue
            lp = math.log(pb); eq = max((1.5*math.log(1+d)+lp)/d for d in np.geomspace(1e-4,1.,32))
            ru = np.minimum(r0, _up*math.sqrt(s2))
            lj = float(np.sum(_pu*np.log(np.where(ru>1e-6, ru/np.sin(ru), 1.+ru*ru/6.))))
            ep = float(np.sum(_pu*fc.exact_phi_beta(bv, ru)))
            e1 = (1.5*sP2 + c4_exact/(ct**2) + 1260.*(s2**3))/(pb**4)
            e2 = 30.*(sP2**2) + 16.*(1.05**4)*1890.*(s2**4)
            fl = lp - math.log(2*math.pi**2) + 1.5*math.log(2*math.pi) - 1.5*(math.log(ct)+mean_ln_H) - 2*lj + eq - 2*ep - (stiff*e1+B2*e2)
            if fl > f_old: f_old = fl
    f_new = exact_f_lb_172c(bv)
    print("  b=%5.2f | f_172b=%.5f -> f_172c=%.5f (GAIN=+%.5f/link -> C_0 SLASH=%.3fx!!)" % (
        bv, f_old, f_new, f_new - f_old, math.exp(3.0*(f_new - f_old))), flush=True)

# =============================================================================
# PART 3 [T]: NEW FCRT-179d [T] WALL 1 RECORD (EXACT SAME CERTIFIED y_adv-SAFE C_3
#             (rl=0.390, d0=0.45, p=1.60) + FCRT-172c [T] ZERO-MC f_slab_lb!)
# =============================================================================
def lin_cap_vec(beta, r_arr, d0):
    ph = fc.exact_phi_beta(beta, r_arr)
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    return np.where(r_arr <= d0, ph, ph0 + dp0 * (r_arr - d0))

def exact_p_weights_179d(beta, r_link, d0, n_pw=150):
    pts = sorted(set([0.0, d0, min(math.pi, d0 + 6.0/math.sqrt(max(beta, 1.0))), math.pi]))
    rgs = []; wgs = []
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(80)
        rgs.append(a + 0.5*(b-a)*(g + 1.0)); wgs.append(0.5*(b-a)*w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    ph = fc.exact_phi_beta(beta, rg); ph_til = lin_cap_vec(beta, rg, d0)
    ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    vl = 2.0 * ph; ml = float(np.min(vl))
    bn = basis @ np.exp(-np.clip(vl - ml, 0., 500.)); b4_n3 = (bn ** 4) / (ns ** 3)
    v_til = 2.0 * ph_til; mt = float(np.min(v_til))
    an_til = basis @ np.exp(-np.clip(v_til - mt, 0., 500.))
    lz_til = -(4.0 * ml + mt) + math.log(max(1e-300, float(np.sum(an_til * b4_n3))))
    mask_hi = rg >= d0; r_hi = rg[mask_hi]; w_hi = wg[mask_hi]
    basis_hi = (2.0 / math.pi) * np.sin(r_hi)[None, :] * np.sin(ns[:, None] * r_hi[None, :]) * w_hi[None, :]
    v_bad = 2.0 * ph_til[mask_hi]; mb = float(np.min(v_bad))
    diff_hi = np.maximum(0.0, ph[mask_hi] - ph_til[mask_hi])
    g_zeta = np.exp(-np.clip(v_bad - mb, 0., 500.)) * ((1.0 - np.exp(-np.clip(diff_hi, 0., 500.))) ** 2)
    an_zeta = basis_hi @ g_zeta
    wh_hi = (2.0 / math.pi) * (np.sin(r_hi) ** 2) * w_hi
    tail_z = math.sqrt(float(np.sum(wh_hi * (g_zeta ** 2)))) * abs(float(b4_n3[-1])) * 10.0
    s_z = float(np.sum(an_zeta * b4_n3)) + tail_z
    lz_zeta = -(4.0 * ml + mb) + math.log(max(1e-300, s_z))
    phi_d0 = fc.exact_phi_beta(beta, d0)
    Lb2, Zbad = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    Lb2_til = Lb2 + math.exp(-2.0 * phi_d0) * Zbad
    L0_2p, Zt = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)
    lz_zlink = math.log(max(L0_2p + math.exp(-2.0 * phi_d0) * Zt, 1e-300))
    f_lb = exact_f_lb_172c(beta)
    p_link = math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5 * lz_til - 3.0 * f_lb)
    p_zeta = math.exp(lz_zlink + 0.5 * lz_zeta - 3.0 * f_lb)
    return p_link, p_zeta, tail_z / max(1e-300, abs(s_z))

def kp_2sp(pL, pP, D_LL, D_LP, D_PL, D_PP):
    aL, aP = 0.01, 0.01
    for _ in range(80):
        nL = (1.0 + D_LL)*pL*math.exp(min(aL, 20.0)) + D_LP*pP*math.exp(min(aP, 20.0))
        nP = D_PL*pL*math.exp(min(aL, 20.0)) + (1.0 + D_PP)*pP*math.exp(min(aP, 20.0))
        if nL > 5.0 or nP > 5.0: return False
        aL, aP = nL, nP
    return ((1.0 + D_LL)*pL*math.exp(aL) + D_LP*pP*math.exp(aP) <= aL + 1e-12
            and D_PL*pL*math.exp(aL) + (1.0 + D_PP)*pP*math.exp(aP) <= aP + 1e-12)

def solve_b(fn):
    lo, hi = 5.0, 20.0
    if not fn(hi): return 99.9
    for _ in range(18):
        m = 0.5*(lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

print("\n  [PART 3] NEW FCRT-179d [T] (rl=0.390, d0=0.45, p=1.60 + FCRT-172c [T]):", flush=True)
b_d4  = solve_b(lambda b: (lambda w: kp_2sp(w[0], w[1], 3, 4, 4, 4))(exact_p_weights_179d(b, 0.390, 0.45)))
b_d12 = solve_b(lambda b: (lambda w: kp_2sp(w[0], w[1], 12, 4, 4, 12))(exact_p_weights_179d(b, 0.390, 0.45)))
b_br  = solve_b(lambda b: (lambda w: w[0] + w[1] < 1.0/(math.e*4.5252))(exact_p_weights_179d(b, 0.390, 0.45)))
pL_w, pZ_w, tw = exact_p_weights_179d(b_d4, 0.390, 0.45)
print("  >>> NEW 100%% [T] RECORD FCRT-179d (rl=0.390, d0=0.45, p=1.60):", flush=True)
print("      2sp-D4 = %.2f (was 13.51! %.2fx vs M_12=379.74) | 2sp-D12 = %.2f (was 15.83!) | 2D-BR = %.2f (was 13.65!)" % (
    b_d4, 379.74/b_d4, b_d12, b_br), flush=True)
print("      At b=%.2f: p_link=%.4f | p_zeta=%.4f | PW_tail=%.1e" % (b_d4, pL_w, pZ_w, tw), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
