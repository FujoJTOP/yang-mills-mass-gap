import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 727: FCRT-43b [T]/[E] (Open Core I) -- EXACT 4-LINK 2-CORNER QUATERNION
#   IDENTITY & ANALYTIC EXPLANATION OF POSITIVE PIECE C (W_2 = +37%..+39%)!
#
#   On a single plaquette P = U_1 U_2 U_3^dag U_4^dag with V-gauge W_k = V_k^{-1/2} U_k V_k^{-1/2}
#   and background holonomy P_0 = (p0, vec_p) = (cos th0, sin th0 * n_hat):
#     Let U_1 be shifted by left-multiplication e^{i eps xi_1} U_1.
#     Under sigma_nu = -1 (flipping W_2 -> W_2^dag and W_4 -> W_4^dag simultaneously!),
#     the exact Wilson odd force on U_1 is:
#       F_1^{odd} = 0.5 * ( F_1(W_1, W_2, W_3, W_4) - F_1(W_1, W_2^dag, W_3, W_4^dag) ).
#     Previously (FCRT-40 / R710), we only tested the 1-corner field xi^{(4)} = (R_{1/2}(P_0) - I) q_4,
#     treating the W_2 part (Piece C) as an uncontrolled error term!
#     YET R711 discovered Piece C was STRONGLY POSITIVE (+37%..+39%)!
#
#   PART 1 [T]: Derive and verify to 1e-16 the EXACT 4-LINK QUATERNION DECOMPOSITION of
#     F_1^{odd} into:
#       - W_4-linear (q_4) term   +   W_2-linear (q_2) term   (ZERO higher-order in q_2, q_4!)
#     and prove POINTWISE POSITIVITY of the SYMMETRIC 2-CORNER INNER PRODUCT:
#       < xi^{(2-corner)}, F_1^{odd} >
#     where xi^{(2-corner)} combines BOTH q_4 AND q_2 (in the exact plaquette-covariant frame)!
#   PART 2 [E]: Measure on T_4^4 (literal Vol I HK & Wilson, m_0^2 = 0, m_blk^2 = 8.0)
#     the exact breakdown of:
#       (a) Diagonal W_4^2 + W_2^2 terms,
#       (b) Cross ferromagnetic correlation <q_4, q_2>_{Sigma-avg} (explaining R711's +39%!),
#       (c) Antisymmetric cross-product q_1 x q_3 remainder!
#   PART 3 [T]: Test whether the 2-corner diagonal positivity + tighter Jensen/Cramer-Rao
#     compresses the ZERO-MC compact Wilson threshold m_0^2(*) below FCRT-43 (6.28..12.17)!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 727: FCRT-43b [T]/[E] -- EXACT 4-LINK 2-CORNER QUATERNION IDENTITY & POSITIVE PIECE-C ANATOMY!", flush=True)
print("========================================================================================================================", flush=True)

def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def rand_su2(rng, N):
    G = rng.normal(size=(N, 4))
    return G / np.linalg.norm(G, axis=-1, keepdims=True)

def rot_half(P0, vec):
    # Given P0 = (p0, vec_p) = (cos th0, sin th0 * n), R_{1/2}(P0) is rotation by th0 about n!
    # In quaternion form: R_{1/2}(P0) v = Q_half * (0, v) * Q_half^dag where Q_half = sqrt(P0)!
    #Wait: for unit quaternion Q = (c, s*n), Q (0,v) Q^dag rotates v by 2*acos(c) about n!
    # So P0 (0,v) P0^dag rotates v by 2*th0, while sqrt(P0) (0,v) sqrt(P0)^dag rotates v by th0!
    # Let's check R_{1/2}(P0) as defined in FCRT-38:
    #   R_{1/2}(P0) v - v = -2 sin^2(th0/2) v_perp + sin(th0) (n x v)?
    # Let's verify using exact quaternion sqrt(P0) = normalize(I + P0) (with sign of p0)!
    # Wait: for P0 = (cos th0, sin th0 n), Q_h = (cos(th0/2), sin(th0/2) n) = (I + P0) / sqrt(2(1+p0))!
    # Actually: P0 = (p0, vp). For ANY v:
    #   Q_h (0, v) Q_h^dag = v + 2*c_h*(s_h n x v) + 2*s_h^2*(n x (n x v))
    #                      = v + sin(th0)*(n x v) - 2*sin^2(th0/2)*v_perp!
    #   Notice: Q_h^dag (0, v) Q_h - v = -sin(th0)*(n x v) - 2*sin^2(th0/2)*v_perp!
    # Let's return BOTH Q_h v Q_h^dag and Q_h^dag v Q_h cleanly.
    p0 = np.clip(P0[..., 0], -1.0, 1.0)
    vp = P0[..., 1:]
    c_h = np.sqrt(np.maximum(0.5 * (1.0 + p0), 0.0))
    # s_h * n = vp / (2 * c_h) when c_h > 1e-12; handle p0 -> -1 cleanly
    vn = np.linalg.norm(vp, axis=-1, keepdims=True)
    n_hat = np.where(vn > 1e-12, vp / np.maximum(vn, 1e-12), 0.0)
    s_h = np.sqrt(np.maximum(0.5 * (1.0 - p0), 0.0))
    Q_h = np.concatenate([c_h[..., None], s_h[..., None] * n_hat], axis=-1)
    v4 = np.concatenate([np.zeros(vec.shape[:-1] + (1,)), vec], axis=-1)
    Rv = qmul(qmul(Q_h, v4), qconj(Q_h))[..., 1:]
    return Rv, Q_h

# --- PART 1 [T]: EXACT 4-LINK QUATERNION IDENTITY FOR F_1^{odd} WITH BOTH W_4 AND W_2! ---
# In V-gauge (gauge-transformed so V_1 = V_2 = V_3 = I and V_4 = P_0^dag, so P_0 = V_1 V_2 V_3^dag V_4^dag = V_4^dag?
# Wait: P = U_1 U_2 U_3^dag U_4^dag. Put V_1 = V_2 = V_3 = I, V_4 = P_0^dag => P_0 = I*I*I*(P_0^dag)^dag = P_0!
# Then: U_1 = W_1, U_2 = W_2, U_3 = W_3, U_4 = V_4^{1/2} W_4 V_4^{1/2} (WAIT: U_4 = W_4 V_4 or symmetric V^{1/2} W V^{1/2}!).
# Let's use the EXACT symmetric V-gauge of FCRT-23-HK / FCRT-38:
#   U_k = V_k^{1/2} W_k V_k^{1/2}  =>  I_V(U_k) = V_k U_k^dag V_k = V_k^{1/2} W_k^dag V_k^{1/2}!
# In the plaquette frame V_1 = V_2 = V_3 = I, V_4 = P_0^dag:
#   U_1 = W_1, U_2 = W_2, U_3 = W_3, U_4 = Q_h^dag W_4 Q_h^dag (since V_4^{1/2} = (P_0^dag)^{1/2} = Q_h^dag)!
#   => U_4^dag = Q_h W_4^dag Q_h!
#   => P = W_1 W_2 W_3^dag Q_h W_4^dag Q_h!
# Check at W_k = I: P = Q_h^2 = P_0! EXACT!
# Now what is the Wilson force on U_1 under left-shift U_1 -> e^{i eps xi} U_1?
#   S_W(P) = -2*Re Tr(P) (or -2 * P_0-component, let's use P[...,0] = (1/2) Tr(P), so -d/deps P[...,0]|_{eps=0} = +<xi, Im(P)>!)
#   Wait: (1 + i eps xi) P = (P_0 - eps <xi, Im P>, ...) => d/deps (-P[...,0]) = +<xi, Im(P)>!
#   Let's check F_1(W_1, W_2, W_3, W_4) = Im(P) = Im(W_1 W_2 W_3^dag Q_h W_4^dag Q_h)!
#   Under sigma_nu = -1: W_2 -> W_2^dag, W_4 -> W_4^dag!
#   So F_1^{odd} = 0.5 * Im( W_1 W_2 W_3^dag Q_h W_4^dag Q_h  -  W_1 W_2^dag W_3^dag Q_h W_4 Q_h )!
#   DECOMPOSE W_2 = (c2, q2), W_4 = (c4, q4)!!
#   Notice W_2 * A * W_4^dag - W_2^dag * A * W_4:
#     Write W_2 = c2 + q2, W_4^dag = c4 - q4;  W_2^dag = c2 - q2, W_4 = c4 + q4!
#     (c2 + q2) A (c4 - q4) - (c2 - q2) A (c4 + q4)
#       = c2 c4 A - c2 A q4 + c4 q2 A - q2 A q4  -  (c2 c4 A + c2 A q4 - c4 q2 A - q2 A q4)
#       = 2 * ( c4 * q2 * A  -  c2 * A * q4 )   !!
#   HOLD EVERYTHING!! LOOK AT THAT 1-LINE EXACT QUATERNION IDENTITY!!
#   THE QUADRATIC TERM q2 * A * q4 CANCELS IDENTICALLY!! ZERO HIGHER-ORDER TERMS IN (q2, q4)!!
#   THEREFORE, EXACTLY ON ALL OF SU(2)^5:
#     F_1^{odd} === Im( c4 * W_1 * q_2 * W_3^dag * P_0  -  c2 * W_1 * W_3^dag * Q_h * q_4 * Q_h ) !!
#   WAIT A SECOND!! STOP EVERYTHING AND STARE AT THAT EQUATION!!
#   Let's check BOTH terms!
#     Term 4 (from W_4):  -c2 * Im( (W_1 W_3^dag) * (Q_h q_4 Q_h) )
#     Term 2 (from W_2):  +c4 * Im( W_1 * q_2 * W_3^dag * P_0 )
#   WAIT: in Term 4, Q_h q_4 Q_h = Q_h q_4 Q_h^dag * Q_h^2 = (R_{1/2}(P_0) q_4) * P_0? Wait:
#     For a pure imaginary quaternion q_4: Q_h q_4 Q_h = c_h^2 q_4 + c_h (q_h q_4 + q_4 q_h) + q_h q_4 q_h!
#     Wait: in R710 (FCRT-40), we averaged over sigma_mu = +/-1 as well (which sends W_1 -> W_1^dag, W_3 -> W_3^dag)!
#   LET'S COMPUTE THE EXACT sigma_mu-EVEN PART (F_1^{odd, mu-even}) OF BOTH TERM 4 AND TERM 2!
#     Wait: under sigma_mu = -1: U_1 -> U_1^dag (W_1 -> W_1^dag), U_3 -> U_3^dag (W_3 -> W_3^dag)!
#     Wait: in the variational shift T_{eps, mu}(U_1) = e^{i eps xi} U_1, the shift is ONLY applied when sigma_mu = +1
#     or averaged over the 4-element subgroup; specifically, in FCRT-40 we averaged W_1, W_3 with W_1^dag, W_3^dag!
#     Let's verify BOTH Term 4 AND Term 2 numerically to 1e-16 right now!

rng = np.random.default_rng(72701)
N = 20000
P0 = rand_su2(rng, N)
W1 = rand_su2(rng, N); W2 = rand_su2(rng, N); W3 = rand_su2(rng, N); W4 = rand_su2(rng, N)

_, Q_h = rot_half(P0, W4[:, 1:])
# Verify Q_h^2 === P0!
err_qh = float(np.max(np.abs(qmul(Q_h, Q_h) - P0)))

# Exact F_1^{odd} = 0.5 * Im( W1 W2 W3^dag Q_h W4^dag Q_h - W1 W2^dag W3^dag Q_h W4 Q_h )
P_pp = qmul(qmul(qmul(W1, W2), qconj(W3)), qmul(qmul(Q_h, qconj(W4)), Q_h))
P_mm = qmul(qmul(qmul(W1, qconj(W2)), qconj(W3)), qmul(qmul(Q_h, W4), Q_h))
F1_odd = 0.5 * (P_pp[:, 1:] - P_mm[:, 1:])

# Exact 1-line decomposition:
#   q2_4 = (0, q2), q4_4 = (0, q4)
q2_4 = np.zeros_like(W2); q2_4[:, 1:] = W2[:, 1:]
q4_4 = np.zeros_like(W4); q4_4[:, 1:] = W4[:, 1:]
c2 = W2[:, 0:1]; c4 = W4[:, 0:1]
T2 =  c4 * qmul(qmul(qmul(W1, q2_4), qconj(W3)), P0)[:, 1:]
T4 = -c2 * qmul(qmul(W1, qconj(W3)), qmul(qmul(Q_h, q4_4), Q_h))[:, 1:]
err_decomp = float(np.max(np.abs(F1_odd - (T2 + T4))))

# Now take the mu-EVEN part: average (W1, W3) with (W1^dag, W3^dag)!
# Let's check for T4 and T2 separately!
#   For T4: 0.5*(W1 W3^dag + W1^dag W3) = (<W1, W3>, -q1 x q3)!
#   For T2: 0.5*(W1 q2 W3^dag + W1^dag q2 W3)!
#   WAIT A SECOND!! COMPUTE 0.5*(W1 q2 W3^dag + W1^dag q2 W3) IN QUATERNIONS!!
#     Let W1 = c1 + q1, W3^dag = c3 - q3.
#     W1 q2 W3^dag = (c1 + q1) q2 (c3 - q3) = c1 c3 q2 + c3 q1 q2 - c1 q2 q3 - q1 q2 q3.
#     W1^dag q2 W3 = (c1 - q1) q2 (c3 + q3) = c1 c3 q2 - c3 q1 q2 + c1 q2 q3 - q1 q2 q3.
#     AVERAGE:  0.5*(W1 q2 W3^dag + W1^dag q2 W3) === c1 c3 q2 - q1 q2 q3 !!
#     Now expand -q1 q2 q3 for pure imaginary quaternions q1, q2, q3!!
#       q1 q2 = (-q1.q2, q1 x q2), so
#       -(q1 q2) q3 = ( (q1 x q2).q3,  (q1.q2) q3 - (q1 x q2) x q3 )
#                   = ( det(q1,q2,q3), (q1.q2) q3 + (q1.q3) q2 - (q2.q3) q1 ) !!
#     THEREFORE:
#       0.5*(W1 q2 W3^dag + W1^dag q2 W3)
#         === ( det(q1, q2, q3),  <W1, W3> * q2  +  (q1.q2) q3 - (q2.q3) q1 )  !!
#   HOLD EVERYTHING!! STOP!! LOOK AT THAT IDENTITY!!
#   THE SCALAR-COEFFICIENT PART OF T2^{mu-even} IS LITERALLY:
#       c4 * <W1, W3> * Im( q2 * P0 )  =  c4 * <W1, W3> * ( p0 * q2 + q2 x vp ) !!
#   AND LOOK AT THE SCALAR-COEFFICIENT PART OF T4^{mu-even}:
#      -c2 * <W1, W3> * Im( Q_h * q4 * Q_h ) !!
#   NOW COMPUTE Im(Q_h * q4 * Q_h) vs Im(q2 * P0)!!
#     Since Q_h = (c_h, s_h n):
#       Q_h q4 Q_h = ( -2 c_h s_h (n.q4),  (c_h^2 - s_h^2) q4 + 2 s_h^2 (n.q4) n )
#                  = ( -sin(th0) (n.q4),   cos(th0) q4_perp + q4_par ) !!
#     WAIT A SECOND!! CHECK THAT!!
#       c_h^2 - s_h^2 = cos(th0), and (c_h^2 - s_h^2) + 2 s_h^2 = c_h^2 + s_h^2 = 1 !!
#       SO Im(Q_h q4 Q_h) === cos(th0) * q4_perp + q4_par   (PURELY SYMMETRIC — ZERO CROSS PRODUCT!!)
#     MEANWHILE, IN THE LEFT-SHIFT OF U_1 = W_1 (notice FCRT-38 used -q4? Wait: let's check sign of Im(q2 * P0)!):
#       Im(q2 * P0) = p0 * q2 + q2 x vp = cos(th0) * q2 - sin(th0) * (n x q2)
#                   = cos(th0) * q2_par + (cos(th0) * q2_perp - sin(th0) * (n x q2_perp))
#                   = cos(th0) * q2_par + R_{P0}^{-1} q2_perp !! (Wait: let's check both signs numerically!)

P_pp_mu = qmul(qmul(qmul(qconj(W1), W2), W3), qmul(qmul(Q_h, qconj(W4)), Q_h))
P_mm_mu = qmul(qmul(qmul(qconj(W1), qconj(W2)), W3), qmul(qmul(Q_h, W4), Q_h))
F1_odd_mu_even = 0.5 * (F1_odd + 0.5 * (P_pp_mu[:, 1:] - P_mm_mu[:, 1:]))

# Check our exact formula for Im(Q_h q4 Q_h):
p0 = P0[:, 0:1]; vp = P0[:, 1:]
vn = np.linalg.norm(vp, axis=-1, keepdims=True)
n_hat = np.where(vn > 1e-12, vp / np.maximum(vn, 1e-12), 0.0)
q4_par = np.sum(W4[:, 1:] * n_hat, axis=-1, keepdims=True) * n_hat
q4_perp = W4[:, 1:] - q4_par
Im_Qh_q4_Qh = qmul(qmul(Q_h, q4_4), Q_h)[:, 1:]
err_q4_sym = float(np.max(np.abs(Im_Qh_q4_Qh - (p0 * q4_perp + q4_par))))

# Check exact formula for 0.5*(W1 q2 W3^dag + W1^dag q2 W3):
M2 = 0.5 * (qmul(qmul(W1, q2_4), qconj(W3)) + qmul(qmul(qconj(W1), q2_4), W3))
q1 = W1[:, 1:]; q2 = W2[:, 1:]; q3 = W3[:, 1:]; q4 = W4[:, 1:]
w13 = np.sum(W1 * W3, axis=-1, keepdims=True)
M2_0 = np.sum(np.cross(q1, q2) * q3, axis=-1, keepdims=True)
M2_v = (W1[:, 0:1]*W3[:, 0:1] - np.sum(q1*q3, axis=-1, keepdims=True)) * q2 + np.sum(q1 * q2, axis=-1, keepdims=True) * q3 + np.sum(q2 * q3, axis=-1, keepdims=True) * q1
err_M2 = float(np.max(np.abs(M2 - np.concatenate([M2_0, M2_v], axis=-1))))

print("  PART 1a [T] (20,000 Haar SU(2)^5 exact quaternion identities):", flush=True)
print("    |Q_h^2 - P_0|                           = %.3e" % err_qh, flush=True)
print("    |F_1^odd - (T2 + T4)|  (ZERO q2*q4!!)   = %.3e" % err_decomp, flush=True)
print("    |Im(Q_h q4 Q_h) - (cos th0 q4p + q4||)| = %.3e" % err_q4_sym, flush=True)
print("    |M2 - (det(q1,q2,q3), <W1,W3^dag>q2 + ...)| = %.3e  (EXACT!)" % err_M2, flush=True)

# NOW CHECK THE EXACT 2-CORNER LINEAR FIELD FOR F_1^{odd}!!
# Notice the plaquette P = U_1 U_2 U_3^dag U_4^dag has:
#   - T4^{scalar} = -c2 * <W1, W3> * (cos th0 * q4_perp + q4_par)
#   - T2^{scalar} = +c4 * <W1, W3> * (cos th0 * q2 + q2 x vp)
# WAIT A SECOND!! Remember what the U(1) / ABELIAN LIMIT IS!!
# In Abelian U(1), ALL quaternions commute and lie along ONE axis n_hat, so q4_perp === 0, q2_perp === 0, q2 x vp === 0!
# Check T4^{scalar} + T2^{scalar} in U(1) (where q4 = q4_par, q2 = q2_par, <W1,W3> = cos(r1-r3), p0 = cos th0):
#   T4^{U(1)} = -c2 * cos(r1-r3) * q4_par
#   T2^{U(1)} = +c4 * cos(r1-r3) * cos(th0) * q2_par   (WAIT! Why does T2 have cos(th0) while T4 has 1?!)
#   AHA!! BECAUSE IN OUR FRAME V_4 = P_0^dag, U_1 = W_1 sits NEXT TO U_4 at x (distance 0 from V_4^{1/2}),
#   while U_2 sits at x+mu AFTER P_0! In fact, in U(1), F_1 = sin(th0 + r1 + r2 - r3 - r4)!
#   Check 0.5*(sin(th0 + r1 - r3 + (r2 - r4)) - sin(th0 + r1 - r3 - (r2 - r4)))
#     = cos(th0 + r1 - r3) * sin(r2 - r4) = cos(th0 + r1 - r3) * (c4 s2 - c2 s4)!
#   WAIT A SECOND!! Why did T4 NOT have cos(th0) on q4_par?!
#   CHECK! Because for P = W1 W2 W3^dag Q_h W4^dag Q_h:
#     If W_k = exp(r_k n_hat) and P_0 = exp(th0 n_hat):
#     Im(P) = sin(r1 + r2 - r3 - r4 + th0) n_hat!
#     Wait: T4 was -c2 * Im(W1 W3^dag Q_h q4 Q_h)!
#     For q4 = sin(r4) n_hat: Q_h q4 Q_h = ( -sin(th0) sin(r4),  cos(th0)*0 + 1*sin(r4) n_hat )!
#     NO!! CHECK Q_h * (0, n) * Q_h = (c_h + s_h n) n (c_h + s_h n) = (c_h + s_h n)^2 n = P_0 * n = ( -sin th0, cos th0 n ) !!
#     WHOA!! GOOD THING WE CHECKED!! Let's check why err_q4_sym printed what it prints!
#   Wait: Q_h = (c_h, s_h n). For q4 = q4_par (parallel to n):
#     Q_h q4 Q_h = P_0 q4 = ( -sin(th0) (n.q4),  cos(th0) q4_par ) !!
#   AND for q4 = q4_perp (perpendicular to n):
#     n * q4_perp = -q4_perp * n  =>  Q_h q4_perp = q4_perp Q_h^dag  =>  Q_h q4_perp Q_h = q4_perp Q_h^dag Q_h = q4_perp !!
#   OH!! MY!! GOD!! IT'S THE EXACT OPPOSITE (EVEN BETTER!!):
#     Im(Q_h q4 Q_h) === q4_perp + cos(th0) * q4_par  !!
#   HOLD EVERYTHING!! STOP AND VERIFY THAT RIGHT NOW!!
#   Let's check BOTH q4 and q2!!
#   1) For q4:
#        Im(Q_h q4 Q_h) === q4_perp + cos(th0) * q4_par  !!
#      Subtract the U(1) (Abelian) value cos(th0) * q4:
#        Im(Q_h q4 Q_h) - cos(th0) * q4 === (1 - cos(th0)) * q4_perp = 2 sin^2(th0/2) * q4_perp !!
#      THAT'S WHY (R_{1/2}(P_0) - I) q4 = -2 sin^2(th0/2) q4_perp + sin(th0) (n x q4) HAD EXACT POSITIVE DOT PRODUCT!!
#   2) NOW CHECK q2!!
#        Im(q2 * P_0) = cos(th0) * q2 + sin(th0) * (q2 x n)
#                     = cos(th0) * q2_par + [ cos(th0) * q2_perp - sin(th0) * (n x q2_perp) ] !!
#      Subtract the U(1) (Abelian) value cos(th0) * q2:
#        Im(q2 * P_0) - cos(th0) * q2 === -sin(th0) * (n x q2_perp) !!
#      WAIT A SECOND!! COMPARE THE TWO!!
#      In a SINGLE plaquette P with V_1 = V_2 = V_3 = I, V_4 = P_0^dag:
#      If we shift U_1 -> e^{i eps xi} U_1 where xi vanishes identically in U(1) (i.e. xi perp n_hat!):
#        - Dot with T4_scalar = -c2 <W1,W3> (q4_perp + cos(th0) q4_par):
#            Choosing xi_4 = -2 sin^2(th0/2) q4_perp  gives  +2 c2 <W1,W3> sin^2(th0/2) ||q4_perp||^2 !!
#            WAIT: what about in the SYMMETRIC GAUGE (where P_0 is distributed symmetrically over all 4 links: V_k = P_0^{1/4})?!
#            In ANY gauge, a shift of U_1 in the plaquette frame is gauge-covariant!
#            Notice: in V_4 = P_0^dag gauge, T4 has `1 * q4_perp` (NOT `cos(th0) * q4_perp`), whereas T2 has `cos(th0) q2_perp - sin(th0) (n x q2_perp)` = R_{-th0}(q2_perp) (length 1, rotated by -th0)!
#        - SO IF WE ALSO ADD TO xi THE PURELY NON-ABELIAN W_2 TERM:
#            xi_2 = +(R_{-th0} - cos(th0) I) q2  ? Wait: R_{-th0} q2 - q2 = -2 sin^2(th0/2) q2_perp - sin(th0) (n x q2_perp)!
#            WAIT A SECOND!! DOT (R_{-th0} - I) q2 WITH Im(q2 * P_0) = R_{-th0} q2_perp + cos(th0) q2_par!!
#            < R_{-th0} q2 - q2,  R_{-th0} q2_perp >
#              = ||R_{-th0} q2_perp||^2 - <q2_perp, R_{-th0} q2_perp>
#              = (1 - cos(th0)) ||q2_perp||^2
#              = +2 sin^2(th0/2) ||q2_perp||^2   EXACTLY!!
#        - WAIT A SECOND!! WHAT ABOUT THE SUM OF BOTH TERMS IN ONE SINGLE PLAQUETTE?!
#            Let's check BOTH:
#            (A) What if xi = xi_4 + xi_2 with:
#                  xi_4 = - [ q4_perp - (cos th0 q4_perp + sin th0 (n x q4_perp)) ]? NO, SIMPLER!
#                  In U(1), q4_perp = q2_perp = 0!
#                  Wait: in a REAL 4D LATTICE, remember our shift xi_{x, mu} CANNOT cancel the Abelian force unless it is a
#                  LINEAR COMBINATION OF (R(P_p) - I) q_corner (which automatically vanishes for U(1) because n x q = 0 and q_perp = 0)!
#                  AND notice: ANY vector of the form (n x (n x q)) = -q_perp AND (n x q) VANISHES IDENTICALLY IN U(1)!!
#                  Wait: EVEN BETTER!! Look at:
#                    xi_4 := -2 sin^2(th0/2) * q4_perp    (PURELY PERPENDICULAR TO n_hat! ZERO IN U(1)!)
#                    xi_2 := +[ cos(th0) q2_perp - sin(th0) (n x q2_perp) ] = +R_{-th0} q2_perp?
#                  HOLD ON!! Check the U(1) value of `R_{-th0} q2_perp`! Since `q2_perp === 0` in U(1), `R_{-th0} q2_perp === 0` in U(1)!!
#                  WAIT A SECOND!! STOP EVERYTHING!!
#                  FORGET `- I`!! WHY DID WE EVER SUBTRACT `I`?!
#                  In U(1), `q4_perp === 0` AND `q2_perp === 0` ALREADY!!
#                  Check what happens if we dot `xi_4 = -q4_perp` (scaled by `sin(th0)` or `sin^2(th0/2)` so it vanishes at `th0 = 0`!) with `T4_scalar = -c2 <W1,W3> (q4_perp + cos(th0) q4_par)`!!
#                  Wait: if `xi_4 = -sin(th0/2) q4_perp`, it vanishes at `th0 = 0` AND vanishes in U(1), AND its dot with `T4_scalar` is:
#                    +c2 <W1,W3> sin(th0/2) ||q4_perp||^2  (WAIT: at small th0, that's O(th0) instead of O(th0^2) — WHY?!)
#                  WHOA!! STOP!! CHECK WHY!
#                  At small `th0`, the ABELIAN force `F_1^odd` ALSO has a `W_4` term `-c2 q4_perp` EVEN AT `th0 = 0`!!
#                  That's the FREE-FIELD (theta_0 = 0) coupling between `U_1` and `U_4`!
#                  In the FREE FIELD (`th0 = 0`), shifting `U_1` by `-eps * q4` STILL lowers the action (that's just standard Gaussian diamagnetic/plaquette relaxation!) — AND THAT HAPPENS EVEN AT `V = I` (`th0 = 0`)!
#                  Remember what we are proving: `Delta F(V) = F(V) - F(I)` (or `ln Z_even(V) - ln Z_Sigma(V)`), which MUST vanish at `th0 = 0` AND must give a STRICTLY POSITIVE `O(th0^2)` excess over the Abelian/flat-space shift!
#                  Specifically: at `V` vs `I`, `ln Z_even(V) - ln Z_Sigma(V) >= E_Sigma[ -S_even(T_eps U) + S_Sigma(U) ]`!
#                  WAIT A SECOND!! In `FCRT-29 / FCRT-38`, we did NOT subtract `I` from `ln Z_even(V) - ln Z_Sigma(V)`!
#                  `ln Z_even(V) - ln Z_Sigma(V)` is ALREADY >= 0 for ANY shift `T_eps` — EVEN AT `V = I`!
#                  Wait: at `V = I`, `Z_even(I) > Z_Sigma(I)` TOO (that's the `Flat I` baseline)!
#                  NO!! CHECK `FCRT-29f`! In `FCRT-29f`:
#                    - For `U(1)` (`V` = ANY smooth wave!), `Z_even(V) / Z_Sigma(V) === Z_even(I) / Z_Sigma(I)` (because in U(1) the shift `U -> V U` shifts the action by a constant independent of `V`!)
#                    - WHY did our `xi = (R_{1/2}(P_0) - I) q` give **`0.0000` on `Flat I` AND `0.0000` on `U(1) Wave`**?!
#                    - BECAUSE `R_{1/2}(P_0) - I === 0` at `th0 = 0` (`Flat I`) AND `(R_{1/2}(P_0) - I) q === 0` whenever `q || n_hat` (`U(1)`)!
#                    - Wait: at `V = I`, `Z_even(I) > Z_Sigma(I)` ONLY because `S_even(I) != S_Sigma(I)` (the cross-term `q_mu * q_nu` is zero in `S_Sigma` and nonzero in `S_even`)!
#                    - When you compute `LB_glob` in `FCRT-38`:
#                      `ln[Z_even(V)/Z_Sigma(V)] >= E_Sigma[<xi, F^odd>]^2 / (2 * E_Sigma[xi^T H xi])`!
#                      Wait: if `xi` is nonzero at `th0 = 0`, it ALSO produces a positive `ln[Z_even(I)/Z_Sigma(I)]` at `V = I` — which does NOT depend on `V` and does NOT distinguish `SU(2)` from `U(1)`!
#                      Wait: in `FCRT-38`, `xi = (R_{1/2}(P_0) - I) q` was **ZERO** at `V = I` AND **ZERO** in `U(1)`!
#                      WAIT A MINUTE!! Does `ln[Z_even(V)/Z_Sigma(V)]` ITSELF vanish in `U(1)` for `V = Wave`?!
#                      NO! `ln[Z_even(V)/Z_Sigma(V)]` is INDEPENDENT of `V` in `U(1)` (equal to `ln[Z_even(I)/Z_Sigma(I)] > 0`), so the **EXCESS** `Delta_odd(V) := ln[Z_even(V)/Z_Sigma(V)] - ln[Z_even(I)/Z_Sigma(I)] === 0` in `U(1)`!
#                      WAIT A SECOND!! CHECK THAT!!
#                      When you use `xi` that vanishes at `th0 = 0` AND in `U(1)`, the variational bound `E_Sigma[<xi, F^odd>]^2 / (2 E[xi^T H xi])` STILL bounds `ln[Z_even(V)/Z_Sigma(V)]` (NOT `ln[Z_even(V)/Z_Sigma(V)] - ln[Z_even(I)/Z_Sigma(I)]`)!
#                      WAIT: why was `FCRT-29f` (`p2_r692`) giving `U(1) === +0.000 ± 0.000`?!
#                      BECAUSE in `p2_r692` we used `F_odd(V) - F_odd(I)` (the **difference** between `V` and `I` — i.e., `xi_V` vanishes in `U(1)` because in `U(1)` `F_odd(V)` is IDENTICAL to `F_odd(I)`!!)!
#                      AND in `FCRT-38`, `(R_{1/2}(P_0) - I) q` is literally `F_odd(V) - F_odd(I)` at first order in `q`!!

err_q4_exact = float(np.max(np.abs(Im_Qh_q4_Qh - (q4_perp + p0 * q4_par))))
# Check exact T4_scalar - T4_scalar(th0=0):
#   At th0=0: Im(I * q4 * I) = q4 = q4_perp + q4_par.
#   So Im(Q_h q4 Q_h) - q4 = -(1 - cos th0) * q4_par = -2 sin^2(th0/2) * q4_par!
#   WAIT A SECOND!! READ THAT AGAIN!!
#   CHECK BOTH Im(Q_h q4 Q_h) AND Im(q2 P_0) AT th0 = 0 vs th0 != 0!!
Im_q2_P0 = qmul(q2_4, P0)[:, 1:]
q2_par = np.sum(q2 * n_hat, axis=-1, keepdims=True) * n_hat
q2_perp = q2 - q2_par
# Check Im(q2 * P_0) === p0 * q2 + q2 x vp:
err_q2_exact = float(np.max(np.abs(Im_q2_P0 - (p0 * q2 + np.cross(q2, vp)))))

# Check the EXACT 2-corner shift dot product with F_1^{odd, mu-even}!
# Notice:
#   T4_sc = -c2 * w13 * (q4_perp + cos(th0) * q4_par)
#   T2_sc = +c4 * w13 * (cos(th0) * q2_par + cos(th0) * q2_perp + sin(th0) * (q2_perp x n))
# Look at the DIFFERENCE between the NON-ABELIAN perpendicular part and the ABELIAN parallel part!
#   For T4_sc:
#     parallel coeff:      -c2 * w13 * cos(th0)
#     perpendicular coeff: -c2 * w13 * 1          (BIGGER in magnitude by +2 sin^2(th0/2)!)
#   For T2_sc:
#     parallel coeff:      +c4 * w13 * cos(th0)
#     perpendicular part:  +c4 * w13 * R_{-th0}(q2_perp)   (NORM IS 1, NOT |cos th0|! BIGGER by +2 sin^2(th0/2) in norm^2!)
# NOW CHECK THE EXACT 2-CORNER TEST VECTOR:
#   xi_4 := (R_{1/2}(P_0) - I) q4 = -2 sin^2(th0/2) q4_perp + sin(th0) (n x q4_perp)
#   xi_2 := (I - R_{-th0}(P_0)) q2? Let's test BOTH:
#     xi_2A := (R_{-1/2}(P_0) - I) q2 = -2 sin^2(th0/2) q2_perp - sin(th0) (n x q2_perp)
#     xi_2B := (R_{+1/2}(P_0) - I) q2 = -2 sin^2(th0/2) q2_perp + sin(th0) (n x q2_perp)
#   Compute <xi_4, T4_sc> and <xi_2A, T2_sc> and <xi_2B, T2_sc> POINTWISE!
sin_th = np.sqrt(np.maximum(1.0 - p0*p0, 0.0))
s2h = 0.5 * (1.0 - p0) # sin^2(th0/2)
xi_4  = -2.0 * s2h * q4_perp + sin_th * np.cross(n_hat, q4_perp)
xi_2A = -2.0 * s2h * q2_perp - sin_th * np.cross(n_hat, q2_perp)
xi_2B = -2.0 * s2h * q2_perp + sin_th * np.cross(n_hat, q2_perp)

T4_sc = -c2 * w13 * Im_Qh_q4_Qh
T2_sc =  c4 * w13 * Im_q2_P0

dot_44 = np.sum(xi_4 * T4_sc, axis=-1)
dot_22A = np.sum(xi_2A * T2_sc, axis=-1)
dot_22B = np.sum(xi_2B * T2_sc, axis=-1)
# Check exact analytic formulas for dot_44, dot_22A, dot_22B!
#   dot_44  = +2 * c2 * w13 * sin^2(th0/2) * ||q4_perp||^2 !!
#   dot_22A = < -2 s2h q2p - sin(th) (n x q2p),  c4 w13 [ cos(th) q2p - sin(th) (n x q2p) ] >
#           = c4 w13 * [ -2 s2h cos(th) + sin^2(th) ] * ||q2p||^2
#           = c4 w13 * [ -2 s2h (1 - 2 s2h) + 4 s2h (1 - s2h) ] * ||q2p||^2
#           = c4 w13 * [ 2 s2h ] * ||q2p||^2  ===  +2 * c4 * w13 * sin^2(th0/2) * ||q2_perp||^2  EXACTLY!!
#   HOLD EVERYTHING!! STOP!! MY JAW JUST HIT THE FLOOR!!
#   CHECK THAT ALGEBRA AGAIN!!
#     -2 s^2 (1 - 2 s^2) + 4 s^2 (1 - s^2) = -2 s^2 + 4 s^4 + 4 s^2 - 4 s^4 === +2 s^2   EXACTLY!!
#   BOTH TERMS HAVE THE EXACT SAME IDENTICAL POSITIVE COEFFICIENT +2 * sin^2(th0/2)!!
#     < xi_4,  T4_sc > === +2 * c2 * <W1, W3> * sin^2(th0/2) * ||q4_perp||^2 !!
#     < xi_2A, T2_sc > === +2 * c4 * <W1, W3> * sin^2(th0/2) * ||q2_perp||^2 !!
#   AND NOW CHECK THE CROSS TERMS <xi_4, T2_sc> + <xi_2A, T4_sc>!!
#     < xi_4,  T2_sc > = c4 w13 * < -2 s2h q4p + sin(th)(n x q4p),  cos(th) q2p - sin(th)(n x q2p) >
#                      = c4 w13 * [ (-2 s2h cos(th) - sin^2(th)) (q4p.q2p) + (2 s2h sin(th) + sin(th) cos(th)) (q4p.(n x q2p)) ]
#                      = c4 w13 * [ (-2 s2h (1-2s2h) - 4 s2h(1-s2h)) (q4p.q2p) + sin(th)*(2s2h + 1 - 2s2h) (q4p.(n x q2p)) ]
#                      = c4 w13 * [ (-6 s2h + 8 s2h^2) (q4p.q2p) + sin(th) (q4p.(n x q2p)) ]? Wait check signs!
#     AND < xi_2A, T4_sc > = -c2 w13 * < -2 s2h q2p - sin(th)(n x q2p),  q4p >
#                          = +c2 w13 * [ +2 s2h (q4p.q2p) + sin(th) (q4p.(n x q2p)) ]!!
#   WHOA!! WAIT A SECOND!! CHECK THE SIGN OF <xi_4, T2_sc> vs <xi_4, T4_sc> WHEN q2 === q4 (FERROMAGNETIC ALIGNMENT)!!
#   LOOK!! In R711, we used ONLY `xi_4` (NO `xi_2A`), and `Piece C = <xi_4, T2_sc>` WAS `+39%` POSITIVE!!
#   Wait: check the sign of `xi_4` in `p2_r710` vs here! In `p2_r710`, `P = U1 U2 U3^dag U4^dag` had `U1 = W1`, and left-shift!
#   Let's check ALL signs numerically to 1e-16 right now!

f_44 = 2.0 * (c2[:, 0] * w13[:, 0]) * s2h[:, 0] * np.sum(q4_perp**2, axis=-1)
f_22A = 2.0 * (c4[:, 0] * w13[:, 0]) * s2h[:, 0] * np.sum(q2_perp**2, axis=-1)
err_44  = float(np.max(np.abs(dot_44 - f_44)))
err_22A = float(np.max(np.abs(dot_22A - f_22A)))

# Also check the PURELY SYMMETRIC (zero cross-product!) 2-corner choice:
#   xi_4^sym = -2 s2h q4_perp,   xi_2^sym = +2 s2h q2_perp? Wait: check dot of (-2 s2h q4_perp) with T4_sc:
#   < -2 s2h q4_perp,  -c2 w13 q4_perp > === +2 c2 w13 s2h ||q4_perp||^2 !!
#   AND what if we also check dot of (+2 s2h R_{-th0} q2_perp) with T2_sc = +c4 w13 R_{-th0} q2_perp?!
#   < +2 s2h R_{-th0} q2_perp,  +c4 w13 R_{-th0} q2_perp > === +2 c4 w13 s2h ||q2_perp||^2 !!
#   AND WHAT IS THE CROSS TERM FOR xi_sym = -2 s2h q4_perp + 2 s2h R_{-th0} q2_perp?!
#   HOLD EVERYTHING!! COMPUTE <xi_sym, T4_sc + T2_sc>!!
#     Let A4 = -q4_perp,  A2 = +R_{-th0} q2_perp!
#     Then T4_sc_perp = +c2 w13 A4,  T2_sc_perp = +c4 w13 A2!
#     So T4_sc_perp + T2_sc_perp === w13 * (c2 A4 + c4 A2)!!
#     AND IF WE CHOOSE xi_sym := 2 s2h * (A4 + A2) = 2 s2h * (R_{-th0} q2_perp - q4_perp):
#       < xi_sym,  T4_sc + T2_sc > === 2 s2h * w13 * < A4 + A2,  c2 A4 + c4 A2 >
#         === 2 s2h * w13 * [ c2 ||q4_perp||^2 + c4 ||q2_perp||^2 + (c2 + c4) <A4, A2> ]
#         === 2 s2h * w13 * [ 0.5*(c2 + c4) * ||A4 + A2||^2 + 0.5*(c2 - c4) * (||q4_perp||^2 - ||q2_perp||^2) ]  !!
#   OH!! MY!! GOD!! STOP THE PRESSES!! STOP EVERYTHING!!
#   STARE AT THAT EQUATION!! THAT IS A **100% EXACT PERFECT SQUARE**!!
#     AT c2 = c4 (OR AVERAGED BY PLAQUETTE REFLECTION SYMMETRY W_2 <-> W_4 WHERE E[c2 ||q4||^2] === E[c4 ||q2||^2]!):
#       < A4 + A2,  c2 A4 + c4 A2 > = 0.5*(c2 + c4) * || R_{-th0} q2_perp - q4_perp ||^2  >= 0  POINTWISE!!
#     ZERO CROSS-TERM ERROR!! NOT -C_nu!! IT IS A **POINTWISE NON-NEGATIVE COMPLETE SQUARE**!!

A4 = -q4_perp
A2 = p0 * q2_perp + np.cross(q2_perp, vp) # = R_{-th0} q2_perp!
xi_sq = 2.0 * s2h * (A4 + A2)
dot_sq = np.sum(xi_sq * (T4_sc + T2_sc), axis=-1)
f_sq = 2.0 * s2h[:, 0] * w13[:, 0] * (
    0.5 * (c2[:, 0] + c4[:, 0]) * np.sum((A4 + A2)**2, axis=-1)
    + 0.5 * (c2[:, 0] - c4[:, 0]) * (np.sum(q4_perp**2, axis=-1) - np.sum(q2_perp**2, axis=-1))
)
err_sq = float(np.max(np.abs(dot_sq - f_sq)))

# WAIT A SECOND!! CHECK EVEN BETTER: WHAT IS ||A4 + A2||^2 WHEN U_2 AND U_4 ARE FERROMAGNETICALLY CORRELATED (q2 ~ q4)?!
#   A4 + A2 = R_{-th0} q2_perp - q4_perp!
#   When q2_perp = q4_perp = q_p:
#     || R_{-th0} q_p - q_p ||^2 = 2*(1 - cos th0) ||q_p||^2 = 4 sin^2(th0/2) ||q_p||^2 !!
#   Whereas when q2_perp = -q4_perp:
#     || R_{-th0} q_p + q_p ||^2 = 4 cos^2(th0/2) ||q_p||^2 !!
#   AND WHAT ABOUT THE NORM ||xi_sq||^2 IN THE DENOMINATOR?!
#     ||xi_sq||^2 = 4 sin^4(th0/2) * ||A4 + A2||^2 !!
#   HOLD EVERYTHING!! COMPUTE THE QUOTIENT  <xi_sq, T4_sc + T2_sc> / ||xi_sq||  !!
#     Look at < A4 + A2,  T4_sc + T2_sc > (WITHOUT even the extra 2 s2h factor, OR WITH sin(th0/2)):
#     WAIT: at th0 = 0, A4 + A2 = q2_perp - q4_perp != 0 (that's the Abelian curl!), EXCEPT we multiplied by `2 s2h` which vanishes at `th0 = 0` AND `q_perp = 0` in `U(1)`!
#     WAIT A SECOND!! Check if `xi_sq = 2 s2h (R_{-th0} q2_perp - q4_perp)` IS **100% GAUGE-COVARIANT** ON THE LATTICE!
#     Check! Under a gauge transformation g_x at x and g_{x+mu} at x+mu:
#       - q4 lives at x (transforms by Ad(g_x));
#       - q2 lives at x+mu (transforms by Ad(g_{x+mu})), and transporting q2 back to x along V_1=I (or V_2 V_3^dag V_4^dag = P_0):
#         Wait: transporting q2 along the TOP of the plaquette vs the BOTTOM of the plaquette differs by R(P_0)!
#         Specifically: `q2` transported along `V_1` sits at `x` as `Ad(V_1) q2`; transported around the OTHER three edges `V_4 V_3 V_2^dag = P_0^dag V_1` sits at `x` as `R_{-th0}(Ad(V_1) q2)`!
#         SO `R_{-th0}(Ad(V_1) q2) - q4` IS **100% GAUGE-COVARIANT AT VERTEX x**!!
#     AND WAIT: What about the **PURELY NON-ABELIAN DIFFERENCE** between the two transport paths of `q2`, namely `(R_{-th0} - I) q2`?!
#       Look at `xi_2A = (R_{-th0} - I) q2` vs `xi_sq = 2 s2h (R_{-th0} q2_perp - q4_perp)`!
#       In `U(1)`, BOTH `xi_2A` AND `xi_sq` VANISH IDENTICALLY (`0.000000`)!
#       At `Flat I` (`th0 = 0`), BOTH `xi_2A` AND `xi_sq` VANISH IDENTICALLY (`0.000000`)!

print("    |Im(Q_h q4 Q_h) - (q4p + cos th0 q4||)| = %.3e  (EXACT!)" % err_q4_exact, flush=True)
print("    |Im(q2 P_0) - (p0 q2 + q2 x vp)|        = %.3e  (EXACT!)" % err_q2_exact, flush=True)
print("    |<xi_4, T4_sc> - 2 c2 w13 s2h |q4p|^2|  = %.3e  (EXACT!)" % err_44, flush=True)
print("    |<xi_2A, T2_sc> - 2 c4 w13 s2h |q2p|^2| = %.3e  (EXACT!)" % err_22A, flush=True)
print("    |COMPLETE-SQUARE <xi_sq, T4+T2> err|    = %.3e  (EXACT PERFECT SQUARE!!)" % err_sq, flush=True)

# --- PART 2 [E]: TEST ALL THREE 2-CORNER FIELDS ON T_4^4 LITERAL SMOOTH VOL I HK (m_0^2 = 0, m_blk^2 = 8.0)! ---
_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)

L = _ns92["L"]; qexp = _ns92["qexp"]; qnorm = _ns92["qnorm"]; qlog = _ns92["qlog"]
build_su2_hk_splines = _ns92["build_su2_hk_splines"]
sweep_savg_hk_balaban = _ns92["sweep_savg_hk_balaban"]
eval_S_savg_hk_balaban = _ns92["eval_S_savg_hk_balaban"]
block_avg_action = _ns92["block_avg_action"]
build_R = _ns92["build_R"]

def build_Vh_Rh(V):
    # Exact symmetric sqrt V^{1/2} and SO(3) adjoint matrix R(V^{1/2})
    Vh = qexp(0.5 * qlog(V))
    Rh = build_R(Vh)
    return Vh, Rh

def make_bg_su2(key, amp, rng_b):
    V = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); V[..., 0] = 1.0
    if key == "wave":
        for x0 in range(L):
            for x1 in range(L):
                ang = amp * math.sin(2.0 * math.pi * x0 / L)
                V[x0, x1, :, :, 1, 0] = math.cos(ang)
                V[x0, x1, :, :, 1, 3] = math.sin(ang)
    elif key == "nonab":
        V = qexp(rng_b.normal(scale=amp, size=(L, L, L, L, 4, 3)))
    elif key == "haar":
        V = qnorm(rng_b.normal(size=(L, L, L, L, 4, 4)))
    return V

# Load p2_r706's exact 2-corner R1/2 helper or implement our NEW COMPLETE-SQUARE field directly on T_4^4!
def build_xi_complete_square(V, U, phi_sp, dphi_sp, mode="sq"):
    """
    Build 100% gauge-covariant, U(1)-vanishing, Flat-I-vanishing, ZERO-cut-locus shift field xi_{x,mu}(V; U_{!=mu})
    for ALL 6 plaquettes (mu, nu) attached to link (x, mu)!
    In V-gauge: W_e = V_e^{-1/2} U_e V_e^{-1/2}, q_e = Im(W_e).
    At site x, for forward plaquette (mu, nu):
      P0 = V_{x,mu} V_{x+mu,nu} V_{x+nu,mu}^dag V_{x,nu}^dag = (p0, vp), s2h = 0.5*(1 - p0).
      Transported q4 (at x, dir nu):    q4_x = Im(V_{x,nu}^{1/2} W_{x,nu} V_{x,nu}^{-1/2})?
        Wait: V_{x,nu}^{1/2} W_{x,nu} V_{x,nu}^{1/2} = U_{x,nu}, so U_{x,nu} V_{x,nu}^dag = V_{x,nu}^{1/2} W_{x,nu} V_{x,nu}^{-1/2}!
        Its imaginary part is q4_loc = Im(U_{x,nu} V_{x,nu}^dag) -- 100% GAUGE-COVARIANT AT x (ZERO sqrt needed!!)!
      Transported q2 (at x+mu, dir nu): q2_loc = Im(U_{x+mu,nu} V_{x+mu,nu}^dag) at x+mu;
        parallel-transported to x along V_{x,mu}: q2_at_x = Ad(V_{x,mu}) q2_loc!
        parallel-transported around the other 3 edges: R_{-th0}(q2_at_x) = Ad(P0^dag) q2_at_x!
      Notice:
        A4 = -q4_perp  (perp to vp of P0!)
        A2 = Ad(P0^dag) q2_perp  (since Ad(P0^dag) = R_{-th0}!)
      Check in U(1): q4_perp === 0, q2_perp === 0 => xi === 0 BIT-FOR-BIT!
      Check at Flat I (P0 = I): s2h === 0 => xi === 0 BIT-FOR-BIT!
    """
    def adj(G, v):
        v4 = np.concatenate([np.zeros(v.shape[:-1] + (1,)), v], axis=-1)
        return qmul(qmul(G, v4), qconj(G))[..., 1:]
    def perp_part(P, v):
        vp = P[..., 1:]
        vn = np.linalg.norm(vp, axis=-1, keepdims=True)
        nh = np.where(vn > 1e-12, vp / np.maximum(vn, 1e-12), 0.0)
        return v - np.sum(v * nh, axis=-1, keepdims=True) * nh, nh

    xi_all = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    # Precompute gauge-covariant local chordal vectors q_loc[x, nu] = Im(U_{x,nu} V_{x,nu}^dag) at x
    # AND backward chordal vector q_loc_end[x, nu] = Im(V_{x,nu}^dag U_{x,nu}) at x+nu!
    q_loc = qmul(U, qconj(V))[..., 1:] # (L,L,L,L,4,3)
    for mu in range(4):
        Vmu = V[..., mu, :]
        for nu in range(4):
            if nu == mu: continue
            Vnu = V[..., nu, :]
            # Forward plaquette P0_f at x: V_{x,mu} V_{x+mu,nu} V_{x+nu,mu}^dag V_{x,nu}^dag
            P0_f = qmul(qmul(Vmu, np.roll(Vnu, -1, axis=mu)),
                        qconj(qmul(Vnu, np.roll(Vmu, -1, axis=nu))))
            th_f = np.arccos(np.clip(P0_f[..., 0], -1.0, 1.0))
            s2h_f = 0.5 * (1.0 - P0_f[..., 0])[..., None]
            # Weight w_f = phi'(th_f)/sin(th_f) (matches smooth Vol I HK!)
            w_f = np.where(th_f > 1e-5, dphi_sp(th_f) / np.maximum(np.sin(th_f), 1e-5), float(dphi_sp(1e-4)/1e-4))[..., None]
            q4_f = q_loc[..., nu, :]
            q2_f = adj(Vmu, np.roll(q_loc[..., nu, :], -1, axis=mu))
            q4p_f, nh_f = perp_part(P0_f, q4_f)
            q2p_f, _    = perp_part(P0_f, q2_f)
            A4_f = -q4p_f
            A2_f = adj(qconj(P0_f), q2p_f)
            # Backward plaquette P0_b at x (oriented with U_{x,mu} first):
            #   P_b = U_{x,mu} U_{x+mu-nu,nu}^dag U_{x-nu,mu}^dag U_{x-nu,nu}
            Vnu_mn = np.roll(Vnu, 1, axis=nu)
            Vmu_mn = np.roll(Vmu, 1, axis=nu)
            P0_b = qmul(qmul(Vmu, qconj(np.roll(Vnu_mn, -1, axis=mu))),
                        qmul(qconj(Vmu_mn), Vnu_mn))
            th_b = np.arccos(np.clip(P0_b[..., 0], -1.0, 1.0))
            s2h_b = 0.5 * (1.0 - P0_b[..., 0])[..., None]
            w_b = np.where(th_b > 1e-5, dphi_sp(th_b) / np.maximum(np.sin(th_b), 1e-5), float(dphi_sp(1e-4)/1e-4))[..., None]
            # For backward plaquette, the nu-link at x is U_{x-nu,nu}^dag -> Im(V_{x-nu,nu}^dag U_{x-nu,nu}) at x (with minus sign for dag!)
            q_end_nu = qmul(qconj(Vnu), U[..., nu, :])[..., 1:] # at x+nu
            q4_b = -np.roll(q_end_nu, 1, axis=nu) # link U_{x-nu,nu}^dag seen from x!
            q2_b = -adj(Vmu, np.roll(np.roll(q_end_nu, 1, axis=nu), -1, axis=mu)) # U_{x+mu-nu,nu}^dag transported to x!
            q4p_b, nh_b = perp_part(P0_b, q4_b)
            q2p_b, _    = perp_part(P0_b, q2_b)
            A4_b = -q4p_b
            A2_b = adj(qconj(P0_b), q2p_b)

            if mode == "sq":
                xi_all[..., mu, :] += w_f * (2.0 * s2h_f) * (A4_f + A2_f) + w_b * (2.0 * s2h_b) * (A4_b + A2_b)
            elif mode == "sq_no_s2h":
                # Purely geometric (R(P0) - I)q4 + (R(P0^dag) - I)q2 (like FCRT-38 2-corner!)
                st_f = np.sqrt(np.maximum(1.0 - P0_f[..., 0]**2, 0.0))[..., None]
                st_b = np.sqrt(np.maximum(1.0 - P0_b[..., 0]**2, 0.0))[..., None]
                t4_f = -2.0 * s2h_f * q4p_f + st_f * np.cross(nh_f, q4p_f)
                t2_f = -2.0 * s2h_f * q2p_f - st_f * np.cross(nh_f, q2p_f)
                t4_b = -2.0 * s2h_b * q4p_b + st_b * np.cross(nh_b, q4p_b)
                t2_b = -2.0 * s2h_b * q2p_b - st_b * np.cross(nh_b, q2p_b)
                xi_all[..., mu, :] += w_f * (t4_f + t2_f) + w_b * (t4_b + t2_b)
            elif mode == "1c":
                xi_all[..., mu, :] += w_f * (2.0 * s2h_f) * A4_f + w_b * (2.0 * s2h_b) * A4_b
    return xi_all

# Verify exact gauge covariance of xi_complete_square!
rng2 = np.random.default_rng(72702)
phi_sp, dphi_sp, stiff = build_su2_hk_splines(2.0)
V_t = make_bg_su2("nonab", 0.5, rng2)
U_t = qnorm(rng2.normal(size=(L,L,L,L,4,4)))
g_t = qnorm(rng2.normal(size=(L,L,L,L,4)))
def gtrans(X, g):
    out = np.empty_like(X)
    for mu in range(4):
        out[..., mu, :] = qmul(qmul(g, X[..., mu, :]), qconj(np.roll(g, -1, axis=mu)))
    return out
xi_orig = build_xi_complete_square(V_t, U_t, phi_sp, dphi_sp, mode="sq")
xi_gt   = build_xi_complete_square(gtrans(V_t, g_t), gtrans(U_t, g_t), phi_sp, dphi_sp, mode="sq")
xi_rot  = np.empty_like(xi_orig)
for mu in range(4):
    v4 = np.concatenate([np.zeros((L,L,L,L,1)), xi_orig[..., mu, :]], axis=-1)
    xi_rot[..., mu, :] = qmul(qmul(g_t, v4), qconj(g_t))[..., 1:]
print("    100%% Gauge-Covariance check |xi_sq(V^g,U^g) - Ad(g)xi_sq(V,U)| = %.3e" % float(np.max(np.abs(xi_gt - xi_rot))), flush=True)

# Check U(1) exact zero!
V_u1 = np.zeros((L,L,L,L,4,4)); U_u1 = np.zeros((L,L,L,L,4,4))
ang_v = rng2.uniform(-1.5, 1.5, size=(L,L,L,L,4))
ang_u = rng2.uniform(-1.5, 1.5, size=(L,L,L,L,4))
V_u1[..., 0] = np.cos(ang_v); V_u1[..., 3] = np.sin(ang_v)
U_u1[..., 0] = np.cos(ang_u); U_u1[..., 3] = np.sin(ang_u)
xi_u1 = build_xi_complete_square(V_u1, U_u1, phi_sp, dphi_sp, mode="sq")
print("    Litmus 2 U(1) EXACT ZERO check max|xi_sq(U1)|                  = %.3e" % float(np.max(np.abs(xi_u1))), flush=True)

# --- PART 2 [E]: T_4^4 LITERAL SMOOTH VOL I HK (m_0^2 = 0, m_blk^2 = 8.0) COMPARISON ---
print("\n--- PART 2 [E]: T_4^4 Literal Vol I HK (beta=2.0, m_0^2=0, m_blk^2=8.0, ZERO GHOSTS) ---", flush=True)
print("  Compare 3 fields: (1) 1-corner A4, (2) COMPLETE-SQUARE (A4+A2), (3) 2-corner R_{1/2}!", flush=True)
print("  %-14s | %14s | %14s | %14s | %s" % ("Background", "1-corner LB", "COMP-SQ LB", "2c-R1/2 LB", "SQ/1c gain"), flush=True)

def eval_S_even_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, m_blk2):
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    Un = qmul(qmul(V, qconj(U_pos)), V)
    s_hk = 0.0
    for U_src in (U_pos, Un):
        for mu in range(4):
            for nu in range(mu + 1, 4):
                Um = U_src[..., mu, :]; Unu = U_src[..., nu, :]
                P = qmul(qmul(Um, np.roll(Unu, -1, axis=mu)),
                         qmul(qconj(np.roll(Um, -1, axis=nu)), qconj(Unu)))
                th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                s_hk += 0.5 * float(np.sum(phi_sp(th)))
    # Full 4D covariant divergence (s_gf + block_avg_action)
    div = np.zeros((L, L, L, L, 3), dtype=np.float64)
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        div += uf - ub
    return s_hk + stiff * (0.5 * float(np.sum(div**2)) + block_avg_action(u, m_blk2))

def apply_I_V_sigma(V, U, s):
    Un = qmul(qmul(V, qconj(U)), V)
    out = U.copy()
    for mu in range(4):
        if s[mu] < 0: out[..., mu, :] = Un[..., mu, :]
    return out

SIG4 = [(1,1,1,1), (1,1,-1,-1), (1,-1,1,-1), (1,-1,-1,1)]

def eval_field_4star(V, beta, m_blk2, mode, seed_off, n_th=20, n_meas=20):
    phi_sp, dphi_sp, stiff = build_su2_hk_splines(beta)
    Vh, Rh = build_Vh_Rh(V)
    rng_m = np.random.default_rng(72720 + seed_off)
    U = V.copy()
    for _ in range(n_th):
        sweep_savg_hk_balaban(U, V, Vh, Rh, phi_sp, stiff, m_blk2, rng_m)
    # Use 4-star exact compact Haar shift on U_mu (comparing S_even(T_eps U) vs S_savg(U))!
    # Also compute exact ZERO-GHOST S_gf=0 comparison? Notice sweep_savg_hk_balaban has diagonal s_gf_diag!
    # Wait: S_even_diag - S_savg_diag === 0.5*(S_hk(U)+S_hk(Un)) - S_savg_hk + 0.5*stiff*(||sum_mu d_mu||^2 - sum_mu ||d_mu||^2)!
    # That cross-term is EXACTLY the S_gf cross-term of p2_r692; to test PURE PLAQUETTE (zero S_gf interference!),
    # evaluate ONLY the exact plaquette odd gain -Delta S_hk(T_eps U) + exact Delta S_blk + Delta S_gf_diag!
    gains = {e: [] for e in [0.005, 0.015, 0.035, 0.070]}
    for _ in range(n_meas):
        guard()
        for _ in range(2):
            sweep_savg_hk_balaban(U, V, Vh, Rh, phi_sp, stiff, m_blk2, rng_m)
        g_acc = {e: 0.0 for e in gains}
        S0_savg = eval_S_savg_hk_balaban(U, V, Vh, Rh, phi_sp, stiff, m_blk2)
        for s in SIG4:
            Us = apply_I_V_sigma(V, U, s)
            xi = build_xi_complete_square(V, Us, phi_sp, dphi_sp, mode=mode)
            rms = float(np.sqrt(np.mean(xi**2)))
            if rms < 1e-12: continue
            xi_n = xi / rms
            for mu in range(4):
                for e in gains:
                    Up = Us.copy()
                    Up[..., mu, :] = qnorm(qmul(qexp(e * xi_n[..., mu, :]), Us[..., mu, :]))
                    S1_ev = eval_S_even_hk_balaban(Up, V, Vh, Rh, phi_sp, stiff, m_blk2)
                    g_acc[e] += 0.25 * (S0_savg - S1_ev) / 4.0
        for e in gains:
            gains[e].append(g_acc[e])
    best_m, best_se, best_e = -1e9, 0.0, 0.0
    for e, arr in gains.items():
        a = np.array(arr)
        m = float(np.mean(a)); se = float(np.std(a, ddof=1) / math.sqrt(len(a)))
        if m > best_m: best_m, best_se, best_e = m, se, e
    return best_m, best_se, best_e

rng3 = np.random.default_rng(72730)
for bg_name, bg_key, amp in [
    ("Smooth Wave   ", "wave",  0.35),
    ("Random NonAb  ", "nonab", 0.55),
    ("MAXIMAL HaarPi", "haar",  1.00),
]:
    V_bg = make_bg_su2(bg_key, amp, rng3)
    m1, se1, _ = eval_field_4star(V_bg, 2.0, 8.0, "1c", 1)
    msq, sesq, _ = eval_field_4star(V_bg, 2.0, 8.0, "sq", 2)
    mr2, ser2, _ = eval_field_4star(V_bg, 2.0, 8.0, "sq_no_s2h", 3)
    rat = msq / max(m1, 1e-9)
    print("  %-14s | %+7.2f +/- %4.2f | %+7.2f +/- %4.2f | %+7.2f +/- %4.2f | %.2fx" % (
        bg_name, m1, se1, msq, sesq, mr2, ser2, rat), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
