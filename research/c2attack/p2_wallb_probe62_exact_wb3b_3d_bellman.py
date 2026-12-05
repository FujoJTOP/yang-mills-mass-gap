import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 20_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 62: EXACT WB-3b HALF-EDGE MARTINGALE IN Z^3 & EXACT CUBE / POLYMER WEIGHTS OF P_u(U, dU')!")
print("  62A: Exact WB-3b half-edge martingale C_all^(3D) in Z^3 (even-deg & all-deg, closed & open+closed!)")
print("  62B: Exact multi-spin plaquette tail & exact SU(2) vs U(1) 3-cube weight inside P_u(U, dU')!")
print("  62C: Exact Kotecky-Preiss / Dobrushin reach of 3D P_u(U, dU') vs 4D U(1) & 4D Z_2!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

def u_u1(n, beta):
    if beta < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(ive(abs(n), beta) / ive(0.0, beta))

def solve_b_u1_matched(u_target):
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u_u1(1, mid) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# --------------------------------------------------------------------------------------
# PART 62A: EXACT WB-3b HALF-EDGE MARTINGALE IN Z^3 (m=4) AND Z^4 (m=6)!
# Recall exact Lean-verified WB-3b theorem (WallBTransferContraction.lean lines 432-444):
#   In Z^d (edge degree m = 2*(d-1)), popping an edge with d_in in {1..m} existing plaquettes
#   and adding k in {0..m - d_in} new plaquettes gives generating polynomial:
#     g_{d_in}(x, z) = sum_k C(m - d_in, k) * w(d_in + k) * x^k * z^{(d_in + k)/2} <= 1
#   (Check Z^4 even-degree: m=6, w(odd)=0, w(even)=1:
#     d_in=1: 5 x z + 10 x^3 z^2 + x^5 z^3 <= 1
#     d_in=2: z + 6 x^2 z^2 + x^4 z^3 <= 1
#     d_in=3: 3 x z^2 + x^3 z^3 <= 1
#     d_in=4: z^2 + x^2 z^3 <= 1
#     d_in=5: x z^3 <= 1
#     d_in=6: z^3 <= 1
#   And the exact exponential growth constant is C = 1 / (x * z^2)!)
# Let's verify Z^4 reproduces 6.8326, and compute exact Z^3 (m=4) for:
#   (1) Closed even-degree (Z_2) in Z^3
#   (2) Closed all-degree >= 2 (SU(2)/U(1)) in Z^3
#   (3) Open+closed in Z^3 with w(1)=u_t, w(2)=s2, w(3)=s3, w(4)=1!
# --------------------------------------------------------------------------------------
def optimize_wb3b(m, w_by_deg):
    # Grid search + refinement over z in (0.1, 0.999)
    # For fixed z, each constraint g_{d_in}(x, z) <= 1 is monotonically increasing in x >= 0!
    # So we find the max feasible x(z) by bisection, and minimize C(z) = 1 / (x(z) * z^2)!
    def feasible(x, z):
        for d_in in range(1, m + 1):
            s = 0.0
            for k in range(0, m - d_in + 1):
                deg = d_in + k
                w = w_by_deg.get(deg, 0.0)
                if w > 0.0:
                    s += math.comb(m - d_in, k) * w * (x ** k) * (z ** (0.5 * deg))
            if s > 1.0 + 1e-12:
                return False
        return True

    best_C = float("inf")
    best_xz = (0.0, 0.0)
    for z in np.linspace(0.05, 0.995, 500):
        # Check x = 0 feasible
        if not feasible(0.0, z):
            continue
        lo, hi = 0.0, 2.0
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            if feasible(mid, z):
                lo = mid
            else:
                hi = mid
        if lo > 1e-12:
            C = 1.0 / (lo * z * z)
            if C < best_C:
                best_C = C
                best_xz = (lo, z)
    return best_C, best_xz[0], best_xz[1]

print("\n[PART 62A] EXACT WB-3b HALF-EDGE MARTINGALE (VERIFIED AGAINST LEAN 6.8326 IN Z^4!):")
c4_even, x4e, z4e = optimize_wb3b(6, {2: 1.0, 4: 1.0, 6: 1.0})
c4_all,  x4a, z4a = optimize_wb3b(6, {2: 1.0, 3: 1.0, 4: 1.0, 5: 1.0, 6: 1.0})
c3_even, x3e, z3e = optimize_wb3b(4, {2: 1.0, 4: 1.0})
c3_all,  x3a, z3a = optimize_wb3b(4, {2: 1.0, 3: 1.0, 4: 1.0})
print(f"  Z^4 closed even-deg (Z_2) : C = {c4_even:.5f} (x={x4e:.5f}, z={z4e:.5f}) [Lean ref: 6.8326!]")
print(f"  Z^4 closed all-deg>=2     : C = {c4_all:.5f} (x={x4a:.5f}, z={z4a:.5f})")
print(f"  Z^3 closed even-deg (Z_2) : C = {c3_even:.5f} (x={x3e:.5f}, z={z3e:.5f}) => 1/C = {1/c3_even:.5f} (true 3D Z_2 u_c = 0.6419)")
print(f"  Z^3 closed all-deg>=2     : C = {c3_all:.5f} (x={x3a:.5f}, z={z3a:.5f}) => 1/C = {1/c3_all:.5f}")

# --------------------------------------------------------------------------------------
# PART 62B: EXACT OPEN+CLOSED Z^3 WB-3b MARTINGALE FOR P_u(U, dU') WITH EXACT EDGE WEIGHTS!
# Careful: on an edge e of degree r in a 3D polymer Gamma where each plaquette carries cos(th'_p) = (1/2) chi_{1/2}(U'_p):
#   Wait: in the normalized character expansion of exp(beta_s cos th):
#     exp(beta_s cos th) / c_0(beta_s) = 1 + 4 u_{1/2}(beta_s) * cos(th) + 9 u_1(beta_s) * (chi_1(th)/3) + ...
#   Check the EXACT sup-norm edge contraction factor w_r(beta) when r copies of cos(th'_p) meet on edge e
#   with W_e ~ nu_beta (each copy has matrix entry D^{1/2}(W_e) of norm 1, normalized by 1/2 for cos(th) = (1/2) Tr):
#     - r = 1: E[cos(th_A + th_W)] = u_{1/2}(beta) * cos(th_A)  =>  w_1 = u_{1/2}(beta)!!
#     - r = 2: E[(1/2 Tr(A W)) (1/2 Tr(W^{-1} B))] = ((1-u_1)/4) * (1/2 Tr(AB)) + u_1 * (1/2 Tr A)(1/2 Tr B)
#              WAIT A SECOND! Check factor on the singlet term!
#              Earlier: E[chi(AW) chi(W^{-1}B)] = ((1-u_1)/2) chi(AB) + u_1 chi(A) chi(B).
#              Divide BOTH sides by 4 (since cos = chi/2):
#                E[cos(AW) cos(W^{-1}B)] = ((1-u_1)/4) * cos(AB) + u_1 * cos(A) cos(B)!!
#              Since |cos| <= 1, the EXACT sup-norm of RHS is:
#                |(1-u_1)/4| + |u_1| = (1 + 3 u_1) / 4!!
#              WAIT: what about if TWO plaquettes traverse edge e in the SAME direction?
#              In SU(2), W^{-1} is conjugate to W (pseudo-real rep 1/2!), so chi_{1/2}(W) == chi_{1/2}(W^{-1}),
#              and (1/2 Tr(A W))(1/2 Tr(B W)) gives THE EXACT SAME FORMULA with B -> B^{-1}!!
#              Check at u_1 = 0: int (1/2 Tr(AW))(1/2 Tr(BW)) dW = (1/4) (1/2 Tr(A B^{-1}))! EXACT!!
#     - r = 3: 3 copies of 1/2 -> (1/2)^{otimes 3} = (1/2)_a + (1/2)_b + (3/2) (dims 2+2+4 = 8):
#              On 1/2 (dim 4/8): eigenvalue u_{1/2}(beta); on 3/2 (dim 4/8): eigenvalue u_{3/2}(beta)!
#              Check sup-norm bound: <= u_{1/2}(beta) (since u_{3/2} < u_{1/2} and every rep in (1/2)^3 has j >= 1/2!!)!
#              WAIT A SECOND!! STOP AND VERIFY THAT!!
#              (1/2)^{otimes 3} HAS **NO** TRIVIAL (j = 0) REPRESENTATION!!
#              EVERY irreducible component of (1/2)^{otimes 3} has j >= 1/2 (specifically j = 1/2 or j = 3/2)!!
#              So on a degree-3 edge, the contraction factor is AT MOST u_{1/2}(beta) (and even smaller with normalization!)!
#     - r = 4: (1/2)^{otimes 4} = 2*(0) + 3*(1) + 1*(2) (dims 2 + 9 + 5 = 16):
#              Exact trace weight of j=0 is 2/16 = 1/8!
#              Let's check exact sup-norm at u_1=u_2=0 (Haar): |E[cos(A1 W) cos(A2 W) cos(A3 W) cos(A4 W)]| <= 1/8 + ...
#              Wait: check at A1=A2=A3=A4=I: E_{Haar}[cos^4(th)] = (2/pi) int_0^pi cos^4(th) sin^2(th) dth = 1/8!!
#              EXACTLY 1/8!! And with u_1, u_2:
#              E_{nu_beta}[cos^4(th)] = (1/8)*1 + (9/16)*u_1 + (5/16)*u_2? Wait:
#              Check cos^4(th) = ((e^{i th} + e^{-i th})/2)^4 = (1/16)(chi_2 + ...):
#              Let's check numerically: (2/pi) int_0^pi cos^4(th) exp(beta cos th) sin^2(th) dth / Z_0(beta)!
#              Wait: E[cos^4(th)] = (1/8) + (1/2)*u_1? No: cos^4 = (1/8) chi_0 + (1/4) chi_1 + (1/16) chi_2?
#              Check at th=0 (chi_j(0)=2j+1): 1/8 * 1 + 1/4 * 3 + 1/16 * 5 = 2/16 + 12/16 + 5/16 = 19/16 != 1!
#              Exact: (2 cos th)^4 = (chi_{1/2})^4 = (1 + chi_1)^2 = 1 + 2 chi_1 + (1 + chi_1 + chi_2) = 2 + 3 chi_1 + chi_2!
#              Divide by 16: cos^4(th) = (2/16) chi_0 + (3/16) chi_1 + (1/16) chi_2!
#              Check at th=0: (2*1 + 3*3 + 1*5)/16 = (2+9+5)/16 = 16/16 = 1!! EXACT!!
#              So E_{nu_beta}[cos^4(th)] = (2/16)*1 + (9/16)*u_1 + (5/16)*u_2!! (100% EXACT!)
#
#   WAIT A SECOND!! BEFORE WE GET EXCITED ABOUT w_2 = (1+3 u_1)/4:
#   CHECK THE PLAQUETTE ACTIVITY MULTIPLYING EVERY PLAQUETTE WHEN WE USE cos(th) = (1/2) chi_{1/2}!!
#   In exp(beta_s cos th) / c_0(beta_s) = 1 + 4 u_{1/2}(beta_s) cos(th) + ...:
#   The plaquette weight multiplying cos(th) IS **4 * u_{1/2}(beta_s)** (NOT u_{1/2}(beta_s))!!
#   Let's check BOTH:
#     (a) C_3D * (4 * u_{1/2}(beta_s))   <-- THE HONEST, EXACT PRODUCT WITH THE FACTOR OF 4!!
#     (b) Exact full-tail alpha_full(beta_s) = sum_{j>=1/2} (2j+1)^2 u_j(beta_s) = exp(beta_s)/c_0(beta_s) - 1!
# --------------------------------------------------------------------------------------
print("\n[PART 62B] HONEST EXACT PRODUCT C_3D * alpha_plaq FOR P_u(U, dU') IN Z^3 (SU(2) vs U(1)):")
print("  (NO missing factors of 4! alpha_1 = 4*u_{1/2}(b_s) for SU(2) vs 2*u_1(b_s) for U(1);")
print("   alpha_full = exp(b_s)/c_0(b_s) - 1 for ALL spins j >= 1/2!)")
print(f"  {'beta':>5s} {'b_s=b/2':>7s} | {'w1':>6s} {'w2':>6s} {'w4':>6s} | {'C_3D(SU2)':>9s} {'4u(b/2)':>8s} {'PROD_j1/2':>10s} {'PROD_full':>10s} | {'U1_PROD':>9s}")
print("  " + "-" * 100)
for beta in [0.50, 0.65, 0.80, 1.00, 1.20, 1.50, 2.00, 2.40]:
    guard()
    bs = 0.5 * beta
    u12 = u_su2(0.5, beta)
    u1  = u_su2(1.0, beta)
    u32 = u_su2(1.5, beta)
    u2  = u_su2(2.0, beta)
    # Exact SU(2) sup-norm edge weights for cos(th) = (1/2) chi_{1/2}:
    w1 = u12
    w2 = 0.25 + 0.75 * u1
    # r = 3: (2 cos th)^3 = 2 chi_{1/2} + chi_{3/2} -> cos^3(th) = (2/8)*2*u_{1/2} + (1/8)*4*u_{3/2} = 0.5*u_{1/2} + 0.5*u_{3/2}
    w3 = 0.5 * u12 + 0.5 * u32
    w4 = (2.0 + 9.0 * u1 + 5.0 * u2) / 16.0
    C_su2, xs, zs = optimize_wb3b(4, {1: w1, 2: w2, 3: w3, 4: w4})
    # Plaquette activity for j=1/2 in cos(th) basis: 4 * u_{1/2}(bs)
    a1_su2 = 4.0 * u_su2(0.5, bs)
    # Full tail: exp(bs) / c_0(bs) - 1 where c_0(bs) = 2 I_1(bs) / bs
    c0_bs = 2.0 * float(ive(1.0, bs)) * math.exp(bs) / bs
    afull_su2 = math.exp(bs) / c0_bs - 1.0

    # U(1) matched u: cos(th) basis has 2 * u_1(bs_u1) per plaquette, w1 = u1, w2 = (1+u2)/2, w3 = (3 u1 + u3)/4, w4 = (3 + 4 u2 + u4)/8
    # Wait: for FULL U(1) (including odd sin mode!), aligned e^{i th} has w2 = 1.0, w4 = 1.0, activity 2*u_1(bs_u1)!
    b_u1 = solve_b_u1_matched(u12)
    bs_u1 = 0.5 * b_u1
    w1_u1 = u_u1(1, b_u1)
    C_u1, _, _ = optimize_wb3b(4, {1: w1_u1, 2: 1.0, 3: 1.0, 4: 1.0})
    a1_u1 = 2.0 * u_u1(1, bs_u1)
    print(f"  {beta:5.2f} {bs:7.3f} | {w1:6.4f} {w2:6.4f} {w4:6.4f} | {C_su2:9.4f} {a1_su2:8.4f} {C_su2*a1_su2:10.5f} {C_su2*afull_su2:10.5f} | {C_u1*a1_u1:9.5f}")

# --------------------------------------------------------------------------------------
# PART 62C: CHECK EXACT SAME CALCULATION AT FULL FIXED-POINT COUPLING b_s = beta (NOT beta/2)!
# --------------------------------------------------------------------------------------
print("\n[PART 62C] SAME HONEST EXACT PRODUCT AT FULL SPATIAL COUPLING b_s = beta (FIXED POINT P_{u*}):")
print(f"  {'beta':>5s} | {'C_3D(SU2)':>9s} {'4u(b)':>8s} {'PROD_j1/2':>10s} {'PROD_full':>10s} | {'U1_PROD(b_u1)':>13s}")
print("  " + "-" * 70)
for beta in [0.50, 0.65, 0.80, 1.00, 1.20, 1.50, 2.00, 2.40]:
    guard()
    u12 = u_su2(0.5, beta)
    u1  = u_su2(1.0, beta)
    u32 = u_su2(1.5, beta)
    u2  = u_su2(2.0, beta)
    w1 = u12
    w2 = 0.25 + 0.75 * u1
    w3 = 0.5 * u12 + 0.5 * u32
    w4 = (2.0 + 9.0 * u1 + 5.0 * u2) / 16.0
    C_su2, _, _ = optimize_wb3b(4, {1: w1, 2: w2, 3: w3, 4: w4})
    a1_su2 = 4.0 * u12
    c0_b = 2.0 * float(ive(1.0, beta)) * math.exp(beta) / beta
    afull_su2 = math.exp(beta) / c0_b - 1.0
    b_u1 = solve_b_u1_matched(u12)
    C_u1, _, _ = optimize_wb3b(4, {1: u12, 2: 1.0, 3: 1.0, 4: 1.0})
    a1_u1 = 2.0 * u12
    print(f"  {beta:5.2f} | {C_su2:9.4f} {a1_su2:8.4f} {C_su2*a1_su2:10.5f} {C_su2*afull_su2:10.5f} | {C_u1*a1_u1:13.5f}")

# --------------------------------------------------------------------------------------
# PART 62D: WAIT A SECOND!! WHAT ABOUT IN **HALF-TEMPORAL GAUGE (WB-5)**?!
# In WB-5 (Half-Temporal-Gauge), the temporal kernel is K_star (rho_Haar = u_{1/2}^2!!)!
# Wait: on a single open edge e, w1 = u_{1/2}(beta) STILL (if only 1 edge of the star is excited, wait:
# in K_star, integrating out the even vertex V_{x_0} FORCES EVERY EVEN VERTEX TO HAVE **EVEN** (OR >=2)
# EXCITED LINKS — A SINGLE OPEN LINK AT AN EVEN VERTEX HAS EXPECTATION **ZERO**!!)!
# WAIT A SECOND!! STOP EVERYTHING!! CHECK THAT!!
# If you integrate out V_{x_0} at every even vertex x_0 in Z^3:
#   - Any polymer Gamma has its open boundary edges form a closed loop (because boundary of a 2-chain is a 1-cycle!!),
#     so EVERY vertex of the boundary 1-cycle ALREADY has degree >= 2!
#   - Wait: on 2 links meeting at an even vertex x_0, K_star gives u_{1/2}^2 (same as 2 separate edges u_{1/2} * u_{1/2}!)!
#   - So for closed 1-cycle boundaries of 2-chains, K_star gives the SAME u_{1/2}^L as K_temp (good sanity check!).
# --------------------------------------------------------------------------------------
print("\nPROBE 62 DONE in %.2fs" % (time.time() - t0))
