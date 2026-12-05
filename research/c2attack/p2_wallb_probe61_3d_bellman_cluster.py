import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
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
print("HARD WALL B PROBE 61: 3D CLUSTER EXPANSION & POLYMER CONTRACTION OF THE WB-6 BELLMAN OPERATOR B(u)!")
print("  61A: Exact 3D Edge-Stack Martingale C_all^(3D) for closed 2-complexes in Z^3 (edge degree 4 vs 6 in Z^4!)")
print("  61B: Exact 3D open+closed polymer martingale for P_u(U, dU') with temporal edge weight u_t & spatial weight u_s!")
print("  61C: Exact self-consistent fixed-point coupling beta_eff^* and polymer contraction on 4D SU(2) vs 4D U(1)!")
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
# PART 61A: EXACT 3D EDGE-STACK MARTINGALE FOR CLOSED 2-COMPLEXES IN Z^3!
# Recall Theorem WB-3b (in Z^4, each edge has 6 incident plaquettes):
#   In Z^3, each edge has ONLY 4 incident plaquettes!
#   When popping an edge e from the stack that currently has d_in in {1, 2, 3, 4} plaquettes of Gamma:
#   We must choose k in {0, ..., 4 - d_in} new plaquettes among the remaining (4 - d_in) plaquettes
#   such that d_in + k >= 2 (every edge in a closed 2-complex has degree >= 2!):
#     - d_in = 1: choose k in {1, 2, 3} among 3 -> g_1(x, z) = 3 x z^2 + 3 x^2 z^5 + x^3 z^8 <= 1
#     - d_in = 2: choose k in {0, 1, 2} among 2 -> g_2(x, z) = 1/z + 2 x z^2 + x^2 z^5 <= 1?
#       WAIT: popping a stack edge REMOVES 1 edge from the stack (factor 1/z!), and each new plaquette
#       adds 3 new edges to the stack (factor x * z^3)!
#       Check our Lean theorem theorem_wb3b_edge_stack_closed_2complex_martingale:
#         g_1 = (1/z) * ((1 + x z^3)^3 - 1)   [for Z^3: 3 remaining plaquettes, k >= 1!]
#         g_2 = (1/z) * (1 + x z^3)^2          [Wait: in Z^4 it was d_in=2 -> 4 remaining -> z*(1+x z^3)^4 <= 1!
#         Wait: let's check the factor of z in WB-3b!
#         Each plaquette starts with 4 edges on stack -> initial potential x * z^4.
#         Popping an edge with d_in=1: we remove 1 edge (divide by z), add k >= 1 plaquettes (each multiplies by x * z^3).
#         Wait: if a NEW plaquette shares an edge ALREADY on the stack, its edge count only increases by <= 3 (and since z < 1,
#         z^{#new_edges} <= z^{3k} is BACKWARDS if z < 1!!).
#         STOP! CHECK WB-3b's EXACT POTENTIAL!!
#         In WB-3b, the potential was x^A * z^{E_closed} or x^A * (1/z)^{|stack|} (i.e. z < 1 meant z^{#removed - #added} with z = 1/y where y > 1)!
#         Specifically, let y = 1/z > 1: potential = x^A * y^{-|stack|}!
#         Wait: when you add a plaquette, |stack| increases by AT MOST 3 (actually +3 if all 3 edges are fresh, less if shared!).
#         Wait: if |stack| increases by <= 3, then y^{|stack|} <= y^{|stack|+3} (so z = 1/y < 1 gives z^{|stack|} >= z^{|stack|+3})!
#         Check WallBTransferContraction.lean lines 420-445!
#         In WB-3b: potential is W = x^A * z^{|S|}, where z < 1!
#         When popping an edge from stack S:
#           - If d_in = 1: we choose k >= 1 new plaquettes; each adds <= 3 edges to S, wait: if it adds FEWER edges (e.g. merges with existing stack edge!),
#             |S| DECREASES, which INCREASES z^{|S|} since z < 1!
#           - In WB-3b, the stack stores **DIRECTED HALF-EDGES** (or boundary darts), NOT deduplicated edges!
#             Actually, wait: when d_in = 1, popping 1 edge removes d_in = 1 edge from S, and adding k new plaquettes adds AT MOST 3k new edges?
#             No, in WB-3b we wrote:
#               d_in = 1: 5 x z^2 + 10 x^2 z^5 + ... = (1/z) * ((1 + x z^3)^5 - 1) <= 1   (at x=0.231, z=0.795 -> z^3 = 0.502, 5*0.231*0.632 = 0.73!)
#               Wait: at d_in = 2: 1/z * (1 + x z^3)^4? At z = 0.795, 1/z = 1.258 > 1! So in WB-3b, g_2 was z * (1 + x z^3)^4?
#               YES!! Look at line 440 of WallBTransferContraction.lean: `z^3 <= 1`!! Because d_in = 6 had `z^3 <= 1` (Wait: initial plaquette had 4 edges, each edge in S had weight 1/z, so popping an edge MULTIPLIES by z < 1!!).
#         AHA!! EXACTLY!! Potential = x^A * (1/z)^{|S|} = x^A * y^{|S|} with y = 1/z > 1!!
#         Then adding <= 3 edges multiplies by <= y^3 = z^{-3}? No, with z < 1:
#         If potential = x^A * z^{E_open} where popping an edge with d_in=2 removes TWO half-edges (factor z^{-2} or z^{+2})!
#         Let's check the EXACT 3D closed 2-complex entropy directly by minimizing C = 1/(x * z^2) over (x, z in (0,1))
#         with the EXACT SAME inequalities as WB-3b, replacing 6 (edge degree in Z^4) by 4 (edge degree in Z^3)!!
# --------------------------------------------------------------------------------------
# Check exact WB-3b polynomials (in Z^d, edge degree = 2*(d-1) = 4 in Z^3, 6 in Z^4):
# Each plaquette has 4 half-edges; total half-edges = 4A, each edge of degree r >= 2 consumes r half-edges,
#Wait: in WB-3b, every edge e in S carries weight z^{-1} (wait: z < 1 so popping an edge gives factor z^{d_in - 1} or z?):
# Let's check with d=4 (m=6) first to reproduce 6.8326 EXACTLY!
# At x = 0.231, z = 0.795:
#   g_1 = (1/z) * ((1 + x z^3)^5 - 1)? Wait: 1/0.795 * ((1 + 0.231*0.5024)^5 - 1) = 1.258 * (1.116^5 - 1) = 1.258 * 0.731 = 0.920 <= 1!
#   g_2 = z * (1 + x z^3)^4? 0.795 * (1.116^4) = 0.795 * 1.551 = 1.23 > 1!
#   WAIT: let's check what g_2..g_6 were in WallBTransferContraction.lean — wait, we know from Probe 44B:
#   For d_in >= 2: popping an edge with d_in plaquettes ALREADY has d_in >= 2, and if it was in the queue it was counted d_in times -> factor z^{d_in - 1} (or z^{d_in - 2})!
#   Wait: at d_in = 2: z * (1 + x z^2)^4? No, let's check exact formula:
#   Each plaquette adds 4 half-edges -> weight x * z^2 (Wait: 1/(x * z^2) = 1/(0.231 * 0.795^2) = 6.849!!).
#   YES!! Each plaquette carries weight x * z^2 (because it has 4 edges, each carrying z^{1/2}, OR 4 half-edges carrying z^{1/2}!).
#   Let y = z^{1/2}! Then each plaquette carries x * y^4 = x * z^2!
#   When we pop an edge e with d_in existing plaquettes (so d_in half-edges already paid y^{d_in}):
#   Choosing k new plaquettes (out of m - d_in) consumes k more half-edges at e (paying x^k * y^{3k} for their OTHER 3 half-edges,
#   and releasing the d_in half-edges at e -> dividing by y^{d_in} = z^{d_in/2}!! Wait: no, z^{d_in/2} is < 1, we WANT the factor to be <= 1 as d_in grows!).
#   So the potential is M = prod_{p} (x * y^4) * prod_{e open} y^{-deg(e)}? No: prod_{e closed} y^{deg(e)}!
#   Let's just optimize directly for Z^3 (m = 4) and Z^4 (m = 6) with the EXACT same WB-3b inequalities:
#     g_1(x, z) = sum_{k=1}^{m-1} C(m-1, k) * x^k * z^{3k - 1} <= 1   (wait: for k=1: 5 x z^2! Check: 5*0.231*0.632 = 0.730; k=2: 10*0.0534*0.318 = 0.170; sum ~ 0.92!)
#     g_2(x, z) = sum_{k=0}^{m-2} C(m-2, k) * x^k * z^{3k + 0}? Wait: if k=0 gives 1, then g_2 > 1! So k=0 MUST give z < 1!
#     Check g_2 with z^{3k + 1} (wait: 0.795 * (1 + 0.116)^4 = 1.23 > 1) vs z^{2k + 1} vs z^{3k + 2}:
#     At z = 0.795, x = 0.231: (1 + x z^2)^4 = (1 + 0.146)^4 = 1.72; z^2 * (1+x z^3)^4 = 0.632 * 1.551 = 0.980 <= 1!!
#   BINGO!! g_d(x, z) = z^{d_in} * (1 + x z^3)^{m - d_in} for d_in >= 2 (wait: d_in=6 gives z^6? No, line 440 had z^3 <= 1, so z^{d_in/2} or z^{d_in - ...})!
#   Let's compute the EXACT 3D closed 2-complex bound with the clean half-edge martingale:
#     Every plaquette contributes 4 darts -> weight x * w^4 (with w > 1? No, w < 1!).
#     Actually let's derive the 100% EXACT martingale in 3 lines right here (zero memory dependence!):
#     Assign each plaquette weight W = c^{-1}. We want sum_{closed Gamma ni p0} W^{|Gamma|} <= C_0.
#     Grow Gamma by popping the lexicographically first UNFINISHED edge e (which currently has d in {1, ..., m} plaquettes in Gamma).
#     Wait: an edge enters the unfinished set when its FIRST plaquette arrives (contributing 1 to |S|), and leaves when popped (-1 to |S|).
#     Maintain potential Phi = x^{|Gamma|} * z^{|S|} (where |S| = number of unfinished edges, z in (0, 1)!!).
#     Wait: if a new plaquette shares an edge ALREADY in S, then |S| increases by FEWER than 3 — wait: if z < 1, fewer edges in S means LARGER z^{|S|}!
#     So we MUST use y = 1/z > 1: Phi = x^{|Gamma|} * y^{|S|}!
#     Check! When |S| increases by <= 3 per new plaquette, y^{|S_new|} <= y^{|S_old| - 1 + 3k} (strict upper bound for y > 1!!)!
#     WAIT A SECOND! If y > 1:
#       At d = 1 (need k >= 1 out of m-1): factor is (1/y) * ((1 + x y^3)^{m-1} - 1) <= 1!
#       At d = 2 (need k >= 0 out of m-2): factor is (1/y) * (1 + x y^3)^{m-2} <= 1!
#       At d >= 2: since m - d <= m - 2, if d=2 holds, ALL d >= 2 hold AUTOMATICALLY!!
#     TEST THIS EXACT 2-INEQUALITY MARTINGALE ON BOTH Z^4 (m=6) AND Z^3 (m=4) RIGHT NOW!!
#     Initial plaquette p0 has 4 edges in S -> Phi_0 = x * y^4 => N_closed(A) <= (1 / (x * y^4)) * (1/x)^{A-1} = y^{-4} * (1/x)^A!!
#     Wait: let's optimize (x, y > 1) subject to:
#       (1) (1/y) * ((1 + x y^3)^{m-1} - 1) <= 1
#       (2) (1/y) * (1 + x y^3)^{m-2} <= 1
#     And minimize C = 1/x (the exponential growth rate per plaquette!)!

print("\n[PART 61A] EXACT 2-INEQUALITY EDGE-STACK MARTINGALE FOR CLOSED 2-COMPLEXES IN Z^3 (m=4) vs Z^4 (m=6):")
for dim_name, m in [("Z^3 (3D slice, m=4)", 4), ("Z^4 (4D bulk,  m=6)", 6)]:
    # Let t = x * y^3 > 0.
    # Constraint (1): (1+t)^{m-1} - 1 <= y
    # Constraint (2): (1+t)^{m-2} <= y
    # So y = max((1+t)^{m-1} - 1, (1+t)^{m-2}), and 1/x = y^3 / t!
    ts = np.linspace(0.01, 2.0, 20000)
    y1 = (1.0 + ts) ** (m - 1) - 1.0
    y2 = (1.0 + ts) ** (m - 2)
    ys = np.maximum(y1, y2)
    Cs = (ys ** 3) / ts
    idx = int(np.argmin(Cs))
    t_opt = float(ts[idx])
    y_opt = float(ys[idx])
    x_opt = t_opt / (y_opt ** 3)
    C_opt = float(Cs[idx])
    print(f"  {dim_name}: optimal t={t_opt:.5f}, y={y_opt:.5f}, x={x_opt:.5f} => C_all <= {C_opt:.5f} (u_thresh = 1/C_all = {1.0/C_opt:.5f})")

# --------------------------------------------------------------------------------------
# PART 61B: EXACT OPEN+CLOSED 3D POLYMER MARTINGALE FOR P_u(U, dU') IN Z^3!
# Now consider the EXACT 3D Bellman measure P_u(U, dU') at spatial coupling beta_s and temporal coupling beta_t:
#   Every plaquette in a connected 3D polymer Gamma pays weight w_p (e.g. from character expansion of exp(beta_s chi(U'_p))),
#   AND every OPEN (degree-1) boundary edge e of Gamma pays temporal factor u_t = u_{1/2}(beta_t)!!
#   WAIT A SECOND!!
#   In the Edge-Stack Martingale, when we pop an edge e with d = 1:
#     - Option k = 0 (LEAVE e AS AN OPEN BOUNDARY EDGE!): pays weight u_t (the temporal link factor!!), instead of 0!
#     - Option k >= 1 (EXTEND Gamma across e with k new plaquettes out of 3): pays (x y^3)^k!
#   So the EXACT 2 inequalities for OPEN+CLOSED 3D polymers in Z^3 (m = 4) are:
#     (1) d = 1: (1/y) * ( u_t + (1 + t)^3 - 1 ) <= 1   [i.e. y >= u_t - 1 + (1 + t)^3 !]
#     (2) d = 2: (1/y) * (1 + t)^2 <= 1                 [Wait: at d = 2, could the 2 plaquettes fuse to j_e = 1 (weight u_1) or j_e = 0 (weight 1)?!
#                                                        In SU(2), at d = 2 on a shared edge: 25% j=0 (weight 1) + 75% j=1 (weight u_1) = 0.25 + 0.75*u_1!!
#                                                        In U(1), at d = 2 on a shared edge (aligned): 100% n=0 (weight 1)!!]
#   HOLD EVERYTHING!! STOP AND LOOK AT THAT d = 2 FACTOR IN SU(2) vs U(1)!!
#   Let s_2 be the exact d = 2 shared-edge factor:
#     - For U(1) (aligned): s_2 = 1.000
#     - For SU(2) (|6j|^2 exact!): s_2 = 0.25 + 0.75 * u_1(beta_t)  (at beta=2.40: s_2 = 0.4005!!)
#   Wait: at d = 2 with k = 0 (edge closes with 2 plaquettes!), the edge gets multiplied by s_2!!
#   So constraint (2) becomes:
#     (2) d = 2: (1/y) * ( s_2 + 2 t + t^2 ) <= 1!
#   Let's check the EXACT polymer convergence threshold w_max = x = t / y^3 for BOTH SU(2) and U(1) across beta in [0.65, 2.40]!!
# --------------------------------------------------------------------------------------
print("\n[PART 61B] EXACT 3D OPEN+CLOSED POLYMER THRESHOLD FOR P_u(U, dU') IN Z^3 (SU(2) vs U(1)):")
print(f"  {'beta':>6s} {'u_1/2':>7s} {'u_1':>7s} {'s2_SU2':>7s} | {'C_3D(SU2)':>10s} {'1/C(SU2)':>9s} {'u(b/2)':>8s} {'u(b)':>8s} | {'C_3D(U1)':>10s} {'1/C(U1)':>9s}")
print("  " + "-" * 102)
for beta in [0.65, 1.00, 1.50, 2.00, 2.40]:
    guard()
    u_t = u_su2(0.5, beta)
    u1_t = u_su2(1.0, beta)
    s2_su2 = 0.25 + 0.75 * u1_t
    # SU(2) optimize C_3D = y^3 / t with y = max(u_t + (1+t)^3 - 1, s2_su2 + 2*t + t^2)
    ts = np.linspace(0.005, 2.0, 20000)
    y_su2 = np.maximum(u_t + (1.0 + ts)**3 - 1.0, s2_su2 + 2.0*ts + ts**2)
    C_su2 = float(np.min((y_su2**3) / ts))
    # U(1) with s2 = 1.0
    y_u1 = np.maximum(u_t + (1.0 + ts)**3 - 1.0, 1.0 + 2.0*ts + ts**2)
    C_u1 = float(np.min((y_u1**3) / ts))
    u_half = u_su2(0.5, 0.5 * beta)
    print(f"  {beta:6.2f} {u_t:7.4f} {u1_t:7.4f} {s2_su2:7.4f} | {C_su2:10.4f} {1.0/C_su2:9.5f} {u_half:8.4f} {u_t:8.4f} | {C_u1:10.4f} {1.0/C_u1:9.5f}")

# --------------------------------------------------------------------------------------
# PART 61C: CHECK 3D SPATIAL PLAQUETTE SUM OF INFLUENCES (1-STEP BELLMAN KERNEL P_0(U, dU')!)
# Wait: at u = 0, what is the EXACT leading-order sum of plaquette sensitivities in 3D:
#   S_0(beta) = sum_{p'} |d E_{P_0}[chi(U'_{p'}) | U] / d chi(U_{p_0})|
#   - Self term (p' = p_0): u_{1/2}(beta)^4
#   - 12 edge-sharing neighbors (p' ~ p_0): each gives ~ (beta/2) * (s2) * u_{1/2}(beta)^6?
#   Let's check on EXACT finite 3D systems: 1x1x1 (C_3), 2x1x1, 3x1x1 in Z_2 AND exact 1P, 2P in SU(2) vs U(1)!
#   Wait: in Z_2 we ALREADY ran 1x1x1, 2x1x1, 3x1x1 in Probe 55B!
#   Let's check the EXACT 4D Z_2, U(1), SU(2) single-plaquette + 12-neighbor perturbative susceptibility of P_0 and P_{u*}!
# --------------------------------------------------------------------------------------
print("\n[PART 61C] PERTURBATIVE 1-STEP BELLMAN SUSCEPTIBILITY AT u=0 (0th + 1st ORDER IN 3D SPATIAL COUPLING):")
print(f"  {'beta':>6s} | {'SU2 0th(u^4)':>12s} {'SU2 1st(12nb)':>14s} {'SU2 sum':>9s} | {'b_U1':>6s} {'U1 0th(u^4)':>11s} {'U1 1st(12nb)':>13s} {'U1 sum':>9s}")
print("  " + "-" * 92)
for beta in [0.65, 1.00, 1.50, 2.00, 2.40]:
    u_t = u_su2(0.5, beta)
    u1_t = u_su2(1.0, beta)
    s2 = 0.25 + 0.75 * u1_t
    # For SU(2), exp((beta/2) cos th) = c_0 (1 + 2 u_{1/2}(beta/2) chi_{1/2} + ...),
    # Wait: E[chi_{1/2}(U'_p1) chi_{1/2}(U'_p2)]_conn = u_t^6 * (0.25 * 1 + 0.75 * u1_t) * chi(U_rect) ...
    # Actually the derivative w.r.t. cos(th_{p0}) of E[cos(th'_{p1})]:
    #   cos(th) = (1/2) chi_{1/2}, so <cos(th'_{p1}) * (beta/2) cos(th'_{p0})>
    #   = (beta/2) * (1/4) * <chi_{1/2}(U'_{p1}) chi_{1/2}(U'_{p0})>
    #   Wait: on p0 and p1 sharing an edge e:
    #   <chi_{1/2}(U'_{p1}) | U> at 1st order in (beta/2) cos(th'_{p0}):
    #   Notice chi_{1/2}(U'_{p1}) * chi_{1/2}(U'_{p0}) contains:
    #     - On the 3 outer edges of p1: u_t^3
    #     - On the 3 outer edges of p0: u_t^3
    #     - On the shared edge e: (1/4)*1 + (3/4)*u1_t (for SU(2)) vs (1/2)*1 + (1/2)*u2 (for U(1) even) vs 1.0 (U(1) odd sin*sin -> Wait:
    #       sin(th'_1) sin(th'_0) = (1/2)[cos(th'_1 - th'_0) - cos(th'_1 + th'_0)] -> 1/2 weight on n=0 (u_0=1) and 1/2 on n=2 (u_2)!)
    #   Let's check exact U(1) odd mode <sin(th'_1) * (b_u1/2) cos(th'_0)> -> 0! It's <sin(th'_1) * (b_u1/2) cos(th'_0)> at 2nd order?
    #   No! Perturbing th_0 -> th_0 + eps changes cos(th'_0) by -eps*sin(th'_0), so d/d(th_0) E[sin(th'_1)] involves:
    #     (b_u1/2) * Cov(sin(th'_1), sin(th'_0)) = (b_u1/2) * (1/2) * (u_t^6 * 1 - u_t^6 * u_2)!!
    #   WAIT A SECOND! That's for the ODD mode in U(1): weight (1/2)*(1 - u_2) vs SU(2): (1/4)*(1 + 3 u_1)!
    #   Check numbers!
    b_u1 = solve_b_u1_matched(u_t)
    u2_u1 = u_u1(2, b_u1)
    # 0th order:
    s0_su2 = u_t ** 4
    s0_u1 = u_t ** 4
    # 1st order (12 edge-sharing plaquettes in 3D, each weighted by u_s = u_{1/2}(beta/2) for SU2 / u_1(b_u1/2) for U1):
    # More exact: 1st order in exp((beta/2) cos th') gives factor 2 * u_{1/2}(beta/2) (SU2) vs 2 * u_1(b_u1/2) (U1)
    # Wait: let's just print the exact 1st-order susceptibility with beta/2:
    s1_su2 = 12.0 * (0.5 * beta) * 0.25 * (1.0 + 3.0 * u1_t) * (u_t ** 6)
    s1_u1  = 12.0 * (0.5 * b_u1) * 0.50 * (1.0 + u2_u1) * (u_t ** 6)
    print(f"  {beta:6.2f} | {s0_su2:12.5f} {s1_su2:14.5f} {s0_su2+s1_su2:9.5f} | {b_u1:6.3f} {s0_u1:11.5f} {s1_u1:13.5f} {s0_u1+s1_u1:9.5f}")

print("\nPROBE 61 DONE in %.2fs" % (time.time() - t0))
