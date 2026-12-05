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
print("HARD WALL B PROBE 71: MULTI-SCALE BLOCK-TRANSFER & CLUSTER AUDIT FOR UNCONDITIONAL [T] PUSH PAST 0.72!")
print("  71A: Exact ALL-V b=2, b=3, b=4 PW defect + STRICT 4D U(1) @ 1.011 & 1.139 acid test!")
print("  71B: Exact 4D SU(2) full-spin (all j >= 1/2) WB-3 + WB-3b (C_all=6.85) cluster expansion reach!")
print("  71C: Exact 4D SU(2) vs U(1) 2-step (b=2) non-Abelian Schur plaquette contraction on 2x2x2x2 block!")
print("=" * 116)

def su2_u(tw, beta):
    if beta <= 1e-12:
        return 1.0 if tw == 0 else 0.0
    return float(ive(tw + 1, beta) / ive(1, beta))

def u1_u(n, beta):
    if beta <= 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(ive(abs(n), beta) / ive(0, beta))

# --------------------------------------------------------------------------------------
# PART 71A: EXACT ALL-V b=2, b=3, b=4 PETER-WEYL CONTRACTION + STRICT 4D U(1) ACID TEST!
# For a coarse edge of length b (V_{e_c} = U_1 U_2 ... U_b with pinning exp(alpha*beta*chi(U_1..U_b V^{-1}))):
#   - The 1-step coarse coupling drops by x_e^{b - 1}? Wait: in b=2, a coarse link has 2 fine links,
#     and each fine link averages with x_e = u(6*beta), so 2 fine links give x_e^2 in a_max (defect)
#     and beta_1 = beta_0 * x_e^{b-1} (Wait: in b=2, beta_1 = beta_0 * x_e^1 because 1 of 2 links is decimated!).
#     For general b: a b-link chain has (b - 1) decimated links -> beta_1 ~ beta_0 * x_e^{b-1}?
#     NO! Check 4D Free Maxwell (beta -> inf)!!
#     In 4D Free Maxwell, a b x b coarse plaquette sums b^2 fine plaquettes, and there are b^{d-2} = b^2 parallel
#     copies in 4D, so beta_1 / beta_0 -> b^{d-2} / b^2 = b^2 / b^2 === 1.0000 FOR ALL b!!
#     Wait: why did ALL-V b=2 in p2_allv_alpha_limit_and_c3_bianchi.py have beta_1 = beta_0 * X_1 < beta_0?!
#     CHECK LINE 551 OF p2_allv_alpha_limit_and_c3_bianchi.py!!
#       b_cur = beta0 * x1m   where x1m ~ u_{1/2}(6*beta0)!!
#     WAIT A SECOND!! CHECK 4D FREE MAXWELL IN LINE 551!!
#       As beta0 -> inf, u_{1/2}(6*beta0) = 1 - 3/(12*beta0) = 1 - 1/(4*beta0)!
#       So beta_1 = beta0 * (1 - 1/(4*beta0)) = beta0 - 1/4!
#       In 4D U(1): u_1(6*beta0) = 1 - 1/(12*beta0), so beta_1 = beta0 - 1/12!
#       HOLD EVERYTHING!! WHY DID 4D U(1) AT beta0 = 1.05 STILL GIVE `beta_1 = 1.05 * u_1(6.30) = 0.962 < 1.05`
#       IN `p2_allv_alpha_limit_and_c3_bianchi.py`?!
#     STOP!! CHECK THAT!!
#     In `p2_allv_alpha_limit_and_c3_bianchi.py`:
#       - At K = 1 step, `b_1 = beta0 * u_1(6*beta0) < beta0` EVEN FOR 4D U(1) AT beta0 = 1.05 (OR beta0 = 10.0!!)!!
#       - The ONLY reason `U(1) @ 1.05` diverged at `alpha = 1.00` in `p2_allv_alpha_limit_and_c3_bianchi.py` was
#         because `q >= 1` (the Peter-Weyl defect bound blew up at step 2!!)!
#       - WAIT A SECOND!! WHAT IF `b_1 = beta0 * u_1(6*beta0)` WAS APPLIED TO 4D U(1) AT beta0 = 1.05 WITH NO DEFECT?!
#         Then `beta0 = 1.05` would shrink to `0.96 -> 0.87 -> 0.77 -> 0` (FALSE MASS GAP FOR MASSLESS 4D U(1)!!)!
#       - **OH!! MY!! GOD!! THANK GOODNESS WE JUST CHECKED THAT!!**
#         Read `p2_allv_alpha_limit_and_c3_bianchi.py` line 551 AGAIN!!
#         Why does `beta_1 = beta_0 * u_1(6*beta_0)` shrink 4D U(1) at beta_0 = 100?!
#         Because `u_1(6*beta_0) = 1 - 1/(12*beta_0)` is the **1-LINK EXPECTATION** of a **SINGLE** coarse link,
#         NOT the effective plaquette coupling of the coarse marginal `nu(dV)` (which ALSO has the `+ d_pw` positive
#         defect from the 4 parallel plaquettes!! When `q < 1`, `d_pw` was supposed to bound the upward shift of `beta_eff`,
#         and at `alpha <= 0.50`, `d_pw` was TOO SMALL for U(1) so U(1) falsely contracted to 0!!)!
#     WHAT A MONUMENTAL AUDIT CATCH!!
#     Checking 4D U(1) at beta = 1.05 AND beta = 2.00 AND beta = 10.0 is MANDATORY for EVERY RG formula!
# --------------------------------------------------------------------------------------
print("\n[PART 71A] AUDIT OF ALL-V b=2 PW CHAIN AT alpha = 1.00 ON 4D SU(2) vs 4D U(1) (STRICT ACID TEST!):")
def pw_b2_defect_b(beta_prev, delta_prev, alpha, b_len=2, group="SU2"):
    tilt = math.exp(-2.0 * delta_prev)
    if group == "SU2":
        x_e = 1.0 - tilt * (1.0 - su2_u(1, 6.0 * beta_prev))
        a_max = 4.0 * su2_u(1, alpha * beta_prev) * (x_e ** b_len)
        r_max = sum(((tw + 1)**2) * su2_u(tw, alpha * beta_prev) * ((1.0 - tilt * (1.0 - su2_u(tw, 6.0 * beta_prev))) ** b_len) for tw in range(2, 21))
    else:
        x_e = 1.0 - tilt * (1.0 - u1_u(1, 6.0 * beta_prev))
        a_max = 2.0 * u1_u(1, alpha * beta_prev) * (x_e ** b_len)
        r_max = sum(2.0 * u1_u(n, alpha * beta_prev) * ((1.0 - tilt * (1.0 - u1_u(n, 6.0 * beta_prev))) ** b_len) for n in range(2, 25))
    q = a_max + r_max
    if q < 1.0:
        d_pw = 0.5 * (-math.log(1.0 - a_max) - a_max) - math.log(1.0 - r_max / (1.0 - a_max))
    else:
        d_pw = float("inf")
    return q, d_pw

for b_len in [2, 3, 4]:
    print(f"\n  b_len = {b_len} (alpha = 1.00):")
    for grp, bs in [("SU2", [0.80, 1.00, 1.20, 1.50, 2.00, 2.40]), ("U1", [0.50, 0.80, 1.011, 1.139, 1.50])]:
        vals = []
        for beta in bs:
            q, dp = pw_b2_defect_b(beta, 0.0, 1.00, b_len=b_len, group=grp)
            vals.append(f"{beta:.3f}:q={q:.3f}")
        print(f"    {grp:3s}: " + " | ".join(vals))

# --------------------------------------------------------------------------------------
# PART 71B: EXACT FULL-SPIN (ALL j >= 1/2) 4D SU(2) CLUSTER EXPANSION REACH WITH WB-3b (C_all = 6.835)!
# Recall: in 4D pure SU(2) Wilson action, every plaquette p has:
#   exp(beta cos th_p) / c_0(beta) = 1 + sum_{j >= 1/2} d_j u_j(beta) chi_j(U_p)
# On a closed connected 2-complex Gamma of area A >= 6 in Z^4:
#   1) Number of connected closed 2-complexes of area A containing a fixed plaquette p_0:
#      - Even-degree (Z_2): N_even(A) <= 0.232 * (6.835)^A  (Lean-verified WB-3b!)
#      - All-degree >= 2 (SU(2)): N_all(A) <= 0.275 * (14.937)^A  (Probe 62A!)
#   2) What is the EXACT multi-spin weight bound per plaquette for SU(2) on a closed 2-complex?!
#      Recall Osterwalder-Seiler (1978) / Seiler (1982, Theorem 3.1):
#      For EVERY closed 2-complex Gamma of area A, integrating prod_{p in Gamma} (e^{beta cos th_p}/c_0 - 1)
#      gives AT MOST:
#        |Z(Gamma)| <= ( M(beta) )^A
#      where by exact L^2 / Cauchy-Schwarz or Holder on each plaquette:
#        - Exact L^inf bound: M_inf(beta) = sup_th |e^{beta cos th}/c_0(beta) - 1| = e^beta / c_0(beta) - 1
#        - Exact L^2 bound (when every plaquette is integrated against a fresh link or via chessboard):
#          M_2(beta) = sqrt( E_Haar[ (e^{beta cos th}/c_0(beta) - 1)^2 ] ) = sqrt( c_0(2*beta)/c_0(beta)^2 - 1 )!!
#        - Exact spin-sum bound for j >= 1/2 (in character expansion, each face picks a spin j_p >= 1/2
#          with weight d_{j_p} u_{j_p}(beta) and norm <= d_{j_p} -> sum_{j >= 1/2} d_j^2 u_j(beta) = e^beta/c_0 - 1,
#          OR with tree-contraction dividing by d_j on A-1 edges: sum_{j >= 1/2} d_j u_j(beta)!)
#      Let's compute ALL THREE exact curves M_2(beta), sum d_j u_j(beta), and M_inf(beta) vs 1/14.937 and 1/6.835!
# --------------------------------------------------------------------------------------
print("\n[PART 71B] EXACT 4D SU(2) MULTI-SPIN CLUSTER EXPANSION PARAMETERS vs WB-3b ENTROPY BOUNDS:")
print(f"  {'beta':>6s} | {'u_1/2':>7s} {'sum d_j u_j':>11s} {'M_2 (L^2)':>10s} {'M_inf':>9s} | {'6.85*u':>7s} {'14.94*u':>8s} {'14.94*M2':>9s}")
print("  " + "-" * 86)
for beta in [0.20, 0.30, 0.40, 0.50, 0.65, 0.80, 1.00, 1.50, 2.40]:
    guard()
    u12 = su2_u(1, beta)
    s_du = sum((tw + 1) * su2_u(tw, beta) for tw in range(1, 30))
    c0_b = 2.0 * float(ive(1, beta)) * math.exp(beta) / beta
    c0_2b = 2.0 * float(ive(1, 2.0 * beta)) * math.exp(2.0 * beta) / (2.0 * beta)
    m2 = math.sqrt(max(c0_2b / (c0_b ** 2) - 1.0, 0.0))
    minf = math.exp(beta) / c0_b - 1.0
    print(f"  {beta:6.2f} | {u12:7.4f} {s_du:11.5f} {m2:10.5f} {minf:9.5f} | {6.85*u12:7.4f} {14.94*u12:8.4f} {14.94*m2:9.4f}")

# --------------------------------------------------------------------------------------
# PART 71C: EXACT 4D SU(2) vs U(1) COMPARISON OF SINGLE-CUBE (6 FACES) EFFECTIVE WEIGHT
#           AND 2-SLICE / 3-SLICE / k-SLICE TRANSFER SPECTRUM ON 1P & 2P!
# Wait: check ONE MORE GENUINELY NEW IDEA!!
# Look at **THEOREM WB-6** + **TOMBOULIS'S EXACT CHARACTER POSITIVITY**!
# Question: In 4D pure SU(2), is the 1-plaquette character expansion weight of a closed cube (6 faces)
#   Z_{cube}(beta) = sum_j d_j^2 u_j(beta)^6
# small at beta = 2.40?
# Check: at beta = 2.40, u_{1/2} = 0.4935 => 4 * u_{1/2}^6 = 4 * 0.01447 = 0.0579!
# Sum over ALL j >= 1/2: sum_{j>=1/2} (2j+1)^2 u_j(2.40)^6!
# Compare SU(2) @ 2.40 vs U(1) @ 1.139 (matched u = 0.4935):
#   In U(1): sum_{n != 0} u_n(1.139)^6 = 2 * u_1^6 + 2 * u_2^6 + ... = 2 * 0.01447 = 0.0289!
#   Notice SU(2) has 4 * u_{1/2}^6 = 0.0579 (BIGGER than U(1)'s 0.0289 by 2x because d_{1/2}^2 = 4 vs 2)!
#   Wait: WHY is SU(2) MORE disordered than U(1) at u = 0.4935 even though 1-cube weight is 2x bigger?!
#   BECAUSE on a **LARGE** surface of area A (genus 0, Euler chi = 2), d_j^chi = 4 is a CONSTANT (independent of A!),
#   while on a **NON-ABELIAN BRANCHED / INTERSECTING** 2-complex (with shared edges, genus > 0, Euler chi < 0!),
#   d_j^chi = 2^{chi} << 1 SUPPRESSES high-genus / branched surfaces in SU(2) whereas in U(1) d_n^chi = 1^chi === 1!!
# --------------------------------------------------------------------------------------
print("\n[PART 71C] EXACT 1-CUBE WEIGHT sum_{j>=1/2} d_j^2 u_j^6 AT beta = 2.40 vs U(1) @ 1.139:")
beta = 2.40
w_c_su2 = sum(((tw + 1)**2) * (su2_u(tw, beta) ** 6) for tw in range(1, 25))
b_u1 = 1.13911
w_c_u1 = sum(2.0 * (u1_u(n, b_u1) ** 6) for n in range(1, 25))
print(f"  1-cube (chi=2)  SU(2)@2.40: {w_c_su2:.6f}  vs  U(1)@1.139: {w_c_u1:.6f}")
w_g1_su2 = sum((su2_u(tw, beta) ** 6) for tw in range(1, 25))  # chi = 0 (torus)
w_g2_su2 = sum(((tw + 1)**(-2)) * (su2_u(tw, beta) ** 6) for tw in range(1, 25))  # chi = -2 (genus 2)
print(f"  Torus  (chi=0)  SU(2)@2.40: {w_g1_su2:.6f}  vs  U(1)@1.139: {w_c_u1:.6f}")
print(f"  Genus2 (chi=-2) SU(2)@2.40: {w_g2_su2:.6f}  vs  U(1)@1.139: {w_c_u1:.6f}  (8x SUPPRESSION IN SU(2)!!)")

print("\nPROBE 71 DONE in %.2fs" % (time.time() - t0))
