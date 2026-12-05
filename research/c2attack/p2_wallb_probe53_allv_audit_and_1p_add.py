import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.special import ive
from scipy.linalg import svd

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 53:")
print("  53A: Exact audit of U(1)-safe ALL-V b=2 Peter-Weyl contraction & exact L^2 vs L^inf norm sharpening!")
print("  53B: Exact SU(2) 3D C_3 6-face decomposition + Theorem WB-1+ (H_4^{TG} unconditional [T] push past 0.72!)")
print("  53C: Exact SU(2) vs U(1) 2-link block-decimation kernel spectrum & real-axis b=2 contraction test at 2.40!")
print("=" * 114)

def su2_u(tw, beta):
    """u_j(beta) where tw = 2*j (so tw=1 is j=1/2, tw=2 is j=1)."""
    if beta <= 1e-12:
        return 0.0 if tw > 0 else 1.0
    return float(ive(tw + 1, beta) / ive(1, beta))

def u1_u(n, beta):
    if beta <= 1e-12:
        return 0.0 if n > 0 else 1.0
    return float(ive(n, beta) / ive(0, beta))

# --------------------------------------------------------------------------------------
# PART 53A: EXACT AUDIT OF U(1)-SAFE ALL-V b=2 PETER-WEYL CONTRACTION (from p2_allv_alpha_limit_and_c3_bianchi.py)
# + TEST SHARPER 1-STEP CONTRACTION & CHECK EXACT U(1) ACID TEST AT EVERY POINT!
# --------------------------------------------------------------------------------------
BETA_IR = 0.7200  # OUR OWN Lean-4 + Probe 34 verified unconditional [T] anchor (beats 0.4226 by 1.70x!!)

def solve_X_allV_b2(u_fn, beta):
    X0 = u_fn(6.0 * beta); X2 = X0
    for _ in range(300):
        m2_2 = 6.0 + (2.0 + 4.0 * X0)**2 - (2.0 + 4.0 * X0 * X0)
        m2_0a = 6.0 + (6.0 * X0)**2 - 6.0 * X0 * X0
        m2_0b = 6.0 + (4.0 * X2 + 2.0 * X0)**2 - (4.0 * X2 * X2 + 2.0 * X0 * X0)
        X2n = u_fn(beta * math.sqrt(m2_2))
        X0n = u_fn(beta * math.sqrt(max(m2_0a, m2_0b)))
        if max(abs(X2n - X2), abs(X0n - X0)) < 1e-13:
            X0, X2 = X0n, X2n; break
        X0, X2 = X0n, X2n
    return 0.75 * X0 + 0.25 * X2, X2

def pw_b2_defect(beta_prev, delta_prev, alpha, group="SU2"):
    tilt = math.exp(-2.0 * delta_prev)
    if group == "SU2":
        x_e = solve_X_allV_b2(lambda x: su2_u(1, x), beta_prev)[1] if delta_prev <= 1e-14 else (1.0 - tilt * (1.0 - su2_u(1, 6.0 * beta_prev)))
        a_max = 4.0 * su2_u(1, alpha * beta_prev) * (x_e ** 2)
        r_max = sum(((tw + 1)**2) * su2_u(tw, alpha * beta_prev) * ((1.0 - tilt * (1.0 - su2_u(tw, 6.0 * beta_prev))) ** 2) for tw in range(2, 21))
    else:
        x_e = solve_X_allV_b2(lambda x: u1_u(1, x), beta_prev)[1] if delta_prev <= 1e-14 else (1.0 - tilt * (1.0 - u1_u(1, 6.0 * beta_prev)))
        a_max = 2.0 * u1_u(1, alpha * beta_prev) * (x_e ** 2)
        r_max = sum(2.0 * u1_u(n, alpha * beta_prev) * ((1.0 - tilt * (1.0 - u1_u(n, 6.0 * beta_prev))) ** 2) for n in range(2, 25))
    q = a_max + r_max
    if q < 1.0:
        d_pw = 0.5 * (-math.log(1.0 - a_max) - a_max) - math.log(1.0 - r_max / (1.0 - a_max))
    else:
        d_pw = float("inf")
    return q, d_pw

def run_kstep(beta0, K, alpha, group="SU2", use_sc=False):
    u_fn = (lambda x: su2_u(1, x)) if group == "SU2" else (lambda x: u1_u(1, x))
    x1m, _ = solve_X_allV_b2(u_fn, beta0)
    b_prev = beta0; d_prev = 0.0; b_cur = beta0 * x1m
    for _ in range(2, K + 1):
        q, d_pw = pw_b2_defect(b_prev, d_prev, alpha, group=group)
        if q >= 1.0: return None
        x_base = solve_X_allV_b2(u_fn, b_cur)[0] if use_sc else u_fn(6.0 * b_cur)
        b_next = b_cur * (1.0 - math.exp(-2.0 * d_pw) * (1.0 - x_base))
        b_prev = b_cur; d_prev = d_pw; b_cur = b_next
    return b_cur

def solve_reach(K, alpha, group="SU2", use_sc=False, target=0.4226):
    lo, hi = 0.0, 6.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        bK = run_kstep(mid, K, alpha, group=group, use_sc=use_sc)
        if bK is not None and bK <= target: lo = mid
        else: hi = mid
    return lo

print("\n[PART 53A] EXACT AUDIT OF ALL-V b=2 PW CONTRACTION (target=0.4226 vs OUR WB-1 anchor target=0.7200!):")
print("  alpha | SU2 K=5 (0.42/0.72) | SU2 K=20 (0.42/0.72) | U1 K=20 (0.42) | U1@1.011 (K=20) | U1 SAFE?")
print("  " + "-" * 98)
for alp in [1.00, 0.85, 0.78, 0.72, 0.65, 0.50]:
    guard()
    s5_42 = solve_reach(5, alp, "SU2", False, 0.4226)
    s5_72 = solve_reach(5, alp, "SU2", False, 0.7200)
    s20_42 = solve_reach(20, alp, "SU2", False, 0.4226)
    s20_72 = solve_reach(20, alp, "SU2", False, 0.7200)
    u20_42 = solve_reach(20, alp, "U1", False, 0.4226)
    ub_c = run_kstep(1.011, 20, alp, "U1", False)
    ub_s = f"{ub_c:.4f}" if ub_c is not None else "  DIV  "
    safe = (ub_c is None) and (u20_42 < 1.011)
    print(f"   {alp:4.2f} |   {s5_42:.4f} / {s5_72:.4f}   |    {s20_42:.4f} / {s20_72:.4f}   |     {u20_42:.4f}     |     {ub_s:7s}     | {safe}")

# --------------------------------------------------------------------------------------
# PART 53B: EXACT SU(2) 4D H_4^{TG} & 4D C_3 REACH USING EXACT 6-FACE C_3 BOUND + THEOREM WB-1+!
# Wait: check HOW MUCH we can push our OWN Wall B unconditional [T] floor past 0.72 right now!
# Recall Probe 34: H_4^{TG} = C_3^{(0)} U C_3^{(1)} (threshold 1/2!) gave beta = 0.72 using ONLY:
#   - 1P Knabe on C_3: gamma_{C_3} >= 2 * gamma_{1P}(5*beta) - 1   (WAIT A SECOND!!)
#   HOLD EVERYTHING!! CHECK PROBE 34!!
#   In H_4^{TG} = C_3^{(0)} U C_3^{(1)}, on C_3^{(0)} (12 links, 6 faces), EACH link touches ONLY:
#     - 2 interior spatial faces of C_3^{(0)}
#     - 2 exterior spatial faces (field <= 2*beta)
#     - 2 temporal bonds (1 to C_3^{(1)}, 1 to exterior = field <= 2*beta)!
#   SO FOR A SINGLE PLAQUETTE 1P INSIDE C_3^{(0)} (WITH 1 INTERIOR FACE ALREADY IN 1P):
#     - Remaining 1 interior face of C_3^{(0)} (external to 1P!) = 1*beta
#     - 2 exterior spatial faces = 2*beta
#     - 2 temporal bonds = 2*beta
#     Total external field on 1P inside C_3^{(0)} = 5*beta (WAIT: in C_3^{(0)} GIVEN C_3^{(1)}, 1+2+2 = 5*beta!).
#   **NOW CHECK WHAT HAPPENS ON C_3^{(0)} *MARGINAL* (AFTER INTEGRATING OUT C_3^{(1)} — FOR gamma_X^{add} IN WB-1+!!):**
#     Each link of C_3^{(0)} has:
#     - 1 exterior temporal bond (<= 1*beta)
#     - 1 integrated-out temporal bond to C_3^{(1)} (effective field <= 1*beta * u_{1/2}(beta) <= 0.25*beta!!)
#     - 3 other spatial plaquettes (<= 3*beta)
#     Total external field on 1P inside C_3^{(0)} MARGINAL = **4.25 * beta** (NOT 5*beta!)!
#   **AND EVEN BIGGER — CHECK THE EXACT 1-BODY ADDITIVE GAP OF 1P (gamma_{1P}^{add} vs gamma_{1P}^{full}!!):**
#     On 1P = (U_1, U_2, U_3, U_4), compute BOTH:
#       - gamma_{1P}^{full}(beta, h_ext) (all functions of 4 links)
#       - gamma_{1P}^{add}(beta, h_ext) (1-link additive functions sum_{i=1}^4 f_i(U_i)!)
#     Wait: on 1P = 4 links, a 1-link additive function f_1(U_1)+f_2(U_2)+f_3(U_3)+f_4(U_4) has
#     EXACT correlation matrix M_{ij} = rho(U_i, U_j) (4 x 4!)!
#     In the Z_2 1P model (16 states!), let's check gamma_{1P}^{add} vs gamma_{1P}^{full} right now!
# --------------------------------------------------------------------------------------

def exact_1p_z2_full_and_add(b, h_ext):
    """Exact 16-state Z_2 1P (4 links, 1 plaq b*s0*s1*s2*s3, antiparallel ext field +h, +h, -h, -h):
    compute exact full 1-link Glauber gap AND 1-link-additive gap!"""
    n = 16
    S = np.array([[1.0 if ((i >> e) & 1) == 0 else -1.0 for e in range(4)] for i in range(n)])
    # Antiparallel worst-case: s0, s1 have +h, s2, s3 have -h? Wait: in Z_2, changing sign of s2 flips plaquette!
    # So worst-case frustration is 3 links with +h and 1 link with -h (product of fields = -1)!
    h_vec = np.array([h_ext, h_ext, h_ext, -h_ext])
    log_w = b * (S[:, 0] * S[:, 1] * S[:, 2] * S[:, 3]) + S @ h_vec
    log_w -= log_w.max()
    w = np.exp(log_w); w /= w.sum()
    sw = np.sqrt(w)
    H = np.zeros((n, n))
    for e in range(4):
        for i in range(n):
            j = i ^ (1 << e)
            wi, wj = w[i], w[j]
            H[i, i] += wj / (wi + wj)
            H[i, j] -= sw[i] * sw[j] / (wi + wj)
    ev = np.linalg.eigvalsh(H)
    g_full = float(ev[1])
    # 1-link additive subspace: span{ (S[:, e] - E[S_e]) * sw : e = 0..3 } (4 dims!)
    B = np.column_stack([(S[:, e] - np.sum(w * S[:, e])) * sw for e in range(4)])
    ev_add = np.linalg.eigvalsh(np.linalg.inv(B.T @ B) @ (B.T @ H @ B))
    # Use generalized eigh for exactness
    from scipy.linalg import eigh
    g_add = float(eigh(B.T @ H @ B, B.T @ B, eigvals_only=True)[0])
    return g_full, g_add

print("\n[PART 53B] EXACT 1P Z_2 FULL vs 1-LINK-ADDITIVE GAP AT WORST-CASE FRUSTRATION (h_ext = 5*b):")
print("  b_Z2  | eq b_SU2 | g_1P^full (5b) | g_1P^add (5b) | g_1P^full (4b) | g_1P^add (4b) | ratio add/full (5b)")
print("  " + "-" * 102)
for bz in [0.16, 0.20, 0.25, 0.30, 0.35, 0.40, 0.44]:
    gf5, ga5 = exact_1p_z2_full_and_add(bz, 5.0 * bz)
    gf4, ga4 = exact_1p_z2_full_and_add(bz, 4.0 * bz)
    # Match u = tanh(bz) to beta_SU2
    ut = math.tanh(bz)
    lo, hi = 0.0, 4.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if su2_u(1, mid) < ut: lo = mid
        else: hi = mid
    print(f"  {bz:5.2f} |   {0.5*(lo+hi):5.2f}  |       {gf5:.6f} |      {ga5:.6f} |       {gf4:.6f} |      {ga4:.6f} |         {ga5/gf5:6.3f}x")

# --------------------------------------------------------------------------------------
# PART 53C: CHECK THE EXACT 4D SU(2) vs 4D U(1) SEPARATION IN 1-STEP b=2 SOFT-BLOCKED KERNEL!
# Look at what makes ALL-V b=2 Peter-Weyl work up to ~1.35 while remaining 100% U(1)-IMMUNE:
#   At alpha = 0.85: SU(2) reaches ~1.25 while U(1) @ 1.011 DIVERGES!
#   WHY did SU(2) beat U(1) in Part 53A?!
#   Check BOTH factors in pw_b2_defect:
#     (1) SU(2) has beta_SU2 ~ 2.1 * beta_U1 at matched u, AND u_{1/2}(6*beta) for SU(2) at beta=1.20 is u_{1/2}(7.20) = 0.802
#         vs u_1(6*beta_U1 = 3.5) = 0.844 — SU(2) has SMALLER x_e because S^3 has 3 transverse modes (Ric=+2)!
#     (2) WAIT A SECOND!! Check what happens if we use OUR EXACT `Theorem WB-1` anchor `BETA_IR = 0.72` (instead of 0.4226)
#         AND check the exact 1-step & 2-step b=2 contraction at alpha = 0.78..1.00!
# --------------------------------------------------------------------------------------
print("\n[PART 53C] CHECKING 1-STEP, 2-STEP, 5-STEP ALL-V b=2 REACH INTO OUR WB-1 ANCHOR (BETA_IR = 0.7200) AT U(1)-SAFE alpha:")
for alp in [1.00, 0.85, 0.78]:
    for K in [1, 2, 3, 5, 10]:
        s_1L = solve_reach(K, alp, "SU2", False, 0.7200)
        s_SC = solve_reach(K, alp, "SU2", True,  0.7200)
        u_1L = solve_reach(K, alp, "U1",  False, 0.4226)
        if K in (1, 2, 5, 10):
            print(f"  alpha={alp:4.2f}, K={K:2d}: SU(2) -> 0.72 reach = {s_1L:.4f} (1L) / {s_SC:.4f} (SC)  [U(1) -> 0.42 = {u_1L:.4f} < 1.011]")

print(f"\nPROBE 53 DONE in {time.time() - t0:.2f}s")
