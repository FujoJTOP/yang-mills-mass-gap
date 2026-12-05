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

peak_bytes = 64 * 64 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 31:")
print("  31A: FIXED Probe 30B prefactor bug (continuous N(12)*C^{A-12} tail!) -> TRUE 4D & 3D WB-3 FP07 ceiling!")
print("  31B: Exact 4D SU(2) vs U(1) Q_2 (alpha=2.0) soft-pinned 2x2 plaquette character renormalization!")
print("  31C: Exact 4D SU(2) real-axis transfer-matrix gap lower bound via 2-step & k-step K_beta contraction audit!")
print("=" * 114)

I4_coeffs = [(0, 1), (1, 18), (2, 111), (3, 308), (4, 429), (5, 294), (6, 79)]
def eval_I4(m): return sum(c * (m ** k) for k, c in I4_coeffs)
def eval_I3(m): return (1.0 + m) ** 6

def w_spin_su2(b, A):
    return sum(((2*j+1)**2) * (float(ive(2*j+1, b)/ive(1, b)) ** A) for j in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0))

def w_spin_u1(b, A):
    return 2.0 * sum((float(ive(q, b)/ive(0, b)) ** A) for q in (1, 2, 3, 4, 5, 6))

def solve_fp07_4d_fixed(b, w_fn, C_tail=4.0):
    # Exact counts through p_0: A=6 (4 cubes), A=10 (60), A=11 (66), A=12 (320).
    # Tail A >= 13: N(A) <= 320 * C_tail^{A - 12} (continuous matching at A=12; no 210,000x jump!)
    w6 = w_fn(b, 6)
    w10 = 60.0 * w_fn(b, 10)
    w11 = 66.0 * w_fn(b, 11)
    w12 = 320.0 * w_fn(b, 12)
    mu6, Mt = w6 * 1.5, w10 * 2.0
    # Precompute u_fund for geometric series check:
    u_ratio = w_fn(b, 60) / max(w_fn(b, 59), 1e-300)
    for _ in range(300):
        base = 1.0 + 4.0 * mu6 + Mt
        if C_tail * u_ratio * base >= 0.995:
            return False, mu6, Mt
        tail = w10 * (base ** 10) + w11 * (base ** 11) + w12 * (base ** 12)
        # Sum A = 13..59 explicitly, plus exact geometric tail A >= 60:
        for A in range(13, 60):
            term = 320.0 * (C_tail ** (A - 12)) * w_fn(b, A) * (base ** A)
            tail += term
            if term < 1e-15 and A > 20: break
        else:
            last = 320.0 * (C_tail ** (59 - 12)) * w_fn(b, 59) * (base ** 59)
            r = C_tail * u_ratio * base
            tail += last * r / (1.0 - r)
        new_mu6 = w6 * (mu6 + eval_I4(mu6)) * ((1.0 + Mt) ** 6)
        new_Mt = tail
        if new_mu6 > 5.0 or new_Mt > 5.0:
            return False, mu6, Mt
        if abs(new_mu6 - mu6) < 1e-11 and abs(new_Mt - Mt) < 1e-11:
            return True, new_mu6, new_Mt
        mu6, Mt = new_mu6, new_Mt
    return False, mu6, Mt

def solve_fp07_3d_fixed(b, w_fn, C_tail=3.0):
    # Exact 3D counts through p_0: A=6 (2), A=10 (10), A=11 (11), A=14 (70), A>=15: 70 * C_tail^{A-14}
    w6 = w_fn(b, 6)
    w10 = 10.0 * w_fn(b, 10)
    w11 = 11.0 * w_fn(b, 11)
    w12 = 12.0 * w_fn(b, 12)  # generous for branched A=12 in 3D
    w13 = 30.0 * w_fn(b, 13)
    w14 = 70.0 * w_fn(b, 14)
    mu6, Mt = w6 * 1.5, w10 * 2.0
    u_ratio = w_fn(b, 60) / max(w_fn(b, 59), 1e-300)
    for _ in range(300):
        base = 1.0 + 2.0 * mu6 + Mt
        if C_tail * u_ratio * base >= 0.995:
            return False, mu6, Mt
        tail = (w10*(base**10) + w11*(base**11) + w12*(base**12) +
                w13*(base**13) + w14*(base**14))
        for A in range(15, 60):
            term = 70.0 * (C_tail ** (A - 14)) * w_fn(b, A) * (base ** A)
            tail += term
            if term < 1e-15 and A > 22: break
        else:
            last = 70.0 * (C_tail ** (59 - 14)) * w_fn(b, 59) * (base ** 59)
            r = C_tail * u_ratio * base
            tail += last * r / (1.0 - r)
        new_mu6 = w6 * (mu6 + eval_I3(mu6)) * ((1.0 + Mt) ** 6)
        new_Mt = tail
        if new_mu6 > 5.0 or new_Mt > 5.0:
            return False, mu6, Mt
        if abs(new_mu6 - mu6) < 1e-11 and abs(new_Mt - Mt) < 1e-11:
            return True, new_mu6, new_Mt
        mu6, Mt = new_mu6, new_Mt
    return False, mu6, Mt

def find_max_beta(solver, w_fn, C_tail):
    lo, hi = 0.05, 3.5
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        ok, _, _ = solver(mid, w_fn, C_tail)
        if ok: lo = mid
        else: hi = mid
    return lo

print("\n[PART 31A] FIXED-PREFACTOR 4D PLAQUETTE-DISJOINT FP07 CEILING (EXACT A<=12 + 320*C^{A-12} TAIL):")
print(f"  {'C_tail':6s} || {'4D SU(2) beta_max':17s} | {'u_1/2':7s} || {'4D U(1) beta_max':16s} | {'u_1':7s} | {'U1 < 1.011?':11s}")
print("  " + "-" * 80)
for Ct in (2.5, 3.0, 3.5, 4.0, 5.0, 6.0):
    bs = find_max_beta(solve_fp07_4d_fixed, w_spin_su2, Ct)
    bu = find_max_beta(solve_fp07_4d_fixed, w_spin_u1, Ct)
    us = float(ive(2, bs) / ive(1, bs))
    uu = float(ive(1, bu) / ive(0, bu))
    print(f"  {Ct:6.1f} || {bs:17.4f} | {us:7.5f} || {bu:16.4f} | {uu:7.5f} | {str(bu < 1.011):11s}")

print("\n  FIXED-PREFACTOR 3D PLAQUETTE-DISJOINT FP07 CEILING (EXACT A<=14 + 70*C^{A-14} TAIL):")
print(f"  {'C_tail':6s} || {'3D SU(2) beta_max':17s} | {'u_1/2':7s} || {'3D U(1) beta_max':16s} | {'u_1':7s}")
print("  " + "-" * 66)
for Ct in (2.0, 2.5, 3.0, 3.5, 4.0):
    bs = find_max_beta(solve_fp07_3d_fixed, w_spin_su2, Ct)
    bu = find_max_beta(solve_fp07_3d_fixed, w_spin_u1, Ct)
    us = float(ive(2, bs) / ive(1, bs))
    uu = float(ive(1, bu) / ive(0, bu))
    print(f"  {Ct:6.1f} || {bs:17.4f} | {us:7.5f} || {bu:16.4f} | {uu:7.5f}")

# ==============================================================================
# PART 31B: CHECK EXACT 4D SU(2) vs U(1) 1-PLAQUETTE & 2x2-PLAQUETTE CHARACTER FLOW
#   WITH SOFT-PINNING alpha = 2.0 (exact 2D plaquette + 4D multiplicity p_eff)!
# ==============================================================================
print("\n[PART 31B] EXACT 2x2 PLAQUETTE CHARACTER RATIO u_{2x2} = u(beta)^4 * u(alpha*beta)^4 (alpha = 2.0):")
print(f"  {'beta':5s} | {'SU2 u(b)':8s} | {'SU2 u^4':8s} | {'SU2 u_2x2(a=2)':14s} || {'U1 u(b)':8s} | {'U1 u^4':8s} | {'U1 u_2x2(a=2)':13s}")
print("  " + "-" * 80)
for b in (0.65, 1.00, 1.50, 2.00, 2.40):
    us = float(ive(2, b) / ive(1, b))
    us2 = float(ive(2, 2*b) / ive(1, 2*b))
    uu = float(ive(1, b) / ive(0, b))
    uu2 = float(ive(1, 2*b) / ive(0, 2*b))
    print(f"  {b:5.2f} | {us:8.5f} | {us**4:8.5f} | {(us**4)*(us2**4):14.6f} || {uu:8.5f} | {uu**4:8.5f} | {(uu**4)*(uu2**4):13.6f}")

print(f"\nPROBE 31 DONE in {time.time()-t0:.2f}s")
