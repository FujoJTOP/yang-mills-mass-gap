"""
Probe 111 (Wall B — 1-Second Exact Adversarial External-Field Audit of `C_3` on 4D Z_2
and Continuous SU(2): Testing the Newly Discovered `2on` Free-Bond Cancellation Pattern!):

In Probe 110A, we discovered the EXACT worst-case external field on `1P`:
  `2on(5b) = [+5b, +5b, 0, 0]` pins 2 links to +1 and leaves 2 links free ->
  creates a free 2-link bond exp(b * U_3 U_4^{-1}) with gap 1 - u_1(b)!!
  Check: 1 - u_1 = 5/6 -> u_1 = 1/6 -> beta_SU2 = 0.679 (explains C2ATTACK-60's 0.648 wall!).

Now test the EXACT analogous adversarial external-field patterns on `C_3` (12 links, 6 faces,
external field |h_i| <= 4*b, Knabe threshold = 2/3 = 0.666667!):
  Pattern 1: `h = 0` (all 12 links zero field)
  Pattern 2: `2-free-bond`: pin 10 links to +4b, set 2 adjacent links (sharing face 0) to h = -b
             (cancelling their other face -> leaves a free 2-link bond of gap ~ 1 - u_1(b)!)
  Pattern 3: `4-free-face`: pin 8 links to +4b, set the 4 links of face 0 to h = -b
             (cancelling the 4 side faces -> leaves a free 1P plaquette of gap 2 - sqrt(1 + 3 u_1^2)!)
  Pattern 4: `2-opposite-free`: pin 6 links, leave 6 links free at h = 0 or -b!
  Pattern 5: `half-cube`: pin bottom face (4 links) + 4 verticals to +4b, top face at h = -b!
  Pattern 6: `aligned c*b` for c in {0.5, 1.0, 2.0, 4.0}!
  Pattern 7: `partial-2-pin` (2 links at +4b, 10 links at 0; 6 links at +4b, 6 links at 0; etc.)!

Compare exact `C_3` worst-case reach `b_max(C_3)` with `1P` (`b_max(1P) = 0.209`, `u_1 = 0.206`)
and `b_c(4D Z_2) = 0.4407` (`u_1 = 0.4142`)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 4096 * 12 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def ex(y, z): return y + 2 * z
def ey(x, z): return 4 + x + 2 * z
def ez(x, y): return 8 + x + 2 * y
faces_c3 = [
    [ex(0,0), ex(1,0), ey(0,0), ey(1,0)],  # f0: z=0 -> edges 0, 1, 4, 5
    [ex(0,1), ex(1,1), ey(0,1), ey(1,1)],  # f1: z=1 -> edges 2, 3, 6, 7
    [ex(0,0), ex(0,1), ez(0,0), ez(1,0)],  # f2: y=0 -> edges 0, 2, 8, 9
    [ex(1,0), ex(1,1), ez(0,1), ez(1,1)],  # f3: y=1 -> edges 1, 3, 10, 11
    [ey(0,0), ey(0,1), ez(0,0), ez(0,1)],  # f4: x=0 -> edges 4, 6, 8, 10
    [ey(1,0), ey(1,1), ez(1,0), ez(1,1)],  # f5: x=1 -> edges 5, 7, 9, 11
]

N = 4096
idx = np.arange(N)
s_arr = np.array([np.where((idx >> k) & 1, -1.0, 1.0) for k in range(12)])
px_l = [idx ^ (1 << k) for k in range(12)]
plaq_prod = np.array([s_arr[f[0]] * s_arr[f[1]] * s_arr[f[2]] * s_arr[f[3]] for f in faces_c3])

def exact_z2_c3(b, hvec):
    E = b * np.sum(plaq_prod, axis=0) + np.dot(hvec, s_arr)
    E -= np.max(E)
    w = np.exp(E); pi = w / np.sum(w); sp = np.sqrt(pi)
    d_l = [w[px] / (w + w[px]) for px in px_l]
    o_l = [np.sqrt(w * w[px]) / (w + w[px]) for px in px_l]
    def mv(v):
        out = 10.0 * float(np.dot(sp, v)) * sp
        for k in range(12):
            out += d_l[k] * v - o_l[k] * v[px_l[k]]
        return out
    ev = eigsh(LinearOperator((N, N), matvec=mv, dtype=np.float64), k=2, which='SA', tol=1e-7, return_eigenvectors=False)
    return float(np.min(ev))

def make_patterns(b):
    pats = []
    # 1. h = 0
    pats.append(("h=0", np.zeros(12)))
    # 2. 2-free-bond on face 0 (edges 0, 4 free at -b, rest +4b)
    h = np.full(12, 4*b); h[0] = -b; h[4] = -b; pats.append(("2bond(-b)", h))
    h = np.full(12, 4*b); h[0] = 0.0; h[4] = 0.0; pats.append(("2bond(0)", h))
    # 3. 3-free-vertex (edges 0, 4, 8 touching v0=(0,0,0) at 0 or -b, rest +4b!)
    h = np.full(12, 4*b); h[0] = 0.0; h[4] = 0.0; h[8] = 0.0; pats.append(("3vert(0)", h))
    h = np.full(12, 4*b); h[0] = -b; h[4] = -b; h[8] = -b; pats.append(("3vert(-b)", h))
    # 4. 4-free-face (face 0: edges 0,1,4,5 at -b or 0, rest +4b)
    h = np.full(12, 4*b); h[[0,1,4,5]] = -b; pats.append(("4face(-b)", h))
    h = np.full(12, 4*b); h[[0,1,4,5]] = 0.0; pats.append(("4face(0)", h))
    # 5. 6-free (all x,y on z=0 + 2 verticals -> 6 edges at 0, 6 at +4b)
    h = np.full(12, 4*b); h[[0,1,4,5,8,9]] = 0.0; pats.append(("6half(0)", h))
    h = np.full(12, 4*b); h[[0,1,4,5,8,9]] = -b; pats.append(("6half(-b)", h))
    # 6. 2-opposite-vertices (6 edges free at 0, 6 pinned +4b)
    h = np.full(12, 4*b); h[[0,4,8,3,7,11]] = 0.0; pats.append(("2oppv(0)", h))
    # 7. aligned c*b
    for c in [0.5, 1.0, 2.0, 4.0]:
        pats.append((f"al({c})", np.full(12, c*b)))
    # 8. 4-verticals pinned +4b, top & bottom 8 links free at 0 (creates 2 coupled 1Ps!)
    h = np.zeros(12); h[[8,9,10,11]] = 4*b; pats.append(("4vert_pin", h))
    # 9. 4-verticals pinned +4b, bottom 4 at +4b, top 4 at -b
    h = np.full(12, 4*b); h[[2,3,6,7]] = -b; pats.append(("top_cancel", h))
    return pats

print("=== Exact 4D Z_2 C_3 Adversarial External-Field Audit (Knabe threshold = 2/3 = 0.666667!) ===")
print("  b_Z2  | u1=tanh(b) | min_g(C_3) | worst pattern | 3*g - 2   | 3vert(0) | 4vert_pin | h=0")
for b in [0.20, 0.24, 0.28, 0.30, 0.32, 0.34, 0.36, 0.38]:
    guard()
    pats = make_patterns(b)
    res = {name: exact_z2_c3(b, hv) for name, hv in pats}
    w_name = min(res, key=res.get)
    mg = res[w_name]
    print(f"  {b:5.3f} | {math.tanh(b):10.5f} | {mg:10.6f} | {w_name:13s} | {3*mg-2:+9.5f} | {res['3vert(0)']:8.5f} | {res['4vert_pin']:9.5f} | {res['h=0']:7.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
