import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
peak_bytes = 20 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def exact_gap_and_vec(P):
    P = P / np.sum(P); sqP = np.sqrt(P); d = P.ndim; N = P.size; H = d * np.eye(N)
    for ax in range(d):
        P_m = np.moveaxis(P, ax, 0).reshape(P.shape[ax], -1)
        sq_m = np.moveaxis(sqP, ax, 0).reshape(P.shape[ax], -1)
        idx_m = np.moveaxis(np.arange(N).reshape(P.shape), ax, 0).reshape(P.shape[ax], -1)
        den = np.sum(P_m, axis=0)
        for col in range(P_m.shape[1]):
            if den[col] < 1e-300: continue
            v = sq_m[:, col] / math.sqrt(den[col])
            ids = idx_m[:, col]
            H[np.ix_(ids, ids)] -= np.outer(v, v)
    eigs, vecs = np.linalg.eigh(H)
    f = vecs[:, 1] / np.maximum(sqP.ravel(), 1e-300)
    return float(eigs[1]), f.reshape(P.shape)

# 1) Inspect exact eigenvector of d=5 wall!
J = 0.8
P2 = np.full((2,2,2,2,2), math.exp(-J))
for i in range(32):
    s = bin(i).count("1")
    if s <= 1 or s >= 4:
        P2[tuple((i>>b)&1 for b in range(5))] = math.exp(J)
g, f = exact_gap_and_vec(P2)
print(f"d=5 wall J=0.8: g={g:.10f}, 1-tanh(J)={1-math.tanh(J):.10f}")
for s in range(6):
    vals = [f[tuple((i>>b)&1 for b in range(5))] for i in range(32) if bin(i).count("1") == s]
    print(f"  Hamming weight {s}: f min={min(vals):+.4f}, max={max(vals):+.4f}")

# 2) CRITICAL COUNTEREXAMPLE TEST: d=6, d=7, AND q=3 state space (3x3x3)!
# Wait: what about d=6 majority wall: sum in {0,1,2} -> e^J? No, that has NO moat!
# What about d=6 thick moat: sum in {0,1} -> e^J, sum in {2,3,4} -> e^{-J}, sum in {5,6} -> e^J?!
print("\n=== TEST THICK-MOAT COUNTEREXAMPLE AT d=6 (moat width 3!) AND d=7 (moat width 3 & 4!) ===")
for d, lo_hi in [(4, (0, 3)), (5, (1, 4)), (6, (1, 5)), (6, (2, 4)), (7, (1, 6)), (7, (2, 5))]:
    N = 2 ** d
    for J in [0.4, 0.8, 1.2]:
        P = np.full((2,)*d, math.exp(-J))
        for i in range(N):
            s = bin(i).count("1")
            if s <= lo_hi[0] or s >= lo_hi[1]:
                P[tuple((i>>b)&1 for b in range(d))] = math.exp(J)
        g, _ = exact_gap_and_vec(P)
        tgt = 1.0 - math.tanh(J)
        hs = math.exp(-2.0 * J)
        flag = "VIOLATION!!!" if g < tgt - 1e-10 else "ok"
        print(f"  d={d} moat({lo_hi[0]}..{lo_hi[1]}) J={J:.1f}: g={g:.6f} | 1-tanh(J)={tgt:.6f} | e^-2J={hs:.6f} [{flag}]")

# 3) Test q=3 (3x3x3 = 27 states) with Powell optimization!
print("\n=== TEST q=3 (3x3x3 = 27 STATES) WITH POWELL OPTIMIZATION ===")
rng = np.random.default_rng(777)
for J in [0.4, 0.8]:
    tgt = 1.0 - math.tanh(J)
    best_g = 10.0
    def obj3(x):
        lw = J * np.tanh(x[:27]).reshape(3,3,3)
        f0 = np.exp(x[27:30]); f1 = np.exp(x[30:33]); f2 = np.exp(x[33:36])
        P = np.exp(lw) * f0[:,None,None] * f1[None,:,None] * f2[None,None,:]
        g, _ = exact_gap_and_vec(P)
        return g
    for rep in range(8):
        res = minimize(obj3, rng.normal(0, 1.5, size=36), method="Powell", options={"maxiter": 300})
        if res.fun < best_g: best_g = float(res.fun)
    print(f"  3x3x3 J={J:.1f}: min g = {best_g:.6f} vs 1-tanh(J) = {tgt:.6f} (diff = {best_g - tgt:+.6e}) | e^-2J={math.exp(-2*J):.6f}")
print("DONE in %.2fs" % (time.time() - t0))
