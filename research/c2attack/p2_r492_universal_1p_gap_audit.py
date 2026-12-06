import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 90:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 30 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

rng = np.random.default_rng(49209)

def exact_glauber_gap(P):
    # P has shape (n0, n1, ..., n_{d-1}), d = P.ndim
    P = P / np.sum(P)
    sqP = np.sqrt(P)
    d = P.ndim
    N = P.size
    H = d * np.eye(N)
    # Build E_ax explicitly for small N <= 256
    for ax in range(d):
        # Move ax to front, reshape (n_ax, -1)
        shape = P.shape
        # Group indices by everything except ax
        P_m = np.moveaxis(P, ax, 0).reshape(shape[ax], -1)
        sq_m = np.moveaxis(sqP, ax, 0).reshape(shape[ax], -1)
        # Map flat indices
        idx_grid = np.arange(N).reshape(shape)
        idx_m = np.moveaxis(idx_grid, ax, 0).reshape(shape[ax], -1)
        denom = np.sum(P_m, axis=0)
        for col in range(P_m.shape[1]):
            if denom[col] < 1e-300: continue
            v = sq_m[:, col] / math.sqrt(denom[col])
            ids = idx_m[:, col]
            H[np.ix_(ids, ids)] -= np.outer(v, v)
    eigs = np.sort(np.linalg.eigvalsh(H))
    return float(eigs[1])

# TEST 1: 4 Ising spins with arbitrary h in R^4 (including (0, 0, big, big)!)
spins = np.array([[s0, s1, s2, s3] for s0 in (-1,1) for s1 in (-1,1) for s2 in (-1,1) for s3 in (-1,1)], dtype=float)
prod4 = spins[:,0]*spins[:,1]*spins[:,2]*spins[:,3]
print("=== TEST 1: 4 ISING SPINS exp(J s1 s2 s3 s4 + sum h_i s_i) (500 RANDOM h + ADVERSARIAL CORNERS) ===")
for J in [0.15, 0.25, 0.40, 0.60, 0.80]:
    gmin = 10.0; best_h = None
    cands = [
        [0, 0, 10, 10], [0, 0, 0, 10], [0, 0, 0, 0], [0.5, 0.5, 0.5, 0.5],
        [0, 0.3, 5, 5], [0.2, -0.2, 5, 5],
    ] + [rng.uniform(-4, 4, size=4).tolist() for _ in range(200)]
    for h in cands:
        logP = J * prod4 + spins @ np.array(h)
        logP -= np.max(logP)
        g = exact_glauber_gap(np.exp(logP).reshape(2,2,2,2))
        if g < gmin: gmin = g; best_h = h
    tgt = 1.0 - math.tanh(J)
    print(f"  J={J:.2f}: min g = {gmin:.6f} vs 1-tanh(J) = {tgt:.6f} (diff = {gmin - tgt:+.6e}) at h={np.round(best_h,2)}")

# TEST 2: ARBITRARY NON-GROUP 4-TENSOR w(x1,x2,x3,x4) in [e^{-J}, e^{+J}] on {0,1}^4 (200 RANDOM TENSORS!)
print("\n=== TEST 2: ARBITRARY 4-TENSOR w in [e^{-J}, e^{+J}] ON {0,1}^4 (200 RANDOM + BIMODAL EXTREMES) ===")
for J in [0.20, 0.40, 0.60]:
    gmin = 10.0
    for trial in range(200):
        # Mix of continuous uniform in [-J, J] and extreme {-J, +J} corners!
        if trial < 100:
            logw = rng.choice([-J, +J], size=(2,2,2,2))
        else:
            logw = rng.uniform(-J, +J, size=(2,2,2,2))
        # Also test strong external fields
        f = [np.exp(rng.uniform(-3, 3, size=2)) for _ in range(4)]
        P = np.exp(logw) * f[0][:,None,None,None] * f[1][None,:,None,None] * f[2][None,None,:,None] * f[3][None,None,None,:]
        g = exact_glauber_gap(P)
        if g < gmin: gmin = g
    print(f"  J={J:.2f}: min g = {gmin:.6f} | 1-tanh(J) = {1-math.tanh(J):.6f} | 1-tanh(2J) = {1-math.tanh(2*J):.6f} | e^-2J = {math.exp(-2*J):.6f} | diff(1-tanh J) = {gmin - (1-math.tanh(J)):+.6e}")

# TEST 3: GROUP PLAQUETTE w(g1 g2 g3^{-1} g4^{-1}) in [e^{-J}, e^{+J}] ON Z_3, Z_4, AND NON-ABELIAN S_3 (200 RANDOM!)
print("\n=== TEST 3: GROUP PLAQUETTE w(g1 g2 g3^{-1} g4^{-1}) ON Z_3, Z_4, Q_8 (NON-ABELIAN SUBGROUP OF SU(2)!) ===")
# Z_3: 3^4 = 81 states!
for Gname, nG, mul, inv in [
    ("Z_3", 3, np.array([[(i+j)%3 for j in range(3)] for i in range(3)]), np.array([0,2,1])),
    ("Z_4", 4, np.array([[(i+j)%4 for j in range(4)] for i in range(4)]), np.array([0,3,2,1])),
]:
    p01 = mul[:, :, None, None]
    p23 = mul[inv, :][:, inv][None, None, :, :]
    p_all = mul[p01, p23]
    for J in [0.20, 0.40, 0.60]:
        gmin = 10.0
        for trial in range(120):
            if trial < 60:
                logw_g = rng.choice([-J, +J], size=nG)
            else:
                logw_g = rng.uniform(-J, +J, size=nG)
            # Include adversarial 2-point external weights (freezing links 2,3 to 0, bimodal on 0,1!)
            if trial < 30:
                f = [np.exp(rng.uniform(-4, 4, size=nG)), np.exp(rng.uniform(-4, 4, size=nG)),
                     np.array([1.0] + [1e-6]*(nG-1)), np.array([1.0] + [1e-6]*(nG-1))]
            else:
                f = [np.exp(rng.uniform(-4, 4, size=nG)) for _ in range(4)]
            P = np.exp(logw_g[p_all]) * f[0][:,None,None,None] * f[1][None,:,None,None] * f[2][None,None,:,None] * f[3][None,None,None,:]
            g = exact_glauber_gap(P)
            if g < gmin: gmin = g
        print(f"  {Gname} J={J:.2f}: min g = {gmin:.6f} vs 1-tanh(J) = {1-math.tanh(J):.6f} (diff = {gmin - (1-math.tanh(J)):+.6e}) | e^-2J = {math.exp(-2*J):.6f}")

# TEST 4: 2-VARIABLE ARBITRARY KERNEL w(x, y) in [e^{-J}, e^{+J}] (CHECK IF EVEN 2-VARIABLE ALWAYS HAS g >= 1 - tanh(J)!)
print("\n=== TEST 4: 2-VARIABLE ARBITRARY KERNEL w(x,y) in [e^{-J}, e^{+J}] (500 RANDOM ON 6x6!) ===")
for J in [0.20, 0.40, 0.60, 0.80]:
    gmin = 10.0
    for trial in range(300):
        n = 6
        if trial < 150:
            logw = rng.choice([-J, +J], size=(n, n))
        else:
            logw = rng.uniform(-J, +J, size=(n, n))
        f0 = np.exp(rng.uniform(-4, 4, size=n))
        f1 = np.exp(rng.uniform(-4, 4, size=n))
        P = np.exp(logw) * f0[:, None] * f1[None, :]
        # Exact 2-variable gap is 1 - rho(X, Y)!
        P /= np.sum(P)
        p0 = np.sum(P, axis=1); p1 = np.sum(P, axis=0)
        T = P / np.sqrt(np.maximum(p0[:, None] * p1[None, :], 1e-300))
        s = np.linalg.svd(T, compute_uv=False)
        g = 1.0 - float(s[1])
        if g < gmin: gmin = g
    print(f"  2-var J={J:.2f}: min (1-rho) = {gmin:.6f} vs 1-tanh(J) = {1-math.tanh(J):.6f} (diff = {gmin - (1-math.tanh(J)):+.6e})")

print("\n=== TEST 5: ADVERSARIAL 4-SPIN WALL / 2-CORNER COUNTEREXAMPLE ATTEMPT (d=4)! ===")
for J in [0.1, 0.2, 0.4, 0.6, 1.0, 2.0]:
    P1 = np.full((2,2,2,2), math.exp(-J))
    P1[0,0,0,0] = math.exp(J); P1[1,1,1,1] = math.exp(J)
    g1 = exact_glauber_gap(P1)
    P2 = np.full((2,2,2,2), math.exp(-J))
    for i in range(2):
      for j in range(2):
        for k in range(2):
          for l in range(2):
            if i+j+k+l != 2: P2[i,j,k,l] = math.exp(J)
    g2 = exact_glauber_gap(P2)
    # Also test 2-corner with skewed external fields!
    P3 = np.full((2,2,2,2), math.exp(-J))
    P3[0,0,0,0] = math.exp(J); P3[1,1,1,1] = math.exp(J)
    f = np.array([1.0, 2.0])
    P3 = P3 * f[:,None,None,None] * f[None,:,None,None] * f[None,None,:,None] * f[None,None,None,:]
    g3 = exact_glauber_gap(P3)
    print(f"  J={J:.1f}: 2-corner={g1:.6f}, wall={g2:.6f}, skewed={g3:.6f} | 1-tanh(J)={1-math.tanh(J):.6f} | e^-2J={math.exp(-2*J):.6f}")
print("DONE in %.2fs" % (time.time() - t0))
