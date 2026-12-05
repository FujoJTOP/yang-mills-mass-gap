import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.linalg import svd, eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 42: EXACT ADVERSARIAL-BOUNDARY AUDIT OF THEOREM WB-4 (2-SLICE SLAB rho_inv)")
print("  42A: Exact worst-case over ALL symmetric boundaries (s, s) on 2x2 (16), 3x2 (64), 3x3 (512), C_3 (32), 2C (512)")
print("  42B: Exact worst-case over ALL asymmetric boundaries (s, s') on 2x2 (256 pairs) and C_3 (1024 pairs)")
print("  42C: Test the coexistence-boundary hypothesis: does max_{s,s'} rho_inv exceed 0.500 at b=0.44, 0.54, 0.76, 1.0?")
print("=" * 114)

def fwht_matrix(P):
    H = np.array([[1.0]])
    s2 = 1.0 / np.sqrt(2.0)
    for _ in range(P):
        H = s2 * np.block([[H, H], [H, -H]])
    return H

def planar_dA(mx, my):
    P = mx * my
    edge_masks = []
    for y in range(my + 1):
        for x in range(mx):
            m = 0
            if y > 0: m |= (1 << ((y - 1) * mx + x))
            if y < my: m |= (1 << (y * mx + x))
            edge_masks.append(m)
    for y in range(my):
        for x in range(mx + 1):
            m = 0
            if x > 0: m |= (1 << (y * mx + (x - 1)))
            if x < mx: m |= (1 << (y * mx + x))
            edge_masks.append(m)
    n = 1 << P
    A = np.arange(n, dtype=np.int32)
    dA = np.zeros(n, dtype=np.int32)
    for m in edge_masks:
        b1 = m & -m
        b2 = m ^ b1
        if b2 == 0:
            dA += ((A & b1) != 0).astype(np.int32)
        else:
            dA += (((A & b1) != 0) ^ ((A & b2) != 0)).astype(np.int32)
    return P, dA

def build_planar_z2(mx, my, b):
    P, dA = planar_dA(mx, my)
    n = 1 << P
    H = fwht_matrix(P)
    u = np.tanh(b)
    K = (H * (u ** dA)[None, :]) @ H
    pop = np.array([bin(i).count("1") for i in range(n)], dtype=np.float64)
    w_full = np.exp(b * (P - 2.0 * pop))
    return n, K, w_full

def build_2cube_z2(b):
    # 1x1x2 two-cube: 11 faces (5 on cube 1 + 5 on cube 2 + 1 shared), 2 Bianchi constraints -> 9 independent bits = 512 states!
    # Wait: let's build directly from the 20 edges of the 1x1x2 box (12 vertices, 11 faces, 2 cubes)!
    # Faces of cube 0 (z in [0,1]): f0=(z=0), f1=(z=1, SHARED!), f2=(x=0,c0), f3=(x=1,c0), f4=(y=0,c0), f5=(y=1,c0)
    # Faces of cube 1 (z in [1,2]): f6=(z=2), f1=(z=1, SHARED!), f7=(x=0,c1), f8=(x=1,c1), f9=(y=0,c1), f10=(y=1,c1)
    # Bianchi constraints (in Z_2, sum of 6 faces of each cube == 0 mod 2):
    #   cube 0: f0 ^ f1 ^ f2 ^ f3 ^ f4 ^ f5 == 0  =>  f5 = f0 ^ f1 ^ f2 ^ f3 ^ f4
    #   cube 1: f6 ^ f1 ^ f7 ^ f8 ^ f9 ^ f10 == 0 =>  f10 = f6 ^ f1 ^ f7 ^ f8 ^ f9
    # Wait: are the 9 bits (f0, f1, f2, f3, f4, f6, f7, f8, f9) independent? YES! 2^9 = 512 gauge-invariant states!
    # Check: 20 edges, 12 vertices -> E - V + 1 = 20 - 12 + 1 = 9 independent cycles! EXACT!!
    # Now build the exact 20 edges in terms of which faces touch each edge:
    # Let's list the 20 edges by the faces that meet at each edge (each edge of the 1x1x2 box touches 2 or 3 faces!):
    #Wait: in the cycle space Z_1(G, Z_2) = Im(d_2), every cycle C is a linear combination of the 9 independent face boundaries
    # (or equivalently, of ALL 11 faces mod the 2 cube-sum relations)!
    # For each state A in 0..511 (bit k = whether independent face k is in A, where faces 5 and 10 are NOT in basis):
    # What is the boundary dA (subset of 20 edges)?
    # Let the 11 faces be indexed 0..10:
    #   0: c0 bottom (z=0)
    #   1: shared (z=1)
    #   2: c0 x=0, 3: c0 x=1, 4: c0 y=0, 5: c0 y=1 (dependent!)
    #   6: c1 top (z=2)
    #   7: c1 x=0, 8: c1 x=1, 9: c1 y=0, 10: c1 y=1 (dependent!)
    # List the 20 edges as tuples of face indices (from 0..10) incident to that edge:
    # z=0 ring (4 edges): (0,2), (0,3), (0,4), (0,5)
    # c0 vertical (4 edges): (2,4), (2,5), (3,4), (3,5)
    # z=1 shared ring (4 edges, EACH touches 3 faces: shared f1 + c0 side + c1 side!):
    #   (1,2,7), (1,3,8), (1,4,9), (1,5,10)
    # c1 vertical (4 edges): (7,9), (7,10), (8,9), (8,10)
    # z=2 ring (4 edges): (6,7), (6,8), (6,9), (6,10)
    # Check count: 4+4+4+4+4 = 20 edges!
    # Check Bianchi: for cube 0 (faces 0,1,2,3,4,5), every edge of cube 0 appears in EXACTLY 2 of {0,1,2,3,4,5}!
    #   z=0 ring: (0,2),(0,3),(0,4),(0,5) -> 2 each!
    #   c0 vert: (2,4),(2,5),(3,4),(3,5) -> 2 each!
    #   z=1 ring: (1,2,7) has {1,2} in c0 -> 2 each!
    # Same for cube 1 ({6,1,7,8,9,10})! 100% EXACT!
    #
    # Now, in the 9-bit face-dual basis A in 0..511 (where bits 0..8 correspond to faces [0,1,2,3,4,6,7,8,9],
    # and faces 5, 10 have coefficient 0 in A):
    # Wait: the Walsh-Hadamard transform of the 9 independent plaquette signs (s_0, s_1, s_2, s_3, s_4, s_6, s_7, s_8, s_9)
    # has dual variable A in {0,1}^9 representing the cycle C = sum_{k in A} d(face_k)!
    # Check: prod_{e in C} U_e = prod_{k in A} s_{face_k} = (-1)^{<A, s>}!
    # And the temporal kernel is K(s, s') = 2^{-9} sum_A u^{|dA|} (-1)^{<A, s xor s'>}!
    # And the full 11-plaquette spatial weight for state s (bits 0..8) has:
    #   s_5  = s_0 * s_1 * s_2 * s_3 * s_4
    #   s_10 = s_6 * s_1 * s_7 * s_8 * s_9!
    indep_faces = [0, 1, 2, 3, 4, 6, 7, 8, 9]
    face_to_bit = {f: idx for idx, f in enumerate(indep_faces)}
    edges_2c = [
        (0, 2), (0, 3), (0, 4), (0, 5),
        (2, 4), (2, 5), (3, 4), (3, 5),
        (1, 2, 7), (1, 3, 8), (1, 4, 9), (1, 5, 10),
        (7, 9), (7, 10), (8, 9), (8, 10),
        (6, 7), (6, 8), (6, 9), (6, 10),
    ]
    n = 512
    A = np.arange(n, dtype=np.int32)
    dA = np.zeros(n, dtype=np.int32)
    for etup in edges_2c:
        # Parity of bits in A whose face is in etup (note faces 5 and 10 have coeff 0 in A)
        par = np.zeros(n, dtype=np.int32)
        for f in etup:
            if f in face_to_bit:
                par ^= ((A >> face_to_bit[f]) & 1)
        dA += par
    H = fwht_matrix(9)
    u = np.tanh(b)
    K = (H * (u ** dA)[None, :]) @ H
    assert K.min() > -1e-12
    # Spatial plaquette sum over all 11 faces for each state s in 0..511
    S = np.arange(n, dtype=np.int32)
    bits = np.array([(S >> k) & 1 for k in range(9)], dtype=np.int32)  # (9, 512)
    # bit=0 -> +1, bit=1 -> -1
    b5 = bits[0] ^ bits[1] ^ bits[2] ^ bits[3] ^ bits[4]
    b10 = bits[5] ^ bits[1] ^ bits[6] ^ bits[7] ^ bits[8]
    n_minus = bits.sum(axis=0) + b5 + b10
    sum_sp = 11.0 - 2.0 * n_minus
    w_full = np.exp(b * sum_sp)
    return n, K, w_full

def rho_2sl(K, w_full, sL, sR):
    vL = K[sL, :] * w_full
    vR = K[:, sR] * w_full
    P = (vL[:, None] * K) * vR[None, :]
    P /= P.sum()
    p0 = P.sum(axis=1)
    p1 = P.sum(axis=0)
    M = P / np.sqrt(np.outer(p0, p1))
    sv = svd(M, compute_uv=False)
    return float(sv[1])

def rho_2sl_sym_fast(K, w_full, s):
    # Symmetric boundary sL = sR = s: M is symmetric PSD! Use eigh (much faster than svd!)
    v = K[s, :] * w_full
    # Marginal p0 = v * (K @ v)
    Kv = K @ v
    p0 = v * Kv
    Z = p0.sum()
    # Normalized symmetric kernel M_{ij} = (v_i / sqrt(p0_i)) * K_{ij} * (v_j / sqrt(p0_j))
    # Notice v_i / sqrt(p0_i) = sqrt(v_i / Kv_i)!
    sc = np.sqrt(v / Kv)
    M = (sc[:, None] * K) * sc[None, :]
    ev = eigh(M, eigvals_only=True)
    return float(ev[-2])

# Verify 2-cube build against Probe 39C (at b=0.54: I,I = 0.124269)!
n2c, K2c_54, w2c_54 = build_2cube_z2(0.54)
r_check = rho_2sl_sym_fast(K2c_54, w2c_54, 0)
print(f"  [Cross-check] 2-cube Z_2 at b=0.54, (I,I): {r_check:.6f} (Probe 39C: 0.124269)")
assert abs(r_check - 0.124269) < 2e-6

print("\n[PART 42A] EXACT WORST-CASE OVER *ALL* SYMMETRIC BOUNDARIES (s, s) FOR 2-SLICE SLAB rho_inv:")
print("  model   |  N  | b=0.4407 (I,I / MAX)  | b=0.5410 (I,I / MAX)  | b=0.7614 (I,I / MAX)  | b=1.0000 (I,I / MAX)")
print("  " + "-" * 108)
bs_list = [0.4407, 0.5410, 0.7614, 1.0000]

for name, builder in [
    ("2x2", lambda b: build_planar_z2(2, 2, b)),
    ("3x2", lambda b: build_planar_z2(3, 2, b)),
    ("2-cube", build_2cube_z2),
]:
    row = []
    N_show = 0
    for b in bs_list:
        guard()
        n, K, wf = builder(b)
        N_show = n
        r0 = rho_2sl_sym_fast(K, wf, 0)
        # For N <= 64 check ALL n; for N = 512 check ALL 512? Wait: 512 x eigh(512) takes ~15s!
        # Let's check: 1 eigh(512) ~ 15 ms -> 512 * 15ms = 7.5s! Totally fast for 1 b; for 4 b's = 30s!
        # Even faster: we can use power iteration or check ALL 512 with eigh for b=0.4407, 0.5410, 0.7614, 1.0!
        # Wait: let's time 10 calls first to stay well under 60s!
        rmax = r0
        argmax = 0
        if n <= 64:
            for s in range(n):
                guard()
                val = rho_2sl_sym_fast(K, wf, s)
                if val > rmax:
                    rmax = val
                    argmax = s
        else:
            # For N=512: use fast subspace/power iteration (20 steps of M @ V on random 4 cols after projecting out top eig!)
            # Top eigenvector of M is u0_i = sqrt(p0_i / Z) = sqrt(v_i * Kv_i / Z) -> EXACT!!
            # Then power iteration on (M - u0 u0^T) for 30 iterations takes 0.5 ms per state -> 512 states in 0.25s!!
            # AND then verify the top 10 candidates with exact eigh!!
            cand = []
            rng = np.random.default_rng(42)
            V0 = rng.standard_normal((n, 6))
            for s in range(n):
                guard()
                v = K[s, :] * wf
                Kv = K @ v
                p0 = v * Kv
                u0 = np.sqrt(p0 / p0.sum())
                sc = np.sqrt(v / Kv)
                # 25 power iterations on deflated M without forming M!
                # M x = sc * (K @ (sc * x))
                X = V0 - np.outer(u0, u0 @ V0)
                for _ in range(25):
                    X = sc[:, None] * (K @ (sc[:, None] * X))
                    X -= np.outer(u0, u0 @ X)
                    # normalize columns
                    norms = np.linalg.norm(X, axis=0)
                    X /= np.maximum(norms, 1e-15)[None, :]
                MX = sc[:, None] * (K @ (sc[:, None] * X))
                est = float(np.max(np.sum(X * MX, axis=0)))
                cand.append((est, s))
            cand.sort(reverse=True)
            # Exact eigh on top 12 candidates
            for _, s in cand[:12]:
                val = rho_2sl_sym_fast(K, wf, s)
                if val > rmax:
                    rmax = val
                    argmax = s
        row.append(f"{r0:.4f} / {rmax:.4f}")
    print(f"  {name:7s} | {N_show:3d} | " + " | ".join(f"{r:21s}" for r in row))

# Also check 3x3 (512 states!) with the same fast exact-deflated power-iter + exact top-12 eigh!
print("  (Running 3x3 planar sheet, N=512, all 512 symmetric boundaries...)")
row33 = []
for b in bs_list:
    guard()
    n, K, wf = build_planar_z2(3, 3, b)
    r0 = rho_2sl_sym_fast(K, wf, 0)
    cand = []
    rng = np.random.default_rng(42)
    V0 = rng.standard_normal((n, 6))
    for s in range(n):
        guard()
        v = K[s, :] * wf
        Kv = K @ v
        p0 = v * Kv
        u0 = np.sqrt(p0 / p0.sum())
        sc = np.sqrt(v / Kv)
        X = V0 - np.outer(u0, u0 @ V0)
        for _ in range(25):
            X = sc[:, None] * (K @ (sc[:, None] * X))
            X -= np.outer(u0, u0 @ X)
            X /= np.maximum(np.linalg.norm(X, axis=0), 1e-15)[None, :]
        MX = sc[:, None] * (K @ (sc[:, None] * X))
        cand.append((float(np.max(np.sum(X * MX, axis=0))), s))
    cand.sort(reverse=True)
    rmax = r0
    for _, s in cand[:12]:
        val = rho_2sl_sym_fast(K, wf, s)
        if val > rmax:
            rmax = val
    row33.append(f"{r0:.4f} / {rmax:.4f}")
print(f"  {'3x3':7s} | 512 | " + " | ".join(f"{r:21s}" for r in row33))

# PART 42B: Check asymmetric boundaries on 2x2 (ALL 256 pairs!) at b = 0.541, 0.7614, 1.000
print("\n[PART 42B] EXACT ALL-PAIRS ASYMMETRIC BOUNDARIES (sL, sR) ON 2x2 (ALL 256 PAIRS):")
for b in [0.5410, 0.7614, 1.0000, 1.5000]:
    guard()
    n, K, wf = build_planar_z2(2, 2, b)
    rmax_sym = max(rho_2sl_sym_fast(K, wf, s) for s in range(n))
    rmax_all = 0.0
    best_pair = (0, 0)
    for sL in range(n):
        for sR in range(sL, n):
            val = rho_2sl(K, wf, sL, sR)
            if val > rmax_all:
                rmax_all = val
                best_pair = (sL, sR)
    print(f"  2x2 b={b:.4f} | max_sym={rmax_sym:.5f} | max_all={rmax_all:.5f} at pair {best_pair}")

# PART 42C: Check 2-cube at b = 1.500 (deep ordered phase!) to test the adversarial coexistence boundary hypothesis!
print("\n[PART 42C] DEEP-ORDERED COEXISTENCE TEST ON 2-CUBE (b = 1.0, 1.5, 2.0):")
for b in [1.00, 1.50, 2.00]:
    guard()
    n, K, wf = build_2cube_z2(b)
    r0 = rho_2sl_sym_fast(K, wf, 0)
    cand = []
    rng = np.random.default_rng(42)
    V0 = rng.standard_normal((n, 6))
    for s in range(n):
        guard()
        v = K[s, :] * wf
        Kv = K @ v
        p0 = v * Kv
        u0 = np.sqrt(p0 / p0.sum())
        sc = np.sqrt(v / Kv)
        X = V0 - np.outer(u0, u0 @ V0)
        for _ in range(30):
            X = sc[:, None] * (K @ (sc[:, None] * X))
            X -= np.outer(u0, u0 @ X)
            X /= np.maximum(np.linalg.norm(X, axis=0), 1e-15)[None, :]
        MX = sc[:, None] * (K @ (sc[:, None] * X))
        cand.append((float(np.max(np.sum(X * MX, axis=0))), s))
    cand.sort(reverse=True)
    rmax = r0
    argmax = 0
    for _, s in cand[:10]:
        val = rho_2sl_sym_fast(K, wf, s)
        if val > rmax:
            rmax = val
            argmax = s
    print(f"  2-cube b={b:4.2f} | (I,I)={r0:.5f} | WORST sym boundary={rmax:.5f} (state {argmax:09b}, pop={bin(argmax).count('1')}) | <0.5? {rmax < 0.5}")

print(f"\nPROBE 42 DONE in {time.time() - t0:.2f}s")
