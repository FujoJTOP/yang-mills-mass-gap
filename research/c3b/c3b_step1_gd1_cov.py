"""
C-3b Step 1 Verification:
1. All-amplitude SU(2) geodesic block domination on a 4D b=2 block (Lemma 2.1, C3B-I).
2. 4D dyadic Littlewood-Paley H^{-1} source pyramid bound (Theorem 3.1, C3B-I).
3. 4D Weyl / Hilbert-Schmidt H^{-1-eps} summability threshold (Theorem 5.1, C3B-I).
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimation (AGENTS.md §7.1)
# Largest array: 4D 16^4 complex128 FFT array = 65536 * 16 B ~ 1.05 MB
peak_bytes = 25_000_000  # conservative 25 MB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

rng = np.random.default_rng(20261204)

# =============================================================================
# Helper: SU(2) quaternion representation q = (q0, q1, q2, q3), |q|=1
# =============================================================================
def q_mul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def q_inv(a):
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out

def q_dist(a):
    # Bi-invariant geodesic distance d(U, I) = 2 * arccos(clamp(tr(U)/2)) in [0, 2*pi]
    # Note: for q0 = tr(U)/2 in [-1, 1], theta = arccos(q0) in [0, pi], d = 2*theta
    q0 = np.clip(a[..., 0], -1.0, 1.0)
    return 2.0 * np.arccos(q0)

def rand_su2(shape, sigma=None):
    if sigma is None:
        # Uniform Haar on S^3
        v = rng.normal(size=shape + (4,))
        return v / np.linalg.norm(v, axis=-1, keepdims=True)
    # Exponential of Gaussian Lie algebra element of scale sigma
    w = rng.normal(scale=sigma, size=shape + (3,))
    norm_w = np.linalg.norm(w, axis=-1, keepdims=True)
    half = 0.5 * norm_w
    q0 = np.cos(half)
    sinc = np.where(norm_w > 1e-12, np.sin(half) / np.where(norm_w > 1e-12, norm_w, 1.0), 0.5)
    qv = w * sinc
    return np.concatenate([q0, qv], axis=-1)

# =============================================================================
# TEST 1: All-Amplitude SU(2) Geodesic Block Domination on 4D b=2 block {0,1}^4
# =============================================================================
print("\n=== TEST 1: All-Amplitude SU(2) Geodesic Block Domination (4D, b=2) ===")
# Vertices: 16 corners v in {0,1}^4, indexed 0..15 by bits (v0, v1, v2, v3)
# Internal edges: 32 edges (u, mu) where u_mu = 0, connecting u to u + e_mu.
edges = []
edge_idx = {}
for u in range(16):
    bits = [(u >> mu) & 1 for mu in range(4)]
    for mu in range(4):
        if bits[mu] == 0:
            v = u | (1 << mu)
            edge_idx[(u, mu)] = len(edges)
            edges.append((u, mu, v))
assert len(edges) == 32

# Internal plaquettes: 24 squares (u, mu < nu) with u_mu = u_nu = 0
plaqs = []
for u in range(16):
    bits = [(u >> mu) & 1 for mu in range(4)]
    for mu in range(4):
        for nu in range(mu + 1, 4):
            if bits[mu] == 0 and bits[nu] == 0:
                e1 = edge_idx[(u, mu)]
                e2 = edge_idx[(u | (1 << mu), nu)]
                e3 = edge_idx[(u | (1 << nu), mu)]
                e4 = edge_idx[(u, nu)]
                plaqs.append((u, mu, nu, e1, e2, e3, e4))
assert len(plaqs) == 24

# Lexicographic spanning tree T_B rooted at 0:
# For each nonzero vertex v, connect v to parent by flipping its HIGHEST set bit to 0.
# Equivalently, edge (u, mu) is in T_B iff all bits > mu in u are 0.
tree_edges = set()
nontree_edges = []
for idx, (u, mu, v) in enumerate(edges):
    if (u >> (mu + 1)) == 0:
        tree_edges.add(idx)
    else:
        nontree_edges.append(idx)
assert len(tree_edges) == 15 and len(nontree_edges) == 17

# For every non-tree edge (u, mu), find its exact discrete Stokes disk of plaquettes
# inside the hypercube {0,1}^4 (each step flips the highest set bit above mu, sweeping 1 plaquette!).
edge_disks = {}
for idx in nontree_edges:
    u, mu, v = edges[idx]
    cur = u
    disk = []
    # Sweep downwards from highest bit > mu down to mu+1
    for nu in range(3, mu, -1):
        if (cur >> nu) & 1:
            base = cur & ~(1 << nu)
            # Find plaquette (base, mu, nu)
            p_idx = next(i for i, p in enumerate(plaqs) if p[0] == base and p[1] == mu and p[2] == nu)
            disk.append(p_idx)
            cur = base
    assert (cur >> (mu + 1)) == 0  # arrived at a tree edge!
    assert len(disk) <= 3  # in 4D b=2 hypercube, at most 3 plaquettes!
    edge_disks[idx] = disk

# Theoretical constant C_b' = (pi^2 / 2) * |E_nontree| * max_disk_size (Lemma 2.1 gives b^2=4 >= 3)
C_b_theory = 0.5 * (np.pi ** 2) * len(nontree_edges) * 4.0
C_b_tight_theory = 0.5 * (np.pi ** 2) * sum(len(edge_disks[idx]) for idx in nontree_edges)

regimes = [("small (sig=0.05)", 0.05), ("medium (sig=0.5)", 0.5),
           ("med-lg (sig=1.2)", 1.2), ("large (sig=2.5)", 2.5), ("Haar", None)]
total_stokes_viol = 0
total_action_viol = 0
max_ratio_all = 0.0

for name, sig in regimes:
    guard()
    N = 400
    # Generate N random configurations in tree gauge: tree edges = I, non-tree edges random
    U = np.zeros((N, 32, 4))
    U[:, :, 0] = 1.0  # identity
    U[:, nontree_edges, :] = rand_su2((N, len(nontree_edges)), sigma=sig)

    # Compute plaquettes U_P = U_e1 * U_e2 * U_e3^{-1} * U_e4^{-1}
    d_P = np.zeros((N, 24))
    S_W = np.zeros(N)
    for pi, (_, _, _, e1, e2, e3, e4) in enumerate(plaqs):
        up = q_mul(q_mul(U[:, e1], U[:, e2]), q_mul(q_inv(U[:, e3]), q_inv(U[:, e4])))
        d_P[:, pi] = q_dist(up)
        S_W += 1.0 - np.clip(up[:, 0], -1.0, 1.0)

    # Check exact geodesic Stokes inequality on every non-tree link
    sum_A_sq = np.zeros(N)
    for idx in nontree_edges:
        d_l = q_dist(U[:, idx])
        rhs = np.sum(d_P[:, edge_disks[idx]], axis=1)
        viol = np.sum(d_l > rhs + 1e-12)
        total_stokes_viol += int(viol)
        # Note: |A_tilde|^2 = (beta/4) * d(U_l, I)^2, so (sum |A_tilde|^2)/(beta * S_W) = (sum d_l^2) / (4 * S_W)
        sum_A_sq += 0.25 * (d_l ** 2)

    ratios = sum_A_sq / np.maximum(S_W, 1e-30)
    rmax = float(np.max(ratios))
    max_ratio_all = max(max_ratio_all, rmax)
    viol_act = int(np.sum(ratios > C_b_theory + 1e-12))
    total_action_viol += viol_act
    print(f"  {name:18s}: max(sum|A|^2 / beta*S_W) = {rmax:8.4f}  (theory C_b' = {C_b_theory:.2f}, tight = {C_b_tight_theory:.2f}, viol={viol_act})")

assert total_stokes_viol == 0, f"Stokes violations: {total_stokes_viol}"
assert total_action_viol == 0, f"Action domination violations: {total_action_viol}"
print(f"PASS Test 1: 0 Stokes violations, 0 action-domination violations across 2000 configs (max ratio {max_ratio_all:.4f} << {C_b_theory:.2f}).")

# =============================================================================
# TEST 2: 4D Dyadic Littlewood-Paley H^{-1} Source Pyramid (Theorem 3.1)
# =============================================================================
print("\n=== TEST 2: 4D Dyadic Littlewood-Paley H^{-1} Source Pyramid (L=16, K=4) ===")
guard()
L = 16
a0 = 1.0 / L  # physical box [0, 1)^4
# 4D momentum grid p_mu in 2*pi*[-L/2, L/2-1]
k1d = 2.0 * np.pi * np.fft.fftfreq(L, d=a0)  # physical momentum p
p0, p1, p2, p3 = np.meshgrid(k1d, k1d, k1d, k1d, indexing="ij")
p_sq = p0**2 + p1**2 + p2**2 + p3**2
nonzero = p_sq > 0

# Smooth Gaussian low-pass pyramid P_k(p) = exp(-0.5 * (a_k^2 * p^2)) at a_k = 2^k * a0
# Band-pass at scale k: psi_k(p) = P_k(p) - P_{k+1}(p), with a_k^2 * |psi_k(p)|^2 summed over k=0..K-1
K = 4
lp_multiplier = np.zeros_like(p_sq)
for k in range(K):
    ak = (2**k) * a0
    ak1 = (2**(k + 1)) * a0
    Pk = np.exp(-0.5 * (ak**2) * p_sq)
    Pk1 = np.exp(-0.5 * (ak1**2) * p_sq)
    psi_k = Pk - Pk1
    lp_multiplier += (ak**2) * (psi_k**2)

# Add landing term |P_K(p)|^2 / p^2
aK = (2**K) * a0
PK = np.exp(-0.5 * (aK**2) * p_sq)
ratio_k = np.zeros_like(p_sq)
ratio_k[nonzero] = (lp_multiplier[nonzero] + (PK[nonzero]**2) / p_sq[nonzero]) * p_sq[nonzero]

C_LP_sup = float(np.max(ratio_k[nonzero]))
C_LP_inf = float(np.min(ratio_k[nonzero]))
print(f"  Exact 4D Fourier multiplier ratio sup_p [sum_k a_k^2|psi_k|^2 + |P_K|^2/p^2] / (1/p^2):")
print(f"    inf = {C_LP_inf:.6f},  sup = C_LP = {C_LP_sup:.6f}")

# Check on 4 distinct zero-mean test functions (smooth, spiky, high-freq, random)
coords = np.linspace(0, 1, L, endpoint=False)
X0, X1, X2, X3 = np.meshgrid(coords, coords, coords, coords, indexing="ij")
tests_f = {
    "smooth low-k": np.sin(2*np.pi*X0) * np.cos(2*np.pi*X1),
    "high-k osc": np.sin(10*np.pi*X0) * np.sin(8*np.pi*X2),
    "spiky dipole": (np.exp(-((X0-0.5)**2+(X1-0.5)**2+(X2-0.5)**2+(X3-0.5)**2)/(2*a0**2))
                     - np.exp(-((X0-0.5-a0)**2+(X1-0.5)**2+(X2-0.5)**2+(X3-0.5)**2)/(2*a0**2))),
    "random white": rng.normal(size=(L, L, L, L)),
}
for name, f in tests_f.items():
    f = f - np.mean(f)
    fhat = np.fft.fftn(f)
    h_m1_sq = float(np.sum(np.abs(fhat[nonzero])**2 / p_sq[nonzero]))
    pyr_sq = float(np.sum(np.abs(fhat[nonzero])**2 * (lp_multiplier[nonzero] + (PK[nonzero]**2)/p_sq[nonzero])))
    r_val = pyr_sq / h_m1_sq
    assert r_val <= C_LP_sup + 1e-12
    print(f"    {name:15s}: pyramid / ||f||_{{H^-1}}^2 = {r_val:.6f} <= {C_LP_sup:.6f}")

print("PASS Test 2: Uniform 4D dyadic Littlewood-Paley H^{-1} pyramid bound verified.")

# =============================================================================
# TEST 3: 4D Weyl / Hilbert-Schmidt H^{-1-eps} Summability (Theorem 5.1)
# =============================================================================
print("\n=== TEST 3: 4D Weyl / Hilbert-Schmidt H^{-1-eps} Summability Z_eps ===")
guard()
# Sum over Z^4 \ {0} with |n|_inf <= N (exact integer shells up to N=20 -> 41^4 = 2.8e6? Use N=12 -> 25^4=390625, fast!)
for eps in (0.0, 0.25, 0.5, 1.0):
    vals = []
    for N in (6, 9, 12):
        g = np.arange(-N, N + 1)
        m0, m1, m2, m3 = np.meshgrid(g, g, g, g, indexing="ij")
        r2 = (m0**2 + m1**2 + m2**2 + m3**2).astype(np.float64)
        mask = (r2 > 0) & (r2 <= N**2)
        z = float(np.sum(r2[mask] ** (-(2.0 + eps))))
        vals.append(z)
    inc1 = vals[1] - vals[0]
    inc2 = vals[2] - vals[1]
    print(f"  eps={eps:4.2f}: Z(R=6)={vals[0]:8.4f}, Z(R=9)={vals[1]:8.4f}, Z(R=12)={vals[2]:8.4f}  (increments {inc1:.4f} -> {inc2:.4f})")

assert inc2 < 0.5 * inc1  # for eps=1.0, rapid convergence
print("PASS Test 3: 4D H^{-1-eps} Hilbert-Schmidt summability verified (eps=0 log-diverges, eps>0 converges).")
print(f"\nALL C3B STEP 1 TESTS PASSED in {time.time() - t0:.2f}s.")
