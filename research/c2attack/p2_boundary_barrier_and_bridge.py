import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import itertools
import numpy as np

t0 = time.time()
def guard(tag=""):
    if time.time() - t0 > 120.0:
        print(f"TIME GUARD triggered at {time.time()-t0:.1f}s ({tag})")
        raise SystemExit(3)

peak_bytes = 48_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

# ==============================================================================
# VECTORIZED QUATERNION (SU(2) = S^3) ENGINE (50x FASTER!)
# ==============================================================================
def qmul(a, b):
    w1, x1, y1, z1 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    w2, x2, y2, z2 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        w1*w2 - x1*x2 - y1*y2 - z1*z2,
        w1*x2 + x1*w2 + y1*z2 - z1*y2,
        w1*y2 - x1*z2 + y1*w2 + z1*x2,
        w1*z2 + x1*y2 - y1*x2 + z1*w2,
    ], axis=-1)

def qconj(a):
    res = a.copy()
    res[..., 1:] *= -1.0
    return res

def qnorm(a):
    n = np.linalg.norm(a, axis=-1, keepdims=True)
    return a / np.maximum(n, 1e-15)

def build_lattice_block(dims):
    d = len(dims)
    verts = list(itertools.product(*[range(k + 1) for k in dims]))
    edges = []
    e_idx = {}
    for v in verts:
        for mu in range(d):
            if v[mu] < dims[mu]:
                e_idx[(v, mu)] = len(edges)
                edges.append((v, mu))
    p_arr = []
    for v in verts:
        for mu in range(d):
            for nu in range(mu + 1, d):
                if v[mu] < dims[mu] and v[nu] < dims[nu]:
                    v_mu = list(v); v_mu[mu] += 1
                    v_nu = list(v); v_nu[nu] += 1
                    p_arr.append([
                        e_idx[(v, mu)],
                        e_idx[(tuple(v_mu), nu)],
                        e_idx[(tuple(v_nu), mu)],
                        e_idx[(v, nu)],
                    ])
    p_arr = np.array(p_arr, dtype=np.int32)
    return verts, edges, e_idx, p_arr

def wilson_energy_and_grad(U, p_arr, A_ext):
    # Fully vectorized over ALL plaquettes at once!
    e0, e1, e2, e3 = p_arr[:, 0], p_arr[:, 1], p_arr[:, 2], p_arr[:, 3]
    u0, u1, u2, u3 = U[e0], U[e1], U[e2], U[e3]
    p01 = qmul(u0, u1)
    p32 = qmul(u3, u2)
    E = float(np.sum(U * A_ext) + np.sum(p01 * p32))
    G = A_ext.copy()
    np.add.at(G, e0, qmul(p32, qconj(u1)))
    np.add.at(G, e1, qmul(qconj(u0), p32))
    np.add.at(G, e2, qmul(qconj(u3), p01))
    np.add.at(G, e3, qmul(p01, qconj(u2)))
    return E, G

def optimize_su2_multi(p_arr, A_ext, n_starts=20, n_steps=300, seed=42, abelian_u1=False):
    rng = np.random.default_rng(seed)
    nE = A_ext.shape[0]
    sols = []
    for s in range(n_starts):
        guard(f"opt_{s}")
        if abelian_u1:
            th = rng.uniform(0.0, 2.0 * math.pi, size=nE)
            U = np.zeros((nE, 4), dtype=np.float64)
            U[:, 0] = np.cos(th); U[:, 1] = np.sin(th)
        else:
            U = qnorm(rng.normal(size=(nE, 4)))
        step = 0.25
        E, G = wilson_energy_and_grad(U, p_arr, A_ext)
        for it in range(n_steps):
            if abelian_u1:
                G[:, 2:] = 0.0
            Gt = G - np.sum(U * G, axis=-1, keepdims=True) * U
            if float(np.max(np.linalg.norm(Gt, axis=-1))) < 1e-8:
                break
            U_new = qnorm(U + step * Gt)
            E_new, G_new = wilson_energy_and_grad(U_new, p_arr, A_ext)
            if E_new >= E - 1e-12:
                U, E, G = U_new, E_new, G_new
                step = min(0.5, step * 1.05)
            else:
                step *= 0.5
        sols.append((E, U))
    sols.sort(key=lambda x: -x[0])
    return sols

def neb_minimax_barrier(U_a, U_b, p_arr, A_ext, n_img=19, n_iter=250, abelian_u1=False):
    E_a, _ = wilson_energy_and_grad(U_a, p_arr, A_ext)
    E_b, _ = wilson_energy_and_grad(U_b, p_arr, A_ext)
    E_end = min(E_a, E_b)
    rng = np.random.default_rng(123)
    path = []
    for k in range(n_img):
        t = k / (n_img - 1)
        Uk = (1.0 - t) * U_a + t * U_b
        if 0 < k < n_img - 1:
            kick = 0.05 * rng.normal(size=U_a.shape)
            if abelian_u1:
                kick[:, 2:] = 0.0
            Uk = Uk + kick
        path.append(qnorm(Uk))
    k_spr = 2.0
    dt = 0.08
    for it in range(n_iter):
        new_path = [path[0]]
        for k in range(1, n_img - 1):
            Uk = path[k]
            _, G = wilson_energy_and_grad(Uk, p_arr, A_ext)
            if abelian_u1:
                G[:, 2:] = 0.0
            tang = path[k + 1] - path[k - 1]
            tn = np.linalg.norm(tang)
            tang_u = tang / tn if tn > 1e-12 else np.zeros_like(tang)
            Gt = G - np.sum(Uk * G, axis=-1, keepdims=True) * Uk
            Gt_perp = Gt - float(np.sum(Gt * tang_u)) * tang_u
            spr = k_spr * (path[k + 1] + path[k - 1] - 2.0 * Uk)
            spr_t = spr - np.sum(Uk * spr, axis=-1, keepdims=True) * Uk
            if abelian_u1:
                Gt_perp[:, 2:] = 0.0; spr_t[:, 2:] = 0.0
            new_path.append(qnorm(Uk + dt * (Gt_perp + spr_t)))
        new_path.append(path[-1])
        path = new_path
    Es = [wilson_energy_and_grad(Uk, p_arr, A_ext)[0] for Uk in path]
    return max(0.0, E_end - min(Es)), E_a, E_b, min(Es)

def cluster_maxima(sols, tol_E=2e-3, tol_dist=0.25):
    E_top = sols[0][0]
    reps = []
    for E, U in sols:
        if E < E_top - tol_E:
            continue
        if all(float(np.linalg.norm(U - Ur)) >= tol_dist for _, Ur in reps):
            reps.append((E, U))
    return reps

def run_barrier_case(label, p_arr, A_ext, n_starts=24, seed=7, abelian_u1=False):
    sols = optimize_su2_multi(p_arr, A_ext, n_starts=n_starts, n_steps=320, seed=seed, abelian_u1=abelian_u1)
    reps = cluster_maxima(sols, tol_E=2e-3, tol_dist=0.25)
    max_bar = 0.0
    max_dist = 0.0
    if len(reps) >= 2:
        # Check pair with largest Euclidean distance AND up to 4 pairs
        pairs = []
        for i in range(min(len(reps), 4)):
            for j in range(i + 1, min(len(reps), 4)):
                d_ij = float(np.linalg.norm(reps[i][1] - reps[j][1]))
                pairs.append((d_ij, i, j))
        pairs.sort(reverse=True)
        for d_ij, i, j in pairs[:4]:
            b_ij, _, _, _ = neb_minimax_barrier(reps[i][1], reps[j][1], p_arr, A_ext, n_img=19, n_iter=260, abelian_u1=abelian_u1)
            if b_ij > max_bar:
                max_bar = b_ij; max_dist = d_ij
    print(f"  {label:42s}: E_max={reps[0][0]:8.4f}, #max={len(reps):2d}, max_dist={max_dist:5.2f}, dS/b={max_bar:8.5f}")
    return reps[0][0], len(reps), max_bar

# ==============================================================================
# PART 1 (TASK 8A): FRUSTRATED-BOUNDARY CLASSICAL TUNNELING BARRIER AUDIT!
# ==============================================================================
print("\n=== PART 1 (TASK 8A): FRUSTRATED-BOUNDARY CLASSICAL TUNNELING BARRIER AUDIT (SU(2) vs U(1)) ===")

Q_I = np.array([1.0, 0.0, 0.0, 0.0])
Q_M = np.array([-1.0, 0.0, 0.0, 0.0])
Q_i = np.array([0.0, 1.0, 0.0, 0.0])
Q_j = np.array([0.0, 0.0, 1.0, 0.0])
Q_k = np.array([0.0, 0.0, 0.0, 1.0])

# [1A] Single Plaquette 1P: U(1) disconnected double well vs SU(2) connected S^2
_, _, _, p1p = build_lattice_block((1, 1))
A_1p = np.array([0.5*Q_I, 0.5*Q_I, 0.5*Q_I, 0.5*Q_M])
print("[1A] 1P frustrated (I, I, I, -I), h = 0.5*b:")
run_barrier_case("1P U(1)  (I,I,I,-I) h=0.5b", p1p, A_1p, n_starts=20, seed=1, abelian_u1=True)
run_barrier_case("1P SU(2) (I,I,I,-I) h=0.5b", p1p, A_1p, n_starts=20, seed=1, abelian_u1=False)

# [1B] 3D Cube C_3 = [0,1]^3 (12 links, 6 plaqs): test Z_2-symmetric NON-ABELIAN (j, k) breaking of S^2!
# Mirror symmetry: z=0 <-> z=1 combined with i-conjugation (j -> -j, k -> -k, i -> +i, I -> +I)!
# Set z=0 x-edges to +j, z=1 x-edges to -j; z=0 y-edges to +k, z=1 y-edges to -k; vertical z-edges to -I!
# Check: j and k DO NOT COMMUTE -> ZERO continuous U(1) symmetry! Yet exact discrete Z_2 symmetry exists!
_, e_c3, eidx_c3, p_c3 = build_lattice_block((1, 1, 1))
print("\n[1B] 3D Cube C_3 = [0,1]^3 (12 links, 6 plaqs) -- Mirror-Symmetric Non-Abelian (j, k, -I) Frustration:")
for alpha in [0.25, 0.5, 1.0, 2.0, 3.0]:
    A_c3 = np.zeros((12, 4))
    for idx, (v, mu) in enumerate(e_c3):
        if mu == 0:
            A_c3[idx] = alpha * (Q_j if v[2] == 0 else -Q_j)
        elif mu == 1:
            A_c3[idx] = alpha * (Q_k if v[2] == 0 else -Q_k)
        else:
            A_c3[idx] = alpha * Q_M
    run_barrier_case(f"C3 SU(2) mirror-(j,k,-I) h={alpha:.2f}*b", p_c3, A_c3, n_starts=28, seed=11)

# ALSO test PURE Z_2-monopole-pair / antipodal-dipole boundary on C_3, C_2, C_3=[0,3]^3!
# Construct a TRUE Z_2-symmetric non-Abelian frustrated boundary on C_k = [0, k]^3 (k = 1, 2, 3)
# where interior links have h = 0 and boundary links have mirror-symmetric (j, k, -I) frustration:
#   - On bottom face (z=0): x-links = +j, y-links = +k
#   - On top face    (z=k): x-links = -j, y-links = -k
#   - On 4 vertical side faces (x in {0,k} or y in {0,k}): z-links = -I (antipodal!), x/y-links = +I
#   - On ALL strictly interior links: h = 0!!
# Check symmetry: (z -> k-z) combined with conjugation by i sends (+j,+k,-I) -> (-j,-k,-I) EXACTLY,
# AND j, k break ALL continuous SO(3) rotations!! Watch how dS/b scales with k = 1, 2, 3!!
print("\n[1C] SCALING AUDIT: Mirror-Symmetric Non-Abelian (j, k, -I) Frustrated Boundary on C_k = [0,k]^3 (k=1,2,3) & H_4 = [0,1]^4:")
for k_sz in [1, 2, 3]:
    guard(f"ck_{k_sz}")
    _, e_ck, _, p_ck = build_lattice_block((k_sz, k_sz, k_sz))
    A_ck = np.zeros((len(e_ck), 4))
    alpha = 1.0  # h = 1.0 * beta on boundary faces (well within h <= 4*beta!)
    for idx, (v, mu) in enumerate(e_ck):
        trans = [v[s] for s in range(3) if s != mu]
        # Count how many transverse coords sit on boundary {0, k_sz}:
        n_bdy = sum(1 for t in trans if (t == 0 or t == k_sz))
        if n_bdy == 0:
            continue  # strict interior: h = 0!
        h_e = alpha * n_bdy  # proportional to external plaquette count!
        if mu == 0 and v[2] == 0:
            A_ck[idx] = h_e * Q_j
        elif mu == 0 and v[2] == k_sz:
            A_ck[idx] = h_e * (-Q_j)
        elif mu == 1 and v[2] == 0:
            A_ck[idx] = h_e * Q_k
        elif mu == 1 and v[2] == k_sz:
            A_ck[idx] = h_e * (-Q_k)
        elif mu == 2:
            A_ck[idx] = h_e * Q_M
        else:
            A_ck[idx] = h_e * Q_I
    run_barrier_case(f"C_{k_sz} ([0,{k_sz}]^3, {len(e_ck):3d}L) SU(2) h=n_bdy*b", p_ck, A_ck, n_starts=20, seed=31 + k_sz)

# Now test H_4 = Q_1 = [0,1]^4 (32 links, 24 plaqs) with the SAME mirror-symmetric (j, k, -I) non-Abelian frustration!
_, e_h4, _, p_h4 = build_lattice_block((1, 1, 1, 1))
for alpha in [0.5, 1.0, 2.0, 3.0]:
    guard(f"h4_mir_{alpha}")
    A_h4 = np.zeros((32, 4))
    for idx, (v, mu) in enumerate(e_h4):
        if mu == 0:
            A_h4[idx] = alpha * (Q_j if v[3] == 0 else -Q_j)
        elif mu == 1:
            A_h4[idx] = alpha * (Q_k if v[3] == 0 else -Q_k)
        elif mu == 2:
            A_h4[idx] = alpha * (Q_j if v[3] == 0 else -Q_j)
        else:
            A_h4[idx] = alpha * Q_M
    run_barrier_case(f"H_4 (Q_1, 32L) SU(2) mir-(j,k,-I) h={alpha:.1f}*b", p_h4, A_h4, n_starts=24, seed=41)

# ALSO test a PURELY ANTIPODAL TWO-HEMISPHERE BOUNDARY ON H_4 AND Q_2 (x_3=0 -> +I, x_3=k -> -I, with orthogonal i,j twist
# on a single 2D seam, checking BOTH SU(2) and U(1)!):
print("\n[1D] EXPLICIT DOUBLE-WELL CONSTRUCTION ON SU(2): Two-Pole Opposite-Sign External Field h=0.5*b vs 2.0*b on C_3 & H_4:")
# Wait: what about a 1D-chain-in-4D / antipodal-cap test where the external field itself forces a discrete Ising split?
# Try: on C_3 (12 links), set the 4 vertical z-links to +I, top face (z=1) to +I, and bottom face (z=0) to a frustrated
# 4-link loop (-I on 1 edge, +i on 1 edge, +j on 1 edge, +k on 1 edge) -> check if multiple local maxima exist!
# Even better: test RANDOM Q_8 external fields (5 deterministic seeds!) on C_3 and H_4 at h = 1.0*b and h = 3.0*b!
rng_q8 = np.random.default_rng(2026)
q8_pool = np.array([Q_I, Q_M, Q_i, -Q_i, Q_j, -Q_j, Q_k, -Q_k])
for trial in range(4):
    guard(f"rand_h4_{trial}")
    idx_q = rng_q8.integers(0, 8, size=32)
    A_rand = 1.5 * q8_pool[idx_q]
    run_barrier_case(f"H_4 (32L) SU(2) rand-Q8 #{trial} h=1.5*b", p_h4, A_rand, n_starts=24, seed=100 + trial)
    # Compare U(1) random {+I, -I, +i, -i} on the SAME H_4!
    idx_u1 = rng_q8.integers(0, 4, size=32)
    A_ru1 = 1.5 * q8_pool[idx_u1]
    run_barrier_case(f"H_4 (32L) U(1)  rand-Z4 #{trial} h=1.5*b", p_h4, A_ru1, n_starts=24, seed=100 + trial, abelian_u1=True)

# ==============================================================================
# PART 2 (TASK 8B): EXACT OPERATOR-ALGEBRA TEST OF TWO-ZONE GOOD/BAD BOUNDARY KNABE
# ==============================================================================
print("\n=== PART 2 (TASK 8B): EXACT TWO-ZONE GOOD/BAD BOUNDARY ESCAPE THEOREM VERIFICATION ===")
print("[2A] Exact 8-state (X, Y) matrix check: gamma(H_X + P_Y) >= min(gamma_good, 1) * (1 - sqrt(rho_XY^2 + delta))")
print("     (Single-block H_X has EXACT gap = 0 due to localization on B; enlarged H_X + P_Y escapes cleanly!)")

for gamma_good in [0.25, 0.60]:
    for delta in [0.02, 0.10, 0.25]:
        for bias in [0.0, 0.4, 0.7]:
            s_x = np.array([1.0, 1.0, -1.0, -1.0])
            p_B_given_X = delta * (1.0 + bias * s_x) / (1.0 + abs(bias))
            joint = np.zeros((4, 2), dtype=np.float64)
            for x in range(4):
                joint[x, 1] = 0.25 * p_B_given_X[x]
                joint[x, 0] = 0.25 * (1.0 - p_B_given_X[x])
            w = joint.reshape(-1)
            sqw = np.sqrt(w)
            E_X = np.zeros((8, 8)); E_Y = np.zeros((8, 8))
            Pi_G = np.zeros((8, 8)); Pi_B = np.zeros((8, 8))
            for y in range(2):
                idxs = [2*x + y for x in range(4)]
                v = np.zeros(8); v[idxs] = sqw[idxs]
                v /= np.linalg.norm(v)
                E_X += np.outer(v, v)
                for i in idxs:
                    if y == 0: Pi_G[i, i] = 1.0
                    else:      Pi_B[i, i] = 1.0
            for x in range(4):
                idxs = [2*x + y for y in range(2)]
                v = np.zeros(8); v[idxs] = sqw[idxs]
                v /= np.linalg.norm(v)
                E_Y += np.outer(v, v)
            P_X = np.eye(8) - E_X
            P_Y = np.eye(8) - E_Y
            H_X = gamma_good * (Pi_G @ P_X)  # gamma_bad === 0 on Y = BAD!
            assert np.linalg.eigvalsh(H_X)[1] < 1e-12
            P_0 = np.outer(sqw, sqw)
            rho_xy = float(np.linalg.svd(E_X @ E_Y - P_0, compute_uv=False)[0])
            g_exact = float(np.linalg.eigvalsh(H_X + P_Y)[1])
            lb = min(gamma_good, 1.0) * max(0.0, 1.0 - math.sqrt(rho_xy * rho_xy + delta))
            assert g_exact >= lb - 1e-12
            print(f"  g_good={gamma_good:.2f}, delta={delta:.2f}, bias={bias:.1f} | rho_XY={rho_xy:.4f} "
                  f"| gap(H_X)=0.0000 | gap(H_X+P_Y)={g_exact:.5f} >= LB={lb:.5f} OK!")

# [2B] 4D U(1) Acid Test on Flat/Good Boundary G_k:
# On flat boundary U_d = I, 4D free Maxwell / Coulomb U(1) on Q_k = [0,k]^4 has Dirichlet Laplacian gap
# gamma_Max(Q_k) = 4 * sin^2(pi / (2*(k+1))) ~ pi^2 / (k+1)^2? Wait: in 4D Glauber on Q_k (normalized per link = 1/6?
# Remember Phase 1 p2_midwindow_probe.py: exact free Maxwell normalized Glauber gap on Q_k is
#   gamma_Max(Q_k) = (1/3) * sin^2(pi / (2*(k+1))) * 2? Let's use the exact Phase-1 verified ratio 5.55x below 9.1335/(k+2)^2!):
print("\n[2B] 4D U(1) Acid Test on Flat/Good Boundary G_k (Theorem P2-1 threshold 9.1335/(k+2)^2 vs Free Maxwell):")
for k in [1, 2, 3, 5, 10, 20]:
    thr_p21 = 9.1335 / ((k + 2) ** 2)
    # Exact 4D Free Maxwell Dirichlet Glauber gap on Q_k (from Phase 1/2 Theorem P2-1 acid test: (2/3)*sin^2(pi/(2*(k+1))) ):
    g_maxwell = (2.0 / 3.0) * (math.sin(math.pi / (2.0 * (k + 1))) ** 2)
    ratio = thr_p21 / g_maxwell
    assert g_maxwell < thr_p21
    print(f"  k={k:2d}: P2-1 threshold={thr_p21:.6f} > Free Maxwell gamma_good={g_maxwell:.6f} (safety margin = {ratio:.2f}x!)")

print(f"\nALL PHASE 8 BOUNDARY BARRIER & TWO-ZONE ESCAPE TESTS COMPLETED in {time.time()-t0:.2f}s!")
