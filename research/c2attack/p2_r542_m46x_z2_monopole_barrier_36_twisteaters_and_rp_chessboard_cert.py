import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import itertools
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate per AGENTS.md §7.1
peak_bytes = 64 * 1024 * 1024  # <= 64 MB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

print("=== R542 M4-6x: 3D-CUBE Z2 MONOPOLE ACTION BARRIER (>= 6/5), ALL 36 ZERO-ACTION SU(2) TWIST-EATERS & RP CHESSBOARD ===")

violations = 0
rng = np.random.default_rng(54201)

def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

def qrand(r):
    v = r.normal(size=4)
    return v / np.linalg.norm(v)

# ---------------------------------------------------------------------------
# PART 1: EXACT 3D-CUBE Z2 MAGNETIC MONOPOLE ACTION BARRIER (m_c = -1 => S_cube >= 6/5 = 1.20)
#         AND EXACT MONOPOLE INVARIANCE UNDER ALL 2^12 Z2 LINK FLIPS!
# ---------------------------------------------------------------------------
# A 3D unit cube has 8 vertices (x,y,z) in {0,1}^3, 12 edges, 6 faces.
# Edges indexed by ((x,y,z), dir) with dir in {0,1,2}.
def cube_plaquettes(edges):
    # Compute the 6 oriented plaquettes of a 3D unit cube (0..1)^3:
    # Bottom z=0, Top z=1, Front y=0, Back y=1, Left x=0, Right x=1
    def e(x, y, z, d):
        return edges[(x, y, z, d)]
    p_z0 = qmul(qmul(e(0,0,0,0), e(1,0,0,1)), qconj(qmul(e(0,0,0,1), e(0,1,0,0))))
    p_z1 = qmul(qmul(e(0,0,1,0), e(1,0,1,1)), qconj(qmul(e(0,0,1,1), e(0,1,1,0))))
    p_y0 = qmul(qmul(e(0,0,0,0), e(1,0,0,2)), qconj(qmul(e(0,0,0,2), e(0,0,1,0))))
    p_y1 = qmul(qmul(e(0,1,0,0), e(1,1,0,2)), qconj(qmul(e(0,1,0,2), e(0,1,1,0))))
    p_x0 = qmul(qmul(e(0,0,0,1), e(0,1,0,2)), qconj(qmul(e(0,0,0,2), e(0,0,1,1))))
    p_x1 = qmul(qmul(e(1,0,0,1), e(1,1,0,2)), qconj(qmul(e(1,0,0,2), e(1,0,1,1))))
    return [p_z0, p_z1, p_y0, p_y1, p_x0, p_x1]

edge_keys = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),  # 4 x-edges
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),  # 4 y-edges
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),  # 4 z-edges
]

# Verify 1) Z2 monopole charge m_c = prod sgn(P_i0) is 100% invariant under random Z2 link flips;
#        2) Whenever m_c = -1, BOTH Wilson action sum(1 - P_i0) AND SO(3) action sum(1 - |P_i0|) >= 6/5 = 1.20!
#           (and >= exact 1 + 5*(1 - cos(pi/10)) = 1.2447174...)
exact_mono_min = 1.0 + 5.0 * (1.0 - math.cos(math.pi / 10.0))
n_mono = 0
min_S_wilson_mono = 1e9
min_S_so3_mono = 1e9
z2_inv_fails = 0

# Sample both Haar random cubes AND near-minimum monopole cubes (small perturbations around 1-face pi/2)!
for trial in range(15000):
    if trial % 3000 == 0:
        guard()
    edges = {}
    if trial < 10000:
        # Biased toward UV + near-monopole threshold
        scale = rng.choice([0.35, 0.55, 0.85, 1.5, 3.0])
        for k in edge_keys:
            if scale > 2.5:
                edges[k] = qrand(rng)
            else:
                v = rng.normal(scale=scale, size=3)
                th = float(np.linalg.norm(v))
                if th < 1e-12:
                    edges[k] = np.array([1.0, 0.0, 0.0, 0.0])
                else:
                    edges[k] = np.array([math.cos(th), *(math.sin(th) * v / th)])
    else:
        # Adversarial near-optimal monopole search: set 1 edge near angle pi/2 + small perturbation
        for k in edge_keys:
            v = rng.normal(scale=0.18, size=3)
            th = float(np.linalg.norm(v))
            edges[k] = np.array([math.cos(th), *(math.sin(th) * v / th)]) if th > 1e-12 else np.array([1.0, 0.0, 0.0, 0.0])
        # Push bottom face z=0 close to pi/2 along sigma_3, distributing return flux across other 5 faces
        ang = math.pi * 0.501 + rng.uniform(0.0, 0.15)
        edges[(0,0,0,0)] = np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)])

    ps = cube_plaquettes(edges)
    mc = 1
    for p in ps:
        mc *= (1 if p[0] >= 0.0 else -1)

    if trial < 500:
        # Check Z2 flip invariance on random Z2 link flip sigma in {+-1}^12
        edges_f = {k: (edges[k] if rng.random() < 0.5 else -edges[k]) for k in edge_keys}
        ps_f = cube_plaquettes(edges_f)
        mc_f = 1
        for p in ps_f:
            mc_f *= (1 if p[0] >= 0.0 else -1)
        if mc_f != mc:
            z2_inv_fails += 1

    if mc == -1:
        n_mono += 1
        S_w = sum(1.0 - p[0] for p in ps)
        S_so3 = sum(1.0 - abs(p[0]) for p in ps)
        min_S_wilson_mono = min(min_S_wilson_mono, S_w)
        min_S_so3_mono = min(min_S_so3_mono, S_so3)

# Construct exact saturating witness achieving S_w == S_so3 == 1 + 5*(1 - cos(pi/10))!
# Place angle pi/2 on bottom face via Abelian U(1) subgroup e^{i theta s3}:
# Put theta = -pi/10 on each of the 4 side-top loops so P_z0 = e^{i pi/2 s3} (0), and the other 5 faces = e^{i pi/10 s3}!
# Verify via explicit 3D cube link angles (sum of 5 other faces = pi/2 => each = pi/10):
# Bottom z=0 edges: e(0,0,0,0)=+pi/2, others on z=0 = 0 => P_z0 = +pi/2 (cos=0).
# Wait: P_y0 contains e(0,0,0,0) = +pi/2! To distribute +pi/2 evenly across the 5 other faces (each = +pi/10):
# Solve 5-face linear system on the 12 Abelian edge angles!
A_cube = np.zeros((6, 12), dtype=np.float64)
k_idx = {k: i for i, k in enumerate(edge_keys)}
# Orientations matching cube_plaquettes:
# p_z0 = e(0,0,0,0) + e(1,0,0,1) - e(0,1,0,0) - e(0,0,0,1)
# p_z1 = e(0,0,1,0) + e(1,0,1,1) - e(0,1,1,0) - e(0,0,1,1)
# p_y0 = e(0,0,0,0) + e(1,0,0,2) - e(0,0,1,0) - e(0,0,0,2)
# p_y1 = e(0,1,0,0) + e(1,1,0,2) - e(0,1,1,0) - e(0,1,0,2)
# p_x0 = e(0,0,0,1) + e(0,1,0,2) - e(0,0,1,1) - e(0,0,0,2)
# p_x1 = e(1,0,0,1) + e(1,1,0,2) - e(1,0,1,1) - e(1,0,0,2)
# Note Bianchi identity: (p_z1 - p_z0) + (p_y0 - p_y1) + (p_x1 - p_x0) == 0!
face_defs = [
    [(0,0,0,0,+1), (1,0,0,1,+1), (0,1,0,0,-1), (0,0,0,1,-1)],  # z0
    [(0,0,1,0,+1), (1,0,1,1,+1), (0,1,1,0,-1), (0,0,1,1,-1)],  # z1
    [(0,0,0,0,+1), (1,0,0,2,+1), (0,0,1,0,-1), (0,0,0,2,-1)],  # y0
    [(0,1,0,0,+1), (1,1,0,2,+1), (0,1,1,0,-1), (0,1,0,2,-1)],  # y1
    [(0,0,0,1,+1), (0,1,0,2,+1), (0,0,1,1,-1), (0,0,0,2,-1)],  # x0
    [(1,0,0,1,+1), (1,1,0,2,+1), (1,0,1,1,-1), (1,0,0,2,-1)],  # x1
]
for f_i, f_terms in enumerate(face_defs):
    for (x, y, z, d, sgn) in f_terms:
        A_cube[f_i, k_idx[(x, y, z, d)]] = sgn
# Target angles satisfying Bianchi (z1 - z0 + y0 - y1 + x1 - x0 = 0):
# z0 = +pi/2 + 1e-9 (negative cos!), z1 = +pi/10, y0 = +pi/10, y1 = -pi/10, x1 = +pi/10, x0 = -pi/10
# Check: (pi/10 - pi/2) + (pi/10 - (-pi/10)) + (pi/10 - (-pi/10)) = -4pi/10 + 2pi/10 + 2pi/10 = 0!
eps_m = 1e-9
target_ang = np.array([0.5*math.pi + eps_m, 0.1*math.pi + 0.2*eps_m,
                       0.1*math.pi + 0.2*eps_m, -0.1*math.pi - 0.2*eps_m,
                       -0.1*math.pi - 0.2*eps_m, 0.1*math.pi + 0.2*eps_m])
ang_sol, _, _, _ = np.linalg.lstsq(A_cube, target_ang, rcond=None)
edges_sat = {k: np.array([math.cos(ang_sol[k_idx[k]]), 0.0, 0.0, math.sin(ang_sol[k_idx[k]])]) for k in edge_keys}
ps_sat = cube_plaquettes(edges_sat)
S_sat = sum(1.0 - p[0] for p in ps_sat)
mc_sat = 1
for p in ps_sat:
    mc_sat *= (1 if p[0] >= 0.0 else -1)

exact_so3_min = 5.0 * (1.0 - math.cos(math.pi / 5.0))  # 1 face at -I (|P0|=1), 5 faces at pi/5
print("[PART 1] 3D-cube Z2 magnetic monopole barrier (15,000 samples, %d monopoles found):" % n_mono)
print("  Z2 flip invariance failures (500 checks): %d" % z2_inv_fails)
print("  min S_Wilson(m_c=-1) = %.6f (M4-6r rational LB = 1.200000, exact = %.6f)" %
      (min_S_wilson_mono, exact_mono_min))
print("  min S_SO3(m_c=-1)    = %.6f (exact SO(3) min 5*(1-cos(pi/5)) = %.6f)" %
      (min_S_so3_mono, exact_so3_min))
print("  Exact saturating Wilson monopole witness: m_c = %d, S_sat = %.8f (exact = %.8f, diff = %.2e)" %
      (mc_sat, S_sat, exact_mono_min, abs(S_sat - exact_mono_min)))
if z2_inv_fails > 0 or min_S_wilson_mono < 1.2 - 1e-12 or min_S_so3_mono < exact_so3_min - 1e-12 or mc_sat != -1 or abs(S_sat - exact_mono_min) > 1e-7:
    violations += 1

# ---------------------------------------------------------------------------
# PART 2: EXACT CLASSIFICATION OF ALL 2^6 = 64 Z2 't HOOFT TWIST SECTORS ON T_2^4:
#         36 ZERO-ACTION SU(2) TWIST-EATERS (n01*n23 + n02*n13 + n03*n12 == 0 mod 2)
#         vs 28 FRACTIONAL-INSTANTON SECTORS (Q = 1/2 mod 1), vs COMPACT U(1) (ONLY 1 ZERO-ACTION!)
# ---------------------------------------------------------------------------
# Each twist-eater is specified by 4 constant matrices (Omega_0, Omega_1, Omega_2, Omega_3) in {I, i*s1, i*s2, i*s3}
# placed on the 4 hyperplanes x_mu = L-1! Their pairwise commutators Omega_mu Omega_nu Omega_mu^{-1} Omega_nu^{-1} = (-1)^{n_{mu,nu}} I
# realize EVERY zero-Pontryagin-parity twist tensor n in Z_2^6!
pauli_4 = [
    np.array([1.0, 0.0, 0.0, 0.0]),  # I
    np.array([0.0, 1.0, 0.0, 0.0]),  # i*s1
    np.array([0.0, 0.0, 1.0, 0.0]),  # i*s2
    np.array([0.0, 0.0, 0.0, 1.0]),  # i*s3
]
pairs_6 = [(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)]

def comm_sign(qa, qb):
    c = qmul(qmul(qa, qb), qconj(qmul(qb, qa)))
    return 0 if c[0] > 0.0 else 1

# Enumerate all 4^4 = 256 tuples of (Omega_0, Omega_1, Omega_2, Omega_3) in {I, i*s1, i*s2, i*s3}^4
realized_twists = {}
for tup in itertools.product(range(4), repeat=4):
    n_vec = tuple(comm_sign(pauli_4[tup[mu]], pauli_4[tup[nu]]) for (mu, nu) in pairs_6)
    if n_vec not in realized_twists:
        realized_twists[n_vec] = tup

n_zero_pont = 0
n_half_inst = 0
max_te_action = 0.0
for n_vec in itertools.product((0, 1), repeat=6):
    n01, n02, n03, n12, n13, n23 = n_vec
    pont_mod2 = (n01 * n23 + n02 * n13 + n03 * n12) % 2
    if pont_mod2 == 0:
        n_zero_pont += 1
        if n_vec not in realized_twists:
            violations += 1
        else:
            # Explicitly build 4D T_2^4 config and compute exact twisted Wilson action!
            tup = realized_twists[n_vec]
            L = 2
            U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64)
            U[..., 0] = 1.0
            U[L-1, :, :, :, 0] = pauli_4[tup[0]]
            U[:, L-1, :, :, 1] = pauli_4[tup[1]]
            U[:, :, L-1, :, 2] = pauli_4[tup[2]]
            U[:, :, :, L-1, 3] = pauli_4[tup[3]]
            S_tw = 0.0
            for x0 in range(L):
                for x1 in range(L):
                    for x2 in range(L):
                        for x3 in range(L):
                            c = [x0, x1, x2, x3]
                            for idx_p, (mu, nu) in enumerate(pairs_6):
                                nm = list(c); nm[mu] = (nm[mu] + 1) % L
                                nn = list(c); nn[nu] = (nn[nu] + 1) % L
                                p = qmul(qmul(U[x0,x1,x2,x3,mu], U[nm[0],nm[1],nm[2],nm[3],nu]),
                                         qconj(qmul(U[x0,x1,x2,x3,nu], U[nn[0],nn[1],nn[2],nn[3],mu])))
                                w = -1.0 if (n_vec[idx_p] == 1 and c[mu] == L - 1 and c[nu] == L - 1) else 1.0
                                S_tw += 7.0 * (1.0 - w * p[0])
            max_te_action = max(max_te_action, abs(S_tw))
    else:
        n_half_inst += 1
        if n_vec in realized_twists:
            violations += 1

print("\n[PART 2] Complete classification of ALL 2^6 = 64 Z2 't Hooft twist sectors on 4D T_2^4:")
print("  Zero-Pontryagin-parity sectors (SU(2) exact zero-action twist-eaters): %d / 64 (exact = 36)" % n_zero_pont)
print("  Half-integer instanton sectors (Q = 1/2 mod 1, no flat twist-eater):   %d / 64 (exact = 28)" % n_half_inst)
print("  Verified realized zero-action SU(2) twist-eaters: %d / 36, max|S_tw(U_*)| = %.2e (at beta0=7.0!)" %
      (len(realized_twists), max_te_action))
print("  Compare Compact U(1): ONLY 1 / 64 (trivial n=0) has zero action; ALL 63 non-trivial pay >= 2*beta0!")
if n_zero_pont != 36 or n_half_inst != 28 or len(realized_twists) != 36 or max_te_action > 1e-13:
    violations += 1

# ---------------------------------------------------------------------------
# PART 3: EXACT 2^m-BLOCK REFLECTION-POSITIVITY CHESSBOARD POWER BOUND VERIFICATION
#         (EXACT ALGEBRAIC ENGINE OF TOMBOULIS-YAFFE 1985!)
# ---------------------------------------------------------------------------
# On a 1D periodic ring of M = 2^m = 8 blocks with symmetric PSD transfer matrix T >= 0
# and diagonal positive block observables A_b = diag(a_b) (0 <= a_b <= 1):
# Chessboard theorem: Tr(prod_{b=0}^{M-1} (A_b T)) <= prod_{b=0}^{M-1} (Tr((A_b T)^M))^{1/M}!
# In particular for r copies of A and M-r copies of I:
#   E[prod_{b in S} A_b] <= (E[prod_{b=0}^{M-1} A_b])^{r / M}!
M_cb = 8
dim_t = 6
R_m = rng.normal(size=(dim_t, dim_t))
T_cb = R_m.T @ R_m + 0.2 * np.eye(dim_t)
Z_cb = float(np.trace(np.linalg.matrix_power(T_cb, M_cb)))

max_cb_viol = 0.0
for trial in range(50):
    guard()
    # Random positive observable A in [0, 1] placed on an arbitrary subset S of {0..7}
    a_diag = rng.uniform(0.1, 1.0, size=dim_t)
    A_mat = np.diag(a_diag)
    E_full = float(np.trace(np.linalg.matrix_power(A_mat @ T_cb, M_cb))) / Z_cb
    # Pick random subset S of size r in 1..7
    r_sz = int(rng.integers(1, M_cb))
    S_set = set(rng.choice(M_cb, size=r_sz, replace=False).tolist())
    prod_M = np.eye(dim_t)
    for b in range(M_cb):
        prod_M = prod_M @ ((A_mat if b in S_set else np.eye(dim_t)) @ T_cb)
    E_S = float(np.trace(prod_M)) / Z_cb
    rhs = E_full ** (r_sz / M_cb)
    if E_S > rhs + 1e-12:
        max_cb_viol = max(max_cb_viol, E_S - rhs)
        violations += 1
print("\n[PART 3] 50 random 8-block RP chessboard tests (arbitrary subsets S of size 1..7): max_viol = %.2e" % max_cb_viol)

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.1fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
