import math
import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

print("=== R549 M4-7e: EXACT MOD-2 RANDOM-SURFACE IDENTITY + CONNECTED-COMPONENT BOUND + FULL VOL I HK F_tw [0.7218, 7.0] ===")
violations = 0
rng = np.random.default_rng(54901)

# ---------------------------------------------------------------------------
# PART 1: Exact verification of mod-2 boundary random-surface identity
#         Z(K) = 2^{|E|} (prod cosh K_p) sum_{d2 S = 0} prod_{p in S} tanh K_p
#         and connected-component cancellation bound <sigma_A>_K <= sum_{S1 in Omega_A} prod_{p in S1} tanh K_p
#         on 3D cube (12 edges, 6 faces, 2^6=64 plaquette subsets) and 2-cube (20 edges, 11 faces, 2^11=2048 subsets)!
# ---------------------------------------------------------------------------
print("\n[PART 1] Exact mod-2 boundary random-surface identity & connected-component upper bound:")

# Build explicit 3D cube: 8 vertices (x,y,z) in {0,1}^3, 12 edges, 6 faces
# Edges indexed 0..11; each face is a 4-tuple of edge indices
verts = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
v_idx = {v: i for i, v in enumerate(verts)}
edges_cube = []
e_idx = {}
for x in (0, 1):
    for y in (0, 1):
        for z in (0, 1):
            for dx, dy, dz in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
                if x + dx <= 1 and y + dy <= 1 and z + dz <= 1:
                    u, v = v_idx[(x, y, z)], v_idx[(x + dx, y + dy, z + dz)]
                    e_idx[(u, v)] = len(edges_cube)
                    edges_cube.append((u, v))
assert len(edges_cube) == 12

def e_id(a, b):
    u, v = v_idx[a], v_idx[b]
    return e_idx[(min(u, v), max(u, v))]

faces_cube = [
    # z=0, z=1
    [e_id((0,0,0),(1,0,0)), e_id((1,0,0),(1,1,0)), e_id((0,1,0),(1,1,0)), e_id((0,0,0),(0,1,0))],
    [e_id((0,0,1),(1,0,1)), e_id((1,0,1),(1,1,1)), e_id((0,1,1),(1,1,1)), e_id((0,0,1),(0,1,1))],
    # y=0, y=1
    [e_id((0,0,0),(1,0,0)), e_id((1,0,0),(1,0,1)), e_id((0,0,1),(1,0,1)), e_id((0,0,0),(0,0,1))],
    [e_id((0,1,0),(1,1,0)), e_id((1,1,0),(1,1,1)), e_id((0,1,1),(1,1,1)), e_id((0,1,0),(0,1,1))],
    # x=0, x=1
    [e_id((0,0,0),(0,1,0)), e_id((0,1,0),(0,1,1)), e_id((0,0,1),(0,1,1)), e_id((0,0,0),(0,0,1))],
    [e_id((1,0,0),(1,1,0)), e_id((1,1,0),(1,1,1)), e_id((1,0,1),(1,1,1)), e_id((1,0,0),(1,0,1))],
]
# Incidence matrix M: (6, 12) over GF(2)
M_cube = np.zeros((6, 12), dtype=np.int64)
for p, f in enumerate(faces_cube):
    for e in f:
        M_cube[p, e] = 1

# Enumerate all 2^12 = 4096 spin configs sigma in {+-1}^12
bits12 = ((np.arange(4096)[:, None] >> np.arange(12)[None, :]) & 1)
s12 = 1.0 - 2.0 * bits12  # (4096, 12)
# Plaquette spins sigma_{bdry p} = (-1)^{sum_{e in bdry p} bit_e}
sp_cube_full = 1.0 - 2.0 * ((bits12 @ M_cube.T) % 2)  # (4096, 6)

# Enumerate all 2^6 = 64 plaquette subsets S, compute mod2Bdry(S) as 12-bit mask
S_bits6 = ((np.arange(64)[:, None] >> np.arange(6)[None, :]) & 1)  # (64, 6)
bdry_masks = ((S_bits6 @ M_cube) % 2)  # (64, 12)

# Closed surfaces (bdry == 0): only S = empty (0) and S = all 6 faces (63)!
closed_idx = np.where(np.all(bdry_masks == 0, axis=1))[0]
assert list(closed_idx) == [0, 63]

# Loop A = boundary of face 0 (4 edges); surfaces with d2 S = A are S = {0} (1) and S = {1,2,3,4,5} (62)!
A_vec = M_cube[0]
open_idx = np.where(np.all(bdry_masks == A_vec, axis=1))[0]
assert list(open_idx) == [1, 62]
obs_A = sp_cube_full[:, 0]

max_id_err = 0.0
max_bound_viol = 0.0
for trial in range(500):
    guard()
    K = rng.uniform(0.05, 1.3, size=6)
    t = np.tanh(K)
    w = np.exp(sp_cube_full @ K)
    Z_dir = float(np.sum(w))
    ev_dir = float(np.sum(obs_A * w) / Z_dir)
    # Random-surface formula:
    pref = (2.0 ** 12) * float(np.prod(np.cosh(K)))
    Z_rs = pref * sum(float(np.prod(t[S_bits6[i] == 1])) for i in closed_idx)
    num_rs = pref * sum(float(np.prod(t[S_bits6[i] == 1])) for i in open_idx)
    ev_rs = num_rs / Z_rs
    # Connected-component upper bound (all S1 in open_idx are already connected to A!):
    ub = sum(float(np.prod(t[S_bits6[i] == 1])) for i in open_idx)
    max_id_err = max(max_id_err, abs(Z_dir - Z_rs) / Z_dir, abs(ev_dir - ev_rs))
    if ev_dir - ub > max_bound_viol:
        max_bound_viol = ev_dir - ub

print("  (1a) 500 random 3D cubes (2^12=4,096 exact spin sum vs 2^6=64 mod-2 surfaces):")
print("       Exact Z & <sigma_A> identity err = %.3e | Upper bound viol = %+.3e" % (max_id_err, max_bound_viol))
if max_id_err > 1e-13 or max_bound_viol > 1e-14:
    violations += 1

# (1b) 2-cube lattice (11 faces, 2^11 = 2,048 subsets) where disconnected closed components S_0 EXIST!
# Cube 1 has faces 0..5; Cube 2 shares face 5 and has faces 5, 6..10.
# For loop A = bdry(face 0) on Cube 1, Cube 2 = {5,6,7,8,9,10} is a DISJOINT closed surface from S1 = {0}!
# So S = {0} U {5,6,7,8,9,10} has d2 S = A and decomposes as S1={0} (connected to A) U S2={5..10} (closed)!
# Build 12-bit gauge-fixed plaquette table on 2-cube (11 plaquettes, 2 cube relations -> 9 free plaquettes, 512 states):
# Even better: check the EXACT mod-2 boundary algebra directly on 20 edges, 11 faces!
verts2 = [(x, y, z) for x in (0, 1, 2) for y in (0, 1) for z in (0, 1)]
v2_idx = {v: i for i, v in enumerate(verts2)}
edges2 = []
e2_idx = {}
for x in (0, 1, 2):
    for y in (0, 1):
        for z in (0, 1):
            for dx, dy, dz in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
                if x + dx <= 2 and y + dy <= 1 and z + dz <= 1:
                    u, v = v2_idx[(x, y, z)], v2_idx[(x + dx, y + dy, z + dz)]
                    e2_idx[(u, v)] = len(edges2)
                    edges2.append((u, v))
assert len(edges2) == 20
def e2_id(a, b):
    u, v = v2_idx[a], v2_idx[b]
    return e2_idx[(min(u, v), max(u, v))]
faces2 = []
for cx in (0, 1):
    # x = cx (left face)
    faces2.append([e2_id((cx,0,0),(cx,1,0)), e2_id((cx,1,0),(cx,1,1)), e2_id((cx,0,1),(cx,1,1)), e2_id((cx,0,0),(cx,0,1))])
    # y = 0, y = 1
    faces2.append([e2_id((cx,0,0),(cx+1,0,0)), e2_id((cx+1,0,0),(cx+1,0,1)), e2_id((cx,0,1),(cx+1,0,1)), e2_id((cx,0,0),(cx,0,1))])
    faces2.append([e2_id((cx,1,0),(cx+1,1,0)), e2_id((cx+1,1,0),(cx+1,1,1)), e2_id((cx,1,1),(cx+1,1,1)), e2_id((cx,1,0),(cx,1,1))])
    # z = 0, z = 1
    faces2.append([e2_id((cx,0,0),(cx+1,0,0)), e2_id((cx+1,0,0),(cx+1,1,0)), e2_id((cx,1,0),(cx+1,1,0)), e2_id((cx,0,0),(cx,1,0))])
    faces2.append([e2_id((cx,0,1),(cx+1,0,1)), e2_id((cx+1,0,1),(cx+1,1,1)), e2_id((cx,1,1),(cx+1,1,1)), e2_id((cx,0,1),(cx,1,1))])
# x = 2 (right face)
faces2.append([e2_id((2,0,0),(2,1,0)), e2_id((2,1,0),(2,1,1)), e2_id((2,0,1),(2,1,1)), e2_id((2,0,0),(2,0,1))])
assert len(faces2) == 11
M2 = np.zeros((11, 20), dtype=np.int64)
for p, f in enumerate(faces2):
    for e in f:
        M2[p, e] = 1
# All 2^11 = 2048 plaquette subsets
S_bits11 = ((np.arange(2048)[:, None] >> np.arange(11)[None, :]) & 1)
bdry2 = ((S_bits11 @ M2) % 2)
closed2 = np.where(np.all(bdry2 == 0, axis=1))[0]
assert len(closed2) == 4  # empty, cube1, cube2, cube1 xor cube2 (outer shell)
open2 = np.where(np.all(bdry2 == M2[0], axis=1))[0]
assert len(open2) == 4    # {0}, {0} xor cube1, {0} xor cube2 (DISCONNECTED!), {0} xor shell
# Connected-to-A subset Omega_A: exclude {0} U cube2 (since cube2 is disjoint from {0}!)
# Specifically, S = {0} U cube2 has edges of face 0 (x=0) completely disjoint from cube2 (x in [1,2])!
# Check which of open2 contain a non-empty disjoint closed surface:
omega_A = []
for idx in open2:
    s_set = set(np.where(S_bits11[idx] == 1)[0])
    # Is there a nonempty closed surface strictly contained in s_set?
    has_disj = False
    for c_idx in closed2:
        if c_idx == 0:
            continue
        c_set = set(np.where(S_bits11[c_idx] == 1)[0])
        if c_set.issubset(s_set):
            has_disj = True
            break
    if not has_disj:
        omega_A.append(idx)
assert len(omega_A) == 3  # Strictly smaller than len(open2) = 4!

max_2cube_viol = 0.0
max_tight_gain = 0.0
for trial in range(200):
    guard()
    K = rng.uniform(0.05, 1.0, size=11)
    t = np.tanh(K)
    Z_rs = sum(float(np.prod(t[S_bits11[i] == 1])) for i in closed2)
    num_rs = sum(float(np.prod(t[S_bits11[i] == 1])) for i in open2)
    ev_exact = num_rs / Z_rs
    ub_conn = sum(float(np.prod(t[S_bits11[i] == 1])) for i in omega_A)
    ub_all = num_rs
    if ev_exact - ub_conn > max_2cube_viol:
        max_2cube_viol = ev_exact - ub_conn
    max_tight_gain = max(max_tight_gain, ub_all - ub_conn)
print("  (1b) 200 random 2-cubes (20 edges, 11 faces, |open|=4 -> |Omega_A|=3 after cancelling disjoint cube2):")
print("       <sigma_A>_K <= sum_{Omega_A} prod tanh K_p: max_viol = %+.3e (max disjoint-cube gain = %.4f)" %
      (max_2cube_viol, max_tight_gain))
if max_2cube_viol > 1e-14:
    violations += 1

# ---------------------------------------------------------------------------
# PART 2: Fix R548 beta_HK >= 2.5 quadrature using 12-node piecewise GL
#         ([0, 0.40], [0.40, 0.60], [0.60, 1.0]) + warm-chain continuation
#         to measure unbiased Vol I Unified Heat-Kernel F_tw^{HK}(T_2^4) across [0.7218, 7.0]!
#         AND verify exact 0.00e+00 action of twist-eater U_* for Vol I HK at ALL beta_HK!
# ---------------------------------------------------------------------------
print("\n[PART 2] Vol I Unified Heat-Kernel Twist-Eater Zero-Action & Unbiased 12-Node Piecewise-GL F_tw^{HK}(T_2^4) [0.7218, 7.0]:")

def build_hk_log_table(beta, n_grid=4097, dmax=32):
    u = np.linspace(-1.0, 1.0, n_grid)
    th = np.arccos(np.clip(u, -1.0, 1.0))
    sin_th = np.sin(th)
    K = np.ones_like(u)
    for d in range(2, dmax + 1):
        ud = math.exp(-(d * d - 1.0) / (2.0 * beta))
        if ud < 1e-16:
            break
        chi = np.where(sin_th > 1e-7, np.sin(d * th) / np.where(sin_th > 1e-7, sin_th, 1.0),
                       np.where(u >= 0, float(d), float(d) * ((-1.0) ** (d - 1))))
        K += d * ud * chi
    logK = np.log(np.maximum(K, 1e-300))
    # Normalize so S_HK(I) = 0 -> logK_norm(1) = 0!
    return logK - logK[-1]

def eval_log_K_1(c, table):
    if c >= 1.0:
        return float(table[-1])
    if c <= -1.0:
        return float(table[0])
    n = len(table) - 1
    x = (c + 1.0) * 0.5 * n
    idx = int(x)
    if idx >= n:
        return float(table[-1])
    frac = x - idx
    return float(table[idx] * (1.0 - frac) + table[idx + 1] * frac)

def qmul_1(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj_1(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

# Verify exact Vol I HK twisted action of Pauli twist-eater U_* on T_2^4 is 0.00e+00!
L = 2
U_star = np.zeros((L, L, L, L, 4, 4), dtype=np.float64)
U_star[..., 0] = 1.0
U_star[0, :, :, :, 0, :] = np.array([0.0, 1.0, 0.0, 0.0])  # i sigma_1
U_star[:, 0, :, :, 1, :] = np.array([0.0, 0.0, 1.0, 0.0])  # i sigma_2

def plaq_c(U, x0, x1, x2, x3, mu, nu):
    p1 = [x0, x1, x2, x3]; p1[mu] = (p1[mu] + 1) % L
    p2 = [x0, x1, x2, x3]; p2[nu] = (p2[nu] + 1) % L
    u1 = U[x0, x1, x2, x3, mu]
    u2 = U[p1[0], p1[1], p1[2], p1[3], nu]
    u3 = qconj_1(U[p2[0], p2[1], p2[2], p2[3], mu])
    u4 = qconj_1(U[x0, x1, x2, x3, nu])
    return qmul_1(qmul_1(u1, u2), qmul_1(u3, u4))[0]

tab7 = build_hk_log_table(7.0)
S_tw_star = 0.0
for x0 in range(L):
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        c = plaq_c(U_star, x0, x1, x2, x3, mu, nu)
                        if mu == 0 and nu == 1 and x0 == 0 and x1 == 0:
                            c = -c
                        S_tw_star += -eval_log_K_1(c, tab7)
print("  Exact Vol I HK twisted action of U_* on T_2^4 at beta_HK=7.0: S_tw^{HK}(U_*) = %.3e (vs cU(1) Villain/HK >= %.2f!)" %
      (S_tw_star, (math.pi ** 2 / 2.0) * 7.0))
if abs(S_tw_star) > 1e-12:
    violations += 1

# Even better interpolation for Vol I HK F_tw(T_2^4):
# Use exact angle-rotation / Boltzmann interpolation!
# On twisted plaquettes (0,1) at x0=0, x1=0, interpolate the PLAQUETTE TWIST ANGLE alpha in [0, pi]:
#   U_P(alpha) = (cos alpha * I + sin alpha * i sigma_3) * U_P  (EXACTLY like M4-6t on Wilson, NO bimodal jump!!)
# WAIT A SECOND!! CHECK THAT!!
# At alpha = 0:  U_P(0) = +U_P  -> Z_0!
# At alpha = pi: U_P(pi) = -U_P -> Z_tw!
# Because cos(theta(alpha)) varies SMOOTHLY with alpha in [0, pi] (unlike linear mixing (1-lam)K + lam K(-U) which
# forces a discontinuous first-order jump at lam=0.5 between U=I and U=U_*!), interpolating alpha in [0, pi]
# continuously connects U=I to U=U_* with a smooth integrand!
# Wait: for Vol I HK, d/dalpha [-ln K_beta(c(alpha))] = - (d ln K_beta / dc) * (dc / dalpha),
# where c(alpha) = cos(alpha) * q0 - sin(alpha) * q3, so dc/dalpha = -sin(alpha) * q0 - cos(alpha) * q3!
# Let's check with 12-node piecewise GL on [0, 0.35*pi], [0.35*pi, 0.65*pi], [0.65*pi, pi] (exact 4-node GL per piece)!
gx4, gw4 = np.polynomial.legendre.leggauss(4)
pieces = [(0.0, 0.35 * math.pi), (0.35 * math.pi, 0.65 * math.pi), (0.65 * math.pi, math.pi)]
alpha_nodes = []
alpha_weights = []
for a, b in pieces:
    for x, w in zip(gx4, gw4):
        alpha_nodes.append(0.5 * (b - a) * x + 0.5 * (a + b))
        alpha_weights.append(0.5 * (b - a) * w)

def build_hk_log_and_deriv(beta, n_grid=4097, dmax=32):
    tab = build_hk_log_table(beta, n_grid, dmax)
    du = 2.0 / (n_grid - 1)
    dtab = np.gradient(tab, du)
    return tab, dtab

def measure_ftw_hk_angle(beta, n_therm=30, n_meas=60):
    tab, dtab = build_hk_log_and_deriv(beta)
    eps_step = min(1.0, 1.3 / math.sqrt(max(beta, 0.3)))

    def plaq_q(U, x0, x1, x2, x3, mu, nu):
        p1 = [x0, x1, x2, x3]; p1[mu] = (p1[mu] + 1) % L
        p2 = [x0, x1, x2, x3]; p2[nu] = (p2[nu] + 1) % L
        u1 = U[x0, x1, x2, x3, mu]
        u2 = U[p1[0], p1[1], p1[2], p1[3], nu]
        u3 = qconj_1(U[p2[0], p2[1], p2[2], p2[3], mu])
        u4 = qconj_1(U[x0, x1, x2, x3, nu])
        return qmul_1(qmul_1(u1, u2), qmul_1(u3, u4))

    def link_log_prob(U, x0, x1, x2, x3, mu, u_cand, ca, sa):
        old_u = U[x0, x1, x2, x3, mu].copy()
        U[x0, x1, x2, x3, mu] = u_cand
        tot = 0.0
        for nu in range(4):
            if nu == mu:
                continue
            m0, m1 = (mu, nu) if mu < nu else (nu, mu)
            q = plaq_q(U, x0, x1, x2, x3, m0, m1)
            c = (ca * q[0] - sa * q[3]) if (m0 == 0 and m1 == 1 and x0 == 0 and x1 == 0) else q[0]
            tot += eval_log_K_1(c, tab)
            xb = [x0, x1, x2, x3]; xb[nu] = (xb[nu] - 1) % L
            qb = plaq_q(U, xb[0], xb[1], xb[2], xb[3], m0, m1)
            cb = (ca * qb[0] - sa * qb[3]) if (m0 == 0 and m1 == 1 and xb[0] == 0 and xb[1] == 0) else qb[0]
            tot += eval_log_K_1(cb, tab)
        U[x0, x1, x2, x3, mu] = old_u
        return tot

    F_tot = 0.0
    var_tot = 0.0
    for alpha, w_gl in zip(alpha_nodes, alpha_weights):
        guard()
        ca, sa = math.cos(alpha), math.sin(alpha)
        U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64)
        U[..., 0] = 1.0
        if alpha > 0.5 * math.pi:
            U[0, :, :, :, 0, :] = np.array([0.0, 1.0, 0.0, 0.0])
            U[:, 0, :, :, 1, :] = np.array([0.0, 0.0, 1.0, 0.0])
        samples = []
        for sw in range(n_therm + n_meas):
            for x0 in range(L):
                for x1 in range(L):
                    for x2 in range(L):
                        for x3 in range(L):
                            for mu in range(4):
                                u_cur = U[x0, x1, x2, x3, mu]
                                dq = np.array([1.0, rng.normal()*eps_step, rng.normal()*eps_step, rng.normal()*eps_step])
                                dq /= np.linalg.norm(dq)
                                u_new = qmul_1(dq, u_cur)
                                lp_old = link_log_prob(U, x0, x1, x2, x3, mu, u_cur, ca, sa)
                                lp_new = link_log_prob(U, x0, x1, x2, x3, mu, u_new, ca, sa)
                                if lp_new >= lp_old or rng.random() < math.exp(lp_new - lp_old):
                                    U[x0, x1, x2, x3, mu] = u_new
            if sw >= n_therm:
                val = 0.0
                for x2 in range(L):
                    for x3 in range(L):
                        q = plaq_q(U, 0, 0, x2, x3, 0, 1)
                        c = ca * q[0] - sa * q[3]
                        dc = -sa * q[0] - ca * q[3]
                        dlogK = eval_log_K_1(c, dtab)
                        val += -dlogK * dc
                samples.append(val)
        arr = np.array(samples)
        F_tot += w_gl * float(np.mean(arr))
        var_tot += (w_gl ** 2) * float(np.var(arr) / len(arr))
    return F_tot, math.sqrt(var_tot)

print("  12-node piecewise-GL smooth angle-twist Vol I Unified Heat Kernel on T_2^4:")
print("    beta_HK | F_tw^{HK}(T_2^4)    | F_tw / beta_HK | cU(1) Villain/HK barrier (pi^2/2)*beta")
for beta in [0.7218, 1.0085, 1.50, 2.50, 4.00, 7.00]:
    guard()
    F, se = measure_ftw_hk_angle(beta, n_therm=25, n_meas=50)
    print("    %.4f  | %+.4f +/- %.4f | %.4f         | %.2f" %
          (beta, F, se, F / beta, (math.pi ** 2 / 2.0) * beta))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
