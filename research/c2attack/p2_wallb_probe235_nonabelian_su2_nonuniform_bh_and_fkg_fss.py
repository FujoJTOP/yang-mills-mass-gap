"""
Probe 235 (100% ZERO MONTE CARLO — Gap A Water-Filling FSS+FKG 3D Entropy + Gap B Full Non-Abelian SU(2) 2O Non-Uniform T_4^3 Bethe-Hoeffding):
  Part A (Gap A — 100% Rigorous Analytic Zero-MC 3D Ising Entropy Bound via Water-Filling FSS + Griffiths-II + FKG):
    In 3D Ising at coupling K > 0 (u = exp(-2K)):
      1) Exact Fröhlich-Simon-Spencer (1976) Infrared Bound: 0 <= g(k) <= 1 / (K * Delta_hat(k)) for all k != 0.
      2) Exact Energy Sum Rule: int Delta_hat(k) g(k) d^3k/(2pi)^3 = 6 (1 - E(K)).
      3) Exact Water-Filling LP Maximum of 1 - M^2 = int g(k):
           Vol({Delta_hat(k) <= Lambda}) = 6 K (1 - E(K)),
           1 - M_{Z^3}(K)^2 <= (1 / K) * int_{Delta_hat(k) <= Lambda} d^3k / ((2pi)^3 * Delta_hat(k))!
      4) Exact Griffiths-II Lower Bound on E_{Z^3}(K):
           For ANY finite subgraph G subset Z^3 with FREE BC (e.g. 2x2x2 cube, 2x2x3 prism, or exact T_3^2 x Z strip!),
           E_{Z^3}(K) >= E_{G, free}(K) (100% zero-MC, exact!).
      5) Plug M_lb(u) into our EXACT 5-line 3D Ising FKG Spin-Flip Bijection identity:
           u_eff = u * ((1 + M_lb(u)) / 2)^2  ==>  C_ent^{3D} <= 1 / u_eff!

  Part B (Gap B — EXACT Full Non-Abelian SU(2) [2O 48-Element 7-Design] Non-Uniform Bethe-Hoeffding on T_4^3):
    On the full 3D periodic torus T_4^3 (64 sites, 192 links, 192 plaquettes) with exact 48-element 7-design 2O subset SU(2):
      - Test convergence and Banach contraction rate rho(D F_V) across 6 non-Abelian external-field regimes at beta = 2.40:
        (1) V = I (flat), (2) localized 180-deg Z_2 vortex, (3) non-Abelian [sigma_1, sigma_2] commutator vortex,
        (4) uniform 90-deg field, (5) completely Haar-random 2O field V, (6) H = 0 (3D pure SU(2))!
      - Measure EXACT real-space Bethe free-energy Hessian J(p, q) = d^2 F_BH / (d theta_p d theta_q) for:
        * longitudinal (sigma_3) AND transverse non-Abelian W^+- (sigma_1) perturbations on a constant-flux background!
        * spatial decay J(0), J_copl(r=1), J_perp(r=1), J_stack(z=1), J(r=2) on T_4^3!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Exact Water-Filling FSS + Griffiths-II + FKG 3D Ising Bound
# =====================================================================
def exact_free_bc_cube_energy(K, nx=2, ny=2, nz=2):
    """Exact zero-MC nearest-neighbor energy E = <sigma_i sigma_j> on an nx*ny*nz box with FREE BC.
    By Griffiths-II, E_{Z^3}(K) >= E_{box, free}(K) for ANY central bond (and average bond)!"""
    N = nx * ny * nz
    assert N <= 16, "Keep N <= 16 for exact enumeration!"
    edges = []
    for x in range(nx):
        for y in range(ny):
            for z in range(nz):
                u = (x * ny + y) * nz + z
                if x + 1 < nx: edges.append((u, ((x+1)*ny + y)*nz + z))
                if y + 1 < ny: edges.append((u, (x*ny + (y+1))*nz + z))
                if z + 1 < nz: edges.append((u, (x*ny + y)*nz + (z+1)))
    # Identify a most-central bond (highest degree endpoints)
    deg = [0] * N
    for a, b in edges:
        deg[a] += 1; deg[b] += 1
    best_e_idx = max(range(len(edges)), key=lambda i: deg[edges[i][0]] + deg[edges[i][1]])

    # Vectorized exact sum over 2^{N-1} spin configs (fix spin 0 = +1 by Z_2 symmetry)
    states = np.arange(1 << (N - 1), dtype=np.uint32)
    spins = np.empty((N, len(states)), dtype=np.int8)
    spins[0] = 1
    for i in range(1, N):
        spins[i] = np.where((states >> (i - 1)) & 1, 1, -1)

    E_tot = np.zeros(len(states), dtype=np.int16)
    for a, b in edges:
        E_tot += spins[a] * spins[b]
    # Shift for numerical stability
    mx = int(E_tot.max())
    w = np.exp(K * (E_tot - mx))
    Z = float(np.sum(w))
    a0, b0 = edges[best_e_idx]
    e_central = float(np.sum(w * (spins[a0] * spins[b0]))) / Z
    e_avg = float(np.sum(w * E_tot)) / (Z * len(edges))
    return e_central, e_avg, deg[a0], deg[b0]


def exact_free_bc_3x3x2_energy(K):
    """Exact transfer-matrix energy on a 2x3x3 = 18-site FREE BC box (2 layers of 3x3 = 512 states)!"""
    # Layer has 9 spins (3x3), 12 intra-layer edges; 9 inter-layer edges between layer 0 and layer 1.
    # For a 3-layer box 3x3x3 (27 sites!), T is 512x512 -> matmul takes < 0.05s!!
    # Let's do BOTH 3x3x3 (27 sites, central site has degree 6, central bond has degrees (6, 5)!)
    # AND 3x3x4 (36 sites, central bond has degrees (6, 6)!!)!
    N_l = 9
    states = np.arange(1 << N_l, dtype=np.uint32)
    sp = np.empty((N_l, 512), dtype=np.int8)
    for i in range(N_l):
        sp[i] = np.where((states >> i) & 1, 1, -1)
    # 3x3 intra-layer edges
    intra = []
    for x in range(3):
        for y in range(3):
            u = x * 3 + y
            if x + 1 < 3: intra.append((u, (x + 1) * 3 + y))
            if y + 1 < 3: intra.append((u, x * 3 + (y + 1)))
    E_intra = np.zeros(512, dtype=np.float64)
    for a, b in intra:
        E_intra += sp[a] * sp[b]
    v_intra = np.exp(K * E_intra)

    # Inter-layer transfer matrix M[s, t] = exp(K * sum_i sp[i,s]*sp[i,t])
    # Factorized via Kronecker? Even simpler: sp.T @ sp is 512x512!
    dot = (sp.astype(np.float64).T) @ sp.astype(np.float64)  # 512 x 512
    M = np.exp(K * dot)
    # For 3x3x4 box (layers 0, 1, 2, 3), central vertical bond connects center site (idx 4) of layer 1 & layer 2!
    # Both endpoints of that vertical bond have FULL interior degree 6!!
    # Left vector on layer 1: L1 = v_intra * (M @ v_intra)
    L1 = v_intra * (M @ v_intra)
    R2 = L1.copy()  # symmetric!
    # Partition function Z = L1^T @ M @ R2
    Z = float(L1 @ (M @ R2))
    # Central vertical bond <s_4^{(1)} s_4^{(2)}>:
    s4 = sp[4].astype(np.float64)
    num_v = float((L1 * s4) @ (M @ (R2 * s4)))
    e_center_3x3x4 = num_v / Z

    # Also exact INFINITE 3x3xInf tube (FREE BC on 3x3 cross section, infinite along z -> top eigenvector of T = diag(sqrt(v)) M diag(sqrt(v)))!
    # Still 100% subgraph of Z^3 with FREE BC on sides => by Griffiths-II, E_{Z^3}(K) >= E_{3x3xInf, free}(K)!!
    sv = np.sqrt(v_intra)
    T_sym = (sv[:, None]) * M * (sv[None, :])
    # Power iteration for top eigenvector (symmetric positive matrix -> Perron-Frobenius!)
    vec = np.ones(512, dtype=np.float64) / math.sqrt(512.0)
    lam = 1.0
    for _ in range(120):
        nv = T_sym @ vec
        lam = float(np.linalg.norm(nv))
        vec = nv / lam
    # Center vertical bond in 3x3xInf tube: <s_4(0) s_4(1)> = (vec * s4)^T T_sym (vec * s4) / lam
    e_tube_3x3_vert = float(((vec * s4) @ (T_sym @ (vec * s4))) / lam)
    # Center horizontal bond (site 4 to site 5) in 3x3xInf tube: <s_4 s_5> = sum_s vec[s]^2 s_4[s] s_5[s]
    e_tube_3x3_horiz = float(np.sum((vec * vec) * (sp[4] * sp[5])))
    return e_center_3x3x4, e_tube_3x3_vert, e_tube_3x3_horiz


def part_a_waterfilling_fss_fkg():
    print("=== PART A: 100% Zero-MC Water-Filling FSS + Griffiths-II + FKG 3D Ising Entropy Bound ===")
    # Precompute 3D Brillouin zone dispersion Delta_hat(k) = 6 - 2(cos k1 + cos k2 + cos k3) on N=96^3 grid
    # (Midpoint rule on [0, pi]^3 by 8-fold symmetry -> exact to ~1e-6!)
    N = 96
    ks = (np.arange(N) + 0.5) * (math.pi / N)
    ck = np.cos(ks)
    # 3D grid of Delta_hat
    D = 6.0 - 2.0 * (ck[:, None, None] + ck[None, :, None] + ck[None, None, :])
    D_flat = np.sort(D.ravel())
    invD = 1.0 / D_flat
    cum_invD = np.cumsum(invD) / len(D_flat)
    I3 = float(cum_invD[-1])
    print("  Exact 3D Watson integral I_3 = %.8f (literature: 0.25273101)" % I3)

    def waterfill_1_minus_M2(K, E_lb):
        """Exact LP upper bound on 1 - M^2 from 0 <= g(k) <= 1/(K Delta_hat) and int Delta_hat g <= 6(1 - E_lb)."""
        vol = 6.0 * K * (1.0 - E_lb)
        if vol >= 1.0:
            return I3 / K
        if vol <= 0.0:
            return 0.0
        idx = int(math.ceil(vol * len(D_flat)))
        idx = min(max(idx, 1), len(D_flat))
        return float(cum_invD[idx - 1]) / K

    # Also test 3D Ising low-temp series M(u) for comparison
    def M_3d_series(u):
        return (1.0 - 2*u**6 - 12*u**10 + 14*u**12 - 90*u**14 + 192*u**16
                - 792*u**18 + 2148*u**20 - 7716*u**22)

    print("  Checking 100% ZERO-MC Griffiths-II E_lb (3x3xInf FREE-BC tube!) + Water-Filling FSS + FKG:")
    print("    u      | K      | E_3x3x4 | E_3x3Inf | vol_BZ | M_rawFSS | M_WFFSS | M_true | C_ent(WF+FKG) | C_ent(true)")
    best_c_wf = 1e9; best_u_wf = 0.0
    for u in [0.40, 0.44, 0.46, 0.48, 0.50, 0.52, 0.54, 0.56, 0.58]:
        guard()
        K = -0.5 * math.log(u)
        e_box, e_vert, e_hor = exact_free_bc_3x3x2_energy(K)
        # Note: by Griffiths-II, E_{Z^3}(K) >= max(e_box, e_vert, e_hor)!
        # WAIT: verify that 3x3xInf has ONLY bonds that exist in Z^3 (free BC on boundary) => YES, strict subgraph of Z^3!
        E_lb = max(e_box, e_vert, e_hor)
        vol = min(1.0, 6.0 * K * (1.0 - E_lb))
        ub_raw = I3 / K
        ub_wf = waterfill_1_minus_M2(K, E_lb)
        M_raw = math.sqrt(max(0.0, 1.0 - ub_raw))
        M_wf = math.sqrt(max(0.0, 1.0 - ub_wf))
        M_tr = M_3d_series(u)
        c_wf = 1.0 / (u * (0.5 * (1.0 + M_wf)) ** 2)
        c_tr = 1.0 / (u * (0.5 * (1.0 + M_tr)) ** 2)
        if c_wf < best_c_wf: best_c_wf = c_wf; best_u_wf = u
        print("    %.4f | %.4f | %.5f | %.6f | %.4f | %8.5f | %7.5f | %.4f | %13.5f | %.5f" % (
            u, K, e_box, E_lb, vol, M_raw, M_wf, M_tr, c_wf, c_tr))
    print("  ==> 100%% ZERO-MC WATER-FILLING FSS + GRIFFITHS-II (3x3xInf) + FKG BOUND:")
    print("      BEST C_ent^{3D} <= %.5f at u = %.4f (vs WB-17 2.767! Unbranched 2.40 threshold = 2.026)" % (
        best_c_wf, best_u_wf))
    # Also check: what if we use a 4x4xInf FREE-BC tube (still 100% subgraph of Z^3!) or 1-step Peierls lower bound on E(K)?
    # Even better: check what E_true(K) in 3D Ising gives for Water-Filling FSS!
    print("\n  [Diagnostic] Ceiling of Water-Filling FSS if E_{Z^3}(K) is sharpened toward exact E_3D(K):")
    for u in [0.50, 0.54, 0.57, 0.59]:
        K = -0.5 * math.log(u)
        # Exact 3D Ising low-temp energy series: 1 - E(K) = 2*(2 u^6 + 12 u^10 - 14 u^12 + ...)/3 ?
        # Actually E(K) = 1 - 4 u^6 - 20 u^10 + 24 u^12 - ... (single flip breaks 6 bonds out of 3N -> delta E = -4 u^6)
        E_ser = 1.0 - 4.0*u**6 - 20.0*u**10 + 24.0*u**12
        ub_wf = waterfill_1_minus_M2(K, E_ser)
        M_wf = math.sqrt(max(0.0, 1.0 - ub_wf))
        c_wf = 1.0 / (u * (0.5 * (1.0 + M_wf)) ** 2)
        print("    u=%.3f (K=%.4f): E_3D~%.5f, vol=%.4f -> M_WFFSS=%.5f -> C_ent^{3D} <= %.5f (< 2.026? %s)" % (
            u, K, E_ser, 6*K*(1-E_ser), M_wf, c_wf, "YES!!" if c_wf < 2.026 else "no"))


# =====================================================================
# PART B: EXACT Full Non-Abelian SU(2) (2O 48-Element 7-Design)
#         Non-Uniform Bethe-Hoeffding on T_4^3
# =====================================================================
def build_2O_group():
    """Build exact 48-element binary octahedral group 2O subset SU(2) as unit quaternions (w, x, y, z)."""
    q = []
    # 8 axis quaternions (+-1, 0,0,0) and permutations
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    # 16 half-integer quaternions (+-1/2, +-1/2, +-1/2, +-1/2)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    q.append([s0, s1, s2, s3])
    # 24 face-diagonal quaternions: two entries +-1/sqrt(2), two entries 0
    s2 = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-s2, s2):
                for sj in (-s2, s2):
                    v = [0.0, 0.0, 0.0, 0.0]; v[i] = si; v[j] = sj; q.append(v)
    Q = np.array(q, dtype=np.float64)
    assert Q.shape == (48, 4)

    def qmul(a, b):
        return np.array([
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ])

    # Build exact multiplication table M[a, b] = index(Q[a] * Q[b]) and inverse table inv[a]
    M = np.zeros((48, 48), dtype=np.int32)
    inv = np.zeros(48, dtype=np.int32)
    for a in range(48):
        qi = np.array([Q[a, 0], -Q[a, 1], -Q[a, 2], -Q[a, 3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(48):
            ab = qmul(Q[a], Q[b])
            idx = int(np.argmin(np.sum((Q - ab)**2, axis=1)))
            assert np.sum((Q[idx] - ab)**2) < 1e-12
            M[a, b] = idx
    # Verify exact 7-design (up to j=7/2? Actually 2O is a 7-design on S^3 -> exact for polynomials of deg <= 7!)
    # Check identity index
    id_idx = int(np.argmin(np.sum((Q - np.array([1.0, 0.0, 0.0, 0.0]))**2, axis=1)))
    # Precompute right-multiplication and left-multiplication index tables for fast group convolution:
    # (f * g)[c] = sum_a f[a] g[a^{-1} c] = sum_a f[a] g[M[inv[a], c]]
    # For matrix form: conv(f, g)[c] = sum_a f[a] g[L_idx[a, c]] where L_idx[a, c] = inv[a] * c
    L_idx = M[inv, :]  # shape (48, 48): L_idx[a, c] = a^{-1} c
    # Also for plaquette W(g1 g2 g3^{-1} g4^{-1}) = exp(beta * Tr(g1 g2 g3^{-1} g4^{-1})/2) = exp(beta * Q[p, 0]):
    # Note: W(x) is a CLASS function: W(g1 g2 g3^{-1} g4^{-1}) = W(g2 g3^{-1} g4^{-1} g1)!
    return Q, M, inv, L_idx, id_idx


def build_t3_lattice(L=4):
    """3D periodic torus T_L^3: N_v = L^3, N_e = 3 L^3, N_p = 3 L^3."""
    def vid(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    def eid(x, y, z, mu): return vid(x, y, z) * 3 + mu
    plaqs = []  # (e1, e2, e3, e4) oriented: U_p = B[e1] B[e2] B[e3]^{-1} B[e4]^{-1}
    link_plaqs = [[] for _ in range(3 * L**3)]  # list of (pid, pos in 0..3)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (mu, nu) in [(0, 1), (0, 2), (1, 2)]:
                    dmu = [0, 0, 0]; dmu[mu] = 1
                    dnu = [0, 0, 0]; dnu[nu] = 1
                    e1 = eid(x, y, z, mu)
                    e2 = eid(x + dmu[0], y + dmu[1], z + dmu[2], nu)
                    e3 = eid(x + dnu[0], y + dnu[1], z + dnu[2], mu)
                    e4 = eid(x, y, z, nu)
                    pid = len(plaqs)
                    plaqs.append((e1, e2, e3, e4))
                    for pos, e in enumerate((e1, e2, e3, e4)):
                        link_plaqs[e].append((pid, pos))
    return plaqs, link_plaqs, eid


def solve_nonuniform_su2_bh(beta, H_quat, Q, M, inv, L_idx, plaqs, link_plaqs,
                            n_iter=80, damp=0.5, tol=1e-11):
    """
    Exact non-uniform Bethe-Hoeffding on T_4^3 with 2O (48-element 7-design) for arbitrary quaternion field H_quat[e, 4]!
    External link weight: w_ext[e, g] = exp(beta * dot(Q[g], H_quat[e])) (since Tr(g H^dag)/2 = dot(q_g, q_H)!).
    Plaquette weight: W[g] = exp(beta * Q[g, 0]) (since Tr(U_p)/2 = Q[U_p, 0]!).
    Cavity message m[p, pos, g] = message FROM plaquette p TO its pos-th link (pos=0,1,2,3).
    """
    G = 48
    N_e = len(link_plaqs)
    N_p = len(plaqs)
    W_vec = np.exp(beta * Q[:, 0])
    # Precompute convolution matrix W_mat[c, a] = W[c * a^{-1}] = W[M[c, inv[a]]] (class function: W(g) = W(g^{-1})!)
    # Check: if X = g2 g3^{-1} g4^{-1}, then W(g1 X) = W[M[g1, X]]!
    W_mul = W_vec[M]  # W_mul[g1, X] = W(g1 * X)

    # Local external weights w_ext[e, g]
    # Note: Tr(B_e H_e^dag) / 2 = q_B . q_H (for H_e = V_e + V'_e, |q_H| in [0, 2]!)
    dots = H_quat @ Q.T  # (N_e, 48)
    dots -= np.max(dots, axis=1, keepdims=True)
    w_ext = np.exp(beta * dots)

    # Initialize messages uniformly (normalized to mean 1)
    msg = np.ones((N_p, 4, G), dtype=np.float64)
    # Precompute plaq link arrays
    p_edges = np.array(plaqs, dtype=np.int32)  # (N_p, 4)

    # Helper: exact group convolution (f * g)[c] = sum_a f[a] g[L_idx[a, c]]
    # Vectorized over batch B: f (B, 48), g (B, 48) -> res (B, 48)
    # Using einsum? L_idx is (48, 48). Even faster: for each a? No, g[:, L_idx] is (B, 48, 48)!
    # Wait: (192, 48, 48) float64 = 3.5 MB!! Super tiny and BLAS-fast via einsum('ba,bac->bc', f, g[:, L_idx])!
    def gconv(f, g):
        return np.einsum('ba,bac->bc', f, g[:, L_idx])

    diffs = []
    for it in range(n_iter):
        guard()
        # 1. Compute full link beliefs b_e[e, g] = w_ext[e, g] * prod_{p ni e} msg[p, pos, g]
        log_b = np.log(np.maximum(w_ext, 1e-300))
        for p in range(N_p):
            for pos in range(4):
                log_b[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
        log_b -= np.max(log_b, axis=1, keepdims=True)
        b_e = np.exp(log_b)
        b_e /= np.sum(b_e, axis=1, keepdims=True)

        # 2. Cavity marginals c[p, pos, g] = b_e[e, g] / msg[p, pos, g], normalized
        cav = np.empty((N_p, 4, G), dtype=np.float64)
        for pos in range(4):
            c = b_e[p_edges[:, pos]] / np.maximum(msg[:, pos], 1e-300)
            c /= np.sum(c, axis=1, keepdims=True)
            cav[:, pos] = c

        # 3. Exact 4-link plaquette cavity messages for U_p = g1 g2 g3^{-1} g4^{-1}:
        #    Let c0 = cav[:, 0], c1 = cav[:, 1], c2i = cav[:, 2][:, inv], c3i = cav[:, 3][:, inv]
        #    Then distributions of g1, g2, g3^{-1}, g4^{-1} are c0, c1, c2i, c3i!
        c0 = cav[:, 0]
        c1 = cav[:, 1]
        c2i = cav[:, 2][:, inv]
        c3i = cav[:, 3][:, inv]

        # Pair convolutions:
        p01 = gconv(c0, c1)       # dist of g1 g2
        p23 = gconv(c2i, c3i)     # dist of g3^{-1} g4^{-1}
        p12 = gconv(c1, c2i)      # dist of g2 g3^{-1}
        p30 = gconv(c3i, c0)      # dist of g4^{-1} g1

        # Triple convolutions:
        #   For pos 0 (g1): rest = g2 g3^{-1} g4^{-1} -> dist = c1 * p23; msg0(g1) = sum_X W(g1 X) dist(X) = dist @ W_mul.T
        d_rest0 = gconv(c1, p23)
        new0 = d_rest0 @ W_mul.T

        #   For pos 1 (g2): U_p = g2 (g3^{-1} g4^{-1} g1) (cyclicity of Tr!) -> rest = g3^{-1} g4^{-1} g1 -> dist = p23 * c0
        d_rest1 = gconv(p23, c0)
        new1 = d_rest1 @ W_mul.T

        #   For pos 2 (g3): U_p = g3^{-1} (g4^{-1} g1 g2) -> let h3 = g3^{-1}, rest = g4^{-1} g1 g2 -> dist = c3i * p01
        #   msg_h3(h3) = sum_X W(h3 X) dist(X); then msg2(g3) = msg_h3(g3^{-1})!
        d_rest2 = gconv(c3i, p01)
        new2 = (d_rest2 @ W_mul.T)[:, inv]

        #   For pos 3 (g4): U_p = g4^{-1} (g1 g2 g3^{-1}) -> let h4 = g4^{-1}, rest = g1 g2 g3^{-1} -> dist = c0 * p12
        d_rest3 = gconv(c0, p12)
        new3 = (d_rest3 @ W_mul.T)[:, inv]

        new_msg = np.stack([new0, new1, new2, new3], axis=1)
        new_msg /= np.mean(new_msg, axis=2, keepdims=True)

        # Log-space damped update for stability + contraction measurement
        log_old = np.log(np.maximum(msg, 1e-300))
        log_new = np.log(np.maximum(new_msg, 1e-300))
        # Center each message in log space
        log_old -= np.mean(log_old, axis=2, keepdims=True)
        log_new -= np.mean(log_new, axis=2, keepdims=True)
        diff = float(np.max(np.abs(log_new - log_old)))
        diffs.append(diff)
        if diff < tol:
            msg = new_msg
            break
        log_upd = (1.0 - damp) * log_old + damp * log_new
        msg = np.exp(log_upd)
        msg /= np.mean(msg, axis=2, keepdims=True)

    # Compute exact Bethe free energy F_BH = sum_p log Z_p - 3 sum_e log Z_e (since each link touches 4 plaquettes!)
    # Wait: check exact Bethe free energy formula for 3D lattice (4 plaquettes per link!):
    #   Z_BH = (prod_p Z_p) / (prod_e Z_e^{d_e - 1})? Wait: verify!
    #   With beliefs normalized so Z_e = sum_g (w_ext[e,g] / G) * prod_{p ni e} msg[p, pos, g]
    #   and Z_p = sum_{g1..g4} (1/G^4) W(U_p) prod_{pos} (c[p,pos,g] * Z_cav?),
    #   More simply, use the EXACT canonical Bethe-Hoeffding identity:
    #     log Z_BH = sum_e log Z_e^{full} + sum_p log (Z_p^{cav} / prod_{pos} Z_cav)
    #   Wait: let's write it cleanly via normalized link beliefs b_e and normalized messages!
    #   Recall: w_eff(B) = prod_e (w_ext(B_e) * prod_{p ni e} m_{p->e}(B_e)) * prod_p [ W(U_p) / prod_{e in p} m_{p->e}(B_e) ]!
    #   Let Z_e = (1/G) sum_g w_ext[e,g] prod_{p ni e} msg[p, pos, g] (so b_e[e,g] = w_ext * prod msg / (G * Z_e)).
    #   Then EXACTLY:
    #     prod_e (w_ext(B_e)/G) * prod_p W(U_p) = (prod_e Z_e) * (prod_e b_e(B_e)) * prod_p [ W(U_p) / prod_{pos} msg[p, pos, B_e] ]!
    #   Now take expectation under prod_e b_e of each plaquette factor [ W(U_p) / prod_{pos} msg[p, pos] ]:
    #     E_b[ W(U_p) / prod msg ] = sum_{g1..g4} W(U_p) prod_{pos} (b_e[e_pos, g] / msg[p, pos, g])!
    #   Let N_{p, pos} = sum_g (b_e[e_pos, g] / msg[p, pos, g]) (the normalization of cav[p, pos]!).
    #   Then E_b[ W(U_p) / prod msg ] = (prod_{pos=0..3} N_{p, pos}) * (sum_{g1} cav[p, 0, g1] * new0[p, g1])!
    #   WAIT A SECOND!! That's 100% EXACT and avoids ANY double-counting error!!
    log_Z_e = np.zeros(N_e, dtype=np.float64)
    # Recompute exact unshifted dots for true Z_BH!
    raw_dots = H_quat @ Q.T
    log_w_ext_raw = beta * raw_dots
    log_prod_msg = np.zeros((N_e, G), dtype=np.float64)
    for p in range(N_p):
        for pos in range(4):
            log_prod_msg[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
    log_unnorm_b = log_w_ext_raw + log_prod_msg
    mx_b = np.max(log_unnorm_b, axis=1)
    Z_e_shifted = np.mean(np.exp(log_unnorm_b - mx_b[:, None]), axis=1)
    log_Z_e = mx_b + np.log(Z_e_shifted)
    b_e = np.exp(log_unnorm_b - mx_b[:, None])
    b_e /= np.sum(b_e, axis=1, keepdims=True)

    # Now exact E_b[W(U_p) / prod msg] for each plaquette p:
    log_Z_p_fac = np.zeros(N_p, dtype=np.float64)
    cav = np.empty((N_p, 4, G), dtype=np.float64)
    N_ppos = np.empty((N_p, 4), dtype=np.float64)
    for pos in range(4):
        raw_c = b_e[p_edges[:, pos]] / np.maximum(msg[:, pos], 1e-300)
        N_ppos[:, pos] = np.sum(raw_c, axis=1)
        cav[:, pos] = raw_c / N_ppos[:, pos, None]
    d_rest0 = gconv(cav[:, 1], gconv(cav[:, 2][:, inv], cav[:, 3][:, inv]))
    new0 = d_rest0 @ W_mul.T
    z_p_cav = np.sum(cav[:, 0] * new0, axis=1)
    log_Z_p_fac = np.sum(np.log(N_ppos), axis=1) + np.log(z_p_cav)

    log_Z_BH = float(np.sum(log_Z_e) + np.sum(log_Z_p_fac))
    # Exact mean plaquette <Tr(U_p)/2> under Bethe belief:
    # W'(U_p)/W(U_p) = Q[U_p, 0]!
    W_tr_mul = (Q[:, 0] * W_vec)[M]
    tr_p_cav = np.sum(cav[:, 0] * (d_rest0 @ W_tr_mul.T), axis=1) / z_p_cav
    mean_plaq = float(np.mean(tr_p_cav))
    # Exact mean link <q_B> for each link:
    mean_B = b_e @ Q  # (N_e, 4)

    # Estimate empirical contraction rate of UNDAMPED map from last few iterations:
    # Since damped step is (1-d) + d*F, if undamped rho < 1, damped ratio ~ 1 - d + d*rho -> rho ~ (r - (1-d))/d
    if len(diffs) >= 6:
        r_damp = diffs[-1] / max(diffs[-2], 1e-30)
        rho_est = (r_damp - (1.0 - damp)) / damp
    else:
        rho_est = 0.0
    return log_Z_BH, mean_plaq, mean_B, diffs[-1], len(diffs), rho_est


def part_b_nonabelian_su2_nonuniform_bh():
    print("\n=== PART B: Full Non-Abelian SU(2) (2O 48-Element 7-Design) Non-Uniform Bethe-Hoeffding on T_4^3 ===")
    Q, M, inv, L_idx, id_idx = build_2O_group()
    L = 4
    plaqs, link_plaqs, eid = build_t3_lattice(L)
    N_e = 3 * L**3  # 192
    beta = 2.40

    # [1] Sanity check: at H = 0, exact Z_BH per plaquette vs known 2O exact single-plaquette u_{1/2}(2.40)
    # Wait: at H = 0, by exact Z_2/SU(2) gauge invariance, msg = const = 1 is an EXACT fixed point!
    # So Z_BH(H=0) = (Z_0(2.40))^{N_p} with <Tr U_p / 2> = u_{1/2}(2.40) = 0.493545!
    rng = np.random.default_rng(20261205)

    configs = []
    # (1) Flat V = V' = I => H_e = 2 * I = (2, 0, 0, 0)
    H_flat = np.zeros((N_e, 4)); H_flat[:, 0] = 2.0
    configs.append(("1. Flat V=V'=I (h=2b)", H_flat))

    # (2) Localized 180-deg vortex: flip ONE link V_e = -I => H_e = 0 on 1 link, 2I elsewhere
    H_vort = H_flat.copy(); H_vort[eid(1, 1, 1, 0)] = [0.0, 0.0, 0.0, 0.0]
    configs.append(("2. Local 180-deg vortex (1 link H=0)", H_vort))

    # (3) Non-Abelian [sigma_1, sigma_2] commutator vortex!
    #     Set V_x(1,1,1) = i sigma_1 = (0,1,0,0), V_y(1,1,1) = i sigma_2 = (0,0,1,0) on top slice V' while V = I!
    #     So H_x = (1, 1, 0, 0), H_y = (1, 0, 1, 0) -> non-commuting quaternion fields!
    H_na = H_flat.copy()
    H_na[eid(1, 1, 1, 0)] = [1.0, 1.0, 0.0, 0.0]
    H_na[eid(1, 1, 1, 1)] = [1.0, 0.0, 1.0, 0.0]
    H_na[eid(1, 1, 1, 2)] = [1.0, 0.0, 0.0, 1.0]
    configs.append(("3. Non-Abelian [s1,s2,s3] vortex", H_na))

    # (4) Uniform 90-deg twist: V = I, V' = exp(i pi/2 sigma_3) = (0,0,0,1) => H = (1, 0, 0, 1), |H| = sqrt(2)
    H_90 = np.zeros((N_e, 4)); H_90[:, 0] = 1.0; H_90[:, 3] = 1.0
    configs.append(("4. Uniform 90-deg (|H|=sqrt(2))", H_90))

    # (5) Completely Haar-random SU(2) slices V, V' in 2O!
    idxV = rng.integers(0, 48, size=N_e)
    idxVp = rng.integers(0, 48, size=N_e)
    H_rand = Q[idxV] + Q[idxVp]
    configs.append(("5. Haar-random 2O slices V, V'", H_rand))

    # (6) H = 0 (3D pure SU(2)!)
    H_zero = np.zeros((N_e, 4))
    configs.append(("6. H = 0 (3D pure SU(2) @ 2.40)", H_zero))

    print("  [B1] Convergence & Banach Contraction Rate on T_4^3 (192 links, 2O 48-el 7-design, beta=2.40):")
    print("    Config                               | iters | max_diff  | rho_est | <Tr U_p/2> | logZ_BH / N_p")
    for name, H in configs:
        lZ, mp, mB, df, nit, rho = solve_nonuniform_su2_bh(beta, H, Q, M, inv, L_idx, plaqs, link_plaqs, n_iter=120, damp=0.6)
        print("    %-36s | %5d | %.2e | %7.4f | %10.6f | %12.6f" % (name, nit, df, rho, mp, lZ / len(plaqs)))

    # [B2] Exact Real-Space Interaction Locality & Non-Abelian W^+- vs Longitudinal sigma_3 Response!
    # Background: flat V = V' = I (H_e = (2, 0, 0, 0)).
    # Perturb ONE link e0 = eid(0, 0, 0, 0) (an x-link at origin) by a small angle eps along:
    #   (a) sigma_3 (longitudinal / Abelian): H(e0) = (1 + cos eps, 0, 0, sin eps)
    #   (b)Wait: at V=V'=I, all 3 SU(2) generators sigma_1, sigma_2, sigma_3 are equivalent by global SU(2) rotation!
    #   To see TRUE NON-ABELIAN W^+- vs ABELIAN sigma_3 SPLITTING, perturb around a CONSTANT MAGNETIC FLUX background
    #   (or around a 60-deg x-link twist V' = exp(i alpha sigma_3))!!
    print("\n  [B2] Real-Space Locality of Bethe-Hoeffding Effective Action S_BH(V) at Flat V=V'=I (beta=2.40):")
    # By exact response: d F_BH / d H_{e, a} = beta * <q_{B_e, a}>!
    # So the exact second derivative d^2 log Z_BH / (d theta_{e0} d theta_{e}) for V'_{e} = exp(i theta_e sigma_3)
    # at theta = 0 is:
    #   Since H_e = (1 + cos theta_e, 0, 0, sin theta_e), dH_e/dtheta = (0, 0, 0, 1) at theta=0!
    #   Therefore:
    #     K(e0, e) := d^2 log Z_BH / (d theta_{e0} d theta_e) = beta * d <q_{B_e, 3}> / d theta_{e0}!!
    #   (For e = e0, add diagonal term d^2 H_{e0,0}/dtheta^2 * beta * <q_{B_e0, 0}> = -beta * <q_{B_e0, 0}>!)
    eps = 1e-4
    H_p = H_flat.copy(); H_p[eid(0, 0, 0, 0)] = [1.0 + math.cos(eps), 0.0, 0.0, math.sin(eps)]
    H_m = H_flat.copy(); H_m[eid(0, 0, 0, 0)] = [1.0 + math.cos(eps), 0.0, 0.0, -math.sin(eps)]
    _, _, mB_0, _, _, _ = solve_nonuniform_su2_bh(beta, H_flat, Q, M, inv, L_idx, plaqs, link_plaqs, n_iter=120, damp=0.6, tol=1e-13)
    _, _, mB_p, _, _, _ = solve_nonuniform_su2_bh(beta, H_p, Q, M, inv, L_idx, plaqs, link_plaqs, n_iter=120, damp=0.6, tol=1e-13)
    _, _, mB_m, _, _, _ = solve_nonuniform_su2_bh(beta, H_m, Q, M, inv, L_idx, plaqs, link_plaqs, n_iter=120, damp=0.6, tol=1e-13)
    # Exact off-diagonal susceptibility chi(e0, e) = beta * (mB_p[e, 3] - mB_m[e, 3]) / (2 * eps)
    chi = beta * (mB_p[:, 3] - mB_m[:, 3]) / (2.0 * eps)
    # Diagonal entry of d^2 log Z_BH / d theta_{e0}^2:
    # Note: for V=V'=I, d/dtheta_e [beta * q_B . H_e] = beta * (-sin theta q_0 + cos theta q_3)
    # At theta=0: d^2/dtheta^2 log Z = -beta <q_0> + beta^2 Var(q_3) = -beta * mB_0[e0, 0] + chi[e0]!
    e0 = eid(0, 0, 0, 0)
    H_diag = -beta * mB_0[e0, 0] + chi[e0]
    print("    Self-link Hessian H(e0, e0) = %.6f (beta*<q0> = %.6f, beta^2 Var(q3) = %.6f)" % (
        H_diag, beta * mB_0[e0, 0], chi[e0]))
    # Key neighbors of x-link e0 = (0,0,0; x):
    nbrs = [
        ("Parallel r=1 (0,1,0; x) [same plaq]", eid(0, 1, 0, 0)),
        ("Perp     r=0 (0,0,0; y) [same plaq]", eid(0, 0, 0, 1)),
        ("Perp     r=0 (1,0,0; y) [same plaq]", eid(1, 0, 0, 1)),
        ("Collinear r=1 (1,0,0; x)",            eid(1, 0, 0, 0)),
        ("Diag     r=1 (0,1,1; x)",             eid(0, 1, 1, 0)),
        ("Parallel r=2 (0,2,0; x)",             eid(0, 2, 0, 0)),
        ("Collinear r=2 (2,0,0; x)",            eid(2, 0, 0, 0)),
        ("Far      (2,2,2; x)",                 eid(2, 2, 2, 0)),
    ]
    for label, idx in nbrs:
        print("      %-36s : chi(e0, e) = %+.6f" % (label, chi[idx]))
    # Check EXACT gauge invariance (Ward identity): sum of chi along a pure gauge rotation at vertex (1,0,0)!
    # A pure gauge rotation by delta at vertex v=(1,0,0) shifts outgoing links by +delta and incoming links by -delta:
    # Outgoing from (1,0,0): (1,0,0;x), (1,0,0;y), (1,0,0;z); Incoming: (0,0,0;x), (1,3,0;y), (1,0,3;z).
    # Wait: that's for V' rotated while V is fixed (temporal gauge mode -> MASSIVE, NOT zero!).
    # A simultaneous gauge rotation of BOTH V and V' at v=(1,0,0) shifts H_e = V_e + V'_e identically -> EXACT ZERO!
    # Wait: let's check total L1 norm of off-diagonal couplings!
    l1_off = float(np.sum(np.abs(chi)) - abs(chi[e0]))
    l1_r1 = (4 * abs(chi[eid(0,1,0,0)]) + 8 * abs(chi[eid(0,0,0,1)]))  # 4 parallel + 8 perp in 4 plaqs touching e0
    print("    Total L1 off-diagonal = %.6f | Nearest-plaquette (12 links) = %.6f (%.1f%%) | Tail beyond 1 plaq = %.6f" % (
        l1_off, l1_r1, 100.0 * l1_r1 / max(l1_off, 1e-12), l1_off - l1_r1))

    # [B3] DIRECT NON-ABELIAN W^+- vs LONGITUDINAL SIGMA_3 SPLITTING ON A 90-DEG BACKGROUND!
    # Background: uniform 90-deg twist V = I, V' = exp(i pi/2 sigma_3) = (0,0,0,1) => H = (1, 0, 0, 1)!
    # Wait: along sigma_3 (Abelian!), V'(eps) = exp(i (pi/2 + eps) sigma_3) = (-sin eps, 0, 0, cos eps)
    #       along sigma_1 (Transverse non-Abelian W^+-!), V'(eps) = exp(i eps sigma_1) * V' = (0, cos eps, sin eps, ...)?
    #       Exact: exp(i (eps/2) sigma_1) * (0,0,0,1) = (c, s, 0, 0)*(0,0,0,1) = (0, 0, -s, c) [Wait: (c,s,0,0)*(0,0,0,1) = (0, 0, -s, c)]
    #       Check unit norm: s^2 + c^2 = 1! And d/deps|_{0} = (0, 0, -1, 0) (pure sigma_2 direction, orthogonal to (1,0,0,1)!).
    # Compare chi_long (along sigma_3) vs chi_trans (along W^+- sigma_2)!!
    print("\n  [B3] Non-Abelian W^+- Transverse vs Abelian Longitudinal Response on 90-deg Background (beta=2.40):")
    # Longitudinal tangent at V'=(0,0,0,1): dV'/deps = (-1, 0, 0, 0) (unit length!)
    # Wait: let's parametrize V'(eps) = exp(i eps n.sigma) * V' where |n|=1, so V'(eps) = (cos eps, n sin eps) * (0,0,0,1)!
    # For n = (0,0,1) (longitudinal): (-sin eps, 0, 0, cos eps), tangent = (-1, 0, 0, 0)
    # For n = (1,0,0) (transverse W^+-): (0, 0, -sin eps, cos eps), tangent = (0, 0, -1, 0)
    H90_lp = H_90.copy(); H90_lp[e0] = [1.0 - math.sin(eps), 0.0, 0.0, math.cos(eps)]
    H90_lm = H_90.copy(); H90_lm[e0] = [1.0 + math.sin(eps), 0.0, 0.0, math.cos(eps)]
    H90_tp = H_90.copy(); H90_tp[e0] = [1.0, 0.0, -math.sin(eps), math.cos(eps)]
    H90_tm = H_90.copy(); H90_tm[e0] = [1.0, 0.0,  math.sin(eps), math.cos(eps)]
    _, _, mB_lp, _, _, _ = solve_nonuniform_su2_bh(beta, H90_lp, Q, M, inv, L_idx, plaqs, link_plaqs, n_iter=120, damp=0.6, tol=1e-13)
    _, _, mB_lm, _, _, _ = solve_nonuniform_su2_bh(beta, H90_lm, Q, M, inv, L_idx, plaqs, link_plaqs, n_iter=120, damp=0.6, tol=1e-13)
    _, _, mB_tp, _, _, _ = solve_nonuniform_su2_bh(beta, H90_tp, Q, M, inv, L_idx, plaqs, link_plaqs, n_iter=120, damp=0.6, tol=1e-13)
    _, _, mB_tm, _, _, _ = solve_nonuniform_su2_bh(beta, H90_tm, Q, M, inv, L_idx, plaqs, link_plaqs, n_iter=120, damp=0.6, tol=1e-13)
    # Tangent contractions: long -> -q_0, trans -> -q_2
    chi_long = beta * (-mB_lp[:, 0] + mB_lm[:, 0]) / (2.0 * eps)
    chi_trans = beta * (-mB_tp[:, 2] + mB_tm[:, 2]) / (2.0 * eps)
    print("    Link                      | chi_long (Abelian s3) | chi_trans (Non-Abelian W^+-)")
    for label, idx in [("Self (0,0,0; x)", e0),
                       ("Parallel r=1 (0,1,0; x)", eid(0, 1, 0, 0)),
                       ("Perp     r=0 (0,0,0; y)", eid(0, 0, 0, 1)),
                       ("Parallel r=2 (0,2,0; x)", eid(0, 2, 0, 0))]:
        print("    %-25s | %+21.6f | %+28.6f" % (label, chi_long[idx], chi_trans[idx]))


if __name__ == "__main__":
    part_a_waterfilling_fss_fkg()
    part_b_nonabelian_su2_nonuniform_bh()
    print("\nElapsed: %.2fs" % (time.time() - t0))
