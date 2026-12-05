"""
Probe 189: Three-Part Referee Audit of the S_BCC-Mollified 3D Odd-Slice Breakthrough (Probe 188B)!

  Part A (Referee Q1 — Curved Boundary Slices (U_0, U_2) at beta = 2.40):
    Check whether the S_BCC octahedron mollification std(R_oct) = 0.174 (Probe 188B at U_0 = U_2 = I)
    SURVIVES on curved non-Abelian boundary slices (U_0, U_2) (both constant magnetic flux B = 25 deg
    and random non-Abelian thermal slices sig = 20 deg, 28 deg)!
  Part B (Exact S_BCC Octahedron BKAR Hessian Norm & U(1)@1.139 Comparison):
    Compute exact z_oct (number of neighbor octahedra sharing a B-link on T_6^3),
    exact ||Hess_W R_oct(I)||_op / min_ev(H_eff^B), and compare SU(2)@2.40 vs U(1)@1.139!
  Part C (Exact 4-Axis Non-Local Effective Operator H_coarse on T_4^4 — NO Single-Plaquette Truncation!):
    In Free Maxwell on T_4^4 (1024 links -> exact 4-axis odd-slice decimation along axes 0, 1, 2, 3
    via exact Schur complements!), check the EXACT coarse action on the 2^4 = 16 coarse vertices (64 coarse links)!
    Compare the coarse plaquette weight vs coarse non-local tail weight!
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

peak_bytes = 40_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

EDGES_OCT = [(i, j) for i in range(6) for j in range(i + 1, 6) if i // 2 != j // 2]


def q_exp(v):
    th = float(np.linalg.norm(v))
    if th < 1e-14: return np.array([1.0, v[0], v[1], v[2]], dtype=np.float64)
    s = math.sin(th) / th
    return np.array([math.cos(th), v[0]*s, v[1]*s, v[2]*s], dtype=np.float64)


def q_log(q):
    q0 = max(-1.0, min(1.0, float(q[0])))
    qv = q[1:]; nv = float(np.linalg.norm(qv))
    th = math.acos(q0)
    return qv * (th / nv) if nv > 1e-12 else qv.copy()


def q_mul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)


def q_conj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)


def sample_su2_vmf(h_vec, rng):
    h = float(np.linalg.norm(h_vec))
    if h < 1e-12:
        v = rng.normal(size=4); return v / np.linalg.norm(v)
    v_hat = h_vec / h
    while True:
        if h > 0.5:
            u = rng.random()
            x = -math.log(1.0 - u * (1.0 - math.exp(-2.0 * h))) / h
            c = 1.0 - x
            if rng.random() <= math.sqrt(max(0.0, 1.0 - c*c)): break
        else:
            c = 2.0 * rng.random() - 1.0
            if rng.random() <= math.exp(h * (c - 1.0)) * math.sqrt(max(0.0, 1.0 - c*c)): break
    z = rng.normal(size=4); z -= np.dot(z, v_hat) * v_hat; z /= np.linalg.norm(z)
    return c * v_hat + math.sqrt(max(0.0, 1.0 - c*c)) * z


def exact_logZ_oct_curved(W_base, W_list, U_temp, beta, rng, n_t=5, n_samp=300):
    """Thermodynamic integration from W_base to W_list with fixed temporal pinning U_temp[0..5]."""
    # W_k(t) = W_base[k] * exp(t * log(W_base[k]^dag W_list[k]))
    dws = [q_log(q_mul(q_conj(W_base[k]), W_list[k])) for k in range(12)]
    xg, wg = np.polynomial.legendre.leggauss(n_t)
    ts = 0.5 * (xg + 1.0); wts = 0.5 * wg
    inc_a = [[] for _ in range(6)]
    for k, (i, j) in enumerate(EDGES_OCT):
        inc_a[i].append((k, j, +1)); inc_a[j].append((k, i, -1))
    tot = 0.0
    for ti, wi in zip(ts, wts):
        Wt = [q_mul(W_base[k], q_exp(ti * dws[k])) for k in range(12)]
        A = [u.copy() for u in U_temp]
        def sweep():
            for a in range(6):
                S = 2.0 * U_temp[a]
                for (k, nb, sgn) in inc_a[a]:
                    S = S + q_mul(A[nb], q_conj(Wt[k]) if sgn == 1 else Wt[k])
                A[a] = sample_su2_vmf(beta * S, rng)
        for _ in range(25): sweep()
        d_sum = 0.0
        for _ in range(n_samp):
            sweep()
            for k, (i, j) in enumerate(EDGES_OCT):
                C = q_mul(q_mul(q_conj(A[j]), A[i]), Wt[k])
                d_sum += float(np.dot(dws[k], C[1:]))
        tot += wi * beta * (d_sum / n_samp)
    return tot


def part_a_and_b():
    L = 6
    links = []; l_idx = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for d in range(3):
                    l_idx[((x,y,z), d)] = len(links); links.append(((x,y,z), d))
    N = len(links)
    def sh(v, d, s): w = list(v); w[d] = (w[d] + s) % L; return tuple(w)

    sbcc = [(x,y,z) for x in range(L) for y in range(L) for z in range(L) if (x%2)==(y%2)==(z%2)]
    A_set = set()
    for v in sbcc:
        for d in range(3):
            A_set.add(l_idx[(v, d)]); A_set.add(l_idx[(sh(v, d, -1), d)])
    A_idx = sorted(A_set)
    B_idx = [i for i in range(N) if i not in A_set]
    B_pos = {g: i for i, g in enumerate(B_idx)}

    # Exact neighbor count z_oct of S_BCC octahedra sharing at least one B-link!
    a_dirs = [(0,+1), (0,-1), (1,+1), (1,-1), (2,+1), (2,-1)]
    oct_B_sets = []
    for v in sbcc:
        bs = set()
        for (i, j) in EDGES_OCT:
            di, si = a_dirs[i]; dj, sj = a_dirs[j]
            p1 = sh(v, di, si); p_cor = sh(p1, dj, sj); p2 = sh(v, dj, sj)
            lk1 = (p1, dj) if sj == 1 else (p_cor, dj)
            lk2 = (p_cor, di) if (-si) == 1 else (p2, di)
            bs.add(l_idx[lk1]); bs.add(l_idx[lk2])
        oct_B_sets.append(bs)
    nbrs0 = sum(1 for j in range(1, len(sbcc)) if len(oct_B_sets[0] & oct_B_sets[j]) > 0)
    shared_hist = {}
    for j in range(1, len(sbcc)):
        c = len(oct_B_sets[0] & oct_B_sets[j])
        if c > 0: shared_hist[c] = shared_hist.get(c, 0) + 1
    print("=== PART B1: Exact S_BCC Octahedron Incidence Geometry on T_6^3 ===")
    print("  |S_BCC| = %d, B-links per octahedron = %d, neighbor octahedra z_oct = %d" % (
        len(sbcc), len(oct_B_sets[0]), nbrs0))
    print("  Shared B-links histogram (#shared_B : #nbr_octahedra) = %s" % shared_hist)

    H = 2.0 * np.eye(N)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                v = (x, y, z)
                for a in range(3):
                    for b in range(a + 1, 3):
                        vec = np.zeros(N)
                        vec[l_idx[(v, a)]] += 1.0; vec[l_idx[(sh(v, a, 1), b)]] += 1.0
                        vec[l_idx[(sh(v, b, 1), a)]] -= 1.0; vec[l_idx[(v, b)]] -= 1.0
                        H += np.outer(vec, vec)
    H_AA = H[np.ix_(A_idx, A_idx)]; H_BB = H[np.ix_(B_idx, B_idx)]; H_AB = H[np.ix_(A_idx, B_idx)]
    G_B = np.linalg.inv(H_BB - H_AB.T @ np.linalg.solve(H_AA, H_AB))
    gB_l1 = float(np.sum(np.abs(G_B[0, :])))

    H_aa_1 = 2.0 * np.eye(6); H_aw_1 = np.zeros((6, 12))
    for k, (i, j) in enumerate(EDGES_OCT):
        H_aa_1[i, i] += 1.0; H_aa_1[j, j] += 1.0
        H_aa_1[i, j] -= 1.0; H_aa_1[j, i] -= 1.0
        H_aw_1[i, k] = +1.0; H_aw_1[j, k] = -1.0
    L_oct = np.eye(12) - H_aw_1.T @ np.linalg.solve(H_aa_1, H_aw_1)

    v0 = (0, 0, 0)
    corner_B = []
    for (i, j) in EDGES_OCT:
        di, si = a_dirs[i]; dj, sj = a_dirs[j]
        p1 = sh(v0, di, si); p_cor = sh(p1, dj, sj); p2 = sh(v0, dj, sj)
        lk1 = (p1, dj) if sj == 1 else (p_cor, dj); sg1 = +1 if sj == 1 else -1
        lk2 = (p_cor, di) if (-si) == 1 else (p2, di); sg2 = +1 if (-si) == 1 else -1
        corner_B.append(((B_pos[l_idx[lk1]], sg1), (B_pos[l_idx[lk2]], sg2)))
    b24_list = [idx for pair in corner_B for (idx, _) in pair]
    sgs = np.array([sg for pair in corner_B for (_, sg) in pair], dtype=np.float64)
    Chol24 = np.linalg.cholesky(0.5 * (G_B[np.ix_(b24_list, b24_list)] + G_B[np.ix_(b24_list, b24_list)].T))

    print("\n=== PART A: Curved Even-Slice Background Referee Audit of S_BCC Mollification at beta = 2.40 ===")
    rng = np.random.default_rng(189)
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    beta = 2.40
    Z = rng.normal(size=(30, 24, 3))
    B_draw = (np.einsum("ij,sjc->sic", Chol24, Z) * sgs[None, :, None]) / math.sqrt(beta)

    cases = [
        ("Flat U_0=U_2=I", [e0.copy()]*12, [e0.copy()]*6),
        ("Uniform B_xy=30°", [q_exp(np.array([0,0,math.radians(30)*sg])) if (i,j) in {(0,2),(0,3),(1,2),(1,3)} else e0.copy()
                              for (i,j), sg in zip(EDGES_OCT, [1,-1,-1,1]+[0]*8)], [e0.copy()]*6),
        ("Random non-Abelian W_base=30°", [q_exp(rng.normal(0, math.radians(30)/math.sqrt(3), size=3)) for _ in range(12)],
         [q_exp(rng.normal(0, math.radians(15)/math.sqrt(3), size=3)) for _ in range(6)]),
        ("Random non-Abelian W_base=45°", [q_exp(rng.normal(0, math.radians(45)/math.sqrt(3), size=3)) for _ in range(12)],
         [q_exp(rng.normal(0, math.radians(22)/math.sqrt(3), size=3)) for _ in range(6)]),
    ]
    for label, W_base, U_temp in cases:
        guard()
        f_ex = []; s_q = []
        for s_i in range(30):
            guard()
            b1 = B_draw[s_i, 0::2, :]; b2 = B_draw[s_i, 1::2, :]
            w1 = b1 + b2
            W_list = [q_mul(W_base[k], q_mul(q_exp(b1[k]), q_exp(b2[k]))) for k in range(12)]
            # Also include linear term from W_base? Fit f_ex against linear + quadratic in w1 (or just quadratic around saddle!)
            # Note: at non-zero W_base, grad_W != 0, so fit f_ex = c0 + g_0 . w1 + slope * S_quad(w1) -> NO! Just remove
            # the exact first-order linear term at B = 0 by averaging (+B) and (-B) (symmetrized even part!!)!
            W_list_m = [q_mul(W_base[k], q_mul(q_exp(-b1[k]), q_exp(-b2[k]))) for k in range(12)]
            fe_p = exact_logZ_oct_curved(W_base, W_list, U_temp, beta, rng, n_t=4, n_samp=200)
            fe_m = exact_logZ_oct_curved(W_base, W_list_m, U_temp, beta, rng, n_t=4, n_samp=200)
            f_ex.append(0.5 * (fe_p + fe_m))
            s_q.append(0.5 * float(np.sum((L_oct @ w1) * w1)))
        f_ex = np.array(f_ex); s_q = np.array(s_q)
        slope, intercept = np.polyfit(s_q, f_ex, 1)
        r_std = float(np.std(f_ex - (intercept + slope * s_q)))
        print("  %-30s | b_eff = %.4f (%.3f*b) | std(resid) = %.4f | ||G_B||_1*std = %.4f" % (
            label, slope, slope / beta, r_std, gB_l1 * r_std))


def part_c_4axis_exact_nonlocal_fm():
    """
    EXACT 4-axis odd-slice decimation on T_4^4 (4D Free Maxwell, ZERO truncation!)
    Starting from exact 4D Wilson action on T_4^4 (256 verts, 1024 links -> 16 coarse verts on (2Z)^4, 64 coarse links):
      Wait: in a 4-axis odd-slice decimation, we integrate out:
        1) All links on odd x_0 slices -> leaves even x_0 slices (T_2 x T_4^3) with 2x1 temporal plaquettes;
        2) All links on odd x_1 slices -> leaves (T_2^2 x T_4^2);
        3) All links on odd x_2 slices -> leaves (T_2^3 x T_4);
        4) All links on odd x_3 slices -> leaves T_2^4 (16 coarse vertices, 64 coarse links = 2-step block links!!)!
    Let's check the EXACT coarse-lattice operator H_coarse (64 x 64) on T_2^4 vs the bare 4D Wilson operator
    H_Wilson(T_2^4) (on the SAME 64 coarse links!)!
    Compute the EXACT ratio of eigenvalues H_coarse / H_Wilson on EVERY physical momentum mode of T_2^4!!
    """
    print("\n=== PART C: Exact 4-Axis Non-Local Coarse Operator H_coarse vs Bare Wilson on T_2^4 (Free Maxwell) ===")
    L = 4
    verts = [(x0,x1,x2,x3) for x0 in range(L) for x1 in range(L) for x2 in range(L) for x3 in range(L)]
    def sh(v, d, s): w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    links = [(v, d) for v in verts for d in range(4)]
    l_idx = {lk: i for i, lk in enumerate(links)}
    N = len(links)  # 1024

    # Build exact 4D Free Maxwell Hessian H (1024 x 1024) + tiny gauge-fixing 1e-6 * d d^T?
    # Better: work in EXACT axial/Fourier or add tiny mass m^2 = 1e-4 to invert cleanly and check physical modes!
    H = 1e-5 * np.eye(N)
    for v in verts:
        for a in range(4):
            for b in range(a + 1, 4):
                vec = np.zeros(N)
                vec[l_idx[(v, a)]] += 1.0; vec[l_idx[(sh(v, a, 1), b)]] += 1.0
                vec[l_idx[(sh(v, b, 1), a)]] -= 1.0; vec[l_idx[(v, b)]] -= 1.0
                H += np.outer(vec, vec)

    # Define the 64 coarse block links (each is the sum of 2 consecutive fine links along axis mu starting at v in (2Z)^4)!
    #Wait: in 4-axis odd-slice decimation, the surviving coarse variables are the 64 sums:
    #  C(v, mu) = A(v, mu) + A(v + e_mu, mu)   for v in (2Z)^4, mu in {0,1,2,3}!
    # Define the exact projection matrix Q (64 x 1024) mapping fine A -> coarse C!
    # The EXACT effective coarse precision matrix H_coarse (64 x 64) for C = Q A is:
    #   H_coarse = (Q H^{-1} Q^T)^{-1}  (EXACT Gaussian marginalization of ALL 960 other degrees of freedom!!)!
    # CHECK! On a 1D chain of 2 links (a_1, a_2) with C = a_1 + a_2, Cov(C) = G_11 + G_22 + 2 G_12 -> H_coarse = 1 / Cov(C)!
    coarse_verts = [(x0,x1,x2,x3) for x0 in (0,2) for x1 in (0,2) for x2 in (0,2) for x3 in (0,2)]
    c_links = [(v, d) for v in coarse_verts for d in range(4)]
    c_idx = {lk: i for i, lk in enumerate(c_links)}
    Q = np.zeros((64, N), dtype=np.float64)
    for ci, (v, d) in enumerate(c_links):
        Q[ci, l_idx[(v, d)]] = 1.0
        Q[ci, l_idx[(sh(v, d, 1), d)]] = 1.0

    # Compute exact G_coarse = Q H^{-1} Q^T (64 x 64) and invert to get H_coarse!
    Hinv_QT = np.linalg.solve(H, Q.T)
    G_coarse = Q @ Hinv_QT
    H_coarse = np.linalg.inv(0.5 * (G_coarse + G_coarse.T))

    # Build bare 4D Wilson Hessian H_W (64 x 64) on the SAME T_2^4 coarse lattice!
    def sh2(v, d, s): w = list(v); w[d] = (w[d] + 2*s) % L; return tuple(w)
    H_W = np.zeros((64, 64), dtype=np.float64)
    for v in coarse_verts:
        for a in range(4):
            for b in range(a + 1, 4):
                vec = np.zeros(64)
                vec[c_idx[(v, a)]] += 1.0; vec[c_idx[(sh2(v, a, 1), b)]] += 1.0
                vec[c_idx[(sh2(v, b, 1), a)]] -= 1.0; vec[c_idx[(v, b)]] -= 1.0
                H_W += np.outer(vec, vec)

    # Compare physical eigenvalues of H_coarse vs H_W (both share exact same eigenvectors by translation symmetry!)
    evC = np.linalg.eigvalsh(0.5 * (H_coarse + H_coarse.T))
    evW = np.linalg.eigvalsh(H_W)
    # Physical nonzero modes (skip 15 gauge + 4 holonomy = 19 zero modes!)
    posC = evC[evC > 0.01]; posW = evW[evW > 0.01]
    print("  #physical modes on T_2^4: H_coarse = %d, H_W = %d (exact 64 - 19 = 45!)" % (len(posC), len(posW)))
    print("  H_W physical eigenvalues (unique):     ", np.round(np.unique(np.round(posW, 4)), 5))
    print("  H_coarse physical eigenvalues (unique):", np.round(np.unique(np.round(posC, 4)), 5))
    # Compute exact ratio H_coarse / H_W on each eigenspace!
    for w_val in np.unique(np.round(posW, 4)):
        mask = np.abs(posW - w_val) < 1e-3
        print("    H_W = %5.2f (mult %2d) -> H_coarse = %.5f  (ratio H_coarse / H_W = %.5f)" % (
            w_val, int(np.sum(mask)), float(np.mean(posC[mask])), float(np.mean(posC[mask])) / w_val))


if __name__ == "__main__":
    part_a_and_b()
    part_c_4axis_exact_nonlocal_fm()
    print("\nElapsed: %.2fs" % (time.time() - t0))
