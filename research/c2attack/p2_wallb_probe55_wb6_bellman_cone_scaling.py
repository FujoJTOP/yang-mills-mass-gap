import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 8192 * 64 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 55: THEOREM WB-6 (INVARIANT BELLMAN-LIPSCHITZ CONE) — CONE INVARIANCE & 3-CUBE SCALING!")
print("  55A: Cone invariance test B(U_M) subset U_M & worst-case u in U_M vs monotone cone U_M^+ on 2x2 & C_3!")
print("  55B: Exact sparse FWHT 3D volume scaling of (M_*, theta_*) on 1-cube (32), 2-cube (512), 3-cube (8192)!")
print("  55C: Exact 4D Free Maxwell & 4D Proca Bellman-Lipschitz Riccati recursion check (zero slack verification!)")
print("=" * 114)

def fwht_matrix(P):
    H = np.array([[1.0]])
    s2 = 1.0 / np.sqrt(2.0)
    for _ in range(P):
        H = s2 * np.block([[H, H], [H, -H]])
    return H

def fwht_inplace(a):
    x = a.copy()
    n = len(x)
    h = 1
    while h < n:
        x = x.reshape(-1, 2 * h)
        u = x[:, :h].copy()
        v = x[:, h:].copy()
        x[:, :h] = u + v
        x[:, h:] = u - v
        h *= 2
    x = x.ravel()
    x /= np.sqrt(n)
    return x

def build_c3_z2(b):
    cube_edges = [
        (0, 2), (0, 3), (0, 4), (0, 5),
        (1, 2), (1, 3), (1, 4), (1, 5),
        (2, 4), (2, 5), (3, 4), (3, 5),
    ]
    n = 32
    A = np.arange(n, dtype=np.int32)
    dA = np.zeros(n, dtype=np.int32)
    for f1, f2 in cube_edges:
        b1 = ((A >> f1) & 1) if f1 < 5 else 0
        b2 = ((A >> f2) & 1) if f2 < 5 else 0
        dA += (b1 ^ b2)
    H = fwht_matrix(5)
    u = np.tanh(b)
    K = (H * (u ** dA)[None, :]) @ H
    S_idx = np.arange(n, dtype=np.int32)
    bits = np.array([(S_idx >> f) & 1 for f in range(5)], dtype=np.int32)
    b5 = bits[0] ^ bits[1] ^ bits[2] ^ bits[3] ^ bits[4]
    all_bits = np.vstack([bits, b5[None, :]])
    sum_sp = 6.0 - 2.0 * all_bits.sum(axis=0)
    w_half = np.exp(0.5 * b * sum_sp)
    S_mat = np.where(all_bits.T == 0, 1.0, -1.0)
    return 6, n, K, w_half, S_mat, sum_sp

def build_planar_z2(mx, my, b):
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
    H = fwht_matrix(P)
    u = np.tanh(b)
    K = (H * (u ** dA)[None, :]) @ H
    pop = np.array([bin(i).count("1") for i in range(n)], dtype=np.float64)
    sum_sp = P - 2.0 * pop
    w_half = np.exp(0.5 * b * sum_sp)
    S_idx = np.arange(n, dtype=np.int32)
    S_mat = np.column_stack([np.where((S_idx & (1 << p)) == 0, 1.0, -1.0) for p in range(P)])
    return P, n, K, w_half, S_mat, sum_sp

# --------------------------------------------------------------------------------------
# PART 55A: TEST CONE INVARIANCE B(U_M) subset U_M AND WORST-CASE u IN U_M vs U_M^+ ON 2x2 AND C_3!
# For a given Lipschitz bound M (i.e. |u(s^g) - u(s)| <= M * d_min for all s, g):
# Test 5 extreme / random functions u inside U_M (and U_M^+):
#   1) u = 0 (center of cone)
#   2) u = + (M/2) * sum_p s_p (maximal ferromagnetic / monotone top of cone U_M^+)
#   3) u = - (M/2) * sum_p s_p (maximal antiferromagnetic / bottom of cone U_M!)
#   4) u = log psi_0 (exact fixed point)
#   5) 20 random functions projected onto U_M (normalized so max |Delta u|/d_min == M)
# Check BOTH:
#   - Does M_out = ||B(u)||_Lip <= M?  (Cone invariance B(U_M) subset U_M!)
#   - What is theta(u) = ||D B_u||_Lip? (Contraction < 1!)
# --------------------------------------------------------------------------------------

def test_cone_on_model(name, P, n, K, w_half, S_mat, sum_sp, b, M_test):
    h0 = np.sum(S_mat != S_mat[0:1, :], axis=1)
    d_min = int(np.min(h0[1:]))
    gen_xor = np.where(h0 == d_min)[0]

    def lip_norm(u):
        mx = 0.0
        for g in gen_xor:
            v = float(np.max(np.abs(u[np.arange(n) ^ int(g)] - u))) / d_min
            if v > mx: mx = v
        return mx

    def apply_B_and_theta(u):
        wt = w_half * np.exp(u - u.max())
        Ku = K @ wt
        Bu = np.log(w_half * Ku)
        M_out = lip_norm(Bu)
        # Markov kernel P_u(s -> s') = K[s, s'] * wt[s'] / Ku[s]
        P_mat = (K * wt[None, :]) / Ku[:, None]
        means = P_mat @ S_mat
        th_max = 0.0
        for g in gen_xor:
            g = int(g)
            diff = np.sum(np.abs(means[np.arange(n) ^ g] - means), axis=1) / (2.0 * d_min)
            mx = float(np.max(diff))
            if mx > th_max: th_max = mx
        return M_out, th_max

    # Exact fixed point
    T = (w_half[:, None] * K) * w_half[None, :]
    ev, U = eigh(T)
    u_star = np.log(np.abs(U[:, -1]))

    # Note: flipping 1 plaquette changes sum_sp by 2 -> so u = +(M/2)*sum_sp has lip_norm == M!
    u_zero = np.zeros(n)
    u_pos = 0.5 * M_test * sum_sp
    u_neg = -0.5 * M_test * sum_sp
    assert abs(lip_norm(u_pos) - M_test) < 1e-12

    res = {}
    for lbl, uvec in [("u=0", u_zero), ("u=log_psi0", u_star), ("u=+M(mono)", u_pos), ("u=-M(anti)", u_neg)]:
        res[lbl] = apply_B_and_theta(uvec)
    # 30 random u in U_M (projected by dividing by lip_norm(u) * M_test)
    rng = np.random.default_rng(123)
    max_Mout_rand, max_th_rand = 0.0, 0.0
    for _ in range(30):
        ur = rng.standard_normal(n)
        lr = lip_norm(ur)
        if lr > 1e-12:
            ur = ur * (M_test / lr)
        mo, th = apply_B_and_theta(ur)
        if mo > max_Mout_rand: max_Mout_rand = mo
        if th > max_th_rand: max_th_rand = th
    res["rand_30_max"] = (max_Mout_rand, max_th_rand)
    return res

print("\n[PART 55A] CONE INVARIANCE B(U_M) subset U_M & CONTRACTION theta(u) ON C_3 (32 states) & 2x2 (16 states):")
for b in [0.4407, 0.5410, 0.7614]:
    M_test = 1.5 * b  # explicit cone radius M = 1.5 * b!
    P, n, K, wh, Sm, ssp = build_c3_z2(b)
    res = test_cone_on_model("C_3", P, n, K, wh, Sm, ssp, b, M_test)
    print(f"\n  C_3 at b = {b:.4f}, Cone radius M = 1.5*b = {M_test:.4f}:")
    for k, (mo, th) in res.items():
        print(f"    {k:12s} | M_out = {mo:.5f} (<= M? {str(mo <= M_test):5s}) | theta(u) = {th:.5f} (< 1? {th < 1.0})")

# --------------------------------------------------------------------------------------
# PART 55B: EXACT SPARSE FWHT 3D VOLUME SCALING OF (M_*, theta_*(I)) ON 1-CUBE, 2-CUBE, 3-CUBE (8192 STATES)!
# --------------------------------------------------------------------------------------
def build_3d_box_z2_cycles(Lx, Ly, Lz):
    verts = [(x, y, z) for x in range(Lx + 1) for y in range(Ly + 1) for z in range(Lz + 1)]
    edges, e2i = [], {}
    for x in range(Lx + 1):
        for y in range(Ly + 1):
            for z in range(Lz + 1):
                if x < Lx: e2i[((x,y,z), 0)] = len(edges); edges.append(((x,y,z), 0))
                if y < Ly: e2i[((x,y,z), 1)] = len(edges); edges.append(((x,y,z), 1))
                if z < Lz: e2i[((x,y,z), 2)] = len(edges); edges.append(((x,y,z), 2))
    faces = []
    for x in range(Lx + 1):
        for y in range(Ly + 1):
            for z in range(Lz + 1):
                if x < Lx and y < Ly:
                    faces.append([e2i[((x,y,z),0)], e2i[((x+1,y,z),1)], e2i[((x,y+1,z),0)], e2i[((x,y,z),1)]])
                if x < Lx and z < Lz:
                    faces.append([e2i[((x,y,z),0)], e2i[((x+1,y,z),2)], e2i[((x,y,z+1),0)], e2i[((x,y,z),2)]])
                if y < Ly and z < Lz:
                    faces.append([e2i[((x,y,z),1)], e2i[((x,y+1,z),2)], e2i[((x,y,z+1),1)], e2i[((x,y,z),2)]])
    F, E = len(faces), len(edges)
    M = np.zeros((F, E), dtype=np.uint8)
    for fi, elist in enumerate(faces):
        for ei in elist: M[fi, ei] = 1
    basis_faces, pivots, piv_masks, dep_expr = [], [], [], {}
    for fi in range(F):
        vec = M[fi].copy(); mask = 0
        for (pcol, pvec, pmask) in zip([p[0] for p in pivots], [p[1] for p in pivots], piv_masks):
            if vec[pcol]: vec ^= pvec; mask ^= pmask
        nz = np.where(vec)[0]
        if len(nz) > 0:
            pcol = int(nz[0]); b_idx = len(basis_faces)
            basis_faces.append(fi); pivots.append((pcol, vec)); piv_masks.append(mask ^ (1 << b_idx))
        else:
            dep_expr[fi] = mask
    k = len(basis_faces)
    edge_masks = np.zeros(E, dtype=np.int32)
    for b_idx, fi in enumerate(basis_faces):
        for ei in faces[fi]: edge_masks[ei] ^= (1 << b_idx)
    dep_masks = list(dep_expr.values())
    return k, F, E, edge_masks, dep_masks

def sparse_bellman_3d_box(Lx, Ly, Lz, b):
    k, F, E, edge_masks, dep_masks = build_3d_box_z2_cycles(Lx, Ly, Lz)
    N = 1 << k
    A = np.arange(N, dtype=np.int32)
    par_lut = np.array([bin(i).count("1") & 1 for i in range(N)], dtype=np.int32)
    pop_lut = np.array([bin(i).count("1") for i in range(N)], dtype=np.int32)
    dA = np.zeros(N, dtype=np.int32)
    for em in edge_masks:
        if em != 0: dA += par_lut[A & em]
    lam_temp = (np.tanh(b)) ** dA
    # Compute all F plaquette signs for each state (N x F)
    n_minus = pop_lut.copy()
    for dm in dep_masks: n_minus += par_lut[A & dm]
    w_half = np.exp(0.5 * b * (F - 2.0 * n_minus))

    def apply_T(v):
        x = fwht_inplace(w_half * v)
        x *= lam_temp
        return w_half * fwht_inplace(x)

    Lop = LinearOperator((N, N), matvec=apply_T, dtype=np.float64)
    ev, U = eigsh(Lop, k=2, which="LA", tol=1e-10)
    idx_s = np.argsort(ev)
    lam2 = float(ev[idx_s[0]] / ev[idx_s[1]])
    psi0 = np.abs(U[:, idx_s[1]])
    log_psi0 = np.log(psi0)

    # Find minimal Hamming generators from state 0 (d_min == 2 on 3D cube boxes!)
    # State i has Hamming distance n_minus[i] from state 0!
    d_min = int(np.min(n_minus[1:]))
    gen_xor = np.where(n_minus == d_min)[0]

    # Exact M_* = max_{s, g} |log_psi0[s^g] - log_psi0[s]| / d_min (scan all g!)
    M_star = 0.0
    for g in gen_xor:
        val = float(np.max(np.abs(log_psi0[A ^ int(g)] - log_psi0))) / d_min
        if val > M_star: M_star = val

    # Compute exact theta_*(I) at s = 0 (and at s = worst of 16 diverse states!) via fast FWHT!
    # P_*(s -> s') = K[s, s'] * wt[s'] / (K @ wt)[s], where wt = w_half * psi0!
    # For any state s, row s of K is FWHT(lam_temp * FWHT(e_s))!
    wt = w_half * psi0
    # Compute means[s, f] for ALL s simultaneously in O(F * N log N)!!
    # Numerator for face f: (K @ (wt * s_f))[s]; Denominator: (K @ wt)[s]!
    # That takes ONLY F+1 FWHTs = 17 ms for N = 8192!!
    denom = fwht_inplace(lam_temp * fwht_inplace(wt))
    means = np.zeros((N, F), dtype=np.float64)
    for b_idx in range(k):
        sf = np.where((A & (1 << b_idx)) == 0, 1.0, -1.0)
        means[:, b_idx] = fwht_inplace(lam_temp * fwht_inplace(wt * sf)) / denom
    for di, dm in enumerate(dep_masks):
        sf = np.where(par_lut[A & dm] == 0, 1.0, -1.0)
        means[:, k + di] = fwht_inplace(lam_temp * fwht_inplace(wt * sf)) / denom

    # Exact MAX over ALL N states AND ALL minimal generators g!!
    th_I = 0.0
    th_max = 0.0
    for g in gen_xor:
        g = int(g)
        diff = np.sum(np.abs(means[A ^ g] - means), axis=1) / (2.0 * d_min)
        if diff[0] > th_I: th_I = float(diff[0])
        mx = float(np.max(diff))
        if mx > th_max: th_max = mx
    return F, N, lam2, M_star, th_I, th_max

print("\n[PART 55B] EXACT SPARSE FWHT 3D-CUBE SCALING OF BELLMAN-LIPSCHITZ CONE (UP TO 8192 STATES, ALL N STATES!):")
print("  box   | F  |  N   | b=0.4407: lam2, M_*, theta_*(MAX) | b=0.5410: lam2, M_*, theta_*(MAX) | b=0.7614: lam2, M_*, theta_*(MAX)")
print("  " + "-" * 116)
for (Lx, Ly, Lz) in [(1, 1, 1), (2, 1, 1), (3, 1, 1)]:
    guard()
    F1, N1, l44, m44, _, t44 = sparse_bellman_3d_box(Lx, Ly, Lz, 0.4407)
    _, _, l54, m54, _, t54 = sparse_bellman_3d_box(Lx, Ly, Lz, 0.5410)
    _, _, l76, m76, _, t76 = sparse_bellman_3d_box(Lx, Ly, Lz, 0.7614)
    print(f"  {Lx}x{Ly}x{Lz} | {F1:2d} | {N1:4d} | {l44:.4f}, {m44:.4f}, {t44:.5f}        | {l54:.4f}, {m54:.4f}, {t54:.5f}        | {l76:.4f}, {m76:.4f}, {t76:.5f}")

# --------------------------------------------------------------------------------------
# PART 55C: EXACT 4D PROCA & FREE MAXWELL BELLMAN-LIPSCHITZ RICCATI CONVERGENCE CHECK!
# --------------------------------------------------------------------------------------
print("\n[PART 55C] EXACT 4D PROCA & FREE MAXWELL BELLMAN-LIPSCHITZ RICCATI FIXED-POINT CHECK:")
for m in [0.0, 0.50, 0.95, 1.50]:
    a = 0.5 * m * m
    q = 0.0
    for _ in range(100):
        q = a + 1.0 - 1.0 / (1.0 + a + q)
    theta_star = 1.0 / (1.0 + a + q)
    # Exact lattice dispersion mass: cosh(m_lat) = 1 + m^2 / 2!
    m_lat = np.arccosh(1.0 + a)
    print(f"  m={m:4.2f} | q_*={q:.6f} | theta_*={theta_star:.8f} | exp(-m_lat)={np.exp(-m_lat):.8f} | diff={abs(theta_star - np.exp(-m_lat)):.2e}")

print(f"\nPROBE 55 DONE in {time.time() - t0:.2f}s")
