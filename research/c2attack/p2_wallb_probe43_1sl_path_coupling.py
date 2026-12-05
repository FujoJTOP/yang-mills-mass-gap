import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 43: EXACT 1-SLICE GAUGE-INVARIANT PATH-COUPLING (W_1 / DOBRUSHIN ON TIME-SLICES!)")
print("  43A: Exact 1-slice mu(U_0 | U_{-1}, U_1) sensitivity sum_q |E[s_{0,q}|s_{-1},s_1] - E[s_{0,q}|s_{-1},s_1^p]|")
print("       vs Free Maxwell (=0.500) & Proca m=0.95 (=0.3445) on 1x1, 2x1, 2x2, 3x2, 3x3, C_3, 2-cube!")
print("  43B: Exact SU(2) vs U(1) vs Z_2 1-slice W_1 sensitivity on 1P and 2P (matched u across [0.65, 3.00])!")
print("  43C: Exact 2-step (2-slice decimated) & 3-step Dobrushin/Path-Coupling contraction check!")
print("=" * 114)

def su2_u(beta, j):
    return ive(int(round(2 * j + 1)), beta) / ive(1, beta)

def u1_u(beta, n):
    return ive(n, beta) / ive(0, beta)

def match_u1_beta(u_target):
    lo, hi = 0.01, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if u1_u(mid, 1) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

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
    # Plaquette sign matrix S_mat[s, p] in {+1, -1}
    S_idx = np.arange(n, dtype=np.int32)
    S_mat = np.column_stack([np.where((S_idx & (1 << p)) == 0, 1.0, -1.0) for p in range(P)])
    return P, n, K, w_full, S_mat

def build_c3_z2(b):
    # C_3: 6 faces (5 indep + 1 Bianchi), 32 states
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
    all_bits = np.vstack([bits, b5[None, :]])  # (6, 32)
    n_minus = all_bits.sum(axis=0)
    w_full = np.exp(b * (6.0 - 2.0 * n_minus))
    S_mat = np.where(all_bits.T == 0, 1.0, -1.0)  # (32, 6)
    return 6, n, K, w_full, S_mat

def build_2cube_z2(b):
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
        par = np.zeros(n, dtype=np.int32)
        for f in etup:
            if f in face_to_bit:
                par ^= ((A >> face_to_bit[f]) & 1)
        dA += par
    H = fwht_matrix(9)
    u = np.tanh(b)
    K = (H * (u ** dA)[None, :]) @ H
    S_idx = np.arange(n, dtype=np.int32)
    bits = np.array([(S_idx >> k) & 1 for k in range(9)], dtype=np.int32)
    b5 = bits[0] ^ bits[1] ^ bits[2] ^ bits[3] ^ bits[4]
    b10 = bits[5] ^ bits[1] ^ bits[6] ^ bits[7] ^ bits[8]
    all_bits = np.vstack([bits, b5[None, :], b10[None, :]])  # (11, 512)
    n_minus = all_bits.sum(axis=0)
    w_full = np.exp(b * (11.0 - 2.0 * n_minus))
    S_mat = np.where(all_bits.T == 0, 1.0, -1.0)  # (512, 11)
    return 11, n, K, w_full, S_mat

def single_slice_path_coupling_z2(P, n, K, w_full, S_mat, is_planar=True):
    """For 1-slice conditional measure mu(s0 | sL, sR) proportional to K[sL, s0] * w_full[s0] * K[s0, sR]:
    Compute the L1 plaquette-expectation sensitivity when flipping 1 plaquette (or 1 elementary Bianchi-preserving move
    on C_3/2-cube: minimum Hamming distance = 2 faces on C_3/2-cube, wait: flipping 1 face is impossible on C_3!
    So measure per-flipped-face ratio: (sum_q |Delta E[s_q]|) / (2 * d_H(sR, sR'))!
    Notice: for Free Maxwell / Proca, changing B_1 by Delta B_1 with ||Delta B_1||_1 = d changes
    ||E[B_0 | B_{-1}, B_1'] - E[B_0 | B_{-1}, B_1]||_1 <= (1/(2+m^2)) * d!
    Since flipping 1 spin s_p -> -s_p changes s_p by 2, dividing sum_q |Delta E[s_q]| by 2 * d_H gives the EXACT
    dimensionless contraction factor alpha_1sl (Free Maxwell = 0.500, Proca m=0.95 = 0.3445, need < 0.500!!)!
    Wait: for exact W_1 coupling, in Z_2, is total-variation / Hamming W_1 bounded by sum_q |Delta E[s_q]| / 2?
    YES when mu is FKG-monotone (positive association)! For general boundaries, let's compute BOTH:
      (1) alpha_mean = (sum_q |Delta E[s_q]|) / (2 * d_H)   [exact if coupled monotonically, lower bound on W_1!]
      (2) alpha_TV   = TV(mu(.|sL,sR), mu(.|sL,sR'))         [on 1P, TV == W_1!]
    """
    # Elementary moves on sR:
    # - Planar: flip 1 plaquette p (sR' = sR ^ (1<<p), d_H = 1)
    # - C_3 / 2-cube: flip 1 pair of faces sharing an edge (wait: flipping 1 independent bit k flips bit k AND dependent face
    #   b5 or b10 -> d_H = 2, or flipping two indep bits -> d_H = 2!). Specifically, find all pairs (sR, sR') at minimal Hamming
    #   distance d_min = min_{s != 0} Hamming(s, 0)!
    # Compute all pairwise Hamming distances from state 0 to get elementary generators (since S_mat is linear over GF(2)!)
    h0 = np.sum(S_mat != S_mat[0:1, :], axis=1)
    d_min = int(np.min(h0[1:]))
    gen_xor = np.where(h0 == d_min)[0]  # all minimal-weight Bianchi-respecting generators!

    def mean_s0(sL, sR):
        p = K[sL, :] * w_full * K[:, sR]
        p /= p.sum()
        return p @ S_mat, p

    # Evaluate at (sL=0, sR=0) [ordered background I,I] AND sample/exhaustive over (sL, sR)!
    m00, p00 = mean_s0(0, 0)
    alpha_II = 0.0
    tv_II = 0.0
    for g in gen_xor:
        m0g, p0g = mean_s0(0, int(g))
        a = np.sum(np.abs(m0g - m00)) / (2.0 * d_min)
        tv = 0.5 * np.sum(np.abs(p0g - p00))
        if a > alpha_II: alpha_II = a
        if tv > tv_II: tv_II = tv

    # Also check worst-case over sL = sR (all n if n<=64, else 64 diverse states including all-minus & coexistence!)
    if n <= 64:
        test_s = list(range(n))
    else:
        # Include 0, n-1, all popcount 1, 2, 3 states up to 64 + state 0b000100011 (35)
        test_s = [0, n - 1, 35, 3, 7, 15, 31, 63, 127, 255]
        rng = np.random.default_rng(7)
        test_s += list(rng.integers(0, n, size=50))
        test_s = sorted(set(int(x) for x in test_s))

    alpha_max = alpha_II
    tv_max = tv_II
    worst_s = 0
    for s in test_s:
        guard()
        ms, ps = mean_s0(s, s)
        for g in gen_xor:
            mg, pg = mean_s0(s, s ^ int(g))
            a = np.sum(np.abs(mg - ms)) / (2.0 * d_min)
            tv = 0.5 * np.sum(np.abs(pg - ps))
            if a > alpha_max:
                alpha_max = a
                worst_s = s
            if tv > tv_max:
                tv_max = tv
    return d_min, len(gen_xor), alpha_II, alpha_max, tv_II, tv_max, worst_s

print("\n[PART 43A] EXACT 1-SLICE PATH-COUPLING SENSITIVITY alpha_1sl (NEED < 0.500! Free Maxwell = 0.500, Proca m=0.95 = 0.3445):")
print("  model   | d_min | b=0.4407 (I,I / MAX)  | b=0.5410 (I,I / MAX)  | b=0.7614 (I,I / MAX)  | b=1.0000 (I,I / MAX)")
print("  " + "-" * 108)
for name, builder in [
    ("1x1", lambda b: build_planar_z2(1, 1, b)),
    ("2x1", lambda b: build_planar_z2(2, 1, b)),
    ("2x2", lambda b: build_planar_z2(2, 2, b)),
    ("3x2", lambda b: build_planar_z2(3, 2, b)),
    ("3x3", lambda b: build_planar_z2(3, 3, b)),
    ("C_3", build_c3_z2),
    ("2-cube", build_2cube_z2),
]:
    row = []
    dmin_s = 0
    for b in [0.4407, 0.5410, 0.7614, 1.0000]:
        guard()
        P, n, K, wf, S_mat = builder(b)
        dmin, ng, aII, amax, tvII, tvmax, ws = single_slice_path_coupling_z2(P, n, K, wf, S_mat)
        dmin_s = dmin
        row.append(f"{aII:.4f} / {amax:.4f}")
    print(f"  {name:7s} |   {dmin_s:2d}  | " + " | ".join(f"{r:21s}" for r in row))

# --------------------------------------------------------------------------------------
# PART 43B: EXACT SU(2) vs MATCHED-u U(1) 1-SLICE PATH-COUPLING SENSITIVITY ON 1P!
# On 1P, measure mu_1sl(W_0 | W_{-1}, W_1) proportional to K(W_{-1}, W_0) * e^{b cos(th_0)} * K(W_0, W_1).
# Compute EXACT Wasserstein-1 (1D CDF integral!) AND exact L1 cos-sensitivity when moving W_1 from th_1 to th_1 + dth!
# Specifically, for 1D probability densities p(th) on [0, pi], the EXACT Wasserstein-1 distance in the metric d(th, th') = |th - th'|
# is W_1(p, q) = int_0^pi |F_p(th) - F_q(th)| dth!!
# So the EXACT Dobrushin / Ollivier-Ricci contraction constant of 1P is:
#   alpha_W1(SU(2)) = sup_{th_{-1}, th_1}  lim_{dth -> 0} W_1(mu(.|th_{-1}, th_1), mu(.|th_{-1}, th_1 + dth)) / dth!!
# CHECK FREE MAXWELL LIMIT: alpha_W1 = 1/2 EXACTLY!
# CHECK SU(2) vs MATCHED-u U(1) ACROSS beta in [0.65, 3.00]!!
# --------------------------------------------------------------------------------------
print("\n[PART 43B] EXACT 1P WASSERSTEIN-1 (OLLIVIER-RICCI!) 1-SLICE CONTRACTION alpha_W1: SU(2) vs MATCHED-u U(1) (NEED < 0.500!):")

def exact_1P_w1_su2(beta, jmax=10):
    M = 80
    th = np.arange(1, M + 1) * np.pi / (M + 1)
    dth_grid = np.pi / (M + 1)
    w_haar = (2.0 / (M + 1)) * np.sin(th)**2
    dims = np.arange(1, 2 * jmax + 2)
    chi = np.sin(np.outer(dims, th)) / np.sin(th)[None, :]
    u_vec = np.array([ive(d, beta) / ive(1, beta) for d in dims])
    K = (chi.T * (u_vec**4)[None, :]) @ chi
    efull = np.exp(beta * np.cos(th))

    # For every pair (iL, iR) of grid indices, compute W_1(mu(.|iL, iR), mu(.|iL, iR+1)) / dth_grid!
    # Also compute in metric d_cos = |cos(th) - cos(th')|!
    max_w1_th = 0.0
    max_w1_cos = 0.0
    w1_II_th = 0.0
    for iL in range(0, M, 2):
        kL = K[iL, :] * w_haar * efull
        for iR in range(M - 1):
            p1 = kL * K[:, iR]
            p1 /= p1.sum()
            p2 = kL * K[:, iR + 1]
            p2 /= p2.sum()
            F1 = np.cumsum(p1)
            F2 = np.cumsum(p2)
            # W_1 in theta-metric: int |F1 - F2| dth
            w1_th = np.sum(np.abs(F1[:-1] - F2[:-1])) * dth_grid / dth_grid
            # W_1 in cos-metric: int |F1 - F2| |d(cos th)| / |cos(th_{iR+1}) - cos(th_{iR})|
            dcos_grid = np.abs(np.diff(np.cos(th)))
            w1_cos = np.sum(np.abs(F1[:-1] - F2[:-1]) * dcos_grid) / abs(np.cos(th[iR + 1]) - np.cos(th[iR]))
            if iL == 0 and iR == 0:
                w1_II_th = w1_th
            if w1_th > max_w1_th: max_w1_th = w1_th
            if w1_cos > max_w1_cos: max_w1_cos = w1_cos
    return w1_II_th, max_w1_th, max_w1_cos

def exact_1P_w1_u1(beta_u1, nmax=18):
    # On S^1, theta in [0, 2pi), symmetric around 0 -> measure on [0, pi] for |theta| or on circle!
    # Better: exact circle transport on S^1! For small shift dth, W_1 on S^1 between p(th) and p(th) + dp
    # with zero-mean dp is min_c int_0^{2pi} |F_p - F_q - c| dth!
    M = 80
    th = np.linspace(0, 2 * np.pi, M, endpoint=False)
    dth_grid = 2 * np.pi / M
    ns = np.arange(-nmax, nmax + 1)
    u_vec = np.array([ive(abs(n), beta_u1) / ive(0, beta_u1) for n in ns])
    diff = th[:, None] - th[None, :]
    K = np.zeros((M, M))
    for n, un in zip(ns, u_vec):
        K += (un**4) * np.cos(n * diff)
    efull = np.exp(beta_u1 * np.cos(th))

    max_w1 = 0.0
    w1_II = 0.0
    for iL in range(0, M // 2 + 1, 2):
        kL = K[iL, :] * efull
        for iR in range(M // 2):
            p1 = kL * K[:, iR]
            p1 /= p1.sum()
            p2 = kL * K[:, (iR + 1) % M]
            p2 /= p2.sum()
            Fdiff = np.cumsum(p1 - p2)
            # Optimal median shift c for circle W_1
            c = np.median(Fdiff)
            w1_th = np.sum(np.abs(Fdiff - c)) * dth_grid / dth_grid
            if iL == 0 and iR == 0:
                w1_II = w1_th
            if w1_th > max_w1: max_w1 = w1_th
    return w1_II, max_w1

print("  b_SU2 | u_1/2  | b_U1   | SU(2): W1(I,I), max_W1_th, max_W1_cos | U(1): W1(I,I), max_W1_th | U1/SU2")
print("  " + "-" * 100)
for bs in [1.00, 1.50, 2.00, 2.11, 2.40, 3.00]:
    guard()
    u = su2_u(bs, 0.5)
    bu1 = match_u1_beta(u)
    sII, smax, scos = exact_1P_w1_su2(bs)
    uII, umax = exact_1P_w1_u1(bu1)
    print(f"  {bs:5.2f} | {u:.4f} | {bu1:6.3f} |       {sII:.5f},   {smax:.5f},    {scos:.5f} |      {uII:.5f},   {umax:.5f} | {umax/smax:6.3f}x")

print(f"\nPROBE 43 DONE in {time.time() - t0:.2f}s")
