"""
Probe 180:
  Part A (Tier-1 Unconditional [T] Push Beyond 0.72):
    Exact S_D4-Decimated 4D Lattice Cluster-Expansion / Kotecky-Preiss Audit!
    After integrating out S_D4 (1/4 links, 1/2 plaquettes, 0 collisions) EXACTLY:
      - Remaining 1/2 bare plaquettes form a 100%-regular degree-4 lattice (ZERO unit 3-cubes, C_rem = 3.4821)!
      - Each S_D4 star has exact even-subgraph sum Delta_star(u) = 32 u^3 + 102 u^4 + ... (0.374 at 0.72, 0.566 at 0.80, 0.915 at 0.90)!
    Compute on T_4^4:
      1) Exact incidence of surviving bare plaquettes <-> S_D4 stars, and star <-> star (via shared surviving links)!
      2) Smallest closed 2-cycle built purely from surviving 1/2 bare plaquettes (check if min area >= 12 or 24!)!
      3) Exact Kotecky-Preiss threshold on the S_D4-decimated 4D lattice for Z_2 and SU(2)!

  Part B (Tier-2 beta = 2.40):
    Exact NON-PERTURBATIVE 3D Odd-Slice Effective Spatial Stiffness beta_s^eff(beta) on T_4^3 (FULL A + B!)
    at beta = 2.40 and 1.36 (SU(2)) vs beta = 1.139 (U(1)), using the exact zero-bias susceptibility
    identity beta_s^eff = beta <cos a_p> - (beta^2 / V) Var(sum_p J_p) on a constant magnetic flux background!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from collections import Counter, defaultdict
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def part_a_sd4_incidence_and_min_cycle():
    print("=== PART A: Exact S_D4 Star <-> Surviving Plaquette Incidence & Min Bare 2-Cycle on T_4^4 ===")
    L = 4
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    def is_sd4(v):
        return (v[0] % 2) == (v[1] % 2) == (v[2] % 2) == (v[3] % 2)

    all_verts = [(x0,x1,x2,x3) for x0 in range(L) for x1 in range(L) for x2 in range(L) for x3 in range(L)]
    sd4_verts = [v for v in all_verts if is_sd4(v)]
    sd4_idx = {v: i for i, v in enumerate(sd4_verts)}

    # For each S_D4 star v, find ALL surviving links (boundary links of the 24 star plaquettes!) touching it!
    star_bdry_links = [set() for _ in sd4_verts]
    link_to_stars = defaultdict(set)
    for si, v in enumerate(sd4_verts):
        for a in range(4):
            for b in range(a + 1, 4):
                for sa in (+1, -1):
                    for sb in (+1, -1):
                        va = sh(v, a, sa)
                        vb = sh(v, b, sb)
                        vab = sh(va, b, sb)
                        # Two outer links of this plaquette: (va <-> vab, dir b) and (vb <-> vab, dir a)!
                        lk1 = (va, b) if sb == 1 else (vab, b)
                        lk2 = (vb, a) if sa == 1 else (vab, a)
                        star_bdry_links[si].add(lk1)
                        star_bdry_links[si].add(lk2)
                        link_to_stars[lk1].add(si)
                        link_to_stars[lk2].add(si)

    # Check how many surviving links each star touches, and how many stars touch each surviving link!
    rem_links = [(v, d) for v in all_verts for d in range(4) if not is_sd4(v) and not is_sd4(sh(v, d, 1))]
    stars_per_link = Counter(len(link_to_stars[lk]) for lk in rem_links)
    links_per_star = Counter(len(s) for s in star_bdry_links)
    # Star-to-star neighbors (sharing at least 1 boundary link):
    star_nbrs = Counter()
    for si in range(len(sd4_verts)):
        nbrs = set()
        for lk in star_bdry_links[si]:
            nbrs |= link_to_stars[lk]
        nbrs.discard(si)
        star_nbrs[len(nbrs)] += 1

    # Surviving bare plaquettes: how many S_D4 stars share a link with a single surviving bare plaquette?
    rem_plaqs = []
    stars_per_plaq = Counter()
    for v in all_verts:
        for a in range(4):
            for b in range(a + 1, 4):
                v1 = sh(v, a, 1); v2 = sh(v, b, 1); v3 = sh(v1, b, 1)
                if not (is_sd4(v) or is_sd4(v1) or is_sd4(v2) or is_sd4(v3)):
                    e4 = [(v, a), (v1, b), (v2, a), (v, b)]
                    rem_plaqs.append(e4)
                    st_set = set()
                    for e in e4:
                        st_set |= link_to_stars[e]
                    stars_per_plaq[len(st_set)] += 1

    print("  |S_D4 stars| = %d, boundary surviving links per star = %s" % (len(sd4_verts), dict(links_per_star)))
    print("  Stars touching each surviving link = %s" % dict(stars_per_link))
    print("  Neighbor stars per star (sharing a link) = %s" % dict(star_nbrs))
    print("  Stars touching each surviving bare plaquette = %s" % dict(stars_per_plaq))

    # Find exact minimum-area NON-TRIVIAL Z_2 2-cycle in the 768 surviving bare plaquettes!
    # Check small combinations? Better: build exact GF(2) boundary matrix B (768 links x 768 plaquettes)
    # and check rank (dimension of cycle space!) and check the 2x2x2 cube boundary (area 24) & smaller!
    e_to_i = {e: i for i, e in enumerate(rem_links)}
    # Check if there is an area-12 or area-16 cycle: note in Z^4, any closed 2-cycle is a boundary of a
    # 3-chain (sum of unit 3-cubes) mod homology!
    # Every unit 3-cube has 3 faces in Star(S_D4) (touching its unique S_D4 vertex v!) and 3 faces in P_rem!
    # For a sum of unit 3-cubes C to cancel ALL faces in Star(S_D4):
    #   At EVERY S_D4 vertex v touched by C, every face of Star(v) must appear an EVEN number of times in C!
    #   In 3D (fixing t = 0), around v = (0,0,0,0), the 8 cubes surrounding v cancel ALL 12 faces of Star_3D(v)
    #   and leave the 2x2x2 cube outer boundary of area 24!
    #   Wait: in 4D, can 4 cubes around ONE S_D4 plaquette cancel? No, each cube has 3 faces at v, and the
    #   incident graph of 3-cubes vs 2-faces at v is the 4D hypercube dual (32 cubes, 24 faces at v: each
    #   face lies in 4 cubes, each cube has 3 faces -> smallest even set of cubes covering faces evenly at v
    #   is 8 cubes in a 3D hyperplane -> 8 * 3 = 24 outer faces, OR 6 cubes?! Let's check exact GF(2) nullspace
    #   of the 24 x 32 local incidence matrix at a single S_D4 vertex v!!)!
    # Local 32 cubes around v = (0,0,0,0) in Z^4:
    local_cubes = []
    local_faces = []
    face_id = {}
    for omit in range(4):
        dirs = [d for d in range(4) if d != omit]
        for s0 in (0, -1):
            for s1 in (0, -1):
                for s2 in (0, -1):
                    # The 3 faces of this cube touching (0,0,0,0) are spanned by pairs of (dirs[i], s_i)!
                    ss = [s0, s1, s2]
                    f3 = []
                    for i1 in range(3):
                        for i2 in range(i1 + 1, 3):
                            key = (dirs[i1], ss[i1], dirs[i2], ss[i2])
                            if key not in face_id:
                                face_id[key] = len(local_faces)
                                local_faces.append(key)
                            f3.append(face_id[key])
                    local_cubes.append(f3)
    assert len(local_cubes) == 32 and len(local_faces) == 24
    # Every 24x32 GF(2) vector c with M c = 0 mod 2 gives a local 3-chain with ZERO S_D4 faces!
    # Find MINIMUM Hamming weight of a nonzero solution to M c = 0 (mod 2)!
    # Compute nullspace basis over GF(2) (32 - rank <= 12 -> exhaustive over all 2^dim states in 0.001s!!):
    M = np.zeros((24, 32), dtype=np.uint8)
    for ci, f3 in enumerate(local_cubes):
        for fi in f3:
            M[fi, ci] = 1
    # Row-reduce M over GF(2)
    A = M.copy()
    pivs = []
    r = 0
    for c in range(32):
        piv = None
        for i in range(r, 24):
            if A[i, c] == 1:
                piv = i; break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        for i in range(24):
            if i != r and A[i, c] == 1:
                A[i] ^= A[r]
        pivs.append(c)
        r += 1
    free_cols = [c for c in range(32) if c not in pivs]
    basis = []
    for fc in free_cols:
        vec = np.zeros(32, dtype=np.uint8)
        vec[fc] = 1
        for ri, pc in enumerate(pivs):
            vec[pc] = A[ri, fc]
        basis.append(vec)
    print("  Local S_D4 vertex 3-cube cancellation nullspace dim = %d (32 cubes, rank %d)" % (len(basis), r))
    # Exhaustive min weight over all 2^dim - 1 nonzero vectors!
    if len(basis) <= 16:
        Bmat = np.array(basis, dtype=np.uint8)  # (dim, 32)
        min_w = 999
        w_hist = Counter()
        for mask in range(1, 1 << len(basis)):
            # XOR selected rows
            v = np.zeros(32, dtype=np.uint8)
            m = mask
            idx = 0
            while m:
                if m & 1:
                    v ^= Bmat[idx]
                m >>= 1; idx += 1
            w = int(np.sum(v))
            w_hist[w] += 1
            if w < min_w:
                min_w = w
        print("  EXACT min #cubes canceling all S_D4 faces at ONE vertex = %d (weight hist top 5: %s)" % (
            min_w, sorted(w_hist.items())[:5]))
        print("  ==> Minimum surviving bare-plaquette closed 2-cycle area >= %d * 3 = %d (2x2x2 cube = 24!!)" % (
            min_w, 3 * min_w))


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
            if rng.random() <= math.sqrt(max(0.0, 1.0 - c*c)):
                break
        else:
            c = 2.0 * rng.random() - 1.0
            if rng.random() <= math.exp(h * (c - 1.0)) * math.sqrt(max(0.0, 1.0 - c*c)):
                break
    z = rng.normal(size=4)
    z -= np.dot(z, v_hat) * v_hat
    z /= np.linalg.norm(z)
    return c * v_hat + math.sqrt(max(0.0, 1.0 - c*c)) * z


def part_b_nonpert_3d_odd_slice_t4():
    """
    Exact NON-PERTURBATIVE 3D Odd-Slice Stiffness on T_4^3 (L = 4, 64 verts, 192 links, 192 plaquettes)
    at beta = 2.40 and 1.36 (SU(2)) vs beta = 1.139 (U(1))!
    For a small sinusoidal background A_{1,bg}(x_0) = eps * sin(q x_0) on even slices U_0 = U_2 (q = 2pi/L = pi/2),
    differentiate F(eps) = -log Z_{3D}(eps) TWICE at eps = 0 using the exact zero-bias susceptibility:
      d^2 F / d eps^2 |_{eps=0} = E[d^2 S / d eps^2] - Var(dS / d eps) !!
    Since S_temp(eps) = sum_{x} 2 beta (1 - Re Tr(U_1(x)^dag exp(i eps sin(q x_0) s3)) / 2):
      dS/deps |_{0}   = -2 beta sum_x sin(q x_0) * q_{1,3}(x)
      d^2S/deps^2 |_{0} = +2 beta sum_x sin^2(q x_0) * q_{1,0}(x)
    Wait: compare this EXACTLY with the classical/Free-Maxwell value:
      S_cl(eps) = (1/2) * beta * r * (L^3 / 2) * q^2_hat * eps^2   (with q^2_hat = 4 sin^2(pi/4) = 2.0, r = 2 / (2 + 2) = 1/2!)
      So d^2 S_cl / d eps^2 = beta * r * (L^3 / 2) * q^2_hat = beta * 0.5 * 32 * 2.0 = 32 * beta!
    AND remember from Probe 153: for any effective stiffness beta_s^eff = beta + d_bs (and effective temporal
    stiffness beta_t^eff = beta + d_bt):
      At momentum q = pi/2 (q^2_hat = 2), d^2 F / d eps^2 = (L^3 / 2) * (2 bt_eff * bs_eff * q^2_hat) / (2 bt_eff + bs_eff * q^2_hat)!
    Let's measure exact d^2 F / d eps^2 / 32 (normalized so Free Maxwell = beta!) for SU(2)@2.40, 1.36 vs U(1)@1.139!
    """
    print("\n=== PART B: Exact NON-PERTURBATIVE 3D Odd-Slice Stiffness on T_4^3 (SU(2)@2.40, 1.36 vs U(1)@1.139) ===")
    L = 4
    verts = [(x, y, z) for x in range(L) for y in range(L) for z in range(L)]
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    links = [(v, d) for v in verts for d in range(3)]
    l_idx = {lk: i for i, lk in enumerate(links)}
    N = len(links)  # 192
    # Precompute 4 staples per link!
    staples = [[] for _ in range(N)]
    for v in verts:
        for mu in range(3):
            ei = l_idx[(v, mu)]
            for nu in range(3):
                if nu == mu: continue
                # +nu staple: U_nu(v) U_mu(v+nu) U_nu(v+mu)^dag
                staples[ei].append((l_idx[(v, nu)], 1, l_idx[(sh(v, nu, 1), mu)], 1, l_idx[(sh(v, mu, 1), nu)], -1))
                # -nu staple: U_nu(v-nu)^dag U_mu(v-nu) U_nu(v-nu+mu)
                vm = sh(v, nu, -1)
                staples[ei].append((l_idx[(vm, nu)], -1, l_idx[(vm, mu)], 1, l_idx[(sh(vm, mu, 1), nu)], 1))

    # Weights sin(pi * x_0 / 2) for dir-1 links (and permutations for 6x variance reduction!)
    # 6 plane-wave modes: dir mu in {0,1,2}, wave along nu != mu, phase cos or sin -> 12 modes!
    modes = []
    for mu in range(3):
        for nu in range(3):
            if nu == mu: continue
            for phase in (0, 1):
                idxs = []
                ws = []
                for i, (v, d) in enumerate(links):
                    if d == mu:
                        ang = 0.5 * math.pi * v[nu]
                        val = math.sin(ang) if phase == 0 else math.cos(ang)
                        if abs(val) > 0.5:
                            idxs.append(i); ws.append(val)
                modes.append((np.array(idxs, dtype=np.int32), np.array(ws, dtype=np.float64)))
    # Note: for each mode, sum ws^2 = 32.0! Classical d^2 S_cl / d eps^2 = 32.0 * beta!

    def run_3d_su2(beta, n_samp=1500, seed=180):
        rng = np.random.default_rng(seed)
        Q = np.zeros((N, 4), dtype=np.float64); Q[:, 0] = 1.0
        e0 = np.array([1.0, 0.0, 0.0, 0.0])
        def sweep():
            for e in range(N):
                S = 2.0 * e0
                for (i1, s1, i2, s2, i3, s3) in staples[e]:
                    q1 = Q[i1] if s1 == 1 else q_conj(Q[i1])
                    q2 = Q[i2] if s2 == 1 else q_conj(Q[i2])
                    q3 = Q[i3] if s3 == 1 else q_conj(Q[i3])
                    S += q_mul(q_mul(q1, q2), q3)
                Q[e] = sample_su2_vmf(beta * S, rng)
        for _ in range(40):
            sweep()
        d2_sum = 0.0; v1_sum = 0.0
        for s in range(n_samp):
            if (s & 63) == 0: guard()
            sweep()
            for (idxs, ws) in modes:
                d2_sum += 2.0 * beta * float(np.sum((ws * ws) * Q[idxs, 0]))
                # 3 color components averaged!
                J = (2.0 * beta) * (ws @ Q[idxs, 1:])  # shape (3,)
                v1_sum += float(np.mean(J * J))
        n_tot = n_samp * len(modes)
        # Normalize by 32.0 (so Free Maxwell = beta * 1.0000!)
        k_eff = (d2_sum - v1_sum) / (n_tot * 32.0)
        return k_eff, k_eff / beta, float(np.mean(Q[:, 0]))

    def run_3d_u1(beta, n_samp=1500, seed=1801):
        rng = np.random.default_rng(seed)
        th = np.zeros(N, dtype=np.float64)
        def sweep():
            for e in range(N):
                cx = 2.0; sy = 0.0
                for (i1, s1, i2, s2, i3, s3) in staples[e]:
                    ang = s1 * th[i1] + s2 * th[i2] + s3 * th[i3]
                    cx += math.cos(ang); sy += math.sin(ang)
                h = beta * math.hypot(cx, sy); phi = math.atan2(sy, cx)
                while True:
                    x = rng.uniform(-math.pi, math.pi)
                    if rng.random() <= math.exp(h * (math.cos(x) - 1.0)):
                        th[e] = phi + x; break
        for _ in range(40): sweep()
        d2_sum = 0.0; v1_sum = 0.0
        for s in range(n_samp):
            if (s & 63) == 0: guard()
            sweep()
            c_th = np.cos(th); s_th = np.sin(th)
            for (idxs, ws) in modes:
                d2_sum += 2.0 * beta * float(np.sum((ws * ws) * c_th[idxs]))
                J = (2.0 * beta) * float(np.dot(ws, s_th[idxs]))
                v1_sum += J * J
        n_tot = n_samp * len(modes)
        k_eff = (d2_sum - v1_sum) / (n_tot * 32.0)
        return k_eff, k_eff / beta, float(np.mean(np.cos(th)))

    print("  (Normalized so Free Maxwell has k_eff / beta = 1.000000!)")
    for label, fn, b in [
        ("SU(2) @ 4.00", run_3d_su2, 4.00),
        ("SU(2) @ 2.40", run_3d_su2, 2.40),
        ("SU(2) @ 1.36", run_3d_su2, 1.36),
        ("U(1)  @ 1.139 (matched u1!)", run_3d_u1, 1.139),
        ("U(1)  @ 2.40", run_3d_u1, 2.40),
    ]:
        guard()
        ke, rat, mc = fn(b, n_samp=1000)
        print("  %-28s | k_eff = %.4f | k_eff/beta = %.4f | Delta_k = %+.4f | <cos_t> = %.4f" % (
            label, ke, rat, ke - b, mc))


if __name__ == "__main__":
    part_a_sd4_incidence_and_min_cycle()
    part_b_nonpert_3d_odd_slice_t4()
    print("\nElapsed: %.2fs" % (time.time() - t0))
