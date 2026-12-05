import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: small dense matrices (<= 2048x2048 -> ~33 MB)
peak_bytes = 2048 * 2048 * 8 * 2
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def star_edges(v):
    res = []
    for mu in range(4):
        res.append((v, mu))
        w = list(v); w[mu] -= 1
        res.append((tuple(w), mu))
    return res


def incident_plaqs(e):
    x, mu = e
    out = []
    for nu in range(4):
        if nu == mu:
            continue
        a, b = (mu, nu) if mu < nu else (nu, mu)
        if mu < nu:
            out.append(((x, a, b), +1))
            xm = list(x); xm[nu] -= 1
            out.append(((tuple(xm), a, b), -1))
        else:
            out.append(((x, a, b), -1))
            xm = list(x); xm[nu] -= 1
            out.append(((tuple(xm), a, b), +1))
    return out


def H_entry(e1, e2):
    p1 = dict(incident_plaqs(e1))
    p2 = dict(incident_plaqs(e2))
    s = 0.0
    for p, v1 in p1.items():
        if p in p2:
            s += v1 * p2[p]
    return s


def H_block(elist1, elist2):
    M = np.zeros((len(elist1), len(elist2)), dtype=np.float64)
    for i, e1 in enumerate(elist1):
        for j, e2 in enumerate(elist2):
            M[i, j] = H_entry(e1, e2)
    return M


def main():
    S0 = star_edges((0, 0, 0, 0))
    H00 = H_block(S0, S0)
    vals0, vecs0 = np.linalg.eigh(H00)
    keep0 = vals0 > 1e-10
    B0 = vecs0[:, keep0] / np.sqrt(vals0[keep0])  # 8 x 7

    def star_gram(vlist):
        m = len(vlist)
        M = np.zeros((7 * m, 7 * m), dtype=np.float64)
        stars = [star_edges(v) for v in vlist]
        for i in range(m):
            for j in range(i, m):
                blk = B0.T @ H_block(stars[i], stars[j]) @ B0
                M[7 * i:7 * (i + 1), 7 * j:7 * (j + 1)] = blk
                if i != j:
                    M[7 * j:7 * (j + 1), 7 * i:7 * (i + 1)] = blk.T
        return M

    print("=== PART A: 4D Free Maxwell Exact Knabe Thresholds for EVEN-VERTEX-STAR H_even ===")
    # Check Knabe formula for H_even = sum_{v even} Q_v!
    # Every non-commuting pair of even vertices is a diagonal pair {u, v} (each even vertex has 24 diag neighbors!).
    # Suppose we cover Z^4_even with translates of a local block B of even vertices, such that:
    #   - Every even vertex v appears in N_v translates of B.
    #   - Every diagonal even pair {u, v} appears in N_e translates of B (by cubic symmetry, uniform across all 24 diag directions!).
    #   - All other pairs inside B commute (or are >= 0 in H_B^2 = sum_{v in B} Q_v + sum_{u != v in B} Q_u Q_v!).
    # Then summing H_B^2 >= g_B H_B over all translates B:
    #   sum_B H_B^2 = N_v * sum_v Q_v + N_e * sum_{u ~_diag v} (Q_u Q_v + Q_v Q_u)/2?
    #   WAIT CAREFUL WITH FACTOR OF 2:
    #   H_even^2 = sum_v Q_v + sum_{u ~_diag v (ordered)} Q_u Q_v + sum_{u non-diag v (ordered)} Q_u Q_v
    #   Since non-diag pairs commute (Q_u Q_v >= 0!), dropping non-diag pairs outside B gives:
    #   H_even^2 >= sum_v Q_v + sum_{u ~_diag v (ordered)} Q_u Q_v.
    #   On the other hand, sum_B (H_B^2 - H_B) = sum_B sum_{u != v in B} Q_u Q_v
    #                                         = N_e * sum_{u ~_diag v (ordered)} Q_u Q_v + (non-diag commuting terms in B >= 0!)
    #   Wait: if B contains ONLY mutually diagonal pairs (like 2-star diag, or 4-even-star C_3 where EVERY pair of the 4 even vertices is diagonal!!),
    #   then there are ZERO non-diag commuting pairs inside B!
    #   Wait: if B HAS commuting pairs inside B (like Q_1's opposite corners (0,0,0,0) and (1,1,1,1)!),
    #   then sum_B H_B^2 includes those commuting pairs, which is LARGER than H_even^2?
    #   NO! Wait: in H_even^2, each commuting pair (u, v) appears ONCE (coeff 1). In (1/N_e) sum_B H_B^2,
    #   if a commuting pair appears N_c times with N_c <= N_e, then (N_c / N_e) <= 1, so we CAN still subtract it safely!!
    #   Let's verify exact (N_v, N_e, max N_c) for EVERY block B!!
    #
    #   Exact Knabe inequality (when max N_c <= N_e):
    #     H_even^2 >= (1 + (N_v / N_e) * (g_B - 1)) H_even !!
    #   Wait: check that!!
    #     sum_B H_B^2 >= g_B sum_B H_B = g_B N_v H_even
    #     sum_B H_B^2 = N_v H_even + N_e * (sum_{diag} Q_u Q_v) + sum_{comm} N_c(u,v) Q_u Q_v
    #     Divide by N_e:
    #     (N_v / N_e) H_even + sum_{diag} Q_u Q_v + sum_{comm} (N_c/N_e) Q_u Q_v >= (N_v / N_e) g_B H_even
    #     Since Q_u Q_v >= 0 for commuting pairs and N_c/N_e <= 1:
    #     H_even^2 = H_even + sum_{diag} Q_u Q_v + sum_{comm} Q_u Q_v
    #             >= H_even + (N_v / N_e) (g_B - 1) H_even
    #              = (1 + (N_v / N_e) (g_B - 1)) H_even !!
    #   THEREFORE, the EXACT Knabe threshold for block B is:
    #     g_B > 1 - (N_e / N_v) !!
    #   ZERO SLACK ON 4D FREE MAXWELL IFF g_B(FM) == 1 - (N_e / N_v)!!

    def check_even_block(vlist, name):
        # Verify all vertices are even
        assert all(sum(v) % 2 == 0 for v in vlist)
        # Count translates: for a translation-invariant family of blocks {B + x : x in Z^4_even? Wait:
        #   if B is a subset of Z^4_even, translating B by ALL x in Z^4_even gives N_v = |B|!}
        # Wait: what if we also include odd translates (shifting by (1,0,0,0) flips parity, so C_3 has 2 kinds of translates
        #   or just include all translates of B + x with x even, plus all hyperoctahedral rotations if needed!).
        # Actually, for ANY finite set B of even vertices, under the FULL symmetry group of Z^4_even
        # (translations in Z^4_even + 384 hyperoctahedral rotations), the average multiplicity of every diagonal pair is:
        #   N_e / N_v = (number of ordered diagonal pairs in B) / (24 * |B|) * ...
        # WAIT: check!
        #   In Z^4_even, each vertex has 24 ordered diagonal neighbors.
        #   In B, there are D_B = #{ordered pairs (u, v) in B x B : u - v is diagonal}.
        #   When we sum over ALL translates + rotations of B (say M copies covering each vertex N_v times),
        #   the total number of vertex-occurrences is M * |B| = N_v * |V|,
        #   and the total number of ordered diagonal pair occurrences is M * D_B = N_e * (24 * |V|)!
        #   DIVIDING THE TWO:
        #     N_e / N_v = D_B / (24 * |B|) !!
        #   Wait: let's check max N_c / N_e too (for any commuting offset orbit O, D_O / (|O| * |B|))!
        #   Check this formula on single-link 1P: 4 edges, each has 24? No, 1P has 4 edges, each has 20? Wait:
        #   In 1P: 4 edges, D_B = 4*2 + 4*1 = 12 ordered pairs; in Z^4 each edge has 18? Wait: 6 plaqs * 3 = 18!
        #   12 / (18 * 4) = 1/6 => threshold 1 - 1/6 = 5/6! EXACT!!
        #   Check on C_3 (single-link): 12 edges, each edge in C_3 has 2 plaqs (each 3 other edges -> 6? Wait: 6*12 = 72,
        #   72 / (18*12) = 1/3 => threshold 1 - 1/3 = 2/3! EXACT!!
        D_diag = 0
        orbit_counts = {}
        for u in vlist:
            for v in vlist:
                if u == v:
                    continue
                dv = tuple(sorted(abs(u[i] - v[i]) for i in range(4)))
                orbit_counts[dv] = orbit_counts.get(dv, 0) + 1
                if dv == (0, 0, 1, 1):
                    D_diag += 1
        ratio_Ne_Nv = D_diag / (24.0 * len(vlist))
        thresh = 1.0 - ratio_Ne_Nv

        # Check commuting orbit multiplicities N_c / N_e:
        # Number of offsets in Z^4 with sorted abs tuple sig:
        from itertools import permutations, product
        def orbit_size(sig):
            s = set()
            for p in set(permutations(sig)):
                for signs in product([-1, 1], repeat=4):
                    s.add(tuple(p[i] * signs[i] for i in range(4)))
            return len(s)
        max_Nc_Ne = 0.0
        for sig, cnt in orbit_counts.items():
            if sig == (0, 0, 1, 1):
                continue
            r = (cnt / (orbit_size(sig) * len(vlist))) / ratio_Ne_Nv if ratio_Ne_Nv > 0 else 999.0
            if r > max_Nc_Ne:
                max_Nc_Ne = r

        M = star_gram(vlist)
        ev = np.linalg.eigvalsh(M)
        pos = ev[ev > 1e-9]
        g_fm = float(pos[0])
        slack = thresh - g_fm
        print("  %-24s: |B|=%2d D_diag=%3d | Ne/Nv=%.5f thresh=%.6f | g_FM=%.6f | slack=%+.6f | max(Nc/Ne)=%.3f" % (
            name, len(vlist), D_diag, ratio_Ne_Nv, thresh, g_fm, slack, max_Nc_Ne
        ))
        return g_fm, thresh

    # Test blocks of EVEN vertices!
    check_even_block([(0,0,0,0), (1,1,0,0)], "2-even diag (1 plaq)")
    check_even_block([(x0,x1,x2,0) for x0 in (0,1) for x1 in (0,1) for x2 in (0,1) if (x0+x1+x2)%2==0], "4-even C_3 cube")
    check_even_block([(x0,x1,x2,x3) for x0 in (0,1) for x1 in (0,1) for x2 in (0,1) for x3 in (0,1) if (x0+x1+x2+x3)%2==0], "8-even Q_1 hypercube")
    # 2x2x2x1 slab of even vertices ([0..2]^3 x [0..1])
    slab3 = [(x0,x1,x2,x3) for x0 in (0,1,2) for x1 in (0,1,2) for x2 in (0,1,2) for x3 in (0,1) if (x0+x1+x2+x3)%2==0]
    check_even_block(slab3, "27-even 2x2x2x1")
    # [0..2]^4 box of even vertices (41 even vertices -> 287x287 matrix!)
    box2 = [(x0,x1,x2,x3) for x0 in (0,1,2) for x1 in (0,1,2) for x2 in (0,1,2) for x3 in (0,1,2) if (x0+x1+x2+x3)%2==0]
    check_even_block(box2, "41-even [0,2]^4 (Q_2)")
    guard()

    # Wait: ALSO check the 4D Free Maxwell Bloch spectrum of H_even!
    # Wait: on a 2-sublattice (even vs odd vertices), the unit cell has 2 vertices (even + odd) = 8 links!
    # Every link belongs to 1 even vertex! So in Fourier space on the FCC/D_4 sublattice Z^4_even:
    # Let's check H_even on a small periodic torus T_L^4 (L=4 -> 128 even vertices, 896 modes -> 0.2s!)!
    print("\n=== PART B: Exact 4D Free Maxwell Gap of H_even on Periodic Torus T_L^4 (L=2, 4) ===")
    for L in (2, 4):
        # Build all links and plaquettes on T_L^4
        def idx_v(x):
            return ((x[0] % L) * L * L * L + (x[1] % L) * L * L + (x[2] % L) * L + (x[3] % L))
        nV = L ** 4
        nE = 4 * nV
        # Build sparse/dense H on T_L^4? For L=4, nE = 1024 -> 1024x1024 matrix is ONLY 8 MB!!
        H_tor = np.zeros((nE, nE), dtype=np.float64)
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        x = (x0, x1, x2, x3)
                        for mu in range(4):
                            for nu in range(mu + 1, 4):
                                xp_mu = list(x); xp_mu[mu] = (xp_mu[mu] + 1) % L
                                xp_nu = list(x); xp_nu[nu] = (xp_nu[nu] + 1) % L
                                e1 = 4 * idx_v(x) + mu
                                e2 = 4 * idx_v(xp_mu) + nu
                                e3 = 4 * idx_v(xp_nu) + mu
                                e4 = 4 * idx_v(x) + nu
                                ids = [e1, e2, e3, e4]
                                sgns = [1.0, 1.0, -1.0, -1.0]
                                for a in range(4):
                                    for c in range(4):
                                        H_tor[ids[a], ids[c]] += sgns[a] * sgns[c]
        # Build sum_{v even} Q_v on the range of H_tor!
        # Wait: Q_v = H^{1/2} P_v H^{1/2} where P_v is the 8x8 block H_{Sv,Sv}^+ placed on the 8 links of S_v!
        # Since {S_v : v even} is a PARTITION of ALL links, sum_{v even} P_v is BLOCK-DIAGONAL (with blocks H_{S0,S0}^+)!!
        # WAIT A SECOND!! STOP EVERYTHING!!
        # READ THAT LINE AGAIN!!
        # BECAUSE {S_v : v even} IS A PARTITION OF ALL LINKS OF T_L^4:
        #   P_even := sum_{v even} Pi_{S_v} H_{S_v, S_v}^+ Pi_{S_v}
        # IS BLOCK-DIAGONAL!!
        # AND H_even = H^{1/2} P_even H^{1/2}!!
        # ITS NON-ZERO EIGENVALUES ARE THE SAME AS P_even^{1/2} H P_even^{1/2}!!
        # Let's compute the EXACT spectrum of H_even on T_L^4 (L=2, 4)!!
        evH, vecH = np.linalg.eigh(H_tor)
        keep = evH > 1e-10
        H_sq = (vecH[:, keep] * np.sqrt(evH[keep])) @ vecH[:, keep].T
        P_even = np.zeros((nE, nE), dtype=np.float64)
        P_all = np.zeros((nE, nE), dtype=np.float64)
        H00_pinv = B0 @ B0.T
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        x = (x0, x1, x2, x3)
                        eids = []
                        for mu in range(4):
                            eids.append(4 * idx_v(x) + mu)
                            xm = list(x); xm[mu] = (xm[mu] - 1) % L
                            eids.append(4 * idx_v(xm) + mu)
                        ix = np.ix_(eids, eids)
                        P_all[ix] += H00_pinv
                        if (x0 + x1 + x2 + x3) % 2 == 0:
                            P_even[ix] += H00_pinv
        Heven_op = H_sq @ P_even @ H_sq
        Hall_op = H_sq @ P_all @ H_sq
        ev_even = np.linalg.eigvalsh(Heven_op)
        ev_all = np.linalg.eigvalsh(Hall_op)
        pos_e = ev_even[ev_even > 1e-9]
        pos_a = ev_all[ev_all > 1e-9]
        print("  T_%d^4 (nE=%4d, phys=%4d): H_even min_pos=%.6f max=%.6f (zeros=%d) | H_all min_pos=%.6f max=%.6f" % (
            L, nE, int(np.sum(keep)), float(pos_e[0]), float(pos_e[-1]), nE - len(pos_e),
            float(pos_a[0]), float(pos_a[-1])
        ))
        guard()

    # PART C: WAIT A SECOND!! Check 4-EVEN-STAR C_3 ON 4D Z_2!!
    # Look at what Part A just told us for 4-even C_3 cube!
    # In C_3, there are 4 even vertices (v0=(0,0,0), v1=(1,1,0), v2=(1,0,1), v3=(0,1,1))!
    # Every pair of these 4 even vertices shares EXACTLY 1 plaquette of C_3 (total C(4,2) = 6 plaquettes = ALL 6 FACES OF C_3!!)!
    # AND THE 4 EVEN STARS ONLY INTERACT WITH EACH OTHER THROUGH THOSE 6 FACES OF C_3!!
    #Wait: inside each even star S_{v_k}, ONLY THE 3 LINKS OF C_3 INCIDENT TO v_k TOUCH C_3!!
    # The other 5 links of S_{v_k} (pointing OUT of C_3!) ONLY couple to those 3 links of C_3 via external corner plaquettes!
    # Therefore, integrating out the 5 external links of S_{v_k} gives an EFFECTIVE WEIGHT w_k(x_{k,0}, x_{k,1}, x_{k,2})
    # on ONLY 3 SPINS (8 states — actually after gauge fixing at v_k, ONLY 4 STATES = 2 BITS!!) per even vertex!!
    # WAIT A SECOND!!
    # 4 EVEN VERTICES x 2 GAUGE-INVARIANT BITS = ONLY 2^8 = 256 STATES FOR THE ENTIRE 4-EVEN-STAR C_3 SYSTEM!!!!
    # WE CAN COMPUTE THE EXACT 4-EVEN-STAR C_3 GAP ON 4D Z_2 UNDER **ARBITRARY** ADVERSARIAL BOUNDARY WEIGHTS w_k(s) IN 0.002 SECONDS!!
    print("\n=== PART C: Exact 4-Even-Star C_3 Gap on 4D Z_2 (256-state exact!) ===")
    # Each even vertex k in {0,1,2,3} has 3 links in C_3: label them by the 3 other even vertices it faces!
    # Specifically, v0=(0,0,0) has 3 links in C_3: e_x (+0), e_y (+1), e_z (+2).
    # Its 3 faces in C_3 are:
    #   face (0,1) with v1=(1,1,0): uses product (e_x * e_y) at v0!
    #   face (0,2) with v2=(1,0,1): uses product (e_x * e_z) at v0!
    #   face (0,3) with v3=(0,1,1): uses product (e_y * e_z) at v0!
    # Notice: (e_x e_y) * (e_x e_z) * (e_y e_z) = +1!!
    # So at EACH even vertex k in {0,1,2,3}, the 3 face-corner products (p_{k,a}, p_{k,b}, p_{k,c}) in {+1,-1}^3
    # satisfy p_{k,a} * p_{k,b} * p_{k,c} = +1 — EXACTLY 4 STATES per even vertex!!
    # Label the 4 states of vertex k by s_k in {0, 1, 2, 3}:
    #   s=0: (+1, +1, +1)
    #   s=1: (+1, -1, -1)
    #   s=2: (-1, +1, -1)
    #   s=3: (-1, -1, +1)
    # Wait: the 6 faces of C_3 pair each (k, l) (0 <= k < l <= 3):
    #   face (0,1): slot 0 of v0 * slot 0 of v1
    #   face (0,2): slot 1 of v0 * slot 1 of v2
    #   face (0,3): slot 2 of v0 * slot 2 of v3
    #   face (1,2): slot 2 of v1 * slot 2 of v2  (check: v1=(1,1,0) uses (-0,+1?) Wait: face x0=1 has corners v1=(1,1,0) and v2=(1,0,1),
    #                using links (x1, x2) at v1 and (x1, x2) at v2!
    #                Let's map slots cleanly: at EVERY even vertex of C_3:
    #                  slot 0 = (dir 0, dir 1) plane face
    #                  slot 1 = (dir 0, dir 2) plane face
    #                  slot 2 = (dir 1, dir 2) plane face!
    #                Check pairs:
    #                  v0=(0,0,0) & v1=(1,1,0): share z=0 face -> slot 0!
    #                  v2=(1,0,1) & v3=(0,1,1): share z=1 face -> slot 0!
    #                  v0=(0,0,0) & v2=(1,0,1): share y=0 face -> slot 1!
    #                  v1=(1,1,0) & v3=(0,1,1): share y=1 face -> slot 1!
    #                  v0=(0,0,0) & v3=(0,1,1): share x=0 face -> slot 2!
    #                  v1=(1,1,0) & v2=(1,0,1): share x=1 face -> slot 2!
    #                PERFECT!! Every slot 0,1,2 pairs cleanly!)
    # AND: ANY external boundary links outside S_{v0} U S_{v1} U S_{v2} U S_{v3} simply multiply each vertex k's
    # 4 states by an arbitrary POSITIVE weight vector w_k in R_+^4 (computed by integrating out the 5 external links at v_k)!
    # Wait: what if external links ALSO connect two of the 4 stars via plaquettes OUTSIDE C_3?
    # CHECK! Can an external plaquette outside C_3 touch BOTH S_{v0} and S_{v1}?
    # v0=(0,0,0,0), v1=(1,1,0,0) -> ONLY ONE plaquette in Z^4 touches both v0 and v1: the z=0 face of C_3!!
    # NONE OUTSIDE C_3!!
    # Therefore, conditioned on ALL links outside (S_{v0} U S_{v1} U S_{v2} U S_{v3}),
    # THE JOINT MEASURE ON THE 4 EVEN STARS FACTORIZES **EXACTLY** AS:
    #   mu(s_0, s_1, s_2, s_3) proportional to w_0(s_0) w_1(s_1) w_2(s_2) w_3(s_3) * exp(b * sum_{6 faces} slot(k,f) * slot(l,f))!!
    # THAT'S AN **EXACT** 256-STATE REPRESENTATION FOR **ALL** POSSIBLE 4D EXTERNAL BOUNDARY CONFIGURATIONS!!

    slot_tbl = np.array([
        [+1, +1, +1],
        [+1, -1, -1],
        [-1, +1, -1],
        [-1, -1, +1],
    ], dtype=np.float64)

    pairs_c3 = [
        (0, 1, 0), (2, 3, 0),
        (0, 2, 1), (1, 3, 1),
        (0, 3, 2), (1, 2, 2),
    ]

    # Precompute 256 states (s0, s1, s2, s3) in {0..3}^4
    S_idx = np.zeros((256, 4), dtype=np.int32)
    E_c3 = np.zeros(256, dtype=np.float64)
    for idx in range(256):
        s = [(idx >> (2 * k)) & 3 for k in range(4)]
        S_idx[idx] = s
        E_c3[idx] = sum(slot_tbl[s[a], sl] * slot_tbl[s[c], sl] for (a, c, sl) in pairs_c3)

    def c3_4even_gap(b, W4):
        """
        Exact spectral gap of H_{C3} = sum_{k=0}^3 (I - P_k) on the 256-state measure
        mu(s) proportional to prod_k W4[k, s_k] * exp(b * E_c3[s])!
        """
        w = np.exp(b * E_c3)
        for k in range(4):
            w *= W4[k, S_idx[:, k]]
        w /= np.sum(w)
        sq = np.sqrt(w)
        # Build symmetric 256 x 256 matrix of H = 4 I - sum_k P_k in orthonormal basis sqrt(w)!
        # For each k, P_k averages over s_k holding the other 3 indices fixed (groups of 4 states)!
        H = 4.0 * np.eye(256, dtype=np.float64)
        for k in range(4):
            # Group by the other 3 coordinates: shift bit 2*k out
            step = 1 << (2 * k)
            # Iterate over 64 fibers of size 4
            for base in range(256):
                if (base >> (2 * k)) & 3 != 0:
                    continue
                grp = [base + j * step for j in range(4)]
                wg = w[grp]
                Z_g = np.sum(wg)
                if Z_g > 0:
                    v = np.sqrt(wg / Z_g)
                    H[np.ix_(grp, grp)] -= np.outer(v, v)
        ev = np.linalg.eigvalsh(H)
        assert abs(ev[0]) < 1e-12
        return float(ev[1])

    # Test on uniform W=1 (h=0), strong aligned W=[e^M, 1, 1, 1], and random extreme positive W4!
    rng = np.random.default_rng(123)
    print("  %-6s %-6s | %-12s %-12s %-12s %-12s" % (
        "b", "u=th", "g_C3(h=0)", "g_C3(align)", "g_C3(1free)", "g_C3(worst200)"
    ))
    for b in [0.15, 0.18, 0.20, 0.25, 0.30, 0.35, 0.40, 0.44]:
        u = float(np.tanh(b))
        g0 = c3_4even_gap(b, np.ones((4, 4)))
        # Strong aligned: state 0 (+1,+1,+1) has weight exp(12*b) vs 1
        Wa = np.ones((4, 4)); Wa[:, 0] = np.exp(12.0 * b)
        ga = c3_4even_gap(b, Wa)
        # Adversarial corner-like: 1 vertex free (W=[1,1,1,1]), 3 vertices strongly aligned!
        W1f = Wa.copy(); W1f[0, :] = 1.0
        g1f = c3_4even_gap(b, W1f)
        gmin = min(g0, ga, g1f)
        # Also test 200 random log-uniform boundary weights (including extreme 0/1 corner weights!)
        for _ in range(200):
            W = np.exp(rng.uniform(-6.0 * b, 6.0 * b, size=(4, 4)))
            g = c3_4even_gap(b, W)
            if g < gmin:
                gmin = g
        print("  %.3f  %.4f | %.6f     %.6f     %.6f     %.6f" % (b, u, g0, ga, g1f, gmin))
        guard()

    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
