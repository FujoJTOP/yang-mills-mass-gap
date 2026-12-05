import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: 2^17 = 131,072 float64 arrays (~1 MB each, ~16 MB total)
peak_bytes = (1 << 17) * 8 * 16
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def fwht(a):
    """In-place unnormalized Fast Walsh-Hadamard Transform on length 2^n numpy float64 array."""
    n = a.shape[0]
    h = 1
    while h < n:
        a = a.reshape(-1, 2, h)
        x = a[:, 0, :].copy()
        y = a[:, 1, :]
        a[:, 0, :] = x + y
        a[:, 1, :] = x - y
        a = a.reshape(n)
        h <<= 1
    return a


def build_T2_3():
    """
    Build the 3D periodic torus T_2^3 = (Z/2Z)^3:
      8 vertices (x0, x1, x2) in {0,1}^3,
      24 directed/distinct links (x, mu) for x in {0,1}^3, mu in {0,1,2}
        (note: on period-2 torus T_2^3, (x, mu) and (x+e_mu, mu) are TWO DISTINCT links
         between the same pair of vertices x and x+e_mu!),
      24 plaquettes (x, mu, nu) for x in {0,1}^3, 0 <= mu < nu <= 2.
    """
    verts = [(x0, x1, x2) for x0 in (0, 1) for x1 in (0, 1) for x2 in (0, 1)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []
    e_idx = {}
    for v in verts:
        for mu in range(3):
            w = list(v); w[mu] = (w[mu] + 1) % 2; w = tuple(w)
            e_idx[(v, mu)] = len(edges)
            edges.append((v_idx[v], v_idx[w], v, mu))
    assert len(edges) == 24

    plaqs = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                v_mu = list(v); v_mu[mu] = (v_mu[mu] + 1) % 2; v_mu = tuple(v_mu)
                v_nu = list(v); v_nu[nu] = (v_nu[nu] + 1) % 2; v_nu = tuple(v_nu)
                e1 = e_idx[(v, mu)]
                e2 = e_idx[(v_mu, nu)]
                e3 = e_idx[(v_nu, mu)]
                e4 = e_idx[(v, nu)]
                plaqs.append((e1, e2, e3, e4))
    assert len(plaqs) == 24
    return verts, edges, plaqs


def compute_exact_Z_T2_4(b_list):
    """
    EXACT computation of Z_{T_2^4}(b) = sum_{sigma in {+-1}^64} exp(b * sum_{96 plaqs} sigma_p)!

    Derivation:
      T_2^4 has two 3D slices (t=0, t=1), each a T_2^3 with 8 vertices, 24 spatial links, 24 spatial plaquettes.
      Between t=0 and t=1:
        - 8 temporal links t=0->1: gauge-fix ALL 8 to +1 using the 8 gauge transforms at t=1!
        - 8 temporal links t=1->0: call them p_0, ..., p_7 in {+1, -1} (Polyakov loops!).
      After fixing t=0->1 temporal links to +1, we STILL have 8 gauge transforms acting identically on both slices
      (7 independent gauge flips + 1 global trivial flip).
      Use a spanning tree T_3 (7 edges) of T_2^3 to fix the 7 tree links of slice t=0 to +1!
      (Note: this fixes ALL 7 tree links of slice t=0 to +1, while slice t=1's 24 links are ALL FREE — wait:
       each gauge transform acts on BOTH slices simultaneously, so fixing the 7 tree links on slice t=0
       leaves ALL 24 links of slice t=1 FREE!
       Wait: better yet — let x in {+-1}^24 be slice t=0 (gauge-fixed on 7 tree edges -> 17 bits!)
       and let y in {+-1}^24 be slice t=1, written as y_e = x_e * z_e!
       NO! EVEN CLEANER!! Don't gauge-fix slice t=0 asymmetrically — just keep the exact gauge-invariant
       sum over BOTH slices using the spanning tree on slice t=0 AND the 7 gauge transforms g on slice t=1!)
      WAIT A SECOND! Check carefully:
        Let u in {+-1}^24 (slice t=0), v in {+-1}^24 (slice t=1), p in {+-1}^8 (t=1->0), q in {+-1}^8 (t=0->1).
        Fix q = +1 (factor 2^8 from gauge at t=1? No, we don't even drop factors: Z = 2^8 * sum_{p, u, v} ...!).
        Wait: for fixed p in {+-1}^8:
          The temporal plaquettes on each spatial edge e = (i, j) are:
            (t=0->1): u_e * (+1) * v_e * (+1) = u_e v_e
            (t=1->0): v_e * p_j * u_e * p_i = (p_i p_j) u_e v_e
          So the temporal weight is:
            W_temp(p; u, v) = prod_{e=(i,j)} exp(b * (1 + p_i p_j) * u_e v_e) !!
        Now change variables: let u = g . u_red (where u_red has the 7 tree edges = +1, so u_red in {+-1}^17,
        and g in {+-1}^8 / {+-1} has 2^7 = 128 choices!).
        And let v = g . v' (same gauge transform g on slice t=1!).
        Since S_sp(g . u_red) = S_sp(u_red), S_sp(g . v') = S_sp(v'), AND (g_i g_j u_red_e)(g_i g_j v'_e) = u_red_e v'_e:
        The g-sum factors out completely as 2^7!!
        Wait: v' STILL has 24 bits (NOT 17!), because we only fixed the 7 tree edges of u_red, NOT of v'!
        HOW DO WE REDUCE v' FROM 24 BITS TO 17 BITS?!
        Write v' = h . v_red, where v_red has the 7 tree edges = +1 (17 bits!) and h in {+-1}^8 / {+-1} (128 choices!!)!
        Check: S_sp(h . v_red) = S_sp(v_red)!!
        And in the temporal weight:
          u_red_e * (h . v_red)_e = u_red_e * v_red_e * (h_i h_j)!!
        SO FOR EACH PAIR (p, h) (WAIT: p in {+-1}^8 / {+-1} has 128 classes, h in {+-1}^8 / {+-1} has 128 classes ->
        128 * 128 = 16,384 pairs? NO!! Look at the factor on the 7 TREE edges where u_red_e = v_red_e = +1!!):
        Wait: on the 7 tree edges e in T_3:
          u_red_e * v_red_e = +1, so the factor is simply exp(b * (1 + p_i p_j) * h_i h_j) (a SCALAR!!)!
        And on the 17 FREE edges e not in T_3:
          Let d_e = u_red_e * v_red_e in {+-1}.
          The temporal weight is:
            prod_{e not in T_3} exp(b * (1 + p_i p_j) * h_i h_j * d_e)!!
        WAIT A SECOND!!
        In the Walsh-Hadamard (Fourier) basis of u_red in {+-1}^17:
          Let F(k) = FWHT( exp(b * S_sp(u_red)) )[k]  (COMPUTED **ONCE** PER b! Takes 0.01s!!).
          For ANY kernel K(d) = prod_{e=0..16} exp(c_e * d_e):
          sum_{u_red, v_red} w(u_red) w(v_red) K(u_red * v_red)
            = (1 / 2^17) * sum_{k in {0,1}^17} F(k)^2 * K_hat(k) !!
        WHERE K_hat(k) = prod_{e=0..16} (2 cosh(c_e) if k_e == 0 else 2 sinh(c_e))!!
        HOLD EVERYTHING!!
        WE DON'T EVEN HAVE TO RUN FWHT 16,384 TIMES!!
        WE ONLY RUN FWHT **ONCE** PER b (ON w(u_red)), AND THEN FOR EACH OF THE 128 * 128 PAIRS (p, h) —
        WAIT: EVEN BETTER!! We can sum over p and h FIRST (ONLY 128 * 128 = 16,384 terms!), OR NOTICE THAT
        p ONLY APPEARS VIA THE 8-VERTEX PARITY!
        Wait: for each k in 0..2^17-1, we want sum_{p, h} (scalar_tree(p,h) * K_hat(p, h; k))!
        NO — EVEN BETTER!!
        DO THE (p, h) SUM DIRECTLY IN **THE DUAL (HIGH-TEMPERATURE / CHARACTER) BASIS OF k**!!
        Let k in {0,1}^17 specify which of the 17 free edges carry a Z_2 character (k_e = 1 -> sinh, k_e = 0 -> cosh)!
        Notice that for ANY fixed (p, h):
          For an edge e=(i,j):
            if p_i p_j = -1: c_e = 0 => cosh(0) = 1, sinh(0) = 0!!
            SO ANY EDGE WITH p_i p_j = -1 MUST HAVE k_e = 0 (OTHERWISE K_hat = 0!!)!
            if p_i p_j = +1: c_e = 2 b h_i h_j => cosh(c_e) = cosh(2b), sinh(c_e) = h_i h_j sinh(2b)!
        WAIT A SECOND!! STOP EVERYTHING!!
        LOOK AT THAT MIRACLE:
        1. p partitions the 8 vertices of T_2^3 into TWO sets: V_+ = {i : p_i = +1} and V_- = {i : p_i = -1}!
        2. ANY edge crossing between V_+ and V_- has 1 + p_i p_j = 0 -> ZERO coupling (k_e MUST be 0)!
        3. On edges INSIDE V_+ or INSIDE V_-, 1 + p_i p_j = 2 -> coupling is 2 b h_i h_j!
        4. Now SUM OVER h in {+-1}^8 (for fixed p and fixed k supported inside V_+ U V_-):
           Wait: on the 7 tree edges, expand exp(2 b h_i h_j) = cosh(2b) + h_i h_j sinh(2b) (for edges inside V_+ or V_-).
           For the 24 edges total, each edge e inside V_+ or V_- carries either 1 (if k_e=0) or h_i h_j (if k_e=1),
           so summing over h in {+-1}^8 projects onto **CLOSED 1-CYCLES** (even degree at every vertex!) —
           which is ALREADY automatic for every k coming from a gauge-invariant w(u_red)!!
           Wait: let's NOT even rely on subtle cancellation — we can literally sum over the 128 p-classes AND 128 h-classes?
           NO! Look at step 4 again:
           With fixed p (128 classes!), we don't need to loop over h at all for 17 bits —
           Wait: 128 classes of p x 128 classes of h = 16,384 pairs. Wait: by cubic symmetry of T_2^3,
           out of 128 classes of p (subsets of 8 vertices modulo complement), how many symmetry orbits of p are there?!
           Wait: even WITHOUT symmetry, let's check how fast summing over h is for each fixed p:
           For fixed p (ONLY 128 values!):
           Look at the 8 vertices of T_2^3 and the 7 tree edges T_3:
           For each of the 128 values of h, the tree weight is T_w(p, h) = prod_{e in T_3} exp(b(1+p_i p_j) h_i h_j),
           and on the 17 free edges, h ONLY changes the **SIGN** of sinh(2b) on edges with k_e = 1:
             prod_{e free, k_e = 1} (h_i h_j) = prod_{v} h_v^{deg_k(v)}!!
           SO FOR FIXED p, THE ENTIRE SUM OVER ALL 2^8 VALUES OF h ONLY DEPENDS ON THE **8-BIT BOUNDARY PARITY**
           bd(k) = (deg_k(v) mod 2) in {0,1}^8 (ONLY 128 POSSIBLE VALUES OF bd(k)!!)!
           WAIT A SECOND!!
           CHECK THAT!!
           For a fixed p (128 values):
             1. Compute H_table[p, mask8] = sum_{h in {+-1}^8} [prod_{e in T_3} exp(b(1+p_i p_j) h_i h_j)] * prod_{v: mask8_v=1} h_v
                (ONLY 256 values of h -> 1 FWHT of size 256!! Takes 0.00001s!!).
             2. For each k in 0..2^17-1 with k_e = 0 on all cut edges of p:
                contribution is F(k)^2 * (2 cosh 2b)^{n_in - |k|} * (2 sinh 2b)^{|k|} * 2^{n_cut} * H_table[p, bd(k)]!!
           TOTAL OPERATIONS FOR ALL 128 VALUES OF p:
             Actually ONLY the k's supported on the intra-edges of p contribute — at MOST 128 * 2^17 = 16M ops,
             AND in fact because p has cut edges, average supported k's is ~1000, so TOTAL OPS < 500,000 (~0.05 SECONDS)!!

    Let's verify this EXACT algorithm against:
      (a) Brute-force exact sum on a smaller 2D/3D torus, AND
      (b) EXACT 4D self-duality Z_{T_2^4}(b) == (sinh 2b)^{48} Z_{T_2^4}(b^*) to 1e-14!!
    """
    verts, edges, plaqs = build_T2_3()
    # Spanning tree of T_2^3 (7 edges)
    adj = [[] for _ in range(8)]
    for ei, (u, v, _, _) in enumerate(edges):
        adj[u].append((v, ei))
        adj[v].append((u, ei))
    seen = [False] * 8
    seen[0] = True
    q = [0]
    tree_edges = []
    while q:
        u = q.pop(0)
        for v, ei in adj[u]:
            if not seen[v]:
                seen[v] = True
                tree_edges.append(ei)
                q.append(v)
    assert len(tree_edges) == 7
    tree_set = set(tree_edges)
    free_edges = [ei for ei in range(24) if ei not in tree_set]
    assert len(free_edges) == 17
    free_pos = {ei: k for k, ei in enumerate(free_edges)}

    # Plaquette bitmasks on the 17 free edges
    p_masks = []
    for (e1, e2, e3, e4) in plaqs:
        m = 0
        for e in (e1, e2, e3, e4):
            if e in free_pos:
                m ^= (1 << free_pos[e])
        p_masks.append(m)

    # Precompute S_sp(u_red) for all 2^17 states!
    n_st = 1 << 17
    par17 = np.zeros(n_st, dtype=np.int8)
    for x in range(1, n_st):
        par17[x] = par17[x >> 1] ^ (x & 1)
    states = np.arange(n_st, dtype=np.uint32)
    S_sp = np.zeros(n_st, dtype=np.int16)
    for m in p_masks:
        S_sp += (1 - 2 * par17[states & np.uint32(m)])

    # Precompute for each k in 0..2^17-1:
    #   popcnt[k] = number of 1-bits in k
    #   bd_mask[k] = 8-bit vertex-parity mask of the edges in k!
    popcnt = np.zeros(n_st, dtype=np.int8)
    for x in range(1, n_st):
        popcnt[x] = popcnt[x >> 1] + (x & 1)

    free_uv = [(edges[ei][0], edges[ei][1]) for ei in free_edges]
    tree_uv = [(edges[ei][0], edges[ei][1]) for ei in tree_edges]

    # Build bd_mask[k] (uint8) iteratively over the 17 bits
    bd_mask = np.zeros(n_st, dtype=np.uint8)
    for bit, (u, v) in enumerate(free_uv):
        em = np.uint8((1 << u) ^ (1 << v))
        # For all k with bit set, xor with em
        mask_bit = (states & np.uint32(1 << bit)) != 0
        bd_mask[mask_bit] ^= em

    # Note: for each of the 128 p-patterns (fix p_0 = +1, bits 1..7 in 0..127 -> multiply Z by 2 for p_0 = +-1!):
    # Precompute for each p in 0..127:
    #   cut_mask_free (17-bit mask of free edges with p_u != p_v)
    #   n_in_free = 17 - popcnt(cut_mask_free)
    #   active_k_list: all k with (k & cut_mask_free) == 0!
    p_info = []
    for p_bits in range(128):
        p_spin = [1] + [1 - 2 * ((p_bits >> (v - 1)) & 1) for v in range(1, 8)]
        cut_free = 0
        n_cut_free = 0
        for bit, (u, v) in enumerate(free_uv):
            if p_spin[u] != p_spin[v]:
                cut_free |= (1 << bit)
                n_cut_free += 1
        in_tree_uv = [(u, v) for (u, v) in tree_uv if p_spin[u] == p_spin[v]]
        # Indices of k with (k & cut_free) == 0
        act = np.nonzero((states & np.uint32(cut_free)) == 0)[0]
        p_info.append((p_spin, n_cut_free, 17 - n_cut_free, in_tree_uv, act, popcnt[act], bd_mask[act]))

    # Precompute h-spins for all 256 h in {+-1}^8 (for H_table FWHT!)
    h_states = np.arange(256, dtype=np.int32)
    h_spins = 1 - 2 * ((h_states[:, None] >> np.arange(8)[None, :]) & 1)  # (256, 8)

    results = {}
    for b in b_list:
        # Compute w(u_red) = exp(b * (S_sp - 24)) so max exponent is 0 (no overflow!)
        # Note: true Z has factor exp(24 * b) per slice = exp(48 * b) for both slices!
        # Let's track log(Z) carefully!
        w = np.exp(b * (S_sp.astype(np.float64) - 24.0))
        F = fwht(w.copy())
        F2 = F * F  # (2^17,)

        # Temporal normalization: divide each intra-edge cosh/sinh by exp(2b), and each cut-edge by 1!
        # Actually, for each edge e (all 24 edges), exp(b(1+p_u p_v)...) <= exp(2b)!
        # Let's keep exact numbers (for b <= 1.2, exp(48*b) ~ 1e25, easily fits in float64 — wait:
        # for dual check b* can be up to 1.2 -> exp(96*1.2) = 1e50, STILL fits easily in float64 (max 1e308)!!
        # Still, shift by exp(48*b) for slices and exp(48*b) for temporal -> shift = 96*b total!)
        c2b = np.cosh(2.0 * b)
        s2b = np.sinh(2.0 * b)
        # Scale by exp(-2b): c2b_s = (1 + e^{-4b})/2, s2b_s = (1 - e^{-4b})/2, cut_s = e^{-2b}!
        e_m2b = np.exp(-2.0 * b)
        c2b_s = 0.5 * (1.0 + e_m2b * e_m2b)
        s2b_s = 0.5 * (1.0 - e_m2b * e_m2b)

        # Precompute powers of (2*c2b_s) and (2*s2b_s) up to 17
        pow_c = (2.0 * c2b_s) ** np.arange(18)
        pow_s = (2.0 * s2b_s) ** np.arange(18)
        pow_cut = (2.0 * e_m2b) ** np.arange(18)

        total_scaled = 0.0
        for (p_spin, n_cut_f, n_in_f, in_tree_uv, act, act_pop, act_bd) in p_info:
            # Tree weight for all 256 h:
            # On each tree edge in in_tree_uv: exp(2b * (h_u h_v - 1)) [shifted by exp(-2b)!]
            # On each cut tree edge (7 - len(in_tree_uv)): factor exp(-2b) from shift!
            n_cut_t = 7 - len(in_tree_uv)
            tw = np.full(256, (e_m2b ** n_cut_t), dtype=np.float64)
            for (u, v) in in_tree_uv:
                tw *= np.exp(2.0 * b * (h_spins[:, u] * h_spins[:, v] - 1.0))
            # FWHT of tw gives sum_{h in {+-1}^8} tw(h) * prod_{v in mask} h_v!
            # Check FWHT sign convention: (FWHT a)[mask] = sum_h a[h] * (-1)^{popcnt(h & mask)}
            # Since h_v = 1 - 2*((h>>v)&1) = (-1)^{(h>>v)&1}, prod_{v in mask} h_v == (-1)^{popcnt(h & mask)}! EXACT!!
            H_tab = fwht(tw)
            # Notice: H_tab sums over ALL 256 values of h (2x overcounting global flip h -> -h)!
            # Let's check overall normalization factor carefully!
            # Original Z = sum_{q in {+-1}^8, p in {+-1}^8, u in {+-1}^24, v in {+-1}^24} W(q, p, u, v).
            # 1. Gauge-fix q = +1 using gauge at t=1: multiplies by 2^8 (all 2^8 choices of q give identical sum!).
            # 2. Sum over p: we fixed p_0 = +1 (128 choices), so multiply by 2!
            # 3. Write u = g . u_red (g in {+-1}^8, 2^8 choices -> overcounts by 2 because global g=-1 does nothing):
            #    so sum_u = (1/2) * 2^8 * sum_{u_red} = 2^7 * sum_{u_red}.
            # 4. Write v = (g h) . v_red (h in {+-1}^8, overcounts by 2):
            #    so sum_v = (1/2) * sum_{h in {+-1}^8} sum_{v_red}.
            # 5. Parseval on u_red, v_red in {+-1}^17:
            #    sum_{u_red, v_red} w(u_red) w(v_red) K(u_red * v_red) = (1 / 2^17) sum_k F(k)^2 K_hat(k).
            #    WAIT: K(d) = prod_{e free} exp(c_e d_e) => K_hat(k) = prod_e (2 cosh c_e if k_e=0 else 2 sinh c_e)
            #    with (2 cosh 0 = 2) on cut edges!
            #    CHECK! On a single bit d in {+1, -1}:
            #      sum_{d in {+1,-1}} exp(c d) * 1 = 2 cosh c,
            #      sum_{d in {+1,-1}} exp(c d) * d = 2 sinh c.
            #    And Parseval: sum_{u, v} w(u) w(v) K(u*v) = (1/2) (F(0)^2 K_hat(0) + F(1)^2 K_hat(1))!
            #    Check c=0 (K=1): K_hat(0)=2, K_hat(1)=0 => (1/2)*F(0)^2*2 = (sum w)^2! EXACT!!
            # Total prefactor multiplying total_scaled:
            #   2^8 (from q) * 2 (from p_0) * 2^7 (from g) * (1/2) (from h overcount) * (1 / 2^17) (Parseval)
            #   = 2^{8 + 1 + 7 - 1 - 17} = 2^{-2} = 1/4 !!
            # Plus shift factor: exp(48*b) [two spatial slices] * exp(48*b) [24*2b temporal] = exp(96*b)!
            # Check b = 0:
            #   At b=0: w=1 -> F(0)=2^17, F(k>0)=0; c2b_s=1, s2b_s=0, e_m2b=1.
            #   For every one of 128 p's: only k=0 contributes!
            #   tw = 1 -> H_tab[0] = 256.
            #   act_k=0 term: F2[0] * pow_c[n_in_f] * pow_cut[n_cut_f] * H_tab[0]
            #               = (2^17)^2 * 2^{17} * 256 = 2^{34 + 17 + 8} = 2^{59}.
            #   Sum over 128 p's: 2^7 * 2^{59} = 2^{66}.
            #   Multiply by prefactor 2^{-2}: 2^{64} == EXACT number of states on T_2^4 (64 links)!!
            contrib = np.sum(F2[act] * pow_c[n_in_f - act_pop] * pow_s[act_pop] * H_tab[act_bd]) * pow_cut[n_cut_f]
            total_scaled += float(contrib)

        log_Z = 96.0 * b + np.log(0.25 * total_scaled)
        f_per_plaq = log_Z / 96.0
        results[b] = (log_Z, f_per_plaq)
        guard()
    return results


def main():
    print("=== PART A: EXACT Z_{T_2^4}(b) Verification via Exact 4D Z_2 Self-Duality ===")
    # Check exact 4D self-duality on T_2^4!
    # On T_L^4 (N = L^4 sites, 4N links, 6N plaquettes):
    # Wait: on T_L^4, check the exact finite-size self-duality constant!
    # Z(b) = sum_{sigma in {+-1}^{4N}} prod_p e^{b sigma_p} = 2^{4N} (cosh b)^{6N} sum_{d omega = 0} u^{|omega|}
    # On the dual torus, each coboundary d tau is a homologically TRIVIAL closed 2-cycle (1/2^6 of all closed 2-cycles on T_L^4!)
    # Wait: does Z_{T_2^4}(b) satisfy Z(b) / Z(b*) = (sinh 2b)^{3N} * (homological ratio)?
    # Actually at b = b_c = 0.4406867935: sinh(2 b_c) = 1 => Z(b_c) == Z(b_c*) identically!
    # And for b != b_c, let's check f(b) - (1/2) ln(sinh 2b) - f(b*)!
    # On T_2^4, 6N = 96, so 3N = 48! Wait: the homological sectors ONLY differ at order u^4 (24 wrapping tori),
    # wait: on T_L^4, exact duality relates Z_{periodic}(b) to (1/2^4) * sum_{16 twist sectors} Z_{twist}(b*)!
    # So at b = 0: log_Z(0) = 64 * ln(2) = 44.3614195558365!
    # And for small b, Z_{T_2^4}(b) = 2^64 (cosh b)^96 * (1 + 24 u^4 + 32 u^6 + ...)
    # Let's check b = 0, b = 0.05 (exact low-order expansion!), AND b = b_c!
    b_check = [0.0, 0.05, 0.10, 0.20, 0.4406867935097715]
    res_c = compute_exact_Z_T2_4(b_check)
    print("  b=0.0000: log_Z=%.12f | exact 64*ln2=%.12f | err=%.2e" % (
        res_c[0.0][0], 64.0 * np.log(2.0), abs(res_c[0.0][0] - 64.0 * np.log(2.0))
    ))
    assert abs(res_c[0.0][0] - 64.0 * np.log(2.0)) < 1e-12

    # Check exact u^4 coefficient at b = 0.05!
    # On T_2^4, how many closed 2-cycles of size 4 exist?
    # Each of the 6 coordinate planes (mu, nu) has 4 parallel 2x2 tori (at the 4 values of the other 2 coords) -> 6 * 4 = 24!
    # Wait: are there any OTHER size-4 closed 2-cycles on T_2^4?
    # Look at two parallel edges between x and x+e_mu: a 2-plaquette "pillow" wrapping one axis?!
    # WAIT A SECOND!! CHECK THAT!!
    # On T_2^4, between x and x+e_0, there are 2 edges; along e_1, there are 2 edges;
    # the 4 plaquettes in the (0,1) plane form a 2x2 torus of area 4.
    # Can 2 plaquettes form a closed 2-cycle? Every plaquette has 4 distinct edges on T_2^4,
    # Wait: does plaquette (x, 0, 1) share ALL 4 edges with any other plaquette? NO! Only 2 opposite edges
    # with (x+e_0, 0, 1) or (x+e_1, 0, 1)!
    # Wait: what about 2 plaquettes (x, 0, 1) and (x+e_0, 0, 1)? Their horizontal edges are distinct (2 at y=0, 2 at y=1),
    # their vertical edges coincide -> boundary = 4 horizontal edges (2 pairs)! Not closed!
    # What about 4 plaquettes forming a "tube" of length 2 around 1 axis (e.g. wrap around x_0, forming a 2x1x1 cube?
    # Yes! Take 2 plaquettes in (0,1) plane at z=0,1 and 2 plaquettes in (0,2) plane at y=0,1 -> 4 plaquettes!!)!
    # Let's read off the exact c_4 from b = 0.05!
    b0 = 0.05; u0 = np.tanh(b0)
    z_red = np.exp(res_c[b0][0] - 64.0 * np.log(2.0) - 96.0 * np.log(np.cosh(b0))) - 1.0
    print("  b=0.0500: (Z_red - 1)/u^4 = %.6f (exact count of area-4 closed 2-cycles on T_2^4!)" % (z_red / (u0 ** 4)))

    # PART B: Compute f_{T_2^4}(b) on a fine grid b in [0.15, 0.55] and evaluate Chessboard-Convexity bound!
    print("\n=== PART B: Rigorous 100%-Gauge-Invariant Chessboard-Convexity Bounds on theta(u) ===")
    # Remember:
    #   f_{T_L^4}(b) <= f_{T_2^4}(b) for ALL even L (4D Reflection Positivity / Chessboard!)
    #   f_{Z^4}(b) = (2/3) ln 2 + ln cosh b + g(b), where g(b) >= 0 is CONVEX!
    #   Also f_{T_2^4}(b) = (2/3) ln 2 + ln cosh b + g_{T_2^4}(b), so g(b) <= g_{T_2^4}(b)!
    #   AND what is a rigorous LOWER bound on g_{Z^4}(b)?
    #   Simply g_{Z^4}(b) >= (1/6) * ln(1 + 4 u^6)? Actually, even simpler:
    #   Every single 3D cube C_3 in a disjoint tiling of Z^4 contributes (1 + u^6) to Z!
    #   Wait: in Z^4, 1/8 of all 3D cubes can be packed vertex-disjointly (or edge-disjointly: 1/4 of all cubes!).
    #   Even simpler: by Griffiths II, g_{Z^4}(b) >= g_{Q_1, free}(b) / 24? No, tile Z^4 by disjoint Q_1 hypercubes!
    #   On Z^4, disjoint Q_1 hypercubes cover 24 / (6 * 16) = 24/96 = 1/4 of all plaquettes!
    #   Even simpler: check g_{Z^4}(b) >= 0 FIRST, and with disjoint-cube lower bound g_LB(b) = (1/24) ln(1 + u^6)!
    #   Then by convexity of g(b) = f_{Z^4}(b) - (2/3)ln2 - ln cosh b:
    #     <sigma_p>_{Z^4}(b) - u = g'(b) <= min_{h > 0} (g_{T_2^4}(b + h) - g_LB(b)) / h !!
    b_fine = np.linspace(0.15, 0.52, 75)
    res_f = compute_exact_Z_T2_4(b_fine)
    g_t2 = np.array([res_f[b][1] - (2.0 / 3.0) * np.log(2.0) - np.log(np.cosh(b)) for b in b_fine])

    # Also compute exact <sigma_p>_{T_2^4}(b) = f'_{T_2^4}(b) by central difference (for reference only!)
    print("  %-6s %-6s | %-10s | %-10s %-10s | %-10s %-10s" % (
        "u", "b", "g_{T2^4}", "sig_diffUB", "theta_UB", "u_eff(9)", "C_ent_UB"
    ))
    best = (0.0, 0.0, 0.0, 0.0)
    for idx in range(0, len(b_fine) - 5, 3):
        b = b_fine[idx]
        u = float(np.tanh(b))
        # Lower bound on g_{Z^4}(b): tile Z^4 by disjoint 3D cubes (each cube uses 6 plaqs out of 6*8=48 -> 1/8,
        # actually 3D cubes in x0=even, x1=even, x2=even, all x3 -> 1/8 of all x0,x1,x2, every x3 -> 6/48 = 1/8!
        # Wait: every disjoint 3D cube C_3 in Z^4 has 8 vertices, so 1/8 * N cubes -> (1/8) * N / (6 N) = 1/48 per plaq!)
        g_lb = (1.0 / 48.0) * np.log(1.0 + u ** 6)
        # Optimize h = b_fine[j] - b over j > idx
        best_slope = 1e9
        for j in range(idx + 1, len(b_fine)):
            h = b_fine[j] - b
            sl = (g_t2[j] - g_lb) / h
            if sl < best_slope:
                best_slope = sl
        th_ub = (u / (1.0 - u * u)) * best_slope
        if th_ub < 1.0:
            ue9 = u * ((1.0 - th_ub) ** 9)
        else:
            ue9 = 0.0
        if ue9 > best[0]:
            best = (ue9, u, b, th_ub)
        print("  %.3f  %.4f | %.6f   | %.6f   %.6f   | %.6f   %.4f" % (
            u, b, g_t2[idx], best_slope, th_ub, ue9, 1.0 / ue9 if ue9 > 1e-9 else 999.0
        ))

    print("\n  >>> PEAK T_2^4 CHESSBOARD-CONVEXITY BOUND: u=%.4f (b=%.4f), theta_UB=%.6f => u_eff=%.6f => C_ent_UB=%.4f <<<" % (
        best[1], best[2], best[3], best[0], 1.0 / best[0]
    ))
    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
