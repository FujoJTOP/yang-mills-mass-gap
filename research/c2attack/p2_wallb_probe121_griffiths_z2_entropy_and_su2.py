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

# Memory estimate: 2^17 states * 8 bytes * 6 arrays ~ 6.3 MB
peak_bytes = (1 << 17) * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def su2_u(beta, j):
    # u_j(beta) = I_{2j+1}(beta) / I_1(beta) for standard Wilson action S = (beta/2) Tr(U) = beta cos(theta)
    # Wait: check convention used throughout Wall B!
    # In Wall B (Probes 1..120): action per plaquette is (beta/2) * Tr_fund(U_p) = beta * cos(theta/2)
    # Wait: let's check both u_1(2.40) = I_2(2.40)/I_1(2.40)!
    # At beta=2.40: I_2(2.40)/I_1(2.40) = 0.493545... YES! (Matches summary: u_1(2.40) = 0.4935!)
    return float(iv(int(round(2 * j + 1)), beta) / iv(1, beta))


def build_complex(dims):
    """Build hypercubic grid [0..d0] x ... x [0..d3] (open/free box of vertices)."""
    verts = []
    v_idx = {}
    for x0 in range(dims[0] + 1):
        for x1 in range(dims[1] + 1):
            for x2 in range(dims[2] + 1):
                for x3 in range(dims[3] + 1):
                    v = (x0, x1, x2, x3)
                    v_idx[v] = len(verts)
                    verts.append(v)
    edges = []
    e_idx = {}
    for v in verts:
        for mu in range(4):
            w = list(v)
            w[mu] += 1
            wt = tuple(w)
            if wt in v_idx:
                e_idx[(v, mu)] = len(edges)
                edges.append((v_idx[v], v_idx[wt], v, mu))
    plaqs = []
    for v in verts:
        for mu in range(4):
            for nu in range(mu + 1, 4):
                w1 = list(v); w1[mu] += 1; w1 = tuple(w1)
                w2 = list(v); w2[nu] += 1; w2 = tuple(w2)
                w12 = list(v); w12[mu] += 1; w12[nu] += 1; w12 = tuple(w12)
                if w12 in v_idx:
                    e1 = e_idx[(v, mu)]
                    e2 = e_idx[(w1, nu)]
                    e3 = e_idx[(w2, mu)]
                    e4 = e_idx[(v, nu)]
                    plaqs.append((e1, e2, e3, e4, v, mu, nu))
    return verts, edges, plaqs


def spanning_tree_gauge(n_verts, edges):
    """BFS spanning tree -> returns list of non-tree edge indices."""
    adj = [[] for _ in range(n_verts)]
    for ei, (u, v, _, _) in enumerate(edges):
        adj[u].append((v, ei))
        adj[v].append((u, ei))
    seen = [False] * n_verts
    tree = set()
    queue = [0]
    seen[0] = True
    while queue:
        u = queue.pop(0)
        for v, ei in adj[u]:
            if not seen[v]:
                seen[v] = True
                tree.add(ei)
                queue.append(v)
    free_edges = [ei for ei in range(len(edges)) if ei not in tree]
    return tree, free_edges


def exact_free_box_plaq_exp(dims, b_list, center_only=False):
    """Exact <sigma_p> on free hypercubic box dims via spanning-tree gauge fixing."""
    verts, edges, plaqs = build_complex(dims)
    tree, free_edges = spanning_tree_gauge(len(verts), edges)
    n_free = len(free_edges)
    free_pos = {ei: k for k, ei in enumerate(free_edges)}
    # Build plaquette bitmasks over free edges
    masks = []
    for (e1, e2, e3, e4, v, mu, nu) in plaqs:
        m = 0
        for e in (e1, e2, e3, e4):
            if e in free_pos:
                m ^= (1 << free_pos[e])
        masks.append(m)
    # Count popcount parity on all 2^n_free states using chunked vectorized bitwise ops
    n_states = 1 << n_free
    assert n_states <= (1 << 20), f"Too many states: 2^{n_free}"
    # Precompute bit-parity table for 16 bits
    par16 = np.zeros(1 << 16, dtype=np.int8)
    for x in range(1, 1 << 16):
        par16[x] = par16[x >> 1] ^ (x & 1)

    def parity(arr):
        return (par16[arr & 0xFFFF] ^ par16[(arr >> 16) & 0xFFFF]).astype(np.int8)

    # Identify best (most interior) plaquette: highest number of neighbors sharing an edge
    e_deg = [0] * len(edges)
    for (e1, e2, e3, e4, *_rest) in plaqs:
        for e in (e1, e2, e3, e4):
            e_deg[e] += 1
    p_scores = [sum(e_deg[e] for e in p[:4]) for p in plaqs]
    best_p = int(np.argmax(p_scores))

    states = np.arange(n_states, dtype=np.uint32)
    # S_tot(state) = sum_p sigma_p(state), where sigma_p = 1 - 2*parity(state & mask_p)
    S_tot = np.zeros(n_states, dtype=np.int16)
    best_sig = None
    for idx, m in enumerate(masks):
        sig = 1 - 2 * parity(states & np.uint32(m))
        S_tot += sig
        if idx == best_p:
            best_sig = sig
    guard()

    # Aggregate by (S_tot, best_sig) histogram -> O(1) for all b!
    n_p = len(plaqs)
    # S_tot in [-n_p, n_p]
    hist_plus = np.bincount(S_tot[best_sig == 1] + n_p, minlength=2 * n_p + 1).astype(np.float64)
    hist_minus = np.bincount(S_tot[best_sig == -1] + n_p, minlength=2 * n_p + 1).astype(np.float64)
    s_vals = np.arange(-n_p, n_p + 1, dtype=np.float64)

    res = {}
    for b in b_list:
        w = np.exp(b * (s_vals - n_p))
        Zp = float(np.dot(hist_plus, w))
        Zm = float(np.dot(hist_minus, w))
        avg_sig_best = (Zp - Zm) / (Zp + Zm)
        avg_sig_mean = float(np.dot((hist_plus + hist_minus) * s_vals, w) / ((Zp + Zm) * n_p))
        res[b] = (avg_sig_best, avg_sig_mean)
    return len(verts), len(edges), len(plaqs), n_free, p_scores[best_p], res


def verify_griffiths_theorem_on_Q1():
    """
    PART A: Direct exact verification of the Griffiths-High-Temp Entropy Theorem on Q_1 = [0,1]^4!
    Enumerate ALL closed Z_2 2-cycles on Q_1 (24 plaquettes, 2^17 gauge configs -> 2^7 = 128 closed 2-cycles!! Wait:
    Wait: beta_2(Q_1) = P - E + V - 1 = 24 - 32 + 16 - 1 = 7!
    ONLY 2^7 = 128 closed 2-cycles on Q_1!!).
    """
    verts, edges, plaqs = build_complex((1, 1, 1, 1))
    # Build incidence matrix (edges x plaqs) over GF(2)
    nE, nP = len(edges), len(plaqs)
    B = np.zeros((nE, nP), dtype=np.int8)
    p_edges = []
    for pi, (e1, e2, e3, e4, *_r) in enumerate(plaqs):
        for e in (e1, e2, e3, e4):
            B[e, pi] = 1
        p_edges.append({e1, e2, e3, e4})
    # Find GF(2) kernel of B (closed 2-cycles) via Gaussian elimination
    M = B.copy()
    piv_cols = []
    row = 0
    for col in range(nP):
        piv = None
        for r in range(row, nE):
            if M[r, col] == 1:
                piv = r; break
        if piv is None:
            continue
        M[[row, piv]] = M[[piv, row]]
        for r in range(nE):
            if r != row and M[r, col] == 1:
                M[r] ^= M[row]
        piv_cols.append(col)
        row += 1
    free_cols = [c for c in range(nP) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        vec = np.zeros(nP, dtype=np.int8)
        vec[fc] = 1
        for r, pc in enumerate(piv_cols):
            if M[r, fc] == 1:
                vec[pc] = 1
        assert np.all((B @ vec) % 2 == 0)
        basis.append(vec)
    # Generate all 2^len(basis) closed 2-cycles
    cycles = []
    for mask in range(1 << len(basis)):
        v = np.zeros(nP, dtype=np.int8)
        for k in range(len(basis)):
            if (mask >> k) & 1:
                v ^= basis[k]
        cycles.append(v)

    # Edge-adjacency between plaquettes
    adj = [[] for _ in range(nP)]
    for i in range(nP):
        for j in range(i + 1, nP):
            if p_edges[i] & p_edges[j]:
                adj[i].append(j)
                adj[j].append(i)

    def is_edge_conn(v):
        pts = [i for i in range(nP) if v[i]]
        if not pts:
            return False
        pts_set = set(pts)
        seen = {pts[0]}
        q = [pts[0]]
        while q:
            x = q.pop()
            for y in adj[x]:
                if y in pts_set and y not in seen:
                    seen.add(y)
                    q.append(y)
        return len(seen) == len(pts_set)

    # Connected closed 2-cycles containing plaquette 0
    conn0 = []
    for v in cycles:
        if v[0] == 1 and is_edge_conn(v):
            S = [i for i in range(nP) if v[i]]
            Sbar = set(S)
            for i in S:
                for j in adj[i]:
                    Sbar.add(j)
            assert len(Sbar) <= 9 * len(S)
            conn0.append((len(S), len(Sbar)))

    print("=== PART A: Exact Verification of Griffiths-High-Temp Theorem on Q_1 (24 plaqs, %d closed 2-cycles) ===" % len(cycles))
    print("  Connected closed 2-cycles containing P_0: %d (sizes: %s)" % (
        len(conn0), dict(zip(*np.unique([s for s, _ in conn0], return_counts=True)))
    ))
    for u in [0.20, 0.30, 0.38, 0.45]:
        Z = sum(u ** int(v.sum()) for v in cycles)
        theta_exact = sum(u ** int(v.sum()) for v in cycles if v[0] == 1) / Z
        u_eff = u * ((1.0 - theta_exact) ** 9)
        lhs_sum = sum(u_eff ** s for s, _ in conn0)
        # Also verify exact formula theta = u/(1-u^2) * (<sigma_0> - u)
        b = np.arctanh(u)
        _, _, _, _, _, res = exact_free_box_plaq_exp((1, 1, 1, 1), [b])
        sig_exact = res[b][0]
        theta_from_sig = (u / (1.0 - u * u)) * (sig_exact - u)
        print("  u=%.2f: theta_exact=%.8f | theta_sig_err=%.2e | u_eff=%.5f | LHS_sum=%.8f <= theta=%.8f [%s]" % (
            u, theta_exact, abs(theta_exact - theta_from_sig), u_eff, lhs_sum, theta_exact,
            "PASS" if lhs_sum <= theta_exact + 1e-14 else "FAIL"
        ))


def main():
    verify_griffiths_theorem_on_Q1()
    guard()

    print("\n=== PART B: Rigorous L-Uniform Upper Bound on theta(u) via Exact 4D Z_2 Self-Duality + Free Box ===")
    # Test finite free boxes B* for lower bounding <sigma_p>(b*)!
    # Wait: by Griffiths II, <sigma_p>_{Z^4}(b*) >= <sigma_p>_{B*, free}(b*) for ANY finite box B*!
    # Check box sizes with n_free <= 19:
    # (1,1,1,0) = 3D cube C_3: V=8, E=12, P=6, n_free = 12 - 7 = 5
    # (2,1,1,0) = two 3D cubes: V=12, E=20, P=11, n_free = 20 - 11 = 9
    # (2,2,1,0) = 2x2x1 3D slab: V=18, E=33, P=20, n_free = 33 - 17 = 16
    # (1,1,1,1) = 4D hypercube Q_1: V=16, E=32, P=24, n_free = 32 - 15 = 17
    # Wait: what about a 4D "star of a single plaquette" or "two adjacent hypercubes"?
    # Let's check (1,1,1,1) Q_1 AND ALSO the exact 4D "3-cube + 4-cube" subcomplexes!
    u_grid = [0.20, 0.25, 0.30, 0.33, 0.35, 0.37, 0.39, 0.40, 0.41]
    b_star_grid = [-0.5 * np.log(u) for u in u_grid]

    boxes = [
        ("3D C_3 (1,1,1,0)", (1, 1, 1, 0)),
        ("3D 2x2x1 (2,2,1,0)", (2, 2, 1, 0)),
        ("4D Q_1 (1,1,1,1)", (1, 1, 1, 1)),
    ]
    box_results = {}
    for name, dims in boxes:
        nV, nE, nP, nF, deg_best, res = exact_free_box_plaq_exp(dims, b_star_grid)
        box_results[name] = res
        print("  Built %-20s: V=%d E=%d P=%d n_free=%d (2^%d=%d states) best_p_edge_deg_sum=%d" % (
            name, nV, nE, nP, nF, nF, 1 << nF, deg_best
        ))
        guard()

    # ALSO build a custom 4D "P_0 + all 4 adjacent 3D cubes + 2 hypercubes" or 4D "4-star of P_0" subcomplex!
    # Wait: in Z^4, how many 3D cubes contain a single plaquette P_0?
    # P_0 lies in the (0,1) plane: it is shared by 4 distinct 3D cubes (+2, -2, +3, -3)!
    # How many vertices/edges does the union of the 4 3D cubes sharing P_0 have?
    # Let's count:
    # P_0 has 4 vertices (x0 in {0,1}, x1 in {0,1}, x2=0, x3=0).
    # +2 cube adds 4 vertices (x2=+1), -2 adds 4 (x2=-1), +3 adds 4 (x3=+1), -3 adds 4 (x3=-1) => 20 vertices!
    # Edges: 4 on P_0 + 4*(4+4) = 36 edges!
    # n_free = 36 - 19 = 17 spins (EXACTLY 2^17 = 131,072 states — SAME size as Q_1!)
    # AND P_0 is incident to ALL 4 cubes (so every edge of P_0 has degree 5 in this complex, vs only 3 in Q_1!!)!
    # Wait: we can even add the 4 4D-corner plaquettes in the (2,3) plane? No, that needs 4*4=16 more vertices.
    # Let's test the 4-CUBE STAR OF P_0 (20 verts, 36 edges, 21 plaquettes, n_free = 17)!!
    def build_4cube_star_of_P0():
        vset = set()
        # Base square P_0 at x2=0, x3=0
        for x0 in (0, 1):
            for x1 in (0, 1):
                vset.add((x0, x1, 0, 0))
                vset.add((x0, x1, 1, 0))
                vset.add((x0, x1, -1, 0))
                vset.add((x0, x1, 0, 1))
                vset.add((x0, x1, 0, -1))
        verts = sorted(vset)
        v_idx = {v: i for i, v in enumerate(verts)}
        edges = []
        e_idx = {}
        for v in verts:
            for mu in range(4):
                w = list(v); w[mu] += 1; wt = tuple(w)
                if wt in v_idx:
                    e_idx[(v, mu)] = len(edges)
                    edges.append((v_idx[v], v_idx[wt], v, mu))
        plaqs = []
        for v in verts:
            for mu in range(4):
                for nu in range(mu + 1, 4):
                    w1 = list(v); w1[mu] += 1; w1 = tuple(w1)
                    w2 = list(v); w2[nu] += 1; w2 = tuple(w2)
                    w12 = list(v); w12[mu] += 1; w12[nu] += 1; w12 = tuple(w12)
                    if w1 in v_idx and w2 in v_idx and w12 in v_idx:
                        e1 = e_idx[(v, mu)]
                        e2 = e_idx[(w1, nu)]
                        e3 = e_idx[(w2, mu)]
                        e4 = e_idx[(v, nu)]
                        plaqs.append((e1, e2, e3, e4, v, mu, nu))
        return verts, edges, plaqs

    def exact_custom_complex(builder, name, b_list):
        verts, edges, plaqs = builder()
        tree, free_edges = spanning_tree_gauge(len(verts), edges)
        n_free = len(free_edges)
        free_pos = {ei: k for k, ei in enumerate(free_edges)}
        masks = []
        p0_idx = None
        for idx, (e1, e2, e3, e4, v, mu, nu) in enumerate(plaqs):
            m = 0
            for e in (e1, e2, e3, e4):
                if e in free_pos:
                    m ^= (1 << free_pos[e])
            masks.append(m)
            if v == (0, 0, 0, 0) and mu == 0 and nu == 1:
                p0_idx = idx
        assert p0_idx is not None
        n_states = 1 << n_free
        par16 = np.zeros(1 << 16, dtype=np.int8)
        for x in range(1, 1 << 16):
            par16[x] = par16[x >> 1] ^ (x & 1)
        def parity(arr):
            return (par16[arr & 0xFFFF] ^ par16[(arr >> 16) & 0xFFFF]).astype(np.int8)
        states = np.arange(n_states, dtype=np.uint32)
        S_tot = np.zeros(n_states, dtype=np.int16)
        p0_sig = None
        for idx, m in enumerate(masks):
            sig = 1 - 2 * parity(states & np.uint32(m))
            S_tot += sig
            if idx == p0_idx:
                p0_sig = sig
        guard()
        n_p = len(plaqs)
        hp = np.bincount(S_tot[p0_sig == 1] + n_p, minlength=2 * n_p + 1).astype(np.float64)
        hm = np.bincount(S_tot[p0_sig == -1] + n_p, minlength=2 * n_p + 1).astype(np.float64)
        sv = np.arange(-n_p, n_p + 1, dtype=np.float64)
        res = {}
        for b in b_list:
            w = np.exp(b * (sv - n_p))
            Zp = float(np.dot(hp, w)); Zm = float(np.dot(hm, w))
            res[b] = ((Zp - Zm) / (Zp + Zm), 0.0)
        e_deg = [0] * len(edges)
        for p in plaqs:
            for e in p[:4]:
                e_deg[e] += 1
        p0_deg = sum(e_deg[e] for e in plaqs[p0_idx][:4])
        print("  Built %-20s: V=%d E=%d P=%d n_free=%d (2^%d=%d states) P0_edge_deg_sum=%d (max 24 in Z^4!)" % (
            name, len(verts), len(edges), len(plaqs), n_free, n_free, n_states, p0_deg
        ))
        return res

    # Also build the 4D "6-cube full edge-star of P_0":
    # P_0 has 4 edges. In Z^4 each edge of P_0 has 5 OTHER plaquettes: 4 in the (+-2, +-3) cubes,
    # and 1 coplanar plaquette in the (0,1) plane!
    # Adding the 4 coplanar plaquettes adds 8 vertices (4*2) and 12 edges -> n_free increases by 4 -> 21 (too big? 2^21=2M, totally fine with chunking!).
    # First test 4-cube star (n_free=17) and 4-cube star + 2 coplanar plaqs (n_free=19, 524K states)!
    res_4star = exact_custom_complex(build_4cube_star_of_P0, "4D 4-cube star", b_star_grid)
    box_results["4D 4-cube star"] = res_4star

    # Wait: ALSO add 1 extra cube or coplanar plaquettes? Let's test 4-cube star + 1 coplanar + wait:
    # Each of the 4 cubes shares 2 edges with adjacent cubes? No, (+2) and (+3) share the whole P_0!
    # What if we take the 2-hypercube union (x0,x1,x2 in {0,1}, x3 in {-1,0,1})? V=24, E=52, n_free=29 (too big).
    # What about 4-cube star + 4 coplanar plaquettes? n_free = 17 + 4 = 21 -> 2^21 = 2,097,152 states (takes ~0.5s in chunks!).
    def build_full_edge_star_of_P0():
        vset = set()
        for x0 in (0, 1):
            for x1 in (0, 1):
                for (x2, x3) in [(0,0), (1,0), (-1,0), (0,1), (0,-1)]:
                    vset.add((x0, x1, x2, x3))
        # Add the 4 coplanar neighbor plaquettes of P_0 in (x0,x1) plane:
        for (x0, x1) in [(-1,0), (-1,1), (2,0), (2,1), (0,-1), (1,-1), (0,2), (1,2)]:
            vset.add((x0, x1, 0, 0))
        verts = sorted(vset)
        v_idx = {v: i for i, v in enumerate(verts)}
        edges = []
        e_idx = {}
        for v in verts:
            for mu in range(4):
                w = list(v); w[mu] += 1; wt = tuple(w)
                if wt in v_idx:
                    e_idx[(v, mu)] = len(edges)
                    edges.append((v_idx[v], v_idx[wt], v, mu))
        plaqs = []
        for v in verts:
            for mu in range(4):
                for nu in range(mu + 1, 4):
                    w1 = list(v); w1[mu] += 1; w1 = tuple(w1)
                    w2 = list(v); w2[nu] += 1; w2 = tuple(w2)
                    w12 = list(v); w12[mu] += 1; w12[nu] += 1; w12 = tuple(w12)
                    if w1 in v_idx and w2 in v_idx and w12 in v_idx:
                        plaqs.append((e_idx[(v, mu)], e_idx[(w1, nu)], e_idx[(w2, mu)], e_idx[(v, nu)], v, mu, nu))
        return verts, edges, plaqs

    # Wait: in build_full_edge_star_of_P0, each of the 4 coplanar plaquettes is ONLY attached along 1 edge (a flap!),
    # so in free BC a 1-edge flap doesn't increase <sigma_{P_0}> at all (it decouples completely in Z_2 gauge!).
    # What DOES increase <sigma_{P_0}> are CLOSED 3D cubes and 4D hypercubes containing P_0!
    # Wait: in 4D, how many 4D hypercubes contain P_0? 4 hypercubes: (+2,+3), (+2,-3), (-2,+3), (-2,-3)!
    # A single 4D hypercube Q_1 already has P_0 inside TWO 3D cubes (+2 and +3) AND the 6 cubes of Q_1!
    # What about Q_1 + the (-2) and (-3) 3D cubes?
    # Let's count vertices of Q_1 union (-2 cube) union (-3 cube):
    # Q_1 has 16 verts (x2,x3 in {0,1}), (-2 cube) adds 4 verts (x2=-1,x3=0), (-3 cube) adds 4 verts (x2=0,x3=-1) => 24 verts!
    # Wait: edges = 32 (Q_1) + 8 (-2) + 8 (-3) = 48 edges! n_free = 48 - 23 = 25 (too big for brute force, easy for transfer matrix!).
    # WAIT A SECOND! On Q_1 + (-2) + (-3), the (-2) cube and (-3) cube ONLY touch Q_1 along P_0 (1 plaquette, 3 free spins)!
    # So we can INTEGRATE OUT the (-2) cube and (-3) cube EXACTLY AS A 1-PLAQUETTE FACTOR ON P_0!!
    # OH!! EVEN BETTER!!
    # Look at the 4-cube star of P_0: ALL 4 cubes ONLY share P_0!!
    # So if we compute the exact 2-state conditional partition function of ONE 3D cube C_3 given sigma_{P_0} = +-1,
    # we can attach ANY number of cubes to P_0 in O(1) time!!
    # AND in 4D, the 4 cubes sharing P_0 are CONNECTED via the 4 hypercubes (+2,+3), (+2,-3), (-2,+3), (-2,-3)
    # around the "2x2 square of plaquettes in the (2,3) plane"!

    print("\n  Exact Dual Griffiths-II Bounds: theta_UB(u) = (1 - <sigma_{P0}>_{B*,free}(b*))/2")
    print("  and Resulting Griffiths-High-Temp Radius u_eff = u * (1 - theta_UB)^9  (C_ent_UB = 1/u_eff):")
    print("  %-6s %-7s | %-18s | %-18s | %-18s" % ("u", "b*", "Q_1 (nF=17)", "4-cube star(nF=17)", "Best u_eff (C_ent)"))
    best_u_eff = 0.0
    best_info = None
    for u, bs in zip(u_grid, b_star_grid):
        sig_q1 = box_results["4D Q_1 (1,1,1,1)"][bs][0]
        th_q1 = 0.5 * (1.0 - sig_q1)
        ue_q1 = u * ((1.0 - th_q1) ** 9)

        sig_4s = box_results["4D 4-cube star"][bs][0]
        th_4s = 0.5 * (1.0 - sig_4s)
        ue_4s = u * ((1.0 - th_4s) ** 9)

        ue = max(ue_q1, ue_4s)
        if ue > best_u_eff:
            best_u_eff = ue
            best_info = (u, bs, min(th_q1, th_4s), ue)
        print("  %.3f  %.4f  | th=%.4f ue=%.4f | th=%.4f ue=%.4f | ue=%.5f (C=%.3f)" % (
            u, bs, th_q1, ue_q1, th_4s, ue_4s, ue, 1.0 / ue
        ))

    print("\n  BEST from simple Q_1 / 4-cube star: u=%.3f (b*=%.4f), theta_UB=%.5f => u_eff=%.5f => C_ent_UB=%.4f" % (
        best_info[0], best_info[1], best_info[2], best_info[3], 1.0 / best_info[3]
    ))

    # PART C: What if we use the EXACT 4D Z_2 true bulk <sigma_p>(b*) (estimated by dual Peierls / 2x2x2x2)?
    #Wait: we can compute a MUCH TIGHTER RIGOROUS LOWER BOUND on <sigma_{P0}>_{Z^4}(b*) using
    # a 1-step Peierls / Reflection-Positivity / Larger Transfer-Matrix Free Box!
    # First, let's check what 4D pure SU(2) weights look like at beta = 0.60 .. 1.60!
    print("\n=== PART C: 4D Pure SU(2) Character Weights vs Griffiths-High-Temp Z_2 Radius ===")
    print("  %-6s | %-8s %-10s %-10s | %-10s %-10s | %-10s" % (
        "beta", "u_1/2", "2^(1/3)u12", "wH_(1/3)", "wI_(1/3)", "wH_d1", "wI_d1"
    ))
    for beta in [0.60, 0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.40, 1.60]:
        u12 = su2_u(beta, 0.5)
        wH_13 = sum(((2 * j + 1) ** (1.0 / 3.0)) * su2_u(beta, j) for j in [0.5, 1.5, 2.5, 3.5, 4.5])
        wI_13 = sum(((2 * j + 1) ** (1.0 / 3.0)) * su2_u(beta, j) for j in [1.0, 2.0, 3.0, 4.0, 5.0])
        wH_1 = sum((2 * j + 1) * su2_u(beta, j) for j in [0.5, 1.5, 2.5, 3.5, 4.5])
        wI_1 = sum((2 * j + 1) * su2_u(beta, j) for j in [1.0, 2.0, 3.0, 4.0, 5.0])
        print("  %.2f   | %.5f  %.5f    %.5f    | %.5f    %.5f    | %.5f" % (
            beta, u12, (2.0 ** (1.0 / 3.0)) * u12, wH_13, wI_13, wH_1, wI_1
        ))

    # PART D: Wait — check the 4D "2-hypercube" / "4-hypercube ring around P_0" by EXACT transfer matrix!
    # Look at the 4 hypercubes sharing P_0:
    # x0 in {0,1}, x1 in {0,1}, x2 in {-1,0,1}, x3 in {-1,0,1}.
    # That is 4 hypercubes arranged in a 2x2 grid in the (x2, x3) plane, ALL sharing the central plaquette P_0!
    # Wait: how many degrees of freedom are in ONE quadrant (one hypercube Q_1) GIVEN the 2 shared 3D cubes
    # on its two inner faces (x2=0 cube and x3=0 cube)?
    # Count: the 4-cube star of P_0 is the UNION of the 4 inner 3D cubes (+2, -2, +3, -3)!
    # Each of the 4 outer quadrants (+2,+3), (+2,-3), (-2,+3), (-2,-3) is a 4D hypercube Q_1 whose
    # TWO inner 3D cubes are in the 4-cube star, and whose ONLY new vertices are the 4 corner vertices
    # (x0, x1 in {0,1}, x2=+-1, x3=+-1)!
    # WAIT A SECOND!!
    # Look at ONE quadrant (+2,+3):
    # Its new vertices are 4 vertices: (0,0,1,1), (1,0,1,1), (0,1,1,1), (1,1,1,1).
    # Its new edges are:
    # - 4 edges inside the corner square (x2=1, x3=1)
    # - 4 edges connecting to (x2=1, x3=0)
    # - 4 edges connecting to (x2=0, x3=1)
    # Total 12 new edges, 4 new vertices -> after tree-gauge-fixing 4 of the connecting edges, ONLY 8 NEW SPINS!!
    # AND THE 4 QUADRANTS ARE CONDITIONALLY INDEPENDENT GIVEN THE 4-CUBE STAR (which has only 17 spins)!!
    # WAIT A MINUTE!!
    # 2^8 = 256 STATES PER QUADRANT!!
    # WE CAN COMPUTE THE **EXACT** PARTITION FUNCTION OF THE ENTIRE 4-HYPERCUBE (36 verts, 84 edges, 73 plaquettes,
    # 49 FREE SPINS = 2^49 = 5.6e14 STATES!!) IN 1 SECOND BY CONDITIONING ON THE 17-SPIN 4-CUBE STAR!!
    # OH!! MY!! GOD!! LET'S DO IT RIGHT NOW!!
    print("\n=== PART D: EXACT 2^49-STATE 4-HYPERCUBE CLUSTER AROUND P_0 (via Conditional Quadrant Factorization!) ===")
    # In the 4-cube star (x2,x3) in {(0,0),(1,0),(-1,0),(0,1),(0,-1)}:
    # Wait: the (+2,+3) quadrant ONLY depends on the (+2) cube and (+3) cube!
    # How many free spins are in the (+2) cube union (+3) cube?
    # Base P_0: 4 verts, 4 edges (3 tree, 1 free: say e_P0).
    # (+2) cube: +4 verts, +8 edges (4 tree, 4 free ->Wait: a cube has 12-7=5 free spins = 1 on P_0 + 4 new!).
    # (+3) cube: +4 verts, +8 edges (4 tree, 4 free -> 4 new!).
    # Total spins on (+2) U (+3) = 1 + 4 + 4 = 9 spins = ONLY 512 STATES!!
    # So for each of the 512 boundary states of (+2) U (+3), we sum over the 2^8 = 256 interior states of the quadrant!
    # Total work to compute the exact quadrant weight table W_quad(s_P0, s_+2, s_+3): 512 * 256 = 131,072 operations (0.01s!)!
    # Then on the 17-spin 4-cube star (s_P0: 1 bit, s_+2: 4 bits, s_-2: 4 bits, s_+3: 4 bits, s_-3: 4 bits):
    # WAIT A SECOND! Even BETTER!
    # Given s_P0 (1 bit!), the 4 cubes (+2), (+3), (-2), (-3) form a 4-CYCLE of 4-bit (16-state!) variables!!
    # s_+2 --(quadrant ++)-- s_+3 --(quadrant -+)-- s_-2 --(quadrant --)-- s_-3 --(quadrant +-)-- s_+2 !!
    # THAT'S A 16 x 16 MATRIX TRACE: Tr(M(s_P0)^4)!!!!
    # WE JUST REDUCED 2^49 = 562,949,953,421,312 STATES TO THE 4TH POWER OF A 16 x 16 MATRIX!!!!
    # LET'S VERIFY THIS AGAINST Q_1 (exact 2^17) FIRST, THEN COMPUTE THE 4-HYPERCUBE RING!!

    # Explicit coordinate-based construction for 1 quadrant Q_1 = {x0,x1,x2,x3 in {0,1}}:
    # Choose spanning tree on {x0,x1,x2,x3 in {0,1}}:
    # Root at (0,0,0,0).
    # Tree edges:
    # 1. Along x0=0->1 at (x1=0, x2=0, x3=0): 1 edge
    # 2. Along x1=0->1 at (x2=0, x3=0), for x0 in {0,1}: 2 edges
    #    => P_0 has 3 tree edges and 1 free edge: top edge (x0=0->1, x1=1, x2=0, x3=0) = bit s_P0!
    # 3. For any (x2, x3) != (0, 0), connect radially from (x2=0,x3=0) along x2 or x3:
    #    - For (+2) cube (x2=1, x3=0): 4 tree edges connecting (x0,x1,0,0)->(x0,x1,1,0)!
    #      Then the 4 edges INSIDE the square (x2=1, x3=0) are the 4 free spins s_a in {0..15}!
    #    - For (+3) cube (x2=0, x3=1): 4 tree edges connecting (x0,x1,0,0)->(x0,x1,0,1)!
    #      Then the 4 edges INSIDE the square (x2=0, x3=1) are the 4 free spins s_b in {0..15}!
    #    - For corner square (x2=1, x3=1): 4 tree edges connecting (x0,x1,1,0)->(x0,x1,1,1)!
    #      Then the remaining 8 free edges in the quadrant are:
    #      - 4 edges connecting (x0,x1,0,1)->(x0,x1,1,1) (4 bits)
    #      - 4 edges inside the square (x2=1, x3=1) (4 bits)
    # Total in Q_1: 1 + 4 + 4 + 8 = 17 free spins! EXACT!
    # Let's index every edge of Q_1 by its spin mask (over 1 + 4 + 4 + 8 = 17 bits, where
    # bit 0 = s_P0, bits 1..4 = s_a (+2 face), bits 5..8 = s_b (+3 face), bits 9..16 = s_q (quadrant interior)):
    verts_q, edges_q, plaqs_q = build_complex((1, 1, 1, 1))
    e_bit = {}
    # Tree edges get bit = -1 (sigma = +1):
    # P_0 edges (x2=0, x3=0):
    #   (0,0,0,0) mu=0 -> tree
    #   (0,0,0,0) mu=1 -> tree
    #   (1,0,0,0) mu=1 -> tree
    #   (0,1,0,0) mu=0 -> bit 0 (s_P0)
    # (+2) connectors (x2=0, x3=0, mu=2) -> tree (4 edges)
    # (+2) face (x2=1, x3=0, mu in {0,1}) -> bits 1,2,3,4
    # (+3) connectors (x2=0, x3=0, mu=3) -> tree (4 edges)
    # (+3) face (x2=0, x3=1, mu in {0,1}) -> bits 5,6,7,8
    # (1,1) connectors from (+2) (x2=1, x3=0, mu=3) -> tree (4 edges)
    # (1,1) connectors from (+3) (x2=0, x3=1, mu=2) -> bits 9,10,11,12
    # (1,1) face (x2=1, x3=1, mu in {0,1}) -> bits 13,14,15,16
    face_order = [((0,0), 0), ((1,0), 1), ((0,1), 0), ((0,0), 1)]
    vert_order = [(0,0), (1,0), (0,1), (1,1)]
    for ei, (u, v, x, mu) in enumerate(edges_q):
        x0, x1, x2, x3 = x
        if x2 == 0 and x3 == 0 and mu in (0, 1):
            e_bit[ei] = 0 if (x0 == 0 and x1 == 1 and mu == 0) else -1
        elif x2 == 0 and x3 == 0 and mu in (2, 3):
            e_bit[ei] = -1
        elif x2 == 1 and x3 == 0 and mu in (0, 1):
            e_bit[ei] = 1 + face_order.index(((x0, x1), mu))
        elif x2 == 0 and x3 == 1 and mu in (0, 1):
            e_bit[ei] = 5 + face_order.index(((x0, x1), mu))
        elif x2 == 1 and x3 == 0 and mu == 3:
            e_bit[ei] = -1
        elif x2 == 0 and x3 == 1 and mu == 2:
            e_bit[ei] = 9 + vert_order.index((x0, x1))
        elif x2 == 1 and x3 == 1 and mu in (0, 1):
            e_bit[ei] = 13 + face_order.index(((x0, x1), mu))
        else:
            raise ValueError(f"Unexpected edge {x}, {mu}")
    assert sum(1 for b in e_bit.values() if b == -1) == 15
    assert set(b for b in e_bit.values() if b >= 0) == set(range(17))

    # Classify the 24 plaquettes of Q_1 into:
    # - P_0 (1 plaq): in (x2=0, x3=0)
    # - C_a (5 plaqs): in (+2) cube (x3=0, not P_0)
    # - C_b (5 plaqs): in (+3) cube (x2=0, not P_0)
    # - Q_only (13 plaqs): touching (x2=1, x3=1)
    p_p0, p_ca, p_cb, p_qonly = [], [], [], []
    for (e1, e2, e3, e4, x, mu, nu) in plaqs_q:
        m = 0
        for e in (e1, e2, e3, e4):
            if e_bit[e] >= 0:
                m ^= (1 << e_bit[e])
        x0, x1, x2, x3 = x
        # Check which coordinates reach 1 in this plaquette
        max2 = x2 + (1 if (mu == 2 or nu == 2) else 0)
        max3 = x3 + (1 if (mu == 3 or nu == 3) else 0)
        if max2 == 0 and max3 == 0:
            p_p0.append(m)
        elif max3 == 0:
            p_ca.append(m)
        elif max2 == 0:
            p_cb.append(m)
        else:
            p_qonly.append(m)
    assert (len(p_p0), len(p_ca), len(p_cb), len(p_qonly)) == (1, 5, 5, 13)

    # Precompute bit-parity on 17 bits
    par17 = np.zeros(1 << 17, dtype=np.int8)
    for x in range(1, 1 << 17):
        par17[x] = par17[x >> 1] ^ (x & 1)

    # Compute exact S_ca(s0, sa) [2 x 16], S_cb(s0, sb) [2 x 16], and S_qonly(s0, sa, sb, sq) [2 x 16 x 16 x 256]
    # Note: S_ca only depends on bits 0..4; S_cb only on bit 0 and bits 5..8!
    S_ca = np.zeros((2, 16), dtype=np.int16)
    for s0 in range(2):
        for sa in range(16):
            st = s0 | (sa << 1)
            S_ca[s0, sa] = sum(1 - 2 * int(par17[st & m]) for m in p_ca)
    # Check symmetry S_ca == S_cb!
    S_cb = np.zeros((2, 16), dtype=np.int16)
    for s0 in range(2):
        for sb in range(16):
            st = s0 | (sb << 5)
            S_cb[s0, sb] = sum(1 - 2 * int(par17[st & m]) for m in p_cb)
    assert np.array_equal(S_ca, S_cb)

    # For Q_only (13 plaqs), compute exact histogram over sq in 0..255 for each (s0, sa, sb)
    # Total states = 2 * 16 * 16 * 256 = 131,072!
    states17 = np.arange(1 << 17, dtype=np.uint32)
    S_qo = np.zeros(1 << 17, dtype=np.int16)
    for m in p_qonly:
        S_qo += (1 - 2 * par17[states17 & np.uint32(m)])
    # Reshape to (sq=256, sb=16, sa=16, s0=2) because bit0=s0, bits1..4=sa, bits5..8=sb, bits9..16=sq!
    S_qo_4d = S_qo.reshape(256, 16, 16, 2)

    # First verify Q_1 exact match against box_results["4D Q_1 (1,1,1,1)"]!
    bs_test = b_star_grid[4]
    W_q = np.zeros((2, 16, 16), dtype=np.float64)
    for s0 in range(2):
        # sum over sq axis=0 -> shape (16_sb, 16_sa) -> transpose to (sa, sb)
        W_q[s0] = np.sum(np.exp(bs_test * S_qo_4d[:, :, :, s0]), axis=0).T
    Z_plus = np.exp(bs_test) * float(np.sum(np.exp(bs_test * S_ca[0])[:, None] * W_q[0] * np.exp(bs_test * S_ca[0])[None, :]))
    Z_minus = np.exp(-bs_test) * float(np.sum(np.exp(bs_test * S_ca[1])[:, None] * W_q[1] * np.exp(bs_test * S_ca[1])[None, :]))
    sig_check = (Z_plus - Z_minus) / (Z_plus + Z_minus)
    err_q1 = abs(sig_check - box_results["4D Q_1 (1,1,1,1)"][bs_test][0])
    print("  Q_1 factorization cross-check error: %.2e" % err_q1)
    assert err_q1 < 1e-13

    # Now compute the EXACT 4-HYPERCUBE RING AROUND P_0 (73 plaqs, 49 free spins = 2^49 states!!):
    # Given s0 in {0,1}:
    # Z_{4Q}(s0) = exp(b* * (1 - 2*s0)) * Tr( M(s0)^4 )
    # where M(s0)[sa, sb] = exp(0.5*b* * S_ca[s0, sa]) * W_q[s0, sa, sb] * exp(0.5*b* * S_ca[s0, sb])!
    # Check total plaquettes: 1 (P_0) + 4*5 (4 inner cubes) + 4*13 (4 quadrants) = 1 + 20 + 52 = 73!
    # Check symmetry: W_q[s0] must be symmetric in (sa, sb) — let's check!
    sym_err = np.max(np.abs(W_q[0] - W_q[0].T)) + np.max(np.abs(W_q[1] - W_q[1].T))
    print("  Quadrant matrix W_q symmetry error: %.2e" % sym_err)
    assert sym_err < 1e-11

    print("\n  EXACT 4-HYPERCUBE RING (73 plaqs, 2^49 states!) Dual Griffiths-II Bounds:")
    print("  %-6s %-7s | %-10s %-10s | %-10s %-10s" % ("u", "b*", "<sig>(b*)", "theta_UB", "u_eff", "C_ent_UB"))
    best4q = (0.0, 0.0, 0.0, 0.0)
    for u, bs in zip(u_grid, b_star_grid):
        W_q = np.zeros((2, 16, 16), dtype=np.float64)
        for s0 in range(2):
            W_q[s0] = np.sum(np.exp(bs * (S_qo_4d[:, :, :, s0] - 13.0)), axis=0).T
        Zp_tr = []
        for s0 in range(2):
            d_half = np.exp(0.5 * bs * (S_ca[s0] - 5.0))
            M = (d_half[:, None]) * W_q[s0] * (d_half[None, :])
            M2 = M @ M
            tr4 = float(np.sum(M2 * M2.T))  # Tr(M^4)
            Zp_tr.append(np.exp(bs * (1.0 - 2.0 * s0)) * tr4)
        sig4q = (Zp_tr[0] - Zp_tr[1]) / (Zp_tr[0] + Zp_tr[1])
        th4q = 0.5 * (1.0 - sig4q)
        ue4q = u * ((1.0 - th4q) ** 9)
        if ue4q > best4q[0]:
            best4q = (ue4q, u, bs, th4q)
        print("  %.3f  %.4f  | %.6f   %.6f   | %.6f   %.4f" % (u, bs, sig4q, th4q, ue4q, 1.0 / ue4q))

    print("\n  >>> PEAK 4-HYPERCUBE RING BOUND: u=%.3f (b*=%.4f), theta_UB=%.6f => u_eff=%.6f => C_ent_UB=%.4f <<<" % (
        best4q[1], best4q[2], best4q[3], best4q[0], 1.0 / best4q[0]
    ))
    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
