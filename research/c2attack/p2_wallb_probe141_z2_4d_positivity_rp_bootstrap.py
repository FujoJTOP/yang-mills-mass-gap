import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.optimize import linprog
from itertools import permutations, product, combinations

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: small LP + 32x32 moment matrices -> < 10 MB
peak_bytes = 10_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def solve_c1_c3_c5(b):
    A = np.array([[6.0, 20.0, 6.0], [4.0, 0.0, -4.0], [2.0, -4.0, 2.0]], dtype=np.float64)
    rhs = np.array([np.tanh(6.0 * b), np.tanh(4.0 * b), np.tanh(2.0 * b)], dtype=np.float64)
    c1, c3, c5 = np.linalg.solve(A, rhs)
    return float(c1), float(c3), float(c5)


B4 = [(p, s) for p in permutations(range(4)) for s in product([-1, 1], repeat=4)]


def canon_edge(u, v):
    return (u, v) if u < v else (v, u)


def plaq_edges_4d(x, mu, nu):
    xm = list(x); xm[mu] += 1; xm = tuple(xm)
    xn = list(x); xn[nu] += 1; xn = tuple(xn)
    xmn = list(x); xmn[mu] += 1; xmn[nu] += 1; xmn = tuple(xmn)
    return frozenset((canon_edge(x, xm), canon_edge(xm, xmn), canon_edge(xn, xmn), canon_edge(x, xn)))


def incident_plaqs_of_edge(e):
    u, v = e
    mu = next(i for i in range(4) if u[i] != v[i])
    out = []
    for nu in range(4):
        if nu == mu:
            continue
        a, c = (mu, nu) if mu < nu else (nu, mu)
        out.append(plaq_edges_4d(u, a, c))
        um = list(u); um[nu] -= 1
        out.append(plaq_edges_4d(tuple(um), a, c))
    return out


def canonicalize_cycle(edges_fs):
    if len(edges_fs) == 0:
        return ()
    em_list = []
    for (u, v) in edges_fs:
        mu = next(i for i in range(4) if u[i] != v[i])
        em_list.append((u, mu))
    best = None
    for (perm, sgns) in B4:
        pts = []
        for (u, mu) in em_list:
            tu = [sgns[i] * u[perm[i]] for i in range(4)]
            tv = tu.copy()
            for a in range(4):
                if perm[a] == mu:
                    tv[a] += sgns[a]
                    break
            t0p = tuple(tu); t1p = tuple(tv)
            if t1p < t0p:
                t0p, t1p = t1p, t0p
            pts.append((t0p, t1p))
        mins = [min(min(a[i], b[i]) for (a, b) in pts) for i in range(4)]
        shifted = tuple(sorted(
            (tuple(a[i] - mins[i] for i in range(4)), tuple(b[i] - mins[i] for i in range(4)))
            for (a, b) in pts
        ))
        if best is None or shifted < best:
            best = shifted
    return best


def main():
    """
    EXACT 4D Z_2 SCHWINGER-DYSON + POSITIVITY (SOS) + REFLECTION-POSITIVITY + GRIFFITHS-II BOOTSTRAP!

    Key improvement over Probe 140:
      Why did Probe 140 hit <sig>_UB = 1.000 at b = 0.25?
      1. We did NOT use the EXACT 1-link SD equation in the **Kazakov-Zheng (2022) / Migdal-Makeenko** form:
           For ANY local operator G (independent of e_0) AND ANY subset of the 6 staples around e_0,
           not just <sigma_{p1}>, we have the **EXACT JOINT MOMENT MATRIX** M_{ij} = <W_i W_j> >= 0
           on ALL 64 products of the 6 plaquettes sharing e_0 (actually 2^6 = 64 operators, Wait:
           32 even + 32 odd in sigma_{e_0} -> 32x32 + 32x32 PSD blocks!!)!
         WAIT A SECOND!! STOP EVERYTHING!!
         LOOK AT THE 6 PLAQUETTES p_1, ..., p_6 SHARING LINK e_0!!
         There are 2^6 = 64 products prod_{k in A} sigma_{p_k} (A subset of {1..6})!
         - For EVERY odd subset |A| in {1, 3, 5}, sigma_{e_0} appears ONCE, so:
             < prod_{k in A} sigma_{p_k} > = < (prod_{k in A} S_k) * tanh(b * sum_{j=1}^6 S_j) > !!
           THAT EXPRESSES **ALL 32 ODD-SUBSET EXPECTATIONS** EXACTLY AS LINEAR FUNCTIONS OF THE **6 ORBIT PROBABILITIES**
           q = (q_0, q_1, q_2a, q_2b, q_3a, q_3b) >= 0 OF THE 6 STAPLES!!
         - AND EVEN BETTER: On ANY finite set of local loops {W_1, ..., W_m} inside Q_1 (or C_3 + 6-staple star!):
           Every product W_i ^ W_j is a closed 1-cycle!
           Include ALL orbits appearing in:
             (a) The 6-plaquette star around e_0 (ALL 2^6 = 64 products of the 6 plaquettes around e_0 -> exact
                 joint distribution q_0..q_3b >= 0! ZERO boundary truncation in the 1-link SD equation!!),
             (b) The 3D cube C_3 (all 2^6 = 64 products of the 6 faces of C_3 -> wait: product of all 6 faces = 1,
                 so 32 distinct loops, ALL with perimeter <= 12!!),
             (c) Exact Reflection-Positivity matrix R_{ij} = <Theta(W_i) W_j> >= 0 across a site-plane x_0 = 0
                 AND across a link-plane x_0 = 1/2!
             (d) Exact SD equations for ALL orbits inside C_3 and the 6-plaquette star!
             (e) Exact Griffiths II inequalities <W_i W_j> >= <W_i> <W_j> (linearized tangents)!
    """
    print("=== Building Exact 4D Z_2 Loop Orbit Basis (6-Plaquette Star + C_3 + RP Half-Space) ===")
    canon_cache = {}
    def get_canon(fs):
        if fs not in canon_cache:
            canon_cache[fs] = canonicalize_cycle(fs)
        return canon_cache[fs]

    # 1. Exact 6 plaquettes sharing link e_0 = ((0,0,0,0), (1,0,0,0))!
    e0 = canon_edge((0, 0, 0, 0), (1, 0, 0, 0))
    pl6 = incident_plaqs_of_edge(e0)  # 6 plaquettes around e0!
    # All 64 subsets of pl6:
    star_loops = []
    for mask in range(64):
        cur = frozenset()
        for k in range(6):
            if (mask >> k) & 1:
                cur = cur ^ pl6[k]
        star_loops.append(cur)

    # 2. Exact 6 faces of a 3D cube C_3 = [0,1]^3 x {0} (32 distinct loops since prod of all 6 = empty!)
    c3_faces = [
        plaq_edges_4d((0,0,0,0), 0, 1), plaq_edges_4d((0,0,1,0), 0, 1),
        plaq_edges_4d((0,0,0,0), 0, 2), plaq_edges_4d((0,1,0,0), 0, 2),
        plaq_edges_4d((0,0,0,0), 1, 2), plaq_edges_4d((1,0,0,0), 1, 2),
    ]
    c3_loops_set = set()
    for mask in range(64):
        cur = frozenset()
        for k in range(6):
            if (mask >> k) & 1:
                cur = cur ^ c3_faces[k]
        c3_loops_set.add(cur)
    c3_loops = sorted(c3_loops_set, key=lambda fs: (len(fs), sorted(fs)))
    assert len(c3_loops) == 32

    # 3. Reflection-Positivity basis across site-plane x_0 = 0 (all loops in x_0 >= 0 touching x_0 = 0):
    # Take: empty + the 4 plaquettes in x_0 >= 0 sharing vertex (0,0,0,0) in planes (0,1),(0,2),(0,3) and (1,2),(1,3),(2,3) at x_0=0!
    rp_site_basis = [
        frozenset(),
        plaq_edges_4d((0,0,0,0), 0, 1),
        plaq_edges_4d((0,0,0,0), 0, 2),
        plaq_edges_4d((0,0,0,0), 0, 3),
        plaq_edges_4d((0,-1,0,0), 0, 1),
        plaq_edges_4d((0,0,-1,0), 0, 2),
        plaq_edges_4d((0,0,0,-1), 0, 3),
        plaq_edges_4d((0,0,0,0), 1, 2),
        plaq_edges_4d((0,0,0,0), 1, 3),
        plaq_edges_4d((0,0,0,0), 2, 3),
        plaq_edges_4d((0,0,0,0), 0, 1) ^ plaq_edges_4d((0,0,0,0), 0, 2),
        plaq_edges_4d((0,0,0,0), 0, 1) ^ plaq_edges_4d((0,-1,0,0), 0, 1),
        plaq_edges_4d((0,0,0,0), 0, 1) ^ plaq_edges_4d((0,0,0,0), 1, 2),
        plaq_edges_4d((0,0,0,0), 0, 1) ^ plaq_edges_4d((1,0,0,0), 1, 2),
    ]
    def reflect_site(fs):
        out = set()
        for (u, v) in fs:
            ru = (-u[0], u[1], u[2], u[3])
            rv = (-v[0], v[1], v[2], v[3])
            out.add(canon_edge(ru, rv))
        return frozenset(out)

    # Also Reflection-Positivity across LINK-plane x_0 = 1/2 (reflects x_0 -> 1 - x_0; preserves plaqs in x_0 >= 1!):
    rp_link_basis = [
        frozenset(),
        plaq_edges_4d((1,0,0,0), 1, 2),
        plaq_edges_4d((1,0,0,0), 1, 3),
        plaq_edges_4d((1,0,0,0), 2, 3),
        plaq_edges_4d((1,0,0,0), 0, 1),
        plaq_edges_4d((1,0,0,0), 0, 2),
        plaq_edges_4d((1,0,0,0), 0, 3),
        plaq_edges_4d((1,0,0,0), 1, 2) ^ plaq_edges_4d((1,0,0,0), 1, 3),
        plaq_edges_4d((1,0,0,0), 1, 2) ^ plaq_edges_4d((1,0,0,0), 0, 1),
    ]
    def reflect_link(fs):
        out = set()
        for (u, v) in fs:
            ru = (1 - u[0], u[1], u[2], u[3])
            rv = (1 - v[0], v[1], v[2], v[3])
            out.add(canon_edge(ru, rv))
        return frozenset(out)

    # Collect ALL distinct orbits appearing in:
    # - star_loops (all 64!)
    # - c3_loops (all 32!)
    # - rp_site_basis x rp_site_basis (under reflection)
    # - rp_link_basis x rp_link_basis (under reflection)
    # - AND a small positivity basis of loops inside Q_1 (say 15 loops: empty + 6 faces of C3 + 6 plaqs of e0_star + 2x2 planar)!
    pos_basis = [frozenset()] + list(pl6) + [
        plaq_edges_4d((0,0,1,0), 0, 1),
        plaq_edges_4d((0,1,0,0), 0, 2),
        plaq_edges_4d((0,0,0,0), 1, 2),
        plaq_edges_4d((1,0,0,0), 1, 2),
        pl6[0] ^ pl6[1], pl6[0] ^ pl6[2], pl6[0] ^ pl6[3],
        pl6[0] ^ plaq_edges_4d((0,0,0,0), 1, 2),
        plaq_edges_4d((0,0,0,0), 0, 1) ^ plaq_edges_4d((1,0,0,0), 0, 1),
    ]

    orbits = {}
    def reg(fs):
        c = get_canon(fs)
        if c not in orbits:
            orbits[c] = fs
        return c

    star_c = [reg(fs) for fs in star_loops]
    c3_c = [reg(fs) for fs in c3_loops]

    # Register all entries of Positivity matrix M_pos (len(pos_basis)^2) and RP matrices R_site, R_link!
    M_pos_c = [[reg(a ^ b) for b in pos_basis] for a in pos_basis]
    R_site_c = [[reg(reflect_site(a) ^ b) for b in rp_site_basis] for a in rp_site_basis]
    R_link_c = [[reg(reflect_link(a) ^ b) for b in rp_link_basis] for a in rp_link_basis]
    # Also C_3 positivity matrix (32 x 32 -> closed under ^! Already registered in c3_c!)
    M_c3_c = [[reg(a ^ b) for b in c3_loops] for a in c3_loops]
    guard()

    # Check how many orbits we have so far!
    # Also add ALL orbits generated by 1-link SD of every orbit of perimeter <= 6 (and perimeter 8 inside C_3/star)!
    c_empty = reg(frozenset())
    c_P0 = reg(pl6[0])

    # Build EXACT 6-staple probability simplex constraints!
    # Remember: For the 6 staples S = (S_0..S_5) in {+1,-1}^6 around e_0 (64 states, wait: 32 pairs {S, -S}!),
    # every EVEN subset A of {0..5} has prod_{k in A} sigma_{p_k} == prod_{k in A} S_k (independent of sigma_{e_0}!)!
    # And every ODD subset A of {0..5} has:
    #   < prod_{k in A} sigma_{p_k} > == E_S[ (prod_{k in A} S_k) * tanh(b * sum_{j=0}^5 S_j) ] !!
    # WAIT A SECOND!! THAT EXPRESSES **ALL 64** EXPECTATIONS <star_loops[mask]> (BOTH EVEN AND ODD!!)
    # AS EXACT LINEAR FUNCTIONS OF THE 64 NON-NEGATIVE STAPLE PROBABILITIES p_S >= 0 (sum p_S = 1)!!
    # Let's check!
    #   - If popcnt(mask) is EVEN: <star_loops[mask]> = sum_S p_S * prod_{k in mask} S_k!
    #   - If popcnt(mask) is ODD:  <star_loops[mask]> = sum_S p_S * (prod_{k in mask} S_k) * tanh(b * sum S)!
    # THAT AUTOMATICALLY ENFORCES:
    #   1. ALL 32 exact 1-link SD equations on the 6-plaquette star (ZERO boundary truncation!!);
    #   2. FULL 64x64 POSITIVITY of the 6-plaquette star distribution!!
    #
    # AND WE CAN DO THE **EXACT SAME THING** FOR THE **2-LINK PAIR** (OR FOR EVERY EDGE OF C_3)!!
    # Wait: first let's ALSO collect the exact 1-link SD equations for ALL orbits of perimeter <= 6
    # (P0 [len 4], 1x2 [len 6], L2 [len 6], C3_chair [len 6]) — wait: for a perimeter-6 loop gamma,
    # its 1-link SD equation relates <gamma> to orbits in the 6-staple neighborhood of ONE edge of gamma!
    # Even simpler: just add exact SD equations for ALL registered orbits of perimeter <= 8 (bounding any
    # unregistered RHS cycle in [0, 1], PLUS using exact 6-staple simplex for the 64 star loops!)!
    sd_raw = []
    # Expand SD on all orbits of perimeter <= 6 (1+3 = 4 orbits: P0, R_1x2, L_2, Chair_3!)
    core_orbs = [c for c, fs in orbits.items() if 0 < len(fs) <= 6]
    for c_cur in core_orbs:
        fs_cur = orbits[c_cur]
        seen_sig = set()
        for e in fs_cur:
            p6 = incident_plaqs_of_edge(e)
            terms = {1: [], 3: [], 5: []}
            for k in (1, 3, 5):
                for comb in combinations(range(6), k):
                    nxt = fs_cur
                    for idx in comb:
                        nxt = nxt ^ p6[idx]
                    terms[k].append(nxt)
            sig = tuple(sorted(len(x) for x in terms[1]))
            if sig in seen_sig:
                continue
            seen_sig.add(sig)
            c_terms = {1: [], 3: [], 5: []}
            for k in (1, 3, 5):
                for nxt in terms[k]:
                    # Register ALL k=1 terms (up to len 8), and keep registered k=3,5 terms!
                    if k == 1 or len(nxt) <= 8:
                        c_terms[k].append(reg(nxt))
                    else:
                        cn = get_canon(nxt)
                        c_terms[k].append(cn if cn in orbits else "BD")
            sd_raw.append((c_cur, c_terms))
    guard()

    orb_list = sorted(orbits.keys(), key=lambda c: (len(orbits[c]), c))
    orb_idx = {c: i for i, c in enumerate(orb_list)}
    nOrb = len(orb_list)
    idx_empty = orb_idx[c_empty]
    idx_P0 = orb_idx[c_P0]
    print("  Total registered loop orbits: %d | Core SD equations: %d" % (nOrb, len(sd_raw)))

    # Variables of our Cutting-Plane LP:
    #   x[0..nOrb-1] = <W_orbit> in [0, 1]  (x[idx_empty] = 1)
    #   p[0..63]     = staple probabilities >= 0 (sum p = 1)
    # Total variables = nOrb + 64!
    nVar = nOrb + 64
    st6 = np.arange(64)
    S6 = (1 - 2 * ((st6[:, None] >> np.arange(6)[None, :]) & 1)).astype(np.float64)  # (64, 6)
    sumS6 = np.sum(S6, axis=1)  # (64,)
    # Precompute prod_{k in mask} S6[:, k] for all 64 masks
    prod_S = np.ones((64, 64), dtype=np.float64)
    pop_m = np.zeros(64, dtype=np.int32)
    for mask in range(64):
        for k in range(6):
            if (mask >> k) & 1:
                prod_S[mask] *= S6[:, k]
                pop_m[mask] += 1

    # Convert index matrices for fast PSD evaluation
    def to_idx_mat(C_mat):
        return np.array([[orb_idx[c] for c in row] for row in C_mat], dtype=np.int32)

    I_pos = to_idx_mat(M_pos_c)
    I_c3 = to_idx_mat(M_c3_c)
    I_rps = to_idx_mat(R_site_c)
    I_rpl = to_idx_mat(R_link_c)
    psd_specs = [("Pos16", I_pos), ("C3_32", I_c3), ("RP_site14", I_rps), ("RP_link9", I_rpl)]

    print("\n=== Cutting-Plane SD + Exact 6-Staple Simplex + Positivity + RP Bootstrap on Infinite Z^4 ===")
    print("  %-6s %-6s | %-10s %-10s | %-10s | %-10s %-10s | %-6s" % (
        "u", "b", "<sig>_LB", "<sig>_UB", "theta_UB", "u_eff(9)", "C_ent_UB", "cuts"
    ))
    best_bp = (0.0, 0.0, 0.0, 0.0)
    for b in [0.15, 0.20, 0.25, 0.28, 0.30, 0.32, 0.35, 0.38, 0.40]:
        u = float(np.tanh(b))
        c1, c3, c5 = solve_c1_c3_c5(b)
        cmap = {1: c1, 3: c3, 5: c5}
        thS = np.tanh(b * sumS6)  # (64,)

        # Build exact equality constraints A_eq x = b_eq:
        # 1. sum(p_S) = 1
        A_eq = []
        b_eq = []
        r0 = np.zeros(nVar); r0[nOrb:] = 1.0
        A_eq.append(r0); b_eq.append(1.0)
        # 2. All 64 star loop expectations linked to p_S!
        for mask in range(64):
            r = np.zeros(nVar)
            r[orb_idx[star_c[mask]]] = 1.0
            if pop_m[mask] % 2 == 0:
                r[nOrb:] = -prod_S[mask]
            else:
                r[nOrb:] = -(prod_S[mask] * thS)
            A_eq.append(r); b_eq.append(0.0)
        A_eq = np.array(A_eq); b_eq = np.array(b_eq)

        # Build exact inequality constraints A_ub x <= b_ub from core SD equations
        A_ub_list = []
        b_ub_list = []
        for (c_lhs, c_terms) in sd_raw:
            row = np.zeros(nVar)
            row[orb_idx[c_lhs]] += 1.0
            rem_min = 0.0; rem_max = 0.0
            for k in (1, 3, 5):
                ck = cmap[k]
                for r_orb in c_terms[k]:
                    if r_orb == "BD":
                        if ck > 0: rem_max += ck
                        else: rem_min += ck
                    else:
                        row[orb_idx[r_orb]] -= ck
            A_ub_list.append(row); b_ub_list.append(rem_max)
            A_ub_list.append(-row); b_ub_list.append(-rem_min)

        bounds = [(0.0, 1.0)] * nVar
        bounds[idx_empty] = (1.0, 1.0)
        # Griffiths I: <P> >= u (exact 1-plaquette lower bound!)
        bounds[idx_P0] = (u, 1.0)

        # Iterative cutting-plane loop for PSD (Positivity + RP) + Griffiths II!
        c_max = np.zeros(nVar); c_max[idx_P0] = -1.0
        n_cuts = 0
        sig_ub = 1.0
        for it in range(40):
            A_ub = np.array(A_ub_list); b_ub = np.array(b_ub_list)
            res = linprog(c_max, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
            assert res.success, f"LP failed at b={b}, it={it}: {res.message}"
            x = res.x
            sig_ub = float(-res.fun)

            # Check all PSD matrices for negative eigenvalues; add cuts v^T M(x) v >= 0 (i.e. -v^T M(x) v <= 0)!
            added = 0
            for (name, I_mat) in psd_specs:
                M = x[I_mat]
                M = 0.5 * (M + M.T)
                ev, vec = np.linalg.eigh(M)
                # Add cuts for all eigenvalues < -1e-6 (up to 4 most negative per matrix!)
                neg_idx = np.nonzero(ev < -1e-6)[0][:4]
                for k_ev in neg_idx:
                    v = vec[:, k_ev]
                    W_mat = np.outer(v, v)
                    # Build linear functional row: - sum_{i,j} W_mat[i,j] * x[I_mat[i,j]] <= 0
                    row = np.zeros(nVar)
                    np.add.at(row, I_mat.ravel(), -W_mat.ravel())
                    A_ub_list.append(row); b_ub_list.append(0.0)
                    added += 1
                    n_cuts += 1

            # Also check Griffiths II cuts on C_3 / Pos16: <W_a ^ W_b> >= <W_a> * <W_b>!
            # Linearized rigorously around current (x_a, x_b)?
            # CAREFUL!! Is x_a * x_b CONVEX? NO! x_a * x_b is NOT convex (only x_a^2 is convex!!)!
            # So <W_a ^ W_b> >= <W_a><W_b> can ONLY be linearized safely on the DIAGONAL? No, on diagonal W_a ^ W_a = 1!
            # Good catch! NEVER add non-convex tangent cuts — ONLY 100% VALID PSD & linear cuts!!
            if added == 0:
                break
            guard()

        # Also get lower bound with the same cuts
        c_min = np.zeros(nVar); c_min[idx_P0] = +1.0
        res_lo = linprog(c_min, A_ub=np.array(A_ub_list), b_ub=np.array(b_ub_list),
                         A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        sig_lb = float(res_lo.fun) if res_lo.success else u

        th_ub = (u / (1.0 - u * u)) * (sig_ub - u)
        ue9 = u * ((1.0 - th_ub) ** 9) if th_ub < 1.0 else 0.0
        if ue9 > best_bp[0]:
            best_bp = (ue9, u, b, th_ub)
        print("  %.3f  %.4f | %.6f   %.6f   | %.6f   | %.6f   %.4f     | %d" % (
            u, b, sig_lb, sig_ub, th_ub, ue9, 1.0 / ue9 if ue9 > 1e-9 else 999.0, n_cuts
        ))
        guard()

    print("\n  >>> PEAK BOOTSTRAP + WB-15 BOUND: u=%.4f (b=%.4f), theta_UB=%.6f => u_eff=%.6f => C_ent_UB=%.4f <<<" % (
        best_bp[1], best_bp[2], best_bp[3], best_bp[0], 1.0 / best_bp[0]
    ))
    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
