import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 300 * 300 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 105)
print("HARD WALL B PROBE 1: BLOCK-PROJECTION KNABE (P_p, P_C3, P_Star, P_Q1) ON Q_1 -> Q_2")
print("Testing whether block generators break the 1-link 2/3 & z=2 walls while passing 4D Free Maxwell!")
print("=" * 105)

# ==============================================================================
# PART 1: EXACT 4D PROCA / MAXWELL GAUSSIAN BLOCK-PROJECTION SPECTRAL ENGINE
# On a finite 4D box Q_{L_B} = [0, L_B]^4 with frozen boundary links (ext links = 0):
#   Action S(A) = (1/2) A^T M A, where M = D_curl^T D_curl + m^2 I
#   (for links inside Q_{L_B}, plaquettes touching exterior contribute their internal link terms!)
#   Wait: on a Gaussian measure dmu(A) ~ exp(-(1/2) A^T M A) with precision matrix M > 0:
#   The conditional expectation E_B onto the complement of link subset B acts on linear functions
#   a^T A by mapping a -> a' where (a')_B = 0 and (a')_{B^c} = a_{B^c} - M_{B^c, B} M_{B,B}^{-1} a_B!
#   In the covariance-whitened L^2 inner product <a, b> = a^T M^{-1} b (identifying linear functions
#   with the 1-particle sector A_1, where Gaussian hypercontractivity / Mehler formula implies
#   the full L^2_0 spectral gap of ANY sum of conditional expectations sum_a (I - E_{B_a})
#   equals EXACTLY its 1-particle sector gap!):
#   Let W = M^{1/2}. Then on A_1 with standard Euclidean inner product on v = M^{-1/2} a:
#     P_B = I - E_B = M^{1/2} I_B (I_B^T M I_B)^{-1} I_B^T M^{1/2}   (EXACT ORTHOGONAL PROJECTION!!)
#   Verify: P_B^2 = P_B, P_B^T = P_B, rank(P_B) = |B|!
# ==============================================================================

def build_box_4d(LB):
    """Build Q_{LB} = [0, LB]^4 embedded in Z^4 (boundary links outside Q_{LB} frozen to 0)."""
    # Links inside Q_{LB}: (x, mu) with x_mu in [0, LB-1], x_nu in [0, LB] for nu != mu.
    links = []
    lidx = {}
    for x in product(range(LB + 1), repeat=4):
        for mu in range(4):
            if x[mu] < LB:
                lidx[(x, mu)] = len(links)
                links.append((x, mu))
    nL = len(links)

    # All plaquettes touching AT LEAST ONE link in Q_{LB}
    plaqs_all = []
    plaqs_int = []
    seen_p = set()
    for (x, mu) in links:
        for nu in range(4):
            if nu == mu:
                continue
            for shift in (0, -1):
                base = list(x)
                base[nu] += shift
                b_t = tuple(base)
                a, b = (mu, nu) if mu < nu else (nu, mu)
                key = (b_t, a, b)
                if key in seen_p:
                    continue
                seen_p.add(key)
                # 4 links of plaquette (b_t, a, b)
                p1 = list(b_t); p1[a] += 1
                p2 = list(b_t); p2[b] += 1
                terms = [
                    ((b_t, a), +1.0),
                    ((tuple(p1), b), +1.0),
                    ((tuple(p2), a), -1.0),
                    ((b_t, b), -1.0),
                ]
                in_terms = [(lidx[lk], s) for (lk, s) in terms if lk in lidx]
                if in_terms:
                    plaqs_all.append((key, in_terms, len(in_terms) == 4))
                    if len(in_terms) == 4:
                        plaqs_int.append((key, [i for i, _ in in_terms]))

    # Build curl^T curl matrix M0 (nL x nL)
    M0 = np.zeros((nL, nL), dtype=np.float64)
    for _, in_terms, _ in plaqs_all:
        for i1, s1 in in_terms:
            for i2, s2 in in_terms:
                M0[i1, i2] += s1 * s2

    # Build internal vertex gauge generators (vertices strictly inside (0, LB)^4)
    int_verts = [x for x in product(range(1, LB), repeat=4)]
    G_cols = []
    for v in int_verts:
        col = np.zeros(nL, dtype=np.float64)
        for mu in range(4):
            if (v, mu) in lidx:
                col[lidx[(v, mu)]] += 1.0
            vm = list(v); vm[mu] -= 1
            if (tuple(vm), mu) in lidx:
                col[lidx[(tuple(vm), mu)]] -= 1.0
        G_cols.append(col)
    G = np.column_stack(G_cols) if G_cols else np.zeros((nL, 0))

    # Build sub-blocks inside Q_{LB}:
    # 1) Plaquettes (4 links each)
    blocks_1P = [idxs for _, idxs in plaqs_int]
    # 2) 3D unit cubes C_3 (12 links each)
    blocks_C3 = []
    for ori in range(4):  # fixed coordinate ori
        for x in product(range(LB + 1), repeat=4):
            ok = True
            for d in range(4):
                if d != ori and x[d] >= LB:
                    ok = False; break
            if not ok:
                continue
            # links in C_3 = x + [0,1]^3 (in dims != ori)
            c_links = []
            for dx in product((0, 1), repeat=4):
                if dx[ori] != 0:
                    continue
                pos = tuple(x[d] + dx[d] for d in range(4))
                for mu in range(4):
                    if mu != ori and dx[mu] == 0:
                        c_links.append(lidx[(pos, mu)])
            assert len(c_links) == 12
            blocks_C3.append(c_links)
    # 3) 4D unit hypercubes Q_1 (32 links each)
    blocks_Q1 = []
    for x in product(range(LB), repeat=4):
        q_links = []
        for dx in product((0, 1), repeat=4):
            pos = tuple(x[d] + dx[d] for d in range(4))
            for mu in range(4):
                if dx[mu] == 0:
                    q_links.append(lidx[(pos, mu)])
        assert len(q_links) == 32
        blocks_Q1.append(q_links)
    # 4) Internal vertex stars S(v) (8 links each)
    blocks_star = []
    for v in int_verts:
        s_links = []
        for mu in range(4):
            s_links.append(lidx[(v, mu)])
            vm = list(v); vm[mu] -= 1
            s_links.append(lidx[(tuple(vm), mu)])
        blocks_star.append(s_links)

    return nL, M0, G, blocks_1P, blocks_C3, blocks_Q1, blocks_star

def block_glauber_gap(M0, G, blocks, mass, norm_by_max_deg=False):
    """Exact 1-particle (= full Gaussian L^2_0!) spectral gap of sum_{B in blocks} P_B on gauge-invariant subspace."""
    nL = M0.shape[0]
    # Add small mass^2 I (for m=0, project out pure gauge zero modes of M0!)
    M = M0 + (mass * mass) * np.eye(nL)
    if mass == 0.0 and G.shape[1] > 0:
        # Project onto physical subspace orthogonal to G
        Q_g, _ = np.linalg.qr(G)
        P_phys = np.eye(nL) - Q_g @ Q_g.T
        ev_p, U_p = np.linalg.eigh(P_phys)
        B_phys = U_p[:, ev_p > 0.5]  # (nL, n_phys)
        M_phys = B_phys.T @ M @ B_phys
        ev_m, U_m = np.linalg.eigh(M_phys)
        assert ev_m[0] > 1e-10, f"Unexpected zero mode {ev_m[0]}"
        Mhalf = B_phys @ (U_m * np.sqrt(ev_m)[None, :]) @ U_m.T @ B_phys.T
        # Map to whitened physical basis (n_phys)
        W_mat = (U_m * np.sqrt(ev_m)[None, :]) @ U_m.T @ B_phys.T  # (n_phys, nL)
        n_phys = B_phys.shape[1]
        H = np.zeros((n_phys, n_phys), dtype=np.float64)
        for B in blocks:
            idx = np.array(B, dtype=int)
            MB = M[np.ix_(idx, idx)]
            # Use pseudoinverse in case B contains an internal vertex gauge mode!
            evB, UB = np.linalg.eigh(MB)
            keep = evB > 1e-10
            MB_pinv = (UB[:, keep] / evB[keep][None, :]) @ UB[:, keep].T
            WB = W_mat[:, idx]  # (n_phys, |B|)
            PB = WB @ MB_pinv @ WB.T
            H += PB
        evs = np.linalg.eigvalsh(H)
        return float(evs[0]), float(evs[-1])
    else:
        ev_m, U_m = np.linalg.eigh(M)
        assert ev_m[0] > 1e-10
        W_mat = (U_m * np.sqrt(ev_m)[None, :]) @ U_m.T  # (nL, nL)
        H = np.zeros((nL, nL), dtype=np.float64)
        for B in blocks:
            idx = np.array(B, dtype=int)
            MB = M[np.ix_(idx, idx)]
            MB_inv = np.linalg.inv(MB)
            WB = W_mat[:, idx]
            H += WB @ MB_inv @ WB.T
        # If G has columns and m > 0, check BOTH raw gap and GI-projected gap
        evs_raw = np.linalg.eigvalsh(H)
        if G.shape[1] > 0:
            # In whitened coords, gauge modes are W_mat^{-T} G = M^{-1/2} G
            Minvhalf = (U_m / np.sqrt(ev_m)[None, :]) @ U_m.T
            Gw = Minvhalf @ G
            Qg, _ = np.linalg.qr(Gw)
            Pp = np.eye(nL) - Qg @ Qg.T
            evp, Up = np.linalg.eigh(Pp)
            Bp = Up[:, evp > 0.5]
            evs_gi = np.linalg.eigvalsh(Bp.T @ H @ Bp)
            return float(evs_gi[0]), float(evs_raw[0])
        return float(evs_raw[0]), float(evs_raw[0])

# ==============================================================================
# PART 2: EXACT COMBINATORICS ON T_6^4 FOR BLOCK-PROJECTION KNABE!
# For a global Hamiltonian H_glob = sum_{alpha} P_{B_alpha} (where B_alpha are 1P, C_3, or Q_1)
# grouped into super-blocks W (e.g. Q_1 or Q_2):
#   H_glob^2 = sum_alpha P_alpha + sum_{(alpha,beta) non-comm} {P_alpha, P_beta} + sum_{(alpha,beta) comm} 2 P_alpha P_beta
#   Two blocks B_alpha, B_beta COMMUTE ([P_alpha, P_beta] = 0) iff NO plaquette touches BOTH B_alpha and B_beta!
#   For any superblock family {W_z}:
#     m = # of W_z containing a given generator alpha
#     n_min = min over non-commuting pairs (alpha,beta) of #{W_z containing BOTH alpha and beta}
#     n_max = max over non-commuting pairs (alpha,beta) of #{W_z containing BOTH alpha and beta}
#     k_max = max over commuting pairs (alpha,beta) of #{W_z containing BOTH alpha and beta}
#   Unweighted Knabe requires: n_min == n_max == n AND k_max <= n, giving gamma_crit = (m - n) / m = 1 - n/m!
#   Even when n_min != n_max (different interaction pair multiplicities!), we can check GENERALIZED Knabe:
#     if EVERY non-commuting pair is covered at least once (n_min >= 1), or by weighting/superblock!
# ==============================================================================

def analyze_block_knabe_on_torus(L=6, gen_type="1P", super_LB=1):
    """Exact combinatorial Knabe audit on T_L^4 for block generators (1P, C3, Q1) inside Q_{super_LB}."""
    # Map each link to its incident plaquettes
    def modL(x): return tuple(c % L for c in x)
    # Enumerate all plaquettes on T_L^4
    plaq_id = {}
    link_to_plaqs = {}
    for x in product(range(L), repeat=4):
        for mu in range(4):
            link_to_plaqs[(x, mu)] = set()
    pid = 0
    for x in product(range(L), repeat=4):
        for mu in range(4):
            for nu in range(mu + 1, 4):
                p1 = list(x); p1[mu] = (p1[mu] + 1) % L
                p2 = list(x); p2[nu] = (p2[nu] + 1) % L
                lks = [(x, mu), (tuple(p1), nu), (tuple(p2), mu), (x, nu)]
                plaq_id[(x, mu, nu)] = pid
                for lk in lks:
                    link_to_plaqs[lk].add(pid)
                pid += 1

    # Enumerate generators G_alpha and their plaquette-support (all plaquettes touching >=1 link of G_alpha)
    gens = []
    gen_links = []
    gen_psupp = []
    if gen_type == "1P":
        for x in product(range(L), repeat=4):
            for mu in range(4):
                for nu in range(mu + 1, 4):
                    p1 = list(x); p1[mu] = (p1[mu] + 1) % L
                    p2 = list(x); p2[nu] = (p2[nu] + 1) % L
                    lks = {(x, mu), (tuple(p1), nu), (tuple(p2), mu), (x, nu)}
                    ps = set()
                    for lk in lks: ps |= link_to_plaqs[lk]
                    gens.append((x, mu, nu)); gen_links.append(lks); gen_psupp.append(ps)
    elif gen_type == "C3":
        for x in product(range(L), repeat=4):
            for ori in range(4):
                lks = set()
                for dx in product((0, 1), repeat=4):
                    if dx[ori] != 0: continue
                    pos = tuple((x[d] + dx[d]) % L for d in range(4))
                    for mu in range(4):
                        if mu != ori and dx[mu] == 0:
                            lks.add((pos, mu))
                ps = set()
                for lk in lks: ps |= link_to_plaqs[lk]
                gens.append((x, ori)); gen_links.append(lks); gen_psupp.append(ps)
    elif gen_type == "Q1":
        for x in product(range(L), repeat=4):
            lks = set()
            for dx in product((0, 1), repeat=4):
                pos = tuple((x[d] + dx[d]) % L for d in range(4))
                for mu in range(4):
                    if dx[mu] == 0:
                        lks.add((pos, mu))
            ps = set()
            for lk in lks: ps |= link_to_plaqs[lk]
            gens.append(x); gen_links.append(lks); gen_psupp.append(ps)

    # Enumerate superblocks W_z = z + [0, super_LB]^4 (by their link set)
    # A generator alpha belongs to W_z iff gen_links[alpha] subset links(W_z)
    # By translation invariance, just count for generator 0 (for 1P/C3, check all orientations of x=0)
    # Build link sets of all superblocks W_z:
    W_links = {}
    for z in product(range(L), repeat=4):
        lks = set()
        for dx in product(range(super_LB + 1), repeat=4):
            pos = tuple((z[d] + dx[d]) % L for d in range(4))
            for mu in range(4):
                if dx[mu] < super_LB:
                    lks.add((pos, mu))
        W_links[z] = lks

    # Map each generator index -> set of z such that gen_links[i] <= W_links[z]
    # Fast: check only z within distance super_LB of gen's basepoint!
    gen_in_W = []
    for i, g in enumerate(gens):
        x0 = g[0] if isinstance(g, tuple) and isinstance(g[0], tuple) else g
        zs = set()
        for dz in product(range(-super_LB, 1), repeat=4):
            z = tuple((x0[d] + dz[d]) % L for d in range(4))
            if gen_links[i].issubset(W_links[z]):
                zs.add(z)
        gen_in_W.append(zs)

    # Check generator 0 against all other generators j != 0
    g0_W = gen_in_W[0]
    m_cov = len(g0_W)
    noncomm_covs = {}
    comm_max = 0
    n_noncomm = 0
    for j in range(1, len(gens)):
        inter = len(g0_W & gen_in_W[j])
        shares_plaq = not gen_psupp[0].isdisjoint(gen_psupp[j])
        if shares_plaq:
            n_noncomm += 1
            noncomm_covs[inter] = noncomm_covs.get(inter, 0) + 1
        else:
            if inter > comm_max:
                comm_max = inter
    return m_cov, n_noncomm, noncomm_covs, comm_max

print("\n[PART 1] EXACT 4D PROCA / MAXWELL BLOCK-PROJECTION SPECTRAL GAPS ON Q_1 AND Q_2:")
for LB in (1, 2):
    nL, M0, G, b1P, bC3, bQ1, bStar = build_box_4d(LB)
    print(f"\n--- Q_{LB} = [0,{LB}]^4: nL={nL}, V_int={G.shape[1]}, |1P|={len(b1P)}, |C3|={len(bC3)}, |Q1|={len(bQ1)} ---")
    gen_sets = [("1-link", [[i] for i in range(nL)]), ("1P-blk", b1P), ("C3-blk", bC3)]
    if LB == 2:
        gen_sets.append(("Q1-blk", bQ1))
    print(f"  {'Generator':10s} | {'#gens':5s} | {'FM(m=0)':9s} | {'m=0.5':9s} | {'m=1.0':9s} | {'m=1.5':9s} | {'m=3.0':9s}")
    print("  " + "-" * 72)
    for gname, blks in gen_sets:
        guard(f"Q{LB}_{gname}")
        vals = []
        for m in (0.0, 0.5, 1.0, 1.5, 3.0):
            g_gi, _ = block_glauber_gap(M0, G, blks, m)
            vals.append(g_gi)
        print(f"  {gname:10s} | {len(blks):5d} | {vals[0]:9.5f} | {vals[1]:9.5f} | {vals[2]:9.5f} | {vals[3]:9.5f} | {vals[4]:9.5f}")

print("\n[PART 2] EXACT COMBINATORIAL KNABE THRESHOLDS ON T_6^4 FOR BLOCK GENERATORS:")
for gen_type, super_LB in [("1P", 1), ("1P", 2), ("C3", 1), ("C3", 2), ("Q1", 2)]:
    guard(f"comb_{gen_type}_{super_LB}")
    m_cov, n_nc, nc_hist, c_max = analyze_block_knabe_on_torus(L=6, gen_type=gen_type, super_LB=super_LB)
    n_min = min(nc_hist.keys()) if nc_hist else 0
    print(f"  Gen={gen_type:2s} in Q_{super_LB}: m={m_cov:3d}, #noncomm_nbrs={n_nc:3d}, noncomm_cov_hist={dict(sorted(nc_hist.items()))}, comm_max={c_max}")
    if n_min > 0:
        print(f"    -> If all noncomm pairs covered >= {n_min}: threshold (m - n_min)/m = {(m_cov - n_min)/m_cov:.5f} (need comm_max={c_max} <= n_min={n_min})")
    else:
        print(f"    -> UNCOVERED noncomm pairs (cov=0): {nc_hist.get(0,0)} pairs NOT contained in any single Q_{super_LB}!")

print(f"\nPROBE 1 DONE in {time.time()-t0:.2f}s")
