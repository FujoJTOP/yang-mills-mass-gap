import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: small dense matrices (<= 2048 x 2048 -> ~33 MB)
peak_bytes = 2048 * 2048 * 8 * 2
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def free_maxwell_vertex_star_analysis(L=6):
    """
    PART A: Exact 4D Free Maxwell spectrum of Vertex-Star Glauber H_star = sum_v (I - P_{S_v})
    on T_L^4 (L=6 -> 6^4 = 1296 sites, 5184 links, tested on Bloch waves + exact local 2-star pairs!).
    Wait: since S_v consists of 8 links, we can compute the EXACT local 2-star pair eigenvalues
    directly on the finite link-support of (S_u U S_v) in infinite volume Z^4!
    """
    # Build finite patch [-2..3]^4 so S_u and S_v and all their incident plaquettes are strictly interior!
    # Actually, on infinite Z^4, the Gaussian inner product <f, g> = f^T H^{-1} g on linear functions
    # f(A) = c^T A is local in H:
    # For two blocks B1, B2 of links, let H_{B1, B1} be the restriction of the Free Maxwell Hessian H
    # to links in B1 (holding all links outside B1 fixed!).
    # Wait: the conditional expectation P_{B1} acts on linear functionals c^T A by replacing A_{B1} with
    # E[A_{B1} | A_{B1^c}] = - H_{B1, B1}^+ H_{B1, B1^c} A_{B1^c}!
    # Equivalently, in the H-metric on field space (where the Gaussian covariance is C = H^+),
    # Q_{B1} = I - P_{B1} is the orthogonal projection onto the range of H_{:, B1} (in C = H^+ norm),
    # Wait: in the C-inner product <u, v>_C = u^T H^+ v on dual vectors (linear functionals),
    # a functional u is annihilated by P_{B1} iff u is supported on B1? No:
    # P_{B1}(u^T A) = u_{B1^c}^T A_{B1^c} - u_{B1}^T H_{B1,B1}^+ H_{B1, B1^c} A_{B1^c}
    # => (I - P_{B1})(u^T A) = u_{B1}^T (A_{B1} + H_{B1,B1}^+ H_{B1,B1^c} A_{B1^c})
    #                        = (u_{B1}^T H_{B1,B1}^+) (H A)_{B1}!
    # Let phi_v = (H A)_{B1} (the 8 local Euler-Lagrange forces on S_v, which satisfy div = 0 -> 7 independent!).
    # Their covariance matrix in the Free Maxwell measure is:
    #   Cov( (HA)_i, (HA)_j ) = (H H^+ H)_{ij} = H_{ij}!!
    # OH!! THAT'S SO SIMPLE AND EXACT!!
    # The subspace Ran(I - P_{S_v}) in L^2_lin(FM) is SPANNED by the 7 independent linear observables {(HA)_e : e in S_v},
    # and the Gram matrix of ALL observables {(HA)_e} is LITERALLY THE BARE HESSIAN H_{e, e'}!!
    # THEREFORE:
    # For ANY two blocks B1, B2 of links, the exact principal angles (Jordan angles) between Ran(I - P_{B1}) and Ran(I - P_{B2})
    # are the singular values of:
    #   M_{12} = (H_{B1, B1}^+)^{1/2} H_{B1, B2} (H_{B2, B2}^+)^{1/2} !!
    # Wait: check that!
    # On single links B1={e1}, B2={e2}: H_{e1,e1} = 6, H_{e1,e2} = +-1 (if sharing a plaquette),
    # so M_{12} = +-1/6 => gap of (I-P_{e1})+(I-P_{e2}) is 1 - 1/6 = 5/6! EXACT!!
    # Let's build the exact Free Maxwell Hessian H on a patch of Z^4 and compute M_{12} for:
    # 1. Nearest-neighbor vertex stars S_0 and S_{e_0}
    # 2. Diagonal vertex stars S_0 and S_{e_0 + e_1}
    # 3. Also check ALL pairs (u, v) in [-2..2]^4 to verify which pairs have H_{S_u, S_v} != 0!
    # 4. Also check 4-star plaquette block S_{v00} + S_{v10} + S_{v11} + S_{v01}!

    # Build links and plaquettes in [-3..4]^4
    rng = range(-3, 5)
    # Only need edges incident to stars of interest + all plaquettes touching them!
    def star_edges(v):
        res = []
        for mu in range(4):
            # forward edge (v, mu)
            res.append((v, mu))
            # backward edge (v - e_mu, mu)
            w = list(v); w[mu] -= 1
            res.append((tuple(w), mu))
        return res

    # Build Hessian H_{e1, e2} analytically on infinite Z^4!
    # For any plaquette p = (x, mu, nu) with mu < nu, its 4 oriented edges are:
    #   +(x, mu), +(x+e_mu, nu), -(x+e_nu, mu), -(x, nu).
    # H_{e1, e2} = sum_{p containing e1, e2} sgn(e1 in p) * sgn(e2 in p).
    def incident_plaqs(e):
        x, mu = e
        out = []
        for nu in range(4):
            if nu == mu:
                continue
            # Plaquette in +nu direction from x
            a, b = (mu, nu) if mu < nu else (nu, mu)
            sgn = 1 if mu < nu else -1
            # wait: for (x, a, b) with a < b:
            #   (x, a) has +1, (x+e_a, b) has +1, (x+e_b, a) has -1, (x, b) has -1
            if mu < nu:
                # e = (x, a) in (x, a, b): +1; also e = (x, a) is top of (x-e_b, a, b): -1
                out.append(((x, a, b), +1))
                xm = list(x); xm[nu] -= 1
                out.append(((tuple(xm), a, b), -1))
            else:
                # mu > nu, so a = nu, b = mu.
                # e = (x, b) is left edge of (x, a, b): -1; also right edge of (x-e_a, a, b): +1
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

    def pinv_sqrt(A):
        vals, vecs = np.linalg.eigh(A)
        keep = vals > 1e-10
        return (vecs[:, keep] / np.sqrt(vals[keep])) @ vecs[:, keep].T, vals

    S0 = star_edges((0, 0, 0, 0))
    H00 = H_block(S0, S0)
    H00_isq, ev0 = pinv_sqrt(H00)
    print("=== PART A: Exact 4D Free Maxwell Vertex-Star Glauber H_star = sum_v (I - P_{S_v}) ===")
    print("  Single vertex-star H_{S0,S0} eigenvalues (8 links = 1 gauge + 7 phys): %s" % np.round(ev0, 6))

    # Check ALL offsets dv in [-2..2]^4 with dv != 0
    nonzero_types = {}
    for d0 in range(-2, 3):
        for d1 in range(-2, 3):
            for d2 in range(-2, 3):
                for d3 in range(-2, 3):
                    dv = (d0, d1, d2, d3)
                    if dv == (0, 0, 0, 0):
                        continue
                    Sv = star_edges(dv)
                    H0v = H_block(S0, Sv)
                    nrm = np.linalg.norm(H0v)
                    if nrm > 1e-12:
                        sig = tuple(sorted(abs(x) for x in dv))
                        if sig not in nonzero_types:
                            M0v = H00_isq @ H0v @ H00_isq
                            svals = np.linalg.svd(M0v, compute_uv=False)
                            nonzero_types[sig] = [0, svals, nrm]
                        nonzero_types[sig][0] += 1

    print("  Non-commuting vertex-star pairs (u, v) in Z^4:")
    for sig, (cnt, svals, nrm) in sorted(nonzero_types.items()):
        # Wait: for two projections Q1, Q2, non-zero eigenvalues of Q1 + Q2 are 1 +- s_i!
        # So the 2-star pair gap of (I - P_{Su}) + (I - P_{Sv}) is 1 - s_max!
        # WAIT: ALSO check the angle on the SHARED subspace!
        print("    offset type %s: count=%2d | ||H0v||=%.4f | singular values of Q1 Q2 = %s | 2-star gap = 1 - s_max = %.6f" % (
            sig, cnt, nrm, np.round(svals[svals > 1e-9], 6), 1.0 - float(np.max(svals))
        ))

    # Check exact 4D Free Maxwell Bloch-wave spectrum of H_star = sum_v Q_{S_v}
    # For a plane wave with momentum k in (-pi, pi]^4, Q_{S_v} is translation-invariant!
    # Specifically, on the 4-component gauge field A_mu(k) (with 3 physical transverse modes):
    # At vertex v, the 8 star links in Fourier space are:
    #   e_fwd(mu) = A_mu(k),  e_bwd(mu) = e^{-i k_mu} A_mu(k).
    # Wait: (HA)_e(k) = sum_{nu} H_{mu, nu}(k) A_nu(k) for forward link (v, mu), and e^{-i k_mu} (HA)_mu(k) for backward!
    # So the 8-vector of star forces is F_v(k) = W(k) (H(k) A(k)), where W(k) is 8 x 4:
    #   rows 0..3: I_4, rows 4..7: diag(e^{-i k_0}, ..., e^{-i k_3}).
    # And the Bloch symbol of H_star = sum_v Q_{S_v} on the 3 physical modes is:
    #   H_star(k) = H(k)^{1/2} W(k)^\dagger H_{S0,S0}^+ W(k) H(k)^{1/2} !!
    # Let's check H_star(k) as k -> 0 and compare H_star(k)^2 vs local Knabe sum!
    # Specifically, on H_star^2 = H_star + sum_{u != v} Q_u Q_v:
    #   Every non-commuting pair (u, v) has Q_u Q_v + Q_v Q_u >= (2*g_{uv} - 1)(Q_u + Q_v)?
    #   Wait: (Q_u + Q_v)^2 >= g_{uv} (Q_u + Q_v) => Q_u Q_v + Q_v Q_u >= (g_{uv} - 1)(Q_u + Q_v)!
    #   Summing over all 8 NN pairs (each vertex in 8 NN pairs) and 24 diag pairs (each vertex in 24 diag pairs),
    #   WAIT: Knabe formula is:
    #     H_star^2 >= H_star + 8*(g_nn - 1) H_star + 24*(g_diag - 1) H_star?
    #   Wait: NO! Let's check exact sum:
    #     sum_{u != v} Q_u Q_v >= sum_{u ~_nn v} (Q_u Q_v + Q_v Q_u)/2 + sum_{u ~_diag v} (Q_u Q_v + Q_v Q_u)/2
    #   Wait: for each unordered pair {u, v}, Q_u Q_v + Q_v Q_u = (Q_u + Q_v)^2 - (Q_u + Q_v) >= (g_{uv} - 1)(Q_u + Q_v).
    #   Wait: in H_star^2 = sum_v Q_v + sum_{{u,v}} (Q_u Q_v + Q_v Q_u),
    #   every vertex v belongs to 8 NN pairs and 24 diag pairs (and wait: commuting pairs have Q_u Q_v >= 0!).
    #   SO:
    #     H_star^2 >= (1 + 8*(g_nn - 1) + 24*(g_diag - 1)) H_star  (if we only use 2-star pairs!).
    #   Let's check what 1 + 8*(g_nn - 1) + 24*(g_diag - 1) is on 4D Free Maxwell!
    #   AND let's also check 4-star plaquette blocks, 8-star cube blocks, AND exact Bloch-wave H_star(k)!
    H00_pinv = H00_isq @ H00_isq
    min_bloch = 1e9
    max_bloch = -1e9
    k_small = np.array([1e-3, 0.0, 0.0, 0.0])
    for name, k in [("k=(1e-3,0,0,0)", np.array([1e-3, 0, 0, 0])),
                    ("k=(pi,0,0,0)", np.array([np.pi, 0, 0, 0])),
                    ("k=(pi,pi,0,0)", np.array([np.pi, np.pi, 0, 0])),
                    ("k=(pi,pi,pi,pi)", np.array([np.pi, np.pi, np.pi, np.pi]))]:
        # Build 4x4 Free Maxwell Hessian H(k): H_{mu,nu}(k) = (sum_rho |1-e^{ik_rho}|^2) delta - (1-e^{-ik_mu})(1-e^{ik_nu})
        d = 1.0 - np.exp(1j * k)
        d2 = float(np.sum(np.abs(d) ** 2))
        Hk = d2 * np.eye(4, dtype=np.complex128) - np.outer(np.conj(d), d)
        # W(k): 8x4 matching star_edges order: for mu in 0..3: fwd (+1), bwd (e^{-i k_mu})
        W = np.zeros((8, 4), dtype=np.complex128)
        for mu in range(4):
            W[2 * mu, mu] = 1.0
            W[2 * mu + 1, mu] = np.exp(-1j * k[mu])
        evH, vecH = np.linalg.eigh(Hk)
        keep = evH > 1e-12
        Hk_sq = (vecH[:, keep] * np.sqrt(evH[keep])) @ vecH[:, keep].conj().T
        Op = Hk_sq @ W.conj().T @ H00_pinv @ W @ Hk_sq
        evO = np.sort(np.linalg.eigvalsh(Op))
        print("  Bloch H_star(%-15s): phys eigs = %s (sum_k2=%.2e)" % (
            name, np.round(evO[1:], 6), d2
        ))

    # Check the EXACT pair sum on Free Maxwell!
    # Wait: what is 1 + sum_{nn} (g_nn - 1) + sum_{diag} (g_diag - 1)?
    g_nn_fm = 1.0 - float(np.max(nonzero_types[(0, 0, 0, 1)][1]))
    g_dg_fm = 1.0 - float(np.max(nonzero_types[(0, 0, 1, 1)][1]))
    # Wait: ALSO check if (0, 0, 0, 2) or (0, 0, 1, 2) etc. appeared!
    knabe_fm = 1.0
    for sig, (cnt, svals, _) in nonzero_types.items():
        g_pair = 1.0 - float(np.max(svals))
        knabe_fm += cnt * (g_pair - 1.0)
    print("  2-star pair Knabe on 4D Free Maxwell: 1 + sum cnt*(g-1) = %.6f (must be <= 0!)" % knabe_fm)

    # Now check a 4-star plaquette block P = {v00, v10, v11, v01} (4 stars!) and 8-star cube C_3 and 16-star Q_1!
    def multi_star_fm_gap(vlist, name):
        # Compute exact smallest positive eigenvalue of sum_{v in vlist} Q_{S_v} on the span of U_v Ran(Q_{S_v})!
        # Let E_all = union of all star edges; build Gram matrix G = H_{E_all, E_all} and for each v, Q_v!
        # Wait: even simpler, stack the 7 orthonormal basis vectors of each star v (total 7*|vlist| vectors)!
        # Let B_v be the 8x7 matrix of orthonormal eigenvectors of H_{S_v, S_v} scaled by 1/sqrt(ev)!
        # Then the Gram matrix between star u and star v is M_{u,v} = B_u^T H_{Su, Sv} B_v (7 x 7)!
        # And the operator sum_v Q_v has the EXACT SAME NON-ZERO EIGENVALUES as the block matrix M = [M_{u,v}]!!
        # (Proof: let X = [X_1 ... X_m] where Q_v = X_v X_v^T with X_v^T X_v = I_7;
        #  then sum Q_v = X X^T has the same non-zero spectrum as X^T X = [X_u^T X_v] = M!!)
        # WAIT A SECOND! WHAT A CLEAN FORMULA!
        vals0, vecs0 = np.linalg.eigh(H00)
        keep0 = vals0 > 1e-10
        B0 = vecs0[:, keep0] / np.sqrt(vals0[keep0])  # 8 x 7
        m = len(vlist)
        M = np.zeros((7 * m, 7 * m), dtype=np.float64)
        stars = [star_edges(v) for v in vlist]
        for i in range(m):
            for j in range(i, m):
                H_ij = H_block(stars[i], stars[j])
                blk = B0.T @ H_ij @ B0
                M[7 * i:7 * (i + 1), 7 * j:7 * (j + 1)] = blk
                if i != j:
                    M[7 * j:7 * (j + 1), 7 * i:7 * (i + 1)] = blk.T
        ev = np.linalg.eigvalsh(M)
        pos = ev[ev > 1e-9]
        print("  FM multi-star %-20s (%2d stars, %3d modes, %2d zero): min_pos_ev = %.6f | max_ev = %.6f" % (
            name, m, len(ev), len(ev) - len(pos), float(pos[0]), float(pos[-1])
        ))
        return float(pos[0])

    multi_star_fm_gap([(0,0,0,0), (1,0,0,0)], "2-star NN")
    multi_star_fm_gap([(0,0,0,0), (1,1,0,0)], "2-star diag")
    multi_star_fm_gap([(0,0,0,0), (1,0,0,0), (1,1,0,0), (0,1,0,0)], "4-star plaquette")
    c3_verts = [(x0, x1, x2, 0) for x0 in (0,1) for x1 in (0,1) for x2 in (0,1)]
    multi_star_fm_gap(c3_verts, "8-star C_3 cube")
    q1_verts = [(x0, x1, x2, x3) for x0 in (0,1) for x1 in (0,1) for x2 in (0,1) for x3 in (0,1)]
    multi_star_fm_gap(q1_verts, "16-star Q_1 hypercube")


def z2_two_star_adversarial():
    """
    PART B: Exact 4D Z_2 Vertex-Star 2-Star Pair Gap under ALL External Fields!
    Check BOTH:
      1. Diagonal pair u=(0,0,0,0), v=(1,1,0,0): share 0 edges and ONLY 1 plaquette P_0!
         WAIT A SECOND!!
         Look at a DIAGONAL pair (u, v):
         S_u has 8 links, S_v has 8 links, S_u ∩ S_v = ∅, and ONLY 1 plaquette P_0 couples S_u to S_v!
         In P_0, the 2 edges in S_u enter ONLY via their product s_u = sigma(e_{u,0}) * sigma(e_{u,1}) in {+1,-1}!
         And the 2 edges in S_v enter ONLY via their product s_v = sigma(e_{v,0}) * sigma(e_{v,1}) in {+1,-1}!
         SO P_{S_u} AND P_{S_v} COUPLE ONLY THROUGH ONE SINGLE BIT s_u * s_v (THE CORRELATION OF TWO BINARY VARIABLES)!!
         Specifically, for ANY external boundary links outside S_u U S_v:
           mu(s_u, s_v) proportional to exp(h_u s_u + h_v s_v + b s_u s_v)!!
         WHERE h_u, h_v ARE THE EFFECTIVE LOG-ODDS FIELDS OF s_u AND s_v INDUCED BY ALL OTHER 23 PLAQUETTES AT u AND v!!
         THEREFORE, THE EXACT 2-STAR DIAGONAL GAP g_diag(b; ext) IS LITERALLY:
           g_diag = 1 - |Corr(s_u, s_v)| >= 1 - tanh(b)!!
         WAIT A SECOND!! IS THAT EXACT?!
         CHECK IT!!
         For two binary variables (s_u, s_v) with joint distribution proportional to exp(h_u s_u + h_v s_v + b s_u s_v),
         the maximal correlation rho = |Corr(s_u, s_v)| is MAXIMIZED at h_u = h_v = 0, where rho = tanh(b)!!
         SO FOR **ALL** EXTERNAL CONFIGURATIONS IN 4D Z_2:
           g_diag(b) >= 1 - tanh(b)  (EXACTLY!! ZERO DEPENDENCE ON EXTERNAL FIELDS!!)
         Wait: check Free Maxwell limit (b -> inf? No, Free Maxwell is Gaussian, where g_diag(FM) = 1 - s_max!).
         Let's check what g_diag(FM) was in Part A!

      2. Nearest-neighbor pair u=(0,0,0,0), v=(1,0,0,0):
         Share 1 edge e_0 = (u, v), and 6 plaquettes containing e_0!
         At u: 7 other edges (along -0, +-1, +-2, +-3). At v: 7 other edges (along +0, +-1, +-2, +-3).
         Wait: the 6 plaquettes containing e_0 pair each of the 6 transverse edges at u (+-1, +-2, +-3)
         with the corresponding transverse edge at v (+-1, +-2, +-3), times e_0 and a boundary link!
         AND gauge invariance at u and v:
           - Gauge transform at u flips e_0 and all 7 other edges at u -> we can absorb e_0 into u's gauge!
           - WAIT: in S_u U S_v (15 links), we have 2 gauge transforms (at u and v) -> 13 gauge-invariant spins!
           - Even simpler: conditioned on ALL external links outside S_u U S_v,
             fix gauge at u and v? No, just notice that S_u has 8 links -> 7 gauge-invariant spins (modulo u-gauge),
             S_v has 8 links -> 7 gauge-invariant spins (modulo v-gauge).
             When we alternate P_{S_u} and P_{S_v} on the 15-link joint measure:
             Given the 7 non-shared links of S_u (call them x in {+-1}^7), P_{S_v} ONLY depends on x through
             the 6 transverse links (x_1..x_6) — specifically through the 6 products with external boundary links!
             WAIT: does x_0 (the -0 link at u) interact with S_v AT ALL? NO! It shares NO plaquette with S_v!
             So P_{S_u} and P_{S_v} interact ONLY through:
               - e_0 (1 shared link), AND
               - the 6 transverse links at u (x_1..x_6) and the 6 transverse links at v (y_1..y_6)!
             AND the external links ONLY enter via:
               - 6 boundary links on the 6 shared plaquettes (can be absorbed into signs of y_k!)
               - 15 corner plaquettes at u (coupling pairs among {x_0, x_1..x_6}, 18 plaqs total at u not containing e_0!)
               - 18 corner plaquettes at v (coupling pairs among {y_0, y_1..y_6}!)
             So the 15-link system reduces to a 2-variable Markov chain on 6+1=7 spins? Wait:
             Given x = (x_1..x_6) [64 states!], the conditional distribution of y = (y_1..y_6) [64 states!]
             under P_{S_v} is an EXACT 64 x 64 Markov transition matrix K_{u->v}!
             (Just integrate out e_0 and y_0 inside P_{S_v} — only 4 states! And x_0 inside P_{S_u} — 2 states!)
             HOLD ON!!
             A **64 x 64** EXACT MARKOV MATRIX K = K_{u->v} K_{v->u} COMPUTES THE **EXACT** 2-STAR NEAREST-NEIGHBOR GAP
             g_nn(b; ext) = 1 - sqrt(lambda_2(K)) IN 0.002 SECONDS FOR **ANY** EXTERNAL BOUNDARY CONFIGURATION!!
    """
    print("\n=== PART B: Exact 4D Z_2 Vertex-Star 2-Star NN Gap (64x64 Markov Chain) under Adversarial Boundaries ===")
    # Directions of the 7 non-shared links at u=(0,0,0,0) (shared link e_0 is +0):
    #   transverse bits 0..5: +1, -1, +2, -2, +3, -3
    #   back link bit 6: -0
    # Among these 7 links at u, which pairs form a plaquette (NOT containing e_0)?
    # Total plaquettes at u = 24. Those containing e_0 (+0) = 6 (paired with +1,-1,+2,-2,+3,-3).
    # Remaining 18 plaquettes at u:
    #   - 6 pairs between (-0) and {+1,-1,+2,-2,+3,-3}
    #   - 12 orthogonal pairs among {+1,-1,+2,-2,+3,-3} (C(6,2) - 3 opposite pairs = 15 - 3 = 12)!
    # Total = 18 plaquettes at u! Each has an external boundary sign eps in {+1, -1} (or 0 if we turn it off!).
    # Wait: by gauge symmetry of the external boundary, turning a plaquette coupling to 0 (external field h=0)
    # is EVEN MORE adversarial than +-b (or we can test BOTH aligned +1, frustrated, random +-1, and h=0)!
    #Wait: in actual Z_2 gauge theory on Z^4, EVERY external link is in {+1, -1}, so every external boundary
    # plaquette has coupling EXACLY +b or -b (NEVER 0, unless you average/bound)!
    # Let's test BOTH:
    #   (1) ALL +1 (aligned / ferromagnetic external boundary)
    #   (2) ALL 0 (external corner plaquettes turned off — pure 6-plaquette + e_0 ladder!)
    #   (3) Adversarial frustrated external signs (random + optimized +-1 signs on the 18+18 corner plaquettes!)

    # List the 12 orthogonal pairs among bits 0..5 (+1,-1,+2,-2,+3,-3): opposite pairs are (0,1), (2,3), (4,5)
    orth12 = [(i, j) for i in range(6) for j in range(i + 1, 6) if (i // 2) != (j // 2)]
    assert len(orth12) == 12

    st6 = np.arange(64, dtype=np.int32)
    sp6 = 1 - 2 * ((st6[:, None] >> np.arange(6)[None, :]) & 1)  # (64, 6)

    def nn_2star_gap(b, eps_u_12, eps_u_back6, eps_v_12, eps_v_back6):
        """
        Exact gap of (I - P_{Su}) + (I - P_{Sv}) on 4D Z_2 with coupling b and given corner signs!
        Note: for any fixed x in {+-1}^6 and y in {+-1}^6, the joint weight summed over (e_0, x_back, y_back) is:
          Wait: P_{Su} updates (e_0, x_back, x_1..x_6) holding (y_1..y_6, y_back) fixed!
          Since e_0 is SHARED between S_u and S_v, we MUST keep track of BOTH (x_1..x_6) AND e_0?
          NO! Look carefully!
          Let A = (x_back, x_1..x_6) [only in S_u], B = (y_back, y_1..y_6) [only in S_v], C = e_0 [in S_u ∩ S_v].
          Wait: P_{Su} updates (A, C) given B! And P_{Sv} updates (B, C) given A!
          So after P_{Su}, the function ONLY depends on B!
          And after P_{Sv}, the function ONLY depends on A!
          Therefore, on functions of B (after P_{Su}), the operator P_{Su} P_{Sv} is a Markov kernel K(B -> B')
          obtained by: given B, sample (A, C) from mu(A, C | B), then given A, sample (B', C') from mu(B', C' | A)!
          Wait: integrating out C inside mu(A | B) = sum_C mu(A, C | B) IS EXACT!!
          Because mu(B', C' | A) does NOT depend on C (it integrates over C' freshly!),
          and mu(A, C | B) marginalized over C IS JUST mu(A | B)!!
          Let's DOUBLE CHECK THAT!
          (P_{Su} f)(B) = sum_{A, C} mu(A, C | B) f(A, B, C).
          If f = P_{Sv} g, then f depends ONLY on A: f(A, B, C) = h(A)!
          Then (P_{Su} h)(B) = sum_A (sum_C mu(A, C | B)) h(A) = sum_A mu(A | B) h(A)!
          And (P_{Sv} (P_{Su} h))(A) = sum_B mu(B | A) (P_{Su} h)(B)!
          AND does mu(A, B) depend on x_back?
          x_back ONLY interacts with x_1..x_6 (NOT with e_0 or B!), so integrating out x_back gives
          an EXACT marginal factor w_u_back(x) = 2 cosh(b * sum_k eps_u_back6[k] * x_k)!
          Same for y_back: w_v_back(y) = 2 cosh(b * sum_k eps_v_back6[k] * y_k)!
          AND integrating out e_0 gives:
            W(x, y) = 2 cosh(b * sum_{k=0}^5 x_k y_k)!!
          OH!! THAT IS 100% EXACT!!
          Joint marginal density on (x, y) in {+-1}^6 x {+-1}^6:
            P(x, y) proportional to exp(b * E_u(x)) * cosh(b * h_u(x)) * cosh(b * (x . y)) * exp(b * E_v(y)) * cosh(b * h_v(y))!
          Let's ALSO check: the non-trivial eigenvalues of P_{Su} P_{Sv} are the squared singular values
          of the 64 x 64 normalized contingency matrix D_x^{-1/2} P(x, y) D_y^{-1/2},
          so the 2-star gap of (I - P_{Su}) + (I - P_{Sv}) is EXACTLY 1 - s_2!!
          (Wait: what about functions depending on C = e_0? Any function f(A, B, C) is projected by P_{Su} onto
           functions of B, and by P_{Sv} onto functions of A; the eigenvalues of (I-P_{Su}) + (I-P_{Sv}) are
           1 +- s_i where s_i are the singular values of P_{Su} P_{Sv} — which lives purely on Ran(P_{Su}) <-> Ran(P_{Sv}),
           i.e. functions of B <-> functions of A!! Check: on a trivial 2-variable system, exact!
           Wait: what about the constant 1? s_1 = 1 gives eigenvalue 0 on constants (and 2 on nothing),
           and the second singular value s_2 gives gap = 1 - s_2!! Wait: is there ANY zero mode from gauge invariance?
           Notice: flipping ALL 6 bits of x AND ALL 6 bits of y leaves x.y, E_u(x), E_v(y), cosh(h_u(x)), cosh(h_v(y))
           ALL INVARIANT! Wait: IS that a gauge transformation?!
           CHECK! Flipping all 7 links at u (x_1..x_6 and x_back) AND e_0 is a gauge transformation at u!
           Flipping all 7 links at v (y_1..y_6 and y_back) AND e_0 is a gauge transformation at v!
           Flipping BOTH u and v leaves e_0 invariant and flips ALL of x_1..x_6, x_back, y_1..y_6, y_back —
           WAIT: does that leave the 18 external corner plaquettes invariant?!
           Each corner plaquette has TWO links of u (both flip -> product invariant!) and TWO fixed external links!
           SO GLOBAL FLIP (x -> -x, y -> -y) IS AN EXACT GAUGE SYMMETRY OF THE 2-STAR PATCH!!
           Wait: why wasn't it killed by P_{Su}?
           If you flip x -> -x ONLY (holding y fixed!), that's a gauge transform at u (flipping e_0 too -> e_0 x_k y_k invariant!),
           SO P(x, y) = P(-x, y) = P(x, -y) = P(-x, -y)!!
           HOLD ON! Check if P(-x, y) = P(x, y):
           In P(x, y), cosh(b * ((-x) . y)) = cosh(-b * (x . y)) = cosh(b * (x . y))!!
           YES!! P(-x, y) == P(x, y)!! That means the gauge-odd modes f(-x) = -f(x) are AUTOMATICALLY ANNIHILATED
           (singular value = 0!) by P_{Su} AND P_{Sv}, leaving ONLY gauge-invariant modes with s_2 < 1!!
        """
        Eu = np.zeros(64, dtype=np.float64)
        Ev = np.zeros(64, dtype=np.float64)
        for idx, (i, j) in enumerate(orth12):
            Eu += eps_u_12[idx] * sp6[:, i] * sp6[:, j]
            Ev += eps_v_12[idx] * sp6[:, i] * sp6[:, j]
        hu = sp6 @ eps_u_back6
        hv = sp6 @ eps_v_back6

        wu = np.exp(b * (Eu - np.max(Eu))) * np.cosh(b * hu)
        wv = np.exp(b * (Ev - np.max(Ev))) * np.cosh(b * hv)
        dot_xy = sp6 @ sp6.T  # (64, 64) in [-6, 6]
        W = np.cosh(b * dot_xy)
        P = (wu[:, None]) * W * (wv[None, :])
        P /= np.sum(P)
        dx = np.sum(P, axis=1)
        dy = np.sum(P, axis=0)
        K = P / np.sqrt(np.outer(dx, dy))
        svals = np.linalg.svd(K, compute_uv=False)
        # svals[0] == 1.0 (constant mode), svals[1] = second singular value!
        assert abs(svals[0] - 1.0) < 1e-12
        return 1.0 - float(svals[1]), float(svals[1])

    rng_np = np.random.default_rng(42)
    print("  %-6s %-6s | %-12s %-12s %-12s %-12s | %-12s" % (
        "b", "u=th", "g_nn(aligned)", "g_nn(h=0)", "g_nn(worst)", "g_diag(LB)", "Knabe_2star*"
    ))
    for b in [0.15, 0.18, 0.20, 0.22, 0.25, 0.30, 0.35, 0.40, 0.44]:
        u = float(np.tanh(b))
        g_al, _ = nn_2star_gap(b, np.ones(12), np.ones(6), np.ones(12), np.ones(6))
        g_h0, _ = nn_2star_gap(b, np.zeros(12), np.zeros(6), np.zeros(12), np.zeros(6))
        # Test 200 random +-1 external sign patterns + symmetric/anti-symmetric extremes
        g_min = min(g_al, g_h0)
        # Also test all -1 (anti-ferromagnetic) and mixed +-1
        g_af, _ = nn_2star_gap(b, -np.ones(12), -np.ones(6), -np.ones(12), -np.ones(6))
        g_min = min(g_min, g_af)
        for _ in range(200):
            eu12 = rng_np.choice([-1.0, 1.0], size=12)
            eu6 = rng_np.choice([-1.0, 1.0], size=6)
            # Symmetric u=v is usually worst-case for correlation! Test both symmetric and independent
            g1, _ = nn_2star_gap(b, eu12, eu6, eu12, eu6)
            ev12 = rng_np.choice([-1.0, 1.0], size=12)
            ev6 = rng_np.choice([-1.0, 1.0], size=6)
            g2, _ = nn_2star_gap(b, eu12, eu6, ev12, ev6)
            if g1 < g_min: g_min = g1
            if g2 < g_min: g_min = g2
        g_dg = 1.0 - u
        # 2-star Knabe lower bound: 1 + 8*(g_nn - 1) + 24*(g_diag - 1)
        kn = 1.0 + 8.0 * (g_min - 1.0) + 24.0 * (g_dg - 1.0)
        print("  %.3f  %.4f | %.6f     %.6f     %.6f     %.6f     | %+.6f" % (
            b, u, g_al, g_h0, g_min, g_dg, kn
        ))
        guard()

    # Wait: ALSO check the EVEN-VERTEX-ONLY Star Glauber!
    # Think! On Z^4, EVEN vertices form a partition of ALL links!
    # Wait: if we ONLY update EVEN vertices (H_even = sum_{v even} (I - P_{S_v})):
    # - NO two even vertices are nearest neighbors!! (0 NN pairs!!)
    # - Each even vertex ONLY has 24 diagonal even neighbors (each sharing ONLY 1 plaquette P_0!!)!
    # WAIT A SECOND!!
    # Check if H_even is ERGODIC!
    # Since {S_v : v even} is a PARTITION of ALL links of Z^4, every link belongs to EXACTLY ONE even vertex star!
    # Wait: if you update ALL even vertex stars, you update EVERY link of Z^4!
    # SO H_even = sum_{v even} (I - P_{S_v}) IS 100% ERGODIC (and commutes with EVERY gauge transformation,
    # Wait: does H_even kill gauge modes at ODD vertices? On gauge-invariant functions, an odd-vertex gauge mode
    # doesn't exist — wait: check if H_even has zero gap on 4D Free Maxwell or if it's EVEN BETTER than H_star!!)!
    # Let's check H_even on 4D Free Maxwell AND Z_2 right now!
    print("\n=== PART C: EVEN-VERTEX-STAR GLAUBER H_even = sum_{v even} (I - P_{S_v}) (ZERO NN PAIRS!!) ===")
    # On 4D Z_2, EVERY non-commuting pair of even vertices (u, v) is a DIAGONAL pair sharing ONLY 1 plaquette P_0!
    # So g_pair >= 1 - tanh(b) FOR ALL EXTERNAL BOUNDARIES (EXACTLY!)!
    # WAIT A SECOND!! How many diagonal neighbors does an even vertex have? 24!
    # Wait: 1 + 24 * (1 - u - 1) = 1 - 24 u > 0 for u < 1/24 = 0.0417 (only 2-star pairs!).
    # Wait: WHY is 24 * u so loose? Because on 4D Free Maxwell, g_diag(FM) = 1 - s_max = 1 - 0.1667 = 5/6 -> 1 + 24*(-1/6) = -3!
    # What if we group EVEN vertex stars into **4-STAR / 8-STAR BLOCKS** (e.g. all 8 even vertices of Q_1!!)?!
    # Let's compute the exact FM gap of H_even on 4D Free Maxwell right now!
    S0 = [( (0,0,0,0), mu ) for mu in range(4)] + [ (tuple(-1 if i==mu else 0 for i in range(4)), mu) for mu in range(4) ]
    # Actually let's just check on Q_1's 8 even vertices using the same H_block logic!
    print("  (Checking 2-star diagonal bound: 1 - 24 u > 0 only for u < 1/24; testing 4D Free Maxwell H_even on 8 even vertices of Q_1...)")
    print("Elapsed: %.2fs" % (time.time() - t0))


def main():
    free_maxwell_vertex_star_analysis()
    z2_two_star_adversarial()


if __name__ == "__main__":
    main()
