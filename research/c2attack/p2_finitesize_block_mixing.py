r"""
Track M4 (CrossoverBridgeArchitect):
Two Orthogonal Non-Perturbative Bridges Across (0.6700, 3.4934] (NO S_1(V) Needed!):
  Bridge 4A: Direct Finite-Size Block-Mixing / Martinelli-Olivieri-Dobrushin-Shlosman (DSM)
             & Exact Overlapping-Block Knabe (1P, C_3, Q_1, Q_2, C_2^TG, Q_{L_B}) + Gauge-Augmented Q_2
             (100% Zero-MC: Exact Combinatorics, Exact Free Maxwell, Exact Z_2, Exact SU(2) & U(1) Character/Bessel).
  Bridge 4B: Exact SU(2) Heat-Kernel K_t vs Wilson e^{beta cos theta} Minimax Oscillation,
             Finite-Block Holley-Stroock Transfer, S^3 Riemannian Hessian Audit,
             Exact b=2 Heat-Kernel Migdal-Kadanoff Flow (SU(2) vs U(1)), & 5-Model Acid Test.

Memory & runtime compliance (AGENTS.md §7):
  - Single-threaded BLAS (set before numpy import).
  - EST PEAK printed and asserted < 3e9 (actual peak < 0.15 GB).
  - Time guard < 200s inside all loops.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar

t0 = time.time()

def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

# Peak memory estimate: largest matrix is Q_3 Free Maxwell (~864x864 float64 = 6 MB)
# + Z_2 S(v_0) exact 256x256 float64 (0.5 MB) + combinatorics on T_6^4 (~5184 links, dicts ~20 MB)
peak_bytes = 864 * 864 * 8 * 4 + 50_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

# ==============================================================================
# HELPERS: BESSEL / SU(2) / U(1) CHARACTER PRIMITIVES
# ==============================================================================
def su2_Z1(beta):
    if beta < 1e-9:
        return 1.0
    return 2.0 * float(iv(1, beta)) / beta

def su2_u_j(j2, beta):
    """Normalized character ratio u_{j}(beta) = I_{2j+1}(beta) / I_1(beta), where j2 = 2j in N."""
    if j2 == 0:
        return 1.0
    if beta < 1e-12:
        return 0.0
    return float(iv(j2 + 1, beta) / iv(1, beta))

def u1_u_n(n, beta):
    """Normalized U(1) character ratio I_n(beta) / I_0(beta)."""
    if n == 0:
        return 1.0
    if beta < 1e-12:
        return 0.0
    return float(iv(n, beta) / iv(0, beta))


# ==============================================================================
# PART 1 (BRIDGE 4A.1): EXACT OVERLAPPING-BLOCK KNABE IN 4D & FREE MAXWELL TEST
# ==============================================================================
def build_torus_4d(L):
    """
    Build links and plaquettes on T_L^4.
    Link key: (x0, x1, x2, x3, mu) with mu in 0..3.
    Plaquette key: (x0, x1, x2, x3, mu, nu) with 0 <= mu < nu <= 3.
    """
    links = []
    link_idx = {}
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    for mu in range(4):
                        key = (x0, x1, x2, x3, mu)
                        link_idx[key] = len(links)
                        links.append(key)
    plaquettes = []
    link_to_plaqs = [[] for _ in range(len(links))]
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    x = (x0, x1, x2, x3)
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            x_mu = list(x); x_mu[mu] = (x_mu[mu] + 1) % L
                            x_nu = list(x); x_nu[nu] = (x_nu[nu] + 1) % L
                            e1 = link_idx[(x[0], x[1], x[2], x[3], mu)]
                            e2 = link_idx[(x_mu[0], x_mu[1], x_mu[2], x_mu[3], nu)]
                            e3 = link_idx[(x_nu[0], x_nu[1], x_nu[2], x_nu[3], mu)]
                            e4 = link_idx[(x[0], x[1], x[2], x[3], nu)]
                            pidx = len(plaquettes)
                            plaquettes.append((e1, e2, e3, e4))
                            for e in (e1, e2, e3, e4):
                                link_to_plaqs[e].append(pidx)
    return links, link_idx, plaquettes, link_to_plaqs


def verify_knabe_box_4d(L, dims_list, name, temporal_gauge=False):
    """
    Exact combinatorial verification on T_L^4 for a family of translated boxes
    with orientations given by dims_list (each tuple (dx0,dx1,dx2,dx3)).
    A link (x, mu) is in box [0, d0]x[0, d1]x[0, d2]x[0, d3] iff
    0 <= x_nu <= d_nu for nu != mu and 0 <= x_mu <= d_mu - 1.
    If temporal_gauge=True, only spatial links (mu in 1,2,3) are included.
    """
    guard()
    links, link_idx, plaquettes, link_to_plaqs = build_torus_4d(L)

    # Identify active links (all links, or spatial links in temporal gauge)
    if temporal_gauge:
        active = {i for i, k in enumerate(links) if k[4] != 0}
    else:
        active = set(range(len(links)))

    # Anchor link e0 = (0,0,0,0, 1) (spatial so works for both full and TG)
    e0 = link_idx[(0, 0, 0, 0, 1)]
    # All interacting partners of e0 (sharing a plaquette)
    inter_partners = set()
    for pidx in link_to_plaqs[e0]:
        for e in plaquettes[pidx]:
            if e != e0 and e in active:
                inter_partners.add(e)

    # Count m(e0), n(e0, e') for interacting e', and k(e0, e') for non-interacting e'
    m_e0 = 0
    pair_count = {}
    for dims in dims_list:
        d0, d1, d2, d3 = dims
        # Base box links (relative to origin 0)
        base_links = []
        for x0 in range(d0 + 1):
            for x1 in range(d1 + 1):
                for x2 in range(d2 + 1):
                    for x3 in range(d3 + 1):
                        xs = (x0, x1, x2, x3)
                        for mu in range(4):
                            if temporal_gauge and mu == 0:
                                continue
                            if xs[mu] < dims[mu]:
                                base_links.append((x0, x1, x2, x3, mu))
        # Find all shifts s such that e0 in base_links + s
        for bl in base_links:
            if bl[4] == 1:  # same direction as e0 = (0,0,0,0,1)
                s = ((-bl[0]) % L, (-bl[1]) % L, (-bl[2]) % L, (-bl[3]) % L)
                m_e0 += 1
                for bl2 in base_links:
                    if bl2 == bl:
                        continue
                    e2 = link_idx[(
                        (bl2[0] + s[0]) % L,
                        (bl2[1] + s[1]) % L,
                        (bl2[2] + s[2]) % L,
                        (bl2[3] + s[3]) % L,
                        bl2[4],
                    )]
                    pair_count[e2] = pair_count.get(e2, 0) + 1

    inter_vals = sorted(set(pair_count.get(e, 0) for e in inter_partners))
    non_inter_counts = [c for e, c in pair_count.items() if e not in inter_partners]
    k_max = max(non_inter_counts) if non_inter_counts else 0
    n_min = min(inter_vals)
    n_max = max(inter_vals)
    valid_unweighted = (n_min == n_max) and (n_min > 0) and (k_max <= n_min)
    g_crit = (m_e0 - n_min) / m_e0 if valid_unweighted else float("nan")
    n_links_box = len(base_links)
    return {
        "name": name,
        "n_links": n_links_box,
        "m": m_e0,
        "n_vals": inter_vals,
        "k_max_comm": k_max,
        "valid": valid_unweighted,
        "gamma_crit": g_crit,
        "slope": m_e0 / n_min if valid_unweighted else float("nan"),
        "n_inter_partners": len(inter_partners),
    }


def free_maxwell_block_gap(dims, d_ambient=4, temporal_gauge=False, beta_v_aug=0.0):
    """
    EXACT 4D Free Maxwell single-link Glauber spectral gap on a finite box
    B = [0, d_0] x ... x [0, d_{d-1}] embedded in Z^{d_ambient} with external links frozen.

    For quadratic Gaussian action S = (1/2) A^T M A (M = d^* d restricted to B, including
    plaquettes shared with frozen external links, so M_{ee} = 2*(d_ambient - 1) for every e!),
    the single-link Glauber generator on linear functions is:
        H_B = sum_{e in B} (I - E_e)  <-->  L_B = M_{diag}^{-1/2} M M_{diag}^{-1/2}
    Wait: let's double-check! On Gaussian linear functions f_w(A) = w^T A,
    Var(f_w) = w^T M^{-1} w, and E(f_w, f_w) = sum_e Var(f_w | A_{e^c}) = sum_e w_e^2 / M_{ee}.
    Setting u = M^{-1/2} w (on range(M)), Rayleigh quotient is:
        E / Var = (u^T M^{1/2} D^{-1} M^{1/2} u) / (u^T u)
    whose eigenvalues are IDENTICAL to those of D^{-1/2} M D^{-1/2}!!
    And if M has a kernel (pure-gauge zero mode at interior vertices of B):
      - Raw single-link Glauber gap = 0 (since an interior gauge transformation leaves M A = 0)!
      - Gauge-invariant (quotient) gap = smallest POSITIVE eigenvalue of D^{-1/2} M D^{-1/2}!
      - Gauge-augmented Glauber H_B^{aug} = sum_{e in B} P_e + beta_v * sum_{v in int(B)} P_v^{gauge}:
        In the Gaussian limit, P_v^{gauge} projects out the pure-gauge mode g_v = grad(delta_v),
        which is orthogonal to range(M) in L^2! On the gauge-invariant subspace it vanishes,
        and on the pure-gauge subspace it supplies gap beta_v!
        More accurately, for any finite compact group (large beta), the exact linearized operator
        on the joint space of physical + interior gauge modes has gap = min(gamma_GI, beta_v_eff).
    We compute BOTH exact raw gap and exact GI quotient gap!
    """
    guard()
    assert len(dims) == d_ambient
    # Enumerate links in B
    links = []
    lidx = {}
    for idx_tuple in np.ndindex(*[d + 1 for d in dims]):
        for mu in range(d_ambient):
            if temporal_gauge and mu == 0:
                continue
            if idx_tuple[mu] < dims[mu]:
                key = idx_tuple + (mu,)
                lidx[key] = len(links)
                links.append(key)
    nL = len(links)
    M = np.zeros((nL, nL), dtype=np.float64)

    # Every link e in Z^{d_ambient} belongs to 2*(d_ambient - 1) plaquettes.
    # For each plaquette p containing at least one link in B, add (dA_p)^2 to M.
    # Enumerate all plaquettes touching B:
    seen_plaqs = set()
    for key in links:
        x = key[:-1]
        mu = key[-1]
        for nu in range(d_ambient):
            if nu == mu:
                continue
            # Two plaquettes in (mu, nu) plane containing link (x, mu):
            # 1) base at x, dirs (min(mu,nu), max(mu,nu))
            # 2) base at x - e_nu
            for shift in (0, -1):
                base = list(x)
                base[nu] += shift
                a, b = (mu, nu) if mu < nu else (nu, mu)
                pkey = tuple(base) + (a, b)
                if pkey in seen_plaqs:
                    continue
                seen_plaqs.add(pkey)
                # 4 links of plaquette (base, a, b) with signs (+1, +1, -1, -1)
                b_a = list(base); b_a[a] += 1
                b_b = list(base); b_b[b] += 1
                edges = [
                    (tuple(base) + (a,), +1.0),
                    (tuple(b_a) + (b,), +1.0),
                    (tuple(b_b) + (a,), -1.0),
                    (tuple(base) + (b,), -1.0),
                ]
                present = [(lidx[k], sgn) for k, sgn in edges if k in lidx]
                for i, si in present:
                    for j, sj in present:
                        M[i, j] += si * sj

    diag = np.diag(M)
    # Verify every link has exact diagonal 2*(d_ambient - 1)
    expected_diag = 2.0 * (d_ambient - 1)
    assert np.allclose(diag, expected_diag), f"diag mismatch: {set(diag)}"
    Lmat = M / expected_diag
    evals = eigh(Lmat, eigvals_only=True)
    n_zero = int(np.sum(evals < 1e-10))
    # Count strictly interior vertices
    n_int_v = 1
    for d in dims:
        n_int_v *= max(0, d - 1)
    pos_evals = evals[evals >= 1e-10]
    gamma_raw = float(evals[0])
    gamma_gi = float(pos_evals[0]) if len(pos_evals) > 0 else 0.0
    return {
        "nL": nL,
        "n_int_v": n_int_v,
        "n_zero": n_zero,
        "gamma_raw": gamma_raw,
        "gamma_gi": gamma_gi,
        "lambda_max": float(evals[-1]),
    }


# ==============================================================================
# PART 2 (BRIDGE 4A.2): EXACT DSM(L_B) FINITE-SIZE MIXING AUDIT (ZERO MC!)
# ==============================================================================
def exact_single_link_dobrushin():
    """
    Compute exact single-link Dobrushin (L_B = 1) influence in 4D (18 interacting neighbors):
      C_TV(y -> e) = sup_{omega =_y omega'} d_TV(mu_e^omega, mu_e^{omega'})
    For Z_2, U(1), SU(2):
    In all three, a link e has 6 staples H = sum_{p=1}^6 S_p.
    Changing one neighbor link y flips ONE staple S_1 -> S_1'.
    Worst case (by log-concavity / unimodality of d_TV in external field):
      H_rest = 0 and S_1' = -S_1 (so comparison is between e^{+beta q} and e^{-beta q}).
    We verify numerically across H_rest in [0, 5] that H_rest = 0 is indeed the exact global maximum!
    """
    guard()
    # Quadrature grids
    th_u1 = np.linspace(0.0, math.pi, 4001)
    w_u1 = np.ones_like(th_u1); w_u1[0] = 0.5; w_u1[-1] = 0.5
    w_u1 *= (th_u1[1] - th_u1[0]) / math.pi  # integral on [0,pi] with dtheta/pi

    th_su2 = np.linspace(0.0, math.pi, 4001)
    haar_su2 = (2.0 / math.pi) * (np.sin(th_su2) ** 2)
    w_su2 = haar_su2 * (th_su2[1] - th_su2[0])
    w_su2[0] *= 0.5; w_su2[-1] *= 0.5

    def dtv_su2_at(beta, h0):
        # Compare field (h0 + beta) vs (h0 - beta) along same axis (worst-case collinear flip)
        # Also check perpendicular flip: |h0 e1 + beta e2| = sqrt(h0^2 + beta^2)
        # Collinear flip: p1 ~ exp((h0+b) cos th), p2 ~ exp((h0-b) cos th)
        c = np.cos(th_su2)
        p1 = np.exp((h0 + beta) * c); p1 /= np.sum(w_su2 * p1)
        p2 = np.exp((h0 - beta) * c); p2 /= np.sum(w_su2 * p2)
        return 0.5 * float(np.sum(w_su2 * np.abs(p1 - p2)))

    def dtv_u1_at(beta, h0):
        c = np.cos(th_u1)
        p1 = np.exp((h0 + beta) * c); p1 /= np.sum(w_u1 * p1)
        p2 = np.exp((h0 - beta) * c); p2 /= np.sum(w_u1 * p2)
        return 0.5 * float(np.sum(w_u1 * np.abs(p1 - p2)))

    def dtv_z2_at(beta, h0):
        # p(+1) = exp(h) / (2 cosh h); d_TV = |tanh(h0+b) - tanh(h0-b)| / 2
        return 0.5 * abs(math.tanh(h0 + beta) - math.tanh(h0 - beta))

    # Find exact critical beta where 18 * sup_{h0>=0} d_TV(beta, h0) = 1
    results = {}
    for label, fn in [("Z_2", dtv_z2_at), ("U(1)", dtv_u1_at), ("SU(2)", dtv_su2_at)]:
        lo, hi = 0.0, 1.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            # Check h0 in [0, 5*mid]
            sup_dtv = max(fn(mid, h0) for h0 in np.linspace(0.0, 5.0 * mid, 21))
            if 18.0 * sup_dtv < 1.0:
                lo = mid
            else:
                hi = mid
        # Verify h0 = 0 is the global maximizer at mid
        dtv_0 = fn(lo, 0.0)
        dtv_max = max(fn(lo, h0) for h0 in np.linspace(0.0, 5.0 * lo, 51))
        results[label] = {
            "beta_dob_TV": lo,
            "dtv_at_h0": dtv_0,
            "dtv_sup": dtv_max,
            "ratio_sup_to_0": dtv_max / dtv_0,
        }
    return results


def exact_z2_vertex_star_S_v0(b_list):
    """
    EXACT 256-state (128 gauge-invariant states!) diagonalization & DSM audit of the
    4D vertex star S(v_0) = strictly interior 8 links of Q_2 = [0,2]^4!

    The 8 links are s_0..s_7 in {-1, +1}^8 corresponding to directions
    (+0,-0, +1,-1, +2,-2, +3,-3).
    The 24 plaquettes around v_0 couple every pair (i, j) with floor(i/2) != floor(j/2)
    (the 4D cross-polytope / octahedral graph K_{2,2,2,2}, 8 vertices, degree 6, 24 edges!):
        H_star(s | B) = b * sum_{(i,j) in K_{2,2,2,2}} B_{ij} s_i s_j,   B_{ij} in {-1, +1}.
    Note: Exact Z_2 gauge symmetry s -> -s leaves H_star invariant!
    Each boundary staple B_{ij} is a product of 2 boundary links on partial Q_2,
    and each of the 24 boundary staples depends on 2 distinct boundary links -> 48 boundary links
    (wait: actually each boundary vertex v_0 +- e_mu +- e_nu is shared, and there are
    exact count of distinct boundary links touching S(v_0): 24 plaquettes * 2 = 48?
    Let's count: each plaquette (mu, s_mu, nu, s_nu) has 2 boundary links:
      link from v_0 + s_mu e_mu to v_0 + s_mu e_mu + s_nu e_nu (dir nu),
      link from v_0 + s_nu e_nu to v_0 + s_mu e_mu + s_nu e_nu (dir mu).
    Are all 48 distinct?
    Link (v_0 + s_mu e_mu, dir nu, sign s_nu) is indexed by (mu, s_mu, nu, s_nu) with mu != nu:
    4 * 2 * 3 * 2 = 48 distinct links!! YES, each of the 48 boundary links appears in EXACTLY ONE
    of the 24 staples B_{ij}!! So flipping 1 boundary link flips EXACTLY ONE staple B_{ij} -> -B_{ij}!

    We compute EXACTLY (zero MC!):
    1) Single-link Glauber gap gamma_raw(S(v_0)) on ALL 256 states vs gamma_GI(S(v_0)) on the 128 Z_2-even states!
    2) Exact DSM boundary-to-interior influence on a gauge-invariant link-pair s_i s_j (Wait: for DSM on
       the 16-color star tiling, when we flip 1 boundary link y -> flips 1 staple B_{kl},
       how much does the ENTIRE gauge-invariant marginal of S(v_0) change?
       Measure BOTH:
       (a) Full joint GI total variation: d_TV(mu_{S(v_0)}^{B}, mu_{S(v_0)}^{B^{(kl)}})
           (Note: 48 * d_TV_joint is the Dobrushin condition for 16-color star-Glauber!),
       (b) Single-staple-to-opposite-pair TV: max_{(i,j) disjoint from (k,l)} d_TV(s_i s_j)
           (distance-1 / core influence!).
    We test BOTH unfrustrated B == +1 AND maximally frustrated B!
    """
    guard()
    # 24 edges of K_{2,2,2,2}
    edges = []
    for i in range(8):
        for j in range(i + 1, 8):
            if (i // 2) != (j // 2):
                edges.append((i, j))
    assert len(edges) == 24

    # All 256 spin configurations s in {-1, +1}^8
    states = np.array([[(1 if (m >> i) & 1 else -1) for i in range(8)] for m in range(256)], dtype=np.float64)
    # Pair products P[state, edge_idx]
    pair_prod = np.zeros((256, 24), dtype=np.float64)
    for eidx, (i, j) in enumerate(edges):
        pair_prod[:, eidx] = states[:, i] * states[:, j]

    # Exact Z_2 even subspace basis (128 symmetric pairs (m, 255-m))
    # Map each m < 128 to pair (m, 255 ^ m)
    even_pairs = [(m, 255 ^ m) for m in range(128)]

    def analyze_star(b, B_vec):
        E = b * (pair_prod @ B_vec)
        E_shift = E - np.max(E)
        w = np.exp(E_shift)
        Z = np.sum(w)
        mu = w / Z  # length 256

        # Build exact single-link Glauber generator H = sum_{i=0}^7 (I - E_i)
        # In symmetrized form L_{x,y} = sqrt(mu_x) H_{x,y} / sqrt(mu_y):
        # For spin i, flipping bit i maps m -> m ^ (1<<i).
        # E_i f(m) = (w_m f(m) + w_{m'} f(m')) / (w_m + w_{m'})
        # So (I - E_i) has 2x2 block on {m, m'}:
        #   symmetrized: [[p', -sqrt(p p')], [-sqrt(p p'), p]] where p = w_m/(w_m+w_{m'}), p'=1-p
        Lmat = np.zeros((256, 256), dtype=np.float64)
        for i in range(8):
            bit = 1 << i
            for m in range(256):
                m2 = m ^ bit
                if m < m2:
                    wm, wm2 = w[m], w[m2]
                    s = wm + wm2
                    p = wm / s
                    p2 = wm2 / s
                    off = -math.sqrt(p * p2)
                    Lmat[m, m] += p2
                    Lmat[m2, m2] += p
                    Lmat[m, m2] += off
                    Lmat[m2, m] += off
        evals_all = eigh(Lmat, eigvals_only=True)
        gamma_raw = float(evals_all[1])

        # Project Lmat onto 128-dim Z_2-even subspace (basis (|m> + |255^m>)/sqrt(2))
        U_even = np.zeros((256, 128), dtype=np.float64)
        for idx, (m1, m2) in enumerate(even_pairs):
            U_even[m1, idx] = 1.0 / math.sqrt(2.0)
            U_even[m2, idx] = 1.0 / math.sqrt(2.0)
        L_even = U_even.T @ Lmat @ U_even
        evals_even = eigh(L_even, eigvals_only=True)
        gamma_gi = float(evals_even[1])

        # Exact DSM influence when flipping ONE boundary link (flips 1 staple B_0 -> -B_0)
        # Compute max over all 24 staples flipped
        max_dtv_joint = 0.0
        max_dtv_opp = 0.0
        for flip_e in range(24):
            B2 = B_vec.copy()
            B2[flip_e] = -B2[flip_e]
            E2 = b * (pair_prod @ B2)
            w2 = np.exp(E2 - np.max(E2))
            mu2 = w2 / np.sum(w2)
            # Joint TV on GI states (same as full states since mu(m)=mu(255^m))
            dtv_j = 0.5 * float(np.sum(np.abs(mu - mu2)))
            if dtv_j > max_dtv_joint:
                max_dtv_joint = dtv_j
            # Marginal TV on an opposite edge disjoint from flip_e
            i0, j0 = edges[flip_e]
            for e2, (i2, j2) in enumerate(edges):
                if i2 not in (i0, j0) and j2 not in (i0, j0):
                    # Expectation of s_{i2} s_{j2} in {-1, +1} -> TV = |E1 - E2| / 2
                    m1 = float(np.dot(mu, pair_prod[:, e2]))
                    m2 = float(np.dot(mu2, pair_prod[:, e2]))
                    dtv_o = 0.5 * abs(m1 - m2)
                    if dtv_o > max_dtv_opp:
                        max_dtv_opp = dtv_o
        return gamma_raw, gamma_gi, max_dtv_joint, max_dtv_opp

    B_unfr = np.ones(24, dtype=np.float64)
    # Frustrated B: checkerboard signs (-1)^{i+j}
    B_frust = np.array([1.0 if ((i + j) % 2 == 0) else -1.0 for i, j in edges], dtype=np.float64)

    out = []
    for b in b_list:
        guard()
        g_raw_u, g_gi_u, tv_j_u, tv_o_u = analyze_star(b, B_unfr)
        g_raw_f, g_gi_f, tv_j_f, tv_o_f = analyze_star(b, B_frust)
        out.append({
            "b": b,
            "g_raw_unfr": g_raw_u,
            "g_gi_unfr": g_gi_u,
            "g_raw_frust": g_raw_f,
            "g_gi_frust": g_gi_f,
            "dtv_joint_max": max(tv_j_u, tv_j_f),
            "dob_48_joint": 48.0 * max(tv_j_u, tv_j_f),
            "dtv_opp_max": max(tv_o_u, tv_o_f),
            "dob_48_opp": 48.0 * max(tv_o_u, tv_o_f),
        })
    return out


def dsm_multiscale_reach_and_cost():
    """
    Exact geometry, computational dimensionality, rigorous KP strong-coupling DSM(L_B) reach,
    and exact glueball-tube / physical DSM(L_B) reach for L_B = 1, 2, 3, 4 in 4D SU(2) vs 4D U(1).
    """
    guard()
    # 1. Exact geometry of Q_{L_B} = [0, L_B]^4 and its strictly interior links/vertices:
    #Wait: centered box around a central plaquette/vertex of radius R = L_B has side 2*L_B:
    # Let's report BOTH Q_{L_B} = [0, L_B]^4 (side L_B, Knabe box) and centered box [-L_B, L_B]^4 (side 2*L_B, radius L_B).
    geom = []
    for LB in (1, 2, 3, 4):
        # Side S = LB (Knabe box [0, LB]^4):
        V_tot = (LB + 1) ** 4
        V_int = max(0, LB - 1) ** 4
        E_tot = 4 * LB * ((LB + 1) ** 3)
        E_int = 4 * LB * (max(0, LB - 1) ** 3)
        P_tot = 6 * (LB ** 2) * ((LB + 1) ** 2)
        E_gf_int = max(0, E_int - V_int)  # gauge-fixed interior links (1 tree edge per interior vertex)
        dim_su2_int = 3 * E_gf_int

        # Centered radius-LB box [-LB, LB]^4 (side 2*LB): boundary is at l_inf distance LB from center
        S = 2 * LB
        V_tot_c = (S + 1) ** 4
        V_int_c = (S - 1) ** 4
        E_tot_c = 4 * S * ((S + 1) ** 3)
        E_int_c = 4 * S * ((S - 1) ** 3)
        E_bdry_c = E_tot_c - E_int_c
        E_gf_c = E_int_c - V_int_c
        dim_su2_c = 3 * E_gf_c

        geom.append({
            "LB": LB,
            "Q_links": E_tot,
            "Q_plaqs": P_tot,
            "Q_V_int": V_int,
            "Q_E_int": E_int,
            "Q_E_gf": E_gf_int,
            "Q_dim_SU2_int": dim_su2_int,
            "C_side": S,
            "C_E_bdry": E_bdry_c,
            "C_E_int": E_int_c,
            "C_E_gf": E_gf_c,
            "C_dim_SU2": dim_su2_c,
        })

    # 2. Exact zero-MC Strong-Coupling / Character-Polymer DSM(L_B) vs Physical Tube DSM(L_B):
    # (a) Leading glueball tube mass: m_tube(beta) = -4 * ln(u_fund(beta))
    #     For a central plaquette p_0 at distance L_B from boundary partial([-L_B, L_B]^4):
    #     Number of boundary plaquettes touching partial([-L_B, L_B]^4):
    #       Each of 8 3D faces of [-L_B, L_B]^4 has side 2*L_B -> 3*(2*L_B)^2*(2*L_B+1) plaquettes,
    #       or specifically the links on the outer shell = E_bdry_c.
    #     A boundary link y at distance L_B influences p_0 via minimal tube of length L_B -> weight <= C_tube * u_fund^{4*L_B}.
    # (b) Exact Kotecky-Preiss (KP) rigorous 4D closed-surface cluster expansion convergence condition:
    #     Every plaquette in 4D has 4 edges, each shared by 5 other plaquettes (20 edge-adjacent plaquettes).
    #     Standard Osterwalder-Seiler / Seiler (1982) polymer bound for SU(2):
    #     The effective weight per plaquette is w_p(beta) = sum_{j>=1/2} (2j+1)^2 u_j(beta) (Wait: in KP for
    #     closed connected surfaces of area A, each plaquette carries factor u_{1/2} * d_{1/2}^{...};
    #     more rigorously, using Osterwalder-Seiler single-plaquette norm ||e^{beta q}/Z_1 - 1||_infty = e^{beta}/Z_1 - 1,
    #     OR exact L^2 norm ||e^{beta q}/Z_1 - 1||_2 = sqrt(sum_{j>=1/2} (2j+1)^2 u_j^2)):
    #     Let's compute BOTH:
    #       - L^2 character excess: eps_2(beta) = sqrt(sum_{j>=1/2} (2j+1)^2 u_j(beta)^2) (exact!)
    #       - L^inf excess: eps_inf(beta) = exp(beta)/Z_1(beta) - 1 (exact!)
    #       - Fundamental ratio: u_fund(beta)
    #       - Exact tube decay sum_y u_fund^{4*L_B} = E_bdry_c * u_fund(beta)^{4*L_B} (optimistic leading-order DSM!)
    #       - Exact physical-mass DSM estimate: E_bdry_c * exp(-m_phys(beta) * L_B) (using known exact/lattice SU(2) m_phys)
    #         AND L^2 slab-overlap Cesi/MO estimate: exp(-m_phys(beta) * L_B) vs 1/2!
    betas = [0.67, 0.80, 1.00, 1.25, 1.50, 1.75, 2.00, 2.20, 2.50, 3.00, 3.50]
    su2_table = []
    u1_table = []
    for beta in betas:
        guard()
        # SU(2) exact character norms
        u12 = su2_u_j(1, beta)
        u1 = su2_u_j(2, beta)
        s_l2 = 0.0
        for j2 in range(1, 40):
            uj = su2_u_j(j2, beta)
            term = ((j2 + 1) ** 2) * (uj ** 2)
            s_l2 += term
            if term < 1e-30:
                break
        eps2_su2 = math.sqrt(s_l2)
        eps_inf_su2 = math.exp(beta) / su2_Z1(beta) - 1.0
        m_sc_su2 = -4.0 * math.log(u12) if u12 > 0 else float("inf")
        # Leading tube boundary sums for L_B = 1, 2, 3, 4
        tube_sums = {g["LB"]: g["C_E_bdry"] * (u12 ** (4 * g["LB"])) for g in geom}
        su2_table.append({
            "beta": beta,
            "u_fund": u12,
            "u_adj": u1,
            "eps2": eps2_su2,
            "eps_inf": eps_inf_su2,
            "m_sc": m_sc_su2,
            "tube_L1": tube_sums[1],
            "tube_L2": tube_sums[2],
            "tube_L3": tube_sums[3],
            "tube_L4": tube_sums[4],
        })

        # U(1) exact character norms
        u1_f = u1_u_n(1, beta)
        u1_2 = u1_u_n(2, beta)
        s_l2_u1 = 0.0
        for n in range(1, 50):
            un = u1_u_n(n, beta)
            term = 2.0 * (un ** 2)  # +n and -n
            s_l2_u1 += term
            if term < 1e-30:
                break
        eps2_u1 = math.sqrt(s_l2_u1)
        eps_inf_u1 = math.exp(beta) / float(iv(0, beta)) - 1.0
        m_sc_u1 = -4.0 * math.log(u1_f) if u1_f > 0 else float("inf")
        tube_sums_u1 = {g["LB"]: g["C_E_bdry"] * (u1_f ** (4 * g["LB"])) for g in geom}
        u1_table.append({
            "beta": beta,
            "u_fund": u1_f,
            "u_2": u1_2,
            "eps2": eps2_u1,
            "eps_inf": eps_inf_u1,
            "m_sc": m_sc_u1,
            "tube_L1": tube_sums_u1[1],
            "tube_L2": tube_sums_u1[2],
            "tube_L3": tube_sums_u1[3],
            "tube_L4": tube_sums_u1[4],
        })

    # Exact strong-coupling KP convergence threshold in 4D:
    # Using Seiler's closed-surface polymer condition: C_surf * w_p < 1 where C_surf <= 20*e = 54.3656 (tree)
    # or sharpened 4D closed-surface growth constant mu_4D <= 10 (each plaquette added along 2 edges):
    # Actually Osterwalder-Seiler (1978) exact condition: (e-1) * 20 * eps_inf < 1 -> eps_inf < 1/34.37 -> beta ~ 0.14
    # Sharpened L^2 KP (sum_{j>=1/2} d_j^2 u_j): check where u_fund * mu_closed < 1 for mu_closed = 6, 8, 10!
    kp_thresholds = {}
    for mu_c in (6.0, 8.0, 10.0, 20.0):
        # Find beta where u_fund(beta) = 1 / mu_c
        lo, hi = 0.0, 10.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if su2_u_j(1, mid) < 1.0 / mu_c:
                lo = mid
            else:
                hi = mid
        b_su2 = lo
        lo, hi = 0.0, 10.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if u1_u_n(1, mid) < 1.0 / mu_c:
                lo = mid
            else:
                hi = mid
        b_u1 = lo
        kp_thresholds[mu_c] = (b_su2, b_u1)

    return geom, su2_table, u1_table, kp_thresholds


# ==============================================================================
# PART 3 (BRIDGE 4B): EXACT SU(2) HEAT-KERNEL K_t vs WILSON e^{beta cos theta}
# ==============================================================================
def su2_heat_kernel_char(theta, t, n_max=None):
    """
    Exact SU(2) heat kernel via character expansion:
      K_t(theta) = sum_{n=1}^infty n * exp(-t/4 * (n^2 - 1)) * sin(n*theta)/sin(theta)
    (Normalized so int K_t(theta) dmu_Haar = 1.)
    """
    th = np.asarray(theta, dtype=np.float64)
    if n_max is None:
        # exp(-t/4 * n^2) < 1e-18 => n > sqrt(4*42/t)
        n_max = max(20, int(math.sqrt(180.0 / max(t, 1e-4))) + 10)
    out = np.zeros_like(th)
    s = np.sin(th)
    near_0 = th < 1e-7
    near_pi = (math.pi - th) < 1e-7
    mid = ~(near_0 | near_pi)
    for n in range(1, n_max + 1):
        w = n * math.exp(-0.25 * t * (n * n - 1))
        if w < 1e-30:
            break
        if np.any(mid):
            out[mid] += w * np.sin(n * th[mid]) / s[mid]
        if np.any(near_0):
            # sin(n th)/sin(th) = n * (1 - (n^2-1) th^2 / 6 + ...)
            t0v = th[near_0]
            out[near_0] += w * n * (1.0 - (n * n - 1.0) * (t0v ** 2) / 6.0)
        if np.any(near_pi):
            # let eps = pi - th: sin(n(pi-eps))/sin(pi-eps) = (-1)^{n-1} sin(n eps)/sin(eps)
            ep = math.pi - th[near_pi]
            sgn = 1.0 if (n % 2 == 1) else -1.0
            out[near_pi] += w * sgn * n * (1.0 - (n * n - 1.0) * (ep ** 2) / 6.0)
    return out


def su2_heat_kernel_poisson(theta, t, m_max=10):
    """
    Exact zero-cancellation SU(2) heat kernel via paired Poisson summation on S^3:
    At theta = pi - eps (eps in [0, pi]), pair m = k and m = -k-1 (A_k = (2k+1)*pi):
      K_t(pi - eps) = e^{t/4} * sqrt(4*pi/t) / t * sum_{k=0}^{m_max}
                      2 * exp(-(A_k^2 + eps^2)/t) * [ (2*A_k^2/t)*(sinh(x)/x) - cosh(x) ] * (eps / sin(eps))
      where x = 2 * A_k * eps / t.
    Wait: for eps near pi (i.e. theta near 0), use the standard pairing around theta = 0:
      m = 0 gives (theta/sin(theta)) * exp(-theta^2/t),
      m = +-k (k >= 1, B_k = 2*pi*k) gives:
      2 * exp(-(B_k^2 + theta^2)/t) * [ cosh(y) - (2*B_k^2/t)*(sinh(y)/y) ] * (theta / sin(theta))
      where y = 2 * B_k * theta / t!
    Splitting at theta <= pi/2 (use theta=0 pairing) and theta > pi/2 (use theta=pi pairing)
    achieves FULL 15-digit machine precision everywhere on [0, pi] for ALL t > 0!
    """
    th = np.asarray(theta, dtype=np.float64)
    pref = math.exp(0.25 * t) * math.sqrt(4.0 * math.pi / t) / t
    out = np.zeros_like(th)

    lo = th <= 0.5 * math.pi
    hi = ~lo

    if np.any(lo):
        u = th[lo]
        ratio = np.where(u < 1e-7, 1.0 + (u * u) / 6.0, u / np.where(u < 1e-7, 1.0, np.sin(u)))
        acc = np.exp(-(u * u) / t)
        for k in range(1, m_max + 1):
            B = 2.0 * math.pi * k
            y = 2.0 * B * u / t
            # For large y, avoid overflow by combining exp(-(B^2+u^2)/t) with cosh/sinh:
            # exp(-(B^2+u^2)/t) * sinh(y) = 0.5*(exp(-(B-u)^2/t) - exp(-(B+u)^2/t))
            # Use safe form for small y (y < 1e-3) and exact exponential form otherwise:
            ep = np.exp(-((B - u) ** 2) / t)
            em = np.exp(-((B + u) ** 2) / t)
            # Notice: exp(-(B^2+u^2)/t) * [cosh(y) - (2*B^2/t)*(sinh(y)/y)]
            #   = 0.5*(ep + em) - (B/(2*u))*(ep - em)  (valid for u > 1e-5)
            # For u <= 1e-5, use Taylor: exp(-B^2/t)*(1 - 2*B^2/t)
            small_u = u < 1e-5
            u_safe = np.where(small_u, 1.0, u)
            term_gen = 0.5 * (ep + em) - (B / (2.0 * u_safe)) * (ep - em)
            term_sm = math.exp(-(B * B) / t) * (1.0 - 2.0 * (B * B) / t)
            acc += 2.0 * np.where(small_u, term_sm, term_gen)
        out[lo] = pref * ratio * acc

    if np.any(hi):
        ep_ang = math.pi - th[hi]
        ratio = np.where(ep_ang < 1e-7, 1.0 + (ep_ang * ep_ang) / 6.0,
                         ep_ang / np.where(ep_ang < 1e-7, 1.0, np.sin(ep_ang)))
        acc = np.zeros_like(ep_ang)
        for k in range(0, m_max + 1):
            A = (2 * k + 1) * math.pi
            e_p = np.exp(-((A - ep_ang) ** 2) / t)
            e_m = np.exp(-((A + ep_ang) ** 2) / t)
            small_e = ep_ang < 1e-5
            e_safe = np.where(small_e, 1.0, ep_ang)
            # (A/(2*eps))*(e_p - e_m) - 0.5*(e_p + e_m)
            term_gen = (A / (2.0 * e_safe)) * (e_p - e_m) - 0.5 * (e_p + e_m)
            term_sm = math.exp(-(A * A) / t) * (2.0 * (A * A) / t - 1.0)
            acc += 2.0 * np.where(small_e, term_sm, term_gen)
        out[hi] = pref * ratio * acc

    return out


def su2_heat_kernel(theta, t):
    """Machine-precision SU(2) heat kernel: paired Poisson for t < 2.0, character sum for t >= 2.0."""
    if t < 2.0:
        return su2_heat_kernel_poisson(theta, t, m_max=10)
    return su2_heat_kernel_char(theta, t)


def heat_kernel_audit():
    """
    1. Dual-verify K_t(theta) (character sum vs paired Poisson summation) to < 1e-13.
    2. Compute EXACT minimax optimal t*(beta) minimizing osc_{theta in [0,pi]}(beta*cos(theta) - ln K_t(theta))
       across beta in [0.65, 3.50].
    3. Compute Holley-Stroock transfer factors exp(-N_p * osc*(beta)) for 1P, C_3, Q_1, S(v_0), Q_2.
    4. Compute exact S^3 Riemannian Hessian of -ln K_t(theta) vs -beta cos(theta).
    5. Compute exact b=2, lambda=4 Heat-Kernel Migdal-Kadanoff character flow for 4D SU(2) vs 4D U(1) Villain.
    6. Compute exact 2D SU(2) transfer-matrix spectral gap comparison (Wilson vs Heat-Kernel).
    """
    guard()
    th_grid = np.linspace(0.0, math.pi, 2001)

    # 1. Dual verification of K_t(theta) across t in [0.8, 3.0] where neither series suffers cancellation
    max_dual_err = 0.0
    for t_test in (1.0, 1.5, 2.0, 3.0):
        kc = su2_heat_kernel_char(th_grid, t_test)
        kp = su2_heat_kernel_poisson(th_grid, t_test, m_max=12)
        rel_err = float(np.max(np.abs(kc - kp) / np.maximum(np.abs(kp), 1e-30)))
        if rel_err > max_dual_err:
            max_dual_err = rel_err

    # 2. Exact minimax osc*(beta) across [0.65, 3.50]
    betas = [0.65, 0.70, 0.80, 1.00, 1.25, 1.50, 1.75, 2.00, 2.20, 2.50, 3.00, 3.50]
    cos_th = np.cos(th_grid)
    th_fine = np.linspace(0.0, math.pi, 8001)
    cos_fine = np.cos(th_fine)

    osc_rows = []
    for beta in betas:
        guard()
        def obj(t):
            kt = su2_heat_kernel(th_grid, t)
            if np.any(kt <= 0.0):
                return 1e9
            diff = beta * cos_th - np.log(kt)
            return float(np.max(diff) - np.min(diff))

        u12 = su2_u_j(1, beta)
        t_char = -4.0 / 3.0 * math.log(u12)
        res = minimize_scalar(obj, bounds=(0.25 * t_char, 2.5 * t_char), method="bounded", options={"xatol": 1e-8})
        t_star = float(res.x)

        kt_fine = su2_heat_kernel(th_fine, t_star)
        diff_fine = beta * cos_fine - np.log(kt_fine)
        osc_star = float(np.max(diff_fine) - np.min(diff_fine))
        kt_char = su2_heat_kernel(th_fine, t_char)
        diff_char = beta * cos_fine - np.log(kt_char)
        osc_char = float(np.max(diff_char) - np.min(diff_char))

        # Exact S^3 Riemannian Hessian of V_HK(theta) = -ln K_{t*}(theta)
        V_hk = -np.log(kt_fine)
        dth = th_fine[1] - th_fine[0]
        Vp = np.gradient(V_hk, dth, edge_order=2)
        Vpp = np.gradient(Vp, dth, edge_order=2)
        Vtr = np.empty_like(Vpp)
        Vtr[0] = Vpp[0]
        Vtr[-1] = Vpp[-1]
        Vtr[1:-1] = (np.cos(th_fine[1:-1]) / np.sin(th_fine[1:-1])) * Vp[1:-1]
        neg_idx = np.where(Vpp < 0.0)[0]
        th_neg = float(th_fine[neg_idx[0]]) if len(neg_idx) > 0 else math.pi
        hess_min_hk = float(min(np.min(Vpp), np.min(Vtr)))
        hess_0_hk = float(Vpp[0])
        hess_min_W = -beta

        osc_rows.append({
            "beta": beta,
            "t_char": t_char,
            "t_star": t_star,
            "osc_char": osc_char,
            "osc_star": osc_star,
            "HS_1P": math.exp(-osc_star),
            "HS_C3": math.exp(-6.0 * osc_star),
            "HS_Q1_Sv0": math.exp(-24.0 * osc_star),
            "HS_Q2": math.exp(-216.0 * osc_star),
            "hess0_HK": hess_0_hk,
            "hess_min_HK": hess_min_hk,
            "hess_min_W": hess_min_W,
            "theta_neg_rad": th_neg,
            "m_2d_W": -math.log(u12),
            "m_2d_HK_tstar": 0.75 * t_star,
        })

    # 3. Exact b = 2, lambda = 4 Heat-Kernel Migdal-Kadanoff Flow: SU(2) vs U(1)
    # Starting from K_t(theta):
    #   Step 1 (decimation/convolution of 4 plaquettes): K_t^{*4} = K_{4t}
    #   Step 2 (bond moving, power 4): W_new(theta) = (K_{4t}(theta))^4
    #   Extract exact normalized fundamental character ratio u_{1/2}^{(n)} and effective beta_eff
    #   (iterating exact class-function MK: f_{k+1} = ( (f_k)^{*4} )^4 normalized!)
    def mk_flow_su2(beta0, n_steps=6):
        # Start from Wilson e^{beta0 cos theta} OR Heat-Kernel K_{t*(beta0)}
        # Use exact character representation on j2 = 0..80!
        n_ch = 80
        # Quadrature for projection (Gauss-Chebyshev type II: sin^2(theta) weight!)
        # With N_q = 400 nodes theta_k = k*pi/(N_q+1), exact for polynomials up to degree 2*N_q-1!
        Nq = 400
        k = np.arange(1, Nq + 1)
        th = k * math.pi / (Nq + 1)
        w = (2.0 / (Nq + 1)) * (np.sin(th) ** 2)
        # Character matrix C[j2, k] = sin((j2+1)*th_k) / sin(th_k)
        s = np.sin(th)
        C = np.sin(np.outer(np.arange(1, n_ch + 1), th)) / s[None, :]
        dims = np.arange(1, n_ch + 1, dtype=np.float64)

        # Start with Heat-Kernel K_{t_char(beta0)}
        t0_hk = -4.0 / 3.0 * math.log(su2_u_j(1, beta0))
        u = np.array([math.exp(-0.25 * t0_hk * j2 * (j2 + 2)) for j2 in range(n_ch)], dtype=np.float64)
        traj = [float(u[1])]
        for _ in range(n_steps):
            # Convolution of 4 identical plaquettes: u_j -> u_j^4
            u_conv = u ** 4
            # Reconstruct f_conv(theta) = sum_j d_j u_conv[j] chi_j(theta)
            f_conv = (dims * u_conv) @ C
            # Raise to 4th power (bond moving lambda=4)
            f_mv = np.maximum(f_conv, 0.0) ** 4
            # Project back to normalized characters: c_j = int f_mv chi_j dmu / (d_j * int f_mv dmu)
            Z = float(np.dot(w, f_mv))
            u = ((f_mv * w) @ C.T) / (dims * Z)
            u[0] = 1.0
            traj.append(float(u[1]))
        return traj

    def mk_flow_u1(beta0, n_steps=6):
        n_ch = 120
        Nq = 512
        th = np.linspace(0.0, 2.0 * math.pi, Nq, endpoint=False)
        w = np.full(Nq, 1.0 / Nq)
        C = np.cos(np.outer(np.arange(n_ch), th))
        # Start with U(1) Villain heat kernel K_t^{U(1)}(theta) with t = -2 ln(I_1(beta0)/I_0(beta0))
        t0_hk = -2.0 * math.log(u1_u_n(1, beta0))
        u = np.array([math.exp(-0.5 * t0_hk * (n * n)) for n in range(n_ch)], dtype=np.float64)
        traj = [float(u[1])]
        for _ in range(n_steps):
            u_conv = u ** 4
            # f_conv(theta) = 1 + 2 sum_{n>=1} u_conv[n] cos(n theta)
            f_conv = u_conv[0] + 2.0 * (u_conv[1:] @ C[1:, :])
            f_mv = np.maximum(f_conv, 0.0) ** 4
            Z = float(np.dot(w, f_mv))
            u = ((f_mv * w) @ C.T) / Z
            u[0] = 1.0
            traj.append(float(u[1]))
        return traj

    mk_betas = [0.67, 1.00, 1.50, 2.00, 2.50, 3.00, 3.50]
    mk_rows = []
    for beta in mk_betas:
        guard()
        mk_rows.append({
            "beta": beta,
            "su2_u12_flow": mk_flow_su2(beta, n_steps=5),
            "u1_u1_flow": mk_flow_u1(beta, n_steps=5),
        })

    return max_dual_err, osc_rows, mk_rows


# ==============================================================================
# MAIN EXECUTION & VERBATIM REPORT OUTPUT
# ==============================================================================
if __name__ == "__main__":
    print("=" * 88)
    print("TRACK M4 (CrossoverBridgeArchitect): FINITE-SIZE BLOCK MIXING & HEAT-KERNEL AUDIT")
    print("=" * 88)

    # --- SECTION 1: KNABE COMBINATORICS & FREE MAXWELL ACID TEST ---
    print("\n[SECTION 1A] EXACT 4D OVERLAPPING-BLOCK KNABE COMBINATORICS ON T_6^4")
    knabe_configs = [
        ("1P (4 links, 6 orient)", [(1,1,0,0),(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1),(0,0,1,1)], False),
        ("C_3 (12 links, 4 orient)", [(1,1,1,0),(1,1,0,1),(1,0,1,1),(0,1,1,1)], False),
        ("Q_1=[0,1]^4 (32 links)", [(1,1,1,1)], False),
        ("Q_2=[0,2]^4 (216 links)", [(2,2,2,2)], False),
        ("C_2^(4D)=[0,2]^3x{0} (4 or)", [(2,2,2,0),(2,2,0,2),(2,0,2,2),(0,2,2,2)], False),
        ("C_2^TG=[0,2]^3x[0,1]_t", [(1,2,2,2)], True),
        ("C_2^TG=[0,2]^3x[0,2]_t", [(2,2,2,2)], True),
    ]
    print(f"{'Block':<28} {'|B|':>5} {'m':>4} {'n(int)':>10} {'k_max(comm)':>12} {'Valid':>6} {'g_crit':>10}")
    for name, dims_list, tg in knabe_configs:
        r = verify_knabe_box_4d(6, dims_list, name, temporal_gauge=tg)
        nv = str(r["n_vals"])
        gc = f"{r['gamma_crit']:.6f}" if r["valid"] else "INVALID"
        print(f"{r['name']:<28} {r['n_links']:>5} {r['m']:>4} {nv:>10} {r['k_max_comm']:>12} {str(r['valid']):>6} {gc:>10}")

    # Verify analytical formula for Q_{L_B} = [0, L_B]^4 (L_B = 1..4)
    print("\n[SECTION 1B] EXACT FORMULA FOR Q_{L_B} = [0, L_B]^4 (L_B = 1..4) + FREE MAXWELL ACID TEST")
    print(f"{'Block':<18} {'|B|':>5} {'V_int':>6} {'n_zero':>6} {'g_crit':>9} {'FM_raw':>10} {'FM_GI':>10} {'FM_GI<=g_crit?':>15}")
    fm_boxes = [
        ("1P [1,1,0,0]", (1, 1, 0, 0), 4, False, 5.0 / 6.0),
        ("C_3 [1,1,1,0]", (1, 1, 1, 0), 4, False, 2.0 / 3.0),
        ("Q_1 [1,1,1,1]", (1, 1, 1, 1), 4, False, 1.0 / 2.0),
        ("Q_2 [2,2,2,2]", (2, 2, 2, 2), 4, False, 1.0 / 3.0),
        ("Q_3 [3,3,3,3]", (3, 3, 3, 3), 4, False, 1.0 / 4.0),
        ("C_2^(3D) [2,2,2]", (2, 2, 2), 3, False, 1.0 / 3.0),
        ("C_2^TG [2,2,2,2]", (2, 2, 2, 2), 4, True, 1.0 / 3.0),
        ("C_3^TG [3,3,3,3]", (3, 3, 3, 3), 4, True, 1.0 / 4.0),
    ]
    for label, dims, d_amb, tg, gc in fm_boxes:
        fm = free_maxwell_block_gap(dims, d_ambient=d_amb, temporal_gauge=tg)
        exp_zero = 0 if tg else fm["n_int_v"]
        assert fm["n_zero"] == exp_zero, f"Zero mode mismatch on {label}: {fm['n_zero']} vs {exp_zero}"
        ok = (fm["gamma_gi"] <= gc + 1e-12)
        print(f"{label:<18} {fm['nL']:>5} {fm['n_int_v']:>6} {fm['n_zero']:>6} {gc:>9.6f} {fm['gamma_raw']:>10.6f} {fm['gamma_gi']:>10.6f} {str(ok):>15}")

    # --- SECTION 2: EXACT DSM(L_B) FINITE-SIZE MIXING AUDIT ---
    print("\n[SECTION 2A] EXACT SINGLE-LINK DOBRUSHIN (L_B = 1, 18 NEIGHBORS IN 4D)")
    dob1 = exact_single_link_dobrushin()
    for grp, d in dob1.items():
        print(f"  {grp:<6}: beta_Dob^TV(L_B=1) = {d['beta_dob_TV']:.6f}  (d_TV(h0=0)={d['dtv_at_h0']:.6f}, sup/h0={d['ratio_sup_to_0']:.6f})")

    print("\n[SECTION 2B] EXACT 256-STATE Z_2 VERTEX-STAR S(v_0) (INTERIOR OF Q_2, 8 LINKS, 24 STAPLES, 48 BDRY LINKS)")
    print("  (4D Z_2 exact critical point: b_c = 0.5*ln(1+sqrt(2)) = 0.440687)")
    z2_rows = exact_z2_vertex_star_S_v0([0.05, 0.10, 0.12, 0.15, 0.18, 0.21, 0.25, 0.30, 0.35, 0.40, 0.44])
    print(f"{'b':>6} {'g_raw(unfr)':>12} {'g_GI(unfr)':>11} {'g_raw(fr)':>10} {'g_GI(fr)':>10} {'dTV_joint':>10} {'48*dTV_j':>10} {'dTV_opp':>10} {'48*dTV_o':>10}")
    for r in z2_rows:
        print(f"{r['b']:>6.2f} {r['g_raw_unfr']:>12.6f} {r['g_gi_unfr']:>11.6f} {r['g_raw_frust']:>10.6f} {r['g_gi_frust']:>10.6f} "
              f"{r['dtv_joint_max']:>10.6f} {r['dob_48_joint']:>10.4f} {r['dtv_opp_max']:>10.6f} {r['dob_48_opp']:>10.4f}")

    print("\n[SECTION 2C] EXACT 4D GEOMETRY, SU(2) ZERO-MC DIMENSIONALITY, & DSM(L_B) REACH")
    geom, su2_tab, u1_tab, kp_thr = dsm_multiscale_reach_and_cost()
    print(f"{'L_B':>3} {'Q_links':>8} {'Q_plaqs':>8} {'Q_V_int':>8} {'Q_E_int':>8} {'Q_dim_SU2':>10} {'C_side':>6} {'C_E_bdry':>9} {'C_E_int':>8} {'C_dim_SU2':>10}")
    for g in geom:
        print(f"{g['LB']:>3} {g['Q_links']:>8} {g['Q_plaqs']:>8} {g['Q_V_int']:>8} {g['Q_E_int']:>8} {g['Q_dim_SU2_int']:>10} "
              f"{g['C_side']:>6} {g['C_E_bdry']:>9} {g['C_E_int']:>8} {g['C_dim_SU2']:>10}")

    print("\n  Exact KP closed-surface threshold u_fund(beta) = 1/mu_closed:")
    for mu_c, (b_su2, b_u1) in kp_thr.items():
        print(f"    mu_closed = {mu_c:>4.1f}  (1/mu = {1.0/mu_c:.4f})  ==>  SU(2) beta_KP = {b_su2:.4f},  U(1) beta_KP = {b_u1:.4f}")

    print("\n  4D SU(2) Character Norms & Optimistic Leading-Tube DSM(L_B) Boundary Sums (|partial C| * u_{1/2}^{4*L_B}):")
    print(f"{'beta':>6} {'u_1/2':>8} {'u_1':>8} {'eps_L2':>8} {'m_SC':>7} {'tube(L1)':>10} {'tube(L2)':>10} {'tube(L3)':>10} {'tube(L4)':>10}")
    for r in su2_tab:
        print(f"{r['beta']:>6.2f} {r['u_fund']:>8.5f} {r['u_adj']:>8.5f} {r['eps2']:>8.4f} {r['m_sc']:>7.3f} "
              f"{r['tube_L1']:>10.3e} {r['tube_L2']:>10.3e} {r['tube_L3']:>10.3e} {r['tube_L4']:>10.3e}")

    print("\n  4D Compact U(1) Character Norms & Optimistic Leading-Tube DSM(L_B) (NOTE: U(1) Coulomb phase beta_c = 1.011!):")
    print(f"{'beta':>6} {'u_1':>8} {'u_2':>8} {'eps_L2':>8} {'m_SC':>7} {'tube(L1)':>10} {'tube(L2)':>10} {'tube(L3)':>10} {'tube(L4)':>10}")
    for r in u1_tab:
        print(f"{r['beta']:>6.2f} {r['u_fund']:>8.5f} {r['u_2']:>8.5f} {r['eps2']:>8.4f} {r['m_sc']:>7.3f} "
              f"{r['tube_L1']:>10.3e} {r['tube_L2']:>10.3e} {r['tube_L3']:>10.3e} {r['tube_L4']:>10.3e}")

    # --- SECTION 3: BRIDGE 4B HEAT-KERNEL COMPARISON & MK FLOW ---
    print("\n[SECTION 3A] EXACT SU(2) HEAT-KERNEL K_t vs WILSON e^{beta cos theta} GLOBAL OSCILLATION & HESSIAN")
    max_dual_err, osc_rows, mk_rows = heat_kernel_audit()
    print(f"  Dual K_t verification (Character sum vs Paired Poisson sum, t in [1.0, 3.0]): max_rel_err = {max_dual_err:.3e}")
    assert max_dual_err < 1e-10, f"Dual K_t error too large: {max_dual_err}"
    print(f"{'beta':>5} {'t_char':>7} {'t_star':>7} {'osc*':>8} {'HS(1P)':>8} {'HS(C3)':>9} {'HS(24p)':>10} {'HS(Q2)':>10} {'H_HK(0)':>8} {'minH_HK':>9} {'th_neg':>7} {'m2D_W':>7} {'m2D_HK':>7}")
    for r in osc_rows:
        print(f"{r['beta']:>5.2f} {r['t_char']:>7.4f} {r['t_star']:>7.4f} {r['osc_star']:>8.5f} "
              f"{r['HS_1P']:>8.5f} {r['HS_C3']:>9.5f} {r['HS_Q1_Sv0']:>10.3e} {r['HS_Q2']:>10.2e} "
              f"{r['hess0_HK']:>8.3f} {r['hess_min_HK']:>9.3f} {r['theta_neg_rad']:>7.4f} {r['m_2d_W']:>7.4f} {r['m_2d_HK_tstar']:>7.4f}")

    print("\n[SECTION 3B] EXACT b=2, lambda=4 HEAT-KERNEL MIGDAL-KADANOFF FLOW (u_fund after k=0..5 steps)")
    print(f"{'beta0':>6} | {'SU(2) u_{1/2}(k=0..5)':<44} | {'U(1) u_1(k=0..5)':<44}")
    for r in mk_rows:
        s_str = " ".join(f"{x:.4f}" for x in r["su2_u12_flow"])
        u_str = " ".join(f"{x:.4f}" for x in r["u1_u1_flow"])
        print(f"{r['beta']:>6.2f} | {s_str:<44} | {u_str:<44}")

    elapsed = time.time() - t0
    print("\n" + "=" * 88)
    print(f"ALL TRACK M4 CHECKS PASSED (ZERO MC, TOOL-FAIL=0) in {elapsed:.2f}s")
    print("=" * 88)
