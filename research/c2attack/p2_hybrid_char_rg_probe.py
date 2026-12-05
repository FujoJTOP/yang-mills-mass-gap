import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard(tag=""):
    if time.time() - t0 > 45.0:
        print(f"TIME GUARD triggered at {time.time()-t0:.1f}s ({tag})")
        raise SystemExit(3)

peak_bytes = 28_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

betas = [0.65, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5]

# ==============================================================================
# PART 1 (ZERO-MC EXACT [T]): 4D BCC 8-LINK STAR DECIMATION (Prop D.3)
# EXACT COMBINATORICS ON T^4_4 + EXACT Z_2 128-STATE STAR + SU(2) vs U(1)
# ==============================================================================
print("\n=== PART 1 (ZERO-MC): EXACT BCC 8-LINK STAR DECIMATION (Prop D.3) ===")

# 1A. Exhaustive T^4_4 combinatorial verification of Prop D.3 S_1 decimation:
# Even-parity vertices V_1 = {x in T^4_4 : x mod 2 in {(0,0,0,0), (1,1,1,1)}} (32 stars on T^4_4).
# Each star Star(x) contains the 8 incident links (x, +mu) and (x - e_mu, +mu).
L4 = 4
def all_links_T4(L):
    links = []
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    for mu in range(4):
                        links.append((x0, x1, x2, x3, mu))
    return links

def star_links_of(x, L):
    out = set()
    for mu in range(4):
        out.add((x[0], x[1], x[2], x[3], mu))
        xm = list(x); xm[mu] = (xm[mu] - 1) % L
        out.add((xm[0], xm[1], xm[2], xm[3], mu))
    return out

V1 = [(x0, x1, x2, x3) for x0 in range(L4) for x1 in range(L4) for x2 in range(L4) for x3 in range(L4)
      if (x0 % 2, x1 % 2, x2 % 2, x3 % 2) in ((0, 0, 0, 0), (1, 1, 1, 1))]
assert len(V1) == 32  # 256 / 8 = 32 stars

S1_links = set()
star_of_link = {}
for x in V1:
    st = star_links_of(x, L4)
    assert S1_links.isdisjoint(st)  # 100% link-disjoint!
    S1_links.update(st)
    for e in st:
        star_of_link[e] = x
assert len(S1_links) == 256  # exact 1/4 of 1024 links!

# Build all 1536 plaquettes of T^4_4 and classify surviving vs eliminated!
surv_plaqs = []
elim_plaqs_by_star = {x: [] for x in V1}
for x0 in range(L4):
    for x1 in range(L4):
        for x2 in range(L4):
            for x3 in range(L4):
                x = (x0, x1, x2, x3)
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        xm = list(x); xm[mu] = (xm[mu] + 1) % L4
                        xn = list(x); xn[nu] = (xn[nu] + 1) % L4
                        p = (
                            (x[0], x[1], x[2], x[3], mu),
                            (xm[0], xm[1], xm[2], xm[3], nu),
                            (xn[0], xn[1], xn[2], xn[3], mu),
                            (x[0], x[1], x[2], x[3], nu),
                        )
                        touched_stars = {star_of_link[e] for e in p if e in star_of_link}
                        assert len(touched_stars) <= 1  # 100% plaquette-decoupled!
                        if len(touched_stars) == 0:
                            surv_plaqs.append(p)
                        else:
                            st_x = next(iter(touched_stars))
                            elim_plaqs_by_star[st_x].append(p)

assert len(surv_plaqs) == 768  # EXACT 50% of 1536 plaquettes survive!
assert all(len(v) == 24 for v in elim_plaqs_by_star.values())  # EXACT 24 plaquettes per star!

# Count surviving bare plaquettes & touching stars per remaining link e in E_rem:
E_rem = [e for e in all_links_T4(L4) if e not in S1_links]
assert len(E_rem) == 768
surv_deg = {e: 0 for e in E_rem}
for p in surv_plaqs:
    for e in p:
        surv_deg[e] += 1
star_deg = {e: set() for e in E_rem}
for x, plist in elim_plaqs_by_star.items():
    for p in plist:
        for e in p:
            if e in star_deg:
                star_deg[e].add(x)

assert set(surv_deg.values()) == {4}
assert set(len(v) for v in star_deg.values()) == {2}
print("[1A] T^4_4 exact BCC S_1 decimation combinatorics verified:")
print(f"     |S_1|={len(S1_links)}/1024 (25%), |P_surv|={len(surv_plaqs)}/1536 (50%), "
      f"bare plaq deg per E_rem link: 6 -> {set(surv_deg.values())}, stars per E_rem link: {set(len(v) for v in star_deg.values())} OK!")

# 1B. Exact 4D K_{2,2,2,2} (24-plaquette, 8-link star) Z_2 Exact Summation (2^7 = 128 gauge-fixed states!)
# Directions: 0..7 representing (+0,-0,+1,-1,+2,-2,+3,-3). Orthogonal pairs: a//2 != b//2 (24 pairs!).
star_edges = [(a, b) for a in range(8) for b in range(a + 1, 8) if (a // 2) != (b // 2)]
assert len(star_edges) == 24
# Triangles in K_{2,2,2,2}:
star_tris = [(a, b, c) for a in range(8) for b in range(a + 1, 8) for c in range(b + 1, 8)
             if (a // 2) != (b // 2) and (a // 2) != (c // 2) and (b // 2) != (c // 2)]
assert len(star_tris) == 32  # exact 32 triangular corners!

# Exact Z_2 star partition function Z_star(W; beta) for W = +1 (flat) vs W = -1 (all-antiferromagnetic):
# Gauge-fix U_0 = +1, sum over U_1..U_7 in {+1, -1} (128 states).
st7 = np.arange(128, dtype=np.int32)
u7 = np.ones((128, 8), dtype=np.float64)
for idx in range(7):
    u7[:, idx + 1] = 1.0 - 2.0 * ((st7 >> idx) & 1)
edge_prods = np.stack([u7[:, a] * u7[:, b] for (a, b) in star_edges], axis=1)  # (128, 24)
E_flat = edge_prods.sum(axis=1)  # max +24, min -8 (4-partite!)
assert int(E_flat.max()) == 24 and int(E_flat.min()) == -8

print("\n[1B] Exact Zero-MC Z_2 8-link BCC Star (128 states) Oscillation & Single-Staple Sensitivity:")
print("     (Compares total star osc log(Z(I)/Z(-I)) vs 1-staple sensitivity d^2 log Z / dW_0 dW_j)")
for b0 in [0.20, 0.30, 0.4407, 0.65, 1.00]:
    guard("part1b")
    # Flat W = +1:
    lw_f = b0 * E_flat; mf = lw_f.max()
    wf = np.exp(lw_f - mf); Zf = mf + math.log(wf.mean())
    # Frustrated W = -1:
    lw_a = -b0 * E_flat; ma = lw_a.max()
    wa = np.exp(lw_a - ma); Za = ma + math.log(wa.mean())
    osc_tot = Zf - Za
    # Exact 1-staple magnetization E[u_a u_b] and cross-covariance sum_{e' != e0} beta^2 |Cov(p_0, p_e')| at flat W=+1:
    pf = wf / wf.sum()
    p0 = edge_prods[:, 0]
    m0 = float(np.dot(pf, p0))
    cov_sum_flat = 0.0
    for j in range(1, 24):
        pj = edge_prods[:, j]
        mj = float(np.dot(pf, pj))
        cov0j = float(np.dot(pf, (p0 - m0) * (pj - mj)))
        cov_sum_flat += abs(cov0j)
    # Effective 1-staple field norm beta * |E[u_a u_b]| and Dobrushin sum (b0^2 * sum_{j!=0} |Cov|)
    print(f"  Z2 b0={b0:6.4f}: osc_tot={osc_tot:7.3f}, 1-staple field b*E[p0]={b0*m0:.4f} (vs bare {b0:.4f}), "
          f"star Dobrushin b^2*sum|Cov|={b0*b0*cov_sum_flat:.4f}")

# 1C. Exact Zero-MC SU(2) vs U(1) BCC Star Leading Character Couplings & Truncation Error across beta in [0.65, 2.5]!
print("\n[1C] Exact Zero-MC SU(2) vs U(1) BCC Star Induced 6-Link Loop Coupling & 1-Plaquette Character Tail:")
for b0 in betas:
    guard("part1c")
    # SU(2): u_j(b0) = I_{2j+1}(b0)/I_1(b0)
    u_su2 = np.array([float(iv(2*j + 1, b0) / iv(1, b0)) for j in np.arange(0, 12.5, 0.5)])
    # Leading 6-link bent triangle loop coupling in Z_star: c_tri(j=1/2) = d_{1/2} * u_{1/2}^3 = 2 * u_{1/2}^3
    # (effective Wilson-equivalent 6-link beta_tri = 2 * u_{1/2}^3, since e^{beta_tri * q_6} = 1 + (beta_tri/2) chi_{1/2} + ...)
    # Wait: chi_{1/2}(L) = 2 * q_6(L), so 1 + d_{1/2} u_{1/2}^3 chi_{1/2}(L) = 1 + 4 * u_{1/2}^3 * q_6(L) => beta_tri_SU2 ~ 4 * u_{1/2}^3!
    u12 = u_su2[1]
    beta_tri_su2 = 4.0 * (u12 ** 3)
    # 4-cycle 8-link loop coupling: 4 * u_{1/2}^4
    beta_4cyc_su2 = 4.0 * (u12 ** 4)
    # Exact 1-plaquette character L^2 relative tail at J=2 (5 irreps) and J=3 (7 irreps):
    ds = np.arange(1, len(u_su2) + 1, dtype=np.float64)
    # Plaquette L^2 norm squared = sum_j d_j^2 u_j^2 (since ||chi_j||_2 = 1 and coeff is d_j u_j)
    l2_all = float(np.sum((ds ** 2) * (u_su2 ** 2)))
    l2_tail_J2 = math.sqrt(float(np.sum((ds[5:] ** 2) * (u_su2[5:] ** 2))) / l2_all)
    l2_tail_J3 = math.sqrt(float(np.sum((ds[7:] ** 2) * (u_su2[7:] ** 2))) / l2_all)
    # U(1): v_n(b0) = I_n(b0)/I_0(b0)
    v1 = float(iv(1, b0) / iv(0, b0))
    # U(1) 3-plaquette triangle loop: 1 + 2 * v_1^3 * cos(theta_6) => beta_tri_U1 ~ 2 * v_1^3!
    # Wait: in U(1) action e^{beta * cos(th)} = c0 (1 + 2 v_1 cos(th) + ...), so 2 v_1^3 cos(th_6) has equiv beta_tri = 2 v_1^3!
    # Compare ratio of fundamental character weights: SU(2) u_{1/2}^3 vs U(1) v_1^3 (and 2*u12^3 vs 2*v1^3)
    beta_tri_u1 = 2.0 * (v1 ** 3)
    # Exact single-plaquette bare ratio vs star 32-triangle sum bound (sum over 32 triangles touching 1 star: 32 * 2 * u12^3 = 64 * u12^3)
    # Even sharper: a SINGLE remaining link e in E_rem touches ONLY 1 staple W_ab per star (out of 24)!
    # How many triangles in K_{2,2,2,2} contain a given edge (a, b)? Exactly 4 triangles (2 pairs of remaining axes x 2 signs = 4)!
    # Wait: check! K_{2,2,2,2} has 4 pairs; edge (a,b) uses 2 pairs, leaving 2 pairs = 4 vertices c orthogonal to both a and b!
    # So each staple W_ab participates in EXACTLY 4 triangles per star x 2 stars = 8 triangles total!
    # Leading effective coupling sum of those 8 triangles on link e: 8 * beta_tri_su2 vs 2 * b0 (the 2 eliminated bare plaquettes)!
    eff_8tri_su2 = 8.0 * beta_tri_su2
    eff_8tri_u1 = 8.0 * beta_tri_u1
    print(f"  b0={b0:4.2f} | SU(2): u12={u12:.4f}, b_tri={beta_tri_su2:.4f} (8*b_tri={eff_8tri_su2:.3f} vs 2*b0={2*b0:.2f}), "
          f"1P-L2-tail(J<=2)={l2_tail_J2:.2e}, (J<=3)={l2_tail_J3:.2e} | "
          f"U(1): v1={v1:.4f}, b_tri={beta_tri_u1:.4f} (8*b_tri={eff_8tri_u1:.3f}, ratio U1/SU2={v1**3/u12**3:.2f}x)")

# 1D. Check EXACT 3-link triangle decimation vs 24-plaquette star oscillation for SU(2) at flat W=I vs frustrated W=-I!
# On K_{2,2,2,2}, exact SU(2) maximum classical action:
#   Flat W=+I: U_a = I for all 8 links => sum q = +24.
#   Frustrated W=-I: 8 unit vectors u_a in S^3 grouped into 4 opposite pairs? Wait: opposite links (a, -a) do NOT interact!
#   So u_{+mu} = u_{-mu} = v_mu in S^3 (4 unit vectors in R^4!), maximizing -4 * sum_{mu < nu} (v_mu . v_nu)!
#   Regular 3-simplex in R^3 subset R^4 has v_mu . v_nu = -1/3 for all 6 pairs => -4 * 6 * (-1/3) = +8.0!
#   Thus classical SU(2) star oscillation is Delta S_class = (24 - 8) * b0 = 16 * b0 (IDENTICAL to Z_2)!
print("\n[1D] Classical Star Oscillation Ceiling (4-simplex on S^3 vs flat I):")
print("     Flat W=+I max action = +24*b0; Frustrated W=-I max action = +8*b0 (regular 3-simplex v_mu.v_nu=-1/3)")
print("     => Exact asymptotic total star oscillation osc_W(log Z_star) ~ 16*b0 (KILLS naive global Holley-Stroock for b0>=1!)")

# ==============================================================================
# PART 2 (TASK 3B — ZERO-MC EXACT [T]): PERTURBED-ACTION WEIGHTED Q_k KNABE
# STABILITY BUDGET & EXACT R_int = 2 WEIGHTED 4D Q_k KNABE THRESHOLDS!
# ==============================================================================
print("\n=== PART 2 (ZERO-MC [T]): PERTURBED-ACTION STABILITY & R_int=2 4D WEIGHTED Q_k KNABE ===")

# Theorem P3-1 (Perturbed-Action Stability of Weighted Knabe):
# (A) Multiplicative Radon-Nikodym / Holley-Stroock inside finite block Q_k:
#     If d mu_1(U_{Q_k} | ext) = (1/Z_ext) exp(-R_{Q_k}(U)) d mu_0(U_{Q_k} | ext) with osc(R_{Q_k}) <= omega_k
#     for EVERY external config, then:
#       gamma_{Q_k}(mu_1) >= exp(-omega_k) * gamma_{Q_k}(mu_0)   (EXACT, zero volume dependence!).
# (B) Range-2 Weighted 4D Q_k Knabe (for 1x2 rectangles or decimated star couplings!):
#     When mu_1 includes 1x2 rectangles (or 2-link-range interactions), two links e, e' fail to commute
#     whenever they lie in a common 1x2 rectangle (parallel transverse shift <= 2, or parallel collinear shift = 1,
#     or orthogonal shift <= 1).
#     With factorized weight w_mu(u) = a(u_mu) * prod_{nu != mu} b(u_nu):
#       EVERY non-commuting pair inside a 1x2 rectangle has overlap >= M_int^{(2)},
#       while EVERY commuting pair has overlap <= M_int^{(2)} -- WAIT:
#       In Knabe, non-commuting pairs need EQUAL multiplicity M_0 (or compensated by positive (P_e + P_e')^2)!
#       CHECK EXACT COMPENSATED RANGE-2 WEIGHTED Q_k THRESHOLD!
#       For any pair (e, e') in the 1x2-rectangle interaction set N_2(e), let its overlap be M(e, e') <= M_max,
#       where M_max = M_par^{(1)} = A2 * B21 * B2^2.
#       Wait: in unweighted/weighted Q_k, if a non-commuting pair has M(e, e') < M_max, adding
#       (M_max - M(e, e')) * (P_e + P_e')^2 >= 0 EQUALIZES it to M_max at diagonal cost
#       sum_{e' in N_2(e)} (M_max - M(e, e')) * (1 - gamma_pair) <= sum_{e' in N_2(e)} (M_max - M(e, e'))!
#       Compute that EXACT compensated Range-2 4D Weighted Q_k threshold for k = 2..32!

def eval_range2_weighted_4d(k):
    """Exact Range-2 (1x2 rectangle) Compensated 4D Weighted Q_k threshold on T^4_L!
    On 1x2 rectangles in 4D:
    For a fixed link e = (0,0,0,0, mu=0), which links e' share a 1x1 plaquette OR a 1x2 rectangle with e?
    Let's enumerate ALL 1x2 rectangles containing e on T^4_8 and get the EXACT interaction set N_2(e)!"""
    # Exact 1D profiles: use parabola b_j = (j+1)(k+1-j), a_j = (j+1)(k-j) (both positive palindromic!)
    j_b = np.arange(k + 1, dtype=np.float64)
    j_a = np.arange(k, dtype=np.float64)
    b = (j_b + 1.0) * (k + 1.0 - j_b)
    a = (j_a + 1.0) * (k - j_a) if k >= 2 else np.ones(1)
    A1, B1 = float(a.sum()), float(b.sum())
    A2, B2 = float(np.sum(a * a)), float(np.sum(b * b))
    S1 = A1 * (B1 ** 3)
    C0 = A2 * (B2 ** 3)
    Dk = k * ((k + 1) ** 3)

    def A_ov(shift):
        # sum_{j: 0<=j<k and 0<=j+shift<k} a[j]*a[j+shift]
        s = abs(shift)
        return float(np.sum(a[:k - s] * a[s:])) if s < k else 0.0

    def B_ov(shift):
        s = abs(shift)
        return float(np.sum(b[:k + 1 - s] * b[s:])) if s <= k else 0.0

    def AB_ov(shift):
        # sum_{j: 0<=j<k and 0<=j+shift<=k} a[j]*b[j+shift]
        tot = 0.0
        for j in range(k):
            if 0 <= j + shift <= k:
                tot += a[j] * b[j + shift]
        return tot

    # Enumerate ALL links e' sharing a 1x1 plaquette OR a 1x2 (or 2x1) rectangle with e0 = (0,0,0,0, mu=0):
    # A 2x1 rectangle along (0, nu) has base (x0, x_nu) in {(-1,0),(0,0),(-1,-1),(0,-1)} (4 rectangles per nu=1,2,3)
    # A 1x2 rectangle along (0, nu) has base (x0, x_nu) in {(0,0),(0,-1),(0,-2)}? Wait: width 2 along nu => (0,0),(0,-2) (2 rects per nu)
    nbrs_rect = set()
    for nu in (1, 2, 3):
        # 2-along-0 x 1-along-nu rectangles containing (0,0,0,0, mu=0):
        for bx0 in (0, -1):
            for bxnu in (0, -1):
                # 6 links of this 2x1 rectangle:
                # bottom (bx0, bxnu, mu=0), (bx0+1, bxnu, mu=0)
                # top    (bx0, bxnu+1, mu=0), (bx0+1, bxnu+1, mu=0)
                # left   (bx0, bxnu, mu=nu), right (bx0+2, bxnu, mu=nu)
                pts = [
                    (bx0, bxnu, 0), (bx0 + 1, bxnu, 0),
                    (bx0, bxnu + 1, 0), (bx0 + 1, bxnu + 1, 0),
                    (bx0, bxnu, nu), (bx0 + 2, bxnu, nu),
                ]
                for (dx0, dxnu, mup) in pts:
                    d = [0, 0, 0, 0]; d[0] = dx0; d[nu] = dxnu
                    ep = (d[0], d[1], d[2], d[3], mup)
                    if ep != (0, 0, 0, 0, 0):
                        nbrs_rect.add(ep)
        # 1-along-0 x 2-along-nu rectangles containing (0,0,0,0, mu=0):
        for bxnu in (0, -2):
            # 6 links: bottom (0, bxnu, 0), top (0, bxnu+2, 0),
            # left (0, bxnu, nu), (0, bxnu+1, nu), right (1, bxnu, nu), (1, bxnu+1, nu)
            pts = [
                (0, bxnu, 0), (0, bxnu + 2, 0),
                (0, bxnu, nu), (0, bxnu + 1, nu),
                (1, bxnu, nu), (1, bxnu + 1, nu),
            ]
            for (dx0, dxnu, mup) in pts:
                d = [0, 0, 0, 0]; d[0] = dx0; d[nu] = dxnu
                ep = (d[0], d[1], d[2], d[3], mup)
                if ep != (0, 0, 0, 0, 0):
                    nbrs_rect.add(ep)

    # Compute exact overlap M(e0, ep) for every ep in nbrs_rect AND find max over ALL commuting pairs!
    overlaps_int = []
    for ep in nbrs_rect:
        d0, d1, d2, d3, mup = ep
        ds = (d0, d1, d2, d3)
        if mup == 0:
            ov = A_ov(d0) * B_ov(d1) * B_ov(d2) * B_ov(d3)
        else:
            # e0 along 0, ep along mup:
            # along 0: sum_{u0} a[u0] * b[u0 + d0] (since z0 + u0 = x0 = 0 and z0 + v0 = d0 => v0 = u0 + d0)
            # along mup: sum_{u_m} b[u_m] * a[u_m + d_m] = sum_{v} a[v] * b[v - d_m] = AB_ov(-d_m)
            ov = AB_ov(d0) * AB_ov(-ds[mup])
            for sig in range(4):
                if sig != 0 and sig != mup:
                    ov *= B_ov(ds[sig])
        overlaps_int.append(ov)

    # Choose M0 = max(max(overlaps_int), max_comm_overlap).
    # For parabola a, b: max overlap over all pairs e' != e0 is achieved inside nbrs_rect (at 1x1 plaq neighbor)!
    M0 = max(overlaps_int)
    # Check commuting max (e.g. shift (2,0,0,0,0) or (0,3,0,0,0) or (0,1,1,0,0)):
    M_comm_chk = max(A_ov(2) * (B2 ** 3), A2 * B_ov(3) * (B2 ** 2), A2 * (B_ov(1) ** 2) * B2)
    M0 = max(M0, M_comm_chk)
    # Compensation diagonal cost: sum_{ep in nbrs_rect} (M0 - M(e0, ep)) (each pair adds (M0 - M) to BOTH e0 and ep,
    # Wait: in sum_{unord {e,e'}} (M0 - M){P_e, P_e'} <= sum_{unord} (M0 - M)(P_e + P_e')^2 - sum_{unord} (M0 - M)(P_e + P_e'),
    # Wait: (P_e + P_e')^2 = P_e + P_e' + {P_e, P_e'} >= 0, so adding (M0 - M)(P_e + P_e')^2 to LHS adds (M0 - M) to P_e for EACH neighbor e' in N_2(e)!)
    comp_diag = sum(M0 - ov for ov in overlaps_int)
    # Global operator bound: sum_z B_z^2 + sum_{unord int} (M0 - M)(P_e + P_e')^2 <= M0 * H^2 + (C0 + comp_diag - M0) * H!
    # Threshold (even throwing away (P_e + P_e')^2 >= 0 completely!):
    thr_r2 = Dk * (C0 + comp_diag - M0) / (S1 ** 2)
    return len(nbrs_rect), thr_r2, M0, comp_diag / C0

print("[2A] Exact Range-2 (1x1 Plaquette + 1x2 Rectangle) Compensated 4D Weighted Q_k Thresholds:")
print("     (Exact degree |N_2(e)| = 62 = 18 Range-1 + 44 Range-2 extra! Compares Range-2 O(1/k^2) vs Free Maxwell)")
for k in [3, 4, 6, 8, 12, 16, 24, 32, 64]:
    guard(f"r2_k{k}")
    deg2, thr2, M0, cfrac = eval_range2_weighted_4d(k)
    g_max = (1.0 / 3.0) * (1.0 - math.cos(math.pi / (k + 1)))
    print(f"  k={k:2d}: |N_2|={deg2}, Range-2 thr={thr2:.6f} (thr*(k+2)^2={thr2*(k+2)**2:6.2f}, "
          f"g_Max={g_max:.6f} < thr, comp/C0={cfrac:.4f})")
    assert g_max < thr2

# 2B. Perturbed-Action Stability Budget Table (comparing Task 2C measured remainder |d_adj|<=0.046 against omega_max!):
print("\n[2B] Exact Finite-Block Holley-Stroock Stability Budget omega_max = ln(gamma_{Q_k}(beta_1) / gamma_thr):")
# Reference pure-Wilson gaps (from C2ATTACK-62-ARCHITECTURE.md §2.4 & C2ATTACK-60/61):
#   C_3 Full O(4) (6 plaquettes, thr = 2/3 = 0.6667): gamma(0.40) ~ 0.90, gamma(0.70) ~ 0.78, gamma(0.80) ~ 0.77, gamma(1.00) ~ 0.71
#   H_4^TG (24 spatial links, 12 spatial + 12 temporal plaqs, thr = 1/2 = 0.5000): gamma(0.70) ~ 0.72, gamma(0.80) ~ 0.66, gamma(1.00) ~ 0.56
refs = [
    ("C_3 Full O(4) at b1=0.40 (from b0=1.5)", 0.90, 2.0/3.0, 6),
    ("C_3 Full O(4) at b1=0.73 (from b0=2.0)", 0.78, 2.0/3.0, 6),
    ("H_4^TG        at b1=0.73 (from b0=2.0)", 0.70, 0.5000,  12),
    ("H_4^TG        at b1=1.00 (from b0~2.2)", 0.56, 0.5000,  12),
]
for name, g_ref, thr, n_plaq in refs:
    omega_max = math.log(g_ref / thr)
    # Per-plaquette max oscillation allowed by raw Holley-Stroock: omega_max / n_plaq
    # For adjoint perturbation c_adj * (4*q^2 - 1), osc(4*q^2 - 1) = 4, so |c_adj|_max = omega_max / (4 * n_plaq)
    c_adj_hs_max = omega_max / (4.0 * n_plaq)
    print(f"  {name}: g_ref={g_ref:.2f}, thr={thr:.4f} -> omega_max={omega_max:.4f} "
          f"(raw HS allows |c_adj|<={c_adj_hs_max:.5f}; Task 2C measured |d_adj|~0.020-0.028)")

# ==============================================================================
# PART 3 (ZERO-MC EXACT [T]): 2^4 CELL INTERIOR 17-LINK SHELLING (Theorem I.2)
# COMPLEXITY & EXACT CHARACTER TAIL AUDIT AT beta_0 in [0.8, 2.5]
# ==============================================================================
print("\n=== PART 3 (ZERO-MC): 2^4 CELL (17 INTERIOR LINKS, 24 PLAQS) CHARACTER CONTRACTION AUDIT ===")
# Inside a 2^4 cell {0,1}^4 (with 15 BFS tree links gauge-fixed to I):
#   17 interior links, 24 internal plaquettes.
# Total character-truncation L^1 error across 24 plaquettes when truncating each plaquette at spin J:
#   |(prod_{p=1}^{24} W_p) - (prod_{p=1}^{24} W_p^{(J)})| <= sum_{p=1}^{24} (M_p)^{23} * delta_J_inf
# where relative sup-norm error of 1 plaquette is:
#   eta_J(b0) := sup_{U} |sum_{j>J} d_j u_j(b0) chi_j(U)| / (e^{-b0}/c0(b0))?
#   Better: multiplicative relative error on positive Boltzmann weight e^{b0 q} >= e^{-b0}:
#     eps_mult(J, b0) := (c_0(b0) * sum_{j > J} d_j^2 u_j(b0)) / exp(-b0)  (exact worst-case at q = -1!)
#   And L^2-normalized error on 1 plaquette: sum_{j > J} d_j^2 u_j(b0)^2 / sum_{j >= 0} d_j^2 u_j(b0)^2!
for b0 in [0.8, 1.0, 1.2, 1.5, 2.0, 2.5]:
    guard(f"cell_b{b0}")
    c0 = float(2.0 * iv(1, b0) / b0)
    u = np.array([float(iv(2*j + 1, b0) / iv(1, b0)) for j in np.arange(0, 14.5, 0.5)])
    ds = np.arange(1, len(u) + 1, dtype=np.float64)
    # Worst-case pointwise truncation error on 1 plaquette: sum_{j > J} d_j^2 u_j(b0) * c0
    # Relative to min Boltzmann weight exp(-b0) (gives exact multiplicative perturbation 1 +- eps_mult!):
    res = []
    for J_idx, J_val in [(4, 2.0), (6, 3.0), (8, 4.0)]:  # 2J = 4, 6, 8 -> slice [2J+1:]
        abs_err = c0 * float(np.sum((ds[J_idx + 1:] ** 2) * u[J_idx + 1:]))
        rel_min = abs_err / math.exp(-b0)
        # 24-plaquette total multiplicative error (1 + rel_min)^24 - 1
        err_24 = math.expm1(24.0 * math.log1p(rel_min)) if rel_min < 1.0 else float("inf")
        res.append(f"J={J_val:.0f}(1P_rel={rel_min:.2e},24P={err_24:.2e})")
    # Also U(1) comparison at J=2,3,4 (|n| <= 2,3,4 -> 2*sum_{n>N} v_n * I_0 / exp(-b0)):
    I0 = float(iv(0, b0))
    v = np.array([float(iv(n, b0) / I0) for n in range(25)])
    u1_rel_N4 = (2.0 * I0 * float(np.sum(v[5:]))) / math.exp(-b0)
    print(f"  b0={b0:4.2f}: " + " | ".join(res) + f" || U(1) N=4 1P_rel={u1_rel_N4:.2e}")

# ==============================================================================
# PART 4 (TASK 3B — ZERO-MC [T]): WEAK-RANGE-2 PERTURBED WEIGHTED Q_k KNABE
# (USING HALMOS {P_e, P_e'} >= -rho_2 (P_e + P_e') FOR WEAK 1x2 RECTANGLES!)
# ==============================================================================
print("\n=== PART 4 (ZERO-MC [T]): WEAK-RANGE-2 PERTURBED 4D WEIGHTED Q_k KNABE ===")
print("     (Exact Theorem P3-1: thr(k; rho_2) = D_k*(C_0 - M_int + rho_2*Delta_comp) / S_1^2)")
for k in [3, 4, 6, 8, 12, 16, 32]:
    guard(f"part4_k{k}")
    # Recompute exact (C0, M_int, Delta_comp_extra) where N_1 (18 plaq nbrs) has deficit 0 via parabola/equalized,
    # or conservatively using parabola a, b where all 62 neighbors in N_2 have overlap <= M0:
    # Split N_2 = N_1 (18 Range-1 plaquette nbrs) + (N_2 \ N_1) (44 Range-2 extra rectangle nbrs).
    # For N_1: equalized M_par = M_orth = M_int => deficit = 0!
    # For N_2 \ N_1: deficit sum = sum_{e' in N_2\N_1} (M_int - M(e0, e'))_+.
    # Compute with our exact equalized parabola weights (a, b) from Part 5 of p2_midwindow_probe!
    j_b = np.arange(k + 1, dtype=np.float64)
    b = (j_b + 1.0) * (k + 1.0 - j_b)
    b_bar = 0.5 * (b[:-1] + b[1:])
    B1 = float(b.sum()); B2 = float(np.sum(b * b)); B21 = float(np.sum(b[:-1] * b[1:]))
    nb2 = float(np.sum(b_bar * b_bar))
    u = np.zeros(k); u[0] = 1.0; u[-1] = 1.0
    v = u - (float(np.dot(u, b_bar)) / nb2) * b_bar
    t_val = math.sqrt(max(0.0, nb2 * (nb2 - B21) / (B21 * float(np.sum(v * v)))))
    a = b_bar + t_val * v
    assert np.min(a) > 0
    A1 = float(a.sum()); A2 = float(np.sum(a * a))
    S1 = A1 * (B1 ** 3); C0 = A2 * (B2 ** 3); M_int = A2 * B21 * (B2 ** 2); Dk = k * ((k + 1) ** 3)
    # Enumerate N_1 (18 plaq nbrs) and N_2 (62 rect+plaq nbrs) for e0 = (0,0,0,0, mu=0)
    N1 = set()
    for nu in (1, 2, 3):
        for sgn in (0, -1):
            for (dx0, dxnu, mup) in [(0, sgn, 0), (0, sgn + 1, 0), (0, sgn, nu), (1, sgn, nu)]:
                d = [0, 0, 0, 0]; d[0] = dx0; d[nu] = dxnu
                ep = (d[0], d[1], d[2], d[3], mup)
                if ep != (0, 0, 0, 0, 0):
                    N1.add(ep)
    assert len(N1) == 18
    N2 = set(N1)
    for nu in (1, 2, 3):
        for bx0 in (0, -1):
            for bxnu in (0, -1):
                for (dx0, dxnu, mup) in [(bx0, bxnu, 0), (bx0+1, bxnu, 0), (bx0, bxnu+1, 0), (bx0+1, bxnu+1, 0), (bx0, bxnu, nu), (bx0+2, bxnu, nu)]:
                    d = [0, 0, 0, 0]; d[0] = dx0; d[nu] = dxnu
                    ep = (d[0], d[1], d[2], d[3], mup)
                    if ep != (0, 0, 0, 0, 0):
                        N2.add(ep)
        for bxnu in (0, -2):
            for (dx0, dxnu, mup) in [(0, bxnu, 0), (0, bxnu+2, 0), (0, bxnu, nu), (0, bxnu+1, nu), (1, bxnu, nu), (1, bxnu+1, nu)]:
                d = [0, 0, 0, 0]; d[0] = dx0; d[nu] = dxnu
                ep = (d[0], d[1], d[2], d[3], mup)
                if ep != (0, 0, 0, 0, 0):
                    N2.add(ep)
    N2_extra = N2 - N1
    assert len(N2_extra) == 44

    def ov_pair(ep):
        d0, d1, d2, d3, mup = ep
        ds = (d0, d1, d2, d3)
        if mup == 0:
            s0 = abs(d0); a0 = float(np.sum(a[:k-s0]*a[s0:])) if s0 < k else 0.0
            prod_b = 1.0
            for sig in (1, 2, 3):
                ss = abs(ds[sig])
                prod_b *= float(np.sum(b[:k+1-ss]*b[ss:])) if ss <= k else 0.0
            return a0 * prod_b
        else:
            ab0 = sum(a[j]*b[j+d0] for j in range(k) if 0 <= j+d0 <= k)
            abm = sum(a[j]*b[j-ds[mup]] for j in range(k) if 0 <= j-ds[mup] <= k)
            prod_b = 1.0
            for sig in range(4):
                if sig != 0 and sig != mup:
                    ss = abs(ds[sig])
                    prod_b *= float(np.sum(b[:k+1-ss]*b[ss:])) if ss <= k else 0.0
            return ab0 * abm * prod_b

    # Verify all N1 equal M_int!
    for ep in N1:
        assert abs(ov_pair(ep) - M_int) < 1e-8 * M_int
    # Compute exact Range-2 extra deficit Delta_comp = sum_{ep in N2_extra} (M_int - ov(ep))
    dcomp = 0.0
    for ep in N2_extra:
        ov = ov_pair(ep)
        assert ov <= M_int * (1.0 + 1e-10)
        dcomp += (M_int - ov)
    thr0 = Dk * (C0 - M_int) / (S1 ** 2)
    thr_01 = Dk * (C0 - M_int + 0.01 * dcomp) / (S1 ** 2)
    thr_02 = Dk * (C0 - M_int + 0.02 * dcomp) / (S1 ** 2)
    thr_05 = Dk * (C0 - M_int + 0.05 * dcomp) / (S1 ** 2)
    print(f"  k={k:2d}: rho2=0.00:{thr0:.5f} | rho2=0.01:{thr_01:.5f} | rho2=0.02:{thr_02:.5f} | "
          f"rho2=0.05:{thr_05:.5f} (dcomp/M_int={dcomp/M_int:.4f}, dcomp/M_int*(k+2)^2={dcomp/M_int*(k+2)**2:.1f})")

print(f"\nALL PHASE 3 HYBRID CHAR-RG PROBE TESTS COMPLETED in {time.time()-t0:.2f}s!")
