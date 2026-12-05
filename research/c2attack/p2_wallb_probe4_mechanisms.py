import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive
from scipy.optimize import minimize
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 4: FOUR REAL-AXIS MECHANISMS ACROSS beta in [0.65, 2.40] (SU(2) vs U(1) vs FREE MAXWELL)")
print("=" * 114)

# ==============================================================================
# PART 4A: EXACT WEIGHTED KNABE THRESHOLD FOR 1P-BLK ON Q_3 (ALL 160/160 NONCOMM PAIRS COVERED!)
#          vs EXACT 4D PROCA / FREE MAXWELL GAP ON Q_3 (Wait: Q_3 has 3*4^3*4 = 768 links -> 768x768 is 4.7 MB!)
# ==============================================================================
def build_q_box_with_plaqs(LB):
    links = []; lidx = {}
    for x in product(range(LB + 1), repeat=4):
        for mu in range(4):
            if x[mu] < LB:
                lidx[(x, mu)] = len(links); links.append((x, mu))
    nL = len(links)
    seen_p = set(); M0 = np.zeros((nL, nL), dtype=np.float64)
    plaqs_in = []  # plaquettes fully inside Q_{LB}
    for (x, mu) in links:
        for nu in range(4):
            if nu == mu: continue
            for sh in (0, -1):
                base = list(x); base[nu] += sh; bt = tuple(base)
                a, b = (mu, nu) if mu < nu else (nu, mu)
                key = (bt, a, b)
                if key in seen_p: continue
                seen_p.add(key)
                p1 = list(bt); p1[a] += 1; p2 = list(bt); p2[b] += 1
                terms = [((bt, a), 1.0), ((tuple(p1), b), 1.0), ((tuple(p2), a), -1.0), ((bt, b), -1.0)]
                it = [(lidx[lk], s) for (lk, s) in terms if lk in lidx]
                if len(it) == 4:
                    plaqs_in.append((bt, a, b, [idx for idx, _ in it]))
                for i1, s1 in it:
                    for i2, s2 in it:
                        M0[i1, i2] += s1 * s2
    return links, lidx, M0, plaqs_in

print("\n[PART 4A] WEIGHTED KNABE FOR 1P-BLK ON Q_3 (L_B=3) vs EXACT 4D PROCA / FREE MAXWELL:")
# Combinatorics of 1P-blk inside Q_k (k=3, 4) with palindromic 1D weights a[0..k-1] (in-plane) and b[0..k] (transverse)!
# A plaquette p = (y, a, b) inside Q_k(z) = z + [0,k]^4 has local coord u = y - z with:
#   u_a, u_b in {0, ..., k-1}  (length k)
#   u_c, u_d in {0, ..., k}    (length k+1)
# Weight w(p; z) = a[u_a] * a[u_b] * b[u_c] * b[u_d].
# Total weight per plaquette: S_1 = A_1^2 * B_1^2, C_0 = A_2^2 * B_2^2.
# Number of plaquettes in Q_k: D_k^P = 6 * k^2 * (k+1)^2? Wait: per orientation (a,b), k^2*(k+1)^2, times 6 / 6 = k^2*(k+1)^2!
# Wait: sum_z H_z = (k^2*(k+1)^2) * H_global, so D_k = k^2 * (k+1)^2!
# Check ALL non-commuting pairs of plaquettes (p, q) in Z^4:
# Two plaquettes p, q fail to commute iff they share a link OR share a plaquette touching a link of p and a link of q!
# Wait: for 1P-blk P_p = I - E_p, E_p resamples the 4 links of p, which depends on all links sharing a plaquette with any link of p!
# Let's compute exact pair overlaps W(p, q) = sum_{z: p,q in Q_k(z)} w(p;z) w(q;z) on T_8^4 for k=3!
def test_1p_weighted_knabe(k=3, L=10):
    def plaq_links(y, a, b):
        p1 = list(y); p1[a] = (p1[a] + 1) % L
        p2 = list(y); p2[b] = (p2[b] + 1) % L
        return {(y, a), (tuple(p1), b), (tuple(p2), a), (y, b)}
    # All plaquettes within Linf <= 2 of origin
    p0 = ((0, 0, 0, 0), 0, 1)
    p0_lks = plaq_links(*p0)
    # Build link -> plaqs
    lk_to_p = {}
    cand = []
    for y in product((-3, -2, -1, 0, 1, 2, 3), repeat=4):
        ym = tuple(c % L for c in y)
        for a in range(4):
            for b in range(a + 1, 4):
                p = (ym, a, b)
                cand.append((y, a, b, p))
                for lk in plaq_links(*p):
                    lk_to_p.setdefault(lk, []).append(p)
    # Neighbors of p0: touch a link of p0 OR share a plaquette with a link of p0
    # Wait: E_p0 depends on all plaquettes sharing a link with p0 -> set of links L_dep(p0) = union_{q touches p0_lks} links(q).
    # Two projections P_p, P_q fail to commute iff links(q) intersects L_dep(p) (symmetric!).
    L_dep = set()
    for lk in p0_lks:
        for q in lk_to_p[lk]:
            L_dep |= plaq_links(*q)
    # Classify all candidate q != p0 by (dy, a, b) and whether non-commuting
    noncomm = []
    comm = []
    for (y, a, b, p) in cand:
        if p == p0: continue
        # Check if p and p0 can both fit in some Q_k(z):
        # For each dim d, span of p0 is [0, 1] if d in {0,1} else [0, 0].
        # Span of p is [y_d, y_d+1] if d in {a,b} else [y_d, y_d].
        # Fits in [z_d, z_d+k] iff max(hi0, hi1) - min(lo0, lo1) <= k!
        fits = True
        for d in range(4):
            lo0, hi0 = (0, 1) if d in (0, 1) else (0, 0)
            lo1, hi1 = (y[d], y[d] + 1) if d in (a, b) else (y[d], y[d])
            if max(hi0, hi1) - min(lo0, lo1) > k:
                fits = False; break
        is_nc = bool(plaq_links(*p) & L_dep)
        if is_nc:
            noncomm.append((y, a, b, fits))
        elif fits:
            comm.append((y, a, b))
    n_nc = len(noncomm)
    n_nc_cov = sum(1 for x in noncomm if x[3])
    # Exact 1D overlap factor for dim d given weights a (len k), b (len k+1):
    def ov1d(w0, w1, shift):
        # sum_{z} w0[0 - z] * w1[shift - z] over z where both in range
        # let u = -z in 0..len(w0)-1 -> v = u + shift in 0..len(w1)-1
        s = 0.0
        for u in range(len(w0)):
            v = u + shift
            if 0 <= v < len(w1):
                s += w0[u] * w1[v]
        return s

    def eval_weights(a, b):
        # For weighted Knabe:
        # H_global^2 = sum_p P_p + sum_{p != q} P_p P_q
        # sum_z B_z^2 = C_0 H + sum_{p != q} W(p, q) P_p P_q
        # Need: for all comm (p, q): W(p, q) <= M_int  (wait: P_p P_q >= 0 for commuting!)
        #       for all noncomm (p, q): W(p, q) >= M_int  (Wait: or W(p,q) == M_int! Wait: if W(p,q) varies among noncomm,
        #       remember {P_p, P_q} = P_p P_q + P_q P_p is NOT necessarily >= 0 for non-commuting projections!
        #       WAIT A SECOND! For Knabe, we MUST have W(p, q) == M_int (EXACT EQUALITY) for ALL non-commuting pairs,
        #       OR if W(p, q) > M_int for some non-commuting pair, we must use (W - M_int) * {P_p, P_q} >= -(W - M_int)*(P_p + P_q)!!
        #       YES!! Because (P_p + P_q)^2 >= 0 => {P_p, P_q} >= -(P_p + P_q), AND {P_p, P_q} <= P_p + P_q!!
        #       SO if W(p, q) != M_int for a non-commuting pair, the penalty is |W(p,q) - M_int| * (P_p + P_q)!)
        A1, B1 = sum(a), sum(b)
        A2, B2 = sum(x*x for x in a), sum(x*x for x in b)
        S1 = (A1**2) * (B1**2)
        C0 = (A2**2) * (B2**2)
        Dk = (k**2) * ((k + 1)**2)
        nc_vals = []
        for (y, oa, ob, fits) in noncomm:
            val = 1.0
            for d in range(4):
                w0 = a if d in (0, 1) else b
                w1 = a if d in (oa, ob) else b
                val *= ov1d(w0, w1, y[d])
            nc_vals.append(val)
        c_max = 0.0
        for (y, oa, ob) in comm:
            val = 1.0
            for d in range(4):
                w0 = a if d in (0, 1) else b
                w1 = a if d in (oa, ob) else b
                val *= ov1d(w0, w1, y[d])
            if val > c_max: c_max = val
        # Choose M_int >= c_max to minimize threshold!
        # For any M_int >= c_max:
        #   sum_z B_z^2 - M_int H^2 = (C0 - M_int) H + sum_{nc} (W(p,q) - M_int) P_p P_q + sum_{c} (W(p,q) - M_int) P_p P_q
        # Since W(p,q) <= M_int on comm pairs and P_p P_q >= 0 on comm pairs, comm sum <= 0!
        # On noncomm pairs, (W(p,q) - M_int) * (1/2){P_p, P_q} <= |W(p,q) - M_int| * (1/2)(P_p + P_q)!
        # Wait: sum over ordered pairs (p, q) of (1/2)|W - M_int|(P_p + P_q) = (sum_{q nc p0} |W(p0, q) - M_int|) * H!
        # EVEN BETTER: since P_p P_q + P_q P_p >= -(P_p + P_q) AND <= +(P_p + P_q):
        #   Actually, wait: {P_p, P_q} <= P_p + P_q (since (P_p - P_q)^2 >= 0 => P_p + P_q >= P_p P_q + P_q P_p)!
        #   AND {P_p, P_q} >= -(1/4)(P_p + P_q)? NO, for projections 0 <= P <= I:
        #     (P_p + P_q)^2 >= 0 => {P_p, P_q} >= -(P_p + P_q); even sharper: by Halmos, min eig of {P,Q}/(P+Q) is -1/2?
        #     Check 2D: P = [[1,0],[0,0]], Q = [[c^2, cs],[cs, s^2]]:
        #       P+Q has eigs 1 +/- c; {P,Q} = [[2c^2, cs],[cs, 0]] has trace 2c^2, det -c^2 s^2.
        #       On (1, -c/(1-c)): wait, check min_v <v, {P,Q} v> / <v, (P+Q) v>:
        #       In Halmos basis, P+Q = [[1+c, 0],[0, 1-c]], P-Q = [[0, s],[s, 0]],
        #       {P,Q} = (P+Q)^2 - (P+Q) = (1+c)c |+><+| - (1-c)c |-><-| !!
        #       HOLD ON! THAT'S EXACT!
        #       <v, {P, Q} v> / <v, (P+Q) v> lies in [-c, +c] subset [-1, +1] (and attains -c on |->, +c on |+>)!
        #       WAIT: for W > M_int we need UPPER bound {P,Q} <= +1*(P+Q) (actually <= c*(P+Q));
        #       for W < M_int we need LOWER bound {P,Q} >= -1*(P+Q) (actually >= -c*(P+Q), and if c=1, -1*(P+Q)!)
        #       Even better: (P+Q)^2 >= 0 => {P,Q} >= -(P+Q), wait: actually on |->, {P,Q} = -c(1-c) = -c (P+Q), so -1 is sharp at c->1!
        #       Wait: on |+>, {P,Q} = +c(1+c) = +c(P+Q), so +1 is sharp at c->1!
        #       SO for general M_int >= c_max:
        #         sum_{nc} (W - M_int) P_p P_q <= (sum_{q nc p0} |W(p0, q) - M_int|) * H  (NO factor of 1/2! Wait:
        #         sum_{ordered (p,q)} (W-M) P_p P_q = (1/2) sum_{ordered} (W-M) {P_p, P_q}
        #           <= (1/2) sum_{ordered} |W-M| (P_p + P_q) = (sum_{q nc p0} |W(p0,q) - M|) * H !
        #         WAIT: if W > M, {P,Q} <= P+Q; if W < M, (W-M){P,Q} = (M-W)(-{P,Q}) <= (M-W)(P+Q)!
        #         YES! Both signs have coefficient 1!)
        # Wait: check uniform weights first (a = [1]*k, b = [1]*(k+1))!
        best_thr = 1e9; best_M = 0.0
        for M in sorted(set([c_max] + nc_vals)):
            if M < c_max - 1e-12: continue
            pen = sum(abs(v - M) for v in nc_vals)
            # M H^2 >= (gamma * S1^2 / Dk - (C0 - M) - pen) H
            thr = Dk * (C0 - M + pen) / (S1 * S1)
            if thr < best_thr:
                best_thr = thr; best_M = M
        return n_nc, n_nc_cov, min(nc_vals), max(nc_vals), c_max, best_M, best_thr

    res_unw = test_1p_weighted_knabe_eval = eval_weights([1.0]*k, [1.0]*(k+1))
    # Also try parabolic weights: b_j = (j+1)*(k+1-j), a_j = (j+1)*(k-j)
    a_par = [float((j+1)*(k-j)) for j in range(k)]
    b_par = [float((j+1)*(k+1-j)) for j in range(k+1)]
    res_par = eval_weights(a_par, b_par)
    return res_unw, res_par

for k in (3, 4):
    guard(f"1p_knabe_k{k}")
    r_u, r_p = test_1p_weighted_knabe(k=k, L=10)
    print(f"  Q_{k} 1P-blk: noncomm={r_u[0]}, covered={r_u[1]} | UNW: nc=[{r_u[2]:.0f},{r_u[3]:.0f}], c_max={r_u[4]:.0f}, thr={r_u[6]:.4f}")
    print(f"              PARABOLIC weights: nc=[{r_p[2]:.1f},{r_p[3]:.1f}], c_max={r_p[4]:.1f}, thr={r_p[6]:.4f}")

# Check exact 4D Proca/FM gap of 1P-blk on Q_2 (216 links) for reference:
links2, lidx2, M0_2, plaqs2 = build_q_box_with_plaqs(2)
nL2 = len(links2)
print(f"\n  Reference Q_2 (nL={nL2}, nPlaq={len(plaqs2)}): 1P-blk exact Proca gap vs m:")
for m in (0.01, 0.25, 0.50, 1.00, 1.50):
    M = M0_2 + (m*m) * np.eye(nL2)
    eM, UM = np.linalg.eigh(M)
    Wh = (UM * np.sqrt(eM)[None, :]) @ UM.T
    H1P = np.zeros((nL2, nL2))
    for (_, _, _, idx) in plaqs2:
        Msub = M[np.ix_(idx, idx)]
        Wsub = Wh[:, idx]
        H1P += Wsub @ np.linalg.inv(Msub) @ Wsub.T
    g1P = float(np.linalg.eigvalsh(H1P)[0])
    print(f"    m = {m:4.2f}: g_{'{1P-blk}'}(Q_2) = {g1P:.5f}  (note: Q_3 unweighted thr = {r_u[6]:.4f} — wait, W-M penalty dominates!)")

# ==============================================================================
# PART 4B: EXACT REAL-AXIS SU(2) vs U(1) CHARACTER-SPACE & 3D CUBE TRANSFER MATRIX T = V^{1/2} K_beta V^{1/2}
#   Compute the EXACT spectrum of T_{C_3} = V^{1/2} K_beta V^{1/2} on a single 3D spatial cube C_3 (12 links, 6 faces)
#   in gauge-invariant class-function / character basis, AND exact 2x2 planar block transfer!
#   Wait: on a single spatial cube C_3 (6 plaquettes, 12 spatial links, 8 vertices):
#     After fixing a spanning tree of 7 spatial links, there are 5 independent plaquette holonomies (U_1, ..., U_5),
#     and the 6th is U_6 = (U_1 U_2 U_3 U_4 U_5)^{-1} (exact Bianchi identity!).
#     For a 2D plaquette lattice (or 1-plaquette 4D toy = temporal loop around 1 spatial plaquette):
#       T_{1P} = e^{(beta/2) cos th} K_{4-link}(th, th') e^{(beta/2) cos th'}!
#       Wait: on 1 spatial plaquette with 4 spatial links (4 temporal plaquettes = 1-plaquette tube of length t):
#       K_{4-link}(U, U') = int prod_{e=1}^4 K_beta(U_e, U'_e) = sum_j d_j u_j(beta)^4 chi_j(U^dag U')!
#       Let's compute the EXACT transfer matrix gap of 1-plaquette tube (2D/3D) AND 2-plaquette hinged tube
#       AND 4-plaquette 2x2 tube AND 6-plaquette C_3 cube tube for SU(2) vs U(1) across beta in [0.65, 2.40]!
# ==============================================================================
print("\n[PART 4B] EXACT REAL-AXIS POSITIVE-DEFINITE TRANSFER MATRIX SPECTRUM: SU(2) vs U(1) ACROSS [0.65, 2.40]")
print("  (1) 1-Plaquette Spatial Tube (4 temporal links): exact T = V^{1/2} K_4 V^{1/2} (zero MC, 1D quadrature)")
print("  (2) Exact 2x2 Plaquettes (4 spatial plaqs, 12 spatial links): compare exact 2x2 character weights d_j^2 u_j^4")
print("  (3) Exact Single-Cube C_3 Spatial Slice (6 spatial plaqs, 12 spatial links): exact class-sector lower/upper!")

def su2_u(beta, jmax=24):
    i1 = float(ive(1, beta))
    k = np.arange(jmax + 1)
    u = np.array([float(ive(int(kk) + 1, beta)) / i1 for kk in k])
    d = (k + 1).astype(np.float64)
    return u, d

def u1_u(beta, nmax=24):
    i0 = float(ive(0, beta))
    n = np.arange(nmax + 1)
    u = np.array([float(ive(int(nn), beta)) / i0 for nn in n])
    return u

def exact_1p_tube_transfer_su2(beta, n_quad=64, jmax=24):
    """Exact spectrum of T = V^{1/2} K_{4-link} V^{1/2} on 1 spatial plaquette (SU(2) class functions)."""
    u, d = su2_u(beta, jmax)
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    w_th = 0.5 * math.pi * gw
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * w_th
    k = np.arange(jmax + 1)[:, None]
    chi = np.sin((k + 1) * th[None, :]) / np.sin(th[None, :])
    # Convolution kernel K_4 averaged over conjugacy class: sum_j u_j^4 chi_j(th) chi_j(th')
    # Wait: K_{4-link} on 1 spatial plaquette has 4 temporal plaquettes -> eigenvalue u_j(beta)^4 on j-sector!
    # Check: int chi_j(U g V g^{-1}) dg = chi_j(U) chi_j(V) / d_j, and K_4 = sum_j d_j u_j^4 chi_j(U^dag V),
    # so projected to class functions, kernel is sum_j u_j^4 chi_j(th) chi_j(th')!
    K4 = (chi.T * (u ** 4)[None, :]) @ chi
    v_half = np.exp(0.5 * beta * (np.cos(th) - 1.0)) * np.sqrt(haar)
    T = (v_half[:, None] * K4) * v_half[None, :]
    evs = np.sort(np.linalg.eigvalsh(T))[::-1]
    return float(evs[1] / evs[0]), float(-math.log(evs[1] / evs[0]))

def exact_1p_tube_transfer_u1(beta, n_quad=64, nmax=24):
    """Exact spectrum of T = V^{1/2} K_{4-link} V^{1/2} on 1 spatial plaquette (U(1))."""
    u = u1_u(beta, nmax)
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    w_th = 0.5 * math.pi * gw
    haar = (1.0 / math.pi) * w_th
    n = np.arange(nmax + 1)[:, None]
    cos_m = np.cos(n * th[None, :])
    mult = np.ones(nmax + 1); mult[1:] = 2.0
    K4_ev = (cos_m.T * (mult * (u ** 4))[None, :]) @ cos_m
    v_half = np.exp(0.5 * beta * (np.cos(th) - 1.0)) * np.sqrt(haar)
    T_ev = (v_half[:, None] * K4_ev) * v_half[None, :]
    ev_e = np.sort(np.linalg.eigvalsh(T_ev))[::-1]
    # Odd sector:
    sin_m = np.sin(np.arange(1, nmax + 1)[:, None] * th[None, :])
    K4_od = (sin_m.T * (2.0 * (u[1:] ** 4))[None, :]) @ sin_m
    T_od = (v_half[:, None] * K4_od) * v_half[None, :]
    ev_o = np.sort(np.linalg.eigvalsh(T_od))[::-1]
    lam1 = max(ev_e[1], ev_o[0]) / ev_e[0]
    return float(lam1), float(-math.log(lam1))

print(f"  {'beta':6s} | {'SU2 u_1/2':9s} | {'SU2 2u_1/2':10s} | {'SU2 T_1P l1/l0':14s} | {'m_1P(SU2)':9s} | {'U1 T_1P l1/l0':13s} | {'m_1P(U1)':9s} | {'SU2 ||rho-1||_2':15s}")
print("  " + "-" * 102)
for beta in (0.65, 1.00, 1.50, 2.00, 2.25, 2.40, 3.00):
    u_s, d_s = su2_u(beta)
    l_s, m_s = exact_1p_tube_transfer_su2(beta)
    l_u, m_u = exact_1p_tube_transfer_u1(beta)
    rho_l2 = math.sqrt(float(np.sum((d_s[1:] * u_s[1:]) ** 2)))
    print(f"  {beta:6.2f} | {u_s[1]:9.5f} | {2*u_s[1]:10.5f} | {l_s:14.6f} | {m_s:9.5f} | {l_u:13.6f} | {m_u:9.5f} | {rho_l2:15.5f}")

# ==============================================================================
# PART 4C: EXACT 4D CUBIC S_C T_28 ON Q_1 (8 CUBES, 168 PAIRS) — TEST ON INTERPOLATING 4D GAUSSIAN Q_1!
#   Remember Probe 3 Part B: S_C (S_C - 1)(S_C - 2) = 6 * T_56 at beta = 0 (ZERO SLACK!).
#   Wait: let's derive the EXACT non-commuting cubic inequality for S_C T_28 on Q_1!
#   S_C = sum_{a=0}^7 E_a,  T_28 = sum_{b<c} E_{b u c},  T_56 = sum_{a<b<c} E_{a u b u c}.
#   1) Quadratic step (already in PILLAR2-Q1-UNCONDITIONAL-SU2.md):
#      S_C^2 <= (1 + rho_opp + 6*rho_adj) S_C + 2*(1 - r_min) T_28
#      =>  y := <v, T_28 v> >= (s^2 - B_C s) / (2*(1 - r_min))   where s = <v, S_C v>, B_C = 1 + rho_opp + 6*rho_adj.
#   2) Cubic step (EXACT 4D analogue of C2ATTACK-70 Theorem 70.4!):
#      Re<v, S_C T_28 v> = 2 y + sum_{a} sum_{b<c, a not in {b,c}} Re<v, E_a E_{b u c} v>.
#      For each of the 168 off-diagonal pairs (a, {b, c}):
#        Re<v, E_a E_{b u c} v> = <v, E_{a u b u c} v> + Re<v, (E_a - E_{a u b u c})(E_{b u c} - E_{a u b u c}) v>
#        By single-cube enclosure (E_a vs E_{b u c} inside C_3^{(a)} vs (C_3^{(a)})^c):
#          <= (1 - r_Ca) <v, E_{a u b u c} v> + r_Ca * [ (1/2 lambda) <v, E_a v> + (lambda / 2) <v, E_{b u c} v> ]!
#      Summing over all 168 pairs (each a appears 21 times; each {b,c} appears 6 times; each {a,b,c} appears 3 times!):
#        Re<v, S_C T_28 v> <= 2 y + 3 (1 - r_Ca) s_56 + r_Ca * [ (21 / (2 lam)) s + 3 lam y ]!
#      On the LHS, since S_C is self-adjoint and v is unit eigenvector of S_C with eigenvalue s:
#        Re<v, S_C T_28 v> = s * y!
#      Rearranging:
#        (s - 2 - 3 lam r_Ca) * y <= (21 r_Ca / (2 lam)) * s + 3 (1 - r_Ca) * s_56!
#      Substitute y >= (s^2 - B_C s) / (2 (1 - r_min)):
#        (s - 2 - 3 lam r_Ca) * (s^2 - B_C s) / (2 (1 - r_min)) <= (21 r_Ca / (2 lam)) * s + 3 (1 - r_Ca) * s_56!
#   CHECK AT beta = 0 (r_Ca = 0, r_min = 0, B_C = 1, s_56 = 10 on 1-link mode):
#      (s - 2)(s^2 - s) / 2 <= 30  <=>  s(s-1)(s-2) <= 60  <=>  s <= 5.000000 EXACTLY (100% ZERO SLACK)!!
#   TEST THIS RIGHT NOW ON INTERPOLATING 4D GAUSSIAN Q_1 (u in [0.3, 1.0])!
# ==============================================================================
print("\n[PART 4C] EXACT 4D CUBIC S_C T_28 TEST ON INTERPOLATING 4D GAUSSIAN Q_1 (u=1 is Free Maxwell!):")
links1, lidx1, M0_1, plaqs1 = build_q_box_with_plaqs(1)
nL1 = len(links1)
cubes1 = []
for ori in range(4):
    for val in (0, 1):
        cl = [i for i, (x, mu) in enumerate(links1) if mu != ori and x[ori] == val]
        cubes1.append(sorted(cl))

def solve_cubic_q1(B_C, r_min, r_Ca, s_56):
    # Find largest s in [0, 8] satisfying the inequality for the optimal lam > 0!
    best_s = 8.0
    for lam in np.linspace(0.05, 5.0, 200):
        # Find root s in [2 + 3*lam*r_Ca, 8] of LHS(s) = RHS(s)
        c_y = 2.0 + 3.0 * lam * r_Ca
        c_s = 21.0 * r_Ca / (2.0 * lam)
        c_0 = 3.0 * (1.0 - r_Ca) * s_56
        denom = 2.0 * (1.0 - r_min)
        # f(s) = (s - c_y)*(s^2 - B_C*s)/denom - c_s*s - c_0
        lo, hi = max(c_y, B_C), 8.0
        if (hi - c_y) * (hi * hi - B_C * hi) / denom - c_s * hi - c_0 <= 0:
            s_root = 8.0
        else:
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                val = (mid - c_y) * (mid * mid - B_C * mid) / denom - c_s * mid - c_0
                if val <= 0:
                    lo = mid
                else:
                    hi = mid
            s_root = hi
        if s_root < best_s:
            best_s = s_root
    return best_s

print(f"  {'u_Gauss':7s} | {'g_C3':7s} | {'Q_true':7s} | {'r_opp':6s} | {'r_adj':6s} | {'r_Ca':6s} | {'s56_tr':7s} | {'Q_cubLB':7s} | {'gC3*Qcub':8s} | {'2g-1':8s}")
print("  " + "-" * 94)
for u in (0.30, 0.50, 0.70, 0.80, 0.90, 0.95, 1.00):
    # Interpolating Gaussian on Q_1: M = (1 - u)*6*I + u*(M0_1 + 3*I_ext) -> wait: on Q_1, each link touches 3 internal plaqs
    # and 3 external plaqs, so exact Free Maxwell precision matrix on Q_1 with pinned boundary is M_FM = M0_1 + 3*I!
    # Wait: at u=1, M = M0_1 + 3*I (diagonal = 6, since each link has 3 internal + 3 external plaqs!).
    M = 6.0 * (1.0 - u) * np.eye(nL1) + u * (M0_1 + 3.0 * np.eye(nL1))
    eM, UM = np.linalg.eigh(M)
    Wh = (UM * np.sqrt(eM)[None, :]) @ UM.T
    # Projections E_a = I - P_{C_3^a}
    Es = []
    for cl in cubes1:
        P = Wh[:, cl] @ np.linalg.inv(M[np.ix_(cl, cl)]) @ Wh[:, cl].T
        Es.append(np.eye(nL1) - P)
    # Exact g_{C_3} (min eig of sum_{e in C_3} P_e inside C_3? No, in Gaussian, each link has M_{ee}=6,
    # and on C_3^a with fixed complement, M_{C_3, C_3} has min eig / 6):
    M_c3 = M[np.ix_(cubes1[0], cubes1[0])]
    g_c3 = float(np.linalg.eigvalsh(M_c3)[0]) / 6.0
    SC = sum(Es)
    s_true = float(np.linalg.eigvalsh(SC)[-1])
    Q_true = (8.0 - s_true) / 3.0
    # Compute r_opp, r_adj, r_Ca = rho(C_3^a, (C_3^a)^c), and exact ||T_56|| on 1-link (linear) modes!
    # For Gaussian, maximal correlation between disjoint/overlapping subspaces = ||(E_a - E_{a u b})(E_b - E_{a u b})||!
    def union_E(idxs):
        U = sorted(set().union(*[cubes1[i] for i in idxs]))
        P = Wh[:, U] @ np.linalg.inv(M[np.ix_(U, U)]) @ Wh[:, U].T
        return np.eye(nL1) - P
    E01 = union_E([0, 1])  # opposite cubes (ori=0, val=0,1)
    E02 = union_E([0, 2])  # adjacent cubes (ori=0, val=0; ori=1, val=0)
    r_opp = float(np.linalg.svd((Es[0] - E01) @ (Es[1] - E01), compute_uv=False)[0])
    r_adj = float(np.linalg.svd((Es[0] - E02) @ (Es[2] - E02), compute_uv=False)[0])
    # Single-cube enclosure r_Ca = rho(C_3^0, (C_3^0)^c):
    comp0 = sorted(set(range(nL1)) - set(cubes1[0]))
    P_comp0 = Wh[:, comp0] @ np.linalg.inv(M[np.ix_(comp0, comp0)]) @ Wh[:, comp0].T
    E_comp0 = np.eye(nL1) - P_comp0
    # Note: E_0 E_comp0 has intersection 0 (since C_3^0 u comp0 = all links -> E_{all} = 0 on linear modes!)
    r_Ca = float(np.linalg.svd(Es[0] @ E_comp0, compute_uv=False)[0])
    # Exact T_56 on linear modes:
    T56 = np.zeros((nL1, nL1))
    for a in range(8):
        for b in range(a + 1, 8):
            for c in range(b + 1, 8):
                T56 += union_E([a, b, c])
    s56_tr = float(np.linalg.eigvalsh(T56)[-1])
    B_C = 1.0 + r_opp + 6.0 * r_adj
    r_min = min(r_opp, r_adj)
    s_ub = solve_cubic_q1(B_C, r_min, r_Ca, s56_tr)
    Q_cub = (8.0 - s_ub) / 3.0
    prod_val = g_c3 * Q_cub
    print(f"  {u:7.2f} | {g_c3:7.4f} | {Q_true:7.4f} | {r_opp:6.4f} | {r_adj:6.4f} | {r_Ca:6.4f} | {s56_tr:7.4f} | {Q_cub:7.4f} | {prod_val:8.4f} | {2*prod_val-1:+8.4f}")

# ==============================================================================
# PART 4D: EXACT TWO-PLAQUETTE & MULTI-SCALE CHARACTER CONTRACTION (SU(2) vs U(1))
#   Check the EXACT non-Abelian Schur suppression across [0.65, 2.40] for:
#     (a) 2x2 planar plaquette blocking (4 plaquettes -> 1 coarse plaquette)
#     (b) 3D 2x2x2 cube blocking (24 internal plaquettes)
#     (c) Exact Migdal-Kadanoff vs True 4D SU(2) vs True 4D U(1) character ratios!
# ==============================================================================
print("\n[PART 4D] EXACT NON-ABELIAN CHARACTER CONTRACTION DIAGNOSTIC (SU(2) vs U(1) AT beta in [0.65, 2.40]):")
print("  Comparing 1-plaquette u_1, 2x2 planar u_1^4, C_3 face-transfer lam1, and 1-step exact planar area-law ratio:")
print(f"  {'beta':6s} | {'SU2 u1':8s} | {'SU2 u1^4':9s} | {'SU2 (4u1^4)':11s} | {'U1 u1':8s} | {'U1 u1^4':9s} | {'U1 (2u1^4)':10s} | {'SU2/U1 u^4':10s}")
print("  " + "-" * 86)
for beta in (0.65, 1.00, 1.50, 2.00, 2.25, 2.40):
    us, ds = su2_u(beta)
    uu = u1_u(beta)
    print(f"  {beta:6.2f} | {us[1]:8.5f} | {us[1]**4:9.6f} | {4*(us[1]**4):11.6f} | {uu[1]:8.5f} | {uu[1]**4:9.6f} | {2*(uu[1]**4):10.6f} | {(us[1]**4)/(uu[1]**4):9.4f}x")

print(f"\nPROBE 4 DONE in {time.time()-t0:.2f}s")
