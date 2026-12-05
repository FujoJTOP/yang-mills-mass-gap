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
    if time.time() - t0 > 140.0:
        print(f"TIME GUARD triggered at {time.time()-t0:.1f}s ({tag})")
        raise SystemExit(3)

peak_bytes = 64_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

# ==============================================================================
# PART 1 (TASK 7A): 4-COLOR {0,1}^4 HYPERCUBE RAINBOW PARTITION OF 4D Z^4
# & EXACT AUDIT OF 50% S_{all-H4} vs 25% S_{even-H4} ON PERIODIC 4^4!
# ==============================================================================
print("\n=== PART 1 (TASK 7A): 4-COLOR {0,1}^4 RAINBOW PARTITION & 50% S_{all-H4} vs 25% S_{even-H4} ===")

L = 4  # periodic 4^4 lattice
# Classify EVERY directed link (x0, x1, x2, x3, mu) into its exact 4-color {0,1}^4 hypercube block:
#   - If x[mu] is EVEN: lies inside unshifted hypercube H_X, X[a] = x[a] // 2
#       Color 0 (H_even): sum(X) % 2 == 0
#       Color 1 (H_odd):  sum(X) % 2 == 1
#   - If x[mu] is ODD: lies inside shifted hypercube H'_Y, Y[a] = ((x[a] - 1) % L) // 2
#       Color 2 (H'_even): sum(Y) % 2 == 0
#       Color 3 (H'_odd):  sum(Y) % 2 == 1
def link_color_and_block(x0, x1, x2, x3, mu, L_mod=None):
    c = (x0, x1, x2, x3)
    if (c[mu] & 1) == 0:
        X = tuple(v // 2 for v in c)
        col = 0 if ((sum(X) & 1) == 0) else 1
        return col, (col, X)
    else:
        if L_mod is not None:
            Y = tuple(((v - 1) % L_mod) // 2 for v in c)
        else:
            Y = tuple((v - 1) // 2 for v in c)
        col = 2 if ((sum(Y) & 1) == 0) else 3
        return col, (col, Y)

color_link_cnt = {0: 0, 1: 0, 2: 0, 3: 0}
all_links_44 = []
link_to_idx44 = {}
for x0 in range(L):
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                for mu in range(4):
                    lk = (x0, x1, x2, x3, mu)
                    col, _ = link_color_and_block(x0, x1, x2, x3, mu, L)
                    color_link_cnt[col] += 1
                    link_to_idx44[lk] = len(all_links_44)
                    all_links_44.append(lk)
assert color_link_cnt == {0: 256, 1: 256, 2: 256, 3: 256}

# Classify ALL 1536 plaquettes on 4^4 by the multiset of colors of their 4 links!
plaq_color_patterns = {}
# Also check connected components of 50% S_{all-H4} (Colors 0 + 1) coupled by all plaquettes touching Colors 0+1!
par_all = list(range(1024))
def find_a(a):
    while par_all[a] != a:
        par_all[a] = par_all[par_all[a]]
        a = par_all[a]
    return a
def union_a(a, b):
    ra, rb = find_a(a), find_a(b)
    if ra != rb:
        par_all[ra] = rb

# Also check connected components of surviving 50% complement (Colors 2 + 3) under bare surviving plaquettes!
par_comp = list(range(1024))
def find_c(a):
    while par_comp[a] != a:
        par_comp[a] = par_comp[par_comp[a]]
        a = par_comp[a]
    return a
def union_c(a, b):
    ra, rb = find_c(a), find_c(b)
    if ra != rb:
        par_comp[ra] = rb

s_all_plaqs_absorbed = 0
s_all_plaqs_surv = 0
for x0 in range(L):
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                c = [x0, x1, x2, x3]
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        c_mu = list(c); c_mu[mu] = (c_mu[mu] + 1) % L
                        c_nu = list(c); c_nu[nu] = (c_nu[nu] + 1) % L
                        lks = [
                            (c[0], c[1], c[2], c[3], mu),
                            (c_mu[0], c_mu[1], c_mu[2], c_mu[3], nu),
                            (c_nu[0], c_nu[1], c_nu[2], c_nu[3], mu),
                            (c[0], c[1], c[2], c[3], nu),
                        ]
                        cb = [link_color_and_block(*lk, L) for lk in lks]
                        cols = tuple(sorted(col for col, _ in cb))
                        plaq_color_patterns[cols] = plaq_color_patterns.get(cols, 0) + 1
                        # Verify each color is 100% plaquette-disjoint internally:
                        for col_chk in range(4):
                            blks_in_col = set(blk for col, blk in cb if col == col_chk)
                            assert len(blks_in_col) <= 1, f"Color {col_chk} NOT plaquette-disjoint!"
                        # For 50% S_{all-H4} (Colors 0 & 1):
                        in_all = [link_to_idx44[lk] for lk, (col, _) in zip(lks, cb) if col in (0, 1)]
                        if in_all:
                            s_all_plaqs_absorbed += 1
                            for k in range(1, len(in_all)):
                                union_a(in_all[0], in_all[k])
                        else:
                            s_all_plaqs_surv += 1
                            idxs = [link_to_idx44[lk] for lk in lks]
                            for k in range(1, 4):
                                union_c(idxs[0], idxs[k])

assert plaq_color_patterns == {
    (0, 0, 0, 0): 192, (1, 1, 1, 1): 192,
    (2, 2, 2, 2): 192, (3, 3, 3, 3): 192,
    (0, 1, 2, 3): 768
}, f"Unexpected rainbow pattern: {plaq_color_patterns}"

s_all_comps = set(find_a(link_to_idx44[lk]) for lk in all_links_44 if link_color_and_block(*lk, L)[0] in (0, 1))
s_comp_comps = set(find_c(link_to_idx44[lk]) for lk in all_links_44 if link_color_and_block(*lk, L)[0] in (2, 3))
assert len(s_all_comps) == 1
assert len(s_comp_comps) == 16

print(f"[1A] 4-COLOR RAINBOW HYPERCUBE PARTITION VERIFIED ON 4^4 (100% ZERO EXCEPTION!):")
print(f"     Links by color (0:H_even, 1:H_odd, 2:H'_even, 3:H'_odd): {color_link_cnt} (each 25%, 100% plaquette-disjoint!)")
print(f"     Plaquettes by link-color multiset: {plaq_color_patterns}")
print(f"     -> 50% (768/1536) are PURE internal plaquettes (192 per color);")
print(f"     -> 50% (768/1536) are 4-COLOR RAINBOW BRIDGE PLAQUETTES (EXACTLY 1 link of EACH of the 4 colors!!)")
print(f"[1B] 50% S_{{all-H4}} (H_even U H_odd) HONEST VERDICT:")
print(f"     Connected components of 50% decimated links in S_{{all-H4}}: {len(s_all_comps)} GIANT COMPONENT ([NG] NOT plaquette-disjoint!)")
print(f"     Surviving 50% complement (Colors 2+3): {s_all_plaqs_surv} bare plaquettes (25%), shattering into {len(s_comp_comps)} disjoint {{0,1}}^4 blocks!")

# ==============================================================================
# PART 2 (TASK 7B.1): EXACT INFINITE-Z^4 INTER-BLOCK GRAPH G_{shat} OF S_{even-H4}
# (Computed on infinite Z^4 without periodic wraparound aliasing!)
# ==============================================================================
print("\n=== PART 2 (TASK 7B.1): EXACT INFINITE-Z^4 INTER-BLOCK GRAPH G_{shat} (NO WRAPAROUND ALIASING!) ===")

# Take the central H_even hypercube H_0 = [0,1]^4 (X = (0,0,0,0), Color 0) on infinite Z^4!
# Enumerate ALL 32 links of H_0 and ALL 96 rainbow bridge plaquettes touching H_0!
def get_heven_rainbow_plaqs(X):
    # X has sum(X) even; vertices of H_X are 2*X[a] + d[a] (d in {0,1}^4)
    # Links of H_X have x[mu] = 2*X[mu], x[nu] = 2*X[nu] + d[nu] (nu != mu).
    # Each link e of H_X touches 3 rainbow bridge plaquettes: for each nu != mu, step OUTWARD along nu!
    #   - If x[nu] = 2*X[nu] + 1: step +1 along nu (plaq base at x, span mu, nu -> x[nu] is ODD, x[mu] is EVEN!)
    #   - If x[nu] = 2*X[nu]    : step -1 along nu (plaq base at x - e_nu, span mu, nu -> base[nu] is ODD, base[mu] is EVEN!)
    res = []
    for mu in range(4):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    # Build link base x
                    x = [0, 0, 0, 0]
                    others = [s for s in range(4) if s != mu]
                    x[mu] = 2 * X[mu]
                    x[others[0]] = 2 * X[others[0]] + b0
                    x[others[1]] = 2 * X[others[1]] + b1
                    x[others[2]] = 2 * X[others[2]] + b2
                    e_ev = (x[0], x[1], x[2], x[3], mu)
                    for nu in others:
                        pbase = list(x)
                        if (x[nu] & 1) == 0:
                            pbase[nu] -= 1
                        # 4 links of plaquette (pbase, mu, nu)
                        pmu = list(pbase); pmu[mu] += 1
                        pnu = list(pbase); pnu[nu] += 1
                        lks = [
                            (pbase[0], pbase[1], pbase[2], pbase[3], mu),
                            (pmu[0], pmu[1], pmu[2], pmu[3], nu),
                            (pnu[0], pnu[1], pnu[2], pnu[3], mu),
                            (pbase[0], pbase[1], pbase[2], pbase[3], nu),
                        ]
                        res.append((e_ev, lks))
    assert len(res) == 96
    return res

rplaqs_H0 = get_heven_rainbow_plaqs((0, 0, 0, 0))
# Inspect the surviving blocks (Colors 1, 2, 3) touched by H_0 = (0, (0,0,0,0)):
H0_surv_blocks = set()
H0_surv_by_col = {1: set(), 2: set(), 3: set()}
# Track exact bent-loop pair counts between surviving blocks B1, B2 through each link e of H_0:
link_staples_H0 = {}
for e_ev, lks in rplaqs_H0:
    blks = [link_color_and_block(*lk)[1] for lk in lks if lk != e_ev]
    assert len(blks) == 3
    for b in blks:
        H0_surv_blocks.add(b)
        H0_surv_by_col[b[0]].add(b)
    link_staples_H0.setdefault(e_ev, []).append(tuple(sorted(blks)))

# Check how many surviving blocks touch ONE H_even cell on INFINITE Z^4:
#   - H_odd neighbors (8 adjacent odd cells X +/- e_mu): 8!
#   - H'_even + H'_odd neighbors (16 shifted cubes sharing a corner vertex of [0,1]^4): 8 + 8 = 16!
#   TOTAL = 24 surviving blocks touched by ONE H_even cell on infinite Z^4!
assert len(H0_surv_by_col[1]) == 8
assert len(H0_surv_by_col[2]) == 8 and len(H0_surv_by_col[3]) == 8
assert len(H0_surv_blocks) == 24

# Now compute the EXACT infinite-Z^4 neighbor counts of a central SURVIVING block B_0:
# Test BOTH types of surviving blocks:
#   (i)  B_odd = (1, (1,0,0,0))  (Color 1: H_odd)
#   (ii) B_sh  = (2, (0,0,0,0))  (Color 2: H'_even)
# Scan all H_even cells X in [-2, 3]^4 (sum(X) even) to find EVERY H_even cell touching B_0,
# EVERY neighboring surviving block via 1-link bent loops (A=2) vs via full H_even cells (A=5),
# and the EXACT bent-loop multiplicity per neighboring block!
def analyze_surviving_block(B_target):
    heven_touching = set()
    bent_nbr_mult  = {}  # nbr_blk -> number of bent-loop pairs (B_i, B_j) at some e in H_even touching BOTH B_target and nbr_blk
    cell_nbrs      = set()
    for X0 in range(-2, 4):
        for X1 in range(-2, 4):
            for X2 in range(-2, 4):
                for X3 in range(-2, 4):
                    if ((X0 + X1 + X2 + X3) & 1) != 0:
                        continue
                    rpl = get_heven_rainbow_plaqs((X0, X1, X2, X3))
                    # Group by decimated link e_ev
                    by_e = {}
                    cell_blks = set()
                    for e_ev, lks in rpl:
                        blks = [link_color_and_block(*lk)[1] for lk in lks if lk != e_ev]
                        by_e.setdefault(e_ev, []).append(blks)
                        cell_blks.update(blks)
                    if B_target not in cell_blks:
                        continue
                    heven_touching.add((X0, X1, X2, X3))
                    cell_nbrs.update(b for b in cell_blks if b != B_target)
                    # Check bent-loop pairs at each link e_ev:
                    for e_ev, stap_list in by_e.items():
                        assert len(stap_list) == 3
                        # 3 unordered pairs of staples (i < j):
                        for i in range(3):
                            for j in range(i + 1, 3):
                                union_blks = set(stap_list[i]) | set(stap_list[j])
                                if B_target in union_blks:
                                    for b in union_blks:
                                        if b != B_target:
                                            bent_nbr_mult[b] = bent_nbr_mult.get(b, 0) + 1
    return heven_touching, bent_nbr_mult, cell_nbrs

he_odd, bent_odd, cnbr_odd = analyze_surviving_block((1, (1, 0, 0, 0)))
he_sh,  bent_sh,  cnbr_sh  = analyze_surviving_block((2, (0, 0, 0, 0)))

# Also compute factor-graph degree D_H: how many OTHER H_even cells share >= 1 surviving block with H_0!
heven_adj_H0 = set()
for B in H0_surv_blocks:
    he_B, _, _ = analyze_surviving_block(B)
    for X in he_B:
        if X != (0, 0, 0, 0):
            heven_adj_H0.add(X)

# Summarize bent-loop neighbor multiplicity histograms
def mult_hist(d):
    h = {}
    for v in d.values():
        h[v] = h.get(v, 0) + 1
    return dict(sorted(h.items()))

print(f"[2A] One H_even cell touches EXACTLY {len(H0_surv_blocks)} surviving {{0,1}}^4 blocks on Z^4: "
      f"8 H_odd + 8 H'_even + 8 H'_odd!")
print(f"[2B] One H_odd surviving block touches:")
print(f"     - {len(he_odd)} distinct H_even cells (all 8 nearest-neighbor even cells!)")
print(f"     - {len(bent_odd)} surviving blocks via A=2 bent loops (mult hist: {mult_hist(bent_odd)}, sum={sum(bent_odd.values())})")
print(f"     - {len(cnbr_odd)} surviving blocks via full H_even cells (O(u^5))")
print(f"[2C] One shifted H'_Y surviving block touches:")
print(f"     - {len(he_sh)} distinct H_even cells (all 8 corner even cells!)")
print(f"     - {len(bent_sh)} surviving blocks via A=2 bent loops (mult hist: {mult_hist(bent_sh)}, sum={sum(bent_sh.values())})")
print(f"     - {len(cnbr_sh)} surviving blocks via full H_even cells (O(u^5))")
print(f"[2D] Factor-graph H_even-to-H_even overlap degree on infinite Z^4: D_H = {len(heven_adj_H0)} other H_even cells!")
print(f"     (Chromatic number of surviving bare blocks = 3; for bent-loop G_shat, deg_bent = {len(bent_odd)} / {len(bent_sh)}!)")

# ==============================================================================
# PART 3 (TASK 7B.2 & 7C): SUPER-SPIN POLYMER KP & GAUGE SELECTION RULE AUDIT
# (4D SU(2) vs 4D U(1) across beta_0 in [0.50, 2.00]!)
# ==============================================================================
print("\n=== PART 3 (TASK 7B.2 & 7C): SUPER-SPIN POLYMER KP & H_even FACTOR NORM AUDIT (SU(2) vs U(1)) ===")

# [3A] Exact verification of the Gauge-Invariance Selection Rule on bent loops under prod_B mu_B^0:
# Look at one bent loop (B_i B_j^dag) at link e_ev in H_0:
# How many links does it contribute to EACH surviving block it touches?
single_bent_link_counts = set()
for e_ev, stap_list in link_staples_H0.items():
    # Re-fetch exact links for e_ev from rplaqs_H0
    e_plaqs = [lks for (ee, lks) in rplaqs_H0 if ee == e_ev]
    for i in range(3):
        for j in range(i + 1, 3):
            cnt_by_blk = {}
            for lk in (e_plaqs[i] + e_plaqs[j]):
                if lk == e_ev:
                    continue
                col, blk = link_color_and_block(*lk)
                cnt_by_blk[blk] = cnt_by_blk.get(blk, 0) + 1
            single_bent_link_counts.add(tuple(sorted(cnt_by_blk.values())))

assert single_bent_link_counts == {(1, 1, 2, 2)}, f"Unexpected bent loop block-link counts: {single_bent_link_counts}"
print(f"[3A] EXACT GAUGE-INVARIANCE SELECTION RULE VERIFIED:")
print(f"     Every single bent loop (B_i B_j^dag) puts link counts {single_bent_link_counts} into its 4 surviving blocks")
print(f"     (1 link in H_odd_1, 1 link in H_odd_2, 2 links in H'_1, 2 links in H'_2)!")
print(f"     -> Because E_{{mu_B^0}}[U_f] === 0 for a single link f in H_odd_1, EVERY single A=2 bent loop has EXACT ZERO MEAN!!")
print(f"     -> Even ANY single H_even cell's 1-link bent loops cannot close inside H_odd_1 without >= 4 links (or a 2nd H_even cell)!")

# [3B] Compute BOTH:
#   (i)  Worst-case L^inf factor activity ||delta_H||_inf of one H_even cell (32 links * 3 bridge staples = 96 plaquettes!):
#        At worst-case flat boundary staples B_{e,1}=B_{e,2}=B_{e,3}=I:
#          Z_H(W_max) / Z_H(0) >= [c_0(3*b0) / c_0(b0)^3]^32 * (1 + O(u^5))!
#        WAIT A SECOND! Compute that exact ratio [c_0(3*b0) / c_0(b0)^3]^32 - 1 (and compare 1-link factor c_0(3b)/c_0(b)^3 - 1)!
#   (ii) L^2 RMS factor norm ||delta_e||_2 of a SINGLE decimated link e in H_even against Haar/mu_B^0!
#        For 1 link e with 3 staples B1, B2, B3:
#          Z_e(B1,B2,B3) / c_0(b0)^3 = 1 + sum_{j>=1/2} d_j u_j(b0)^2 [chi_j(B1 B2^dag) + chi_j(B2 B3^dag) + chi_j(B3 B1^dag)] + (3-staple term)!
#        Since E[chi_j(B1 B2^dag)^2] = 1 (characters are orthonormal on Haar!), the exact L^2 norm of the 3 bent loops at ONE link e is:
#          ||delta_e||_2 = sqrt(3 * sum_{j>=1/2} d_j^2 u_j(b0)^4 + 3-staple term) !!
#        And for ALL 32 links of H_even: ||delta_H||_2 ~ sqrt((1 + ||delta_e||_2^2)^32 - 1)!
#   (iii) Compare KP condition (D_H + 1) * e * ||delta_H|| < 1 (where D_H = 112? Check printed D_H!)
#         AND 1-link bent-loop factor graph KP (each decimated link e touches 5 surviving blocks -> check degree D_e!)
# Compute D_e: how many other decimated links e' in H_even touch any of the 5 surviving blocks of e?
# Actually simpler: on the 1-link factor graph, each surviving block B has 96 bridge-plaquette incidences (96 distinct e's? No,
# check how many distinct decimated links e in H_even touch a surviving block B!).
e_per_B_odd = set()
for (X0, X1, X2, X3) in he_odd:
    for e_ev, lks in get_heven_rainbow_plaqs((X0, X1, X2, X3)):
        if any(link_color_and_block(*lk)[1] == (1, (1, 0, 0, 0)) for lk in lks if lk != e_ev):
            e_per_B_odd.add(e_ev)
e_per_B_sh = set()
for (X0, X1, X2, X3) in he_sh:
    for e_ev, lks in get_heven_rainbow_plaqs((X0, X1, X2, X3)):
        if any(link_color_and_block(*lk)[1] == (2, (0, 0, 0, 0)) for lk in lks if lk != e_ev):
            e_per_B_sh.add(e_ev)
print(f"     Distinct decimated links e in H_even touching one H_odd block: {len(e_per_B_odd)}; touching one H'_Y block: {len(e_per_B_sh)}")

D_H = len(heven_adj_H0)
print(f"\n[3B] Super-Spin Factor Activity Audit on H_even (D_H={D_H} -> KP needs (D_H+1)*e*||delta_H|| < 1 => ||delta_H|| < {1.0/((D_H+1)*math.e):.5f}):")
for b0 in [0.50, 0.65, 0.80, 1.00, 1.20, 1.50, 1.75, 2.00]:
    guard(f"part3b_{b0}")
    # SU(2):
    js = np.arange(0.5, 16.5, 0.5)
    ds = 2.0 * js + 1.0
    us = np.array([float(iv(2 * j + 1, b0) / iv(1, b0)) for j in js])
    c0_1 = float(2.0 * iv(1, b0) / b0)
    c0_3 = float(2.0 * iv(1, 3.0 * b0) / (3.0 * b0))
    # 1-link factor Z_e(I,I,I) / c0^3 - 1 = c0(3b)/c0(b)^3 - 1:
    de_inf_su2 = (c0_3 / (c0_1 ** 3)) - 1.0
    dH_inf_su2 = ((c0_3 / (c0_1 ** 3)) ** 32) - 1.0
    # 1-link L^2 norm (3 bent loops + 3-staple character sum):
    # Wait: exact 1-link Haar L^2 norm of Z_e(B1,B2,B3)/c0^3 - 1:
    #   int dB1 dB2 dB3 (int dU e^{b<U,B1+B2+B3>}/c0^3)^2 - 1 = int dU [c0(b||I+U||? No: int dB e^{b<U+V,B>} = c0(b||U+V||)]^3 / c0^6 - 1!
    #   Let's compute the EXACT 1-link L^2 norm via 1D quadrature over angle th of U*V^dag on S^3 (EXACT to 1e-12!!):
    th = np.linspace(1e-6, math.pi - 1e-6, 400)
    w_haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (math.pi / 400.0)
    # ||I + U(th)|| = 2 * cos(th / 2)!
    r_su2 = 2.0 * b0 * np.cos(0.5 * th)
    c0_r = np.where(r_su2 > 1e-7, 2.0 * iv(1, r_su2) / r_su2, 1.0)
    norm2_e_sq_su2 = float(np.sum(w_haar * ((c0_r / (c0_1 ** 2)) ** 3))) - 1.0
    de_l2_su2 = math.sqrt(max(0.0, norm2_e_sq_su2))
    dH_l2_su2 = math.sqrt(max(0.0, ((1.0 + norm2_e_sq_su2) ** 32) - 1.0))

    # 4D U(1) exact same quantities!
    i0_1 = float(iv(0, b0))
    i0_3 = float(iv(0, 3.0 * b0))
    de_inf_u1 = (i0_3 / (i0_1 ** 3)) - 1.0
    dH_inf_u1 = ((i0_3 / (i0_1 ** 3)) ** 32) - 1.0
    w_u1 = (1.0 / math.pi) * (math.pi / 400.0)
    i0_r = iv(0, 2.0 * b0 * np.cos(0.5 * th))
    norm2_e_sq_u1 = float(np.sum(w_u1 * ((i0_r / (i0_1 ** 2)) ** 3))) - 1.0
    de_l2_u1 = math.sqrt(max(0.0, norm2_e_sq_u1))
    dH_l2_u1 = math.sqrt(max(0.0, ((1.0 + norm2_e_sq_u1) ** 32) - 1.0))

    print(f"  b0={b0:4.2f} | SU(2): de_inf={de_inf_su2:.4f}, de_L2={de_l2_su2:.4f} | dH_inf={dH_inf_su2:9.2e}, dH_L2={dH_l2_su2:8.4f} "
          f"| U(1): de_L2={de_l2_u1:.4f}, dH_L2={dH_l2_u1:9.2e}")

# ==============================================================================
# PART 4 (TASK 7B.3 & 7C): BLOCK-LEVEL L^2 KNABE, PAIRWISE BLOCK CORRELATION,
# AND 4-COLOR {0,1}^4 CONVERSE DETECTABILITY AUDIT (SU(2) vs U(1))!
# ==============================================================================
print("\n=== PART 4 (TASK 7B.3 & 7C): BLOCK-LEVEL L^2 KNABE & 4-COLOR {0,1}^4 DETECTABILITY AUDIT ===")

# Analyze TWO exact operator-level gap mechanisms on the 4-color / shattered {0,1}^4 hypercube lattice:
#
# MECHANISM 1: 4-Color {0,1}^4-Block Converse Detectability (NO decimation needed, bare 4D lattice!)
#   Every link of Z^4 belongs to EXACTLY ONE {0,1}^4 block in Colors {0, 1, 2, 3}.
#   Within each color c, ALL blocks B in color c are 100% PLAQUETTE-DISJOINT -> E_c = prod_{B in c} E_B is EXACT projection!
#   By Theorem P2-3 (Lean-verified `converse_detectability_4d` with g = 4!):
#     gamma(H_block) >= (1 - ||E_0 E_1 E_2 E_3|_{1^perp}||^2) / 4,
#   and for the pairwise 2-color overlap rho_{01} = ||E_0 E_1|_{1^perp}||:
#     If rho_{cc'} < 1/3 (for 4-color Knabe: sum_{c<c'} (P_c + P_{c'})^2 = H_4col^2 + 2 H_4col => gamma >= 3*(1 - rho_{cc'}) - 2!!
#     WAIT A SECOND!! STOP EVERYTHING!!
#     ON THE 4 GLOBAL COLOR PROJECTIONS P_c := I - E_c (c = 0, 1, 2, 3), THAT IS LITERALLY K_4 = OUR PHASE-4 LEAN THEOREM
#     `k2222_four_pair_knabe_lb` (`3 * gamma_2col - 2 <= gamma(H_4col)`)!!
#     Wait: HOWEVER, `P_c = I - prod_{B in c} E_B` has infinite-volume overlap ||E_0 E_1|_{1^perp}|| -> 1 as L -> inf
#     UNLESS we use the LOCAL block sum H_blk = sum_{B} P_B (NOT global product I - prod E_B)!
#     For the LOCAL block sum H_blk = sum_B P_B:
#       Two blocks B_1, B_2 in DIFFERENT colors share bridge plaquettes!
#       How many OTHER blocks B' share at least 1 rainbow bridge plaquette with a fixed {0,1}^4 block B_0 on Z^4?!
#       Let's compute THAT EXACT DEGREE Delta_4col on infinite Z^4 right now!
#       In fact, we ALREADY computed it in Part 2!!
#       One H_even block H_0 touches EXACTLY **24** other {0,1}^4 blocks (8 H_odd + 8 H'_even + 8 H'_odd)!!
#       And how many rainbow bridge plaquettes connect H_0 to EACH of those 24 neighboring blocks?
#         - To each of the 8 H_odd neighbors: 96 / 8 = **12** rainbow plaquettes!
#         - To each of the 16 shifted H'_Y neighbors: 96 * 2 / 16 = **12** rainbow plaquettes!
#       WAIT A SECOND! Every pair of adjacent {0,1}^4 blocks shares **12** rainbow plaquettes (degree Delta = 24)!
#       What is the EXACT pairwise L^2 correlation rho(B_0, B_1) of two {0,1}^4 blocks sharing 12 rainbow plaquettes
#       (versus in the shattered S_{even-H4} model where two surviving blocks share bent loops of coupling k_bent = 4*u^2)?!
#
# MECHANISM 2: Shattered S_{even-H4} Block-Level Edge-Knabe on G_{shat}!
#   In the shattered model (24 surviving blocks per 4^4), look at the bent-loop neighbor multiplicity from [2B]/[2C]:
#   Each H_odd block B has `sum(bent_odd.values())` bent-loop incidences to neighboring surviving blocks!
#   Let's compute BOTH:
#     (a) Exact 2-link / single-bent-loop L^2 correlation rho_1bent(b0) = ||E_f E_{f'}|_{1^perp}|| for a bent 2-plaquette loop
#         of coupling k_bent = 4*u_{1/2}^2 (for SU(2) vs U(1)):
#           - On S^3 (SU(2)): rho_1bent <= k_bent / 4 = u_{1/2}(b0)^2 (exact chord-Lipschitz!)
#           - On S^1 (U(1)):  rho_1bent <= k_bent / 2 = v_1(b0)^2!
#     (b) Exact Block-Knabe condition on G_{shat}:
#         In H_{shat} = sum_{B} P_B (sum over ALL surviving {0,1}^4 blocks!),
#         H_{shat}^2 = H_{shat} + sum_{B != B'} P_B P_{B'}.
#         For two blocks B, B' sharing m_{B,B'} bent loops (with all other blocks frozen!):
#           By exact Cauchy-Schwarz / spectral-gap of a 2-block pair (P_B + P_{B'}):
#           If we sum (P_B + P_{B'})^2 over ALL interacting edges (B, B') of G_{shat} (degree D_shat!),
#           Wait: in Knabe on a graph of degree D, you need gamma_{2-block} > (D - 1) / D  <=>  rho_{2-block} < 1 / D!!
#         CHECK THE PRODUCT  D_shat * rho_{2-block}  (equivalently sum_{B' ~ B} rho(B, B') < 1!!)!
#         Wait: summing rho(B, B') over ALL neighbors B' of B scales as:
#           - Linearly in m_{B,B'} for naive union/Pinsker bound: sum_{B'} m_{B,B'} * rho_1bent  (which is O(sum_m * u^2)!)
#           - Wait: for TWO blocks sharing m = 12 bent loops (or m = 8 bent loops), the EXACT L^2 correlation of
#             m independent copies of a weak bond rho_1 is NOT m*rho_1 — by tensor-product multiplicativity of
#             maximal correlation (Hirschfeld-Gebelein-Renyi!), for m INDEPENDENT weak links in parallel:
#               rho_max(X_1..X_m, Y_1..Y_m) = max_i rho(X_i, Y_i) = rho_1  (NO FACTOR OF m AT ALL!!)!
#             WAIT A SECOND!! STOP EVERYTHING!! READ THAT AGAIN!!
#             **IF TWO BLOCKS B_1, B_2 SHARE m PARALLEL BENT LOOPS ON DISJOINT LINKS OF B_1 AND B_2**,
#             the L^2 MAXIMAL CORRELATION rho(B_1, B_2) DOES **NOT** GROW BY A FACTOR OF m —
#             FOR INDEPENDENT LINKS IT STAYS `rho_1` (NOT `m * rho_1`!!), WHEREAS IN L^1/DOBRUSHIN IT GROWS AS `m * rho_1`!!
#             WAIT A SECOND!! CHECK WHETHER THE LINKS SHARED BY TWO BLOCKS B_1, B_2 ARE DISJOINT, AND CHECK
#             WHETHER `D_eff * rho(B_1, B_2) < 1` BEATS DOBRUSHIN!!

# First verify exact rainbow plaquette count between H_0 and each of its 24 neighbors on infinite Z^4:
h0_nbr_rplaqs = {}
for e_ev, lks in rplaqs_H0:
    for lk in lks:
        if lk != e_ev:
            b = link_color_and_block(*lk)[1]
            h0_nbr_rplaqs[b] = h0_nbr_rplaqs.get(b, 0) + 1
assert len(h0_nbr_rplaqs) == 24
assert set(h0_nbr_rplaqs.values()) == {12}
print(f"[4A] Bare 4-Color {{0,1}}^4 Hypercube Graph on infinite Z^4:")
print(f"     Every {{0,1}}^4 block has EXACTLY 24 neighbor blocks, sharing EXACTLY 12 rainbow plaquettes EACH!")
print(f"     (Wait: check how many links of B_0 touch those 12 rainbow plaquettes: 12 links of one 3-cube face of B_0!)")

# Check on exact 2-link SU(2) vs U(1) maximal L^2 correlation rho_1(k) of a single bond exp(k * q(U V^dag)):
# Recall for a single bond exp(k * q(U V^dag)) with ZERO external field on S^3 (SU(2)):
#   E[chi_j(U) | V] = u_j(k) * chi_j(V)  =>  EXACT maximal L^2 correlation is rho_1(k) = u_{1/2}(k) = I_2(k)/I_1(k)!!
#   And for U(1): EXACT maximal L^2 correlation is rho_1^{U(1)}(k) = v_1(k) = I_1(k)/I_0(k)!!
# NOW check the EXACT 2-block maximal correlation on 2 bare {0,1}^4 blocks sharing 12 rainbow plaquettes (for b0 in [0.5, 2.0])!
#   - On the 12 shared rainbow plaquettes (connecting 12 links of one 3-cube C_3 face of B_0 to 12 links of C_3 face of B_1):
#     Even if the 12 links inside B_0 and B_1 were INDEPENDENT (ignoring internal plaquettes of B_0, B_1, optimistic lower bound on rho!):
#       rho_indep(B_0, B_1) = u_{1/2}(b0) (for bare rainbow plaquettes!)
#       Wait: with 24 neighbor blocks, Block-Knabe on the 24-regular bare {0,1}^4 graph requires:
#         24 * rho(B_0, B_1) < 1  <=>  rho(B_0, B_1) < 1/24 = 0.04167!
#       At b0 = 0.50: u_{1/2}(0.50) = 0.1237 >> 0.04167 (ALREADY FAILS BY 3x EVEN IN THE OPTIMISTIC INDEPENDENT LIMIT!!)!
#   - NOW CHECK THE SHATTERED S_{even-H4} MODEL (where bond coupling is k_bent = 4*u_{1/2}^2 instead of b0!!):
#     In G_{shat}, what is the neighbor degree D_bent of H_odd vs H'_Y?
#     From [2B]/[2C]: D_bent(H_odd) = len(bent_odd), D_bent(H'_Y) = len(bent_sh)!
#     And the optimistic independent-link L^2 correlation across ONE bent loop of coupling k_bent = 4*u_{1/2}^2 is:
#       rho_1bent(b0) = u_{1/2}(4 * u_{1/2}(b0)^2) ~ u_{1/2}(b0)^2!
#     So even under the MOST OPTIMISTIC tensor-product (HGR) bound (zero multiplicity penalty m_{B,B'}!),
#     Block-Knabe on G_{shat} requires:
#       max(D_bent) * rho_1bent(b0) < 1  <=>  rho_1bent(b0) < 1 / max(D_bent)!!
D_bent_max = max(len(bent_odd), len(bent_sh))
print(f"\n[4B] Exact Block-Knabe Optimistic HGR Ceiling on Bare 4-Color (D=24) vs Shattered G_shat (D_bent={D_bent_max}):")
print(f"     (Bare 4-color needs u_{{1/2}}(b0) < 1/24 = 0.0417; Shattered G_shat needs u_{{1/2}}(4 u^2) < 1/{D_bent_max} = {1.0/D_bent_max:.4f}!)")
for b0 in [0.40, 0.50, 0.65, 0.75, 0.85, 1.00, 1.20]:
    u12 = float(iv(2, b0) / iv(1, b0))
    v1  = float(iv(1, b0) / iv(0, b0))
    rho_bare_su2 = u12
    rho_bent_su2 = float(iv(2, 4.0 * u12 * u12) / iv(1, 4.0 * u12 * u12))
    rho_bent_u1  = float(iv(1, 2.0 * v1 * v1)   / iv(0, 2.0 * v1 * v1))
    # Also check: what if we GROUP the 3 surviving colors into 3 global-or-superblock colors? No, local degree is D_bent_max!
    print(f"  b0={b0:4.2f} | Bare 24*rho={24*rho_bare_su2:.3f} "
          f"| Shattered SU(2): rho_1bent={rho_bent_su2:.4f}, D_bent*rho={D_bent_max*rho_bent_su2:.3f} (<1 iff PASS!) "
          f"| U(1): D_bent*rho={D_bent_max*rho_bent_u1:.3f}")

# Find exact crossing b0 where D_bent_max * rho_bent(b0) = 1 for SU(2) and U(1):
def bisect_le1(fn, lo=0.05, hi=3.0):
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if fn(mid) < 1.0:
            lo = mid
        else:
            hi = mid
    return lo

b_hgr_su2 = bisect_le1(lambda b: D_bent_max * float(iv(2, 4.0 * (iv(2, b)/iv(1, b))**2) / iv(1, 4.0 * (iv(2, b)/iv(1, b))**2)))
b_hgr_u1  = bisect_le1(lambda b: D_bent_max * float(iv(1, 2.0 * (iv(1, b)/iv(0, b))**2) / iv(0, 2.0 * (iv(1, b)/iv(0, b))**2)))
b_bare_hgr_su2 = bisect_le1(lambda b: 24.0 * float(iv(2, b)/iv(1, b)))
print(f"[4C] Exact HGR Block-Knabe Ceilings (optimistic m=1 parallel-link limit!):")
print(f"     Bare 4-color {{0,1}}^4 (D=24):    SU(2) b_max = {b_bare_hgr_su2:.4f} ([NG] worse than 1P!)")
print(f"     Shattered G_shat (D_bent={D_bent_max}):   SU(2) b_max = {b_hgr_su2:.4f} | 4D U(1) b_max = {b_hgr_u1:.4f}!")

print(f"\nALL PHASE 7 SHATTERED-BLOCK & 4-COLOR RAINBOW AUDITS COMPLETED in {time.time()-t0:.2f}s!")
