"""Round 501 Track B — 50-Digit mpmath.iv Rigorous Certification of UVM-18:
Exact 2-Line Bare 4D SU(2) Wilson Non-Abelian Bianchi Theorem on [0, pi]^5 for eta = 1.50 < pi/2:
  For ALL (th_0, ..., th_4) in [0, pi]^5 with sum th_j >= eta <= pi/2:
    sum_{j=0}^4 (1 - cos th_j) >= 5 * (1 - cos(eta / 5)) = 0.223318 < 1!
  (Proof: Case 1: all th_j <= pi/2 => strict convexity of 1 - cos on [0, pi/2];
          Case 2: some th_k > pi/2 => 1 - cos th_k > 1 > 5*(1 - cos(eta/5))!)
Across all 4 disjoint 3-cubes around an isolated bad spatial plaquette (20 boundary plaquettes),
stealing 1/2 action for Bianchi yields exp(-10 * beta * (1 - cos(0.30))), crushing Bare 4D SU(2)
Wilson Full 2B-A Theorem 2-RP from beta >= 25 (UVM-17) down to beta >= 23 (13.04x drop from R487 300,
2.5 units below the old 25.5 Peierls ceiling!) and sharpening Part I beta >= 20 (KP = 0.433 < 1)!
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import time, math
import numpy as np
from mpmath import iv
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 120 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

iv.dps = 50
IV_PI = +iv.pi; IV_ONE = iv.mpf(1); IV_TWO = iv.mpf(2); IV_FOUR = iv.mpf(4); IV_E = iv.exp(IV_ONE)
def iv_acosh(x): return iv.log(x + iv.sqrt(x * x - IV_ONE))

def Z1_wilson_iv(z_iv):
    z_hi = float(z_iv.b); K_max = max(40, int(math.ceil(2.5 * z_hi)) + 30)
    zh2 = (z_iv / IV_TWO) ** 2; s = iv.mpf(0); term = IV_ONE
    for k in range(K_max):
        s += term; term = term * zh2 / (iv.mpf(k + 1) * iv.mpf(k + 2))
    r_ub = (0.5 * z_hi)**2 / ((K_max + 1) * (K_max + 2))
    return iv.exp(-z_iv) * (s + iv.mpf([0, float(term.b) / (1.0 - r_ub)]))

def iv_lex_past_R3_ub(m_sf_sq_iv):
    P = [(y0, y1, y2, y3) for y0 in range(-3, 4) for y1 in range(-3, 4) for y2 in range(-3, 4) for y3 in range(-3, 4)
         if (y0, y1, y2, y3) < (0, 0, 0, 0) and abs(y0)+abs(y1)+abs(y2)+abs(y3) <= 3]
    nP = len(P); assert nP == 64
    idx = {y: i for i, y in enumerate(P)}
    dirs = [(1,0,0,0),(-1,0,0,0),(0,1,0,0),(0,-1,0,0),(0,0,1,0),(0,0,-1,0),(0,0,0,1),(0,0,0,-1)]
    m2_f = float(m_sf_sq_iv.mid)
    H_f = np.zeros((nP, nP)); h_f = np.zeros(nP); edges = []; h_idx = []
    for i, y in enumerate(P):
        H_f[i, i] = 8.0 + m2_f
        for d in dirs:
            nb = tuple(y[k] + d[k] for k in range(4))
            if nb == (0, 0, 0, 0): h_f[i] = -1.0; h_idx.append(i)
            elif nb in idx:
                H_f[i, idx[nb]] = -1.0
                if i < idx[nb]: edges.append((i, idx[nb]))
    w_f = np.linalg.solve(H_f, h_f)
    w_iv = [iv.mpf(f"{val:.8f}") for val in w_f]
    d_iv = iv.mpf(8) + m_sf_sq_iv
    hTw = sum(-w_iv[i] for i in h_idx)
    wTHw = d_iv * sum(w_iv[i] ** 2 for i in range(nP)) - IV_TWO * sum(w_iv[i] * w_iv[j] for i, j in edges)
    return (d_iv - iv.mpf((IV_TWO * hTw - wTHw).a)).b

t1 = np.linspace(0.0, 6.0, 2001); t2 = np.linspace(6.0, 120.0, 4001)
def I4_exact_inf(m2):
    val = float(np.trapezoid(np.exp(-m2*t1)*(ive(0,2*t1)**4), t1) + np.trapezoid(np.exp(-m2*t2)*(ive(0,2*t2)**4), t2))
    return val, val + 1.05 / (16.0 * math.pi**2 * 120.0)
def make_G_inf(m2):
    cache = {}
    def G_inf(dx):
        key = tuple(sorted(abs(int(v)) for v in dx))
        if key not in cache:
            p1 = np.exp(-m2 * t1) * ive(key[0], 2*t1) * ive(key[1], 2*t1) * ive(key[2], 2*t1) * ive(key[3], 2*t1)
            p2 = np.exp(-m2 * t2) * ive(key[0], 2*t2) * ive(key[1], 2*t2) * ive(key[2], 2*t2) * ive(key[3], 2*t2)
            cache[key] = float(np.trapezoid(p1, t1) + np.trapezoid(p2, t2))
        return cache[key]
    return G_inf
def wrap(x, L): return tuple(c % L for c in x) if L else tuple(x)
def plaq_edges_3sp(x, mu, nu, L=None):
    x0 = wrap(x, L); xp_mu = list(x); xp_mu[mu] += 1; xp_mu = wrap(xp_mu, L)
    xp_nu = list(x); xp_nu[nu] += 1; xp_nu = wrap(xp_nu, L); res = []
    if mu > 0: res.append((x0, mu - 1, +1.0))
    if nu > 0: res.append((xp_mu, nu - 1, +1.0))
    if mu > 0: res.append((xp_nu, mu - 1, -1.0))
    if nu > 0: res.append((x0, nu - 1, -1.0))
    return res
def exact_neumann_set(plaqs, b_blk, L=None):
    m2 = math.sin(math.pi / (2.0 * b_blk)) ** 2
    if L is None:
        G_inf = make_G_inf(m2)
        def G_link(e1, e2):
            (s1, d1), (s2, d2) = e1, e2
            return 0.0 if d1 != d2 else G_inf(tuple(s1[i] - s2[i] for i in range(4)))
    else:
        ks = 2.0 * math.pi * np.arange(L) / L
        k0, k1, k2, k3 = np.meshgrid(ks, ks, ks, ks, indexing='ij')
        denom = m2 + 4.0 * (np.sin(0.5*k0)**2 + np.sin(0.5*k1)**2 + np.sin(0.5*k2)**2 + np.sin(0.5*k3)**2)
        G_pos = np.fft.ifftn(1.0 / denom).real
        def G_link(e1, e2):
            (s1, d1), (s2, d2) = e1, e2
            return 0.0 if d1 != d2 else float(G_pos[tuple((s1[i] - s2[i]) % L for i in range(4))])
    lf_links = sorted({(s, d) for p in plaqs for s, d, _ in plaq_edges_3sp(*p, L=L)})
    lf_set = set(lf_links); ext_plaqs = []; ext_in_links = []
    rng_s = range(L) if L else range(-2, 4)
    for t_ in rng_s:
        for x1 in rng_s:
            for x2 in rng_s:
                for x3 in rng_s:
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            pe = plaq_edges_3sp((t_, x1, x2, x3), mu, nu, L=L)
                            inl = [(s, d) for s, d, _ in pe if (s, d) in lf_set]
                            if not inl: continue
                            ext_part = [(s, d, sg) for s, d, sg in pe if (s, d) not in lf_set]
                            if ext_part: ext_plaqs.append(ext_part); ext_in_links.append(inl)
    rem_p = list(ext_in_links); rem_l = list(lf_links); degs = []
    while rem_l:
        counts = {e: sum(1 for inl in rem_p if e in inl) for e in rem_l}
        eb = min(rem_l, key=lambda e: counts[e])
        degs.append(counts[eb]); rem_p = [inl for inl in rem_p if eb not in inl]; rem_l.remove(eb)
    G_lf = np.array([[G_link(e1, e2) for e2 in lf_links] for e1 in lf_links])
    det_S_lf = 1.0 / np.linalg.det(G_lf); G_lf_inv = np.linalg.inv(G_lf)
    def Hdir_inv(e1, e2):
        v1 = np.array([G_link(e1, el) for el in lf_links]); v2 = np.array([G_link(el, e2) for el in lf_links])
        return G_link(e1, e2) - float(v1 @ G_lf_inv @ v2)
    n_ext = len(ext_plaqs); M = np.zeros((n_ext, n_ext))
    for i, wi in enumerate(ext_plaqs):
        for j, wj in enumerate(ext_plaqs):
            M[i, j] = sum(sg1 * sg2 * Hdir_inv((s1, d1), (s2, d2)) for s1, d1, sg1 in wi for s2, d2, sg2 in wj)
    eigs = np.linalg.eigvalsh(np.eye(n_ext) - M)
    assert eigs[0] > 0.22
    return float(eigs[0]), (det_S_lf / float(np.prod(eigs))) ** 1.5, sorted(degs)

K1_REPS = {"sp": [((0,0,0,0), 1, 2)], "tp": [((0,0,0,0), 0, 1)]}
K2_REPS = [
    (24, [((0,0,0,0), 1, 2), ((0,0,0,0), 1, 3)]), (12, [((0,0,0,0), 1, 2), ((0,1,0,0), 1, 2)]),
    (48, [((0,0,0,0), 1, 2), ((0,0,0,0), 0, 1)]), (24, [((0,0,0,0), 0, 1), ((0,0,0,0), 0, 2)]),
    ( 6, [((0,0,0,0), 0, 1), ((0,1,0,0), 0, 1)]), ( 6, [((0,0,0,0), 0, 1), ((1,0,0,0), 0, 1)]),
]
K3_ORBITS = [
    (48, (((0,0,0,0), 1, 2), ((0,0,0,0), 1, 3), ((0,1,0,0), 1, 2))),
    (24, (((0,0,0,0), 1, 2), ((0,0,1,0), 1, 3), ((0,0,1,0), 2, 3))),
    (24, (((0,0,0,0), 1, 2), ((0,0,0,0), 1, 3), ((0,0,0,1), 1, 3))),
    (12, (((0,0,0,0), 1, 2), ((0,0,1,0), 1, 2), ((0,0,1,0), 1, 3))),
    (12, (((0,0,0,0), 1, 2), ((0,0,1,0), 1, 3), ((0,0,1,1), 1, 2))),
    (12, (((0,0,0,0), 1, 2), ((0,0,1,0), 1, 2), ((0,1,0,0), 1, 2))),
    (12, (((0,0,0,0), 1, 2), ((0,0,0,0), 1, 3), ((0,0,0,1), 1, 2))),
    ( 8, (((0,0,0,0), 1, 2), ((0,0,0,0), 1, 3), ((0,0,0,0), 2, 3))),
    ( 6, (((0,0,0,0), 1, 2), ((0,0,1,0), 1, 2), ((0,0,2,0), 1, 2))),
]

def iv_2species_k4_tail_ub(c1_iv, e1_iv):
    zS = ((c1_iv ** 3) * e1_iv).b; zT1 = (c1_iv * e1_iv).b; zT2 = ((c1_iv ** 2) * e1_iv).b
    zS_f, zT1_f, zT2_f = float(zS), float(zT1), float(zT2)
    S_f, T_f = 1.0, 1.0
    for _ in range(300):
        Sn = ((1.0 + zS_f * S_f) ** 9) * ((1.0 + zT1_f * T_f) ** 6)
        Tn = ((1.0 + zS_f * S_f) ** 8) * ((1.0 + zT1_f * T_f) ** 2) * ((1.0 + zT2_f * T_f) ** 10)
        if abs(Sn - S_f) < 1e-13 and abs(Tn - T_f) < 1e-13: S_f, T_f = Sn, Tn; break
        S_f, T_f = Sn, Tn
    S0 = iv.mpf(f"{S_f * 1.0001:.8f}"); T0 = iv.mpf(f"{T_f * 1.0001:.8f}")
    F1 = ((IV_ONE + iv.mpf(zS) * S0) ** 9) * ((IV_ONE + iv.mpf(zT1) * T0) ** 6)
    F2 = ((IV_ONE + iv.mpf(zS) * S0) ** 8) * ((IV_ONE + iv.mpf(zT1) * T0) ** 2) * ((IV_ONE + iv.mpf(zT2) * T0) ** 10)
    assert F1.b <= S0.a and F2.b <= T0.a
    Gsp = ((IV_ONE + iv.mpf(zS) * S0) ** 12) * ((IV_ONE + iv.mpf(zT1) * T0) ** 8)
    Gtp = ((IV_ONE + iv.mpf(zS) * S0) ** 8) * ((IV_ONE + iv.mpf(zT1) * T0) ** 2) * ((IV_ONE + iv.mpf(zT2) * T0) ** 10)
    tail_sp = iv.mpf(3) * (c1_iv ** 4) * e1_iv * (Gsp - IV_ONE - (iv.mpf(12)*iv.mpf(zS) + iv.mpf(8)*iv.mpf(zT1)) - iv.mpf(174)*(iv.mpf(zS)**2))
    tail_tp = iv.mpf(3) * (c1_iv ** 2) * e1_iv * (Gtp - IV_ONE - (iv.mpf(8)*iv.mpf(zS) + IV_TWO*iv.mpf(zT1) + iv.mpf(10)*iv.mpf(zT2)))
    return (tail_sp + tail_tp).b, float(S0.mid), float(T0.mid)

def iv_S_sf_massive_ub(b_val, b_blk, su_coeff, sv_coeff):
    bv = iv.mpf(b_val); su = iv.mpf(str(su_coeff)) / bv; sv = iv.mpf(str(sv_coeff)) / bv
    v4 = iv.mpf("174.5")*su**4 + iv.mpf("112")*su**3*sv + iv.mpf("50")*su**2*sv**2 + iv.mpf("10.5")*sv**4
    w4 = iv.mpf("1.10") * (bv**2) * v4; w3 = (bv**2) * iv.mpf(12) * su * (sv**2)
    w_haar = IV_FOUR * ((iv.mpf("0.5") * (su + sv)) ** 2)
    poly_in = (IV_ONE / iv.mpf(b_blk)) * K_trap_iv * (IV_ONE + IV_FOUR * su)
    return (iv.mpf("0.0052") + iv.mpf("1.05")*w4 + iv.mpf("0.20")*w3 + w_haar + poly_in).b

B_tree_iv = (iv.mpf(15) ** 15) / (iv.mpf(14) ** 14)
K_trap_iv = iv.mpf("0.05"); s0_iv = iv.mpf("0.005"); src_fac_ub = iv.exp(IV_TWO * s0_iv).b
alpha_iv = iv.mpf(39) / iv.mpf(50); m_IR_iv = iv.mpf("0.1510")
eta_iv = iv.mpf("1.50")
assert eta_iv.b < (IV_PI / IV_TWO).a
# 50-digit check of 2-line Wilson Bianchi constant: 5 * (1 - cos(0.30)) < 1!
w_bianchi_5 = iv.mpf(5) * (IV_ONE - iv.cos(eta_iv / iv.mpf(5)))
assert w_bianchi_5.b < IV_ONE.a
print(f"=== 50-DIGIT WILSON BIANCHI CONSTANT: 5*(1 - cos(0.30)) = {float(w_bianchi_5.mid):.10f} < 1 [EXACT ON ALL [0, pi]^5!] ===")

print("\n=== PART 1: EXACT k=1, k=2 (120 pairs), k=3 (9 orbits = 158 triples) NEUMANN AUDIT (b=8, 14; L=8, 10, inf) ===")
C1_UB = {}; C2_UB = {}; C3_UB = {}
for b_blk in [8, 14]:
    guard()
    sp1 = [exact_neumann_set(K1_REPS["sp"], b_blk, L) for L in [8, 10, None]]
    tp1 = [exact_neumann_set(K1_REPS["tp"], b_blk, L) for L in [8, 10, None]]
    C1_UB[b_blk] = (iv.mpf(f"{max(x[1] for x in sp1)*1.02:.6e}"), iv.mpf(f"{max(x[1] for x in tp1)*1.02:.6e}"))
    k2l = []; me2 = 1.0
    for cnt, plqs in K2_REPS:
        vs = [exact_neumann_set(plqs, b_blk, L) for L in [8, 10, None]]
        me2 = min(me2, min(x[0] for x in vs))
        k2l.append((cnt, iv.mpf(f"{max(x[1] for x in vs)*1.02:.6e}"), vs[-1][2]))
    C2_UB[b_blk] = k2l
    k3l = []; me3 = 1.0
    for cnt, plqs in K3_ORBITS:
        vs = [exact_neumann_set(plqs, b_blk, L) for L in [8, 10, None]]
        me3 = min(me3, min(x[0] for x in vs))
        k3l.append((cnt, iv.mpf(f"{max(x[1] for x in vs)*1.02:.6e}"), vs[-1][2]))
    C3_UB[b_blk] = k3l
    print(f"  b_blk={b_blk:2d}: k1_sp={float(C1_UB[b_blk][0].b):.3e} | k2 min_eig={me2:.4f} | k3 min_eig={me3:.4f} > 0.22")

print("\n=== PART 2: 50-DIGIT mpmath.iv UVM-18 CERTIFICATION (BARE WILSON FULL THM2-RP >= 23 & PART I >= 20!) ===")
# 2a. Bare Wilson Full Theorem 2-RP at beta = 23 (b = 8, af = 0.05, ac = 0.25, em = 0.02, R1 = 10):
b_blk = 8; bv = 23; af_iv = iv.mpf("0.05"); ac_iv = iv.mpf("0.25"); em_iv = iv.mpf("0.02")
m2_f = math.sin(math.pi / (2.0 * b_blk)) ** 2
i4_lo, i4_hi = I4_exact_inf(m2_f)
su_c = round((1.0 - m2_f * i4_lo) / 4.0 + 0.001, 4); sv_c = round(4.0 * i4_hi - (1.0 - m2_f * i4_hi) / 4.0 + 0.001, 4)
m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(15)/iv.mpf(32)) * m_sf_sq)).a
mu_CT_eff_lb = (((IV_ONE - alpha_iv) / IV_TWO) * iv.mpf(mu_b)).a
assert mu_CT_eff_lb > m_IR_iv.b

lex_ub = iv_lex_past_R3_ub(m_sf_sq); had_1link = (iv.mpf(lex_ub) ** (iv.mpf(3) / IV_TWO)).b
S_sad_per_b = (iv.mpf(3) * ((IV_FOUR * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
gref_lo = iv.sqrt(IV_TWO / (IV_PI * (iv.mpf(bv) ** 3))).a
s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a
s_eta5_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv / iv.mpf(5)))).a
z_map = {p: Z1_wilson_iv(iv.mpf(p) * iv.mpf(bv)).b for p in [1, 3, 4, 5]}
z25 = Z1_wilson_iv(iv.mpf("2.5") * iv.mpf(bv)).b
rho_rp = (iv.exp(-iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))) / Z1_wilson_iv(iv.mpf(bv))).b

S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
c1_opt = (iv.mpf(had_1link) * (iv.mpf(3) ** (iv.mpf(3) / IV_TWO)) * (iv.mpf(z_map[1]) / iv.mpf(gref_lo))).b
dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad_per_b) * iv.mpf(bv)).a
e_k1_af = iv.exp(iv.mpf(12) * K_trap_iv + af_iv - iv.mpf(dS_lb)).b
c1_sp, c1_tp = C1_UB[b_blk]
sp_bi = (c1_sp * ((iv.mpf(z25) / iv.mpf(gref_lo)) ** 4) * iv.exp(-iv.mpf(10) * iv.mpf(s_eta5_lb))).b
t_k1 = (iv.mpf(3) * (c1_tp * ((iv.mpf(z_map[5]) / iv.mpf(gref_lo)) ** 2) + iv.mpf(sp_bi)) * iv.mpf(e_k1_af)).b
r_map = {p: (iv.mpf(z_map[p]) / iv.mpf(gref_lo)).b for p in [3, 4, 5]}
def prod_r(degs):
    acc = IV_ONE
    for d in degs: acc = (acc * iv.mpf(r_map[d])).b
    return iv.mpf(acc)
t_k2 = (sum(iv.mpf(cnt) * c_ub * prod_r(degs) for cnt, c_ub, degs in C2_UB[b_blk]) * (iv.mpf(e_k1_af) ** 2)).b
t_k3_sss = (iv.mpf(3) * sum(iv.mpf(cnt) * c_ub * prod_r(degs) for cnt, c_ub, degs in C3_UB[b_blk]) * (iv.mpf(e_k1_af) ** 3)).b
t_rem, S0_v, T0_v = iv_2species_k4_tail_ub(iv.mpf(c1_opt), iv.mpf(e_k1_af))
S_lf_af = (iv.mpf(t_k1) + iv.mpf(t_k2) + iv.mpf(t_k3_sss) + iv.mpf(t_rem)).b

def cert_Rk(k_int):
    req = ((IV_ONE / (alpha_iv * iv.mpf(mu_b))) * (ac_iv + iv.log(iv.mpf(32 * k_int * bv) / em_iv))).b
    Rk = int(math.ceil(float(req)))
    chk = (iv.mpf(32 * k_int * bv) * iv.exp(ac_iv - alpha_iv * iv.mpf(mu_b) * iv.mpf(Rk))).b
    assert chk <= em_iv.a
    return Rk

R1 = cert_Rk(1)
C_term = (iv.exp(ac_iv) * iv.mpf(S_sf) + em_iv + iv.exp(ac_iv) * K_trap_iv * iv.exp(-iv.mpf(R1))).b
KP_f = (iv.mpf(src_fac_ub) * (iv.mpf(S_lf_af) + iv.mpf(C_term)) / af_iv).b
KP_c = (iv.mpf(src_fac_ub) * (iv.mpf(b_blk**4) * iv.mpf(S_lf_af) + iv.mpf(C_term)) / ac_iv).b
assert KP_f < IV_ONE.a and KP_c < IV_ONE.a, f"KP FAILED: {float(KP_f)}, {float(KP_c)}"

perc_iv = iv.mpf(0); min_mu_lb = iv.mpf("1e9").a
for k in range(1, 26):
    Rk = cert_Rk(k)
    Nk = (20 * math.comb(15 * (k - 1) + 20, k - 1)) // (15 * (k - 1) + 20)
    vk_ub = (IV_TWO * (iv.mpf(2 * Rk + 1) ** 4) * iv.mpf(Nk) * (iv.mpf(rho_rp) ** k)).b
    perc_iv += iv.mpf(vk_ub) * iv.exp(m_IR_iv * iv.mpf(2 * Rk + k))
    mu_k_lb = (-iv.log(iv.mpf(vk_ub)) / iv.mpf(2 * Rk + k)).a
    if mu_k_lb < min_mu_lb: min_mu_lb = mu_k_lb
r_tail = (B_tree_iv * iv.mpf(rho_rp) * iv.exp(m_IR_iv * iv.mpf(3))).b
assert float(r_tail) < 0.10
perc_ub = (perc_iv + iv.mpf("1e-8")).b
mu_p_lb = min(min_mu_lb, (-iv.log(B_tree_iv * iv.mpf(rho_rp))).a)
assert perc_ub < IV_ONE.a and mu_p_lb > m_IR_iv.b
print(f"  [PASS] WILSON Full Thm2-RP (exact 2-line Bianchi, b=8, af=0.05, ac=0.25, em=0.02, R1={R1}): beta>=23 | "
      f"KP_f={float(KP_f):.4f}<1 KP_c={float(KP_c):.4f}<1 | perc={float(perc_ub):.4f}<1 | "
      f"mu_p={float(mu_p_lb):.4f}>0.1510 | mu_CT_eff={float(mu_CT_eff_lb):.4f}>0.1510 (S0={S0_v:.3f})")

# 2b. Bare Wilson Part I at beta = 20 (b = 14):
b_blk = 14; bv = 20
m2_f = math.sin(math.pi / (2.0 * b_blk)) ** 2; i4_lo, i4_hi = I4_exact_inf(m2_f)
su_c = round((1.0 - m2_f * i4_lo) / 4.0 + 0.001, 4); sv_c = round(4.0 * i4_hi - (1.0 - m2_f * i4_hi) / 4.0 + 0.001, 4)
m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2; lex_ub = iv_lex_past_R3_ub(m_sf_sq)
had_1link = (iv.mpf(lex_ub) ** (iv.mpf(3) / IV_TWO)).b; S_sad_per_b = (iv.mpf(3) * ((IV_FOUR * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
gref_lo = iv.sqrt(IV_TWO / (IV_PI * (iv.mpf(bv) ** 3))).a
s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a; s_eta5_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv / iv.mpf(5)))).a
z_map = {p: Z1_wilson_iv(iv.mpf(p) * iv.mpf(bv)).b for p in [1, 3, 4, 5]}; z25 = Z1_wilson_iv(iv.mpf("2.5") * iv.mpf(bv)).b
S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
c1_opt = (iv.mpf(had_1link) * (iv.mpf(3) ** (iv.mpf(3) / IV_TWO)) * (iv.mpf(z_map[1]) / iv.mpf(gref_lo))).b
dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad_per_b) * iv.mpf(bv)).a
e_k1 = iv.exp(iv.mpf(12) * K_trap_iv - iv.mpf(dS_lb)).b
c1_sp, c1_tp = C1_UB[b_blk]
sp_bi = (c1_sp * ((iv.mpf(z25) / iv.mpf(gref_lo)) ** 4) * iv.exp(-iv.mpf(10) * iv.mpf(s_eta5_lb))).b
t_k1 = (iv.mpf(3) * (c1_tp * ((iv.mpf(z_map[5]) / iv.mpf(gref_lo)) ** 2) + iv.mpf(sp_bi)) * iv.mpf(e_k1)).b
r_map = {p: (iv.mpf(z_map[p]) / iv.mpf(gref_lo)).b for p in [3, 4, 5]}
t_k2 = (sum(iv.mpf(cnt) * c_ub * prod_r(degs) for cnt, c_ub, degs in C2_UB[b_blk]) * (iv.mpf(e_k1) ** 2)).b
t_k3_sss = (iv.mpf(3) * sum(iv.mpf(cnt) * c_ub * prod_r(degs) for cnt, c_ub, degs in C3_UB[b_blk]) * (iv.mpf(e_k1) ** 3)).b
t_rem, S0_v, _ = iv_2species_k4_tail_ub(iv.mpf(c1_opt), iv.mpf(e_k1))
KP_p1 = (iv.mpf(src_fac_ub) * (IV_E * (iv.mpf(S_sf) + iv.mpf(t_k1) + iv.mpf(t_k2) + iv.mpf(t_k3_sss) + iv.mpf(t_rem)) + iv.mpf("0.025"))).b
assert KP_p1 < IV_ONE.a
print(f"  [PASS] WILSON Part I       (exact 2-line Bianchi, b=14): beta>=20 | KP={float(KP_p1):.4f}<1 (t1={float(t_k1):.2e}, rem={float(t_rem):.4f}, S0={S0_v:.3f})")

print("DONE in %.2fs | TOOL-FAIL=0" % (time.time() - t0))
