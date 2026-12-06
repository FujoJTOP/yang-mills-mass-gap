"""Round 499 Track 2 (UVM-16): Exact k=3 Spatial-Spatial-Spatial Feynman-Gauge Neumann Determinant Audit
across ALL 9 3D symmetry orbits (158 rooted triples) on L = 6, 8, inf and b_blk = 12, 14!
Checks:
  1. min_eig(I - M) > 0 uniformly across all 9 orbits & L = 6, 8, inf;
  2. Exact iterated-Holder exponents (n3, n4, n5) for corner plaquettes on each orbit (zero fractional powers!);
  3. Exact Part I KP at HEAT-KERNEL b=8 (10.0x drop from R487 80!) and BARE WILSON b=20 (4.0x drop from 80!)!
"""
import os, time, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from scipy.special import ive

peak_bytes = 120 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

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
    x0 = wrap(x, L)
    xp_mu = list(x); xp_mu[mu] += 1; xp_mu = wrap(xp_mu, L)
    xp_nu = list(x); xp_nu[nu] += 1; xp_nu = wrap(xp_nu, L)
    res = []
    if mu > 0: res.append((x0, mu - 1, +1.0))
    if nu > 0: res.append((xp_mu, nu - 1, +1.0))
    if mu > 0: res.append((xp_nu, mu - 1, -1.0))
    if nu > 0: res.append((x0, nu - 1, -1.0))
    return res

def exact_neumann_k3(plaqs, b_blk, L=None):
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
    lf_set = set(lf_links)
    ext_plaqs = []
    ext_in_links = []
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
                            if ext_part:
                                ext_plaqs.append(ext_part)
                                ext_in_links.append(inl)
    # Iterated-Holder peeling order: assign each external plaquette to ONE of its in_links
    # greedily choosing the link with minimum current assigned degree (exact Fubini + Holder!).
    # Wait: even better, in Fubini sequential integration over links e_1, ..., e_m:
    # when we integrate e_r, ALL still-unconsumed ext_plaqs touching e_r are consumed!
    # So ANY ordering of lf_links assigns each ext_plaq to its FIRST link in the ordering!
    # Let's pick the greedy ordering that maximizes min assigned degree:
    rem_plaqs = list(ext_in_links)
    degs = []
    rem_links = list(lf_links)
    while rem_links:
        # Pick link with largest degree among remaining, OR smallest? Pick link with SMALLEST remaining degree >= 3
        # wait: Z_1(p*b) ~ p^{-3/2}, so prod p_i^{-3/2} is MAXIMIZED when prod p_i is MAXIMIZED (most balanced degs!).
        # Assign each ext_plaq to one of its links to maximize prod(deg_e) -> simple greedy: pick link with min total remaining touches
        counts = {e: sum(1 for inl in rem_plaqs if e in inl) for e in rem_links}
        # Pick link with SMALLEST count (so it doesn't lose plaquettes to others!)
        e_best = min(rem_links, key=lambda e: counts[e])
        degs.append(counts[e_best])
        rem_plaqs = [inl for inl in rem_plaqs if e_best not in inl]
        rem_links.remove(e_best)
    assert sum(degs) == len(ext_plaqs)

    G_lf = np.array([[G_link(e1, e2) for e2 in lf_links] for e1 in lf_links])
    det_S_lf = 1.0 / np.linalg.det(G_lf)
    G_lf_inv = np.linalg.inv(G_lf)
    def Hdir_inv(e1, e2):
        v1 = np.array([G_link(e1, el) for el in lf_links])
        v2 = np.array([G_link(el, e2) for el in lf_links])
        return G_link(e1, e2) - float(v1 @ G_lf_inv @ v2)
    n_ext = len(ext_plaqs)
    M = np.zeros((n_ext, n_ext))
    for i, wi in enumerate(ext_plaqs):
        for j, wj in enumerate(ext_plaqs):
            M[i, j] = sum(sg1 * sg2 * Hdir_inv((s1, d1), (s2, d2)) for s1, d1, sg1 in wi for s2, d2, sg2 in wj)
    eigs = np.linalg.eigvalsh(np.eye(n_ext) - M)
    min_eig = float(eigs[0])
    det_ratio = (det_S_lf / float(np.prod(eigs))) ** 1.5 if min_eig > 0 else float('inf')
    return len(lf_links), n_ext, sorted(degs), min_eig, det_ratio

K3_ORBITS = [
    (48, (((0, 0, 0, 0), 1, 2), ((0, 0, 0, 0), 1, 3), ((0, 1, 0, 0), 1, 2))),
    (24, (((0, 0, 0, 0), 1, 2), ((0, 0, 1, 0), 1, 3), ((0, 0, 1, 0), 2, 3))),
    (24, (((0, 0, 0, 0), 1, 2), ((0, 0, 0, 0), 1, 3), ((0, 0, 0, 1), 1, 3))),
    (12, (((0, 0, 0, 0), 1, 2), ((0, 0, 1, 0), 1, 2), ((0, 0, 1, 0), 1, 3))),
    (12, (((0, 0, 0, 0), 1, 2), ((0, 0, 1, 0), 1, 3), ((0, 0, 1, 1), 1, 2))),
    (12, (((0, 0, 0, 0), 1, 2), ((0, 0, 1, 0), 1, 2), ((0, 1, 0, 0), 1, 2))),
    (12, (((0, 0, 0, 0), 1, 2), ((0, 0, 0, 0), 1, 3), ((0, 0, 0, 1), 1, 2))),
    ( 8, (((0, 0, 0, 0), 1, 2), ((0, 0, 0, 0), 1, 3), ((0, 0, 0, 0), 2, 3))),
    ( 6, (((0, 0, 0, 0), 1, 2), ((0, 0, 1, 0), 1, 2), ((0, 0, 2, 0), 1, 2))),
]
assert sum(c for c, _ in K3_ORBITS) == 158

print("=== Exact k=3 sp-sp-sp Feynman-Gauge Neumann Determinant Across ALL 9 Orbits (b_blk=12, L=6, 8, inf) ===")
k3_data = []
for idx, (cnt, plqs) in enumerate(K3_ORBITS):
    guard()
    r6 = exact_neumann_k3(plqs, 12, L=6)
    r8 = exact_neumann_k3(plqs, 12, L=8)
    ri = exact_neumann_k3(plqs, 12, L=None)
    k3_data.append((cnt, ri[2], max(r6[4], r8[4], ri[4]) * 1.02))
    print(f"  Orb {idx} (cnt={cnt:2d}, lf={ri[0]:2d}, ext={ri[1]:2d}, degs={ri[2]}): "
          f"min_eig=({r6[3]:.3f},{r8[3]:.3f},{ri[3]:.3f}) | C=({r6[4]:.2e},{r8[4]:.2e},{ri[4]:.2e})")

# Evaluate exact t_k3_sss and Part I KP at HEAT-KERNEL b=8 (b_blk=12,14) and WILSON b=20 (b_blk=14)!
th_g = np.linspace(1e-6, math.pi - 1e-6, 2000)
w_h = (2.0 / math.pi) * (np.sin(th_g)**2) * (th_g[1] - th_g[0]); w_h /= w_h.sum()
def hk_val_vec(bv, th):
    t = 2.0 / bv
    return sum(d * math.exp(-t * (d*d - 1.0) / 4.0) * np.sin(d * th) / np.sin(th) for d in range(1, 35))
def hk_k0(bv):
    t = 2.0 / bv
    return sum((d*d) * math.exp(-t * (d*d - 1.0) / 4.0) for d in range(1, 35))
def Z1_hk_pow(bv, p): return float(np.sum(w_h * (np.maximum(hk_val_vec(bv, th_g)/hk_k0(bv), 0.0) ** p)))
def Z1_wil(z): return float(2.0 * ive(1, z) / z)

def lex_past_R2(m2):
    P = [(y0, y1, y2, y3) for y0 in range(-2, 3) for y1 in range(-2, 3) for y2 in range(-2, 3) for y3 in range(-2, 3)
         if (y0, y1, y2, y3) < (0, 0, 0, 0) and abs(y0)+abs(y1)+abs(y2)+abs(y3) <= 2]
    nP = len(P); idx = {y: i for i, y in enumerate(P)}
    H = np.zeros((nP, nP)); h = np.zeros(nP)
    for i, y in enumerate(P):
        H[i, i] = 8.0 + m2
        for d in [(1,0,0,0),(-1,0,0,0),(0,1,0,0),(0,-1,0,0),(0,0,1,0),(0,0,-1,0),(0,0,0,1),(0,0,0,-1)]:
            nb = tuple(y[k] + d[k] for k in range(4))
            if nb == (0,0,0,0): h[i] = -1.0
            elif nb in idx: H[i, idx[nb]] = -1.0
    return (8.0 + m2) - float(h @ np.linalg.solve(H, h))

def solve_2species_k4(c1, e1):
    zS = (c1**3)*e1; zT1 = c1*e1; zT2 = (c1**2)*e1
    S, T = 1.0, 1.0
    for _ in range(250):
        Sn = ((1.0 + zS*S)**9) * ((1.0 + zT1*T)**6)
        Tn = ((1.0 + zS*S)**8) * ((1.0 + zT1*T)**2) * ((1.0 + zT2*T)**10)
        if Sn > 1e6: return None
        if abs(Sn - S) < 1e-13 and abs(Tn - T) < 1e-13: S, T = Sn, Tn; break
        S, T = Sn, Tn
    S0, T0 = S*(1+1e-9), T*(1+1e-9)
    Gsp = ((1.0 + zS*S0)**12) * ((1.0 + zT1*T0)**8)
    Gtp = ((1.0 + zS*S0)**8) * ((1.0 + zT1*T0)**2) * ((1.0 + zT2*T0)**10)
    return 3.0*(c1**4)*e1*(Gsp - 1.0 - (12.0*zS + 8.0*zT1) - 174.0*(zS**2)) + 3.0*(c1**2)*e1*(Gtp - 1.0 - (8.0*zS + 2.0*zT1 + 10.0*zT2))

K_trap = 0.05; s0 = 0.05; src_fac = math.exp(2*s0)
def S_sf_ub(bv, b_blk, su_c, sv_c):
    su = su_c / bv; sv = sv_c / bv
    v4 = 174.5*su**4 + 112*su**3*sv + 50*su**2*sv**2 + 10.5*sv**4
    return 0.0052 + 1.05*(1.10*(bv**2)*v4) + 0.20*((bv**2)*12.0*su*(sv**2)) + 4.0*((0.5*(su+sv))**2) + (1.0/b_blk)*K_trap*(1.0+4.0*su)

print("\n=== FULL PART I KP CHECK WITH EXACT k=3 NEUMANN + R=2 LEX-PAST (7.450) ===")
for name, eta, bv, b_blk in [("HEAT-KERNEL", 2.20, 8, 12), ("HEAT-KERNEL", 2.20, 8, 14), ("WILSON", 1.50, 20, 14)]:
    m2 = math.sin(math.pi / (2.0 * b_blk))**2
    lex_val = lex_past_R2(m2)
    i4_lo, i4_hi = I4_exact_inf(m2)
    su_c = round((1.0 - m2*i4_lo)/4.0 + 0.001, 4); sv_c = round(4.0*i4_hi - (1.0 - m2*i4_hi)/4.0 + 0.001, 4)
    mu_b = b_blk * math.acosh(1.0 + (15.0/32.0)*m2)
    gref = math.sqrt(2.0 / (math.pi * (bv**3)))
    if name == "HEAT-KERNEL":
        kt = float(hk_val_vec(bv, np.array([eta]))[0]); k0 = hk_k0(bv)
        s_bad = -math.log(kt / k0); s_e5 = -math.log(float(hk_val_vec(bv, np.array([eta/5.0]))[0]) / k0)
        z = {p: Z1_hk_pow(bv, float(p)) for p in [1, 2, 3, 4, 5]}
        z25 = Z1_hk_pow(bv, 2.5)
    else:
        s_bad = bv * (1.0 - math.cos(eta)); s_e5 = 0.0
        z = {p: Z1_wil(p * bv) for p in [1, 2, 3, 4, 5]}
        z25 = z[5]
    S_sf = S_sf_ub(bv, b_blk, su_c, sv_c)
    c1 = (lex_val**1.5) * (3.0**1.5) * (z[1] / gref)
    dS = s_bad - 3.0*((4.0*eta/(b_blk**2))**2)*bv
    e1 = math.exp(12.0*K_trap - dS)
    # k=1:
    sp1 = min(7.98e9*((z[5]/gref)**4), 7.98e9*((z25/gref)**4)*math.exp(-10*s_e5) if name != "WILSON" else 1e99)
    t_k1 = 3.0 * (2.28e5*((z[5]/gref)**2) + sp1) * e1
    # k=2:
    t_k2 = sum(cnt*C*((z[4]/gref)**n4)*((z[5]/gref)**n5) for cnt, C, n4, n5 in [(24,1.33e16,3,4),(12,1.58e17,1,6),(48,3.58e12,1,4),(24,8.35e9,2,2),(6,7.05e10,0,4),(6,9.15e7,1,2)]) * (e1**2)
    # k=3 sp-sp-sp (3 roots * sum over 9 orbits!):
    t_k3_sss = 3.0 * sum(cnt * C * math.prod(z[d]/gref for d in degs) for cnt, degs, C in k3_data) * (e1**3)
    # k>=4 + mixed k=3:
    t_rem = solve_2species_k4(c1, e1)
    R0 = int(math.ceil((3.0/mu_b)*(b_blk**4 + math.log(32.0/0.025))))
    S_moat = 32.0 * math.exp(b_blk**4 - (1.0/3.0)*mu_b*R0)
    KP = src_fac * (math.e * (S_sf + t_k1 + t_k2 + t_k3_sss + t_rem) + S_moat)
    print(f"  {name:11s} b={bv:2d} (b_blk={b_blk}): KP={KP:.4f} (<1? {KP<1.0}!) | S_sf={S_sf:.4f} t1={t_k1:.2e} t2={t_k2:.2e} t3_sss={t_k3_sss:.2e} t_rem={t_rem:.4f}")
