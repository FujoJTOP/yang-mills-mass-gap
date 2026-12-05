# -*- coding: utf-8 -*-
"""
_nadj18.py -- CF407 邻链数独立复核 + 常数重算
目标: docs/AUDIT-CF407-NADJ.md  (链装师, C 链第 62 轮)
纪律: AGENTS.md §7.1 (EST PEAK) / §7.5 (时间守卫) / §7.7 (维度闸门)
协议: 纯组合枚举 + 闭式 Bessel (scipy), 无随机、无稀疏矩阵、无长循环
复跑: python _nadj18.py        (预期 < 10 s, 峰值 < 200 MB)
注: 所有 print 用 ASCII, 避免 GBK 控制台编码问题.
"""
import time
t0 = time.time()

def guard(budget=200.0):
    if time.time() - t0 > budget:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# ---------------------------------------------------------------- 7.7 gate
d = 4
L = 3                      # torus side; L>=3 so the 6 plaquettes of e do not wrap; result is L-free
n_sites = L ** d
n_links = d * n_sites
n_plaq = (d * (d - 1) // 2) * n_sites

print("=== DIM GATE ===")
print("  d = %d (spacetime dim), L = %d" % (d, L))
print("  n_sites = L^d            = %d" % n_sites)
print("  n_links = d*L^d          = %d   (4D spacetime links, not exponentiated)" % n_links)
print("  n_plaq  = C(d,2)*L^d     = %d" % n_plaq)
assert n_links == d * L ** d, "link count mismatch"
assert n_plaq == (d * (d - 1) // 2) * L ** d, "plaquette count mismatch"
print("  contrast: wrong d_s=3 space -> 3L^3 = %d (not used here)" % (3 * L ** 3))
print("  this script = 4D hypercubic lattice GEOMETRY enumeration (not a transfer matrix)")

# ---------------------------------------------------------- memory 7.1
peak = 8 * n_links * 64 + 8 * n_plaq * 64
print("EST PEAK: %.4f GB  (small int/array; limit 3 GB)" % (peak / 1e9))
assert peak < 3e9, "PEAK TOO LARGE"

# ------------------------------------------------------- A. geometry
def site_idx(s):
    return s[0] + L * (s[1] + L * (s[2] + L * s[3]))

def link_id(s, mu):
    return site_idx(s) * d + mu

def shift(s, mu, k=1):
    t = list(s)
    t[mu] = (t[mu] + k) % L
    return tuple(t)

plaqs = []
plaq_of = {}
for s in [(a, b, c, e) for a in range(L) for b in range(L) for c in range(L) for e in range(L)]:
    guard()
    for mu in range(d):
        for nu in range(mu + 1, d):
            q = (link_id(s, mu),
                 link_id(shift(s, mu), nu),
                 link_id(s, nu),
                 link_id(shift(s, nu), mu))
            assert len(set(q)) == 4, "degenerate plaquette (L too small)"
            idx = len(plaqs)
            plaqs.append(q)
            for l in q:
                plaq_of.setdefault(l, []).append(idx)

print("\n=== A. enumeration (L=%d torus, link->plaquettes table) ===" % L)
print("  total plaquettes = %d ; plaquettes per link = %d (= 2(d-1))"
      % (len(plaqs), len(plaq_of[0])))
assert all(len(v) == 2 * (d - 1) for v in plaq_of.values())

e = link_id((0, 0, 0, 0), 0)
P_e = plaq_of[e]
print("  plaquettes containing e = %d" % len(P_e))
others = set()
for pi in P_e:
    for l in plaqs[pi]:
        if l != e:
            others.add(l)
print("  DISTINCT neighbour links sharing a plaquette with e = %d" % len(others))

sharing = {l: 0 for l in others}
for pi in P_e:
    for l in plaqs[pi]:
        if l != e:
            sharing[l] += 1
hist = {}
for l in others:
    hist[sharing[l]] = hist.get(sharing[l], 0) + 1
print("  multiplicity histogram (plaquettes shared with e) = %s  (expect {1: N})"
      % dict(sorted(hist.items())))

by_dir = {}
for l in others:
    mu = l % d
    by_dir[mu] = by_dir.get(mu, 0) + 1
print("  neighbours by direction = %s  (dir 0 = parallel to e)" % dict(sorted(by_dir.items())))

N_adj = len(others)
print("  => N_adj = %d   (CF407 writes 15, residual %d)" % (N_adj, N_adj - 15))

print("  per direction-pair decomposition (e in direction 0):")
for nu in range(1, d):
    s0 = (0, 0, 0, 0)
    P1 = (link_id(s0, 0), link_id(shift(s0, 0), nu), link_id(s0, nu), link_id(shift(s0, nu), 0))
    s_back = shift(s0, nu, -1)
    P2 = (link_id(s_back, 0), link_id(shift(s_back, 0), nu), link_id(s_back, nu), link_id(shift(s_back, nu), 0))
    o1 = set(P1) - {e}
    o2 = set(P2) - {e}
    assert len(o1) == 3 and len(o2) == 3 and not (o1 & o2)
    print("    nu=%d: forward 3 + backward 3 = %d, no overlap" % (nu, len(o1 | o2)))

# --------------------------------------------------- B. exact vMF constants
import numpy as np
from scipy.special import i0, i1

def lnZ(k):
    k = np.asarray(k, float)
    out = np.empty_like(k)
    small = k < 1e-8
    ks = k[~small]
    out[~small] = np.log(2.0 * i1(ks) / ks)
    out[small] = k[small] ** 2 / 8.0
    return out

def mfun(k):
    k = np.asarray(k, float)
    out = np.empty_like(k)
    small = k < 1e-8
    ks = k[~small]
    out[~small] = i0(ks) / i1(ks) - 2.0 / ks
    out[small] = k[small] / 4.0
    return out

def Hmax(beta, n=181):
    """max over |A|<=6b, |B|<=6b, |A-B|<=2b of the vMF Bregman divergence."""
    dA = 2.0 * beta
    r = np.linspace(0.0, 6.0 * beta, n)
    th = np.linspace(0.0, np.pi, n)
    R, TH = np.meshgrid(r, th, indexing='ij')
    Babs = np.hypot(R + dA * np.cos(TH), dA * np.sin(TH))
    H = lnZ(Babs) - lnZ(R) - dA * mfun(R) * np.cos(TH)
    H = np.where(Babs <= 6.0 * beta + 1e-12, H, -np.inf)
    i = np.unravel_index(np.argmax(H), H.shape)
    return float(H[i]), float(R[i]), float(TH[i])

def beta_D(N, lo=1e-4, hi=0.30, it=60, n=181):
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if N * np.sqrt(Hmax(mid, n)[0] / 2.0) < 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

print("\n=== B. constants (exact vMF: Z=2I1/k, m=I0/I1-2/k) ===")
for N in (15, 18):
    bD = beta_D(N)
    bD = beta_D(N, bD - 2e-3, bD + 2e-3, it=12, n=801)   # refine (12 halvings of 4e-3)
    H0, r0, th0 = Hmax(bD, 801)
    print("  N=%2d : c(b)=%d*sqrt(Hmax/2) ; beta_D = %.6f ; m >= c0*(1-%.1f*b)"
          % (N, N, bD, N / 2.0))
    print("         argmax |A|=%.2e (0 => Hmax=lnZ(2b)=%.8f), theta=%.3f"
          % (r0, float(lnZ(np.array([2.0 * bD]))[0]), th0))

print("  self-check vs CF407 section 3 table (N=15):")
for b in (0.02, 0.05, 0.10, 0.13, 0.15):
    H = Hmax(b, 601)[0]
    print("    beta=%.2f  c15=%.5f  c18=%.5f" % (b, 15 * np.sqrt(H / 2), 18 * np.sqrt(H / 2)))

b0 = 1.0 / 9.0
H9 = Hmax(b0, 601)[0]
print("  beta=1/9 : c15=%.6f  c18=%.6f  (18-route still <1 at 1/9)"
      % (15 * np.sqrt(H9 / 2), 18 * np.sqrt(H9 / 2)))

# --------------------------- C. two analytic facts needed for the strict step
print("\n=== C. strict step (Cov_A <= 1/4 I  <=>  lnZ(k) <= k^2/8) ===")
k = np.linspace(1e-6, 6.0, 200001)
gap = lnZ(k) - k ** 2 / 8.0
print("  max_k [lnZ(k) - k^2/8] = %.3e  (must be <= 0)" % float(np.max(gap)))
print("  argmax k = %.4f" % float(k[int(np.argmax(gap))]))
mm = mfun(k)
print("  max_k [m(k) - k/4] = %.3e  (must be <= 0; implies lnZ <= k^2/8)"
      % float(np.max(mm - k / 4.0)))
print("  max_k m(k)/k       = %.6f  (transverse covariance; must be <= 0.25)"
      % float(np.max(mm / k)))
# parallel covariance A''(k) = m'(k): central 2nd difference of lnZ (stable at small k,
# unlike the closed form 1-m^2-3m/k which cancels catastrophically)
kk = np.linspace(0.05, 6.0, 4001)
h = 1e-4
A2 = (lnZ(kk + h) - 2.0 * lnZ(kk) + lnZ(kk - h)) / (h * h)
print("  max_{k>=0.05} A''(k) = %.6f  (must be <= 0.25; k->0 limit is exactly 1/4)"
      % float(np.max(A2)))
print("  [note] closed form 1-m^2-3m/k is cancellation-limited for k<0.05 -> not used")

print("\n=== verdict ===")
print("  N_adj = %d ; c(b) <= %d*sqrt(Hmax/2) <= %d*b ; strict window beta < 1/%d = %.6f"
      % (N_adj, N_adj, N_adj // 2, N_adj // 2, 1.0 / (N_adj // 2)))
print("  elapsed = %.2f s" % (time.time() - t0))
