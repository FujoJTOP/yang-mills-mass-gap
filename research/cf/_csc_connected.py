# -*- coding: utf-8 -*-
"""
_csc_connected.py  (辅助证明bot1, 数值执手)  -- W26: C_SC 的连通覆盖计数

对象 (docs/C2RG-2.md §2.3 (SC), §2.4, §1.4):
  S = sum_X Phi_X,  X 连通链集, 活度 ~ beta^{#plaquettes}
  (SC): ||S - pi(S) S_W||_loc <= C_SC * pi(S),  C_SC = 连通聚合物计数的几何级数常数
  计阶: |X| = 簇内 plaquette 数 (n=1..MAXN, 默认 6); doc 的 |X|_链 对单 plaquette = 4

精确整数计数:
  T_n      = 连通 n-plaquette 簇的平移类数 (shapes)
  c_n^(e)  = #{连通 n-簇 : 固定链 e in links(X)} = sum_shapes #{rep 中方向 0 的链}
  c_n^(s)  = #{连通 n-簇 : 固定 site 属 X}
  c_n^(P)  = #{连通 n-簇 : 固定 plaquette P in X}
  聚合物级数: C_SC(beta) = sum_n c_n^(e) beta^{n-1};  判据 beta*C_SC = 1 <=> sum_n c_n^(e) beta^n = 1

存储: 簇 = bytes (每 plaquette 3 字节, 24-bit 线性打包); 行缓冲输出.
"""
import os
import sys
import time

sys.stdout.reconfigure(line_buffering=True)

T0 = time.time()


def guard(budget=130.0):
    if time.time() - T0 > budget:
        print("TIME GUARD: abort at %.0fs" % (time.time() - T0), flush=True)
        raise SystemExit(3)


MAXN = int(os.environ.get("CSG_MAXN", "6"))

print("APPLICABILITY: LATTICE COMBINATORICS -- AGENTS.md 7.7 / CLAUDE.md 7.7 NOT APPLICABLE")
print("  reason: pure connected-cluster counting of plaquettes on the 4D hypercubic lattice (translation classes);")
print("          no time slice, no transfer matrix, no spatial-lattice exponentiation, no diagonalisation.")
print("  bookkeeping: d=4; plaquettes through a fixed link = 2(d-1) = 6; link-neighbours of a plaquette = 20")

MEM_BYTES = 1.6e9
print("EST PEAK: %.2f GB  (limit 3 GB ; hard gate stops before projected peak exceeds it)" % (MEM_BYTES / 1e9))
assert MEM_BYTES < 3e9, "PEAK TOO LARGE"

D = 4
OFF = 16
BASE = 32
OFFSUM = sum(OFF * (BASE ** i) for i in range(D))
BYTES_PER = 140.0
LEVEL_CAP = 9000000


def site_pack(s):
    return sum((s[i] + OFF) * (BASE ** i) for i in range(D))


def ppack(s, mu, nu):
    return site_pack(s) * 16 + mu * 4 + nu


def pdecomp(q):
    sc = q >> 4
    return [((sc >> (5 * i)) & 31) - OFF for i in range(D)], (q >> 2) & 3, q & 3


def sh1(s, mu):
    t = list(s)
    t[mu] += 1
    return tuple(t)


def links_of(s, mu, nu):
    return [(tuple(s), mu), (sh1(s, mu), nu), (sh1(s, nu), mu), (tuple(s), nu)]


_NC = {}


def neighbours(q, site_conn=False):
    if not site_conn:
        r = _NC.get(q)
        if r is not None:
            return r
    s, mu, nu = pdecomp(q)
    seen = set()
    if site_conn:
        for du in (0, 1):
            for dv in (0, 1):
                t = list(s)
                t[mu] += du
                t[nu] += dv
                for a in range(D):
                    for b in range(a + 1, D):
                        for da in (0, 1):
                            for db in (0, 1):
                                u = list(t)
                                u[a] -= da
                                u[b] -= db
                                seen.add(ppack(tuple(u), a, b))
        seen.discard(q)
        return tuple(sorted(seen))
    for (t, d) in links_of(s, mu, nu):
        for rho in range(D):
            if rho == d:
                continue
            a, b = min(d, rho), max(d, rho)
            seen.add(ppack(tuple(t), a, b))
            u = list(t)
            u[rho] -= 1
            seen.add(ppack(tuple(u), a, b))
    seen.discard(q)
    out = tuple(sorted(seen))
    if len(_NC) < 200000:
        _NC[q] = out
    return out


def enc(cl):
    cl.sort()
    return b''.join(x.to_bytes(3, 'big') for x in cl)


def dec(b):
    return [int.from_bytes(b[i:i + 3], 'big') for i in range(0, len(b), 3)]


def canon_enc(Y):
    m = min(Y)
    corr = (m >> 4) - OFFSUM
    if corr:
        return enc([y - 16 * corr for y in Y])
    return enc(Y)


def counts_of(cl):
    links = set()
    sites = set()
    for q in cl:
        s, mu, nu = pdecomp(q)
        for (t, d) in links_of(s, mu, nu):
            links.add((t, d))
        for du in (0, 1):
            for dv in (0, 1):
                t = list(s)
                t[mu] += du
                t[nu] += dv
                sites.add(tuple(t))
    n0 = 0
    for (t, d) in links:
        if d == 0:
            n0 += 1
    np01 = 0
    for q in cl:
        s, mu, nu = pdecomp(q)
        if mu == 0 and nu == 1:
            np01 += 1
    return len(links), len(sites), n0, np01


# ---------------------------------------------------------------- levels
lv = set()
for mu in range(D):
    for nu in range(mu + 1, D):
        lv.add(enc([ppack((0, 0, 0, 0), mu, nu)]))
print("\n=== shape (translation-class) enumeration, MAXN=%d ===" % MAXN)
print("  n=1 : T_1 = %d" % len(lv))

Tn, c_e, c_s, c_P, c_l = {}, {}, {}, {}, {}
keep = {1: lv}


def tally(n, level):
    se = ss = sP = 0
    for cl in level:
        nl, ns, n0, np1 = counts_of(dec(cl))
        se += n0
        ss += ns
        sP += np1
    Tn[n], c_e[n], c_s[n], c_P[n] = len(level), se, ss, sP
    c_l[n] = sum(counts_of(dec(cl))[0] for cl in level)


tally(1, lv)
print("  n=1 : T_1=%d c_1^(e)=%d c_1^(s)=%d c_1^(P)=%d" % (Tn[1], c_e[1], c_s[1], c_P[1]))

for n in range(2, MAXN + 1):
    guard()
    nxt = set()
    capped = False
    for cl in lv:
        pl = dec(cl)
        X = set(pl)
        for q in pl:
            for r in neighbours(q):
                if r not in X:
                    nxt.add(canon_enc(pl + [r]))
            if len(nxt) > LEVEL_CAP:
                capped = True
                break
        if capped:
            break
    if capped:
        print("  n=%d : LEVEL CAP hit (> %d clusters) -- stop at n=%d (level NOT counted)" % (n, LEVEL_CAP, n - 1))
        MAXN = n - 1
        break
    proj = (len(nxt) + len(lv)) * BYTES_PER + len(_NC) * 260.0
    print("  n=%d : T_%d = %d  (projected peak %.3f GB, t=%.2fs)" % (n, n, len(nxt), proj / 1e9, time.time() - T0))
    if proj > MEM_BYTES:
        print("  MEMORY GATE: stop at n=%d" % (n - 1))
        MAXN = n - 1
        break
    tally(n, nxt)
    print("        c_%d^(e)=%d c_%d^(s)=%d c_%d^(P)=%d" % (n, c_e[n], n, c_s[n], n, c_P[n]))
    if n <= 3:
        keep[n] = nxt
    lv = nxt

print("\n=== exact counts (integers) ===")
print("   n      T_n        c_n^(e)      c_n^(s)      c_n^(P)")
for n in sorted(Tn):
    print("  %2d %9d   %10d   %10d   %10d" % (n, Tn[n], c_e[n], c_s[n], c_P[n]))

# ---------------------------------------------------------------- series + roots
from scipy.optimize import brentq

print("\n=== C_SC(beta) = sum_n c_n^(e) beta^{n-1} ; root of beta*C_SC = 1 ===")
print("  coefficients c_n^(e) : %s" % [c_e[n] for n in sorted(c_e)])


def root_for(N):
    ns = [n for n in sorted(c_e) if n <= N]
    return brentq(lambda b: sum(c_e[n] * b ** n for n in ns) - 1.0, 1e-14, 2.0, xtol=1e-16, rtol=1e-15)


nn = max(c_e)
for N in range(1, nn + 1):
    b = root_for(N)
    print("  N=%d : beta_c = %.12f   1/beta_c = %.12f" % (N, b, 1.0 / b))
b_full = root_for(nn)
b4 = root_for(min(4, nn))
print("  => beta_c^SC (N=%d) = %.12f   (6 digits: %.6f)" % (nn, b_full, b_full))
print("  => beta_c^SC (N=4)  = %.12f   (6 digits: %.6f)" % (b4, b4))
print("  => truncation: beta_c(N=4)-beta_c(N=%d) = %.6e (relative %.3e) [truncated root = UPPER bound]"
      % (nn, b4 - b_full, (b4 - b_full) / b_full))

# ---------------------------------------------------------------- self-checks
print("\n=== self-checks ===")
print("  (A) n=1: T_1=%d (expect 6) ; c_1^(e)=%d (expect 6 = plaquettes through a fixed link) ; residuals %d,%d"
      % (Tn[1], c_e[1], Tn[1] - 6, c_e[1] - 6))

# (B) translation invariance for n<=3
lv2 = set()
sh0 = (3, -1, 2, 0)
for mu in range(D):
    for nu in range(mu + 1, D):
        lv2.add(canon_enc([ppack(sh0, mu, nu)]))
same = (lv2 == keep[1])
for n in range(2, 4):
    if n not in keep:
        same = False
        break
    nxt = set()
    for cl in lv2:
        pl = dec(cl)
        X = set(pl)
        for q in pl:
            for r in neighbours(q):
                if r not in X:
                    nxt.add(canon_enc(pl + [r]))
    lv2 = nxt
    same = same and (lv2 == keep[n])
print("  (B) translation invariance (origin -> %s): canonical sets n<=3 identical: %s" % (sh0, same))

# (C) two connectivity criteria for n<=3
print("  (C) connectivity: shared-link (correct) vs shared-site")
for n in (2, 3):
    lvt = keep[1]
    for m in range(2, n + 1):
        nxt = set()
        for cl in lvt:
            pl = dec(cl)
            X = set(pl)
            for q in pl:
                for r in neighbours(q, site_conn=True):
                    if r not in X:
                        nxt.add(canon_enc(pl + [r]))
        lvt = nxt
    print("      n=%d : shared-link T_%d=%d ; shared-site T_%d=%d ; difference=%d"
          % (n, n, Tn[n], n, len(lvt), len(lvt) - Tn[n]))


# (D) independent rooted-at-link BFS in absolute coordinates
def rooted_counts(nmax):
    starts = []
    for rho in range(1, D):
        starts.append((ppack((0, 0, 0, 0), 0, rho),))
        t = [0, 0, 0, 0]
        t[rho] -= 1
        starts.append((ppack(tuple(t), 0, rho),))
    lv = set(tuple(sorted(x)) for x in starts)
    out = {1: len(lv)}
    for n in range(2, nmax + 1):
        nxt = set()
        for cl in lv:
            X = set(cl)
            for q in cl:
                for r in neighbours(q):
                    if r not in X:
                        nxt.add(tuple(sorted(cl + (r,))))
        lv = nxt
        out[n] = len(lv)
    return out


rc = rooted_counts(min(3, nn))
for n in sorted(rc):
    print("  (D) independent rooted-at-link BFS: c_%d^(e)=%d ; shape formula=%d ; residual=%d"
          % (n, rc[n], c_e[n], rc[n] - c_e[n]))

print("  (G) symmetry identities (exact integers):")
for n in sorted(Tn):
    print("      n=%d : c_n^(P) - n*T_n/6 = %d ; sum_shapes#links - 4*c_n^(e) = %d"
          % (n, int(round(c_P[n] - n * Tn[n] / 6.0)), c_l[n] - 4 * c_e[n]))
sr = sum(c_e[n] * b_full ** n for n in sorted(c_e))
print("  (E) root identity: sum_n c_n beta_c^n = %.15f ; residual = %.2e" % (sr, abs(sr - 1.0)))
print("  (F) monotonicity: f(0)=-1 ; f(2 beta_c)=%.6e (>0)" % (sum(c_e[n] * (2 * b_full) ** n for n in sorted(c_e)) - 1.0))

print("\n=== done ; elapsed %.2f s ===" % (time.time() - T0))
