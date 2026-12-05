# -*- coding: utf-8 -*-
"""#W26: connected plaquette-cluster counts |X| <= 5 (integer-encoded, lean).

Plaquette = (site in Z^4, a<b).  Encoding: id = pack(site)*6 + ori_index,
pack with 8 bits per coordinate and bias 64 (translations are exact subtractions).
Cluster = sorted tuple of ints (hashable, compact).  a_n = rooted count
(clusters containing the fixed plaquette (0,0,0,0,0,1)), modulo Z^4.
"""
import io, sys, time
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
OUT = open("research/cf/_w26_counts.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()
def guard():
    if time.time() - t0 > 170:
        P("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)

D = 4
ORI = [(a, b) for a in range(D) for b in range(a + 1, D)]
def pack(c): return ((c[0] + 64) << 24) | ((c[1] + 64) << 16) | ((c[2] + 64) << 8) | (c[3] + 64)
def unpack(p): return ((p >> 24) & 255) - 64, ((p >> 16) & 255) - 64, ((p >> 8) & 255) - 64, (p & 255) - 64
def pid(site, oi): return pack(site) * 6 + oi
def split(i): return unpack(i // 6), i % 6
def links(i):
    site, oi = split(i); a, b = ORI[oi]
    y = list(site)
    ea = [0, 0, 0, 0]; ea[a] = 1
    eb = [0, 0, 0, 0]; eb[b] = 1
    out = [(site, a), (tuple(y[k] + ea[k] for k in range(4)), b),
           (site, b), (tuple(y[k] + eb[k] for k in range(4)), a)]
    return frozenset(out)
def through_link(s, mu):
    out = []
    for b in range(mu + 1, D):
        out.append((s, mu, b, 0)); out.append((tuple(s[k] - (1 if k == b else 0) for k in range(4)), mu, b, 1))
    for a in range(0, mu):
        out.append((s, a, mu, 0)); out.append((tuple(s[k] - (1 if k == a else 0) for k in range(4)), a, mu, 1))
    res = []
    for (site, x, y, z) in out:
        res.append(pid(site, ORI.index((x, y))))
    return res
def neighbours(cl):
    lk = set()
    for i in cl: lk |= links(i)
    out = set()
    for (s, mu) in lk:
        for q in through_link(s, mu):
            if q not in cl: out.add(q)
    return out
def canon(cl):
    sites = sorted({i // 6 for i in cl})
    best = None
    for s in sites:
        cand = tuple(sorted(i - 6 * s for i in cl))
        if best is None or cand < best: best = cand
    return best

P("GATE: d=4, plaquettes (x,a,b), 6 orientations, adjacency = share a link")
P("  integer encoding: id = pack(site)*6 + ori ; cluster = sorted int tuple")
P("  a_n = rooted count containing the plaquette (0,0,0,0,0,1), mod Z^4")
P("EST PEAK: 0.12 GB")
P("")

seeds = set()
for oi, (a, b) in enumerate(ORI):
    seeds.add(canon(tuple(sorted([pid((0, 0, 0, 0), oi)]))))
levels = {1: seeds}
an = {1: 1}
P("n=1 : shapes=%d  a_1=1" % len(levels[1]))
ROOT = pid((0, 0, 0, 0), 0)   # orientation (0,1) at the origin
for n in range(1, 6):
    guard()
    nxt = set()
    for cl in levels[n]:
        for q in neighbours(set(cl)):
            nxt.add(canon(cl + (q,)))
    levels[n + 1] = nxt
    cnt = 0
    for cl in nxt:
        if ROOT in cl: cnt += 1
    an[n + 1] = cnt
    P("n=%d : shapes=%d  a_%d=%d  (%.1fs)" % (n + 1, len(nxt), n + 1, cnt, time.time() - t0))
P("")
P("rooted counts: " + " ".join("a_%d=%d" % (n, an[n]) for n in sorted(an)))
P("a_n^{1/n}: " + " ".join("%d:%.4f" % (n, an[n] ** (1.0 / n)) for n in sorted(an)))
P("ratios a_n/a_{n-1}: " + " ".join("%d:%.4f" % (n, an[n] / an[n - 1]) for n in sorted(an) if n > 1))
P("")
P("geometric-series proxy  S(r)=sum_{n<=5} a_n r^n  at small r:")
for r in (0.02, 0.05, 0.1):
    S = sum(an[n] * r ** n for n in an)
    P("   r=%.2f : S=%.6e" % (r, S))
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
