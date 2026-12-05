# -*- coding: utf-8 -*-
"""(G3) step 1: exact enumeration of connected plaquette clusters |Gamma|<=4 on Z^4.

Plaquette (y,a,b), a<b: links (y,a),(y+e_a,b),(y,b),(y+e_b,a).
Two plaquettes adjacent iff they share a link (each plaquette has 20 neighbours).
Enumeration is over ALL shapes modulo Z^4 translations (all 6 seed orientations).
For each shape: tau = #spanning trees of the adjacency graph (Matrix-Tree),
phi = lattice Mayer (Ursell) coefficient, per = perimeter (# external neighbours).
Rooted counts a_n = #clusters of size n containing a fixed plaquette
= sum over shapes of #{plaquettes of the shape with orientation (0,1)}.
"""
import numpy as np
import itertools, io, sys, time
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_gapvar_g3_1.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()

D = 4
ORI = [(a, b) for a in range(D) for b in range(a + 1, D)]
def unit(k): 
    e = [0, 0, 0, 0]; e[k] = 1; return tuple(e)

def links(p):
    y = p[:4]; a, b = p[4], p[5]
    e_a = unit(a); e_b = unit(b)
    return frozenset([(y, a),
                      (tuple(y[i] + e_a[i] for i in range(4)), b),
                      (y, b),
                      (tuple(y[i] + e_b[i] for i in range(4)), a)])

def through_link(s, mu):
    out = []
    for b in range(mu + 1, D):
        out.append(tuple(s) + (mu, b))
        out.append(tuple(s[i] - unit(b)[i] for i in range(4)) + (mu, b))
    for a in range(0, mu):
        out.append(tuple(s) + (a, mu))
        out.append(tuple(s[i] - unit(a)[i] for i in range(4)) + (a, mu))
    return out

def neighbours(cluster):
    lk = set()
    for p in cluster: lk |= links(p)
    out = set()
    for (s, mu) in lk:
        for q in through_link(s, mu):
            if q not in cluster: out.add(q)
    return out

def canon(cluster):
    sites = set(p[:4] for p in cluster)
    best = None
    for s in sites:
        cand = frozenset(tuple(p[i] - s[i] for i in range(4)) + (p[4], p[5]) for p in cluster)
        key = tuple(sorted(cand))
        if best is None or key < best[0]:
            best = (key, cand)
    return best[1]

def tau_spanning(adj):
    n = len(adj)
    if n == 1: return 1
    Lm = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j and adj[i][j]:
                Lm[i, i] += 1; Lm[i, j] -= 1
    return int(round(np.linalg.det(Lm[:-1, :-1])))

def phi_ursell(adj):
    n = len(adj)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i][j]]
    tot = 0
    for mask in range(1 << len(edges)):
        par = list(range(n))
        def find(a):
            while par[a] != a: par[a] = par[par[a]]; a = par[a]
            return a
        k = 0
        for e, (i, j) in enumerate(edges):
            if (mask >> e) & 1:
                k += 1; ri, rj = find(i), find(j)
                if ri != rj: par[ri] = rj
        if len(set(find(i) for i in range(n))) == 1:
            tot += (-1) ** k
    return tot

P("ENUMERATION GATE: d=4, plaquettes (x,a,b), 6 orientations, adjacency = share a link")
P("  20 neighbours per plaquette (4 links x 5 others per link)")
P("EST PEAK: 0.02 GB")
P("")

# ---- enumerate shapes level by level
seeds = set()
for (a, b) in ORI:
    seeds.add(canon(frozenset([(0, 0, 0, 0, a, b)])))
levels = {1: seeds}
for n in range(1, 4):
    nxt = set()
    for cl in levels[n]:
        for q in neighbours(cl):
            nxt.add(canon(frozenset(cl | {q})))
    levels[n + 1] = nxt
    P("shapes n=%d : %d" % (n + 1, len(nxt)))
P("")
P("a_n (rooted) and kappa ratios:")
root = (0, 0, 0, 0, 0, 1)
an = []
for n in range(1, 5):
    s = 0
    for cl in levels[n]:
        s += sum(1 for p in cl if p[4] == 0 and p[5] == 1)
    an.append(s)
    P("   a_%d = %d" % (n, s))
P("   ratios a2/a1=%.4f  a3/a2=%.4f  a4/a3=%.4f"
  % (an[1] / an[0], an[2] / an[1], an[3] / an[2]))
P("   (kappa tree bound 20 ; IR series estimate ~9.6-10.2)")
P("")

P("SHAPES with tau / phi / perimeter:")
for n in range(1, 5):
    P("  --- n=%d : %d shapes ---" % (n, len(levels[n])))
    rows = []
    for cl in levels[n]:
        cl = sorted(cl)
        adj = [[False] * n for _ in range(n)]
        for i in range(n):
            li = links(cl[i])
            for j in range(i + 1, n):
                if li & links(cl[j]): adj[i][j] = adj[j][i] = True
        tau = tau_spanning(adj); phi = phi_ursell(adj)
        per = len(neighbours(frozenset(cl)))
        m = sum(1 for p in cl if p[4] == 0 and p[5] == 1)
        rows.append((tau, phi, per, m, cl))
    if n <= 3:
        for (tau, phi, per, m, cl) in sorted(rows, key=lambda r: (-r[0], -r[2])):
            P("     %s : tau=%d phi=%+d per=%d mult=%d" % (str(cl), tau, phi, per, m))
    else:
        from collections import Counter
        P("     tau histogram: %s" % dict(sorted(Counter(r[0] for r in rows).items())))
        P("     phi histogram: %s" % dict(sorted(Counter(r[1] for r in rows).items())))
        P("     perimeter range: %d..%d" % (min(r[2] for r in rows), max(r[2] for r in rows)))
        P("     tau range: %d..%d ; sum tau = %d" % (min(r[0] for r in rows), max(r[0] for r in rows),
                                                    sum(r[0] for r in rows)))
    # aggregate
    P("     aggregate: sum over shapes of mult*tau = %d ; sum mult = %d"
      % (sum(r[3] * r[0] for r in rows), sum(r[3] for r in rows)))
    P("     compare 20^(n-1) = %d" % (20 ** (n - 1)))
P("")
P("NOTE: phi(complete graph) = 1,-1,2,6 for n=1..4 ; lattice phi above can be smaller")
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
