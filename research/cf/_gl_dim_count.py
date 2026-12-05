"""Exact dimension of the gauge-invariant subspace, jm=1 truncation (j in {0,1/2}),
on the L_s=2 spatial lattice of the (3+1)-dimensional Wilson transfer matrix.

Spatial slice: V=8 sites, E=24 links, degree 6 at every site (3 axes x 2 directions,
periodic 2x2x2).  Truncation jm=1: every link carries j=0 (dim 1) or j=1/2 (dim 4).

Gauge invariance at a vertex with 2k half-integer legs: the multiplicity of the
trivial rep in (1/2)^{2k} is the Catalan number Cat(k) = C(2k,k)/(k+1).
The j-assignment is a superselection quantum number, and for a fixed assignment the
invariant subspace factorizes over vertices (a link pairs an m-index at one end with
an n-index at the other, which imposes no extra constraint).  Hence

    dim_inv = sum over even subgraphs S of the 24 links of  prod_v Cat(deg_S(v)/2).

Even subgraphs form a GF(2) vector space of dimension E-V+1 = 17 -> 2^17 = 131072.
"""
import numpy as np
from math import comb
import time

t0_clock = time.time()
Ls = 2
D_s = 3
E = D_s * Ls ** D_s            # 24 spatial links
V = Ls ** D_s                  # 8 sites

# ---------------- dimension gate (CLAUDE.md 7.7) ----------------
print("=== DIMENSION GATE (CLAUDE.md 7.7) ===")
print("[1] NL_space  = d_s*L^d_s        = %d" % E)
print("[2] len(plaq) = C(d_s,2)*L^d_s   = %d" % (comb(D_s, 2) * Ls ** D_s))
print("[3] len(tp)   = d_s*L^d_s        = %d" % E)
print("[4] d*L^d     = 4*%d^4          = %d" % (Ls, 4 * Ls ** 4))
assert E == 24 and comb(D_s, 2) * Ls ** D_s == 24

EST = 0.05e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

# ---------------- lattice: sites and links ----------------
def sidx(x, y, z):
    return (x * Ls + y) * Ls + z

links = []          # (siteA, siteB) with siteB = siteA + e_mu
for x in range(Ls):
    for y in range(Ls):
        for z in range(Ls):
            s = sidx(x, y, z)
            for mu in range(D_s):
                p = [x, y, z]
                p[mu] = (p[mu] + 1) % Ls
                links.append((s, sidx(*p)))
assert len(links) == E
inc = [[] for _ in range(V)]
for li, (a, b) in enumerate(links):
    inc[a].append(li); inc[b].append(li)
assert all(len(v) == 6 for v in inc), "degree 6 expected"

# ---------------- spanning tree (BFS) -> fundamental cycles ----------------
parent = {0: None}
order = [0]
for s in order:
    for li in inc[s]:
        a, b = links[li]
        t = b if a == s else a
        if t not in parent:
            parent[t] = (s, li)
            order.append(t)
assert len(order) == V
tree = set(v[1] for v in parent.values() if v is not None)
nontree = [li for li in range(E) if li not in tree]
print("\n[graph] V=%d E=%d tree=%d nontree=%d cycle rank=%d -> %d even subgraphs"
      % (V, E, len(tree), len(nontree), E - V + 1, 2 ** (E - V + 1)))

def path_to_root(s):
    out = []
    while parent[s] is not None:
        p, li = parent[s]
        out.append(li)
        s = p
    return out

cycles = []
for li in nontree:
    a, b = links[li]
    cyc = set([li]) ^ (set(path_to_root(a)) ^ set(path_to_root(b)))
    cycles.append(sorted(cyc))
print("[graph] fundamental cycle lengths: min %d max %d mean %.2f"
      % (min(len(c) for c in cycles), max(len(c) for c in cycles),
         float(np.mean([len(c) for c in cycles]))))

CAT = [comb(2 * k, k) // (k + 1) for k in range(9)]   # Cat(0..8)
print("[math] Catalan 0..7 = %s" % CAT[:8])

K = len(cycles)
cyc_masks = []
for c in cycles:
    m = 0
    for li in c:
        m |= (1 << li)
    cyc_masks.append(m)

LA = np.array([a for a, b in links])
LB = np.array([b for a, b in links])

def degrees(mask):
    deg = [0] * V
    mm = mask
    while mm:
        low = mm & (-mm)
        li = low.bit_length() - 1
        mm ^= low
        deg[links[li][0]] += 1
        deg[links[li][1]] += 1
    return deg

total = 0
n_even = 0
sub = 0
for code in range(1 << K):
    mask = 0
    c = code
    j = 0
    while c:
        if c & 1:
            mask ^= cyc_masks[j]
        c >>= 1
        j += 1
    deg = degrees(mask)
    ok = True
    w = 1
    for d in deg:
        if d % 2:
            ok = False
            break
        w *= CAT[d // 2]
    if not ok:
        continue
    n_even += 1
    total += w
    sub += (mask != 0)

print("\n[result] even subgraphs enumerated = %d  (expect %d)" % (n_even, 2 ** (E - V + 1)))
print("[result] dim of gauge-invariant subspace, jm=1 (j in {0,1/2}) = %d" % total)
print("[result] pre-constraint dims: 5^24 = %.3e | 14^24 = %.3e | 55^24 = %.3e"
      % (5.0 ** 24, 14.0 ** 24, 55.0 ** 24))
print("[result] Lanczos on the jm=1 invariant space: 3 vectors x %d x 8 B = %.2f MB"
      % (total, 3.0 * total * 8 / 1e6))
print("[done %.1fs]" % (time.time() - t0_clock))
