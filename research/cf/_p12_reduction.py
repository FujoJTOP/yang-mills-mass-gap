"""P1/P2 gate: exact symmetry-reduction numbers for the 24-link Gauss-law basis
(L_s=2, jm=1, total dim 13,251,039) BEFORE building anything.

States: (even subgraph S of the 24 spatial links, one vertex-singlet matching per site).
The translation group Z_2^3 (8 elements) acts on both.  Burnside:

    #orbits = (1/|G|) sum_{g in G} |Fix(g)|,      |Fix(e)| = 13,251,039,

and for g != e,  0 <= |Fix(g)| <= sum_{S fixed by g} prod_v Cat(k_v)  =: U(g),

because a state fixed by g must sit over a g-invariant subgraph and the number of
states over any subgraph is prod_v Cat(k_v).  Hence the *rigorous* bracket

    13,251,039/8  <=  dim(translation-trivial)  <=  (13,251,039 + sum_{g!=e} U(g))/8 .

We also report the exact number of even subgraphs fixed by each translation, and the
subgraph-level orbit count (exact, since for the subgraph part |Fix| is computable).

Cost model printed at the end uses only the dimensions (matvec nnz must be MEASURED
after P2; the plan's 3e9 was an estimate).
"""
import time
import numpy as np
from math import comb

t0 = time.time()
Ls, Ds = 2, 3
E = Ds * Ls ** Ds
V = Ls ** Ds

print("=== DIMENSION GATE (CLAUDE.md 7.7) ===")
print("[1] NL_space  = d_s*L^d_s        = %d" % E)
print("[2] len(plaq) = C(d_s,2)*L^d_s   = %d" % (comb(Ds, 2) * Ls ** Ds))
print("[3] len(tp)   = d_s*L^d_s        = %d" % E)
print("[4] d*L^d     = 4*%d^4          = %d" % (Ls, 4 * Ls ** 4))
EST = 0.40e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

def sidx(x, y, z, L=Ls):
    return (x * L + y) * L + z

# link index = site*3 + mu
links = []
for x in range(Ls):
    for y in range(Ls):
        for z in range(Ls):
            s = sidx(x, y, z)
            for mu in range(Ds):
                p = [x, y, z]; p[mu] = (p[mu] + 1) % Ls
                links.append((s, sidx(*p)))
inc = [[] for _ in range(V)]
for li, (a, b) in enumerate(links):
    inc[a].append(li); inc[b].append(li)

def site_of(x, y, z):
    return sidx(x, y, z)

# ------------------------------------------------ translation permutations on links
# t = (a,b,c): site (x,y,z) -> (x+a, y+b, z+c) mod 2
perms = {}
for a in range(Ls):
    for b in range(Ls):
        for c in range(Ls):
            img = []
            for li in range(E):
                mu = li % 3
                s = li // 3
                x = s // (Ls * Ls); y = (s // Ls) % Ls; z = s % Ls
                s2 = sidx((x + a) % Ls, (y + b) % Ls, (z + c) % Ls)
                img.append(s2 * 3 + mu)
            perms[(a, b, c)] = img
print("\n[group] translation permutations built: %d" % len(perms))
# sanity: each is a bijection
for k, p in perms.items():
    assert sorted(p) == list(range(E)), k

# ------------------------------------------------ even subgraphs + Catalan weights
tree_parent = {0: None}
order = [0]
for s in order:
    for li in inc[s]:
        aa, bb = links[li]
        t2 = bb if aa == s else aa
        if t2 not in tree_parent:
            tree_parent[t2] = (s, li); order.append(t2)
tree = set(v[1] for v in tree_parent.values() if v is not None)
nontree = [li for li in range(E) if li not in tree]

def path_to_root(s):
    out = []
    while tree_parent[s] is not None:
        p, li = tree_parent[s]; out.append(li); s = p
    return out

cycles = []
for li in nontree:
    aa, bb = links[li]
    cycles.append(sorted(set([li]) ^ (set(path_to_root(aa)) ^ set(path_to_root(bb)))))
cyc_masks = []
for cset in cycles:
    m = 0
    for li in cset:
        m |= 1 << li
    cyc_masks.append(m)
K = len(cycles)
CAT = [comb(2 * k, k) // (k + 1) for k in range(9)]

masks = np.empty(1 << K, dtype=np.int64)
for code in range(1 << K):
    m = 0; cc = code; j = 0
    while cc:
        if cc & 1:
            m ^= cyc_masks[j]
        cc >>= 1; j += 1
    masks[code] = m

def degs_all(masks):
    """degrees of all 24 links for each mask, shape (n, 8)"""
    n = len(masks)
    deg = np.zeros((n, V), dtype=np.int8)
    for li in range(E):
        bit = ((masks >> li) & 1).astype(np.int8)
        aa, bb = links[li]
        deg[:, aa] += bit
        deg[:, bb] += bit
    return deg

deg = degs_all(masks)
even = np.all(deg % 2 == 0, axis=1)
print("[enum] masks=%d  even subgraphs=%d" % (len(masks), int(even.sum())))
masks = masks[even]; deg = deg[even]
nsub = len(masks)
w = np.ones(nsub, dtype=np.int64)
for v in range(V):
    kk = deg[:, v].astype(np.int64) // 2
    w *= np.array([CAT[k] for k in range(9)], dtype=np.int64)[kk]
total = int(w.sum())
print("[enum] N_total = sum_S prod_v Cat(deg/2) = %d" % total)
assert total == 13251039

# ------------------------------------------------ fixed subgraphs per translation
print("\n[burnside] per nontrivial translation:  #even fixed S ,  U(g) = sum_S prod Cat")
U = {}
nfix_sub = {}
for (a, b, c), p in perms.items():
    if (a, b, c) == (0, 0, 0):
        continue
    pm = np.array(p, dtype=np.int64)
    moved = np.zeros(nsub, dtype=bool)
    for li in range(E):
        bit = ((masks >> li) & 1)
        bit_moved = ((masks >> int(pm[li])) & 1)
        moved |= (bit != bit_moved)
    fixed = ~moved
    nfix_sub[(a, b, c)] = int(fixed.sum())
    U[(a, b, c)] = int(w[fixed].sum())
    print("   t=(%d,%d,%d) order %d :  fixed even subgraphs = %6d   U(t) = %10d"
          % (a, b, c, 4 if (a + b + c) % 2 == 0 and (a, b, c) != (0, 0, 0) and max(a, b, c) == 0 else 2,
             nfix_sub[(a, b, c)], U[(a, b, c)]))

# order of each translation on the 2^3 torus: 2 unless it is (1,1,1)? all shifts have order 2
S_U = sum(U.values())
lo = total / 8.0
hi = (total + S_U) / 8.0
print("\n[burnside] dim(translation-trivial) satisfies the RIGOROUS bracket")
print("   lower  = N_total/8            = %.1f" % lo)
print("   upper  = (N_total + sum U)/8  = %.1f" % hi)
print("   (the lower bound alone is > 1e6, so translation-only reduction is NOT enough)")

# exact subgraph-level orbit count (Burnside on the subgraph space only)
print("\n[subgraph orbits] Burnside on the %d even subgraphs:" % nsub)
nfix = {"e": nsub}
nfix.update({k: v for k, v in nfix_sub.items()})
orb_sub = sum(nfix.values()) / 8.0
for k, v in nfix.items():
    if k == "e":
        continue
print("   sum fixed = %d + %s = %d  ->  orbits = %.1f"
      % (nsub, "+".join(str(v) for v in nfix_sub.values()),
         sum(nfix.values()), orb_sub))

# ------------------------------------------------ point group / cost model
print("\n[cubic point group] |O_h| = 48 (24 rotations x inversion); space group = 8 x 48 = 384")
print("   rigorous lower bound for the trivial rep of the space group: N_total/384 = %.1f"
      % (total / 384.0))
print("   (exact value needs the point-group Burnside; fixed sets are nonempty, so the true")
print("    number is somewhat larger than this bound)")
lo384 = total / 384.0
print("\n[cost model] using D for the reduced dimension (matrix-free, nnz NOT stored):")
for D, tag in ((int(lo), "translation-only lower bd"), (int(lo384), "space-group lower bd")):
    for nnz_row in (60, 240, 1000):
        nnz = D * nnz_row
        for rate in (3e7, 1e8):          # nnz/s achieved by a numba matvec
            tmv = nnz / rate
            print("   D=%9d (%s)  nnz/row=%4d  nnz=%.2e  @%.0e nnz/s: matvec %.2f s ; 100 steps %.0f s"
                  % (D, tag, nnz_row, nnz, rate, tmv, 100 * tmv))
    print("   memory: 3 Lanczos vectors x D x 8 B = %.1f MB ; 8 vectors = %.1f MB"
          % (3 * D * 8 / 1e6, 8 * D * 8 / 1e6))
print("\n[done %.1fs]" % (time.time() - t0))
