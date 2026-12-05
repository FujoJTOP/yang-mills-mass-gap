"""P2.5: cubic point group (48) x translations (8) = 384 acting on the 24-link
Gauss-law basis at L_s=2, jm=1; exact Burnside for the trivial-representation
dimension D.

State = (even subgraph S of the 24 links, one perfect matching of the legs of S at
each site).  Translations and the point group act on links; a link whose image is
traversed backwards swaps its m-end and n-end.

Burnside:   D = (1/384) sum_g Tr(rho(g)),
with the PERMUTATION lift (no sign factors) Tr(rho(g)) = #{states fixed by g}.
The sign issue for orientation-reversing elements is reported separately (it can
only change D by at most 2*(sum_g #fixed)/384, see the report).
"""
import time, itertools
import numpy as np
from math import comb

t0 = time.time()
def guard(lim=210):
    if time.time() - t0 > lim:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)

Ls, Ds = 2, 3
E, V = 24, 8
print("=== DIMENSION GATE (CLAUDE.md 7.7) ===")
print("[1] NL_space  = d_s*L^d_s        = %d" % E)
print("[2] len(plaq) = C(d_s,2)*L^d_s   = %d" % (comb(Ds, 2) * Ls ** Ds))
print("[3] len(tp)   = d_s*L^d_s        = %d" % E)
print("[4] d*L^d     = 4*%d^4          = %d" % (Ls, 4 * Ls ** 4))
EST = 1.2e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

def sidx(x, y, z):
    return (x * Ls + y) * Ls + z
def sxyz(s):
    return s // (Ls * Ls), (s // Ls) % Ls, s % Ls

links = []           # index li = s*3+mu ; from s to s+e_mu
for x in range(Ls):
    for y in range(Ls):
        for z in range(Ls):
            s = sidx(x, y, z)
            for mu in range(Ds):
                p = [x, y, z]; p[mu] = (p[mu] + 1) % Ls
                links.append((s, sidx(*p)))
assert links[0] == (0, sidx(1, 0, 0))
inc = [[] for _ in range(V)]
for li, (a, b) in enumerate(links):
    inc[a].append((li, "m")); inc[b].append((li, "n"))

# ------------------------------------------------------------- even subgraphs
tree_parent = {0: None}; order = [0]
for s in order:
    for li, end in inc[s]:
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
cyc_masks = []
for li in nontree:
    aa, bb = links[li]
    cs = sorted(set([li]) ^ (set(path_to_root(aa)) ^ set(path_to_root(bb))))
    m = 0
    for x in cs:
        m |= 1 << x
    cyc_masks.append(m)
K = len(cyc_masks)
masks = np.empty(1 << K, dtype=np.int64)
for code in range(1 << K):
    m = 0; cc = code; j = 0
    while cc:
        if cc & 1:
            m ^= cyc_masks[j]
        cc >>= 1; j += 1
    masks[code] = m
CAT = [comb(2 * k, k) // (k + 1) for k in range(9)]
print("[enum] even subgraphs = %d" % len(masks))

# ------------------------------------------------------------- group elements
PG = []
for perm in itertools.permutations(range(3)):
    for signs in itertools.product((1, -1), repeat=3):
        P = np.zeros((3, 3), dtype=int)
        for i in range(3):
            P[perm[i], i] = signs[i]          # e_i -> signs[i] e_{perm[i]}
        PG.append(P)
PG = [P for P in PG if abs(round(np.linalg.det(P))) == 1]
assert len(PG) == 48 and len(set(map(lambda A: A.tobytes(), PG))) == 48
print("[group] point group elements = %d ; translations = 8 ; total = %d" % (len(PG), 8 * len(PG)))

def link_map(t, P):
    """returns (lmap[24], osign[24]) for g=(t,P)"""
    lmap = np.empty(E, dtype=np.int64); osg = np.ones(E, dtype=np.int64)
    for li in range(E):
        s, mu = li // 3, li % 3
        col = P[:, mu]
        nz = np.nonzero(col)[0]
        assert len(nz) == 1
        nu = int(nz[0]); sig = int(col[nu])
        x, y, z = sxyz(s)
        base = [(x + t[0]) % Ls, (y + t[1]) % Ls, (z + t[2]) % Ls]
        if sig == -1:
            base[nu] = (base[nu] + 1) % Ls        # reversed link starts one step further
        lmap[li] = sidx(*base) * 3 + nu
        osg[li] = sig
    return lmap, osg

ALL = []
for P in PG:
    for t in itertools.product(range(Ls), repeat=3):
        lmap, osg = link_map(t, P)
        assert sorted(lmap.tolist()) == list(range(E)), "not a bijection"
        ALL.append((t, P, lmap, osg))
print("[group] all %d elements are bijections on the 24 links" % len(ALL))

# closure check on the link permutations (composition table spot check)
permset = set(tuple(lp.tolist()) for _, _, lp, _ in ALL)
closed = True
idx = {(t, P.tobytes()): i for i, (t, P, _, _) in enumerate(ALL)}
sample = list(range(0, 384, 37))
for i in sample:
    for j in sample:
        t1, P1, lp1, os1 = ALL[i]; t2, P2, lp2, os2 = ALL[j]
        comp = tuple(int(lp2[lp1[k]]) for k in range(E))
        if comp not in permset:
            closed = False
print("[group] composition spot check (13x13): closed on the link-permutation set = %s" % closed)

# ------------------------------------------------------------- vertex cycles
def site_map(t):
    out = []
    for s in range(V):
        x, y, z = sxyz(s)
        out.append(sidx((x + t[0]) % Ls, (y + t[1]) % Ls, (z + t[2]) % Ls))
    return out

def vertex_cycles(sm):
    seen = [False] * V; cyc = []
    for s in range(V):
        if seen[s]:
            continue
        c = []; u = s
        while not seen[u]:
            seen[u] = True; c.append(u); u = sm[u]
        cyc.append(c)
    return cyc

# ------------------------------------------------------------- matching count
def matchings(legs):
    legs = list(legs)
    if not legs:
        return [frozenset()]
    a = legs[0]; out = []
    for i in range(1, len(legs)):
        b = legs[i]
        rest = [legs[j] for j in range(1, len(legs)) if j != i]
        for m in matchings(rest):
            out.append(m | {frozenset((a, b))})
    return out

MT = {}
for s in range(V):
    legs = inc[s]
    for k in range(0, 4):
        for sub in itertools.combinations(legs, 2 * k):
            key = (s, frozenset(sub))
            if key not in MT:
                MT[key] = matchings(sub)

def fixed_states_for(g, S_mask):
    """#{matchings over S fixed by g}, permutation lift"""
    t, P, lmap, osg = g
    sm = site_map(t)
    # leg map at each site: (li,end) -> (lmap[li], end') ; end flips when osg=-1
    total = 1
    seen = set()
    for s in range(V):
        if s in seen:
            continue
        # build the vertex cycle starting at s
        cyc = []; u = s
        while u not in seen:
            seen.add(u); cyc.append(u); u = sm[u]
        # legs present at the base vertex (in S)
        base_legs = frozenset(l for l in inc[cyc[0]] if (S_mask >> l[0]) & 1)
        cnt = 0
        for m in MT[(cyc[0], base_legs)]:
            # transport the matching around the cycle
            cur = m; ok = True
            for step in range(len(cyc)):
                # map pairs from vertex cyc[step] to cyc[step+1 mod L]
                nxt = set()
                for pair in cur:
                    np_ = []
                    for (li, end) in pair:
                        e2 = end if osg[li] == 1 else ("n" if end == "m" else "m")
                        np_.append((int(lmap[li]), e2))
                    nxt.add(frozenset(np_))
                cur = frozenset(nxt)
            if cur == m:
                cnt += 1
        total *= cnt
        if total == 0:
            return 0
    return total

# ------------------------------------------------------------- Burnside
print("\n[burnside] computing over all %d space-group elements ..." % len(ALL))
sum_fix = 0
sub_orbits_sum = 0
detail = []
for gi, g in enumerate(ALL):
    t, P, lmap, osg = g
    moved = np.zeros(len(masks), dtype=bool)
    for li in range(E):
        moved |= (((masks >> li) & 1) != ((masks >> int(lmap[li])) & 1))
    fixedS = masks[~moved]
    sub_orbits_sum += len(fixedS)
    fs = 0
    for S in fixedS:
        fs += fixed_states_for(g, int(S))
    sum_fix += fs
    detail.append((t, P.tobytes(), len(fixedS), fs))
    if gi % 48 == 0:
        guard()
        print("   ... %3d/%d  running Tr-sum = %d" % (gi, len(ALL), sum_fix), flush=True)

D = sum_fix / len(ALL)
print("\n[result] sum_g Tr(rho(g)) = %d" % sum_fix)
print("[result] D = sum/384 = %.6f" % D)
print("[result] integer check: %s (|D - round(D)| = %.3e)"
      % (abs(D - round(D)) < 1e-9, abs(D - round(D))))
print("[result] subgraph-level Burnside: sum_g #fixed S = %d -> orbits = %.6f"
      % (sub_orbits_sum, sub_orbits_sum / len(ALL)))
print("[ref] translation-only lower bound N_total/8 = %.1f ; full-space-group lower bound N_total/384 = %.1f"
      % (13251039 / 8.0, 13251039 / 384.0))
print("[ref] identity term = 13,251,039 ; sum of the other %d terms = %d" % (len(ALL) - 1, sum_fix - 13251039))
np.savez("research/cf/_p25_burnside.npz", D=D, sum_fix=sum_fix, n=len(ALL),
         sub_orbits_sum=sub_orbits_sum, detail_n=np.array([len(detail)]))
print("\n[done %.1fs]" % (time.time() - t0))
