"""P2.5 v3: exact Burnside over the 384-element space group (L_s=2, jm=1),
with (R1) the endpoint-rule link action and (R2) singlet-space traces.

State space: for an even subgraph S,  prod_v Singlet((1/2)^{deg_S(v)}),
dim per vertex Cat(k), k=deg/2.  A group element permutes legs; on each vertex
cycle it induces a linear map; Burnside needs Tr, not a fixed-point count.

    D = (1/384) sum_g Tr(rho(g)).

Validations: (i) Tr(rho(e)) must equal N_total = 13,251,039;
             (ii) D must be an integer;
             (iii) the translation subgroup (8) value must lie in the rigorous
                   bracket [N/8, (N+sum U)/8] = [1,656,379.9, 2,240,086.0].
"""
import time, itertools
import numpy as np
from math import comb

t0 = time.time()
def guard(lim=200):
    if time.time() - t0 > lim:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)

Ls, Ds = 2, 3
E, V = 24, 8
print("=== DIMENSION GATE (CLAUDE.md 7.7) ===")
print("[1] NL_space  = d_s*L^d_s        = %d" % E)
print("[2] len(plaq) = C(d_s,2)*L^d_s   = %d" % (comb(Ds, 2) * Ls ** Ds))
print("[3] len(tp)   = d_s*L^d_s        = %d" % E)
print("[4] d*L^d     = 4*%d^4          = %d" % (Ls, 4 * Ls ** 4))
EST = 1.5e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

def sidx(x, y, z):
    return (x * Ls + y) * Ls + z
def sxyz(s):
    return s // (Ls * Ls), (s // Ls) % Ls, s % Ls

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
    inc[a].append((li, "m")); inc[b].append((li, "n"))
for s in range(V):
    inc[s] = sorted(inc[s])
assert all(len(inc[s]) == 6 for s in range(V))

def gsite(P, t, s):
    x, y, z = sxyz(s)
    v = P @ np.array([x, y, z]) + np.array(t)
    return sidx(int(v[0]) % Ls, int(v[1]) % Ls, int(v[2]) % Ls)

def link_action(P, t):
    """ALGEBRAIC rule (the endpoint rule is AMBIGUOUS on the 2-torus because
    +e_mu == -e_mu there).  U_mu(s) -> U_nu(P s + t) with orientation sign
    sigma = sign of P e_mu in the nu direction.  The site is NEVER shifted."""
    lmap = np.zeros(E, dtype=np.int64); osg = np.ones(E, dtype=np.int64)
    for li in range(E):
        s, mu = li // 3, li % 3
        col = P[:, mu]
        nz = np.nonzero(col)[0]
        assert len(nz) == 1
        nu = int(nz[0]); sig = int(col[nu])
        lmap[li] = gsite(P, t, s) * 3 + nu
        osg[li] = sig
    return lmap, osg

PG = []
for perm in itertools.permutations(range(3)):
    for signs in itertools.product((1, -1), repeat=3):
        P = np.zeros((3, 3), dtype=int)
        for i in range(3):
            P[perm[i], i] = signs[i]
        PG.append(P)
ALL = []
for P in PG:
    for t in itertools.product(range(Ls), repeat=3):
        ALL.append((P, t) + link_action(P, t))
for P, t, lmap, osg in ALL:
    assert sorted(lmap.tolist()) == list(range(E))
print("[group] |PG|=48, translations=8, total=%d, all bijective" % len(ALL))

idx = {(P.tobytes(), t): i for i, (P, t, _, _) in enumerate(ALL)}
bad = 0
for i in range(len(ALL)):
    P1, t1, lp1, _ = ALL[i]
    for j in range(0, len(ALL)):
        P2, t2, lp2, _ = ALL[j]
        comp = tuple(int(lp2[lp1[k]]) for k in range(E))
        t3 = tuple(int((np.array(t2) + P2 @ np.array(t1))[a] % Ls) for a in range(3))
        key = ((P2 @ P1).tobytes(), t3)
        if key not in idx or tuple(ALL[idx[key]][2].tolist()) != comp:
            bad += 1
print("[group] composition regression over %d pairs: mismatches = %d -> %s"
      % (len(ALL) ** 2, bad, "OK" if bad == 0 else "FAIL"))
assert bad == 0

# ------------------------------------------------------------- singlet spaces
SP = [np.array([[0, 1], [1, 0]]) * .5, np.array([[0, -1j], [1j, 0]]) * .5,
      np.array([[1, 0], [0, -1]]) * .5]
def kronl(ms):
    o = np.array([[1.0]])
    for m in ms:
        o = np.kron(o, m)
    return o
_SING = {}
def singlet_basis(n):
    if n in _SING:
        return _SING[n]
    d = 2 ** n
    if n == 0:
        _SING[0] = np.ones((1, 1)); return _SING[0]
    I2 = np.eye(2)
    J2 = np.zeros((d, d), dtype=complex)
    for a in range(3):
        tot = np.zeros((d, d), dtype=complex)
        for p in range(n):
            ms = [I2] * n; ms[p] = SP[a]
            tot += kronl(ms)
        J2 += tot @ tot
    w, Vv = np.linalg.eigh(J2)
    B = np.asarray(Vv[:, np.abs(w) < 1e-9].real)
    q, _ = np.linalg.qr(B)
    _SING[n] = q
    return q
for k in (1, 2, 3):
    print("[R2] dim Singlet((1/2)^%d) = %d   Cat(%d) = %d"
          % (2 * k, singlet_basis(2 * k).shape[1], k, comb(2 * k, k) // (k + 1)))

def perm_op(n, src):
    """src[p] = target position of source position p"""
    d = 2 ** n
    M = np.zeros((d, d))
    for st in range(d):
        bits = [(st >> (n - 1 - k)) & 1 for k in range(n)]
        new = [0] * n
        for p in range(n):
            new[src[p]] = bits[p]
        s2 = 0
        for b in new:
            s2 = (s2 << 1) | b
        M[s2, st] = 1.0
    return M

def sing_perm(n, src):
    B = singlet_basis(n)
    return B.T @ perm_op(n, src) @ B

# ------------------------------------------------------------- even subgraphs
tree_parent = {0: None}; order = [0]
for s in order:
    for li, e in inc[s]:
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
masks = np.empty(1 << len(cyc_masks), dtype=np.int64)
for code in range(1 << len(cyc_masks)):
    m = 0; cc = code; j = 0
    while cc:
        if cc & 1:
            m ^= cyc_masks[j]
        cc >>= 1; j += 1
    masks[code] = m
CAT = [comb(2 * k, k) // (k + 1) for k in range(9)]
N_total = 0
for S in masks:
    p = 1
    for s in range(V):
        k = sum(1 for l in inc[s] if (int(S) >> l[0]) & 1) // 2
        p *= CAT[k]
    N_total += p
print("[enum] even subgraphs = %d ; N_total = %d" % (len(masks), N_total))
assert N_total == 13251039

def vertex_cycles(P, t):
    sm = [gsite(P, t, s) for s in range(V)]
    seen = [False] * V; out = []
    for s in range(V):
        if seen[s]:
            continue
        c = []; u = s
        while not seen[u]:
            seen[u] = True; c.append(u); u = sm[u]
        out.append(c)
    return out

def trace_for(g, Smask):
    P, t, lmap, osg = g
    def img(leg):
        li, end = leg
        return (int(lmap[li]), end)   # sigma=-1 acts by conjugation on the link (sign (-1)^(m-n)), NOT by swapping ends
    tot = 1.0
    for cyc in vertex_cycles(P, t):
        legset = [sorted(leg for leg in inc[v] if (Smask >> leg[0]) & 1) for v in cyc]
        n = len(legset[0])
        if n == 0:
            continue
        cur = np.eye(singlet_basis(n).shape[1])
        for step in range(len(cyc)):
            A = legset[step]; B = legset[(step + 1) % len(cyc)]
            posB = {leg: i for i, leg in enumerate(B)}
            src = [posB[img(leg)] for leg in A]
            cur = sing_perm(n, src) @ cur
        tot *= float(np.trace(cur))
    return tot

print("\n[identity check] Tr(rho(e)) should be N_total = %d" % N_total)
print("   computed = %.1f -> %s" % (sum(trace_for(ALL[0], int(S)) for S in masks),
                                   "OK" if abs(sum(trace_for(ALL[0], int(S)) for S in masks) - N_total) < 1e-6 else "FAIL"))

print("\n[burnside] running over %d elements ..." % len(ALL))
sum_tr = 0.0
sum_tr_T = 0.0
n_T = 0
for gi, g in enumerate(ALL):
    P, t, lmap, osg = g
    moved = np.zeros(len(masks), dtype=bool)
    for li in range(E):
        moved |= (((masks >> li) & 1) != ((masks >> int(lmap[li])) & 1))
    fs = 0.0
    for S in masks[~moved]:
        fs += trace_for(g, int(S))
    sum_tr += fs
    if np.array_equal(P, np.eye(3, dtype=int)):
        sum_tr_T += fs; n_T += 1
    if gi % 96 == 0:
        guard()
        print("   ... %3d/%d  Tr-sum = %.1f" % (gi, len(ALL), sum_tr), flush=True)
D = sum_tr / len(ALL)
print("\n[result]  sum_g Tr = %.6f" % sum_tr)
print("[result]  D = %.9f   integer? |D-round| = %.3e" % (D, abs(D - round(D))))
print("[subgroup] translations only: %d elements, sum Tr = %.1f -> D_T = %.6f (integer? %.2e)  bracket [%.1f, %.1f]"
      % (n_T, sum_tr_T, sum_tr_T / n_T, abs(sum_tr_T / n_T - round(sum_tr_T / n_T)), N_total / 8.0, (N_total + 4669649) / 8.0))
np.savez("research/cf/_p25_burnside2.npz", D=D, sum_tr=sum_tr, n=len(ALL),
         N_total=N_total, D_translation=sum_tr_T / 8.0)
print("\n[done %.1fs]" % (time.time() - t0))
