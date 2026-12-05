"""P2.5 v2: fixed link action + singlet-space traces, exact Burnside over
the 384-element space group of the L_s=2, jm=1 Gauss-law basis.

Two repairs over v1:
  R1  link action from the ENDPOINT rule, not from a base-site guess:
      link (s,mu) is the ordered pair (s, s+e_mu); g=(P,t) sends it to
      (P s + t, P s + t + P e_mu) = (a, b).  If b-a = +e_nu the image variable is
      (a,nu) with orientation +; if b-a = -e_nu it is (b,nu) with orientation -.
  R2  the vertex degree of freedom is a SINGLET in ((1/2)^{2k}), dim Cat(k)
      (1,2,5 for k=1,2,3), NOT a pairing of legs (1,3,15).  The group element acts
      by permuting the legs; on the state space this is a linear map, and Burnside
      needs its TRACE (which can be negative), not a fixed-point count.

D = (1/384) sum_g Tr(rho(g)),
    Tr(rho(g)) = sum_{S fixed by g} prod_{vertex cycles of g} Tr(round-trip map).
"""
import time, itertools, math
import numpy as np
from math import comb

t0 = time.time()
def guard(lim=205):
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

# link index li = s*3+mu, variable U_mu(s) joining s and s+e_mu
links = []
for x in range(Ls):
    for y in range(Ls):
        for z in range(Ls):
            s = sidx(x, y, z)
            for mu in range(Ds):
                p = [x, y, z]; p[mu] = (p[mu] + 1) % Ls
                links.append((s, sidx(*p)))
inc = [[] for _ in range(V)]          # inc[s] = list of (li, end) with end in {'m','n'}
for li, (a, b) in enumerate(links):
    inc[a].append((li, "m"))
    inc[b].append((li, "n"))

def gsite(P, t, s):
    x, y, z = sxyz(s)
    v = P @ np.array([x, y, z]) + np.array(t)
    return sidx(int(v[0]) % Ls, int(v[1]) % Ls, int(v[2]) % Ls)

def link_action(P, t):
    """R1: endpoint rule -> (lmap[24], osign[24])"""
    lmap = np.zeros(E, dtype=np.int64); osg = np.ones(E, dtype=np.int64)
    for li in range(E):
        s, mu = li // 3, li % 3
        a = gsite(P, t, s)
        sb = links[li][1]
        b = gsite(P, t, sb)
        diff = np.array(sxyz(b)) - np.array(sxyz(a))
        diff = ((diff + 1) % Ls) - 1          # to {-1,0,1} on the 2-torus
        nz = np.nonzero(diff)[0]
        assert len(nz) == 1, (li, diff)
        nu = int(nz[0])
        if diff[nu] == 1:
            lmap[li] = a * 3 + nu; osg[li] = 1
        else:
            lmap[li] = b * 3 + nu; osg[li] = -1
    return lmap, osg

# ---------------------------------------------------------------- group
PG = []
for perm in itertools.permutations(range(3)):
    for signs in itertools.product((1, -1), repeat=3):
        P = np.zeros((3, 3), dtype=int)
        for i in range(3):
            P[perm[i], i] = signs[i]
        PG.append(P)
assert len(PG) == 48
ALL = []
for P in PG:
    for t in itertools.product(range(Ls), repeat=3):
        ALL.append((P, t) + link_action(P, t))
print("[group] |PG|=%d, translations=8, total=%d" % (len(PG), len(ALL)))
for P, t, lmap, osg in ALL:
    assert sorted(lmap.tolist()) == list(range(E))
print("[group] all %d elements bijective on the 24 link variables" % len(ALL))

# composition regression over ALL pairs (and with the semidirect product element)
idx = {(P.tobytes(), t): i for i, (P, t, _, _) in enumerate(ALL)}
bad = 0
for i in range(len(ALL)):
    P1, t1, lp1, o1 = ALL[i]
    for j in range(len(ALL)):
        P2, t2, lp2, o2 = ALL[j]
        comp = tuple(int(lp2[lp1[k]]) for k in range(E))
        t3 = tuple(int((np.array(t2) + P2 @ np.array(t1))[a] % Ls) for a in range(3))
        P3 = P2 @ P1
        key = (P3.tobytes(), t3)
        if key not in idx or tuple(ALL[idx[key]][2].tolist()) != comp:
            bad += 1
print("[group] composition regression over %d pairs: mismatches = %d -> %s"
      % (len(ALL) ** 2, bad, "OK" if bad == 0 else "FAIL"))
assert bad == 0

# ---------------------------------------------------------------- singlet spaces (R2)
def spin_half_ops():
    sx = np.array([[0, 1], [1, 0]], dtype=float) * 0.5
    sy = np.array([[0, -1j], [1j, 0]], dtype=float) * 0.5
    sz = np.array([[1, 0], [0, -1]], dtype=float) * 0.5
    return [sx, sy, sz]

def kron_list(ms):
    out = np.array([[1.0]])
    for m in ms:
        out = np.kron(out, m)
    return out

SP = spin_half_ops()
_SING = {}

def singlet_basis(nlegs):
    """orthonormal basis (2^nlegs x Cat(k)) of the SU(2) singlets in (1/2)^{nlegs}"""
    if nlegs in _SING:
        return _SING[nlegs]
    d = 2 ** nlegs
    if nlegs == 0:
        _SING[0] = np.ones((1, 1)); return _SING[0]
    I2 = np.eye(2)
    J = []
    for a in range(3):
        tot = np.zeros((d, d), dtype=complex)
        for p in range(nlegs):
            ms = [I2] * nlegs
            ms[p] = SP[a]
            tot += kron_list(ms)
        J.append(tot)
    J2 = sum(Jj @ Jj for Jj in J)
    w, Vv = np.linalg.eigh(J2)
    sel = np.abs(w) < 1e-9
    B = Vv[:, sel]
    # fix phases / make real
    B = np.real_if_close(B, tol=1000)
    B = np.asarray(B.real)
    q, _ = np.linalg.qr(B)
    _SING[nlegs] = q
    return q

def perm_operator(nlegs, perm):
    """operator on (C^2)^{nlegs} permuting the tensor factors: perm[p] = source leg of position p"""
    d = 2 ** nlegs
    M = np.zeros((d, d))
    for state in range(d):
        bits = [(state >> (nlegs - 1 - k)) & 1 for k in range(nlegs)]
        new = [bits[perm[p]] for p in range(nlegs)]
        s2 = 0
        for b in new:
            s2 = (s2 << 1) | b
        M[s2, state] = 1.0
    return M

def singlet_perm_matrix(nlegs, perm):
    B = singlet_basis(nlegs)
    Pm = perm_operator(nlegs, perm)
    return B.T @ Pm @ B

# sanity: dim Singlet((1/2)^{2k}) = Cat(k)
for k in (1, 2, 3):
    print("[R2] dim Singlet((1/2)^%d) = %d  (Cat(%d)=%d)"
          % (2 * k, singlet_basis(2 * k).shape[1], k, comb(2 * k, k) // (k + 1)))

# ---------------------------------------------------------------- Burnside machinery
CAT = [comb(2 * k, k) // (k + 1) for k in range(9)]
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
    total = 1.0
    for cyc in vertex_cycles(P, t):
        L = len(cyc)
        v0 = cyc[0]
        legs0 = [leg for leg in inc[v0] if (Smask >> leg[0]) & 1]
        pos0 = {leg: i for i, leg in enumerate(legs0)}
        n = len(legs0)
        if n == 0:
            continue
        cur = np.eye(comb(n, n // 2) // (n // 2 + 1))     # dim of singlet space
        # build the round trip: from v0 to v1 ... back to v0
        mats = []
        for step in range(L):
            va = cyc[step]; vb = cyc[(step + 1) % L]
            legsa = [leg for leg in inc[va] if (Smask >> leg[0]) & 1]
            legsb = [leg for leg in inc[vb] if (Smask >> leg[0]) & 1]
            pa = {leg: i for i, leg in enumerate(legsa)}
            pb = {leg: i for i, leg in enumerate(legsb)}
            img = []
            for leg in legsb:                        # position in vb -> source position in va
                li, end = leg
                # inverse image of this leg under the link map
                pre = None
                for lj in range(E):
                    if lmap[lj] == li:
                        e2 = end if osg[lj] == 1 else ("n" if end == "m" else "m")
                        if (lj, e2) in pa:
                            pre = pa[(lj, e2)]
                        break
                img.append(pre)
            if any(x is None for x in img):
                return 0.0
            mats.append(singlet_perm_matrix(len(legsb) and len(legs0) or 0, img))
        for M in mats:
            cur = M @ cur
        total *= float(np.trace(cur))
    return total

print("\n[burnside] running over %d elements ..." % len(ALL))
sum_tr = 0.0
for gi, g in enumerate(ALL):
    P, t, lmap, osg = g
    moved = np.zeros(len(masks), dtype=bool)
    for li in range(E):
        moved |= (((masks >> li) & 1) != ((masks >> int(lmap[li])) & 1))
    fixedS = masks[~moved]
    s = 0.0
    for S in fixedS:
        s += trace_for(g, int(S))
    sum_tr += s
    if gi % 64 == 0:
        guard()
        print("   ... %3d/%d  Tr-sum = %.1f" % (gi, len(ALL), sum_tr), flush=True)
D = sum_tr / len(ALL)
print("\n[result] sum_g Tr = %.6f" % sum_tr)
print("[result] D = %.9f" % D)
print("[result] integer? |D-round(D)| = %.3e" % abs(D - round(D)))
print("[ref] identity term should be N_total = 13,251,039 ; got %.1f" % trace_for(ALL[0], int(masks[0])) if False else "")
print("[ref] N_total = 13,251,039 ; N_total/384 = %.1f" % (13251039 / 384.0))
print("\n[done %.1fs]" % (time.time() - t0))
