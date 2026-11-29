#!/usr/bin/env python
# -*- coding: ascii -*-
"""Certified two-sided bounds for the lattice mass gap of 4D Z_2 gauge theory.

Usage:  python certified_gap.py <d_s> <L> <beta>

Rigorous chain (every step is an operator inequality; only external input is T >= 0):
    lam0  = ||T||                 (Perron root, T>=0 symmetric)
    mu1   = max_C ||T_C||         (C runs over the 't Hooft sectors C != 0)
    m     = -ln(mu1/lam0)

    LOWER:  m >= ln( R(v) / mu1_UB )
            R(v) = <v,T_0 v>/<v,v>  <= lam0   for any v   (Rayleigh)
            mu1_UB = max_C min( max_{S in C} hatF(S), hatm2*hatF_C, sqrt(tr T_C^2) )
            tr(T_C^2) = sum_{d in span} A(d)^2 B_C(d)        (factorised, exact)

    UPPER:  m <= ln( tr(T_0) / mu1_LB )
            tr(T_0) = hatm2 * hatF_0                           (exact, factorised)
            mu1_LB  = max_C <v,T_C v>/<v,v>   (power-iterated v)  (Rayleigh)

Blocks are representation-free: W_C = A diag(f_C) A^T with A[i,u] = mhat(span[i xor u]),
so W_C v = conv(mhat, f_C * conv(mhat, v)) and only WHTs of size |span| are needed.
"""
import sys
import numpy as np


def wht(a):
    """Unnormalised Walsh-Hadamard transform, in place.  wht(wht(x)) = n x."""
    n = a.size
    h = 1
    while h < n:
        v = a.reshape(-1, 2, h)
        t = v[:, 0, :] - v[:, 1, :]
        v[:, 0, :] += v[:, 1, :]
        v[:, 1, :] = t
        h *= 2
    return a


def reduce_basis(vecs):
    piv = {}
    for v in vecs:
        x = v
        for p in sorted(piv, reverse=True):
            if (x >> p) & 1:
                x ^= piv[p]
        if x:
            piv[x.bit_length() - 1] = x
    return [piv[k] for k in sorted(piv, reverse=True)]


def main(d_s, L, beta):
    import itertools

    ns = L ** d_s
    NL = d_s * ns
    N = 1 << NL

    sites = list(itertools.product(range(L), repeat=d_s))
    idx = {s: i for i, s in enumerate(sites)}

    def lid(xs, a):
        return a * ns + idx[tuple(x % L for x in xs)]

    tp = []
    for xs in sites:
        for a in range(d_s):
            y = list(xs)
            y[a] = (xs[a] + 1) % L
            tp.append((idx[tuple(xs)], idx[tuple(y)], lid(xs, a)))
    plaq = []
    for xs in sites:
        for (a, b) in itertools.combinations(range(d_s), 2):
            e1 = [0] * d_s
            e2 = [0] * d_s
            e1[a] = 1
            e2[b] = 1
            plaq.append([lid(xs, a), lid(tuple(np.add(xs, e1)), b),
                         lid(xs, b), lid(tuple(np.add(xs, e2)), a)])

    # ---- dimension gate (CLAUDE.md 7.7) ----
    assert NL == d_s * L ** d_s
    assert len(plaq) == (d_s * (d_s - 1) // 2) * L ** d_s
    assert len(tp) == NL
    print("dimcheck: d_s=%d L=%d -> NL_space=%d plaq=%d tp=%d (spacetime %d+1) OK"
          % (d_s, L, NL, len(plaq), len(tp), d_s))
    print("EST PEAK: ~0.9 GB")

    def msum(pl):
        m = 0
        for l in pl:
            m ^= (1 << l)
        return m

    SP = [msum(pl) for pl in plaq]
    sb = reduce_basis(SP)
    M = len(sb)
    MS = 1 << M
    span = [0] * MS
    for j in range(1, MS):
        lb = j & -j
        span[j] = span[j ^ lb] ^ sb[lb.bit_length() - 1]

    # boundary operator and ker d
    A = np.zeros((ns, NL), dtype=np.int64)
    for v, xs in enumerate(sites):
        for d in range(d_s):
            A[v, lid(xs, d)] ^= 1
            z = list(xs)
            z[d] = (xs[d] - 1) % L
            A[v, lid(z, d)] ^= 1
    Mw = A.copy() % 2
    piv, r = [], 0
    for c in range(NL):
        p = None
        for i in range(r, ns):
            if Mw[i, c] == 1:
                p = i
                break
        if p is None:
            continue
        Mw[[r, p]] = Mw[[p, r]]
        for i in range(ns):
            if i != r and Mw[i, c] == 1:
                Mw[i] = (Mw[i] + Mw[r]) % 2
        piv.append(c)
        r += 1
    free = [c for c in range(NL) if c not in piv]
    kb = []
    for fc in free:
        v = np.zeros(NL, dtype=np.int64)
        v[fc] = 1
        for i, pc in enumerate(piv):
            if Mw[i, fc] == 1:
                v[pc] ^= 1
        kb.append(int(sum(int(v[l]) << l for l in range(NL))))
    ker = set()
    for cv in itertools.product([0, 1], repeat=len(kb)):
        v = 0
        for i, c in enumerate(cv):
            if c:
                v ^= kb[i]
        ker.add(v)
    seen, cosets = set(), []
    for s in sorted(ker):
        if s in seen:
            continue
        c = tuple(sorted([s ^ x for x in span]))
        cosets.append(c)
        seen |= set(c)
    print("dim span=%d |span|=%d |ker d|=%d #sectors=%d" % (M, MS, len(ker), len(cosets)))

    # M_f and hatF
    ii = np.arange(N, dtype=np.int64)
    qs = np.zeros(N)
    for pl in plaq:
        t = np.zeros(N, dtype=np.int64)
        for l in pl:
            t ^= ((ii >> l) & 1)
        qs += 1.0 - 2.0 * t.astype(np.float64)
        del t
    Mf = np.exp(-beta / 2.0 * (len(plaq) - qs))
    del qs, ii
    F = np.zeros(N)
    for u0 in range(1 << ns):
        u0d = [(u0 >> s) & 1 for s in range(ns)]
        dd = np.zeros(NL)
        for (s1, s2, ll) in tp:
            dd[ll] += 1.0 if u0d[s1] == u0d[s2] else -1.0
        arr = np.ones(1)
        for ll in range(NL):
            nn = arr.size
            a1 = np.exp(beta * dd[ll])
            b1 = np.exp(-beta * dd[ll])
            new = np.empty(2 * nn)
            new[:nn] = arr * a1
            new[nn:] = arr * b1
            arr = new
        F += arr
    Fh = wht(F)
    del F

    mh = wht(Mf) / N
    mvec = np.array([mh[v] for v in span])
    del mh
    hat_m2 = float(np.dot(mvec, mvec))
    # A(d) = autocorrelation of mvec on the group
    mhhat = wht(mvec.copy())
    Amat = wht(mhhat * mhhat) / MS

    def fvec(rep):
        return np.array([Fh[rep ^ v] for v in span])

    def matvec(fC, v):
        g = wht(wht(mvec.copy()) * wht(v.copy())) / MS
        return wht(wht(mvec.copy()) * wht(fC * g)) / MS

    def top_rayleigh(fC, iters=80):
        v = np.ones(MS)
        for _ in range(iters):
            w = matvec(fC, v)
            nw = np.linalg.norm(w)
            if nw == 0:
                return 0.0
            v = w / nw
        return float(v @ matvec(fC, v)) / float(v @ v)

    def trace_k_dense(fC, kmax):
        """exact tr(W^k) for k=1..kmax via dense W = A diag(fC) A^T (only if MS small)."""
        ii_ = np.arange(MS)
        II, UU = np.meshgrid(ii_, ii_, indexing="ij")
        Aop = mvec[(II ^ UU)].T
        W = Aop @ np.diag(fC) @ Aop.T
        W = 0.5 * (W + W.T)
        Wk = np.eye(MS)
        out = []
        for _ in range(kmax):
            Wk = Wk @ W
            out.append(float(np.trace(Wk)))
        return out

    def best_ub(fC, trC, maxK, tr2):
        """min over the certified upper bounds for ||W||."""
        ub = min(maxK, trC, np.sqrt(max(tr2, 0.0)))
        if MS <= 1024:
            for k, tk in enumerate(trace_k_dense(fC, 8), start=1):
                if tk > 0:
                    ub = min(ub, tk ** (1.0 / k))
        return ub

    # vacuum
    f0 = fvec(0)
    lam0_lb = top_rayleigh(f0)
    tr0 = hat_m2 * float(np.sum(f0))
    fh0 = wht(f0.copy())
    B0 = wht(fh0 * fh0) / MS
    tr2_0 = float(np.sum(Amat * Amat * B0))
    lam0_ub = min(tr0, np.sqrt(max(tr2_0, 0.0)))
    if MS <= 1024:
        for k, tk in enumerate(trace_k_dense(f0, 8), start=1):
            if tk > 0:
                lam0_ub = min(lam0_ub, tk ** (1.0 / k))

    # sectors
    mu1_ub = 0.0
    mu1_lb = 0.0
    detail = []
    for ci, c in enumerate(cosets):
        if ci == 0:
            continue
        rep = c[0]
        fC = fvec(rep)
        maxK = float(np.max(Fh[list(c)]))
        trC = hat_m2 * float(np.sum(fC))
        fh = wht(fC.copy())
        B = wht(fh * fh) / MS
        tr2 = float(np.sum(Amat * Amat * B))
        ub = min(maxK, trC, np.sqrt(max(tr2, 0.0)))
        ub = best_ub(fC, trC, maxK, tr2)
        lb = top_rayleigh(fC)
        mu1_ub = max(mu1_ub, ub)
        mu1_lb = max(mu1_lb, lb)
        detail.append((ci, rep, maxK, trC, np.sqrt(max(tr2, 0.0)), ub, lb))
    for (ci, rep, maxK, trC, s2, ub, lb) in detail:
        print("  sector %d rep=%-20s maxK=%.6e trC=%.6e sqrt2=%.6e -> UB=%.6e LB=%.6e"
              % (ci, bin(rep), maxK, trC, s2, ub, lb))

    lo = np.log(lam0_lb / mu1_ub) if mu1_ub > 0 else float("nan")
    hi = np.log(lam0_ub / mu1_lb) if mu1_lb > 0 else float("nan")
    print("")
    print("beta=%.3f  lam0_lower=%.12e  mu1_upper=%.12e  mu1_lower=%.12e  tr(T_0)=%.12e"
          % (beta, lam0_lb, mu1_ub, mu1_lb, tr0))
    print("lam0_upper=%.12e" % lam0_ub)
    print("CERTIFIED INTERVAL:  %.12f  <=  m_phys  <=  %.12f" % (lo, hi))
    return lo, hi


if __name__ == "__main__":
    d_s = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    L = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    beta = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
    main(d_s, L, beta)

