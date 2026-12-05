# -*- coding: utf-8 -*-
"""
_c6_surface3.py  (辅助证明bot1, 数值执手)  -- W23: C_6 的 |S|>=3 部分

对象 (接 W17; 定义见 docs/C2CLOSE-2-NEIGHBOR-BOUND.md §2.2):
  W(C_6) = (1/2) tr(prod_{l in C_6} U_l),  C_6 = 1x2 矩形边界 (6 链)
  I(P_1..P_n) = int W(C_6) prod_i q_{P_i} dU ,  q_P = (1/2) tr U_P
  c_n = (1/n!) sum_{ordered n-tuples} I
  链覆盖 cov(l) = 1_{l in C_6} + #{i: l in P_i};  cov 奇 => 结构零
  位掩码判据: C6mask XOR P1mask XOR ... == 0  <=> 全链偶覆盖 <=> cov in {2,4}

方法: SU(2)=S^3 精确矩 (cov=2: 1/4 ; cov=4: (1/24) x 3 pairings). 无采样.

候选集: 与 loop 支撑 (C6 的 6 条链 + 内部链 l) 相接触的 plaquette.
  - 只取 C6 链: 31 个 (=W17 的枚举, 给出 180 个三元组)
  - 加上 l 的: 35 个 (|S|=4 里 (P0,P',R,R), R 只共享 l, 是偶覆盖, 必须计入)
连通相减:  E[W] = N/Z ; 远处置换与 Z_2 相消 =>
  c_n^{conn} = N_n^{near} - c_2 * Z_2^{near}   (n=4; Z_2^{near} 在同一次近邻集上取)
"""
import time
T0 = time.time()


def guard(budget=112.0):
    if time.time() - T0 > budget:
        print("TIME GUARD: abort at %.0fs" % (time.time() - T0))
        raise SystemExit(3)


print("APPLICABILITY: NON-TRANSFER-MATRIX COMPUTATION -- AGENTS.md 7.7 / CLAUDE.md 7.7 NOT APPLICABLE")
print("  reason: exact SU(2) single-link Haar integrals (S^3 moments, 2- and 4-point) for the length-6 loop;")
print("          no time slice, no transfer matrix, no spatial-lattice exponentiation; L=3,4 torus only for plaquette incidence.")

peak = 8.0e6
print("EST PEAK: %.2f GB  (limit 3 GB)" % (peak / 1e9))
assert peak < 3e9, "PEAK TOO LARGE"

import numpy as np
from itertools import product
from fractions import Fraction
from collections import Counter

I2 = np.eye(2, dtype=complex)
S1 = np.array([[0, 1], [1, 0]], dtype=complex)
S2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
S3 = np.array([[1, 0], [0, -1]], dtype=complex)
TAU = [0.5 * S1, 0.5 * S2, 0.5 * S3]
_TCACHE = {}


def cfs(typ):
    return [I2, 1j * typ * S1, 1j * typ * S2, 1j * typ * S3]


def trace_tensor(trace):
    key = tuple(trace)
    if key in _TCACHE:
        return _TCACHE[key]
    k = len(trace)
    T = np.zeros((4,) * k, dtype=complex)
    for asg in product(range(4), repeat=k):
        M = np.eye(2, dtype=complex)
        for it, a in zip(trace, asg):
            M = M @ (cfs(it[2])[a] if it[0] == 'L' else it[1])
        T[asg] = np.trace(M)
    _TCACHE[key] = T
    return T


def integral_exact(traces):
    occ = {}
    for ti, tr in enumerate(traces):
        for pi, it in enumerate(tr):
            if it[0] == 'L':
                occ.setdefault(it[1], []).append((ti, pi, it[2]))
    bad = []
    for lk, lst in occ.items():
        if len(lst) % 2 == 1:
            bad.append('odd_cov%d' % len(lst))
        elif len(lst) not in (2, 4):
            bad.append('cov%d' % len(lst))
    if bad:
        return 0.0, ';'.join(sorted(set(bad)))
    items = sorted(occ.items())
    opts = []
    for lk, lst in items:
        if len(lst) == 2:
            opts.append([([(0, 1)], 4.0)])
        else:
            opts.append([([(0, 1), (2, 3)], 24.0), ([(0, 2), (1, 3)], 24.0), ([(0, 3), (1, 2)], 24.0)])
    total = 0j
    for combo in product(*opts):
        slot_letter = {}
        nl = 0
        den = 1.0
        for (lk, lst), (pairs, dd) in zip(items, combo):
            den *= dd
            for (a, b) in pairs:
                slot_letter[(lst[a][0], lst[a][1])] = nl
                slot_letter[(lst[b][0], lst[b][1])] = nl
                nl += 1
        tens, subs = [], []
        for ti, tr in enumerate(traces):
            ls = [slot_letter[(ti, pi)] for pi in range(len(tr))]
            tens.append(trace_tensor(tr))
            subs.append(''.join(chr(97 + x) for x in ls))
        total += np.einsum(','.join(subs) + '->', *tens, optimize=True) / den
    return float((0.5 ** len(traces) * total).real), 'ok'


def compute(L):
    d = 4
    n_sites = L ** d
    n_plaq = (d * (d - 1) // 2) * n_sites

    def sidx(s):
        return ((s[0] * L + s[1]) * L + s[2]) * L + s[3]

    def lid(s, mu):
        return sidx(s) * d + mu

    def sh(s, mu, k=1):
        t = list(s)
        t[mu] = (t[mu] + k) % L
        return tuple(t)

    plaqs, plaq_of, pdict = [], {}, {}
    for s in product(range(L), repeat=d):
        for mu in range(d):
            for nu in range(mu + 1, d):
                q = [(lid(s, mu), +1), (lid(sh(s, mu), nu), +1),
                     (lid(sh(s, nu), mu), -1), (lid(s, nu), -1)]
                assert len({x[0] for x in q}) == 4
                idx = len(plaqs)
                plaqs.append(q)
                pdict[(s, mu, nu)] = idx
                for lk, _ in q:
                    plaq_of.setdefault(lk, []).append(idx)
    mask = [sum(1 << lk for lk, _ in P) for P in plaqs]

    def pidx(s, mu, nu):
        a, b = min(mu, nu), max(mu, nu)
        return pdict[(s, a, b)]

    def ptr(P):
        return [('L', lk, ty) for (lk, ty) in P]

    s0 = (0, 0, 0, 0)
    l = lid(s0, 0)
    P0 = plaqs[pidx(s0, 0, 1)]
    sm = sh(s0, 1, -1)
    Pp = plaqs[pidx(sm, 0, 1)]
    B = {'d': (lid(sm, 0), +1), 'e': (lid(sh(sm, 0), 1), +1), 'a': (lid(sh(s0, 0), 1), +1),
         'b': (lid(sh(s0, 1), 0), -1), 'c': (lid(s0, 1), -1), 'f': (lid(sm, 1), -1)}
    trW = [('L', B[k][0], B[k][1]) for k in ('d', 'e', 'a', 'b', 'c', 'f')]
    C6 = {x[1] for x in trW}
    assert C6 == ({x[0] for x in P0} | {x[0] for x in Pp}) - {l}
    C6m = 0
    for lk in C6:
        C6m |= 1 << lk
    cands_c6 = sorted({pi for lk in C6 for pi in plaq_of[lk]})          # W17 set
    cands_x = sorted({pi for lk in (C6 | {l}) for pi in plaq_of[lk]})   # + internal link

    res = {'L': L, 'n_plaq': n_plaq, 'n_c6': len(cands_c6), 'n_x': len(cands_x),
           'P0t': ptr(P0), 'trW': trW, 'C6m': C6m}

    v2, _ = integral_exact([trW, ptr(P0), ptr(Pp)])
    res['c2'] = v2

    def scan_n(n, cands):
        tot, evens = 0, []
        for tup in product(cands, repeat=n):
            u = 0
            for pi in tup:
                u |= mask[pi]
            if C6m & ~u:
                continue
            tot += 1
            x = C6m
            for pi in tup:
                x ^= mask[pi]
            if x == 0:
                evens.append(tup)
        return tot, evens

    t3c, e3c = scan_n(3, cands_c6)
    t3x, e3x = scan_n(3, cands_x)
    res['t3c'], res['e3c'] = t3c, len(e3c)
    res['t3x'], res['e3x'] = t3x, len(e3x)
    c3 = 0.0
    for tup in e3x:
        guard()
        v, _ = integral_exact([trW] + [ptr(plaqs[pi]) for pi in tup])
        c3 += v / 6.0
    res['c3'] = c3

    t4, e4 = scan_n(4, cands_x)
    res['t4'], res['e4'] = t4, len(e4)
    mc = Counter(tuple(sorted(t)) for t in e4)
    res['n_ms4'] = len(mc)
    n4 = 0.0
    for ms, cnt in sorted(mc.items()):
        guard()
        v, _ = integral_exact([trW] + [ptr(plaqs[pi]) for pi in ms])
        if v is None:
            continue
        n4 += cnt * v / 24.0
    res['N4'] = n4

    z2n = 0.0
    for pi in cands_x:
        for pj in cands_x:
            v, _ = integral_exact([ptr(plaqs[pi]), ptr(plaqs[pj])])
            z2n += v
    res['Z2near'] = 0.5 * z2n
    res['c4'] = n4 - v2 * res['Z2near']
    return res


print("\n=== compute L=3 and L=4 ===")
r3 = compute(3)
print("  L=3 : n_plaq=%d  cands(C6)=%d  cands(C6+l)=%d  c_2=%.15e" % (r3['n_plaq'], r3['n_c6'], r3['n_x'], r3['c2']))
print("        n=3 : over cands(C6): ordered=%d even=%d ; over cands(C6+l): ordered=%d even=%d"
      % (r3['t3c'], r3['e3c'], r3['t3x'], r3['e3x']))
print("        c_3 = %.15e" % r3['c3'])
print("        n=4 : over cands(C6+l): ordered=%d even=%d multisets=%d" % (r3['t4'], r3['e4'], r3['n_ms4']))
print("        N_4=%.15e ; Z_2^near=%.15e ; c_4=N_4-c_2*Z_2^near=%.15e"
      % (r3['N4'], r3['Z2near'], r3['c4']))
guard()
r4 = compute(4)
print("  L=4 : n_plaq=%d  cands(C6)=%d  cands(C6+l)=%d  c_2=%.15e" % (r4['n_plaq'], r4['n_c6'], r4['n_x'], r4['c2']))
print("        n=3 : over cands(C6): ordered=%d even=%d ; over cands(C6+l): ordered=%d even=%d"
      % (r4['t3c'], r4['e3c'], r4['t3x'], r4['e3x']))
print("        c_3 = %.15e" % r4['c3'])
print("        n=4 : over cands(C6+l): ordered=%d even=%d multisets=%d" % (r4['t4'], r4['e4'], r4['n_ms4']))
print("        N_4=%.15e ; Z_2^near=%.15e ; c_4=N_4-c_2*Z_2^near=%.15e"
      % (r4['N4'], r4['Z2near'], r4['c4']))

print("\n=== requested numbers ===")
print("  c_2 = %.15e   [1/16 = %.15e ; residual = %.2e]" % (r3['c2'], 0.0625, abs(r3['c2'] - 0.0625)))
print("  sum_{|S|=3} |c_S| = %.15e" % abs(r3['c3']))
print("  N_4^near = %.15e  [%s]" % (r3['N4'], Fraction(r3['N4']).limit_denominator(10 ** 8)))
print("  Z_2^near = %.15e  [%s]" % (r3['Z2near'], Fraction(r3['Z2near']).limit_denominator(10 ** 8)))
print("  c_4 = %.15e  [%s]" % (r3['c4'], Fraction(r3['c4']).limit_denominator(10 ** 8)))
b = 1.0 / 48.0
S3, S4 = abs(r3['c3']), abs(r3['c4'])
print("  |c_2| = %.15e ;  beta*|c_3| at 1/48 = %.15e ;  beta^2*|c_4| at 1/48 = %.15e"
      % (abs(r3['c2']), b * S3, b * b * S4))
print("  C_6^(<=4) = %.15e   (= |c_2| + (1/48)|c_3| + (1/48)^2|c_4|)" % (abs(r3['c2']) + b * S3 + b * b * S4))

print("\n=== self-checks ===")
P0t = r3['P0t']
print("  (A) c_2 vs 1/16 : residual = %.2e" % abs(r3['c2'] - 0.0625))
q4, _ = integral_exact([P0t, P0t, P0t, P0t])
print("  (B) int q_P^4 = %.15e (exact 1/8) ; residual = %.2e" % (q4, abs(q4 - 0.125)))
q3, _ = integral_exact([P0t, P0t, P0t])
print("  (B2) int q_P^3 = %.15e (exact 0) ; residual = %.2e" % (q3, abs(q3)))
print("  (C) c_3 volume: L=3 %.15e vs L=4 %.15e ; residual = %.2e" % (r3['c3'], r4['c3'], abs(r3['c3'] - r4['c3'])))
print("  (D) c_4 volume: L=3 %.15e vs L=4 %.15e ; residual = %.2e" % (r3['c4'], r4['c4'], abs(r3['c4'] - r4['c4'])))
A = np.diag([np.exp(1j * 0.37), np.exp(-1j * 0.37)])
Bm = np.diag([np.exp(1j * 0.91), np.exp(-1j * 0.91)])
lhs = sum(np.trace(TAU[a] @ A) * np.trace(TAU[a] @ Bm) for a in range(3))
rhs = 0.5 * np.trace(A @ Bm) - 0.25 * np.trace(A) * np.trace(Bm)
print("  (E) Fierz sum_a tr(tau^a A)tr(tau^a B) : residual = %.2e" % abs(lhs - rhs))
print("  (F) three-body consistency: N_4 - c_2*Z_2^near 与 c_4 的整数性: %s"
      % (Fraction(r3['c4']).limit_denominator(10 ** 8),))

print("\n=== done ; elapsed %.2f s ===" % (time.time() - T0))
