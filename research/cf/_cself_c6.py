# -*- coding: utf-8 -*-
"""
_cself_c6.py  (辅助证明bot1, 数值执手)  -- C2CLOSE-2 的两个常数

对象定义 (逐字取自 docs/C2CLOSE-2-NEIGHBOR-BOUND.md 与 docs/C2CLOSE-1-CLOSED-SUBSECTOR.md):
  q_P            = (1/2) tr U_P
  X^a_l q_P      = (1/2) tr( tau^a U_l S_l(P) ) ,   tau^a = sigma^a/2
  c_self         := -E_0[ q_{P0} X^a_l q_{P0} ]          (C2CLOSE-2 §2.1)
  N^a_l          := sum_{P>=l, P!=P0} E[ q_{P0} X^a_l q_P ]   (C2CLOSE-1 (3.1))
  C_6            :  |E[W(C_6)]| <= C_6 beta^2            (C2CLOSE-2 §2.2)
                  本脚本交 beta^2 系数 c_2 的精确值 (最小曲面 = 2 plaquette, 即 1x2 矩形边界的 6-环)

方法: 单链 SU(2) Haar 的**精确**积分. SU(2) = S^3 (U = u0 I + i u.sigma, u 在 S^3 上均匀),
      矩公式  E[u_a u_b] = delta_ab/4 ,  E[u_a u_b u_c u_d] = (delta delta + ...)/24 .
      每个链在 integrand 里出现 <=2 次 => 只用 2 点矩. 无随机采样, 无格点体积, 无时间片.
"""
import time
t0 = time.time()


def guard(budget=100.0):
    if time.time() - t0 > budget:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


# ============================== 适用性 / 维度声明 (必须是第一行输出)
print("APPLICABILITY: NON-TRANSFER-MATRIX COMPUTATION -- AGENTS.md 7.7 / CLAUDE.md 7.7 NOT APPLICABLE")
print("  reason: exact SU(2) single-link Haar integrals for one plaquette (4 links) and the length-6 loop (6 links).")
print("          no time slice, no transfer matrix, no spatial-lattice exponentiation; L=3 is only plaquette-incidence bookkeeping.")

peak = 4.0e6          # 复 2x2 矩阵 + 4^7 组合, 常数级
print("EST PEAK: %.2f GB  (limit 3 GB)" % (peak / 1e9))
assert peak < 3e9, "PEAK TOO LARGE"

import numpy as np
from itertools import product
from scipy.special import i0, i1
from scipy.integrate import quad

_T = getattr(np, "trapezoid", None) or getattr(np, "trapz")
_trapz = _T

# ============================== SU(2) 单链 Haar 机器
I2 = np.eye(2, dtype=complex)
S1 = np.array([[0, 1], [1, 0]], dtype=complex)
S2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
S3 = np.array([[1, 0], [0, -1]], dtype=complex)
SIG = [S1, S2, S3]
TAU = [0.5 * s for s in SIG]          # tau^a = sigma^a/2


def cfs(typ):
    """U (typ=+1) 或 U^{-1} (typ=-1) 的 4 个分量系数矩阵: U = sum_a u_a cfs[a]."""
    return [I2, 1j * typ * S1, 1j * typ * S2, 1j * typ * S3]


def moment2(A, B):
    """int dU (A)_{ij}(B)_{kl}, A/B 线性于 u:  = (1/4) sum_a a^a_{ij} b^a_{kl}."""
    out = np.zeros((2, 2, 2, 2), dtype=complex)
    for a in range(4):
        out += 0.25 * np.einsum('ij,kl->ijkl', A[a], B[a])
    return out


def integral(traces):
    """
    traces: list of traces; 每条 trace 是条目 list, 条目为 ('L', link, typ) 或 ('C', const_matrix).
    返回 (value, status). 每个 (1/2)tr 的前因子 1/2 由 traces 条数给出; 每条链 2 次出现给 1/4.
    """
    occ = {}
    for ti, tr in enumerate(traces):
        for pi, it in enumerate(tr):
            if it[0] == 'L':
                occ.setdefault(it[1], []).append((ti, pi, it[2]))
    for lk, lst in occ.items():
        if len(lst) % 2 == 1:
            return 0.0, 'odd_cov%d' % len(lst)
        if len(lst) != 2:
            return None, 'cov%d' % len(lst)
    links = sorted(occ.keys())
    pref = (0.5 ** len(traces)) * (0.25 ** len(occ))
    tot = 0j
    for alph in product(range(4), repeat=len(links)):
        mats = [[None] * len(tr) for tr in traces]
        for lk, a in zip(links, alph):
            (t1, p1, ty1), (t2, p2, ty2) = occ[lk]
            if t1 == t2:
                return None, 'same_trace_double'
            mats[t1][p1] = cfs(ty1)[a]
            mats[t2][p2] = cfs(ty2)[a]
        val = 1 + 0j
        for ti, tr in enumerate(traces):
            M = np.eye(2, dtype=complex)
            for pi, it in enumerate(tr):
                M = M @ (mats[ti][pi] if it[0] == 'L' else it[1])
            val *= np.trace(M)
        tot += val
    return float((pref * tot).real), 'ok_imag%.1e' % abs((pref * tot).imag)

# ============================== 4D 格点几何 (仅记账)
d = 4
L = 3
n_sites = L ** d
n_links = d * n_sites
n_plaq = (d * (d - 1) // 2) * n_sites
print("\n--- geometry bookkeeping (not a 7.7 gate) ---")
print("  d=%d L=%d : n_sites=%d  n_links=%d  n_plaq=%d  (L=3: no wrap in the 1x2 rectangle)" % (d, L, n_sites, n_links, n_plaq))


def sidx(s):
    return s[0] + L * (s[1] + L * (s[2] + L * s[3]))


def lid(s, mu):
    return sidx(s) * d + mu


def sh(s, mu, k=1):
    t = list(s)
    t[mu] = (t[mu] + k) % L
    return tuple(t)


plaqs = []          # each: list of (link, typ) with U_P = prod in listed order
plaq_of = {}
pdict = {}          # (site, mu, nu) -> index in plaqs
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


def pidx(s, mu, nu):
    """index of plaquette (s;mu,nu) in plaqs (mu<nu); lookup table (no index arithmetic)."""
    a, b = min(mu, nu), max(mu, nu)
    return pdict[(s, a, b)]


def ptr(P):
    return [('L', lk, ty) for (lk, ty) in P]


def ptr_tau(P, a):
    return [('C', TAU[a])] + [('L', lk, ty) for (lk, ty) in P]

# ============================== 1. c_self
print("\n=== 1. c_self = -E_0[ q_{P0} X^a_l q_{P0} ]  (a=1,2,3) ===")
s0 = (0, 0, 0, 0)
l = lid(s0, 0)
P0 = plaqs[pidx(s0, 0, 1)]
assert l in {x[0] for x in P0}
cself = {}
for a in range(3):
    v, st = integral([ptr(P0), ptr_tau(P0, a)])
    cself[a] = v
    print("  a=%d : E_0[q X^a q] = %+.15e   [%s]" % (a + 1, v, st))
print("  => c_self = %+.15e" % (-cself[0]))

# 证书 i: 三个未被求导的链各出现 1 次 => int dU U = 0
oth = [x[0] for x in P0 if x[0] != l]
print("  cert (i): non-differentiated links of P0 = %s ; each appears exactly once in the integrand" % oth)
print("            => three independent single-link integrals int dU q = 0 => exact 0 (residual %.1e)" % abs(cself[0]))

# 证书 ii: M=U_l S 是 Haar, integrand = i*m0*m_a/2, 在 S^3 上对 m_a 为奇 => 0
mesh = np.linspace(-1, 1, 200001)
dens = np.sqrt(np.clip(1 - mesh ** 2, 0, None)) * (2 / np.pi)
print("  cert (ii): E_{S^3}[m0*m_a] = 0 (odd in m_1) ; marginal normalisation int dens = %.15f (should be 1)"
      % _trapz(dens, mesh))

# ============================== 2. 邻项 / 一阶系数
print("\n=== 2. (O1) neighbour terms and the beta^1 coefficients of C2CLOSE-2 section 2.1 ===")
P0_idx = pidx(s0, 0, 1)
neigh = [pi for pi in plaq_of[l] if pi != P0_idx]
print("  plaquettes through l = %d ; neighbours (P!=P0) = %d" % (len(plaq_of[l]), len(neigh)))
for pi in neigh:
    v, st = integral([ptr(P0), ptr_tau(plaqs[pi], 0)])
    print("    P(idx=%3d) : E[q_{P0} X^a_l q_P] = %+.15e   [%s]" % (pi, v, st))
print("  => N^a_l = %+.15e" % sum(integral([ptr(P0), ptr_tau(plaqs[pi], 0)])[0] for pi in neigh))

print("  beta^1 coefficients  sum_{P''>=l} E_0[q_{P0} X^a_l q_P q_{P''}]  for the first neighbour P=P(idx=%d):" % neigh[0])
b1 = 0.0
for pidx_ in plaq_of[l]:
    v, st = integral([ptr(P0), ptr_tau(plaqs[neigh[0]], 0), ptr(plaqs[pidx_])])
    b1 += v
    tag = "P0" if pidx_ == P0_idx else ("P" if pidx_ == neigh[0] else "  ")
    print("    P''(idx=%3d,%s) : %+.15e   [%s]" % (pidx_, tag, v, st))
print("  => sum of the 6 terms = %+.15e ; per-term bound in the doc = 1/2" % b1)

# ============================== 3. C_6 的 beta^2 系数
print("\n=== 3. C_6 : beta^2 coefficient of E[W(C_6)] ===")
# 1x2 矩形 (1 wide in mu=0, 2 tall in nu=1): P0 at s0, P' at s0-e1
sm = sh(s0, 1, -1)
Pp_idx = pidx(sm, 0, 1)
Pp = plaqs[Pp_idx]
assert l in {x[0] for x in Pp}
union = {x[0] for x in P0} | {x[0] for x in Pp}
C6 = union - {l}
print("  P0 links=%d , P' links=%d , union=%d , internal l shared=%d , boundary C6=%d links"
      % (len(P0), len(Pp), len(union), 1 if l in {x[0] for x in P0} & {x[0] for x in Pp} else 0, len(C6)))

# 显式建 6-环 (逆时针), 未覆盖者单链积分为 0 => 只需 pair 覆盖 C6
B = {
    'd': (lid(sm, 0), +1),
    'e': (lid(sh(sm, 0), 1), +1),
    'a': (lid(sh(s0, 0), 1), +1),
    'b': (lid(sh(s0, 1), 0), -1),
    'c': (lid(s0, 1), -1),
    'f': (lid(sm, 1), -1),
}
trW = [('L', B[k][0], B[k][1]) for k in ('d', 'e', 'a', 'b', 'c', 'f')]
print("  C6 link set matches union-l? %s" % (sorted({x[1] for x in trW}) == sorted(C6)))

cands = sorted({pi for lk in C6 for pi in plaq_of[lk]})
print("  candidate plaquettes through C6 links: %d" % len(cands))

c2 = 0.0
contrib = []
for pi in cands:
    for pj in cands:
        U = {x[0] for x in plaqs[pi]} | {x[0] for x in plaqs[pj]}
        if not C6 <= U:
            continue
        v, st = integral([trW, ptr(plaqs[pi]), ptr(plaqs[pj])])
        if v is None:
            print("    [SKIP 4pt] pair (%d,%d) %s" % (pi, pj, st))
            continue
        if abs(v) > 1e-14:
            contrib.append((pi, pj, v, st))
        c2 += 0.5 * v     # (beta^2/2!) * sum_{ordered pairs}
print("  contributing ordered pairs (|I|>1e-14): %d" % len(contrib))
for pi, pj, v, st in contrib:
    print("    (P=%3d, Q=%3d) : int W q_P q_Q = %+.15e  [%s]" % (pi, pj, v, st))
print("  => c_2 = %+.15e" % c2)
from fractions import Fraction
fr = Fraction(c2).limit_denominator(10 ** 6)
print("  c_2 (rational candidate, denom<=1e6) = %s   |c_2 - repr| = %.2e" % (fr, abs(float(fr) - c2)))
print("  => C_6 at beta^2 level : |c_2| = %.15e ;  the 2-plaquette tiling coefficient = %.15e"
      % (abs(c2), c2))

# ============================== 4. 独立自检
print("\n=== 4. independent self-checks ===")
# (A) 单 plaquette: int q^2 = 1/4 (已知: E[q]=I2/I1 = beta/4 + O(beta^3))
vanchor, sta = integral([ptr(P0), ptr(P0)])
print("  (A) int dU_P q_P^2 = %.15e  (exact 1/4) ; residual = %.2e   [%s]" % (vanchor, abs(vanchor - 0.25), sta))
print("  (A2) structural check: c_2 vs (int q_P^2)^2 = %.15e ; residual = %.2e" % (vanchor ** 2, abs(c2 - vanchor ** 2)))
# (B) 二阶矩 E[u0^2] = 1/4 与 t_{1/2} 关系: d/dbeta [I2/I1] at 0 = 1/4
bb = 1e-4
from scipy.special import iv as bessel_iv


def ratio(x):
    return bessel_iv(2, x) / i1(x)


h = 1e-5
d0 = (ratio(bb + h) - ratio(bb - h)) / (2 * h)
print("  (B) d/dbeta[I2/I1] at beta=1e-4 = %.12f (limit 1/4) ; residual = %.2e" % (d0, abs(d0 - 0.25)))
# (C) 单 plaquette 边缘: int dU e^{beta q} = 2 I1(beta)/beta
bg = 0.01
edge_num = (2 / np.pi) * quad(lambda x: np.exp(bg * x) * np.sqrt(max(0.0, 1 - x * x)), -1, 1)[0]
edge_ex = 2 * i1(bg) / bg
print("  (C) marginal int dU e^{b q}: numeric=%.15f  exact 2I1(b)/b=%.15f  residual=%.2e"
      % (edge_num, edge_ex, abs(edge_num - edge_ex)))
# (D) 路径无关: 换 P0 的起始位(平移)重算 c_2
s1_ = (1, 0, 0, 0)
l1 = lid(s1_, 0)
P0b = plaqs[pidx(s1_, 0, 1)]
smb = sh(s1_, 1, -1)
Ppb = plaqs[pidx(smb, 0, 1)]
Bb = {'d': (lid(smb, 0), +1), 'e': (lid(sh(smb, 0), 1), +1), 'a': (lid(sh(s1_, 0), 1), +1),
      'b': (lid(sh(s1_, 1), 0), -1), 'c': (lid(s1_, 1), -1), 'f': (lid(smb, 1), -1)}
trWb = [('L', Bb[k][0], Bb[k][1]) for k in ('d', 'e', 'a', 'b', 'c', 'f')]
v2, st2 = integral([trWb, ptr(P0b), ptr(Ppb)])
print("  (D) translation invariance: c_2 (shifted by e0) = %+.15e ; residual |diff| = %.2e  [%s]"
      % (v2, abs(v2 - c2), st2))
# (E) 高阶候选: 是否有 |S|=3 的候选 (只报告, 不判)
three = 0
three_ok = []
for pi in cands:
    for pj in cands:
        for pk in cands:
            U = ({x[0] for x in plaqs[pi]} | {x[0] for x in plaqs[pj]} | {x[0] for x in plaqs[pk]})
            if not C6 <= U:
                continue
            three += 1
print("  (E) |S|=3 candidate triples with C6 subset of union: %d (not summed: needs 4-point functions)" % three)

print("\n=== done ; elapsed %.2f s ===" % (time.time() - t0))
