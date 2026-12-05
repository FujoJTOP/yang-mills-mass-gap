# -*- coding: utf-8 -*-
"""C-2 三块并行：A 横向 Hessian / B 常数模(toron) / C 指数账
第 1 轮 · 2026-11-30 · 只用 numpy；AGENTS.md §7 守卫"""
import numpy as np, time
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0)); raise SystemExit(3)
print("EST PEAK: < 0.30 GB")
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
T = [sx / 2, sy / 2, sz / 2]
Id = np.eye(2, dtype=complex)

def expi(v):
    M = v[0] * T[0] + v[1] * T[1] + v[2] * T[2]
    n = float(np.linalg.norm(v))
    return Id.copy() if n < 1e-14 else np.cos(n / 2) * Id + 2j * (np.sin(n / 2) / n) * M

def idx(x, L, d):
    s = 0
    for i in range(d): s = s * L + x[i]
    return s

def site_of(s, L, d):
    x = []
    for i in range(d - 1, -1, -1):
        x.append(s % L); s //= L
    return tuple(reversed(x))

def shift(x, mu, L, d):
    y = list(x); y[mu] = (y[mu] + 1) % L; return tuple(y)

def action(A, L, d, beta):
    nsite = L ** d
    def U(x, mu): return expi(A[idx(x, L, d) * d + mu])
    tot = 0.0
    for s in range(nsite):
        x = site_of(s, L, d)
        for mu in range(d):
            for nu in range(mu + 1, d):
                P = U(x, mu) @ U(shift(x, mu, L, d), nu) @ U(shift(x, nu, L, d), mu).conj().T @ U(x, nu).conj().T
                tot += 1.0 - 0.5 * np.real(np.trace(P))
    return beta * tot

def build_D(L, d):
    nsite = L ** d
    nlink = d * nsite
    nplaq = (d * (d - 1) // 2) * nsite
    D = np.zeros((nplaq * 3, nlink * 3))
    r = 0
    for s in range(nsite):
        x = site_of(s, L, d)
        for mu in range(d):
            for nu in range(mu + 1, d):
                for a in range(3):
                    c = {}
                    def add(xx, mm, coef):
                        key = idx(xx, L, d) * d + mm
                        c[key] = c.get(key, 0.0) + coef
                    add(x, mu, +1.0); add(shift(x, mu, L, d), nu, +1.0)
                    add(shift(x, nu, L, d), mu, -1.0); add(x, nu, -1.0)
                    for k, v in c.items(): D[r, k * 3 + a] += v
                    r += 1
    return D

def Q_analytic(A, L, d):
    nsite = L ** d; tot = 0.0
    for s in range(nsite):
        x = site_of(s, L, d)
        for mu in range(d):
            for nu in range(mu + 1, d):
                F = (A[idx(x, L, d) * d + mu] + A[idx(shift(x, mu, L, d), L, d) * d + nu]
                     - A[idx(shift(x, nu, L, d), L, d) * d + mu] - A[idx(x, L, d) * d + nu])
                tot += float(np.dot(F, F))
    return tot / 8.0

def gauge_A(om, L, d):
    nsite = L ** d; A = np.zeros((d * nsite, 3))
    for s in range(nsite):
        x = site_of(s, L, d)
        for mu in range(d):
            A[idx(x, L, d) * d + mu] = om[idx(shift(x, mu, L, d), L, d)] - om[idx(x, L, d)]
    return A

rng = np.random.default_rng(20261130)
print("\n=== A1: 二次型逐字系数 ===")
for (L, d) in [(2, 4), (3, 4), (2, 3), (3, 3)]:
    guard()
    A = rng.normal(size=(d * L ** d, 3)); A /= np.linalg.norm(A)
    qa = Q_analytic(A, L, d)
    out = []
    for eps in [1e-2, 5e-3]:
        s = (action(eps * A, L, d, 1.0) + action(-eps * A, L, d, 1.0)) / 2
        out.append("%.10f" % ((s / eps ** 2) / qa))
    om = rng.normal(size=(L ** d, 3)); Ag = gauge_A(om, L, d)
    print("  L=%d d=%d  ratio(eps=1e-2,5e-3)=%s  gauge Q=%.1e  gauge S(1e-2)/1e-6=%.2e"
          % (L, d, out, Q_analytic(Ag, L, d), action(1e-2 * Ag, L, d, 1.0) / 1e-6))

print("\n=== A2: Hessian 谱（H=D^T D/8, beta=1）===")
for (L, d) in [(2, 4), (3, 4), (2, 3), (3, 3)]:
    guard()
    D = build_D(L, d); H = D.T @ D / 8.0; n = H.shape[0]
    ev = np.sort(np.linalg.eigvalsh(H))
    nzero = int(np.sum(np.abs(ev) < 1e-9)); nz = ev[ev > 1e-9]
    kern_pred = 3 * L ** d + 3 * (d - 1)
    mult_pred = 3 * (d - 1)
    pred = []
    for nn in np.ndindex(*([L] * d)):
        if any(nn):
            s2 = sum(np.sin(np.pi * m / L) ** 2 for m in nn)
            pred.extend([4 * s2 / 8.0] * mult_pred)
    pred = np.sort(np.array(pred))
    ok = (len(pred) == len(nz)) and np.max(np.abs(pred - nz)) < 1e-10
    print("  L=%d d=%d dim=%d kernel=%d(pred %d) min nz=%.12f(pred %.12f) mult=%d(pred %d) full-spectrum=%s"
          % (L, d, n, nzero, kern_pred, nz[0], 4 * np.sin(np.pi / L) ** 2 / 8,
             int(np.sum(np.abs(nz - nz[0]) < 1e-9)), mult_pred, ok))

print("\n=== A3: 平面波核验（横/纵）===")
for L in [4, 5]:
    d = 4; ns = [1, 0, 0, 0]
    k = np.array([2 * np.pi * n / L for n in ns])
    for tag, e in [("transverse", np.array([0.0, 1, 0, 0])), ("longitudinal", np.array([np.sin(k[0] / 2) * 1j, 0, 0, 0]))]:
        A = np.zeros((d * L ** d, 3))
        for s in range(L ** d):
            x = site_of(s, L, d)
            ph = np.exp(1j * 2 * np.pi * sum(ns[i] * x[i] for i in range(d)) / L)
            for mu in range(d): A[s * d + mu, 0] = np.real(e[mu] * ph)
        raw = 0.0
        for s in range(L ** d):
            x = site_of(s, L, d)
            for mu in range(d):
                for nu in range(mu + 1, d):
                    F = (A[s * d + mu] + A[idx(shift(x, mu, L, d), L, d) * d + nu]
                         - A[idx(shift(x, nu, L, d), L, d) * d + mu] - A[s * d + nu])
                    raw += float(np.dot(F, F))
        print("  L=%d %-12s (dA,dA)/|A|^2=%.12f  pred 4*sum sin^2=%.12f"
              % (L, tag, raw / np.sum(A ** 2), 4 * sum(np.sin(np.pi * n / L) ** 2 for n in ns)))

print("\n=== B: 常数模势 ===")
bad = 0.0
for _ in range(3000):
    a = rng.uniform(0, 2 * np.pi); b = rng.uniform(0, 2 * np.pi)
    n = rng.normal(size=3); n /= np.linalg.norm(n)
    m = rng.normal(size=3); m /= np.linalg.norm(m)
    U = expi(a * n); V = expi(b * m)
    lhs = 1.0 - 0.5 * np.real(np.trace(U @ V @ U.conj().T @ V.conj().T))
    rhs = 2 * np.sin(a / 2) ** 2 * np.sin(b / 2) ** 2 * (1 - np.dot(n, m) ** 2)
    bad = max(bad, abs(lhs - rhs))
print("  精确公式 1-1/2tr(UVU!V!) = 2sin^2(a/2)sin^2(b/2)sin^2(phi): max err = %.2e" % bad)

def V_const(A1, A2, A3):
    U1, U2, U3 = expi(A1), expi(A2), expi(A3)
    return sum(1.0 - 0.5 * np.real(np.trace(U @ V @ U.conj().T @ V.conj().T)) for (U, V) in [(U1, U2), (U1, U3), (U2, U3)])

A1 = rng.normal(size=3); A2 = rng.normal(size=3); A3 = rng.normal(size=3)
Q4 = sum(float(np.dot(np.cross(Ai, Aj), np.cross(Ai, Aj))) / 8.0 for (Ai, Aj) in [(A1, A2), (A1, A3), (A2, A3)])
for t in [1e-2, 1e-3]:
    Vt = V_const(t * A1, t * A2, t * A3)
    print("  t=%.0e V/t^2=%.3e (->0) V/t^4=%.9f pred=%.9f" % (t, Vt / t ** 2, Vt / t ** 4, Q4))
n = rng.normal(size=3); n /= np.linalg.norm(n)
print("  共同轴 V=%.2e | 非共同轴 V=%.6f" % (V_const(0.7 * n, 1.9 * n, 2.6 * n), V_const(A1, A2, A3)))
A4 = rng.normal(size=(4, 3))
def act4(Ac, L=2):
    A = np.zeros((4 * L ** 4, 3))
    for s in range(L ** 4):
        for mu in range(4): A[s * 4 + mu] = Ac[mu]
    return action(A, L, 4, 1.0)
for t in [1e-2, 5e-3]:
    print("  4D 常数模 S(t)/t^2=%.3e (应->0)" % (act4(t * A4) / t ** 2))
print("  平坦集维数: 共同轴参数化 = 3(共轭 g) + d(角) - 1(稳定子) = d+2; 模空间 = d")
print("  d=3: flat 5 维 (在 SU(2)^3=9 维内), moduli T^3/W = 3 维; d=4: flat 6, moduli 4")

print("\n=== C: 指数账（归一：S=(1/(2g^2))sum(F^a)^2, beta=4/g^2, M=L^3/g^2, lambda_1=2, omega_toron=g^2/L^3）===")
g = 3 * np.pi ** 2 / 11; q = 51 / 121; bK = 2.3 - np.log(453.1) / g
print("  gamma*=%.12f q=%.12f beta_K=%.6f  1/L0=%.6f*beta^(-q)*a" % (g, q, bK, np.exp(g * bK)))
print("  %6s %11s %12s %12s %13s %12s %12s" % ("beta", "L0", "C_h", "C_h/(1/a)", "C_toron", "free gap", "free/a"))
for beta in [2.3, 3.0, 5.0, 10.0]:
    L = np.exp(g * (beta - bK))
    Ch = 1.0 / (beta * np.sin(np.pi / L) ** 2)
    Ct = beta * L ** 3 / 4.0        # 1/omega_toron = 2M/lambda_1 = L^3/g^2 = beta L^3/4
    tgt = np.exp(g * beta) * beta ** (-q)
    free = (4.0 / beta) / L ** 3    # omega_toron = g^2/L^3 = 4/(beta L^3)
    a = np.exp(-g * beta) * beta ** q
    print("  %6.1f %11.3e %12.3e %12.3e %13.3e %12.3e %12.3e   a/free=%.3e"
          % (beta, L, Ch, Ch / tgt, Ct, free, free / a, a / free))
print("\nDONE %.1fs" % (time.time() - t0))
