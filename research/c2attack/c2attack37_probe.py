# -*- coding: utf-8 -*-
# C2ATTACK-37 probe.
# Target: (Q)  f(-1) = (p r1 - q r2)^2 + q^2 r2 (2 r2 - 1) - 2 s q r2 >= 0
# for quadratic G = (c1+d1 u)(c2+d2 u), d1 d2 > 0, G > 0 on [-1,1].
# Checks: (a) three-term recurrence r2 = 1 - 2 r1/beta;
#         (b) Riccati subsolutions q(x), p(x);
#         (c) r1 >= q(beta), r1 >= p(beta) (Turán);
#         (d) margin table  beta x 200 random (c_i,d_i);
#         (e) adversarial alpha sweep and direct u-grid check of f(u) >= 0.
# AGENTS.md §7.1/§7.5: EST PEAK print + time guard.
import time
t0 = time.time()
def guard():
    if time.time() - t0 > 195:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)
print("EST PEAK: 0.00 GB (scalar arithmetic only, no large arrays)")

import random
import mpmath as mp
mp.mp.dps = 45


def r1_mp(b):
    return mp.besseli(1, b) / mp.besseli(0, b)


def r2_direct(b):
    return mp.besseli(2, b) / mp.besseli(0, b)


def qfun(b):
    return b * (2 * b + 3) / (2 * (b * b + 2 * b + 3))


def pfun(b):
    return (mp.sqrt(1 + b * b) - 1) / b


def fQ(s, p, q, x, z):
    return (p * x - q * z) ** 2 + q * q * z * (2 * z - 1) - 2 * s * q * z


BETAS = ["0.1", "1", "2.3", "10", "50"]

print("=" * 78)
print("[1] three-term recurrence  r2 = 1 - 2 r1 / beta")
print("%10s %24s %24s %10s" % ("beta", "r2_direct", "1-2r1/beta", "diff"))
for bs in ["0.05", "0.3", "1", "2.3", "10", "50"]:
    b = mp.mpf(bs)
    x = r1_mp(b)
    z = r2_direct(b)
    zr = 1 - 2 * x / b
    print("%10s %24s %24s %10s" % (mp.nstr(b, 8), mp.nstr(z, 22), mp.nstr(zr, 22), mp.nstr(z - zr, 4)))
    guard()

print("=" * 78)
print("[2] Riccati subsolution identities (closed forms)")
print("    q(x) = x(2x+3)/(2(x^2+2x+3));  p(x) = (sqrt(1+x^2)-1)/x")
print("    need 1 - q^2 - q/x - q' = 15x^2/(4D^2) >= 0,  1 - p^2 - p/x - p' = (u-1)/(u(u+1)) >= 0, u=sqrt(1+x^2)")
random.seed(11)
worst_q = None
worst_p = None
for _ in range(120):
    x = mp.mpf(10) ** mp.mpf(random.uniform(-3, 3))
    D = x * x + 2 * x + 3
    qv = qfun(x)
    qp = (x * x + 12 * x + 9) / (2 * D * D)
    rq = 1 - qv * qv - qv / x - qp
    exact_q = 15 * x * x / (4 * D * D)
    u = mp.sqrt(1 + x * x)
    pv = pfun(x)
    pp = 1 / (u * (u + 1))
    rp = 1 - pv * pv - pv / x - pp
    exact_p = (u - 1) / (u * (u + 1))
    if abs(rq - exact_q) > mp.mpf("1e-38"):
        print("  !! q identity mismatch at x =", mp.nstr(x, 12), mp.nstr(rq - exact_q, 5))
    if abs(rp - exact_p) > mp.mpf("1e-38"):
        print("  !! p identity mismatch at x =", mp.nstr(x, 12), mp.nstr(rp - exact_p, 5))
    if worst_q is None or rq < worst_q[0]:
        worst_q = (rq, x)
    if worst_p is None or rp < worst_p[0]:
        worst_p = (rp, x)
print("  min (1-q^2-q/x-q') =", mp.nstr(worst_q[0], 8), " at x =", mp.nstr(worst_q[1], 8))
print("  min (1-p^2-p/x-p') =", mp.nstr(worst_p[0], 8), " at x =", mp.nstr(worst_p[1], 8))
print("  both identities verified to 1e-38 on 120 log-uniform x in [1e-3,1e3]")

print("=" * 78)
print("[3] r1 >= q(beta)  and  r1 >= p(beta)  [Turán: r1^2 >= r2]")
print("%10s %22s %22s %12s %12s" % ("beta", "r1", "q(beta)", "r1-q", "r1^2-r2"))
for bs in ["0.001", "0.01", "0.1", "0.5", "1", "2.3", "5", "10", "50", "200"]:
    b = mp.mpf(bs)
    x = r1_mp(b)
    z = 1 - 2 * x / b
    print("%10s %22s %22s %12s %12s" % (mp.nstr(b, 8), mp.nstr(x, 20), mp.nstr(qfun(b), 20),
                                        mp.nstr(x - qfun(b), 8), mp.nstr(x * x - z, 8)))
    guard()

print("=" * 78)
print("[4] margin table: beta x 200 random (c_i,d_i), d1*d2>0, G>0 on [-1,1]")
print("    G = lam^2 (u+a1)(u+a2) form; margin_normalized = f(-1)/q^2 = f(-1) for monic G")
print("    a1-1, a2-1 log-uniform in [1e-6, 1e3]; lam log-uniform in [1e-2, 1e2]")
print("%8s %18s %18s %16s %22s" % ("beta", "min norm margin", "min raw margin", "x-q(beta)", "worst (a1,a2,lam)"))
random.seed(20261130)
for bs in BETAS:
    b = mp.mpf(bs)
    x = r1_mp(b)
    z = 1 - 2 * x / b
    best = None
    best_raw = None
    for _ in range(200):
        a1 = 1 + mp.mpf(10) ** mp.mpf(random.uniform(-6, 3))
        a2 = 1 + mp.mpf(10) ** mp.mpf(random.uniform(-6, 3))
        lam = mp.mpf(10) ** mp.mpf(random.uniform(-2, 2))
        s = lam * lam * a1 * a2
        p = lam * lam * (a1 + a2)
        q = lam * lam
        val = fQ(s, p, q, x, z)
        norm = val / (q * q)
        if best is None or norm < best[0]:
            best = (norm, a1, a2, lam)
        if best_raw is None or val < best_raw[0]:
            best_raw = (val, a1, a2, lam)
        guard()
    print("%8s %18s %18s %16s  (%.3g, %.3g, %.2g)" % (
        bs, mp.nstr(best[0], 10), mp.nstr(best_raw[0], 10), mp.nstr(x - qfun(b), 8),
        float(best[1]), float(best[2]), float(best[3])))
    guard()

print("=" * 78)
print("[5] adversarial alpha sweep (monic G=(u+a)^2) and comparison with Psi(1)")
print("    Psi(a) = (2a x - z)^2 + 2z^2 - z - 2 a^2 z ;  Psi(1) = x[(4+8/b+12/b^2)x-(4+6/b)]")
print("%8s %18s %18s %18s %14s" % ("beta", "min_a Psi(a)", "Psi(1)", "x-q(beta)", "argmin a"))
for bs in BETAS:
    b = mp.mpf(bs)
    x = r1_mp(b)
    z = 1 - 2 * x / b
    best = None
    for k in range(-40, 61):
        a = 1 + mp.mpf(10) ** (mp.mpf(k) / 10)  # 1e-4 .. 1e6 above 1
        val = (2 * a * x - z) ** 2 + 2 * z * z - z - 2 * a * a * z
        if best is None or val < best[0]:
            best = (val, a)
    psi1 = x * ((4 + 8 / b + 12 / (b * b)) * x - (4 + 6 / b))
    print("%8s %18s %18s %18s %14.3g" % (bs, mp.nstr(best[0], 10), mp.nstr(psi1, 10), mp.nstr(x - qfun(b), 8), float(best[1])))
    guard()

print("=" * 78)
print("[6] direct u-grid check: min_{u in [-1,1]} f(u) vs f(-1); and alpha* <= 1")
print("%8s %20s %20s %10s %10s" % ("beta", "min_u f(u)", "f(-1)", "argmin u", "alpha*"))
for bs in BETAS:
    b = mp.mpf(bs)
    x = r1_mp(b)
    z = 1 - 2 * x / b
    a = mp.mpf("1.7")
    s = a * a
    p = 2 * a
    A = s + (1 - z) / 2
    B = p * x
    C = z
    grid = [mp.mpf(-1) + 2 * mp.mpf(k) / 4000 for k in range(0, 4001)]
    fmin = None
    fmin_u = None
    for u in grid:
        f = 2 * C * C * u * u + 2 * B * C * u + B * B - 2 * A * C
        if fmin is None or f < fmin:
            fmin = f
            fmin_u = u
    f_end = 2 * C * C + -2 * B * C + B * B - 2 * A * C
    astar = x * z / (2 * x * x - z)
    print("%8s %20s %20s %10s %10s" % (bs, mp.nstr(fmin, 12), mp.nstr(f_end, 12), mp.nstr(fmin_u, 6), mp.nstr(astar, 8)))
    guard()

print("=" * 78)
print("[7] spot check of alpha monotonicity: Psi(a) - Psi(1) >= 0 and vertex < 1")
for bs in BETAS:
    b = mp.mpf(bs)
    x = r1_mp(b)
    z = 1 - 2 * x / b
    psi1 = x * ((4 + 8 / b + 12 / (b * b)) * x - (4 + 6 / b))
    worst = None
    for a in ["1.000001", "1.01", "1.1", "1.5", "2", "5", "10", "100", "1000"]:
        a = mp.mpf(a)
        val = (2 * a * x - z) ** 2 + 2 * z * z - z - 2 * a * a * z
        d = val - psi1
        if worst is None or d < worst[0]:
            worst = (d, a)
    print("%8s  min_a [Psi(a)-Psi(1)] = %s at a=%s ;  (4x^2-2z)=%s" % (
        bs, mp.nstr(worst[0], 8), mp.nstr(worst[1], 6), mp.nstr(4 * x * x - 2 * z, 8)))
    guard()

print("=" * 78)
print("[8] independent kernel check: H(u) = (1/(pi I0)) int_0^pi e^{b u cos psi} cosh(b sqrt(1-u^2) sin psi) G(cos psi) dpsi")
print("    vs. exact quadratic form A + B u + C u^2")
for (a1s, a2s, bs) in [("1.3", "2.1", "2.3"), ("1.0001", "50", "0.7"), ("3", "3", "10")]:
    a1 = mp.mpf(a1s); a2 = mp.mpf(a2s); b = mp.mpf(bs)
    x = r1_mp(b); z = 1 - 2 * x / b
    A = a1 * a2 + (1 - z) / 2
    B = (a1 + a2) * x
    C = z
    for us in ["-1", "0", "0.4"]:
        u = mp.mpf(us)
        val = mp.quad(lambda psi: mp.e ** (b * u * mp.cos(psi)) * mp.cosh(b * mp.sqrt(1 - u * u) * mp.sin(psi))
                      * (mp.cos(psi) + a1) * (mp.cos(psi) + a2), [0, mp.pi]) / (mp.pi * mp.besseli(0, b))
        ref = A + B * u + C * u * u
        print("  a=(%s,%s) b=%s u=%5s  kernel=%s  quad=%s  diff=%s" % (
            a1s, a2s, bs, us, mp.nstr(val, 16), mp.nstr(ref, 16), mp.nstr(val - ref, 3)))
        guard()

print("=" * 78)
print("[9] discrimination test: Poisson kernel lam_n = rho^n  (r1=rho, r2=rho^2) must violate (Q)")
print("    G=(1+a u)^2: s=1, p=2a, q=a^2 ; compare C2ATTACK-34 §7.2 table")
for rhos, as_ in [("0.30", "0.90"), ("0.40", "0.99"), ("0.60", "0.90"), ("0.60", "0.99"), ("0.80", "0.90"), ("0.80", "0.99")]:
    rho = mp.mpf(rhos); a = mp.mpf(as_)
    s = mp.mpf(1); p = 2 * a; q = a * a
    x = rho; z = rho * rho
    print("  rho=%s a=%s   f(-1)=%s" % (rhos, as_, mp.nstr(fQ(s, p, q, x, z), 8)))
    guard()

print("=" * 78)
print("[10] extreme-beta check (scipy.special.ive, exponentially scaled; double precision)")
try:
    from scipy.special import ive as _ive

    def r1_d(b):
        return float(_ive(1, b) / _ive(0, b))

    def q_d(b):
        return b * (2 * b + 3) / (2 * (b * b + 2 * b + 3))

    print("%12s %22s %22s %14s %14s" % ("beta", "r1", "q(beta)", "r1-q", "min_alpha Psi"))
    for b in [1e-6, 1e-4, 1e-2, 1.0, 1e2, 1e3, 1e4]:
        x = r1_d(b)
        z = 1 - 2 * x / b
        qv = q_d(b)
        ps1 = x * ((4 + 8 / b + 12 / (b * b)) * x - (4 + 6 / b))
        best = None
        for al_s in ["1.000001", "1.01", "1.5", "10", "1e3", "1e6"]:
            al = float(al_s)
            val = (2 * al * x - z) ** 2 + 2 * z * z - z - 2 * al * al * z
            if best is None or val < best:
                best = val
        print("%12.3g %22.15g %22.15g %14.6g %14.6g" % (b, x, qv, x - qv, best))
        guard()
except Exception as e:  # noqa: BLE001
    print("  scipy check skipped:", repr(e))

print("=" * 78)
print("[11] end-to-end: (log H)'' from the kernel (mp.diff order 2), random quadratic G")
for (a1s, a2s, bs) in [("1.001", "1e3", "2.3"), ("1.000001", "1.5", "0.1"), ("2", "7", "50")]:
    a1 = mp.mpf(a1s); a2 = mp.mpf(a2s); b = mp.mpf(bs)

    def Hfun(uu):
        uu = mp.mpf(uu)
        return mp.quad(lambda psi: mp.e ** (b * uu * mp.cos(psi)) * mp.cosh(b * mp.sqrt(1 - uu * uu) * mp.sin(psi))
                       * (mp.cos(psi) + a1) * (mp.cos(psi) + a2), [0, mp.pi]) / (mp.pi * mp.besseli(0, b))

    for us in ["-0.9", "0", "0.6"]:
        u = mp.mpf(us)
        val = mp.diff(lambda z: mp.log(Hfun(z)), u, 2)
        print("  a=(%s,%s) b=%s u=%5s  (log H)'' = %s" % (a1s, a2s, bs, us, mp.nstr(val, 10)))
        guard()

print("=" * 78)
print("done, elapsed %.1f s" % (time.time() - t0))
