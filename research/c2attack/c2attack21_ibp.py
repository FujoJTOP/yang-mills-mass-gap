# C2ATTACK-21: (G) 的分部积分形 + 新充分条件 (P) 的酸测
# goal-77d839a8 · 2026-11-30
# 只做三件事：
#  A. 恒等式核对（pi_def = -(8/pi)∫ψ sin²cos = (8/pi)∫_0^{pi/2}[ψ(pi-s)-ψ(s)]sin²s cos s）
#  B. M6 管线对 C2ATTACK-18 V2 的 f'(1..4) 逐位复核
#  C. (P) 的 M6 酸测： max_s E(s), E=D-2cos s; 并复算 δ-三明治（应仍失败）
import time
import mpmath as mp

mp.mp.dps = 60
t0 = time.time()


def guard(tag=""):
    if time.time() - t0 > 210:
        print("TIME GUARD(%s): %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


print("EST PEAK: 0.0000 GB (mpmath scalars only)")
print("mp.dps =", mp.mp.dps)

pi = mp.pi
PI8 = pi / 8
T3PI8 = 3 * pi / 8
print("pi/8 =", mp.nstr(PI8, 20), " 3pi/8 =", mp.nstr(T3PI8, 20))


def quad(f, a, b, deg=7):
    try:
        return mp.quad(f, [a, b], method='gauss-legendre', maxdegree=deg)
    except Exception as e:
        print("GL fallback:", e)
        return mp.quad(f, [a, b], tol=mp.mpf('1e-30'))


def pi_def(f):
    return -(8 / pi) * quad(lambda t: f(t) * mp.sin(t) ** 2 * mp.cos(t), 0, pi)


def pi_pair(f):
    return (8 / pi) * quad(lambda s: (f(pi - s) - f(s)) * mp.sin(s) ** 2 * mp.cos(s), 0, pi / 2)


print("probe int sin^3 =", mp.nstr(quad(lambda t: mp.sin(t) ** 3, 0, pi), 20), " target 4/3 =", mp.nstr(mp.mpf(4) / 3, 20))

print("\n== A. exact identity checks ==")
tests = [
    ("1", lambda t: mp.mpf(1), mp.mpf(0)),
    ("1-cos", lambda t: 1 - mp.cos(t), mp.mpf(1)),
    ("2cos", lambda t: 2 * mp.cos(t), mp.mpf(-2)),
    ("(1-cos)^2", lambda t: (1 - mp.cos(t)) ** 2, mp.mpf(2)),
    ("theta^2/2", lambda t: t ** 2 / 2, mp.mpf(16) / 9),
]
for name, f, exact in tests:
    a = pi_def(f)
    b = pi_pair(f)
    print("%-12s def=%-24s pair=%-24s exact=%-22s |def-pair|=%.2e" %
          (name, mp.nstr(a, 18), mp.nstr(b, 18), mp.nstr(exact, 18), abs(a - b)))
    guard("A")


def makeF(beta, m, nmax):
    """M6 (C2ATTACK-18 §1.1): w_b = nu^{*m}, F = -d/dbeta log w_b."""
    I1 = mp.besseli(1, beta)
    r = [mp.mpf(0)] * (nmax + 2)
    for n in range(1, nmax + 2):
        r[n] = n * mp.besseli(n, beta) / I1
    A = [mp.mpf(0)] * (nmax + 1)
    B = [mp.mpf(0)] * (nmax + 1)
    for n in range(1, nmax + 1):
        p = r[n] ** (m - 1) if m > 1 else mp.mpf(1)
        A[n] = mp.mpf('0.5') * (r[n - 1] + r[n + 1]) * p * mp.mpf(n) ** (1 - m)
        B[n] = r[n] ** m * mp.mpf(n) ** (1 - m)

    def F(theta):
        st = mp.sin(theta)
        ct = mp.cos(theta)
        num = mp.mpf(0)
        den = mp.mpf(0)
        if abs(st) < mp.mpf('1e-45'):
            for n in range(1, nmax + 1):
                chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
                num += A[n] * chi
                den += B[n] * chi
        else:
            for n in range(1, nmax + 1):
                chi = mp.sin(n * theta) / st
                num += A[n] * chi
                den += B[n] * chi
        return m * (1 - num / den)

    return F


print("\n== B. M6 pipeline vs C2ATTACK-18 V2 f'(beta), b=2 (m=4) ==")
known = {1: "0.0491643501", 2: "0.2130044299", 3: "0.3391424402", 4: "0.3944040872"}
for beta in [1, 2, 3, 4]:
    F = makeF(mp.mpf(beta), 4, 240)
    pd = pi_def(F)
    pp = pi_pair(F)
    print("beta=%d  pi_def=%-16s pi_pair=%-16s known=%s  |diff_pair-known|=%.2e" %
          (beta, mp.nstr(pd, 12), mp.nstr(pp, 12), known[beta], abs(pp - mp.mpf(known[beta]))))
    guard("B")

print("\n== C. (P) acid test on M6, b=2 (m=4) ==")
print("(P): D(s)=psi(pi-s)-psi(s) <= 2cos(s) for s in [0,pi/2]; E = D-2cos(s) <= 0")
print("phi_4(th)=4(1-cos(th/4)); Kb(s)=2cos s - [phi(pi-s)-phi(s)]")
print("columns: beta | pi_def | pi_pair | D(0) | max_s E | argmax | max D_delta | min Kb | supdelta>pi/2 - infdelta<pi/2 | delta(pi)")

for beta_s, nmax in [("0.1", 200), ("1", 220), ("2.3", 240), ("10", 420)]:
    beta = mp.mpf(beta_s)
    F = makeF(beta, 4, nmax)
    pd = pi_def(F)
    pp = pi_pair(F)

    def phi(th):
        return 4 * (1 - mp.cos(th / 4))

    D0 = F(pi) - F(0)
    K = 120
    maxE = -mp.inf
    argE = mp.mpf(0)
    maxDd = -mp.inf
    minKb = mp.inf
    for k in range(1, K):
        s = (pi / 2) * mp.mpf(k) / K
        D = F(pi - s) - F(s)
        E = D - 2 * mp.cos(s)
        if E > maxE:
            maxE, argE = E, s
        dd = (F(pi - s) - phi(pi - s)) - (F(s) - phi(s))
        if dd > maxDd:
            maxDd = dd
        kb = 2 * mp.cos(s) - (phi(pi - s) - phi(s))
        if kb < minKb:
            minKb = kb
    # delta sandwich on [0,pi]
    Nd = 200
    sup_hi = -mp.inf
    inf_lo = mp.inf
    dpi = None
    for k in range(0, Nd + 1):
        th = pi * mp.mpf(k) / Nd
        d = F(th) - phi(th)
        if k == Nd:
            dpi = d
        if th > pi / 2 and d > sup_hi:
            sup_hi = d
        if th < pi / 2 and d < inf_lo:
            inf_lo = d
    print("beta=%-4s pi_def=%-14s pi_pair=%-14s D0=%-12s maxE=%-12s argmax=%-10s maxDd=%-11s minKb=%-11s sandwich=%-11s d(pi)=%s" % (
        beta_s, mp.nstr(pd, 10), mp.nstr(pp, 10), mp.nstr(D0, 10), mp.nstr(maxE, 10),
        mp.nstr(argE, 6), mp.nstr(maxDd, 6), mp.nstr(minKb, 6), mp.nstr(sup_hi - inf_lo, 6), mp.nstr(dpi, 10)))
    guard("C" + beta_s)

print("\n== D. phi_4 asymptotics: R(s) = [phi(pi-s)-phi(s)] / (2cos s) ==")
maxR = -mp.inf
argR = mp.mpf(0)
for k in range(0, 2001):
    s = (pi / 2) * mp.mpf(k) / 2000
    Dp = 4 * ((1 - mp.cos((pi - s) / 4)) - (1 - mp.cos(s / 4)))
    if s == pi / 2:
        continue
    R = Dp / (2 * mp.cos(s))
    if R > maxR:
        maxR, argR = R, s
print("max R =", mp.nstr(maxR, 15), " at s=", mp.nstr(argR, 8), "  2-sqrt(2) =", mp.nstr(2 - mp.sqrt(2), 15))
print("R(0) =", mp.nstr(4 * (1 - mp.cos(pi / 4)) / 2, 15), " R(pi/2)=", mp.nstr(mp.sin(pi / 8), 15))
print("Kb(pi/4) =", mp.nstr(2 * mp.cos(pi / 4) - 4 * (mp.cos(pi / 16) - mp.cos(3 * pi / 16)), 15))
print("Kb(0) =", mp.nstr(2 - 4 * (1 - mp.cos(pi / 4)), 15), "  2-phi_4(pi) =", mp.nstr(2 - (4 - 2 * mp.sqrt(2)), 15))

print("\n== E. m=1 sanity: F_1 = 1-cos ==")
F1 = makeF(mp.mpf('1.0'), 1, 120)
print("max|F1-(1-cos)| on grid =", mp.nstr(max(abs(F1(pi * mp.mpf(k) / 60) - (1 - mp.cos(pi * mp.mpf(k) / 60))) for k in range(1, 60)), 6))

print("\n== F. b=3 (m=9) beta=10 quick (P) check ==")
F9 = makeF(mp.mpf('10'), 9, 420)
maxE9 = -mp.inf
argE9 = mp.mpf(0)
for k in range(1, K):
    s = (pi / 2) * mp.mpf(k) / K
    D = F9(pi - s) - F9(s)
    E = D - 2 * mp.cos(s)
    if E > maxE9:
        maxE9, argE9 = E, s
print("m=9 beta=10: max E =", mp.nstr(maxE9, 10), " at s=", mp.nstr(argE9, 6), " pi_pair=", mp.nstr(pi_pair(F9), 10))

print("\nDONE in %.1f s" % (time.time() - t0))
