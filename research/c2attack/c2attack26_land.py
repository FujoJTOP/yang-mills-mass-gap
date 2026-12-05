# c2attack26_land.py -- C2ATTACK-26: (FL) landscape, M6 block measure.
#
# m = b^2 fine plaquettes in a block; nu(dU) ~ e^{-beta(1-cos eps)}dU;
#   w_b(V_theta) ~ sum_{n>=1} n I_n(beta)^m chi_n(theta),  chi_n(theta)=sin(n theta)/sin theta.
# Since  sum_n a_n chi_n(theta) = P(theta)/sin(theta)  with  P(theta)=sum_n a_n sin(n theta),
#   R(s,beta) := w_b(pi-s)/w_b(s) = P(pi-s)/P(s),      a_n = n I_n(beta)^m.
#   psi(theta) = -d/dbeta log w_b(theta) = E_{M_theta}[A],   Delta(s) = psi(pi-s)-psi(s).
#   (FL):  Delta(s,beta) <= 2 cos s  for all s in [0,pi/2]
#          <=>  R >= e^{-2 beta cos s}   <=>   Q := R e^{2 beta cos s} >= 1.
#   Delta_phi(s) := 2 m sin(pi/2m) sin((pi/2-s)/m)   (beta=infinity rate)
#   K_b(s) := 2 cos s - Delta_phi(s)                 (rate-level margin, [T])
import time
import mpmath as mp

mp.mp.dps = 55
t0 = time.time()
print("EST PEAK: 0.0000 GB (mpmath scalars)")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def ive_list(beta, nmax):
    e = mp.e ** (-beta)
    return [mp.besseli(n, beta) * e for n in range(nmax + 1)]


def avec(ive, m, nmax):
    return [mp.mpf(0)] + [mp.mpf(n) * ive[n] ** m for n in range(1, nmax + 1)]


def Psum(a, theta, nmax):
    """sum_{n>=1} a_n sin(n theta);  for theta=0 or pi use the derivative limits."""
    if theta == 0:
        return mp.mpf(0)
    tot = mp.mpf(0)
    for n in range(1, nmax + 1):
        tot += a[n] * mp.sin(n * theta)
    return tot


def Pderiv(a, theta, nmax):
    """d/dtheta P = sum n a_n cos(n theta)"""
    tot = mp.mpf(0)
    for n in range(1, nmax + 1):
        tot += mp.mpf(n) * a[n] * mp.cos(n * theta)
    return tot


def Dfun(a, theta, nmax):
    """D(theta) = w_b ~ P(theta)/sin theta, with the theta=0,pi limits."""
    if theta == 0:
        return sum(mp.mpf(n) * a[n] for n in range(1, nmax + 1))
    if theta == PI:
        s = mp.mpf(0)
        for n in range(1, nmax + 1):
            s += mp.mpf(n) * a[n] * ((-1) ** (n + 1))
        return s
    return Psum(a, theta, nmax) / mp.sin(theta)


def logD(ive, m, theta, nmax):
    return mp.log(Dfun(avec(ive, m, nmax), theta, nmax))


def psi_of(ive_p, ive_m, m, theta, nmax, h):
    """-d/dbeta log w_b  by a relative finite difference (h = beta*1e-7 or 1e-9)."""
    lp = logD(ive_p, m, theta, nmax)
    lm = logD(ive_m, m, theta, nmax)
    return -(lp - lm) / h


BETAS = ["0.05", "0.15", "0.3", "0.5", "0.8", "1.2", "1.8", "2.5", "3.2", "4",
         "5", "6.5", "8", "10", "13", "17", "22", "30", "40", "55"]

print("\n== (1) Q = R e^{2 beta cos s} and K/(2cos s) on the grid ==")
print("   m  beta     min_s Q       argmin   min K/(2cos s)  argmin  sup_s Delta  Dphi(0)  R<=1?")
worst = {}
for m in (2, 4, 9, 16):
    wq = None
    for bs in BETAS:
        beta = mp.mpf(bs)
        NM = int(3.4 * float(beta)) + 70
        h = beta * mp.mpf('1e-7') if beta > mp.mpf('1e-3') else mp.mpf('1e-11')
        ive0 = ive_list(beta, NM)
        ivep = ive_list(beta + h, NM)
        ivem = ive_list(beta - h, NM)
        a0 = avec(ive0, m, NM)
        best = None
        bestrel = None
        supD = mp.mpf(-1e9)
        argD = 0
        rle1 = True
        NS = 40
        for j in range(NS + 1):
            s = (PI / 2) * mp.mpf(j) / NS
            cs = mp.cos(s)
            if j == 0:
                R = sum(mp.mpf(n) * a0[n] * ((-1) ** (n + 1)) for n in range(1, NM + 1)) / Dfun(a0, 0, NM)
            else:
                R = Psum(a0, PI - s, NM) / Psum(a0, s, NM)
            Q = R * mp.e ** (2 * beta * cs)
            Ds = psi_of(ivep, ivem, m, s, NM, h)
            Dp = psi_of(ivep, ivem, m, PI - s, NM, h)
            Delta = Dp - Ds
            rel = (2 * cs - Delta) / (2 * cs) if cs > 0 else mp.mpf(1)
            if best is None or Q < best[0]:
                best = (Q, s)
            if bestrel is None or rel < bestrel[0]:
                bestrel = (rel, s)
            if Delta > supD:
                supD, argD = Delta, s
            if R > 1 + mp.mpf('1e-20'):
                rle1 = False
        Dphi0 = 2 * m * mp.sin(PI / (2 * m))
        print("  %2d  %-6s %-14s %-8s %-15s %-7s %-12s %-8s %s" % (
            m, bs, mp.nstr(best[0], 10), mp.nstr(best[1], 4), mp.nstr(bestrel[0], 10),
            mp.nstr(bestrel[1], 4), mp.nstr(supD, 9), mp.nstr(Dphi0, 7), "yes" if rle1 else "NO"))
        if wq is None or best[0] < wq[0]:
            wq = (best[0], bs, best[1])
        guard("m%d b%s" % (m, bs))
    worst[m] = wq
    print("  => m=%d: overall min Q = %s  at beta=%s, s=%s" % (m, mp.nstr(wq[0], 10), wq[1], mp.nstr(wq[2], 4)))

print("\n== (2) small-beta criterion  2 S_e <= (1-S)(1-e^{-2 beta}) ==")
for m in (2, 3, 4, 9, 16):
    last = mp.mpf(0)
    firstfail = None
    for j in range(1, 261):
        beta = mp.mpf(j) * mp.mpf('0.05')
        NM = int(3.4 * float(beta)) + 80
        ive = ive_list(beta, NM)
        h1 = ive[1]
        S = mp.mpf(0)
        Se = mp.mpf(0)
        for n in range(2, NM + 1):
            rho = mp.mpf(n) * (ive[n] / h1) ** m
            S += mp.mpf(n) * rho
            if n % 2 == 0:
                Se += mp.mpf(n) * rho
        ok = (S < 1) and (2 * Se <= (1 - S) * (1 - mp.e ** (-2 * beta)))
        if ok:
            last = beta
        elif firstfail is None:
            firstfail = beta
        if j % 25 == 0:
            print("   m=%-2d beta=%-6s S=%-13s S_e=%-13s 2Se=%-13s rhs=%-13s %s" % (
                m, mp.nstr(beta, 5), mp.nstr(S, 8), mp.nstr(Se, 8),
                mp.nstr(2 * Se, 8), mp.nstr((1 - S) * (1 - mp.e ** (-2 * beta)), 8), "OK" if ok else "FAIL"))
        guard("crit%d" % m)
    print("   m=%-2d  last OK beta = %-8s   first FAIL beta = %s" % (m, mp.nstr(last, 6), mp.nstr(firstfail, 6)))

print("\ndone %.1fs" % (time.time() - t0))
