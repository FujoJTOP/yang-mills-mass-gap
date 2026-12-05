# c2attack29_probe.py -- C2ATTACK-29: probe for (N-Lap).
# Exact profile formula (no finite differences):
#   Z_beta(theta) \propto sum_n n * Ihat_n(beta)^m * sin(n theta),  Ihat_n = e^{-beta} I_n(beta)
#   psi(theta) = m/beta - m * [sum n Ihat^{m-1} dIhat sin] / [sum n Ihat^m sin]
#   dIhat_n/dbeta = Ihat_{n+1} - (1 - n/beta) Ihat_n
#   Delta(s) = psi(pi-s) - psi(s);  Delta_phi(s) = 2 m sin(pi/2m) sin((pi/2-s)/m)
import time
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()
PI = mp.pi
print("EST PEAK: 0.0000 GB (mpmath scalars)")


def guard(tag=""):
    if time.time() - t0 > 190:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def ihat_list(beta, nmax):
    e = mp.e ** (-beta)
    return [mp.besseli(n, beta) * e for n in range(nmax + 2)]


def psi(th, ih, m, beta, nmax):
    """psi(theta); theta=0 and theta=pi use the sin(n*theta) -> n*theta limit."""
    lim = None
    if th == 0:
        lim = mp.mpf(1)
    elif th == PI:
        lim = None
    s1 = mp.mpf(0)
    s2 = mp.mpf(0)
    for n in range(1, nmax + 1):
        c = ih[n] ** (m - 1)
        dip = ih[n + 1] - ih[n] * (1 - mp.mpf(n) / beta)
        if th == 0:
            w = mp.mpf(n) ** 2
        elif th == PI:
            w = mp.mpf(n) ** 2 * mp.mpf((-1) ** (n + 1))
        else:
            w = mp.mpf(n) * mp.sin(n * th)
        s1 += w * c * dip
        s2 += w * ih[n] ** m
    return m / beta - m * s1 / s2


def Dphi(s, m):
    return 2 * m * mp.sin(PI / (2 * m)) * mp.sin((PI / 2 - s) / m)


def phi_m(th, m):
    return m * (1 - mp.cos(th / m))


def nmax_for(beta):
    return int(3.0 * float(beta)) + 60


# ---- check 0: psi formula vs finite difference of log F --------------------
print("\n== (P0) psi formula vs -d/dbeta log F (finite difference) ==")
for m in (4, 9):
    for bs in ("6", "20"):
        beta = mp.mpf(bs)
        NM = nmax_for(beta)
        h = beta * mp.mpf('1e-8')
        ih0 = ihat_list(beta, NM)
        ihp = ihat_list(beta + h, NM)
        ihm = ihat_list(beta - h, NM)
        for ss in ("0.3", "1.2"):
            th = mp.mpf(ss)

            def Ffun(ih):
                return sum(mp.mpf(n) * ih[n] ** m * mp.sin(n * th) for n in range(1, NM + 1))

            fd = -(mp.log(Ffun(ihp)) - mp.log(Ffun(ihm))) / (2 * h) + m / beta
            ex = psi(th, ih0, m, beta, NM)
            print("   m=%2d beta=%-3s th=%-4s  exact=%-22s  fd=%-22s  diff=%s" % (
                m, bs, ss, mp.nstr(ex, 16), mp.nstr(fd, 16), mp.nstr(ex - fd, 6)))
        guard("P0")

# ---- check 1: reproduce library values -------------------------------------
print("\n== (P1) reproduce C2ATTACK-25 V3 / C2ATTACK-26 3.2 ==")
for m, bs in ((4, "1"), (4, "2.3"), (4, "10"), (4, "20"), (9, "20"), (16, "20")):
    beta = mp.mpf(bs)
    NM = nmax_for(beta)
    ih = ihat_list(beta, NM)
    d = psi(PI, ih, m, beta, NM) - psi(mp.mpf(0), ih, m, beta, NM)
    print("   m=%2d beta=%-4s Delta(0)=%s   (lib: 4: 1.062610@10, 1.119553@20)" % (
        m, bs, mp.nstr(d, 10)))
for m, bs in ((4, "6"), (4, "10"), (4, "22"), (9, "10"), (16, "10")):
    beta = mp.mpf(bs)
    NM = nmax_for(beta)
    ih = ihat_list(beta, NM)
    best = None
    args = None
    for j in range(1, 25):
        s = (PI / 2) * mp.mpf(j) / 25
        d = psi(PI - s, ih, m, beta, NM) - psi(s, ih, m, beta, NM)
        r = (2 * mp.cos(s) - d) / (2 * mp.cos(s))
        if best is None or r < best:
            best = r
            args = s
    print("   m=%2d beta=%-3s min_s K/(2cos s)=%s  at s=%s" % (m, bs, mp.nstr(best, 8), mp.nstr(args, 4)))
guard("P1")

# ---- check 2: eta(theta) = psi - phi_m ------------------------------------
print("\n== (P2) eta(theta,beta)=psi-phi_m  and beta*eta ==")
for m in (4, 9):
    for bs in ("6", "10", "20", "50", "100"):
        beta = mp.mpf(bs)
        NM = nmax_for(beta)
        ih = ihat_list(beta, NM)
        row = []
        for j in (1, 2, 4, 6, 8, 10, 12, 14, 16):
            th = PI * mp.mpf(j) / 16
            et = psi(th, ih, m, beta, NM) - phi_m(th, m)
            row.append((j, et, beta * et))
        print("   -- m=%d beta=%s --" % (m, bs))
        for j, et, be in row:
            print("      j/16 th=%-5s eta=%-14s beta*eta=%s" % (
                mp.nstr(PI * j / 16, 6), mp.nstr(et, 8), mp.nstr(be, 8)))
        guard("P2 m%d %s" % (m, bs))

print("\ndone %.1fs" % (time.time() - t0))
