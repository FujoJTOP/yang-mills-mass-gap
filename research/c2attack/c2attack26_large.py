# c2attack26_large.py -- C2ATTACK-26: quantitative "large-beta" profile.
#  Delta(s,beta) = psi(pi-s)-psi(s), Delta_phi(s) = 2 m sin(pi/2m) sin((pi/2-s)/m),
#  K_b(s) = 2 cos s - Delta_phi(s)   (rate-level margin),
#  Lambda(beta) := sup_{s in (0,pi/2]} (Delta-Delta_phi)/(2 cos s)   (normalised excess),
#  Lambda_cb(beta) := sup_t (Delta-Delta_phi)/K_b  at s = pi/2 - t      (corner only).
# Also: m-monotonicity of Delta; small-beta criterion margin at beta_1.
import time
import mpmath as mp

mp.mp.dps = 45
t0 = time.time()
print("EST PEAK: 0.0000 GB (mpmath scalars)")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 190:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def ive_list(beta, nmax):
    e = mp.e ** (-beta)
    return [mp.besseli(n, beta) * e for n in range(nmax + 1)]


def avec(ive, m, nmax):
    return [mp.mpf(0)] + [mp.mpf(n) * ive[n] ** m for n in range(1, nmax + 1)]


def Psum(a, theta, nmax):
    tot = mp.mpf(0)
    for n in range(1, nmax + 1):
        tot += a[n] * mp.sin(n * theta)
    return tot


def Dfun(a, theta, nmax):
    if theta == 0:
        return sum(mp.mpf(n) * a[n] for n in range(1, nmax + 1))
    if theta == PI:
        return sum(mp.mpf(n) * a[n] * ((-1) ** (n + 1)) for n in range(1, nmax + 1))
    return Psum(a, theta, nmax) / mp.sin(theta)


def Dphi(s, m):
    return 2 * m * mp.sin(PI / (2 * m)) * mp.sin((PI / 2 - s) / m)


def Kb(s, m):
    return 2 * mp.cos(s) - Dphi(s, m)


def nmax_for(beta):
    return int(3.2 * float(beta)) + 60


def make_ctx(beta, m):
    NM = nmax_for(beta)
    h = beta * mp.mpf('1e-7') if beta > mp.mpf('1e-2') else mp.mpf('1e-11')
    ive0 = ive_list(beta, NM)
    ivep = ive_list(beta + h, NM)
    ivem = ive_list(beta - h, NM)
    a0 = avec(ive0, m, NM)
    ap = avec(ivep, m, NM)
    am = avec(ivem, m, NM)
    return NM, h, a0, ap, am


def Delta_at(NM, h, a0, ap, am, s):
    """Delta(s) = psi(pi-s)-psi(s) = -d/dbeta log[D(pi-s)/D(s)] (central difference)."""
    def dlog(th):
        d0 = Dfun(a0, th, NM)
        dp = Dfun(ap, th, NM)
        dm = Dfun(am, th, NM)
        return (dp - dm) / d0 / (2 * h)
    return -dlog(PI - s) + dlog(s)


print("\n== (L1) normalised excess Lambda(beta) = sup_s (Delta-Delta_phi)/(2cos s) ==")
print("   (sufficient for (FL):  Lambda(beta) <= min_s K_b(s)/(2cos s) = 1 - Delta_phi(0)/2)")
BETAS = ["2", "2.7", "3.5", "4.5", "6", "8", "10", "13", "17", "22", "30", "40", "55", "75", "100"]
for m in (4, 9, 16):
    kap = 1 - Dphi(0, m) / 2
    print("  -- m=%d   Delta_phi(0)=%s   kappa=1-Dphi(0)/2=%s --" % (
        m, mp.nstr(Dphi(0, m), 10), mp.nstr(kap, 10)))
    print("   beta     Lambda(beta)     argmax s   Lambda_corner   e(0)          min_s K/(2cos s)")
    for bs in BETAS:
        beta = mp.mpf(bs)
        NM, h, a0, ap, am = make_ctx(beta, m)
        Lmax = None
        argL = 0
        minrel = None
        for j in range(1, 21):
            s = (PI / 2) * mp.mpf(j) / 21
            D = Delta_at(NM, h, a0, ap, am, s)
            L = (D - Dphi(s, m)) / (2 * mp.cos(s))
            if Lmax is None or L > Lmax[0]:
                Lmax = (L, s)
            r = (2 * mp.cos(s) - D) / (2 * mp.cos(s))
            if minrel is None or r < minrel:
                minrel = r
        Lc = None
        for ts in ["0.4", "0.2", "0.1", "0.05"]:
            s = PI / 2 - mp.mpf(ts)
            D = Delta_at(NM, h, a0, ap, am, s)
            Lc_v = (D - Dphi(s, m)) / Kb(s, m)
            if Lc is None or Lc_v > Lc:
                Lc = Lc_v
        e0 = Delta_at(NM, h, a0, ap, am, mp.mpf(0)) - Dphi(0, m)
        print("   %-7s  %-15s  %-10s  %-14s  %-13s  %s" % (
            bs, mp.nstr(Lmax[0], 6), mp.nstr(Lmax[1], 4), mp.nstr(Lc, 6),
            mp.nstr(e0, 6), mp.nstr(minrel, 6)))
        guard("m%d %s" % (m, bs))

print("\n== (L2) m-monotonicity of Delta at fixed (beta,s); Delta_1 = 2 cos s ==")
for bs in ["3", "10", "30"]:
    beta = mp.mpf(bs)
    NM = nmax_for(beta)
    h = beta * mp.mpf('1e-7')
    ive0 = ive_list(beta, NM)
    ivep = ive_list(beta + h, NM)
    ivem = ive_list(beta - h, NM)
    for ss in ["0.5", "1.2"]:
        s = mp.mpf(ss)
        row = []
        for m in range(1, 11):
            a0 = avec(ive0, m, NM)
            ap = avec(ivep, m, NM)
            am = avec(ivem, m, NM)
            row.append(Delta_at(NM, h, a0, ap, am, s))
        print("   beta=%-3s s=%-4s  Delta_m(m=1..10): %s" % (
            bs, ss, " ".join(mp.nstr(x, 7) for x in row)))
        print("        2cos s = %-10s  monotone decreasing? %s" % (
            mp.nstr(2 * mp.cos(s), 8),
            all(row[i] >= row[i + 1] - mp.mpf('1e-12') for i in range(len(row) - 1))))
        guard("monoM")

print("\n== (L3) small-beta criterion: margins at beta_1 ==")
for m, b1 in ((2, "1.15"), (3, "1.95"), (4, "2.70"), (9, "5.85"), (16, "10.05")):
    beta = mp.mpf(b1)
    NM = nmax_for(beta)
    ive = ive_list(beta, NM)
    S = mp.mpf(0)
    Se = mp.mpf(0)
    for n in range(2, NM + 1):
        rho = mp.mpf(n) * (ive[n] / ive[1]) ** m
        S += mp.mpf(n) * rho
        if n % 2 == 0:
            Se += mp.mpf(n) * rho
    lhs = 2 * Se
    rhs = (1 - S) * (1 - mp.e ** (-2 * beta))
    print("   m=%-2d beta_1=%-6s S=%-12s S_e=%-12s lhs=%-12s rhs=%-12s margin(rhs-lhs)=%s" % (
        m, b1, mp.nstr(S, 8), mp.nstr(Se, 8), mp.nstr(lhs, 8), mp.nstr(rhs, 8), mp.nstr(rhs - lhs, 8)))
    guard("b1")

print("\ndone %.1fs" % (time.time() - t0))
