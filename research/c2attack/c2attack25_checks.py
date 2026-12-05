# c2attack25_checks.py -- SUPERSEDED by c2attack25_scan2.py.  The psi formula in this file carries an extra
# factor m (it computed m^2*[...] instead of m*[...]); the Delta(0)=0.0 rows and the Q-table lines below are
# therefore NOT to be used.  Kept only as an audit trail of the normalization fix (see C2ATTACK-25 §1.2/§1.3).
# ---------------------------------------------------------------------------------------------------------
# c2attack25_checks.py -- C2ATTACK-25 numerical layer (corrected psi formula).
#  Definitions (C2ATTACK-23 §1 / C2ATTACK-18 §1.1):
#    Z_m(theta) = sum_n fhat_n(beta)^m n^{1-m} chi_n(theta),  fhat_n = e^{-beta}(I_{n-1}-I_{n+1}) = e^{-beta}(2n/beta)I_n
#               = e^{-beta m}(2/beta)^m sum_n n I_n(beta)^m sin(n theta)/sin(theta)      [checked vs m=2 Bessel closed form]
#    psi(theta) = -d/dbeta log Z_m(theta) = m(1+1/beta) - m * P/D,
#        D = sum_n n I_n^m sin(n theta),  P = sum_n n I_n^{m-1} I_n' sin(n theta),  I_n'=(I_{n-1}+I_{n+1})/2
#    R_m(s) = Z_m(pi-s)/Z_m(s) = N_m/D_m,  N_m = sum_n (-1)^{n+1} n I_n^m sin(ns)
#    Q_m(s) = R_m(s) e^{2 beta cos s},   Delta_m(s) = -d/dbeta log R_m = psi(pi-s)-psi(s)
#  Checks: (1) reproduce C2ATTACK-23 §4.2 / C2ATTACK-21 §4.3 Delta(0) values;
#          (2) Delta_2(s) <= 2cos s (m=2 Bessel target) on a grid;
#          (3) Q_m monotone in REAL m in [1,12] on a (beta,s) grid;
#          (4) min Q_m for m=2,3,4,9,16 ((P) itself).
# AGENTS.md 7.1: EST PEAK printed; 7.5: time guard.
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
print("EST PEAK: 0.002 GB")
pi = mp.pi


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD %s at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def Ivec(beta, nmax):
    return [mp.besseli(n, beta) for n in range(0, nmax + 2)]


def DN(I, m, s, nmax):
    """D = sum n I_n^m sin(ns); N = sum (-1)^{n+1} n I_n^m sin(ns); P = sum n I_n^{m-1} I_n' sin(ns)."""
    D = mp.mpf(0); N = mp.mpf(0); P = mp.mpf(0)
    ms = mp.mpf(m)
    for n in range(1, nmax + 1):
        if I[n] <= mp.mpf(0):
            continue
        sn = mp.sin(n * s)
        if sn == 0:
            continue
        base = mp.e ** (ms * mp.log(I[n]))
        w = n * base * sn
        D += w
        N += w if (n % 2 == 1) else -w
        Ip = (I[n - 1] + I[n + 1]) / 2
        P += n * mp.e ** ((ms - 1) * mp.log(I[n])) * Ip * sn
    return D, N, P


def psi(I, m, s, nmax, beta):
    """theta=s in (0,pi). psi = m(1+1/beta) - m P/D."""
    D, N, P = DN(I, m, s, nmax)
    return m + mp.mpf(m) / beta - m * P / D


def psi_end(I, m, nmax, beta, theta):
    """theta=0 or pi : chi_n -> n or (-1)^{n+1} n."""
    D = mp.mpf(0); N = mp.mpf(0); P = mp.mpf(0)
    ms = mp.mpf(m)
    for n in range(1, nmax + 1):
        base = mp.e ** (ms * mp.log(I[n]))
        sg = 1 if (theta == 0 or n % 2 == 1) else -1
        D += n * base * n
        P += n * mp.e ** ((ms - 1) * mp.log(I[n])) * (I[n - 1] + I[n + 1]) / 2 * n
        N += n * base * n * sg
    return m + mp.mpf(m) / beta - m * P / D, N / D


print("=== (1) sanity: Delta(0)=psi(pi)-psi(0), m=4,9,16 ===")
print("    published (C2ATTACK-21 §4.3, C2ATTACK-23 §4.2):")
print("      m=4: 0.000125/0.098333/0.523806/1.062609/1.119553/1.10120/1.13737 (b=0.1,1,2.3,10,20,15,30)")
print("      m=9: 2.7e-12/1.77e-4/0.029097/0.427605/0.489324")
print("      m=16:~0/1.45e-8/3.00e-4/0.181587/0.251728")
for m_ in [4, 9, 16]:
    for beta_s in ["0.1", "1", "2.3", "10", "20"]:
        beta = mp.mpf(beta_s)
        nmax = 400 if beta <= 10 else 600
        I = Ivec(beta, nmax)
        p0, _ = psi_end(I, m_, nmax, beta, 0)
        pp, _ = psi_end(I, m_, nmax, beta, pi)
        print("  m=%-2d beta=%-4s Delta(0)=%s" % (m_, beta_s, mp.nstr(pp - p0, 10)))
    guard("sanity")

print("\n=== (1b) finite-difference check: Delta = -d/dbeta log R_m  (m=4,beta=1,s=0.5) ===")
for m_ in [2, 4, 9]:
    beta = mp.mpf(1)
    h = mp.mpf("1e-6")
    s = mp.mpf("0.5")
    nmax = 300
    I1 = Ivec(beta - h, nmax); I2 = Ivec(beta + h, nmax); I0_ = Ivec(beta, nmax)
    D1, N1, _ = DN(I1, m_, s, nmax); D2, N2, _ = DN(I2, m_, s, nmax)
    R1 = N1 / D1; R2 = N2 / D2
    fd = -(mp.log(R2) - mp.log(R1)) / (2 * h)
    an = psi(I0_, m_, pi - s, nmax, beta) - psi(I0_, m_, s, nmax, beta)
    print("  m=%-2d  -dlogR/dbeta(fd)=%s   psi(pi-s)-psi(s)=%s" % (m_, mp.nstr(fd, 12), mp.nstr(an, 12)))
guard("fd")

print("\n=== (2) Delta_2(s) <= 2cos s  (m=2 Bessel target) ===")
for beta_s in ["0.1", "1", "2.3", "10", "20", "30"]:
    beta = mp.mpf(beta_s)
    nmax = 400 if beta <= 10 else 700
    I = Ivec(beta, nmax)
    worst = mp.mpf(-99); arg = None
    for k in range(0, 13):
        s = pi / 2 * mp.mpf(k) / 12
        if s == 0:
            p0, _ = psi_end(I, 2, nmax, beta, 0)
            pp, _ = psi_end(I, 2, nmax, beta, pi)
            D = pp - p0
        elif s == pi / 2:
            D = mp.mpf(0)
        else:
            D = psi(I, 2, pi - s, nmax, beta) - psi(I, 2, s, nmax, beta)
        gap = 2 * mp.cos(s) - D
        if gap < worst or arg is None:
            pass
        if k == 0 or gap < worst:
            worst = gap; arg = s
    print("  beta=%-4s min_s[2cos s - Delta_2] = %s   at s=%s" % (beta_s, mp.nstr(worst, 8), mp.nstr(arg, 5)))
guard("m2")

print("\n=== (3) Q_m monotone in real m? grid (beta,s), m=1..12 step 0.5 ===")
def Qval(I, m, s, beta, nmax):
    D, N, _ = DN(I, m, s, nmax)
    return N / D * mp.e ** (2 * beta * mp.cos(s))

bad = 0; tot = 0; worstd = None
for beta_s in ["0.1", "1", "2.3", "10", "20"]:
    beta = mp.mpf(beta_s)
    nmax = 400 if beta <= 10 else 600
    I = Ivec(beta, nmax)
    for k in range(0, 7):
        s = pi / 2 * mp.mpf(k) / 6
        if s == 0:
            s = mp.mpf("1e-12")
        vals = [Qval(I, mp.mpf(m_) / 2, s, beta, nmax) for m_ in range(2, 25)]
        d = [vals[j + 1] - vals[j] for j in range(len(vals) - 1)]
        neg = [j for j in range(len(d)) if d[j] < 0]
        tot += 1
        if neg:
            bad += 1
            j = neg[0]
            msg = "  beta=%-4s s=%-6s FIRST DECREASE at m=%.1f->%.1f (Q=%s -> %s)" % (
                beta_s, mp.nstr(s, 5), 1.0 + j / 2, 1.5 + j / 2, mp.nstr(vals[j], 8), mp.nstr(vals[j + 1], 8))
            print(msg)
            if worstd is None:
                worstd = (beta_s, mp.nstr(s, 5), 1.0 + j / 2)
        else:
            print("  beta=%-4s s=%-6s monotone increasing, Q: %s ... %s" % (
                beta_s, mp.nstr(s, 5), mp.nstr(vals[0], 6), mp.nstr(vals[-1], 6)))
print("  SUMMARY: %d/%d grid points have a non-monotone step" % (bad, tot))
guard("mono")

print("\n=== (4) min over grid of Q_m for m=2,3,4,9,16 ((P) itself) ===")
for m_ in [2, 3, 4, 9, 16]:
    worst = None
    for beta_s in ["0.1", "1", "2.3", "10", "20", "30"]:
        beta = mp.mpf(beta_s)
        nmax = 400 if beta <= 10 else 700
        I = Ivec(beta, nmax)
        for k in range(0, 13):
            s = pi / 2 * mp.mpf(k) / 12
            if s == 0:
                # limit: Q = R e^{2 beta}; R = N/D with chi_n -> n or (-1)^{n+1}n
                D = mp.mpf(0); N = mp.mpf(0)
                for n in range(1, nmax + 1):
                    base = mp.e ** (mp.mpf(m_) * mp.log(I[n]))
                    sg = 1 if n % 2 == 1 else -1
                    D += n * base * n; N += n * base * n * sg
                Q = N / D * mp.e ** (2 * beta)
            else:
                Q = Qval(I, m_, s, beta, nmax)
            if worst is None or Q < worst[0]:
                worst = (Q, beta_s, s)
    print("  m=%-2d  min Q = %s  at beta=%s, s=%s   %s" % (
        m_, mp.nstr(worst[0], 10), worst[1], mp.nstr(worst[2], 5), "OK(>=1)" if worst[0] >= 1 else "*** <1 ***"))
    guard("Qmin")

print("\ndone %.1fs" % (time.time() - t0))
