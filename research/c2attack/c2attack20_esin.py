# C2ATTACK-20c: face model exact E[sin eps_1] under product constraint
#  s_n = int sin(eps) chi_n(U) nu(dU),  nu = e^{beta cos eps} dU (probability)
#  E[sin eps_1 | prod=V_theta] = sum_n nuhat_n^{m-1} n^{1-m} s_n chi_n / sum_n nuhat_n^m n^{1-m} chi_n
import time
import mpmath as mp

mp.mp.dps = 45
t0 = time.time()
PI = mp.pi
print("EST PEAK: 0.0000 GB")


def guard(tag=""):
    if time.time() - t0 > 190:
        print("TIME GUARD", tag)
        raise SystemExit(3)


def quad(f, a, b):
    return mp.quad(f, [a, b], method='gauss-legendre', maxdegree=8)


def Znu(beta):
    return (2 / PI) * quad(lambda t: mp.e ** (beta * mp.cos(t)) * mp.sin(t) ** 2, 0, PI)


def nuhat(beta, n):
    if n == 1:
        return mp.mpf(1)
    # int e^{beta cos} chi_n dmu, mu = (2/pi) sin^2
    return (2 / PI) * quad(lambda t: mp.e ** (beta * mp.cos(t)) * mp.sin(n * t) * mp.sin(t), 0, PI) / Znu(beta)


def snum(beta, n):
    # (2/pi) int sin(n t) e^{beta cos t} sin^2 t dt
    return (2 / PI) * quad(lambda t: mp.sin(n * t) * mp.e ** (beta * mp.cos(t)) * mp.sin(t) ** 2, 0, PI) / Znu(beta)


def E_sin(beta, m, theta, nmax):
    ch = lambda k: mp.sin(k * theta) / mp.sin(theta) if abs(mp.sin(theta)) > 1e-40 else (mp.mpf(k) if mp.cos(theta) > 0 else mp.mpf(((-1) ** (k + 1)) * k))
    N = mp.mpf(0)
    D = mp.mpf(0)
    for n in range(1, nmax + 1):
        nh = nuhat(beta, n)
        s = snum(beta, n)
        w = nh ** (m - 1) * mp.mpf(n) ** (1 - m)
        N += w * s * ch(n)
        D += nh ** m * mp.mpf(n) ** (1 - m) * ch(n)
        guard("n")
    return N / D


haar = 8 / (3 * PI)
print("Haar 8/(3pi) =", mp.nstr(haar, 18))
for beta_s, nmax in [("0.1", 60), ("1", 60), ("2.3", 60), ("5", 60), ("10", 60)]:
    beta = mp.mpf(beta_s)
    # check s_n vs 0.5*(rho_{n-1}+rho_{n+1})
    print("\nbeta=%s  n: s_n vs 0.5(rho_{n-1}+rho_{n+1})" % beta_s)
    for n in [1, 2, 3, 4]:
        s = snum(beta, n)
        r = 0.5 * (nuhat(beta, n - 1) + nuhat(beta, n + 1)) if n > 1 else 0.5 * (0 + nuhat(beta, 2))
        print("  n=%d  s=%-18s  half=%-18s  diff=%.2e" % (n, mp.nstr(s, 12), mp.nstr(r, 12), abs(s - r)))
    for theta in [mp.pi / 2, mp.mpf('2.5'), mp.pi]:
        val = E_sin(beta, 4, theta, nmax)
        print("  theta=%6.3f  E[sin eps1]=%-16s  excess over Haar=%-12s  (<target? %s)" %
              (theta, mp.nstr(val, 12), mp.nstr(val - haar, 8), val < mp.mpf('0.8835729338221293')))
        guard("E")

print("\ndone %.1fs" % (time.time() - t0))
