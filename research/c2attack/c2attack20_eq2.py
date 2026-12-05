# C2ATTACK-20d: face model exact E[q_1^2] under product constraint
#  r_n = int cos^2(eps) chi_n(U) nu(dU),  nu = e^{beta cos eps} dU / Z
#  E[q1^2 | prod=V_theta] = sum_n nuhat_n^{m-1} n^{1-m} r_n chi_n / sum_n nuhat_n^m n^{1-m} chi_n
#  If E[q1^2] >= 1/4 then  E[sin eps1] <= sqrt(1-E[q1^2]) <= sqrt(3)/2 = 0.866025 < 9pi/32.
import time
import mpmath as mp

mp.mp.dps = 45
t0 = time.time()
PI = mp.pi
print("EST PEAK: 0.0000 GB")


def guard(tag=""):
    if time.time() - t0 > 180:
        print("TIME GUARD", tag)
        raise SystemExit(3)


def quad(f, a, b):
    return mp.quad(f, [a, b], method='gauss-legendre', maxdegree=8)


def Znu(beta):
    return (2 / PI) * quad(lambda t: mp.e ** (beta * mp.cos(t)) * mp.sin(t) ** 2, 0, PI)


def nuhat(beta, n):
    if n == 1:
        return mp.mpf(1)
    return (2 / PI) * quad(lambda t: mp.e ** (beta * mp.cos(t)) * mp.sin(n * t) * mp.sin(t), 0, PI) / Znu(beta)


def rn(beta, n):
    # int cos^2(eps) chi_n nu(dU)
    return (2 / PI) * quad(lambda t: mp.cos(t) ** 2 * mp.e ** (beta * mp.cos(t)) * mp.sin(n * t) * mp.sin(t), 0, PI) / Znu(beta)


def E_q2(beta, m, theta, nmax):
    st = mp.sin(theta)
    def ch(k):
        if abs(st) > 1e-40:
            return mp.sin(k * theta) / st
        return mp.mpf(k) if mp.cos(theta) > 0 else mp.mpf(((-1) ** (k + 1)) * k)
    N = mp.mpf(0)
    D = mp.mpf(0)
    for n in range(1, nmax + 1):
        nh = nuhat(beta, n)
        w = nh ** (m - 1) * mp.mpf(n) ** (1 - m)
        N += w * rn(beta, n) * ch(n)
        D += nh ** m * mp.mpf(n) ** (1 - m) * ch(n)
        guard("n")
    return N / D


print("Haar E[q^2]=1/4 = 0.25 ; sqrt(1-1/4)=0.8660254038 < 9pi/32=0.8835729")
for beta_s, nmax in [("0.1", 60), ("1", 60), ("2.3", 60), ("5", 60), ("10", 60), ("20", 70)]:
    beta = mp.mpf(beta_s)
    for theta in [mp.pi / 2, mp.mpf('2.5'), mp.pi]:
        val = E_q2(beta, 4, theta, nmax)
        print("beta=%-4s theta=%6.3f  E[q1^2]=%-18s  >=1/4? %s   sqrt(1-Eq2)=%-14s  <target? %s" %
              (beta_s, theta, mp.nstr(val, 14), val >= mp.mpf('0.25'), mp.nstr(mp.sqrt(1 - val), 10),
               mp.sqrt(1 - val) < mp.mpf('0.8835729338221293')))
        guard("E")
print("\ndone %.1fs" % (time.time() - t0))
