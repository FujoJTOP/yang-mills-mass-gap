# C2ATTACK-35: explicit sufficient form -- (M) holds for all m >= m0(beta)
# rigorous bound: S_j = c1^m + T_j,  T_j <= c2^m C_j,  C_j = sum_{n>=2} n^{2j} (c3/c2)^{n-2}
# (uses only Turan: c_n <= c2 (c3/c2)^{n-2} for n>=2)
import mpmath as mp
import time

mp.mp.dps = 80
T0 = time.time()


def guard(tmax=200.0):
    if time.time() - T0 > tmax:
        print("TIME GUARD"); raise SystemExit(3)


print("EST PEAK: < 100 MB")


def ratios(beta):
    b = mp.mpf(beta)
    N = max(60, int(3.2 * float(b)) + 80)
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    return [v[n] / I0 for n in range(N + 1)], N


print("beta      c1        c2/c1^2    C0        C4        m0(rigorous)")
for beta in [mp.mpf('0.1'), mp.mpf('0.3'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(5),
             mp.mpf(10), mp.mpf(20), mp.mpf(50), mp.mpf(100)]:
    guard()
    r, N = ratios(beta)
    c1, c2, c3 = r[1], r[2], r[3]
    q = c3 / c2
    # C0 = sum_{n>=2} q^{n-2} = 1/(1-q);  C4 = sum_{n>=2} n^4 q^{n-2}
    C0 = 1 / (1 - q)
    C4 = mp.mpf(0)
    for k in range(0, 1200):
        term = (k + 2) ** 4 * q ** k
        C4 += term
        if term < mp.mpf(10) ** (-50):
            break
    rho = c2 / c1 ** 2
    # sufficient: (12+C4)/6 * rho^m * (1 + 2 c1^m + 2 c2^m C0) <= 1/2
    K = (12 + C4) / 6
    m0 = None
    for m in range(1, 4000):
        lhs = K * rho ** m * (1 + 2 * c1 ** m + 2 * c2 ** m * C0)
        if lhs <= mp.mpf(1) / 2:
            m0 = m
            break
    print("%-8s  %-9s %-10s %-9s %-10s %s"
          % (mp.nstr(beta, 5), mp.nstr(c1, 6), mp.nstr(rho, 6), mp.nstr(C0, 6),
             mp.nstr(C4, 6), m0))

print("DONE %.1fs" % (time.time() - T0))
