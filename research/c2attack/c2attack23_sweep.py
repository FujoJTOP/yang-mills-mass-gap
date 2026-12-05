# c2attack23_sweep.py -- beta-sweep of (P) margin for M6, m=4,9,16 (no failure allowed).
import time
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()
print("EST PEAK: 0.0005 GB")
pi = mp.pi


def coeffs(beta, m, nmax):
    I1 = mp.besseli(1, beta)
    r = [mp.mpf(0)] * (nmax + 2)
    for n in range(1, nmax + 2):
        r[n] = n * mp.besseli(n, beta) / I1
    A = [mp.mpf(0)] * (nmax + 1)
    B = [mp.mpf(0)] * (nmax + 1)
    for n in range(1, nmax + 1):
        p = r[n] ** (m - 1)
        A[n] = mp.mpf('0.5') * (r[n - 1] + r[n + 1]) * p * mp.mpf(n) ** (1 - m)
        B[n] = r[n] ** m * mp.mpf(n) ** (1 - m)
    return A, B


def make_F(A, B, m, nmax):
    def F(theta):
        c, s = mp.cos(theta), mp.sin(theta)
        chi = [mp.mpf(0)] * (nmax + 1)
        if abs(s) < mp.mpf('1e-45'):
            for n in range(1, nmax + 1):
                chi[n] = mp.mpf(n) if c >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
        else:
            chi[1] = mp.mpf(1)
            if nmax >= 2:
                chi[2] = 2 * c
            for n in range(2, nmax):
                chi[n + 1] = 2 * c * chi[n] - chi[n - 1]
        num = mp.mpf(0); den = mp.mpf(0)
        for n in range(1, nmax + 1):
            num += A[n] * chi[n]; den += B[n] * chi[n]
        return m * (1 - num / den)
    return F


BETAS = ["0.05", "0.2", "0.5", "1.5", "3", "5", "7", "15", "25", "30"]
print("=== beta sweep: min_s K/(2cos s), 41-point s-grid; INF = K(0)/2; FAIL if < 0 ===")
for m in (4, 9, 16):
    print("--- m=%d (b=%d) ---" % (m, int(m ** 0.5)))
    for beta_s in BETAS:
        beta = mp.mpf(beta_s)
        A, B = coeffs(beta, m, 130)
        F = make_F(A, B, m, 130)
        K0 = 2 - (F(pi) - F(mp.mpf(0)))
        mn = K0 / 2
        arg = mp.mpf(0)
        for k in range(1, 41):
            s = (pi / 2) * mp.mpf(k) / 41
            r = (2 * mp.cos(s) - (F(pi - s) - F(s))) / (2 * mp.cos(s))
            if r < mn:
                mn, arg = r, s
        print("  beta=%-4s  inf=%-12s  gridmin=%-12s at s=%-7s  %s" % (
            beta_s, mp.nstr(K0 / 2, 9), mp.nstr(mn, 9), mp.nstr(arg, 5),
            "OK" if mn > 0 else "*** FAIL ***"))
    if time.time() - t0 > 200:
        print("TIME GUARD"); raise SystemExit(3)
print("\ndone %.1fs" % (time.time() - t0))
