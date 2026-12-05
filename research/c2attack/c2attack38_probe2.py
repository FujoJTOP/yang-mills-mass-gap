# C2ATTACK-38 probe 2: Q = (BZ-3A^2)/(AZ), f, convexity in m, large-m scan
import mpmath as mp
import time

mp.mp.dps = 60
T0 = time.time()


def guard(tmax=200.0):
    if time.time() - T0 > tmax:
        print("TIME GUARD"); raise SystemExit(3)


print("EST PEAK: < 200 MB")


def ratios(beta):
    b = mp.mpf(beta)
    N = max(60, int(4.0 * float(b)) + 80)
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    return [v[n] / I0 for n in range(N + 1)], N


def stats(beta, m):
    r, N = ratios(beta)
    phi = [mp.mpf(0)] + [-mp.log(r[n]) for n in range(1, N + 1)]
    w = [r[n] ** m for n in range(N + 1)]
    Z = mp.mpf(1); A = mp.mpf(0); B = mp.mpf(0)
    PA = mp.mpf(0); PB = mp.mpf(0); PZ = mp.mpf(0)
    for n in range(1, N + 1):
        x = w[n]
        Z += 2 * x; A += 2 * n * n * x; B += 2 * n ** 4 * x
        PZ += 2 * x * phi[n]; PA += 2 * n * n * x * phi[n]; PB += 2 * n ** 4 * x * phi[n]
    mu = A / Z; E4 = B / Z; Ephi = PZ / Z
    c2 = PA / Z - mu * Ephi
    c42 = PB / Z - E4 * Ephi - c2
    f = (B - A) * Z / (3 * A * A)
    Q = B / A - 3 * A / Z
    fp = None if E4 == mu else f * (-c42 / (E4 - mu) + 2 * c2 / mu)
    Qp = None
    return dict(Z=Z, A=A, B=B, mu=mu, E4=E4, f=f, fp=fp, Q=Q, c2=c2, c42=c42)


print("== [A] Q = (BZ-3A^2)/(AZ) along m: is it monotone? (Q(1)=1, (M)<=>Q<=1) ==")
for beta in ["0.1", "1", "10", "50"]:
    ms = [1, mp.mpf('1.5'), 2, 3, 5, 8, 12, 20, 35, 60, 100]
    qs = []
    for m in ms:
        guard()
        s = stats(beta, m)
        qs.append(s['Q'])
    inc = [i for i in range(len(qs) - 1) if qs[i + 1] > qs[i]]
    print("beta=%5s : Q = %s" % (beta, " ".join(mp.nstr(x, 6) for x in qs)))
    print("           #increases=%d -> %s" % (len(inc), "NOT MONOTONE" if inc else "monotone dec"))

print()
print("== [B] convexity of f in m: second differences on grid m=1..10 ==")
for beta in ["0.1", "1", "2.3", "10", "50"]:
    guard()
    ms = [mp.mpf(1) + mp.mpf(k) / 2 for k in range(0, 19)]
    fs = [stats(beta, m)['f'] for m in ms]
    d2 = [fs[i + 1] - 2 * fs[i] + fs[i - 1] for i in range(1, len(fs) - 1)]
    pos = sum(1 for x in d2 if x > 0)
    print("beta=%5s : f(1..10 by .5)=%s" % (beta, " ".join(mp.nstr(x, 5) for x in fs)))
    print("           #convex-samples=%d/%d  min second diff=%s" % (pos, len(d2), mp.nstr(min(d2), 4)))

print()
print("== [C] (C) covariance inequality: mu*c42 - 2(E4-mu)*c2  (want >= 0) ==")
for beta in ["0.03", "0.1", "1", "2.3", "10", "50", "200"]:
    row = []
    for m in [1, mp.mpf('1.5'), 2, 3, 5, 10]:
        guard()
        s = stats(beta, m)
        val = s['mu'] * s['c42'] - 2 * (s['E4'] - s['mu']) * s['c2']
        row.append(mp.nstr(val, 4))
    print("beta=%6s : %s" % (beta, " ".join(row)))

print()
print("== [D] large-m scan of f monotonicity (m up to 200) ==")
for beta in ["0.05", "0.5", "2.3", "20", "200"]:
    guard()
    ms = [1, 2, 4, 8, 16, 32, 64, 128, 200]
    fs = [stats(beta, m)['f'] for m in ms]
    inc = sum(1 for i in range(len(fs) - 1) if fs[i + 1] > fs[i])
    print("beta=%6s : f=%s  #incr=%d" % (beta, " ".join(mp.nstr(x, 6) for x in fs), inc))

print()
print("== [E] kappa4 - mu = 3 mu^2 (f-1) sign check, and mu values ==")
for beta in ["1", "10"]:
    for m in [1, 2, 3, 10]:
        guard()
        s = stats(beta, m)
        print("beta=%3s m=%3s : mu=%s  E4=%s  kappa4-mu=%s  f=%s"
              % (beta, mp.nstr(m, 3), mp.nstr(s['mu'], 8), mp.nstr(s['E4'], 8),
                 mp.nstr(3 * s['mu'] ** 2 * (s['f'] - 1), 6), mp.nstr(s['f'], 8)))

print("DONE %.1fs" % (time.time() - T0))
