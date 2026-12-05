# C2ATTACK-38: required table of d/dm f(m,beta).  f = (E4-mu)/(3 mu^2) = (B-A)Z/(3A^2)
# f'(m) = f * [ -Cov(n^4-n^2,phi)/(E4-mu) + 2 Cov(n^2,phi)/mu ]   (exact)
import mpmath as mp
import time

mp.mp.dps = 50
T0 = time.time()


def guard(tmax=200.0):
    if time.time() - T0 > tmax:
        print("TIME GUARD"); raise SystemExit(3)


print("EST PEAK: < 400 MB")

betas = ["0.01", "0.03", "0.1", "0.3", "1", "2.3", "5", "10", "50", "100", "300", "1000"]
ms = [1 + mp.mpf(k) / 2 for k in range(0, 39)]   # 1 .. 20 step 0.5

print("beta     " + "".join("m=%-6s" % mp.nstr(m, 2) for m in [1, 2, 4, 8, 12, 16, 20]))
allneg = True
maxval = None
for bs in betas:
    guard()
    b = mp.mpf(bs)
    N = max(80, int(5.0 * float(b)) + 120)
    ne = N - 40
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    r = [v[n] / I0 for n in range(N + 1)]
    phi = [mp.mpf(0)] + [-mp.log(r[n]) for n in range(1, ne + 1)]

    row = {}
    for m in ms:
        Z = mp.mpf(1); A = mp.mpf(0); B = mp.mpf(0)
        PA = mp.mpf(0); PB = mp.mpf(0); PZ = mp.mpf(0)
        for n in range(1, ne + 1):
            x = r[n] ** m
            Z += 2 * x; A += 2 * n * n * x; B += 2 * n ** 4 * x
            PZ += 2 * x * phi[n]; PA += 2 * n * n * x * phi[n]; PB += 2 * n ** 4 * x * phi[n]
        mu = A / Z; E4 = B / Z; Ephi = PZ / Z
        c2 = PA / Z - mu * Ephi
        c42 = PB / Z - E4 * Ephi - c2
        f = (B - A) * Z / (3 * A * A)
        fp = f * (-c42 / (E4 - mu) + 2 * c2 / mu)
        row[m] = fp
        if fp >= 0:
            allneg = False
            print("   POSITIVE/NONNEG at beta=%s m=%s : %s" % (bs, mp.nstr(m, 4), mp.nstr(fp, 6)))
        maxval = fp if maxval is None else max(maxval, fp)
    show = [1, 2, 4, 8, 12, 16, 20]
    print("%-8s " % bs + "".join("%-8s" % mp.nstr(row[mp.mpf(s) if s > 1 else mp.mpf(1)], 5) for s in show))

print()
print("ALL f'(m) NEGATIVE:", allneg, "  max over grid =", mp.nstr(maxval, 6))
print("DONE %.1fs" % (time.time() - T0))
