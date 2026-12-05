# C2ATTACK-35: final table + extreme beta checks
import mpmath as mp
import time
import math

mp.mp.dps = 100
T0 = time.time()


def guard(tmax=200.0):
    if time.time() - T0 > tmax:
        print("TIME GUARD"); raise SystemExit(3)


print("EST PEAK: < 200 MB")


def ratios(beta):
    b = mp.mpf(beta)
    N = max(50, int(3.2 * float(b)) + 80)
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    return [v[n] / I0 for n in range(N + 1)], N


def ftilde(beta, m, rN):
    r, N = rN
    S0 = mp.mpf(0); S2 = mp.mpf(0); S4 = mp.mpf(0)
    for n in range(1, N + 1):
        x = r[n] ** m
        S0 += x; S2 += n * n * x; S4 += n ** 4 * x
    D = 6 * S2 ** 2 - (S4 - S2) * (1 + 2 * S0)
    return D, D / (6 * S2 ** 2), S0, S2, S4


Ms = [1, 2, 3, 4, 9, 16, 20]
Bs = [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50), mp.mpf(100)]
print("=== REQUIRED TABLE: Delta = 6S2^2-(S4-S2)(1+2S0) ===")
print("m\\beta | " + " | ".join(mp.nstr(b, 5) for b in Bs))
resD = {}
resR = {}
for m in Ms:
    row = []
    rowr = []
    for beta in Bs:
        guard()
        rN = ratios(beta)
        D, rel, S0, S2, S4 = ftilde(beta, m, rN)
        resD[(m, str(beta))] = D
        resR[(m, str(beta))] = rel
        row.append(mp.nstr(D, 10))
        rowr.append(mp.nstr(rel, 8))
    print("m=%2d | %s" % (m, " | ".join(row)))
print("=== relative (Delta/6S2^2) ===")
for m in Ms:
    print("m=%2d | %s" % (m, " | ".join(mp.nstr(resR[(m, str(b))], 8) for b in Bs)))

# min points
flatD = min(((abs(D), m, str(b)) for (m, b), D in resD.items() if m >= 2))
flatR = min(((rel, m, str(b)) for (m, b), rel in resR.items() if m >= 2))
print("min |Delta| in table (m>=2): %s at m=%d beta=%s" % (mp.nstr(flatD[0], 8), flatD[1], flatD[2]))
print("min rel   in table (m>=2): %s at m=%d beta=%s" % (mp.nstr(flatR[0], 8), flatR[1], flatR[2]))

print("=== extreme beta: monotonicity in m and values ===")
for beta in [mp.mpf('0.01'), mp.mpf('0.03'), mp.mpf(300), mp.mpf(1000)]:
    rN = ratios(beta)
    fs = []
    ms = [mp.mpf(1) + mp.mpf(k) / 10 for k in range(0, 31)]
    for m in ms:
        guard(); fs.append(ftilde(beta, m, rN)[1])
    inc = sum(1 for i in range(len(fs) - 1) if fs[i + 1] > fs[i] + mp.mpf(10) ** (-40))
    print("beta=%7s #inc=%d/%d ; f(1)=%s f(1.5)=%s f(2)=%s f(3)=%s f(4)=%s"
          % (mp.nstr(beta, 5), inc, len(fs) - 1, mp.nstr(fs[0], 8), mp.nstr(fs[5], 8),
             mp.nstr(fs[10], 8), mp.nstr(fs[20], 8), mp.nstr(fs[30], 8)))

print("=== endpoint D_m = (log P_m)''(u->+1) cross-check vs C2ATTACK-31 table ===")
for m in [2, 3, 4, 9, 16]:
    row = []
    for beta in [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50)]:
        guard()
        rN = ratios(beta)
        D, rel, S0, S2, S4 = ftilde(beta, m, rN)
        Lpp = -2 * D / (3 * (1 + 2 * S0) ** 2)
        row.append(mp.nstr(Lpp, 8))
    print("m=%2d | %s" % (m, " | ".join(row)))

print("DONE %.1fs" % (time.time() - T0))
