# C2ATTACK-35 final numerics: correct f(m) normalization, monotonicity in m, sharpness, family table
import mpmath as mp
import time

mp.mp.dps = 90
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


def sums(beta, m, rN=None):
    if rN is None:
        r, N = ratios(beta)
    else:
        r, N = rN
    S0 = mp.mpf(0); S2 = mp.mpf(0); S4 = mp.mpf(0)
    for n in range(1, N + 1):
        x = r[n] ** m
        S0 += x; S2 += n * n * x; S4 += n ** 4 * x
    return S0, S2, S4


def ftilde(beta, m, rN=None):
    S0, S2, S4 = sums(beta, m, rN)
    return (S4 - S2) * (1 + 2 * S0) / (6 * S2 ** 2)


print("== [1] f~(1,beta)=1 identity check ==")
for beta in [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50), mp.mpf(100)]:
    print("beta=%7s  f~(1)-1 = %s" % (mp.nstr(beta, 5), mp.nstr(ftilde(beta, 1) - 1, 5)))

print("== [2] f~(m) monotone decreasing in real m (correct normalization) ==")
ms = [mp.mpf(1) + mp.mpf(k) / 20 for k in range(0, 41)]  # 1 .. 3
ms2 = [1, 2, 3, 4, 6, 9, 16, 20, 36]
bad = 0
for beta in [mp.mpf('0.1'), mp.mpf('0.3'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(5), mp.mpf(10),
             mp.mpf(20), mp.mpf(50), mp.mpf(100), mp.mpf(200)]:
    rN = ratios(beta)
    fs = []
    for m in ms:
        guard(); fs.append(ftilde(beta, m, rN))
    inc = sum(1 for i in range(len(fs) - 1) if fs[i + 1] > fs[i] + mp.mpf(10) ** (-40))
    bad += inc
    fgrid = [ftilde(beta, m, rN) for m in ms2]
    print("beta=%7s  [1,3] #increases=%d/%d ; f~(2)=%s f~(3)=%s f~(4)=%s f~(9)=%s f~(20)=%s f~(36)=%s"
          % (mp.nstr(beta, 5), inc, len(fs) - 1,
             mp.nstr(fgrid[1], 8), mp.nstr(fgrid[2], 8), mp.nstr(fgrid[3], 8),
             mp.nstr(fgrid[5], 8), mp.nstr(fgrid[7], 8), mp.nstr(fgrid[8], 8)))
print("total increases (should be 0):", bad)

print("== [3] sharpness as beta->inf : 1 - f~(m,beta) times beta ==")
for m in [2, 3, 4, 9, 16, 20]:
    row = []
    for beta in [mp.mpf(50), mp.mpf(100), mp.mpf(200), mp.mpf(400)]:
        guard()
        f = ftilde(beta, m)
        row.append((beta, 1 - f, (1 - f) * beta))
    print("m=%2d : " % m + "  ".join("b=%s: 1-f=%s, b(1-f)=%s"
                                     % (mp.nstr(b, 4), mp.nstr(d, 6), mp.nstr(c, 6)) for b, d, c in row))

print("== [4] family test: defect = 3A^2-(B-A)Z (>=0 <=> (M)), full sums over Z ==")


def defect_generic(ws):
    Z = ws[0]; A = mp.mpf(0); B = mp.mpf(0)
    for n, w in ws.items():
        if n == 0:
            continue
        Z += 2 * w; A += 2 * n * n * w; B += 2 * n ** 4 * w
    return 3 * A * A - (B - A) * Z


print("-- geometric q^{|n|} (decreasing, log-concave) : expect NEGATIVE defect = violation --")
for q in [mp.mpf('0.5'), mp.mpf('0.9'), mp.mpf('0.99')]:
    ws = {n: q ** n for n in range(0, 4000)}
    print("q=%s  defect = %s" % (mp.nstr(q, 5), mp.nstr(defect_generic(ws), 8)))
print("-- Bessel r_n^m (our case; m=1 defect must be 0) --")
rN10 = ratios(10)
for m in [1, 2, 3]:
    ws = {n: rN10[0][n] ** m for n in range(0, rN10[1] + 1)}
    print("m=%d defect = %s" % (m, mp.nstr(defect_generic(ws), 8)))

print("== [5] u-monotonicity broad grid: h(u)=(logP_m)''(u) increasing? ==")


def hu(beta, m, u, rN=None):
    if rN is None:
        r, N = ratios(beta)
    else:
        r, N = rN
    w = [r[n] ** m for n in range(N + 1)]
    f = mp.mpf(1); fp = mp.mpf(0); fpp = mp.mpf(0)
    Tm2, Tm1 = mp.mpf(1), u
    Um2, Um1 = mp.mpf(1), 2 * u
    for n in range(1, N + 1):
        if n == 1:
            Tn = u
            Tnp = mp.mpf(1)
        else:
            Tn = 2 * u * Tm1 - Tm2
            Tnp = n * Um1
            Um2, Um1 = Um1, 2 * u * Um1 - Um2
            Tm2, Tm1 = Tm1, Tn
        Tnpp = (n * n * Tn - u * Tnp) / (u * u - 1)
        f += 2 * w[n] * Tn
        fp += 2 * w[n] * Tnp
        fpp += 2 * w[n] * Tnpp
    Lp = fp / f
    return fpp / f - Lp * Lp


fails = 0; tot = 0
for m in [2, 3, 4, 9, 16, 20, 36]:
    for beta in [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50)]:
        guard()
        rN = ratios(beta)
        us = [mp.mpf(-0.95) + mp.mpf(1.9) * i / 15 for i in range(16)]
        vals = [hu(beta, m, u, rN) for u in us]
        diffs = [vals[i + 1] - vals[i] for i in range(15)]
        neg = sum(1 for d in diffs if d < -mp.mpf(10) ** (-30))
        fails += neg; tot += 15
        if neg:
            print("  FAIL m=%d beta=%s : %d/15 negative diffs" % (m, mp.nstr(beta, 4), neg))
print("u-monotonicity: negative diffs total = %d / %d" % (fails, tot))

print("DONE %.1fs" % (time.time() - T0))
