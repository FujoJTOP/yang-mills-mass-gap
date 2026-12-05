# C2ATTACK-35: endpoint moment inequality (M)
# (M): 6 S2^2 - (S4 - S2)(1 + 2 S0) >= 0,  S_k = sum_{n>=1} (I_n/I_0)^m n^k
# plus u-monotonicity of (log P_m)''(u) and a Nevanlinna (LP) probe.
import mpmath as mp
import time

mp.mp.dps = 120
T0 = time.time()


def guard(tmax=200.0):
    if time.time() - T0 > tmax:
        print("TIME GUARD: abort at %.1fs" % (time.time() - T0))
        raise SystemExit(3)


print("EST PEAK: mpf lists < 1e5 entries, < 200 MB")


def ratios(beta):
    """r[n] = I_n(beta)/I_0(beta) for n=0..N via Miller backward recurrence."""
    b = mp.mpf(beta)
    N = max(50, int(3.2 * float(b)) + 80)
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    return [v[n] / I0 for n in range(N + 1)], N


def moments(beta, m):
    r, N = ratios(beta)
    S0 = mp.mpf(0)
    S2 = mp.mpf(0)
    S4 = mp.mpf(0)
    for n in range(1, N + 1):
        x = r[n] ** m
        S0 += x
        S2 += n * n * x
        S4 += n ** 4 * x
    return S0, S2, S4


def margin(beta, m):
    S0, S2, S4 = moments(beta, m)
    D = 6 * S2 ** 2 - (S4 - S2) * (1 + 2 * S0)
    rel = D / (6 * S2 ** 2) if S2 != 0 else mp.mpf(0)
    Lpp = -2 * D / (3 * (1 + 2 * S0) ** 2)
    return D, rel, S0, S2, S4, Lpp


# ---------- 0. cross-check Miller vs besseli ----------
print("== [0] ratio cross-check ==")
for beta in [mp.mpf('0.1'), mp.mpf(1), mp.mpf(10), mp.mpf(50)]:
    r, N = ratios(beta)
    I0 = mp.besseli(0, beta)
    err = 0
    for n in [0, 1, 2, 5, 10, 30]:
        if n <= N:
            exact = mp.besseli(n, beta) / I0
            err = max(err, abs(r[n] - exact))
    print("beta=%s  max|dr|=%.3e  (N=%d)" % (mp.nstr(beta, 6), float(err), N))

# ---------- 1. required margin table ----------
print("== [1] margin table: Delta = 6S2^2 - (S4-S2)(1+2S0) ==")
Ms = [1, 2, 3, 4, 9, 16, 20]
Bs = [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50), mp.mpf(100)]
rows = {}
for m in Ms:
    for beta in Bs:
        guard()
        D, rel, S0, S2, S4, Lpp = margin(beta, m)
        rows[(m, str(beta))] = (D, rel, S0, S2, S4, Lpp)
        print("m=%2d beta=%6s  Delta=%s  rel=%s  L''(u->1)=%s"
              % (m, mp.nstr(beta, 6), mp.nstr(D, 12), mp.nstr(rel, 10), mp.nstr(Lpp, 12)))

# ---------- 2. wide scan: most delicate point ----------
print("== [2] wide scan for min margin ==")
import math
scan_betas = [mp.mpf(10 ** x) for x in
              [math.log10(0.02) + i * (math.log10(150) - math.log10(0.02)) / 59 for i in range(60)]]
best = {}
for m in list(range(1, 21)):
    Dmin = None
    rmin = None
    for beta in scan_betas:
        guard()
        D, rel, *_ = margin(beta, m)
        if Dmin is None or D < Dmin[0]:
            Dmin = (D, beta)
        if rmin is None or rel < rmin[0]:
            rmin = (rel, beta)
    best[m] = (Dmin, rmin)
    print("m=%2d  min Delta = %s at beta=%s ;  min rel = %s at beta=%s"
          % (m, mp.nstr(Dmin[0], 10), mp.nstr(Dmin[1], 6),
             mp.nstr(rmin[0], 10), mp.nstr(rmin[1], 6)))

# ---------- 3. u-monotonicity of (log P_m)''(u) ----------
print("== [3] u-monotonicity: h(u) = (logP_m)''(u) = [L''-L'cot th]/sin^2 th ==")


def hu(beta, m, u):
    """(log P_m)''(u) for real u in (-1,1), via Chebyshev series in u."""
    r, N = ratios(beta)
    w = [r[n] ** m for n in range(N + 1)]
    # f = 1 + 2 sum_{n>=1} w_n T_n(u);  f' = 2 sum w_n n U_{n-1}
    T0_, T1_ = mp.mpf(1), u
    U0, U1 = mp.mpf(1), 2 * u
    f = mp.mpf(1) + 2 * w[1] * u
    fp = 2 * w[1] * 1 * 1
    # T_n'' = (n^2 T_n - u T_n')/(u^2-1)
    fpp = 2 * w[1] * (1 * 1 * u - u * 1) / (u * u - 1)  # T_1''=0
    Tm2, Tm1 = T0_, T1_
    Um2, Um1 = U0, U1
    for n in range(2, N + 1):
        Tn = 2 * u * Tm1 - Tm2
        Un = 2 * u * Um1 - Um2
        Tnp = n * Um1
        Tnpp = (n * n * Tn - u * Tnp) / (u * u - 1)
        f += 2 * w[n] * Tn
        fp += 2 * w[n] * Tnp
        fpp += 2 * w[n] * Tnpp
        Tm2, Tm1 = Tm1, Tn
        Um2, Um1 = Um1, Un
    Lp = fp / f
    return fpp / f - Lp * Lp


print("u-grid monotonicity check (forward differences of h; all must be > 0 for increasing):")
for (m, beta) in [(2, 1), (2, 10), (3, 1), (3, 10), (4, mp.mpf('2.3')),
                  (16, 10), (3, mp.mpf('0.1'))]:
    guard()
    us = [mp.mpf(-1) + mp.mpf(2) * i / 40 for i in range(1, 40)]
    # avoid endpoints; compare h on a coarser grid to reduce cancellation noise
    us2 = [mp.mpf(-0.98) + mp.mpf(1.96) * i / 20 for i in range(0, 21)]
    vals = []
    for u in us2:
        guard()
        vals.append(hu(beta, m, u))
    diffs = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
    negd = [d for d in diffs if d < 0]
    print("m=%2d beta=%6s : h(-0.98)=%s h(0)=%s h(0.98)=%s ; #neg-diff=%d/%d ; min diff=%s"
          % (m, mp.nstr(beta, 5), mp.nstr(vals[0], 8), mp.nstr(vals[10], 8),
             mp.nstr(vals[-1], 8), len(negd), len(diffs), mp.nstr(min(diffs), 8)))

# ---------- 4. Nevanlinna / LP probe: Im((log f)'(z)) < 0 for Im z > 0 ----------
print("== [4] LP probe: sign of Im((log f_m)'(z)) for Im z>0 (LP => negative) ==")


def logderiv(beta, m, z):
    r, N = ratios(beta)
    w = [r[n] ** m for n in range(N + 1)]
    u = 1 - 2 * z
    Tm2, Tm1 = mp.mpf(1), u
    Um2, Um1 = mp.mpf(1), 2 * u
    f = mp.mpf(1) + 2 * w[1] * Tm1
    fp = -2 * (2 * w[1] * 1 * Um2)  # df/du = 2 sum w n U_{n-1}; df/dz = -2 df/du
    # note: df/dz = -2 * df/du ; df/du = 2*sum_{n>=1} w_n n U_{n-1}
    dU = 2 * w[1] * 1 * Um2  # this is (1/2) df/du
    for n in range(2, N + 1):
        Tn = 2 * u * Tm1 - Tm2
        Un = 2 * u * Um1 - Um2
        f += 2 * w[n] * Tn
        dU += 2 * w[n] * n * Um1
        Tm2, Tm1 = Tm1, Tn
        Um2, Um1 = Um1, Un
    fp = -2 * dU
    return fp / f, f


for (m, beta) in [(2, 1), (2, 10), (3, mp.mpf('0.5')), (3, 1), (3, mp.mpf('2.3')), (3, 10),
                  (4, 1), (4, mp.mpf('2.3')), (9, 1), (9, 10)]:
    guard()
    bad = 0
    tot = 0
    worst = mp.mpf(-1)
    for x in [-2.5, -1.5, -0.5, 0.2, 0.8]:
        for y in [mp.mpf('0.05'), mp.mpf('0.3'), mp.mpf('1.0')]:
            z = mp.mpc(x, y)
            g, f = logderiv(beta, m, z)
            tot += 1
            im = mp.im(g)
            if im > 0:
                bad += 1
            worst = max(worst, im / abs(g) if g != 0 else mp.mpf(0))
    print("m=%2d beta=%6s : #Im>0 = %d/%d ; max normalized Im = %s"
          % (m, mp.nstr(beta, 5), bad, tot, mp.nstr(worst, 8)))

print("DONE in %.1fs" % (time.time() - T0))
