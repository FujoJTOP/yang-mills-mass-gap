# C2ATTACK-38 final verification: identity, MLR lemma (with truncation control), (M), f convexity
import mpmath as mp
import time

mp.mp.dps = 70
T0 = time.time()


def guard(tmax=200.0):
    if time.time() - T0 > tmax:
        print("TIME GUARD"); raise SystemExit(3)


print("EST PEAK: < 200 MB")


def ratios(beta):
    """Miller backward recursion; returns r[0..N] and N. Only n <= N-KEEP are trustworthy."""
    b = mp.mpf(beta)
    N = max(80, int(5.0 * float(b)) + 120)
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    return [v[n] / I0 for n in range(N + 1)], N


KEEP = 40   # discard last KEEP indices (truncation layer)

print("== [A] identity: Atilde = sum n^2 u_n = beta Z ; Btilde = 3 beta A + beta Z ==")
worst = 0
for beta in ["0.1", "2.3", "10", "100"]:
    b = mp.mpf(beta)
    for m in [mp.mpf('1.5'), 2, 3, 7]:
        guard()
        r, N = ratios(beta)
        Z = mp.mpf(1); A = mp.mpf(0); B = mp.mpf(0); At = mp.mpf(0); Bt = mp.mpf(0)
        for n in range(1, N - KEEP + 1):
            H = (r[n - 1] ** m - r[n + 1] ** m) / (r[n - 1] - r[n + 1])
            u = r[n] * H
            x = r[n] ** m
            Z += 2 * x; A += 2 * n * n * x; B += 2 * n ** 4 * x
            At += 2 * n * n * u; Bt += 2 * n ** 4 * u
        e1 = abs(At / (b * Z) - 1); e2 = abs(Bt / (3 * b * A + b * Z) - 1)
        worst = max(worst, e1, e2)
        print("beta=%5s m=%4s : rel.err Atilde=%s Btilde=%s ; B/A-(3A/Z+1)=%s"
              % (beta, mp.nstr(m, 3), mp.nstr(e1, 3), mp.nstr(e2, 3), mp.nstr(B / A - (3 * A / Z + 1), 6)))
print("worst rel err on identities:", mp.nstr(worst, 3))

print()
print("== [B] MLR lemma: h_n non-decreasing (n <= N-KEEP) ==")
for beta in ["0.1", "1", "2.3", "10", "50", "200", "1000"]:
    r, N = ratios(beta)
    b = mp.mpf(beta)
    nmax = N - KEEP
    p = [None] + [r[n - 1] / r[n] for n in range(1, nmax + 2)]
    res = []
    for m in [mp.mpf('1.5'), 2, 3, 5, 10, 20]:
        hs = [(p[n] ** m - (p[n] - 2 * n / b) ** m) / (2 * n / b) for n in range(1, nmax + 1)]
        dec = sum(1 for i in range(len(hs) - 1) if hs[i + 1] < hs[i])
        mn = min(hs[i + 1] - hs[i] for i in range(len(hs) - 1))
        res.append((mp.nstr(m, 3), dec, mn))
    print("beta=%6s nmax=%d : %s" % (beta, nmax,
          " ".join("m=%s:dec=%d,min=%s" % (a, b_, mp.nstr(c, 3)) for a, b_, c in res)))

print()
print("== [C] (M): f<=1 and f decreasing / convex in m ==")
for beta in ["0.02", "0.1", "1", "2.3", "10", "100", "1000"]:
    guard()
    r, N = ratios(beta)
    b = mp.mpf(beta)
    nmax = N - KEEP
    fs = []
    for k in range(0, 21):
        m = 1 + mp.mpf(k) / 2
        Z = mp.mpf(1); A = mp.mpf(0); B = mp.mpf(0)
        for n in range(1, nmax + 1):
            x = r[n] ** m
            Z += 2 * x; A += 2 * n * n * x; B += 2 * n ** 4 * x
        fs.append((B - A) * Z / (3 * A * A))
    d2 = [fs[i + 1] - 2 * fs[i] + fs[i - 1] for i in range(1, len(fs) - 1)]
    print("beta=%6s : f(1)=%s f(2)=%s f(3)=%s f(11)=%s ; max f=%s ; #convex=%d/%d min d2=%s"
          % (beta, mp.nstr(fs[0], 6), mp.nstr(fs[2], 6), mp.nstr(fs[4], 6), mp.nstr(fs[-1], 6),
             mp.nstr(max(fs), 6), sum(1 for x in d2 if x > 0), len(d2), mp.nstr(min(d2), 3)))

print("DONE %.1fs" % (time.time() - T0))
