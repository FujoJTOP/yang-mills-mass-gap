# C2ATTACK-38 probe 4: is the MLR lemma special to Bessel p_1, or true for all admissible
# solutions of the recursion p_{n+1} = 1/(p_n - 2n/beta)?  Also test sub-lemma p_{n+1}-p_n >= 1/beta.
import mpmath as mp
import time

mp.mp.dps = 50
T0 = time.time()


def guard(tmax=200.0):
    if time.time() - T0 > tmax:
        print("TIME GUARD"); raise SystemExit(3)


print("EST PEAK: < 200 MB")


def ratios(beta):
    b = mp.mpf(beta)
    N = max(60, int(3.5 * float(b)) + 60)
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    return [v[n] / I0 for n in range(N + 1)], N


def iterate(p1, beta, N):
    """p_{n+1} = 1/(p_n - 2n/beta); returns list p[1..N] or None if hits pole/neg"""
    b = mp.mpf(beta)
    p = [None, mp.mpf(p1)]
    for n in range(1, N):
        den = p[n] - 2 * n / b
        if den <= 1e-30:
            return None
        p.append(1 / den)
    return p


def hseq(p, beta, m, N):
    b = mp.mpf(beta)
    out = []
    for n in range(1, N):
        qn = p[n] - 2 * n / b
        qn1 = p[n + 1] - 2 * (n + 1) / b
        h = (p[n] ** m - qn ** m) / (p[n] - qn)
        out.append(h)
    return out


print("== [A] sub-lemma p_{n+1}-p_n >= 1/beta  (Bessel sequence) ==")
for beta in ["0.1", "1", "2.3", "10", "50", "200", "1000"]:
    r, N = ratios(beta)
    b = mp.mpf(beta)
    p = [None] + [r[n - 1] / r[n] for n in range(1, N + 1)]
    worst = None
    for n in range(1, N):
        d = p[n + 1] - p[n] - 1 / b
        worst = d if worst is None else min(worst, d)
    print("beta=%6s : min_n (p_{n+1}-p_n-1/beta) = %s" % (beta, mp.nstr(worst, 6)))

print()
print("== [B] MLR lemma for PERTURBED p_1 (admissible range) ==")
for beta in ["1", "10"]:
    b = mp.mpf(beta)
    r, N = ratios(beta)
    p1_bessel = r[0] / r[1]
    print("beta=%s : bessel p_1 = %s ; admissible needs p_2 > 4/beta etc." % (beta, mp.nstr(p1_bessel, 10)))
    # scan p1 around bessel value
    for fac in ["0.5", "0.8", "0.95", "1.0", "1.05", "1.2", "1.5"]:
        p1 = p1_bessel * mp.mpf(fac)
        p = iterate(p1, beta, N)
        if p is None:
            print("   p1=bessel*%s : INVALID (pole)" % fac); continue
        # check p_n increasing and lemma for a few m
        okp = all(p[n + 1] >= p[n] for n in range(1, N))
        msg = []
        for m in [2, 3]:
            hs = hseq(p, beta, m, N)
            dec = sum(1 for i in range(len(hs) - 1) if hs[i + 1] < hs[i])
            msg.append("m=%d #dec=%d" % (m, dec))
        print("   p1=bessel*%s : p increasing=%s ; %s" % (fac, okp, " ".join(msg)))

print()
print("== [C] MLR lemma at large n / large m, Bessel ==")
for beta in ["1", "10", "100"]:
    r, N = ratios(beta)
    b = mp.mpf(beta)
    p = [None] + [r[n - 1] / r[n] for n in range(1, N + 1)]
    for m in [20, 50]:
        hs = hseq(p, beta, m, N)
        dec = sum(1 for i in range(len(hs) - 1) if hs[i + 1] < hs[i])
        print("beta=%4s m=%3d : N=%d  #dec=%d  last h=%s" % (beta, m, N, dec, mp.nstr(hs[-1], 6)))
    # compare h at small n with predicted plateau m - m(m-1)/(2 beta)
    hs1 = hseq(p, beta, 2, N)
    print("     h_1^(2)=%s  h_5^(2)=%s  h_N^(2)=%s" % (mp.nstr(hs1[0], 8), mp.nstr(hs1[4], 8), mp.nstr(hs1[-1], 8)))

print("DONE %.1fs" % (time.time() - T0))
