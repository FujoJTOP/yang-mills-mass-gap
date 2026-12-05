# C2ATTACK-46 step 1: is P_m(2z-1) = C_m * 0F_{m-1}(;1,...,1; 2^{2-m} beta^m z) ?
# and: does the LP property (all z-zeros real negative) hold for m>=3 ?
import time
t0 = time.time()
def guard(lim=200):
    if time.time() - t0 > lim:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

print("EST PEAK: 0.02 GB")

import mpmath as mp
mp.mp.dps = 40

# ---------------------------------------------------------------- coefficients
# P_m(theta) = sum_n c_n^m e^{in theta},  c_n = I_n(beta)/I_0(beta)
# u = cos theta,  g_m(u) = c_0^m + 2 sum_{n>=1} c_n^m T_n(u)
# z = (1+u)/2  =>  u = 1-2z, so  F(z) := P_m(theta(z)) = sum_n (-1)^n c_n^m T_n(1-2z)
#   because theta = pi + phi with cos phi = 1-2z  (z=(1+cos theta)/2)
def build(m, beta, K=26, N=220):
    I0 = mp.besseli(0, beta)
    c = [mp.besseli(n, beta) / I0 for n in range(N)]
    a = [mp.mpf(0)] * (K + 1)
    a[0] += c[0] ** m
    def add(coef, poly):
        for i in range(min(len(poly), K + 1)):
            a[i] += coef * poly[i]
    Tprev = [mp.mpf(1)]
    Tcur = [mp.mpf(1), mp.mpf(-2)]
    add(2 * mp.mpf(-1) * (c[1] ** m), Tcur)
    for n in range(1, N - 1):
        guard()
        L = min(len(Tcur) + 1, K + 1)
        Tnext = [mp.mpf(0)] * L
        for i in range(min(len(Tcur), K + 1)):
            Tnext[i] += 2 * Tcur[i]
            if i + 1 <= K:
                Tnext[i + 1] -= 4 * Tcur[i]
        for i in range(min(len(Tprev), L)):
            Tnext[i] -= Tprev[i]
        sgn = mp.mpf(1) if (n + 1) % 2 == 0 else mp.mpf(-1)
        add(2 * sgn * (c[n + 1] ** m), Tnext)
        Tprev, Tcur = Tcur, Tnext
    return a, c

def Fval(a, z):
    s = mp.mpf(0)
    zp = mp.mpf(1)
    for ak in a:
        s += ak * zp
        zp *= z
    return s

def ofq(m, x):                      # 0F_{m-1}(;1,...,1;x) = sum x^k/(k!)^m
    s = mp.mpf(0)
    for k in range(0, 200):
        s += x ** k / mp.factorial(k) ** m
        if abs(x ** k / mp.factorial(k) ** m) < mp.mpf(10) ** (-50):
            break
    return s

def winding(a, R, npts=720):
    ph = []
    for j in range(npts):
        z = R * mp.e ** (1j * 2 * mp.pi * j / npts)
        ph.append(mp.arg(Fval(a, z)))
    tot = mp.mpf(0)
    for j in range(npts):
        d = ph[(j + 1) % npts] - ph[j]
        while d > mp.pi:  d -= 2 * mp.pi
        while d < -mp.pi: d += 2 * mp.pi
        tot += d
    return tot / (2 * mp.pi)

def negzeros(a, R, M=4000):
    zs = []
    prev = None
    for j in range(M + 1):
        z = -R + (R - mp.mpf("1e-8")) * j / M
        v = Fval(a, z)
        if prev is not None and (prev > 0) != (v > 0):
            lo, hi = zprev, z
            for _ in range(90):
                mid = (lo + hi) / 2
                if (Fval(a, lo) > 0) == (Fval(a, mid) > 0):
                    lo = mid
                else:
                    hi = mid
            zs.append((lo + hi) / 2)
        prev, zprev = v, z
    return zs

print("=" * 78)
print("PART A  closed-form test: a_k / a_0  ==  lam^k/(k!)^m ,  lam = 2^(2-m) beta^m")
print("=" * 78)
for m in (1, 2, 3, 4):
    for beta in (mp.mpf(1), mp.mpf("2.3")):
        a, c = build(m, beta)
        lam = mp.mpf(2) ** (2 - m) * beta ** m
        tab = []
        for k in range(0, min(9, len(a))):
            pred = a[0] * lam ** k / mp.factorial(k) ** m
            rel = abs(a[k] - pred) / max(abs(pred), mp.mpf(10) ** (-60))
            tab.append(rel)
        print("m=%d beta=%s  lam=%s" % (m, mp.nstr(beta, 6), mp.nstr(lam, 10)))
        print("   rel.err a_k  k=0..8 : " + " ".join(mp.nstr(t, 4) for t in tab))
        # ratio profile at the function level
        for z in (mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf(1)):
            lhs = Fval(a, z)
            rhs = a[0] * ofq(m, lam * z)
            print("   z=%s  F=%s  0F_%d=%s  ratio=%s" %
                  (mp.nstr(z, 4), mp.nstr(lhs, 12), m - 1,
                   mp.nstr(rhs, 12), mp.nstr(lhs / rhs, 12)))

print()
print("=" * 78)
print("PART B  LP test: winding number of F on |z|=R  vs  #real negative zeros")
print("=" * 78)
for m in (2, 3, 4):
    for beta in (mp.mpf(1), mp.mpf("2.3")):
        a, c = build(m, beta)
        line = "m=%d beta=%s : " % (m, mp.nstr(beta, 4))
        for R in (mp.mpf(4), mp.mpf(20)):
            w = winding(a, R)
            zs = negzeros(a, R)
            line += "R=%s wind=%s #negzeros=%d | " % (mp.nstr(R, 3), mp.nstr(w, 6), len(zs))
        print(line)
        zs = negzeros(a, mp.mpf(20))
        print("      first neg zeros: " + " ".join(mp.nstr(z, 8) for z in zs[:6]))
        if m == 2:
            j0 = [mp.besseljzero(0, k) for k in (1, 2, 3)]
            ex = [-j ** 2 / (4 * beta ** 2) for j in j0]
            print("      exact -j_{0,k}^2/(4beta^2): " + " ".join(mp.nstr(z, 8) for z in ex))

print()
print("=" * 78)
print("PART C  direct target:  max_u (log g_m)''(u)   [ u = cos theta ]")
print("=" * 78)
for m in (1, 2, 3, 4, 9):
    for beta in (mp.mpf("0.5"), mp.mpf(1), mp.mpf("2.3"), mp.mpf(10)):
        I0 = mp.besseli(0, beta)
        c = [mp.besseli(n, beta) / I0 for n in range(220)]
        def g(u):
            s = c[0] ** m
            for n in range(1, 220):
                s += 2 * c[n] ** m * mp.chebyt(n, u)
            return s
        best = mp.mpf(-1e9); arg = None
        for j in range(1, 40):
            u = -1 + 2 * mp.mpf(j) / 40
            val = mp.diff(lambda x: mp.log(g(x)), u, 2)
            if val > best:
                best, arg = val, u
        print("m=%-2d beta=%-5s  max (log g)'' = %-14s at u=%s" %
              (m, mp.nstr(beta, 4), mp.nstr(best, 8), mp.nstr(arg, 5)))

print()
print("elapsed %.1fs" % (time.time() - t0))
