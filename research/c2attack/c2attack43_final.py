# C2ATTACK-43 / step 3 : corrected far-zone LP test (truncation adapted to |z|), fine h' grid, g_k table
import time, sys
t0 = time.time()
def guard(limit=215.0, tag=""):
    el = time.time() - t0
    if el > limit:
        print("TIME GUARD: aborting at %.0fs %s" % (el, tag)); sys.exit(3)
print("EST PEAK: scalar mpmath loops, < 150 MB")
import mpmath as mp

def setdps_from_x(m, beta, xmax, extra=40):
    # n* = peak index of a_n*T_n(2x) ; maxterm ~ 10^(0.434*m*n*)
    nstar = float(beta) * (float(xmax) ** (1.0 / m)) * 2.0 ** (2.0 / m - 1.0)
    dps = max(60, int(0.5 * m * nstar) + extra)
    N = int(2.5 * nstar) + 40
    return nstar, dps, N

def coeffs(m, beta, N):
    c0 = mp.besseli(0, beta)
    a = []
    for n in range(N + 1):
        a.append((mp.besseli(n, beta) / c0) ** m)
    a[0] = a[0] / 2
    return a

def cheb_eval(a, u):
    N = len(a) - 1
    F = a[0]; Fp = mp.mpf(0); Fpp = mp.mpf(0); Fppp = mp.mpf(0); F4 = mp.mpf(0)
    if N >= 1:
        F += a[1] * u; Fp += a[1]
    Tp, dTp, d2Tp, d3Tp, d4Tp = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0)
    Tc, dTc, d2Tc, d3Tc, d4Tc = u, mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)
    tu = 2 * u
    for n in range(1, N):
        Tn = tu * Tc - Tp
        dTn = 2 * Tc + tu * dTc - dTp
        d2Tn = 4 * dTc + tu * d2Tc - d2Tp
        d3Tn = 6 * d2Tc + tu * d3Tc - d3Tp
        d4Tn = 8 * d3Tc + tu * d4Tc - d4Tp
        co = a[n + 1]
        F += co * Tn; Fp += co * dTn; Fpp += co * d2Tn; Fppp += co * d3Tn; F4 += co * d4Tn
        Tp, dTp, d2Tp, d3Tp, d4Tp = Tc, dTc, d2Tc, d3Tc, d4Tc
        Tc, dTc, d2Tc, d3Tc, d4Tc = Tn, dTn, d2Tn, d3Tn, d4Tn
    return F, Fp, Fpp, Fppp, F4

def h_hp_hpp(a, u):
    F, Fp, Fpp, Fppp, F4 = cheb_eval(a, u)
    r = Fp / F; s = Fpp / F
    h = s - r * r
    hp = Fppp / F - 3 * (Fpp * Fp) / (F * F) + 2 * r ** 3
    hpp = F4 / F - 4 * (Fppp * Fp) / (F * F) - 3 * (Fpp / F) ** 2 + 12 * (Fpp * Fp * Fp) / F ** 3 - 6 * r ** 4
    return h, hp, hpp

# ===========================================================
print("== A. fine h' grid (uniform 2001 pts in u in [-0.99,0.99]) + h'' sign ==")
mp.mp.dps = 50
for m in [3, 4, 9, 16]:
    for beta in [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50)]:
        guard(215, "A")
        _, _, N = setdps_from_x(m, beta, mp.mpf(1), 30)
        N = min(N, 400)
        a = coeffs(m, beta, N)
        K = 2000
        best = None; maxhpp = None
        for j in range(K + 1):
            u = mp.mpf('-0.99') + mp.mpf('1.98') * j / K
            h, hp, hpp = h_hp_hpp(a, u)
            if best is None or hp < best[0]: best = (hp, u)
            if maxhpp is None or hpp > maxhpp[0]: maxhpp = (hpp, u)
        # h' at u = 1-eps  (Richardson on eps=1e-2,1e-3,1e-4)
        vals = []
        for eps in [mp.mpf('1e-2'), mp.mpf('1e-3'), mp.mpf('1e-4')]:
            vals.append(h_hp_hpp(a, 1 - eps)[1])
        print("m=%2d b=%5s N=%3d | min h'=%+.8e at u=%+.6f | max h''=%+.6e at u=%+.5f | h'(1-1e-2,-3,-4)=%s"
              % (m, beta, N, float(best[0]), float(best[1]), float(maxhpp[0]), float(maxhpp[1]),
                 " ".join(mp.nstr(v, 8) for v in vals)))
        sys.stdout.flush()

# ===========================================================
print("\n== B. zeros of G_m with truncation adapted to |z| ==")
def zero_scan(a, xlo, xmax, npts=800):
    pts = [xlo * (xmax / xlo) ** (mp.mpf(j) / npts) for j in range(npts + 1)]
    roots = []
    prevx = pts[0]; prev = cheb_eval(a, -2 * prevx - 1)[0]
    for x in pts[1:]:
        v = cheb_eval(a, -2 * x - 1)[0]
        if (prev > 0) != (v > 0):
            lo, hi, flo = prevx, x, prev
            for _ in range(85):
                mid = mp.sqrt(lo * hi); fm = cheb_eval(a, -2 * mid - 1)[0]
                if (fm > 0) == (flo > 0): lo, flo = mid, fm
                else: hi = mid
            roots.append((lo + hi) / 2)
        prevx, prev = x, v
    return roots

def winding_G(a, R, M=400):
    tot = mp.mpf(0); prev = None
    for j in range(M):
        z = R * mp.e ** (1j * 2 * mp.pi * j / M)
        v = cheb_eval(a, 2 * z - 1)[0]
        if prev is not None: tot += mp.arg(v / prev)
        prev = v
    return tot / (2 * mp.pi)

cases = [(3, mp.mpf(1), mp.mpf('1e5'), [mp.mpf('1e4'), mp.mpf('1e5')]),
         (3, mp.mpf('2.3'), mp.mpf('1e5'), [mp.mpf('1e4'), mp.mpf('1e5')]),
         (3, mp.mpf(10), mp.mpf('1e3'), [mp.mpf('1e2'), mp.mpf('1e3')]),
         (4, mp.mpf(1), mp.mpf('1e5'), [mp.mpf('1e4'), mp.mpf('1e5')]),
         (4, mp.mpf('2.3'), mp.mpf('1e4'), [mp.mpf('1e3'), mp.mpf('1e4')])]
for (m, beta, xmax, Rs) in cases:
    guard(215, "B")
    nstar, dps, N = setdps_from_x(m, beta, xmax)
    mp.mp.dps = dps
    a = coeffs(m, beta, N)
    roots = zero_scan(a, mp.mpf('1e-8'), xmax)
    print("m=%d b=%s  dps=%d N=%d : %d real-negative zeros with |z|<=%s ; first 10: %s"
          % (m, beta, dps, N, len(roots), mp.nstr(xmax, 3), ", ".join(mp.nstr(r, 8) for r in roots[:10])))
    for R in Rs:
        if R > xmax: continue
        w = winding_G(a, R, 360)
        cnt = sum(1 for r in roots if r < R)
        print("      R=%-8s winding=%s   real-negative count=%d" % (mp.nstr(R, 4), mp.nstr(w, 8), cnt))
    sys.stdout.flush()

# ===========================================================
print("\n== C. Taylor coefficients g_k of G_m(z)=P_m(2z-1) and Kurtz ratios ==")
mp.mp.dps = 50
def taylor_g(a, K):
    tau_prev = [mp.mpf(1)]; tau_cur = [mp.mpf(-1), mp.mpf(2)]
    g = [mp.mpf(0)] * K
    def add(co, pol):
        for k, v in enumerate(pol):
            if k < K: g[k] += co * v
    add(a[0], tau_prev); add(a[1], tau_cur)
    taus = [tau_prev, tau_cur]
    for n in range(1, len(a) - 1):
        tn = taus[-1]; tm = taus[-2]
        new = [mp.mpf(0)] * (len(tn) + 1)
        for k, v in enumerate(tn):
            new[k] += -2 * v; new[k + 1] += 4 * v
        for k, v in enumerate(tm):
            new[k] -= v
        taus.append(new)
        add(a[n + 1], new)
    return g

for m in [2, 3, 4]:
    for beta in [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10)]:
        guard(215, "C")
        a = coeffs(m, beta, 30)
        g = taylor_g(a, 14)
        ratios = []
        for k in range(1, 13):
            ratios.append(g[k] ** 2 / (g[k - 1] * g[k + 1]))
        print("m=%d b=%-4s g>0:%s  min_k g_k^2/(g_{k-1}g_{k+1}) = %s"
              % (m, beta, all(v > 0 for v in g), mp.nstr(min(ratios), 8)))
        print("   g_k/g_0 : " + " ".join(mp.nstr(g[k] / g[0], 6) for k in range(8)))
        sys.stdout.flush()

# ===========================================================
print("\n== D. 0F_{m-1}(;1,...,1;z) : further zeros / winding ==")
mp.mp.dps = 90
def f0F(z, m, K):
    s = mp.mpf(0); term = mp.mpf(1)
    for k in range(K + 1):
        if k > 0: term = term * z / (mp.mpf(k) ** m)
        s += term
    return s
def real_zeros_0F(m, K, xmax, npts=800):
    pts = [xmax ** (mp.mpf(j) / npts) for j in range(npts + 1)]
    roots = []; prevx = pts[0]; prev = f0F(-prevx, m, K)
    for x in pts[1:]:
        v = f0F(-x, m, K)
        if (prev > 0) != (v > 0):
            lo, hi, flo = prevx, x, prev
            for _ in range(80):
                mid = mp.sqrt(lo * hi); fm = f0F(-mid, m, K)
                if (fm > 0) == (flo > 0): lo, flo = mid, fm
                else: hi = mid
            roots.append((lo + hi) / 2)
        prevx, prev = x, v
    return roots
def winding_f(f, R, M=420):
    tot = mp.mpf(0); prev = None
    for j in range(M):
        v = f(R * mp.e ** (1j * 2 * mp.pi * j / M))
        if prev is not None: tot += mp.arg(v / prev)
        prev = v
    return tot / (2 * mp.pi)
for m in [3, 4]:
    roots = real_zeros_0F(m, 500, mp.mpf('1e5'))
    print("0F_%d : %d real-negative zeros up to 1e5 ; 9th..14th: %s"
          % (m - 1, len(roots), ", ".join(mp.nstr(r, 7) for r in roots[8:14])))
    for R in [mp.mpf('1e4'), mp.mpf('1e5')]:
        guard(215, "D")
        w = winding_f(lambda z: f0F(z, m, 500), R)
        cnt = sum(1 for r in roots if r < R)
        print("      R=%-7s winding=%s   real count=%d" % (mp.nstr(R, 4), mp.nstr(w, 8), cnt))
        sys.stdout.flush()

print("\nDONE %.1fs" % (time.time() - t0))
