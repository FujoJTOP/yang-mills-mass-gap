# C2ATTACK-43 / step 2 : (i) fix theta-form cross check of h,h'   (ii) decide LP in the far zone
# Critical question: do the far zeros of G_m follow 0F_{m-1}(;1,...,1;z)?  If 0F_2 has complex zeros,
# the LP route dies at large |z|.  Also: direct winding count for G_3 at R=1e4.
import time, sys
t0 = time.time()
def guard(limit=210.0, tag=""):
    el = time.time() - t0
    if el > limit:
        print("TIME GUARD: aborting at %.0fs %s" % (el, tag)); sys.exit(3)
print("EST PEAK: scalar mpmath loops only, < 100 MB")
import mpmath as mp

# ---------------- shared: Chebyshev machinery ----------------
def coeffs(m, beta, tol, nmax=900):
    mp.mp.dps = mp.mp.dps  # no-op
    c0 = mp.besseli(0, beta)
    a = []
    for n in range(nmax):
        v = (mp.besseli(n, beta) / c0) ** m
        a.append(v)
        if n > 25 and v < tol:
            break
    a[0] = a[0] / 2
    return a

def cheb_eval(a, u):
    N = len(a) - 1
    F = a[0]; Fp = mp.mpf(0); Fpp = mp.mpf(0); Fppp = mp.mpf(0)
    if N >= 1:
        F += a[1] * u; Fp += a[1]
    Tp, dTp, d2Tp, d3Tp = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)
    Tc, dTc, d2Tc, d3Tc = u, mp.mpf(1), mp.mpf(0), mp.mpf(0)
    tu = 2 * u
    for n in range(1, N):
        Tn = tu * Tc - Tp
        dTn = 2 * Tc + tu * dTc - dTp
        d2Tn = 4 * dTc + tu * d2Tc - d2Tp
        d3Tn = 6 * d2Tc + tu * d3Tc - d3Tp
        co = a[n + 1]
        F += co * Tn; Fp += co * dTn; Fpp += co * d2Tn; Fppp += co * d3Tn
        Tp, dTp, d2Tp, d3Tp = Tc, dTc, d2Tc, d3Tc
        Tc, dTc, d2Tc, d3Tc = Tn, dTn, d2Tn, d3Tn
    return F, Fp, Fpp, Fppp

def h_hp(a, u):
    F, Fp, Fpp, Fppp = cheb_eval(a, u)
    r = Fp / F; s = Fpp / F
    return s - r * r, Fppp / F - 3 * (Fpp * Fp) / (F * F) + 2 * r ** 3

def h_hp_theta(a, theta):
    N = len(a) - 1
    P = 2 * a[0]; Pp = mp.mpf(0); Ppp = mp.mpf(0); P3 = mp.mpf(0)
    for n in range(1, N + 1):
        c = mp.cos(n * theta); s = mp.sin(n * theta)
        P += 2 * a[n] * c
        Pp += -2 * a[n] * n * s
        Ppp += -2 * a[n] * n * n * c
        P3 += 2 * a[n] * n ** 3 * s          # <-- P''' (the bug in step 1 was using P'''')
    L1 = Pp / P; L2 = Ppp / P - L1 ** 2
    L3 = P3 / P - 3 * Ppp * Pp / P ** 2 + 2 * L1 ** 3
    st = mp.sin(theta); ct = mp.cos(theta)
    h = (st * L2 - ct * L1) / st ** 3
    E = (1 + 2 * ct * ct) * (-L1) + 3 * st * ct * L2 - st * st * L3
    return h, E / st ** 5

# ============================================================
print("== 1. cross-check of h,h' : u-route vs theta-route (after fixing P''') ==")
mp.mp.dps = 60
for m, beta in [(2, mp.mpf(1)), (3, mp.mpf(1)), (3, mp.mpf(50)), (9, mp.mpf('2.3'))]:
    a = coeffs(m, beta, mp.mpf('1e-80'))
    for u0 in [mp.mpf('0.3'), mp.mpf('-0.7'), mp.mpf('0.95')]:
        h1, hp1 = h_hp(a, u0)
        h2, hp2 = h_hp_theta(a, mp.acos(u0))
        print("m=%d b=%s u=%+.2f  |dh|=%s |dh'|=%s" % (m, beta, float(u0),
              mp.nstr(abs(h1 - h2), 3), mp.nstr(abs(hp1 - hp2), 3)))
    sys.stdout.flush()

# ============================================================
print("\n== 2. zeros of 0F_{m-1}(;1,...,1;z) : real-negative vs argument-principle count ==")
mp.mp.dps = 90
def f0F(z, m, K):
    s = mp.mpf(0); term = mp.mpf(1)
    for k in range(K + 1):
        if k > 0:
            term = term * z / (mp.mpf(k) ** m)
        s += term
    return s

def real_zeros_0F(m, K, xmax):
    # sign changes on (-x), log grid
    npts = 700
    pts = [xmax ** (mp.mpf(j) / npts) for j in range(npts + 1)]   # 1 .. xmax
    roots = []
    prevx = pts[0]; prev = f0F(-prevx, m, K)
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

def winding(f, R, M=480):
    tot = mp.mpf(0); prev = None
    for j in range(M):
        v = f(R * mp.e ** (1j * 2 * mp.pi * j / M))
        if prev is not None: tot += mp.arg(v / prev)
        prev = v
    return tot / (2 * mp.pi)

for m in [3, 4]:
    K = 400
    roots = real_zeros_0F(m, K, mp.mpf(10) ** 5)
    print("0F_%d : %d real-negative zeros with |z|<1e5 ; first: %s"
          % (m - 1, len(roots), ", ".join(mp.nstr(r, 6) for r in roots[:8])))
    for R in [mp.mpf(100), mp.mpf(1000), mp.mpf(10000)]:
        guard(210, "0F m=%d" % m)
        w = winding(lambda z: f0F(z, m, K), R, 420)
        cnt = sum(1 for r in roots if r < R)
        print("     R=%-8s winding=%s   real-negative count=%d" % (mp.nstr(R, 4), mp.nstr(w, 8), cnt))
        sys.stdout.flush()

# ============================================================
print("\n== 3. G_m far zeros: winding at R=1e4 (m=3, beta=1) ==")
mp.mp.dps = 110
a = coeffs(3, mp.mpf(1), mp.mpf('1e-100'), nmax=900)
print("   N =", len(a) - 1)
def Gz(z):
    return cheb_eval(a, 2 * z - 1)[0]
# real zeros on the negative axis, wide range
xmax = mp.mpf('3e4')
npts = 900
pts = [mp.mpf('1e-6') * (xmax / mp.mpf('1e-6')) ** (mp.mpf(j) / npts) for j in range(npts + 1)]
roots = []
prevx = pts[0]; prev = Gz(-prevx)
for x in pts[1:]:
    v = Gz(-x)
    if (prev > 0) != (v > 0):
        lo, hi, flo = prevx, x, prev
        for _ in range(90):
            mid = mp.sqrt(lo * hi); fm = Gz(-mid)
            if (fm > 0) == (flo > 0): lo, flo = mid, fm
            else: hi = mid
        roots.append((lo + hi) / 2)
    prevx, prev = x, v
print("   real-negative zeros with |z|<3e4 : %d ; values: %s"
      % (len(roots), ", ".join(mp.nstr(r, 7) for r in roots[:12])))
sys.stdout.flush()
for R in [mp.mpf(1000), mp.mpf(10000)]:
    guard(210, "G3 far")
    w = winding(Gz, R, 360)
    cnt = sum(1 for r in roots if r < R)
    print("   R=%-7s winding=%s   real-negative count=%d" % (mp.nstr(R, 4), mp.nstr(w, 8), cnt))
    sys.stdout.flush()

print("\nDONE %.1fs" % (time.time() - t0))
