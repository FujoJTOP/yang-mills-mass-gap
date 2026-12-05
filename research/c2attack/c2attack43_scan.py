# C2ATTACK-43 / step 1 : h_m'(u) grid + LP zero scan
# AGENTS.md 7 : EST PEAK + time guard + mem_guard
import time, sys
t0 = time.time()
def guard(limit=200.0, tag=""):
    el = time.time() - t0
    if el > limit:
        print("TIME GUARD: aborting at %.0fs %s" % (el, tag)); sys.exit(3)

print("EST PEAK: scalar mpmath loops only, < 80 MB")

import mpmath as mp
mp.mp.dps = 50

# ---------- coefficients ----------
def coeffs(m, beta, tol=mp.mpf('1e-70'), nmax=400):
    """a_n = c_n^m with c_n=I_n/I_0, n=0..N ; a_0 halved so that
       P_m(u) = 2 * sum_{n>=0} a_n T_n(u)  exactly (bilateral sum)."""
    c0 = mp.besseli(0, beta)
    a = []
    for n in range(nmax):
        v = (mp.besseli(n, beta) / c0) ** m
        a.append(v)
        if n > 25 and v < tol:
            break
    a[0] = a[0] / 2
    return a

# ---------- Chebyshev evaluation with u-derivatives ----------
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
    h = s - r * r
    hp = Fppp / F - 3 * (Fpp * Fp) / (F * F) + 2 * r ** 3
    return h, hp

# ---------- independent theta-form check ----------
def h_hp_theta(a, theta):
    N = len(a) - 1
    P = 2 * a[0]; Pp = mp.mpf(0); Ppp = mp.mpf(0); Pppp = mp.mpf(0)
    for n in range(1, N + 1):
        c = mp.cos(n * theta); s = mp.sin(n * theta)
        P += 2 * a[n] * c
        Pp += -2 * a[n] * n * s
        Ppp += -2 * a[n] * n * n * c
        Pppp += 2 * a[n] * n ** 4 * c
    L1 = Pp / P; L2 = Ppp / P - L1 ** 2
    L3 = Pppp / P - 3 * Ppp * Pp / P ** 2 + 2 * L1 ** 3
    st = mp.sin(theta); ct = mp.cos(theta)
    h = (st * L2 - ct * L1) / st ** 3
    E = (1 + 2 * ct * ct) * (-L1) + 3 * st * ct * L2 - st * st * L3
    return h, E / st ** 5

# ---------- endpoint values (exact closed forms, C2ATTACK-31 4.4) ----------
def endpoint(a, sign):
    """sign=+1 : u->+1 ; sign=-1 : u->-1  (theta=pi)"""
    N = len(a) - 1
    P0 = 2 * a[0]; P2 = mp.mpf(0); P4 = mp.mpf(0)
    for n in range(1, N + 1):
        w = (-1) ** n if sign < 0 else 1
        P0 += 2 * a[n] * w
        P2 += -2 * a[n] * n * n * w
        P4 += 2 * a[n] * n ** 4 * w
    return (P2 + P4) / (3 * P0) - (P2 / P0) ** 2

# =====================================================================
print("\n== A. h_m'(u) grid : m in {3,4,9,16}, beta in {0.1,1,2.3,10,50} ==")
print("   (Chebyshev-in-u derivatives; min over uniform + endpoint-clustered grids)")
ms = [3, 4, 9, 16]
bs = [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50)]
rows = []
for m in ms:
    for beta in bs:
        guard(190, "A m=%d b=%s" % (m, beta))
        a = coeffs(m, beta)
        N = len(a) - 1
        # grid 1: uniform on [-0.99,0.99]
        K = 121
        us = [mp.mpf(-0.99) + mp.mpf(1.98) * j / (K - 1) for j in range(K)]
        # grid 2: endpoint clustered, |u|<=0.999
        K2 = 121
        us2 = [mp.mpf('0.999') * mp.cos(mp.pi * (j + mp.mpf('0.5')) / K2) for j in range(K2)]
        us = us + us2
        best = None; besth = None; maxh = None
        for u in us:
            h, hp = h_hp(a, u)
            if best is None or hp < best[0]:
                best = (hp, u)
            if besth is None or h < besth[0]:
                besth = (h, u)
            if maxh is None or h > maxh[0]:
                maxh = (h, u)
        e1 = endpoint(a, +1); em1 = endpoint(a, -1)
        # cross-check at one interior point
        u0 = mp.mpf('0.3')
        h1, hp1 = h_hp(a, u0)
        th = mp.acos(u0)
        h2, hp2 = h_hp_theta(a, th)
        cross = max(abs(h1 - h2), abs(hp1 - hp2))
        rows.append((m, beta, N, best, besth, maxh, e1, em1, cross))
        print("m=%2d b=%5s N=%3d | min h'=%+.6e at u=%+.6f | min h=%+.6e at u=%+.6f | max h=%+.6e at u=%+.6f | h(+1)=%+.6e h(-1)=%+.6e | cross=%s"
              % (m, beta, N, float(best[0]), float(best[1]), float(besth[0]), float(besth[1]),
                 float(maxh[0]), float(maxh[1]), float(e1), float(em1), mp.nstr(cross, 3)))
        print("     elapsed %.1fs" % (time.time() - t0))
        sys.stdout.flush()

# =====================================================================
print("\n== B. Taylor coefficients g_k of G_m(z)=P_m(2z-1) : signs (necessary for LP) ==")
def taylor_g(a, K=18):
    # build tau_n(z) = T_n(2z-1) as coefficient lists
    tau_prev = [mp.mpf(1)]
    if len(a) < 2:
        tau_cur = None
    else:
        tau_cur = [mp.mpf(-1), mp.mpf(2)]
    g = [a[0] * tau_prev[0]]
    if tau_cur is not None:
        for k, v in enumerate(tau_cur):
            if k < len(g):
                g[k] += a[1] * v
            else:
                g.append(a[1] * v)
    # g currently up to deg1 ; extend
    while len(g) < K:
        g.append(mp.mpf(0))
    taus = [tau_prev, tau_cur]
    for n in range(1, len(a) - 1):
        # tau_{n+1} = 2(2z-1) tau_n - tau_{n-1}
        tn = taus[-1]; tm = taus[-2]
        L = len(tn) + 1
        new = [mp.mpf(0)] * L
        for k, v in enumerate(tn):
            new[k] += -2 * v
            new[k + 1] += 4 * v
        for k, v in enumerate(tm):
            new[k] -= v
        taus.append(new)
        co = a[n + 1]
        for k, v in enumerate(new):
            if k < K:
                g[k] += co * v
    return g

for m in [2, 3, 4]:
    for beta in [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10)]:
        guard(190, "B")
        a = coeffs(m, beta)
        g = taylor_g(a, 16)
        pos = all(v > 0 for v in g)
        print("m=%d b=%s  g_k>0 all k<=15 : %s   g0=%s  g1/g0=%s"
              % (m, beta, pos, mp.nstr(g[0], 8), mp.nstr(g[1] / g[0], 8)))
        sys.stdout.flush()

# =====================================================================
print("\n== C. real-negative zeros of G_m (z<0), m=3,4 ==")
def Gz(a, z):
    return cheb_eval(a, 2 * z - 1)[0]

def find_zeros(a, xlo=mp.mpf('1e-6'), xhi=mp.mpf('1e6'), npts=500):
    """scan x=|z| on log grid, return refined zeros z=-x (list of x>0)."""
    pts = []
    for j in range(npts + 1):
        t = mp.log(xlo) + (mp.log(xhi) - mp.log(xlo)) * j / npts
        pts.append(mp.e ** t)
    roots = []
    prev_x = pts[0]; prev_v = Gz(a, -prev_x)
    for x in pts[1:]:
        v = Gz(a, -x)
        if (prev_v > 0) != (v > 0):
            lo, hi = prev_x, x
            flo = prev_v
            for _ in range(90):
                mid = mp.sqrt(lo * hi)
                fm = Gz(a, -mid)
                if (fm > 0) == (flo > 0):
                    lo = mid; flo = fm
                else:
                    hi = mid
            roots.append((lo + hi) / 2)
        prev_x, prev_v = x, v
    return roots

zero_data = {}
for m, betas in [(3, [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10)]), (4, [mp.mpf(1), mp.mpf('2.3')])]:
    for beta in betas:
        guard(190, "C")
        a = coeffs(m, beta)
        roots = find_zeros(a, mp.mpf('1e-6'), mp.mpf('1e7'), 420)
        zero_data[(m, beta)] = (a, roots)
        print("m=%d b=%s : %d real-negative zeros in |z|<1e7; first 10: %s"
              % (m, beta, len(roots), ", ".join(mp.nstr(r, 8) for r in roots[:10])))
        sys.stdout.flush()

# =====================================================================
print("\n== D. argument-principle count on |z|=R (all zeros in disk vs real-negative ones) ==")
def winding(a, R, M=720):
    tot = mp.mpf(0); prev = None
    for j in range(M):
        phi = 2 * mp.pi * j / M
        z = R * mp.e ** (1j * phi)
        val = cheb_eval(a, 2 * z - 1)[0]
        if prev is not None:
            tot += mp.arg(val / prev)
        prev = val
    return tot / (2 * mp.pi)

for (m, beta), (a, roots) in zero_data.items():
    if (m, beta) not in [(3, mp.mpf(1)), (4, mp.mpf(1))]:
        continue
    for K in [3, 6]:
        guard(190, "D")
        if len(roots) <= K:
            continue
        R = (roots[K - 1] + roots[K]) / 2
        w = winding(a, R, 540)
        print("m=%d b=%s K=%d R=%.4f : winding=%s   (real-negative zeros with |z|<R : %d)"
              % (m, beta, K, float(R), mp.nstr(w, 8), K))
        sys.stdout.flush()

print("\nDONE elapsed %.1fs" % (time.time() - t0))
