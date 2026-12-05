# C2ATTACK-32 probe (F): LP-route necessary condition via Cauchy differentiation
#   L(z) = log P_m(2z-1),  z in (0,1);   LP  =>  (-1)^{n-1} L^{(n)}(z) >= 0 (log' completely monotone)
import time, sys
t0 = time.time()
print("EST PEAK: < 50 MB (mpmath complex scalars)")
from mpmath import mp, mpf, mpc, cos, sin, pi, log, sqrt, fsum, exp, nstr, acos

def guard(lim=200.0):
    if time.time() - t0 > lim:
        print("TIME GUARD abort %.1f s" % (time.time() - t0)); sys.exit(3)

def miller_ratios(beta, N, dps):
    mp.dps = dps
    b = mpf(beta)
    Ip = [mpf(0)] * (N + 2)
    Ip[N] = mpf(1); Ip[N + 1] = mpf(0)
    for n in range(N, 0, -1):
        Ip[n - 1] = Ip[n + 1] + (2 * mpf(n) / b) * Ip[n]
    s = Ip[0]
    return [Ip[n] / s for n in range(N + 1)]

def make_L(w, N, dps):
    mp.dps = dps
    def L(z):
        u = 2 * z - 1
        th = acos(u)
        c1 = cos(th); s1 = sin(th)
        cs = [mpc(0)] * (N + 1); sn = [mpc(0)] * (N + 1)
        cs[0] = mpc(1); sn[0] = mpc(0)
        cs[1] = c1; sn[1] = s1
        for n in range(1, N):
            cs[n + 1] = 2 * c1 * cs[n] - cs[n - 1]
            sn[n + 1] = 2 * c1 * sn[n] - sn[n - 1]
        g = 1 + 2 * fsum([w[n] * cs[n] for n in range(1, N + 1)])
        return log(g)
    return L

def cauchy_derivs(L, z0, r, M, nmin, nmax):
    """n!/(2 pi i) oint L(z)/(z-z0)^{n+1} dz over circle radius r, M points."""
    mp.dps = mp.dps
    out = {}
    vals = [L(z0 + r * exp(2j * mp.pi * mpf(j) / M)) for j in range(M)]
    for n in range(nmin, nmax + 1):
        s = mpc(0)
        for j in range(M):
            zz = z0 + r * exp(2j * mp.pi * mpf(j) / M)
            s += vals[j] / (zz - z0) ** (n + 1)
        out[n] = s * (2 * mp.pi * 1j / M) * mp.factorial(n) / (2 * mp.pi * 1j)
    return out

print("\n[F] LP-route necessary condition: (-1)^(n-1) L^{(n)}(z) > 0 ?  (L=log P_m(2z-1))")
print("    Cauchy differentiation on |z-z0|=0.15, M=96, dps=40.  m=2 MUST pass (control: LP known).")
for beta in [mpf(1), mpf(5)]:
    for m in [2, 3, 4]:
        dps = 45
        mp.dps = dps
        N = int(beta) + int(4 * sqrt(beta)) + 80
        r = miller_ratios(beta, N, dps)
        w = [r[n] ** m for n in range(N + 1)]
        L = make_L(w, N, dps)
        for z0 in [mpf('0.4'), mpf('0.6')]:
            d = cauchy_derivs(L, mpc(z0), mpf('0.15'), 96, 1, 5)
            signs = []
            ok = True
            for n in range(1, 6):
                v = d[n].real * (-1) ** (n - 1)
                signs.append("%.3e" % float(v))
                if v <= 0: ok = False
            print("   beta=%-4s m=%d z0=%-4s  n=1..5: %s  [%s]"
                  % (beta, m, z0, "  ".join(signs), "PASS" if ok else "*** FAIL ***"))
            guard()
        guard()
print("\nDONE %.1f s" % (time.time() - t0))
