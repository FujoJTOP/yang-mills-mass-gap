# C2ATTACK-32 probe (E): test the LP-route necessary condition:
#   log P_m(2z-1) has (log)' completely monotone in z  <=>  (-1)^{n-1} L^{(n)}(z) >= 0
import time, sys
t0 = time.time()
print("EST PEAK: < 50 MB (mpmath scalars only)")
from mpmath import mp, mpf, cos, sin, pi, log, sqrt, fsum, besseli, nstr, diff, acos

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

print("\n[E] LP-route necessary condition: (-1)^(n-1) d^n/dz^n log P_m(2z-1) >= 0 ?")
print("    (m=2 must PASS: log P_2 = sum_k log(1+z/a_k))")
for beta in [mpf(1), mpf(5)]:
    mp.dps = 40
    N = int(beta) + int(4 * sqrt(beta)) + 80
    r = miller_ratios(beta, N, 40)
    for m in [2, 3, 4]:
        w = [r[n] ** m for n in range(N + 1)]
        def Lz(z, w=w, N=N):
            mp.dps = 60
            u = 2 * z - 1
            th = acos(u)
            c1 = cos(th); s1 = sin(th)
            cs = [mpf(0)] * (N + 1); sn = [mpf(0)] * (N + 1)
            cs[0] = mpf(1); sn[0] = mpf(0)
            cs[1] = c1; sn[1] = s1
            for n in range(1, N):
                cs[n + 1] = 2 * c1 * cs[n] - cs[n - 1]
                sn[n + 1] = 2 * c1 * sn[n] - sn[n - 1]
            g = 1 + 2 * fsum([w[n] * cs[n] for n in range(1, N + 1)])
            return log(g)
        print("   beta=%s m=%d" % (beta, m))
        for z in [mpf('0.2'), mpf('0.5'), mpf('0.8')]:
            vals = []
            ok = True
            for n in range(1, 6):
                d = diff(Lz, z, n)
                sgn = d * (-1) ** (n - 1)
                vals.append(("%.2e" % float(sgn)))
                if sgn <= 0: ok = False
            print("      z=%-4s  (-1)^{n-1}L^{(n)}, n=1..5: %s   %s"
                  % (z, "  ".join(vals), "PASS" if ok else "*** FAIL ***"))
            guard()
        guard()
print("\nDONE %.1f s" % (time.time() - t0))
