# C2ATTACK-32 probe (D): kernel-preservation stress test (G with negative Chebyshev coeffs)
import time, sys
t0 = time.time()
print("EST PEAK: < 50 MB (mpmath scalars only)")
from mpmath import mp, mpf, cos, sin, pi, log, sqrt, fsum, besseli, nstr

def guard(lim=180.0):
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

def eval_general_cheb(theta, ccheb, N):
    th = mpf(theta); c1 = cos(th); s1 = sin(th)
    cs = [mpf(0)] * (N + 2); sn = [mpf(0)] * (N + 2)
    cs[0] = mpf(1); sn[0] = mpf(0)
    cs[1] = c1; sn[1] = s1
    for n in range(1, N + 1):
        cs[n + 1] = 2 * c1 * cs[n] - cs[n - 1]
        sn[n + 1] = 2 * c1 * sn[n] - sn[n - 1]
    K = min(len(ccheb) - 1, N)
    g  = ccheb[0] + fsum([ccheb[k] * cs[k] for k in range(1, K + 1)])
    g1 = -fsum([ccheb[k] * mpf(k) * sn[k] for k in range(1, K + 1)])
    g2 = -fsum([ccheb[k] * mpf(k * k) * cs[k] for k in range(1, K + 1)])
    L1 = g1 / g; L2 = g2 / g - L1 * L1
    return g, L2 - L1 * (c1 / s1)

def Qmax(ccheb, ntheta=61, dps=40):
    mp.dps = dps
    worst = mpf(-1e9); arg = None; ming = None
    for j in range(ntheta):
        th = pi * (mpf(j) + mpf('0.5')) / ntheta
        g, Q = eval_general_cheb(th, ccheb, len(ccheb) + 2)
        if Q > worst: worst, arg = Q, th
        if ming is None or g < ming: ming = g
    return worst, arg, ming

print("\n[D] stress: G = c0+c1T1+c2T2 with c2<0 (cos-concave, G>0 on [-1,1]); H=G*rho_beta")
cases = {
 "G5  = 1.4+0.5T1-0.4T2": [mpf('1.4'), mpf('0.5'), mpf('-0.4')],
 "G10 = 1.0+0.4T1-0.2T2": [mpf('1.0'), mpf('0.4'), mpf('-0.2')],
 "G12 = 1.0+0.2T1-0.5T2": [mpf('1.0'), mpf('0.2'), mpf('-0.5')],
 "G9  = 1.5-0.3T1-0.3T2": [mpf('1.5'), mpf('-0.3'), mpf('-0.3')],
}
for name, cc in cases.items():
    wg, ag, mg = Qmax(cc)
    print("  %s : G min=%-10s Q_G(max)=%-11s [G %s]"
          % (name, nstr(mg, 5), nstr(wg, 5), "cos-concave" if wg < 0 else "NOT cos-concave"))
    for beta in [mpf('0.3'), mpf(1), mpf('2.3'), mpf(10)]:
        mp.dps = 40
        N = int(beta) + int(4 * sqrt(beta)) + 70
        r = miller_ratios(beta, N, 40)
        hh = [cc[0]] + [cc[k] * r[k] for k in range(1, len(cc))]
        w, arg, mg2 = Qmax(hh)
        print("      beta=%-5s H min=%-10s Q_H(max)=%-14s at th=%-8s [%s]"
              % (beta, nstr(mg2, 5), nstr(w, 5), nstr(arg, 4),
                 "H cos-concave" if w < 0 else "*** FAIL ***"))
    guard()
print("\nDONE %.1f s" % (time.time() - t0))
