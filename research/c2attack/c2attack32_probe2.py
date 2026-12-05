# C2ATTACK-32 probe (B): m-extremality + kernel-preservation probe
import time, sys
t0 = time.time()
print("EST PEAK: < 50 MB (mpmath scalars only)")
from mpmath import mp, mpf, cos, sin, pi, log, sqrt, fsum, besseli, nstr

def guard(lim=200.0):
    if time.time() - t0 > lim:
        print("TIME GUARD: abort %.1f s" % (time.time() - t0)); sys.exit(3)

def miller_ratios(beta, N, dps):
    mp.dps = dps
    b = mpf(beta)
    Ip = [mpf(0)] * (N + 2)
    Ip[N] = mpf(1); Ip[N + 1] = mpf(0)
    for n in range(N, 0, -1):
        Ip[n - 1] = Ip[n + 1] + (2 * mpf(n) / b) * Ip[n]
    s = Ip[0]
    return [Ip[n] / s for n in range(N + 1)]

def eval_Q(theta, w, N):
    th = mpf(theta); c1 = cos(th); s1 = sin(th)
    cs = [mpf(0)] * (N + 1); sn = [mpf(0)] * (N + 1)
    cs[0] = mpf(1); sn[0] = mpf(0)
    if N >= 1: cs[1] = c1; sn[1] = s1
    for n in range(1, N):
        cs[n + 1] = 2 * c1 * cs[n] - cs[n - 1]
        sn[n + 1] = 2 * c1 * sn[n] - sn[n - 1]
    g  = 1 + 2 * fsum([w[n] * cs[n] for n in range(1, N + 1)])
    g1 = -2 * fsum([w[n] * mpf(n) * sn[n] for n in range(1, N + 1)])
    g2 = -2 * fsum([w[n] * mpf(n * n) * cs[n] for n in range(1, N + 1)])
    L1 = g1 / g; L2 = g2 / g - L1 * L1
    return L2 - L1 * (c1 / s1)

def eval_general_cheb(theta, ccheb, N):
    """h(th) = c0 + sum_{k>=1} c_k T_k(cos th) ; returns h,h',h'',Q(h)."""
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
    return g, L1, L2, L2 - L1 * (c1 / s1)

def Q_of_cheb_grid(ccheb, ntheta, dps=35):
    mp.dps = dps
    worst = mpf(-1e9); arg = None
    for j in range(ntheta):
        th = pi * (mpf(j) + mpf('0.5')) / ntheta
        gh, L1, L2, Q = eval_general_cheb(th, ccheb, len(ccheb) + 2)
        if Q > worst: worst, arg = Q, th
    return worst, arg

# ============================== [5] 点态 Q_m 关于 m 的单调性（m=2 是否最坏）
print("\n[5] pointwise Q_m(th) at fixed theta  (beta fixed; m=2,4,6,8,10,12)")
thetas = [mpf('0.0628319'), pi / 10, pi / 3, pi / 2, 3 * pi / 4]
for beta in [mpf('0.1'), mpf(1), mpf(10), mpf(50)]:
    mp.dps = 45
    N = int(beta) + int(4 * sqrt(beta)) + 60
    r = miller_ratios(beta, N, 45)
    print("   beta = %s" % beta)
    print("     th        " + "".join(["m=%-9d" % m for m in range(2, 13, 2)]))
    for th in thetas:
        vals = []
        for m in range(2, 13):
            w = [r[n] ** m for n in range(N + 1)]
            vals.append(eval_Q(th, w, N))
        sel = [vals[0], vals[2], vals[4], vals[6], vals[8], vals[10]]
        print("     %-9s " % nstr(th, 5) + "".join(["%-11s" % nstr(v, 4) for v in sel]))
    guard()

# ================================= [6] 核保持性探测：G 凹 => G*rho 凹 ?
print("\n[6] kernel probe: G cos-concave  =>  H=G*rho_beta cos-concave ?")
G = {
 "G1=(1+u)/2        ": [mpf('0.5'), mpf('0.5')],
 "G2=((1+u)/2)^2    ": [mpf('0.375'), mpf('0.5'), mpf('0.125')],
 "G3=(1+u)^3/8      ": [mpf(5) / 16, mpf(15) / 32, mpf(3) / 16, mpf(1) / 32],
}
# (1+u)^4/16 = cos^8(th/2): c0=4.375/16, c1=7/16, c2=3.5/16, c3=1/16, c4=(1/8)/16
G["G4=(1+u)^4/16     "] = [mpf('4.375') / 16, mpf(7) / 16, mpf('3.5') / 16,
                           mpf(1) / 16, (mpf(1) / 8) / 16]

for beta in [mpf('0.5'), mpf(1), mpf('2.3'), mpf(10)]:
    mp.dps = 40
    N = int(beta) + int(4 * sqrt(beta)) + 60
    r = miller_ratios(beta, N, 40)
    print("   --- beta = %s ---" % beta)
    for name, cc in G.items():
        hh = [cc[0]] + [cc[k] * r[k] for k in range(1, len(cc))]
        w, arg = Q_of_cheb_grid(hh, 41, 35)
        wg, _ = Q_of_cheb_grid(cc, 41, 35)
        print("     %s Q_G(max)=%-12s Q_H(max)=%-14s at th=%-9s  [%s]"
              % (name, nstr(wg, 3), nstr(w, 5), nstr(arg, 4),
                 "H cos-concave" if w < 0 else "FAIL"))
    guard()

print("\n   --- two-parameter vM: G=e^{lam u}, H=I_0(R)/I_0(beta), R=sqrt(lam^2+beta^2+2 lam beta cos th)")
for lam in [mpf('0.3'), mpf(1), mpf(5), mpf(20)]:
    for beta in [mpf('0.5'), mpf(2), mpf(10)]:
        mp.dps = 40
        worst = mpf(-1e9); arg = None
        for j in range(41):
            th = pi * (mpf(j) + mpf('0.5')) / 41
            R = sqrt(lam**2 + beta**2 + 2 * lam * beta * cos(th))
            h0 = besseli(0, R)
            hp = besseli(1, R) / h0
            hpp = 1 - hp / R - hp * hp
            Rs = -lam * beta * sin(th) / R
            Rss = -lam * beta * cos(th) / R - (lam * beta * sin(th)) ** 2 / R ** 3
            L1 = hp * Rs
            L2 = hpp * Rs * Rs + hp * Rss
            Q = L2 - L1 * cos(th) / sin(th)
            if Q > worst: worst, arg = Q, th
        print("     lam=%-5s beta=%-4s  max Q = %-14s at th=%s  [%s]"
              % (lam, beta, nstr(worst, 5), nstr(arg, 4),
                 "ok" if worst < 0 else "FAIL"))
        guard()

# ---- [7] 三步：rho_2^{(b')} * rho^{(b)}
print("\n[7] H = rho_2^{(beta')} * rho^{(beta)}  (cos-concavity, no closed form)")
for bp in [mpf('0.5'), mpf('2.3'), mpf(10)]:
    for beta in [mpf('0.5'), mpf('2.3'), mpf(10)]:
        mp.dps = 40
        M = max(bp, beta)
        N = int(M) + int(4 * sqrt(M)) + 80
        rp = miller_ratios(bp, N, 40)
        rb = miller_ratios(beta, N, 40)
        cc = [mpf(1)] + [rp[k] ** 2 * rb[k] for k in range(1, N + 1)]
        w, arg = Q_of_cheb_grid(cc, 41, 40)
        print("     beta'=%-5s beta=%-5s  max Q = %-14s at th=%-9s [%s]"
              % (bp, beta, nstr(w, 5), nstr(arg, 4), "ok" if w < 0 else "FAIL"))
        guard()
print("\nDONE %.1f s" % (time.time() - t0))
