# C2ATTACK-32 probe (A): convention / cos-concavity scan / m=2 checks
# AGENTS.md 7.6: 本脚本无大数组；峰值 < 50 MB。时间守卫 220 s。
import time, sys
t0 = time.time()
print("EST PEAK: < 50 MB (mpmath scalars only, no arrays)")

from mpmath import mp, mpf, cos, sin, pi, log, sqrt, fsum, besseli, nstr, quad

def guard(lim=220.0):
    if time.time() - t0 > lim:
        print("TIME GUARD: abort at %.1f s" % (time.time() - t0))
        sys.exit(3)

# ---------------------------------------------------------------- utilities
def miller_ratios(beta, N, dps):
    """r_n = I_n(beta)/I_0(beta) via Miller backward recurrence (stable)."""
    mp.dps = dps
    b = mpf(beta)
    Ip = [mpf(0)] * (N + 2)
    Ip[N] = mpf(1)
    Ip[N + 1] = mpf(0)
    for n in range(N, 0, -1):
        Ip[n - 1] = Ip[n + 1] + (2 * mpf(n) / b) * Ip[n]
    s = Ip[0]
    return [Ip[n] / s for n in range(N + 1)]


def eval_series(theta, w, N):
    """g = sum_{n in Z} w_|n| e^{in th}; returns g, g', g'', plus L',L'',Q."""
    th = mpf(theta)
    c1 = cos(th); s1 = sin(th)
    cs = [mpf(0)] * (N + 1); sn = [mpf(0)] * (N + 1)
    cs[0] = mpf(1); sn[0] = mpf(0)
    if N >= 1:
        cs[1] = c1; sn[1] = s1
    for n in range(1, N):
        cs[n + 1] = 2 * c1 * cs[n] - cs[n - 1]
        sn[n + 1] = 2 * c1 * sn[n] - sn[n - 1]
    g  = 1 + 2 * fsum([w[n] * cs[n] for n in range(1, N + 1)])
    g1 = -2 * fsum([w[n] * mpf(n) * sn[n] for n in range(1, N + 1)])
    g2 = -2 * fsum([w[n] * mpf(n * n) * cs[n] for n in range(1, N + 1)])
    L1 = g1 / g
    L2 = g2 / g - L1 * L1
    Q = L2 - L1 * (c1 / s1)          # = sin^2(theta) * (log P_m)''(u)
    return g, L1, L2, Q


def pick_N(beta, m, dps):
    """N large enough that w_N = r_N^m is negligible; also N>beta for Miller."""
    mp.dps = dps
    N = int(beta) + int(4 * sqrt(mpf(beta))) + 60
    N = max(N, 60)
    N = min(N, 420)
    return N


# ============================================================ [0] Miller 自检
print("\n[0] Miller backward recurrence vs mpmath.besseli")
for beta, dps in [(mpf(1), 50), (mpf(5), 50), (mpf(20), 50), (mpf(50), 60)]:
    mp.dps = dps
    N = int(beta) + 60
    r = miller_ratios(beta, N, dps)
    I0 = besseli(0, beta)
    worst = mpf(0)
    for n in [1, 2, 3, 5, 10, 20, 40, 60, int(beta) + 30]:
        if 1 <= n <= N:
            d = abs(r[n] - besseli(n, beta) / I0)
            worst = max(worst, d)
    print("   beta=%-6s N=%-4d max|r_n - I_n/I_0| = %s" % (beta, N, nstr(worst, 5)))
guard()

# ================================================== [1] 口径：P_m 与 rho_m
print("\n[1] convention: P_m(cos th) vs rho_m")
print("   (1a) m=2: P_2 closed form I_0(2b cos(th/2))/I_0(b)^2  vs  series sum")
for beta in [mpf(1), mpf('2.3'), mpf(10)]:
    mp.dps = 40
    N = 160
    r = miller_ratios(beta, N, 40)
    w2 = [r[n] ** 2 for n in range(N + 1)]
    I0b = besseli(0, beta)
    for th in [mpf('0.3'), mpf(1), mpf(2), mpf(3), mpf('2.9')]:
        g = eval_series(th, w2, N)[0]
        cf = besseli(0, 2 * beta * cos(th / 2)) / I0b ** 2
        print("     beta=%-4s th=%-4s series=%-22s closed=%-22s rel=%s"
              % (beta, th, nstr(g, 8), nstr(cf, 8), nstr(abs(g - cf) / abs(cf), 3)))
    guard()

print("\n   (1b) m=3: series vs direct numerical convolution rho_3 = rho_2 * rho_1")
for beta in [mpf(1), mpf('2.3')]:
    mp.dps = 30
    N = 140
    r = miller_ratios(beta, N, 30)
    w3 = [r[n] ** 3 for n in range(N + 1)]
    I0b = besseli(0, beta)
    def rho1(x):
        return besseli(0, 0) if False else mp.e ** (beta * cos(x)) / (2 * pi * I0b)
    def rho2(x):
        return besseli(0, 2 * beta * cos(x / 2)) / (2 * pi * I0b ** 2)
    for th in [mpf('0.7'), mpf('1.6'), mpf('2.6')]:
        g = eval_series(th, w3, N)[0]
        p_series = g / (2 * pi)                       # = rho_3 from P_m=2*pi*rho_m
        conv = quad(lambda ph: rho2(th - ph) * rho1(ph), [0, 2 * pi])
        print("     beta=%-4s th=%-4s rho3(series)=%-22s rho2*rho1=%-22s rel=%s"
              % (beta, th, nstr(p_series, 8), nstr(conv, 8),
                 nstr(abs(p_series - conv) / abs(conv), 3)))
    guard()

print("\n   (1c) literal convention  sum_{n>=0} c_n T_n  vs  (1+P_m)/2   (c_n=(I_n/I_0)^m)")
mp.dps = 40
beta = mpf(1)
N = 120
r = miller_ratios(beta, N, 40)
for m in [2, 3]:
    w = [r[n] ** m for n in range(N + 1)]
    for th in [mpf(1), mpf(2)]:
        c1 = cos(th)
        cs = [mpf(1), c1]
        for n in range(1, N):
            cs.append(2 * c1 * cs[n] - cs[n - 1])
        lit = fsum([w[n] * cs[n] for n in range(0, N + 1)])       # sum_{n>=0}
        full = 1 + 2 * fsum([w[n] * cs[n] for n in range(1, N + 1)])  # sum_{n in Z}
        print("     m=%d th=%s   literal=%-22s  (1+sumZ)/2=%-22s  diff=%s"
              % (m, th, nstr(lit, 8), nstr((1 + full) / 2, 8), nstr(lit - (1 + full) / 2, 3)))
guard()

# ======================================== [2] 主扫描：Q_m(theta) <= 0 ?
print("\n[2] main scan: Q_m(th) = L''-L'cot(th)  [ <=0 <=> (log P_m)''(u)<=0 ]")
print("   beta      m    N   dps   max Q            at th        max L''")
worst_all = (mpf(-1), None)

def scan(beta, m, ntheta=25, dps=None, label=""):
    global worst_all
    if dps is None:
        dps = min(90, 28 + int(2.3 * float(beta) / m))
        dps = max(dps, 28)
    mp.dps = dps
    N = pick_N(beta, m, dps)
    r = miller_ratios(beta, N, dps)
    w = [r[n] ** m for n in range(N + 1)]
    # guard against truncation
    tail = abs(w[N]) * N
    mx = None; mxth = None; mxL2 = mpf(-1e9)
    for j in range(ntheta):
        th = pi * (mpf(j) + mpf('0.5')) / ntheta
        g, L1, L2, Q = eval_series(th, w, N)
        if mx is None or Q > mx:
            mx, mxth = Q, th
        mxL2 = max(mxL2, L2)
        if Q > worst_all[0]:
            worst_all = (Q, (beta, m, th, dps))
    print("   %-8s %-4d %-4d %-4d  %-16s %-12s %-12s %s"
          % (beta, m, N, dps, nstr(mx, 6), nstr(mxth, 6), nstr(mxL2, 6),
             ("TAILWARN" if tail > mpf('1e-30') else "")))
    return mx

rect_b = [mpf('0.1'), mpf('0.5'), mpf(1), mpf('2.3'), mpf(5), mpf(10), mpf(20), mpf(50)]
rect_m = [1, 2, 3, 4, 6, 9, 16, 36]
for beta in rect_b:
    for m in rect_m:
        scan(beta, m)
        guard()
print("   --- diagonal beta=m (needs few digits) ---")
for v in [5, 10, 20, 50, 100]:
    scan(mpf(v), v, dps=32)
    guard()
print("   --- small beta ---")
for beta in [mpf('0.01'), mpf('0.03')]:
    for m in [1, 2, 3, 5, 10]:
        scan(beta, m, dps=32)
        guard()
print("   --- fine: beta=50,m=3 (nt=61) ; beta=20,m=3 (nt=41) ; beta=0.1,m=2 (nt=41) ---")
scan(mpf(50), 3, ntheta=61, dps=75)
scan(mpf(20), 3, ntheta=41, dps=50)
scan(mpf('0.1'), 2, ntheta=41, dps=30)
print("   WORST over all rows: Q=%s at (beta,m,th,dps)=%s"
      % (nstr(worst_all[0], 8), worst_all[1]))
guard()

# ============================================== [3] m=2: Bessel 不等式核对
print("\n[3] m=2 Bessel inequality  2h(z) >= z(1-h(z)^2),  h=I_1/I_0")
mp.dps = 40
best = None; bestz = None
for i in range(241):
    z = mpf(10) ** (-2 + 5 * mpf(i) / 240)
    h = besseli(1, z) / besseli(0, z)
    hp = 1 - h / z - h * h
    phi = 2 * h - z * (1 - h * h)
    ratio = phi / (2 * h)
    if best is None or ratio < best:
        best, bestz = ratio, z
print("   min over z in [1e-2,1e3] of  (2h - z(1-h^2))/(2h) = %s  at z=%s"
      % (nstr(best, 6), nstr(bestz, 6)))
print("   (h'(z)=1-h/z-h^2 used; min>=0 <=> inequality holds; ->0 as z->0)")

print("\n   (3b) product formula  I_0(w) = prod_k (1 + w^2/j_{0,k}^2)  (J_0 zeros)")
try:
    from scipy.special import jn_zeros
    j0 = jn_zeros(0, 320)
    print("      scipy OK, first zero = %.10f" % j0[0])
    for w in [mpf('0.5'), mpf(2), mpf(5)]:
        prod = mpf(1)
        for jk in j0:
            prod *= (1 + (w / mpf(jk)) ** 2)
        print("      w=%-4s prod_320=%-22s I_0(w)=%-22s rel=%s"
              % (w, nstr(prod, 10), nstr(besseli(0, w), 10),
                 nstr(abs(prod - besseli(0, w)) / besseli(0, w), 3)))
except Exception as e:
    print("      TOOL-FAIL(scipy): %r" % (e,))
guard()

# ================================================ [4] theta-凹性 (对照, 不是靶)
print("\n[4] theta-concavity L''<=0 on (0,pi)?  (NOT the target; control only)")
for beta, m in [(mpf(1), 1), (mpf(1), 2), (mpf(1), 3), (mpf(10), 2), (mpf(10), 4), (mpf(10), 9)]:
    scan(beta, m, ntheta=25, dps=40)
print("\nDONE in %.1f s" % (time.time() - t0))
