# c2attack40_probe.py -- (L1_S) m=4: R3S in the near-pi window, deficit profile D_min(M),
# and a numerical check of the constraint-chart identity (1.1).
#  g_m(t) = (2 pi)^-(m-1) Int_D e^{beta Phi} ddelta,  D = {delta in [-pi,pi]^m : sum delta in 2 pi Z}
#  -g_m'(t) = beta (2 pi)^-(m-1) Int_D O e^{beta Phi} ddelta
import time
import numpy as np
import mpmath as mp

t0 = time.time()
print("EST PEAK: 0.10 GB (N=1.2e6 x 4 float64 ~ 40 MB)")
print("START", time.strftime("%H:%M:%S"))


def guard(lim=230):
    if time.time() - t0 > lim:
        print("TIME GUARD at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


PI = mp.pi


def Bf(t, m):
    c = mp.cos(t / m)
    s = mp.sin(t / m)
    return ((m - 1) * (m - 5) / (8 * m * c)
            + (m - 1) * (m - 2) / (12 * m) * s ** 2 / c ** 3)


def ell(m):
    return -(mp.mpf(m - 1) / 2) * mp.log(2 * PI) - mp.log(m) / 2


def Sit(t, beta, m):
    tm = t / m
    t2 = (2 * PI - t) / m
    delta = 2 * beta * m * mp.sin(PI / m) * mp.sin((PI - t) / m)
    rho = ((mp.cos(tm) / mp.cos(t2)) ** (mp.mpf(m - 1) / 2)) * mp.sin(t2) / mp.sin(tm)
    x = rho * mp.e ** (-delta)
    return mp.log(1 - x), x, delta


class SF:
    """Fourier evaluation of log(-g_m') with cancellation-aware precision."""

    def __init__(self, beta, m, extra=30):
        self.b = mp.mpf(beta)
        self.m = m
        worst = float(self.b) * m * (1 - mp.cos(PI / m))
        mp.mp.dps = int(50 + worst / 2.3026 + extra)
        self.dps = mp.mp.dps
        self.b = mp.mpf(beta)
        N = int(1.75 * float(beta)) + 95
        self.N = N
        e = mp.e ** (-self.b)
        self.ih = [mp.besseli(n, self.b) * e for n in range(N + 2)]
        self.rq = [self.ih[n] ** m for n in range(N + 1)]

    def lognegderiv(self, t):
        s = mp.mpf(0)
        for n in range(1, self.N + 1):
            s += n * self.rq[n] * mp.sin(n * t)
        return self.m * self.b + mp.log(2 * s)


print("\n=== (A) m=4 :  b^2 R3S  on t in [pi-0.1, pi-0.01] ===")
print("  t=pi-a :  a = 0.10 0.09 ... 0.01")
m = 4
for bs in ("6", "10", "20", "50"):
    st = SF(bs, m)
    b = st.b
    vals = []
    for k in range(1, 11):
        a = mp.mpf(k) / 100
        t = PI - a
        c = mp.cos(t / m)
        L = st.lognegderiv(t)
        base = (b * m * c + mp.log(b) + mp.log(mp.sin(t / m))
                - mp.mpf(m - 1) / 2 * mp.log(b * c))
        Sv, x, delta = Sit(t, b, m)
        R = (L - base) - ell(m) - Bf(t, m) / b - Sv
        vals.append(float(R * b * b))
    print("  b=%-3s  " % bs + " ".join("%7.3f" % v for v in vals))
    print("         max|b^2 R3S| = %.4f   argmax a=%.2f" % (max(abs(v) for v in vals),
                                                             (1 + int(np.argmax([abs(v) for v in vals]))) / 100))
    guard()

print("\n=== (B) chart identity check, m=4, beta=0.5, t=pi-0.1 ===")
mp.mp.dps = 60
beta = mp.mpf("0.5")
t = PI - mp.mpf("0.1")
s = mp.mpf(0)
for n in range(-60, 61):
    s += mp.besseli(abs(n), beta) ** 4 * mp.e ** (1j * n * t)
print("  Fourier  g_4 =", mp.nstr(s, 12))

# Monte-Carlo over the three sheets of the delta-chart
rng = np.random.default_rng(20261130)
N = 1200000
L = np.array([[1.0, 1.0, 1.0],
              [-1.0, 1.0, 1.0],
              [0.0, -2.0, 1.0],
              [0.0, 0.0, -3.0]])
L = L / np.linalg.norm(L, axis=0, keepdims=True)
u = rng.normal(size=(N, 3))
u /= np.linalg.norm(u, axis=1, keepdims=True)
u *= (2 * np.pi) * rng.random(N)[:, None] ** (1.0 / 3.0)
eta = u @ L.T                       # sum = 0 exactly
th = float(t) / m
bb = float(beta)

acc = np.abs(eta).max(axis=1) <= np.pi
vol0 = (4.0 / 3.0 * np.pi * (2 * np.pi) ** 3) * acc.mean()


def sheet_int(delta, mask):
    phi = np.cos(th + delta).sum(axis=1)
    w = np.exp(bb * phi)
    return w[mask].mean() * (4.0 / 3.0 * np.pi * (2 * np.pi) ** 3)


# k = 0
d0 = eta[acc]
I0 = np.exp(bb * np.cos(th + d0).sum(axis=1)).mean() * vol0
# k = -1 : delta = eta - pi/2
dm = eta - np.pi / 2
accm = (np.abs(dm).max(axis=1) <= np.pi) & (np.abs(eta).max(axis=1) <= np.pi)
Sm = np.sin(th + eta[accm]).sum(axis=1)
Im = np.exp(bb * Sm).mean() * (4.0 / 3.0 * np.pi * (2 * np.pi) ** 3) * accm.mean() / accm.mean() * 0
volm = (4.0 / 3.0 * np.pi * (2 * np.pi) ** 3) * accm.mean()
Im = np.exp(bb * Sm).mean() * volm
# k = +1 : delta = eta + pi/2
dp = eta + np.pi / 2
accp = (np.abs(dp).max(axis=1) <= np.pi) & (np.abs(eta).max(axis=1) <= np.pi)
Sp = np.cos(th + dp[accp]).sum(axis=1)
volp = (4.0 / 3.0 * np.pi * (2 * np.pi) ** 3) * accp.mean()
Ip = np.exp(bb * Sp).mean() * volp
gtot = (I0 + Im + Ip) / (2 * np.pi) ** 3
print("  MC: I0=%.6g Im=%.6g Ip=%.6g  (2pi)^-3*(sum) = %.6g" % (I0, Im, Ip, gtot))
print("  [vol0=%.4f  volm=%.4f  volp=%.4f]" % (vol0, volm, volp))
guard()


def deficit0(delta, th):
    return 4 * np.cos(th) - np.cos(th + delta).sum(axis=1)


def deficitm(eta, th):
    return 4 * np.cos(th) - np.sin(th + eta).sum(axis=1)


print("\n=== (C) deficit minima D_min(M) on max|delta|=M  (theta = t/4) ===")
for tt in (np.pi - 0.10, np.pi - 0.05, np.pi - 0.02):
    th = tt / 4.0
    print("  t=%.5f  theta=%.5f" % (tt, th))
    # k=0 sheet
    d = eta[acc]
    M = np.abs(d).max(axis=1)
    D = deficit0(d, th)
    print("    k=0 :  M       D_min(sample)   count")
    for R in (0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5):
        sel = (M >= R) & (M < R + 0.1)
        if sel.sum() > 50:
            print("           %.2f     %8.4f       %d" % (R, D[sel].min(), sel.sum()))
    # k=-1 sheet
    dm = eta - np.pi / 2
    am = (np.abs(dm).max(axis=1) <= np.pi)
    Mm = np.abs(dm[am]).max(axis=1)
    Dm = deficitm(eta[am], th)
    print("    k=-1:  M       D_min(sample)")
    for R in (0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 2.5):
        sel = (Mm >= R) & (Mm < R + 0.1)
        if sel.sum() > 50:
            print("           %.2f     %8.4f       %d" % (R, Dm[sel].min(), sel.sum()))
    guard()

print("\nDONE %.1f s" % (time.time() - t0))
