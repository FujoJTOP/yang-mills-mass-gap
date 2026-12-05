# c2attack36_fft.py -- (L1)/(L2) numerics via the STABLE convolution recursion
#   g_1 = phi = e^{beta cos t};  g_{k+1} = g_k * phi  (circle convolution)
#   G_k := e^{-k beta} g_k  =>  G_{k+1}(t) = int_T e^{beta(cos u -1)} G_k(t-u) du
#   log(-g_m'(t)) = m beta + log(-G_m'(t)),  R_m(s) = G_m'(pi-s)/G_m'(s)
# No cancellation anywhere (all integrands positive).  Spectral (FFT) accuracy.
import time
import numpy as np
import mpmath as mp

np.set_printoptions(precision=12)
t0 = time.time()
print("EST PEAK: %.3f GB" % (2 * 32768 * 8 * 6 / 1e9))
print("START", time.strftime("%H:%M:%S"))
PI = np.pi


def guard(tag="", lim=230):
    if time.time() - t0 > lim:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


N = 1 << 15
dt = 2 * PI / N
tt = (np.arange(N) - N // 2) * dt
# FFT grid convention: index j <-> t_j = j*dt on [0,2pi)
tj = np.arange(N) * dt


def kernel(beta):
    return np.exp(beta * (np.cos(tj) - 1.0))


def Gfun(beta, m):
    """return G_m, G_m' on the grid (index j <-> t_j in [0,2pi))"""
    G = np.exp(beta * (np.cos(tj) - 1.0))
    K = np.exp(beta * (np.cos(tj) - 1.0))
    FK = np.fft.rfft(K)
    for k in range(1, m):
        # g_{k+1} = (1/2pi) * (g_k * phi)  on the circle
        G = np.fft.irfft(np.fft.rfft(G) * FK, N) * (dt / (2 * PI))
    # spectral derivative
    n = np.fft.rfftfreq(N, d=1.0 / N)  # integer modes 0..N/2
    iw = 1j * n
    Gd = np.fft.irfft(np.fft.rfft(G) * iw, N)
    return G, Gd


def at(f, t):
    """evaluate periodic grid function at t (spectral interpolation)"""
    j = t / dt
    j0 = int(np.floor(j))
    w = j - j0
    return (1 - w) * f[j0 % N] + w * f[(j0 + 1) % N]


def lag(f, t, h=1e-3):
    """4th-order periodic Lagrange interpolation"""
    j = t / dt
    j0 = int(np.floor(j))
    xs = (np.arange(j0 - 2, j0 + 4) * dt)
    ys = f[np.arange(j0 - 2, j0 + 4) % N]
    x = t

    tot = 0.0
    for a in range(6):
        p = 1.0
        for b in range(6):
            if b != a:
                p *= (x - xs[b]) / (xs[a] - xs[b])
        tot += p * ys[a]
    return tot


def lognegderiv(beta, m, t):
    G, Gd = Gfun(beta, m)
    v = -lag(Gd, t)
    return m * beta + np.log(v)


def Bf(t, m):
    c = np.cos(t / m)
    s = np.sin(t / m)
    return (m - 1) * (m - 5) / (8 * m * c) + (m - 1) * (m - 2) / (12 * m) * s ** 2 / c ** 3


def ell(m):
    return -(m - 1) / 2 * np.log(2 * PI) - 0.5 * np.log(m)


def Dphi(s, m):
    return 2 * m * np.sin(PI / (2 * m)) * np.sin((PI / 2 - s) / m)


# ---------- validation: m=2 exact  ----------
print("\n=== validation: m=2 vs exact I_0(2 beta cos(t/2)) ===")
for beta in (6.0, 20.0, 50.0):
    G, Gd = Gfun(beta, 2)
    for t in (0.4, 1.1, 2.0, 3.0):
        ex = mp.e ** (-2 * beta) * mp.besseli(0, 2 * beta * mp.cos(t / 2))
        num = lag(G, t)
        exd = -beta * mp.sin(t / 2) * mp.e ** (-2 * beta) * mp.besseli(1, 2 * beta * mp.cos(t / 2))
        numd = lag(Gd, t)
        print("  beta=%-5s t=%-5s G relerr=%-12s Gd relerr=%-12s"
              % (beta, t, mp.nstr(abs((mp.mpf(num) - ex) / ex), 4),
                 mp.nstr(abs((mp.mpf(numd) - exd) / exd), 4)))
    guard("val")

# ---------- (A) L1 table ----------
print("\n=== (A) L1: D = log(-g') - [main];  R3 = D - ell - B/beta ===")
TS = [0.1, PI / 10, PI / 4, PI / 2, 3 * PI / 4, PI - 0.31416, PI - 0.1]
for m in (4, 9, 16):
    print("\n--- m=%d  ell=%s ---" % (m, ell(m)))
    for beta in (6.0, 10.0, 50.0, 200.0, 1000.0):
        G, Gd = Gfun(beta, m)
        rows = []
        for t in TS:
            v = -lag(Gd, t)
            L = m * beta + np.log(v)
            c = np.cos(t / m)
            base = (m * beta * c + np.log(beta) + np.log(np.sin(t / m))
                    - (m - 1) / 2 * np.log(beta * c))
            D = L - base
            R3 = D - ell(m) - Bf(t, m) / beta
            rows.append((t, D - ell(m), R3 * beta * beta))
        print(" beta=%-7s " % beta + "  ".join("t=%.3f:%.3e" % (r[0], r[2]) for r in rows))
        print("           max|b^2 R3| = %.6g" % max(abs(r[2]) for r in rows))
        guard("A")

# ---------- (B) L2: a and layer ----------
print("\n=== (B) L2: log R_m(0) = -beta Dphi(0)+log beta+a ; a_formula ===")
for m in (4, 9, 16):
    af = np.log(2 * m * np.sin(PI / m) ** 2) - (m - 1) / 2 * np.log(np.cos(PI / m))
    print("\n--- m=%d  a_formula=%.12f ---" % (m, af))
    for beta in (10.0, 20.0, 50.0, 200.0, 1000.0):
        G, Gd = Gfun(beta, m)
        # g'' = d/dt of Gd ; use FFT derivative of Gd
        n = np.fft.rfftfreq(N, d=1.0 / N)
        Gdd = np.fft.irfft(np.fft.rfft(G) * (1j * n) ** 2, N)
        g0 = -lag(Gdd, 0.0)
        gp = -lag(Gdd, PI)
        logR = np.log(abs(gp)) - np.log(abs(g0))
        D2 = logR + beta * Dphi(0.0, m) - np.log(beta)
        print("  beta=%-7s logR=%-16.8f a_num=%-14.10f a_num-a=%.3e"
              % (beta, logR, D2, D2 - af))
        guard("B")

print("\n=== (C) layer: Lambda(zeta/beta) vs -exp(-2 zeta sin(pi/m))/(2 beta) ===")
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    for beta in (20.0, 100.0):
        h = 1e-4 * beta
        Gp, Gpd = Gfun(beta + h, m)
        Gm, Gmd = Gfun(beta - h, m)
        out = []
        for z in (0.001, 0.3, 1.0, 2.0, 3.0, 5.0, 8.0):
            s = z / beta
            # R(s) = G'(pi-s)/G'(s)
            Rp = (-lag(Gpd, PI - s)) / (-lag(Gpd, s))
            Rm_ = (-lag(Gmd, PI - s)) / (-lag(Gmd, s))
            dlogR = (np.log(Rp) - np.log(Rm_)) / (2 * h)
            Delta = -dlogR
            Lam = (Delta - Dphi(s, m)) / (2 * np.cos(s))
            pred = -np.exp(-2 * z * np.sin(PI / m)) / (2 * beta)
            out.append((z, Lam, pred))
        for z, Lam, pred in out:
            print("  beta=%-6s zeta=%-6s Lam=%-15.8e pred=%-15.8e ratio=%8.4f"
                  % (beta, z, Lam, pred, Lam / pred))
        guard("C")

print("\nDONE %.1f s" % (time.time() - t0))
