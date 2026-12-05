# c2attack40_box.py -- box upper bound for the tail integral of the two-saddle chart, m=4.
# On each chart box (side h):  D(x) >= D(c) - |grad D(c)| r - 2 r^2,  r = sqrt(3) h / 2.
# tail = Int_{max|delta|>R} e^{-beta D} |O| d(chart),  |O| <= 1.
import time
import numpy as np
import mpmath as mp

t0 = time.time()
print("EST PEAK: 0.8 GB")
print("START", time.strftime("%H:%M:%S"))
H = 0.04
N = int(round(2 * np.pi / H))
XS = -np.pi + (np.arange(N) + 0.5) * H
X1, X2, X3 = np.meshgrid(XS, XS, XS, indexing="ij")
D4 = -(X1 + X2 + X3)
OK0 = np.abs(D4) <= np.pi
MX0 = np.maximum(np.maximum(np.abs(X1), np.abs(X2)), np.maximum(np.abs(X3), np.abs(D4)))
# sheet k=-1: eta_j = (x_j+pi)*0.75 - pi/2 in [-pi/2, pi]
E1 = (X1 + np.pi) * 0.75 - np.pi / 2
E2 = (X2 + np.pi) * 0.75 - np.pi / 2
E3 = (X3 + np.pi) * 0.75 - np.pi / 2
E4 = -(E1 + E2 + E3)
OKM = (E4 >= -np.pi / 2) & (E4 <= np.pi)
MXM = np.maximum(np.maximum(np.abs(E1), np.abs(E2)), np.maximum(np.abs(E3), np.abs(E4)))
R_ = np.sqrt(3.0) * H / 2
print("grid %d^3 = %.3e pts, EST arrays ~%.0f MB" % (N, N ** 3, N ** 3 * 8 * 12 / 1e6))


def tail_bounds(th, beta, R):
    c = np.cos(th)
    # ---------------- k = 0
    D = 4 * c - (np.cos(th + X1) + np.cos(th + X2) + np.cos(th + X3) + np.cos(th + D4))
    g1 = np.sin(th + X1) - np.sin(th + D4)
    g2 = np.sin(th + X2) - np.sin(th + D4)
    g3 = np.sin(th + X3) - np.sin(th + D4)
    gm = np.sqrt(g1 * g1 + g2 * g2 + g3 * g3)
    low = D - gm * R_ - 2.0 * R_ * R_
    w = np.exp(-beta * low)
    tail0 = float(w[OK0 & (MX0 > R)].sum()) * H ** 3
    # ---------------- k = -1
    Dm = 4 * c - (np.sin(th + E1) + np.sin(th + E2) + np.sin(th + E3) + np.sin(th + E4))
    h1 = -np.cos(th + E1) + np.cos(th + E4)
    h2 = -np.cos(th + E2) + np.cos(th + E4)
    h3 = -np.cos(th + E3) + np.cos(th + E4)
    gm2 = np.sqrt(h1 * h1 + h2 * h2 + h3 * h3)
    rm = R_ * 0.75
    lowm = Dm - gm2 * rm - 2.0 * rm * rm
    wm = np.exp(-beta * lowm)
    tailm = float(wm[OKM & (MXM > R)].sum()) * (0.75 * H) ** 3
    return tail0, tailm


def Sit(t, beta, m=4):
    tm = t / m
    t2 = (2 * mp.pi - t) / m
    delta = 2 * beta * m * mp.sin(mp.pi / m) * mp.sin((mp.pi - t) / m)
    rho = ((mp.cos(tm) / mp.cos(t2)) ** (mp.mpf(m - 1) / 2)) * mp.sin(t2) / mp.sin(tm)
    x = rho * mp.e ** (-delta)
    return float(mp.log(1 - x)), float(x), float(delta)


print("\n=== box tail bound (chart measure), m=4 ===")
for tt in (np.pi - 0.10, np.pi - 0.05, np.pi - 0.02, np.pi - 0.01):
    th = tt / 4.0
    for beta in (6.0, 10.0, 20.0, 50.0):
        G0 = (2 * np.pi / (beta * np.cos(th))) ** 1.5 / 2
        Sv, eta, delta = Sit(tt, beta)
        for R in (1.0, 1.5):
            a, b = tail_bounds(th, beta, R)
            tot = a + b
            rel = tot / (G0 * (1 - eta))
            print("  t=%.5f b=%4.1f R=%.1f | t0=%.3e tm=%.3e tot=%.3e | G0=%.4f eta=%.4f | rel=%.3e b^2ln(1+rel)=%6.2f"
                  % (tt, beta, R, a, b, tot, G0, eta, rel, beta * beta * np.log1p(rel)))
    print("  ---")
print("\nDONE %.1f s" % (time.time() - t0))
