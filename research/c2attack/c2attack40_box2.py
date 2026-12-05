# c2attack40_box2.py -- box tail bound, R = 2.0 / 2.5, extended window.
import time
import numpy as np
import mpmath as mp

t0 = time.time()
print("EST PEAK: 0.8 GB")
H = 0.04
N = int(round(2 * np.pi / H))
XS = -np.pi + (np.arange(N) + 0.5) * H
X1, X2, X3 = np.meshgrid(XS, XS, XS, indexing="ij")
D4 = -(X1 + X2 + X3)
OK0 = np.abs(D4) <= np.pi
MX0 = np.maximum(np.maximum(np.abs(X1), np.abs(X2)), np.maximum(np.abs(X3), np.abs(D4)))
E1 = (X1 + np.pi) * 0.75 - np.pi / 2
E2 = (X2 + np.pi) * 0.75 - np.pi / 2
E3 = (X3 + np.pi) * 0.75 - np.pi / 2
E4 = -(E1 + E2 + E3)
OKM = (E4 >= -np.pi / 2) & (E4 <= np.pi)
MXM = np.maximum(np.maximum(np.abs(E1), np.abs(E2)), np.maximum(np.abs(E3), np.abs(E4)))
RR = np.sqrt(3.0) * H / 2


def tail_bounds(th, beta, R):
    c = np.cos(th)
    D = 4 * c - (np.cos(th + X1) + np.cos(th + X2) + np.cos(th + X3) + np.cos(th + D4))
    gm = np.sqrt((np.sin(th + X1) - np.sin(th + D4)) ** 2 + (np.sin(th + X2) - np.sin(th + D4)) ** 2
                 + (np.sin(th + X3) - np.sin(th + D4)) ** 2)
    low = D - gm * RR - 2.0 * RR * RR
    tail0 = float(np.exp(-beta * low)[OK0 & (MX0 > R)].sum()) * H ** 3
    Dm = 4 * c - (np.sin(th + E1) + np.sin(th + E2) + np.sin(th + E3) + np.sin(th + E4))
    gm2 = np.sqrt((-np.cos(th + E1) + np.cos(th + E4)) ** 2 + (-np.cos(th + E2) + np.cos(th + E4)) ** 2
                  + (-np.cos(th + E3) + np.cos(th + E4)) ** 2)
    rm = RR * 0.75
    lowm = Dm - gm2 * rm - 2.0 * rm * rm
    tailm = float(np.exp(-beta * lowm)[OKM & (MXM > R)].sum()) * (0.75 * H) ** 3
    return tail0, tailm


def Sit(t, beta, m=4):
    tm = t / m
    t2 = (2 * mp.pi - t) / m
    delta = 2 * beta * m * mp.sin(mp.pi / m) * mp.sin((mp.pi - t) / m)
    rho = ((mp.cos(tm) / mp.cos(t2)) ** (mp.mpf(m - 1) / 2)) * mp.sin(t2) / mp.sin(tm)
    x = rho * mp.e ** (-delta)
    return float(mp.log(1 - x)), float(x)


print("\n=== box tail bound, R = 1.5 / 2.0 / 2.5 ===")
for tt in (np.pi - 0.10, np.pi - 0.05, np.pi - 0.02, np.pi - 0.01):
    th = tt / 4.0
    for beta in (6.0, 10.0, 20.0):
        G0 = (2 * np.pi / (beta * np.cos(th))) ** 1.5 / 2
        Sv, eta = Sit(tt, beta)
        line = "  t=%.5f b=%4.1f eta=%.3f | " % (tt, beta, eta)
        for R in (1.5, 2.0, 2.5):
            a, b = tail_bounds(th, beta, R)
            rel = (a + b) / (G0 * (1 - eta))
            line += "R%.1f: %6.2f  " % (R, beta * beta * np.log1p(rel))
        print(line)
    print("  ---")
print("DONE %.1f s" % (time.time() - t0))
