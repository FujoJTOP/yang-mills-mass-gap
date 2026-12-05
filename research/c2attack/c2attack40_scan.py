# c2attack40_scan.py -- box tail bound over the whole window t in [0.1, pi-0.1] plus the strip,
# R = 1.5, beta = 6,10.  Also report the I_+ sheet bound.
import time
import numpy as np
import mpmath as mp

t0 = time.time()
print("EST PEAK: 0.8 GB")
H = 0.05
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


def tb(th, beta, R):
    c = np.cos(th)
    D = 4 * c - (np.cos(th + X1) + np.cos(th + X2) + np.cos(th + X3) + np.cos(th + D4))
    gm = np.sqrt((np.sin(th + X1) - np.sin(th + D4)) ** 2 + (np.sin(th + X2) - np.sin(th + D4)) ** 2
                 + (np.sin(th + X3) - np.sin(th + D4)) ** 2)
    tail0 = float(np.exp(-beta * (D - gm * RR - 2 * RR * RR))[OK0 & (MX0 > R)].sum()) * H ** 3
    Dm = 4 * c - (np.sin(th + E1) + np.sin(th + E2) + np.sin(th + E3) + np.sin(th + E4))
    gm2 = np.sqrt((-np.cos(th + E1) + np.cos(th + E4)) ** 2 + (-np.cos(th + E2) + np.cos(th + E4)) ** 2
                  + (-np.cos(th + E3) + np.cos(th + E4)) ** 2)
    rm = RR * 0.75
    tailm = float(np.exp(-beta * (Dm - gm2 * rm - 2 * rm * rm))[OKM & (MXM > R)].sum()) * (0.75 * H) ** 3
    return tail0, tailm


def Sit(t, beta, m=4):
    tm = t / m
    t2 = (2 * mp.pi - t) / m
    delta = 2 * beta * m * mp.sin(mp.pi / m) * mp.sin((mp.pi - t) / m)
    rho = ((mp.cos(tm) / mp.cos(t2)) ** (mp.mpf(m - 1) / 2)) * mp.sin(t2) / mp.sin(tm)
    x = rho * mp.e ** (-delta)
    return float(mp.log(1 - x)), float(x)


print("\n=== R=1.5, box tail bound relative to G0(1-eta):  b^2 ln(1+rel) ===")
TS = [0.1, 0.5, 1.0, 1.5, 2.0, 2.3, 2.5, 2.7, 2.9, np.pi - 0.15, np.pi - 0.12, np.pi - 0.10]
for beta in (6.0, 10.0):
    print("  beta=%.0f" % beta)
    for tt in TS:
        th = tt / 4.0
        G0 = (2 * np.pi / (beta * np.cos(th))) ** 1.5 / 2
        Sv, eta = Sit(tt, beta)
        a, b = tb(th, beta, 1.5)
        rel = (a + b) / (G0 * (1 - eta))
        print("    t=%.4f eta=%.4f  tail=%.3e rel=%.3e  b^2ln(1+rel)=%7.2f"
              % (tt, eta, a + b, rel, beta * beta * np.log1p(rel)))
print("\nDONE %.1f s" % (time.time() - t0))
