# c2attack40_box5.py -- box bound with enlarged chart masks so that boxes straddling the
# chart boundary |delta_j|=pi are included (conservative over-count).
import time
import numpy as np
import mpmath as mp

t0 = time.time()
print("EST PEAK: 1.0 GB")


def build(H):
    N = int(round(2 * np.pi / H))
    XS = -np.pi + (np.arange(N) + 0.5) * H
    X1, X2, X3 = np.meshgrid(XS, XS, XS, indexing="ij")
    D4 = -(X1 + X2 + X3)
    OK0 = np.abs(D4) <= np.pi + H / 2
    MX0 = np.maximum(np.maximum(np.abs(X1), np.abs(X2)), np.maximum(np.abs(X3), np.abs(D4)))
    E1 = (X1 + np.pi) * 0.75 - np.pi / 2
    E2 = (X2 + np.pi) * 0.75 - np.pi / 2
    E3 = (X3 + np.pi) * 0.75 - np.pi / 2
    E4 = -(E1 + E2 + E3)
    OKM = (E4 >= -np.pi / 2 - 0.75 * H / 2) & (E4 <= np.pi + 0.75 * H / 2)
    MXM = np.maximum(np.maximum(np.abs(E1), np.abs(E2)), np.maximum(np.abs(E3), np.abs(E4)))
    return H, X1, X2, X3, D4, OK0, MX0, E1, E2, E3, E4, OKM, MXM


def tb(G, th, beta, R):
    H, X1, X2, X3, D4, OK0, MX0, E1, E2, E3, E4, OKM, MXM = G
    RR = np.sqrt(3.0) * H / 2
    c = np.cos(th)
    D = 4 * c - (np.cos(th + X1) + np.cos(th + X2) + np.cos(th + X3) + np.cos(th + D4))
    gm = np.sqrt((np.sin(th + X1) - np.sin(th + D4)) ** 2 + (np.sin(th + X2) - np.sin(th + D4)) ** 2
                 + (np.sin(th + X3) - np.sin(th + D4)) ** 2)
    t0_ = float(np.exp(-beta * (D - gm * RR - 2 * RR * RR))[OK0 & (MX0 > R - H / 2)].sum()) * H ** 3
    Dm = 4 * c - (np.sin(th + E1) + np.sin(th + E2) + np.sin(th + E3) + np.sin(th + E4))
    gm2 = np.sqrt((-np.cos(th + E1) + np.cos(th + E4)) ** 2 + (-np.cos(th + E2) + np.cos(th + E4)) ** 2
                  + (-np.cos(th + E3) + np.cos(th + E4)) ** 2)
    rm = RR * 0.75
    tm_ = float(np.exp(-beta * (Dm - gm2 * rm - 2 * rm * rm))[OKM & (MXM > R - 0.75 * H / 2)].sum()) * (0.75 * H) ** 3
    return t0_ + tm_


def Sit(t, beta, m=4):
    tm = t / m
    t2 = (2 * mp.pi - t) / m
    delta = 2 * beta * m * mp.sin(mp.pi / m) * mp.sin((mp.pi - t) / m)
    rho = ((mp.cos(tm) / mp.cos(t2)) ** (mp.mpf(m - 1) / 2)) * mp.sin(t2) / mp.sin(tm)
    x = rho * mp.e ** (-delta)
    return float(mp.log(1 - x)), float(x)


print("\n=== enlarged masks, R=1.5 ===")
for H in (0.05, 0.04):
    G = build(H)
    print("  --- h=%.2f ---" % H)
    for tt in (np.pi - 0.10, np.pi - 0.05, np.pi - 0.02, np.pi - 0.01):
        th = tt / 4.0
        line = "  t=%.5f | " % tt
        for beta in (6.0, 10.0, 20.0):
            G0 = (2 * np.pi / (beta * np.cos(th))) ** 1.5 / 2
            Sv, eta = Sit(tt, beta)
            rel = tb(G, th, beta, 1.5) / (G0 * (1 - eta))
            line += "b=%.0f:%.2f  " % (beta, beta * beta * np.log1p(rel))
        print(line)
    del G
print("DONE %.1f s" % (time.time() - t0))
