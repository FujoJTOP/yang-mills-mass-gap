# c2attack40_tail.py -- true tail sizes on the constraint chart (m=4), k=0 and k=-1 sheets.
# chart measure: g_m = (2 pi)^-(m-1) Int_chart,  d(chart) = ddelta_1 ddelta_2 ddelta_3.
import time
import numpy as np

t0 = time.time()
print("EST PEAK: 0.20 GB")
print("START", time.strftime("%H:%M:%S"))

rng = np.random.default_rng(20261130)
L = np.array([[1.0, 1.0, 1.0],
              [-1.0, 1.0, 1.0],
              [0.0, -2.0, 1.0],
              [0.0, 0.0, -3.0]])
L = L / np.linalg.norm(L, axis=0, keepdims=True)
SQ = np.sqrt(4.0)  # d(sigma)/d(chart) = sqrt(m)

N = 1500000
u = rng.normal(size=(N, 3))
u /= np.linalg.norm(u, axis=1, keepdims=True)
u *= (2 * np.pi) * rng.random(N)[:, None] ** (1.0 / 3.0)
eta = u @ L.T          # sum eta = 0 exactly; each |eta_j| <= pi for accepted
BALL = (4.0 / 3.0 * np.pi * (2 * np.pi) ** 3)
acc0 = np.abs(eta).max(axis=1) <= np.pi
d0 = eta[acc0]
vol0 = BALL * acc0.mean() / SQ     # chart-measure volume of H_0
print("vol0(chart)=%.4f   (exact 16pi^3/3=%.4f)" % (vol0, 16 * np.pi ** 3 / 3))

# k=-1 sheet: delta = eta - pi/2, eta in H_0 and eta_j >= -pi/2 (i.e. |eta_j-pi/2|<=pi)
accm = np.abs(eta - np.pi / 2).max(axis=1) <= np.pi
etam = eta[accm]
volm = BALL * accm.mean() / SQ
print("volm(chart)=%.4f" % volm)


def stats(th, beta, R=1.0):
    c = np.cos(th)
    out = {}
    # ---- k=0
    phi = np.cos(th + d0).sum(axis=1)
    w = np.exp(beta * (phi - 4 * c))
    M = np.abs(d0).max(axis=1)
    core = M <= R
    Itot = w.mean() * vol0
    Icore = w[core].sum() / w.size * vol0
    out['k0_tot'] = Itot
    out['k0_core'] = Icore
    out['k0_tail'] = Itot - Icore
    # ---- k=-1 : Phi = sum sin(th+eta) ; saddle at eta=0
    phim = np.sin(th + etam).sum(axis=1)
    wm = np.exp(beta * (phim - 4 * c))
    Mm = np.abs(etam).max(axis=1)
    corem = Mm <= R
    Itotm = wm.mean() * volm
    Icorem = wm[corem].sum() / wm.size * volm
    out['k1_tot'] = Itotm
    out['k1_core'] = Icorem
    out['k1_tail'] = Itotm - Icorem
    return out


print("\n=== true integrals (chart measure), main Gaussian = (2pi/(b c))^1.5 / 2 ===")
for tt in (np.pi - 0.10, np.pi - 0.05, np.pi - 0.02, 2.6, 2.4, 2.3):
    th = tt / 4.0
    c = np.cos(th)
    for beta in (6.0, 20.0):
        G0 = (2 * np.pi / (beta * c)) ** 1.5 / 2
        s = stats(th, beta, 1.0)
        s05 = stats(th, beta, 0.5)
        print("  t=%.4f th=%.4f b=%4.1f  G0=%.4f | k0: tot=%.3f tail(1)=%.4f tail(.5)=%.4f"
              % (tt, th, beta, G0, s['k0_tot'], s['k0_tail'], s05['k0_tail']))
        print("                                          | k-1: tot=%.3f tail(1)=%.4f tail(.5)=%.4f"
              % (s['k1_tot'], s['k1_tail'], s05['k1_tail']))
print("\nDONE %.1f s" % (time.time() - t0))
