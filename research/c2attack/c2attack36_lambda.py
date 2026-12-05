# c2attack36_lambda.py -- global domination constant lambda(theta)
#   h_lambda(x) = c - cos(theta+x) - (lambda/2) x^2   on [-pi,pi]
#   condition (convex envelope at 0 >= 0):  h(x)/x <= h(y)/y  for all x<0<y
#   <=> lambda <= lambda*(theta) = 2 * inf_{x<0<y} [A(y)-A(x)]/(y-x),  A(t)=h_0(t)/t
# also checks the pointwise sufficient condition h(x) >= (lambda/2)x^2 + mu x.
import numpy as np

PI = np.pi


def A(t, th):
    c = np.cos(th)
    return (c - np.cos(th + t)) / t


def lam_star(th, n=1400):
    # grid on [-pi+eps,0) and (0,pi]
    eps = 1e-9
    xs = np.concatenate([-PI + np.linspace(0, 1, n) * PI, np.linspace(0, 1, n) * PI - eps * 0 + 1e-12])
    # build A values
    xg = np.linspace(-PI + 1e-6, -1e-6, n)
    yg = np.linspace(1e-6, PI - 1e-6, n)
    Ax = A(xg, th)
    Ay = A(yg, th)
    # G(x,y) = (Ay - Ax)/(y-x) ; for fixed y minimise over x, then over y
    # vectorised: matrix n x n
    G = (Ay[None, :] - Ax[:, None]) / (yg[None, :] - xg[:, None])
    m = G.min()
    idx = np.unravel_index(np.argmin(G), G.shape)
    return 2 * m, xg[idx[0]], yg[idx[1]]


def pointwise(th, lam, mu, n=4000):
    x = np.linspace(-PI, PI, n)
    c = np.cos(th)
    h = c - np.cos(th + x) - 0.5 * lam * x * x - mu * x
    return h.min()


print("theta   lambda*      x*       y*")
for th in (0.001, 0.01, 0.025, 0.05, 0.1, 0.2, 0.3, 0.5, 0.76, PI / 4):
    l, x, y = lam_star(th, 900)
    print("%.4f  %.6f  %8.4f %8.4f" % (th, l, x, y))

print("\npointwise sufficient lambda: maximise lam s.t. exists mu with h>=0")
for th in (0.025, 0.1, 0.3, 0.5, 0.76):
    best = 0.0
    bmu = 0.0
    for lam in np.arange(0.05, 1.2, 0.005):
        ok = False
        for mu in np.linspace(-2, 2, 801):
            if pointwise(th, lam, mu, 1200) >= -1e-9:
                ok = True
                break
        if ok:
            best, bmu = lam, mu
    print("theta=%.3f  lam_pointwise=%.3f  (mu=%.3f)" % (th, best, bmu))
