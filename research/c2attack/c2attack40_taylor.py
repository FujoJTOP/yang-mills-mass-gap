# c2attack40_taylor.py -- numerical value of the Taylor + truncation remainder of the main
# saddle on the chart core max|delta|<=R, m=4.
#   Z_core/s = E_mu[ 1_core (1+o/s) e^{beta r} ],  mu = N(0,(beta c)^-1 (I-11^T/4)) on sum=0
#   predicted: 1 + B/beta ;  report b^2 (Z_core/s - 1 - B/beta)
import time
import numpy as np

t0 = time.time()
print("EST PEAK: 0.3 GB")
rng = np.random.default_rng(12345)


def run(t, beta, R, N=4000000):
    m = 4.0
    th = t / m
    c = np.cos(th)
    s = np.sin(th)
    B = ((m - 1) * (m - 5) / (8 * m * c)
         + (m - 1) * (m - 2) / (12 * m) * s ** 2 / c ** 3)
    # covariance on the 4 constrained coords
    Sig4 = (np.eye(4) - np.ones((4, 4)) / 4) / (beta * c)
    Sig3 = Sig4[:3, :3]
    Lc = np.linalg.cholesky(Sig3)
    z = rng.normal(size=(N, 3)) @ Lc.T
    d4 = -(z[:, 0] + z[:, 1] + z[:, 2])
    delta = np.column_stack([z, d4])
    Q = (delta ** 2).sum(axis=1)
    Phi = np.cos(th + delta).sum(axis=1)
    O = np.sin(th + delta).sum(axis=1) / m
    r = Phi - m * c + 0.5 * c * Q
    core = np.abs(delta).max(axis=1) <= R
    val = (O / s) * np.exp(beta * r)
    Z = val[core].mean()
    # gaussian truncation probability (exact for chi^2_3): P(Q>R^2)
    x = 0.5 * beta * c * R * R
    tr = np.exp(-x) * (1 + x)
    d2 = beta * beta * (Z - 1 - B / beta)
    return Z, d2, tr


print(" m=4 main saddle:  b^2 (Z_core/s - 1 - B/b)")
for tt in (np.pi - 0.10, np.pi - 0.05):
    print("  t=%.5f  th=%.5f" % (tt, tt / 4))
    for R in (1.5, 2.0):
        for beta in (6.0, 10.0, 20.0, 50.0, 100.0):
            Z, d2, tr = run(tt, beta, R)
            print("    R=%.1f b=%5.1f  Z=%.8f  b^2(Z-1-B/b)=%8.3f   Gauss-tail=%.2e"
                  % (R, beta, Z, d2, tr))
    print("  ---")
print("DONE %.1f s" % (time.time() - t0))
