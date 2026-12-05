# c2attack40_tay2.py -- explicit majorant for the core Taylor remainder + scan of the box tail
# over the whole needed window t in [0.1, pi-0.1].
import time
import numpy as np

t0 = time.time()
print("EST PEAK: 0.4 GB")
rng = np.random.default_rng(777)


def taylor_majorant(t, beta, R=1.5, N=3000000):
    m = 4.0
    th = t / m
    c, s = np.cos(th), np.sin(th)
    Sig3 = (np.eye(4) - np.ones((4, 4)) / 4)[:3, :3] / (beta * c)
    Lc = np.linalg.cholesky(Sig3)
    z = rng.normal(size=(N, 3)) @ Lc.T
    d4 = -(z[:, 0] + z[:, 1] + z[:, 2])
    dl = np.column_stack([z, d4])
    Q = (dl ** 2).sum(axis=1)
    Phi = np.cos(th + dl).sum(axis=1)
    O = np.sin(th + dl).sum(axis=1) / m
    r = Phi - m * c + 0.5 * c * Q
    u = beta * r
    P2 = 1 + u + 0.5 * u * u
    rem = np.abs((O / s)) * np.abs(np.exp(u) - P2)
    core = np.abs(dl).max(axis=1) <= R
    return float(beta * beta * rem[core].mean())


print("\n m=4  b^2 * E_mu[ |O/s| |e^{b r}-1-b r-(b r)^2/2| ]  (core R=1.5)")
for tt in (np.pi - 0.10, np.pi - 0.05, np.pi - 0.01):
    line = "  t=%.5f : " % tt
    for beta in (6.0, 10.0, 20.0, 50.0):
        line += "b=%.0f:%.3f  " % (beta, taylor_majorant(tt, beta))
    print(line)

print("\n same, core R=2.0")
for tt in (np.pi - 0.10, np.pi - 0.01):
    line = "  t=%.5f : " % tt
    for beta in (6.0, 10.0, 20.0):
        line += "b=%.0f:%.3f  " % (beta, taylor_majorant(tt, beta, R=2.0))
    print(line)
print("DONE %.1f s" % (time.time() - t0))
