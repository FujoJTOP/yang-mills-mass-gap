# c2attack40_tay3.py -- 3rd-order Taylor majorant (the cubic term has zero mean, so the
# 4th-order remainder is the first O(beta^-2) term).
#  Rem <= E[ |1+o/s| |e^u-1-u-u^2/2-u^3/6| ] + E[ |o/s| u^2/2 ],   u = beta r.
import time
import numpy as np

t0 = time.time()
print("EST PEAK: 0.4 GB")
rng = np.random.default_rng(4242)


def maj(t, beta, R=1.5, N=4000000):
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
    core = np.abs(dl).max(axis=1) <= R
    t1 = np.abs(1 + (O - s) / s) * np.abs(np.exp(u) - (1 + u + u * u / 2 + u * u * u / 6))
    t2 = np.abs((O - s) / s) * u * u / 2
    val = (t1 + t2)[core]
    return float(beta * beta * val.mean()), float(np.abs(u[core]).max())


print("\n m=4  3rd-order Taylor majorant  b^2 * Rem  (R=1.5)")
for tt in (np.pi - 0.10, np.pi - 0.05, np.pi - 0.01):
    line = "  t=%.5f : " % tt
    for beta in (6.0, 10.0, 20.0, 50.0, 100.0, 200.0):
        v, um = maj(tt, beta)
        line += "b=%.0f:%.3f  " % (beta, v)
    print(line)

print("\n same, R=2.0")
for tt in (np.pi - 0.10, np.pi - 0.01):
    line = "  t=%.5f : " % tt
    for beta in (6.0, 10.0, 20.0, 50.0):
        line += "b=%.0f:%.3f  " % (beta, maj(tt, beta, R=2.0)[0])
    print(line)
print("DONE %.1f s" % (time.time() - t0))
