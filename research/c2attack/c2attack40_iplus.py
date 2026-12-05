# c2attack40_iplus.py -- bound the H_+ sheet contribution (m=4).
import time
import numpy as np

t0 = time.time()
print("EST PEAK: 0.08 GB")
rng = np.random.default_rng(99)
N = 3000000
# eta in [-pi, pi/2]^4, sum eta = 0 ; sheet k=+1: delta = eta + pi/2
x = rng.random((N, 4)) * (1.5 * np.pi) - np.pi
x -= x.mean(axis=1, keepdims=True)          # force sum = 0
eta = x
ok = (eta <= np.pi / 2).all(axis=1) & (eta >= -np.pi).all(axis=1)
eta = eta[ok]
print("points:", eta.shape[0])
for th in (0.025, 0.5, 0.7604, 0.7854):
    Phi = -np.sin(th + eta).sum(axis=1)
    print("  theta=%.4f  max Phi = %.4f   (Phi_0 = %.4f)" % (th, Phi.max(), 4 * np.cos(th)))
# crude integral: uniform volume of the slice, |O|<=1
V4 = (1.5 * np.pi) ** 4 / 6.0   # rough upper bound for the simplex box volume
print("DONE %.1f s" % (time.time() - t0))
