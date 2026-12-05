# c2attack36_dom2.py -- locate the true minimiser of D/Q (counterexample to the 2-point reduction)
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(7)

def f(x, th, m):
    # x[0..m-2] free, x[m-1] = -sum
    d = np.empty(m)
    d[:m-1] = x
    d[m-1] = -np.sum(x)
    if np.max(np.abs(d)) > np.pi + 1e-9:
        return 1e6 + 1e3 * np.sum(np.maximum(np.abs(d) - np.pi, 0) ** 2)
    D = np.sum(np.cos(th) - np.cos(th + d))
    Q = np.sum(d * d)
    return D / max(Q, 1e-14)

th, m, lam = 0.7604, 4, 0.113
best = (1e9, None)
for trial in range(60):
    x0 = rng.normal(size=m - 1) * 1.2
    r = minimize(f, x0, args=(th, m), method="Nelder-Mead",
                 options={"maxiter": 20000, "xatol": 1e-10, "fatol": 1e-12})
    if r.fun < best[0]:
        best = (r.fun, r.x)
print("theta=%.4f m=%d  min D/Q = %.6f   lam/2 = %.4f" % (th, m, best[0], lam / 2))
d = np.append(best[1], -np.sum(best[1]))
print("argmin delta =", np.round(d, 4), " sum=%.1e" % np.sum(d))
print("D =", np.sum(np.cos(th) - np.cos(th + d)), " Q =", np.sum(d * d))
# also the 2-point candidates
for k in range(1, m):
    y = np.pi
    x = -k * y / (m - k)
    D2 = k * (np.cos(th) - np.cos(th + y)) + (m - k) * (np.cos(th) - np.cos(th + x))
    Q2 = k * y * y + (m - k) * x * x
    print("2-point k=%d: D/Q = %.6f" % (k, D2 / Q2))
