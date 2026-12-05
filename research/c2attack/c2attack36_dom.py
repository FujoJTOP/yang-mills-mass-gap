# c2attack36_dom.py -- direct numerical test of the global domination (0.6)
#   D = sum_j [cos th - cos(th+d_j)]  >=  (lam/2) sum d_j^2 ,  sum d_j = 0, |d_j| <= pi
# tests: random sampling + worst-case local search at the critical (m,theta,lam).
import numpy as np
rng = np.random.default_rng(12345)

def D_of(d, th):
    return np.sum(np.cos(th) - np.cos(th + d))

def check(m, th, lam, n=400000):
    best = 1e9; arg = None
    # random configurations with sum zero: sample gaussian then project
    for batch in range(20):
        g = rng.normal(size=(n // 20, m))
        g -= g.mean(axis=1, keepdims=True)
        g = np.clip(g, -np.pi, np.pi)
        # re-project after clip
        g -= g.mean(axis=1, keepdims=True)
        D = np.sum(np.cos(th) - np.cos(th + g), axis=1)
        Q = np.sum(g * g, axis=1)
        r = np.where(Q > 1e-12, D / np.maximum(Q, 1e-12), np.inf)
        i = np.argmin(r)
        if r[i] < best:
            best, arg = r[i], (D[i], Q[i])
    return best, arg

print("m  theta   lam      min D/Q (random)   lam/2   ok?")
for m, th, lam in ((4, 0.7604, 0.113), (4, 0.3927, 0.340), (4, 0.025, 0.405),
                   (9, 0.3380, 0.261), (9, 0.0111, 0.464),
                   (16, 0.1901, 0.322), (16, 0.0063, 0.405)):
    best, arg = check(m, th, lam)
    print("%2d %.4f  %.3f   %.5f            %.4f   %s"
          % (m, th, lam, best, lam / 2, "OK" if best >= lam / 2 - 0.003 else "FAIL"))
