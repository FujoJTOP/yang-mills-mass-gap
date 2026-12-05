# c2attack36_dom3.py -- correct random test of (0.6): sample delta in D = {sum=0, |d_j|<=pi}
import numpy as np
rng = np.random.default_rng(2024)

def check(m, th, n=2000000, batch=200000):
    best = 1e9; arg = None
    for _ in range(n // batch):
        d = np.empty((batch, m))
        d[:, :m - 1] = rng.uniform(-np.pi, np.pi, size=(batch, m - 1))
        d[:, m - 1] = -d[:, :m - 1].sum(axis=1)
        ok = np.abs(d[:, m - 1]) <= np.pi
        d = d[ok]
        if len(d) == 0:
            continue
        D = np.sum(np.cos(th) - np.cos(th + d), axis=1)
        Q = np.sum(d * d, axis=1)
        r = D / Q
        i = np.argmin(r)
        if r[i] < best:
            best, arg = r[i], d[i].copy()
    return best, arg

print("m  theta    min D/Q      argmin delta                          lam_2pt/2")
for m, th, lam2 in ((4, 0.7604, 0.11328), (4, 0.4846, 0.28673), (4, 0.3927, 0.34034),
                    (4, 0.2088, 0.39648), (4, 0.025, 0.40516),
                    (9, 0.3380, 0.26052), (9, 0.1745, 0.36705), (9, 0.0111, 0.46379),
                    (16, 0.1901, 0.32231), (16, 0.0752, 0.39647), (16, 0.0063, 0.40528)):
    b, a = check(m, th)
    print("%2d %.4f  %.6f   %s   %.5f" % (m, th, b, np.round(a, 3), lam2 / 2))
