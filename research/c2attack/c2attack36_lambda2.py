# c2attack36_lambda2.py -- integer-weight convex-envelope constant
#  For m points with k at y>0 and m-k at x=-ky/(m-k)<0 :
#  lambda*(theta,m) = inf_{k,y} 2*[k(c-cos(th+y))+(m-k)(c-cos(th+x))]/(k y^2+(m-k)x^2)
import numpy as np
PI = np.pi

def lam_star(th, m, n=3000):
    c = np.cos(th)
    y = np.linspace(1e-6, PI, n)
    best = None; arg = None
    for k in range(1, m):
        x = -k * y / (m - k)
        ok = x >= -PI
        num = k * (c - np.cos(th + y)) + (m - k) * (c - np.cos(th + x))
        den = k * y * y + (m - k) * x * x
        r = np.where(ok, 2 * num / den, np.inf)
        i = np.argmin(r)
        if best is None or r[i] < best:
            best = r[i]; arg = (k, y[i], x[i])
    return best, arg

print("m   theta      lambda*(theta,m)   (k, y, x)")
for m in (4, 9, 16):
    print("--- m=%d  theta range [%.4f, %.4f] ---" % (m, 0.1 / m, (PI - 0.1) / m))
    for th in np.linspace(0.1 / m, (PI - 0.1) / m, 9):
        b, a = lam_star(th, m)
        print("%2d  %.4f   %.5f          k=%d y=%.3f x=%.3f" % (m, th, b, a[0], a[1], a[2]))
