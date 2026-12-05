# c2attack36_layer.py -- numeric check of the layer law  C3(c/beta) ~ beta^2 sigma c exp(-2 sigma c)
#   C3 = beta^3 |dS/dbeta| / (2 cos s),  s = c/beta,  S = log(1 - rho exp(-delta))
#   delta = 2 beta m sin(pi/m) sin(s/m),  rho as in (0.2)
import mpmath as mp
mp.mp.dps = 40
PI = mp.pi

def C3(cs, beta, m):
    b = mp.mpf(beta); c = mp.mpf(cs)
    s = c / b
    t = PI - s
    delta = 2 * b * m * mp.sin(PI / m) * mp.sin(s / m)
    rho = (mp.cos(t / m) / mp.cos((2 * PI - t) / m)) ** (mp.mpf(m - 1) / 2) * mp.sin((2 * PI - t) / m) / mp.sin(t / m)
    x = rho * mp.e ** (-delta)
    dS = x * (delta / b) / (1 - x)
    return b ** 3 * abs(dS) / (2 * mp.cos(s)), b ** 2 * mp.sin(PI / m) * c * mp.e ** (-2 * mp.sin(PI / m) * c)

print("m  beta   c     C3(exact S)      beta^2 sigma c e^{-2 sigma c}   ratio")
for m in (4, 9, 16):
    print("---- m=%d ----" % m)
    for beta in (6, 10, 50, 200):
        for cs in ("0.1", "0.5", "1", "2", "5"):
            a, b = C3(cs, beta, m)
            print("%2d %4d %5s  %-16s %-16s %8.4f" % (m, beta, cs, mp.nstr(a, 8), mp.nstr(b, 8), float(a / b)))
