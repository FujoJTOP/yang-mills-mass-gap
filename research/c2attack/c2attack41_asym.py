# EST PEAK: < 0.05 GB
import mpmath as mp
mp.mp.dps = 40
b = mp.mpf('1000')
for n in [1, 2, 3]:
    p = mp.besseli(n - 1, b) / mp.besseli(n, b)
    approx = 1 + (n - mp.mpf(1) / 2) / b + (4 * n * n - 1) / (8 * b * b)
    U = (n - mp.mpf(1) / 2) / b + mp.sqrt(1 + ((n + mp.mpf(1) / 2) / b) ** 2)
    print("beta=1000 n=%d  (p-app)*b^3=%s   (U-p)*b^2=%s   (2n+1)/4=%s" %
          (n, mp.nstr((p - approx) * b ** 3, 10), mp.nstr((U - p) * b ** 2, 10), mp.mpf(2 * n + 1) / 4))
b2 = mp.mpf('0.1')
for n in [1, 2, 3, 10]:
    p = mp.besseli(n - 1, b2) / mp.besseli(n, b2)
    approx = 2 * n / b2 + b2 / (2 * (n + 1))
    U = (n - mp.mpf(1) / 2) / b2 + mp.sqrt(1 + ((n + mp.mpf(1) / 2) / b2) ** 2)
    print("beta=0.1 n=%d  (p-app)/beta^3=%s   (U-p)/beta=%s   expected 1/(4(n+1/2)(n+1))=%s" %
          (n, mp.nstr((p - approx) / b2 ** 3, 8), mp.nstr((U - p) / b2, 8),
           mp.nstr(1 / (4 * (n + mp.mpf(1) / 2) * (n + 1)), 8)))
