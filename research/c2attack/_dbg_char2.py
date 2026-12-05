import mpmath as mp
mp.mp.dps = 50
print("EST PEAK: 0.0001 GB")

def fh(n, beta):
    return mp.e**(-beta)*(mp.besseli(n-1, beta) - mp.besseli(n+1, beta))

def chi(n, theta):
    s = mp.sin(theta)
    if abs(s) < mp.mpf('1e-40'):
        return mp.mpf(n) if abs(mp.cos(theta)-1) < mp.mpf('1e-40') else mp.mpf(n)*(-1)**(n+1)
    return mp.sin(n*theta)/s

for beta in [1, 10]:
    print("=== beta=%s ===" % beta)
    print(" e^{-2 beta} =", mp.nstr(mp.e**(-2*beta), 12), " e^{-beta} =", mp.nstr(mp.e**(-beta), 12))
    for m in [1, 2, 3, 4]:
        for theta in [mp.mpf(0), mp.pi/2, mp.mpf(2.5), mp.pi]:
            s = mp.mpf(0)
            for n in range(1, 121):
                s += fh(n, beta)**m * chi(n, theta) / mp.mpf(n)**(m-1)
            print(" m=%d theta=%.4f  series=%s" % (m, float(theta), mp.nstr(s, 10)))
