import mpmath as mp
mp.mp.dps = 50
NUM = 340
def ZF(model, m, beta, theta, h=mp.mpf('1e-3')):
    I = mp.besseli
    b = int(round(m**0.5)); pw = m-1 if model == 'M6' else 2*b*(b-1)
    def Zval(be):
        s = mp.sin(theta)
        tot = mp.mpf(0)
        for n in range(1, NUM+1):
            fn = mp.e**(-be)*(I(n-1, be) - I(n+1, be))
            if abs(s) < mp.mpf('1e-40'):
                sg = mp.mpf(1) if n % 2 == 1 else mp.mpf(-1)
                ch = n*sg
            else:
                ch = mp.sin(n*theta)/s
            tot += fn**m/mp.mpf(n)**pw*ch
        return tot
    Z = Zval(beta); Zm = Zval(beta-h); Zp = Zval(beta+h)
    F = -(mp.log(Zp)-mp.log(Zm))/(2*h)
    return Z, F
print("EST PEAK: 0.0001 GB")
for model, m in [('2D', 4), ('M6', 4)]:
    print("=== %s m=%d, theta=pi ===" % (model, m))
    for beta in [2, 3, 4, 5, 6, 7, 8, 10, 12]:
        Z, F = ZF(model, m, beta, mp.pi)
        print("  beta=%2d  Z=%.6e   F=%.6f   phi_b=%.6f" % (beta, float(Z), float(F), 4*(1-mp.cos(mp.pi/4))))
