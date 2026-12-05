import mpmath as mp
mp.mp.dps = 60
NUM = 320

def coef(model, beta, m, N=NUM):
    I = mp.besseli
    b = int(round(m**0.5)); pw = m-1 if model == 'M6' else 2*b*(b-1)
    c = []
    for n in range(1, N+1):
        fn = mp.e**(-beta)*(I(n-1, beta) - I(n+1, beta))
        c.append(fn**m/mp.mpf(n)**pw)
    return c

def Zval(model, m, beta, theta):
    c = coef(model, beta, m)
    s = mp.sin(theta)
    if abs(s) < mp.mpf('1e-40'):
        sg = [mp.mpf(1) if abs(mp.cos(theta)-1) < mp.mpf('1e-30') else (mp.mpf(1) if n % 2 == 1 else mp.mpf(-1)) for n in range(1, NUM+1)]
        return sum(c[n-1]*n*sg[n-1] for n in range(1, NUM+1))
    return sum(c[n-1]*mp.sin(n*theta)/s for n in range(1, NUM+1))

print("EST PEAK: 0.0001 GB")
for model, m in [('M6', 4), ('2D', 4)]:
    for theta in [mp.pi/2, mp.mpf(2.4), mp.pi]:
        for beta in [10]:
            h = mp.mpf('0.01')
            Z0 = Zval(model, m, beta, theta); Zm = Zval(model, m, beta-h, theta); Zp = Zval(model, m, beta+h, theta)
            Ffd = -(mp.log(Zp)-mp.log(Zm))/(2*h)
            print("%s m=%d theta=%.2f beta=%d  Z=%.6e  F_finitediff=%.8f" % (model, m, float(theta), beta, float(Z0), float(Ffd)))
    print()
