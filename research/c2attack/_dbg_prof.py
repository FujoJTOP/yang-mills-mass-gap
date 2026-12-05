import mpmath as mp
mp.mp.dps = 60
print("EST PEAK: 0.0002 GB")
NMAX = 260

def coef(model, beta, m):
    I = mp.besseli
    pw = m-1 if model == 'M6' else 2*int(round(m**0.5))*(int(round(m**0.5))-1)
    c = []; dc = []
    for n in range(1, NMAX+1):
        fn = mp.e**(-beta)*(I(n-1, beta) - I(n+1, beta))
        d1 = I(1, beta) if n == 1 else (I(n-2, beta)+I(n, beta))/2
        d2 = (I(n, beta)+I(n+2, beta))/2
        dfn = mp.e**(-beta)*((d1-d2) - (I(n-1, beta)-I(n+1, beta)))
        c.append(fn**m / mp.mpf(n)**pw)
        dc.append(m*fn**(m-1)*dfn / mp.mpf(n)**pw)
    return c, dc

def prof(model, m, beta, theta):
    c, dc = coef(model, beta, m)
    s = mp.sin(theta)
    if abs(s) < mp.mpf('1e-50'):
        sg = [mp.mpf(1) if (abs(mp.cos(theta)-1) < mp.mpf('1e-30')) else (mp.mpf(1) if n % 2 == 1 else mp.mpf(-1)) for n in range(1, NMAX+1)]
        ch = [n*sg[n-1] for n in range(1, NMAX+1)]; chp = [mp.mpf(0)]*NMAX
    else:
        ch = [mp.sin(n*theta)/s for n in range(1, NMAX+1)]
        chp = [(n*mp.cos(n*theta)*s - mp.sin(n*theta)*mp.cos(theta))/s**2 for n in range(1, NMAX+1)]
    Z = sum(c[n-1]*ch[n-1] for n in range(1, NMAX+1))
    Zb = sum(dc[n-1]*ch[n-1] for n in range(1, NMAX+1))
    Zt = sum(c[n-1]*chp[n-1] for n in range(1, NMAX+1))
    Zbt = sum(dc[n-1]*chp[n-1] for n in range(1, NMAX+1))
    F = -Zb/Z
    dF = -(Zbt*Z - Zb*Zt)/Z**2
    phi = m*(1-mp.cos(theta/m)); dphi = mp.sin(theta/m)
    return Z, F, F-phi, dF-dphi

ths = [k*mp.pi/8 for k in range(9)]
for model, m in [('M6', 4), ('2D', 4)]:
    for beta in [5, 10]:
        print("=== %s m=%d beta=%d ===" % (model, m, beta))
        print(" theta      Z              F              delta          ddelta")
        for t in ths:
            Z, F, d, dd = prof(model, m, beta, t)
            print(" %.4f  %s  %s  %s  %s" % (float(t), mp.nstr(Z, 10), mp.nstr(F, 10), mp.nstr(d, 10), mp.nstr(dd, 8)))
        print()
