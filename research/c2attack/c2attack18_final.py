"""c2attack18_final.py -- final numbers for docs/C2ATTACK-18.md

delta_beta(theta) = F_beta(theta) - phi_b(theta),  phi_b = m(1-cos(theta/m)), m=b^2.
Models: M6 (plaquette-independent, Z = sum fhat_n^m chi_n/n^{m-1})
        2D-patch (Migdal-Kadanoff block action, Z = sum fhat_n^m chi_n/n^{I}, I=2b(b-1))
Uses mpmath (50 digits) -- the theta -> pi region needs the alternating character sum
with ~O(beta) terms; float64 fails there for beta >~ 12.
"""
import mpmath as mp, numpy as np, time, math
t0 = time.time()
def guard():
    if time.time()-t0 > 200:
        print("TIME GUARD"); raise SystemExit(3)
print("EST PEAK: 0.0003 GB")
mp.mp.dps = 50
NMAX = 280

def coef(model, beta, m):
    I = mp.besseli
    b = int(round(m**0.5))
    pw = m-1 if model == 'M6' else 2*b*(b-1)
    c = []; dc = []
    for n in range(1, NMAX+1):
        fn = mp.e**(-beta)*(I(n-1, beta) - I(n+1, beta))
        d1 = I(1, beta) if n == 1 else (I(n-2, beta)+I(n, beta))/2
        d2 = (I(n, beta)+I(n+2, beta))/2
        dfn = mp.e**(-beta)*((d1-d2) - (I(n-1, beta)-I(n+1, beta)))
        c.append(fn**m/mp.mpf(n)**pw); dc.append(m*fn**(m-1)*dfn/mp.mpf(n)**pw)
    return c, dc

def prof(model, m, beta, theta, c=None, dc=None):
    if c is None:
        c, dc = coef(model, beta, m)
    s = mp.sin(theta)
    if abs(s) < mp.mpf('1e-40'):
        if abs(mp.cos(theta)-1) < mp.mpf('1e-30'):
            sg = [mp.mpf(1)]*NMAX
        else:
            sg = [mp.mpf(1) if n % 2 == 1 else mp.mpf(-1) for n in range(1, NMAX+1)]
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
    phi = m*(1-mp.cos(theta/m))
    return F, F-phi, dF - mp.sin(theta/m)

def table(model, m, betas, K=16):
    ths = [k*mp.pi/K for k in range(K+1)]
    print("=== %s  m=%d  (b=%d) ===" % (model, m, int(round(m**0.5))))
    print("  theta :" + "".join("%9.4f" % float(t) for t in ths))
    for beta in betas:
        c, dc = coef(model, beta, m)
        ds = [prof(model, m, beta, t, c, dc) for t in ths]
        d = [v[1] for v in ds]; dd = [v[2] for v in ds]
        smax = max(d); k = int(np.argmax([float(v) for v in d]))
        print("  beta=%4.1f:" % beta + "".join("%9.6f" % float(v) for v in d))
        print("     delta*: max=%.7f at theta=%.4f | ddelta/dtheta max=%s at theta=%.4f | "
              "sup>pi/2=%.7f inf<pi/2=%.7f gap=%+.2e"
              % (float(smax), float(ths[k]), mp.nstr(max(dd), 4), float(ths[int(np.argmax([float(v) for v in dd]))]),
                 float(max(d[i] for i in range(K+1) if float(ths[i]) > np.pi/2+1e-9)),
                 float(min(d[i] for i in range(K+1) if float(ths[i]) < np.pi/2-1e-9)),
                 float(max(d[i] for i in range(K+1) if float(ths[i]) > np.pi/2+1e-9)
                       - min(d[i] for i in range(K+1) if float(ths[i]) < np.pi/2-1e-9))))
        guard()

if __name__ == '__main__':
    table('M6', 4, [0.1, 1.0, 2.3, 10.0], K=16)
    table('2D', 4, [0.1, 1.0, 2.3, 10.0], K=16)
    table('M6', 9, [0.1, 1.0, 2.3, 10.0], K=16)
    table('2D', 4, [20.0], K=8)

    # convergence check at the M6 interior maximum
    print("\n=== NMAX convergence: M6 m=4 beta=10, theta=2.3562 ===")
    for Nm in [160, 280, 400]:
        NMAX = Nm
        c, dc = coef('M6', 10.0, 4)
        F, d, dd = prof('M6', 4, 10.0, mp.mpf('2.356194490192'), c, dc)
        print("  NMAX=%d  delta=%.12f  ddelta=%.3e" % (Nm, float(d), float(dd)))
    NMAX = 280

    # small-beta / crossover scan (float64 not needed: use mpmath at 9 angles)
    print("\n=== M6 b=2 crossover: delta(0) vs delta*(2)=0.671716 ; sandwich gap ===")
    ths = [k*mp.pi/16 for k in range(9)]
    for beta in [3.0, 4.0, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0]:
        c, dc = coef('M6', beta, 4)
        vals = [float(prof('M6', 4, beta, t, c, dc)[1]) for t in ths]
        hi = max(vals[9:] if len(vals) > 9 else vals[5:])   # theta>pi/2  (indices 5..8)
        lo = min(vals[:5])
        print("  beta=%4.1f  delta(0)=%.6f  max=%.6f  sup>pi/2=%.6f  inf<pi/2=%.6f  gap=%+.2e"
              % (beta, vals[0], max(vals), max(vals[5:]), min(vals[:5]), max(vals[5:])-min(vals[:5])))
        guard()

    print("\nDONE %.1fs" % (time.time()-t0))
