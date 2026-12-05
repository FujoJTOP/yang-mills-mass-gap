"""c2attack18_monotone.py  (v4 -- endpoint-correct, analytic derivative)

Profile  F_beta(theta) = -d/dbeta log Z(theta)  for two exactly solvable blocks:

  M6      : Z = sum_{n>=1} fhat_n^m chi_n(theta) / n^{m-1}     (w_b = nu^{*m})
  2D lat  : Z = sum_{n>=1} fhat_n^m chi_n(theta) / n^{I},  I = 2b(b-1) interior links

  n = dim = 2j+1, chi_n = sin(n theta)/sin theta, fhat_n = e^{-beta}(I_{n-1}-I_{n+1}).

Validated: (i) M6 m=2 satisfies Z(pi) = e^{-2 beta} exactly;
           (ii) M6 m=4 pi(F_beta) reproduces C2ATTACK-16 f'(beta) table;
           (iii) F -> phi_b as beta -> infinity.
"""
import numpy as np, time, math
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0)); raise SystemExit(3)

NMAX = 160
NGRID = 401
peak = NGRID*NMAX*8*6
assert peak < 3e9
print("EST PEAK: %.4f GB  NMAX=%d NGRID=%d" % (peak/1e9, NMAX, NGRID))

import mpmath as mp
mp.mp.dps = 40

def coef(model, beta, m, Nmax=NMAX):
    I = mp.besseli
    pw = m-1 if model == 'M6' else 2*int(round(m**0.5))*(int(round(m**0.5))-1)
    c = np.zeros(Nmax); dc = np.zeros(Nmax)
    for n in range(1, Nmax+1):
        fn = mp.e**(-beta)*(I(n-1, beta) - I(n+1, beta))
        d1 = I(1, beta) if n == 1 else (I(n-2, beta)+I(n, beta))/2
        d2 = (I(n, beta)+I(n+2, beta))/2
        dfn = mp.e**(-beta)*((d1-d2) - (I(n-1, beta)-I(n+1, beta)))
        c[n-1] = float(fn**m / mp.mpf(n)**pw)
        dc[n-1] = float(m*fn**(m-1)*dfn / mp.mpf(n)**pw)
    return c, dc

def sums(theta, c, dc, Nmax=NMAX):
    """Z, d_beta Z, d_theta Z, d^2_{theta,beta} Z at theta (exact summation)"""
    s = math.sin(theta); cs = math.cos(theta)
    if abs(s) < 1e-13:                      # theta = 0 or pi exactly
        if abs(cs-1) < 1e-9:                # theta = 0 : chi_n = n
            sg = [1.0]*Nmax
        else:                               # theta = pi: chi_n = n (-1)^{n+1}
            sg = [1.0 if n % 2 == 1 else -1.0 for n in range(1, Nmax+1)]
        Z  = math.fsum(c[n-1]*n*sg[n-1] for n in range(1, Nmax+1))
        Zb = math.fsum(dc[n-1]*n*sg[n-1] for n in range(1, Nmax+1))
        return Z, Zb, 0.0, 0.0
    Z   = math.fsum(c[n-1]*math.sin(n*theta)/s for n in range(1, Nmax+1))
    Zb  = math.fsum(dc[n-1]*math.sin(n*theta)/s for n in range(1, Nmax+1))
    Zt  = math.fsum(c[n-1]*(n*math.cos(n*theta)*s - math.sin(n*theta)*cs)/s**2 for n in range(1, Nmax+1))
    Zbt = math.fsum(dc[n-1]*(n*math.cos(n*theta)*s - math.sin(n*theta)*cs)/s**2 for n in range(1, Nmax+1))
    return Z, Zb, Zt, Zbt

def profile(model, m, beta, th, Nmax=NMAX):
    c, dc = coef(model, beta, m, Nmax)
    F = np.zeros_like(th); dF = np.zeros_like(th); w = np.zeros_like(th); dw = np.zeros_like(th)
    for i, t in enumerate(th):
        Z, Zb, Zt, Zbt = sums(t, c, dc, Nmax)
        F[i] = -Zb/Z
        dF[i] = -(Zbt*Z - Zb*Zt)/Z**2
        w[i] = Z; dw[i] = Zb
    phi = m*(1-np.cos(th/m)); dphi = np.sin(th/m)
    return F, dF, F-phi, dF-dphi, w

def piF(model, m, beta, Nmax=NMAX):
    th = np.linspace(0, np.pi, 3001)
    F, dF, d, dd, w = profile(model, m, beta, th, Nmax)
    return 8/(3*np.pi)*np.sum(dF*np.sin(th)**3)*(th[1]-th[0])

if __name__ == '__main__':
    print("=== validation 1: M6 m=2, Z(pi) = e^{-2 beta} ===")
    for beta in [1, 10]:
        c, dc = coef('M6', beta, 2, 200)
        Z = sums(math.pi, c, dc, 200)[0]
        print("  beta=%s Z(pi)=%.12e  e^{-2b}=%.12e  ratio=%.10f" % (beta, Z, math.exp(-2*beta), Z/math.exp(-2*beta)))
    print("\n=== validation 2: M6 b=2 pi(F) vs C2ATTACK-16 ===")
    for beta, ref in [(1, 0.0491643501), (2, 0.2130044299), (3, 0.3391424402), (4, 0.3944040872)]:
        v = piF('M6', 4, beta)
        print("  beta=%d pi(F)=%.10f ref=%.10f diff=%+.2e" % (beta, v, ref, v-ref))
    print("\n=== validation 3: F -> phi_b at beta=40 (M6 m=4) ===")
    th = np.array([0.0, math.pi/2, math.pi])
    F, dF, d, dd, w = profile('M6', 4, 40.0, th)
    print("  phi_b =", [round(4*(1-math.cos(t/4)), 8) for t in th])
    print("  F     =", [round(v, 8) for v in F])
    print("  delta =", [round(v, 8) for v in d])

    # ---- main table: delta at 9 angles ----
    angs = [0, 1, 2, 3, 4, 5, 6, 7, 8]
    th9 = np.array([k*np.pi/8 for k in angs])
    for model, m in [('M6', 4), ('2D', 4), ('M6', 9)]:
        print("\n=== model %s m=%d (b=%d) ===" % (model, m, int(round(m**0.5))))
        print(" theta:       " + "".join("%10s" % ("%dpi/8"%k) for k in angs))
        for beta in [0.1, 1.0, 2.3, 10.0]:
            F, dF, d, dd, w = profile(model, m, beta, th9)
            print(" beta=%4.1f d: " % beta + "".join("%10.6f" % v for v in d)
                  + "   max dd=%+.2e" % dd.max())
            guard()

    # ---- fine monotonicity / sandwich scan ----
    print("\n=== monotonicity & sandwich (grid 401) ===")
    print(" model m beta | argmax delta (value) | delta(0) delta(pi) | sup>pi/2 inf<pi/2 gap")
    th = np.linspace(0, np.pi, NGRID)
    for model, m in [('M6', 4), ('2D', 4)]:
        for beta in [0.05, 0.1, 0.5, 1.0, 1.5, 2.3, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0]:
            F, dF, d, dd, w = profile(model, m, beta, th)
            k = int(np.argmax(d))
            hi = th > np.pi/2; lo = th < np.pi/2
            print(" %s %d %5.2f | %.4f (%.6f) | %9.6f %9.6f | %9.6f %9.6f %+.3e"
                  % (model, m, beta, th[k], d[k], d[0], d[-1], d[hi].max(), d[lo].min(),
                     d[hi].max()-d[lo].min()))
            guard()

    # ---- large-beta coefficient c2 ----
    print("\n=== c2(theta) = beta^2 (delta - N/(2 beta)), N=3m-3=9 (M6 m=4) ===")
    th = np.array([0.0, np.pi/4, np.pi/2, 3*np.pi/4, np.pi])
    for beta in [10.0, 15.0]:
        F, dF, d, dd, w = profile('M6', 4, beta, th)
        print(" beta=%4.1f c2 = " % beta + " ".join("%9.4f" % v for v in beta**2*(d-9/(2*beta))))
    for beta in [10.0, 15.0]:
        F, dF, d, dd, w = profile('2D', 4, beta, th)
        print(" 2D beta=%4.1f delta = " % beta + " ".join("%9.6f" % v for v in d))

    print("\nDONE %.1fs" % (time.time()-t0))
