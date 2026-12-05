"""C2ATTACK-42 probe 9 (fixed): equality family G_a = T_beta^{-1}(e^{a w}).
 Coefficients c_n = I_n(a)/I_n(beta) * I_0(beta)  (so that T_beta G_a = e^{a w}; scaling irrelevant).
 Uses mpmath at dps=60 to avoid underflow.
 Checks: positivity, and the sign of the w^2 coefficient of log G_a at w=0
   (= (4 c_0 c_2 - c_1^2)/(2 c_0^2) with c_n the T_n coefficients) -> >0 means log-CONVEX at 0.
"""
import numpy as np, time, mpmath as mp
from numpy.polynomial import chebyshev as Ch
t0=time.time(); print("EST PEAK: < 0.3 GB")
mp.mp.dps = 60
NMAX = 140
wn = np.linspace(-1,1,2001)
print("\n  beta   a=rho*beta   4c0c2-c1^2 (sign)   min G_a     max(log G_a)''   |T_beta G_a/e^{aw}-1|")
for beta in [0.5, 2.3, 10.0]:
    Ib = [mp.besseli(n, mp.mpf(beta)) for n in range(NMAX)]
    for rho in [-0.95,-0.7,-0.3,0.05,0.3,0.5,0.7,0.9,0.99]:
        a = rho*beta
        c = []
        for n in range(NMAX):
            c.append(float(mp.besseli(n, mp.mpf(a))/Ib[n]))   # = I_n(a)/I_n(beta)
        c = np.array(c)
        c = c/c[0]                      # normalise c_0 = 1  (scaling only)
        # local convexity measure at w=0: G = c0 + c1 T1 + c2 T2 = c0 + c1 w + c2(2w^2-1)
        loc = 4*c[0]*c[2]-c[1]**2       # = -2 c0^2 * (w^2 coeff of log G) ... sign only
        G = Ch.chebval(wn, c)
        L = np.log(np.abs(G))
        d2 = np.gradient(np.gradient(L, wn), wn)
        # identity check: T_beta G has coeffs c_n r_n ; compare with e^{aw}
        r = np.array([float(mp.besseli(n, mp.mpf(beta))/Ib[0]) for n in range(NMAX)])
        H = Ch.chebval(wn, c*r)
        print("  %5.1f  %8.4f   %+14.6e      %10.4e   %+10.4e     %.2e"
              % (beta, a, loc, G.min(), d2.max(), np.abs(H/np.exp(a*wn)-1).max()))
    print("")
print("  loc>0 => log G_a is strictly CONVEX at w=0 => G_a not in C (so not an equality point of K).")
print("DONE %.1f s"%(time.time()-t0))
