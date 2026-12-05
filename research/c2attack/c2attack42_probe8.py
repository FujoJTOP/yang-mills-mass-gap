"""C2ATTACK-42 probe 8: the equality family  G_a := T_beta^{-1}(e^{a w}).
 Chebyshev coefficients: g_n = I_n(a)/r_n  (n>=1), g_0 = I_0(a)  [normalised so T_beta G = e^{a w}].
 Checks: (1) T_beta G_a == e^{aw} (identity, up to precision of the truncation);
         (2) min G_a > 0 ?
         (3) sign of (log G_a)''  -> log-convex (excluded from C) or log-concave (equality point in C)?
 across beta in {0.5, 2.3, 10} and rho = a/beta in (-1,1).
"""
import numpy as np, time
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import chebyshev as Ch
from scipy.special import ive
t0=time.time(); print("EST PEAK: < 0.3 GB")
NQ=2000; xx,ww=leggauss(NQ); ps=0.5*np.pi*(xx+1.0); cs=np.cos(ps)
wn = np.linspace(-1,1,4001)
print("\n  beta   a=rho*beta   min G_a     max(log G_a)''   |T_beta G_a/e^{aw}-1|max")
for beta in [0.5,2.3,10.0]:
    for rho in [-0.95,-0.7,-0.3,0.1,0.3,0.5,0.7,0.9,0.99]:
        a = rho*beta
        N=600
        r = np.array([ive(n,beta)/ive(0,beta) for n in range(N)])
        In = np.array([ive(n,a) for n in range(N)])*np.exp(abs(a))   # ive = exp(-x)I_n
        In = In*np.exp(-abs(a))
        coefG = In/r
        H = Ch.chebval(wn, coefG*r)
        target = np.exp(a*wn)
        G = Ch.chebval(wn, coefG)
        L = np.log(np.abs(G))
        d2 = np.gradient(np.gradient(L,wn),wn)
        print("  %5.1f  %8.4f   %10.4e    %+10.4e      %.2e" %
              (beta,a,G.min(),d2.max(),np.abs(H/target-1).max()))
    print("")
print("  NOTE: (log G_a)''>0 means log-CONVEX -> G_a not in C (so not an equality point of K).")
print("DONE %.1f s"%(time.time()-t0))
