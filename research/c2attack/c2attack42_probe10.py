"""C2ATTACK-42 probe 10 (correct factor 2): equality family G_a = T_beta^{-1}(e^{a w}).
 Chebyshev coefficients: c_0 = I_0(a), c_n = 2 I_n(a)/r_n (n>=1), r_n=I_n(beta)/I_0(beta).
 Then T_beta G_a = e^{a w} exactly (up to truncation).
 Checks: (1) identity; (2) positivity; (3) sign of w^2 coefficient of log G_a at w=0:
   log G_a = log(1 + (c_1/c_0) w + (c_2/c_0)(2w^2-1) + ...) -> w^2 coeff = [2c_2 - c_1^2/(2c_0)]/c_0
   log-convex at 0  <=>  4 c_0 c_2 - c_1^2 > 0.
"""
import numpy as np, time, mpmath as mp
from numpy.polynomial import chebyshev as Ch
t0=time.time(); print("EST PEAK: < 0.3 GB")
mp.mp.dps=60; NMAX=160
wn=np.linspace(-1,1,2001)
print("\n  beta   a        loc=4c0c2-c1^2     min G_a     max(log G_a)''   |T_beta G_a/e^{aw}-1|")
for beta in [0.5,2.3,10.0]:
    Ib=[mp.besseli(n,mp.mpf(beta)) for n in range(NMAX)]
    r=np.array([float(Ib[n]/Ib[0]) for n in range(NMAX)])
    for a in [-0.9*beta,-0.5*beta,-0.1*beta,0.05*beta,0.2*beta,0.5*beta,0.8*beta,0.95*beta]:
        I0=float(mp.besseli(0,mp.mpf(a))); I1=float(mp.besseli(1,mp.mpf(a))); I2=float(mp.besseli(2,mp.mpf(a)))
        c=np.array([2*float(mp.besseli(n,mp.mpf(a)))/r[n] for n in range(NMAX)]); c[0]=I0
        c=c/c[0]
        loc=4*c[0]*c[2]-c[1]**2
        G=Ch.chebval(wn,c); L=np.log(np.abs(G)); d2=np.gradient(np.gradient(L,wn),wn)
        H=Ch.chebval(wn,c*r)
        print("  %5.1f %8.3f  %+14.3e   %10.3e   %+10.3e    %.1e"%(beta,a,loc,G.min(),d2.max(),np.abs(H/np.exp(a*wn)-1).max()))
    print("")
print("  loc>0 => log G_a strictly convex at w=0 => G_a not in C.")
print("DONE %.1f s"%(time.time()-t0))
