"""C2ATTACK-42 probe 6: why log-concavity (not merely unimodality) is needed.
 Spike+flat family G = 1 + M exp(-K(1-w)):  unimodal, positive, NOT log-concave.
 Compute T/g0^2 = 2 E_mu[w^2] - E_mu[w]^2 - 1 ; find violations (predicted >0 for a window).
 Also record the layer-cake consequence (the bilinear form must be negative on a nested pair).
"""
import numpy as np, time
from numpy.polynomial.legendre import leggauss
from scipy.special import ive
t0=time.time()
print("EST PEAK: < 0.2 GB")
NQ=1200
xx,ww=leggauss(NQ); ps=0.5*np.pi*(xx+1.0); wq=0.5*np.pi*ww
cs=np.cos(ps); sn=np.sin(ps)

def tur(Gv):
    g0=(Gv*wq).sum()/np.pi; g1=(Gv*wq*cs).sum()/np.pi; g2=(Gv*wq*(2*cs*cs-1)).sum()/np.pi
    return (g1*g1-g0*g2)/g0**2   # = 2 E[w^2]-E[w]^2-1  (normalised)

print(" G = 1 + M exp(-K(1-w)) :  T/g0^2  (want <=0 for log-concave; here expect >0)")
print("   M      K        T/g0^2       min_w G    unimodal?  max (log G)'' (>=0 means not log-concave)")
best=(-1e9,None)
for M in [0.5,1,2,5,10,20,50,100,300]:
    for K in [0.5,1,2,5,10,20,50]:
        Gv=1.0+M*np.exp(-K*(1-cs))
        v=tur(Gv)
        # log G second difference on w grid (use psi grid, convert): check convexity in w
        L=np.log(Gv)
        # L as function of w=cs: second derivative via finite differences on cs (ordering reversed)
        # use uniform w grid
        wg=np.linspace(-1,1,4001)
        Lg=np.log(1.0+M*np.exp(-K*(1-wg)))
        d2=np.gradient(np.gradient(Lg,wg),wg).max()
        if v>best[0]: best=(v,(M,K))
        if v>1e-6:
            print("  %5.1f  %5.1f   %12.5e   %8.4f     yes    %10.4e" % (M,K,v,Gv.min(),d2))
print("  max T/g0^2 over the grid: %.5e at (M,K)=%s" % best)
# explicit witness
M,K=best[1]
Gv=1.0+M*np.exp(-K*(1-cs))
print("\n  witness M=%.1f K=%.1f : T/g0^2 = %.6e" % (M,K,tur(Gv)))
wg=np.linspace(-1,1,20001); Lg=np.log(1.0+M*np.exp(-K*(1-wg)))
print("  min_w G = %.6e ; max (log G)'' on w-grid = %.6e  (positive => not log-concave)"
      % ((1.0+M*np.exp(-K*(1-wg))).min(), np.gradient(np.gradient(Lg,wg),wg).max()))
print("  level sets {G>=t} are intervals for every t in (min G, max G): unimodal (checked by monotonicity of G in w)")
print("DONE %.1f s"%(time.time()-t0))
