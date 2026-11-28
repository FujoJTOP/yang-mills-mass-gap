import numpy as np
from scipy.special import ive
from scipy.optimize import brentq
print("EST PEAK: 0.01 GB")
print("=== Migdal-Kadanoff RG for 4D SU(2) lattice gauge theory ===")
print("    character coeffs  fhat_j(beta) = 2(2j+1) I_{2j+1}(beta)/beta ,  j = 0,1/2,1,...  (n=2j+1=1,2,3...)")
print("    MK recursion (d=4):  fhat_j(beta') = [fhat_j(beta)]^(2^(d-1)) = [fhat_j(beta)]^8")
print()
def fhat(n,beta):   # n = 2j+1 = 1,2,3,...
    return 2.0*n*ive(n,beta)/beta
def mk_step(beta, power=8):
    f0=fhat(1,beta)
    target=f0**power
    # solve fhat(1,beta') = target
    lo,hi=1e-6,50.0
    # fhat(1,b) = 2 I1(b)/b -> decreasing for large b? check: I1(b)/b ~ e^b/(b sqrt(b)) so it GROWS. 
    # monotone increasing in b for b>~0? fhat(1,0)=1, fhat(1,1)=1.132, fhat(1,2)=0.918? let me just scan
    return target
print("  sanity: fhat(1,beta) values:",[round(float(fhat(1,b)),10) for b in (0.1,0.5,1.0,2.0,5.0,10.0)])
print("  (note: fhat(1,beta)=2I1(beta)/beta -> 1 as beta->0, increases then decreases? check more)")
print("  fhat(1,beta) for beta=0.01..50 (log):")
for b in (0.01,0.1,0.3,1.0,2.0,3.0,5.0,10.0,20.0,50.0):
    print("    beta=%-7.2f  fhat_1=%.10f  fhat_2=%.10e  ratio r=fhat_2/fhat_1=%.10e"%(b,fhat(1,b),fhat(2,b),fhat(2,b)/fhat(1,b)))
