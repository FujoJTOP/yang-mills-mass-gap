import numpy as np, mpmath as mp
from c2attack30_kernel import profile

# exact m=2: F2 = 2 + 1/beta - c*R(x), x=2 beta c, c=cos(th/2), R=2 I1'/I1
mp.mp.dps=40
def F2(th,beta):
    c=mp.cos(th/2); x=2*beta*c
    I1=mp.besseli(1,x); Ip=mp.diff(lambda z: mp.besseli(1,z), x)
    R=2*Ip/I1
    return 2+mp.mpf(1)/beta-c*R

for beta in [1,10]:
    thw, F = profile(beta, 2, N=1600)
    idx=[200,400,600,800,1000,1200]
    print("beta",beta)
    for i in idx:
        th=thw[i]
        print("  th=%.4f  kernelF=%.8f  exactF=%.8f  diff=%.2e"%(th,F[i],float(F2(th,beta)),F[i]-float(F2(th,beta))))
