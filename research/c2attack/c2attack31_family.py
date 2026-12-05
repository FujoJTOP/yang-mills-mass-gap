# -*- coding: utf-8 -*-
# C2ATTACK-31 part 4: which coefficient families give cos-log-concavity?
# P(u) = sum_n a_{|n|} e^{in theta}.  Test max_u (log P)'' for model families.
import time, numpy as np
t0=time.time()
EST_PEAK=8000*8000*8
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9

def Lpp(a, th):
    """a: array a_n, n=0..N (a_0=1). P=sum_{n in Z} a_{|n|}e^{in th} = a0 + 2 sum a_n cos n th."""
    N=len(a)-1; n=np.arange(1,N+1)
    d=np.empty(N+1); d[0]=a[0]; d[1:]=2*a[1:]
    C=np.cos(np.outer(th,n)); S=np.sin(np.outer(th,n))
    P=a[0]+C@d[1:]
    D1=-(S*(n[None,:]*d[1:][None,:])).sum(1)
    D2=-(C*((n*n)[None,:]*d[1:][None,:])).sum(1)
    H1=D1/P; H2=D2/P-H1*H1
    s=np.sin(th); c=np.cos(th)
    return (H2*s-H1*c)/s**3

def test(name, a, NG=3000):
    th=np.pi*(np.arange(NG)+0.5)/NG
    v=Lpp(a,th)
    if not np.all(np.isfinite(v)):
        print("  %-38s  NUMERICAL FAIL"%name); return
    j=int(np.argmax(v))
    print("  %-38s  max=%+.6e at u=%+.5f  %s"%(name,v[j],np.cos(th[j]),"NEG(ok)" if v[j]<=0 else "*** POSITIVE ***"))

print("="*100); print("A) a_n = r^n exp(-eps n^2),  r=0.5   (interpolates geometric -> Gaussian)")
print("="*100)
N=1500
for eps in [0.0,1e-6,1e-5,1e-4,1e-3,1e-2,0.1,1.0]:
    n=np.arange(N+1); a=np.exp(-eps*n*n)*0.5**n
    test("r=0.5 eps=%g"%eps, a)
print(); print("="*100); print("B) a_n = r^n/(n!)^alpha")
print("="*100)
N=400
n=np.arange(N+1)
from scipy.special import gammaln
for r in [0.5,0.9]:
    for al in [0.05,0.1,0.25,0.5,1.0,2.0]:
        a=np.exp(n*np.log(r)-al*gammaln(n+1))
        test("r=%g  alpha=%g"%(r,al), a, 2000)
print(); print("="*100); print("C) a_n = exp(-n^p)")
print("="*100)
N=800
for p in [1.0,1.02,1.05,1.1,1.25,1.5,2.0,3.0]:
    n=np.arange(N+1); a=np.exp(-(n**p))
    test("p=%g"%p, a, 2000)
print(); print("DONE %.1fs"%(time.time()-t0))
