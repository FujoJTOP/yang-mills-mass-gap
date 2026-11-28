import numpy as np
from scipy.special import ive
print("EST PEAK: 0.01 GB")
print("=== jm=1 single-site: T is DIAGONAL; check whether tau gives a useful bound ===")
print("  V values / multiplicities (from fork1): V=3(m=1), 9/8(m=12), 1(m=12), 1/2(m=6), 1/4(m=6), 1/8(m=24)")
print("  t(V,K) = exp(beta_s*V) * K,  K = t1^0, t1^2, t1^4 depending on #links with j=1")
print("  jm=1: V=3 -> 1 link? (vacuum K=1); V=9/8,1 -> 2 links j=1 (K=t1^2); V=1/2,1/4,1/8 -> 4 links (K=t1^4)")
print()
def t1_(bt): return ive(2,bt)/ive(1,bt)
print("%-8s %-14s %-14s %-14s %-14s %-10s"%("beta","t2/lam1","tau","2*tau","bound useful?","tmin/lam1"))
for beta in (0.5,1.0,2.0,3.0,4.0):
    bs=bt=beta
    s=t1_(bt)
    vals=[]
    for V,m,K in [(3.0,1,1.0),(9.0/8,12,s**2),(1.0,12,s**2),(0.5,6,s**4),(0.25,6,s**4),(0.125,24,s**4)]:
        vals += [np.exp(bs*V)*K]*m
    vals=np.array(sorted(vals))[::-1]
    lam1=vals[0]; t2=vals[1]; tmin=vals[-1]
    tau=0.5*(1-tmin/lam1)
    print("%-8.1f %-14.6e %-14.10f %-14.10f %-10s %-14.6e"%(beta,t2/lam1,tau,2*tau,"YES" if t2/lam1<=2*tau else "NO",tmin/lam1))
print()
print("  => 2*tau ~ 1 => the tau bound is VACUOUS (t2/lam1 << 1 trivially)")
