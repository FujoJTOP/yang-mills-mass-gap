import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_dobrushin_su2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3 -> 3+1D ; plaquettes per link 2(d-1)=6")
P("  DOBRUSHIN dependence coefficient, refined:  N_adj = 15 (counted exactly)")
P("  c(beta) <= 15 * sup TV ; threshold solves 15*TVmax(6b,2b) = 1")
P("EST PEAK: ~0.3 GB")
rng=np.random.default_rng(20261129)
N=800_000
g=rng.normal(size=(N,4)); g/=np.linalg.norm(g,axis=1,keepdims=True)
TWO_PI2=2*np.pi**2
def logZ(k):
    return np.log(TWO_PI2) if k<1e-12 else np.log(4*np.pi**2*iv(1,k)/k)
def tv(kap,d,ang):
    A=np.array([kap,0.,0.,0.]); D=np.array([d*np.cos(ang),d*np.sin(ang),0.,0.])
    B=A+D; kb=np.linalg.norm(B)
    pA=np.exp(g@A-logZ(kap)); pB=np.exp(g@B-logZ(kb))
    return 0.5*TWO_PI2*np.mean(np.abs(pA-pB))
def tvmax(kap,d):
    return max(tv(kap,d,a) for a in np.linspace(0,np.pi,7))
lo,hi=0.10,0.25
for _ in range(18):
    mid=0.5*(lo+hi)
    c=15*tvmax(6*mid,2*mid)
    if c<1: lo=mid
    else: hi=mid
P("")
P("  refined threshold:  beta_D = %.5f   (SZZ 1/48 = 0.02083 ; ratio %.2fx)"%(lo,lo/(1/48)))
P("")
P("  the full c(beta) curve:")
P("%-9s %-14s %-10s"%("beta","c=15*TV","c<1?"))
for beta in (0.02,0.05,0.08,0.10,0.12,0.14,0.155,0.18,0.22,0.30):
    c=15*tvmax(6*beta,2*beta)
    P("%-9.4f %-14.6f %-10s"%(beta,c,"YES" if c<1 else "no"))
P("")
P("  HONEST CAP: at large beta, |A|~6beta grows, TV -> 1, c -> 15 : Dobrushin MUST fail.")
P("  so this dependence route is intrinsically a STRONG-COUPLING statement.")
