import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.1 GB")
print("="*78)
print("R189c: verify m(K)*beta -> 3/2  and the saddle-point prediction")
print("="*78)
def chars(t,j):
    if abs(np.sin(t/2))<1e-12: return 2*j+1.0
    return np.sin((j+0.5)*t)/np.sin(t/2)
s,_=quad(lambda t: np.sin(t/2)**2,0,2*np.pi); NORM=1.0/(s*4*np.pi)
def lam(j,beta):
    f=lambda t: np.sin(t/2)**2*4*np.pi*NORM*np.exp(beta*np.cos(t/2))*chars(t,j)
    v,_=quad(f,0,2*np.pi,limit=800); return v/(2*j+1.0)
print()
print("  saddle-point prediction: lam_1/2/lam_0 = <cos(theta/2)> = 1 - (3/2)/beta + O(1/beta^2)")
print("  => m(K) = -ln(1 - 3/(2 beta)) = 3/(2 beta) + O(1/beta^2)")
print()
print("  %-8s %-14s %-16s %-16s %-12s"%("beta","lam_1/2/lam_0","m(K)","m(K)*beta","3/(2beta)"))
for b in (4,8,16,32,64,128,256,512):
    l0=lam(0,b); lh=lam(0.5,b)
    r=lh/l0; m=-np.log(r)
    pred=1-1.5/b
    print("  %-8d %-14.10f %-16.10f %-16.10f %-12.10f"%(b,r,m,m*b,1.5/b))
print()
print("  => m(K)*beta must approach 1.5 from above; check the last column.")
print()
print("  --- ratio to the continuum string scale ---")
c_req=1.0/(8*22.0/(48*np.pi**2))
for b in (64,128,256):
    l0=lam(0,b); lh=lam(0.5,b); m=-np.log(lh/l0)
    a=np.exp(-c_req*b)
    print("  beta=%-5d m(K)=%.6e  a=%.6e  m(K)/a=%.6e"%(b,m,a,m/a))
print()
print("  => m(K)/a -> infinity, i.e. at beta_s=0 the gap is ASTRONOMICALLY larger than a.")
print("     (I3f) needs m(beta,beta) ~ a, so the plaquette coupling must suppress the gap")
print("     by a factor ~ (2/3) beta exp(-2.69 beta).  THAT is the entire content of (I3f).")
