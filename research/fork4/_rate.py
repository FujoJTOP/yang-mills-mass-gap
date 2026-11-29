import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.1 GB")
print("="*78)
print("R189b: the decay rate of the product-kernel gap m(K) for large beta_t")
print("="*78)
def chars(theta,j):
    if abs(np.sin(theta/2))<1e-12: return 2*j+1.0
    return np.sin((j+0.5)*theta)/np.sin(theta/2)
s,_=quad(lambda t: np.sin(t/2)**2,0,2*np.pi)
NORM=1.0/(s*4*np.pi)
def lam(j,beta):
    f=lambda t: np.sin(t/2)**2*4*np.pi*NORM*np.exp(beta*np.cos(t/2))*chars(t,j)
    v,_=quad(f,0,2*np.pi,limit=600)
    return v/(2*j+1.0)
betas=[2,4,8,16,32,64,128]
print("  %-10s %-14s %-16s"%("beta_t","lam_1/2/lam_0","m(K)"))
ms=[]
for b in betas:
    l0=lam(0,b); lh=lam(0.5,b)
    r=lh/l0; m=-np.log(r); ms.append(m)
    print("  %-10d %-14.10f %-16.10f"%(b,r,m))
print()
x=np.array(betas,dtype=float); y=np.array(ms)
A=np.vstack([np.ones_like(x),x]).T
coef,_,_,_=np.linalg.lstsq(A,np.log(y),rcond=None)
print("  fit ln m = %.6f + %.6f * beta   => m ~ e^{%.6f beta}"%(coef[0],coef[1],coef[1]))
print("  (fit over all beta: 2..128)")
mask=x>=16
coef2,_,_,_=np.linalg.lstsq(np.vstack([np.ones(mask.sum()),x[mask]]).T,np.log(y[mask]),rcond=None)
print("  fit over beta>=16          => slope = %.6f"%coef2[1])
print()
c_req=1.0/(8*22.0/(48*np.pi**2))
print("  c_req (a ~ e^{-c_req beta}, from 8*b_0, b_0=22/(48 pi^2)) = %.10f"%c_req)
print()
print("  => if the slope is ~-0.5 while c_req = 2.69, then m(K) decays FAR slower than a.")
print("     That means at beta_s=0 the gap is much LARGER than a  =>  the whole content of")
print("     (I3f) is that the plaquette coupling SUPPRESSES the gap from e^{-s beta} to e^{-c_req beta}.")
SLOPE=coef2[1]
print()
print("  suppression needed: e^{%.4f beta}  (exponent gap = %.4f)"%(c_req+SLOPE, c_req+SLOPE))
