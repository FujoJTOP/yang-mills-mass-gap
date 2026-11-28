import numpy as np
from scipy.special import ive
print("EST PEAK: 0.05 GB")
np.set_printoptions(precision=8,suppress=True,linewidth=200)
def U(n,x):
    a=np.arccos(np.clip(x,-1,1)); s=np.sin(a)
    return np.where(np.abs(s)>1e-12, np.sin((n+1)*a)/np.where(np.abs(s)>1e-12,s,1.0), (n+1))
xs=np.linspace(-1+1e-9,1-1e-9,2001)
print("=== STEP 1: Poisson kernel positivity  P_r(x)=sum_j r^{2j}(2j+1)U_{2j}(x) ===")
for r in (0.1,0.3,0.5,0.7,0.9):
    P=np.zeros_like(xs)
    for j in range(0,60): P+=r**(2*j)*(2*j+1)*U(2*j,xs)
    print("   r=%.2f : min P=%+.6e  (should be >0)"%(r,P.min()))
print()
print("=== STEP 2: is t_j = I_{j+1}(b)/I_1(b) a Hausdorff moment sequence in s=r^2 ? ===")
print("   criterion: all finite differences  Delta^k t_j >= 0  (complete monotonicity in j)")
for beta in (0.5,1.0,2.0,3.0,5.0):
    t=np.array([ive(j+1,beta)/ive(1,beta) for j in range(0,26)])
    ok=True
    print("  beta=%-4.1f t_0..t_5 = %s"%(beta,np.round(t[:6],8)))
    d=t.copy()
    for k in range(1,8):
        d=np.diff(d)
        print("             Delta^%d: min=%+.4e  all>=0? %s"%(k,d.min(),bool(np.all(d>=-1e-15))))
        if d.min()<-1e-12: ok=False; break
    print("        => complete monotone? %s"%ok)
    print()
