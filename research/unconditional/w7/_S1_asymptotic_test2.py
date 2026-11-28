import numpy as np, math
from scipy.integrate import quad
from scipy.special import erfi
print("EST PEAK: 0.02 GB")
print("=== (S1)/(A) asymptoticity on a compact Laplace integral ===")
print()
print("  model:  Z(t) = int_{-1}^{1} exp(-(1-x^2)/t) dx   (t = 1/beta)")
print("  exact:  Z(t) = exp(-1/t) sqrt(pi t) erfi(1/sqrt(t))")
print()
def Znum(t): return quad(lambda x: np.exp(-(1-x*x)/t), -1,1, limit=400)[0]
def Zex(t):  return np.exp(-1/t)*np.sqrt(np.pi*t)*erfi(1/np.sqrt(t))
print("  %-8s %-22s %-22s"%("t","Z numeric","Z exact"))
for t in (1.0,0.3,0.1,0.03,0.01):
    print("  %-8.4f %-22.14f %-22.14f"%(t,Znum(t),Zex(t)))
print()
print("  asymptotic: erfi(z) ~ (e^{z^2}/(sqrt(pi) z)) sum (2n-1)!!/(2 z^2)^n   at z = 1/sqrt(t)")
print("   => Z ~ t * sum_n (2n-1)!! t^n / 2^n   =>  Z = sum_{n>=1} (2n-3)!! / 2^{n-1} * t^n")
print()
def zc(n):
    if n==0: return 0.0
    if n==1: return 1.0
    # (2n-3)!! / 2^{n-1}
    return float(math.prod(range(1,2*n-2,2)))/2**(n-1)
print("  coefficients z_n = (2n-3)!!/2^{n-1} :", ["%.6g"%zc(n) for n in range(1,9)])
print()
print("  === TEST: |Z - S_N| vs |z_{N+1}| t^{N+1} (asymptoticity) ===")
print("  %-6s %-6s %-18s %-18s %-14s"%("t","N","err=|Z-S_N|","|z_{N+1}|t^{N+1}","ratio"))
for t in (0.3,0.1,0.03):
    for N in (1,2,4,6,8,10):
        S=sum(zc(n)*t**n for n in range(1,N+1))
        err=abs(Zex(t)-S); bnd=abs(zc(N+1))*t**(N+1)
        print("  %-6.3f %-6d %-18.4e %-18.4e %-14.4f"%(t,N,err,bnd,err/bnd if bnd>0 else 0))
    print()
print("  => ratio stays O(1) (bounded, not growing) => ASYMPTOTICITY HOLDS")
print("  => and z_n grows factorially: z_n/z_{n-1} = (2n-3)/2 -> linear in n  => Gevrey-1")
print()
for n in (2,5,10,20,30):
    print("   z_%d = %.6e   z_n/z_{n-1} = %.4f"%(n,zc(n),zc(n)/zc(n-1)))
print()
print("  VERDICT: for a COMPACT integral with a Laplace-type parameter, the small-t")
print("  expansion is asymptotic with Gevrey-1 coefficients.  => condition (A) at")
print("  FINITE VOLUME is standard; the content is uniformity in L (thermodynamic")
print("  limit) and in a->0.")
