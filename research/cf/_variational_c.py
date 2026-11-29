import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.02 GB")
def Kcal(W,V,beta):
    def f(t):
        s=np.sin(t/2); x=beta*s*V
        g=1.0 if abs(x)<1e-12 else np.sinh(x)/x
        return np.sin(t/2)**2*np.exp(beta*W*np.cos(t/2))*g
    v,_=quad(f,0,2*np.pi,limit=800)
    return v/np.pi
print("Variational estimate of c for SU(2), (2,1,1) spatial")
print("  trial f = delta on: U(t)=1, U(t+1)= one link flipped by -1")
print("  T[V,V] = M_f(V)^2 * K[V,V] ,  K[V,V]=1 (all overlaps trivial)")
print("  M_f(V)^2 = exp(-2*beta_s*2 plaquettes*2) = exp(-8 beta)  [beta_s=beta]")
print("  T[1,1] = Kcal(3,0)^{N_s} ,  N_s=2")
print()
print("  %-8s %-16s %-16s %-16s %-14s"%("beta","Kcal(3,0)","T[1,1]","T[V,V]","-ln ratio"))
for beta in (0.5,1.0,2.0,4.0):
    k=Kcal(3.0,0.0,beta)
    T11=k**2
    TVV=np.exp(-8*beta)
    print("  %-8.1f %-16.8e %-16.8e %-16.8e %-14.6f"%(beta,k,T11,TVV,-np.log(TVV/T11)))
print()
print("  -ln(T[V,V]/T[1,1]) is a LOWER bound on -ln(lambda_2/lambda_1).")
print("  if it grows like c*beta, then c >= that slope.")
print("  also: Kcal(2,0) and Kcal(1,0) for reference:")
for W in (0.0,1.0,2.0,3.0):
    print("    beta=2.0, W=%.1f : Kcal = %.8e"%(W,Kcal(W,0.0,2.0)))
