import numpy as np
print("EST PEAK: 0.01 GB")
print("=== does my R44/R45 bound cover fork2's remaining [C] region? ===")
print("  their region: |x|>pi/2 and S<2.  their example: x=(pi/2, eps, 0, 0)")
print()
print("  my bound for S in [1,2]:  T <= T_max(S) = pi^2/4 + arcsin^2 sqrt(S-1)")
print()
print("  for x=(pi/2, eps, 0, 0):")
print("     S = sin^2(pi/2) + sin^2(eps) = 1 + sin^2 eps")
print("     T = pi^2/4 + eps^2")
print("     arcsin^2 sqrt(S-1) = arcsin^2(sin eps) = eps^2")
print("     => T_max = pi^2/4 + eps^2 = T  EXACTLY (the bound is TIGHT here)")
print()
def S_of(x): return np.sum(np.sin(x)**2)
def T_of(x): return np.sum(x*x)
def f_of(x):
    S=S_of(x); T=T_of(x)
    return (T-S)/(4*S*T)
def G2(S):
    if S<=1: 
        H=np.arcsin(np.sqrt(S))**2
    elif S<=2:
        H=np.pi**2/4+np.arcsin(np.sqrt(S-1))**2
    else:
        return None
    return 1/S-1/H
cf=0.25-1/np.pi**2
print("  eps        S           T           f_actual     G2(S)/4      f<=G2/4?  f<=C_inf?")
for eps in [0.01,0.05,0.1,0.2,0.3,0.5,0.7,0.9]:
    x=np.array([np.pi/2,eps,0,0])
    f=f_of(x); g=G2(S_of(x))/4
    print("  %-8.2f %-11.6f %-11.6f %-12.8f %-12.8f %-9s %s"%(eps,S_of(x),T_of(x),f,g,
        "yes" if f<=g+1e-15 else "NO","yes" if f<=cf+1e-15 else "NO"))
print()
print("=== and the full scan over |x|>pi/2 with S<2 ===")
N=41
u=np.linspace(0,np.pi/2,N)
G=np.stack(np.meshgrid(u,u,u,u,indexing="ij"),axis=-1)
S=np.sum(np.sin(G)**2,axis=-1); T=np.sum(G*G,axis=-1); r=np.sqrt(T)
del G
m=(r>np.pi/2)&(S<2)
with np.errstate(divide="ignore",invalid="ignore"):
    f=np.where((S>1e-14)&(T>1e-14),(T-S)/(4*S*T),0.0)
print("  region size = %d points ; max f = %.12f ; C_inf = %.12f"%(m.sum(),f[m].max(),cf))
print("  => max f in that region is %s C_inf"%("BELOW" if f[m].max()<=cf else "ABOVE"))
print()
print("  elapsed done")
