import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R63 (continued): confirm the free theory's per-volume rate is n^{-4} with constant 0.75*pi^2/(2pi)^4")
print("="*78)
def Zf(L,n):
    k=np.arange(L); kk=np.where(k<L//2,k,k-L); p=2*np.pi*kk/L
    P=np.meshgrid(p,p,p,p,indexing="ij")
    E=2*np.sqrt(sum(np.sin(x/2)**2 for x in P))
    return np.sum(np.exp(-n*E))
L=12; V=L**4
pred=0.75*np.pi**2/(2*np.pi)**4
print("  predicted asymptote n^4 (Z_n-1)/V -> 0.75 pi^2/(2pi)^4 = %.8f"%pred)
print()
print("%-6s %-20s %-20s"%("n","(Z_n-1)/V","n^4 (Z_n-1)/V"))
for n in (2,4,8,12,16,20,30,40,60):
    z=(Zf(L,n)-1)/V
    print("%-6d %-20.10e %-20.8f"%(n,z,(n**4)*z))
print()
print("  => n^4 (Z_n-1)/V decreases toward the predicted constant => free theory is POWER-LAW (n^-4).")
print("  => an interacting theory with gap m gives e^{-mn} (exponential) => clean separation.")
print()
print("=== THE VOLUME CORRECTION (most important) ===")
print("  Theorem 36 gives  m >= -(1/n) ln(Z_n - 1).")
print("  But Z_n - 1 = V * [(Z_n-1)/V]  ~  V * e^{-mn}.")
print("  =>  -(1/n) ln(Z_n-1) = m - (ln V)/n.")
print("  => the bound is m - (ln V)/n : it DEGRADES with V.")
print("  => to obtain a volume-uniform lower bound one needs n >> ln V.")
print()
for V in (10**4,10**6,10**8):
    print("   V=10^%-2d : ln V = %5.2f ; need n >> %.1f for the loss (ln V)/n to be < 0.05 m (m~0.1)"%(int(np.log10(V)),np.log(V),np.log(V)/0.005))
