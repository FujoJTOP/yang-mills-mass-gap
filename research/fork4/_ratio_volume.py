import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R64 (9th line): does the RATIO 1 - Z_{n+1}/Z_n cancel the volume ?")
print("="*78)
def Zf(L,n):
    k=np.arange(L); kk=np.where(k<L//2,k,k-L); p=2*np.pi*kk/L
    P=np.meshgrid(p,p,p,p,indexing="ij")
    E=2*np.sqrt(sum(np.sin(x/2)**2 for x in P))
    return np.sum(np.exp(-n*E))
print("%-5s %-8s %-6s %-20s %-20s"%("L","V","n","1-Z_{n+1}/Z_n","times V"))
for n in (2,4,8):
    for L in (6,8,10,12):
        V=L**4
        r=1.0-Zf(L,n+1)/Zf(L,n)
        print("%-5d %-8d %-6d %-20.10e %-20.8f"%(L,V,n,r,r*V))
    print()
print("  => 1 - Z_{n+1}/Z_n is O(V) : it does NOT cancel the volume.")
print("  => the ratio route fails for the same reason as the raw Z_n route.")
print()
print("=== the CORRECT volume-independent object ===")
print("  (Z_n-1)/V = (1/V) int rho(E) e^{-nE} dE   (rho = density of states)")
print("  i.e. the LAPLACE TRANSFORM of the density of states per unit volume.")
print()
L=10; V=L**4
print("  free theory, L=%d : (Z_n-1)/V for n=1..6"%(L))
print("   n   (Z_n-1)/V")
for n in range(1,7):
    print("   %-3d %.10e"%(n,(Zf(L,n)-1)/V))
print()
print("=== so (I3f) is a DENSITY-OF-STATES statement ===")
print("  (I3f) <=> rho(E)/V = 0 for 0 < E < m  with  m = Theta(a)")
print("  i.e. the density of states has a gap at the bottom.")
print()
print("  PERTURBATIVELY: rho(E) ~ E^3 (free-like) all the way down to E=0.")
print("  => the gap is NON-PERTURBATIVE : no order of perturbation theory sees it.")
print("  => this is a reformulation (9th equivalent form), not a new tool.")
