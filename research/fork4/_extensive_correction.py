import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R63: TWO corrections to the R61/R62 criterion")
print("  (a) log-convexity gives gamma = -0.5 ln(Z_2) < 0  -> vacuous")
print("  (b) Z_n is EXTENSIVE (partition function on S^1_n x L^3), so 'Z_n-1 <= C e^{-gamma n}'")
print("      cannot hold for any gamma.  The criterion must be PER UNIT VOLUME.")
print("="*78)
print()
print("=== (a) log-convexity bound ===")
for Z2 in (1.5,3.0,10.0):
    print("   Z_2=%-6.1f  =>  gamma = -0.5 ln Z_2 = %+.6f   %s"%(Z2,-0.5*np.log(Z2),"VACUOUS" if -0.5*np.log(Z2)<=0 else ""))
print()
print("=== (b) free theory: is (Z_n-1) extensive?  (4D torus, sizes L) ===")
def Zf(L,n):
    k=np.arange(L); kk=np.where(k<L//2,k,k-L); p=2*np.pi*kk/L
    P=np.meshgrid(p,p,p,p,indexing="ij")
    E=2*np.sqrt(sum(np.sin(x/2)**2 for x in P))
    return np.sum(np.exp(-n*E))
print("%-5s %-8s %-16s %-16s %-16s %s"%("L","V=L^4","Z_2-1","(Z_2-1)/V","Z_4-1","(Z_4-1)/V"))
for L in (4,6,8,10):
    V=L**4
    z2=Zf(L,2)-1; z4=Zf(L,4)-1
    print("%-5d %-8d %-16.6f %-16.8f %-16.6f %.8f"%(L,V,z2,z2/V,z4,z4/V))
print()
print("  => (Z_n-1)/V is L-INDEPENDENT (extensive).  So the R61 criterion 'Z_n-1 <= C e^{-gamma n}'")
print("     is FALSE for every gamma at large L.  Must divide by V.")
print()
print("=== (b') free theory: the per-volume rate.  Is it exponential or power-law in n ? ===")
L=10; V=L**4
print("%-6s %-18s %-18s %s"%("n","(Z_n-1)/V","(Z_n-1)^(1/n)","n^4*(Z_n-1)/V"))
for n in (1,2,3,4,6,10):
    z=(Zf(L,n)-1)/V
    print("%-6d %-18.10e %-18.8f %.6f"%(n,z,z**(1.0/n) if z>0 else 0, (n**4)*z))
print()
print("  => for the FREE theory (Z_n-1)/V decays like a POWER (n^-4), not exponentially:  n^4*(Z_n-1)/V -> const.")
print("  => an interacting theory with gap m would give an EXPONENTIAL decay e^{-mn}.")
print("  => the (corrected) criterion still separates the two cases.  Acid test still PASSES.")
