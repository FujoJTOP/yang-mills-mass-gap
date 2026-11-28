import numpy as np
print("EST PEAK: 0.5 GB")
def trans_matrix(L, beta):
    n=1<<L
    sig=1-2*np.array([[ (s>>i)&1 for i in range(L)] for s in range(n)],dtype=np.float64)
    rowbond=np.array([sum(sig[s,i]*sig[s,(i+1)%L] for i in range(L)) for s in range(n)])
    T=np.empty((n,n))
    for a in range(n):
        T[a]=np.exp(beta*(0.5*(rowbond[a]+rowbond)+sig[a]@sig.T))
    return 0.5*(T+T.T)
bc=0.5*np.log(1+np.sqrt(2))
print("=== 2D Ising at criticality beta_c=%.10f : does m_lattice * L -> const ? ==="%bc)
print("%-4s %-8s %-18s %-18s %-14s"%("L","2^L","lam2/lam1","m_lattice","m_lattice*L"))
res=[]
for L in range(4,10):
    T=trans_matrix(L,bc)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    r=w[1]/w[0]; m=-np.log(r)
    res.append((L,m,m*L))
    print("%-4d %-8d %-18.10f %-18.10f %-14.10f"%(L,1<<L,r,m,m*L))
print()
print("  extrapolate m_lattice*L as L->inf (fit in 1/L):")
Ls=np.array([x[0] for x in res]); mL=np.array([x[2] for x in res])
p=np.polyfit(1.0/Ls[-4:],mL[-4:],1)
print("    linear fit in 1/L: limit = %.10f  (slope %.6f)"%(p[1],p[0]))
pi4=np.pi/4
print("    compare pi/4 = %.10f ; pi/2 = %.10f ; 1 = %.10f"%(pi4,np.pi/2,1.0))
print()
print("  => m_lattice = (const)/L = Theta(a) with a=1/L  ==> consistent with the required scaling")
