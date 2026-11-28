import numpy as np
print("EST PEAK: 1.0 GB")
def trans_matrix(L, beta):
    n=1<<L
    sig=1-2*np.array([[ (s>>i)&1 for i in range(L)] for s in range(n)],dtype=np.float64)
    rowbond=np.array([sum(sig[s,i]*sig[s,(i+1)%L] for i in range(L)) for s in range(n)])
    T=np.empty((n,n))
    for a in range(n):
        T[a]=np.exp(beta*(0.5*(rowbond[a]+rowbond)+sig[a]@sig.T))
    return 0.5*(T+T.T)
bc=0.5*np.log(1+np.sqrt(2))
print("=== 2D Ising ORDERED phase: is m_lattice proportional to eps=beta_c-beta ? (nu=1) ===")
print("%-6s %-9s %-18s %-18s %-14s %-14s"%("L","eps","lam2/lam1","m_lattice","m/eps","m/eps (large L)"))
for L in (6,7,8):
    for eps in (0.20,0.10,0.05,0.02):
        beta=bc-eps
        T=trans_matrix(L,beta)
        w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
        r=w[1]/w[0]; m=-np.log(r)
        print("%-6d %-9.3f %-18.10f %-18.10f %-14.6f"%(L,eps,r,m,m/eps))
    print()
print("=== exact 2D Ising: xi = 1/(2|K-Kc|) near Tc  => m=1/xi = 2 eps (leading) ===")
print("    so m/eps -> 2 as eps->0, L->inf")
print()
print("=== check the L-dependence at fixed eps (should saturate once L >> xi) ===")
print("%-8s %-9s"%("eps","m/eps at L=6,7,8"))
for eps in (0.20,0.10,0.05,0.02):
    vals=[]
    for L in (6,7,8):
        T=trans_matrix(L,bc-eps)
        w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
        vals.append(-np.log(w[1]/w[0])/eps)
    print("%-8.3f %s"%(eps,np.round(vals,6)))
