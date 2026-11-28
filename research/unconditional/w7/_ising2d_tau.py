import numpy as np, itertools
print("EST PEAK: 0.05 GB")
def trans_matrix(L, beta):
    n=1<<L
    states=np.array([[ (s>>i)&1 for i in range(L)] for s in range(n)],dtype=np.int8)
    sig=1-2*states.astype(np.float64)     # +-1
    T=np.zeros((n,n))
    rowbond=np.array([sum(sig[s,i]*sig[s,(i+1)%L] for i in range(L)) for s in range(n)])
    for a in range(n):
        colbond=rowbond
        inter=sig[a]@sig.T               # sum_i sigma^a_i sigma^b_i
        E=0.5*(rowbond[a]+rowbond) + inter
        T[a]=np.exp(beta*E)
    return 0.5*(T+T.T)
print("=== 2D Ising transfer matrix: lam2/lam1 vs tau(P), L=4,5,6 ===")
print("%-4s %-7s %-16s %-16s %-16s %-10s"%("L","beta","lam2/lam1","tau(P)","2*tau","tau>=r?"))
for L in (4,5,6):
    for beta in (0.2,0.35,0.44,0.5,0.7,1.0):
        T=trans_matrix(L,beta)
        w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
        v=np.abs(V[:,0]); v/=v.sum()
        D=np.diag(v); B=np.linalg.solve(D, T@D)
        lam1=B[0].sum(); P=B/lam1
        n=P.shape[0]
        tau=0.5*max(np.abs(P[i]-P[j]).sum() for i in range(n) for j in range(n))
        r=w[1]/w[0]
        print("%-4d %-7.2f %-16.10f %-16.10f %-16.10f %-10s"%(L,beta,r,tau,2*tau,"OK" if r<=tau+1e-10 else "VIOLATED"))
    print()
