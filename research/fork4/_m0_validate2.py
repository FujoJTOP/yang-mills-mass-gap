import numpy as np
print("EST PEAK: 0.4 GB")
print("="*78)
print("R174e: validate M0 -- spectrum must be phat^2 (with gauge fixing: phat^2 and (1+gf)phat^2)")
print("="*78)
def lib(L):
    N=L**4
    def xi(x):
        c=[]
        for _ in range(4): c.append(x%L); x//=L
        return c
    def idx_of(c):
        v=0
        for m in range(3,-1,-1): v=v*L+c[m]
        return v
    def shift(x,mu):
        c=xi(x); c[mu]=(c[mu]+1)%L
        return idx_of(c)
    return N,xi,idx_of,shift
def M0(L,gf=1.0):
    N,xi,idx_of,shift=lib(L); D=4*N
    M=np.zeros((D,D))
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                terms=[(mu*N+x,1.0),(nu*N+shift(x,mu),1.0),(mu*N+shift(x,nu),-1.0),(nu*N+x,-1.0)]
                for (p,sp) in terms:
                    for (q,sq) in terms:
                        M[p,q]+=sp*sq
    for x in range(N):
        c=xi(x); terms=[]
        for mu in range(4):
            cm=list(c); cm[mu]=(cm[mu]-1)%L
            terms.append((mu*N+x,1.0)); terms.append((mu*N+idx_of(cm),-1.0))
        for (p,sp) in terms:
            for (q,sq) in terms:
                M[p,q]+=gf*sp*sq
    return M,N
def phat2(L,n):
    ps=[2*np.pi*a/L for a in n]
    return 4*sum(np.sin(p/2)**2 for p in ps)
for L in (2,3):
    M,N=M0(L)
    w=np.linalg.eigvalsh(M)
    pred=[]
    for n0 in range(L):
        for n1 in range(L):
            for n2 in range(L):
                for n3 in range(L):
                    ph=phat2(L,(n0,n1,n2,n3))
                    pred += [ph,ph,(1+1.0)*ph,(1+1.0)*ph]   # gf=1: 2 transverse, 2 longitudinal*(1+gf)
    pred=np.sort(np.array(pred))
    print("  L=%d : max|eig(M0) - pred| = %.3e"%(L,np.max(np.abs(np.sort(w)-pred))))
    print("        eig range [%.4e, %.4e] ; pred range [%.4e, %.4e]"%(w.min(),w.max(),pred.min(),pred.max()))
