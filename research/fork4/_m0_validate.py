import numpy as np
print("EST PEAK: 0.4 GB")
print("="*78)
print("R174d: validate M0 -- its spectrum must be phat^2 (free inverse propagator)")
print("="*78)
def build(L):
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
    return N,xi,shift
def M0(L,gf=1.0):
    N,xi,shift=build(L); D=4*N
    M=np.zeros((D,D))
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                terms=[(mu*N+x,1.0),(nu*N+shift(x,mu),1.0),(mu*N+shift(x,nu),-1.0),(nu*N+x,-1.0)]
                for (p,sp) in terms:
                    for (q,sq) in terms:
                        M[p,q]+=sp*sq
    # gauge fixing: sum_mu (a_mu(x) - a_mu(x-mu)) , no 1/2
    for x in range(N):
        c=[]
        xx=x
        for _ in range(4): c.append(xx%L); xx//=L
        terms=[]
        for mu in range(4):
            cm=list(c); cm[mu]=(cm[mu]-1)%L
            terms.append((mu*N+x,1.0)); terms.append((mu*N+idx_of(cm),-1.0))
        for (p,sp) in terms:
            for (q,sq) in terms:
                M[p,q]+=gf*sp*sq
    return M,N
for L in (2,3,4):
    M,N=M0(L)
    w=np.linalg.eigvalsh(M)
    # predicted: for each momentum p, 2 transverse directions with phat^2 and
    # 2 longitudinal directions with (1+gf)*phat^2?  check the distinct values
    print("  L=%d : N=%d D=%d ; min eig %.6e ; distinct eigenvalues (rounded): %s"%(
        L,N,4*N,w.min(),sorted(set(np.round(w,6)))[:8]))
    # compare against phat^2 values
    ps=[]
    for n in range(L):
        ps.append(2*np.pi*n/L)
    phat=sorted(set(np.round([4*sum(np.sin(p/2)**2 for p in (ps[a],ps[b],ps[c],ps[d])) for a in range(L) for b in range(L) for c in range(L) for d in range(L)],6)))
    print("        phat^2 values: %s"%phat[:8])
