import numpy as np, time
t0=time.time()
print("EST PEAK: 2.5 GB")
print("="*78)
print("R179b: project the null space for BOTH U(1) and SU(2)")
print("="*78)
def qmul(p,q):
    a0,a1,a2,a3=p; b0,b1,b2,b3=q
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0])
def qconj(p): return np.array([p[0],-p[1],-p[2],-p[3]])
def qexp2(a):
    r=np.linalg.norm(a)
    if r<1e-12: return np.array([1.0,0.5*a[0],0.5*a[1],0.5*a[2]])
    return np.array([np.cos(r/2),np.sin(r/2)*a[0]/r,np.sin(r/2)*a[1]/r,np.sin(r/2)*a[2]/r])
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
def u1_hess(L,phfun):
    N,xi,idx_of,shift=lib(L); D=4*N; M=np.zeros((D,D))
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                Th=phfun(x,mu)+phfun(shift(x,mu),nu)-phfun(shift(x,nu),mu)-phfun(x,nu)
                w=np.cos(Th)
                t=[(mu*N+x,1.0),(nu*N+shift(x,mu),1.0),(mu*N+shift(x,nu),-1.0),(nu*N+x,-1.0)]
                for (p,sp) in t:
                    for (q,sq) in t: M[p,q]+=w*sp*sq
    return M
def u1_gf(M,L,xi,idx_of,shift,N):
    D=4*N; G=np.zeros((D,D))
    for x in range(N):
        cc=xi(x); t=[]
        for mu in range(4):
            cm=list(cc); cm[mu]=(cm[mu]-1)%L
            t.append((mu*N+x,1.0)); t.append((mu*N+idx_of(cm),-1.0))
        for (p,sp) in t:
            for (q,sq) in t: G[p,q]+=sp*sq
    return M+G
def projected_gamma1(H0,H1):
    w0,U0=np.linalg.eigh(H0); keep=np.abs(w0)>1e-7
    Uc=U0[:,keep]; s0=np.sum(np.log(w0[keep]))
    R=Uc.T@H1@Uc
    return 0.5*(np.linalg.slogdet(R)[1]-s0)
L=3; N,xi,idx_of,shift=lib(L)
print("  U(1) with projection, L=%d (D=%d)"%(L,4*N))
M0=u1_gf(u1_hess(L,lambda x,mu:0.0),L,xi,idx_of,shift,N)
w=np.sort(np.abs(np.linalg.eigvalsh(M0)))
print("    dim ker(U1) = %d (expected 4)"%int((w<1e-7).sum()))
print("    %-12s %-10s %-14s"%("n","phat^2","c2"))
for n in [(1,0,0,0),(1,1,0,0),(1,1,1,0),(1,1,1,1),(2,0,0,0)]:
    p=np.array([2*np.pi*a/L for a in n]); ph2=4*sum(np.sin(x/2)**2 for x in p)
    def ph(x,mu):
        cc=xi(x); return 0.02*np.cos(sum(p[m]*cc[m] for m in range(4))) if mu==1 else 0.0
    M1=u1_gf(u1_hess(L,ph),L,xi,idx_of,shift,N)
    print("    %-12s %-10.4f %-14.8f"%(str(n),ph2,projected_gamma1(M0,M1)/0.02**2))
print("  elapsed %.1fs"%(time.time()-t0))
