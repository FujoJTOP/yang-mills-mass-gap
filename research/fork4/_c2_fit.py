import numpy as np, time
t0=time.time()
print("EST PEAK: 0.8 GB")
print("="*78)
print("R175c: c2(p) for several momenta -> extract the p^4 coefficient c4")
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
def build(L,bgphase):
    N,xi,idx_of,shift=lib(L); D=4*N
    M=np.zeros((D,D))
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                Th=bgphase(x,mu)+bgphase(shift(x,mu),nu)-bgphase(shift(x,nu),mu)-bgphase(x,nu)
                w=np.cos(Th)
                t=[(mu*N+x,1.0),(nu*N+shift(x,mu),1.0),(mu*N+shift(x,nu),-1.0),(nu*N+x,-1.0)]
                for (p,sp) in t:
                    for (q,sq) in t: M[p,q]+=w*sp*sq
    for x in range(N):
        c=xi(x); t=[]
        for mu in range(4):
            cm=list(c); cm[mu]=(cm[mu]-1)%L
            t.append((mu*N+x,1.0)); t.append((mu*N+idx_of(cm),-1.0))
        for (p,sp) in t:
            for (q,sq) in t: M[p,q]+=sp*sq
    return M
def c2(L,p,e,m2=1e-4,eps=0.02):
    def bg(x,mu):
        c=[]; xx=x
        for _ in range(4): c.append(xx%L); xx//=L
        return eps*e[mu]*np.cos(sum(p[m]*c[m] for m in range(4)))
    M0=build(L,lambda x,mu:0.0); MA=build(L,bg)
    D=M0.shape[0]; I=np.eye(D)
    g=0.5*(np.linalg.slogdet(MA+m2*I)[1]-np.linalg.slogdet(M0+m2*I)[1])
    return g/eps**2
L=3
combos=[(1,0,0,0),(1,1,0,0),(1,1,1,0),(1,1,1,1),(2,0,0,0),(2,2,0,0)]
print("  %-14s %-10s %-10s %-16s"%("p(units 2pi/L)","p^2","phat^2","c2(p)"))
rows=[]
for n in combos:
    p=np.array([2*np.pi*a/L for a in n])
    e=np.array([0,1.0,0,0])
    # ensure transverse: if p1 only, e is transverse; else need e orthogonal to p
    if n[0]!=0 and n[1]==0 and n[2]==0 and n[3]==0:
        e=np.array([0,1.0,0,0])
    else:
        # pick e perpendicular to p
        pp=p/np.linalg.norm(p)
        cand=np.array([0,1.0,0,0])
        cand=cand-(cand@pp)*pp
        if np.linalg.norm(cand)<1e-9:
            cand=np.array([0,0,1.0,0]); cand=cand-(cand@pp)*pp
        e=cand/np.linalg.norm(cand)
    ph2=4*sum(np.sin(x/2)**2 for x in p)
    c=c2(L,p,e)
    rows.append((p@[1,1,1,1], np.sum(p**2), ph2, c, n))
    print("  %-14s %-10.4f %-10.4f %-16.8f"%(str(n),np.sum(p**2),ph2,c))
print()
rows=[r for r in rows if r[2]>1e-9]
ph=np.array([r[2] for r in rows]); cc=np.array([r[3] for r in rows])
A=np.vstack([ph,ph**2]).T
coef,res,_,_=np.linalg.lstsq(A,cc,rcond=None)
print("  fit  c2 = a*phat^2 + b*phat^4 :")
print("     a = %.8f ; b = %.8f ; residual %.3e"%(coef[0],coef[1],np.linalg.norm(A@coef-cc)))
print("  elapsed %.1fs"%(time.time()-t0))
print()
print("  => b is the one-loop coefficient of (phat^2)^2.  the artifact is proportional to")
print("     sum p^4, so we need the fit against sum p^4 (not (phat^2)^2) at small p.")
