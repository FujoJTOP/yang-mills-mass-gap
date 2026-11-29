import numpy as np, time
t0=time.time()
print("EST PEAK: 0.6 GB")
print("="*78)
print("R175b: regulate the zero mode with a mass m^2 and test m-independence of the A-part")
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
def build(L, bgphase):
    """bgphase(x,mu) = background link phase Theta_mu(x)."""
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
def gamma1(L,p,e,eps,m2):
    def bg(x,mu):
        c=[]; xx=x
        for _ in range(4): c.append(xx%L); xx//=L
        return eps*e[mu]*np.cos(sum(p[m]*c[m] for m in range(4)))
    M0=build(L,lambda x,mu:0.0)
    MA=build(L,bg)
    D=M0.shape[0]
    I=np.eye(D)
    s0=np.linalg.slogdet(M0+m2*I)[1]
    sA=np.linalg.slogdet(MA+m2*I)[1]
    return 0.5*(sA-s0)
L=3
p=np.array([2*np.pi/L,0,0,0]); e=np.array([0,1.0,0,0])
print("  L=%d, p=(2pi/L,0,0,0), transverse polarisation"%(L))
print("  %-10s %-10s %-18s %-18s"%("eps","m^2","Gamma1","Gamma1/eps^2"))
for m2 in (1e-2,1e-3,1e-4):
    for eps in (0.02,0.04):
        g=gamma1(L,p,e,eps,m2)
        print("  %-10.2f %-10.0e %-18.10e %-18.8f"%(eps,m2,g,g/eps**2))
    print()
print("  elapsed %.1fs"%(time.time()-t0))
print()
print("  => if Gamma1/eps^2 is stable in m^2 and scales linearly in eps^2,")
print("     the A-dependent part is IR-finite and we can read off c_2(p).")
