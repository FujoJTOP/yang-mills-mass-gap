import numpy as np, time
t0=time.time()
print("EST PEAK: 0.8 GB")
print("="*78)
print("R174c: one-loop effective action around a weak plane-wave background")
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
    def shiftm(x,mu):
        c=xi(x); c[mu]=(c[mu]-1)%L
        return idx_of(c)
    return N,xi,shift,shiftm
def quadratic(L, bg, eps, gf=1.0):
    """bg: function (x,mu)->phase  (the background link phase).  returns M (4N x 4N)."""
    N,xi,shift,shiftm=build(L)
    D=4*N
    M=np.zeros((D,D))
    # S2 = (1/2) sum_{x,mu<nu} cos(Theta) (delta a)^2
    # delta a = a_mu(x)+a_nu(x+mu)-a_mu(x+nu)-a_nu(x)
    def add(p,q,c):
        M[p,q]+=c
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                Th=bg(x,mu)+bg(shift(x,mu),nu)-bg(shift(x,nu),mu)-bg(x,nu)
                w=eps*np.cos(Th)
                # coefficient list: (index, sign)
                terms=[(mu*N+x,1.0),(nu*N+shift(x,mu),1.0),(mu*N+shift(x,nu),-1.0),(nu*N+x,-1.0)]
                for (p,sp) in terms:
                    for (q,sq) in terms:
                        M[p,q]+=w*sp*sq
    # gauge fixing: (1/2 gf) sum_x ( sum_mu (a_mu(x)-a_mu(x-mu)) )^2
    for x in range(N):
        terms=[(mu*N+x,1.0) for mu in range(4)]+[(mu*N+shiftm(x,mu),-1.0) for mu in range(4)]
        for (p,sp) in terms:
            for (q,sq) in terms:
                M[p,q]+=gf*sp*sq
    return M
def gamma1(L,eps,p,e,fit_pts=1):
    def bg(x,mu):
        c=[]
        xx=x
        for _ in range(4): c.append(xx%L); xx//=L
        return eps*e[mu]*np.cos(sum(p[m]*c[m] for m in range(4)))
    M0=quadratic(L,lambda x,mu:0.0,1.0)
    MA=quadratic(L,bg,1.0)
    s0=np.linalg.slogdet(M0)[1]
    sA=np.linalg.slogdet(MA)[1]
    return 0.5*(sA-s0)
print("  --- check Gamma1 scales as eps^2 (weak field) ---")
L=4
p=np.array([2*np.pi/L,0,0,0]); e=np.array([0,1.0,0,0])
prev=None
for eps in (0.1,0.2,0.3):
    g=gamma1(L,eps,p,e)
    print("    L=%d eps=%.2f : Gamma1 = %.8e   Gamma1/eps^2 = %.8f"%(L,eps,g,g/eps**2))
    prev=g
print("  elapsed %.1fs"%(time.time()-t0))
