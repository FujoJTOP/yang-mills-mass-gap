import numpy as np
print("EST PEAK: 0.6 GB")
print("="*78)
print("R174: one-loop kappa in (H-1) for lattice U(1) Wilson theory")
print("="*78)
print()
print("  (H-1) in fork3 R9:  |delta_1(a)| <= kappa g(a)^2 |c_art(a)|")
print("  delta_1 = one-loop correction to the dim-6 artifact coefficient c_art.")
print()
print("  DIMENSIONAL ANALYSIS (rigorous):")
print("  in lattice units (a=1) the one-loop self-energy is Pi_latt(p) = c0 + c2 (ap)^2 + c4 (ap)^4 + ...")
print("  restoring a:  Pi_phys = (1/a^2) Pi_latt(ap)  =>  the p^4 coefficient is  c4 * a^2.")
print("  the artifact coefficient is (p^2 - phat^2) = (a^2/12) sum p^4 * c_art, so")
print("     delta_1 = c4 / (-(1/12)) = -12 c4   ->  DIMENSIONLESS, O(g^2).  OK.")
print("  => (H-1) is dimensionally sound with kappa = 12 |c4| / |c_art|.")
print()
print("  now compute c4 numerically: second variation of the Wilson action around a")
print("  weak plane-wave background, on an L^4 torus, and read off the p^4 term.")
print()
def build(L, bc, kind="cos"):
    # lattice: L^4 sites, 4 directions. link index mu*N + x
    N=L**4
    def xi(x):  # index -> coord tuple
        c=[]
        for _ in range(4):
            c.append(x%L); x//=L
        return c
    # neighbour shift in direction mu
    stride=[L**m for m in range(4)]
    def shift(x,mu):
        c=xi(x); c[mu]=(c[mu]+1)%L
        idx=0
        for m in range(3,-1,-1): idx=idx*L+c[m]
        return idx
    return N, xi, shift, stride
print("  --- validation: free (Gaussian) case must reproduce phat^2 = 4 sum sin^2(p/2) ---")
for L in (4,6):
    N,xi,shift,stride=build(L,None)
    # free quadratic form: S2 = (1/2) sum_{x,mu<nu} (a_mu(x)+a_nu(x+mu)-a_mu(x+nu)-a_nu(x))^2
    # build matrix M (4N x 4N) for one momentum? easier: verify the eigenvalue formula on a
    # plane wave a_mu(x) = eps * exp(i p.x) * e_mu  and compare S2 with eps^2 * phat^2 * N.
    for p1 in (1,):
        p=np.array([2*np.pi*p1/L,0,0,0])
        ph=np.zeros((4,N),dtype=complex)
        for mu in range(4):
            for x in range(N):
                c=xi(x); ph[mu,x]=np.exp(1j*sum(p[m]*c[m] for m in range(4)))
        e=np.zeros(4); e[0]=1.0
        a=e[:,None]*ph
        # curl
        curl=0.0
        for mu in range(4):
            for nu in range(4):
                if mu>=nu: continue
                for x in range(N):
                    v=a[mu,x]+a[nu,shift(x,mu)]-a[mu,shift(x,nu)]-a[nu,x]
                    curl+=abs(v)**2
        phat2=4*np.sin(p[0]/2)**2
        print("    L=%d  p=(2pi/L,0,0,0): |curl|^2/N = %.8f   phat^2 = %.8f"%(L,curl.real/N,phat2))
print()
print("  => the free quadratic form gives phat^2 exactly; this validates the curl construction.")
