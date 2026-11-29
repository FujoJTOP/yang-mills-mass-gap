import numpy as np
print("EST PEAK: 0.6 GB")
print("="*78)
print("R174b: validate the curl with a TRANSVERSE polarisation")
print("="*78)
def build(L):
    N=L**4
    def xi(x):
        c=[]
        for _ in range(4): c.append(x%L); x//=L
        return c
    def shift(x,mu):
        c=xi(x); c[mu]=(c[mu]+1)%L
        idx=0
        for m in range(3,-1,-1): idx=idx*L+c[m]
        return idx
    return N,xi,shift
def curl_sq(L,p,e):
    N,xi,shift=build(L)
    ph=np.zeros((4,N),dtype=complex)
    for x in range(N):
        c=xi(x); f=np.exp(1j*sum(p[m]*c[m] for m in range(4)))
        for mu in range(4): ph[mu,x]=f
    a=e[:,None]*ph
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            for x in range(N):
                v=a[mu,x]+a[nu,shift(x,mu)]-a[mu,shift(x,nu)]-a[nu,x]
                s+=abs(v)**2
    return s.real/N
for L in (4,6,8):
    for p1 in (1,2):
        p=np.array([2*np.pi*p1/L,0,0,0])
        e=np.array([0,1.0,0,0])
        phat2=4*np.sin(p[0]/2)**2
        print("  L=%d p1=%d : |curl|^2/N = %.10f   phat^2 = %.10f   ratio %.8f"%(L,p1,curl_sq(L,p,e),phat2,curl_sq(L,p,e)/phat2))
print()
print("  (both transverse polarisations give the same, so the sum over the 2 transverse")
print("   polarisations is 2*phat^2 -- this is the free inverse propagator numerator.)")
