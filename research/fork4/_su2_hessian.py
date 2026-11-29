import numpy as np, time
t0=time.time()
print("EST PEAK: 0.5 GB")
print("="*78)
print("R176: SU(2) Hessian, plaquette-blocked finite differences")
print("="*78)
def qmul(p,q):
    a0,a1,a2,a3=p; b0,b1,b2,b3=q
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3,
                     a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1,
                     a0*b3+a1*b2-a2*b1+a3*b0])
def qconj(p): return np.array([p[0],-p[1],-p[2],-p[3]])
def qexp(a):
    r=np.linalg.norm(a)
    if r<1e-14: return np.array([1.0,0.5*a[0],0.5*a[1],0.5*a[2]])
    s=np.sin(r/2)/r; return np.array([np.cos(r/2),s*a[0]/2*1.0,s*a[1]/2,s*a[2]/2])*1.0
def qexp2(a):
    # exp(i a^c sigma^c /2) = (cos(|a|/2), sin(|a|/2) * ahat)
    r=np.linalg.norm(a)
    if r<1e-12: return np.array([1.0,0.5*a[0],0.5*a[1],0.5*a[2]])
    return np.array([np.cos(r/2), np.sin(r/2)*a[0]/r, np.sin(r/2)*a[1]/r, np.sin(r/2)*a[2]/r])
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
def plaquette_links(L,x,mu,nu,N,shift):
    # standard: (x,mu) (x+mu,nu) (x+nu,mu)^-1 (x,nu)^-1
    return [ (mu,x,False), (nu,shift(x,mu),False), (mu,shift(x,nu),True), (nu,x,True) ]
def q0_plaquette(bgQ,a,pl):
    """bgQ: dict (mu,x)->quaternion ; a: array len 12"""
    out=np.array([1.0,0,0,0])
    k=0
    for (mu,xx,inv) in pl:
        qe=qexp2(a[3*k:3*k+3])
        q=qmul(bgQ[(mu,xx)],qe)
        if inv: q=qconj(q)
        out=qmul(out,q); k+=1
    return out[0]
print("  --- validate: SU(2) at A=0, the Hessian block of one plaquette ---")
L=2; N,xi,idx_of,shift=lib(L)
bgQ={}
for mu in range(4):
    for x in range(N): bgQ[(mu,x)]=np.array([1.0,0,0,0])
pl=plaquette_links(L,0,0,1,N,shift)
print("    plaquette links:",pl)
h=1e-5
H=np.zeros((12,12))
a0=np.zeros(12)
for i in range(12):
    for j in range(12):
        def S(v): return -q0_plaquette(bgQ,v,pl)
        H[i,j]=(S(a0+h*np.eye(12)[i]+h*np.eye(12)[j])-S(a0+h*np.eye(12)[i]-h*np.eye(12)[j])
               -S(a0-h*np.eye(12)[i]+h*np.eye(12)[j])+S(a0-h*np.eye(12)[i]-h*np.eye(12)[j]))/(4*h*h)
print("    Hessian eigenvalues:",np.round(np.sort(np.linalg.eigvalsh(H)),8))
print("    expected for a unit plaquette (all links = identity): the flat direction")
print("    corresponds to the 4 gauge modes; the remaining 8 should be +1/2 each side.")
print("  elapsed %.1fs"%(time.time()-t0))
