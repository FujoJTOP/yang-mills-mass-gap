import numpy as np, time
t0=time.time()
print("EST PEAK: 1.2 GB")
print("="*78)
print("R176b: full SU(2) Hessian -> c2(p) -> c4")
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
def plaquettes(L,N,shift):
    out=[]
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                out.append([(mu,x,False),(nu,shift(x,mu),False),(mu,shift(x,nu),True),(nu,x,True)])
    return out
def q0p(bgQ,a,pl):
    out=np.array([1.0,0,0,0]); k=0
    for (mu,xx,inv) in pl:
        q=qmul(bgQ[(mu,xx)],qexp2(a[3*k:3*k+3]))
        if inv: q=qconj(q)
        out=qmul(out,q); k+=1
    return out[0]
def hessian(L,bgQ):
    N,xi,idx_of,shift=lib(L); D=12*N
    H=np.zeros((D,D)); pls=plaquettes(L,N,shift)
    h=1e-5; Id=np.eye(12)
    for pl in pls:
        # local 12x12 block
        B=np.zeros((12,12)); a0=np.zeros(12)
        for i in range(12):
            for j in range(i,12):
                v=(q0p(bgQ,a0+h*Id[i]+h*Id[j],pl)-q0p(bgQ,a0+h*Id[i]-h*Id[j],pl)
                   -q0p(bgQ,a0-h*Id[i]+h*Id[j],pl)+q0p(bgQ,a0-h*Id[i]-h*Id[j],pl))/(4*h*h)
                B[i,j]=-v; B[j,i]=-v
        # scatter
        idxs=[]
        for (mu,xx,inv) in pl:
            for c in range(3): idxs.append(3*(mu*N+xx)+c)
        for r in range(12):
            for s in range(12): H[idxs[r],idxs[s]]+=B[r,s]
    return H,N,xi,idx_of,shift
def gauge_fix(H,L,xi,idx_of,shift,N,gf=1.0):
    D=12*N
    G=np.zeros((D,D))
    for x in range(N):
        c=xi(x); t=[]
        for mu in range(4):
            cm=list(c); cm[mu]=(cm[mu]-1)%L
            for col in range(3):
                t.append((3*(mu*N+x)+col,1.0)); t.append((3*(mu*N+idx_of(cm))+col,-1.0))
        for (p,sp) in t:
            for (q,sq) in t: G[p,q]+=gf*sp*sq
    return H+G
def c2(L,n,polar,eps=0.02,m2=1e-4,gf=1.0):
    N,xi,idx_of,shift=lib(L)
    zero={(mu,x):np.array([1.0,0,0,0]) for mu in range(4) for x in range(N)}
    H0=gauge_fix(hessian(L,zero)[0],L,xi,idx_of,shift,N,gf)
    p=np.array([2*np.pi*a/L for a in n])
    bg={}
    for mu in range(4):
        for x in range(N):
            cc=xi(x); ph=sum(p[m]*cc[m] for m in range(4))
            bg[(mu,x)]=qexp2(np.array([eps*polar[mu]*np.cos(ph),0.0,0.0]))
    H1=gauge_fix(hessian(L,bg)[0],L,xi,idx_of,shift,N,gf)
    D=H0.shape[0]; I=np.eye(D)
    return 0.5*(np.linalg.slogdet(H1+m2*I)[1]-np.linalg.slogdet(H0+m2*I)[1])/eps**2
L=2
print("  L=%d  D=12N=%d"%(L,12*L**4))
print("  %-12s %-10s %-16s"%("n","phat^2","c2"))
for n in [(1,0,0,0),(1,1,0,0)]:
    p=np.array([2*np.pi*a/L for a in n]); ph2=4*sum(np.sin(x/2)**2 for x in p)
    pol=np.array([0,1.0,0,0])
    print("  %-12s %-10.4f %-16.8f"%(str(n),ph2,c2(L,n,pol)))
print("  elapsed %.1fs"%(time.time()-t0))
