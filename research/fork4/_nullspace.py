import numpy as np, time
t0=time.time()
print("EST PEAK: 1.5 GB")
print("="*78)
print("R177 (round 75): project out the null space and compute c4 for SU(2)")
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
def q0f(bg,a,pl):
    out=np.array([1.0,0,0,0]); k=0
    for (mu,xx,inv) in pl:
        q=qmul(bg[(mu,xx)],qexp2(a[3*k:3*k+3]))
        if inv: q=qconj(q)
        out=qmul(out,q); k+=1
    return out[0]
def hess(L,bg):
    N,xi,idx_of,shift=lib(L); D=12*N
    H=np.zeros((D,D)); h=1e-5; Id=np.eye(12)
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                pl=[(mu,x,False),(nu,shift(x,mu),False),(mu,shift(x,nu),True),(nu,x,True)]
                B=np.zeros((12,12)); a0=np.zeros(12)
                for i in range(12):
                    for j in range(i,12):
                        v=(q0f(bg,a0+h*Id[i]+h*Id[j],pl)-q0f(bg,a0+h*Id[i]-h*Id[j],pl)
                           -q0f(bg,a0-h*Id[i]+h*Id[j],pl)+q0f(bg,a0-h*Id[i]-h*Id[j],pl))/(4*h*h)
                        B[i,j]=-v; B[j,i]=-v
                idxs=[]
                for (mm,xx,_) in pl:
                    for c in range(3): idxs.append(3*(mm*N+xx)+c)
                for r in range(12):
                    for s in range(12): H[idxs[r],idxs[s]]+=B[r,s]
    return H
def gf(H,L,xi,idx_of,shift,N):
    D=12*N; G=np.zeros((D,D))
    for x in range(N):
        c=xi(x); t=[]
        for mu in range(4):
            cm=list(c); cm[mu]=(cm[mu]-1)%L
            for col in range(3):
                t.append((3*(mu*N+x)+col,1.0)); t.append((3*(mu*N+idx_of(cm))+col,-1.0))
        for (p,sp) in t:
            for (q,sq) in t: G[p,q]+=sp*sq
    return H+G
L=2
N,xi,idx_of,shift=lib(L)
zero={(mu,x):np.array([1.0,0,0,0]) for mu in range(4) for x in range(N)}
H0=gf(hess(L,zero),L,xi,idx_of,shift,N)
w,U=np.linalg.eigh(H0)
tol=1e-7
null=(np.abs(w)<tol)
print("  L=%d : dim = %d ; dim(null) = %d ; expected 12 (3 colours x 4 dirs at p=0)"%(L,H0.shape[0],null.sum()))
print("  smallest 14 |eig| :",np.round(np.abs(w)[:14],10))
keep=~null
Uc=U[:,keep]
print("  dim(complement) = %d"%Uc.shape[1])
print("  elapsed %.1fs"%(time.time()-t0))
