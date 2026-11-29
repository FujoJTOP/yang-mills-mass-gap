import numpy as np, time
t0=time.time()
print("EST PEAK: 2.5 GB")
print("="*78)
print("R179b: SU(2) c4 on L=3 (and check L-stability)")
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
def hess(L,bg,h=1e-4):
    N,xi,idx_of,shift=lib(L); D=12*N
    H=np.zeros((D,D)); Id=np.eye(12)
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
def gf(H,L,xi,idx_of,shift,N,gf=1.0):
    D=12*N; G=np.zeros((D,D))
    for x in range(N):
        for c in range(3):
            cc=xi(x); t=[]
            for mu in range(4):
                cm=list(cc); cm[mu]=(cm[mu]-1)%L
                t.append((3*(mu*N+x)+c,1.0)); t.append((3*(mu*N+idx_of(cm))+c,-1.0))
            for (p,sp) in t:
                for (q,sq) in t: G[p,q]+=gf*sp*sq
    return H+G
def run(L,combos):
    N,xi,idx_of,shift=lib(L)
    zero={(mu,x):np.array([1.0,0,0,0]) for mu in range(4) for x in range(N)}
    H0=gf(hess(L,zero),L,xi,idx_of,shift,N)
    w0,U0=np.linalg.eigh(H0)
    keep=np.abs(w0)>1e-7
    Uc=U0[:,keep]; s0=np.sum(np.log(w0[keep]))
    print("  L=%d : D=%d dim(kept)=%d"%(L,H0.shape[0],Uc.shape[1]))
    out=[]
    for n in combos:
        p=np.array([2*np.pi*a/L for a in n]); bg={}
        for mu in range(4):
            for x in range(N):
                cc=xi(x); ph=sum(p[m]*cc[m] for m in range(4))
                bg[(mu,x)]=qexp2(np.array([0.02*np.cos(ph),0.0,0.0]))
        H1=gf(hess(L,bg),L,xi,idx_of,shift,N)
        R=Uc.T@H1@Uc
        c=0.5*(np.linalg.slogdet(R)[1]-s0)/0.02**2
        ph2=4*sum(np.sin(x/2)**2 for x in p)
        out.append((ph2,c)); print("    n=%-14s phat^2=%-8.4f c2=%-14.8f"%(str(n),ph2,c))
    return out
res={}
for L in (2,3):
    combos=[(1,0,0,0),(1,1,0,0),(1,1,1,0)]
    if L==3: combos=[(1,0,0,0),(1,1,0,0),(1,1,1,0),(1,1,1,1),(2,0,0,0),(2,2,0,0)]
    res[L]=run(L,combos)
    print("  elapsed %.1fs"%(time.time()-t0))
    print()
for L in (2,3):
    r=res[L]; ph=np.array([x[0] for x in r]); cc=np.array([x[1] for x in r])
    A=np.vstack([ph,ph**2]).T
    coef,_,_,_=np.linalg.lstsq(A,cc,rcond=None)
    print("  L=%d : c2 = %.6f phat^2 + %.6f phat^4   (residual %.2e)"%(L,coef[0],coef[1],np.linalg.norm(A@coef-cc)))
