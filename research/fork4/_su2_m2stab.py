import numpy as np, time
t0=time.time()
print("EST PEAK: 2.5 GB")
print("="*78)
print("R179c: uniform m^2 regulator -- test stability for BOTH U(1) and SU(2)")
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
def su2_hess(L,bg,h=1e-4):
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
def su2_gf(H,L,xi,idx_of,shift,N):
    D=12*N; G=np.zeros((D,D))
    for x in range(N):
        for c in range(3):
            cc=xi(x); t=[]
            for mu in range(4):
                cm=list(cc); cm[mu]=(cm[mu]-1)%L
                t.append((3*(mu*N+x)+c,1.0)); t.append((3*(mu*N+idx_of(cm))+c,-1.0))
            for (p,sp) in t:
                for (q,sq) in t: G[p,q]+=sp*sq
    return H+G
L=2; N,xi,idx_of,shift=lib(L)
zero={(mu,x):np.array([1.0,0,0,0]) for mu in range(4) for x in range(N)}
H0=su2_gf(su2_hess(L,zero),L,xi,idx_of,shift,N)
D=H0.shape[0]; I=np.eye(D)
n=(1,0,0,0); p=np.array([2*np.pi*a/L for a in n]); ph2=4*sum(np.sin(x/2)**2 for x in p)
bg={}
for mu in range(4):
    for x in range(N):
        cc=xi(x); phv=0.02*np.cos(sum(p[m]*cc[m] for m in range(4))) if mu==1 else 0.0
        bg[(mu,x)]=qexp2(np.array([phv,0.0,0.0]))
H1=su2_gf(su2_hess(L,bg),L,xi,idx_of,shift,N)
print("  SU(2) L=%d phat^2=%.4f : m^2-stability of c2"%(L,ph2))
print("  %-10s %-16s"%("m^2","c2"))
for m2 in (1e-1,3e-2,1e-2,3e-3,1e-3):
    c=0.5*(np.linalg.slogdet(H1+m2*I)[1]-np.linalg.slogdet(H0+m2*I)[1])/0.02**2
    print("  %-10.0e %-16.8f"%(m2,c))
print("  elapsed %.1fs"%(time.time()-t0))
