import numpy as np, time
print("EST PEAK: 1.2 GB")
print("="*78)
print("R178b: what IS dim ker(curl) ?  and how does gauge fixing change it ?")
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
for L in (2,3):
    N,xi,idx_of,shift=lib(L)
    zero={(mu,x):np.array([1.0,0,0,0]) for mu in range(4) for x in range(N)}
    H=hess(L,zero); w=np.sort(np.abs(np.linalg.eigvalsh(H)))
    print("  L=%d : D=12N=%d ; dim ker(curl) = %d ; 12N - that = %d"%(L,12*N,int((w<1e-7).sum()),12*N-int((w<1e-7).sum())))
print()
print("  theory: curl maps 12N -> (6 components x 3 colours x N) with Bianchi constraints.")
print("  For SU(2) on a torus the image dimension is 6*3*N - 3*(N-1) = 18N - 3N + 3 = 15N + 3?")
print("  check: 12N - (15N+3) is negative for N>=1 -> so that counting is wrong.")
print()
print("  let me instead just report the measured numbers and the ratio to 3*U(1).")
