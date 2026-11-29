import numpy as np, time
print("EST PEAK: 0.6 GB")
print("="*78)
print("R176c: does spec(H0_SU(2)) = 3 x spec(H0_U(1)) ?")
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
def H0_su2(L):
    N,xi,idx_of,shift=lib(L); D=12*N
    H=np.zeros((D,D)); h=1e-5; Id=np.eye(12)
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                pl=[(mu,x,False),(nu,shift(x,mu),False),(mu,shift(x,nu),True),(nu,x,True)]
                bg={(a,b):np.array([1.0,0,0,0]) for (a,b,_) in pl}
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
def q0f(bg,a,pl):
    out=np.array([1.0,0,0,0]); k=0
    for (mu,xx,inv) in pl:
        q=qmul(bg[(mu,xx)],qexp2(a[3*k:3*k+3]))
        if inv: q=qconj(q)
        out=qmul(out,q); k+=1
    return out[0]
def H0_u1(L):
    N,xi,idx_of,shift=lib(L); D=4*N
    M=np.zeros((D,D))
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                t=[(mu*N+x,1.0),(nu*N+shift(x,mu),1.0),(mu*N+shift(x,nu),-1.0),(nu*N+x,-1.0)]
                for (p,sp) in t:
                    for (q,sq) in t: M[p,q]+=sp*sq
    return M
for L in (2,):
    H=H0_su2(L); w=np.sort(np.linalg.eigvalsh(H))
    M=H0_u1(L); v=np.sort(np.linalg.eigvalsh(M))
    print("  L=%d : SU(2) H0 spectrum (12N=%d), first 12: %s"%(L,H.shape[0],np.round(w[:12],6)))
    print("        SU(2) max eig %.6f ; count of eigs > 1e-6: %d"%(w.max(),int((w>1e-6).sum())))
    print("        U(1)  spectrum (4N=%d),  first 6: %s"%(M.shape[0],np.round(v[:6],6)))
    print("        U(1)  max eig %.6f ; count > 1e-6: %d"%(v.max(),int((v>1e-6).sum())))
    print("        ratio of max eigs: %.6f"%(w.max()/max(v.max(),1e-30)))
    print()
    print("  => if SU(2) nonzero count = 3 * U(1) nonzero count and max ratio = 1,")
    print("     the assembly is right and only the regulator is to blame.")
