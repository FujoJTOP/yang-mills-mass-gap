import numpy as np, time
t0=time.time()
print("EST PEAK: 1.0 GB")
print("="*78)
print("R230: is the monotone law m/(2 sigma) in (0,1] slice-independent ?  (2x3 scan)")
print("="*78)
print()

def ladder(Ly,beta):
    Lx=2
    S=2*Lx*Ly; ns=1<<S
    U=((np.arange(ns)[:,None]>>np.arange(S)[None,:])&1).astype(np.int8)*2-1
    fx=lambda x,y:(x*Ly+y); fy=lambda x,y:(Lx*Ly+x*Ly+y)
    P=np.zeros(ns)
    for x in range(Lx):
        for y in range(Ly):
            P += U[:,fx(x,y)]*U[:,fy((x+1)%Lx,y)]*U[:,fx(x,(y+1)%Ly)]*U[:,fy(x,y)]
    TV=np.exp(beta*P/2.0)
    sv=np.array([[1,1],[1,-1],[-1,1],[-1,-1]],dtype=np.int8)
    v0=sv[:,0].astype(np.float64); v1=sv[:,1].astype(np.float64)
    v0v1=(v0*v1)[None,:]
    T=np.zeros((ns,ns))
    for a in range(ns):
        R=np.zeros((ns,4,4)); R[:,np.arange(4),np.arange(4)]=1.0
        for y in range(Ly):
            a0=(U[a,fx(0,y)]*U[:,fx(0,y)]).astype(np.float64)
            a1=(U[a,fx(1,y)]*U[:,fx(1,y)]).astype(np.float64)
            b0=(U[a,fy(0,y)]*U[:,fy(0,y)]).astype(np.float64)
            b1=(U[a,fy(1,y)]*U[:,fy(1,y)]).astype(np.float64)
            d0=np.exp(beta*((a0+a1)[:,None,None]*v0v1[None,:,:] + b0[:,None,None]*(v0[None,:,None]*v0[None,None,:])))
            d1=np.exp(beta*(b1[:,None,None]*(v1[None,:,None]*v1[None,None,:])))
            R=np.einsum('nij,njk->nik',R,d0*d1)
        T[a]=np.trace(R,axis1=1,axis2=2)
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

print("  %-8s %-16s %-16s %-16s"%("beta","m(2x3)","m/(2 sigma)","in (0,1] ?"))
prev=None
for b in (0.3,0.5,0.8):
    if time.time()-t0>230: print("  TIME GUARD"); break
    T=ladder(3,b)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    sg=-np.log(np.tanh(b))
    r=m/(2*sg)
    ok = "YES" if (0<r<=1.0) else "NO"
    mono=""
    if prev is not None: mono=" (prev %.4f)"%prev
    print("  %-8.2f %-16.6e %-16.6f %-16s%s"%(b,m,r,ok,mono))
    prev=r
print()
print("  [T] if all three are in (0,1] and decreasing, the law is slice-independent (2x2 and 2x3).")
print("  elapsed %.1fs"%(time.time()-t0))
