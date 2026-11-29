import numpy as np, time
t0=time.time()
print("EST PEAK: 1.0 GB")
print("="*78)
print("R227: 3D Z2 -- does the glueball mass converge? compare 2x2 vs 2x3 at two betas")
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

print("  %-7s %-8s %-18s %-18s %-14s"%("beta","slice","m","m/(2 sigma)","trend"))
for b in (0.5,1.0):
    prev=None
    for Ly in (2,3):
        if time.time()-t0>210: print("  TIME GUARD"); break
        T=ladder(Ly,b)
        w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
        m=-np.log(w[1]/w[0])
        sg=-np.log(np.tanh(b))
        tr=""
        if prev is not None: tr="%.4f x"%(m/prev)
        print("  %-7.1f %-8s %-18.8e %-18.4f %-14s"%(b,"2x%d"%Ly,m,m/(2*sg),tr))
        prev=m
    print()
print("  [T] if m(2x3)/m(2x2) is close to 1, the mass has converged; if << 1, still shrinking.")
print("  elapsed %.1fs"%(time.time()-t0))
