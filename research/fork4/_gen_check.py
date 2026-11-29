import numpy as np, time
t0=time.time()
print("EST PEAK: 0.8 GB")
print("="*78)
print("R244: does the GENERALISED ladder reproduce the validated 2x2 = 8.2391e-2 ?")
print("="*78)
print()

def transfer(Lx,Ly,beta):
    S=2*Lx*Ly; ns=1<<S
    U=((np.arange(ns)[:,None]>>np.arange(S)[None,:])&1).astype(np.int8)*2-1
    fx=lambda x,y:(x*Ly+y); fy=lambda x,y:(Lx*Ly+x*Ly+y)
    P=np.zeros(ns)
    for x in range(Lx):
        for y in range(Ly):
            P += U[:,fx(x,y)]*U[:,fy((x+1)%Lx,y)]*U[:,fx(x,(y+1)%Ly)]*U[:,fy(x,y)]
    TV=np.exp(beta*P/2.0)
    nv=1<<Lx
    sv=((np.arange(nv)[:,None]>>np.arange(Lx)[None,:])&1).astype(np.int8)*2-1
    vx=[sv[:,((x+1)%Lx)].astype(np.float64) for x in range(Lx)]
    vself=[sv[:,x].astype(np.float64) for x in range(Lx)]
    T=np.zeros((ns,ns))
    for a in range(ns):
        R=np.zeros((ns,nv,nv)); R[:,np.arange(nv),np.arange(nv)]=1.0
        for y in range(Ly):
            e=np.zeros((ns,nv,nv))
            for x in range(Lx):
                ax=(U[a,fx(x,y)]*U[:,fx(x,y)]).astype(np.float64)
                bx=(U[a,fy(x,y)]*U[:,fy(x,y)]).astype(np.float64)
                e += (ax[:,None,None]*vx[x][None,:,None]*vself[x][None,None,:]
                      + bx[:,None,None]*vself[x][None,:,None]*vself[x][None,None,:])
            M=np.exp(beta*e)
            R=np.einsum('nij,njk->nik',R,M)
        T[a]=np.trace(R,axis1=1,axis2=2)
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

print("  %-8s %-8s %-18s %-18s"%("slice","ns","generalised m","reference"))
for (Lx,Ly,ref) in [(2,2,8.23914228e-02),(2,3,4.99468546e-02)]:
    if time.time()-t0>200: print("  TIME GUARD"); break
    T=transfer(Lx,Ly,1.0)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-8s %-8d %-18.8e %-18.8e   %s"%("%dx%d"%(Lx,Ly),1<<(2*Lx*Ly),m,ref,
        "MATCH" if abs(m-ref)/ref<1e-6 else "MISMATCH"))
print()
print("  elapsed %.1fs"%(time.time()-t0))
