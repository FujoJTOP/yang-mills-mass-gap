import numpy as np, time
t0=time.time()
print("EST PEAK: 1.0 GB")
print("="*78)
print("R246: CORRECTED 2x3 at beta=0.5, using the validated generalised ladder")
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
            R=np.einsum('nij,njk->nik',R,np.exp(beta*e))
        T[a]=np.trace(R,axis1=1,axis2=2)
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

print("  %-8s %-8s %-18s %-14s"%("beta","slice","m","m/(2 sigma)"))
for b in (0.5,):
    sg=-np.log(np.tanh(b))
    r2=transfer(2,2,b)
    w=np.linalg.eigvalsh(r2); w=np.sort(w)[::-1]
    m22=-np.log(w[1]/w[0])
    print("  %-8.2f %-8s %-18.8e %-14.4f"%(b,"2x2",m22,m22/(2*sg)))
    if time.time()-t0>240: print("  TIME GUARD"); break
    r3=transfer(2,3,b)
    w=np.linalg.eigvalsh(r3); w=np.sort(w)[::-1]
    m23=-np.log(w[1]/w[0])
    print("  %-8.2f %-8s %-18.8e %-14.4f"%(b,"2x3",m23,m23/(2*sg)))
print()
print("  [T] reference (correct, beta=1): m(2x2)=0.082391, m(2x3)=0.373171")
print("  elapsed %.1fs"%(time.time()-t0))
