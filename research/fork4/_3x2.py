import numpy as np, time
t0=time.time()
print("EST PEAK: 1.2 GB")
print("="*78)
print("R243: 3D Z2, 3x2 slice -- is the mass shape-independent ?")
print("="*78)
print()
print("  [T] generalised ladder: V per column has Lx sites (2^Lx states);")
print("      M[v,v'] = exp(beta[ sum_x a_x v_{x+1} v_x + sum_x b_x v_x v'_x ])")
print("      with a_x = Ux(x)U'x(x), b_x = Uy(x)U'y(x), indices cyclic.")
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
    # precompute vx*x+1 and outer products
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

print("  %-8s %-8s %-18s %-16s"%("slice","ns","m","note"))
for (Lx,Ly) in [(3,1),(3,2),(2,3)]:
    if time.time()-t0>200: print("  TIME GUARD"); break
    T=transfer(Lx,Ly,1.0)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-8s %-8d %-18.8e %-16s"%("%dx%d"%(Lx,Ly),1<<(2*Lx*Ly),m,""))
print()
print("  [T] compare 3x2 with 2x3: equal volume 6, different shape.")
print("  elapsed %.1fs"%(time.time()-t0))
