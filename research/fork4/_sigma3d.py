import numpy as np, time
t0=time.time()
print("EST PEAK: 0.6 GB")
print("="*78)
print("R247: sigma_{3D} from Lx=1 slices, using the VALIDATED generalised ladder")
print("="*78)
print()
print("  [T] for Lx=1: (xt) chi = Ux(y) V(y) U'x(y) V(y) = Ux U'x  (V^2=1, no V dependence)")
print("      (yt) chi = Uy(y) V(y+1) U'y(y) V(y)")
print("  [T] so m(1 x Ly) = Ly * sigma_{3D} IF the wrapped string is the ground excited state.")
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

for b in (0.5,1.0):
    print("  --- beta = %.1f ---"%b)
    print("  %-6s %-8s %-18s %-18s %-14s"%("Ly","ns","m(1xLy)","increment","per unit"))
    prev=None; Lp=None
    for Ly in (2,3,4,5):
        if time.time()-t0>220: print("  TIME GUARD"); break
        T=transfer(1,Ly,b)
        w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
        m=-np.log(w[1]/w[0])
        inc=""
        pu=""
        if prev is not None:
            inc="%.10f"%(m-prev); pu="%.10f"%((m-prev)/(Ly-Lp))
        print("  %-6d %-8d %-18.10f %-18s %-14s"%(Ly,1<<(2*Ly),m,inc,pu))
        prev=m; Lp=Ly
    print()
print("  [T] if the increment is constant in Ly, sigma_{3D} = that constant.")
print("  elapsed %.1fs"%(time.time()-t0))
