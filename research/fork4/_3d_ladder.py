import numpy as np, time
t0=time.time()
print("EST PEAK: 1.0 GB")
print("="*78)
print("R222: 3D Z2, correct fast algorithm (2-leg ladder, 4 states per column)")
print("="*78)
print()
print("  [T] (xt)_x = Ux(x,y) V(x+1,y) U'x(x,y) V(x,y)   -> needs V(0,y)V(1,y)")
print("  [T] (yt)_x = Uy(x,y) U'y(x,y) V(x,y) V(x,y+1)")
print("  [T] column transfer (4 states v=(v0,v1)):")
print("      M[(v0,v1),(v0',v1')] = exp(beta[ (a0+a1) v0 v1 + b0 v0 v0' + b1 v1 v1' ])")
print("      with a_x = Ux(x,y)U'x(x,y), b_x = Uy(x,y)U'y(x,y)")
print("      T[a,c] = exp((beta/2)(P[a]+P[c])) * tr( prod_y M_y )")
print()

def transfer(Lx,Ly,beta):
    assert Lx==2
    S=2*Lx*Ly; ns=1<<S
    U=((np.arange(ns)[:,None]>>np.arange(S)[None,:])&1).astype(np.int8)*2-1
    fx=lambda x,y:(x*Ly+y); fy=lambda x,y:(Lx*Ly+x*Ly+y)
    P=np.zeros(ns)
    for x in range(Lx):
        for y in range(Ly):
            P += U[:,fx(x,y)]*U[:,fy((x+1)%Lx,y)]*U[:,fx(x,(y+1)%Ly)]*U[:,fy(x,y)]
    TV=np.exp(beta*P/2.0)
    sv=np.array([[1,1],[1,-1],[-1,1],[-1,-1]],dtype=np.int8)   # (v0,v1)
    v0=sv[:,0].astype(np.float64); v1=sv[:,1].astype(np.float64)
    v0v1=(v0*v1)[None,:]
    T=np.zeros((ns,ns))
    for a in range(ns):
        R=np.zeros((ns,4,4))
        R[:,np.arange(4),np.arange(4)]=1.0
        for y in range(Ly):
            a0=(U[a,fx(0,y)]*U[:,fx(0,y)]).astype(np.float64)
            a1=(U[a,fx(1,y)]*U[:,fx(1,y)]).astype(np.float64)
            b0=(U[a,fy(0,y)]*U[:,fy(0,y)]).astype(np.float64)
            b1=(U[a,fy(1,y)]*U[:,fy(1,y)]).astype(np.float64)
            # M[c, i, j]
            d0=np.exp(beta*((a0+a1)[:,None,None]*v0v1[None,:,:] + b0[:,None,None]*(v0[None,:,None]*v0[None,None,:])))
            d1=np.exp(beta*(b1[:,None,None]*(v1[None,:,None]*v1[None,None,:])))
            M=d0*d1
            R=np.einsum('nij,njk->nik',R,M)
        T[a]=np.trace(R,axis1=1,axis2=2)
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

for (Lx,Ly) in [(2,2),(2,3)]:
    if time.time()-t0>210: print("  TIME GUARD"); break
    T=transfer(Lx,Ly,1.0)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-8s ns=%-6d m = %.8e    (2x2 must be 0.388641962)"%("%dx%d"%(Lx,Ly),1<<(2*Lx*Ly),m))
print()
print("  elapsed %.1fs"%(time.time()-t0))
