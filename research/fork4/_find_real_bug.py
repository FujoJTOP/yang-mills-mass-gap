import numpy as np
print("EST PEAK: 0.4 GB")
print("="*78)
print("R224: BOTH implementations checked -- find the real bug")
print("="*78)
print()
print("  [T] plaquettes that span time, in 3D:")
print("      (xt) at (x,y): Ux(x,y) V(x+1,y) U'x(x,y) V(x,y)")
print("      (yt) at (x,y): Uy(x,y) V(x,y+1) U'y(x,y) V(x,y)")
print("  [T] so V(x,y) appears in BOTH  -- the (yt) term MUST carry V(x,y).")
print("  [T] R217's dense code wrote the yt term as uy_a*uy_c*V(x,y+1) -- MISSING V(x,y).")
print()
Lx=Ly=2; beta=1.0
S=2*Lx*Ly; ns=1<<S
U=((np.arange(ns)[:,None]>>np.arange(S)[None,:])&1).astype(np.int8)*2-1
fx=lambda x,y:(x*Ly+y); fy=lambda x,y:(Lx*Ly+x*Ly+y)
P=np.zeros(ns)
for x in range(Lx):
    for y in range(Ly):
        P += U[:,fx(x,y)]*U[:,fy((x+1)%Lx,y)]*U[:,fx(x,(y+1)%Ly)]*U[:,fy(x,y)]
TV=np.exp(beta*P/2.0)
nt=Lx*Ly
Vb=((np.arange(1<<nt)[:,None]>>np.arange(nt)[None,:])&1).astype(np.int8)*2-1

def dense(fix_yt):
    T=np.zeros((ns,ns))
    for a in range(ns):
        for c in range(ns):
            e=np.zeros(1<<nt)
            for x in range(Lx):
                for y in range(Ly):
                    ax=U[a,fx(x,y)]*U[c,fx(x,y)]
                    ay=U[a,fy(x,y)]*U[c,fy(x,y)]
                    Vxy=Vb[:,x*Ly+y]
                    Vx1=Vb[:,((x+1)%Lx)*Ly+y]
                    Vy1=Vb[:,x*Ly+((y+1)%Ly)]
                    e=e+ax*Vx1*Vxy + (ay*Vxy*Vy1 if fix_yt else ay*Vy1)
            T[a,c]=np.sum(np.exp(beta*e))
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

# ladder (R222 implementation)
sv=np.array([[1,1],[1,-1],[-1,1],[-1,-1]],dtype=np.int8)
v0=sv[:,0].astype(np.float64); v1=sv[:,1].astype(np.float64)
v0v1=(v0*v1)[None,:]
def ladder():
    T=np.zeros((ns,ns))
    for a in range(ns):
        R=np.zeros((ns,4,4)); R[:,np.arange(4),np.arange(4)]=1.0
        for y in range(Ly):
            a0=(U[a,fx(0,y)]*U[:,fx(0,y)]).astype(np.float64)
            a1=(U[a,fx(1,y)]*U[:,fx(1,y)]).astype(np.float64)
            b0=(U[a,fy(0,y)]*U[:,fy(0,y)]).astype(np.float64)
            b1=(U[a,fy(1,y)]*U[:,fy(1,y)]).astype(np.float64)
            # NOTE (xt) at x=1 uses V(0,y);  at x=0 uses V(1,y); both give v0 v1
            d0=np.exp(beta*((a0+a1)[:,None,None]*v0v1[None,:,:] + b0[:,None,None]*(v0[None,:,None]*v0[None,None,:])))
            d1=np.exp(beta*(b1[:,None,None]*(v1[None,:,None]*v1[None,None,:])))
            M=d0*d1
            R=np.einsum('nij,njk->nik',R,M)
        T[a]=np.trace(R,axis1=1,axis2=2)
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

Told=dense(False); Tnew=dense(True); Tl=ladder()
for nm,T in (("dense OLD (yt missing V)",Told),("dense FIXED",Tnew),("ladder",Tl)):
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    print("  %-28s m = %.10e"%(nm,-np.log(w[1]/w[0])))
print()
print("  ||ladder - dense_FIXED||/||dense_FIXED|| = %.3e"%(np.linalg.norm(Tl-Tnew)/np.linalg.norm(Tnew)))
print("  ||dense_OLD - dense_FIXED||/||dense_FIXED|| = %.3e"%(np.linalg.norm(Told-Tnew)/np.linalg.norm(Tnew)))
