import numpy as np, time
t0=time.time()
print("EST PEAK: 0.4 GB")
print("="*78)
print("R245: CRITICAL -- validate the generalised ladder against a full dense V-sum")
print("="*78)
print()
print("  [T] the Lx=2 ladder used  v0*v1  (symmetric) where the true term is v1*v0.")
print("      for Ly=2 this happened to agree; for Ly=3 it does not.")
print("  [T] the generalised code uses v_{x+1}[row] * v_x[col] -- correct.")
print("  [T] here we test it against a FULL dense V-sum on 3x1 and 2x2 (small ns).")
print()

def dense(Lx,Ly,beta):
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
    T=np.zeros((ns,ns))
    for a in range(ns):
        for c in range(ns):
            e=np.zeros(1<<nt)
            for x in range(Lx):
                for y in range(Ly):
                    ax=U[a,fx(x,y)]*U[c,fx(x,y)]
                    ay=U[a,fy(x,y)]*U[c,fy(x,y)]
                    Vxy=Vb[:,x*Ly+y]; Vx1=Vb[:,((x+1)%Lx)*Ly+y]; Vy1=Vb[:,x*Ly+((y+1)%Ly)]
                    e=e+ax*Vx1*Vxy+ay*Vxy*Vy1
            T[a,c]=np.sum(np.exp(beta*e))
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

def ladder_gen(Lx,Ly,beta):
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

for (Lx,Ly) in [(3,1),(2,2),(4,1)]:
    if time.time()-t0>200: print("  TIME GUARD"); break
    Td=dense(Lx,Ly,1.0); Tl=ladder_gen(Lx,Ly,1.0)
    wd=np.linalg.eigvalsh(Td); wd=np.sort(wd)[::-1]
    wl=np.linalg.eigvalsh(Tl); wl=np.sort(wl)[::-1]
    md=-np.log(wd[1]/wd[0]); ml=-np.log(wl[1]/wl[0])
    print("  %-6s ns=%-6d dense m=%.8e  ladder m=%.8e  rel=%.2e  %s"%(
        "%dx%d"%(Lx,Ly),1<<(2*Lx*Ly),md,ml,abs(md-ml)/max(abs(md),1e-30),
        "MATCH" if abs(md-ml)/max(abs(md),1e-30)<1e-6 else "MISMATCH"))
print()
print("  elapsed %.1fs"%(time.time()-t0))
