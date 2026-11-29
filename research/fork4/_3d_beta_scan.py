import numpy as np, time
t0=time.time()
print("EST PEAK: 0.3 GB")
print("="*78)
print("R219: 3D Z2, 2x2 slice -- beta-scan of the glueball gap and m/sqrt(sigma)")
print("="*78)
print()

def transfer3d(Lx,Ly,beta):
    S=2*Lx*Ly; ns=1<<S
    U=((np.arange(ns)[:,None]>>np.arange(S)[None,:])&1).astype(np.int8)*2-1
    fx=lambda x,y: (x*Ly+y)
    fy=lambda x,y: (Lx*Ly+x*Ly+y)
    P=np.zeros(ns)
    for x in range(Lx):
        for y in range(Ly):
            P += U[:,fx(x,y)]*U[:,fy((x+1)%Lx,y)]*U[:,fx(x,(y+1)%Ly)]*U[:,fy(x,y)]
    TV=np.exp(beta*P/2.0)
    nt=Lx*Ly
    Vb=((np.arange(1<<nt)[:,None]>>np.arange(nt)[None,:])&1).astype(np.int8)*2-1
    ux=np.zeros((ns,nt)); uy=np.zeros((ns,nt))
    Vx=np.zeros((1<<nt,nt)); Vy=np.zeros((1<<nt,nt))
    for x in range(Lx):
        for y in range(Ly):
            ux[:,x*Ly+y]=U[:,fx(x,y)]; uy[:,x*Ly+y]=U[:,fy(x,y)]
            Vx[:,x*Ly+y]=Vb[:,((x+1)%Lx)*Ly+y]; Vy[:,x*Ly+y]=Vb[:,x*Ly+((y+1)%Ly)]
    T=np.zeros((ns,ns))
    for a in range(ns):
        cxt=(ux[a][None,:]*Vx); cyt=(uy[a][None,:]*Vy)
        for c in range(ns):
            e=np.sum(cxt*ux[c],axis=1)+np.sum(cyt*uy[c],axis=1)
            T[a,c]=np.sum(np.exp(beta*e))
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

print("  %-8s %-18s %-16s %-18s %-16s"%("beta","m(2x2) glueball","sigma=-ln tanh","m/2sigma (string?)","m/sqrt(sigma)"))
for b in (0.5,0.8,1.0,1.5,2.0,2.5,3.0):
    if time.time()-t0>190: print("  TIME GUARD"); break
    T=transfer3d(2,2,b)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    sg=-np.log(np.tanh(b))
    print("  %-8.1f %-18.8e %-16.6e %-18.4f %-16.6e"%(b,m,sg,m/(2*sg),m/np.sqrt(sg)))
print()
print("  [T] if m/(2 sigma) < 1 the state is BELOW the string threshold (a glueball).")
print("  elapsed %.1fs"%(time.time()-t0))
