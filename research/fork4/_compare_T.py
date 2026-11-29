import numpy as np
print("EST PEAK: 0.3 GB")
print("="*78)
print("R223: compare the ladder T against the dense T entry-by-entry on 2x2")
print("="*78)
print()
Lx=Ly=2; beta=1.0
S=2*Lx*Ly; ns=1<<S
print("  Lx=Ly=2: S = %d links, ns = %d states"%(S,ns))
U=((np.arange(ns)[:,None]>>np.arange(S)[None,:])&1).astype(np.int8)*2-1
fx=lambda x,y:(x*Ly+y); fy=lambda x,y:(Lx*Ly+x*Ly+y)
P=np.zeros(ns)
for x in range(Lx):
    for y in range(Ly):
        P += U[:,fx(x,y)]*U[:,fy((x+1)%Lx,y)]*U[:,fx(x,(y+1)%Ly)]*U[:,fy(x,y)]
TV=np.exp(beta*P/2.0)

# DENSE (R217)
nt=Lx*Ly
Vb=((np.arange(1<<nt)[:,None]>>np.arange(nt)[None,:])&1).astype(np.int8)*2-1
ux=np.zeros((ns,nt)); uy=np.zeros((ns,nt))
Vx=np.zeros((1<<nt,nt)); Vy=np.zeros((1<<nt,nt))
for x in range(Lx):
    for y in range(Ly):
        ux[:,x*Ly+y]=U[:,fx(x,y)]; uy[:,x*Ly+y]=U[:,fy(x,y)]
        Vx[:,x*Ly+y]=Vb[:,((x+1)%Lx)*Ly+y]; Vy[:,x*Ly+y]=Vb[:,x*Ly+((y+1)%Ly)]
Td=np.zeros((ns,ns))
for a in range(ns):
    cxt=(ux[a][None,:]*Vx); cyt=(uy[a][None,:]*Vy)
    for c in range(ns):
        e=np.sum(cxt*ux[c],axis=1)+np.sum(cyt*uy[c],axis=1)
        Td[a,c]=np.sum(np.exp(beta*e))
Td=TV[:,None]*Td*TV[None,:]
Td=(Td+Td.T)/2

# LADDER
sv=np.array([[1,1],[1,-1],[-1,1],[-1,-1]],dtype=np.int8)
v0=sv[:,0].astype(np.float64); v1=sv[:,1].astype(np.float64)
v0v1=(v0*v1)[None,:]
Tl=np.zeros((ns,ns))
for a in range(ns):
    R=np.zeros((ns,4,4)); R[:,np.arange(4),np.arange(4)]=1.0
    for y in range(Ly):
        a0=(U[a,fx(0,y)]*U[:,fx(0,y)]).astype(np.float64)
        a1=(U[a,fx(1,y)]*U[:,fx(1,y)]).astype(np.float64)
        b0=(U[a,fy(0,y)]*U[:,fy(0,y)]).astype(np.float64)
        b1=(U[a,fy(1,y)]*U[:,fy(1,y)]).astype(np.float64)
        d0=np.exp(beta*((a0+a1)[:,None,None]*v0v1[None,:,:] + b0[:,None,None]*(v0[None,:,None]*v0[None,None,:])))
        d1=np.exp(beta*(b1[:,None,None]*(v1[None,:,None]*v1[None,None,:])))
        M=d0*d1
        R=np.einsum('nij,njk->nik',R,M)
    Tl[a]=np.trace(R,axis1=1,axis2=2)
Tl=TV[:,None]*Tl*TV[None,:]
Tl=(Tl+Tl.T)/2
print("  ||Tl - Td|| / ||Td|| = %.3e"%(np.linalg.norm(Tl-Td)/np.linalg.norm(Td)))
print("  ratio of overall scale: sum(Tl)/sum(Td) = %.6f"%(Tl.sum()/Td.sum()))
i,j=np.unravel_index(np.argmax(np.abs(Tl-Td)),Tl.shape)
print("  worst entry (%d,%d): ladder %.6e  dense %.6e  ratio %.6f"%(i,j,Tl[i,j],Td[i,j],Tl[i,j]/Td[i,j]))
print()
print("  => if the ratio is the SAME for every entry, the ladder missed a constant factor")
print("     (most likely the number of V-configurations giving each pattern).")
ratios=[]
for i in range(6):
    for j in range(6):
        if abs(Td[i,j])>1e-12: ratios.append(Tl[i,j]/Td[i,j])
ratios=np.array(ratios)
print("  distinct ratios among the first 6x6 block: %s"%np.round(np.unique(np.round(ratios,6)),6))
