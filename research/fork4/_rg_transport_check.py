import numpy as np
print("EST PEAK: 0.05 GB")
print("="*82)
print("R48: one blocking step -- transport  m_1^2 = b^2 m_0^2 (1-r)   [B rebuilt via SVD]")
print("="*82)
def orth_basis(nb):
    A=np.eye(nb)-np.ones((nb,nb))/nb
    U,s,_=np.linalg.svd(A)
    B=U[:,:nb-1]                      # spans 1^perp, orthonormal  (s has one zero)
    assert np.max(np.abs(B.T@np.ones(nb)))<1e-12, np.max(np.abs(B.T@np.ones(nb)))
    return B
def one_step(d,b,m,lam,n=41,L=5.0,nPhi=601):
    nb=b**d; k=nb-1
    if k>3: return None
    B=orth_basis(nb)
    ys=np.linspace(-L,L,n); step=ys[1]-ys[0]
    if k==1: Y=np.stack(np.meshgrid(ys,indexing="ij"),axis=-1).reshape(-1,1)
    elif k==2: Y=np.stack([g.ravel() for g in np.meshgrid(ys,ys,indexing="ij")],axis=1)
    else: Y=np.stack([g.ravel() for g in np.meshgrid(ys,ys,ys,indexing="ij")],axis=1)
    Yv=Y@B.T
    Phis=np.linspace(-1.0,1.0,nPhi); h=Phis[1]-Phis[0]
    G=np.empty(nPhi)
    for i,P in enumerate(Phis):
        x=P/(b**(d/2)); phi=x+Yv
        F=0.5*m*m*np.sum(phi**2,axis=1)+lam/4.0*np.sum(phi**4,axis=1)
        mx=F.min()
        G[i]= -(-mx+np.log(np.exp(-(F-mx)).sum())+k*np.log(step))
    G=G-G.min()
    Gpp=np.gradient(np.gradient(G,h),h)
    return Gpp[np.argmin(np.abs(Phis))]
print("\n%-4s %-3s %-8s %-16s %-14s %-10s %s"%("d","b","lam","G''(0) numeric","m^2 analytic","1-r","m_1/m_0"))
ok=True
for d,b in [(1,2),(1,3),(1,4),(2,2)]:
    for lam in (0.0,0.1,0.5,2.0):
        m=0.7; G0=one_step(d,b,m,lam)
        if G0 is None: continue
        r=G0/(m*m); tag=""
        if lam==0.0:
            e=abs(G0-m*m); tag="   <-- Gaussian err=%.2e"%e
            if e>3e-3: ok=False
        print("%-4d %-3d %-8.1e %-16.6f %-14.6f %-10.5f %-10.5f%s"%(d,b,lam,G0,m*m,r,(b*np.sqrt(max(G0,0)))/m if G0>0 else float('nan'),tag))
print("\n  Gaussian check passed:", ok)
print("  => Gaussian: 1-r=1 => m_1/m_0=b ;  interacting: 1-r<1 => m_1/m_0<b")
