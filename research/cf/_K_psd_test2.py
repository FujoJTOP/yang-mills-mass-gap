import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_psd_test2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): SU(2) integrals on a d_s=1,L=2 toy; PSD is structural")
P("")
P("CORRECTED TEST of K >= 0:")
P("  use ONE set of configs A_1..A_n and build M_ij = K(A_i, A_j).")
P("  by time reflection K[U,V]=K[V,U] => M must be symmetric.")
P("  every principal submatrix of a PSD operator is PSD => eig(M) must be >= 0 up to noise.")
P("  each entry gets its OWN independent MC sample so the noise is uncorrelated.")
P("")
def randSU2(rng,n):
    v=rng.normal(size=(n,4)); v/=np.linalg.norm(v,axis=1,keepdims=True); return v
def mul(q1,q2):
    w1,x1,y1,z1=q1[...,0],q1[...,1],q1[...,2],q1[...,3]
    w2,x2,y2,z2=q2[...,0],q2[...,1],q2[...,2],q2[...,3]
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2,w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2,w1*z2+x1*y2-y1*x2+z1*w2],axis=-1)
def inv(q):
    r=q.copy(); r[...,1:]*=-1; return r
def Kentry(rng,beta,a,b,nmc):
    u0=randSU2(rng,nmc); u1=randSU2(rng,nmc)
    P0=mul(mul(mul(a[0][None,:],u1),inv(b[0])[None,:]),inv(u0))
    P1=mul(mul(mul(a[1][None,:],u0),inv(b[1])[None,:]),inv(u1))
    s=0.5*(2.0*P0[...,0])+0.5*(2.0*P1[...,0])
    f=np.exp(beta*s)
    return f.mean(), f.std()/np.sqrt(nmc)
rng=np.random.default_rng(33)
n=14; nmc=120000
A=randSU2(rng,n*2).reshape(n,2,4)
for beta in (0.5,1.0,2.0):
    M=np.zeros((n,n)); E=np.zeros((n,n))
    for i in range(n):
        for j in range(i,n):
            v,e=Kentry(rng,beta,A[i],A[j],nmc)
            M[i,j]=v; M[j,i]=v; E[i,j]=e; E[j,i]=e
    ev=np.linalg.eigvalsh(M)
    scale=np.sqrt(np.mean(E**2))
    P("beta=%.1f  n=%d  nmc=%d  mean|entry|=%.4e  mean(err)=%.4e"%(beta,n,nmc,np.mean(np.abs(M)),scale))
    P("   symmetric by construction; check K[A_i,A_j] vs K[A_j,A_i] on a few off-diagonals:")
    for (i,j) in ((0,1),(0,2),(3,5)):
        v1,_=Kentry(rng,beta,A[i],A[j],nmc); v2,_=Kentry(rng,beta,A[j],A[i],nmc)
        P("      (%d,%d): %.6e vs %.6e  rel %.2e"%(i,j,v1,v2,abs(v1-v2)/max(v1,v2)))
    P("   eig: min=%+.6e  max=%+.6e   min/max=%.3e   #eig < -3*err = %d"%(
        ev.min(),ev.max(),ev.min()/ev.max(),int((ev<-3*scale).sum())))
    P("")
P("=== reading ===")
P("  M is now symmetric BY CONSTRUCTION, so the symmetry check must be done separately")
P("  (the K[A_i,A_j] vs K[A_j,A_i] block above).")
P("  if no eigenvalue is below -3*mean_err, that is consistent with K >= 0.")
OUT.close()
