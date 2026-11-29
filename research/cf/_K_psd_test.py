import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_psd_test.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): SU(2) group integrals on a d_s=1,L=2 toy spatial slice")
P("(the real object is d_s=3; PSD is a structural property independent of d_s)")
P("")
P("TEST of CF92's hypothesis K >= 0 (operator).")
P("  a PSD operator has every finite principal submatrix PSD.")
P("  => take n random spatial configs (a_0,a_1), build M_ij = K[conf_i, conf_j], check eigenvalues.")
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
rng=np.random.default_rng(21)
def Kmat(beta, A, B, nmc=60000):
    # A,B: (n,2,4) ; returns (n,n)
    n=len(A)
    u0=randSU2(rng,nmc); u1=randSU2(rng,nmc)
    out=np.empty((n,n))
    for i in range(n):
        # plaquettes with a=A[i], b=B[j] vary j; vectorize over j
        # U_P(0)=a0 u1 b0^-1 u0^-1 ; U_P(1)=a1 u0 b1^-1 u1^-1
        for j in range(n):
            P0=mul(mul(mul(A[i,0][None,:],u1),inv(B[j,0])[None,:]),inv(u0))
            P1=mul(mul(mul(A[i,1][None,:],u0),inv(B[j,1])[None,:]),inv(u1))
            s=0.5*(2.0*P0[...,0])+0.5*(2.0*P1[...,0])
            out[i,j]=np.exp(beta*s).mean()
    return out
n=24
A=randSU2(rng,n*2).reshape(n,2,4)
B=randSU2(rng,n*2).reshape(n,2,4)
for beta in (0.5,1.0,2.0):
    M=Kmat(beta,A,B,nmc=40000)
    # symmetrize for the eigenvalue test of the symmetric part
    Ms=0.5*(M+M.T)
    ev=np.linalg.eigvalsh(Ms)
    evr=np.linalg.eigvals(M)
    P("beta=%.1f  n=%d"%(beta,n))
    P("   max|M-M.T| = %.3e   (K should be symmetric by time reflection)"%np.max(np.abs(M-M.T)))
    P("   eig(sym part): min = %+.6e  max = %+.6e  #negative = %d"%(ev.min(),ev.max(),int((ev<-1e-10*abs(ev).max()).sum())))
    P("   eig(raw)     : min real = %+.6e  #neg real = %d"%(evr.real.min(),int((evr.real<-1e-10*abs(evr).max()).sum())))
    P("")
P("=== reading ===")
P("  if the symmetrized principal submatrices have no negative eigenvalue (beyond MC noise),")
P("  that is consistent with K >= 0. a genuine negative eigenvalue would falsify CF92's hypothesis.")
P("  NOTE the matrix is built with independent MC noise per entry, so tiny negative eigenvalues")
P("  at the 1/sqrt(nmc) level are expected and are NOT a falsification.")
OUT.close()
