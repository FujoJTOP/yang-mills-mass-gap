import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
dlmax=285; D2=dlmax*dlmax
print("EST PEAK: %.4f GB  (eigsh ~8 vectors of dl^2=%d)"%(D2*8*8/1e9, D2))
assert D2*8*8 < 3e9
t0=time.time()
def P2of(jm):
    B=[(j,m,n) for j in range(0,jm+1) for m in range(-j,j+1,2) for n in range(-j,j+1,2)]
    index={b:i for i,b in enumerate(B)}; dl=len(B)
    def mult_op(J2,M2,N2,conj=False):
        A=np.zeros((dl,dl))
        mm,nn=(-M2,-N2) if conj else (M2,N2)
        ph=((-1.0)**((M2-N2)//2)) if conj else 1.0
        for i2,(j2,m2,n2) in enumerate(B):
            m3,n3=m2-mm,n2-nn
            for j3 in range(abs(J2-j2),J2+j2+1,2):
                key=(j3,m3,n3)
                if key not in index: continue
                v=((-1.0)**((m2-n2)//2))*d3(j3,m3,J2,mm,j2,-m2)*d3(j3,n3,J2,nn,j2,-n2)
                if v!=0.0: A[index[key],i2]=np.sqrt((j3+1.0)*(j2+1.0))*v
        return sp.csr_matrix(ph*A)
    U={(p,q):mult_op(1,p,q) for p in (-1,1) for q in (-1,1)}
    Ui={(r,s):mult_op(1,r,s,conj=True) for r in (-1,1) for s in (-1,1)}
    acc=None
    for p in (-1,1):
     for q in (-1,1):
      for r in (-1,1):
       for s in (-1,1):
        A=(U[(p,q)] @ Ui[(r,s)]).tocsr()
        Bm=(U[(q,r)] @ Ui[(s,p)]).tocsr()
        term=sp.kron(A,Bm,format='csr')
        acc=term if acc is None else acc+term
    return B,dl,(0.5*acc).tocsr()
print("=== P2 : vacuum expectation and eigenvector localisation ===",flush=True)
print("%-4s %-16s %-16s %-14s %-14s"%("jm","W_max","<vac|P2|vac>","|v1[vac]|^2","|v2[vac]|^2"),flush=True)
for jm in (1,2,3,4,5,6,7,8):
    B,dl,P2=P2of(jm)
    ev,V=eigsh(P2,k=2,which="LA",tol=1e-11)
    o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
    z=B.index((0,0,0)); zz=z*dl+z
    v0=np.zeros(dl*dl); v0[zz]=1.0
    rq=float(v0 @ (P2 @ v0))
    print("%-4d %-16.10f %-16.10f %-14.6e %-14.6e"%(jm,ev[0],rq,V[zz,0]**2,V[zz,1]**2),flush=True)
print()
print("=== where does each top eigenvector live? (j1,j2)-sector weights ===",flush=True)
for jm in (3,5,7):
    B,dl,P2=P2of(jm)
    ev,V=eigsh(P2,k=2,which="LA",tol=1e-11)
    o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
    from collections import defaultdict
    for which in (0,1):
        v=V[:,which]; g=defaultdict(float)
        for i in range(dl*dl):
            g[(B[i//dl][0],B[i%dl][0])]+=v[i]**2
        top=sorted(g.items(),key=lambda x:-x[1])[:4]
        print("  jm=%d eig%d : %s"%(jm,which,[(k,round(x,4)) for k,x in top]),flush=True)
    print(flush=True)
print("[%.1fs]"%(time.time()-t0),flush=True)
