import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
print("EST PEAK: 0.013 GB")
def build(jm):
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
        acc=(sp.kron(A,Bm,format='csr') if acc is None else acc+sp.kron(A,Bm,format='csr')).tocsr()
    P2=(0.5*acc).tocsr()
    # symmetry candidates
    Isp=sp.identity(dl,format='csr')
    Sd=np.zeros((dl,dl))
    for i,(j,m,n) in enumerate(B):
        if (j,n,m) in index: Sd[index[(j,n,m)],i]=1.0
    S=sp.csr_matrix(Sd)
    Cd=np.zeros((dl,dl))
    for i,(j,m,n) in enumerate(B):
        key=(j,-m,-n)
        if key in index: Cd[index[key],i]=1.0
    C=sp.csr_matrix(Cd)
    S2=sp.kron(S,S,format='csr'); C2=sp.kron(C,C,format='csr')
    def comm(X):
        Y=(P2@X-X@P2).tocoo()
        return np.abs(Y.data).max() if Y.nnz else 0.0
    return B,dl,P2,comm(S2),comm(C2),S2,C2
print("%-4s %-6s %-14s %-14s"%("jm","d","max|[P2,S2]|","max|[P2,C2]|"),flush=True)
for jm in range(1,11):
    B,dl,P2,cS,cC,S2,C2=build(jm)
    print("%-4d %-6d %-14.3e %-14.3e"%(jm,dl,cS,cC),flush=True)
print()
print("=== symmetry quantum numbers of the top eigenvectors (jm=3,4,5,6) ===",flush=True)
for jm in (3,4,5,6):
    B,dl,P2,cS,cC,S2,C2=build(jm)
    ev,V=eigsh(P2,k=4,which="LA",tol=1e-12)
    o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
    print(" jm=%d top4=%s"%(jm,np.round(ev[:4],10)),flush=True)
    for w in range(4):
        v=V[:,w]
        sV=float(v@(S2@v)); cV=float(v@(C2@v))
        nV=np.linalg.norm(S2@v-v); nVC=np.linalg.norm(C2@v-v)
        print("   eig%d : <S2>=%+.6f (||S2v-v||=%.2e)  <C2>=%+.6f (||C2v-v||=%.2e)"%(w,sV,nV,cV,nVC),flush=True)
    print(flush=True)
print("[%.0fs]"%(time.time()-t0),flush=True)
