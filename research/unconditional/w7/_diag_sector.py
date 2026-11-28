import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 0.0052 GB")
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
print("=== reduction: P2 restricted to the diagonal sector D = span{|j,j> : j odd} ===",flush=True)
print("%-4s %-5s %-6s %-16s %-16s %-14s"%("jm","d","dimD","W_max(full)","W_max(D)","match"),flush=True)
for jm in (1,2,3,4,5,6,7,8):
    B,dl,P2=P2of(jm)
    idx=[]
    for j in range(0,jm+1,2):        # j odd  (j is doubled spin -> "odd j" = half-integer spin)
        if j==0: continue
        i=B.index((j,0,0)) if (j,0,0) in B else None
        # diagonal (m,m) state with m=0 requires j even... use m=n=j instead
        if (j,j,j) in B: idx.append(B.index((j,j,j))*dl + B.index((j,j,j)))
    # safer: all (j1=j2=j, same (m,n)) with j odd -> use the (m,n)=(j,j) state
    idx=[]
    for j in range(1,jm+1,2):
        if (j,j,j) in B:
            ii=B.index((j,j,j)); idx.append(ii*dl+ii)
    if not idx:
        print("%-4d %-5d %-6d %-16.10f (empty)"%(jm,dl,0,float(eigsh(P2,k=1,which="LA",return_eigenvectors=False,tol=1e-11)[0])),flush=True)
        continue
    sub=P2[np.ix_(idx,idx)]
    evD=float(eigsh(sub,k=1,which="LA",return_eigenvectors=False,tol=1e-11)[0]) if len(idx)>1 else float(sub[0,0])
    evF=float(eigsh(P2,k=1,which="LA",return_eigenvectors=False,tol=1e-11)[0])
    print("%-4d %-5d %-6d %-16.10f %-16.10f %-14s"%(jm,dl,len(idx),evF,evD,
        "YES" if abs(evF-evD)<1e-8 else "no"),flush=True)
print("[%.1fs]"%(time.time()-t0),flush=True)
