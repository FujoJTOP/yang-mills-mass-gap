import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
# ---- EST PEAK ----
jm_max=8
peak=0
for jm in range(1,jm_max+1):
    dl=sum((2*j+1)**2//4*0 for j in range(0))  # placeholder
    dl=len([(j,m,n) for j in range(0,jm+1) for m in range(-j,j+1,2) for n in range(-j,j+1,2)])
    peak=max(peak, dl*dl*8*(3))   # P2 dense-ish upper bound (sparse actually less)
print("EST PEAK: %.2f GB (rough upper bound)"%(peak/1e9))
assert peak<3e9, "PEAK TOO LARGE"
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
print("=== Z2 x Z2 (center) block structure of P2 : U -> -U leaves the commutator trace invariant ===",flush=True)
print("    block label s = (j1 + j2) mod 2   [(j is DOUBLED spin; -I acts as (-1)^j)]",flush=True)
print()
print("%-4s %-6s %-16s %-16s %-16s"%("jm","d","W_max (all)","W_max (s=0)","W_max (s=1)"),flush=True)
for jm in (1,2,3,4,5,6,7,8):
    B,dl,P2=P2of(jm)
    D=dl*dl
    # block indices
    idx0=[];idx1=[]
    for i1,(j1,_,_) in enumerate(B):
        for i2,(j2,_,_) in enumerate(B):
            ii=i1*dl+i2
            (idx0 if (j1+j2)%2==0 else idx1).append(ii)
    ev_all=float(eigsh(P2,k=1,which="LA",return_eigenvectors=False,tol=1e-11)[0])
    e0=float(eigsh(P2[np.ix_(idx0,idx0)],k=1,which="LA",return_eigenvectors=False,tol=1e-11)[0])
    e1=float(eigsh(P2[np.ix_(idx1,idx1)],k=1,which="LA",return_eigenvectors=False,tol=1e-11)[0])
    print("%-4d %-6d %-16.10f %-16.10f %-16.10f  (n0=%d n1=%d)"%(
        jm,dl,ev_all,e0,e1,len(idx0),len(idx1)),flush=True)
print("[%.1fs]"%(time.time()-t0),flush=True)
