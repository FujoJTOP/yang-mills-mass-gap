import numpy as np, scipy.sparse as sp, functools
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
Bv=np.frombuffer(open("research/unconditional/w7/_data_jm1/B.i32","rb").read(),dtype=np.int32)
B=[(int(Bv[3*i]),int(Bv[3*i+1]),int(Bv[3*i+2])) for i in range(len(Bv)//3)]
dl=len(B); index={b:i for i,b in enumerate(B)}
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
def mult_op(J2,M2,N2,conj=False):
    A=np.zeros((dl,dl)); mm,nn=(-M2,-N2) if conj else (M2,N2)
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
qP=sp.csr_matrix((dl**4,dl**4))
for p in (-1,1):
  for q in (-1,1):
    for r in (-1,1):
      for s in (-1,1):
        qP=qP+sp.kron(sp.kron(sp.kron(U[(p,q)],U[(q,r)],format='csr'),Ui[(r,s)],format='csr'),Ui[(s,p)],format='csr')
qP=(0.5*qP).tocsr()
v0=np.zeros(dl**4); v0[0]=1.0
w=qP@v0
print("||qP v0|| =",np.linalg.norm(w),"   nnz(w) =",int((np.abs(w)>1e-14).sum()))
# the expected structure of qP|0>: chain contraction, read off from w
nz=np.nonzero(np.abs(w)>1e-14)[0]
print("nonzero components:",len(nz))
def dec(i):
    i3=i%dl; i=i//dl; i2=i%dl; i=i//dl; i1=i%dl; i=i//dl; i0=i%dl
    return (i0,i1,i2,i3)
for i in nz[:8]:
    print("  idx %4d -> links %s  val=%.6f   (B = %s)"%(i,dec(i),w[i],[B[k] for k in dec(i)]))
