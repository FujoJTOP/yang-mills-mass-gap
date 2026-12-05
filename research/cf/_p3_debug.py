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
# single link: (1/2) tr U = (1/2) sum_p U_pp
half_tr=0.5*(U[(1,1)]+U[(-1,-1)])
print("single-link (1/2)tr U matrix (5x5):")
print(np.round(half_tr.toarray(),12))
print("eigs:",np.round(np.linalg.eigvalsh(half_tr.toarray()),12))
v0=np.zeros(dl); v0[0]=1.0
print("||(1/2)tr U v0|| =",np.linalg.norm(half_tr@v0))
print("<j=1/2 fully sym state | (1/2)tr U | 0> =", (np.array([0,0,0,0,0.5])@(half_tr@v0)))
print("sum of two diag U entries gives 2*0.5=1 at U=1? check <0|.5tr U|0>:", float(v0@(half_tr@v0)))
