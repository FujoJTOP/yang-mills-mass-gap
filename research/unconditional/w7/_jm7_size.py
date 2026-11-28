import numpy as np, functools, scipy.sparse as sp, time
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 0.6 GB")
t0=time.time()
for jm in (7,):
    B=[(j,m,n) for j in range(0,jm+1) for m in range(-j,j+1,2) for n in range(-j,j+1,2)]
    index={b:i for i,b in enumerate(B)}; dl=len(B)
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
    acc=None
    for p in (-1,1):
     for q in (-1,1):
      for r in (-1,1):
       for s in (-1,1):
        A=(U[(p,q)] @ Ui[(r,s)]).tocsr(); Bm=(U[(q,r)] @ Ui[(s,p)]).tocsr()
        k=sp.kron(A,Bm,format='csr'); acc=k if acc is None else (acc+k).tocsr()
    P2=(0.5*acc).tocsr(); P2=(0.5*(P2+P2.T)).tocsr(); P2.sort_indices()
    rowlens=np.diff(P2.indptr)
    print("jm=%d dl=%d dl^2=%d P2.nnz=%d maxl=%d avg=%.2f  [%.0fs]"%(
        jm,dl,dl*dl,P2.nnz,rowlens.max(),rowlens.mean(),time.time()-t0))
    # count dimG
    bym={}
    for i,(j,m,n) in enumerate(B): bym.setdefault((m,n),[]).append(i)
    cnt=0
    for i1 in range(dl):
        j1,m1,n1=B[i1]
        for i2 in range(dl):
            j2,m2,n2=B[i2]
            for i3 in range(dl):
                j3,m3,n3=B[i3]
                v=bym.get((-(m1+m2+m3),-(n1+n2+n3)))
                if v: cnt+=len(v)
        if time.time()-t0>200: print("TIME GUARD"); break
    print("  dimG=%d"%cnt)
    stride=rowlens.max()+1
    print("  koff size = 6*%d*%d = %.2f GB"%(cnt,stride,6*cnt*stride/1e9))
    print("  nsplit=3 loc buffers = 6*3*%d*8 = %.2f GB"%(cnt,6*3*cnt*8/1e9))
