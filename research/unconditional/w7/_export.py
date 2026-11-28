import numpy as np, functools, scipy.sparse as sp, time, os
from scipy.special import ive
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time(); jm=int(os.environ.get("JM","6"))
print("EST PEAK: 0.2 GB  jm=%d"%jm)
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
out="research/unconditional/w7/_data_jm%d"%jm
os.makedirs(out,exist_ok=True)
P2.indptr.astype(np.int32).tofile(out+"/indptr.i32")
P2.indices.astype(np.int32).tofile(out+"/indices.i32")
P2.data.astype(np.float64).tofile(out+"/data.f64")
np.array([[b[0],b[1],b[2]] for b in B],dtype=np.int32).tofile(out+"/B.i32")
td=np.array([ive(j+1,2.5)/ive(1,2.5) for j in range(jm+1)],dtype=np.float64)
td.tofile(out+"/tj.f64")
with open(out+"/meta.txt","w") as f:
    f.write("%d %d %d %d\n"%(jm,dl,P2.nnz,len(B)))
print("[exported jm=%d dl=%d nnz=%d -> %s  %.0fs]"%(jm,dl,P2.nnz,out,time.time()-t0))
print("  indptr=%d indices=%d data=%d B=%d tj=%d"%(
  os.path.getsize(out+"/indptr.i32"),os.path.getsize(out+"/indices.i32"),
  os.path.getsize(out+"/data.f64"),os.path.getsize(out+"/B.i32"),os.path.getsize(out+"/tj.f64")))
