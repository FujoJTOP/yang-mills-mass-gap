import numpy as np, functools, scipy.sparse as sp, time
from scipy.special import ive
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
print("EST PEAK: 0.5 GB")
jm=4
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
    A=(U[(p,q)] @ Ui[(r,s)]).tocsr(); Bm=(U[(q,r)] @ Ui[(s,p)]).tocsr()
    k=sp.kron(A,Bm,format='csr')
    acc=k if acc is None else (acc+k).tocsr()
P2=(0.5*acc).tocsr()
pairs=[(mu,nu) for mu in range(4) for nu in range(mu+1,4)]
bym={}
for i,(j,m,n) in enumerate(B): bym.setdefault((m,n),[]).append(i)
states=[]
for i1 in range(dl):
    j1,m1,n1=B[i1]
    for i2 in range(dl):
        j2,m2,n2=B[i2]
        for i3 in range(dl):
            j3,m3,n3=B[i3]
            for i4 in bym.get((-(m1+m2+m3),-(n1+n2+n3)),[]): states.append((i1,i2,i3,i4))
n=len(states); idx={s:i for i,s in enumerate(states)}
rows=[];cols=[];vals=[]
for bi,b in enumerate(states):
    for (mu,nu) in pairs:
        sub=b[mu]*dl+b[nu]
        for ptr in range(P2.indptr[sub],P2.indptr[sub+1]):
            sa=P2.indices[ptr]; val=P2.data[ptr]
            new=list(b); new[mu]=sa//dl; new[nu]=sa%dl
            ai=idx.get(tuple(new))
            if ai is not None: rows.append(ai); cols.append(bi); vals.append(val)
VG=sp.csr_matrix((vals,(rows,cols)),shape=(n,n)); VG=(0.5*(VG+VG.T)).tocsr()
ev,V=eigsh(VG,k=5,which="LA",tol=1e-12)
o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
js=np.array([[B[i][0] for i in s] for s in states])
print("=== j-content of the top-5 eigenvectors (jm=4, lambda_1 5-fold degenerate) ===",flush=True)
from collections import defaultdict
for k in range(5):
    v=V[:,k]; p=v**2
    g=defaultdict(float)
    for i in range(n):
        g[tuple(sorted(js[i]))]+=p[i]
    top=sorted(g.items(),key=lambda x:-x[1])[:5]
    print("eig%d lambda=%.10f : %s"%(k,ev[k],[(t,round(x,4)) for t,x in top]),flush=True)
print()
print("=== single-j weight ===",flush=True)
for k in range(5):
    v=V[:,k]; p=v**2
    g=defaultdict(float)
    for i in range(n):
        for j in js[i]: g[j]+=0.0
    # total j occupation
    occ=defaultdict(float)
    for i in range(n):
        for j in js[i]: occ[j]+=p[i]/4.0
    print("eig%d : %s"%(k,{j:round(x,4) for j,x in sorted(occ.items())}),flush=True)
print("[%.0fs]"%(time.time()-t0),flush=True)
