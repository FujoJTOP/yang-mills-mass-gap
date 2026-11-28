import numpy as np, functools, scipy.sparse as sp, time, os
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
jm=int(os.environ.get("JM","5"))
print("EST PEAK: 0.9 GB  jm=%d"%jm)
t0=time.time()
B=[(j,m,n) for j in range(0,jm+1) for m in range(-j,j+1,2) for n in range(-j,j+1,2)]
index={b:i for i,b in enumerate(B)}; dl=len(B)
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
acc=None
for p in (-1,1):
 for q in (-1,1):
  for r in (-1,1):
   for s in (-1,1):
    A=(U[(p,q)] @ Ui[(r,s)]).tocsr(); Bm=(U[(q,r)] @ Ui[(s,p)]).tocsr()
    k=sp.kron(A,Bm,format='csr'); acc=k if acc is None else (acc+k).tocsr()
P2=(0.5*acc).tocsr(); P2=(0.5*(P2+P2.T)).tocsr(); P2.sort_indices()
print("[P2 %.0fs]"%(time.time()-t0),flush=True)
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
orbrep={}; oid=np.zeros(n,dtype=np.int64)
for i,s in enumerate(states):
    k=tuple(sorted(s)); o=orbrep.get(k)
    if o is None: o=len(orbrep); orbrep[k]=o
    oid[i]=o
nO=len(orbrep); osize=np.bincount(oid,minlength=nO).astype(np.float64); inv=1.0/np.sqrt(osize)
rows=[];cols=[];vals=[]
mu,nu=0,1
for bi,b in enumerate(states):
    sub=b[mu]*dl+b[nu]
    for ptr in range(P2.indptr[sub],P2.indptr[sub+1]):
        sa=P2.indices[ptr]; val=P2.data[ptr]
        new=list(b); new[mu]=sa//dl; new[nu]=sa%dl
        ai=idx.get(tuple(new))
        if ai is not None: rows.append(oid[ai]); cols.append(oid[bi]); vals.append(val)
M=sp.coo_matrix((vals,(rows,cols)),shape=(nO,nO)).tocsr()
M=6.0*(sp.diags(inv)@M@sp.diags(inv)); M=(0.5*(M+M.T)).tocsr()
print("[M built nO=%d nnz=%d %.0fs]"%(nO,M.nnz,time.time()-t0),flush=True)
if nO<=3000:
    ev=np.linalg.eigvalsh(M.toarray())
else:
    ev=eigsh(M,k=24,which="LA",return_eigenvectors=False,ncv=90,tol=1e-11)
ev=np.sort(ev)[::-1]
print()
print("=== jm=%d : TOP-24 eigenvalues of V_G in S4-trivial rep (scipy eigsh, independent) ==="%jm)
for i in range(min(12,len(ev))):
    gap = ev[0]-ev[i]
    print("  lam[%2d] = %.10f   gap_to_top = %.8f"%(i,ev[i],gap))
d=1
while d<len(ev) and (ev[0]-ev[d])<1e-7: d+=1
print()
print(">>> top degeneracy (tol 1e-7) = %d ; gap lam1-lam2 = %.8f"%(d, ev[0]-ev[1] if len(ev)>1 else 0))
print("[DONE %.0fs]"%(time.time()-t0))

