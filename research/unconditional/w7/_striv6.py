import numpy as np, functools, scipy.sparse as sp, time, itertools
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 0.6 GB")
t0=time.time()
jm=6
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
print("[P2 nnz=%d %.0fs]"%(P2.nnz,time.time()-t0),flush=True)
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
n=len(states)
print("[dimG=%d %.0fs]"%(n,time.time()-t0),flush=True)
# orbits under S4: canonical = sorted 4-tuple
orbit_of_key={}
orbit_id=np.zeros(n,dtype=np.int64)
for i,s in enumerate(states):
    k=tuple(sorted(s))
    oi=orbit_of_key.get(k)
    if oi is None:
        oi=len(orbit_of_key); orbit_of_key[k]=oi
    orbit_id[i]=oi
nO=len(orbit_of_key)
print("[#orbits=%d (dimG/24=%.0f) %.0fs]"%(nO,n/24,time.time()-t0),flush=True)
idx={s:i for i,s in enumerate(states)}
# build M = 6 * (trivial-rep restriction of P_(01))
rows=[];cols=[];vals=[]
mu,nu=0,1
for bi,b in enumerate(states):
    sub=b[mu]*dl+b[nu]
    si=P2.indptr[sub]; ei=P2.indptr[sub+1]
    for ptr in range(si,ei):
        sa=P2.indices[ptr]; val=P2.data[ptr]
        new=list(b); new[mu]=sa//dl; new[nu]=sa%dl
        ai=idx.get(tuple(new))
        if ai is not None:
            rows.append(orbit_id[ai]); cols.append(bi); vals.append(val)
print("[accum done %.0fs]"%(time.time()-t0),flush=True)
# column-sum into orbit basis: M[O, O'] = sum over j in O' of contributions -> orbit of O
M=sp.coo_matrix((vals,(rows,cols)),shape=(nO,n)).tocsr()
M=M@sp.csr_matrix((np.ones(n),(np.arange(n),orbit_id[list(range(n))])),shape=(n,nO))
osize=np.bincount(orbit_id,minlength=nO).astype(np.float64)
Dinv=sp.diags(1.0/np.sqrt(osize))
M=(6.0*(Dinv@M@Dinv)).tocsr()
print("[M nnz=%d shape=%s %.0fs]"%(M.nnz,M.shape,time.time()-t0),flush=True)
ev=np.sort(eigsh(M,k=3,which="LA",return_eigenvectors=False,tol=1e-10))[::-1]
print()
print("=== jm=%d : V_G top eigenvalues IN THE S4-TRIVIAL REP (Python, full-space sp.kron ref) ==="%jm)
print("  top3 (trivial rep) = %s"%np.round(ev,10))
print("  reference (full V_G, from earlier Rust runs) expected W_max = ?")
print("[DONE %.0fs]"%(time.time()-t0),flush=True)

