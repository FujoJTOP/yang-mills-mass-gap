import numpy as np, functools, scipy.sparse as sp, time, os
from numba import njit
from scipy.special import ive
from scipy.sparse.linalg import eigsh, LinearOperator
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
jm=6
print("EST PEAK: 0.95 GB (jm=6, matrix-free numba; dimG=2708920, ncv=30 -> 0.65 GB)")
def guard():
    if time.time()-t0>200: print("TIME GUARD %.0fs"%(time.time()-t0)); raise SystemExit(3)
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
    k=sp.kron(A,Bm,format='csr')
    acc=k if acc is None else (acc+k).tocsr()
P2=(0.5*acc).tocsr()
P2.sort_indices()
print("[P2 dl=%d nnz=%d %.0fs]"%(dl,P2.nnz,time.time()-t0),flush=True)
bym={}
for i,(j,m,n) in enumerate(B): bym.setdefault((m,n),[]).append(i)
lst=[]
for i1 in range(dl):
    j1,m1,n1=B[i1]
    for i2 in range(dl):
        j2,m2,n2=B[i2]
        for i3 in range(dl):
            j3,m3,n3=B[i3]
            v=bym.get((-(m1+m2+m3),-(n1+n2+n3)))
            if v:
                for i4 in v: lst.append((i1,i2,i3,i4))
S=np.ascontiguousarray(np.array(lst,dtype=np.int64)); del lst
n=S.shape[0]
print("[dimG=%d %.0fs]"%(n,time.time()-t0),flush=True)
W=np.array([dl**3,dl**2,dl,1],dtype=np.int64)
code=(S*W).sum(axis=1)
order=np.argsort(code); scode=code[order]
pairs=[(mu,nu) for mu in range(4) for nu in range(mu+1,4)]
indptr=P2.indptr.astype(np.int64); indices=P2.indices.astype(np.int64); data=P2.data.astype(np.float64)
subs=np.zeros((6,n),dtype=np.int64)
for t,(mu,nu) in enumerate(pairs): subs[t]=S[:,mu]*dl+S[:,nu]
@njit(cache=True)
def matvec(x, S, code, scode, order, indptr, indices, data, W, subs):
    n=x.shape[0]; out=np.zeros(n)
    for t in range(6):
        subrow=subs[t]
        for i in range(n):
            xi=x[i]
            if xi==0.0: continue
            r=subrow[i]
            for ptr in range(indptr[r],indptr[r+1]):
                sa=indices[ptr]
                na1=sa//dl; na2=sa % dl
                wmu=W[0] if t==0 else (W[1] if t==1 else (W[2] if t==2 else None))
                pass
    return out
# per-pair mu,nu -> build specialised loops
pairs_arr=np.array([[mu,nu] for (mu,nu) in pairs],dtype=np.int64)
@njit(cache=True)
def mv(x, S, code, scode, order, indptr, indices, data, W, subs, pairs_arr):
    n=x.shape[0]; out=np.zeros(n)
    for t in range(6):
        mu=pairs_arr[t,0]; nu=pairs_arr[t,1]
        wmu=W[3-mu]; wnu=W[3-nu]
        subrow=subs[t]
        for i in range(n):
            xi=x[i]
            r=subrow[i]
            i0=S[i,mu]; i1=S[i,nu]; c0=code[i]
            for ptr in range(indptr[r],indptr[r+1]):
                sa=indices[ptr]
                na1=sa//dl; na2=sa % dl
                nc=c0+(na1-i0)*wmu+(na2-i1)*wnu
                lo=0; hi=n
                while lo<hi:
                    mid=(lo+hi)//2
                    if scode[mid]<nc: lo=mid+1
                    else: hi=mid
                if lo<n and scode[lo]==nc:
                    out[order[lo]]+=data[ptr]*xi
    return out
x=np.random.default_rng(0).standard_normal(n)
t1=time.time(); y=mv(x,S,code,scode,order,indptr,indices,data,W,subs,pairs_arr); t2=time.time()
print("[matvec %.2fs  norm=%.6f]"%(t2-t1,np.linalg.norm(y)),flush=True)
print("=== symmetry check: <x,Vy> vs <Vx,y> ===",flush=True)
y2=mv(np.ones(n),S,code,scode,order,indptr,indices,data,W,subs,pairs_arr)
print("  <1,V x>=%.10f"%float(np.dot(np.ones(n),mv(x,S,code,scode,order,indptr,indices,data,W,subs,pairs_arr))),flush=True)
print("  <V 1,x>=%.10f"%float(np.dot(y2,x)),flush=True)
LO=LinearOperator((n,n),matvec=lambda v: mv(v,S,code,scode,order,indptr,indices,data,W,subs,pairs_arr),dtype=np.float64)
print("[running eigsh k=8 ncv=30 ...]",flush=True)
ev,V=eigsh(LO,k=8,which="LA",tol=1e-10,ncv=30,maxiter=2000)
o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
print("  eigenvalues: %s"%np.round(ev,10),flush=True)
d=1
while d<8 and abs(ev[d]-ev[0])<1e-8*max(1,abs(ev[0])): d+=1
print("  top degeneracy (tol 1e-8): %d"%d,flush=True)
td=np.array([ive(j+1,2.5)/ive(1,2.5) for j in range(jm+1)])
js=td[np.array([b[0] for b in B])]
KG=js[S[:,0]]*js[S[:,1]]*js[S[:,2]]*js[S[:,3]]
Q=V[:,:d]; M=Q.T@(KG[:,None]*Q); Ms=0.5*(M+M.T)
mu=np.sort(np.linalg.eigvalsh(Ms))[::-1]
print("  M eigenvalues: %s"%np.round(mu[:6],12),flush=True)
print("  mu_1-mu_2 = %.3e   => m a_inf = %.8f"%(mu[0]-mu[1], np.log(mu[0]/mu[1])),flush=True)
print("[DONE %.0fs]"%(time.time()-t0),flush=True)
