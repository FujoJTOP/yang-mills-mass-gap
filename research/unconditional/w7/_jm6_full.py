import numpy as np, functools, scipy.sparse as sp, time
from numba import njit
from scipy.special import ive
from scipy.sparse.linalg import eigsh, LinearOperator
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time(); jm=6
print("EST PEAK: 0.9 GB (jm=6 structured-index numba)")
def guard():
    if time.time()-t0>210: print("TIME GUARD %.0fs"%(time.time()-t0)); raise SystemExit(3)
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
P2=(0.5*acc).tocsr(); P2=(0.5*(P2+P2.T)).tocsr(); P2.sort_indices()
print("[P2 symmetrized: max|P2-P2^T|=%.2e nnz=%d]"%(abs(P2-P2.T).max() if (P2-P2.T).nnz else 0.0,P2.nnz),flush=True)
# structured index: a = i0*dl^2+i1*dl+i2 ; i3 in bym[target]
bym={}
for i,(j,m,n) in enumerate(B): bym.setdefault((m,n),[]).append(i)
A=dl*dl
nsA=A*dl
offset=np.zeros(nsA,dtype=np.int64); cnt=np.zeros(nsA,dtype=np.int32)
i3list=np.zeros(nsA*(jm+1),dtype=np.int32)
cur=0
i0a=np.zeros(nsA,dtype=np.int32); i1a=np.zeros(nsA,dtype=np.int32); i2a=np.zeros(nsA,dtype=np.int32)
key_of_a=np.zeros((nsA,2),dtype=np.int32)
for i0 in range(dl):
    j0,m0,n0=B[i0]
    for i1 in range(dl):
        j1,m1,n1=B[i1]
        for i2 in range(dl):
            j2,m2,n2=B[i2]
            a=(i0*A)+i1*dl+i2
            i0a[a]=i0; i1a[a]=i1; i2a[a]=i2
            key_of_a[a,0]=-(m0+m1+m2); key_of_a[a,1]=-(n0+n1+n2)
            v=bym.get((-(m0+m1+m2),-(n0+n1+n2)))
            offset[a]=cur
            if v:
                cnt[a]=len(v)
                for kk,ii in enumerate(v): i3list[cur+kk]=ii
                cur+=len(v)
n=cur
print("[dimG=%d  nsA=%d  max cnt=%d  avg cnt=%.3f  %.0fs]"%(n,nsA,cnt.max(),cur/nsA,time.time()-t0),flush=True)
indptr=P2.indptr.astype(np.int64); indices=P2.indices.astype(np.int64); data=P2.data
subs=np.zeros((6,n),dtype=np.int64)
st_idx=np.zeros(n,dtype=np.int64)
for a in range(nsA):
    for k in range(cnt[a]): st_idx[offset[a]+k]=a
for t,(mu,nu) in enumerate([(x,y) for x in range(4) for y in range(x+1,4)]): subs[t]=S_dummy if False else 0
pairs_arr=np.array([(x,y) for x in range(4) for y in range(x+1,4)],dtype=np.int64)
@njit(cache=True)
def mv(x, st_idx, offset, cnt, i3list, indptr, indices, data, pairs_arr, i0a, i1a, i2a, key_of_a, dl, A, nsA):
    n=x.shape[0]; out=np.zeros(n)
    for t in range(6):
        mu=pairs_arr[t,0]; nu=pairs_arr[t,1]
        for s in range(n):
            a=st_idx[s]
            i0=i0a[a]; i1=i1a[a]; i2=i2a[a]; i3=i3list[offset[a]+ (s-offset[a])]
            li=i0; lj=i1
            if mu==0 and nu==1: a1=i0; a2=i1
            elif mu==0 and nu==2: a1=i0; a2=i2
            elif mu==0 and nu==3: a1=i0; a2=i3
            elif mu==1 and nu==2: a1=i1; a2=i2
            elif mu==1 and nu==3: a1=i1; a2=i3
            else: a1=i2; a2=i3
            row=a1*dl+a2
            xs=x[s]
            for ptr in range(indptr[row],indptr[row+1]):
                sa=indices[ptr]; na1=sa//dl; na2=sa%dl
                b0=i0; b1=i1; b2=i2; b3=i3
                if mu==0: b0=na1
                elif mu==1: b1=na1
                elif mu==2: b2=na1
                else: b3=na1
                if nu==0: b0=na2
                elif nu==1: b1=na2
                elif nu==2: b2=na2
                else: b3=na2
                ap=b0*A+b1*dl+b2
                c0=cnt[ap]; off=offset[ap]
                for kk in range(c0):
                    if i3list[off+kk]==b3:
                        out[off+kk]+=data[ptr]*xs
                        break
    return out
x=np.random.default_rng(0).standard_normal(n)
t1=time.time(); y=mv(x,st_idx,offset,cnt,i3list,indptr,indices,data,pairs_arr,i0a,i1a,i2a,key_of_a,dl,A,nsA); t2=time.time()
print("[matvec %.2fs]"%(t2-t1),flush=True)
y2=mv(np.ones(n),st_idx,offset,cnt,i3list,indptr,indices,data,pairs_arr,i0a,i1a,i2a,key_of_a,dl,A,nsA)
print("<1,Vx>=%.8f  <V1,x>=%.8f  sym=%.2e"%(float(np.dot(np.ones(n),y)),float(np.dot(y2,x)),abs(float(np.dot(np.ones(n),y))-float(np.dot(y2,x)))),flush=True)
print("[DONE %.0fs]"%(time.time()-t0),flush=True)

# ---------- eigsh + K_G projection ----------
td=np.array([ive(j+1,2.5)/ive(1,2.5) for j in range(jm+1)])
js=td[np.array([b[0] for b in B])]
KG=np.zeros(n)
for a in range(nsA):
    m0=B[i0a[a]][0]; m1=B[i1a[a]][0]; m2=B[i2a[a]][0]
    for k in range(cnt[a]):
        i3=i3list[offset[a]+k]
        KG[offset[a]+k]=js[m0]*js[m1]*js[m2]*js[i3]
LO=LinearOperator((n,n),matvec=lambda v: mv(v,st_idx,offset,cnt,i3list,indptr,indices,data,pairs_arr,i0a,i1a,i2a,key_of_a,dl,A,nsA),dtype=np.float64)
print("[eigsh k=6 ncv=20 ...]",flush=True)
ev,V=eigsh(LO,k=6,which="LA",tol=1e-9,ncv=20,maxiter=1000)
o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
print("  eigenvalues: %s"%np.round(ev,10),flush=True)
d=1
while d<6 and abs(ev[d]-ev[0])<1e-7*max(1,abs(ev[0])): d+=1
print("  top degeneracy (tol 1e-7): %d"%d,flush=True)
Q=V[:,:d]; M=Q.T@(KG[:,None]*Q); Ms=0.5*(M+M.T)
mu=np.sort(np.linalg.eigvalsh(Ms))[::-1]
print("  mu = %s"%np.round(mu,12),flush=True)
if d>=2:
    print("  mu_1-mu_2 = %.3e   m a_inf = ln(mu1/mu2) = %.8f"%(mu[0]-mu[1],np.log(mu[0]/mu[1])),flush=True)
print("[ALL DONE %.0fs]"%(time.time()-t0),flush=True)
