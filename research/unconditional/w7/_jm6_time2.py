import numpy as np, functools, scipy.sparse as sp, time
from numba import njit, prange
from scipy.special import ive
from scipy.sparse.linalg import eigsh, LinearOperator
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time(); jm=6
print("EST PEAK: 1.1 GB (jm=6 parallel)")
def guard():
    if time.time()-t0>240: print("TIME GUARD %.0fs"%(time.time()-t0)); raise SystemExit(3)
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
bym={}
for i,(j,m,n) in enumerate(B): bym.setdefault((m,n),[]).append(i)
A=dl*dl; nsA=A*dl
offset=np.zeros(nsA,dtype=np.int64); cnt=np.zeros(nsA,dtype=np.int32)
buf=np.zeros(nsA*4,dtype=np.int16)
cur=0
for i0 in range(dl):
    j0,m0,n0=B[i0]
    for i1 in range(dl):
        j1,m1,n1=B[i1]
        for i2 in range(dl):
            j2,m2,n2=B[i2]
            a=(i0*A)+i1*dl+i2
            v=bym.get((-(m0+m1+m2),-(n0+n1+n2)))
            offset[a]=cur
            if v:
                cnt[a]=len(v)
                for kk,ii in enumerate(v):
                    if kk<4: buf[cur+kk]=ii
                cur+=len(v)
n=cur
I0=np.zeros(n,dtype=np.int16); I1=np.zeros(n,dtype=np.int16); I2=np.zeros(n,dtype=np.int16); I3=np.zeros(n,dtype=np.int16)
for a in range(nsA):
    c=cnt[a]
    if c==0: continue
    i0=a//A; r=a%A; i1=r//dl; i2=r%dl
    for k in range(c):
        I0[offset[a]+k]=i0; I1[offset[a]+k]=i1; I2[offset[a]+k]=i2; I3[offset[a]+k]=buf[offset[a]+k]
print("[dimG=%d dims built %.0fs]"%(n,time.time()-t0),flush=True)
indptr=P2.indptr.astype(np.int32); indices=P2.indices.astype(np.int16); data=P2.data
pairs_arr=np.array([(x,y) for x in range(4) for y in range(x+1,4)],dtype=np.int32)
dlv=np.int32(dl)
@njit(parallel=True, cache=True)
def mv(x, I0,I1,I2,I3, offset,cnt, buf, indptr,indic,data, pairs_arr, dl, A, nsA):
    n=x.shape[0]; out=np.zeros(n)
    tmp=np.zeros((6,n))
    for t in prange(6):
        mu=pairs_arr[t,0]; nu=pairs_arr[t,1]
        for s in range(n):
            i0=I0[s]; i1=I1[s]; i2=I2[s]; i3=I3[s]
            if mu==0:
                if nu==1: a1=i0; a2=i1
                elif nu==2: a1=i0; a2=i2
                else: a1=i0; a2=i3
            elif mu==1:
                if nu==2: a1=i1; a2=i2
                else: a1=i1; a2=i3
            else: a1=i2; a2=i3
            row=a1*dl+a2; xs=x[s]
            for ptr in range(indptr[row],indptr[row+1]):
                sa=indic[ptr]; na1=sa//dl; na2=sa%dl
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
                off=offset[ap]; c=cnt[ap]
                for kk in range(c):
                    if buf[off+kk]==b3:
                        tmp[t,off+kk]+=data[ptr]*xs
                        break
    for t in range(6):
        for s in range(n): out[s]+=tmp[t,s]
    return out
x=np.random.default_rng(0).standard_normal(n)
t1=time.time(); y=mv(x,I0,I1,I2,I3,offset,cnt,buf,indptr,indices,data,pairs_arr,dl,A,nsA); t2=time.time()
print("[parallel matvec %.2fs]"%(t2-t1),flush=True)
y2=mv(np.ones(n),I0,I1,I2,I3,offset,cnt,buf,indptr,indices,data,pairs_arr,dl,A,nsA)
print("sym check: %.2e"%(abs(float(np.dot(np.ones(n),y))-float(np.dot(y2,x)))),flush=True)
from scipy.sparse.linalg import expm_multiply
mvf=lambda v: mv(v,I0,I1,I2,I3,offset,cnt,buf,indptr,indices,data,pairs_arr,dl,A,nsA)
LO=LinearOperator((n,n),matvec=mvf,rmatvec=mvf,dtype=np.float64)
print("=== timing expm_multiply on jm=6 (n=%d) ==="%n,flush=True)
rng=np.random.default_rng(0)
for bs in (0.5,1.0,2.0):
    v=rng.standard_normal(n); v/=np.linalg.norm(v)
    t1=time.time()
    w=expm_multiply(0.5*bs*LO, v, traceA=0.5*bs*5.5*n)
    t2=time.time()
    print("  beta_s=%.1f : expm_multiply %.2fs  (|w|=%.6f)"%(bs,t2-t1,np.linalg.norm(w)),flush=True)
    if time.time()-t0>220: print("TIME GUARD"); break
print("[DONE %.0fs]"%(time.time()-t0),flush=True)

