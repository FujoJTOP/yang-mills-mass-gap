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
print("EST PEAK: 1.5 GB (jm=5, ncv=150 -> 150 x 652473 x 8 = 0.78 GB)")
def guard():
    if time.time()-t0>200: print("TIME GUARD %.0fs"%(time.time()-t0)); raise SystemExit(3)
jm=5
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
S=np.array(lst,dtype=np.int64); del lst
n=S.shape[0]
W=np.array([dl**3,dl**2,dl,1],dtype=np.int64)
code=(S*W).sum(axis=1); order=np.argsort(code); scode=code[order]
pairs=[(mu,nu) for mu in range(4) for nu in range(mu+1,4)]
rows=[];cols=[];vals=[]
for (mu,nu) in pairs:
    guard()
    sub=S[:,mu]*dl+S[:,nu]
    st=P2.indptr[sub]; en=P2.indptr[sub+1]; ln=(en-st).max()
    for t in range(ln):
        m=(t<(en-st))
        if not m.any(): continue
        ptr=st[m]+t
        na1=P2.indices[ptr]//dl; na2=P2.indices[ptr]%dl; val=P2.data[ptr]
        bi=np.flatnonzero(m)
        newcode=code[bi]+(na1-S[bi,mu])*W[mu]+(na2-S[bi,nu])*W[nu]
        pos=np.clip(np.searchsorted(scode,newcode),0,n-1)
        ok=(scode[pos]==newcode)
        if ok.any(): rows.append(order[pos[ok]]); cols.append(bi[ok]); vals.append(val[ok])
rows=np.concatenate(rows); cols=np.concatenate(cols); vals=np.concatenate(vals)
VG=sp.csr_matrix((vals,(rows,cols)),shape=(n,n)); VG=(0.5*(VG+VG.T)).tocsr()
del rows,cols,vals
print("[VG nnz=%d n=%d  %.0fs]"%(VG.nnz,n,time.time()-t0),flush=True)
bt=2.5
td=np.array([ive(j+1,bt)/ive(1,bt) for j in range(jm+1)])
js=np.array([td[b[0]] for b in B])
KG=js[np.array([s[0] for s in S])]*js[np.array([s[1] for s in S])] \
  *js[np.array([s[2] for s in S])]*js[np.array([s[3] for s in S])]
guard()
ev,V=eigsh(VG,k=8,which="LA",tol=1e-13,ncv=150,maxiter=20000)
o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
print("[eigsh %.0fs]"%(time.time()-t0),flush=True)
print("  eigenvalues: %s"%np.round(ev,10),flush=True)
print("  spread max-min = %.3e ; max|Q^T Q - I| = %.3e"%(ev.max()-ev.min(),np.abs(V.T@V-np.eye(8)).max()),flush=True)
d=2; M=V[:,:d].T@(KG[:,None]*V[:,:d]); c=np.trace(M)/d
print("  top degeneracy d=%d ; c=tr(M)/d = %.16f"%(d,c),flush=True)
print("  ||M - cI||_max = %.3e"%np.abs(M-c*np.eye(d)).max(),flush=True)\nprint("  M = %s"%np.round(M,10).tolist(),flush=True)
print("  ==> jm=5 VERDICT: %s"%("P K_G P = cP  (VALID)" if np.abs(M-c*np.eye(d)).max()<1e-12 else "NOT proportional (min diag=%.10f max diag=%.10f)"%(np.diag(M).min(),np.diag(M).max())),flush=True)
print("[%.0fs]"%(time.time()-t0),flush=True)

