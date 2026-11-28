import numpy as np, functools, scipy.sparse as sp, time
from scipy.special import ive
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time(); print("EST PEAK: 1.5 GB")
jm=5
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
rows=[];cols=[];vals=[]
for (mu,nu) in [(a,b) for a in range(4) for b in range(a+1,4)]:
    sub=S[:,mu]*dl+S[:,nu]
    st=P2.indptr[sub]; en=P2.indptr[sub+1]; ln=(en-st).max()
    for t in range(ln):
        m=(t<(en-st))
        if not m.any(): continue
        ptr=st[m]+t
        na1=P2.indices[ptr]//dl; na2=P2.indices[ptr]%dl; val=P2.data[ptr]
        bi=np.flatnonzero(m)
        nc=code[bi]+(na1-S[bi,mu])*W[mu]+(na2-S[bi,nu])*W[nu]
        pos=np.clip(np.searchsorted(scode,nc),0,n-1)
        ok=(scode[pos]==nc)
        if ok.any(): rows.append(order[pos[ok]]); cols.append(bi[ok]); vals.append(val[ok])
rows=np.concatenate(rows); cols=np.concatenate(cols); vals=np.concatenate(vals)
VG=sp.csr_matrix((vals,(rows,cols)),shape=(n,n)); VG=(0.5*(VG+VG.T)).tocsr()
del rows,cols,vals
bt=2.5
td=np.array([ive(j+1,bt)/ive(1,bt) for j in range(jm+1)])
js=np.array([td[b[0]] for b in B])
KG=js[np.array([s[0] for s in S])]*js[np.array([s[1] for s in S])]*js[np.array([s[2] for s in S])]*js[np.array([s[3] for s in S])]
print("[built %.0fs]"%(time.time()-t0),flush=True)
for (k,ncv) in [(2,60),(2,150)]:
    ev,V=eigsh(VG,k=k,which="LA",tol=1e-14,ncv=ncv,maxiter=20000)
    o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
    M=V.T@(KG[:,None]*V); c=np.trace(M)/k
    print("jm=5 k=%d ncv=%d : lambda=%s"%(k,ncv,np.round(ev,12)),flush=True)
    print("   spread=%.3e  max|Q^TQ-I|=%.3e"%(ev.max()-ev.min(),np.abs(V.T@V-np.eye(k)).max()),flush=True)
    print("   c=tr(M)/k=%.16f"%c,flush=True)
    print("   ||M-cI||_max=%.3e   diag=%s"%(np.abs(M-c*np.eye(k)).max(),np.round(np.diag(M),10)),flush=True)
    print("   ==> %s"%("P K_G P = cP (VALID)" if np.abs(M-c*np.eye(k)).max()<1e-12 else "NOT proportional"),flush=True)
print("[%.0fs]"%(time.time()-t0),flush=True)
