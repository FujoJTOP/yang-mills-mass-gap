import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 1.4 GB")
t0=time.time()
def build(jm):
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
    P2=(0.5*acc).tocsr(); P2=(0.5*(P2+P2.T)).tocsr()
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
    return VG,B,states,idx,n,dl
jm=3
VG,B,states,idx,n,dl=build(jm)
print("[jm=%d dimG=%d %.0fs]"%(jm,n,time.time()-t0),flush=True)
ev,V=eigsh(VG,k=8,which="LA",tol=1e-13)
o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
print("  top8 of V :",np.round(ev,10))
print("  gaps      :",np.round(np.diff(ev),10),flush=True)
# --- build candidate symmetry operators as permutations on GI states ---
# C: (m,n) -> (-m,-n)  on every link
negB={}
for i,(j,m,nn) in enumerate(B):
    key=(j,-m,-nn)
    if key in {tuple(B[k]) for k in []} : pass
    for k,(jj,mm,qq) in enumerate(B):
        if (jj,mm,qq)==key: negB[i]=k; break
print("  built negB size=%d (should be %d)"%(len(negB),dl))
def apply_map(fmap):
    out=np.full(n,-1,dtype=np.int64)
    for i,s in enumerate(states):
        t=tuple(fmap[q] for q in s)
        j=idx.get(t)
        if j is not None: out[i]=j
    return out
Cmap=apply_map(negB)
print("  Cmap valid (no -1): %s"%bool(np.all(Cmap>=0)))
# m<->n swap
swB={}
for i,(j,m,nn) in enumerate(B):
    for k,(jj,mm,qq) in enumerate(B):
        if (jj,mm,qq)==(j,nn,m): swB[i]=k; break
Smap=apply_map(swB)
print("  Smap valid: %s"%bool(np.all(Smap>=0)))
if np.all(Cmap>=0):
    VC=sp.csr_matrix((np.ones(n),(Cmap,np.arange(n))),shape=(n,n))
    comm=VG@VC-VC@VG
    print("  ||[V,C]||_max = %.3e"%np.abs(comm.data).max() if comm.nnz>0 else "  [V,C]=0 exactly")
    # action of C on top eigenspace
    Ve=V[:, :2]
    CVe=np.zeros_like(Ve); CVe[Cmap,:]=Ve
    M2=Ve.T@CVe
    print("  <e_i|C|e_j> on top-2 space:"); print(np.round(M2,8))
    w=np.linalg.eigvalsh(0.5*(M2+M2.T)); print("  its eigenvalues:",np.round(w,8))
if np.all(Smap>=0):
    VS=sp.csr_matrix((np.ones(n),(Smap,np.arange(n))),shape=(n,n))
    comm2=VG@VS-VS@VG
    print("  ||[V,S]||_max = %.3e"%(np.abs(comm2.data).max() if comm2.nnz>0 else 0.0))
    Ve=V[:, :2]; SVe=np.zeros_like(Ve); SVe[Smap,:]=Ve
    M3=Ve.T@SVe
    print("  <e_i|S|e_j> on top-2 space:"); print(np.round(M3,8))
