import numpy as np, functools, scipy.sparse as sp, time, itertools
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
from collections import defaultdict
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
print("EST PEAK: 0.25 GB (GI block only)")
def guard():
    if time.time()-t0>190: print("TIME GUARD %.0fs"%(time.time()-t0)); raise SystemExit(3)
def P2mat(jm):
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
    return B,index,dl,(0.5*acc).tocsr()
pairs=[(mu,nu) for mu in range(4) for nu in range(mu+1,4)]
print("%-4s %-5s %-8s %-18s %-14s %-18s %-14s %-8s"%(
  "jm","d","dimG","W_max(G)","gap12(G)","W_max(G,full=prev)","gap12(prev)","secs"),flush=True)
prev={1:(3.0,1.875),2:(10/3,0.16622),3:(4.0,0.0)}
for jm in (4,):
    guard()
    B,index,dl,P2=P2mat(jm)
    print("  [jm=%d dl=%d P2 nnz=%d %.0fs]"%(jm,dl,P2.nnz,time.time()-t0),flush=True)
    # GI basis: 4-tuples with sum m = sum n = 0
    states=[]
    for i1 in range(dl):
        j1,m1,n1=B[i1]
        for i2 in range(dl):
            j2,m2,n2=B[i2]
            for i3 in range(dl):
                j3,m3,n3=B[i3]
                sm=m1+m2+m3; sn=n1+n2+n3
                if -sm<=jm and -sn<=jm:
                    for i4 in range(dl):
                        j4,m4,n4=B[i4]
                        if m4==-sm and n4==-sn:
                            states.append((i1,i2,i3,i4))
    n=len(states)
    print("  [dimG=%d  build-basis %.0fs]"%(n,time.time()-t0),flush=True)
    idx={s:i for i,s in enumerate(states)}
    rows=[];cols=[];vals=[]
    rows=[];cols=[];vals=[]
    for bi,b in enumerate(states):
        if bi%20000==0: guard()
        for (mu,nu) in pairs:
            a1,a2=b[mu],b[nu]
            sub=a1*dl+a2
            st,en=P2.indptr[sub],P2.indptr[sub+1]
            for ptr in range(st,en):
                sa=P2.indices[ptr]; val=P2.data[ptr]
                na1,na2=sa//dl,sa%dl
                new=list(b); new[mu]=na1; new[nu]=na2
                ai=idx.get(tuple(new))
                if ai is not None:
                    rows.append(ai); cols.append(bi); vals.append(val)
    VG=sp.csr_matrix((vals,(rows,cols)),shape=(n,n))
    VG=(0.5*(VG+VG.T)).tocsr()
    print("  [VG nnz=%d  %.0fs]"%(VG.nnz,time.time()-t0),flush=True)
    ev=np.sort(eigsh(VG,k=3,which="LA",return_eigenvectors=False,tol=1e-10))[::-1]
    print("%-4d %-5d %-8d %-18.10f %-14.4e %-18s %-14s %-8.0f"%(
        jm,dl,n,ev[0],ev[0]-ev[1],"-","-",time.time()-t0),flush=True)
    print("      top3 = %s"%np.round(ev,10),flush=True)
print("[DONE %.0fs]"%(time.time()-t0),flush=True)
