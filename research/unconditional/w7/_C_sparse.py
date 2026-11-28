import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
print("EST PEAK: 0.35 GB (jm<=10 sparse C-projection)")
t0=time.time()
def guard():
    if time.time()-t0>210: print("TIME GUARD %.0fs"%(time.time()-t0)); raise SystemExit(3)
def build(jm):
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
        A=(U[(p,q)] @ Ui[(r,s)]).tocsr()
        Bm=(U[(q,r)] @ Ui[(s,p)]).tocsr()
        k=sp.kron(A,Bm,format='csr')
        acc=k if acc is None else (acc+k).tocsr()
    return B,index,dl,(0.5*acc).tocsr()
print("=== C_2 sectors via SPARSE orbits (no dense QR) ===",flush=True)
print("%-4s %-6s %-7s %-7s %-16s %-16s %-16s %-8s"%(
   "jm","d","dim+","dim-","W_max(all)","W_max(C=+1)","W_max(C=-1)","equal?"),flush=True)
for jm in range(1,11):
    guard()
    B,index,dl,P2=build(jm)
    D=dl*dl
    # C action on 2-link basis: (i1,i2) -> (i1',i2') with (m,n)->(-m,-n)
    def Ci(i):
        j,m,n=B[i]; return index[(j,-m,-n)]
    def C2i(ii):
        i1,i2=ii//dl, ii%dl
        return Ci(i1)*dl+Ci(i2)
    seen=set(); orbit1=[]; orbit2=[]
    for ii in range(D):
        if ii in seen: continue
        jj=C2i(ii)
        if jj==ii: orbit1.append(ii); seen.add(ii)
        else: orbit2.append((ii,jj)); seen.add(ii); seen.add(jj)
    rows=[];cols=[];vals=[]
    rp=0
    for k,ii in enumerate(orbit1):
        rows.append(rp);cols.append(ii);vals.append(1.0); rp+=1
    for (a,b) in orbit2:
        for sgn,start in ((+1,rp),(-1,None)):
            pass
    # build +1 sector
    rows=[];cols=[];vals=[]; rp=0
    for ii in orbit1:
        rows.append(rp);cols.append(ii);vals.append(1.0); rp+=1
    for (a,b) in orbit2:
        rows += [rp,rp]; cols += [a,b]; vals += [1/np.sqrt(2),1/np.sqrt(2)]; rp+=1
    Bp=sp.csr_matrix((vals,(rows,cols)),shape=(rp,D))
    # build -1 sector
    rows=[];cols=[];vals=[]; rq=0
    for (a,b) in orbit2:
        rows += [rq,rq]; cols += [a,b]; vals += [1/np.sqrt(2),-1/np.sqrt(2)]; rq+=1
    Bm_=sp.csr_matrix((vals,(rows,cols)),shape=(rq,D))
    def sector(Bmat):
        sub=(Bmat @ (P2 @ Bmat.T)).tocsr()
        sub=(0.5*(sub+sub.T)).tocsr()
        return float(eigsh(sub,k=1,which="LA",return_eigenvectors=False,tol=1e-11)[0]) if sub.shape[0]>2 else float(sub.toarray()[0,0])
    evAll=float(eigsh(P2,k=1,which="LA",return_eigenvectors=False,tol=1e-11)[0])
    ep=sector(Bp); em=sector(Bm_)
    print("%-4d %-6d %-7d %-7d %-16.10f %-16.10f %-16.10f %-8s"%(
       jm,dl,Bp.shape[0],Bm_.shape[0],evAll,ep,em,"YES" if abs(ep-em)<1e-9 else "no"),flush=True)
print("[%.0fs / peak-ok]"%(time.time()-t0),flush=True)
