import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
print("EST PEAK: 0.45 GB (jm<=10)")
def guard():
    if time.time()-t0>200: print("TIME GUARD %.0fs"%(time.time()-t0)); raise SystemExit(3)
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
print("%-4s %-16s %-16s %-16s"%("jm","full top3","C=+1 top3","C=-1 top3"),flush=True)
for jm in range(1,11):
    guard()
    B,index,dl,P2=build(jm); D=dl*dl
    def Ci(i):
        j,m,n=B[i]; return index[(j,-m,-n)]
    def C2i(ii): return Ci(ii//dl)*dl+Ci(ii%dl)
    seen=set(); o1=[]; o2=[]
    for ii in range(D):
        if ii in seen: continue
        jj=C2i(ii)
        if jj==ii: o1.append(ii); seen.add(ii)
        else: o2.append((ii,jj)); seen.add(ii); seen.add(jj)
    def mkbasis(sgn):
        rows=[];cols=[];vals=[]; r=0
        for ii in o1:
            if sgn>0: rows.append(r);cols.append(ii);vals.append(1.0); r+=1
        for (a,b) in o2:
            rows += [r,r]; cols += [a,b]; vals += [1/np.sqrt(2), sgn/np.sqrt(2)]; r+=1
        return sp.csr_matrix((vals,(rows,cols)),shape=(r,D))
    def top3(Bmat):
        sub=(Bmat @ (P2 @ Bmat.T)).tocsr(); sub=(0.5*(sub+sub.T)).tocsr()
        n=sub.shape[0]
        k=3 if n>5 else n-1
        return np.sort(eigsh(sub,k=k,which="LA",return_eigenvectors=False,tol=1e-11))[::-1]
    tf=np.sort(eigsh(P2,k=3,which="LA",return_eigenvectors=False,tol=1e-11))[::-1]
    tp=top3(mkbasis(+1)); tm=top3(mkbasis(-1))
    print("%-4d %-16s %-16s %-16s"%(jm,
        " ".join("%.8f"%x for x in tf), " ".join("%.8f"%x for x in tp), " ".join("%.8f"%x for x in tm)),flush=True)
print("[%.0fs]"%(time.time()-t0),flush=True)
