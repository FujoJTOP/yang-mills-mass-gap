import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
print("EST PEAK: 0.9 GB (jm<=3)")
def guard():
    if time.time()-t0>190: print("TIME GUARD %.0fs"%(time.time()-t0)); print("PARTIAL RESULTS ABOVE"); raise SystemExit(3)
def buildV(jm):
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
    I=sp.identity(dl,format='csr')
    def pair_op(mu,nu):
        acc=None
        for p in (-1,1):
         for q in (-1,1):
          for r in (-1,1):
           for s in (-1,1):
            A=(U[(p,q)] @ Ui[(r,s)]).tocsr()
            Bm=(U[(q,r)] @ Ui[(s,p)]).tocsr()
            term=None
            for l in range(4):
                M=A if l==mu else (Bm if l==nu else I)
                term=M if term is None else sp.kron(term,M,format='csr')
            acc=term if acc is None else acc+term
        return (0.5*acc).tocsr()
    V=None
    for mu in range(4):
        for nu in range(mu+1,4):
            P=pair_op(mu,nu); V=P if V is None else (V+P).tocsr()
    return B,index,dl,(0.5*(V+V.T)).tocsr()
print("%-4s %-5s %-8s %-8s %-8s %-18s %-18s %-18s"%(
  "jm","d","D","dim+","dim-","W_max(full)","W_max(C4=+1)","W_max(C4=-1)"),flush=True)
for jm in (1,2,3):
    guard()
    B,index,dl,V=buildV(jm); D=dl**4
    print("  [built jm=%d D=%d nnz=%d %.0fs]"%(jm,D,V.nnz,time.time()-t0),flush=True)
    Cmap=[index[(j,-m,-n)] for (j,m,n) in B]
    seen=set(); o1=[]; o2=[]
    for ii in range(D):
        if ii in seen: continue
        x=ii; jj=0
        for _ in range(4):
            jj=jj*dl+Cmap[x%dl]; x//=dl
        if jj==ii: o1.append(ii); seen.add(ii)
        else: o2.append((ii,jj)); seen.add(ii); seen.add(jj)
    def mkbasis(sgn):
        rows=[];cols=[];vals=[]; r=0
        if sgn>0:
            for ii in o1:
                rows.append(r);cols.append(ii);vals.append(1.0); r+=1
        for (a,b) in o2:
            rows += [r,r]; cols += [a,b]; vals += [1/np.sqrt(2), sgn/np.sqrt(2)]; r+=1
        return sp.csr_matrix((vals,(rows,cols)),shape=(r,D))
    Bp=mkbasis(+1); Bn=mkbasis(-1)
    def top(Bmat):
        sub=(Bmat @ (V @ Bmat.T)).tocsr(); sub=(0.5*(sub+sub.T)).tocsr()
        n=sub.shape[0]
        if n==1: return float(sub.toarray()[0,0])
        k=min(3,n-1)
        return float(np.sort(eigsh(sub,k=k,which="LA",return_eigenvectors=False,tol=1e-10))[::-1][0])
    evF=float(eigsh(V,k=1,which="LA",return_eigenvectors=False,tol=1e-10)[0])
    evP=top(Bp); evM=top(Bn)
    print("%-4d %-5d %-8d %-8d %-8d %-18.10f %-18.10f %-18.10f"%(
        jm,dl,D,Bp.shape[0],Bn.shape[0],evF,evP,evM),flush=True)
    print("      dim+-dim-=%d  (floor(jm/2)+1)^4=%d  match=%s    [%.0fs]"%(
        Bp.shape[0]-Bn.shape[0], (jm//2+1)**4, Bp.shape[0]-Bn.shape[0]==(jm//2+1)**4, time.time()-t0),flush=True)
print("[DONE %.0fs]"%(time.time()-t0),flush=True)
