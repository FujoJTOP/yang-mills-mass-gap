import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
def guard():
    if time.time()-t0>200:
        print("TIME GUARD abort %.0fs"%(time.time()-t0)); raise SystemExit(3)
print("EST PEAK: 0.013 GB (dl<=506, kron sparse)")
def P2of(jm):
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
        term=sp.kron(A,Bm,format='csr')
        acc=term if acc is None else acc+term
    return B,dl,(0.5*acc).tocsr()
print("=== PHYSICAL (gauge-invariant) sector of P2 : complete jm=1..10 ===",flush=True)
print("%-4s %-5s %-7s %-16s %-13s %-13s %-12s"%("jm","d","dimG","W_max(G)","gap12","gap23","rel gap"),flush=True)
out=[]
for jm in range(1,11):
    guard()
    B,dl,P2=P2of(jm)
    idx=[]
    for i1,(j1,m1,n1) in enumerate(B):
        for i2,(j2,m2,n2) in enumerate(B):
            if m1+m2==0 and n1+n2==0: idx.append(i1*dl+i2)
    sub=P2[np.ix_(idx,idx)]
    k=min(3,len(idx))
    ev=np.sort(eigsh(sub,k=k,which="LA",return_eigenvectors=False,tol=1e-12))[::-1]
    g12=ev[0]-ev[1] if k>1 else float('nan')
    g23=ev[1]-ev[2] if k>2 else float('nan')
    out.append((jm,len(idx),ev[0],g12,ev[0]/1.0))
    print("%-4d %-5d %-7d %-16.10f %-13.4e %-13.4e %-12.6e"%(
        jm,dl,len(idx),ev[0],g12,g23,g12/ev[0]),flush=True)
print()
print("=== ratio of successive gaps (Delta jm = 2) ===",flush=True)
g={o[0]:o[3] for o in out if o[3]>1e-12}
for a in sorted(g):
    for b in sorted(g):
        if b==a+2:
            print("  gap(%d)/gap(%d) = %.4f"%(a,b,g[a]/g[b]),flush=True)
print("[%.0fs]"%(time.time()-t0),flush=True)
