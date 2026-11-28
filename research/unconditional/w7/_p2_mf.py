import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh, LinearOperator
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
def guard():
    if time.time()-t0>220:
        print("TIME GUARD abort at %.0fs"%(time.time()-t0)); raise SystemExit(3)
def ops(jm):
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
        return A
    U={(p,q):mult_op(1,p,q) for p in (-1,1) for q in (-1,1)}
    Ui={(r,s):mult_op(1,r,s,conj=True) for r in (-1,1) for s in (-1,1)}
    return B,dl,U,Ui
print("=== P2 in the GAUGE-INVARIANT sector, matrix-free, jm=11,12 ===",flush=True)
for jm in (11,12):
    guard()
    B,dl,U,Ui=ops(jm)
    print("jm=%d dl=%d dl^2=%d  [est peak %.3f GB] [%.0fs]"%(
        jm,dl,dl*dl,dl*dl*8*6/1e9,time.time()-t0),flush=True)
    def matvec(v):
        X=v.reshape(dl,dl)
        Y=np.zeros((dl,dl))
        for p in (-1,1):
         for q in (-1,1):
          for r in (-1,1):
           for s in (-1,1):
            Y+= U[(p,q)] @ X @ Ui[(s,p)].T if False else U[(p,q)] @ X @ (Ui[(r,s)].T)
        return (0.5*Y).ravel()
    # verify: X -> 0.5 sum_{p,q,r,s} A_pq X B_rs^T  must equal P2 action
    # P2|a,b> = 0.5 sum A_pq (x) B_rs  -> matrix form 0.5 A X B^T ... need B=Ui[(r,s)]
    # NOTE: our pair op is sum_{p,q,r,s} A_pq (x) B_qr  with B=U ; the inverse appears in Ui
    # Build correctly: P2 = 0.5 sum_{p,q,r,s} (U_pq)(x)(U_qr)(Uinv_rs)(Uinv_sp)
    # as a 2-link operator on (ket1,ket2): tensor = sum (U_pq Uinv_sp) (x) (U_qr Uinv_rs)
    def matvec2(v):
        X=v.reshape(dl,dl)
        Y=np.zeros((dl,dl))
        for p in (-1,1):
         for q in (-1,1):
          for r in (-1,1):
           for s in (-1,1):
            L=U[(p,q)] @ Ui[(s,p)]
            R=U[(q,r)] @ Ui[(r,s)]
            Y+= L @ X @ R.T
        return (0.5*Y).ravel()
    e0=np.zeros(dl*dl); e0[0]=1.0
    print("   check V|0> : nnz=%d norm=%.6f"%(np.count_nonzero(np.abs(matvec2(e0))>1e-14),np.linalg.norm(matvec2(e0))),flush=True)
    ev=np.sort(eigsh(LinearOperator((dl*dl,dl*dl),matvec=matvec2,dtype=float),
                     k=2,which="LA",tol=1e-9,ncv=6,maxiter=200,
                     return_eigenvectors=False))[::-1]
    print("   jm=%d FULL top2: %.10f %.10f  gap=%.6e  [%.0fs]"%(jm,ev[0],ev[1],ev[0]-ev[1],time.time()-t0),flush=True)
