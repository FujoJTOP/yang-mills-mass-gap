import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),
                             Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
t0=time.time()
print("EST PEAK: 0.35 GB  (jm<=8, d<=285, d^2<=81225)")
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
    return B,dl,(0.5*acc).tocsr()
print("=== P2 split by charge conjugation C2 = C (x) C,  C:|j,m,n> -> |j,-m,-n> ===",flush=True)
print("%-4s %-6s %-16s %-16s %-16s"%("jm","d","W_max(all)","W_max(C=+1)","W_max(C=-1)"),flush=True)
for jm in range(1,9):
    B,dl,P2=build(jm)
    ip=[];im=[]
    for i1,(j1,m1,n1) in enumerate(B):
        for i2,(j2,m2,n2) in enumerate(B):
            ii=i1*dl+i2
            # C2 : (m,n)->(-m,-n) on both links ; eigenvalue (+1) iff pair maps to itself
            k1=(j1,-m1,-n1); k2=(j2,-m2,-n2)
            if k1 in [(x[0],x[1],x[2]) for x in B] and k2 in [(x[0],x[1],x[2]) for x in B]:
                pass
            ip.append(ii)  # placeholder; do proper projection below
    # proper: build C2 sparse and project via (1 +/- C2)/2 basis
    Cd=np.zeros((dl,dl))
    idxm={b:i for i,b in enumerate(B)}
    for i,(j,m,n) in enumerate(B):
        key=(j,-m,-n)
        if key in idxm: Cd[idxm[key],i]=1.0
    C=sp.csr_matrix(Cd); C2=sp.kron(C,C,format='csr')
    evAll=float(eigsh(P2,k=1,which="LA",return_eigenvectors=False,tol=1e-11)[0])
    res={}
    for sgn in (+1,-1):
        # basis: (I + sgn*C2)/2 applied to e_i, keep independent
        Bs=[]
        for ii in range(dl*dl):
            v=np.zeros(dl*dl); v[ii]=1.0
            w=0.5*(v+sgn*(C2@v))
            if np.linalg.norm(w)>1e-8: Bs.append(w/np.linalg.norm(w))
        M=np.array(Bs)                     # nvec x D
        # orthonormalize
        Q,_=np.linalg.qr(M.T)
        Q=Q[:, :M.shape[0]]
        sub=Q.T@(P2@Q)
        ev=np.linalg.eigvalsh(0.5*(sub+sub.T))[-1]
        res[sgn]=ev
    print("%-4d %-6d %-16.10f %-16.10f %-16.10f"%(jm,dl,evAll,res[+1],res[-1]),flush=True)
print("[%.0fs]"%(time.time()-t0),flush=True)
