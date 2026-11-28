import numpy as np, functools, scipy.sparse as sp, itertools
from scipy.linalg import expm
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 0.8 GB")
def build_G(jm):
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
    return B,states,VG,n
for jm in (1,2):
    B,states,VG,n=build_G(jm)
    print()
    print("=== jm=%d : dimG=%d  VG nnz=%d ==="%(jm,n,VG.nnz))
    d=VG.toarray()
    print("  V_G: min=%.6e max=%.6e  #(neg)=%d/%d"%(d.min(),d.max(),(d<0).sum(),d.size))
    for beta in (0.5,2.0):
        Mf=expm(0.5*beta*d)
        print("  beta=%.1f : M_f=expm(0.5*beta*V_G): min=%.6e max=%.6e  #(neg)=%d/%d"%(
            beta,Mf.min(),Mf.max(),(Mf<0).sum(),Mf.size))
        from scipy.special import ive
        td=np.array([ive(j+1,beta)/ive(1,beta) for j in range(jm+1)])
        js=np.array([td[b[0]] for b in B])
        KG=np.array([js[s[0]]*js[s[1]]*js[s[2]]*js[s[3]] for s in states])
        T=Mf@(KG[:,None]*Mf)
        ev=np.sort(np.linalg.eigvalsh(0.5*(T+T.T)))[::-1]
        print("       T: min=%.6e  #(neg)=%d/%d  t1=%.8f t2=%.8f gap_rel=%.4e"%(
            T.min(),(T<0).sum(),T.size,ev[0],ev[1],(ev[0]-ev[1])/ev[0]))

