import numpy as np, functools, scipy.sparse as sp, time
from scipy.linalg import expm
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
from scipy.sparse.csgraph import connected_components
from scipy.special import ive
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 1.2 GB")
t0=time.time()
def guard(lim=380):
    if time.time()-t0>lim: print("TIME GUARD"); raise SystemExit(3)
for jm in (3,4):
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
    nz=VG.copy(); nz.data[:]=1.0
    ncomp,lab=connected_components(nz,directed=False)
    sizes=np.bincount(lab); vac=idx[(0,0,0,0)]; vb=lab[vac]
    blockmem=[np.where(lab==c)[0] for c in range(ncomp)]
    print()
    print("=== jm=%d dimG=%d ncomp=%d maxblock=%d vacuum-block=%d [%.0fs] ==="%(
        jm,n,ncomp,sizes.max(),vb,time.time()-t0),flush=True)
    jl=np.array([B[s[0]][0] for s in states])  # not enough; compute j-multiset per state
    # K = prod_{links} t_{j_i}; use counts of j per state
    jcount=np.zeros((n,jm+1),dtype=np.int8)
    for i,s in enumerate(states):
        for q in s: jcount[i,B[q][0]]+=1
    print("%-7s %-8s %-14s %-10s %-14s %-10s"%("beta","#tied","t1","t1 block","t2","t2 block"))
    for beta in (1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0,10.0):
        guard()
        td=np.array([ive(j+1,beta)/ive(1,beta) for j in range(jm+1)])
        lnK=jcount@np.log(td); Kg=np.exp(lnK)
        tops=np.full(ncomp,-np.inf)
        for c in range(ncomp):
            mem=blockmem[c]
            Vb=VG[mem,:][:,mem].toarray(); Mb=expm(0.5*beta*Vb)
            Tb=Mb@np.diag(Kg[mem])@Mb
            tops[c]=np.linalg.eigvalsh(0.5*(Tb+Tb.T))[-1]
        so=np.sort(tops)[::-1]; o=np.argsort(tops)[::-1]
        ntied=int(np.sum(np.abs(tops-so[0])<1e-9*max(1,so[0])))
        print("%-7.1f %-8d %-14.6e %-10d %-14.6e %-10d"%(beta,ntied,tops[o[0]],o[0],tops[o[1]],o[1]))
    print("[jm=%d done %.0fs]"%(jm,time.time()-t0),flush=True)
