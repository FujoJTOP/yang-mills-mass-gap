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
def guard(lim=430):
    if time.time()-t0>lim: print("TIME GUARD"); raise SystemExit(3)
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
    nz=VG.copy(); nz.data[:]=1.0
    ncomp,lab=connected_components(nz,directed=False)
    blockmem=[np.where(lab==c)[0] for c in range(ncomp)]
    jcount=np.zeros((n,jm+1),dtype=np.int8)
    for i,s in enumerate(states):
        for q in s: jcount[i,B[q][0]]+=1
    return VG,lab,blockmem,jcount,ncomp,idx[(0,0,0,0)]
for jm in (3,4):
    VG,lab,blockmem,jcount,ncomp,vacix=build(jm)
    vb=lab[vacix]
    lmaxV=np.array([np.linalg.eigvalsh(0.5*(VG[m,:][:,m].toarray()+VG[m,:][:,m].toarray().T))[-1] for m in blockmem])
    guard()
    so=np.argsort(lmaxV)[::-1]
    print()
    print("=== jm=%d dimG=%d ncomp=%d  max lambda_max(V_block)=%.10f [%.0fs] ==="%(
        jm,VG.shape[0],ncomp,lmaxV.max(),time.time()-t0),flush=True)
    print("  top-6 blocks by lambda_max(V):")
    shown=0
    for c in so:
        mem=blockmem[c]
        jc=sorted(set(tuple(sorted(jcount[m].tolist())) for m in mem))
        print("    block %-6d size=%-3d lmaxV=%.10f  j-multisets: %s"%(c,len(mem),lmaxV[c],jc[:2]))
        shown+=1
        if shown>=6: break
    print("  vacuum block %d lmaxV=%.10f  rank=%d"%(vb,lmaxV[vb],int(np.where(so==vb)[0][0])))
    cands=list(so[:40]).copy()
    if vb not in cands: cands.append(vb)
    print("%-7s %-16s %-16s %-8s %-14s"%("beta","t1","t1_block","size","t1/t2"))
    for beta in (2.0,5.0,6.0,6.5,7.0,8.0,10.0,15.0,20.0,30.0,50.0):
        guard()
        td=np.array([ive(j+1,beta)/ive(1,beta) for j in range(jm+1)])
        Kg=np.exp(jcount@np.log(td))
        tops={}
        for c in cands:
            mem=blockmem[c]; Vb=VG[mem,:][:,mem].toarray(); Mb=expm(0.5*beta*Vb)
            Tb=Mb@np.diag(Kg[mem])@Mb
            tops[c]=np.linalg.eigvalsh(0.5*(Tb+Tb.T))[-1]
        o=sorted(tops.items(),key=lambda kv:-kv[1])
        t1,t2=o[0][1],o[1][1]
        print("%-7.1f %-16.8e %-16d %-8d %-14.6e%s"%(beta,t1,o[0][0],len(blockmem[o[0][0]]),t1/t2,
              "  <-- VACUUM" if o[0][0]==vb else ""))
