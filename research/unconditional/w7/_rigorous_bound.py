import numpy as np, functools, scipy.sparse as sp
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
from scipy.sparse.csgraph import connected_components
from scipy.special import ive
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 0.6 GB")
jm=2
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
vac=idx[(0,0,0,0)]; vb=lab[vac]
# precompute per-block lambda_max(V) and the K-monomial per state (j-multiset)
lmaxV=np.zeros(ncomp)
blockmem=[np.where(lab==c)[0] for c in range(ncomp)]
for c in range(ncomp):
    mem=blockmem[c]
    Vb=VG[mem,:][:,mem].toarray()
    lmaxV[c]=np.linalg.eigvalsh(0.5*(Vb+Vb.T))[-1]
# K = prod over links t_{j} ; t_j = I_{j+1}/I_1 ; for jm=2: K = t1^n1 t2^n2, n1+n2=4 (j=0 gives t0=1)
n1=np.array([sum(1 for i in s if B[i][0]==1) for s in states])
n2=np.array([sum(1 for i in s if B[i][0]==2) for s in states])
print("jm=%d n=%d ncomp=%d vacuum-block=%d"%(jm,n,ncomp,vb))
print()
print("=== RIGOROUS BOUND CHECK: t1 >= exp(3*beta) (Rayleigh with vacuum); need")
print("    for all blocks B != vacuum-block: exp(beta*lmaxV[B]) * max_{s in B} K_s  <  exp(3*beta)")
print("    i.e.  lmaxV[B] + (1/beta)*ln(maxK_B) < 3")
print()
for beta in (0.1,0.5,1.0,1.5,2.0,2.5,3.0,4.0,6.0,10.0):
    t1=ive(2,beta)/ive(1,beta); t2=ive(3,beta)/ive(1,beta)
    lnK = n1*np.log(t1) + n2*np.log(t2)          # ln K per state
    worst=-1e9; wc=None
    for c in range(ncomp):
        if c==vb: continue
        mem=blockmem[c]
        mx=lnK[mem].max()
        val=lmaxV[c] + mx/beta
        if val>worst: worst=val; wc=c
    print("  beta=%-5.1f t1=%8.6f t2=%8.6f | worst = %.8f  (block %d, size %d, lmaxV=%.6f) | <3 : %s"%(
        beta,t1,t2,worst,wc,len(blockmem[wc]),lmaxV[wc], worst<3.0))
print()
print("=== also: actual t1 (vacuum block top) and t2 (best other block) for reference ===")
from scipy.linalg import expm
for beta in (0.5,1.0,2.0,2.5,3.0):
    t1=ive(2,beta)/ive(1,beta); t2=ive(3,beta)/ive(1,beta)
    lnK = n1*np.log(t1) + n2*np.log(t2); Kg=np.exp(lnK)
    tops=np.full(ncomp,-np.inf)
    for c in range(ncomp):
        mem=blockmem[c]
        Vb=VG[mem,:][:,mem].toarray(); Mb=expm(0.5*beta*Vb)
        Tb=Mb@np.diag(Kg[mem])@Mb
        tops[c]=np.linalg.eigvalsh(0.5*(Tb+Tb.T))[-1]
    o=np.argsort(tops)[::-1]
    print("  beta=%.1f : t1=%.6e (block %d)  t2=%.6e (block %d)  t1/t2=%.4e  %s"%(
        beta,tops[o[0]],o[0],tops[o[1]],o[1],tops[o[0]]/tops[o[1]],"t1>t2 OK" if tops[o[0]]>tops[o[1]] else "FAIL"))
