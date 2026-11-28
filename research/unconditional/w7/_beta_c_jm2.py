import numpy as np, functools, scipy.sparse as sp
from scipy.linalg import expm
from scipy.optimize import brentq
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
blockmem=[np.where(lab==c)[0] for c in range(ncomp)]
# vacuum block top as function of beta
memv=blockmem[vb]; Vv=VG[memv,:][:,memv].toarray()
n1v=np.array([sum(1 for i in states[m] if B[i][0]==1) for m in memv])
n2v=np.array([sum(1 for i in states[m] if B[i][0]==2) for m in memv])
def t1_vac(beta):
    t1_=ive(2,beta)/ive(1,beta); t2_=ive(3,beta)/ive(1,beta)
    Kg=np.exp(n1v*np.log(t1_)+n2v*np.log(t2_))
    Mb=expm(0.5*beta*Vv); Tb=Mb@np.diag(Kg)@Mb
    return np.linalg.eigvalsh(0.5*(Tb+Tb.T))[-1]
# singleton 374/400: V=3.3333, all j=1 -> K=t1^4
# find those blocks
cand=[]
for c in range(ncomp):
    mem=blockmem[c]
    if len(mem)==1:
        i=mem[0]
        Vii=VG[i,i]
        n1s=sum(1 for q in states[i] if B[q][0]==1)
        n2s=sum(1 for q in states[i] if B[q][0]==2)
        if n1s==4 and n2s==0:
            cand.append((c,Vii))
print("=== singleton blocks with all four links j=1 ===")
print("   count=%d ; V_ii values: %s"%(len(cand),sorted(set(round(v,10) for _,v in cand))))
def t_sing(beta,Vii): return np.exp(beta*Vii)*(ive(2,beta)/ive(1,beta))**4
print()
print("=== crossing where t1_vac(beta) = t_sing(beta) ===")
Vii=max(v for _,v in cand)
print("   max V_ii = %.12f"%Vii)
f=lambda b: np.log(t1_vac(b))-np.log(t_sing(b,Vii))
for b in (4.0,5.0,5.5,6.0):
    print("   beta=%.2f : ln(t1_vac)=%.8f  ln(t_sing)=%.8f  diff=%+.8e"%(b,np.log(t1_vac(b)),np.log(t_sing(b,Vii)),f(b)))
try:
    bc=brentq(f,4.0,6.5,xtol=1e-14)
    print()
    print("   *** beta_c = %.12f ***"%bc)
    print("   m(beta) at beta_c: 0 ;  for beta<beta_c m>0 ; for beta>beta_c the top is a singleton => m=0 (degenerate)")
except Exception as e:
    print("   brentq failed:",e)
print()
print("=== m(beta) for jm=2 ===")
for b in (0.5,1.0,2.0,3.0,4.0,5.0,5.5,6.0,7.0):
    tv=t1_vac(b); ts=t_sing(b,Vii)
    t1max=max(tv,ts); t2=ts if tv>=ts else tv
    print("   beta=%-5.2f : t1_vac=%.6e t_sing=%.6e  => ma=ln(t1/t2)=%.6e"%(b,tv,ts,np.log(t1max/t2)))
