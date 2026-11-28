import numpy as np, functools, scipy.sparse as sp, time
from scipy.linalg import expm
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 0.5 GB")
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
beta=0.5
Mf=expm(0.5*beta*VG.toarray())
from scipy.special import ive
td=np.array([ive(j+1,beta)/ive(1,beta) for j in range(jm+1)])
js=np.array([td[b[0]] for b in B])
KG=np.array([js[s[0]]*js[s[1]]*js[s[2]]*js[s[3]] for s in states])
T=Mf@(KG[:,None]*Mf); T=0.5*(T+T.T)
ev=np.sort(np.linalg.eigvalsh(T))[::-1]
print("=== jm=%d  n=%d  beta=%.2f ==="%(jm,n,beta))
print("  t1=%.10f t2=%.10f gap=%.4e rel=%.4e"%(ev[0],ev[1],ev[0]-ev[1],(ev[0]-ev[1])/ev[0]))
print("  T: min entry=%.6e  max=%.6e  #(neg)=%d/%d"%(T.min(),T.max(),(T<0).sum(),T.size))
c=-T.min()+1e-3
A=T+c*np.eye(n)
print("  shift c=%.6e => A=T+cI entrywise nonneg? %s  (A<0).sum=%d"%(c,bool((A>=0).all()),(A<0).sum()))
print("  A strictly positive (all>0)? %s"%(A>0).all())
# irreducibility via connected components of the graph with edges A_ij>0 (symmetric)
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
Adj=csr_matrix((A>0).astype(np.int8))
ncomp,lab=connected_components(Adj,directed=False)
print("  undirected connected components of support graph: %d"%ncomp)
sizes=np.bincount(lab)
print("  component sizes (top5): %s"%np.sort(sizes)[::-1][:5])
# is the top eigenvector supported on one component?
w,V=np.linalg.eigh(T)
v1=V[:,-1]
sup=np.abs(v1)>1e-12
print("  top eigenvector support size=%d ; its component labels=%s"%(sup.sum(),np.unique(lab[sup])))
# check the shift preserves eigenvectors: eigenvalues of A
evA=np.sort(np.linalg.eigvalsh(A))[::-1]
print("  A top2 = %.10f %.10f  (should be t1+c,t2+c)  gapA=%.6e"%(evA[0],evA[1],evA[0]-evA[1]))

