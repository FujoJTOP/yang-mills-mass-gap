import numpy as np, functools, scipy.sparse as sp
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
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
nz=VG.copy(); nz.data[:]=1.0
ncomp,lab=connected_components(nz,directed=False)
sizes=np.bincount(lab)
print("=== jm=%d n=%d  components=%d  size distribution: %s ==="%(
  jm,n,ncomp,dict(zip(*np.unique(sizes,return_counts=True)))))
# candidate invariants
def feats(s):
    js=[B[i][0] for i in s]; ms=[B[i][1] for i in s]; ns=[B[i][2] for i in s]
    return dict(Jsum=sum(js), Jpar=sum(js)%2, Jmulti=tuple(sorted(js)),
                Npar=sum(abs(x) for x in ns)%2, Mpar=sum(abs(x) for x in ms)%2)
from collections import defaultdict
print()
print("=== do components respect candidates? (check for each candidate: is it constant on a component?) ===")
for name,fn in [("Jsum",lambda s:sum(B[i][0] for i in s)),
                ("Jpar",lambda s:sum(B[i][0] for i in s)%2),
                ("Jmulti",lambda s:tuple(sorted(B[i][0] for i in s))),
                ("sum|n|",lambda s:sum(abs(B[i][2]) for i in s)),
                ("sum|m|",lambda s:sum(abs(B[i][1]) for i in s)),
                ("sum(m^2+n^2)",lambda s:sum(B[i][1]**2+B[i][2]**2 for i in s)),
                ("prod(j+1)",lambda s:np.prod([B[i][0]+1 for i in s]))]:
    ok=True
    d=defaultdict(set)
    for i,s in enumerate(states): d[lab[i]].add(fn(s))
    bad=sum(1 for k,v in d.items() if len(v)>1)
    print("  %-14s : constant-per-component? %s   (#components violating=%d/%d)"%(name, bad==0, bad, ncomp))
print()
print("=== first few components (size>1) with state details ===")
cnt=0
for c in range(ncomp):
    mem=np.where(lab==c)[0]
    if len(mem)<=1: continue
    print("  component %d  size=%d"%(c,len(mem)))
    for i in mem[:6]:
        s=states[i]
        print("     ", [B[x] for x in s])
    cnt+=1
    if cnt>=8: break
print()
print("=== singleton components: how many and what do they look like? ===")
sing=np.sum(sizes==1)
print("  #singletons=%d / %d components"%(sing,ncomp))
for c in range(ncomp):
    if sizes[c]==1:
        mem=np.where(lab==c)[0]
        print("  singleton example:",[B[x] for x in states[mem[0]]]); break
