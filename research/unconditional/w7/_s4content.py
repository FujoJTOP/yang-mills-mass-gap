import numpy as np, functools, scipy.sparse as sp, time, itertools
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 0.5 GB")
t0=time.time()
jm=5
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
print("[dimG=%d states listed %.0fs]"%(n,time.time()-t0),flush=True)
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
print("[VG nnz=%d %.0fs]"%(VG.nnz,time.time()-t0),flush=True)
ev,V=eigsh(VG,k=2,which="LA",tol=1e-9)
o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
print("[eigsh %.0fs] top2 = %s"%(time.time()-t0,np.round(ev,10)),flush=True)
v=V[:,0]
# S4 permutation maps
perms=list(itertools.permutations(range(4)))
def inv(p):
    q=[0]*4
    for i,x in enumerate(p): q[x]=i
    return tuple(q)
maps=[]
for p in perms:
    ip=inv(p)
    m=np.zeros(n,dtype=np.int64)
    for i,s in enumerate(states):
        t=tuple(s[ip[k]] for k in range(4))
        m[i]=idx[t]
    maps.append(m)
print("[perm maps built %.0fs]"%(time.time()-t0),flush=True)
# characters of S4 irreps
def cycletype(p):
    seen=set(); ct=[]
    for i in range(4):
        if i in seen: continue
        c=0; j=i
        while j not in seen: seen.add(j); j=p[j]; c+=1
        ct.append(c)
    return tuple(sorted(ct,reverse=True))
def parity(p):
    ct=cycletype(p); s=1
    for c in ct: s*= (-1)**(c-1)
    return s
chi={
 'triv':  lambda p: 1.0,
 'sign':  lambda p: float(parity(p)),
 'std':   lambda p: float(sum(1 for i in range(4) if p[i]==i)-1),
 'std_s': lambda p: float(parity(p))*(sum(1 for i in range(4) if p[i]==i)-1),
 '2dim':  None,
}
# 2-dim irrep characters for S4 by cycle type:
# e:2, (12):0, (12)(34):2, (123):-1, (1234):0
ct2chi={ (1,1,1,1):2.0, (2,1,1):0.0, (2,2):2.0, (3,1):-1.0, (4,):0.0 }
chi['2dim']=lambda p: ct2chi[cycletype(p)]
dims={'triv':1,'sign':1,'std':3,'std_s':3,'2dim':2}
print()
print("=== S4 irrep content of the TOP eigenvector of V_G (jm=%d) ==="%jm)
tot=0.0
for name in ('triv','sign','std','std_s','2dim'):
    proj=np.zeros(n)
    for p,m in zip(perms,maps):
        c=chi[name](p)
        if c==0.0: continue
        proj += c*v[m]
    proj *= dims[name]/24.0
    w=float(proj@v)         # <v|P|v>
    nrm=float(np.linalg.norm(proj))
    tot+=w
    print("  %-6s dim=%d : <v|P|v>=%.10f  ||Pv||=%.10f"%(name,dims[name],w,nrm))
print("  sum of <v|P|v> = %.10f (should be 1)"%tot)
print("[DONE %.0fs]"%(time.time()-t0),flush=True)
