import numpy as np, functools, scipy.sparse as sp
from scipy.linalg import expm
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
sizes=np.bincount(lab); vac=idx[(0,0,0,0)]; vb=lab[vac]
# for each block: lambda_max(V_block), K_max(B) as function of link-count of j=2
info=[]
for c in range(ncomp):
    mem=np.where(lab==c)[0]
    Vb=VG[mem,:][:,mem].toarray()
    lmaxV=np.linalg.eigvalsh(0.5*(Vb+Vb.T))[-1]
    # K = t_2^{#links with j=2} since j<=2 and t_0=1
    n2=np.array([sum(1 for i in states[m] if B[i][0]==2) for m in mem])
    info.append((c,len(mem),lmaxV,n2.min(),n2.max()))
print("jm=%d n=%d ncomp=%d vacuum-block=%d"%(jm,n,ncomp,vb))
print()
print("=== per-block V-spectrum bound (jm=2) ===")
# group by size
from collections import defaultdict
g=defaultdict(list)
for (c,sz,lmaxV,n2min,n2max) in info: g[sz].append((lmaxV,n2min,n2max))
for sz in sorted(g):
    arr=g[sz]; lmaxes=np.array([a[0] for a in arr])
    print("  size %-2d : #=%-4d  max lambda_max(V_B)=%.10f   n2 (links with j=2) in [%d,%d]"%(
        sz,len(arr),lmaxes.max(),min(a[1] for a in arr),max(a[2] for a in arr)))
    j=np.argmax(lmaxes)
    print("            argmax block: lambda_max(V)=%.10f  n2 in [%d,%d]"%(arr[j][0],arr[j][1],arr[j][2]))
# vacuum block details
mem=np.where(lab==vb)[0]
Vb=VG[mem,:][:,mem].toarray()
evV=np.linalg.eigvalsh(0.5*(Vb+Vb.T))
n2v=np.array([sum(1 for i in states[m] if B[i][0]==2) for m in mem])
print()
print("=== vacuum block (size %d) ==="%len(mem))
print("  lambda_max(V_vac)=%.10f  lambda_min=%.10f"%(evV[-1],evV[0]))
print("  n2 values in block: %s"%(sorted(set(n2v.tolist()))))
print("  V_vac_vac (diagonal at vacuum) = %.10f"%Vb[list(mem).index(vac),list(mem).index(vac)])
print("  full V_vac block:")
np.set_printoptions(precision=6,suppress=True,linewidth=200)
print(Vb)
print()
print("=== CHECK the proposed bound: need lambda_max(V_B) + (1/beta)*ln K_max(B) < 3 for all non-vacuum B ===")
print("   (K_max(B) = t_2^{n2min} since t_2<=1 and t_0=1)")
for beta in (0.5,1.0,2.0,2.5,3.0):
    t2=ive(2,beta)/ive(1,beta); lt2=np.log(t2)
    worst=-1e9; worstc=None
    for (c,sz,lmaxV,n2min,n2max) in info:
        if c==vb: continue
        val=lmaxV + (n2min/beta)*lt2
        if val>worst: worst=val; worstc=(c,sz,lmaxV,n2min)
    print("   beta=%.1f : t2=%.10f ln t2=%.6f | worst bound = %.6f (block c=%d size=%d lmaxV=%.6f n2min=%d) | <3 ? %s"%(
        beta,t2,lt2,worst,worstc[0],worstc[1],worstc[2],worstc[3], worst<3.0))
