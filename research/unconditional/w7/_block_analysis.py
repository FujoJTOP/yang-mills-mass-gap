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
Dg=np.diag(VG.toarray())
nz=VG.copy(); nz.data[:]=1.0
ncomp,lab=connected_components(nz,directed=False)
sizes=np.bincount(lab)
# find vacuum block
vac=idx[(0,0,0,0)]
vacblock=lab[vac]
print("jm=%d n=%d ncomp=%d  vacuum block=%d size=%d"%(jm,n,ncomp,vacblock,sizes[vacblock]))
for beta in (0.5,2.0):
    td=np.array([ive(j+1,beta)/ive(1,beta) for j in range(jm+1)])
    kg=np.array([td[B[s[0]][0]]*td[B[s[1]][0]]*td[B[s[2]][0]]*td[B[s[3]][0]] for s in states])
    tops=np.full(ncomp,-np.inf); tops_by_size={}
    for c in range(ncomp):
        mem=np.where(lab==c)[0]
        Vb=VG[mem,:][:,mem].toarray(); Kb=np.diag(kg[mem]); Mb=expm(0.5*beta*Vb)
        Tb=Mb@Kb@Mb; ev=np.linalg.eigvalsh(0.5*(Tb+Tb.T))
        tops[c]=ev[-1]
        tops_by_size.setdefault(len(mem),[]).append(ev[-1])
    order=np.argsort(tops)[::-1]
    print()
    print("=== beta=%.2f ==="%beta)
    print("  top block: c=%d size=%d top=%.10f  (vacuum block=%d)"%(order[0],sizes[order[0]],tops[order[0]],vacblock))
    print("  2nd block: c=%d size=%d top=%.10f"%(order[1],sizes[order[1]],tops[order[1]]))
    print("  vacuum block top=%.10f  rank=%d"%(tops[vacblock], int(np.where(order==vacblock)[0][0])))
    for sz in sorted(tops_by_size):
        arr=np.array(tops_by_size[sz])
        print("   size %-2d : #blocks=%-4d  max_top=%.6e  argmax_diag=%.4f"%(
            sz,len(arr),arr.max(),Dg[np.where(lab==np.argmax([tops[c] if len(np.where(lab==c)[0])==sz else -1 for c in range(ncomp)]))[0]] if False else 0.0))
    # for singletons: explicit
    sing=np.where(sizes==1)[0]
    singvals=[]
    for c in sing:
        i=np.where(lab==c)[0][0]
        singvals.append(np.exp(beta*Dg[i])*kg[i])
    singvals=np.array(singvals)
    print("   singletons explicit: max=%.6e  (=exp(beta*V_ii)*K_ii)  argmax V=%.6f K=%.6f"%(
        singvals.max(), Dg[np.where(lab==sing[np.argmax(singvals)])[0][0]], kg[np.where(lab==sing[np.argmax(singvals)])[0][0]]))
    print("   t1=%.10f ; t1/max_other=%.6e"%(tops[order[0]], tops[order[0]]/tops[order[1]]))
