import numpy as np, functools, scipy.sparse as sp
from scipy.linalg import expm, eigh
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
sizes=np.bincount(lab)
print("jm=%d n=%d ncomp=%d  size-dist=%s"%(jm,n,ncomp,dict(zip(*np.unique(sizes,return_counts=True)))))
for beta in (0.5, 1.0, 2.0, 2.5):
    td=np.array([ive(j+1,beta)/ive(1,beta) for j in range(jm+1)])
    kg=np.array([td[B[s[0]][0]]*td[B[s[1]][0]]*td[B[s[2]][0]]*td[B[s[3]][0]] for s in states])
    all_ev=[]
    for c in range(ncomp):
        mem=np.where(lab==c)[0]
        Vb=VG[mem,:][:,mem].toarray()
        Kb=np.diag(kg[mem])
        Mb=expm(0.5*beta*Vb)
        Tb=Mb@Kb@Mb
        ev=np.linalg.eigvalsh(0.5*(Tb+Tb.T))
        all_ev.extend(ev.tolist())
    all_ev=np.sort(np.array(all_ev))[::-1]
    # compare with dense full
    Mf=expm(0.5*beta*VG.toarray())
    Tf=Mf@(kg[:,None]*Mf); Tf=0.5*(Tf+Tf.T)
    evf=np.sort(np.linalg.eigvalsh(Tf))[::-1]
    print()
    print("  beta=%.2f : block-diag top2 = %.10f, %.10f"%(beta,all_ev[0],all_ev[1]))
    print("             dense   top2 = %.10f, %.10f"%(evf[0],evf[1]))
    print("             max |block-diag - dense| over top10 = %.3e"%np.abs(all_ev[:10]-evf[:10]).max())
    m=np.log(all_ev[0]/all_ev[1])
    print("             => t2/t1 = %.6e   m = %.10f   t1>t2 ? %s"%(all_ev[1]/all_ev[0],m,all_ev[0]>all_ev[1]))
