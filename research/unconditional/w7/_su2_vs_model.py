import numpy as np, functools, scipy.sparse as sp, time
from scipy.linalg import expm
from scipy.special import ive
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 0.8 GB")
t0=time.time()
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
Dg=VG.toarray()
Dense=VG.toarray()
print("[built jm=2 dimG=%d %.0fs]"%(n,time.time()-t0))
def I(nu,z): return ive(nu,z)*np.exp(z)
print()
print("=== compare the TWO t_j normalizations at jm=2, and the resulting gap ===")
print("%-8s %-12s %-12s %-16s %-16s"%("beta","t1(model)","t2(model)","ma(model) I_{j+1}","ma(SU2) I_{2j+1}"))
for beta in (1.0,2.0,3.0,5.0,8.0,12.0,20.0):
    out=[]
    for mode in ("model","su2"):
        if mode=="model":
            td=np.array([ive(j+1,beta)/ive(1,beta) for j in range(jm+1)])
        else:
            td=np.array([I(2*j+1,beta)/I(1,beta) for j in range(jm+1)])
        js=np.array([td[b[0]] for b in B])
        KG=np.array([js[s[0]]*js[s[1]]*js[s[2]]*js[s[3]] for s in states])
        Mf=expm(0.5*beta*Dense); T=Mf@(KG[:,None]*Mf); T=0.5*(T+T.T)
        ev=np.sort(np.linalg.eigvalsh(T))[::-1]
        out.append((ev[0],ev[1],np.log(ev[0]/ev[1])))
    print("%-8.1f %-12.6e %-12.6e %-16.10f %-16.10f"%(
        beta,out[0][0],out[0][1],out[0][2],out[1][2]))
print()
print("=== coefficients: t_j^SU2 = I_{2j+1}/I_1  ->  super-exponential decay? ===")
for beta in (2.0,10.0):
    ts=[I(2*j+1,beta)/I(1,beta) for j in range(0,6)]
    print("  beta=%-5.1f  t_j(SU2) j=0..5 = %s"%(beta,np.round(ts,12)))
