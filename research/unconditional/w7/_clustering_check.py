import numpy as np, functools, scipy.sparse as sp, time, itertools
from scipy.sparse.linalg import eigsh, expm_multiply, LinearOperator
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 0.8 GB")
t0=time.time(); jm=5; bs=2.0; bt=2.0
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
P2=(0.5*acc).tocsr(); P2=(0.5*(P2+P2.T)).tocsr(); P2.sort_indices()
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
n=len(states)
orbit_key={}; orbit_of=np.zeros(n,dtype=np.int64); osize=[]
for i,s in enumerate(states):
    k=tuple(sorted(s)); oi=orbit_key.get(k)
    if oi is None: oi=len(orbit_key); orbit_key[k]=oi; osize.append(0)
    orbit_of[i]=oi; osize[oi]+=1
nO=len(orbit_key)
print("[jm=%d dimG=%d #orbits=%d %.0fs]"%(jm,n,nO,time.time()-t0),flush=True)
# M = 6 * P_(01) restricted to trivial rep (normalized)
acc2={}
for bi,b in enumerate(states):
    sub=b[0]*dl+b[1]
    for ptr in range(P2.indptr[sub],P2.indptr[sub+1]):
        sa=P2.indices[ptr]; val=P2.data[ptr]
        new=(sa//dl,sa%dl,b[2],b[3])
        ai=None
        # need index of new in states: use orbit? no, need full index
        # build dict once
        pass
# build full index dict
idx={s:i for i,s in enumerate(states)}
rows=[];cols=[];vals=[]
for bi,b in enumerate(states):
    sub=b[0]*dl+b[1]
    for ptr in range(P2.indptr[sub],P2.indptr[sub+1]):
        sa=P2.indices[ptr]; val=P2.data[ptr]
        ai=idx.get((sa//dl,sa%dl,b[2],b[3]))
        if ai is not None:
            rows.append(orbit_of[ai]); cols.append(orbit_of[bi]); vals.append(val)
print("[acc done %.0fs]"%(time.time()-t0),flush=True)
Mr=sp.coo_matrix((vals,(rows,cols)),shape=(nO,nO)).tocsr()
osz=np.array(osize,dtype=float)
Dinv=sp.diags(1.0/np.sqrt(osz))
M=(6.0*(Dinv@Mr@Dinv)).tocsr(); M=(0.5*(M+M.T)).tocsr()
print("[M nnz=%d %.0fs]"%(M.nnz,time.time()-t0),flush=True)
# K diagonal on orbits
from scipy.special import ive
td=np.array([ive(j+1,bt)/ive(1,bt) for j in range(jm+1)])
kg=np.zeros(nO)
for oi in range(nO): pass
seen=np.zeros(nO,dtype=bool)
for i,s in enumerate(states):
    o=orbit_of[i]
    if not seen[o]:
        seen[o]=True
        kg[o]=td[B[s[0]][0]]*td[B[s[1]][0]]*td[B[s[2]][0]]*td[B[s[3]][0]]
KG=sp.diags(kg)
# T = M_f K M_f, M_f = expm(0.5*bs*M)
def Mf(v): return expm_multiply(0.5*bs*M, v)
def T(v): return Mf(KG@(Mf(v)))
LO=LinearOperator((nO,nO),matvec=T,dtype=np.float64)
print("[running eigsh top-12 of T ...]",flush=True)
ev,V=eigsh(LO,k=12,which="LA",tol=1e-10,ncv=60,maxiter=3000)
o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
print("[eigsh %.0fs]"%(time.time()-t0),flush=True)
print("  top eigenvalues of T: ",np.round(ev[:6],10))
t1=ev[0]; t2=ev[1]
m=np.log(t1/t2)
print("  t1=%.10f t2=%.10f  m=ln(t1/t2)=%.10f"%(t1,t2,m))
# observable O = M (= V restricted to trivial rep), ||O|| = top eigenvalue of M
print()
print("=== correlation G_c(x) = <1|O T^x O|1>/t1^x - <1|O|1>^2  with O = V ===")
psi=V[:,0]               # |1>
Opsi=M@psi               # O|1>
a1=float(psi@Opsi)       # <1|O|1>
# need T^x applied to (O|1>) -> do iteratively
cur=Opsi.copy()
print("%-4s %-20s %-20s %-16s %-16s"%("x","G_c(x)","bound ||O||^2*(t2/t1)^x","G_c/prev","ratio"))
nrmO=float(np.linalg.norm(Opsi))  # <= ||O||
# ||O|| = top eigenvalue of M
evM=np.sort(eigsh(M,k=1,which="LA",return_eigenvectors=False))[::-1][0]
C=evM**2
print("  ||O||=%.8f  C=||O||^2=%.8f"%(evM,C))
prev=None
for x in range(1,13):
    cur=T(cur)
    g=float(Opsi@cur)/(t1**x)-a1**2
    b=C*(t2/t1)**x
    rr = (g/prev) if prev is not None and abs(prev)>1e-300 else float('nan')
    print("%-4d %-20.6e %-20.6e %-16.6f %-16s"%(x,g,b,rr,"OK" if abs(g)<=b*1.0000001+1e-9 else "VIOLATED"))
    prev=g
print("[DONE %.0fs]"%(time.time()-t0),flush=True)

