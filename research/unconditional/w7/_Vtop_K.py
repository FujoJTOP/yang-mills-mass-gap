import numpy as np, functools, scipy.sparse as sp, time
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
from scipy.special import iv
@functools.lru_cache(maxsize=None)
def d3(j1,m1,j2,m2,j3,m3):
    return float(sN(wigner_3j(Rational(j1,2),Rational(j2,2),Rational(j3,2),Rational(m1,2),Rational(m2,2),Rational(m3,2)),20))
print("EST PEAK: 1.6 GB")
t0=time.time()
jm=6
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
orbit_key={}; orbit_of=np.zeros(n,dtype=np.int64); osize=[]
for i,s in enumerate(states):
    k=tuple(sorted(s)); oi=orbit_key.get(k)
    if oi is None: oi=len(orbit_key); orbit_key[k]=oi; osize.append(0)
    orbit_of[i]=oi; osize[oi]+=1
nO=len(orbit_key)
rows=[];cols=[];vals=[]
for bi,b in enumerate(states):
    sub=b[0]*dl+b[1]
    for ptr in range(P2.indptr[sub],P2.indptr[sub+1]):
        sa=P2.indices[ptr]; val=P2.data[ptr]
        ai=idx.get((sa//dl,sa%dl,b[2],b[3]))
        if ai is not None:
            rows.append(orbit_of[ai]); cols.append(orbit_of[bi]); vals.append(val)
osz=np.array(osize,dtype=float); Dinv=sp.diags(1.0/np.sqrt(osz))
M=(6.0*(Dinv@sp.coo_matrix((vals,(rows,cols)),shape=(nO,nO)).tocsr()@Dinv)).tocsr()
M=(0.5*(M+M.T)).tocsr()
print("[jm=%d #orbits=%d M nnz=%d  %.0fs]"%(jm,nO,M.nnz,time.time()-t0),flush=True)
ev,V=eigsh(M,k=6,which="LA",tol=1e-12)
o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
print("[V-set spectrum top6] ",np.round(ev,10),flush=True)
print("  gaps:",np.round(np.diff(ev),8),flush=True)
# K in the orbit basis (project convention: t_j = I_{j+1}/I_1, j integer)
print()
print("=== is K (nearly) SCALAR on V's top eigenspace? ===")
print("%-8s %-14s %-14s %-14s %-14s"%("beta_t","<e0|K|e0>","<e1|K|e1>","<e0|K|e1>","ratio e1/e0"))
for bt in (1.0,2.0,5.0,20.0,100.0):
    td=np.array([iv(j+1,bt)/iv(1,bt) for j in range(jm+1)])
    Kg=np.ones(nO)
    # compute product of td over links for each orbit representative
    kg2=np.zeros(nO)
    filled=np.zeros(nO,dtype=bool)
    for i,s in enumerate(states):
        o_=orbit_of[i]
        if not filled[o_]:
            filled[o_]=True
            kg2[o_]=td[B[s[0]][0]]*td[B[s[1]][0]]*td[B[s[2]][0]]*td[B[s[3]][0]]
    e0=V[:,0]; e1=V[:,1]
    a0=float(e0@(kg2*e0)); a1=float(e1@(kg2*e1)); a01=float(e0@(kg2*e1))
    print("%-8.1f %-14.10f %-14.10f %-14.10f %-14.10f"%(bt,a0,a1,a01,a1/a0))
print()
print("[DONE %.0fs]"%(time.time()-t0),flush=True)

