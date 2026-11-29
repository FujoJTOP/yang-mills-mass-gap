import numpy as np, io, sys, time
from scipy.sparse.linalg import eigsh, LinearOperator
t0=time.time()
def guard():
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.5 GB")
def geom(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    return NL,plaq
def gap(Lx,Ly,q,bs,bt):
    NL,plaq=geom(Lx,Ly); N=q**NL
    pw=q**np.arange(NL)
    idx=np.arange(N)
    digits=np.array([(idx//pw[l])%q for l in range(NL)])   # (NL,N)
    Sig=np.zeros(N)
    for pl in plaq:
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot+=digits[l]
        Sig+=np.cos(2*np.pi*(tot%q)/q)
    Mf=np.exp(bs*Sig)
    kk=np.array([[np.exp(bt*np.cos(2*np.pi*((a-b)%q)/q)) for b in range(q)] for a in range(q)])
    def apply_k(v):
        w=v.reshape([q]*NL)
        for ax in range(NL):
            w=np.moveaxis(np.tensordot(kk,w,axes=([1],[ax])),0,ax)
        return w.reshape(-1)
    def mv(v):
        return Mf*apply_k(Mf*v)
    A=LinearOperator((N,N),matvec=mv,dtype=float)
    guard()
    ev=eigsh(A,k=2,which='LA',tol=1e-10,maxiter=600,return_eigenvectors=False)
    ev=np.sort(ev)
    return -np.log(ev[0]/ev[1])
print("="*78)
print("R233 (round 5): Z4 -- confirm the 2q pattern (predict slope 8)")
print("="*78)
print()
for q in (2,3,4):
    print("  q=%d (%d^8=%d states):"%(q,q**8,q**8))
    print("    %-8s %-8s %-16s"%("beta_s","beta_t","m"))
    ms=[]
    for bs,bt in ((0.4,3.0),(0.4,4.0),(0.4,5.0),(0.4,6.0)):
        m=gap(2,2,q,bs,bt); ms.append((bt,m))
        print("    %-8.2f %-8.1f %-16.8e"%(bs,bt,m))
    bts=np.array([r[0] for r in ms]); mm=np.array([r[1] for r in ms])
    if np.all(mm>0):
        sl=np.polyfit(bts,np.log(mm),1)[0]
        print("    => slope = %.6f   (2q = %d)"%(sl,2*q))
    else:
        print("    => underflow; cannot fit")
    print()
print("  elapsed %.1fs"%(time.time()-t0))
