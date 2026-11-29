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
def run(Lx,Ly,bs,bt):
    NL,plaq=geom(Lx,Ly); N=1<<NL
    idx=np.arange(N)
    Sig=np.zeros(N)
    for pl in plaq:
        par=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*par)
    Mf=np.exp(bs*Sig)
    # K's WHT eigenvalues: mu_|S| = (e^bt)^(N-|S|) (e^bt-1)^|S|
    # Walsh-Hadamard transform via fast routine (N = 2^NL)
    def wht(x):
        y=x.copy(); m=1
        while m<N:
            for i in range(0,N,m*2):
                a=y[i:i+m].copy(); b=y[i+m:i+2*m].copy()
                y[i:i+m]=a+b; y[i+m:i+2*m]=a-b
            m*=2
        return y
    pw=np.array([bin(s).count("1") for s in range(N)],dtype=float)
    mu=(np.exp(bt))**(NL-pw)*((np.exp(bt)-1)**pw)
    def mv(f):
        g=Mf*f
        h=wht(g)
        h=h*mu
        h=wht(h)/N
        return Mf*h
    A=LinearOperator((N,N),matvec=mv,dtype=float)
    guard()
    ev,vec=eigsh(A,k=1,which='LA',tol=1e-9,maxiter=400)
    phi=vec[:,0]
    if phi.sum()<0: phi=-phi
    psi=phi/Mf
    return NL, ev[0], psi.max()/psi.min()
print("="*78)
print("R223 (round 7): osc(psi) on (2,4) and (3,3) via matrix-free WHT")
print("="*78)
print()
print("  %-8s %-6s %-6s %-6s %-16s"%("(Lx,Ly)","N","beta_s","beta_t","osc(psi)"))
rows=[]
for (Lx,Ly) in [(2,2),(2,3),(2,4),(3,3)]:
    for bt in (2.0,3.0):
        NL,l1,o=run(Lx,Ly,1.0,bt)
        rows.append((Lx,Ly,NL,bt,o))
        print("  %-8s %-6d %-6.1f %-6.1f %-16.8e"%(str((Lx,Ly)),NL,1.0,bt,o))
    print()
print("  ratio table (beta_t=3):")
prev=None
for (Lx,Ly,NL,bt,o) in rows:
    if bt==3.0:
        r="" if prev is None else "  ratio=%.4f"%(o/prev)
        print("    (%d,%d) N=%2d  osc=%.6f%s"%(Lx,Ly,NL,o,r))
        prev=o
print()
print("  elapsed %.1fs"%(time.time()-t0))
