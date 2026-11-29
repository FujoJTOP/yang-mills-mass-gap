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
def gap(Lx,Ly,bs,bt):
    NL,plaq=geom(Lx,Ly); N=1<<NL
    idx=np.arange(N)
    Sig=np.zeros(N)
    for pl in plaq:
        par=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*par)
    Mf=np.exp(bs*Sig)
    def wht(x):
        y=x.copy(); m=1
        while m<N:
            for i in range(0,N,m*2):
                a=y[i:i+m].copy(); b=y[i+m:i+2*m].copy()
                y[i:i+m]=a+b; y[i+m:i+2*m]=a-b
            m*=2
        return y
    pw=np.array([bin(s).count("1") for s in range(N)],dtype=float)
    mu=(np.exp(bt)+1.0)**(NL-pw)*((np.exp(bt)-1.0)**pw)
    def mv(f):
        h=wht(Mf*f); h=h*mu; h=wht(h)/N
        return Mf*h
    A=LinearOperator((N,N),matvec=mv,dtype=float)
    guard()
    ev=eigsh(A,k=2,which='LA',tol=1e-10,maxiter=500,return_eigenvectors=False)
    ev=np.sort(ev)
    return NL, ev[1], ev[0], -np.log(ev[0]/ev[1])
print("="*78)
print("R225 (round 8): does beta_s change the exponential rate of m(beta_s,beta_t)?")
print("="*78)
print()
print("  %-8s %-6s %-6s %-16s %-16s %-14s"%("(Lx,Ly)","beta_s","beta_t","lambda_1","lambda_2","m"))
res={}
for (Lx,Ly) in [(2,3)]:
    for bs in (0.0,0.2,0.5,1.0,2.0):
        res[bs]=[]
        for bt in (2.0,3.0,4.0,5.0,6.0):
            NL,l1,l2,m=gap(Lx,Ly,bs,bt)
            res[bs].append((bt,m))
            print("  %-8s %-6.1f %-6.1f %-16.6e %-16.6e %-14.8e"%(str((Lx,Ly)),bs,bt,l1,l2,m))
        print()
print("  exponential rate of m vs beta_t (linear fit of ln m):")
for bs in res:
    bt=np.array([r[0] for r in res[bs]]); lm=np.log(np.array([r[1] for r in res[bs]]))
    A=np.vstack([np.ones_like(bt),bt]).T
    coef,_,_,_=np.linalg.lstsq(A,lm,rcond=None)
    print("    beta_s=%-4.1f : slope=%.6f  (m ~ e^{%.4f beta_t})"%(bs,coef[1],coef[1]))
print()
print("  m(0,beta_t) exact = -ln tanh(beta_t/2) ; predicted slope = -1")
print("  (I3f) needs slope = -3 pi^2/11 = %.6f"%(-3*np.pi**2/11))
print()
print("  elapsed %.1fs"%(time.time()-t0))
