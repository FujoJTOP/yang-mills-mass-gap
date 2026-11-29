import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.5 GB")
def geom(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    return NL,plaq
def CP_full(Lx,Ly,beta):
    NL,plaq=geom(Lx,Ly); N=1<<NL
    idx=np.arange(N)
    Sig=np.zeros(N,dtype=np.int16)
    for pl in plaq:
        par=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*par).astype(np.int16)
    w=np.exp(beta*Sig.astype(float)); w/=w.sum()
    A=np.zeros((N,N))
    np.fill_diagonal(A,w*NL)
    for l in range(NL):
        A[idx, idx^(1<<l)] -= w
    A=0.5*(A+A.T)
    isq=1.0/np.sqrt(w)
    B=(isq[:,None]*A)*isq[None,:]; B=0.5*(B+B.T)
    ev=np.linalg.eigvalsh(B)
    nz=ev[ev>1e-10*ev.max()]
    return NL, 1.0/nz[0]
print("="*78)
print("R208 (round 111): NUMERICAL CHECK of the martingale bound C_P <= 1/4 (full space)")
print("="*78)
print()
print("  %-8s %-5s %-8s %-16s %-10s"%("(Lx,Ly)","NL","beta","C_P","<=1/4?"))
ok=True
for (Lx,Ly) in [(2,2),(2,3),(2,4)]:
    for beta in (0.0,0.2,0.4,0.8814,1.5,3.0):
        NL,cp=CP_full(Lx,Ly,beta)
        flag="YES" if cp<=0.25+1e-9 else "NO"
        if cp>0.25+1e-9: ok=False
        print("  %-8s %-5d %-8.4f %-16.10f %-10s"%(str((Lx,Ly)),NL,beta,cp,flag))
    print()
print("  VERDICT: martingale bound C_P <= 1/4 holds for all tested points:", ok)
print()
print("  elapsed %.1fs"%(time.time()-t0))
