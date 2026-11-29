import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.5 GB")
def setup(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            tp.append(( x*Ly+y, ((x+1)%Lx)*Ly+y, h(x,y) ))
            tp.append(( x*Ly+y, x*Ly+((y+1)%Ly), v(x,y) ))
    return NL,plaq,tp,n2
def gap(Lx,Ly,beta):
    NL,plaq,tp,n2=setup(Lx,Ly); N=1<<NL
    idx=np.arange(N)
    Sig=np.zeros(N)
    for pl in plaq:
        p=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*p)
    Mf=np.exp(-beta/2*(len(plaq)-Sig))
    S=np.array([np.where(((idx>>l)&1)==0,1.0,-1.0) for l in range(NL)])
    board=[[] for _ in range(NL)]
    for k,(s1,s2,l) in enumerate(tp): board[l].append(k)
    F=np.zeros(N); const=np.exp(-beta*len(tp))
    for u0 in range(1<<n2):
        c=np.array([ 1.0 if (((u0>>s1)&1)==((u0>>s2)&1)) else -1.0 for (s1,s2,l) in tp])
        d=np.zeros(NL)
        for l in range(NL): d[l]=c[board[l]].sum() if board[l] else 0.0
        F+=const*np.exp(beta*(d@S))
    K=F[idx[:,None]^idx[None,:]]
    T=(Mf[:,None]*K)*Mf[None,:]; T=0.5*(T+T.T)
    ev=np.linalg.eigvalsh(T)
    return -np.log(ev[-2]/ev[-1])
print("="*78)
print("FORK5-R4b: Z2 2+1D -- confined phase (beta < beta_c = 0.76) : is the gap V-independent ?")
print("="*78)
print()
print("  %-8s %-6s %-18s"%("(Lx,Ly)","beta","m"))
for beta in (0.2,0.3,0.4,0.5):
    for (Lx,Ly) in [(2,2),(2,3)]:
        m=gap(Lx,Ly,beta)
        print("  %-8s %-6.2f %-18.8e"%(str((Lx,Ly)),beta,m))
    print()
print("  elapsed %.1fs"%(time.time()-t0))
