import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.0 GB")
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
    # K[g,g'] = exp(bt * #{l : g_l == g'_l}) = exp(bt*(NL - hamming(g,g'))/2)
    # build T = diag(Mf) K diag(Mf)
    # hamming via popcount
    K=np.zeros((N,N))
    for g in range(N):
        ham=np.array([bin(g^gp).count("1") for gp in range(N)])
        K[g,:]=np.exp(bt*(NL-ham)/2.0)
    T=(Mf[:,None]*K)*Mf[None,:]
    T=0.5*(T+T.T)
    ev,U=np.linalg.eigh(T)
    phi=U[:,-1]
    if phi.sum()<0: phi=-phi
    psi=phi/Mf
    return NL, ev[-1], ev[-2], psi.max()/psi.min(), psi.min(), psi.max()
print("="*78)
print("R219 (round 4): oscillation of psi = phi_1/M_f  on the Z2 toy")
print("="*78)
print()
print("  %-8s %-5s %-7s %-7s %-14s %-14s %-14s"%("(Lx,Ly)","NL","beta_s","beta_t","lam1","lam2","osc(psi)"))
for (Lx,Ly) in [(2,2),(2,3)]:
    for bs in (0.2,0.5,1.0):
        for bt in (0.5,1.0,2.0):
            NL,l1,l2,osc,pmn,pmx=run(Lx,Ly,bs,bt)
            print("  %-8s %-5d %-7.2f %-7.2f %-14.8f %-14.8f %-14.6e"%(str((Lx,Ly)),NL,bs,bt,l1,l2,osc))
    print()
print("  elapsed %.1fs"%(time.time()-t0))
