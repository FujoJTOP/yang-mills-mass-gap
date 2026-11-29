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
def osc(Lx,Ly,bs,bt):
    NL,plaq=geom(Lx,Ly); N=1<<NL
    idx=np.arange(N)
    Sig=np.zeros(N)
    for pl in plaq:
        par=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*par)
    Mf=np.exp(bs*Sig)
    # K eigenvalues: exp(bt * m) where m = # equal links ; build K in the "Hamming" basis via
    # K[g,g'] = exp(bt*(NL - ham)/2)
    K=np.zeros((N,N))
    for g in range(N):
        ham=np.array([bin(g^gp).count("1") for gp in range(N)])
        K[g,:]=np.exp(bt*(NL-ham)/2.0)
    T=(Mf[:,None]*K)*Mf[None,:]; T=0.5*(T+T.T)
    ev,U=np.linalg.eigh(T); phi=U[:,-1]
    if phi.sum()<0: phi=-phi
    psi=phi/Mf
    return psi.max()/psi.min()
print("="*78)
print("R220 (round 5): scaling of osc(psi)-1 vs beta_s*beta_t")
print("="*78)
print()
print("  %-8s %-6s %-6s %-16s %-14s %-14s"%("(Lx,Ly)","beta_s","beta_t","osc(psi)","osc-1","(osc-1)/(bs*bt)"))
pts=[]
for (Lx,Ly) in [(2,2),(2,3)]:
    for bs in (0.1,0.2,0.5,1.0,2.0):
        for bt in (1.0,2.0,3.0):
            o=osc(Lx,Ly,bs,bt); pts.append(o)
            print("  %-8s %-6.1f %-6.1f %-16.8f %-14.8f %-14.6f"%(str((Lx,Ly)),bs,bt,o,o-1,(o-1)/(bs*bt)))
    print()
pts=np.array(pts)
print("  max osc over all %d points = %.8f"%(len(pts),pts.max()))
print("  min osc = %.8f"%pts.min())
print()
print("  elapsed %.1fs"%(time.time()-t0))
