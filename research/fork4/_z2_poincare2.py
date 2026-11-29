import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.5 GB")
print("="*78)
print("R204b (round 106): exact Poincare constant of Z2 gauge theory -- FIXED symmetrisation")
print("="*78)
def build(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    return NL,plaq
def poincare(Lx,Ly,beta):
    NL,plaq=build(Lx,Ly); N=1<<NL
    Sig=np.zeros(N)
    for s in range(N):
        tot=0
        for pl in plaq:
            par=(s>>pl[0]&1)^(s>>pl[1]&1)^(s>>pl[2]&1)^(s>>pl[3]&1)
            tot+=1-2*par
        Sig[s]=tot
    w=np.exp(beta*Sig); w/=w.sum()
    # M[s,t] = # of links l with t = flip_l(s)
    M=np.zeros((N,N))
    for s in range(N):
        for l in range(NL): M[s,s^(1<<l)]+=1.0
    sq=np.sqrt(w)
    # correct symmetric form on L^2(pi):  Ms = D^{1/2} M D^{-1/2}
    Ms=(sq[:,None]*M)/sq[None,:]
    ev=np.sort(np.linalg.eigvalsh(Ms))
    # top should be NL ; take the largest below NL by a margin
    top=ev[-1]
    below=ev[np.abs(ev-(NL))>1e-6]
    nu2=below[-1]
    CP=1.0/(2.0*(NL-nu2))
    return NL,top,nu2,CP
print("  beta=0 check: product measure -> C_P must be 1/4")
for (Lx,Ly) in [(2,2),(2,3)]:
    NL,top,nu2,CP=poincare(Lx,Ly,0.0)
    print("    (%d,%d): NL=%d top=%.10f nu2=%.10f C_P=%.10f"%(Lx,Ly,NL,top,nu2,CP))
print()
print("  %-8s %-5s %-8s %-16s %-14s"%("(Lx,Ly)","NL","beta","nu2","C_P"))
res={}
for (Lx,Ly) in [(2,2),(2,3)]:
    res[(Lx,Ly)]=[]
    for beta in (0.0,0.2,0.4,0.6,0.8814,1.2,2.0,3.0):
        NL,top,nu2,CP=poincare(Lx,Ly,beta)
        res[(Lx,Ly)].append((beta,CP))
        print("  %-8s %-5d %-8.4f %-16.10f %-14.10f"%(str((Lx,Ly)),NL,beta,nu2,CP))
    print()
print("  ratio C_P(2,3)/C_P(2,2) by beta:")
for (b1,c1),(b2,c2) in zip(res[(2,2)],res[(2,3)]):
    print("    beta=%-8.4f  C_P22=%.8f  C_P23=%.8f  ratio=%.6f"%(b1,c1,c2,c2/c1))
print()
print("  elapsed %.1fs"%(time.time()-t0))
