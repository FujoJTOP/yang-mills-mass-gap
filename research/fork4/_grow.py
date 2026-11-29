import numpy as np, io, sys, time
t0=time.time()
def guard():
    if time.time()-t0>210: print("TIME GUARD"); raise SystemExit(3)
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.5 GB")
def geom(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    star=[[h(x,y), h((x-1)%Lx,y), v(x,y), v(x,(y-1)%Ly)] for x in range(Lx) for y in range(Ly)]
    return NL,plaq,star,n2
def run(Lx,Ly,beta):
    NL,plaq,star,n2=geom(Lx,Ly); N=1<<NL
    gens=[sum(1<<l for l in star[s]) for s in range(n2-1)]
    lab=np.full(N,-1,dtype=np.int64)
    norb=0
    for s in range(N):
        if lab[s]>=0: continue
        stack=[s]; lab[s]=norb
        while stack:
            u=stack.pop()
            for g in gens:
                w=u^g
                if lab[w]<0: lab[w]=norb; stack.append(w)
        norb+=1
    guard()
    Sig=np.zeros(N,dtype=np.int16)
    for pl in plaq:
        par=((np.arange(N)>>pl[0])&1)^((np.arange(N)>>pl[1])&1)^((np.arange(N)>>pl[2])&1)^((np.arange(N)>>pl[3])&1)
        Sig+= (1-2*par).astype(np.int16)
    w=np.exp(beta*Sig.astype(float)); w/=w.sum()
    wo=np.bincount(lab,weights=w,minlength=norb)
    A=np.zeros((norb,norb))
    for l in range(NL):
        b=lab[np.arange(N)^(1<<l)]
        m=lab!=b
        np.add.at(A,(lab[m],b[m]),w[m])
    E=2*A
    isq=np.where(wo>0,1.0/np.sqrt(np.maximum(wo,1e-300)),0.0)
    B=(isq[:,None]*E)*isq[None,:]; B=0.5*(B+B.T)
    ev=np.linalg.eigvalsh(B)
    nz=ev[ev>1e-9*max(ev.max(),1e-300)]
    return NL,norb,(1.0/nz[0] if len(nz) else float('nan'))
print("="*78); print("R206 (round 109): C_P on larger tori -> growth law"); print("="*78)
print()
print("  %-8s %-5s %-6s %-8s %-16s"%("(Lx,Ly)","NL","#orb","beta","C_P"))
res={}
for (Lx,Ly) in [(2,2),(2,3),(2,4)]:
    res[(Lx,Ly)]=[]
    for beta in (0.0,0.2,0.4,0.8814,1.5,3.0):
        guard()
        NL,norb,CP=run(Lx,Ly,beta)
        res[(Lx,Ly)].append((beta,CP))
        print("  %-8s %-5d %-6d %-8.4f %-16.10f"%(str((Lx,Ly)),NL,norb,beta,CP))
    print()
print("  C_P vs NL (at beta=0 and beta=3):")
for beta_idx,beta in enumerate((0.0,3.0)):
    print("   beta=%.1f"%beta)
    for (Lx,Ly) in [(2,2),(2,3),(2,4)]:
        b,cp=res[(Lx,Ly)][0 if beta==0.0 else 5]
        NL=Lx*Ly*2
        print("     (%d,%d) NL=%2d  C_P=%.10f   C_P*NL=%.6f"%(Lx,Ly,NL,cp,cp*NL))
print()
print("  elapsed %.1fs"%(time.time()-t0))
