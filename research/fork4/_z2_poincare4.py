import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.5 GB")
def build(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    return NL,plaq
def CP(Lx,Ly,beta):
    NL,plaq=build(Lx,Ly); N=1<<NL
    Sig=np.zeros(N)
    for s in range(N):
        tot=0
        for pl in plaq:
            par=(s>>pl[0]&1)^(s>>pl[1]&1)^(s>>pl[2]&1)^(s>>pl[3]&1)
            tot+=1-2*par
        Sig[s]=tot
    w=np.exp(beta*Sig); w/=w.sum()
    A=np.diag(w*NL).astype(float)
    for l in range(NL):
        for s in range(N):
            A[s, s^(1<<l)]-=w[s]
    A=0.5*(A+A.T)
    isq=1.0/np.sqrt(w)
    B=(isq[:,None]*A)*isq[None,:]
    B=0.5*(B+B.T)
    ev=np.linalg.eigvalsh(B)
    nz=ev[ev>1e-10*ev.max()]
    return NL,1.0/nz[0],nz[0]
print("="*78); print("R204d (round 106): Poincare constant via  D^{-1/2} A D^{-1/2}"); print("="*78)
print()
print("  beta=0 check (must be 1/4):")
for (Lx,Ly) in [(2,2),(2,3)]:
    NL,cp,lam=CP(Lx,Ly,0.0)
    print("    (%d,%d) NL=%d : lambda1=%.10f  C_P=%.10f"%(Lx,Ly,NL,lam,cp))
print()
print("  %-8s %-5s %-8s %-16s"%("(Lx,Ly)","NL","beta","C_P"))
out={}
for (Lx,Ly) in [(2,2),(2,3)]:
    out[(Lx,Ly)]=[]
    for beta in (0.0,0.2,0.4,0.6,0.8814,1.2,2.0,3.0):
        NL,cp,lam=CP(Lx,Ly,beta)
        out[(Lx,Ly)].append((beta,cp))
        print("  %-8s %-5d %-8.4f %-16.10f"%(str((Lx,Ly)),NL,beta,cp))
    print()
print("  ratio C_P(2,3)/C_P(2,2):")
for (b1,c1),(b2,c2) in zip(out[(2,2)],out[(2,3)]):
    print("    beta=%-8.4f  %.8f -> %.8f   ratio %.6f"%(b1,c1,c2,c2/c1))
print()
print("  elapsed %.1fs"%(time.time()-t0))
