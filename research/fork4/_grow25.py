import numpy as np, io, sys, time
t0=time.time()
def guard():
    if time.time()-t0>220: print("TIME GUARD"); raise SystemExit(3)
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.8 GB")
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
    lab=np.full(N,-1,dtype=np.int32); norb=0
    for s in range(N):
        if lab[s]>=0: continue
        st=[s]; lab[s]=norb
        while st:
            u=st.pop()
            for g in gens:
                w=u^g
                if lab[w]<0: lab[w]=norb; st.append(w)
        norb+=1
        if norb%200==0: guard()
    idx=np.arange(N)
    Sig=np.zeros(N,dtype=np.int16)
    for pl in plaq:
        par=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*par).astype(np.int16)
    w=np.exp(beta*Sig.astype(float)); w/=w.sum()
    wo=np.bincount(lab,weights=w,minlength=norb)
    A=np.zeros((norb,norb))
    for l in range(NL):
        b=lab[idx^(1<<l)]; m=lab!=b
        np.add.at(A,(lab[m],b[m]),w[m])
    E=2*A
    isq=np.where(wo>0,1.0/np.sqrt(np.maximum(wo,1e-300)),0.0)
    B=(isq[:,None]*E)*isq[None,:]; B=0.5*(B+B.T)
    ev=np.linalg.eigvalsh(B)
    nz=ev[ev>1e-9*max(ev.max(),1e-300)]
    return NL,norb,(1.0/nz[0] if len(nz) else float('nan'))
print("="*78); print("R206b: (2,5) -- is C_P exponential in L ?"); print("="*78)
print()
print("  %-8s %-5s %-6s %-10s %-16s"%("(Lx,Ly)","NL","#orb","beta","C_P"))
for (Lx,Ly) in [(2,5)]:
    for beta in (0.0,0.4,0.8814,1.5,3.0):
        guard()
        NL,norb,CP=run(Lx,Ly,beta)
        print("  %-8s %-5d %-6d %-10.4f %-16.10f"%(str((Lx,Ly)),NL,norb,beta,CP))
print()
print("  summary of C_P at large beta (Ly = 2,3,4,5 ; Lx=2):")
print("    Ly=2 : 0.125   (NL=8)")
print("    Ly=3 : 0.250   (NL=12)")
print("    Ly=4 : 0.523   (NL=16)")
print("  ratios: 2.00, 2.09  -> compare with the value above for Ly=5")
print()
print("  elapsed %.1fs"%(time.time()-t0))
