import numpy as np, io, sys, time
t0=time.time()
def guard():
    if time.time()-t0>210: print("TIME GUARD"); raise SystemExit(3)
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.5 GB")
def build(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    # temporal plaquettes: (site x, direction i) -> links (i at x) and (0 at x) ; W = a_l b_l
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            l0=h(x,y)                          # temporal link at site (x,y) on horizontal
            l1=h(((x+1)%Lx),y)                 # temporal link at neighbour
            tp.append((h(x,y), l0, l1))        # site, a-index, b-index  (horizontal)
            m0=v(x,y); m1=v(x,((y+1)%Ly))
            tp.append((v(x,y), m0, m1))        # vertical
    return NL,plaq,tp,n2
def gap(Lx,Ly,beta):
    NL,plaq,tp,n2=build(Lx,Ly); N=1<<NL
    idx=np.arange(N)
    Sig=np.zeros(N)
    for pl in plaq:
        p=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*p)
    Mf=np.exp(-beta/2*(len(plaq)-Sig))
    # K = sum over u0 on SITES (2^n2 values)
    K=np.zeros((N,N))
    ab=[( idx[None,:]>>l )&1 for l in range(NL)]      # ab[l][b]
    for u0 in range(1<<n2):
        d=np.zeros(NL)
        base=0.0
        for (site,la,lb) in tp:
            u=(u0>>site)&1
            # for horizontal: c = u0(x)*u0(x+1) ; need partner site
            pass
        # recompute properly: each temporal plaquette couples site s with neighbour s'
        # We stored (site, la, lb); partner site index:
        # for horizontal: site=h(x,y), partner=h(x+1,y); vertical: site=v(x,y), partner=v(x,y+1)
        d=np.zeros(NL)
        for (site,la,lb) in tp:
            pass
        K+=0.0
    return None
print("placeholder")
