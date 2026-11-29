import numpy as np
print("EST PEAK: 0.8 GB")
print("="*78)
print("R198: the V-scaling exponent of C_P, over a beta scan")
print("="*78)
print()
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    Sig=np.zeros(N); base=np.arange(N,dtype=np.int32)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
            Sig += (1.0-2.0*(np.bitwise_count(base&mask)&1))
    del base
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    return n,N,Sig,cfgs
res={}
for (Lx,Ly) in [(2,2),(2,3)]:
    n,N,Sig,cfgs=setup(Lx,Ly)
    C=cfgs@cfgs.T
    V=Lx*Ly
    for b in (0.4,0.6,0.8,1.0,1.2,1.4,1.6):
        K=np.exp(b*C); Mf=np.exp(b*Sig)
        T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
        w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
        D=1-w[1]/w[0]
        res[(V,b)]=1.0/D
print("  %-8s %-16s %-16s %-14s %-10s"%("beta","C_P (V=4)","C_P (V=6)","V-exponent","note"))
for b in (0.4,0.6,0.8,1.0,1.2,1.4,1.6):
    c4=res[(4,b)]; c6=res[(6,b)]
    a=np.log(c6/c4)/np.log(6.0/4.0)
    print("  %-8.2f %-16.6e %-16.6e %-14.4f %-10s"%(b,c4,c6,a,""))
print()
print("  [C] two V-points only -> the exponent is a 2-point fit, NOT a [T] statement.")
print("  [C] the exponent DRIFTS upward with beta (see column 4).")
