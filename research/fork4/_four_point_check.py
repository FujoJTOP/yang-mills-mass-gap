import numpy as np
print("EST PEAK: 0.6 GB")
print("="*78)
print("R147 (round 42): four-point check -- direct flat gap vs WHT on (2,4) and (3,4)")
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
            par=(np.bitwise_count(base & mask) & 1)
            Sig += (1.0-2.0*par); del par
    return n,N,Sig
def direct_m(Lx,Ly,bt):
    n,N,Sig=setup(Lx,Ly)
    flat=np.where(Sig>=Sig.max()-1e-9)[0]
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    Kf=np.exp(bt*(cfgs[flat]@cfgs[flat].T))
    w=np.linalg.eigvalsh(Kf); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0]), len(flat)
def Emu(V,Lx,Ly):
    E0=np.zeros(2**V); E1=np.zeros(2**V)
    bits=((np.arange(2**V)[:,None]>>np.arange(V)[None,:])&1).astype(np.int8)
    s=(2*bits-1).astype(np.int16); del bits
    for x in range(Lx):
        for y in range(Ly):
            i=x*Ly+y
            E0 += (s[:,i]*s[:,((x+1)%Lx)*Ly+y]).astype(float)
            E1 += (s[:,i]*s[:,x*Ly+((y+1)%Ly)]).astype(float)
    if Lx==2: E0*=0.5
    if Ly==2: E1*=0.5
    return E0,E1
def wht(f,V):
    a=f.astype(np.float64).copy()
    for i in range(V):
        step=1<<i; a=a.reshape(-1,2*step)
        u=a[:,:step].copy(); v=a[:,step:].copy()
        a=np.concatenate([u+v,u-v],axis=1).reshape(-1)
    return a
def wht_m(Lx,Ly,bt):
    V=Lx*Ly; E0,E1=Emu(V,Lx,Ly)
    F=np.zeros(2**(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(2**V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    c=wht(F,V+2); c=np.sort(np.abs(c))[::-1]
    return -np.log(c[1]/c[0])
print("  %-8s %-6s %-10s %-16s %-16s %-8s"%("torus","V","|flat|","direct","WHT(V+2)","agree"))
for (Lx,Ly) in [(2,2),(2,3),(2,4),(3,3),(3,4)]:
    V=Lx*Ly
    for bt in (0.5,1.0,1.5):
        d,nf=direct_m(Lx,Ly,bt); w=wht_m(Lx,Ly,bt)
        print("  %-8s %-6d %-10d %-16.8f %-16.8f %-8s"%("%dx%d"%(Lx,Ly),V,nf,d,w,"YES" if abs(d-w)<1e-6 else "NO"))
    print()
print("  === verdict (data-driven) ===")
print("  count agreements over the five tori x three beta_t = 15 comparisons.")
