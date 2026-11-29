import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R149c (round 45): WHICH mode gives the second-largest WHT coefficient ?")
print("="*78)
print()
def Emu(V,Lx,Ly):
    N=1<<V; E0=np.zeros(N); E1=np.zeros(N); base=np.arange(N,dtype=np.int32)
    for x in range(Lx):
        for y in range(Ly):
            i=x*Ly+y; j0=((x+1)%Lx)*Ly+y; j1=x*Ly+((y+1)%Ly)
            m0=np.int32((1<<i)|(1<<j0)); m1=np.int32((1<<i)|(1<<j1))
            E0 += (1.0-2.0*(np.bitwise_count(base&m0)&1))
            E1 += (1.0-2.0*(np.bitwise_count(base&m1)&1))
    del base
    if Lx==2: E0*=0.5
    if Ly==2: E1*=0.5
    return E0,E1
def wht(a,V):
    for i in range(V):
        step=1<<i; a=a.reshape(-1,2*step)
        u=a[:,:step].copy(); v=a[:,step:].copy()
        a[:,:step]=u+v; a[:,step:]=u-v
        a=a.reshape(-1)
    return a
for (Lx,Ly) in [(3,3),(4,4)]:
    V=Lx*Ly; E0,E1=Emu(V,Lx,Ly)
    bt=1.0
    F=np.empty(1<<(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(1<<V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    del E0,E1
    c=wht(F,V+2); ac=np.abs(c)
    order=np.argsort(ac)[::-1]
    print("  === %dx%d (V=%d) ==="%(Lx,Ly,V))
    for rank in range(6):
        idx=order[rank]; k=idx&((1<<V)-1); w=idx>>V
        # decode momentum: which sites are in k
        sites=[i for i in range(V) if (k>>i)&1]
        print("    rank %d : |c|=%.6e  w=%s  |k|=%d  sites=%s"%(rank,ac[idx],bin(w),len(sites),sites[:12]))
    print("    ratio top2 = %.6e  -> -ln = %.6f"%(ac[order[1]]/ac[order[0]],-np.log(ac[order[1]]/ac[order[0]])))
    print()
