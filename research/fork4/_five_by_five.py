import numpy as np
print("EST PEAK: 2.8 GB")
print("="*78)
print("R178b (round 5): add (5,5) -- the third SQUARE torus")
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
    return E0,E1
def wht(a,V):
    for i in range(V):
        step=1<<i; a=a.reshape(-1,2*step)
        u=a[:,:step].copy(); v=a[:,step:].copy()
        a[:,:step]=u+v; a[:,step:]=u-v
        a=a.reshape(-1)
    return a
def m_inf(Lx,Ly,bt):
    V=Lx*Ly
    E0,E1=Emu(V,Lx,Ly)
    F=np.empty(1<<(V+2),dtype=np.float64)
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(1<<V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    del E0,E1
    ac=np.abs(wht(F,V+2)); ac.sort()
    return -np.log(ac[-2]/ac[-1])
print("  (5,5): V=25, |flat|=2^26, WHT on 2^27")
for bt in (0.5,1.0,1.5):
    print("  bt=%.1f : m_inf = %.8e"%(bt,m_inf(5,5,bt)))
