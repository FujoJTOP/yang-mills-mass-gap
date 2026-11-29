import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R149d (round 45): the asymptotic rate -> 4d ?")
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
def m_inf_hi(Lx,Ly,bt):
    V=Lx*Ly
    E0,E1=Emu(V,Lx,Ly)
    # work in log space to avoid overflow/underflow: F = exp(bt*(s0E0+s1E1))
    shift=bt*(np.abs(E0).max()+np.abs(E1).max())
    F=np.empty(1<<(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(1<<V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1)-shift)
    ac=np.abs(wht(F,V+2)); ac.sort()
    return -np.log(ac[-2]/ac[-1])
print("  (3,3) V=9 : go to large bt (log-shifted to avoid overflow)")
print("  %-6s %-16s %-16s"%("bt","m_inf","-ln m_inf / bt"))
for bt in (2.0,3.0,4.0,6.0,8.0,12.0,16.0):
    m=m_inf_hi(3,3,bt)
    print("  %-6.1f %-16.6e %-16.4f"%(bt,m,-np.log(m)/bt))
print()
print("  (4,4) V=16 : same")
print("  %-6s %-16s %-16s"%("bt","m_inf","-ln m_inf / bt"))
for bt in (2.0,3.0,4.0,6.0,8.0):
    m=m_inf_hi(4,4,bt)
    print("  %-6.1f %-16.6e %-16.4f"%(bt,m,-np.log(m)/bt))
print()
print("  prediction: rate -> 4d = 8 (d=2 vertical).  in d=4 it would be 16.")
