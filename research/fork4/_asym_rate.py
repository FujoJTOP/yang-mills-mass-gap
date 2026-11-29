import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R149b (round 45): asymptotic rate = energy of the minimal EVEN-weight flip")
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
def m_inf(Lx,Ly,bt):
    V=Lx*Ly; E0,E1=Emu(V,Lx,Ly)
    F=np.empty(1<<(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(1<<V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    ac=np.abs(wht(F,V+2)); ac.sort()
    return -np.log(ac[-2]/ac[-1])
Lx=Ly=4; V=16
E0,E1=Emu(V,Lx,Ly); E=E0+E1
i_all=(1<<V)-1
print("  (4,4) energy landscape (32 bonds):")
print("    all-aligned E = %.1f"%E[i_all])
for name,flip in [("one site (odd)",1),("two adjacent (even)",1|2),("two far (even)",1|(1<<15))]:
    print("    flip %-18s E = %.1f  => DeltaE = %.1f"%(name,E[i_all^flip],E[i_all]-E[i_all^flip]))
del E0,E1
print()
print("  %-8s %-16s %-16s"%("bt","m_inf","-ln m_inf / bt"))
for bt in (1.0,2.0,3.0,4.0,6.0):
    m=m_inf(4,4,bt)
    print("  %-8.1f %-16.6e %-16.4f"%(bt,m,-np.log(m)/bt))
print()
print("  prediction: the asymptotic rate is 8d-4 = 12 for d=2 (two adjacent sites:")
print("  each flips 4 bonds, the shared bond flips twice => 2*3*2 = 12).")
print("  in d=4: each flips 8 bonds, the shared one twice => 2*7*2 = 28.")
