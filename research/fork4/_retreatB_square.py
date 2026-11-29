import numpy as np
print("EST PEAK: 1.2 GB")
print("="*78)
print("R178 (round 5, retreat B): square-torus finite-size scaling of m_inf")
print("="*78)
print()
print("  R141 showed the Lx=2 series was contaminated by the ASPECT ratio.")
print("  so retreat B must use SQUARE tori only: (3,3), (4,4), (5,5).")
print("  the WHT closed form (R147) is validated for Lx >= 3, so all three are admissible.")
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
    if 2**V>4_000_000: return np.nan
    E0,E1=Emu(V,Lx,Ly)
    F=np.empty(1<<(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(1<<V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    del E0,E1
    ac=np.abs(wht(F,V+2)); ac.sort()
    return -np.log(ac[-2]/ac[-1])
print("  %-8s %-6s %-14s %-14s %-14s"%("torus","V","bt=0.5","bt=1.0","bt=1.5"))
res={}
for (Lx,Ly) in [(3,3),(4,4),(5,5)]:
    row=[]
    for bt in (0.5,1.0,1.5):
        row.append(m_inf(Lx,Ly,bt))
    res[(Lx,Ly)]=row
    print("  %-8s %-6d %-14.6e %-14.6e %-14.6e"%("%dx%d"%(Lx,Ly),Lx*Ly,*row))
print()
print("  === finite-size exponent: fit log m_inf vs log L ===")
Ls=np.array([3.,4.,5.])
for j,bt in enumerate([0.5,1.0,1.5]):
    ys=np.array([res[(k)][j] for k in [(3,3),(4,4),(5,5)]])
    ok=ys>1e-15
    if ok.sum()>=2:
        c=np.polyfit(np.log(Ls[ok]),np.log(ys[ok]),1)
        print("  bt=%.1f : slope = %+.4f  (m_inf ~ L^{%+.3f}) ; usable points %d"%(bt,c[0],c[0],ok.sum()))
print()
print("  => for a bulk gap the slope should be 0.  a nonzero slope means m_inf is")
print("     still finite-size at L=3..5.")
