import numpy as np
print("EST PEAK: 0.9 GB")
print("="*78)
print("R149 (round 45): where does the exponent come from ?")
print("="*78)
print()
print("  hypothesis: c(k)/c(0) ~ exp(-DeltaE * bt) with DeltaE = the cost of flipping")
print("  ONE site variable out of the all-aligned configuration.")
print("  on a d-dim square lattice each site has 2d bonds, and flipping it flips 2d bonds")
print("  each from +1 to -1, so DeltaE = 2*(2d) = 4d.")
print("     d=2 -> DeltaE = 8 ; d=4 -> DeltaE = 16")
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
        a[:,:step]=u+v; a[:,step:]=v*0+u-v
        a=a.reshape(-1)
    return a
print("  === test: WHT ratio for a SINGLE mode k (single-site) vs exp(-8 bt) ===")
print("  %-8s %-6s %-16s %-16s %-10s"%("torus","V","c(k1)/c(0)","exp(-8 bt)","ratio"))
for (Lx,Ly) in [(4,4),(5,5)]:
    V=Lx*Ly; E0,E1=Emu(V,Lx,Ly)
    bt=1.0
    F=np.empty(1<<(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(1<<V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    del E0,E1
    c=wht(F,V+2)
    c0=c[0]
    # single-site mode at site 0 -> bit 0
    r1=abs(c[1])/abs(c0)
    print("  %-8s %-6d %-16.6e %-16.6e %-10.4f"%("%dx%d"%(Lx,Ly),V,r1,np.exp(-8*bt),r1/np.exp(-8*bt)))
    del c,F
print()
print("  === direct check of the energy landscape ===")
for (Lx,Ly) in [(4,4)]:
    V=Lx*Ly; E0,E1=Emu(V,Lx,Ly)
    # all-aligned configuration h=+1 for all sites: which index? sign=+1 <=> bit=1 => index = 2^V - 1
    idx_all=(1<<V)-1
    print("    (4,4): E0+E1 at all-aligned = %.1f ; max over configs = %.1f"%(E0[idx_all]+E1[idx_all],(E0+E1).max()))
    # flip one site
    flipped=idx_all ^ 1
    print("    after flipping site 0      = %.1f  => DeltaE = %.1f"%(E0[flipped]+E1[flipped],(E0[idx_all]+E1[idx_all])-(E0[flipped]+E1[flipped])))
    del E0,E1
print()
print("  => if the ratio is close to exp(-4d*bt), the exponent IS the single-site flip cost.")
