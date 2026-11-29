import numpy as np
print("EST PEAK: 1.2 GB")
print("="*78)
print("R145b (round 40, fixed): WHT structure -- bond index bug fixed")
print("="*78)
print()
def bonds_of(Lx,Ly):
    b=[]
    for x in range(Lx):
        for y in range(Ly):
            i=x*Ly+y
            b.append((i,((x+1)%Lx)*Ly+y))       # horizontal
            b.append((i,x*Ly+((y+1)%Ly)))       # vertical  <-- FIXED
    return b
def ising_energy(V,Lx,Ly):
    b=bonds_of(Lx,Ly); N=2**V
    bits=((np.arange(N)[:,None]>>np.arange(V)[None,:])&1).astype(np.int8)
    s=(2*bits-1).astype(np.int16); del bits
    E=np.zeros(N,dtype=np.int16)
    for (a,c) in b: E += (s[:,a]*s[:,c]).astype(np.int16)
    return E
def wht(f,V):
    a=f.astype(np.float64).copy()
    for i in range(V):
        step=1<<i
        a=a.reshape(-1,2*step)
        u=a[:,:step].copy(); v=a[:,step:].copy()
        a=np.concatenate([u+v,u-v],axis=1).reshape(-1)
    return a
print("  validation against R144\u2019s DIRECT flat-sector gap")
print("  %-8s %-6s %-12s %-16s %-16s %-8s"%("torus","V","|flat|","WHT","direct(R144)","agree"))
direct={(2,2):{0.5:0.35648474,1.0:0.00998316},
        (2,3):{0.5:0.30581874,1.0:0.00662794},
        (3,3):{0.5:0.33390878,1.0:0.00450617}}
for (Lx,Ly) in [(2,2),(2,3),(3,3)]:
    V=Lx*Ly; E=ising_energy(V,Lx,Ly)
    for bt in (0.5,1.0):
        c=wht(np.exp(bt*E.astype(np.float64)),V); c=np.sort(np.abs(c))[::-1]
        mi=-np.log(c[1]/c[0]); d=direct[(Lx,Ly)][bt]
        print("  %-8s %-6d %-12d %-16.8f %-16.8f %-8s"%("%dx%d"%(Lx,Ly),V,2**(V+1),mi,d,"YES" if abs(mi-d)<1e-6 else "NO"))
    del E
print()
print("  === go BIG (V up to 25) ===")
print("  %-8s %-6s %-14s %-16s"%("torus","V","|flat|","m_inf (WHT)"))
res={}
for (Lx,Ly) in [(4,4),(5,5)]:
    V=Lx*Ly
    if 2**V>3_400_000:
        print("  %-8s %-6d %-14d SKIPPED"%("%dx%d"%(Lx,Ly),V,2**(V+1))); continue
    E=ising_energy(V,Lx,Ly)
    for bt in (0.5,1.0):
        c=wht(np.exp(bt*E.astype(np.float64)),V); c=np.sort(np.abs(c))[::-1]
        res[(Lx,Ly,bt)]=-np.log(c[1]/c[0])
        print("  %-8s %-6d %-14d bt=%.1f m_inf=%-16.8f"%("%dx%d"%(Lx,Ly),V,2**(V+1),bt,res[(Lx,Ly,bt)]))
    del E
print()
print("  => square-torus series 2x2 -> 3x3 -> 4x4 at bt=0.5, 1.0")
