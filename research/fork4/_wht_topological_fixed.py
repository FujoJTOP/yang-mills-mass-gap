import numpy as np
print("EST PEAK: 1.5 GB")
print("="*78)
print("R146b (round 41, fixed): L=2 double-counts bonds -> divide by 2")
print("="*78)
print()
def Emu(V,Lx,Ly):
    E0=np.zeros(2**V,dtype=np.float64); E1=np.zeros(2**V,dtype=np.float64)
    bits=((np.arange(2**V)[:,None]>>np.arange(V)[None,:])&1).astype(np.int8)
    s=(2*bits-1).astype(np.int16); del bits
    for x in range(Lx):
        for y in range(Ly):
            i=x*Ly+y
            E0 += (s[:,i]*s[:,((x+1)%Lx)*Ly+y]).astype(np.float64)
            E1 += (s[:,i]*s[:,x*Ly+((y+1)%Ly)]).astype(np.float64)
    # a bond and its reverse are the same when L=2 -> divide by 2
    if Lx==2: E0*=0.5
    if Ly==2: E1*=0.5
    return E0,E1
def wht(f,V):
    a=f.astype(np.float64).copy()
    for i in range(V):
        step=1<<i
        a=a.reshape(-1,2*step)
        u=a[:,:step].copy(); v=a[:,step:].copy()
        a=np.concatenate([u+v,u-v],axis=1).reshape(-1)
    return a
def m_wht(Lx,Ly,bt):
    V=Lx*Ly; E0,E1=Emu(V,Lx,Ly)
    F=np.zeros(2**(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(2**V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    c=wht(F,V+2); c=np.sort(np.abs(c))[::-1]
    return -np.log(c[1]/c[0])
print("  %-8s %-6s %-16s %-16s %-8s"%("torus","V","WHT(V+2)","direct(R144)","agree"))
direct={(2,2):{0.5:0.35648474,1.0:0.00998316},
        (2,3):{0.5:0.30581874,1.0:0.00662794},
        (3,3):{0.5:0.33390878,1.0:0.00450617}}
ok_all=True
for (Lx,Ly) in [(2,2),(2,3),(3,3)]:
    for bt in (0.5,1.0):
        mi=m_wht(Lx,Ly,bt); d=direct[(Lx,Ly)][bt]
        ok=abs(mi-d)<1e-6; ok_all=ok_all and ok
        print("  %-8s %-6d %-16.8f %-16.8f %-8s"%("%dx%d"%(Lx,Ly),Lx*Ly,mi,d,"YES" if ok else "NO"))
    print()
print("  ALL AGREE:",ok_all)
print()
if ok_all:
    print("  === now go BIG: (4,4) V=16, (5,5) V=25 ===")
    print("  %-8s %-6s %-14s %-16s"%("torus","V","|flat|","m_inf"))
    for (Lx,Ly) in [(4,4),(5,5)]:
        V=Lx*Ly
        if 2**(V+2)>4_000_000:
            print("  %-8s %-6d %-14d SKIPPED"%("%dx%d"%(Lx,Ly),V,2**(V+1))); continue
        for bt in (0.5,1.0):
            print("  %-8s %-6d %-14d bt=%.1f m_inf=%-16.8f"%("%dx%d"%(Lx,Ly),V,2**(V+1),bt,m_wht(Lx,Ly,bt)))
