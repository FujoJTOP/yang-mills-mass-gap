import numpy as np
print("EST PEAK: 1.6 GB")
print("="*78)
print("R148 (round 44): the rate on (4,4) and (5,5) via the WHT closed form")
print("="*78)
print()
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
def wht_inplace(a,V):
    for i in range(V):
        step=1<<i; a=a.reshape(-1,2*step)
        u=a[:,:step].copy(); v=a[:,step:].copy()
        a[:,:step]=u+v; a[:,step:]=u-v
        a=a.reshape(-1)
    return a
def m_wht(Lx,Ly,bt):
    V=Lx*Ly; E0,E1=Emu(V,Lx,Ly)
    F=np.empty(2**(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(2**V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    del E0,E1
    c=wht_inplace(F,V+2)
    c=np.abs(c); c=np.sort(c)[::-1]
    return -np.log(c[1]/c[0])
bts=np.array([0.5,0.8,1.0,1.3,1.6,2.0])
print("  %-8s %-6s %-12s"%("torus","V","2^{V+2}"))
for (Lx,Ly) in [(3,3),(4,4),(5,5)]:
    V=Lx*Ly
    if 2**(V+2)>2.0e8:
        print("  %-8s %-6d %-12d SKIPPED"%("%dx%d"%(Lx,Ly),V,2**(V+2))); continue
    vals=[]
    for bt in bts:
        vals.append(m_wht(Lx,Ly,bt))
    vals=np.array(vals)
    ok=vals>1e-14
    if ok.sum()>=3:
        c=np.polyfit(bts[ok],np.log(vals[ok]),1)
        print("  %-8s %-6d %-12d rate = %+.4f   m_inf at bt=0.5,1,2 : %.6e %.6e %.6e"%(
            "%dx%d"%(Lx,Ly),V,2**(V+2),-c[0],vals[0],vals[2],vals[5]))
    else:
        print("  %-8s %-6d %-12d vals %s"%("%dx%d"%(Lx,Ly),V,2**(V+2),np.array2string(vals,precision=3)))
print()
print("  reference: (2,2) rate 7.4956 ; (3,3) rate 8.3730  (R143)")
print("  => if the rate now CONVERGES, the earlier growth was a finite-size effect.")
