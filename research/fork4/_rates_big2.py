import numpy as np,sys
print("EST PEAK: 2.2 GB")
print("="*78)
print("R148b (round 44): popcount-based E_mu, one torus at a time")
print("="*78)
print()
def Emu(V,Lx,Ly):
    N=1<<V
    E0=np.zeros(N); E1=np.zeros(N)
    base=np.arange(N,dtype=np.int32)
    for x in range(Lx):
        for y in range(Ly):
            i=x*Ly+y
            j0=((x+1)%Lx)*Ly+y; j1=x*Ly+((y+1)%Ly)
            m0=np.int32((1<<i)|(1<<j0)); m1=np.int32((1<<i)|(1<<j1))
            p0=(np.bitwise_count(base&m0)&1); p1=(np.bitwise_count(base&m1)&1)
            E0 += (1.0-2.0*p0); E1 += (1.0-2.0*p1)
            del p0,p1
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
def m_wht(Lx,Ly,bt):
    V=Lx*Ly; E0,E1=Emu(V,Lx,Ly)
    F=np.empty(1<<(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(1<<V)
            F[idx]=np.exp(bt*(s0*E0+s1*E1))
    del E0,E1
    c=np.abs(wht(F,V+2)); c.sort()
    return -np.log(c[-2]/c[-1])
which=sys.argv[1] if len(sys.argv)>1 else "both"
bts=[0.5,0.8,1.0,1.3,1.6,2.0]
tori=[(3,3),(4,4),(5,5)] if which=="both" else [(int(which.split('x')[0]),int(which.split('x')[1]))]
for (Lx,Ly) in tori:
    V=Lx*Ly
    vals=[]
    for bt in bts:
        v=m_wht(Lx,Ly,bt); vals.append(v)
        print("  %dx%d V=%-3d bt=%.1f  m_inf=%.8e"%(Lx,Ly,V,bt,v))
    vals=np.array(vals); ok=vals>1e-14
    if ok.sum()>=3:
        c=np.polyfit(np.array(bts)[ok],np.log(vals[ok]),1)
        print("  ==> %dx%d : RATE = %.4f"%(Lx,Ly,-c[0]))
    print()
