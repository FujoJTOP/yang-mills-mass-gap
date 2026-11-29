import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R149 (round 45, light): exponent origin on (4,4)")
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
Lx=Ly=4; V=16
E0,E1=Emu(V,Lx,Ly)
print("  (4,4): V=%d ; max(E0+E1)=%.1f ; min=%.1f ; #bonds=%d"%(V,(E0+E1).max(),(E0+E1).min(),2*V))
i_all=(1<<V)-1
print("  all-aligned energy = %.1f"%((E0+E1)[i_all]))
i_flip=i_all^1
print("  one-site flip energy = %.1f  => DeltaE = %.1f"%((E0+E1)[i_flip],(E0+E1)[i_all]-(E0+E1)[i_flip]))
print()
bt=1.0
F=np.empty(1<<(V+2))
for w0 in (0,1):
    for w1 in (0,1):
        s0=1.0 if w0==0 else -1.0; s1=1.0 if w1==0 else -1.0
        idx=(w1<<(V+1))|(w0<<V)|np.arange(1<<V)
        F[idx]=np.exp(bt*(s0*E0+s1*E1))
del E0,E1
c=wht(F,V+2); ac=np.abs(c); ac.sort()
print("  top WHT coefficients (bt=%.1f):"%bt,["%.4e"%x for x in ac[::-1][:6]])
print("  ratio c2/c1 = %.6e"%(-np.log(ac[-2]/ac[-1]),))
print()
print("  single-mode ratio |c(k=one site)|/|c(0)| = %.6e ; exp(-DeltaE*bt) = %.6e ; ratio = %.4f"%(
    abs(c[1])/abs(c[0]),np.exp(-((E0 if False else 1))*0)-0+np.exp(-8*bt),  (abs(c[1])/abs(c[0]))/np.exp(-8*bt)))
print()
print("  => if the indicated ratio ~ 1, the exponent is the single-site flip cost 4d.")
