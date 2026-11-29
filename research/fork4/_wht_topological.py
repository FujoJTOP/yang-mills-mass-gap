import numpy as np
print("EST PEAK: 0.8 GB")
print("="*78)
print("R146 (round 41): the flat sector as a convolution on (Z_2)^{V+2}")
print("="*78)
print()
print("  flat configs: l_{x,mu} = g_x g_{x+mu} z_mu  with z in (Z_2)^2 (holonomy)")
print("  |flat| = 2^V * 4 / 2 = 2^{V+1}   (the /2 is the global g -> -g redundancy)")
print("  K depends on h = g g' AND w = z z' :")
print("     sum_l l_l l'_l = sum_mu w_mu E_mu(h) ,  E_mu(h) = sum_x h_x h_{x+mu}")
print("  => K is a convolution on (Z_2)^{V+2} with kernel F(h,w)=exp(bt*(w0 E0 + w1 E1))")
print("  => its eigenvalues are the WHT coefficients of F on (Z_2)^{V+2}")
print("  => m_inf = -ln(second largest / largest)")
print()
def Emu(V,Lx,Ly):
    E0=np.zeros(2**V,dtype=np.int16); E1=np.zeros(2**V,dtype=np.int16)
    bits=((np.arange(2**V)[:,None]>>np.arange(V)[None,:])&1).astype(np.int8)
    s=(2*bits-1).astype(np.int16); del bits
    for x in range(Lx):
        for y in range(Ly):
            i=x*Ly+y
            E0 += (s[:,i]*s[:,((x+1)%Lx)*Ly+y]).astype(np.int16)
            E1 += (s[:,i]*s[:,x*Ly+((y+1)%Ly)]).astype(np.int16)
    return E0,E1
def wht(f,V):
    a=f.astype(np.float64).copy()
    for i in range(V):
        step=1<<i
        a=a.reshape(-1,2*step)
        u=a[:,:step].copy(); v=a[:,step:].copy()
        a=np.concatenate([u+v,u-v],axis=1).reshape(-1)
    return a
def m_from_wht(Lx,Ly,bt):
    V=Lx*Ly
    E0,E1=Emu(V,Lx,Ly)
    F=np.zeros(2**(V+2))
    for w0 in (0,1):
        for w1 in (0,1):
            sgn0=1.0 if w0==0 else -1.0
            sgn1=1.0 if w1==0 else -1.0
            idx=(w1<<(V+1))|(w0<<V)|np.arange(2**V)
            F[idx]=np.exp(bt*(sgn0*E0.astype(float)+sgn1*E1.astype(float)))
    c=wht(F,V+2); c=np.sort(np.abs(c))[::-1]
    return -np.log(c[1]/c[0]), 2**(V+1)
print("  %-8s %-6s %-12s %-16s %-16s %-8s"%("torus","V","|flat|","WHT(V+2)","direct(R144)","agree"))
direct={(2,2):{0.5:0.35648474,1.0:0.00998316},
        (2,3):{0.5:0.30581874,1.0:0.00662794},
        (3,3):{0.5:0.33390878,1.0:0.00450617}}
for (Lx,Ly) in [(2,2),(2,3),(3,3)]:
    for bt in (0.5,1.0):
        mi,nf=m_from_wht(Lx,Ly,bt); d=direct[(Lx,Ly)][bt]
        print("  %-8s %-6d %-12d %-16.8f %-16.8f %-8s"%("%dx%d"%(Lx,Ly),Lx*Ly,nf,mi,d,"YES" if abs(mi-d)<1e-6 else "NO"))
    print()
print("  => if all YES, the topological 2 is now correctly included.")
