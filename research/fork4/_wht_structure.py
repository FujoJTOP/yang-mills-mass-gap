import numpy as np
print("EST PEAK: 1.2 GB")
print("="*78)
print("R145 (round 40): m_inf via the Walsh-Hadamard (convolution) structure")
print("="*78)
print()
print("  flat configs: l_l = g_x g_{x+mu} (pure gauge) ; |flat| = 2^(V+1)")
print("  K_flat(g,g') = exp(bt * sum_l l_l l'_l) ; with h = g g' :")
print("     sum_l l_l l'_l = sum_bonds h_x h_{x+mu} =: E(h)   (Ising energy on V sites)")
print("  => K_flat is a CONVOLUTION on (Z_2)^V  => diagonalised by WHT")
print("  => its eigenvalues are the WHT coefficients of exp(bt * E(h))")
print("  => m_inf = -ln( second largest / largest )  of that spectrum")
print()
def ising_energy(V,Lx,Ly):
    # bonds on the Lx x Ly torus
    bonds=[]
    for x in range(Lx):
        for y in range(Ly):
            bonds.append((x*Ly+y,((x+1)%Lx)*Ly+y))
            bonds.append((x*Ly+y,x*((y+1)%Ly)+y))
    N=2**V
    bits=((np.arange(N)[:,None]>>np.arange(V)[None,:])&1).astype(np.int8)
    s=(2*bits-1).astype(np.int16); del bits
    E=np.zeros(N,dtype=np.int16)
    for (a,b) in bonds:
        E += (s[:,a]*s[:,b]).astype(np.int16)
    return E
def walsh_coeffs(f,V):
    a=f.astype(np.float64).copy()
    for i in range(V):
        step=1<<i
        a=a.reshape(-1,2*step)
        u=a[:,:step].copy(); v=a[:,step:].copy()
        a=np.concatenate([u+v,u-v],axis=1).reshape(-1)
    return a
print("  %-8s %-6s %-12s %-16s %-16s"%("torus","V","|flat|","m_inf (WHT)","m_inf (direct)"))
for (Lx,Ly) in [(2,2),(2,3),(3,3)]:
    V=Lx*Ly
    E=ising_energy(V,Lx,Ly)
    for bt in (0.5,1.0):
        f=np.exp(bt*E.astype(np.float64))
        c=walsh_coeffs(f,V)
        c=np.sort(np.abs(c))[::-1]
        mi=-np.log(c[1]/c[0])
        print("  %-8s %-6d %-12d %-16.8f %-16s"%("%dx%d"%(Lx,Ly),V,2**(V+1),mi,"(see R144)"))
    print()
print("  === now go BIG === (V up to 25)")
print("  %-8s %-6s %-14s %-16s"%("torus","V","|flat|","m_inf (WHT)"))
for (Lx,Ly) in [(4,4),(5,5)]:
    V=Lx*Ly
    if 2**V>4_000_000:
        print("  %-8s %-6d %-14d SKIPPED (too big)"%("%dx%d"%(Lx,Ly),V,2**(V+1))); continue
    E=ising_energy(V,Lx,Ly)
    for bt in (0.5,1.0):
        f=np.exp(bt*E.astype(np.float64))
        c=walsh_coeffs(f,V); c=np.sort(np.abs(c))[::-1]
        print("  %-8s %-6d %-14d bt=%.1f m_inf=%-16.8f"%("%dx%d"%(Lx,Ly),V,2**(V+1),bt,-np.log(c[1]/c[0])))
    del E
print()
print("  => the RATE vs L can now be extracted far beyond the 2^{2V} wall.")
