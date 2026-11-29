import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R157 (round 53): the 6th species -- Hilbert projective metric (Birkhoff/Hopf)")
print("="*78)
print()
print("  Birkhoff-Hopf: for a positive matrix T,  lambda_2/lambda_1 <= tanh(Delta/4)")
print("  where Delta = sup log[ T(l,m)T(l',m')/(T(l,m')T(l',m)) ]  (projective diameter).")
print()
print("  STRUCTURE:  T = M_f K M_f  with M_f diagonal positive.")
print("  the cross ratio   T(l,m)T(l',m')/(T(l,m')T(l',m))")
print("  = [M_f(l)K(l,m)M_f(m) M_f(l')K(l',m')M_f(m')] / [M_f(l)K(l,m')M_f(m') M_f(l')K(l',m)M_f(m)]")
print("  = K(l,m)K(l',m')/(K(l,m')K(l',m))       <-- M_f CANCELS EXACTLY")
print()
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    Sig=np.zeros(N); base=np.arange(N,dtype=np.int32)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
            Sig += (1.0-2.0*(np.bitwise_count(base&mask)&1))
    del base
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    return n,N,Sig,cfgs
n,N,Sig,cfgs=setup(2,2)
bt=0.7; bs=1.3
K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
print("  numeric check of the cancellation:")
rng=np.random.default_rng(3)
mx=0.0
for _ in range(20000):
    l,m,lp,mp=rng.integers(0,N,4)
    cT=T[l,m]*T[lp,mp]/(T[l,mp]*T[lp,m])
    cK=K[l,m]*K[lp,mp]/(K[l,mp]*K[lp,m])
    mx=max(mx,abs(cT-cK)/max(abs(cK),1e-300))
print("    max relative deviation between the two cross ratios over 20000 random quadruples:")
print("    %.3e"%mx)
print()
print("  === the diameter of K ===")
print("  K(l,m)K(l',m')/(K(l,m')K(l',m)) = exp(bt * sum_l (l_l-l'_l)(m_l-m'_l))")
print("  each term is in {0,+-4} ; sum in [-4*n, 4*n] with n = %d links"%n)
print("  => Delta = 8*bt*n = %.6f"%(8*bt*n))
cross=K[0,1]*K[2,3]/(K[0,3]*K[2,1])
print("  spot value at some quadruple: %.6e  (log = %.4f)"%(cross,np.log(cross)))
print("  predicted bound log(Delta) = %.4f"%(8*bt*n))
print()
print("  === Birkhoff bound ===")
for btv in (0.2,0.5,1.0,2.0):
    K2=np.exp(btv*(cfgs@cfgs.T))
    D=8*btv*n
    bound=np.tanh(D/4)
    w=np.linalg.eigvalsh(K2); w=np.sort(w)[::-1]
    print("    bt=%.1f : Delta=%.3f ; tanh(Delta/4)=%.8f ; actual lambda2/lambda1 of K=%.8f ; holds? %s"%(
        btv,D,bound,w[1]/w[0], w[1]/w[0]<=bound+1e-12))
