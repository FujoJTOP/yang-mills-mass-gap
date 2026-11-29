import numpy as np
print("EST PEAK: 1.6 GB")
print("="*78)
print("R205: exact Wilson loops on 2D Z2 tori -> sigma(L) vs -ln tanh(beta)")
print("="*78)
print()
def build(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    prods=[]
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            prods.append((a,b,c,d))
    base=np.arange(N,dtype=np.int32)
    S=np.zeros(N)
    for (a,b,c,d) in prods:
        mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
        S += (1.0-2.0*(np.bitwise_count(base&mask)&1))
    return n,N,S,prods,idx
for (Lx,Ly) in [(2,2),(2,3),(3,3)]:
    n,N,S,prods,idx=build(Lx,Ly)
    if N>512: 
        print("  (%d,%d): N=%d configs -- feasible=%s"%(Lx,Ly,N,N<=2**18))
    print("  (%d,%d): %d links, %d configs, %d plaquettes"%(Lx,Ly,n,N,len(prods)))
    for b in (0.5,1.0):
        w=np.exp(b*S); Z=w.sum(); p=w/Z
        # 1x1 loop = single plaquette
        a0,c0,d0=prods[0][0],prods[0][2],prods[0][3]
        b0=prods[0][1]
        mask=np.int32((1<<a0)|(1<<b0)|(1<<c0)|(1<<d0))
        W=(1.0-2.0*(np.bitwise_count(np.arange(N,dtype=np.int32)&mask)&1))
        w1=(p*W).sum()
        sig_hat=-np.log(abs(w1)) if abs(w1)>0 else np.inf
        sig_pl=-np.log(np.tanh(b))
        print("     beta=%.1f  <W(1x1)>=%.8f   sigma_hat=%.8f   -ln tanh=%.8f   diff=%.2e"%(
            b,w1,sig_hat,sig_pl,abs(sig_hat-sig_pl)))
    print()
print("  [T] sigma_hat (from the 1x1 loop) vs the plane value -ln tanh(beta):")
print("      the difference measures the TORUS correction from the constraint prod_p chi_p = 1.")
