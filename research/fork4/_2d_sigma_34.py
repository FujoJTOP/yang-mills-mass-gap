import numpy as np, time
t0=time.time()
print("EST PEAK: 1.2 GB")
print("="*78)
print("R240: 2D Z2 sigma on (3,4) -- the last feasible torus")
print("="*78)
print()

def sigma_hat(Lx,Ly,beta):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    if N>2**24: return None
    Sig=np.zeros(N); base=np.arange(N,dtype=np.int32)
    prods=[]
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
            Sig += (1.0-2.0*(np.bitwise_count(base&mask)&1))
            prods.append((a,b,c,d))
    del base
    w=np.exp(beta*Sig); Z=w.sum()
    a,b,c,d=prods[0]
    mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
    W=(1.0-2.0*(np.bitwise_count(np.arange(N,dtype=np.int32)&mask)&1))
    w1=(w*W).sum()/Z
    del w,Sig
    return -np.log(abs(w1))

print("  %-8s %-8s %-10s %-18s %-18s %-14s"%("torus","N_p","links","sigma_hat","-ln tanh(b)","diff"))
for b in (0.5,1.0):
    ref=-np.log(np.tanh(b))
    print("  --- beta = %.1f :  -ln tanh(beta) = %.10f ---"%(b,ref))
    for (Lx,Ly) in [(2,2),(2,3),(3,3),(3,4)]:
        if time.time()-t0>200: print("  TIME GUARD"); break
        r=sigma_hat(Lx,Ly,b)
        if r is None:
            print("  %-8s %-8s %-10s %-18s %-18s %-14s"%("%dx%d"%(Lx,Ly),Lx*Ly,"--","--","--","--")); continue
        print("  %-8s %-8s %-10s %-18.10f %-18.10f %-14.2e"%("%dx%d"%(Lx,Ly),Lx*Ly,2*Lx*Ly,r,ref,abs(r-ref)))
    print()
print("  elapsed %.1fs"%(time.time()-t0))
