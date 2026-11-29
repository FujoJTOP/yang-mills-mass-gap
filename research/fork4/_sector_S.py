import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R174 (round 1 of the new goal): the candidate S : l -> -l")
print("="*78)
print()
print("  [T] claim 1: chi_p = prod_{l in p} l_l ; under l -> -l with |p|=4 links,")
print("               chi_p -> (-1)^4 chi_p = chi_p  =>  Sigma is INVARIANT  =>  [M_f,S]=0.")
print("  [T] claim 2: K(-l,l') = prod_l exp(bt (-l_l) l'_l) = prod_l exp(-bt l_l l'_l) = K(l,-l')")
print("               => SK = KS  =>  [K,S]=0.")
print("  => [T,S]=0 and T splits into S=+1 and S=-1 sectors.")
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
# S : l -> -l  <=>  bit i -> 1-bit i  <=>  index m -> (N-1) ^ m
perm=np.array([(N-1)^m for m in range(N)])
bt=1.0; bs=1.3
K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
Sop=np.zeros((N,N))
for m in range(N): Sop[perm[m],m]=1.0
print("  [T] check 1: ||[K,S]|| = %.3e"%np.linalg.norm(K@Sop-Sop@K))
print("  [T] check 2: ||[M_f,S]|| = %.3e"%np.linalg.norm(np.diag(Mf)@Sop-Sop@np.diag(Mf)))
print("  [T] check 3: ||[T,S]|| = %.3e   (relative %.3e)"%(np.linalg.norm(T_@Sop-Sop@T_),np.linalg.norm(T_@Sop-Sop@T_)/np.linalg.norm(T_)))
print()
w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
for k in range(4):
    v=V[:,k]
    even=v[perm]
    # parity: if v is even then v[m] == v[perm[m]] for all m ; odd then v[m] == -v[perm[m]]
    d_even=np.linalg.norm(v-even); d_odd=np.linalg.norm(v+even)
    print("  k=%d  lambda=%.8e  ||v-Sv||=%.3e  ||v+Sv||=%.3e  => %s"%(
        k,w[k],d_even,d_odd,"EVEN" if d_even<d_odd else "ODD"))
print()
print("  => if V1 is EVEN (Perron uniqueness) and V2 is ODD, the sector decomposition is the")
print("     mechanism, and lambda_2 is a sector gap.")
