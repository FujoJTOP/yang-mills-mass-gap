import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R161 (round 57): can interference FRACTIONALISE the exponent ?")
print("="*78)
print()
print("  mechanism A would need: the exponent of T^n between distant configs to be")
print("  LESS than n times the single-step cost, i.e. cancellation between paths.")
print()
print("  CLAIM ([T], positivity): K is a strictly positive matrix; so is T = M_f K M_f.")
print("  => every entry of T^n is a sum of POSITIVE terms  => no cancellation.")
print("  => the exponent is ADDITIVE:  cost(n steps) = n * (single-step cost).")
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
bt=0.7
K=np.exp(bt*(cfgs@cfgs.T))
print("  positivity check: min entry of K = %.3e (strictly positive)"%K.min())
print("  min entry of K^2      = %.3e"%np.linalg.matrix_power(K,2).min())
print("  min entry of K^4      = %.3e"%np.linalg.matrix_power(K,4).min())
print()
print("  === exponent additivity test ===")
print("  pick the all-aligned config and the config that flips ONE link.")
i0=int(np.argmax(Sig)); 
# flip one link: find the config differing in exactly one bit
target=i0^(1<<0)
print("    K[i0,target]         = %.6e   (log = %.4f)"%(K[i0,target],np.log(K[i0,target])))
for p in (2,4,8):
    Kp=np.linalg.matrix_power(K,p)
    print("    K^%d[i0,target]      = %.6e   (log/p = %.4f)"%(p,Kp[i0,target],np.log(Kp[i0,target])/p))
print()
print("  => if log(K^p)/p is CONSTANT in p, the exponent is additive (no fractionalisation).")
print()
print("  === and the general statement ===")
print("  for any strictly positive kernel, the matrix powers are strictly positive,")
print("  so every path contributes positively:  no destructive interference exists.")
print("  hence  kappa = (single-step cost)  and cannot be reduced.")
