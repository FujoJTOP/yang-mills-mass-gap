import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R176 (round 3): the FULL commutant -- can ANY symmetry separate V1 and V2 ?")
print("="*78)
print()
print("  [T] a permutation P commutes with T iff the link permutation preserves")
print("      (i) the plaquette set  (so that Sigma is invariant) AND")
print("      (ii) the link-overlap kernel K (which is the full symmetric group on links,")
print("           so (ii) is automatic).")
print("  => the symmetry group is the automorphism group of the plaquette hypergraph.")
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
    return n,N,Sig,cfgs,links
n,N,Sig,cfgs,links=setup(2,2)
bt=1.0; bs=1.3
K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
# enumerate ALL link permutations that preserve Sig (brute force is 8! = 40320, fine)
import itertools
nrm=np.linalg.norm(T_)
perms_ok=[]
base=cfgs
for p in itertools.permutations(range(n)):
    # apply perm to links of every config
    c2=base[:,p]
    S2=np.zeros(N)
    # recompute Sigma for permuted configs: use the fact Sig is a function; instead compute
    # Sig2[m] = Sig[m] with links relabelled -> equivalent to a permutation of the config space
    # build the induced map on configs
    # config m -> m' with bits permuted
    bits=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1)
    bits2=bits[:,p]
    idx2=(bits2*(1<<np.arange(n))[None,:]).sum(axis=1)
    # check Sig[m'] == Sig[m] for all m
    if np.array_equal(Sig[idx2],Sig):
        perms_ok.append((p,idx2))
print("  number of link permutations preserving Sigma: %d"%len(perms_ok))
print()
print("  === does ANY of them separate V1 and V2 ? ===")
w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
v1,v2=V[:,0],V[:,1]
sep=0
for (p,idx2) in perms_ok:
    # parity of v under this permutation
    a1=np.dot(v1,v1[idx2]); a2=np.dot(v2,v2[idx2])
    if abs(abs(a1)-1)<1e-9 and abs(abs(a2)-1)<1e-9 and np.sign(a1)!=np.sign(a2):
        sep+=1
print("  permutations separating V1 and V2 by parity: %d / %d"%(sep,len(perms_ok)))
print()
print("  parities of V1,V2 under the generators (identity, translations, global flip):")
for (p,idx2) in perms_ok[:6]:
    a1=np.dot(v1,v1[idx2]); a2=np.dot(v2,v2[idx2])
    print("    perm %s : <v1|P v1>=%+.4f  <v2|P v2>=%+.4f"%(str(p),a1,a2))
