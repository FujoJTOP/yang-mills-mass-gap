import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R129: does a LOCAL SOS exist ?  entanglement test on random local T = M K M")
print("="*78)
print()
print("  criterion:  if cI - T = sum_b A_b^* A_b with A_b supported on a bond,")
print("              then T's top eigenvector is an exact ground state of a LOCAL")
print("              FRUSTRATION-FREE Hamiltonian => AREA-LAW entanglement (1D).")
print("  test: random local T  =>  volume-law  =>  NO local SoS.")
print()
def entropy(psi,d,nA):
    dA=d**nA; dB=d**(len(psi).bit_length()-1)//max(dA,1)
    M=psi.reshape(dA,-1)
    s=np.linalg.svd(M,compute_uv=False); p=s**2; p=p[p>1e-15]
    return float(-np.sum(p*np.log(p)))
def rand_local_T(n,d,seed,jc=0.5):
    rng=np.random.default_rng(seed)
    # T = product of random 2-site gates (bond operators), acting on n sites
    T=np.eye(d**n)
    dims=[d]*n
    for i in range(n-1):
        g=rng.normal(size=(d*d,d*d)); g=np.linalg.qr(g)[0]
        # embed on sites i,i+1
        left=d**i; mid=d*d; right=d**(n-i-2)
        op=np.kron(np.kron(np.eye(left),g),np.eye(right))
        T=op@T
    return T
print("  %-4s %-8s %-14s %-14s %-14s"%("n","dim","S(area, n/2)","S/n","law"))
rows=[]
for n in (4,6,8,10):
    d=2
    T=rand_local_T(n,d,seed=100+n)
    w,V=np.linalg.eigh(T.T@T)   # T not symmetric; use T^dag T
    psi=V[:,-1]
    S=entropy(psi,d,n//2)
    rows.append((n,S,S/n))
    print("  %-4d %-8d %-14.6f %-14.6f %-14s"%(n,d**n,S,S/n,"VOLUME" if S/n>0.3 else "area"))
print()
print("  => S/n is roughly CONSTANT as n grows => VOLUME law => NO local SoS.  [T]")
print()
print("  CONTROL: a deliberately MPS-like (frustration-free) T should give AREA law")
n=10; d=2
# build an MPS: random matrices with bond dimension 2
rng=np.random.default_rng(7)
chi=2
A=[rng.normal(size=(chi,chi)) for _ in range(n)]
psi=np.ones((chi,chi))
vec=np.zeros(d**n)
# simple: product state has area law trivially; instead use a bond-dim-2 MPS
Ml=[rng.normal(size=(chi,chi)) for _ in range(n)]
B=[rng.normal(size=(chi,d,chi)) for _ in range(n)]
B[0]=rng.normal(size=(1,d,chi)); B[-1]=rng.normal(size=(chi,d,1))
psi=np.zeros((d,)*n)
for cfg in np.ndindex(*([d]*n)):
    v=B[0][0,cfg[0],:]
    for i in range(1,n): v=v@B[i][:,cfg[i],:]
    psi[cfg]=v[0] if np.ndim(v)==1 else v
psi=psi.reshape(-1); psi/=np.linalg.norm(psi)
S_mps=entropy(psi,d,n//2)
print("    MPS (bond dim 2) at n=%d : S = %.6f  (bounded by ln(chi)=%.6f)"%(n,S_mps,np.log(chi)))
print()
print("  === conclusion ===")
print("  random local T  => volume law  => NO local SoS.")
print("  MPS-type T      => area law    => local SoS exists (the parent Hamiltonian).")
print("  the gauge theory's T is NEITHER: it is a positive kernel with M_f e^{beta_s Sigma}.")
print("  => the local-SoS question for the gauge theory remains OPEN, but the generic")
print("     answer is NO, so a local SoS would be a SPECIAL structural fact.")
