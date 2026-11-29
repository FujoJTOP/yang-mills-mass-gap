import numpy as np
print("EST PEAK: 0.6 GB")
print("="*78)
print("R169 (round 67): can the measure pi be replaced by a SPECTRUM-FREE one ?")
print("="*78)
print()
print("  pi = V1^2 needs the Perron vector => spectrum-dependent.")
print("  candidate replacements: (a) uniform, (b) the Boltzmann weight exp(2 bs Sigma)/Z.")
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
def phi_with(W,pi,S,N):
    mask=np.zeros(N,bool); mask[S]=True
    mass=pi[S].sum()
    if mass<=1e-15 or mass>=1-1e-15: return np.nan
    # conductance with measure pi and kernel W (symmetric, pi-reversible)
    num=W[np.ix_(S,~mask)].sum()
    return num/(mass*(1-mass))
print("  %-6s %-16s %-16s %-16s %-14s"%("bs","Phi(pi=V1^2)","Phi(uniform)","Phi(Boltzmann)","ratio unif/pi"))
for bs in (0.3,0.5,1.0,2.0,4.0):
    n,N,Sig,cfgs=setup(2,2); bt=1.0
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    lam1=w[0]; pi=V[:,0]**2; pi=pi/pi.sum()
    Snod=np.where(V[:,1]>0)[0]
    # correct: W(l,m) = T(l,m) pi(m)/lam1 ; for uniform measure use pi_u = 1/N
    def run(pivec):
        pivec=pivec/pivec.sum()
        W=T_*pivec[None,:]/lam1
        return phi_with(W,pivec,Snod,N)
    p_pi=run(pi)
    p_un=run(np.ones(N))
    bol=np.exp(2*bs*Sig); p_bo=run(bol)
    print("  %-6.1f %-16.6e %-16.6e %-16.6e %-14.4f"%(bs,p_pi,p_un,p_bo,p_un/p_pi))
print()
print("  => if the uniform-measure Phi tracks the pi-weighted one (constant ratio),")
print("     the measure can be dropped and Phi becomes spectrum-free.")
