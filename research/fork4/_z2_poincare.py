import numpy as np, io, sys, itertools, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.2 GB")
print("="*78)
print("R204 (round 106): exact Poincare constant of Z2 lattice gauge theory")
print("="*78)
print()
def build(Lx,Ly):
    # links: horizontal (x,y) -> index x*Ly+y ; vertical -> Lx*Ly + x*Ly+y
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    plaq=[]
    for x in range(Lx):
        for y in range(Ly):
            # plaquette = h(x,y), v(x+1,y), h(x,y+1), v(x,y)
            plaq.append([h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)])
    return NL,plaq
def weights(Lx,Ly,beta):
    NL,plaq=build(Lx,Ly)
    N=1<<NL
    Sig=np.zeros(N)
    # product of the 4 link spins (= (-1)^{sum of bits}) around each plaquette
    for s in range(N):
        tot=0
        for pl in plaq:
            par=(s>>pl[0]&1)^(s>>pl[1]&1)^(s>>pl[2]&1)^(s>>pl[3]&1)
            tot+= 1-2*par   # +1 if product=+1, -1 if -1
        Sig[s]=tot
    w=np.exp(beta*Sig); w/=w.sum()
    return N,NL,Sig,w
def poincare(Lx,Ly,beta):
    N,NL,Sig,w=weights(Lx,Ly,beta)
    # symmetrized flip operator M = sum_l P_l on L^2(pi): M[s,t] = sum_l pi(s) if t=flip_l(s)
    # we instead build the matrix A with A[s,t] = sum_l [t = flip_l s] and symmetrize
    M=np.zeros((N,N))
    for s in range(N):
        for l in range(NL):
            M[s, s^(1<<l)]+=1.0
    # L^2(pi) symmetric operator: M_pi[s,t] = M[s,t]*pi(t) ; eigenvalues real after symmetrization
    sq=np.sqrt(w)
    Ms=(M*sq[:,None])*sq[None,:]   # = sq(s) M[s,t] sq(t)  -> symmetrization of pi-reversible op
    ev=np.linalg.eigvalsh(Ms)
    lam_max=ev[-1]
    # E(f,f)=2*sum_l(<f^2>-<f P_l f>) = 2*(NL*1 - <f,Mf>)  for <f^2>=1
    # Poincare: Var <= C_P E  <=>  C_P = 1/(2*(NL - lam_max))
    return NL, lam_max, 1.0/(2.0*(NL-lam_max))
print("  beta_s=0 check: product measure must give C_P = 1/4")
for (Lx,Ly) in [(2,2),(2,3)]:
    NL,lm,CP=poincare(Lx,Ly,0.0)
    print("    (%d,%d): NL=%d lam_max=%.10f C_P=%.10f"%(Lx,Ly,NL,lm,CP))
print()
print("  now vary beta:")
print("    %-8s %-6s %-8s %-16s %-14s"%("(Lx,Ly)","NL","beta","lam_max","C_P"))
for (Lx,Ly) in [(2,2),(2,3)]:
    for beta in (0.0,0.2,0.4,0.6,0.8814,1.2,2.0):
        NL,lm,CP=poincare(Lx,Ly,beta)
        print("    %-8s %-6d %-8.4f %-16.10f %-14.10f"%(str((Lx,Ly)),NL,beta,lm,CP))
    print()
print("  elapsed %.1fs"%(time.time()-t0))
