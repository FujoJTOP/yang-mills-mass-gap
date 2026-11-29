import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_iz_1d_verify.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) group integrals, no lattice -> 4 lattice quantities N/A")
P("VERIFY FORK5-R22 sec2: the one-sided U0 integral reduces to the 1D formula (marked [U] there)")
P("")
def randSU2(rng,n):
    v=rng.normal(size=(n,4)); v/=np.linalg.norm(v,axis=1,keepdims=True)
    return v   # (w, vx, vy, vz) uniform on S^3 = Haar on SU(2)
def direct(beta,B,nmc,rng):
    # B: (nB,4) ; average over U0 uniform on S^3 of exp(beta * sum_i (w w_i + v.v_i))
    U=randSU2(rng,nmc)
    w=U[:,0]; vv=U[:,1:]
    s=(w[:,None]*B[None,:,0]).sum(axis=1) + vv@B[:,1:].T
    s=s.sum(axis=1) if s.ndim>1 else s
    # careful: s should be (nmc,) sum over i
    S=(w[:,None]*B[None,:,0]) + (vv@B[:,1:].T)
    S=S.sum(axis=1)
    f=np.exp(beta*S)
    return f.mean(), f.std()/np.sqrt(nmc)
def oned(beta,B,nt=400001):
    W=B[:,0].sum(); V=B[:,1:].sum(axis=0); Vn=np.linalg.norm(V)
    th=np.linspace(0,np.pi,nt)
    s2=np.sin(th/2); c2=np.cos(th/2)
    with np.errstate(divide='ignore',invalid='ignore'):
        arg=beta*s2*Vn
        ratio=np.where(arg<1e-12,1.0,np.sinh(arg)/np.where(arg<1e-12,1.0,arg))
    f=s2**2*np.exp(beta*W*c2)*ratio
    return (2/np.pi)*np.trapezoid(f,th)
rng=np.random.default_rng(11)
P("=== NORMALIZATION CHECK: B_i = identity (w_i=1, v_i=0) => integral must equal exp(nB*beta) ===")
P("  %-8s %-6s %-18s %-18s %-12s"%("beta","nB","1D formula","exp(nB beta)","ratio"))
for nb in (1,3):
    for beta in (1.0,3.0):
        B=np.zeros((nb,4)); B[:,0]=1.0
        o=oned(beta,B)
        P("  %-8.1f %-6d %-18.10e %-18.10e %-12.8f"%(beta,nb,o,np.exp(nb*beta),o/np.exp(nb*beta)))
P("")
P("=== RANDOM B_i : direct MC over U0 vs the 1D formula ===")
P("  %-6s %-4s %-20s %-20s %-12s %-10s"%("beta","nB","direct MC","1D formula","reldiff","MC err"))
for nb in (1,2,3,4):
    B=randSU2(rng,nb)
    for beta in (0.5,1.0,2.0,4.0):
        d,err=direct(beta,B,400000,rng)
        o=oned(beta,B)
        P("  %-6.1f %-4d %-20.12e %-20.12e %-12.3e %-10.3e"%(beta,nb,d,o,(o-d)/d,err))
P("")
P("=== reading ===")
P("  if the normalization check gives ratio=1 exactly, the (2/pi) prefactor and the sin^2 measure are right.")
P("  if the random-B comparisons agree within the MC error, FORK5-R22 sec2 is verified and its [U] closes.")
OUT.close()
