import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_iz_1d_fix.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) group integrals, no lattice -> 4D quantities N/A")
P("")
P("TRUTH:  int dU0 exp(beta*sum_i 1/2 tr(U0 B_i)) ,  U0 Haar on SU(2)")
P("        writing 1/2 tr(U0 B_i) = w w_i + v.v_i ,  U0=(w,v) uniform on S^3")
P("")
P("FORMULA A (FORK5-R22 sec2 as written):  (2/pi) int_0^pi sin^2(t/2) ... dt   [t in 0..pi]")
P("FORMULA B (corrected):                  (2/pi) int_0^pi sin^2(u)   ... du   [u = t/2 in 0..pi]")
P("")
def randSU2(rng,n):
    v=rng.normal(size=(n,4)); v/=np.linalg.norm(v,axis=1,keepdims=True); return v
def direct(beta,B,nmc,rng):
    U=randSU2(rng,nmc); w=U[:,0]; vv=U[:,1:]
    S=(w[:,None]*B[None,:,0])+(vv@B[:,1:].T)
    f=np.exp(beta*S.sum(axis=1))
    return f.mean(), f.std()/np.sqrt(nmc)
def formA(beta,B,nt=400001):
    W=B[:,0].sum(); V=B[:,1:].sum(axis=0); Vn=np.linalg.norm(V)
    t=np.linspace(0,np.pi,nt); s2=np.sin(t/2); c2=np.cos(t/2)
    arg=beta*s2*Vn
    ratio=np.where(arg<1e-12,1.0,np.sinh(np.where(arg<1e-12,1e-30,arg))/np.where(arg<1e-12,1e-30,arg))
    return (2/np.pi)*np.trapezoid(s2**2*np.exp(beta*W*c2)*ratio,t)
def formB(beta,B,nt=400001):
    W=B[:,0].sum(); V=B[:,1:].sum(axis=0); Vn=np.linalg.norm(V)
    u=np.linspace(0,np.pi,nt); s=np.sin(u); c=np.cos(u)
    arg=beta*s*Vn
    ratio=np.where(arg<1e-12,1.0,np.sinh(np.where(arg<1e-12,1e-30,arg))/np.where(arg<1e-12,1e-30,arg))
    return (2/np.pi)*np.trapezoid(s**2*np.exp(beta*W*c)*ratio,u)
from scipy.special import iv
P("=== NORMALIZATION: B_i = 1 (all W=nB, V=0) -> TRUTH = 2 I1(nB beta)/(nB beta) ===")
P("  %-6s %-4s %-18s %-18s %-18s %-10s %-10s"%("beta","nB","truth","formula A","formula B","A/truth","B/truth"))
for nb in (1,3):
    for beta in (1.0,3.0):
        B=np.zeros((nb,4)); B[:,0]=1.0
        a=beta*nb
        tr=2*iv(1,a)/a
        P("  %-6.1f %-4d %-18.10e %-18.10e %-18.10e %-10.6f %-10.6f"%(beta,nb,tr,formA(beta,B),formB(beta,B),formA(beta,B)/tr,formB(beta,B)/tr))
P("")
P("=== RANDOM B_i : MC vs A vs B ===")
rng=np.random.default_rng(11)
P("  %-6s %-4s %-16s %-16s %-16s %-11s %-11s"%("beta","nB","MC","formula A","formula B","A rel","B rel"))
for nb in (1,2,3,4):
    B=randSU2(rng,nb)
    for beta in (0.5,1.0,2.0,4.0):
        d,err=direct(beta,B,600000,rng)
        a=formA(beta,B); b=formB(beta,B)
        P("  %-6.1f %-4d %-16.10e %-16.10e %-16.10e %-11.3e %-11.3e"%(beta,nb,d,a,b,(a-d)/d,(b-d)/d))
P("")
P("=== verdict ===")
P("  formula A is the one written in FORK5-R22 sec2 (t in 0..pi).")
P("  formula B integrates u in 0..pi, i.e. it includes the cos u < 0 half.")
P("  the normalization row decides which one equals the Haar integral.")
OUT.close()
