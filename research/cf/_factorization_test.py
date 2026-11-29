import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_factorization_test.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
from scipy.special import iv
P("dimcheck (CLAUDE.md 7.7): pure SU(2) group integrals, no lattice -> 4D quantities N/A")
P("")
P("TEST: does  K = prod_x K(W_x,V_x)  hold ?   (FORK5-R24 sec1 calls this [T])")
P("")
P("Model: d_s=1, L=2 sites, periodic. Spatial links both times (a_x, b_x), U0 variables u_0,u_1.")
P("  U_P(x) = a_x * u_{x+1} * b_x^{-1} * u_x^{-1}")
P("  K = int du_0 du_1 exp( beta * sum_x 1/2 tr U_P(x) )")
P("")
P("Take the TRIVIAL case a_x = b_x = 1 (all spatial links identity):")
P("  U_P(x) = u_{x+1} u_x^{-1}  =>  K = int dg exp(2 beta * 1/2 tr g) with g = u_1 u_0^{-1}")
P("  and  int dg exp(c * 1/2 tr g) = 2 I_1(c)/c   (SU(2) Haar)")
P("  => K_true = 2 I_1(2 beta)/(2 beta) = I_1(2 beta)/beta")
P("")
P("Product prediction: each site contributes the SINGLE-site integral with W=1,V=0:")
P("  K_single = 2 I_1(beta)/beta   =>  K_prod = [2 I_1(beta)/beta]^2")
P("")
P("  %-8s %-20s %-20s %-12s"%("beta","K_true","K_prod","ratio"))
for beta in (0.5,1.0,2.0,4.0):
    Kt=iv(1,2*beta)/beta
    Kp=(2*iv(1,beta)/beta)**2
    P("  %-8.2f %-20.12e %-20.12e %-12.6f"%(beta,Kt,Kp,Kp/Kt))
P("")
P("=== independent MC check of K_true and K_prod ===")
def randSU2(rng,n):
    v=rng.normal(size=(n,4)); v/=np.linalg.norm(v,axis=1,keepdims=True); return v
def mul(q1,q2):
    w1,x1,y1,z1=q1[...,0],q1[...,1],q1[...,2],q1[...,3]
    w2,x2,y2,z2=q2[...,0],q2[...,1],q2[...,2],q2[...,3]
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2,
                     w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2,
                     w1*z2+x1*y2-y1*x2+z1*w2],axis=-1)
def inv(q):
    r=q.copy(); r[...,1:]*=-1; return r
rng=np.random.default_rng(5)
nmc=400000
P("  %-8s %-20s %-20s %-20s"%("beta","MC K_true","formula","MC K_single^2"))
for beta in (1.0,2.0):
    u0=randSU2(rng,nmc); u1=randSU2(rng,nmc)
    g=mul(u1,inv(u0))
    s=0.5*2*g[...,0]            # 1/2 tr(g)+1/2 tr(g^-1) = 2*(1/2 tr g) = w
    Kt=np.exp(beta*s).mean()
    Ks=np.exp(beta*(0.5*2*(u0[...,0]))).mean()   # single-site with W=1: exp(beta*w)
    P("  %-8.1f %-20.12e %-20.12e %-20.12e"%(beta,Kt,iv(1,2*beta)/beta,Ks**2))
P("")
P("=== verdict ===")
P("  if K_true != K_prod for the TRIVIAL-link configuration, the per-site factorization is false.")
P("  that configuration has maximal symmetry, so no choice of (W_x,V_x) can rescue the product form.")
OUT.close()
