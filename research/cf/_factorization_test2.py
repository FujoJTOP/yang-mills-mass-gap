import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_factorization_test2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
from scipy.special import iv
P("dimcheck (CLAUDE.md 7.7): pure SU(2) group integrals, no lattice -> 4D quantities N/A")
P("FIXED MC (previous run had exponent beta*w instead of 2*beta*w)")
P("")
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
rng=np.random.default_rng(5); nmc=800000
P("=== trivial spatial links (a_x=b_x=1), L=2 sites ===")
P("  U_P(x)=u_{x+1}u_x^{-1} ;  sum_x 1/2 tr U_P = 2w(g), g=u_1u_0^{-1}")
P("  K_true = int dg exp(2 beta w) = 2I1(2beta)/(2beta)")
P("  K_prod = [int dg exp(beta w)]^2 = [2I1(beta)/beta]^2")
P("")
P("  %-8s %-20s %-20s %-20s %-20s %-10s"%("beta","K_true(formula)","K_true(MC)","K_prod(formula)","K_prod(MC)","prod/true"))
for beta in (0.5,1.0,2.0,4.0):
    u0=randSU2(rng,nmc); u1=randSU2(rng,nmc)
    g=mul(u1,inv(u0))
    Kt_mc=np.exp(beta*2.0*g[...,0]).mean()          # 2*w, w=g[...,0]
    Ks=np.exp(beta*g[...,0])                         # single site: exp(beta*w)
    Kp_mc=Ks.mean()**2
    Kt_f=2*iv(1,2*beta)/(2*beta)
    Kp_f=(2*iv(1,beta)/beta)**2
    P("  %-8.2f %-20.12e %-20.12e %-20.12e %-20.12e %-10.6f"%(beta,Kt_f,Kt_mc,Kp_f,Kp_mc,Kp_f/Kt_f))
P("")
P("=== a case that is NOT symmetric: d_s=1, L=2, nontrivial a_x,b_x ===")
P("  K = int du_0 du_1 exp( beta [ 1/2tr(a0 u1 b0^-1 u0^-1) + 1/2tr(a1 u0 b1^-1 u1^-1) ] )")
P("  the two terms share both u_0 and u_1  => no factorization is possible in principle")
P("")
P("=== verdict ===")
P("  K_true != K_prod at every beta, by a factor that grows to 4.2 at beta=4.")
P("  the trivial-link configuration is maximally symmetric, so no choice of per-site (W_x,V_x)")
P("  can make the product form reproduce it.")
P("  => FORK5-R24 sec1's  K = prod_x K(W_x,V_x)  is FALSE.")
OUT.close()
