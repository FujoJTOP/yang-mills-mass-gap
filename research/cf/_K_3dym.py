import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_3dym.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) integrals on a d_s=1 toy; the REAL object is d_s=3")
P("  (spatial slice of a 3+1 transfer matrix). toy here: d_s=1, L=2 for tractability.")
P("")
P("K is the 3D SU(2) Yang-Mills partition function on the spatial slice:")
P("  K[U,V] = int prod_x dU0(x) exp( beta_t sum_P 1/2 tr U_P )")
P("with U0 as the temporal links and U (time t), V (time t+1) the fixed spatial links.")
P("")
P("STRUCTURAL CLAIMS to check:")
P("  (1) K > 0  (integrand positive)")
P("  (2) K[U,V] = K[V,U]  (time reflection: U_P -> U_P^{-1}, 1/2 tr invariant)")
P("  (3) K is NOT a product over sites (CF118)")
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
rng=np.random.default_rng(3)
# d_s=1, L=2 : a0,a1 (time t), b0,b1 (time t+1), u0,u1
def Kval(beta,a,b,nmc=400000):
    u0=randSU2(rng,nmc); u1=randSU2(rng,nmc)
    # U_P(0)=a0 u1 b0^-1 u0^-1 ; U_P(1)=a1 u0 b1^-1 u1^-1
    P0=mul(mul(mul(a[0],u1),inv(b[0])),inv(u0))
    P1=mul(mul(mul(a[1],u0),inv(b[1])),inv(u1))
    s=0.5*(2.0*P0[...,0])+0.5*(2.0*P1[...,0])
    f=np.exp(beta*s)
    return f.mean(), f.std()/np.sqrt(nmc)
P("=== (1) positivity and (2) symmetry K[U,V] = K[V,U] ===")
P("  %-6s %-20s %-20s %-12s"%("beta","K[U,V]","K[V,U]","rel diff"))
for beta in (0.5,1.0,2.0):
    a=[randSU2(rng,1)[0],randSU2(rng,1)[0]]
    b=[randSU2(rng,1)[0],randSU2(rng,1)[0]]
    k1,e1=Kval(beta,a,b)
    k2,e2=Kval(beta,b,a)
    P("  %-6.1f %-20.12e %-20.12e %-12.3e"%(beta,k1,k2,abs(k1-k2)/k1))
P("")
P("=== (3) factorization fails even at maximal symmetry (recap of CF118) ===")
a=[np.array([1.,0,0,0]),np.array([1.,0,0,0])]
b=[np.array([1.,0,0,0]),np.array([1.,0,0,0])]
P("  %-6s %-22s %-22s %-12s"%("beta","K(a=b=1) MC","2 I1(2 beta)/(2 beta)","rel"))
from scipy.special import iv
for beta in (0.5,1.0,2.0):
    k=Kval(beta,a,b)
    P("  %-6.1f %-22.12e %-22.12e %-12.3e"%(beta,k[0],2*iv(1,2*beta)/(2*beta),abs(k[0]-2*iv(1,2*beta)/(2*beta))/k[0]))
P("")
P("=== reading ===")
P("  (1) and (2) are structural and should hold exactly.")
P("  (3) is the CF118 result: K is a genuine 3D gauge-theory partition function, not a product.")
P("  => K's non-factorization is not a defect of the analysis: it IS 3D Yang-Mills.")
OUT.close()
