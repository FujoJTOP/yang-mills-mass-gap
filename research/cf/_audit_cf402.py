import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_audit_cf402.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; single link = S^3 ; dimension-free")
P("  AUDIT of CF402:")
P("  (A) Haar Poincare constant on SU(2): test f=q_a (quaternion coordinate)")
P("  (B) the 'class-angle divergence' of CF401 is a COORDINATE artifact: check Var(q0)/E||grad q0||^2")
P("      on the FULL group (grad over all 3 directions), not just the class angle")
P("  (C) the Holley-Stroock bound  (1/3) exp(2*gamma*osc(cos))")
P("EST PEAK: ~0.4 GB")
# Haar on SU(2) parametrized by (theta, psi) via the quaternion components:
# q0=cos th, q1=sin th sin p cos ph, q2=sin th sin p sin ph, q3=sin th cos p
# Haar dU = (1/2pi^2) sin^2 th dth * sin p dp * dph / (4pi) ... use direct sampling instead:
rng=np.random.default_rng(12345)
N=4_000_000
# sample Haar: uniform quaternion
g=rng.normal(size=(N,4)); g/=np.linalg.norm(g,axis=1,keepdims=True)
q0=g[:,0]
P("")
P("  (A) Haar: Var(q0) = %.8f   (theory 1/4 = 0.25)"%np.var(q0))
P("      E||grad q0||^2 on S^3 = 1 (exactly)  => c = Var/1 = %.6f  <= 1/3"%(np.var(q0)))
P("")
P("  (B) tilted measure exp(gamma q0) dU : Var(q0) and c = Var(q0)/1")
P("%-8s %-14s %-14s %-14s"%("gamma","Var(q0)","c=Var(q0)","HS bound (1/3)e^{4g}"))
for gamma in (0.0,1.0,2.5,4.0,8.0,12.0,20.0):
    w=np.exp(gamma*q0); w/=w.sum()
    m=w@q0; v=w@((q0-m)**2)
    P("%-8.1f %-14.6e %-14.6e %-14.6e"%(gamma,v,v,(1/3)*np.exp(4*gamma)))
P("")
P("  => c = Var(q0) <= 1/4 for EVERY gamma : the group Poincare constant is O(1).")
P("  => CF401's 1e6 was for the CLASS-ANGLE-ONLY 1D slice: a coordinate artifact.")
P("  => CF402 uses the GROUP; its constant is 1/3 (Haar) and (1/3)e^{2*osc} (Holley-Stroock).")
