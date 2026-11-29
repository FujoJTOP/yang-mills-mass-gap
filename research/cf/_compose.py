import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_compose.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): scalar bookkeeping, no lattice -> 4D quantities N/A")
P("QUESTION: does a per-step bound  lambda_{n+1} >= delta*lambda_n  compose to (I3f) ?")
P("")
P("(I3f) needs  lambda_N / b^{2N} -> lambda_inf > 0 ,  i.e.  lambda_N ~ b^{2N} lambda_0.")
P("If each step only guarantees lambda_{n+1} >= delta*lambda_n, then lambda_N >= delta^N lambda_0.")
P("With N = ln(1/a)/ln(b) steps and b=2:")
lnb=np.log(2.0)
for delta in (0.999,0.95,0.9,0.854,0.8,0.5):
    # lambda_N = delta^N lambda_0, and a = b^{-N}
    # express as a power of a:  delta^N = a^p with p = -ln(delta)/ln(b)
    p=-np.log(delta)/lnb
    P("   delta=%.3f : lambda_N ~ a^{%.4f}   (needed: a^{-2}, i.e. p = -2)"%(delta,p))
P("")
P("=== the toy's actual margin (CF102 data at the vacuum) ===")
rows=[(0.0,2.000000,2.000000,0.000000),(0.5,2.287831,2.427000,0.139169),
      (2.0,6.078140,7.116101,1.037961),(5.0,15.801786,17.954555,2.152769),
      (20.0,63.470064,71.524767,8.054703),(50.0,158.636034,178.574223,19.938189)]
P("   %-8s %-14s %-14s %-10s %-10s"%("gamma","G''(x_*)","Var/G''","Var/E[d2]","delta_eff"))
for g,Gpp,Ed2,var in rows:
    P("   %-8.2f %-14.6f %-14.6f %-10.6f %-10.6f"%(g,Gpp,var/Gpp if Gpp>0 else float('nan'),
                                                     var/Ed2 if Ed2>0 else float('nan'),
                                                     Gpp/Ed2 if Ed2>0 else float('nan')))
P("")
P("=== VERDICT ===")
P("   delta_eff = G''/E[d2F] is 0.854 (gamma=2) down to 0.888 (gamma=50).")
P("   Composing delta_eff over N steps gives lambda_N ~ a^p with p ~ 0.16-0.23.")
P("   (I3f) needs p = -2 (lambda_N ~ a^{-2}).")
P("   => 'ratio < 1' is NOT sufficient: it composes to a POSITIVE POWER of a, not a^{-2}.")
P("   => the needed per-step condition is GROWTH:  lambda_{n+1} >= b^2 lambda_n (1-o(1)),")
P("      i.e. the recursion must be evaluated at ZERO MOMENTUM and must grow by b^2.")
OUT.close()
