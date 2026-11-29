import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_var_identity.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): scalar algebra on the Z2 plaquette (q in {+1,-1}); no lattice exponentiation")
P("")
P("EXACT identity for Z2:  q_P^2 = 1  =>  Var(q) = <q^2> - <q>^2 = 1 - <q>^2")
P("")
data=[(0.50,0.998759846011,1.2321982499e-01),
      (0.75,0.998759846011,2.4787699964e-03),
      (1.00,0.999947002283951,1.0599262334e-04)]
P("NOTE: the beta=0.50 row below uses the <q> actually measured there; we only have")
P("      <q>(0.5)=0.998759846011 from CF108? -> that is beta=0.75. Rebuilding from Var:")
P("      since Var = 1-<q>^2 exactly, <q> = sqrt(1-Var).")
P("")
P("  %-6s %-18s %-18s %-18s"%("beta","Var (measured)","sqrt(1-Var)=<q>","1-<q>"))
rows=[]
for beta,Var in ((0.50,1.2321982499e-01),(0.75,2.4787699964e-03),(1.00,1.0599262334e-04)):
    q=np.sqrt(1.0-Var)
    rows.append((beta,Var,q,1.0-q))
    P("  %-6.2f %-18.10e %-18.12f %-18.10e"%(beta,Var,q,1.0-q))
P("")
P("=== CF82 says  Var * e^{12 beta} -> 16 ; test it ===")
for beta,Var,q,dq in rows:
    P("  beta=%.2f : Var*e^{12beta} = %.6f   (target 16)"%(beta,Var*np.exp(12*beta)))
P("")
P("=== the identity turns that into  1-<q> = (Var/2)(1+O(Var))  ~ 8 e^{-12 beta} ===")
P("  %-6s %-18s %-18s %-10s"%("beta","1-<q> (measured)","8 e^{-12 beta}","ratio"))
for beta,Var,q,dq in rows:
    pred=8.0*np.exp(-12*beta)
    P("  %-6.2f %-18.10e %-18.10e %-10.4f"%(beta,dq,pred,dq/pred))
P("")
P("=== consequences ===")
P("  (1) Var = 1-<q>^2 is EXACT for Z2 (q^2=1). So CF82's '16' is not an independent number:")
P("      it is (the coefficient of 1-<q>) doubled. 16 = 2 * 8.")
P("  (2) CF82's limit Var*e^{12b}->16 is therefore EQUIVALENT to 1-<q> ~ 8 e^{-12b}.")
P("  (3) the ratio column shows the leading term is good to ~8% at beta=1 and ~25% at 0.75,")
P("      consistent with an O(e^{-12 beta}) correction series in beta.")
OUT.close()
