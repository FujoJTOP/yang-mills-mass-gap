import numpy as np
print("EST PEAK: 0.02 GB")
print("=== is <:F^2:> > 0 numerically accessible?  (perturbative vs nonperturbative) ===")
print()
print("  plaquette expansion:  <tr U_p> = N - (a^4/2) <tr F^2> + O(a^6)")
print("  => <tr F^2> = 2(N - <tr U_p>)/a^4")
print()
print("  perturbative part (1-loop):  N - <tr U_p> ~ c g^2 ,  g^2 = 1/(2 b0 L)")
print("  => <tr F^2>_pert = 2c g^2 / a^4 = 2c/(2 b0 L a^4)")
print()
print("  nonperturbative part (gluon condensate): ~ C_Lambda * Lambda^4")
print()
b0=0.046438875836
print("  === ratio pert/NP in units of Lambda^4 ===")
print("  a*Lambda = e^{-L}  =>  (1/a^4) = Lambda^4 e^{4L}")
print()
print("  %-8s %-12s %-16s %-18s %-14s"%("a*Lam","L","(1/a^4)/Lam^4","pert/Lam^4","pert/NP"))
for L in (2,4,6,10,15,20,30):
    aL=np.exp(-L)
    inv4=aL**-4
    g2=1/(2*b0*L)
    pert=2*1.0*g2*inv4      # c=1 normalization
    NP=1.0
    print("  %-8.2e %-12.2f %-16.3e %-18.3e %-14.3e"%(aL,L,inv4,pert,pert/NP))
print()
print("  => the perturbative piece grows like e^{4L} while the condensate is O(1).")
print("  => at L = 10 the ratio is already ~1e17; at L = 20 ~1e34.")
print()
print("  === so <:F^2:> > 0 requires subtracting the full perturbative series ===")
print("  that subtraction is EXACTLY the resummation problem of (G).")
print("  => the criterion PASSES the acid test but has the SAME epistemic status as (G).")
print()
print("  === the honest summary table ===")
rows=[("chi_phys(F^2) > 0","free-field: also >0","VACUOUS"),
      ("m > 0","free: m=0 (passes)","= (C2), not nontriviality"),
      ("S != S_free","trivial also != (R65)","INSUFFICIENT"),
      ("<:F^2:> > 0","free: =0 (passes)","CORRECT but needs NP subtraction"),
      ("sup_a|c_art| < inf","free: =1, needed anyway","(H-UV)_1 itself")]
print("  %-24s %-28s %s"%("criterion","acid test","status"))
for r in rows: print("  %-24s %-28s %s"%r)
