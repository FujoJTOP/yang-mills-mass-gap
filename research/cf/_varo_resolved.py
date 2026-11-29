import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_varo_resolved.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure combinatorics / scalar algebra, no lattice exponentiation")
P("RESOLVE the CF109 sec2 discrepancy with the EXACT symmetric-sum relation")
P("")
P("correct relation: each of the 24 rows contributes the same [Var + sum over its 23 partners]")
P("   => sum_{A,B} Cov = 24 * Var * [1 + sum_partners(Cov/Var)]")
P("   => Var(O)/Var(q) = (1/24) * [1 + sum_partners]     <-- 1/24, NOT 1/576")
P("")
n1,n2,n0=8,2,13
c1,c2=2.41403187e-01, 4.99544261e-01
r=1.7685223627e-05/1.0599262334e-04
P("  measured Var(O)/Var(q) = %.10f"%r)
P("  partners: k=1 -> %d (%.8f), k=2 -> %d (%.8f), k=0 -> %d (range [%.6e, %.6e])"%(n1,c1,n2,c2,n0,1.49307032e-04,3.43591478e-02))
s12=n1*c1+n2*c2
P("  sum over k=1,k=2 partners = %.10f"%s12)
req=24*r-1.0-s12
P("")
P("  required sum_{k=0} = %.10f"%req)
P("  => mean over 13 = %.10f"%(req/n0))
lo=n0*1.49307032e-04; hi=n0*3.43591478e-02
P("  if all 13 at min : %.10f"%lo)
P("  if all 13 at max : %.10f"%hi)
P("  required inside [min_all,max_all] ? %s"%("YES" if lo<=req<=hi else "NO"))
P("")
P("=== what CF109 sec3 wrongly used ===")
P("  CF109 wrote Var(O)/Var(q) = (1/576)[96 + 17.38 + 480*c0]")
P("  prefactor 1/576 with 576 counted as link/partner incidences -- inconsistent.")
P("  correct: prefactor 1/24 with 23 partners per row.")
tot="  redoing that way gives c0 = %.4f (POSITIVE), not -0.036."%(req/n0)
P(tot)
P("  => the negative sign in CF109 was an artifact of the wrong prefactor.")
P("")
P("=== verdict ===")
P("  Var(O) is FULLY accounted for by the CF90 values: k=1,k=2 exact + small POSITIVE k=0 mean.")
P("  mean = %.6f lies inside the measured spread [1.49e-04, 3.44e-02]."%(req/n0))
P("  => CF55/CF90 CONFIRMED. CF109 sec2-sec3 retracted.")
OUT.close()
