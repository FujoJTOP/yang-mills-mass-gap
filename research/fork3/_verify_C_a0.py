import numpy as np, math
print("EST PEAK: 0.01 GB")
print("=== verify fork2: does C(a,p) = (Pi_a-Pi_cont)/(-a^2/12 sum p^4) diverge as p->0? ===")
print()
print("  model self-energy: Pi(p) = p^2 ln(p^2)   (the p^2 ln p^2 structure)")
print("  lattice: Pi_a = phat^2 ln(phat^2), phat^2 = p^2 + delta, delta = -(a^2/12) sum p^4")
print()
a=0.1
print("  a=%g ; p=(t,t,t,t) so p^2=4t^2, sum p^4=4t^4, delta=-(a^2/12)*4t^4"%(a))
print()
print("  %-10s %-14s %-16s %-16s %-14s"%("t","p^2","delta","C(a,p)","ln(p^2)+1"))
for t in [1e-1,1e-2,1e-3,1e-4,1e-5]:
    p2=4*t*t
    sp4=4*t**4
    delta=-(a*a/12)*sp4
    phat2=p2+delta
    if phat2<=0: continue
    Pa=phat2*math.log(phat2)
    Pc=p2*math.log(p2)
    C=(Pa-Pc)/delta if abs(delta)>0 else float('nan')
    print("  %-10.0e %-14.6e %-16.6e %-16.10f %-14.10f"%(t,p2,delta,C,math.log(p2)+1))
print()
print("  => C(a,p) tracks ln(p^2)+1 and DIVERGES as p->0 : fork2 RIGHT, my 1/12 was WRONG")
print()
print("  === my R88 error: I wrote Pi_a ~ phat^2 ln phat^2 but then used p^2 ln phat^2 ===")
print("      (dropped the phat^2 -> p^2 substitution outside the log)")
print("      correct: (p^2+d)(ln p^2 + d/p^2) - p^2 ln p^2 = d(1+ln p^2) + O(d^2/p^2)")
print("      => C = 1+ln p^2, not 1/12")
