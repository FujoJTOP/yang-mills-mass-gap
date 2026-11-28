import numpy as np
print("EST PEAK: 0.01 GB")
print("=== can (I1) be weakened from Gevrey-1 to 'Gevrey-s for some finite s'? ===")
print()
print("  setup: c_art = sum_n c_n g^{2n} with |c_n| <= C A^n (n!)^s   (Gevrey-s)")
print("  optimal truncation at n* ~ (1/(A g^2))^{1/s}  gives remainder")
print("     R ~ exp( -c / g^{2/s} )")
print("  with g^2 ~ 1/(8 b0 L), L=ln(1/a):")
print("     R ~ exp( -c' L^{1/s} )")
print()
print("  we need  a^2 * R -> 0.  Since a^2 = exp(-2L) and R = exp(-c' L^{1/s}):")
print("     a^2 R = exp( -2L - c' L^{1/s} ) -> 0   for EVERY finite s>0")
print()
L=np.linspace(1,60,7)
print("  %-8s %-14s %-14s %-14s %-14s"%("L","s=1","s=2","s=3","s=10"))
cp=0.1
for l in L:
    row=[]
    for s in (1,2,3,10):
        val=np.exp(-2*l)*np.exp(-cp*l**(1.0/s))
        row.append(val)
    print("  %-8.1f %-14.3e %-14.3e %-14.3e %-14.3e"%(l,*row))
print()
print("  => a^2 R -> 0 for all these s.  Even s=10 works (slowly).")
print()
print("  === and the series itself, at fixed a, needs n* terms ===")
print("  n* ~ (1/(A g^2))^{1/s} ~ (8 b0 L / A)^{1/s}")
for s in (1,2,3):
    print("   s=%d : n*(L=30) ~ %.2f"%  (s,(8*0.046438875836*30/1.0)**(1.0/s)))
print()
print("  CONCLUSION: (I1) is implied by  { c_n is Gevrey-s for SOME finite s },")
print("  which is WEAKER than fork3 R19's implicit Gevrey-1 requirement.")
print("  For s=2 the remainder is exp(-c' sqrt(L)), still -> 0, and a^2*R -> 0.")
