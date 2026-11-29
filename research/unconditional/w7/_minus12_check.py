import numpy as np
print("EST PEAK: 0.02 GB")
print("=== is there a -12 in C = (Pi_a-Pi_cont)/delta ?  (delta = -(a^2/12) sum p^4) ===")
print()
a=0.1
print("  delta := -(a^2/12) sum p^4   (this IS the denominator, by definition)")
print("  if Pi_a - Pi_cont = A delta (ln p^2 + 1) then C = A (ln p^2 + 1)  -- NO factor -12")
print()
print("  %-10s %-16s %-16s %-16s %-10s"%("t","delta","Pi_a-Pi_cont","C=ratio","A(lnp2+1)"))
for t in (1e-2,3e-3,1e-3):
    p=np.array([1.,1.,1.,1.])*t
    p2=np.sum(p**2); S4=np.sum(p**4)
    ph2=(4/a**2)*np.sum(np.sin(a*p/2)**2)
    delta=-(a**2/12)*S4
    kh=(4/a**2)*np.sum(np.sin(a*p/2)**2)
    diff=kh*np.log(kh)-p2*np.log(p2)
    C=diff/delta
    A=1.0
    print("  %-10.0e %-16.6e %-16.6e %-16.8f %-10.8f"%(t,delta,diff,C,A*(np.log(p2)+1)))
print()
print("  => C = A(ln p^2+1) exactly ; fork3 is RIGHT, my -12 was a typo.")
print()
print("  === and does C converge as a->0 at fixed p0 ? (fork3's Q2 = YES) ===")
p0=np.array([1.,1.,1.,1.])   # |p0|^2 = 4
S4=np.sum(p0**4); p02=np.sum(p0**2)
print("  p0 = (1,1,1,1) : p0^2 = %.4f ; ln p0^2 + 1 = %.8f"%(p02,np.log(p02)+1))
print("  %-12s %-18s"%("a","C(a,p0)"))
for a in (0.2,0.1,0.05,0.025,0.0125):
    kh=(4/a**2)*np.sum(np.sin(a*p0/2)**2)
    diff=kh*np.log(kh)-p02*np.log(p02)
    delta=-(a**2/12)*S4
    print("  %-12.4f %-18.8f"%(a,diff/delta))
print()
print("  => converges to ln(4)+1 = %.6f  (fork3's numbers 2.38588... -> 2.38629 match)"%(np.log(4)+1))
print()
print("  === BUT: is Phi_p0(g) := c_dyn(a(g),p0) actually C-infinity at g=0 ? ===")
print("  c_dyn(beta,p0) is analytic in beta ; but beta = 4/g^2")
print("  => Phi(g) = c_dyn(4/g^2, p0) and g->0 means beta->infinity")
print("  => Phi is C-infinity at g=0 ONLY IF c_dyn has an asymptotic expansion at beta=infinity")
print("  => that is exactly the statement (G) is about.  So L2 is NOT free.")
