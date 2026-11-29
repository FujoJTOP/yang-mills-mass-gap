import numpy as np, math
print("EST PEAK: 0.01 GB")
print("=== 1) check fork2's -12A constant ===")
print()
print("  definition: C := (Pi_a - Pi_cont) / (-(a^2/12) sum p^4)")
print("  write delta := -(a^2/12) sum p^4  (so denominator = delta)")
print("  model: Pi_a - Pi_cont = A*delta*(ln p^2 + 1)")
print("  => C = A*delta*(ln p^2+1)/delta = A*(ln p^2+1)")
print("  => fork2's '-12A*(ln p^2+1)' has an extra factor -12")
print()
a=0.1
print("  numeric (A=1, a=%g, p=(t,t,t,t)):"%a)
print("  %-10s %-14s %-14s %-14s %-14s"%("t","C","A(ln p^2+1)","-12A(ln p^2+1)","ratio C/A(..)"))
for t in [1e-1,1e-2,1e-3]:
    p2=4*t*t; sp4=4*t**4
    delta=-(a*a/12)*sp4
    # model Pi = A p^2 ln p^2 with A=1, on lattice: Pi_a = A*phat^2*ln(phat^2)
    A=1.0
    phat2=p2+delta
    Pa=A*phat2*math.log(phat2); Pc=A*p2*math.log(p2)
    C=(Pa-Pc)/delta
    print("  %-10.0e %-14.8f %-14.8f %-14.8f %-14.8f"%(t,C,math.log(p2)+1,-12*(math.log(p2)+1),C/(math.log(p2)+1)))
print()
print("  => C = A(ln p^2+1), NOT -12A(ln p^2+1). fork2 has a -12 slip.")
print()
print("=== 2) does Phi_{p0} exist if p0 is DECLARED fixed? ===")
print()
print("  c_dyn(a,p0) := C(a,p0) with p0 a FIXED physical momentum")
print("  as a -> 0 with p0 fixed:  a*p0 -> 0, the lattice artifact -> the O(a^2) term")
print("  => c_dyn(a,p0) is a well-defined function of a (hence of g(a))")
print("  => Phi_{p0}(g) := c_dyn(a(g), p0) EXISTS by declaration + continuity")
print("  => Q2 (does Phi exist?) = YES, provided p0 is declared")
print()
print("  %-12s %-14s %-14s"%("a","C(a,p0=1) model","C(a,p0=0.5)"))
for a in [1e-1,5e-2,2e-2,1e-2,5e-3]:
    out=[]
    for p0 in [1.0,0.5]:
        p2=p0*p0*4; sp4=4*p0**4
        delta=-(a*a/12)*sp4
        phat2=p2+delta
        C=(phat2*math.log(phat2)-p2*math.log(p2))/delta
        out.append(C)
    print("  %-12.0e %-14.8f %-14.8f"%(a,out[0],out[1]))
print()
print("  => C(a,p0) is finite for each a and converges as a->0 (to A(ln p0^2+1))")
print("  => Phi_{p0} exists. The gap is its GROWTH (L3), not its existence.")
