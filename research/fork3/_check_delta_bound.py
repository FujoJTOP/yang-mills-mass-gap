import math
print("EST PEAK: 0.01 GB")
print("=== how strong must the artifact bound be? ===")
print()
print("  honest form:  c_dyn(a) = Phi(g(a)) + Delta(a)")
print("  chain:        a^2 c_dyn = a^2 Phi(g(a)) + a^2 Delta(a)")
print("  if |Phi| <= C:  first term <= C a^2 -> 0  (no condition on Delta's SIZE, only on its a-growth)")
print()
print("  %-22s %-16s %-14s %-8s"%("Delta ~","a^2 Delta ~","-> 0 ?","needed?"))
cases=[("O(a^2)",2),("O(1)",0),("O(ln(1/a))",-1),("O(a^-1)",-1),("O(a^2 ln(1/a))",2),("O(a^-2)",-2),("O(a^-3)",-3)]
for name,p in cases:
    if p==0: val="O(a^2)"
    elif p==2: val="O(a^4)"
    elif p==-1: val="O(a)  or  O(a^2 ln)"
    elif p==-2: val="O(1)"
    else: val="O(a^-1)"
    ok = (p>-2) or (name=="O(ln(1/a))")
    print("  %-22s %-16s %-14s %-8s"%(name,val,"yes" if ok else "NO","-" ))
print()
print("  => the requirement is Delta = o(a^-2), NOT Delta = O(a^2).")
print()
print("  === numerical illustration (a -> 0) ===")
print("  %-10s %-14s %-14s %-14s %-14s"%("a","a^2*a^2","a^2*1","a^2*ln(1/a)","a^2*a^-1"))
for a in [1e-2,1e-4,1e-6,1e-8]:
    L=math.log(1/a)
    print("  %-10.0e %-14.6e %-14.6e %-14.6e %-14.6e"%(a,a**4,a**2,a*a*L,a))
print()
print("  => all of O(a^2), O(1), O(ln), O(a^-1) give a^2*Delta -> 0.")
print("  => only O(a^-2) and worse fail.")
