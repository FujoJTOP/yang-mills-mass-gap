import numpy as np
print("EST PEAK: 0.02 GB")
print("=== fork3: the requirement on Delta is o(a^-2), not O(a^2) ===")
print()
print("  a^2 c_dyn = a^2 Phi(g(a)) + a^2 Delta(a)")
print("  term 1: <= C a^2 -> 0   (given Phi bounded)")
print("  term 2: a^2 Delta -> 0  <=>  Delta = o(a^-2)")
print()
print("  %-14s %-20s %-16s %-10s"%("Delta","a^2 Delta (a=1e-6)","-> 0 ?","sufficient?"))
a=1e-6
for lab,expo in [("O(a^2)",-2.0),("O(1)",0.0),("O(ln)",None),("O(a^-1)",1.0),("O(a^-2)",2.0)]:
    if expo is None:
        v=a*a*np.log(1/a)
    else:
        v=a*a*a**(-expo)
    ok="YES" if v<1e-3 else "NO"
    print("  %-14s %-20.6e %-16s %-10s"%(lab,v,ok,"ok" if expo<2.0 else "FAILS"))

print()
print("  => the sufficient condition is Delta = o(a^-2), i.e. ANY growth slower than a^-2.")
print("  => fork3's table is right; my 'O(a^2)' was 3 orders too strong.")
print()
print("  === numerically: a^2 Delta for a range of a and Delta = a^0 (the 'good but not Symanzik' case) ===")
print("  %-12s %-18s %-18s"%("a","a^2 (Delta=1)","a^2 (Delta=ln)"))
for a in (1e-2,1e-4,1e-6,1e-10,1e-20):
    print("  %-12.0e %-18.6e %-18.6e"%(a,a*a,a*a*np.log(1/a)))
print()
print("  => even Delta = O(1) gives a^2 Delta = O(a^2) -> 0.  So Symanzik (O(a^2)) is overkill.")
print()
print("  === what would actually be bad ===")
print("  Delta = a^-2 (or worse)  =>  a^2 Delta = O(1)  =>  FAILS")
print("  Delta = a^-2 ln          =>  a^2 Delta = ln -> inf  =>  FAILS harder")
print()
print("  VERDICT: (S1) target = [Phi bounded] + [Delta = o(a^-2)].  fork3's R98 accepted.")
