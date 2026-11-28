import numpy as np
print("EST PEAK: 0.02 GB")
print("=== VERIFY fork3's counterexample to my Step 5 ===")
print()
print("  my Step 5 claimed: for a in (pi/2, pi], g(a) < 0")
print("  g(a) = 1/sin^2 a - 1/a^2")
print()
print("  %-8s %-18s %-18s"%("a","sin^2 a","g(a)"))
for a in (np.pi/2, 2.0, 2.5, 3.0, 3.1, np.pi):
    s=np.sin(a)**2
    g=1/s-1/a**2 if s>0 else np.inf
    print("  %-8.4f %-18.8f %-18.6f"%(a,s,g))
print()
print("  => g is POSITIVE and DIVERGES at a=pi.  Fork3 is right; my Step 5 was a SIGN ERROR.")
print()
print("  my (wrong) reasoning: a^2 > (pi-a)^2 => 1/a^2 < 1/(pi-a)^2 => -1/a^2 > -1/(pi-a)^2")
print("     => g(a) = 1/sin^2(pi-a) - 1/a^2 > 1/sin^2(pi-a) - 1/(pi-a)^2 = g(pi-a) > 0")
print("     => POSITIVE, not negative.")
print()
print("=== so the bound f <= (1/4) g(||x||) is VACUOUS near ||x||=pi ===")
print("  but is f actually large there?")
for X in ([np.pi/2,np.pi/2,np.pi/2,np.pi/2],
          [np.pi/2,np.pi/2,0,0],
          [np.pi/2,0,0,0],
          [3.0,0,0,0]):
    X=np.array(X); S=np.sum(np.sin(X)**2); T=np.sum(X*X)
    print("   x=%-34s S=%-8.4f T=%-8.4f f=%.6f"%(str(X),S,T,(T-S)/(4*S*T)))
print()
print("  === fork3's S>=2 bound ===")
print("  f = (1/S - 1/T)/4 <= 1/(4S) <= 1/8 = 0.125 < 0.1487  whenever S>=2  OK")
print()
print("  === the remaining window S in (1,2) ===")
print("  need: f<=0.1487  <=>  1/T >= 1/S - 0.5947  <=>  T <= 1/(1/S-0.5947)")
for S in (1.0,1.1,1.2,1.3,1.437,1.5,2.0):
    thr=1/(1/S-0.5947152654) if 1/S>0.5947152654 else np.inf
    print("   S=%-6.3f : need T <= %-12.6f   (T max in BZ = pi^2 = %.4f)"%(S,thr,np.pi**2))
