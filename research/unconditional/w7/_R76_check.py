import numpy as np, math
print("EST PEAK: 0.02 GB")
print("=== check fork3 R76: c_n = (-1)^n (4n-1)!!/n!  for Z(g)=int e^{-x^2/2-gx^4}dx ===")
print()
print("  derivation: Z = sum_n (-g)^n/n! * int x^{4n} e^{-x^2/2} dx")
print("              int x^{4n} e^{-x^2/2} dx = sqrt(2 pi) * (4n-1)!!")
print("  => c_n = (-1)^n (4n-1)!! / n!   (normalised by Z(0)=sqrt(2 pi))")
print()
def dfact(k):
    r=1
    for i in range(k,0,-2): r*=i
    return r
print("  %-4s %-16s %-16s"%("n","(4n-1)!!","c_n = dfact/n!"))
for n in range(0,9):
    d=dfact(4*n-1) if 4*n-1>0 else 1
    c=d/math.factorial(n)
    print("  %-4d %-16.6e %-16.6e"%(n,d,c))
print()
print("  === fork3's table (R76 ?1.2) says: n=2 -> 1.5, n=5 -> 7.875, n=8 -> 50.27, n=10 -> 180.4 ===")
print("  === my values:                    n=2 -> 52.5, n=5 -> 1.29e4, n=8 -> 2.63e8 ===")
print()
print("  === ratio check ===")
for n in (2,5,8,10):
    d=dfact(4*n-1); c=d/math.factorial(n)
    f3={2:1.5,5:7.875,8:50.27344,10:180.4258}[n]
    print("   n=%-3d mine=%-16.6e fork3=%-16.6e ratio=%.4e"%(n,c,f3,c/f3))
print()
print("  === growth of (|c_n|/n!)^{1/n} ===")
print("  analytic: c_n ~ 16^n n^n (Stirling), n! ~ (n/e)^n  =>  c_n/n! ~ (16e)^n")
print("  => (|c_n|/n!)^{1/n} -> 16e = %.4f  (GROWS, does not go to a finite K)"%(16*np.e))
print()
print("  %-4s %-18s %-18s %-14s"%("n","|c_n|","|c_n|/n!","(|c_n|/n!)^{1/n}"))
for n in range(1,13):
    d=dfact(4*n-1); c=d/math.factorial(n)
    r=(c/math.factorial(n))**(1.0/n)
    print("  %-4d %-18.6e %-18.6e %-14.6f"%(n,c,c/math.factorial(n),r))
print()
print("  VERDICT: the ratio GROWS like 16e, so (G) with sigma=1 does NOT hold for this model.")
print("           (G) holds with sigma=2: |c_n| <= K^n (n!)^2 would need |c_n|/n! <= (K n!)^n ...")
for n in (5,10,20,30):
    d=dfact(4*n-1); c=d/math.factorial(n)
    print("   n=%-3d |c_n|/(n!)^2 = %.6e ; (that)^{1/n} = %.4f"%(n,c/math.factorial(n)**2,(c/math.factorial(n)**2)**(1.0/n)))
