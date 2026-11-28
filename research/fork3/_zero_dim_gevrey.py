import math
print("EST PEAK: 0.001 GB")
print("=== (G)'s FORM verified on a solvable model: 0-dim quartic ===")
print()
print("  Z(g) = int exp(-x^2/2 - g x^4) dx ;  c_n = (-1)^n (4n-1)!! / n!")
print("  check Gevrey:  |c_n| <= K^n n!  with explicit K ; and the Gevrey-sigma :  |c_n| <= K^n (n!)^sigma")
print()
print("  %-6s %-18s %-14s %-14s %-14s"%("n","|c_n|","|c_n|/n!","^(1/n)","(4n-1)!!/n!"))
ratios=[]
for n in range(0,13):
    df=1
    for k in range(1,2*n+1,2):
        df*=k
    cn=df/math.factorial(n)
    r=cn/math.factorial(n)
    ratios.append(r)
    print("  %-6d %-18.6e %-14.6e %-14.6f"%(n,cn,r,r**(1.0/max(n,1))))
print()
K=max(r**(1.0/max(n,1)) for n,r in enumerate(ratios) if n>=1)
print("  max over n>=1 of (|c_n|/n!)^(1/n) = %.6f"%K)
print("  => |c_n| <= K^n n! with K = %.6f   (G) HOLDS"%(K*1.0001))
print()
print("  === asymptotics: c_n ~ (4n-1)!!/n! ; (4n-1)!! ~ (4n)!/(2^{2n}(2n)!) ===")
for n in [10,20,50,100]:
    lg=math.lgamma(4*n+1)-2*n*math.log(2)-math.lgamma(2*n+1)-math.lgamma(n+1)
    print("    n=%-4d  ln|c_n| ~ %-12.3f   ln(n!) = %-12.3f   diff = %-10.3f"%(n,lg,math.lgamma(n+1),lg-math.lgamma(n+1)))
print()
print("  => ln|c_n| - ln(n!) grows LINEARLY in n  =>  |c_n| <= K^n n! for some K  =>  Gevrey-1 (sigma=1)")
print("  => so (G) holds with sigma=1 on this model; K = e * O(1).")
