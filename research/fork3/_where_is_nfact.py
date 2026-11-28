import math
print("EST PEAK: 0.01 GB")
print("=== where does the n! in (G) come from? ===")
print()
print("  phi^4-like: c_n ~ [ (4n-1)!! / n! ] * (1/16pi^2)^n")
print("    first factor = pairings/labeling ~ n^n * K0^n")
print("    second factor = loop suppression")
print()
print("  %-5s %-14s %-14s %-16s %-14s"%("n","(4n-1)!!/n!","x(16pi^2)^-n","c_n_est/n!","ratio^(1/n)"))
log_ratio=[]
for n in range(1,26):
    df=1
    for k in range(1,4*n,2): df*=k
    pair=df/math.factorial(n)
    loop=(1/(16*math.pi**2))**n
    cn=pair*loop
    ratio=cn/math.factorial(n)
    log_ratio.append(math.log(ratio)/n)
    if n in (1,2,4,8,12,16,20,25):
        print("  %-5d %-14.6e %-14.6e %-16.6e %-14.6f"%(n,pair,loop,ratio,ratio**(1.0/n)))
print()
K=math.exp(max(log_ratio))
print("  max over n<=25 of (c_n_est/n!)^(1/n) = %.6f  => K_est ~ %.4f"%(math.exp(max(log_ratio)),K))
print()
print("  analytic: ln[(4n-1)!!/n!] ~ n[ln n + ln(16/e)]  (computed: 16/e = %.4f)"%(16/math.e))
print("  add loop: -n ln(16 pi^2) = -n*%.4f"%(math.log(16*math.pi**2)))
print("  => ln c_n ~ n ln n + n[ln(16/e) - ln(16 pi^2)] = n ln n - n(1 + ln(pi^2))")
print("     ln(pi^2) = %.4f  =>  ln c_n ~ n ln n - 3.29 n"%(math.log(math.pi**2)))
print()
print("  ln(n!) ~ n ln n - n  =>  ln(c_n/n!) ~ -2.29 n  =>  K = e^{-2.29} = %.4f"%(math.exp(-2.29)))
print()
print("  === check numerically ===")
for n in [10,20,50]:
    df=1
    for k in range(1,4*n,2): df*=k
    pair=df/math.factorial(n)
    cn=pair*(1/(16*math.pi**2))**n
    print("    n=%-4d  ln(c_n/n!) = %-10.4f   /n = %-8.4f"%(n,math.log(cn/math.factorial(n)),math.log(cn/math.factorial(n))/n))
