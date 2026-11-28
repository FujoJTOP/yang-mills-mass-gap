import math
print("EST PEAK: 0.05 GB")
print("=== check fork2's claim: for Gevrey-sigma, is the series bounded? ===")
print()
print("  terms t_n = (n!)^sigma u^n ;  ln t_n = sigma*lgamma(n+1) + n*ln(u)")
print("  ln t_n ~ n[sigma*ln n - sigma + ln u] + (sigma/2)ln(2 pi n)")
print("  => zero of the bracket at  ln n = 1 - ln(u)/sigma  =>  n_peak = e * u^{-1/sigma}")
print("  => at the peak:  ln t ~ (sigma/2) ln(2 pi e) + (1/2) ln(1/u)")
print("  => t_peak ~ (2 pi e)^{sigma/2} * u^{-1/2}   *** DIVERGES as u->0 ***")
print()
def peak_and_max(sig,u):
    # find n maximizing ln t_n  (search 1..10**7)
    best_n=0; best=-1e300
    for n in range(0,2000000):
        lt=sig*math.lgamma(n+1)+n*math.log(u)
        if lt>best: best=lt; best_n=n
        elif n>best_n+50 and lt<best-50: break
    return best_n,best
for sig in [1.0,1.5,2.0]:
    u=1e-4
    n,b=peak_and_max(sig,u)
    print("  sigma=%-4.1f u=%.0e : peak at n=%d (e*u^{-1/sigma} = %.1f), ln t_peak = %.4f, t_peak = %.6g"%(
        sig,u,n,math.e*u**(-1/sig),b,math.exp(b)))
print()
print("  === sum up to the PEAK (correct optimal truncation) ===")
def S_peak(sig,u):
    n,b=peak_and_max(sig,u)
    tot=0.0
    for k in range(0,n+1):
        lt=sig*math.lgamma(k+1)+k*math.log(u)
        if lt<-745: continue
        tot+=math.exp(lt)
    return n,tot
for sig in [1.0,1.5,2.0]:
    for u in [1e-4,1e-8]:
        n,s=S_peak(sig,u)
        print("    sigma=%-4.1f u=%.0e : n_peak=%-8d S=%.10f"%(sig,u,n,s))
