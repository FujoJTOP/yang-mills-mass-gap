import math
print("EST PEAK: 0.01 GB")
print("=== fork2's table: what model gives C -> ln(p0^2)+1 ? ===")
print()
p0sq=0.86
print("  their limit: 0.84917635 ; ln(0.86)+1 = %.10f"%(math.log(p0sq)+1))
print()
print("  => their C converges to 1+ln(p0^2). That is the MODEL Pi=p^2 ln p^2 (1-loop form).")
print("  => for a genuinely FREE field, Pi=0 => C = (phat^2-p^2)/(-(a^2/12)sum p^4) = 1 exactly.")
print("     check: phat^2-p^2 = -(a^2/12) sum p^4 + O(a^4) => C = 1 + O(a^2)")
for a in [0.2,0.1,0.05]:
    t=0.3
    # build a 4-momentum (0.3,0.4,0.5,0.6) scaled: use given p0
    p=[0.3,0.4,0.5,0.6]
    p2=sum(x*x for x in p); sp4=sum(x**4 for x in p)
    phat2=sum(4*math.sin(a*x/2)**2/a**2 for x in p)
    C=(phat2-p2)/(-(a*a/12)*sp4)
    print("    a=%-8.4f  free-field C = %.10f   (should be ~1)"%(a,C))
print()
print("  => so there are TWO different objects:")
print("     (F) free field:      Pi=0,                      C -> 1")
print("     (M) 1-loop model:    Pi=p^2 ln p^2,             C -> 1+ln(p0^2) = %.6f"%(math.log(0.86)+1))
print("  fork2's table matches (M), and they labelled it '(?????)' -- mislabel.")
print()
print("  === but the O(a^2) RATE claim is what matters, and it checks out ===")
d=[5.80e-4,1.45e-4,3.63e-5,9.07e-6,2.27e-6]
print("  successive ratios:", ["%.3f"%(d[i]/d[i+1]) for i in range(len(d)-1)])
print("  => ratio 4.0 per halving of a  => O(a^2)  CONFIRMED")
