import math
print("EST PEAK: %.6f GB" % (1e-6))
s=0.0
N=2000000
for t in range(N):
    s+=1.0/(1.0+t)**2
print("sum_{t<N} 1/(1+t)^2 = %.15f   pi^2/6 = %.15f" % (s, math.pi**2/6))
print("sum_{t<N} (6/pi^2)/(1+t)^2 = %.15f" % (s*6/math.pi**2))
print("Ksharp(0)=6/pi^2 = %.15f" % (6/math.pi**2))
for m in [1e-1,1e-2,1e-3,1e-4,1e-6]:
    val=(6/math.pi**2)*(1-(1+m)*math.exp(-m))
    print("nu_sharp([0,%g]) = %.6e  (>0 for every m>0)" % (m,val))
for Nn in [10,20,40]:
    def K(t,Nn=Nn):
        return sum(2.0**(-n)*math.exp(-2.0**(-n)*t) for n in range(1,Nn+1))
    ts=[10.0,100.0,1000.0,1e4,float(2**Nn)]
    vals=[K(t) for t in ts]
    rates=[(-math.log(v)/t if v>0 else float('nan')) for v,t in zip(vals,ts)]
    print("N=%2d  K(0)=%.12f  atom_at_0=0  K:" % (Nn, K(0.0)), ["%.3e"%v for v in vals])
    print("      rate -lnK(t)/t:", ["%.3e"%r for r in rates], " t:", ["%.3g"%t for t in ts])
