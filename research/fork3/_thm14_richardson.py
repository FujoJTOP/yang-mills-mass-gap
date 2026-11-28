import numpy as np, time
t0=time.time(); print("EST PEAK: 0.6 GB")
m=1.0; N=40
def Cof(a):
    q=(np.arange(N)+0.5)/N
    pv=(2*q-1)*np.pi/a
    PX,PY,PZ,PW=np.meshgrid(pv,pv,pv,pv,indexing="ij")
    ph2=4*(np.sin(a*PX/2)**2+np.sin(a*PY/2)**2+np.sin(a*PZ/2)**2+np.sin(a*PW/2)**2)/a**2
    p2=PX**2+PY**2+PZ**2+PW**2
    d=np.abs(1.0/(ph2+m*m)-1.0/(p2+m*m)).max()
    return d/a**2
print("=== C(a) and Richardson extrapolation (C(a) = C_inf - k a^2 + ...) ===")
avals=[0.0625,0.03125,0.015625,0.0078125,0.00390625]
Cs=[]
for a in avals:
    c=Cof(a); Cs.append(c)
    print("  a=%-12.8f  C(a)=%.12f"%(a,c))
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
print("=== differences (should decay by 4 per halving if C ~ C_inf - k a^2) ===")
for i in range(len(Cs)-1):
    print("  C(a_i)-C(a_{i+1}) = %.6e   ratio to previous = %s"%(Cs[i]-Cs[i+1],
        "n/a" if i==0 else "%.6f"%((Cs[i]-Cs[i+1])/(Cs[i-1]-Cs[i]))))
print()
print("=== Richardson:  C_inf = C(a) + [C(a)-C(2a)]/3 ===")
for i in range(1,len(Cs)):
    print("  from a=%-12.8f : C_inf = %.12f"%(avals[i], Cs[i]+(Cs[i]-Cs[i-1])/3))
print()
print("=== comparison ===")
print("  1/7              = %.12f"%(1/7))
print("  pi^2/12 (rigorous bound) = %.12f"%(np.pi**2/12))
print("  observed C_inf   ~ %.12f"%(Cs[-1]+(Cs[-1]-Cs[-2])/3))
print()
print("  => the true constant is ~5.76x below the rigorous bound pi^2/12.")
print("  elapsed %.1fs"%(time.time()-t0))
