import numpy as np, time
t0=time.time(); print("EST PEAK: 0.02 GB")
print("=== CHECK fork2's Step 5:  g(a)=1/sin^2 a - 1/a^2  for a in (pi/2,pi] ===")
print("  fork2 claims: g(a) < 0 on (pi/2,pi]  (so it does not contribute)")
print()
for a in [1.5708,1.8,2.0,2.5,3.0,3.1]:
    s2=np.sin(a)**2
    g=1/s2-1/a**2
    print("  a=%-7.4f  sin^2 a=%-12.8f  1/a^2=%-10.6f  g(a)=%+.8f"%(a,s2,1/a**2,g))
print()
print("  => g(pi/2)=%.8f ; g(2.0)=%.8f ; g(3.0)=%.6f"%(1-4/np.pi**2, 1/np.sin(2)**2-0.25, 1/np.sin(3)**2-1/9))
print("  => g is NOT < 0 on (pi/2,pi]; it DIVERGES at a=pi (sin^2 pi = 0).")
print()
print("=== does the vertex lemma + f-decreasing-in-S suffice? ===")
print("  vertex lemma: S(x) >= sin^2(||x||)   (fork2's Lemma 2)")
print("  f = (T-S)/(4ST) decreasing in S  =>  f(x) <= (1/4)(1/sin^2 r - 1/r^2) = (1/4) g(r)")
print("  at r=pi: sin^2 pi = 0  =>  the bound is +infinity  => VACUOUS")
print()
r=np.linspace(1e-6,np.pi,200001)
Smax=4*np.sin(r/2)**2
def S_min(rr):
    rem=rr*rr; xs=[]
    for _ in range(4):
        take=min(rem,(np.pi/2)**2); xs.append(np.sqrt(take)); rem-=take
        if rem<=1e-15: break
    while len(xs)<4: xs.append(0.0)
    return sum(np.sin(v)**2 for v in xs)
freal=np.array([ (max(Smax[i]-S_min(x),1e-30))/(4*Smax[i]*max(S_min(x),1e-30)) if S_min(x)>1e-14 else 0.0 for i,x in enumerate(r)])
gbound=(1/np.sin(r)**2-1/r**2)/4
print("  r        f_actual     (1/4)g(r)      bound valid?")
for rr in [0.5,1.0,1.5708,2.0,2.5,3.0]:
    i=np.argmin(np.abs(r-rr))
    print("  %-8.4f %-12.8f %-12.6f  %s"%(r[i],freal[i],gbound[i],"yes" if gbound[i]>=freal[i] else "NO"))
print()
print("  => the bound (1/4)g(r) is valid but VACUOUS for r near pi (it blows up).")
print("  => fork2's Step 5 (claiming g<0 there) is the invalid step.")
print()
print("=== my R40 reduction:  T <= h(S) needs S = sum u_i <= 1 ===")
print("  S = sum sin^2 x_mu can be up to 4 (e.g. all four components at pi/2).")
print("  h(S)=arcsin^2(sqrt S) is REAL only for S <= 1.")
print("  => for S>1 the reduction T <= h(S) is INVALID  => my R40 has the SAME gap.")
print()
print("  elapsed %.1fs"%(time.time()-t0))
