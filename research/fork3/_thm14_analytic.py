import numpy as np, time
t0=time.time(); print("EST PEAK: 0.6 GB")
print("=== ANALYTIC: C_inf = max_x (T-S)/(4 S T),  x_mu = a p_mu/2 in [-pi/2,pi/2],")
print("    T = sum x_mu^2,  S = sum sin^2 x_mu.")
print()
print("  single nonzero component x1:")
print("    f(x1) = (1/4)(1/sin^2 x1 - 1/x1^2)  ->  (1/4)(1 - 4/pi^2) as x1 -> pi/2")
cf=(1.0/4.0)*(1.0-4.0/np.pi**2)
print("    (1/4)(1-4/pi^2) = %.12f"%cf)
print()
print("  check f at a few x1 (single component):")
for x1 in [0.5,1.0,1.4,1.5707963]:
    S=np.sin(x1)**2; T=x1**2
    print("    x1=%.7f  f = (T-S)/(4ST) = %.10f"%(x1,(T-S)/(4*S*T)))
print()
print("=== NUMERICAL with a grid that CONTAINS +-pi/2 (endpoint grid) ===")
m=1.0
def Cof(a,N):
    # grid over x-mesh that includes the endpoints; p range is [-pi/a, pi/a]
    # use grid with a point exactly at the BZ edge
    idx=np.arange(N)
    pv=-np.pi/a + 2*np.pi/a*idx/(N-1)
    PX,PY,PZ,PW=np.meshgrid(pv,pv,pv,pv,indexing="ij")
    ph2=4*(np.sin(a*PX/2)**2+np.sin(a*PY/2)**2+np.sin(a*PZ/2)**2+np.sin(a*PW/2)**2)/a**2
    p2=PX**2+PY**2+PZ**2+PW**2
    d=np.abs(1.0/(ph2+m*m)-1.0/(p2+m*m))
    j=np.unravel_index(np.argmax(d),d.shape)
    mx=[PX[j],PY[j],PZ[j],PW[j]]
    return d.max()/a**2, mx
print("  %-12s %-6s %-18s %-14s"%("a","N","C(a)","argmax x"))
for a,N in [(0.0625,21),(0.03125,21),(0.015625,21)]:
    c,mx=Cof(a,N)
    xs=[a*v/2 for v in mx]
    print("  %-12.7f %-6d %-18.10f %s"%(a,N,c,", ".join("%.4f"%t for t in xs)))
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
print("  => if the endpoint grid includes pi/2 the max lands there and C -> %.10f"%cf)
print("  elapsed %.1fs"%(time.time()-t0))
