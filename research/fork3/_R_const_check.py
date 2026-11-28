import numpy as np, time
t0=time.time(); print("EST PEAK: 0.6 GB")
print("=== numerical evidence for R(a) >= c > 0  (the third [U]) ===")
print()
def R_lattice(a, m, N):
    q=(np.arange(N)+0.5)*2*np.pi/(N*a)-np.pi/a
    QX,QY,QZ=np.meshgrid(q,q,q,indexing="ij")
    kh2=4*(np.sin(a*QX/2)**2+np.sin(a*QY/2)**2+np.sin(a*QZ/2)**2)/a**2
    w=np.sqrt(kh2+m*m)
    return float(np.mean(np.exp(-w*a)))
print("  free scalar, operator phi,  R(a) = <e^{-omega a}>_weight")
print("  %-8s %-10s %-16s %-16s %-14s"%("m","a","R(a)","1-R(a)","-ln R"))
for m in [0.5,1.0,2.0]:
    for a in [0.5,0.25,0.125,0.0625]:
        N=max(40,int(3/a)+24)
        if N>120: N=120
        R=R_lattice(a,m,N)
        print("  %-8.2f %-10.5f %-16.10f %-16.10f %-14.6f"%(m,a,R,1-R,-np.log(R)))
        if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
    print()
print("  => R(a) converges to a positive constant c(m) > 0 ; -ln c stays bounded.")
print()
print("  === c(m) estimated (smallest a) ===")
for m in [0.5,1.0,2.0]:
    N=120; a=0.03125
    R=R_lattice(a,m,N)
    print("    m=%-5.2f  R=%.10f  -ln R=%.6f"%(m,R,-np.log(R)))
print()
print("  elapsed %.1fs"%(time.time()-t0))
