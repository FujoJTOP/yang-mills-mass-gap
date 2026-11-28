import numpy as np, time
t0=time.time(); print("EST PEAK: 1.2 GB")
NA=24
def c4_of_a(a, trange, m=1.0):
    N=int(round(NA/a)); BZ=np.pi/a
    if N>64: return None
    q=(np.arange(N)+0.5)*2*np.pi/(N*a)-np.pi/a
    def hat(X): return 2*np.sin(a*X/2)/a
    QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
    khat2=hat(QX)**2+hat(QY)**2+hat(QZ)**2+hat(QW)**2
    del QX,QY,QZ,QW
    G0=1.0/(khat2+m*m); del khat2
    def B(p):
        ph2=0.0
        for x in p:
            y=np.mod(x+BZ,2*BZ)-BZ
            ph2=ph2+hat(y)**2
        return np.mean(G0/(ph2+m*m))
    B0=B(np.zeros(4))
    P=[]
    for t in trange:
        P.append(np.array([t/a,0.0,0.0,0.0])); P.append(np.full(4,t/(2*a)))
    p2=np.array([np.sum(p*p) for p in P]); p4=np.array([np.sum(p**4) for p in P])
    y=np.array([B(p) for p in P])-B0
    A=np.column_stack([p2,p2**2,p4])
    coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    return coef[2]
print("=== robustness of the a-scaling exponent p vs the momentum window ===")
print("  fitting B(p)-B(0) = b2 p^2 + b4 (p^2)^2 + c4 sum p^4 over t in the window")
print()
windows={
 "t in [0.05,0.30] (R30)": [0.05,0.10,0.15,0.20,0.25,0.30],
 "t in [0.02,0.15] (small)":[0.02,0.04,0.06,0.09,0.12,0.15],
 "t in [0.10,0.50] (large)":[0.10,0.18,0.26,0.34,0.42,0.50],
}
for name,tr in windows.items():
    cs=[]
    for a in [2.0,1.0,0.5]:
        c=c4_of_a(a,tr)
        if c is None: cs=None; break
        cs.append(c)
        if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
    if cs is None: print("  %-26s SKIPPED"%name); continue
    A=np.array([2.0,1.0,0.5]); C=np.array(cs)
    p=np.polyfit(np.log(A),np.log(C),1)[0]
    print("  %-26s c4 = %s   p = %.4f"%(name, ", ".join("%.4e"%c for c in C), p))
print()
print("  => if p stays near 4 across windows, R30's a^4 scaling is robust.")
print("  elapsed %.1fs"%(time.time()-t0))
