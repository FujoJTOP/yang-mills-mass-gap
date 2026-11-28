import numpy as np, time
t0=time.time(); print("EST PEAK: 1.5 GB")
NA=24
def c4_of_a(a, m=1.0):
    N=int(round(NA/a))
    if N>96: return None,None,N
    q=(np.arange(N)+0.5)*2*np.pi/(N*a)-np.pi/a
    BZ=np.pi/a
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
    for t in [0.05,0.10,0.15,0.20,0.25,0.30]:
        P.append(np.array([t/a,0.0,0.0,0.0])); P.append(np.full(4,t/(2*a)))
    p2=np.array([np.sum(pp*pp) for pp in P]); p4=np.array([np.sum(pp**4) for pp in P])
    y=np.array([B(pp) for pp in P])-B0
    A=np.column_stack([p2,p2**2,p4])
    coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    return coef[2], np.max(np.abs(A@coef-y)), N
print("=== c4(a) with CONSISTENT resolution  N*a = %d ==="%NA)
print("  %-8s %-6s %-20s %-14s"%("a","N","c4(a)","resid"))
vals=[]
for a in [2.0,1.0,0.5]:
    c,res,N=c4_of_a(a)
    if c is None: print("  a=%-8.3f N=%-6d SKIPPED"%(a,N)); continue
    vals.append((a,c))
    print("  %-8.3f %-6d %-20.6e %-14.2e"%(a,N,c,res))
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
if len(vals)>=2:
    A=np.array([v[0] for v in vals]); C=np.array([v[1] for v in vals])
    ok=(C>0)
    print("  c4 values: %s"%(", ".join("%.4e"%c for c in C)))
    for i in range(len(vals)-1):
        if C[i]>0 and C[i+1]>0:
            print("  local slope between a=%.2f and a=%.2f : p = %.4f"%(A[i],A[i+1],np.log(C[i]/C[i+1])/np.log(A[i]/A[i+1])))
    if ok.sum()>=2:
        p=np.polyfit(np.log(A[ok]),np.log(C[ok]),1)
        print("  global fit: p = %.4f   =>  a^2 Delta c_dyn ~ a^%.4f -> 0"%(p[0],2+p[0]))
print()
print("  dimensional expectation: p = 4  =>  a^2 Delta c_dyn ~ a^6 -> 0")
print("  elapsed %.1fs"%(time.time()-t0))
