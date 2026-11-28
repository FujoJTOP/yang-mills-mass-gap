import numpy as np, time
t0=time.time(); print("EST PEAK: 1.2 GB")
def c4_bubble(m, N):
    q=(np.arange(N)+0.5)*2*np.pi/N-np.pi
    QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
    khat2=4*(np.sin(QX/2)**2+np.sin(QY/2)**2+np.sin(QZ/2)**2+np.sin(QW/2)**2)
    G0=1.0/(khat2+m*m); del khat2
    def wrap(x): return np.mod(x+np.pi,2*np.pi)-np.pi
    def B(p):
        PX=wrap(QX+p[0]); PY=wrap(QY+p[1]); PZ=wrap(QZ+p[2]); PW=wrap(QW+p[3])
        ph2=4*(np.sin(PX/2)**2+np.sin(PY/2)**2+np.sin(PZ/2)**2+np.sin(PW/2)**2)
        return np.mean(G0/(ph2+m*m))
    B0=B(np.zeros(4))
    P=[]
    for t in [0.05,0.1,0.15,0.2,0.25,0.3]:
        P.append(np.array([t,0.0,0.0,0.0])); P.append(np.full(4,t/2.0))
    p2=np.array([np.sum(p*p) for p in P]); p4=np.array([np.sum(p**4) for p in P])
    y=np.array([B(p) for p in P])-B0
    A=np.column_stack([p2,p2**2,p4])
    coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    del QX,QY,QZ,QW, G0
    return coef[2], np.max(np.abs(A@coef-y))
print("=== c4(m) from the bubble at several grid sizes N ===")
print("  %-6s %-6s %-20s %-20s %-14s"%("m","N","c4","resid","c4 * N^0"))
rows={}
for m in [0.5,1.0,2.0]:
    rows[m]=[]
    for N in [20,24,32]:
        c,res=c4_bubble(m,N)
        rows[m].append((N,c,res))
        print("  %-6.2f %-6d %-20.10e %-20.2e"%(m,N,c,res))
        if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
    print()
print("=== comparison with the Delta c_dyn-derived values ===")
print("  Delta c_dyn = -2 lam^2 c4  =>  c4 = -Delta c_dyn / (2 lam^2)")
dc={0.5:7.415465e-05, 1.0:-8.833881e-05, 2.0:-1.321715e-05}
for m in [0.5,1.0,2.0]:
    print("  m=%-5.2f  from Delta c_dyn: c4 = %+.6e"%(m,-dc[m]/2))
    print("          from bubble (N=20/24/32): %s"%(", ".join("%+.4e"%c for _,c,_ in rows[m])))
print()
print("  => if the bubble values converge to the Delta c_dyn value as N grows, the")
print("     two determinations agree and the sign question is settled by discretization.")
print("  elapsed %.1fs"%(time.time()-t0))
