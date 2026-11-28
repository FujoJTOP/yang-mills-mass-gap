import numpy as np, time
t0=time.time(); print("EST PEAK: 1.2 GB")
N=20
q=(np.arange(N)+0.5)*2*np.pi/N-np.pi
QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
khat2=4*(np.sin(QX/2)**2+np.sin(QY/2)**2+np.sin(QZ/2)**2+np.sin(QW/2)**2)
del QX,QY,QZ,QW
def wrap(x): return np.mod(x+np.pi,2*np.pi)-np.pi
Ts=[0.05,0.1,0.15,0.2,0.25,0.3]
P=[]
for t in Ts:
    P.append(np.array([t,0.0,0.0,0.0])); P.append(np.full(4,t/2.0))
p2s=np.array([np.sum(p*p) for p in P]); p4s=np.array([np.sum(p**4) for p in P])
phat2=np.array([np.sum(4*np.sin(p/2)**2) for p in P])
def run(m):
    G0=1.0/(khat2+m*m); T=np.mean(G0)
    def B(p):
        ph2=0.0
        for k in range(4):
            base=[q,q,q,q][k]
            # recompute via broadcasting is expensive; use the meshgrid-free approach
        return None
    # rebuild meshgrid lazily per m is costly; instead precompute with current m via full grid
    QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
    def Bf(p):
        PX=wrap(QX+p[0]); PY=wrap(QY+p[1]); PZ=wrap(QZ+p[2]); PW=wrap(QW+p[3])
        ph2=4*(np.sin(PX/2)**2+np.sin(PY/2)**2+np.sin(PZ/2)**2+np.sin(PW/2)**2)
        return np.mean(G0/(ph2+m*m))
    Bs=np.array([Bf(p) for p in P]); B0=Bf(np.zeros(4)); del QX,QY,QZ,QW
    out={}
    for lam in [0.0,1.0,2.0]:
        Sig=-(lam/2.0)*T+(lam**2/6.0)*Bs
        y=Sig-Sig[0]+(phat2-p2s)
        A=np.column_stack([p2s,p2s**2,p4s])
        coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
        out[lam]=-12*coef[2]
    return out,T
print("=== test: does Delta c_dyn = -2 lam^2 c4 hold at different m? ===")
print("  %-6s %-14s %-16s %-16s %-14s"%("m","c_dyn(lam=0)","Delta(lam=1)","pred -2 c4","ratio"))
for m in [0.5,1.0,2.0,3.0]:
    out,T=run(m)
    d1=out[1.0]-out[0.0]; pred=-2.0*1.0*out[0.0]  # placeholder
    # c4 must be measured separately; here just report the Delta and the lam=2 ratio
    d2=out[2.0]-out[0.0]
    print("  %-6.2f %-14.10f %-16.6e %-16s %-14.4f"%(m,out[0.0],d1,"n/a",d2/d1 if d1!=0 else 0))
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
print("  KEY CHECK: Delta(lam=2)/Delta(lam=1) must be 4 if Delta ~ lam^2.")
print("  (the absolute -2*c4 normalization is checked in R25 at m=1)")
print("  elapsed %.1fs"%(time.time()-t0))
