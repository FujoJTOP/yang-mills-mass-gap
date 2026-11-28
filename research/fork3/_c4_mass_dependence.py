import numpy as np
print("EST PEAK: 1.0 GB")
# Is the one-loop artifact coefficient IR-insensitive (i.e. a genuine UV quantity)?
# Compute c4(m) for the phi^4 bubble integral at several masses.
N=24
q=(np.arange(N)+0.5)*2*np.pi/N-np.pi
QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
khat2=4*(np.sin(QX/2)**2+np.sin(QY/2)**2+np.sin(QZ/2)**2+np.sin(QW/2)**2)
def wrap(x): return np.mod(x+np.pi,2*np.pi)-np.pi
def c4_of_m(m):
    G0=1.0/(khat2+m*m)
    def B(p):
        PX=wrap(QX+p[0]); PY=wrap(QY+p[1]); PZ=wrap(QZ+p[2]); PW=wrap(QW+p[3])
        ph2=4*(np.sin(PX/2)**2+np.sin(PY/2)**2+np.sin(PZ/2)**2+np.sin(PW/2)**2)
        return np.mean(G0/(ph2+m*m))
    B0=B(np.zeros(4))
    P=[]
    for t in [0.05,0.1,0.15,0.2,0.25,0.3]:
        P.append(np.array([t,0.0,0.0,0.0])); P.append(np.full(4,t/2.0))
    p2s=np.array([np.sum(p*p) for p in P])
    p4s=np.array([np.sum(p**4) for p in P])
    y=np.array([B(p) for p in P])-B0
    A=np.column_stack([p2s,p2s**2,p4s])
    coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    pred=A@coef
    return coef[2], np.max(np.abs(pred-y))
print("=== one-loop artifact coefficient c4(m) in lattice phi^4 (N=%d) ==="%N)
print("  %-10s %-18s %-14s %-14s"%("m","c4","c4*m^0(ref)","max resid"))
ref=None
for m in [0.5,0.75,1.0,1.5,2.0,3.0,4.0]:
    c,res=c4_of_m(m)
    if ref is None: ref=c
    print("  %-10.2f %-18.10e %-14.6f %-14.2e"%(m,c,c/ref,res))
print()
print("=== interpretation ===")
print("  If c4 is roughly m-INDEPENDENT (or varies mildly), the artifact is a UV quantity")
print("  (it does not 'know' about the IR scale m).")
print("  If c4 scaled like a power of m, the artifact would be IR-dominated.")
