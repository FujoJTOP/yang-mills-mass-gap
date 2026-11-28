import numpy as np
print("EST PEAK: 1.0 GB")
# R24 framework: c_dyn = coefficient of sum p^4 in G^{-1}(p), divided by (-(a^2/12))
# phi^4 one loop:  Sigma(p) = -(lam/2) T + (lam^2/6) B(p),  T = int G0,  B(p) = int G0(k) G0(k+p)
N=24
q=(np.arange(N)+0.5)*2*np.pi/N-np.pi
QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
khat2=4*(np.sin(QX/2)**2+np.sin(QY/2)**2+np.sin(QZ/2)**2+np.sin(QW/2)**2)
m=1.0
G0=1.0/(khat2+m*m)
T=np.mean(G0)
def wrap(x): return np.mod(x+np.pi,2*np.pi)-np.pi
def B(p):
    PX=wrap(QX+p[0]); PY=wrap(QY+p[1]); PZ=wrap(QZ+p[2]); PW=wrap(QW+p[3])
    ph2=4*(np.sin(PX/2)**2+np.sin(PY/2)**2+np.sin(PZ/2)**2+np.sin(PW/2)**2)
    return np.mean(G0/(ph2+m*m))
Ts=[0.05,0.1,0.15,0.2,0.25,0.3]
P=[]; 
for t in Ts:
    P.append(np.array([t,0.0,0.0,0.0])); P.append(np.full(4,t/2.0))
p2s=np.array([np.sum(p*p) for p in P])
p4s=np.array([np.sum(p**4) for p in P])
Bs=np.array([B(p) for p in P])
B0=B(np.zeros(4))
print("=== c_dyn from the INVERSE propagator's artifact (R24 framework) ===")
print("  G^{-1}(p) = phat^2 + m^2 + Sigma(p),   Sigma = -(lam/2)T + (lam^2/6) B(p)")
print("  tanimoto: G^{-1}(p) - (p^2+m^2) = alpha + beta p^2 + gamma (p^2)^2 + delta * sum p^4")
print("  c_dyn := delta / (-(a^2/12))   with a=1  =>  c_dyn = -12*delta")
print()
print("  %-10s %-18s %-18s"%("lam","delta (sum p^4 coef)","c_dyn = -12*delta"))
for lam in [0.0,0.5,1.0,2.0,4.0]:
    Sig = -(lam/2.0)*T + (lam**2/6.0)*Bs
    y = Sig - Sig[0]                     # remove the p-independent tadpole
    # also the kinematic piece: phat^2 - p^2
    phat2=np.array([np.sum(4*np.sin(p/2)**2) for p in P])
    y = y + (phat2 - p2s)                # full G^{-1} minus (p^2+m^2), up to the constant
    A=np.column_stack([p2s,p2s**2,p4s])
    coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    delta=coef[2]; c_dyn=-12*delta
    print("  %-10.1f %-18.10e %-18.10f"%(lam,delta,c_dyn))
print()
print("=== prediction from the R24 formula  c_dyn = 1 - 2*lam^2*c4 ===")
c4=4.4182677156e-05
for lam in [0.0,0.5,1.0,2.0,4.0]:
    print("  lam=%-6.1f  pred c_dyn = %.10f"%(lam,1-2*lam**2*c4))
print()
print("  => at tree (lam=0): c_dyn = 1   (matches c_kin = 1)")
print("  => one loop: c_dyn = 1 + O(lam^2), correction is TINY")
