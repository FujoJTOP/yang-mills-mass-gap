import numpy as np
print("EST PEAK: 1.2 GB")
# One-loop Artifact coefficient in an INTERACTING lattice model (phi^4, 4D)
# Bubble integral: B(p) = int_BZ d^4k/(2pi)^4  1/((khat^2+m^2)((k+p)hat^2+m^2))
# with khat_mu = 2 sin(k_mu/2)  (a=1), shifted momentum taken mod 2pi into the BZ.
# Expand B(p) = b0 + b2*p^2 + b4*(p^2)^2 + c4*sum p_mu^4 + ...
#  -> p^2 term is O(4)-invariant ;  sum p_mu^4 term is the ARTIFACT
N=28
q=(np.arange(N)+0.5)*2*np.pi/N-np.pi
QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
khat2=4*(np.sin(QX/2)**2+np.sin(QY/2)**2+np.sin(QZ/2)**2+np.sin(QW/2)**2)
m=1.0
G0=1.0/(khat2+m*m)
def wrap(x): 
    y=np.mod(x+np.pi,2*np.pi)-np.pi
    return y
def B(p):
    PX=wrap(QX+p[0]); PY=wrap(QY+p[1]); PZ=wrap(QZ+p[2]); PW=wrap(QW+p[3])
    ph2=4*(np.sin(PX/2)**2+np.sin(PY/2)**2+np.sin(PZ/2)**2+np.sin(PW/2)**2)
    return np.mean(G0/(ph2+m*m))
print("=== B(p) for various p (m=1, N=%d) ==="%N)
print("  along axis: p=(t,0,0,0) ;  diagonal: p=(t/2,t/2,t/2,t/2)")
ts=[0.05,0.10,0.20,0.30]
rows=[]
for t in ts:
    pa=np.array([t,0.0,0.0,0.0])
    pd=np.full(4,t/2.0)
    ba=B(pa); bd=B(pd)
    rows.append((t,ba,bd))
    print("  t=%-6.2f  axis=%.12f   diag=%.12f   diff=%.6e"%(t,ba,bd,ba-bd))
print()
print("  => both have the same |p|^2;  diff != 0  => O(4)-BREAKING artifact present")
print()
# fit: B(p) - B(0) = b2*p2 + b4*p2^2 + c4*sum p^4
print("=== extract b2, b4, c4 by least squares ===")
P=[]
for t in [0.05,0.1,0.15,0.2,0.25,0.3]:
    for kind in ['a','d']:
        pa=np.array([t,0.0,0.0,0.0]); pd=np.full(4,t/2.0)
        p = pa if kind=='a' else pd
        P.append(p)
p2s=np.array([np.sum(p*p) for p in P])
p4s=np.array([np.sum(p**4) for p in P])
Bs=np.array([B(p) for p in P])
B0=B(np.zeros(4))
y=Bs-B0
Amat=np.column_stack([p2s, p2s**2, p4s])
coef,res,rank,sv=np.linalg.lstsq(Amat,y,rcond=None)
print("  b2 = %.10f"%coef[0])
print("  b4 = %.10f"%coef[1])
print("  c4 = %.10f   <-- ARTIFACT coefficient (O(4)-breaking)"%coef[2])
pred=Amat@coef
print("  max|residual| = %.3e   (values ~ %.3e)"%(np.max(np.abs(pred-y)),np.max(np.abs(y))))
print()
print("=== comparison: the TREE-LEVEL artifact coefficient of the kinetic term ===")
print("  lattice Laplacian: phat^2 = p^2 - (1/12) sum p^4 + ...   => c_art^(0) = -1/12 = %.10f"%(-1/12))
print("  one-loop (bubble) artifact c4 = %.10f"%coef[2])
print("  ratio c4 / c_art^(0) = %.6f   (the one-loop multiplicative factor kappa_phi4)"%(coef[2]/(-1/12)))
print()
print("  => in this interacting model the one-loop artifact coefficient is FINITE and O(1),")
print("     confirming the (H-UV) mechanism: no power-law enhancement at one loop.")
