import numpy as np, time
t0=time.time(); print("EST PEAK: 0.4 GB")
# Method test: extract c4 from a SINGLE matched pair with the same p^2 but different sum p^4.
# On L=4:  p1=(pi,0,0,0)          -> p^2=pi^2,  sum p^4 = pi^4
#          p2=(pi/2,pi/2,pi/2,pi/2) -> p^2=pi^2,  sum p^4 = 4*(pi/2)^4 = pi^4/4
# => Delta(sum p^4) = 3 pi^4 / 4 , and c4 = [B(p1)-B(p2)]/Delta
L=4; N=L**4
q=(np.arange(L)+0.5)*2*np.pi/L-np.pi
QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
khat2=4*(np.sin(QX/2)**2+np.sin(QY/2)**2+np.sin(QZ/2)**2+np.sin(QW/2)**2)
def wrap(x): return np.mod(x+np.pi,2*np.pi)-np.pi
m=1.0
G0=1.0/(khat2+m*m)
def B(p):
    PX=wrap(QX+p[0]); PY=wrap(QY+p[1]); PZ=wrap(QZ+p[2]); PW=wrap(QW+p[3])
    ph2=4*(np.sin(PX/2)**2+np.sin(PY/2)**2+np.sin(PZ/2)**2+np.sin(PW/2)**2)
    return np.mean(G0/(ph2+m*m))
p1=np.array([np.pi,0,0,0.0]); p2=np.full(4,np.pi/2)
print("=== matched pair on L=4 ===")
print("  p1=(pi,0,0,0)           p^2=%.6f  sum p^4=%.6f"%(np.sum(p1**2),np.sum(p1**4)))
print("  p2=(pi/2,pi/2,pi/2,pi/2) p^2=%.6f  sum p^4=%.6f"%(np.sum(p2**2),np.sum(p2**4)))
print()
B1=B(p1); B2=B(p2)
D=np.sum(p1**4)-np.sum(p2**4)
c4_pair=(B1-B2)/D
print("  B(p1) = %.12e"%B1)
print("  B(p2) = %.12e"%B2)
print("  Delta(B) = %.6e   Delta(sum p^4) = %.6e"%(B1-B2,D))
print("  => c4 from the pair = %.10e"%c4_pair)
print()
print("=== compare with the full Taylor fit at the same L=4 (small p) ===")
P=[]
for t in [0.05,0.10,0.15,0.20,0.25,0.30]:
    P.append(np.array([t,0,0,0.0])); P.append(np.full(4,t/2))
p2s=np.array([np.sum(p*p) for p in P]); p4s=np.array([np.sum(p**4) for p in P])
B0=B(np.zeros(4)); y=np.array([B(p) for p in P])-B0
A=np.column_stack([p2s,p2s**2,p4s])
coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
print("  c4 from the small-p fit = %.10e   (resid %.2e)"%(coef[2],np.max(np.abs(A@coef-y))))
print()
print("  NOTE: the pair uses |p| ~ pi (extreme corner of the BZ), the fit uses |p| <= 0.3.")
print("  They need NOT agree: the pair extraction is exact only if B(p) has NO higher")
print("  O(4)-breaking terms beyond sum p^4 (it does, at |p| ~ pi).")
print("  => the matched-pair trick is reliable only in the small-p regime, where")
print("     a matched pair costs resolution (need two momenta with equal p^2).")
print("  elapsed %.1fs"%(time.time()-t0))
