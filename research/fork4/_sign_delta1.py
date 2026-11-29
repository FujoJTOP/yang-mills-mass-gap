import numpy as np
print("EST PEAK: 0.3 GB")
print("="*78)
print("R184 (round 2): sign of the one-loop p^4 coefficient -- scalar control model")
print("="*78)
print()
print("  control model (R2): a scalar on the 4D lattice with the Wilson-type kernel")
print("     Ahat^2(p) = 4 sum_mu sin^2(p_mu/2)      (a=1 units)")
print("  the TREE 'artifact' is  Ahat^2(p) - p^2 = -(1/12) sum p_mu^4 + O(p^6)")
print("  the ONE-LOOP self-energy on the lattice:")
print("     Pi(p) = (lam/2) * (1/N^4) sum_q  1/((Ahat^2(q)+m^2)(Ahat^2(p+q)+m^2))")
print("  its O(p^4) coefficient is the one-loop correction delta_1 (up to normalisation).")
print()
N=16
ks=2*np.pi*np.arange(N)/N
K=np.meshgrid(ks,ks,ks,ks,indexing='ij')
A2=sum(4*np.sin(k/2)**2 for k in K)
print("  BZ grid: %d^4 = %d points ; Ahat^2 range [%.4f, %.4f]"%(N,N**4,A2.min(),A2.max()))
m2=0.25
def Pi(p,lam=1.0):
    # p is a 4-vector
    s=np.zeros_like(A2)
    for mu in range(4):
        shift=np.roll(A2,0)  # placeholder
    # build Ahat^2(p+q) directly
    tot=np.zeros_like(A2)
    for mu in range(4):
        kq=K[mu]+p[mu]
        tot+=4*np.sin(kq/2)**2
    return (lam/2)*np.mean(1.0/((A2+m2)*(tot+m2)))
print()
print("  === expand Pi(p) in p along one direction and fit the p^4 coefficient ===")
print("  %-10s %-18s %-18s"%("|p|","Pi(p)","Pi(p)-Pi(0)"))
p0=np.array([0.0,0.0,0.0,0.0])
P0=Pi(p0)
vals=[]
for t in (0.05,0.10,0.15,0.20,0.25,0.30):
    p=np.array([t,0,0,0])
    P=Pi(p); vals.append((t,P-P0))
    print("  %-10.2f %-18.10f %-18.6e"%(t,P,P-P0))
vals=np.array(vals)
print()
print("  fit:  Pi(p)-Pi(0) = c2 p^2 + c4 p^4 + c6 p^6   (p along one axis)")
X=np.vstack([vals[:,0]**2,vals[:,0]**4,vals[:,0]**6]).T
coef,res,_,_=np.linalg.lstsq(X,vals[:,1],rcond=None)
pred=X@coef
print("  c2 = %+.6e ; c4 = %+.6e ; c6 = %+.6e"%(coef[0],coef[1],coef[2]))
print("  residual = %.3e"%np.linalg.norm(vals[:,1]-pred))
print()
print("  => the SIGN of c4 is the one-loop correction to the p^4 coefficient.")
print("     the tree-level artifact is -(1/12) sum p^4 < 0 along one axis.")
print("     if c4 < 0, the one-loop correction has the SAME sign as the tree artifact,")
print("     which is what (H-1') needs.")
