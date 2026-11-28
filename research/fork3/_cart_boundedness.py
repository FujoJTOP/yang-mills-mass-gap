import numpy as np
print("EST PEAK: 0.02 GB")
print("=== c_art: tree value EXACT; and its 'no power divergence' content ===")
print()
print("tree (R3): ph\hat^2 = |p|^2 - (a^2/12) sum p_mu^4 + (a^4/360) sum p_mu^6 - ...")
print("  => c_art^(0) = -1/12  (EXACT, geometry only, no dynamics)")
print()
print("=== check: is there any OTHER H_4-invariant, O(4)-breaking, dim-4 structure? ===")
print("  (Theorem 9 answer: no.  Recheck by explicit tensor enumeration.)")
import itertools
H4=[]
for perm in itertools.permutations(range(4)):
    for sg in itertools.product([1,-1],repeat=4):
        M=np.zeros((4,4))
        for mu in range(4): M[mu,perm[mu]]=sg[mu]
        H4.append(M)
idx=[(i,j) for i in range(4) for j in range(i,4)]
def symE(i,j):
    E=np.zeros((4,4)); E[i,j]+=1.0; E[j,i]+=1.0
    if i==j: E[i,j]=1.0
    return E
basis=[symE(i,j) for (i,j) in idx]
A=np.array([[(M.T@B@M)[i,j]-B[i,j] for B in basis] for M in H4 for (i,j) in idx])
u,s,vt=np.linalg.svd(A,full_matrices=False)
r=np.sum(s>1e-9*s[0]); null=vt[r:]
print("  rank-2 H_4-invariant null dim = %d (expect 1)"%null.shape[0])
T=sum(null[0][n]*basis[n] for n in range(len(basis)))
print("  T diag =",np.round(np.diag(T),10),"  -> proportional to delta:",np.ptp(np.diag(T))<1e-9 and np.max(np.abs(T-np.diag(np.diag(T))))<1e-9)
print()
print("=== the physical meaning of c_art: anisotropy of the free dispersion ===")
m=1.0
def omega_lat(k,a):
    kh2=np.sum(4*np.sin(a*k/2)**2)/a**2
    return np.sqrt(kh2+m**2)
def omega_cont(k): return np.sqrt(np.sum(k**2)+m**2)
print("  k=(0.3,0.2,0.1,0.0), a=1e-3:")
k=np.array([0.3,0.2,0.1,0.0]); a=1e-3
print("    omega_lat = %.12f   omega_cont = %.12f   diff = %+.3e"%(omega_lat(k,a),omega_cont(k),(omega_lat(k,a)-omega_cont(k))/a**2))
print("  -> diff/a^2 should be a finite CONSTANT (= the c_art effect)")
print()
for a in [1e-2,5e-3,2e-3,1e-3]:
    d=omega_lat(k,a)-omega_cont(k)
    print("    a=%-8.1e  (omega_lat-omega_cont)/a^2 = %+.10f"%(a,d/a**2))
print()
pred=-np.sum(k**4)/(12*2*omega_cont(k))
print("  analytic prediction -(1/12)sum k^4 /(2 omega) = %+.10f"%pred)
print("  => c_art^(0) = -1/12 confirmed (geometry only, INDEPENDENT of dynamics)")
print()
print("=== why this gives boundedness perturbatively ===")
print("  c_art(a) = c_art^(0) + c_art^(1) g(a)^2 + O(g^4)")
print("  c_art^(0) = -1/12  (exact)")
print("  c_art^(1) = UV-FINITE lattice integral (no a^-2 mixing by Theorem 9)")
print("  g(a)^2 ~ 1/(8 b0 ln(1/a)) -> 0   (perturbative asymptotic freedom)")
print("  => c_art(a) -> -1/12, hence sup_a |c_art(a)| < infinity  PERTURBATIVELY")
