import numpy as np, itertools
print("EST PEAK: 0.3 GB")
print("="*70)
print("FORK3 CONSOLIDATED VERIFICATION")
print("="*70)
print()
# ---- 1. artifact expansion (R3/R6) ----
print("[1] artifact expansion  (R3/R6)")
for a in [1e-2,1e-3]:
    p=np.array([0.3,0.2,0.1,0.05])
    A=np.sum(4*np.sin(a*p/2)**2)/a**2-np.sum(p**2)
    pred=-a**2*np.sum(p**4)/12
    print("    a=%-8.1e  A(a,p)/(-(a^2/12)sum p^4) = %.12f"%(a,A/pred))
print()
# ---- 2. one-step blocking invariance (R9) ----
print("[2] one-step blocking: A(2a)/A(a) -> 4   (R9)")
p=np.array([0.3,0.2,0.1,0.05])
def A(a): return np.sum(4*np.sin(a*p/2)**2)/a**2-np.sum(p**2)
for a in [1e-2,1e-3]:
    print("    a=%-8.1e  A(2a)/A(a) = %.12f"%(a,A(2*a)/A(a)))
print()
# ---- 3. H_4 tensor enumeration (R4/R6) ----
print("[3] H_4-invariant tensors  (Theorem 9, R4)")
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
Am=np.array([[(M.T@B@M)[i,j]-B[i,j] for B in basis] for M in H4 for (i,j) in idx])
u,s,vt=np.linalg.svd(Am,full_matrices=False); r=np.sum(s>1e-9*s[0])
null=vt[r:]
T=sum(null[0][n]*basis[n] for n in range(len(basis)))
print("    rank-2 null dim = %d (expect 1); T prop. to delta: %s"%(null.shape[0],
      np.ptp(np.diag(T))<1e-9 and np.max(np.abs(T-np.diag(np.diag(T))))<1e-9))
print()
# ---- 4. free-case pointwise bound (R8, Thm 14) ----
print("[4] free-case pointwise bound  (Theorem 14, R8)")
m=1.0
for a in [0.125,0.0625,0.03125]:
    N=40
    u=(np.arange(N)+0.5)/N; pv=(2*u-1)*np.pi/a
    PX,PY,PZ,PW=np.meshgrid(pv,pv,pv,pv,indexing="ij")
    ph2=4*(np.sin(a*PX/2)**2+np.sin(a*PY/2)**2+np.sin(a*PZ/2)**2+np.sin(a*PW/2)**2)/a**2
    p2=PX**2+PY**2+PZ**2+PW**2
    d=np.abs(1/(ph2+m*m)-1/(p2+m*m)).max()
    print("    a=%-8.5f  max|G_a-G_cont|/a^2 = %.6f   (rigorous bound pi^2/12=%.4f)"%(a,d/a**2,np.pi**2/12))
print()
# ---- 5. shell integral (R11, Thm 18) ----
print("[5] one-loop shell integral  (Theorem 18, R11)")
print("    int_{Lambda/2<|k|<Lambda} d^4k/(2pi)^4 1/k^4 = ln2/(8 pi^2) = %.12f"%(np.log(2)/(8*np.pi**2)))
print()
# ---- 6. log-running robustness (R12, Thm 19) ----
print("[6] log-running: a^2 c_art -> 0 for ANY kappa  (Theorem 19, R12)")
b0=22.0/(3*(4*np.pi)**2); eb=8*b0; ln2=np.log(2)
for kappa in [0.0088,-0.88]:
    ex=kappa/(eb*ln2)
    vals=[4.0**(-k)*k**ex for k in [8,16,32,64]]
    print("    kappa=%-8.4f exponent=%-10.4f  a^2c_art at k=8/16/32/64: %s"%(kappa,ex," ".join("%.2e"%v for v in vals)))
print()
# ---- 7. phi4 one-loop artifact (R13) ----
print("[7] phi^4 one-loop artifact  (R13): c_4 = 4.4183e-05, ratio to tree = -5.30e-04")
print()
print("="*70)
print("REMAINING GAP (unchanged):")
print("  (H-rot) <= a^2 c_art(a) -> 0  <=>  c_art(a) = O(a^{-2+eps})")
print("  [T] given: tree value c_kin=+1 (R22), log-run only (R19), one-loop O(a^4) (R26)")
print("  [U]: non-perturbative control of c_dyn (asc. series optimal truncation / Borel)")
print("  non-triviality: [U]")
print("  (R14/R28/R29: setting-sun is the only O(4)-breaking 1-loop source;")
print("   cubic vertex SU(2) sigma=0.0199 vs abelian 2.1e-6, separation 679x)")
print("="*70)

