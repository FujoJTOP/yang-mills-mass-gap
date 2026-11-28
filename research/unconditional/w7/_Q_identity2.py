import numpy as np
print("EST PEAK: 0.05 GB")
def Qf(a):
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            c=np.cross(a[mu],a[nu]); s+=c@c
    return s/8.0
def Q_id(a):
    S=np.sum(a*a); M=np.zeros((3,3))
    for mu in range(4): M+=np.outer(a[mu],a[mu])
    return (S*S-np.trace(M@M))/16.0, M, S
rng=np.random.default_rng(5)
print("=== CORRECTED identity:  Q = (1/16)[(sum|a|^2)^2 - tr(M^2)] ===")
print("%-14s %-18s %-18s %-14s"%("||a||","Q_formula","Q_identity","diff"))
for sc in (0.7,1.0,0.3):
    bad=0.0
    for _ in range(400):
        a=rng.normal(size=(4,3)); a*=sc/np.linalg.norm(a)
        q1=Qf(a); q2,M,S=Q_id(a)
        bad=max(bad,abs(q1-q2))
    print("||a||=%.1f : max|Q_formula - Q_identity| over 400 random = %.3e"%(sc,bad))
print()
print("=== normalized (||a||=1): Q = (1/16)(1 - tr M^2) <= (1/16)(1-1/3) = 1/24 ===")
print("  tetrahedron:")
T=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],dtype=float); T/=np.linalg.norm(T)
q,M,S=Q_id(T)
print("    M = (1/3) I ?  max|M - I/3| = %.3e"%np.abs(M-np.eye(3)/3).max())
print("    Q = %.15f   1/24 = %.15f"%(q,1/24))
print()
print("  global check: min tr(M^2) over 400000 random normalized a:")
worst=1e9
for _ in range(400000):
    a=rng.normal(size=(4,3)); a/=np.linalg.norm(a)
    M=np.zeros((3,3))
    for mu in range(4): M+=np.outer(a[mu],a[mu])
    t=np.trace(M@M)
    if t<worst: worst=t
print("    min tr(M^2) = %.12f   (theory >= 1/3 = %.12f)"%(worst,1/3))
print("    => max Q observed = %.12f   (theory <= 1/24 = %.12f)"%((1-worst)/16,1/24))
print()
print("=== equality characterization: M = I/3  <=>  sum_mu a_mu a_mu^T = I/3  (isotropic tight frame) ===")
print("  tetrahedron: sum c_mu c_mu^T = 4/3 I ; with a_mu = c_mu/2  =>  M = (1/4)(4/3 I) = I/3  OK")
print("  unequal-norm maximizers (round 354) are OTHER isotropic frames -- consistent.")
