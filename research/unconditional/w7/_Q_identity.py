import numpy as np
print("EST PEAK: 0.05 GB")
def Qf(a):
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            c=np.cross(a[mu],a[nu]); s+=c@c
    return s/8.0
def Q_id(a):
    M=np.zeros((3,3))
    for mu in range(4): M+=np.outer(a[mu],a[mu])
    return (1.0-np.trace(M@M))/16.0, M
rng=np.random.default_rng(5)
print("=== identity:  Q = (1/16)(1 - tr(M^2)),  M = sum_mu a_mu a_mu^T ===")
print("%-14s %-18s %-18s %-14s"%("||a||","Q_formula","Q_identity","diff"))
for _ in range(8):
    a=rng.normal(size=(4,3)); a*=0.7/np.linalg.norm(a)
    q1=Qf(a); q2,M=Q_id(a)
    print("%-14.6f %-18.10e %-18.10e %-14.2e"%(np.linalg.norm(a),q1,q2,abs(q1-q2)))
print()
print("=== tetrahedron (||a||=1) : M should be (1/3) I  and Q=1/24 ===")
T=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],dtype=float)
T=T/np.linalg.norm(T)
q,M=Q_id(T)
print("  M ="); print(np.round(M,12))
print("  Q = %.15f   (1/24=%.15f)   tr(M^2)=%.15f"%(q,1/24,np.trace(M@M)))
print()
print("=== bound: tr(M^2) >= 1/3  (since tr M=1, M>=0)  => Q <= 1/24 ===")
print("  random test over many a:")
worst=1e9
for _ in range(200000):
    a=rng.normal(size=(4,3)); a/=np.linalg.norm(a)
    M=np.zeros((3,3))
    for mu in range(4): M+=np.outer(a[mu],a[mu])
    t=np.trace(M@M)
    if t<worst: worst=t
print("  min tr(M^2) over random a = %.12f   (theory >= 1/3 = %.12f)"%(worst,1/3))
print("  => max Q over random a    = %.12f   (theory <= 1/24 = %.12f)"%((1-worst)/16,1/24))
print()
print("=== the numerical maximizer from round 354: does its M equal (1/3) I ? ===")
A=np.array([0.56493004,0.42816065,0.55661581,0.43325668])
# we only have norms; reconstruct is not possible -> just note
print("  (only norms were stored; not reconstructible -- skip)")
