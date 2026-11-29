import numpy as np
print("EST PEAK: 0.01 GB")
print("="*78)
print("R122 (round 9): algebraic structure of [Sigma,C] and a 2-level model WITH [Sigma,K]!=0")
print("="*78)
print()
print("=== algebraic structure ===")
print("  Sigma = sum_p Re tr U_p  (plaquettes) ,  C = sum_l c_l  (links)")
print("  [Sigma,C] = sum_{p,l} [Re tr U_p , c_l]  -- only INCIDENT pairs survive")
print("  in 4D: each plaquette has 4 links, each link lies in 2(d-1)=6 plaquettes")
print("  => number of incident pairs = 4*N_p = 6*N = 24 L^4   => EXTENSIVE")
print("  => [Sigma,C] is a sum of O(N_p) LOCAL commutators (support <= 5 links each)")
print()
print("  => the non-commutativity is EXTENSIVE; the sign of <Sigma>_1-<Sigma>_2")
print("     requires a fine cancellation, so extensivity alone decides nothing.")
print()
print("=== 2-level model with [Sigma,K] != 0 ===")
print("  Sigma = [[s0, v],[v, s1]]  (s1 > s0, v = off-diagonal = the non-commutativity)")
print("  K     = diag(1, t)         (t = t_{1/2} < 1)")
print("  T     = exp(bs*Sigma) @ K")
print()
s0=0.0; s1=1.0
def run(v,t,bs):
    S=np.array([[s0,v],[v,s1]])
    M=np.array([[np.exp(bs*s0),0],[0,np.exp(bs*s1)]])   # WRONG if we use exp(bs*Sigma) directly
    from scipy.linalg import expm
    M=expm(bs*S)
    K=np.diag([1.0,t])
    T=M@K
    w,V=np.linalg.eig(T); idx=np.argsort(w.real)[::-1]; w=w[idx]; V=V[:,idx]
    m=-np.log(abs(w[1]/w[0]))
    # <Sigma>_k = <left_k|Sigma|right_k> / <left_k|right_k> ; T not symmetric -> biorthogonal
    Vi=np.linalg.inv(V)
    e0=V[:,0]; e1=V[:,1]; l0=Vi[0,:].conj(); l1=Vi[1,:].conj()
    S1=np.real(l0@S@e0)/np.real(l0@e0); S2=np.real(l1@S@e1)/np.real(l1@e1)
    return m,S1,S2
print("  %-6s %-6s %-8s %-14s %-14s %-14s %-14s"%("v","t","bs","m","<S>_1","<S>_2","diff"))
for v in (0.0,0.1,0.3,0.6):
    for bs in (0.0,0.5,1.0,2.0):
        m,S1,S2=run(v,0.3,bs)
        print("  %-6.2f %-6.2f %-8.2f %-14.6f %-14.6f %-14.6f %-14.3e"%(v,0.3,bs,m,S1,S2,S1-S2))
    print()
print("  => with v=0 (commuting) the diff is +/-1 (R121's first-order jump).")
print("  => with v>0 the non-commutativity SMOOTHS it and the sign can change.")
print()
print("=== sign map over (v, bs) at t=0.3 ===")
print("  %-8s"%"v\\bs", end="")
for bs in (0.0,0.3,0.6,1.0,1.5,2.0,3.0):
    print(" %-8.1f"%bs,end="")
print()
for v in (0.0,0.05,0.15,0.3,0.6,1.0):
    print("  %-8.2f"%v,end="")
    for bs in (0.0,0.3,0.6,1.0,1.5,2.0,3.0):
        m,S1,S2=run(v,0.3,bs); d=S1-S2
        print(" %-8s"%("+" if d>1e-9 else ("-" if d<-1e-9 else "0")),end="")
    print()
print()
print("  => where '-' appears, <Sigma>_1 < <Sigma>_2, which is what (I3f) REQUIRES.")
