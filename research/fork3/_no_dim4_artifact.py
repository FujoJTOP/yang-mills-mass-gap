import numpy as np, itertools
print("EST PEAK: 0.02 GB")
H4=[]
for perm in itertools.permutations(range(4)):
    for sg in itertools.product([1,-1],repeat=4):
        M=np.zeros((4,4))
        for mu in range(4): M[mu,perm[mu]]=sg[mu]
        H4.append(M)
print("|H_4| =",len(H4))
rng=np.random.default_rng(7)
Ps=rng.normal(size=(3000,4))
def invariant_forms(pairs, Ps):
    # basis f_n(p) = prod_{mu} p_mu^{e_mu};  general: here pairs=(a,b) meaning p_a^2 p_b^2
    Mat=[]
    base=None
    for M in H4:
        q=Ps@M.T
        rows=np.column_stack([q[:,a]**2*q[:,b]**2 for (a,b) in pairs])
        if base is None:
            base=np.column_stack([Ps[:,a]**2*Ps[:,b]**2 for (a,b) in pairs])
        Mat.append(rows-base)
    Mat=np.vstack(Mat)
    u,s,vt=np.linalg.svd(Mat,full_matrices=False)
    r=np.sum(s>1e-9*s[0])
    return vt[r:], s, r
pairs4=[(a,b) for a in range(4) for b in range(a,4)]
null,s,r=invariant_forms(pairs4,Ps)
print()
print("--- rank 4 (dim-6 operators): basis p_a^2 p_b^2, 10 dof; rank=%d, null dim=%d ---"%(r,null.shape[0]))
for v in null:
    print("   ",{str(pairs4[n]):round(float(v[n]),6) for n in range(len(pairs4)) if abs(v[n])>1e-8})
print()
print("  analytic expectation: H_4-invariant = span{sum p_a^4 , sum_{a<b} p_a^2 p_b^2}  (dim 2)")
print("  O(4)-invariant subspace = span{ |p|^4 }  (dim 1)  => O(4)-BREAKING direction exists at rank 4")
print()
print("--- rank 2 (dim-4 operators) recomputed with same code ---")
pairs2=[(0,0),(1,1),(2,2),(3,3),(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
# use p_a p_b instead of p_a^2 p_b^2 ; reuse a direct linear solve since forms are linear in c
def rank2():
    Mat=[]
    idx=[(i,j) for i in range(4) for j in range(i,4)]
    def symE(i,j):
        E=np.zeros((4,4)); E[i,j]+=1.0; E[j,i]+=1.0
        if i==j: E[i,j]=1.0
        return E
    basis=[symE(i,j) for (i,j) in idx]
    rows=[]
    for M in H4:
        for (i,j) in idx:
            row=[]
            for n,B in enumerate(basis):
                row.append((M.T@B@M)[i,j]-B[i,j])
            rows.append(row)
    A=np.array(rows)
    u,s,vt=np.linalg.svd(A,full_matrices=False)
    r=np.sum(s>1e-9*s[0])
    return vt[r:],basis,idx,r
null2,basis,idx,r2=rank2()
print("  null dim = %d  (expected 1 = delta)"%null2.shape[0])
for v in null2:
    T=sum(v[n]*basis[n] for n in range(len(basis)))
    print("   T diag =",np.round(np.diag(T),8)," max|offdiag| = %.2e"%np.max(np.abs(T-np.diag(np.diag(T)))))
    print("   proportional to delta:", np.max(np.abs(T-np.diag(np.diag(T))))<1e-9 and np.ptp(np.diag(T))<1e-9)
print()
print("=== THEOREM 9 ===")
print("  rank 2 (dim-4): H_4-invariant space is 1-dim = c*delta, which IS O(4)-invariant")
print("  rank 4 (dim-6): H_4-invariant space is 2-dim, 1 O(4)-inv + 1 O(4)-BREAKING (sum p_a^4)")
print("  => NO H_4-invariant, O(4)-breaking operator of dimension 4 exists")
print("  => the lowest O(4)-breaking artifact in an H_4-invariant lattice gauge theory is DIMENSION 6")
print("  => artifact = O(a^2)  =>  (H-rot) with theta = 2")
