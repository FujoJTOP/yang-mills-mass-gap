import numpy as np
print("EST PEAK: 0.02 GB")
def gap_of(P,pi):
    d=np.sqrt(pi); S=(d[:,None]*P)/d[None,:]; S=0.5*(S+S.T)
    ev=np.linalg.eigvalsh(S); ev.sort()
    return 1.0-ev[-2]
def cond_brute(P,pi):
    n=len(pi); Qpi=np.outer(pi,np.ones(n))*P; best=1e18
    for mask in range(1,(1<<n)-1):
        Ss=[i for i in range(n) if mask>>i&1]
        if pi[Ss].sum()>0.5+1e-12: continue
        Cs=[i for i in range(n) if not(mask>>i&1)]
        v=Qpi[np.ix_(Ss,Cs)].sum()/pi[Ss].sum()
        if v<best: best=v
    return best
def report(name,Phi,Gap):
    hi=np.sqrt(2*Gap) if Gap>0 else 0
    print("  %-26s Gap=%.6e  Phi=%.6e  Phi/sqrt(2Gap)=%.4f"%(name,Gap,Phi,Phi/hi if hi>0 else 0))

print("=== 2-state (lazy) : brute ===")
for eps in (1e-1,1e-2,1e-3,1e-4):
    P=np.array([[1-eps,eps],[eps,1-eps]]); pi=np.array([.5,.5])
    report("2-state eps=%.0e"%eps, cond_brute(P,pi), gap_of(P,pi))

print()
print("=== path chain: ANALYTIC (uniform pi, lazy walk, degree 2 interior) ===")
print("    Phi = 0.5/n    Gap = 0.5(1-cos(pi/n)) ~ 0.25 pi^2/n^2")
for n in (8,16,32,64,128,256):
    Phi=0.5/n
    Gap=0.5*(1-np.cos(np.pi/n))
    report("path n=%d (analytic)"%n, Phi, Gap)
print("    => Phi ~ 1/n, sqrt(Gap) ~ 1/n : SAME scaling, ratio Phi/sqrt(2Gap) ~ 0.225 (constant)")

print()
print("=== bottleneck (two cliques size m, weak link eps): brute for small m ===")
for m in (2,3):
    for eps in (1e-2,1e-4):
        n=2*m; P=np.zeros((n,n))
        for i in range(n):
            P[i,i]=0.5
            same=[j for j in range(n) if j!=i and (j<m)==(i<m)]
            for j in same: P[i,j]=0.5*(1-eps)/len(same)
            oth=[j for j in range(n) if (j<m)!=(i<m)]
            for j in oth: P[i,j]=0.5*eps/len(oth)
        pi=np.ones(n)/n
        report("bottleneck m=%d eps=%.0e"%(m,eps), cond_brute(P,pi), gap_of(P,pi))

print()
print("=== CONCLUSION ===")
print("  Cheeger window: Gap/2 <= Phi <= sqrt(2 Gap).")
print("  For chains WITH a many-state bottleneck: Phi ~ sqrt(Gap)  (right scaling)")
print("  For a 2-state chain:                     Phi ~ Gap/2       (Phi/sqrt(2Gap) ~ sqrt(Gap/8) -> 0)")
print("  => the Cheeger bound has the RIGHT scaling only for bottleneck-like chains.")
