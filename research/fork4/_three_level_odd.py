import numpy as np
from scipy.linalg import expm
print("EST PEAK: 0.01 GB")
print("="*78)
print("R126 (round 13): 3-level truncation WITH the odd sector")
print("="*78)
print()
print("  states:  |0> = all links trivial   K-weight 1    Sigma-diag 0")
print("           |1> = ONE link at 1/2     K-weight t    Sigma-diag s1  (!)")
print("           |2> = ALL links at 1/2    K-weight t^4  Sigma-diag 0")
print()
print("  fusion:  chi_{1/2}(U_1U_2U_3U_4) acts on the 4 links;")
print("     <1|Sigma|0> = v1 != 0   (raises one link: 0(x)1/2 contains 1/2)")
print("     <2|Sigma|1> = v2 != 0   (raises three more links)")
print("     <2|Sigma|0> = 0         (1/2^4 = 0+1+2 does NOT contain 1/2)")
print()
print("  => Sigma = [[0, v1, 0],[v1, s1, v2],[0, v2, 0]]   (s1 is the ODD-sector diagonal)")
print()
def run(v1,v2,s1,t,bs):
    S=np.array([[0,v1,0],[v1,s1,v2],[0,v2,0]],dtype=float)
    K=np.diag([1.0,t,t**4])
    E=expm(bs*S)
    T=E@K@E
    w,V=np.linalg.eigh(T); idx=np.argsort(w)[::-1]; w=w[idx]; V=V[:,idx]
    m=-np.log(w[1]/w[0])
    S1=V[:,0]@S@V[:,0]; S2=V[:,1]@S@V[:,1]
    return m,S1,S2,S
print("=== sign map over s1 (the odd-sector diagonal), v1=1, v2=0.5, t=0.3 ===")
print("  %-8s"%"s1\\bs", end="")
bslist=(0.2,0.5,1.0,2.0,4.0,8.0)
for bs in bslist: print(" %-9.1f"%bs,end="")
print()
for s1 in (-2.0,-1.0,-0.5,0.0,0.5,1.0,2.0):
    print("  %-8.1f"%s1,end="")
    for bs in bslist:
        m,S1,S2,S=run(1.0,0.5,s1,0.3,bs)
        d=S1-S2
        print(" %-9s"%("+" if d>1e-9 else ("-" if d<-1e-9 else "0")),end="")
    print()
print()
print("  => '-' means <Sigma>_1 < <Sigma>_2, which is what (I3f) REQUIRES.")
print()
print("=== the strongest negative case ===")
best=1e9; arg=None
for s1 in np.linspace(-5,5,101):
    for bs in np.linspace(0.05,10,60):
        m,S1,S2,S=run(1.0,0.5,s1,0.3,bs)
        d=S1-S2
        if d<best: best=d; arg=(s1,bs)
print("  minimum diff = %.6f  at (s1=%.2f, bs=%.2f)"%(best,arg[0],arg[1]))
print()
print("=== and what does the sign require of s1 ? ===")
for bs in (0.5,1.0,2.0):
    row=[]
    for s1 in np.linspace(-3,3,13):
        m,S1,S2,S=run(1.0,0.5,s1,0.3,bs)
        row.append((s1,S1-S2))
    negs=[s for s,d in row if d<-1e-9]
    print("  bs=%-4.1f : s1 values giving NEGATIVE diff : %s"%(bs, ("[%.2f,%.2f]"%(min(negs),max(negs))) if negs else "NONE"))
