import numpy as np
from scipy.linalg import expm
print("EST PEAK: 0.03 GB")
print("="*78)
print("R127 (round 14): is  Sigma_{00}=Sigma_{22}=0 (and K decreasing) => sign POSITIVE ?")
print("="*78)
print()
rng=np.random.default_rng(111)
def test(n,zero_diag_idx,bs,trials=3000):
    neg=0; pos=0; worst=0.0
    for _ in range(trials):
        A=rng.normal(size=(n,n)); S=(A+A.T)/2
        for i in zero_diag_idx: S[i,i]=0.0
        k=np.array([0.3**min(j,4) for j in range(n)])
        K=np.diag(k)
        E=expm(bs*S); T=E@K@E
        w,V=np.linalg.eigh(T)
        if w[0]<=0 or w[-1]<=0: continue
        idx=np.argsort(w)[::-1]; V=V[:,idx]
        d=V[:,0]@S@V[:,0]-V[:,1]@S@V[:,1]
        if d<-1e-10: neg+=1; worst=min(worst,d)
        elif d>1e-10: pos+=1
    return neg,pos,worst
print("  n=3, zero diagonals {0,2}  (the R126 structure), K=diag(1,0.3,0.3^4)")
for bs in (0.2,0.5,1.0,2.0,4.0):
    neg,pos,worst=test(3,{0,2},bs)
    print("    bs=%-5.1f : positive %-5d  negative %-5d   most negative %+.3e"%(bs,pos,neg,worst))
print()
print("  n=4, zero diagonals {0,2,3} , K=diag(1,0.3,0.3^4,0.3^4)")
for bs in (0.5,1.0,2.0):
    neg,pos,worst=test(4,{0,2,3},bs,2000)
    print("    bs=%-5.1f : positive %-5d  negative %-5d   most negative %+.3e"%(bs,pos,neg,worst))
print()
print("  CONTROL:  n=3, NO zero diagonals forced (fully random symmetric Sigma)")
for bs in (0.5,1.0,2.0):
    neg,pos,worst=test(3,set(),bs)
    print("    bs=%-5.1f : positive %-5d  negative %-5d   most negative %+.3e"%(bs,pos,neg,worst))
print()
print("  === if the zero-diagonal rows show negative cases, the conjecture is FALSE ===")
