import numpy as np, itertools
from scipy.special import ive
print("EST PEAK: 0.01 GB")
print("=== total positivity test for K_{jk} = I_{|j-k|}(z), j,k=0..N ===")
print("    (TP_r: all r x r minors >= 0)")
for z in (0.5, 1.0, 2.5, 5.0, 10.0):
    N=10
    K=np.zeros((N+1,N+1))
    for j in range(N+1):
        for k in range(N+1):
            K[j,k]=ive(abs(j-k), z)   # ive = exponentially scaled I; same sign
    ok={}
    worst={}
    for r in (2,3,4,5):
        mn=1e300; mnset=None
        cnt=0
        for rows in itertools.combinations(range(N+1), r):
            for cols in itertools.combinations(range(N+1), r):
                d=np.linalg.det(K[np.ix_(rows,cols)])
                cnt+=1
                if d<mn: mn=d; mnset=(rows,cols)
        ok[r]= (mn >= -1e-12*max(1.0,abs(mn))) if mn is not None else True
        worst[r]=mn
    print("  z=%-5.2f : TP2=%s (min %+.3e)  TP3=%s (%+.3e)  TP4=%s (%+.3e)  TP5=%s (%+.3e)"%(
        z, ok[2],worst[2], ok[3],worst[3], ok[4],worst[4], ok[5],worst[5]))
print()
print("=== also test STRICT positivity (min minor > 0) ===")
for z in (0.5, 2.5, 10.0):
    N=8; K=np.zeros((N+1,N+1))
    for j in range(N+1):
        for k in range(N+1): K[j,k]=ive(abs(j-k), z)
    m2=min(np.linalg.det(K[np.ix_(r,c)]) for r in itertools.combinations(range(N+1),2) for c in itertools.combinations(range(N+1),2))
    print("  z=%-5.2f : min 2x2 minor = %+.3e  (strictly positive? %s)"%(z,m2,m2>0))
