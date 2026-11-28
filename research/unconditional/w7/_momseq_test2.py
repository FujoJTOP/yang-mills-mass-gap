import numpy as np
from scipy.special import ive
print("EST PEAK: 0.05 GB")
print("=== CORRECTED: complete monotonicity of t_j  <=>  (-1)^k Delta^k t_j >= 0 ===")
for beta in (0.5,1.0,2.0,3.0,5.0,10.0):
    t=np.array([ive(j+1,beta)/ive(1,beta) for j in range(0,30)])
    d=t.copy()
    allok=True
    print("  beta=%-5.1f t_0..t_5 = %s"%(beta,np.round(t[:6],8)))
    for k in range(1,9):
        d=np.diff(d)
        cand=((-1.0)**k)*d
        ok=bool(np.all(cand>=-1e-14))
        print("             (-1)^%d Delta^%d : min=%+.4e   >=0? %s"%(k,k,cand.min(),ok))
        if not ok: allok=False
    print("        => completely monotone (=> Hausdorff moment seq.)? %s"%allok)
    print()
