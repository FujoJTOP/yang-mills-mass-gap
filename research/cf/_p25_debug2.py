import itertools, numpy as np
from math import comb
exec(open("research/cf/_p25_pointgroup.py").read().split("# ------------------------------------------------------------- Burnside")[0])
# composition test: does lmap compose as a group action?
idx={(tuple(t),P.tobytes()):i for i,(t,P,_,_) in enumerate(ALL)}
bad=0; tested=0
for i in range(0,384,17):
    for j in range(0,384,23):
        t1,P1,lp1,os1=ALL[i]; t2,P2,lp2,os2=ALL[j]
        comp=np.array([lp2[lp1[k]] for k in range(E)])
        t3=tuple((t2[a]+sum(P2[a,b]*t1[b] for b in range(3)))%2 for a in range(3))
        P3=(P2@P1)
        key=(t3,P3.tobytes())
        tested+=1
        if key not in idx or not np.array_equal(ALL[idx[key]][2],comp): bad+=1
print("composition test: tested=%d bad=%d"%(tested,bad))
# distinct link perms
print("distinct lmaps =",len(set(tuple(lp.tolist()) for _,_,lp,_ in ALL)))
# overcount diagnosis: pairings vs singlets
for k in (1,2,3):
    n_pair=comb(2*k,k)//2*1
    import math
    pair=math.prod(range(2*k-1,0,-2))
    print("k=%d : pairings=%d , Cat(k)=%d (singlet dim)"%(k,pair,comb(2*k,k)//(k+1)))
