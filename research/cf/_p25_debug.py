import itertools, numpy as np
from math import comb
exec(open("research/cf/_p25_pointgroup.py").read().split("# ------------------------------------------------------------- Burnside")[0])
# now ALL, MT, fixed_states_for, masks, CAT available
def prodCat(S):
    p=1
    for s in range(V):
        k=sum(1 for l in inc[s] if (S>>l[0])&1)//2
        p*=CAT[k]
    return p
ident=[g for g in ALL if g[0]==(0,0,0) and np.array_equal(g[1],np.eye(3,dtype=int))][0]
sub=list(masks[:5])
print("identity: fixed_states_for vs prodCat")
for S in sub:
    print("  S=%7d  fixed=%d  prodCat=%d"%(int(S),fixed_states_for(ident,int(S)),prodCat(int(S))))
tr=[g for g in ALL if g[0]==(1,0,0) and np.array_equal(g[1],np.eye(3,dtype=int))][0]
print("translation (1,0,0): lmap identity?",np.array_equal(tr[2],np.arange(24)),"  osg all +1?",bool(np.all(tr[3]==1)))
for S in sub:
    print("  S=%7d  fixed=%d  prodCat=%d"%(int(S),fixed_states_for(tr,int(S)),prodCat(int(S))))
print("sum over all subgraphs, identity:",sum(fixed_states_for(ident,int(S)) for S in masks))
print("N_total:",int(sum(prodCat(int(S)) for S in masks)))
