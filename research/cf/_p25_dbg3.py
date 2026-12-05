import itertools, numpy as np
exec(open("research/cf/_p25_pointgroup3.py").read().split("idx = {(P.tobytes()")[0])
print("ALL[0] =",ALL[0][0].tolist(),ALL[0][1])
idx = {(P.tobytes(), t): i for i, (P, t, _, _) in enumerate(ALL)}
print("identity in idx:", (np.eye(3,dtype=int).tobytes(),(0,0,0)) in idx, len(idx))
P1,t1,lp1,_=ALL[0]; P2,t2,lp2,_=ALL[0]
comp=tuple(int(lp2[lp1[k]]) for k in range(E))
t3=tuple(int((np.array(t2)+P2@np.array(t1))[a]%Ls) for a in range(3))
key=((P2@P1).tobytes(),t3)
print("key in idx:",key in idx, " key[1]=",t3)
print("match:",tuple(ALL[idx[key]][2].tolist())==comp)
# check a rotation pair
for i in (1,7,17):
  for j in (1,7,17):
    P1,t1,lp1,_=ALL[i]; P2,t2,lp2,_=ALL[j]
    comp=tuple(int(lp2[lp1[k]]) for k in range(E))
    t3=tuple(int((np.array(t2)+P2@np.array(t1))[a]%Ls) for a in range(3))
    key=((P2@P1).tobytes(),t3)
    ok = (key in idx) and tuple(ALL[idx[key]][2].tolist())==comp
    if not ok: print("MISMATCH i,j=",i,j," P1=",P1.tolist(),"t1=",t1," P2=",P2.tolist(),"t2=",t2," key in idx:",key in idx)
