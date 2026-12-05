import itertools, numpy as np
exec(open("research/cf/_p25_pointgroup3.py").read().split("idx = {(P.tobytes()")[0])
P1,t1,lp1,_=ALL[0]
print("lp1 =",lp1.tolist())
P2,t2,lp2,_=ALL[0]
comp=tuple(int(lp2[lp1[k]]) for k in range(E))
print("comp =",list(comp))
print("equal?", tuple(lp1.tolist())==comp)
print("dtype",lp1.dtype, type(lp1[0]))
img=[]
for k in range(24):
    print(k, int(lp1[k]), end="  |  ")
    if k%6==5: print()
print("type of comp[0]:",type(comp[0]))
