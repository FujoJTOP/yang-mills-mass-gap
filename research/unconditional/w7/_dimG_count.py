import numpy as np, itertools, time
print("EST PEAK: 0.05 GB")
t0=time.time()
def N(jm,m,n):
    # number of j with max(|m|,|n|) <= j <= jm, j = max mod 2
    j0=max(abs(m),abs(n))
    if j0>jm: return 0
    return (jm-j0)//2 + 1
print("=== dimG(jm) for 4 links, sum m = sum n = 0 (counting formula) ===")
print("%-4s %-6s %-10s %-10s"%("jm","d","dimG(count)","dimG(measured)"))
meas={1:61,2:1468,3:17124,4:124325}
for jm in range(1,9):
    pairs=[(m,n) for m in range(-jm,jm+1,2) for n in range(-jm,jm+1,2)]
    w={p:N(jm,*p) for p in pairs}
    # count 4-tuples with sum m = sum n = 0
    # group by (m,n) ; need sum of m's = 0 and n's = 0
    from collections import defaultdict
    by=defaultdict(list)
    for (m,n),wt in w.items(): by[(m,n)]=wt
    tot=0
    # iterate over pairs of pairs: (p1,p2) and (p3,p4) with m1+m2 = -(m3+m4)
    # build map from (m_sum, n_sum) -> sum of weights over ordered pairs
    S=defaultdict(int)
    for p1 in pairs:
        w1=w[p1]
        for p2 in pairs:
            S[(p1[0]+p2[0], p1[1]+p2[1])]+=w1*w[p2]
    # now tot = sum over (a,b) of S[(a,b)] * S[(-a,-b)]
    tot=0
    for (a,b),val in S.items():
        tot+=val*S.get((-a,-b),0)
    if time.time()-t0>60: print("TIME GUARD"); break
    print("%-4d %-6d %-10d %-10s"%(jm, (jm+1)**2, tot, meas.get(jm,"-")))
print("[%.0fs]"%(time.time()-t0))
