import itertools, numpy as np
print("EST PEAK: 0.01 GB")
print("=== jm=1, 4-link GI sector: enumerate states and K = t1^(#links with j=1) ===")
print("    each link: j in {0,1}; j=0 -> (m,n)=(0,0); j=1 -> (m,n) in {(+-1,+-1)}")
links=[]
for j in (0,1):
    if j==0: links.append((j,0,0))
    else:
        for m in (-1,1):
            for n in (-1,1): links.append((j,m,n))
print("  link states:",links)
cnt={}
states=[]
for a,b,c,d in itertools.product(links,repeat=4):
    if a[1]+b[1]+c[1]+d[1]!=0: continue
    if a[2]+b[2]+c[2]+d[2]!=0: continue
    n1=sum(1 for x in (a,b,c,d) if x[0]==1)
    states.append((a,b,c,d))
    cnt[n1]=cnt.get(n1,0)+1
print()
print("  n1 = #links with j=1  ->  count  ->  K")
for n1 in sorted(cnt):
    print("   %d  ->  %2d  ->  K = t1^%d"%(n1,cnt[n1],n1))
print("  total dimG =",sum(cnt.values()))
print()
print("  checks:")
print("    dimG == 61 ?", sum(cnt.values())==61)
print("    n1 values present:",sorted(cnt))
print("    K=t1 (n1=1) present?", 1 in cnt, "  <-- must be False")
print("    counts 1,24,36 match?", cnt.get(0)==1 and cnt.get(2)==24 and cnt.get(4)==36)
print()
print("=== structural reason: sum m = 0 forces #(+1) = #(-1) => n1 is EVEN ===")
print("    => K in {1, t1^2, t1^4}; K=t1 (odd n1) impossible in the GI sector")
print()
print("=== so (9/8) is structurally impossible: ===")
print("    (15/8) comes from lambda1-lambda2 = 3 - 9/8 = 15/8, with K=t1^2")
print("    (9/8) would need t2 = exp((15/8)beta_s) * t1 , i.e. K=t1 -- excluded")
