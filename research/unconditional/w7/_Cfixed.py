import numpy as np, scipy.sparse as sp
print("EST PEAK: 0.001 GB")
print("=== C-fixed states: j even and m=n=0 on BOTH links ===")
print("%-4s %-6s %-10s %-10s %-18s %-12s %-10s"%(
  "jm","d","#fix/link","(#fix)^2","dim+-dim- (measured)","floor(jm/2)+1","match"))
for jm in range(1,11):
    B=[(j,m,n) for j in range(0,jm+1) for m in range(-j,j+1,2) for n in range(-j,j+1,2)]
    index={b:i for i,b in enumerate(B)}; dl=len(B)
    def Ci(i):
        j,m,n=B[i]; return index[(j,-m,-n)]
    fixed=[]
    for ii in range(dl*dl):
        i1,i2=ii//dl, ii%dl
        if Ci(i1)*dl+Ci(i2)==ii: fixed.append(ii)
    nfix_link=sum(1 for (j,m,n) in B if m==0 and n==0)
    # measured dim+ - dim- for sparse C-orbits
    seen=set(); p=0; q=0
    for ii in range(dl*dl):
        if ii in seen: continue
        jj=Ci(ii//dl)*dl+Ci(ii%dl)
        if jj==ii: p+=1; seen.add(ii)
        else: p+=1; q+=1; seen.add(ii); seen.add(jj)
    print("%-4d %-6d %-10d %-10d %-18d %-12d %-10s"%(
        jm,dl,nfix_link,nfix_link**2,p-q,nfix_link,
        "YES" if p-q==nfix_link**2 else "NO"))
print()
print("=== also: #(j even) per link = floor(jm/2)+1 ===")
for jm in (1,2,3,4,9,10):
    ne=sum(1 for j in range(0,jm+1) if j%2==0)
    nj0=sum(1 for j in range(0,jm+1) for m in range(-j,j+1,2) for n in range(-j,j+1,2) if m==0 and n==0)
    print("  jm=%2d : #j even=%d  #(m=n=0 states)=%d  floor(jm/2)+1=%d"%(jm,ne,nj0,jm//2+1))
