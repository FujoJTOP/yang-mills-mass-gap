import mpmath as mp, time
for dps in [40,60,80,100]:
    mp.mp.dps=dps
    beta=mp.mpf(80); m=4; nmax=260
    I1=mp.besseli(1,beta)
    r=[mp.mpf(0)]*(nmax+2)
    for n in range(1,nmax+2): r[n]=n*mp.besseli(n,beta)/I1
    B=[mp.mpf(0)]*(nmax+1)
    for n in range(1,nmax+1): B[n]=r[n]**m*mp.mpf(n)**(1-m)
    th=mp.mpf('2.7')
    st=mp.sin(th)
    s=mp.mpf(0)
    for n in range(1,nmax+1): s+=B[n]*mp.sin(n*th)/st
    print("dps",dps,"den=",mp.nstr(s,12),"B[1],B[80],B[200],B[260]=",[mp.nstr(B[i],6) for i in (1,80,200,260)])
