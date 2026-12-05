import mpmath as mp
mp.mp.dps=40
beta=mp.mpf(80); m=4; nmax=260
I1=mp.besseli(1,beta)
r=[mp.mpf(0)]*(nmax+2)
for n in range(1,nmax+2): r[n]=n*mp.besseli(n,beta)/I1
B=[mp.mpf(0)]*(nmax+1)
for n in range(1,nmax+1): B[n]=r[n]**m*mp.mpf(n)**(1-m)
th=mp.mpf('2.7'); st=mp.sin(th)
print("sin(2.7)=",mp.nstr(st,10))
s=mp.mpf(0)
for n in range(1,21):
    t=B[n]*mp.sin(n*th)/st
    s+=t
    print(n, "B=",mp.nstr(B[n],6), "chi=",mp.nstr(mp.sin(n*th)/st,6), "term=",mp.nstr(t,6), "cum=",mp.nstr(s,8))
