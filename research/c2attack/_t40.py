import mpmath as mp
mp.mp.dps=40
beta=mp.mpf(1); m=2; nmax=120
I1=mp.besseli(1,beta)
r=[mp.mpf(0)]*(nmax+2)
for n in range(1,nmax+2): r[n]=n*mp.besseli(n,beta)/I1
B=[mp.mpf(0)]*(nmax+1)
for n in range(1,nmax+1): B[n]=r[n]**m*mp.mpf(n)**(1-m)
def Zseries(th):
    st=mp.sin(th); s=mp.mpf(0)
    for n in range(1,nmax+1): s+=B[n]*mp.sin(n*th)/st
    return s
def Zclosed(th):
    y=2*beta*mp.cos(th/2); return mp.besseli(1,y)/y
print("theta   Zseries(normalised to th=0.3)   Zclosed(normalised)   ratio")
a=Zseries(mp.mpf('0.3')); b=Zclosed(mp.mpf('0.3'))
for ts in ['0.3','0.8','1.2','1.5708','2.0','2.5','3.0']:
    t=mp.mpf(ts)
    print("%-8s %-22s %-22s %s"%(ts, mp.nstr(Zseries(t)/a,12), mp.nstr(Zclosed(t)/b,12), mp.nstr((Zseries(t)/a)/(Zclosed(t)/b),8)))
