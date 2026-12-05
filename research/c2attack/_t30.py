import time, mpmath as mp
mp.mp.dps = 40
t0=time.time()
beta=mp.mpf(320); nmax=400
I1=mp.besseli(1,beta)
r=[mp.mpf(0)]*(nmax+2)
for n in range(1,nmax+2):
    r[n]=n*mp.besseli(n,beta)/I1
print("time for besseli:", time.time()-t0)
print("r_1=",r[1]," r_10=",mp.nstr(r[10],5)," r_320=",mp.nstr(r[320],5)," r_400=",mp.nstr(r[400],5))
print("tail ratio r400/r320=", mp.nstr(r[400]/r[320],5))
