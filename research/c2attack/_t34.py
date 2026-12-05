import mpmath as mp, time
def calc(dps,beta,m,theta,nmax):
    mp.mp.dps=dps
    b=mp.mpf(beta); I1=mp.besseli(1,b)
    r=[mp.mpf(0)]*(nmax+2)
    for n in range(1,nmax+2): r[n]=n*mp.besseli(n,b)/I1
    A=[mp.mpf(0)]*(nmax+1); B=[mp.mpf(0)]*(nmax+1)
    for n in range(1,nmax+1):
        A[n]=mp.mpf(1)/2*(r[n-1]+r[n+1])*r[n]**(m-1)*mp.mpf(n)**(1-m)
        B[n]=r[n]**m*mp.mpf(n)**(1-m)
    th=mp.mpf(theta); st=mp.sin(th); ct=mp.cos(th); s2=st*st
    num=den=dnum=dden=mp.mpf(0)
    for n in range(1,nmax+1):
        stn=mp.sin(n*th); ctn=mp.cos(n*th); chi=stn/st; dchi=(n*ctn*st-stn*ct)/s2
        num+=A[n]*chi; den+=B[n]*chi; dnum+=A[n]*dchi; dden+=B[n]*dchi
    F=m*(1-num/den); dF=-m*(dnum*den-num*dden)/(den*den)
    return F,dF,den,num
for (m,beta,theta) in [(16,320,'3.0'),(16,320,'2.7'),(4,320,'3.0'),(4,80,'2.7'),(9,320,'3.0')]:
    print("=== m=%d beta=%d theta=%s"%(m,beta,theta))
    for dps in [60,90,120,160,220]:
        t0=time.time()
        try:
            F,dF,den,num=calc(dps,beta,m,theta,int(100+18*beta**0.5))
            print("  dps=%3d F=%s F'=%s den=%s  %.2fs"%(dps,mp.nstr(F,18),mp.nstr(dF,18),mp.nstr(den,6),time.time()-t0))
        except Exception as e:
            print("  dps=%3d ERR %s"%(dps,e))
