import time
import mpmath as mp
mp.mp.dps = 45
t0=time.time(); print("EST PEAK: 0.0000 GB")
PI=mp.pi
def ive_list(beta,nmax):
    e=mp.e**(-beta); return [mp.besseli(n,beta)*e for n in range(nmax+1)]
def crit(beta,m,nmax,NEX=6,NS=96):
    ive=ive_list(beta,nmax); rho=[mp.mpf(0)]*(nmax+1)
    for n in range(2,nmax+1): rho[n]=mp.mpf(n)*(ive[n]/ive[1])**m
    Se=sum(mp.mpf(n)*rho[n] for n in range(2,nmax+1) if n%2==0)
    So_hi=sum(mp.mpf(n)*rho[n] for n in range(NEX+1,nmax+1) if n%2==1)
    Se_hi=sum(mp.mpf(n)*rho[n] for n in range(NEX+1,nmax+1) if n%2==0)
    best=None
    for j in range(NS):
        s=(PI/2)*mp.mpf(j)/NS; c=mp.cos(s)
        Dbar=1+2*rho[2]*c
        for n in range(3,NEX+1):
            Dbar+=rho[n]*(mp.sin(n*s)/mp.sin(s) if s!=0 else mp.mpf(n))
        Dbar-=So_hi+c*Se_hi
        val=Dbar*(1-mp.e**(-2*beta*c))-2*c*Se
        if best is None or val<best[0]: best=(val,s)
    return best
for m,bs in ((4,"6.0"),(4,"6.2"),(9,"13.5"),(9,"13.8"),(16,"24.0")):
    beta=mp.mpf(bs); nm=int(3.3*float(beta))+90
    b=crit(beta,m,nm); b2=crit(beta,m,nm+60)
    print("m=%-2d beta=%-6s crit=%-14s arg=%-8s (nmax+60: %-14s)"%(m,bs,mp.nstr(b[0],8),mp.nstr(b[1],5),mp.nstr(b2[0],8)))
print("done %.1fs"%(time.time()-t0))
