import time
import mpmath as mp
mp.mp.dps = 35
t0=time.time(); print("EST PEAK: 0.0000 GB")
PI=mp.pi
def ive_list(beta,nmax):
    e=mp.e**(-beta); return [mp.besseli(n,beta)*e for n in range(nmax+1)]
def critmin(beta,m,nmax,NEX=6,NS=200):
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
for m,b1 in ((4,"6.0"),(9,"13.5"),(16,"24.0")):
    b1=mp.mpf(b1)
    # fine grid in the last 0.5
    mn=None; dm=mp.mpf(0); prev=None
    for j in range(51):
        b=b1-mp.mpf("0.5")+mp.mpf("0.01")*j
        nm=int(3.3*float(b))+90
        v=critmin(b,m,nm)
        if mn is None or v[0]<mn[0]: mn=(v[0],b)
        if prev is not None: 
            d=abs((v[0]-prev[0])/mp.mpf("0.01"))
            if d>dm: dm=d
        prev=v
    # coarse margin far from endpoint
    v0=critmin(mp.mpf("0.5"),m,int(3.3*0.5)+90)
    print("m=%-2d last-0.5 window (0.01 grid): min=%-12s at beta=%-7s  max|dPhi/dbeta|=%-10s  coarse(0.5)=%s"%(
        m,mp.nstr(mn[0],8),mp.nstr(mn[1],6),mp.nstr(dm,6),mp.nstr(v0[0],8)))
print("done %.1fs"%(time.time()-t0))
