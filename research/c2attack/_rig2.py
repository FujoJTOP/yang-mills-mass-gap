import time
import mpmath as mp
mp.mp.dps = 45
t0=time.time(); print("EST PEAK: 0.0000 GB")
PI=mp.pi
def ive_list(beta,nmax):
    e=mp.e**(-beta); return [mp.besseli(n,beta)*e for n in range(nmax+1)]
def build(beta,m,nmax,NEX=6):
    ive=ive_list(beta,nmax); rho=[mp.mpf(0)]*(nmax+1)
    for n in range(2,nmax+1): rho[n]=mp.mpf(n)*(ive[n]/ive[1])**m
    Se=sum(mp.mpf(n)*rho[n] for n in range(2,nmax+1) if n%2==0)
    So_hi=sum(mp.mpf(n)*rho[n] for n in range(NEX+1,nmax+1) if n%2==1)
    Se_hi=sum(mp.mpf(n)*rho[n] for n in range(NEX+1,nmax+1) if n%2==0)
    return rho,Se,So_hi,Se_hi
def Phi(s,beta,rho,Se,So_hi,Se_hi,NEX=6):
    c=mp.cos(s); Dbar=1+2*rho[2]*c
    for n in range(3,NEX+1):
        Dbar+=rho[n]*(mp.sin(n*s)/mp.sin(s) if s!=0 else mp.mpf(n))
    Dbar-=So_hi+c*Se_hi
    return Dbar*(1-mp.e**(-2*beta*c))-2*c*Se
for m,bs in ((4,"6.0"),(9,"13.5"),(16,"24.0")):
    beta=mp.mpf(bs); nm=int(3.3*float(beta))+90
    rho,Se,So_hi,Se_hi=build(beta,m,nm)
    c0=mp.mpf("0.01"); send=PI/2-c0
    NS=2000; h=send/NS
    mn=None; dmax=mp.mpf(0)
    for j in range(NS+1):
        s=send*mp.mpf(j)/NS
        v=Phi(s,beta,rho,Se,So_hi,Se_hi)
        if mn is None or v<mn[0]: mn=(v,s)
        if j<NS:
            v2=Phi(s+h,beta,rho,Se,So_hi,Se_hi)
            d=abs((v2-v)/h)
            if d>dmax: dmax=d
    Dbar_edge=1+2*rho[2]*c0-So_hi-c0*Se_hi
    corner=2*c0*(Dbar_edge*beta*(1-beta*c0)-Se)
    print("m=%-2d beta=%-6s  minPhi|[0,pi/2-0.01]=%-12s at s=%-7s  max|Phi'|=%-9s  Lip-corrected=%-12s  corner>%s"%(
        m,bs,mp.nstr(mn[0],9),mp.nstr(mn[1],6),mp.nstr(dmax,7),mp.nstr(mn[0]-dmax*h,8),mp.nstr(corner,8)))
print("done %.1fs"%(time.time()-t0))
