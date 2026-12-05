import mpmath as mp
mp.mp.dps=40
PI=mp.pi
def ive_list(beta,nmax):
    e=mp.e**(-beta); return [mp.besseli(n,beta)*e for n in range(nmax+1)]
def data(beta,m,nmax):
    ive=ive_list(beta,nmax); rho=[mp.mpf(0)]*(nmax+1)
    for n in range(2,nmax+1): rho[n]=mp.mpf(n)*(ive[n]/ive[1])**m
    S=sum(mp.mpf(n)*rho[n] for n in range(2,nmax+1))
    Se=sum(mp.mpf(n)*rho[n] for n in range(2,nmax+1) if n%2==0)
    So=sum(mp.mpf(n)*rho[n] for n in range(3,nmax+1) if n%2==1)
    Se4=sum(mp.mpf(n)*rho[n] for n in range(4,nmax+1) if n%2==0)
    return rho,S,Se,So,Se4
for bs in ["0.05","0.1","0.3","1"]:
    beta=mp.mpf(bs); m=4; nmax=90
    rho,S,Se,So,Se4=data(beta,m,nmax)
    print("beta",bs,"rho2",mp.nstr(rho[2],4),"S",mp.nstr(S,4),"Se",mp.nstr(Se,4),"So",mp.nstr(So,4),"Se4",mp.nstr(Se4,4))
    for j in [0,6,12,18,24]:
        s=(PI/2)*mp.mpf(j)/24; c=mp.cos(s)
        Dbar=1+2*rho[2]*c-So-c*Se4
        lhs=2*c*Se; rhs=Dbar*(1-mp.e**(-2*beta*c))
        print("   s=%.3f c=%.6f Dbar=%s lhs=%s rhs=%s ok=%s"%(float(s),float(c),mp.nstr(Dbar,6),mp.nstr(lhs,6),mp.nstr(rhs,6),lhs<=rhs))
