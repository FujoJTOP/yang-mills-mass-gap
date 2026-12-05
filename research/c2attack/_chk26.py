import time
import mpmath as mp
mp.mp.dps = 30
t0=time.time(); print("EST PEAK: 0.0000 GB")
PI=mp.pi
def ive_list(beta,nmax):
    e=mp.e**(-beta); return [mp.besseli(n,beta)*e for n in range(nmax+1)]
print("== (i) I_n/I_1 increasing in beta? (n=2..8) ==")
for n in range(2,9):
    prev=None; ok=True; worst=None
    for j in range(1,80):
        b=mp.mpf(j)*mp.mpf("0.25")
        iv=ive_list(b,n+1)
        r=iv[n]/iv[1]
        if prev is not None and r < prev - mp.mpf("1e-25"):
            ok=False; worst=(b,)
        prev=r
    print("   n=%d monotone increasing: %s"%(n,ok))
def critmin(beta,m,nmax,NEX=6,NS=60):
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
print("== (ii) min_s Phi(beta): positivity on [0,beta_1], first failure ==")
for m,b1 in ((4,"6.0"),(9,"13.5"),(16,"24.0")):
    b1=mp.mpf(b1); j=0; pos=[]; neg=None
    bb=mp.mpf("0.05")
    while bb<=b1:
        nm=int(3.3*float(bb))+90
        v=critmin(bb,m,nm)
        if v[0]<=0 and neg is None: neg=(bb,v[0])
        pos.append(v[0])
        bb+=mp.mpf("0.25") if m<16 else mp.mpf("0.5")
    # first failure beyond beta_1
    bb=b1; fail=None
    while bb< b1+3:
        bb+=mp.mpf("0.05"); nm=int(3.3*float(bb))+90
        v=critmin(bb,m,nm)
        if v[0]<0: fail=(bb,v[0]); break
    print("   m=%-2d beta_1=%-6s all grid pts up to beta_1 positive: %s  min=%-12s  first fail at beta=%s (Phi=%s)"%(
        m,mp.nstr(b1,5), neg is None, mp.nstr(min(pos),8), mp.nstr(fail[0],6) if fail else "none", mp.nstr(fail[1],8) if fail else "-"))
print("done %.1fs"%(time.time()-t0))
