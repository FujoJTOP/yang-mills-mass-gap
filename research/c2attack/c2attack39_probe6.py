import time
t0 = time.time()
def guard():
    if time.time()-t0 > 185:
        print("TIME GUARD"); raise SystemExit(3)
print("EST PEAK: 0.30 GB")
import numpy as np
from scipy.special import ive
from scipy.fft import dct
import numpy.polynomial.chebyshev as CH
rng = np.random.default_rng(2026)

def rseq(beta, N):
    i0 = ive(0, beta)
    return np.array([ive(n, beta)/i0 for n in range(N+1)])

def coeffs(f, N):
    x = np.cos(np.pi*np.arange(N+1)/N)
    a = dct(f(x), type=1)/N
    a[0] *= 0.5; a[N] *= 0.5
    return a

def crit_c(cG, beta, th, N=None):
    if N is None: N = len(cG)-1
    r = rseq(beta, N)
    cH = cG*r
    u = np.cos(th)
    H = CH.chebval(u, cH)
    c1 = CH.chebder(cH); c2 = CH.chebder(c1)
    H1 = CH.chebval(u, c1); H2 = CH.chebval(u, c2)
    return (H2*H - H1*H1)/(H*H)

th = np.concatenate([np.linspace(1e-5,1e-3,25), np.linspace(1e-3,np.pi-1e-3,4000), np.linspace(np.pi-1e-3,np.pi-1e-5,25)])

print("=== A. second variation at G=1: directions with D2Phi>0 and <0 ===")
beta=2.3; N=8
r=rseq(beta,N)
# H1 = T_b^{-1}(1-u^2)  -> T_b H1 = 1-u^2 ;  phi=1-u^2 ; -d_u^2 phi^2 = -(-2+12u^2)=2-12u^2
for (nm, targ) in [("T_b^{-1}(1-u^2)", lambda x: 1-x*x), ("T_b^{-1}(u)", lambda x: x)]:
    H = coeffs(targ, N)/r
    u0 = np.array([0.0, 0.3])
    uu = np.cos(np.pi*np.arange(64)/63)
    QQ = (CH.chebval(uu, coeffs(targ,N)))**2
    cQ = dct(QQ,type=1)/63; cQ[0]*=0.5; cQ[63]*=0.5
    ana = -CH.chebval(u0, CH.chebder(CH.chebder(cQ)))
    # numeric
    eps=1e-4
    def Phi(c, th):
        return crit_c(c, beta, th)
    num=[]
    for u_ in u0:
        t_=np.array([np.arccos(u_)])
        num.append((Phi(eps*H,t_)-2*Phi(np.eye(1,N+1)[0],t_)+Phi(-eps*H,t_))[0]/eps**2)
    print("  H=%s :  -d_u^2[(T_bH/T_bG)^2] at u=0,0.3 = %s ; numeric = %s"%(nm,np.round(ana,6),np.round(num,6)))
    guard()

print("\n=== B. required table: random cubics / quartics, signed Chebyshev coeffs, G>0 ===")
def rand_poly(rng, deg):
    c = np.zeros(deg+1)
    c[0] = rng.uniform(0.6,1.6)
    for k in range(1,deg+1):
        c[k] = rng.uniform(-1,1)*rng.choice([0.15,0.3,0.5,0.8])*c[0]
    return c
xg = np.cos(np.linspace(1e-4,np.pi-1e-4,4001)); tg = np.arccos(xg)
def lcdef(c):
    G=CH.chebval(xg,c); G1=CH.chebval(xg,CH.chebder(c)); G2=CH.chebval(xg,CH.chebder(CH.chebder(c)))
    return ((G2*G-G1*G1)/(G*G)).max()
BETAS=[0.1,1.0,2.3,10.0,50.0]
for deg in [3,4]:
    LC=[]; ALL=[]; t=0
    while len(LC)<350 and t<400000:
        t+=1
        c=rand_poly(rng,deg)
        if CH.chebval(xg,c).min()<=1e-3: continue
        ALL.append(c)
        if lcdef(c)<=1e-9: LC.append(c)
    LC=LC[:320]; ALL=ALL[:320]
    print("  degree %d:  320 log-concave (of %d log-positive tries=%d) + 320 arbitrary"%(deg,len(ALL),t))
    for tag,S in [("log-concave",LC),("all G>0  ",ALL)]:
        M=np.zeros((len(S),len(BETAS)))
        for i,c in enumerate(S):
            for j,b in enumerate(BETAS): M[i,j]=crit_c(c,b,tg).max()
            guard()
        for j,b in enumerate(BETAS):
            q=np.quantile(M[:,j],[0,0.25,0.5,0.75,1.0])
            print("     %s beta=%5.1f  min=%+ .4e q25=%+ .4e med=%+ .4e q75=%+ .4e max=%+ .4e viol=%d/%d"%(tag,b,q[0],q[1],q[2],q[3],q[4],(M[:,j]>0).sum(),len(S)))
        if tag.startswith("log"):
            jw=np.unravel_index(np.argmax(M),M.shape)
            print("       worst sample: beta=%.1f value=%+ .3e coeffs=%s lc-defect=%+ .2e"%(BETAS[jw[1]],M[jw],np.round(S[jw[0]],4),lcdef(S[jw[0]])))

print("\n=== C. cubic products G=prod(u+alpha_i), alpha_i>=1 ===")
best=(-9e9,None)
for i in range(200):
    al=np.exp(rng.uniform(0,np.log(30),3))
    f=lambda x,al=al: (x+al[0])*(x+al[1])*(x+al[2])
    c=coeffs(f,16)
    # normalise so G(0)=1 is irrelevant (0-homog); scale to moderate
    c=c/CH.chebval(0.0,c)
    row=[crit_c(c,b,tg).max() for b in [0.1,2.3,10.0]]
    if max(row)>best[0]: best=(max(row),al,row)
    guard()
print("  worst over 200 random triples:", np.round(best[0],6), " alphas=",np.round(best[1],3), " per-beta=",np.round(best[2],6))
for al in [(1.001,1.001,1.001),(1.05,1.5,4.0),(2,2,2),(1.2,3,12),(10,10,10)]:
    f=lambda x,al=al:(x+al[0])*(x+al[1])*(x+al[2])
    c=coeffs(f,16); c=c/CH.chebval(0.0,c)
    print("  alpha=%s :"%(np.round(al,3),), " ".join("%+ .4e"%crit_c(c,b,tg).max() for b in [0.1,2.3,10.0]))

print("\n=== D. closure test: K(G) => K(e^{ku}G) ?  (log-linear multipliers) ===")
def cr(f,b,N=256): return crit_c(coeffs(f,N),b,tg).max()
for nm,f in [("1",lambda x:np.ones_like(x)),("(1-u^2)",lambda x:1-x*x),
             ("(1+0.5u)^2",lambda x:(1+0.5*x)**2),("e^{-6(u-0.2)^2}",lambda x:np.exp(-6*(x-0.2)**2)),
             ("(1+u)^0.3(1-u)^0.7",lambda x:(1+x)**0.3*(1-x)**0.7)]:
    for k in [0.5,1.5,-2.0]:
        a=cr(f,2.3); b=cr(lambda x,f=f,k=k: np.exp(k*x)*f(x),2.3)
        print("   %-20s k=%+.1f :  K(G)=%+ .3e   K(e^{ku}G)=%+ .3e   %s"%(nm,k,a,b,"OK" if b<=0 else "VIOLATION"))
    guard()

print("\n=== E. random log-concave polys of degree 5..8 (extra) ===")
for deg in [5,6,8]:
    cnt=0; viol=0; worst=-9e9; t=0
    while cnt<150 and t<300000:
        t+=1
        c=rand_poly(rng,deg)
        if CH.chebval(xg,c).min()<=1e-3: continue
        if lcdef(c)>1e-9: continue
        cnt+=1
        for b in [0.1,2.3,10.0]:
            v=crit_c(c,b,tg).max()
            worst=max(worst,v); viol+= (v>0)
        guard()
    print("  deg=%d: %d log-concave samples, worst max(logH)''=%+ .3e, violations=%d"%(deg,cnt,worst,viol))

print("\nDONE %.1f s"%(time.time()-t0))


