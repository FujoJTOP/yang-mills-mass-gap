import time
t0 = time.time()
def guard():
    if time.time()-t0 > 190:
        print("TIME GUARD"); raise SystemExit(3)
print("EST PEAK: 0.25 GB")
import numpy as np
from scipy.special import ive
from scipy.fft import dct
import numpy.polynomial.chebyshev as CH
rng = np.random.default_rng(31337)

def rseq(beta, N):
    i0 = ive(0, beta)
    return np.array([ive(n, beta)/i0 for n in range(N+1)])

def coeffs(f, N):
    x = np.cos(np.pi*np.arange(N+1)/N)
    a = dct(f(x), type=1)/N
    a[0] *= 0.5; a[N] *= 0.5
    return a

def crit_c(cG, beta, th, s=1.0):
    N = len(cG)-1
    r = rseq(beta, N)
    cH = cG*(r**s)
    u = np.cos(th)
    H = CH.chebval(u, cH)
    c1 = CH.chebder(cH); c2 = CH.chebder(c1)
    H1 = CH.chebval(u, c1); H2 = CH.chebval(u, c2)
    return (H2*H - H1*H1)/(H*H), H

th = np.concatenate([np.linspace(1e-5,1e-3,25), np.linspace(1e-3,np.pi-1e-3,3000), np.linspace(np.pi-1e-3,np.pi-1e-5,25)])

print("=== A. fractional-power path  s in [0,1]:  does (log T_b^s G)'' decrease in s? ===")
def fracpath(name, f, beta, N=512, us=(-0.8,-0.2,0.3,0.85)):
    cG = coeffs(f, N)
    svals = np.linspace(0,1,21)
    out=[]; minH=[]
    for s in svals:
        v, H = crit_c(cG, beta, np.arccos(np.array(us)), s=s)
        out.append(v); minH.append(H.min())
        guard()
    out=np.array(out); minH=np.array(minH)
    d=np.diff(out,axis=0)
    print("  %-26s beta=%5.2f nincrease=%s maxdiff=%s minG_s=%+.2e"%(name,beta,(d>1e-9).sum(axis=0),np.round(d.max(axis=0),7),min(minH)))
    if (d>1e-9).sum()>0 or min(minH)<=0:
        for i,uu in enumerate(us):
            print("      u=%+.2f:"%uu," ".join("%+.2e"%x for x in out[:,i]))
for beta in [0.5,2.3,10.0]:
    for nm,ff in [("G=(1-u^2)^0.2",lambda x:(1-x*x)**0.2),
                  ("G=(1-u^2)^2",lambda x:(1-x*x)**2),
                  ("G=e^{-|u|}",lambda x:np.exp(-np.abs(x))),
                  ("G=e^{u}",lambda x:np.exp(x)),
                  ("G=(1+0.5u)^2",lambda x:(1+0.5*x)**2),
                  ("G=(1+u)^0.3(1-u)^0.7",lambda x:(1+x)**0.3*(1-x)**0.7),
                  ("G=e^{-6(u-0.2)^2}",lambda x:np.exp(-6*(x-0.2)**2))]:
        fracpath(nm, ff, beta)
        guard()

print("\n=== B. positivity of fractional kernels K_s(u,w)=r0^s + 2 sum r_n^s T_n(u)T_n(w) ===")
for beta in [0.5,2.3,10.0]:
    N=400; r=rseq(beta,N)
    uu=np.cos(np.linspace(0.02,np.pi-0.02,60))
    for s in [0.25,0.5,0.75,1.0]:
        K = r[0]**s*np.ones((len(uu),len(uu)))
        for n in range(1,N+1):
            K += 2*(r[n]**s)*np.outer(CH.chebval(uu,[0]*n+[1]),CH.chebval(uu,[0]*n+[1]))
        print("  beta=%5.2f s=%.2f  min K_s=%+ .4e   (>=0?)"%(beta,s,K.min()))
        guard()

print("\n=== C. hill-climb with STRICT convexity (sorted slopes, positive) ===")
def build_V(kn, sl):
    xs=np.r_[-1.0,kn,1.0]; vs=[0.0]
    for i in range(len(sl)): vs.append(vs[-1]+sl[i]*(xs[i+1]-xs[i]))
    return lambda x: np.interp(x,xs,np.array(vs))
def score(V,beta,N=512):
    xg=np.linspace(-1,1,2001); vv=V(xg)
    return crit_c(coeffs(lambda x: np.exp(-(V(x)-vv.min())),N),beta,th)[0].max()
best=(-9e9,None)
for tr in range(60):
    nk=int(rng.integers(2,7))
    kn=np.sort(rng.uniform(-0.9,0.9,nk))
    sl=np.sort(rng.uniform(0.05,2.0,nk+1))   # strictly increasing positive slopes => convex
    V=build_V(kn,sl)
    b=[0.3,1.0,2.3,10.0][tr%4]
    sc=score(V,b)
    if sc>best[0]: best=(sc,(tr,b,nk))
    guard()
print("  random convex PWL: best=%+ .4e at %s"%(best[0],best[1]))
kn=np.sort(rng.uniform(-0.9,0.9,5)); sl=np.sort(rng.uniform(0.05,2.0,6))
b=2.3; cur=score(build_V(kn,sl),b)
for it in range(150):
    kn2=np.clip(np.sort(kn+rng.normal(0,0.06,len(kn))),-0.96,0.96)
    sl2=np.sort(np.clip(sl*np.exp(rng.normal(0,0.15,len(sl))),0.01,8.0))
    sc=score(build_V(kn2,sl2),b)
    if sc>cur: cur=sc; kn,sl=kn2,sl2
    guard()
print("  refined (convex PWL, beta=2.3): best=%+ .4e"%cur)
print("  slopes:",np.round(sl,3)," knots:",np.round(kn,3))

print("\n=== D. second variation sign: is Phi_u concave in G? ===")
beta=2.3; N=24
def phi(cG, th):
    return crit_c(cG, beta, th)[0]
for (n1,f1,n2,f2) in [("(1+u)^2",lambda x:(1+x)**2,"e^{0.9u}",lambda x:np.exp(0.9*x)),
                      ("e^{-u^2}",lambda x:np.exp(-x*x),"1+0.6u",lambda x:1+0.6*x),
                      ("(1-u^2)",lambda x:1-x*x,"e^{1.5u}",lambda x:np.exp(1.5*x))]:
    cG=coeffs(f1,N); cH=coeffs(f2,N)
    tp=np.array([0.5,1.2,2.2]); tt=np.arccos(tp)
    eps=1e-3
    num=(phi(cG+eps*cH,tt)-2*phi(cG,tt)+phi(cG-eps*cH,tt))/eps**2
    # analytic -d_u^2[(TbH/TbG)^2]
    r=rseq(beta,N); u=tp
    HG=CH.chebval(u,cG*r); HH=CH.chebval(u,cH*r)
    uu=np.cos(np.pi*np.arange(N+1)/N)
    QQ=(CH.chebval(uu,cH*r)/CH.chebval(uu,cG*r))**2
    cQ=dct(QQ,type=1)/N; cQ[0]*=0.5; cQ[N]*=0.5
    ana=-CH.chebval(u,CH.chebder(CH.chebder(cQ)))
    print("  %-10s + %-10s : num d2Phi = %s   (positive => locally CONVEX)"%(n1,n2,np.round(num,5)))
    print("        ana=-d_u^2[(TbH/TbG)^2] =",np.round(ana,5))
    guard()

print("\nDONE %.1f s"%(time.time()-t0))
