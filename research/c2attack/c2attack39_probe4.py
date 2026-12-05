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
rng = np.random.default_rng(991)

def rseq(beta, N):
    i0 = ive(0, beta)
    return np.array([ive(n, beta)/i0 for n in range(N+1)])

def coeffs(f, N):
    x = np.cos(np.pi*np.arange(N+1)/N)
    a = dct(f(x), type=1)/N
    a[0] *= 0.5; a[N] *= 0.5
    return a

def crit_c(cG, beta, th):
    N = len(cG)-1
    cH = cG*rseq(beta, N)
    u = np.cos(th)
    H = CH.chebval(u, cH)
    c1 = CH.chebder(cH); c2 = CH.chebder(c1)
    H1 = CH.chebval(u, c1); H2 = CH.chebval(u, c2)
    return (H2*H - H1*H1)/(H*H)

def crit_f(f, beta, N, th):
    return crit_c(coeffs(f, N), beta, th)

th = np.concatenate([np.linspace(1e-5,1e-3,25), np.linspace(1e-3, np.pi-1e-3, 4000), np.linspace(np.pi-1e-3, np.pi-1e-5, 25)])

print("=== 1. atom-power family G=(u+alpha)^m  and  e^{ku}(u+alpha)^m ===")
for alpha in [1.05, 1.5, 3.0]:
    for m in [0.1, 0.3, 1.0, 2.0, 3.0, 5.0, 10.0]:
        row = []
        for b in [0.1, 2.3, 10.0]:
            f = lambda x, a=alpha, m=m: (x+a)**m
            row.append(crit_f(f, b, 512, th).max())
        print("  alpha=%.2f m=%5.2f :"%(alpha,m), " ".join("%+.3e"%x for x in row))
        guard()

print("\n=== 2. G = e^{ku} (u+alpha)^m   [exponential x power] ===")
for (k, alpha, m) in [(1.0,1.5,1.0),(1.0,1.5,2.0),(2.0,1.2,0.5),(-1.5,2.0,3.0),(3.0,1.1,1.0)]:
    for b in [0.5, 2.3, 10.0]:
        f = lambda x, k=k, a=alpha, m=m: np.exp(k*x)*(x+a)**m
        v = crit_f(f, b, 512, th).max()
        print("  k=%+.1f alpha=%.2f m=%.1f beta=%5.2f : %+ .4e"%(k,alpha,m,b,v))
    guard()

print("\n=== 3. asymmetric beta-family (1+u)^a (1-u)^b ===")
for (a,b) in [(0.05,0.05),(0.5,0.5),(3,0.05),(0.05,3),(2,5),(10,0.2)]:
    row=[]
    for bb in [0.1,2.3,10.0]:
        f = lambda x,a=a,b=b: (1+x)**a*(1-x)**b
        row.append(crit_f(f,bb,512,th).max())
    print("  a=%5.2f b=%5.2f :"%(a,b), " ".join("%+.3e"%x for x in row))
    guard()

print("\n=== 4. ray monotonicity, normalised (V-Vmin)/range, s in [0.01,200] ===")
def rayN(name, V, beta, N=1024, us=(-0.8,-0.2,0.3,0.85)):
    xg = np.linspace(-1,1,4001)
    Vv = V(xg); rng_ = Vv.max()-Vv.min()
    if rng_<=0: print("  const V"); return
    W = lambda x: (V(x)-Vv.min())/rng_
    svals = np.logspace(-2, np.log10(200), 18)
    out=[]
    for s in svals:
        f = lambda x, s=s: np.exp(-s*W(x))
        out.append(crit_f(f,beta,N,np.arccos(np.array(us))))
        guard()
    out=np.array(out)
    d=np.diff(out,axis=0)
    print("  %-22s beta=%5.2f nincrease=%s maxdiff=%s"%(name,beta,(d>5e-10).sum(axis=0),np.round(d.max(axis=0),9)))
    for i,uu in enumerate(us):
        print("     u=%+.2f :"%uu," ".join("%+.2e"%x for x in out[:,i]))
for beta in [0.5,2.3,10.0]:
    rayN("V=u^2", lambda x:x*x, beta)
    rayN("V=|u-0.3|", lambda x:np.abs(x-0.3), beta, N=1024)
    rayN("V=e^u", lambda x:np.exp(x), beta)
    rayN("V=u^4+hinge", lambda x:x**4+np.maximum(x-0.4,0), beta)

print("\n=== 5. adversarial hill-climb for a K violation ===")
def randV(rng, nk=6):
    kn = np.sort(rng.uniform(-0.95,0.95,nk))
    sl = np.sort(rng.normal(0,1.2,nk+1))
    xs = np.r_[-1.0,kn,1.0]; vs=[0.0]
    for i in range(nk+1): vs.append(vs[-1]+sl[i]*(xs[i+1]-xs[i]))
    vs=np.array(vs)
    return lambda x, xs=xs, vs=vs: np.interp(x,xs,vs), (kn,sl)
def score(V, beta, N=1024):
    xg=np.linspace(-1,1,2001); vv=V(xg)
    return crit_f(lambda x: np.exp(-(V(x)-vv.min())), beta, N, th).max()
best=(-1e9,None)
for tr in range(80):
    V,par = randV(rng)
    b = [0.5,2.3,10.0][tr%3]
    s = score(V,b)
    if s>best[0]: best=(s,(tr,b,par))
    guard()
print("  random PWL(6): best max(logH)'' = %+ .4e  at trial/beta=%s"%(best[0],best[1][:2]))
# local refinement on one good candidate
V,par = randV(rng)
b=2.3
cur = score(V,b); kn,sl = par
for it in range(120):
    kn2 = kn + rng.normal(0,0.08,len(kn))
    kn2 = np.clip(np.sort(kn2),-0.98,0.98)
    sl2 = sl + rng.normal(0,0.08,len(sl))
    xs = np.r_[-1.0,kn2,1.0]; vs=[0.0]
    for i in range(len(sl2)): vs.append(vs[-1]+sl2[i]*(xs[i+1]-xs[i]))
    vs=np.array(vs)
    V2 = lambda x, xs=xs, vs=vs: np.interp(x,xs,vs)
    sc = score(V2,b)
    if sc>cur: cur=sc; kn,sl=kn2,sl2
    if it%20==0: print("   it=%d cur=%+ .4e"%(it,cur))
    guard()
print("  refined best at beta=2.3: %+ .4e"%cur)

print("\nDONE %.1f s"%(time.time()-t0))
