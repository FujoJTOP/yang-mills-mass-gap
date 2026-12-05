import time
t0 = time.time()
def guard():
    if time.time()-t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time()-t0)); raise SystemExit(3)
print("EST PEAK: 0.30 GB")
import numpy as np
from scipy.special import ive
from scipy.fft import dct
import numpy.polynomial.chebyshev as CH
rng = np.random.default_rng(20261130)

def rseq(beta, N):
    i0 = ive(0, beta)
    return np.array([ive(n, beta)/i0 for n in range(N+1)])

def coeffs(f, N):
    x = np.cos(np.pi*np.arange(N+1)/N)
    a = dct(f(x), type=1)/N
    a[0] *= 0.5; a[N] *= 0.5
    return a

def Apply(cG, beta, u):
    N = len(cG)-1
    cH = cG*rseq(beta, N)
    return CH.chebval(u, cH)

def d2_apply(cG, beta, u):
    N = len(cG)-1
    cH = cG*rseq(beta, N)
    c1 = CH.chebder(cH); c2 = CH.chebder(c1)
    return CH.chebval(u, c2)

def crit_f(f, beta, N, th):
    cG = coeffs(f, N)
    cH = cG*rseq(beta, N)
    u = np.cos(th)
    H = CH.chebval(u, cH)
    c1 = CH.chebder(cH); c2 = CH.chebder(c1)
    H1 = CH.chebval(u, c1); H2 = CH.chebval(u, c2)
    return (H2*H - H1*H1)/(H*H), H

th = np.concatenate([np.linspace(2e-4, 2e-3, 20), np.linspace(2e-3, np.pi-2e-3, 4000), np.linspace(np.pi-2e-3, np.pi-2e-4, 20)])

print("=== A. convexity preservation:  (T_b V)'' >= 0  for V convex? ===")
def convex_test(name, V, N=512, betas=(0.5,2.3,10.0)):
    for b in betas:
        cV = coeffs(V, N)
        v = d2_apply(cV, b, np.cos(th))
        print("  %-26s beta=%5.2f  min_u (T_bV)''=%+ .4e   (>=0 ?)" % (name, b, v.min()))
convex_test("V=u^2", lambda x: x*x)
convex_test("V=|u-0.3|", lambda x: np.abs(x-0.3))
convex_test("V=(w-0.2)_+", lambda x: np.maximum(x-0.2,0.0))
convex_test("V=(w+0.5)_+", lambda x: np.maximum(x+0.5,0.0))
convex_test("V=e^u", lambda x: np.exp(x))
convex_test("V=u^4", lambda x: x**4)
convex_test("V=random convex PWL", lambda x: np.maximum(0.4*x,0)+np.maximum(-0.7*x-0.2,0)+np.maximum(1.3*x-0.6,0)+0.3*x*x)

print("\n=== B. ray monotonicity at FIXED u (normalised G=e^{-s(V-Vmax)}) ===")
def ray_fixed(name, V, beta, us, N=1024):
    Vmax = max(V(np.linspace(-1,1,2001)))
    svals = np.concatenate([np.logspace(-4,3,22)])
    out = []
    for s in svals:
        f = lambda x, s=s: np.exp(-s*(V(x)-Vmax))
        c = crit_f(f, beta, N, np.arccos(np.clip(us,-1,1)))[0]
        out.append(c); guard()
    out = np.array(out)
    d = np.diff(out, axis=0)
    print("  %-24s beta=%5.2f  nincrease=%s  maxdiff=%s" % (name, beta, (d>2e-10).sum(axis=0), np.round(d.max(axis=0),8)))
    for i,uu in enumerate(us):
        print("      u=%+.2f vals:"%uu, " ".join("%+.2e"%x for x in out[:,i]))

for beta in [0.5, 2.3, 10.0]:
    ray_fixed("V=u^2", lambda x: x*x, beta, [-0.8,-0.3,0.0,0.4,0.9])
for beta in [2.3]:
    ray_fixed("V=|u-0.3|", lambda x: np.abs(x-0.3), beta, [-0.8,-0.3,0.0,0.4,0.9])
    ray_fixed("V=e^u", lambda x: np.exp(x), beta, [-0.8,-0.3,0.0,0.4,0.9])
    ray_fixed("V=hinge mix", lambda x: np.maximum(x-0.2,0)+0.5*np.maximum(0.5-x,0)+x*x, beta, [-0.8,-0.3,0.0,0.4,0.9])

print("\n=== C. plateau / indicator-limit stress:  G=e^{-M dist(u,[a,b])} ===")
for (aa,bb) in [(0.2,0.6),(-0.7,0.1),(-0.3,0.3)]:
    for M in [1.0,3.0,10.0,30.0,100.0]:
        row=[]
        for b in [0.5,2.3,10.0]:
            v,_ = crit_f(lambda x, M=M, aa=aa, bb=bb: np.exp(-M*np.maximum(np.maximum(aa-x, x-bb), 0.0)), b, 1024, th)
            row.append(v.max())
        print("  [a,b]=[%+.1f,%+.1f] M=%6.1f :"% (aa,bb,M), " ".join("%+.3e"%x for x in row))
        guard()

print("\n=== D. random convex PWL potentials, wide search for K violation ===")
def rand_convex_pwl(rng, nk=5):
    knots = np.sort(rng.uniform(-1,1,nk))
    slopes = np.sort(rng.normal(0,2,nk+1))
    slopes = np.cumsum(np.abs(np.diff(np.r_[-5,slopes])))*np.sign(rng.normal(size=nk+1)+1e-9)
    slopes = np.sort(rng.normal(0,1.5,nk+1))       # increasing
    vals = [0.0]
    allx = np.r_[-1.0, knots, 1.0]
    for i in range(nk+1):
        vals.append(vals[-1]+slopes[i]*(allx[i+1]-allx[i]))
    vals = np.array(vals)
    def V(x, allx=allx, vals=vals):
        return np.interp(x, allx, vals)
    return V

worst = -1e18; cnt=0
for trial in range(120):
    V = rand_convex_pwl(rng, nk=rng.integers(2,7))
    Vmax = max(V(np.linspace(-1,1,501)))
    for b in [0.5, 2.3, 10.0]:
        f = lambda x, V=V, Vmax=Vmax: np.exp(-(V(x)-Vmax))
        v,_ = crit_f(f, b, 1024, th)
        m = v.max(); cnt+=1
        if m > worst: worst = m; wrec=(trial,b)
    guard()
print("  %d evals, worst max(logH)'' = %+ .4e  at %s" % (cnt, worst, wrec))

print("\n=== E. required table: random cubic/quartic polys, signed Chebyshev coeffs, G>0 ===")
def rand_poly(rng, deg):
    c = np.zeros(deg+1)
    c[0] = rng.uniform(0.6,1.6)
    for k in range(1,deg+1):
        c[k] = rng.uniform(-1,1)*rng.choice([0.15,0.3,0.5,0.8])*c[0]
    return c
def logconc_defect(c, xx):
    G = CH.chebval(xx, c)
    G1 = CH.chebval(xx, CH.chebder(c))
    G2 = CH.chebval(xx, CH.chebder(CH.chebder(c)))
    return ((G2*G - G1*G1)/(G*G)).max()
BETAS=[0.1,1.0,2.3,10.0,50.0]
xx = np.cos(np.linspace(1e-4, np.pi-1e-4, 4001))
th_s = np.arccos(xx)
for deg in [3,4]:
    sampleLC = []; sampleAll = []
    tries = 0
    while (len(sampleLC) < 320 or len(sampleAll) < 320) and tries < 300000:
        tries += 1
        c = rand_poly(rng, deg)
        G = CH.chebval(xx, c)
        if G.min() <= 1e-3: continue
        if len(sampleAll) < 320: sampleAll.append(c)
        if logconc_defect(c, xx) <= 1e-9 and len(sampleLC) < 320: sampleLC.append(c)
    print("  degree %d: %d log-concave + %d arbitrary log-pos samples (tries=%d)" % (deg, len(sampleLC), len(sampleAll), tries))
    for tag, S in [("[log-concave]", sampleLC), ("[all G>0]  ", sampleAll)]:
        M = np.zeros((len(S), len(BETAS)))
        for i, c in enumerate(S):
            for j, b in enumerate(BETAS):
                v, _ = crit_f(lambda x, c=c: CH.chebval(x, c), b, 8, th_s)
                M[i,j] = v.max()
            guard()
        print("   ", tag, "per-beta  min / median / max of max_u(logH)'' :")
        for j, b in enumerate(BETAS):
            q = np.quantile(M[:,j], [0,0.5,1])
            print("      beta=%5.1f  min=%+ .4e  med=%+ .4e  max=%+ .4e   #viol=%d/%d" % (b, q[0], q[1], q[2], (M[:,j]>0).sum(), len(S)))

print("\n=== F. worst shape at matched log-range: affine vs exp vs concave-power ===")
def logrange(f, xx):
    y = np.log(f(xx)); return y.max()-y.min()
for b in [0.1, 2.3, 10.0]:
    print("  beta=%5.2f :  (matched log-range 2.0)" % b)
    # log-linear G=e^{k u}, k=1  -> log-range 2
    for name, f, prm in [
        ("e^{1.0 u}", lambda x: np.exp(1.0*x), None),
        ("1+a u  (a=tanh(0.5))", lambda x: 1+np.tanh(0.5)*x, None),
        ("(1+a u)^2", lambda x: (1+np.tanh(0.25)*x)**2, None),
        ("(1+a u)^4", lambda x: (1+np.tanh(0.125)*x)**4, None),
        ("(1-u^2)^m e^{cu}", lambda x: (1-x*x)**0.35*np.exp(0.7*x), None),
    ]:
        v,_ = crit_f(f, b, 512, th)
        print("      %-26s logrange=%.3f  max=%+ .4e" % (name, logrange(f,xx), v.max()))
    guard()

print("\nDONE %.1f s" % (time.time()-t0))
