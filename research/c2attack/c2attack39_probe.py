import time
t0 = time.time()
def guard():
    if time.time()-t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time()-t0)); raise SystemExit(3)
print("EST PEAK: 0.35 GB")
import numpy as np
from scipy.special import ive
from scipy.fft import dct
import numpy.polynomial.chebyshev as CH

def rseq(beta, N):
    i0 = ive(0, beta)
    out = np.empty(N+1)
    for n in range(N+1):
        out[n] = ive(n, beta)/i0
    return out

def coeffs_from_func(f, N):
    j = np.arange(N+1)
    x = np.cos(np.pi*j/N)
    a = dct(f(x), type=1)/N
    a[0] *= 0.5          # CGL interpolation: c_0,c_N halved
    a[N] *= 0.5
    return a

def crit(cG, beta, th):
    N = len(cG)-1
    r = rseq(beta, N)
    cH = cG*r
    u = np.cos(th)
    H = CH.chebval(u, cH)
    c1 = CH.chebder(cH); c2 = CH.chebder(c1)
    H1 = CH.chebval(u, c1); H2 = CH.chebval(u, c2)
    val = (H2*H - H1*H1)/(H*H)
    return val, H

def crit_f(f, beta, N, th):
    return crit(coeffs_from_func(f, N), beta, th)

th_fine = np.concatenate([np.linspace(1e-6,1e-3,30), np.linspace(1e-3, np.pi-1e-3, 3000), np.linspace(np.pi-1e-3, np.pi-1e-6, 30)])
BETAS = [0.1, 1.0, 2.3, 10.0, 50.0]

def report(name, f, N=64, betas=BETAS):
    row = []
    for b in betas:
        v, H = crit_f(f, b, N, th_fine)
        row.append(v.max())
    print("%-42s" % name + " ".join("%+ .4e" % x for x in row))
    return row

print("\n=== Part 1 sanity: known [T] margin table from C2ATTACK-34 ===")
print("expected (1+0.5u)^2: -1.320e-03 -6.571e-02 -1.384e-01 -2.012e-01 -2.178e-01")
report("G=(1+0.5u)^2", lambda x: (1+0.5*x)**2, N=8)

print("\n=== Part 2: log-CONVEX G (should VIOLATE, positive) ===")
report("G=1+u^2 (log-convex)", lambda x: 1+x*x, N=8)
report("G=s+q u^2, s=1,q=1.2 (log-convex)", lambda x: 1+1.2*x*x, N=8)

print("\n=== Part 3: log-concave non-polynomial families ===")
for m in [0.05, 0.2, 0.5, 1.0, 2.0, 3.0]:
    report("G=(1-u^2)^%.2f" % m, lambda x, m=m: (1-x*x)**m, N=256)
for m in [0.1, 0.5, 2.0]:
    report("G=(1-u^2)^%.2f * e^{0.8u}" % m, lambda x, m=m: (1-x*x)**m*np.exp(0.8*x), N=256)
for p in [1.0, 1.2, 2.0, 4.0]:
    report("G=e^{-|u|^%.1f}" % p, lambda x, p=p: np.exp(-np.abs(x)**p), N=512)
report("G=e^{-3|u+0.3|}", lambda x: np.exp(-3*np.abs(x+0.3)), N=512)
report("G=e^{-6(u-0.2)^2}", lambda x: np.exp(-6*(x-0.2)**2), N=256)
report("G=e^{-0.3(u-0.7)^4}", lambda x: np.exp(-0.3*(x-0.7)**4), N=256)

print("\n=== Part 4: RAY MONOTONICITY  s -> max_u (log T_b e^{-sV})''  (nonincreasing?) ===")
svals = np.concatenate([np.logspace(-4, 3, 15)])
def ray(name, V, beta, N=1024):
    vals = []
    for s in svals:
        f = lambda x, s=s: np.exp(-s*V(x))
        v, H = crit_f(f, beta, N, th_fine)
        vals.append(v.max())
        guard()
    vals = np.array(vals)
    d = np.diff(vals)
    print("%-34s beta=%5.2f  first=%+ .3e last=%+ .3e  maxdiff=%+ .3e  nincrease=%d" % (name, beta, vals[0], vals[-1], d.max(), (d > 1e-12).sum()))
    print("     vals:", " ".join("%+.2e" % v for v in vals))

for beta in [0.5, 2.3, 10.0]:
    ray("V=u^2", lambda x: x*x, beta)
for beta in [2.3]:
    ray("V=u^4", lambda x: x**4, beta)
    ray("V=|u|", lambda x: np.abs(x), beta)
    ray("V=|u-0.3|", lambda x: np.abs(x-0.3), beta)
    ray("V=0.5u^2+|u-0.4|", lambda x: 0.5*x*x+np.abs(x-0.4), beta)
    ray("V=e^{u} (convex)", lambda x: np.exp(x), beta)

print("\n=== Part 5: real-rooted polynomials, degree 2..10, adversarial ===")
rng = np.random.default_rng(12345)
def make_rr(deg, rng):
    roots = []
    for i in range(deg):
        sgn = 1 if rng.random() < 0.5 else -1
        rr = 1.0 + rng.exponential(1.0)
        roots.append(sgn*rr)
    p = np.poly(roots)   # leading coeff 1
    s = np.polyval(p, 0.0)
    if s == 0: s = 1.0
    # force G(0)>0
    if s < 0: p = -p
    # normalize to G(0)=1
    p = p/np.polyval(p, 0.0)
    return p

def polyfunc(p):
    return lambda x: np.polyval(p, x)

best = {}
for deg in range(2, 11):
    worst = -1e9; nviol = 0
    for trial in range(40):
        p = make_rr(deg, rng)
        ok = True
        xx = np.linspace(-1,1,4001)
        yy = np.polyval(p, xx)
        if yy.min() <= 1e-6: ok = False
        if not ok: continue
        f = polyfunc(p)
        for b in [0.5, 2.3, 10.0]:
            v, H = crit_f(f, b, 64, th_fine)
            m = v.max()
            if m > worst: worst = m; best[(deg,b)] = p.copy()
            if m > 0: nviol += 1
        guard()
    print("deg=%2d  worst max(logH)'' over 40 RR polys & 3 betas = %+ .4e   violations=%d" % (deg, worst, nviol))

print("\n=== Part 6: second-variation formula check ===")
# Phi_u(G) = (log T_bG)''(u);  claimed d2/deps2 Phi_u(G+eps H) = -d_u^2 [ (T_bH/T_bG)^2 ]
beta = 2.3; N = 12
cG = coeffs_from_func(lambda x: (1+0.4*x)**2, N)
cHh = coeffs_from_func(lambda x: np.exp(0.9*x), N)
r = rseq(beta, N)
def phi(eps, th):
    c = cG + eps*cHh
    return crit(c, beta, th)[0]
th_probe = np.array([0.4, 1.0, 2.0])
eps = 1e-3
num = (phi(eps, th_probe) - 2*phi(0, th_probe) + phi(-eps, th_probe))/eps**2
# analytic: -d_u^2[(T_bH/T_bG)^2]
u = np.cos(th_probe)
HG = CH.chebval(u, cG*r); HH = CH.chebval(u, cHh*r)
# build the function Q(u) = (HH/HG)^2 as a chebyshev series by evaluation and fit
uu = np.cos(np.pi*np.arange(129)/128)
QQ = (CH.chebval(uu, cHh*r)/CH.chebval(uu, cG*r))**2
cQ = dct(QQ, type=1)/128
cQ1 = CH.chebder(cQ); cQ2 = CH.chebder(cQ1)
ana = -CH.chebval(u, cQ2)
print("u:", u)
print("numeric d2Phi:", num)
print("analytic -d_u^2[(TbH/TbG)^2]:", ana)
print("ratio:", num/ana)

print("\n=== Part 7: direct-kernel cross-check of criterion ===")
def H_direct(Gfun, uu, beta, nq=300):
    xq, wq = np.polynomial.legendre.leggauss(nq)
    psi = (xq+1)*np.pi/2; w = wq*np.pi/2
    th = np.arccos(np.clip(uu,-1,1))
    integ = np.exp(beta*np.cos(th)*np.cos(psi))*np.cosh(beta*np.sin(th)*np.sin(psi))*Gfun(np.cos(psi))
    return np.sum(w*integ)/(np.pi*ive(0,beta)*np.exp(beta))
for (Gfun, name) in [(lambda x: (1+0.5*x)**2, "(1+0.5u)^2"), (lambda x: np.exp(-2*np.abs(x)), "e^{-2|u|}")]:
    for uu in [-0.6, 0.0, 0.7]:
        hs = []
        h = 1e-3
        for du in [-2*h,-h,0,h,2*h]:
            hs.append(H_direct(Gfun, uu+du, 2.3))
        sec = (-hs[0]+16*hs[1]-30*hs[2]+16*hs[3]-hs[4])/(12*h*h)
        val = sec/hs[2] - (hs[3]-hs[1])**2/(4*h*h*hs[2]**2)
        c, _ = crit_f(Gfun, 2.3, 512, np.array([np.arccos(uu)]))
        print("%-14s u=%+.2f direct=%+ .6e spectral=%+ .6e" % (name, uu, val, c[0]))

print("\n=== Part 8: K for rho=(r1,r2) picture: does worst-case stay near const? ===")
print("logH'' max vs amplitude for G=1+a(cos)-shapes")
for shape, f0 in [("1+a u", None), ("(1+a u)^2", None)]:
    pass
for a in [0.02, 0.1, 0.3, 0.6, 0.9, 0.99]:
    row = []
    for b in BETAS:
        v, H = crit_f(lambda x, a=a: 1+a*x, b, 8, th_fine); row.append(v.max())
    print("G=1+%.2f u :"%a, " ".join("%+.3e"%x for x in row))
for a in [0.02, 0.1, 0.3, 0.6, 0.9, 0.99]:
    row = []
    for b in BETAS:
        v, H = crit_f(lambda x, a=a: (1+a*x)**2, b, 8, th_fine); row.append(v.max())
    print("G=(1+%.2f u)^2:"%a, " ".join("%+.3e"%x for x in row))

print("\nDONE %.1f s" % (time.time()-t0))
