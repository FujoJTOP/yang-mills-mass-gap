# c2attack16_sign.py -- (G): sign of dI/dbeta and counterexample sweep
# Models: (A) 2D Wilson-closed (Migdal) ; (B) M6 plaquette-factorized (C2ATTACK-13 conventions)
# AGENTS.md 7.1: EST PEAK printed.  Memory: GL nodes only.
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq, minimize_scalar

THREE_PI_8 = 3.0*np.pi/8.0

# ---------------- quadrature ----------------
NQ = 400
_x, _w = np.polynomial.legendre.leggauss(NQ)
th = 0.5*np.pi*(_x+1.0)          # nodes in (0,pi)
wt = 0.5*np.pi*_w
sinth = np.sin(th); costh = np.cos(th)
dU = (2.0/np.pi)*sinth**2        # Haar density in theta
chi_half = 2.0*costh

nmax = 140
nvec = np.arange(1, nmax+2, dtype=float)          # n = 1..nmax+1
P = np.sin(np.outer(nvec, th))/sinth              # chi_n(theta)

print("EST PEAK: %.4f GB" % (P.nbytes/1e9))

def pi_single(f):
    return -2.0*np.sum(f*chi_half*dU*wt)

print("=== 1. normalization ===")
print("int_0^pi sin^4 = %.15f   3pi/8 = %.15f" % (np.sum(sinth**4*wt), THREE_PI_8))
print("pi(1-cos) = %.15f (1)" % pi_single(1-costh))
print("pi((1-cos)^2) = %.15f (2)" % pi_single((1-costh)**2))
print("pi(theta^2/2) = %.15f (16/9=%.15f)" % (pi_single(th**2/2), 16/9))
for name, F, dF in [("1-cos", 1-costh, sinth),
                    ("(1-cos)^2", (1-costh)**2, 2*(1-costh)*sinth),
                    ("th^2/2", th**2/2, th)]:
    lhs = pi_single(F)
    rhs = (8.0/(3*np.pi))*np.sum(dF*sinth**3*wt)
    print("lemma %-9s : pi=%12.9f   (8/3pi)int=%12.9f   diff=%.2e" % (name, lhs, rhs, lhs-rhs))
print("b=1 : I=int sin^4=%.15f ; (8/3pi)I=%.15f (must be 1)" % (np.sum(sinth**4*wt), (8/(3*np.pi))*np.sum(sinth**4*wt)))

# ---------------- (A) 2D Wilson-closed (Migdal) ----------------
print("\n=== 2. 2D Wilson-closed (Migdal): f'=dbeta'/dbeta, c(x)=I2/I1 ===")
def c1h(x):
    return ive(2.0, x)/ive(1.0, x)
def c1h_d(x):
    c = c1h(x)
    return 1.0 - c*c - 3.0*c/x
def c1h_dd(x):
    c = c1h(x); cp = c1h_d(x)
    return -2.0*c*cp - 3.0*cp/x + 3.0*c/x**2
for x in (0.3, 1.0, 2.0, 5.0, 20.0):
    h = 1e-6*x
    fd = (c1h(x+h)-c1h(x-h))/(2*h)
    print("  c'(%.2f): formula=%.12f  fd=%.12f  diff=%.1e" % (x, c1h_d(x), fd, c1h_d(x)-fd))

def beta_prime(beta, b):
    lt = b*b*np.log(c1h(beta))
    g = lambda u: np.log(c1h(np.exp(u))) - lt
    u = brentq(g, -250.0, 5.0, xtol=1e-14, rtol=1e-15, maxiter=300)
    return np.exp(u)

def fp1(beta, b):
    c = c1h(beta); cp = c1h_d(beta)
    bp = beta_prime(beta, b)
    return b*b*c**(b*b-1)*cp/c1h_d(bp)
def fpp1(beta, b):
    c = c1h(beta); cp = c1h_d(beta); cpp = c1h_dd(beta)
    bp = beta_prime(beta, b)
    fpp = fp1(beta, b)
    A = b*b*c**(b*b-2)*((b*b-1)*cp*cp + c*cpp)
    return (A - fpp*fpp*c1h_dd(bp))/c1h_d(bp)

print("  check b=1 -> f'=1 :", [round(fp1(x,1),12) for x in (0.2,1.0,5.0)])
print("  table b=2: beta, f=beta', f', I=(3pi/8)f', f''")
for beta in (0.1, 1.0, 2.0, 3.0, 4.15, 5.0, 8.0, 20.0):
    print("   b=2 beta=%7.3f f=%12.8f f'=%12.9f I=%12.9f f''=%+.6e" % (beta, beta_prime(beta,2), fp1(beta,2), THREE_PI_8*fp1(beta,2), fpp1(beta,2)))
print("  maxima of f' (analytic) by golden section on [0.05,40]:")
res2d = {}
for b in (2,3,4):
    r = minimize_scalar(lambda x: -fp1(x,b), bounds=(0.05,40.0), method='bounded', options={'xatol':1e-12})
    bstar = r.x; mx = fp1(bstar,b)
    res2d[b] = (bstar, mx)
    print("   b=%d  MAX f'=%.12f at beta=%.10f ; I_max=%.12f ; f''=%.2e ; limit f'=%.10f" % (b, mx, bstar, THREE_PI_8*mx, fpp1(bstar,b), 1.0/b**2))
    for d in (-1e-2, -1e-4, 1e-4, 1e-2):
        print("      beta=bstar%+.0e : f''=%+.6e" % (d, fpp1(bstar+d,b)))

# ---------------- (B) M6 plaquette-factorized ----------------
print("\n=== 3. M6 (plaquette-factorized): w_b=nu^{*b^2}, f=(8/pi)int ln w_b cos sin^2 ===")
def coefs(beta, b):
    ivn = ive(nvec, beta)
    divn = 0.5*(ive(nvec-1, beta)+ive(nvec+1, beta)) - ivn   # d/dbeta ive(n,beta)
    rho = nvec*ivn/ive(1.0, beta)
    drho = nvec*(divn*ive(1.0, beta) - ivn*divn[0])/ive(1.0, beta)**2
    c = rho**(b*b)*nvec**(1.0-b*b)
    dc = (b*b)*rho**(b*b-1.0)*drho*nvec**(1.0-b*b)
    return c, dc
def fM6(beta, b):
    c, _ = coefs(beta, b)
    w = c @ P
    w = np.maximum(w, 1e-300)
    return (8.0/np.pi)*np.sum(np.log(w)*costh*sinth**2*wt)
def fpM6(beta, b):
    c, dc = coefs(beta, b)
    w = c @ P
    dw = dc @ P
    m = w > 0
    val = np.where(m, dw/np.where(m, w, 1.0), 0.0)
    return (8.0/np.pi)*np.sum(val*costh*sinth**2*wt)

print("  b=1 check f=beta :")
for beta in (0.5, 1.0, 2.0):
    print("   beta=%.2f f=%.12f  f'=%.12f" % (beta, fM6(beta,1), fpM6(beta,1)))
print("  b=2 f' at beta=1,2,3,4 (C2ATTACK-13 row: 0.049164,0.213004,0.339142,0.394404):")
for beta in (1.0,2.0,3.0,4.0):
    print("   beta=%.1f f=%.12f f'=%.12f  (fd=%.12f)" % (beta, fM6(beta,2), fpM6(beta,2), (fM6(beta+1e-4*beta,2)-fM6(beta-1e-4*beta,2))/(2e-4*beta)))
print("  small beta: f*(4^{b^2-1})/beta^{b^2} (1 expected):")
for b in (2,3,4):
    beta = 0.05
    print("   b=%d  ratio=%.10f" % (b, fM6(beta,b)*4.0**(b*b-1)/beta**(b*b)))
print("  sweep b=2,3,4 up to beta=8 (double): beta, f', I=(3pi/8)f', f''(fd)")
m6d = {}
for b in (2,3,4):
    print("   --- b=%d ---" % b)
    for beta in (1.0,2.0,3.0,4.0,5.0,6.0,8.0):
        h = 1e-4*beta
        fpp = (fpM6(beta+h,b)-fpM6(beta-h,b))/(2*h)
        print("    beta=%.2f f'=%.12f I=%.12f f''=%+.6e" % (beta, fpM6(beta,b), THREE_PI_8*fpM6(beta,b), fpp))
    xs = np.exp(np.linspace(np.log(0.02), np.log(8.0), 120))
    ys = np.array([fpM6(x,b) for x in xs])
    dif = np.diff(ys)
    i = int(np.argmax(ys))
    print("    grid max f'=%.12f at beta=%.5f ; min diff=%.2e" % (ys[i], xs[i], dif.min()))
    m6d[b] = (ys[i], xs[i])

# ---------------- (C) sign scan ----------------
print("\n=== 4. dI/dbeta sign scan ===")
print("  (A) 2D model: sign of f'' on log grid 0.05..40")
for b in (2,3,4):
    xs = np.exp(np.linspace(np.log(0.05), np.log(40.0), 400))
    ss = np.array([fpp1(x,b) for x in xs])
    s = np.sign(ss)
    ch = np.where(np.diff(s) != 0)[0]
    print("   b=%d : %d sign change(s)" % (b, len(ch)))
    for j in ch:
        root = brentq(lambda x: fpp1(x,b), xs[j], xs[j+1], xtol=1e-14, rtol=1e-15)
        print("      f''=0 at beta=%.12f ; f'=%.12f ; I=%.12f ; sign - -> + ? %s -> %s" %
              (root, fp1(root,b), THREE_PI_8*fp1(root,b), s[j], s[j+1]))
print("  (B) M6 model: min/max of f''(fd) on 0.05..8")
for b in (2,3,4):
    xs = np.exp(np.linspace(np.log(0.05), np.log(8.0), 60))
    vs = []
    for x in xs:
        h = 1e-4*x
        vs.append((fpM6(x+h,b)-fpM6(x-h,b))/(2*h))
    vs = np.array(vs)
    print("   b=%d : min f''=%.3e at beta=%.4f ; max f''=%.3e at beta=%.4f ; #neg=%d" %
          (b, vs.min(), xs[int(np.argmin(vs))], vs.max(), xs[int(np.argmax(vs))], int((vs < 0).sum())))

print("\nDONE")
