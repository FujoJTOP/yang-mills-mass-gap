# -*- coding: utf-8 -*-
# C2ATTACK-19 part A:
#   [1] sharp pointwise geometric envelope of the block-face action given product angle theta
#   [2] exact M6 (plaquette-independent) profile A_m(theta) via character expansion
#   [3] independent m=2 quadrature check of [2]
# AGENTS.md 7: EST PEAK printed; time guard; no big arrays.
import numpy as np, time
from scipy.special import ive
from scipy.optimize import minimize, least_squares

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD abort %.0fs" % (time.time() - t0)); raise SystemExit(3)

print("EST PEAK: %.5f GB" % (20001*8*8/1e9))
rng = np.random.default_rng(20261130)

# ---------------- SU(2) quaternions: U = q0 + i q.vec.sigma, tr U = 2 q0, class angle = arccos(q0)
def qmul(a, b):
    a0, av = a[0], a[1:]; b0, bv = b[0], b[1:]
    return np.concatenate(([a0*b0 - av @ bv], a0*bv + b0*av + np.cross(av, bv)))
def qinv(a): return np.array([a[0], -a[1], -a[2], -a[3]])
def qfrom(x):
    r = np.linalg.norm(x)
    if r < 1e-15: return np.array([1.0, 0, 0, 0])
    return np.concatenate(([np.cos(r)], np.sin(r)*x/r))
def qlog(a):
    q0 = np.clip(a[0], -1.0, 1.0); th = np.arccos(q0); s = np.sin(th)
    if s < 1e-14: return np.zeros(3)
    return (th/s)*a[1:]
def qtr(a): return 2.0*a[0]
def angle(a): return np.arccos(np.clip(a[0], -1.0, 1.0))
def haar():
    v = rng.normal(size=4); return v/np.linalg.norm(v)
def qpow(a, r):
    # principal power: class angle multiplied by r, same axis
    th = angle(a); ax = a[1:]/max(np.sin(th), 1e-15)
    return qfrom(th*r*ax)

# ---------------- block face: b x b plaquettes, four edge products V[0..3] fixed, V_P = V0 V1 V2^-1 V3^-1
def face_build(params, V, b):
    k = 0
    u = [[None]*(b+1) for _ in range(b)]
    vv = [[None]*b for _ in range(b+1)]
    def get():
        nonlocal k
        q = qfrom(params[3*k:3*k+3]); k += 1; return q
    for i in range(b-1): u[i][0] = get()
    for i in range(b-1): u[i][b] = get()
    for j in range(b-1): vv[0][j] = get()
    for j in range(b-1): vv[b][j] = get()
    for j in range(1, b):
        for i in range(b): u[i][j] = get()
    for j in range(b):
        for i in range(1, b): vv[i][j] = get()
    w = np.array([1.0, 0, 0, 0])
    for i in range(b-1): w = qmul(w, u[i][0])
    u[b-1][0] = qmul(qinv(w), V[0])
    w = np.array([1.0, 0, 0, 0])
    for i in range(b-1): w = qmul(w, u[i][b])
    u[b-1][b] = qmul(qinv(w), V[2])
    w = np.array([1.0, 0, 0, 0])
    for j in range(b-1): w = qmul(w, vv[0][j])
    vv[0][b-1] = qmul(qinv(w), V[3])
    w = np.array([1.0, 0, 0, 0])
    for j in range(b-1): w = qmul(w, vv[b][j])
    vv[b][b-1] = qmul(qinv(w), V[1])
    Ps = []
    for i in range(b):
        for j in range(b):
            Ps.append(qmul(qmul(u[i][j], vv[i+1][j]), qmul(qinv(u[i][j+1]), qinv(vv[i][j]))))
    return Ps

def face_action(params, V, b):
    return sum(1.0 - 0.5*qtr(P) for P in face_build(params, V, b))

def nfree_face(b):
    return 3*(4*(b-1) + 2*b*(b-1))

def make_V(theta):
    # V_P = V0 V1 V2^-1 V3^-1 = qfrom([0,0,2*theta]) (class angle theta); V0,V1,V2 random Haar, V3 solved
    VP = qfrom(np.array([0.0, 0.0, theta]))
    V0, V1, V2 = haar(), haar(), haar()
    # VP = V0 V1 V2^-1 V3^-1  =>  V3 = VP^-1 V0 V1 V2^-1
    V3 = qmul(qmul(qmul(qinv(VP), V0), V1), qinv(V2))
    return [V0, V1, V2, V3], VP

def Vp_of(V):
    return qmul(qmul(V[0], V[1]), qmul(qinv(V[2]), qinv(V[3])))

def phi_b(theta, b):
    return b*b*(1.0 - np.cos(theta/(b*b)))

print("\n=== [1] sharp pointwise envelope: max of face action over the fiber (b=2) ===")
print("theta |  phi_b (min) | max_found | 4(1+cos(th/4)) | gap(max-envelope) | nstart")
b = 2
for theta in (np.pi/2, 2.0, 2.5, 3.0, np.pi):
    V, VP = make_V(theta)
    assert abs(angle(VP) - theta) < 1e-12, (angle(VP), theta)
    npar = nfree_face(b)
    best = -1e9; bestx = None
    # structured start: all plaquettes = -VP^{1/4} (predicted extremal config)
    W = -1.0*qpow(VP, 0.25)
    def resid(x):
        Ps = face_build(x, V, b); out = []
        for P in Ps:
            out.extend(qlog(qmul(qinv(W), P)))
        return np.array(out)
    x0 = rng.normal(scale=0.3, size=npar)
    ls = least_squares(resid, x0, xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=3000)
    cand = [ls.x]
    for rep in range(12):
        cand.append(rng.normal(scale=1.0, size=npar))
    for x in cand:
        res = minimize(lambda z: -face_action(z, V, b), x, method='L-BFGS-B',
                       options={'maxiter': 3000, 'ftol': 1e-15, 'gtol': 1e-12})
        if -res.fun > best:
            best = -res.fun; bestx = res.x
        guard()
    env = b*b*(1.0 + np.cos(theta/(b*b)))
    print("%5.3f | %11.7f | %9.7f | %14.7f | %+16.2e | %d"
          % (theta, phi_b(theta, b), best, env, best - env, len(cand)))

print("\n=== [2] M6 (plaquette-independent) exact profile, character expansion ===")
def chi_arr(theta, K):
    chi = np.zeros(K+2)
    c = np.cos(theta)
    chi[0] = 0.0
    if K >= 1: chi[1] = 1.0
    if K >= 2: chi[2] = 2.0*c
    for n in range(3, K+1):
        chi[n] = 2.0*c*chi[n-1] - chi[n-2]
    return chi

def m6_profile_m(beta, m, theta, K=160):
    n = np.arange(1, K+1, dtype=float)
    rho = np.zeros(K+3)
    rho[1:K+1] = n*ive(n, beta)/ive(1.0, beta)
    chi = chi_arr(theta, K+1)
    dimfac = n**(1.0-m)
    den = np.sum(rho[1:K+1]**m * dimfac * chi[1:K+1])
    fh = 0.5*(rho[0:K] + rho[2:K+2])
    num = np.sum(fh * rho[1:K+1]**(m-1) * dimfac * chi[1:K+1])
    return m*(1.0 - num/den)

def m6_profile(beta, b, theta, K=160):
    return m6_profile_m(beta, b*b, theta, K)

print("self-check m=1 (must be 1-cos th): max|err| over grid =",
      max(abs(m6_profile_m(1.0, 1, t) - (1-np.cos(t))) for t in np.linspace(0.05, 3.1, 50)))

# independent m=2 quadrature
def m6_m2_quad(beta, theta, NA=300, NP=300):
    xa, wa = np.polynomial.legendre.leggauss(NA)
    xp, wp = np.polynomial.legendre.leggauss(NP)
    a = 0.5*np.pi*(xa+1); wa2 = 0.5*np.pi*wa
    p = 0.5*np.pi*(xp+1); wp2 = 0.5*np.pi*wp
    A = 0.5*np.pi
    aa = a[:, None]; pp = p[None, :]
    q2 = np.cos(aa)*np.cos(theta) + np.sin(aa)*np.sin(theta)*np.cos(pp)
    act = (1-np.cos(aa)) + (1-q2)
    w = np.outer(wa2, wp2)*(np.sin(aa)**2)*np.sin(pp)
    Z = np.sum(w*np.exp(-beta*act)); N = np.sum(w*act*np.exp(-beta*act))
    return N/Z

print("\n m=2 check (quadrature vs formula):")
for beta in (0.5, 2.0, 5.0):
    for theta in (0.3, 1.5, 2.8):
        qd = m6_m2_quad(beta, theta)
        fm = m6_profile_m(beta, 2, theta)
        print("  beta=%.2f th=%.2f  quadr=%.10f  formula=%.10f  diff=%+.1e"
              % (beta, theta, qd, fm, qd-fm))
    guard()

print("\n=== [3] b=2 M6 profile on theta in (pi/2, pi], max over the half ===")
print(" beta | A(pi/2+) | A(pi) | sup_{>pi/2} A | delta*=A-phi_b : min...max | M*=1.291343")
for beta in (0.1, 1.0, 2.3, 10.0):
    ths = np.linspace(np.pi/2 + 1e-9, np.pi, 601)
    Av = np.array([m6_profile(beta, 2, t) for t in ths])
    dv = Av - phi_b(ths, 2)
    print("%5.2f | %8.5f | %8.5f | %12.5f | %8.4f ... %8.4f | %s"
          % (beta, Av[0], Av[-1], Av.max(), dv.min(), dv.max(),
             "FAIL" if Av.max() > 1.291343 else "pass"))
    guard()

print("\n=== [4] reference numbers ===")
print("M* = (3pi/8)(1+4 I_b):")
for b in (2, 3, 4):
    th = np.linspace(0, np.pi, 200001)
    mu = (2/np.pi)*np.sin(th)**2
    I = np.trapezoid(np.where(th <= np.pi/2, phi_b(th, b), 0.0)*np.cos(th)*mu, th) if hasattr(np, "trapezoid") else np.trapz(np.where(th <= np.pi/2, phi_b(th, b), 0.0)*np.cos(th)*mu, th)
    print("  b=%d  I=%.10f  M*=%.6f  phi_b(pi)=%.6f" % (b, I, (3*np.pi/8)*(1+4*I), phi_b(np.pi, b)))
print("\nDONE %.1fs" % (time.time()-t0))
