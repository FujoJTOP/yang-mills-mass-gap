# -*- coding: utf-8 -*-
# C2ATTACK-19 part B:
#   [1] M6: crossing betas for (a) delta<=0.671716 and (b) psi<=1.291343; max |dA/dtheta|
#   [2] b=2 face model (2D gauge patch, four edge products fixed): Metropolis profile on theta>pi/2
import numpy as np, time
from scipy.special import ive
from scipy.optimize import least_squares
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD abort %.0fs" % (time.time() - t0)); raise SystemExit(3)
print("EST PEAK: %.5f GB" % (4e6*8/1e9))
rng = np.random.default_rng(19)

# ---------- scalar quaternions ----------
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
def qpow(a, r):
    th = np.arccos(np.clip(a[0], -1, 1)); ax = a[1:]/max(np.sin(th), 1e-15)
    return qfrom(th*r*ax)
def angle(a): return np.arccos(np.clip(a[0], -1.0, 1.0))
def haar():
    v = rng.normal(size=4); return v/np.linalg.norm(v)
def phi_b(t, b): return b*b*(1-np.cos(t/(b*b)))

# ---------- vectorized quaternions ----------
def qmul_v(a, b):
    a0 = a[:, 0:1]; av = a[:, 1:]; b0 = b[:, 0:1]; bv = b[:, 1:]
    return np.concatenate([a0*b0 - np.sum(av*bv, axis=1, keepdims=True),
                           a0*bv + b0*av + np.cross(av, bv)], axis=1)
def qinv_v(a): return a*np.array([1.0, -1, -1, -1])
def norm_v(a): return a/np.linalg.norm(a, axis=1, keepdims=True)
def const_v(v, C): return np.broadcast_to(v, (C, 4)).copy()

# ---------- b=2 face: 8 free elements Q[:,0..7]; V=[V0,V1,V2,V3], Vp=V0V1V2^-1V3^-1
def face_A(Q, V):
    u00, u02, v00, v20 = Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3]
    u01, u11, v10, v11 = Q[:, 4], Q[:, 5], Q[:, 6], Q[:, 7]
    C = Q.shape[0]
    u10 = qmul_v(qinv_v(u00), const_v(V[0], C))
    u12 = qmul_v(qinv_v(u02), const_v(V[2], C))
    v01 = qmul_v(qinv_v(v00), const_v(V[3], C))
    v21 = qmul_v(qinv_v(v20), const_v(V[1], C))
    P00 = qmul_v(qmul_v(u00, v10), qmul_v(qinv_v(u01), qinv_v(v00)))
    P10 = qmul_v(qmul_v(u10, v20), qmul_v(qinv_v(u11), qinv_v(v10)))
    P01 = qmul_v(qmul_v(u01, v11), qmul_v(qinv_v(u02), qinv_v(v10)))
    P11 = qmul_v(qmul_v(u11, v21), qmul_v(qinv_v(u12), qinv_v(v11)))
    return 4.0 - 0.5*(P00[:, 0] + P10[:, 0] + P01[:, 0] + P11[:, 0])

def scalar_face_A(x, V):
    Q = np.array([qfrom(x[3*j:3*j+3]) for j in range(8)])[None, :, :]
    return float(face_A(Q, V)[0])

def make_V(theta):
    VP = qfrom(np.array([0.0, 0.0, theta]))
    V = [np.array([1.0, 0, 0, 0]), np.array([1.0, 0, 0, 0]), np.array([1.0, 0, 0, 0]), qinv(VP)]
    return V, VP

def plaquettes_of(x, V):
    Q = np.array([qfrom(x[3*j:3*j+3]) for j in range(8)])[None, :, :]
    u00, u02, v00, v20 = Q[0, 0], Q[0, 1], Q[0, 2], Q[0, 3]
    u01, u11, v10, v11 = Q[0, 4], Q[0, 5], Q[0, 6], Q[0, 7]
    u10 = qmul(qinv(u00), V[0]); u12 = qmul(qinv(u02), V[2])
    v01 = qmul(qinv(v00), V[3]); v21 = qmul(qinv(v20), V[1])
    P00 = qmul(qmul(u00, v10), qmul(qinv(u01), qinv(v00)))
    P10 = qmul(qmul(u10, v20), qmul(qinv(u11), qinv(v10)))
    P01 = qmul(qmul(u01, v11), qmul(qinv(u02), qinv(v10)))
    P11 = qmul(qmul(u11, v21), qmul(qinv(u12), qinv(v11)))
    return [P00, P10, P01, P11]

def minimizer_start(theta):
    V, VP = make_V(theta)
    W = qpow(VP, 0.25)
    def resid(x):
        out = []
        for P in plaquettes_of(x, V):
            out.extend(qlog(qmul(qinv(W), P)))
        return np.array(out)
    best = None
    for rep in range(6):
        x0 = rng.normal(scale=0.4, size=24)
        ls = least_squares(resid, x0, xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=3000)
        v = np.linalg.norm(resid(ls.x))
        if best is None or v < best[0]: best = (v, ls.x)
    return V, best[1]

def face_mc(beta, theta, C=256, sweeps=4000, eps=None, init=None, seed=0):
    V, VP = make_V(theta)
    if eps is None: eps = min(1.2, 2.0/np.sqrt(beta))
    Q = np.empty((C, 8, 4))
    if init is None:
        base = rng.normal(size=(C, 8, 4))
    else:
        base = np.tile(init, (C, 1, 1)) + 0.35*rng.normal(size=(C, 8, 4))
    Q = norm_v(base.reshape(-1, 4)).reshape(C, 8, 4)
    A = face_A(Q, V)
    acc = np.zeros(8); tot = 0
    accsum = np.zeros((C,)); cnt = 0
    for sw in range(sweeps):
        for j in range(8):
            prop = Q.copy()
            prop[:, j, :] = norm_v(Q[:, j, :] + eps*rng.normal(size=(C, 4)))
            Anew = face_A(prop, V)
            dA = Anew - A
            u = rng.random(C)
            ok = np.log(u) < -beta*dA
            Q[ok] = prop[ok]
            A[ok] = Anew[ok]
            acc[j] += ok.mean()
        if sw >= sweeps//4:
            accsum += A; cnt += 1
    mean = accsum.sum()/(C*cnt)
    block = accsum.reshape(16, -1).sum(axis=1)/((C//16)*cnt)
    err = block.std()/np.sqrt(15)
    return mean, err, acc/sweeps

# ---------- [1] M6 crossings ----------
def chi_arr(theta, K):
    chi = np.zeros(K+2); c = np.cos(theta)
    if K >= 1: chi[1] = 1.0
    if K >= 2: chi[2] = 2.0*c
    for n in range(3, K+1): chi[n] = 2.0*c*chi[n-1] - chi[n-2]
    return chi
def m6_profile_m(beta, m, theta, K=160):
    n = np.arange(1, K+1, dtype=float)
    rho = np.zeros(K+3)
    rho[1:K+1] = n*ive(n, beta)/ive(1.0, beta)
    chi = chi_arr(theta, K+1)
    dimfac = n**(1.0-m)
    den = np.sum(rho[1:K+1]**m*dimfac*chi[1:K+1])
    fh = 0.5*(rho[0:K] + rho[2:K+2])
    num = np.sum(fh*rho[1:K+1]**(m-1)*dimfac*chi[1:K+1])
    return m*(1.0-num/den)

TH = np.linspace(np.pi/2 + 1e-7, np.pi, 301)
def m6_supA(beta): return max(m6_profile_m(beta, 4, t) for t in TH)
def m6_supD(beta): return max(m6_profile_m(beta, 4, t) - phi_b(t, 2) for t in TH)

print("=== [1] M6 (m=4): crossings of the sufficient conditions ===")
print(" beta | sup A | sup delta | sup|dA/dth|")
for beta in (0.1, 1.0, 2.3, 10.0):
    Av = np.array([m6_profile_m(beta, 4, t) for t in TH])
    d = Av - phi_b(TH, 2)
    print("%5.2f | %6.4f | %9.5f | %9.5f" % (beta, Av.max(), d.max(), np.max(np.abs(np.gradient(Av, TH)))))
    guard()

def cross(f, lo, hi, level, it=40):
    for _ in range(it):
        mid = 0.5*(lo+hi)
        if f(mid) > level: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)
b_b = cross(m6_supA, 10.0, 200.0, 1.291343)
b_a = cross(m6_supD, 1.0, 100.0, 0.671716)
print("(b) M* crossing beta_b = %.3f   [sup A = 1.291343]" % b_b)
print("(a) delta* crossing beta_a = %.3f [sup delta = 0.671716]" % b_a)

# ---------- [2] face model MC ----------
print("\n=== [2] b=2 face model: E[A | theta], Metropolis ===")
print(" beta | theta |  mean A  +- err | phi_b | delta | M*")
face_tab = {}
for beta in (0.1, 1.0, 2.3, 10.0):
    for theta in (np.pi/2 + 0.02, 2.2, 2.6, 3.0, np.pi - 1e-3):
        V, x0 = minimizer_start(theta)
        init = np.array([qfrom(x0[3*j:3*j+3]) for j in range(8)])
        m, e, acc = face_mc(beta, theta, C=192, sweeps=3000, init=(init if beta >= 2.0 else None))
        face_tab[(beta, round(theta, 3))] = (m, e)
        print("%5.2f | %5.3f | %7.4f +- %.4f | %6.4f | %6.4f | %s"
              % (beta, theta, m, e, phi_b(theta, 2), m-phi_b(theta, 2),
                 "FAIL" if m > 1.291343 else "pass"))
        guard()
print("\nface-model sup over the theta grid:")
for beta in (0.1, 1.0, 2.3, 10.0):
    vals = [(m, e, t) for (b_, t), (m, e) in face_tab.items() if b_ == beta]
    m, e, t = max(vals)
    print("  beta=%5.2f  sup=%.4f +- %.4f at theta=%.3f   (M*=1.291343)  %s"
          % (beta, m, e, t, "FAIL" if m > 1.291343 else "pass"))
print("\nDONE %.1fs" % (time.time()-t0))
