# -*- coding: utf-8 -*-
# C2ATTACK-19 part B2 (fast):
#   [1] M6 (m=4) profile: sup over theta>pi/2 of A and of delta=A-phi_b, at several beta (with K-stability check)
#   [2] b=2 face model: Metropolis profile at beta in {0.1,1,2.3,10}; gauge-slice check
import numpy as np, time
from scipy.special import ive
from scipy.optimize import least_squares
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD abort %.0fs" % (time.time() - t0)); raise SystemExit(3)
print("EST PEAK: %.5f GB" % (4e6*8/1e9))
rng = np.random.default_rng(19)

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

def qmul_v(a, b):
    a0 = a[:, 0:1]; av = a[:, 1:]; b0 = b[:, 0:1]; bv = b[:, 1:]
    return np.concatenate([a0*b0 - np.sum(av*bv, axis=1, keepdims=True),
                           a0*bv + b0*av + np.cross(av, bv)], axis=1)
def qinv_v(a): return a*np.array([1.0, -1, -1, -1])
def norm_v(a): return a/np.linalg.norm(a, axis=1, keepdims=True)
def const_v(v, C): return np.broadcast_to(v, (C, 4)).copy()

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

def make_V(theta, random_slice=False):
    VP = qfrom(np.array([0.0, 0.0, theta]))
    if random_slice:
        V0, V1, V2 = haar(), haar(), haar()
        V3 = qmul(qmul(qmul(qinv(VP), V0), V1), qinv(V2))
        return [V0, V1, V2, V3], VP
    return [np.array([1.0, 0, 0, 0]), np.array([1.0, 0, 0, 0]), np.array([1.0, 0, 0, 0]), qinv(VP)], VP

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
    for rep in range(4):
        ls = least_squares(resid, rng.normal(scale=0.4, size=24), xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=2000)
        v = np.linalg.norm(resid(ls.x))
        if best is None or v < best[0]: best = (v, ls.x)
    return V, np.array([qfrom(best[1][3*j:3*j+3]) for j in range(8)])

def face_mc(beta, theta, C=96, sweeps=2000, eps=None, init=None, random_slice=False):
    V, VP = make_V(theta, random_slice)
    if eps is None: eps = min(1.0, 1.8/np.sqrt(beta))
    if init is None:
        base = rng.normal(size=(C, 8, 4))
    else:
        base = np.tile(init, (C, 1, 1)) + 0.35*rng.normal(size=(C, 8, 4))
    Q = norm_v(base.reshape(-1, 4)).reshape(C, 8, 4)
    A = face_A(Q, V)
    accsum = np.zeros((C,)); cnt = 0; acc = 0.0
    for sw in range(sweeps):
        for j in range(8):
            prop = Q.copy()
            prop[:, j, :] = norm_v(Q[:, j, :] + eps*rng.normal(size=(C, 4)))
            Anew = face_A(prop, V)
            ok = np.log(rng.random(C)) < -beta*(Anew - A)
            Q[ok] = prop[ok]; A[ok] = Anew[ok]; acc += ok.mean()
        if sw >= sweeps//4:
            accsum += A; cnt += 1
    mean = accsum.sum()/(C*cnt)
    block = accsum.reshape(8, -1).sum(axis=1)/((C//8)*cnt)
    err = block.std()/np.sqrt(7)
    return mean, err, acc/(8*sweeps)

# ---------------- [1] M6 ----------------
def chi_arr(theta, K):
    chi = np.zeros(K+2); c = np.cos(theta)
    if K >= 1: chi[1] = 1.0
    if K >= 2: chi[2] = 2.0*c
    for n in range(3, K+1): chi[n] = 2.0*c*chi[n-1] - chi[n-2]
    return chi
def m6_profile_m(beta, m, theta, K):
    n = np.arange(1, K+1, dtype=float)
    rho = np.zeros(K+3)
    rho[1:K+1] = n*ive(n, beta)/ive(1.0, beta)
    chi = chi_arr(theta, K+1)
    dimfac = n**(1.0-m)
    den = np.sum(rho[1:K+1]**m*dimfac*chi[1:K+1])
    fh = 0.5*(rho[0:K] + rho[2:K+2])
    num = np.sum(fh*rho[1:K+1]**(m-1)*dimfac*chi[1:K+1])
    return m*(1.0-num/den)

TH = np.linspace(np.pi/2+1e-6, np.pi, 241)
print("=== [1] M6 (m=4, b=2): sup over theta in (pi/2,pi] ===")
print(" beta | K | sup A | sup delta | sup|A'| | A(pi)")
for beta in (0.1, 1.0, 2.3, 10.0, 15.0, 20.0, 30.0):
    K = max(160, int(10*beta))
    Av = np.array([m6_profile_m(beta, 4, t, K) for t in TH])
    Av2 = np.array([m6_profile_m(beta, 4, t, 2*K) for t in TH])
    d = Av - phi_b(TH, 2)
    print("%5.1f | %d | %6.4f | %9.5f | %7.4f | %6.4f   (K-diff %.1e)"
          % (beta, K, Av.max(), d.max(), np.max(np.abs(np.gradient(Av, TH))), Av[-1], np.max(np.abs(Av-Av2))))
    guard()
print("(b) needs sup A <= 1.291343 ; (a) needs sup delta <= 0.671716")

# ---------------- [2] face model ----------------
print("\n=== [2] b=2 face model (2D gauge patch, edge products fixed): E[A|theta] ===")
print(" beta | theta |  mean A +- err | phi_b | delta | vs M*")
for beta in (0.1, 1.0, 2.3, 10.0):
    for theta in (np.pi/2+0.02, 2.4, np.pi-1e-3):
        if beta >= 2.0:
            V, init = minimizer_start(theta)
        else:
            init = None
        m, e, acc = face_mc(beta, theta, C=96, sweeps=1800, init=init)
        print("%5.2f | %5.3f | %7.4f +- %.4f | %6.4f | %6.4f | %s  (acc %.2f)"
              % (beta, theta, m, e, phi_b(theta, 2), m-phi_b(theta, 2),
                 "FAIL" if m > 1.291343 else "pass", acc))
        guard()

print("\n gauge-slice check (beta=1, theta=2.4): fixed slice vs random (V0,V1,V2)")
for rs in (False, True):
    m, e, acc = face_mc(1.0, 2.4, C=96, sweeps=1800, init=None, random_slice=rs)
    print("   random_slice=%s : A=%.4f +- %.4f (acc %.2f)" % (rs, m, e, acc))
print("\nDONE %.1fs" % (time.time()-t0))
