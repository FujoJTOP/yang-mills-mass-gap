# C2ATTACK-15: 大 beta 端实现性 —— 2D 面问题精确解与 4D Bianchi 障碍的数值核对
# AGENTS.md §7: peak estimate, time guard
import time
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0)); raise SystemExit(3)

import numpy as np
from scipy.optimize import minimize, least_squares
from scipy.integrate import quad

np.set_printoptions(precision=10, suppress=True)
rng = np.random.default_rng(20261130)

# ---------------- SU(2) quaternion ----------------
# q = (q0,q1,q2,q3), |q|=1.  U = q0 I + i(q1 s1+q2 s2+q3 s3)
# tr U = 2 q0 ; class angle theta = arccos(q0) in [0,pi]
# product: (a*b)_0 = a0 b0 - av.bv ; (a*b)_v = a0 bv + b0 av + av x bv
def qmul(a, b):
    a0, av = a[0], a[1:]
    b0, bv = b[0], b[1:]
    return np.concatenate(([a0*b0 - av@bv], a0*bv + b0*av + np.cross(av, bv)))

def qinv(a):
    return np.array([a[0], -a[1], -a[2], -a[3]])

def qexp(x):
    # exp(x . i sigma/2):  q0=cos(|x|/2), qv = sin(|x|/2) xhat
    r = np.linalg.norm(x)
    if r < 1e-14:
        return np.array([1.0, 0.0, 0.0, 0.0])
    return np.concatenate(([np.cos(r/2)], np.sin(r/2)*x/r))

def qlog(a):
    q0 = np.clip(a[0], -1.0, 1.0)
    th = np.arccos(q0)
    s = np.sin(th)
    if s < 1e-14:
        return np.zeros(3)
    return (th/s)*a[1:]

def qroot(a, n):
    # principal n-th root: same axis, angle theta/n
    th = np.arccos(np.clip(a[0], -1.0, 1.0))
    x = qlog(a)  # x = theta * axis (since qlog returns theta*axis with theta in [0,pi])
    return qexp(x/n)   # exp((theta/n) axis . i sigma/2) -> q0 = cos(theta/(2n)) !!!
# NOTE: qexp uses exp(x.i sigma/2) so q0=cos(|x|/2). To get class angle theta/n
# (docs convention: 1/2 tr U = cos theta), we need |x| such that cos(|x|/2)=cos(theta/n),
# i.e. |x|/2 = theta/n, |x| = 2 theta/n. qlog returns |x| = 2*arccos(q0) = 2 theta.
# => x_new = 2 theta/n axis = x/n.  So qexp(x/n) has class angle theta/n. CORRECT.

def qto(x3):
    return qexp(x3)

def haar():
    v = rng.normal(size=4)
    return v/np.linalg.norm(v)

def qtr(a):
    return 2.0*a[0]

def angle(a):
    return np.arccos(np.clip(a[0], -1.0, 1.0))

# ---------------- pi functional ----------------
def pi_of_f(f, n=200001):
    # pi(F) = -(8/pi) int_0^pi F(theta) cos(theta) sin^2(theta) dtheta
    th = np.linspace(0, np.pi, n)
    F = np.array([f(t) for t in th])
    w = -(8/np.pi)*np.cos(th)*np.sin(th)**2
    trap = getattr(np, "trapezoid", None) or np.trapz
    return trap(F*w, th)

def phi_b(theta, b):
    return b*b*(1.0-np.cos(theta/(b*b)))

def pi_phi_closed(b):
    s = 1.0/(b*b)
    return (16/np.pi)*np.sin(np.pi*s)/((1-s**2)*(9-s**2))

print("=== [1] pi(phi_b) closed form vs quadrature ===")
for b in (2,3,4,5):
    num = pi_of_f(lambda t: phi_b(t,b), 200001)
    cl = pi_phi_closed(b)
    print("b=%d  closed=%.10f  quad=%.10f  diff=%.2e" % (b, cl, num, abs(cl-num)))
    guard()

# ---------------- 2D face problem ----------------
def face_action(params, V, b):
    """params: 3*(number of free elements). Build the b x b face links, return S_W."""
    # free elements:
    # bottom u[i][0], i=0..b-2 (b-1)
    # top    u[i][b], i=0..b-2 (b-1)
    # left   v[0][j], j=0..b-2 (b-1)
    # right  v[b][j], j=0..b-2 (b-1)
    # interior u[i][j], i=0..b-1, j=1..b-1  (b*(b-1))
    # interior v[i][j], i=1..b-1, j=0..b-1  ((b-1)*b)
    nfree = 4*(b-1) + 2*b*(b-1)
    assert params.size == 3*nfree
    k = 0
    u = [[None]*(b+1) for _ in range(b)]   # u[i][j], i=0..b-1, j=0..b
    v = [[None]*(b) for _ in range(b+1)]   # v[i][j], i=0..b,   j=0..b-1
    def get():
        nonlocal k
        q = qto(params[3*k:3*k+3]); k += 1; return q
    # free bottom
    for i in range(b-1): u[i][0] = get()
    # free top
    for i in range(b-1): u[i][b] = get()
    # free left
    for j in range(b-1): v[0][j] = get()
    # free right
    for j in range(b-1): v[b][j] = get()
    # interior u
    for j in range(1,b):
        for i in range(b): u[i][j] = get()
    # interior v
    for j in range(b):
        for i in range(1,b): v[i][j] = get()
    # determined boundary links (products):
    # bottom: u[b-1][0] = (u[b-2][0]...u[0][0])^{-1} V1
    w = np.array([1.0,0,0,0])
    for i in range(b-1): w = qmul(w, u[i][0])
    u[b-1][0] = qmul(qinv(w), V[0])
    # top: V3
    w = np.array([1.0,0,0,0])
    for i in range(b-1): w = qmul(w, u[i][b])
    u[b-1][b] = qmul(qinv(w), V[2])
    # left: V4
    w = np.array([1.0,0,0,0])
    for j in range(b-1): w = qmul(w, v[0][j])
    v[0][b-1] = qmul(qinv(w), V[3])
    # right: V2
    w = np.array([1.0,0,0,0])
    for j in range(b-1): w = qmul(w, v[b][j])
    v[b][b-1] = qmul(qinv(w), V[1])
    # action
    S = 0.0
    for i in range(b):
        for j in range(b):
            P = qmul(qmul(u[i][j], v[i+1][j]), qmul(qinv(u[i][j+1]), qinv(v[i][j])))
            S += 1.0 - 0.5*qtr(P)
    return S

def plaquettes_from_params(params, V, b):
    """same building, return list of plaquette quaternions"""
    nfree = 4*(b-1) + 2*b*(b-1)
    k = 0
    u = [[None]*(b+1) for _ in range(b)]
    v = [[None]*(b) for _ in range(b+1)]
    def get():
        nonlocal k
        q = qto(params[3*k:3*k+3]); k += 1; return q
    for i in range(b-1): u[i][0] = get()
    for i in range(b-1): u[i][b] = get()
    for j in range(b-1): v[0][j] = get()
    for j in range(b-1): v[b][j] = get()
    for j in range(1,b):
        for i in range(b): u[i][j] = get()
    for j in range(b):
        for i in range(1,b): v[i][j] = get()
    w = np.array([1.0,0,0,0])
    for i in range(b-1): w = qmul(w, u[i][0])
    u[b-1][0] = qmul(qinv(w), V[0])
    w = np.array([1.0,0,0,0])
    for i in range(b-1): w = qmul(w, u[i][b])
    u[b-1][b] = qmul(qinv(w), V[2])
    w = np.array([1.0,0,0,0])
    for j in range(b-1): w = qmul(w, v[0][j])
    v[0][b-1] = qmul(qinv(w), V[3])
    w = np.array([1.0,0,0,0])
    for j in range(b-1): w = qmul(w, v[b][j])
    v[b][b-1] = qmul(qinv(w), V[1])
    Ps = []
    for i in range(b):
        for j in range(b):
            Ps.append(qmul(qmul(u[i][j], v[i+1][j]), qmul(qinv(u[i][j+1]), qinv(v[i][j]))))
    return Ps

def Vp_of(V, b):
    return qmul(qmul(V[0], V[1]), qmul(qinv(V[2]), qinv(V[3])))

def run_face(b, ntest=6):
    nfree = 4*(b-1) + 2*b*(b-1)
    print("=== [2] 2D face problem, b=%d, nfree=%d ===" % (b, nfree))
    worst = 0.0
    for trial in range(ntest):
        V = [haar() for _ in range(4)]
        VP = Vp_of(V, b)
        thP = angle(VP)
        target = phi_b(thP, b)
        best = 1e9; bestx = None
        for rep in range(8):
            x0 = rng.normal(scale=0.8, size=3*nfree)
            res = minimize(face_action, x0, args=(V,b), method='L-BFGS-B',
                           options={'maxiter':4000, 'ftol':1e-15, 'gtol':1e-12})
            if res.fun < best:
                best = res.fun; bestx = res.x
        # also try uniform-start: start from a configuration solving all plaquettes = U0
        U0 = qroot(VP, b*b)
        # least squares solve all plaquettes = U0
        def resid(x):
            Ps = plaquettes_from_params(x, V, b)
            out = []
            for P in Ps:
                # distance in quaternion: log( U0^{-1} P )
                d = qmul(qinv(U0), P)
                out.extend(qlog(d))
            return np.array(out)
        x_init = bestx if bestx is not None else np.zeros(3*nfree)
        ls = least_squares(resid, x_init, xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=4000)
        unif_res = np.linalg.norm(resid(ls.x))
        unif_act = face_action(ls.x, V, b)
        gap = best - target
        worst = max(worst, gap)
        print(" trial %d: theta=%.6f phi=%.8f min_found=%.8f gap=%+.2e | unif_resid=%.2e unif_act=%.8f" %
              (trial, thP, target, best, gap, unif_res, unif_act))
        guard()
    print(" worst gap (min_found - phi) = %+.3e" % worst)
    return worst

w2 = run_face(2, 6)
w3 = run_face(3, 4)

# ---------------- [3] 4D Bianchi obstruction: explicit number ----------------
print("=== [3] 4D corner-cube obstruction (b=2) ===")
# Take a coarse config; the three corner plaquettes of the corner cube are U12,U13,U23
# (principal b^2-roots of the coarse plaquettes).  Their product W has angle alpha>0 generically.
# The three "upper" interior plaquettes must multiply to W^{-1}; minimal excess
#   3(1-cos(alpha/3)).
# We compute, for random coarse links around a site, alpha and the minimal excess.
def random_links_at_site():
    # coarse links V_mu, mu=0..3
    return [haar() for _ in range(4)]

def coarse_plaq(V, mu, nu):
    return qmul(qmul(V[mu], V[nu]), qmul(qinv(V[mu]), qinv(V[nu])))

ex = []
alphas = []
for trial in range(200):
    V = random_links_at_site()
    U = {}
    for (mu,nu) in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:
        U[(mu,nu)] = qroot(coarse_plaq(V,mu,nu), 4)  # b=2 -> b^2=4
    W = qmul(qmul(U[(0,1)], U[(0,2)]), U[(1,2)])
    a = angle(W)
    alphas.append(a)
    ex.append(3.0*(1.0-np.cos(a/3.0)))
    guard()
print(" alpha: mean=%.4f  median=%.4f  min=%.4f  max=%.4f" % (np.mean(alphas), np.median(alphas), np.min(alphas), np.max(alphas)))
print(" 3(1-cos(alpha/3)): mean=%.4f  median=%.4f" % (np.mean(ex), np.median(ex)))
print(" fraction alpha>0.3: %.3f" % np.mean(np.array(alphas) > 0.3))

# ---------------- [4] exact equal-angle chain check ----------------
print("=== [4] chain model: min = phi_b(theta) check (b=2,b=3) ===")
# minimize sum (1-cos eps_i) over U1..U_{b^2} with product = V (V in a fixed torus)
for b in (2,3):
    n = b*b
    for trial in range(3):
        th = rng.uniform(0.2, np.pi)
        V = qexp(np.array([2*th,0,0])/2)  # q0=cos(|x|/2)=cos(th); class angle th
        # sanity
        # free: u_1..u_{n-1}; u_n determined
        def chain_obj(x):
            Us = [qto(x[3*i:3*i+3]) for i in range(n-1)]
            w = np.array([1.0,0,0,0])
            for q in Us: w = qmul(w,q)
            Un = qmul(qinv(w), V)
            Us.append(Un)
            return sum(1.0-0.5*qtr(q) for q in Us)
        best=1e9
        for rep in range(10):
            x0 = rng.normal(scale=0.5, size=3*(n-1))
            res = minimize(chain_obj, x0, method='L-BFGS-B', options={'maxiter':5000,'ftol':1e-16})
            best=min(best,res.fun)
        print(" b=%d theta=%.6f: min=%.10f phi_b=%.10f diff=%+.2e" % (b, th, best, phi_b(th,b), best-phi_b(th,b)))
        guard()

print("=== done, elapsed %.1f s ===" % (time.time()-t0))
