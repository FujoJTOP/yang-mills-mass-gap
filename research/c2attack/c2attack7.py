# C2ATTACK-7: constant-mode (toron) quartic action + one-loop Hessian determinant
# AGENTS.md §7: EST PEAK printed; time guard; single process, tiny memory.
import numpy as np
import time, itertools

t0 = time.time()
print("EST PEAK: < 0.2 GB")
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

rng = np.random.default_rng(20261130)

# ---------- SU(2) helpers ----------
s = [np.array([[0,1],[1,0]],dtype=complex),
     np.array([[0,-1j],[1j,0]],dtype=complex),
     np.array([[1,0],[0,-1]],dtype=complex)]
T = [x/2 for x in s]

def U_from_axis(alpha, n):
    n = np.asarray(n, float); n = n/np.linalg.norm(n)
    return np.cos(alpha/2)*np.eye(2,dtype=complex) + 1j*np.sin(alpha/2)*sum(n[i]*s[i] for i in range(3))

def tr_half(M):  # (1/2)tr
    return 0.5*np.trace(M)

# ---------- (1) exact one-plaquette potential and its quartic/sextic coefficients ----------
print("\n=== (1) exact constant-mode potential ===")
maxerr = 0.0
for _ in range(2000):
    al = rng.uniform(0, 3.0); be = rng.uniform(0, 3.0)
    n1 = rng.normal(size=3); n2 = rng.normal(size=3)
    U = U_from_axis(al, n1); V = U_from_axis(be, n2)
    lhs = 1 - tr_half(U@V@U.conj().T@V.conj().T)
    phi = np.arccos(np.clip(np.dot(n1/np.linalg.norm(n1), n2/np.linalg.norm(n2)), -1, 1))
    rhs = 2*np.sin(al/2)**2*np.sin(be/2)**2*np.sin(phi)**2
    maxerr = max(maxerr, abs(lhs-rhs))
print("  1-1/2 tr(UVU^dag V^dag) vs 2 sin^2(a/2) sin^2(b/2) sin^2(phi): max err = %.3e" % maxerr)

# quartic coefficient and sextic correction: take a=b=t, phi=pi/2, sum over one pair
print("  t      V_exact/t^4        (L^3 beta_s/8)|a x b|^2/t^4   [V_exact - quartic]/[-(L^3 beta_s/96)(a^2 b^4 + a^4 b^2) sin^2 phi]")
for t in [1e-2, 5e-3, 1e-3, 5e-4]:
    al=be=t; phi=np.pi/2
    lhs = 2*np.sin(al/2)**2*np.sin(be/2)**2*np.sin(phi)**2
    quartic = (1.0/8.0)*(al**2)*(be**2)*np.sin(phi)**2   # per L^3 beta_s
    sext = -(1.0/96.0)*(al**2*be**4 + al**4*be**2)*np.sin(phi)**2
    print("  %.0e  %.10f   %.10f   %.10f" % (t, lhs/t**4, quartic/t**4, (lhs-quartic)/sext))

# ---------- (2) lattice Hessian spectrum for constant Cartan background ----------
def build_K(L, theta):
    """K = (1/8) d_theta^T d_theta on real 3-color 1-forms, d_theta from constant links U_mu=exp(i theta_mu T3)."""
    Ns = L**4
    # adjoint matrices Ad(U_mu) in real basis T^1,T^2,T^3
    Ad = []
    for th in theta:
        c, s_ = np.cos(th), np.sin(th)
        R = np.array([[c, -s_, 0.0],[s_, c, 0.0],[0.0, 0.0, 1.0]])
        Ad.append(R)
    dim = 12*Ns
    def idx(x, mu, c):  # site index x (flat), direction mu, color c
        return ((x*4 + mu)*3 + c)
    d = np.zeros((18*Ns, dim))
    # index rows by (x, mu<nu, color)
    def ridx(x, mu, nu, c):
        a, b = (mu, nu) if mu < nu else (nu, mu)
        pair = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)].index((a,b))
        return (x*6 + pair)*3 + c
    # neighbor shifts
    def shift(x, mu, L):
        coords = []
        xx = x
        for _ in range(4):
            coords.append(xx % L); xx //= L
        coords[mu] = (coords[mu]+1) % L
        y = 0
        for k in range(3, -1, -1):
            y = y*L + coords[k]
        return y
    rows = []
    for x in range(Ns):
        for mu in range(4):
            for nu in range(mu+1, 4):
                for c in range(3):
                    r = ridx(x, mu, nu, c)
                    # (D_mu a_nu)(x) - (D_nu a_mu)(x)
                    # D_mu a_nu: Ad(U_mu) a_nu(x+mu) - a_nu(x)
                    y = shift(x, mu, L)
                    for cc in range(3):
                        d[r, idx(y, nu, cc)] += Ad[mu][c, cc]
                    d[r, idx(x, nu, c)] -= 1.0
                    y2 = shift(x, nu, L)
                    for cc in range(3):
                        d[r, idx(y2, mu, cc)] -= Ad[nu][c, cc]
                    d[r, idx(x, mu, c)] += 1.0
    K = d.T @ d / 8.0
    return K

print("\n=== (2) spectrum of K(0) and K(theta), L=2, compared with (1/8) Q(k,theta) x3 ===")
L = 2
K0 = build_K(L, [0.0,0.0,0.0,0.0])
ev0 = np.linalg.eigvalsh(K0)
print("  dim=%d  #|lam|<1e-9 = %d (predicted 3L^4+3(d-1)=%d)" % (len(ev0), np.sum(np.abs(ev0)<1e-9), 3*L**4+3*3))
# predicted nonzero
ks = [2*np.pi*np.array(n)/L for n in itertools.product(range(L), repeat=4)]
pred0 = []
for k in ks:
    Q = 4*np.sum(np.sin(k/2)**2)
    if np.linalg.norm(k) > 1e-12:
        pred0 += [Q/8.0]*9
pred0 = np.sort(np.array(pred0))
print("  nonzero count %d vs predicted %d; max |diff| = %.3e" % (np.sum(np.abs(ev0)>1e-9), len(pred0), np.max(np.abs(np.sort(ev0[np.abs(ev0)>1e-9])-pred0))))

theta = np.array([0.37, 0.0, 0.0, 0.0])
Kth = build_K(L, theta)
evth = np.linalg.eigvalsh(Kth)
print("  theta=(0.37,0,0,0): #|lam|<1e-9 = %d" % np.sum(np.abs(evth)<1e-9))
# predicted nonzero: for each k!=0: 3 neutral Q(k,0)/8, 3 charge+ Q(k,theta)/8, 3 charge- Q(k,-theta)/8
pred = []
for k in ks:
    if np.linalg.norm(k) < 1e-12:
        continue
    Q0 = 4*np.sum(np.sin(k/2)**2)
    Qp = 4*np.sum(np.sin((k+theta)/2)**2)
    Qm = 4*np.sum(np.sin((k-theta)/2)**2)
    pred += [Q0/8.0]*3 + [Qp/8.0]*3 + [Qm/8.0]*3
pred = np.sort(np.array(pred))
nz = np.sort(evth[np.abs(evth)>1e-9])
print("  nonzero count %d vs predicted %d" % (len(nz), len(pred)))
if len(nz)==len(pred):
    print("  max |difference| over the nonzero spectrum = %.3e" % np.max(np.abs(nz-pred)))

# ---------- (3) V1(theta) and its quadratic coefficient ----------
def Qsum(L, theta):
    n = np.arange(L)
    kk = 2*np.pi*np.array(list(itertools.product(n, repeat=4))).reshape(-1,4)/L
    Q = 4*np.sum(np.sin((kk+np.array(theta))/2)**2, axis=1)
    return kk, Q

def V1(L, theta):
    kk, Q = Qsum(L, theta)
    Q0 = 4*np.sum(np.sin(kk/2)**2, axis=1)
    m = np.linalg.norm(kk,axis=1) > 1e-12
    return 3.0*np.sum(np.log(Q[m]/Q0[m]))

def Cmu(L, mu):
    kk, Q = Qsum(L, [0,0,0,0])
    k = kk[:,mu]
    m = np.linalg.norm(kk,axis=1) > 1e-12
    return 3.0*np.sum(2*np.cos(k[m])/Q[m] - 4*np.sin(k[m])**2/Q[m]**2)

print("\n=== (3) V1(theta)=3 sum_{k!=0} ln[Q(k,theta)/Q(k,0)] and C_mu(L)=d^2 V1/dtheta_mu^2(0) ===")
print("  L    C_0(L)          C_0/L^4        C_1-C_0        V1(0.05 e0)/(0.5*0.05^2*C_0)")
for L in [2,3,4,5,6,8,10,12,16]:
    guard()
    C0 = Cmu(L,0); C1 = Cmu(L,1)
    th = np.array([0.05,0,0,0])
    v = V1(L, th)
    print("  %2d  %14.8f  %12.8f  %12.3e  %14.8f" % (L, C0, C0/L**4, C1-C0, v/(0.5*0.05**2*C0)))

# large-L limit of C/L^4 via Richardson-ish extrapolation
print("\n  C_0(L)/L^4 sequence (approach to continuum limit):")
prev = None
for L in [4,6,8,10,12,16,20,24]:
    guard()
    c = Cmu(L,0)/L**4
    print("    L=%2d  C/L^4 = %.10f  (delta vs prev = %s)" % (L, c, "---" if prev is None else "%.2e"%(c-prev)))
    prev = c
print("\nelapsed %.1f s" % (time.time()-t0))
