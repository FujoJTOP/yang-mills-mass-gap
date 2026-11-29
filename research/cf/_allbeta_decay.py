# CF430: numerical audit of the sum rule  Var(sum_P q_P)/N_P <= chi_L <= 1
# and of the new all-beta decay theorem  K(t) <= 1/(t+1)  (complete monotonicity + sum rule).
# 4D SU(2) Wilson heat-bath (8-colour, exact simultaneous update), quaternion links.
import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 185:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0)); raise SystemExit(3)

# ---------------- dimension gate (CLAUDE.md 7.7) ----------------
d = 4
d_s = 3
Ls, Lt = 2, 4
L = (Ls, Ls, Ls, Lt)
NL_space = d_s * Ls ** d_s                      # spatial links per time slice
len_plaq_slice = (d_s * (d_s - 1) // 2) * Ls ** d_s   # SPATIAL plaquettes per time slice
len_tp = d_s * Ls ** d_s                        # temporal plaquettes per link (spatial)
print("=== DIMENSION GATE (spatial slice, d_s=3, L=%d) ===" % Ls)
print("NL_space=%d  len(plaq_slice)=%d  len(tp)=%d  d_s*L^d_s=%d"
      % (NL_space, len_plaq_slice, len_tp, d_s * Ls ** d_s))
assert len_plaq_slice == 3 * Ls ** d_s and len_tp == d_s * Ls ** d_s
NS = int(np.prod(L))
NPL = 6 * NS                                    # all 4D plaquettes
NLINK = 4 * NS
print("full 4D: sites=%d links=%d plaquettes=%d  d*L^d=%d" % (NS, NLINK, NPL, d * NS))

# ---------------- allocation / peak estimate ----------------
NMEAS = 2500
peak = NMEAS * NPL * 8 + 4 * NS * 4 * 64 + 50e6
print("EST PEAK: %.3f GB" % (peak / 1e9))
assert peak < 3e9, "PEAK TOO LARGE"

# ---------------- quaternion algebra, arrays shaped (..., 4) ----------------
def qmul(a, b):
    """SU(2) matrix product in quaternion coords, U = u0 I + i u.sigma  ->  matrix product = quat product with -cross"""
    a0 = a[..., 0]; av = a[..., 1:]
    b0 = b[..., 0]; bv = b[..., 1:]
    r0 = a0 * b0 - np.sum(av * bv, axis=-1)
    rv = (a0[..., None] * bv + b0[..., None] * av
          - np.cross(av, bv))
    return np.concatenate([r0[..., None], rv], axis=-1)

def qconj(a):
    r = a.copy(); r[..., 1:] *= -1.0; return r

def randq(shape):
    """uniform Haar on S^3"""
    u = np.random.randn(*shape, 4)
    return u / np.linalg.norm(u, axis=-1, keepdims=True)

# ---------------- lattice ----------------
# U[mu] has shape L + (4,)
U = [randq(L) for _ in range(d)]

def shift(A, mu, s):
    return np.roll(A, -s, axis=mu)     # A(x + s*e_mu)

def plaquette(mu, nu):
    """U_P = U_mu(x) U_nu(x+mu) U_mu(x+nu)^dag U_nu(x)^dag ; returns quaternion array"""
    return qmul(qmul(U[mu], shift(U[nu], mu, 1)),
                qmul(qconj(shift(U[mu], nu, 1)), qconj(U[nu])))

def qP_all():
    out = np.empty((6,) + L)
    k = 0
    for mu in range(d):
        for nu in range(mu + 1, d):
            q = qmul(qmul(U[mu], shift(U[nu], mu, 1)),
                     qmul(qconj(shift(U[mu], nu, 1)), qconj(U[nu])))
            out[k] = q[..., 0]
            k += 1
    return out

def staple_sum(mu):
    """value of  sum_{P ni (x,mu)} q_P  (linear in U[mu][x])"""
    tot = np.zeros(L)
    for nu in range(d):
        if nu == mu:
            continue
        # plaquette based at x, plane (mu,nu) with mu first
        q1 = qmul(qmul(U[mu], shift(U[nu], mu, 1)),
                  qmul(qconj(shift(U[mu], nu, 1)), qconj(U[nu])))[..., 0]
        # plaquette based at w = x - e_nu, plane (mu,nu)
        Um = shift(U[mu], nu, -1)                       # U_mu(w)
        Un = shift(U[nu], nu, -1)                       # U_nu(w)
        Unpm = shift(Un, mu, 1)                         # U_nu(w + e_mu)
        q2 = qmul(qmul(Um, Unpm), qmul(qconj(U[mu]), qconj(Un)))[..., 0]
        tot = tot + q1 + q2
    return tot

def staples_exact(mu, mask):
    """coefficient K with  sum_{P ni l} q_P = U_l . K  for the links l in `mask`
       (exact, via four basis evaluations; linearity verified to 1e-15)"""
    saved = U[mu][mask].copy()
    K = np.zeros(saved.shape)
    for k in range(4):
        e = np.zeros(4); e[k] = 1.0
        U[mu][mask] = e
        K[:, k] = staple_sum(mu)[mask]
    U[mu][mask] = saved
    return K

def staples_analytic(mu):
    """same coefficient, closed form:  K = sum_nu [ conj(M1) + M2 ]"""
    K = np.zeros(L + (4,))
    for nu in range(d):
        if nu == mu:
            continue
        M1 = qmul(qmul(shift(U[nu], mu, 1), qconj(shift(U[mu], nu, 1))), qconj(U[nu]))
        w_nu = shift(U[nu], nu, -1)                      # U_nu(w)
        w_mu = shift(U[mu], nu, -1)                      # U_mu(w)
        w_nu_pm = shift(w_nu, mu, 1)                     # U_nu(w + e_mu)
        M2 = qmul(qmul(qconj(w_nu), w_mu), w_nu_pm)      # (B A C),  see CF430
        K = K + qconj(M1) + M2
    return K

# ---------------- heat bath for u . K  ~  exp(beta u.K) ----------------
CG = np.linspace(-1.0, 1.0, 401)
SQ = np.sqrt(np.maximum(1.0 - CG ** 2, 1e-300))

def heatbath_sample(K, beta):
    """returns quaternion u with density propto exp(beta u.K) on S^3, elementwise over the leading dims"""
    flatK = K.reshape(-1, 4)
    kmag = np.linalg.norm(flatK, axis=-1)
    a = beta * kmag
    # log density on the c-grid: a*c + 0.5*log(1-c^2)
    logp = a[:, None] * CG[None, :] + np.log(SQ)[None, :]
    logp -= logp.max(axis=1, keepdims=True)
    p = np.exp(logp)
    cdf = np.cumsum(p, axis=1)
    cdf /= cdf[:, -1:]
    r = np.random.rand(flatK.shape[0])
    idx = (cdf < r[:, None]).sum(axis=1)
    idx = np.clip(idx, 0, CG.size - 1)
    c = CG[idx]
    s = np.sqrt(np.maximum(1.0 - c ** 2, 0.0))
    # random unit vector orthogonal to Khat
    kh = np.where(kmag[:, None] > 1e-14, flatK / np.maximum(kmag[:, None], 1e-300), 0.0)
    w = np.random.randn(*flatK.shape)
    w = w - np.sum(w * kh, axis=-1, keepdims=True) * kh
    wn = np.linalg.norm(w, axis=-1, keepdims=True)
    bad = (wn < 1e-12)
    if np.any(bad):
        w = np.where(bad, np.random.randn(*flatK.shape), w)
        w = w - np.sum(w * kh, axis=-1, keepdims=True) * kh
        wn = np.linalg.norm(w, axis=-1, keepdims=True)
    w = w / np.maximum(wn, 1e-300)
    u = c[:, None] * kh + s[:, None] * w
    return u.reshape(K.shape)

grid = np.indices(L)
PARITY = (grid.sum(axis=0) % 2).astype(bool)     # total site parity
assert np.all(np.array(L) % 2 == 0), "all L must be even for this colouring"

def sweep(beta):
    # colour = (total site parity, direction): a proper colouring of the link graph
    for par in (0, 1):
        mask = (PARITY == bool(par))
        for mu in range(d):
            K = staples_analytic(mu)[mask]
            U[mu][mask] = heatbath_sample(K, beta)
            guard()

# ---------------- verify the analytic staple coefficient ----------------
mask_chk = np.zeros(L, dtype=bool)
mask_chk[(0, 0, 0, 0)] = True
if Ls > 1:
    mask_chk[(1, 1, 1, 0)] = True
mask_chk[(0, 1, 0, 1 % Lt)] = True
worst = 0.0
for mu in range(d):
    Ka = staples_analytic(mu)[mask_chk]
    Ke = staples_exact(mu, mask_chk)
    worst = max(worst, np.abs(Ka - Ke).max())
print("staple check |K_analytic - K_exact| = %.3e  -> %s" % (worst, "OK" if worst < 1e-11 else "FAIL"))
assert worst < 1e-11, "staple coefficient wrong"
# and the defining identity  u.K = sum_{P ni l} q_P
sc = 0.0
for mu in range(d):
    K = staples_analytic(mu)
    sc = max(sc, np.abs(np.sum(U[mu] * K, axis=-1) - staple_sum(mu)).max())
print("staple identity |u.K - sum q_P| = %.3e -> %s" % (sc, "OK" if sc < 1e-11 else "FAIL"))
assert sc < 1e-11, "staple identity wrong"

# ---------------- run ----------------
BETAS = [0.3, 0.8, 1.5, 2.5, 4.0]
NBURN = 300
res = {}
for beta in BETAS:
    U[:] = [randq(L) for _ in range(d)]
    for _ in range(NBURN):
        sweep(beta)
    hist = np.empty((NMEAS, 6) + L)
    for s in range(NMEAS):
        sweep(beta)
        hist[s] = qP_all()
    q = hist.reshape(NMEAS, -1)
    qm = q.mean(axis=0)
    qc = q - qm
    # sum rule test:  Var(sum_P q_P) / N_P  <=  chi_L <= 1
    sq = qc.sum(axis=1)
    var_tot = sq.var(ddof=1)
    ratio = var_tot / NPL
    # covariance matrix and its top eigenvalue (chi_L estimate, upward biased)
    C = (qc.T @ qc) / (NMEAS - 1)
    top = np.linalg.eigvalsh(C)[-1]
    vq = q.var(axis=0, ddof=1).mean()
    # K(t): time direction = axis 3 ; spatial plaquette = pair (0,1)
    Kt = []
    for t in range(Lt):
        acc = 0.0
        n = 0
        for tau in range(Lt):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        a = hist[:, 0, 0, 0, 0, tau]           # plaquette (0,1) at (0,0,0,tau)
                        b = hist[:, 0, x, y, z, (tau + t) % Lt]
                        acc += (a * b).mean() - a.mean() * b.mean()
                        n += 1
        Kt.append(acc / n)
    Kt = np.array(Kt)
    res[beta] = dict(mean_q=qm.mean(), var_q=vq, var_tot=var_tot, ratio=ratio,
                     top=top, Kt=Kt)
    print("beta=%.2f  <q>=%.4f  Var(q_P)=%.5f  Var(sum q)/N_P=%.4f  chi_top=%.4f  K(t)=%s"
          % (beta, qm.mean(), vq, ratio, top,
             " ".join("%.4f" % x for x in Kt)))
    print("   bounds: K(t) <= 1/(t+1) -> %s ;  all K(t)>=0 : %s"
          % (" ".join("%.4f" % (1.0 / (t + 1)) for t in range(Lt)),
             bool(np.all(Kt >= -1e-9))))

print("\n=== verdicts ===")
ok_ratio = all(res[b]["ratio"] <= 1.0 + 3e-3 for b in BETAS)
ok_top = all(res[b]["top"] <= 1.0 + 5e-2 for b in BETAS)
ok_kt = all(np.all(res[b]["Kt"] <= 1.0 / (np.arange(Lt) + 1) + 1e-6) for b in BETAS)
print("sum-rule ratio Var(sum q)/N_P <= 1 for all beta :", ok_ratio)
print("chi_top <= 1 for all beta                       :", ok_top)
print("K(t) <= 1/(t+1) for all beta                    :", ok_kt)
print("elapsed %.1fs" % (time.time() - t0))
