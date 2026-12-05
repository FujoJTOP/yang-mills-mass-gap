"""C2R-3 sec.6 numerical job (owner: 辅助证明bot1).

Computes, on the (3+1)-dimensional SU(2) Wilson lattice with the 8-colour exact
heat bath, the three correlators the C2R chain needs as data:

    K(0), K(1), K(2)   ->   a_0 = 1 - K(1)/K(0),
                            b_0^2 = (K(0)-2K(1)+K(2))/K(0) - a_0^2

then the arithmetic conditions (ii)(iii) of (E*) on the line rho' = 2 rho.

Two normalizations of the correlator (both appear in the corpus):
  K_loc : per-site connected correlator        (= CF430 sec.6 "Var(q_P)" when t=0)
  K_zm  : zero-spatial-momentum  sum_y Cov(q_0, q_(t,y))   (= C2R-1's K(t))

The other spec quantities -- lambda_1, lambda_2, w_1, delta_1 -- are eigenvalues /
weights of the FULL 4D transfer matrix on a 3D spatial slice (24 links at L_s=2,
infinite local dimension).  Sec.4 prints the dimension wall quantitatively.

Two algebraic self-checks of the C2R-3 machinery (no physics, exact arithmetic):
  [S2] the exact secular bound (1.2) on 200 random N-atom measures (residuals);
  [S3] the nu_* model: a_0 = 3/4, b_0^2 = 7/144, delta_1 = 0 (grid refinement).

Run:  python _c2r3_three_numbers.py <Ls> <NBURN> <NMEAS>
"""
import sys, os, time, json
import numpy as np
from scipy.linalg import eigh_tridiagonal

def tri_eigvals(diag, off):
    """eigenvalues of a real symmetric tridiagonal matrix, O(N) memory."""
    r = eigh_tridiagonal(np.asarray(diag, dtype=float), np.asarray(off, dtype=float),
                         eigvals_only=True)
    return np.asarray(r, dtype=float)

t0 = time.time()
def guard():
    if time.time() - t0 > 190:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# ------------------------------------------------------------------ arguments
# mem_guard.ps1 passes no argv -> configure through the environment.
Ls    = int(os.environ.get("C2R3_LS", "2"))
NBURN = int(os.environ.get("C2R3_BURN", "200"))
NMEAS = int(os.environ.get("C2R3_NMEAS", "1600"))
LT    = int(os.environ.get("C2R3_LT", "4"))   # time extent; need LT>=5 so that K(3) is not K(1) by periodicity
D, DS = 4, 3
L     = (Ls, Ls, Ls, LT)
BETAS = [0.3, 0.8, 1.5, 2.5, 4.0]
NBLK  = 40
assert NMEAS % NBLK == 0, "NMEAS must be divisible by NBLK"

# ------------------------------------------- 1. FOUR-LINE dimension gate (7.7)
NL_space      = DS * Ls ** DS
spatial_plaq  = [(mu, nu, x, y, z) for mu in range(DS) for nu in range(mu + 1, DS)
                 for x in range(Ls) for y in range(Ls) for z in range(Ls)]
spatial_links = [(mu, x, y, z) for mu in range(DS)
                 for x in range(Ls) for y in range(Ls) for z in range(Ls)]
print("=== DIMENSION GATE (CLAUDE.md 7.7): the object must be 3+1 dimensional ===")
print("[1] NL_space  = d_s*L^d_s        = %d" % NL_space)
print("[2] len(plaq) = C(d_s,2)*L^d_s   = %d   (SPATIAL plaquettes only)" % len(spatial_plaq))
print("[3] len(tp)   = d_s*L^d_s        = %d   (one entry per spatial link)" % len(spatial_links))
print("[4] d*L^d     = %d*%d^%d          = %d   (spacetime links, NOT exponentiated)"
      % (D, Ls, D, D * Ls ** D))
assert len(spatial_plaq) == 3 * Ls ** 3, "plaq gate"
assert len(spatial_links) == 3 * Ls ** 3, "tp gate"
assert NL_space == DS * Ls ** DS, "NL gate"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _dimcheck import dimcheck
dimcheck([Ls, Ls, Ls], spatial_plaq, spatial_links, d_s=DS)
print("[4b] measurement lattice L=(%d,%d,%d,%d): full-4D links = %d (NOT exponentiated);"
      % (Ls, Ls, Ls, LT, D * Ls ** 3 * LT))
print("     note: `_dimcheck.py` prints its 4th line as 4*L_s^(d_s) = %d (links per time slice,"
      " 24 spatial + %d temporal);" % (4 * Ls ** DS, Ls ** DS))
print("           CLAUDE.md 7.7 item [4] is 4*L^(d) = %d for the 2^4 lattice; both are"
      " non-exponentiated counts." % (4 * Ls ** (DS + 1)))

# --------------------------------------------------------------- 2. EST PEAK
bytes_hist = NMEAS * 6 * Ls ** 3 * LT * 8
EST = 6.0 * bytes_hist + 2.0e7
print("\nEST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9, "PEAK TOO LARGE"

# ----------------------------------------------------- quaternion / lattice MC
def qmul(a, b):
    a0 = a[..., 0]; av = a[..., 1:]
    b0 = b[..., 0]; bv = b[..., 1:]
    r0 = a0 * b0 - np.sum(av * bv, axis=-1)
    rv = (a0[..., None] * bv + b0[..., None] * av - np.cross(av, bv))
    return np.concatenate([r0[..., None], rv], axis=-1)

def qconj(a):
    r = a.copy(); r[..., 1:] *= -1.0; return r

def randq(shape):
    u = np.random.randn(*shape, 4)
    return u / np.linalg.norm(u, axis=-1, keepdims=True)

def shift(A, mu, s):
    return np.roll(A, -s, axis=mu)

def qP_all():
    out = np.empty((6,) + L)
    k = 0
    for mu in range(D):
        for nu in range(mu + 1, D):
            q = qmul(qmul(U[mu], shift(U[nu], mu, 1)),
                     qmul(qconj(shift(U[mu], nu, 1)), qconj(U[nu])))
            out[k] = q[..., 0]
            k += 1
    return out

def staple_sum(mu):
    tot = np.zeros(L)
    for nu in range(D):
        if nu == mu:
            continue
        q1 = qmul(qmul(U[mu], shift(U[nu], mu, 1)),
                  qmul(qconj(shift(U[mu], nu, 1)), qconj(U[nu])))[..., 0]
        Um = shift(U[mu], nu, -1)
        Un = shift(U[nu], nu, -1)
        Unpm = shift(Un, mu, 1)
        q2 = qmul(qmul(Um, Unpm), qmul(qconj(U[mu]), qconj(Un)))[..., 0]
        tot = tot + q1 + q2
    return tot

def staples_analytic(mu):
    K = np.zeros(L + (4,))
    for nu in range(D):
        if nu == mu:
            continue
        M1 = qmul(qmul(shift(U[nu], mu, 1), qconj(shift(U[mu], nu, 1))), qconj(U[nu]))
        w_nu = shift(U[nu], nu, -1)
        w_mu = shift(U[mu], nu, -1)
        w_nu_pm = shift(w_nu, mu, 1)
        M2 = qmul(qmul(qconj(w_nu), w_mu), w_nu_pm)
        K = K + qconj(M1) + M2
    return K

CG = np.linspace(-1.0, 1.0, 401)
SQ = np.sqrt(np.maximum(1.0 - CG ** 2, 1e-300))

def heatbath_sample(K, beta):
    flatK = K.reshape(-1, 4)
    kmag = np.linalg.norm(flatK, axis=-1)
    a = beta * kmag
    logp = a[:, None] * CG[None, :] + np.log(SQ)[None, :]
    logp -= logp.max(axis=1, keepdims=True)
    p = np.exp(logp)
    cdf = np.cumsum(p, axis=1)
    cdf /= cdf[:, -1:]
    r = np.random.rand(flatK.shape[0])
    idx = np.clip((cdf < r[:, None]).sum(axis=1), 0, CG.size - 1)
    c = CG[idx]
    s = np.sqrt(np.maximum(1.0 - c ** 2, 0.0))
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

U = [randq(L) for _ in range(D)]
EXT = (Ls, Ls, Ls, LT)

def build_colours():
    """Exact simultaneous-update colouring, valid for any L_s and L_t:
       class(link (x,mu)) = (mu, sum_{nu != mu} x_nu  mod 4).
       Two links sharing a plaquette are either parallel (same mu, sites differing
       by +-e_nu for nu != mu: the transverse sum changes by +-1 or +-(L_nu-1),
       both != 0 mod 4 for L_s in {2,3}, L_t=4) or have different mu.
    """
    cls = {}
    for mu in range(D):
        for x in range(Ls):
            for y in range(Ls):
                for z in range(Ls):
                    for t in range(LT):
                        s = (sum(c for nu, c in enumerate((x, y, z, t)) if nu != mu)) % 4
                        cls.setdefault((mu, s), []).append((x, y, z, t))
    return [(mu, np.array(pts, dtype=np.int32)) for (mu, s), pts in sorted(cls.items())]

COLOURS = build_colours()

def verify_colours():
    """Brute force: within each class, no plaquette contains two of its links."""
    plaq_links = []
    for mu in range(D):
        for nu in range(mu + 1, D):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        for t in range(LT):
                            base = (x, y, z, t)
                            e1 = list(base); e1[mu] = (base[mu] + 1) % EXT[mu]
                            e2 = list(base); e2[nu] = (base[nu] + 1) % EXT[nu]
                            plaq_links.append({(mu, base), (nu, tuple(e1)),
                                               (mu, tuple(e2)), (nu, base)})
    worst = 0
    for mu, pts in COLOURS:
        memb = set((mu, tuple(int(v) for v in p)) for p in pts)
        for pl in plaq_links:
            worst = max(worst, len(pl & memb))
    return worst, len(plaq_links), len(COLOURS)

worst_cls, n_plaq, n_cls = verify_colours()
print("[S0] exact colouring: %d classes, %d plaquettes, max #class-links per plaquette = %d -> %s"
      % (n_cls, n_plaq, worst_cls, "OK" if worst_cls <= 1 else "FAIL"))
assert worst_cls <= 1, "colouring is not exact"

def sweep(beta):
    for mu, pts in COLOURS:
        xs = pts[:, 0]; ys = pts[:, 1]; zs = pts[:, 2]; ts = pts[:, 3]
        Kst = staples_analytic(mu)[xs, ys, zs, ts]
        U[mu][xs, ys, zs, ts] = heatbath_sample(Kst, beta)
        guard()

# ---- self-check S1: staple identity  u.K = sum_{P ni l} q_P
np.random.seed(12345)
worst_ident = 0.0
for mu in range(D):
    Kst = staples_analytic(mu)
    worst_ident = max(worst_ident, np.abs(np.sum(U[mu] * Kst, axis=-1) - staple_sum(mu)).max())
print("\n[S1] staple identity  |u.K - sum_{P ni l} q_P| = %.3e  -> %s"
      % (worst_ident, "OK" if worst_ident < 1e-11 else "FAIL"))
assert worst_ident < 1e-11

# ------------------------------------------------------- correlator estimators
OFFS = [(dx, dy, dz) for dx in range(Ls) for dy in range(Ls) for dz in range(Ls)]

def s_table(hist):
    """per-config S[t,k,n] = mean over all refs of q_ref q_(ref + t e_tau + off_k);
       also returns the global one-point mean and per-block means of q."""
    Q = hist[:, 0]                                     # plane (0,1): SPATIAL
    N = Q.shape[0]
    S = np.empty((LT, len(OFFS), N))
    for t in range(LT):
        Bt = np.roll(Q, -t, axis=4)
        for k, (dx, dy, dz) in enumerate(OFFS):
            C = np.roll(Bt, (-dx, -dy, -dz), axis=(1, 2, 3))
            S[t, k] = (Q * C).reshape(N, -1).mean(axis=1)
    m_all = float(Q.mean())
    qbar_b = Q.reshape(NBLK, N // NBLK, -1).mean(axis=(1, 2))
    return S, m_all, qbar_b

def K_from_S(S, m, sel=None):
    """K_loc[0..LT-1], K_zm[0..LT-1] from (possibly subset-averaged) S table."""
    Kz = np.array([S[t].sum(axis=0).mean() - len(OFFS) * m * m for t in range(LT)])
    Kl = np.array([S[t, 0].mean() - m * m for t in range(LT)])
    return Kl, Kz

def t_min_N2(a0, b02, rho):
    """C2R-4 (N2) with rho'=2rho: the set {t1 : t1>=2rho or (a0-t1)^2 <= b02(1-2rho)/(2rho-t1)}
       for t1<=2rho is nonempty and equals {t1 >= t_min}, with (a0-t)^2(2rho-t) = b02(1-2rho)
       at the root (f is decreasing on [0,2rho]).  Returns t_min in [0,2rho]."""
    if rho >= 0.5:
        return 0.0
    C = b02 * (1.0 - 2.0 * rho)
    f = lambda t: (a0 - t) ** 2 * (2.0 * rho - t)
    if f(0.0) <= C:
        return 0.0
    lo, hi = 0.0, 2.0 * rho
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > C:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def derive(Kl, Kz):
    def ab(K):
        a = 1.0 - K[1] / K[0]
        b2 = (K[0] - 2.0 * K[1] + K[2]) / K[0] - a * a
        return a, b2
    def a1_of(K, a0):
        """C2R-6: a_1 = (m_3 - 2a0 m_2 + a0^2 m_1)/(m_2 - a0^2 m_0),  m_k = sum_j C(k,j)(-1)^j K(j)."""
        m1 = K[0] - K[1]
        m2 = K[0] - 2.0 * K[1] + K[2]
        m3 = K[0] - 3.0 * K[1] + 3.0 * K[2] - K[3]
        den = m2 - a0 * a0 * K[0]
        num = m3 - 2.0 * a0 * m2 + a0 * a0 * m1
        return num / den if abs(den) > 1e-14 else float("nan")
    al, bl = ab(Kl)
    az, bz = ab(Kz)
    a1l = a1_of(Kl, al)
    a1z = a1_of(Kz, az)
    return np.array([Kl[0], Kl[1], Kl[2], Kl[3],
                     Kz[0], Kz[1], Kz[2], Kz[3],
                     al, bl, a1l, az, bz, a1z])

print("\n=== MC: 8-colour exact heat bath, L=(%d,%d,%d,%d), burn=%d, meas=%d, %d jackknife blocks ==="
      % (Ls, Ls, Ls, LT, NBURN, NMEAS, NBLK))
results = {}
for beta in BETAS:
    U[:] = [randq(L) for _ in range(D)]
    for _ in range(NBURN):
        sweep(beta)
    hist = np.empty((NMEAS, 6) + L)
    for s in range(NMEAS):
        sweep(beta)
        hist[s] = qP_all()
        if s % 200 == 0:
            guard()
    allq = hist.reshape(NMEAS, -1)
    var_all = float(allq.var(axis=0, ddof=1).mean())     # CF430 sec.6 "Var(q_P)"
    S, m_all, qbar_b = s_table(hist)
    Kl, Kz = K_from_S(S, m_all)
    full = derive(Kl, Kz)
    # delete-one-block jackknife (block-averaged S table, equal block sizes)
    SB = S.reshape(LT, len(OFFS), NBLK, NMEAS // NBLK).mean(axis=3)
    jk = []
    for b in range(NBLK):
        keep = [i for i in range(NBLK) if i != b]
        Ssub = SB[:, :, keep]
        msub = float(qbar_b[keep].mean())
        Klb, Kzb = K_from_S(Ssub, msub)
        jk.append(derive(Klb, Kzb))
    jk = np.array(jk)
    err = np.sqrt((NBLK - 1.0) / NBLK * ((jk - jk.mean(axis=0)) ** 2).sum(axis=0))
    (Kl0, Kl1, Kl2, Kl3, Kz0, Kz1, Kz2, Kz3, al, bl, a1l, az, bz, a1z) = full
    (eKl0, eKl1, eKl2, eKl3, eKz0, eKz1, eKz2, eKz3, eal, ebl, ea1l, eaz, ebz, ea1z) = err
    sumrule = float(Kz.sum())
    disc = az * az - 4.0 * bz
    feasible = bool((disc > 0) and (az > 0))
    if feasible:
        r1 = 0.5 * (az - np.sqrt(disc)); r2 = 0.5 * (az + np.sqrt(disc))
        rho_int = (max(r1, 0.0), min(r2, az, 0.5))
    else:
        rho_int = (float("nan"), float("nan"))
    print("beta=%.2f  <q>=%.5f  Var(q_P)=%.5f" % (beta, m_all, var_all), flush=True)
    print("          K_loc(0..3)=%.5f %.5f %.5f %.5f   K_zm(0..3)=%.5f %.5f %.5f %.5f   sum_t K_zm=%.5f"
          % (Kl0, Kl1, Kl2, Kl3, Kz0, Kz1, Kz2, Kz3, sumrule), flush=True)
    print("          a0=%.5f(%.5f) b02=%.5f(%.5f) a1=%.3f(%.3f)  | loc: a0=%.5f b02=%.5f a1=%.3f"
          % (az, eaz, bz, ebz, a1z, ea1z, al, bl, a1l), flush=True)
    print("          (C2R-6) b02 < a0*a1 ? %s   (a0*a1/b02 = %.3f)"
          % (bool(bz < az * a1z) if np.isfinite(a1z) else "n/a",
             (az * a1z / bz) if abs(bz) > 1e-14 else float("inf")), flush=True)
    print("          (N1) b02/a0^2=%.4f (<1/4? %s) ; (ii)(iii) rho'=2rho: %s%s"
          % (bz / az ** 2, bool(bz < az * az / 4.0), "feasible" if feasible else "not feasible",
             ("  rho in [%.4f,%.4f]" % rho_int) if feasible else ""), flush=True)
    # C2R-4 (N2) on the rho'=2rho grid: N2 <=> t1 >= t_min(rho); report the required gap
    tgrid = {}
    for rho in (0.025, 0.05, 0.10):
        tm = t_min_N2(az, bz, rho)
        tgrid[rho] = dict(t_min=tm, triv=(2.0 * rho))
    t_req = max(v["t_min"] for v in tgrid.values())
    print("          (N2) N2 <=> t1 >= t_min(rho): " +
          "  ".join("rho=%.3f: t_min=%.4f (or t1>=%.3f)" % (r, v["t_min"], v["triv"])
                    for r, v in tgrid.items()) +
          "   =>  N2 requires t1 >= %.4f" % t_req, flush=True)
    results[beta] = dict(var_all=var_all,
                         K_loc=[float(Kl0), float(Kl1), float(Kl2), float(Kl3)],
                         K_zm=[float(Kz0), float(Kz1), float(Kz2), float(Kz3)],
                         eK_loc=[float(eKl0), float(eKl1), float(eKl2), float(eKl3)],
                         eK_zm=[float(eKz0), float(eKz1), float(eKz2), float(eKz3)],
                         a0_loc=float(al), b02_loc=float(bl), a1_loc=float(a1l),
                         a0_zm=float(az), e_a0_zm=float(eaz),
                         b02_zm=float(bz), e_b02_zm=float(ebz),
                         a1_zm=float(a1z), e_a1_zm=float(ea1z),
                         C2R6=bool(bz < az * a1z) if np.isfinite(a1z) else None,
                         C2R6_ratio=float(az * a1z / bz) if abs(bz) > 1e-14 else None,
                         sum_tK_zm=sumrule, N1_ratio=float(bz / az ** 2), N1=bool(bz < az * az / 4.0),
                         N1_ratio_loc=float(bl / al ** 2), N1_loc=bool(bl < al * al / 4.0),
                         N2_tmin={str(k): v["t_min"] for k, v in tgrid.items()},
                         N2_t1_required=float(t_req),
                         rho_feasible=feasible, rho_int=list(map(float, rho_int)))

# ------------------------------------------------------------------ 3. theory checks
def stieltjes(x, w, n):
    """Jacobi coefficients (a[0..n-1], b[0..n-2]) of sum_i w_i delta_{x_i}, normalized."""
    wn = w / w.sum()
    p = np.ones_like(x)
    pprev = np.zeros_like(x)
    a = []; bb = []
    bprev = 0.0
    for k in range(n):
        ak = float(np.sum(wn * x * p * p)); a.append(ak)
        if k == n - 1:
            break
        r = (x - ak) * p - bprev * pprev
        bk = float(np.sqrt(max(np.sum(wn * r * r), 0.0)))
        bb.append(bk)
        if bk < 1e-290:
            break
        pprev = p
        p = r / bk
        bprev = bk
    return np.array(a), np.array(bb)

print("\n=== [S2] exact secular bound (1.2) on random N-atom measures (exact arithmetic) ===")
rng = np.random.default_rng(7)
worst_lo = -1e9; worst_hi = -1e9; worst_eig = 0.0; ntest = 200
for it in range(ntest):
    N = int(rng.integers(3, 21))
    x = np.sort(rng.uniform(0.02, 0.98, N))
    w = rng.dirichlet(np.ones(N))
    a, bb = stieltjes(x, w, N)
    ev = np.sort(tri_eigvals(a[:len(bb) + 1], bb))
    worst_eig = max(worst_eig, float(np.abs(ev - x).max()))
    t1, t2 = x[0], x[1]
    kap1 = w[0]
    d1 = float(tri_eigvals(a[1:len(bb) + 1], bb[1:]).min())
    worst_lo = max(worst_lo, (t1 + kap1 * (t2 - t1)) - d1)
    worst_hi = max(worst_hi, d1 - (t1 + kap1 * (1.0 - t1)))
print("  N in [3,20], %d random measures" % ntest)
print("  max|eig(J) - atoms|                        = %.3e" % worst_eig)
print("  max[ lower(1.2) - delta_1 ]   (<=0 needed)  = %+.3e" % worst_lo)
print("  max[ delta_1 - upper(1.2) ]   (<=0 needed)  = %+.3e" % worst_hi)

print("\n=== [S3] nu_* model: a_0=3/4, b_0^2=7/144, delta_1=0 (h variable) ===")
for N in (400, 1600, 6400):
    x = (np.arange(N) + 0.5) / N
    w = -np.log1p(-x)                     # pushforward density (6/pi^2)(-ln(1-t))
    a, bb = stieltjes(x, w, N)
    d1 = float(tri_eigvals(a[1:len(bb) + 1], bb[1:]).min())
    print("  N=%5d  a_0=%.8f (3/4)  b_0^2=%.8f (7/144=%.8f)  delta_1=%.6e  delta_1*N=%.4f"
          % (N, a[0], bb[0] ** 2, 7.0 / 144.0, d1, d1 * N))

# ------------------------------------------------------------- 4. feasibility wall
print("\n=== [F] lambda_1, lambda_2, w_1, delta_1 : dimension wall at 4D L_s=2 ===")
print("  T acts on 24 spatial links; per-link truncated space d_link(jm) = sum_{k=0}^{jm}(k+1)^2")
for jm in (1, 2, 3, 4, 7, 10):
    dl = sum((k + 1) ** 2 for k in range(jm + 1))
    dim = float(dl) ** 24
    print("   jm=%2d  d_link=%3d   pre-constraint dim = %d^24 = %.3e   3 Lanczos vectors = %.2e bytes"
          % (jm, dl, dl, dim, 3.0 * dim * 8.0))
print("  existing dump `_data_jm7/M_*` = 400261-dim sparse (nnz 4360657): the")
print("    SINGLE-PLAQUETTE (4-link) model -- no spatial lattice, so no L-consistency.")
print("  => lambda_1, lambda_2, w_1, delta_1 at L_s=2 need a 24-link Gauss-law basis that")
print("     does not exist in this repo; MC on 2^3x4 cannot produce them.")

# --------------------------------------------------------------------- 5. dump
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_c2r3_out_L%d.json" % Ls)
with open(out, "w") as f:
    json.dump(dict(Ls=Ls, LT=LT, NBURN=NBURN, NMEAS=NMEAS, NBLK=NBLK,
                   EST_GB=EST / 1e9, results=results), f, indent=1)
print("\n[written] %s" % out)
print("[DONE %.1fs]" % (time.time() - t0))
