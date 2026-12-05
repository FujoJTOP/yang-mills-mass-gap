"""Strong-coupling check of rho(beta) = K(1)/K(0)   (C3B-M3-UP §7.2 numerics).

Lattice: L_s=2 spatial, L_t=8.  K(t) is the zero-spatial-momentum plaquette correlator
(CF430 §1): K(t) = sum_{spatial y} Cov(q_P(0,0), q_P(t,y)).

Outputs per beta: K(0), K(1), rho, jackknife errors, sign test, and the least-squares
log rho vs log beta fit (plus the per-sample noise level to expose the detectability
wall in the strong-coupling region).
"""
import os, time, json
import numpy as np

t0 = time.time()
def guard(lim=200):
    if time.time() - t0 > lim:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)

Ls, LT, D, DS = 2, 8, 4, 3
L = (Ls, Ls, Ls, LT)
print("=== DIMENSION GATE (CLAUDE.md 7.7) ===")
print("[1] NL_space  = d_s*L^d_s        = %d" % (DS * Ls ** DS))
print("[2] len(plaq) = C(d_s,2)*L^d_s   = %d   (SPATIAL only)" % (3 * Ls ** DS))
print("[3] len(tp)   = d_s*L^d_s        = %d" % (DS * Ls ** DS))
print("[4] d*L^d     = 4*%d^4          = %d   (2^4 lattice; actual 2^3x8 -> %d links, not exponentiated)"
      % (Ls, 4 * Ls ** 4, D * Ls ** 3 * LT))
EST = 0.40e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

BETAS = [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]
NMEAS = int(os.environ.get("RHO_N", "1200"))
NBURN = int(os.environ.get("RHO_BURN", "80"))
NB = 40
print("\n[feasibility] %d betas x (burn %d + %d meas) = %d sweeps on L=(2,2,2,8)"
      % (len(BETAS), NBURN, NMEAS, len(BETAS) * (NBURN + NMEAS)))
print("               at ~13 ms/sweep (scaled from the measured 9.7 ms at L_t=6) -> ~%.0f s"
      % (len(BETAS) * (NBURN + NMEAS) * 0.013))

def qmul(a, b):
    a0 = a[..., 0]; av = a[..., 1:]; b0 = b[..., 0]; bv = b[..., 1:]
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
def staples_analytic(mu):
    K = np.zeros(L + (4,))
    for nu in range(D):
        if nu == mu:
            continue
        M1 = qmul(qmul(shift(U[nu], mu, 1), qconj(shift(U[mu], nu, 1))), qconj(U[nu]))
        w_nu = shift(U[nu], nu, -1); w_mu = shift(U[mu], nu, -1)
        M2 = qmul(qmul(qconj(w_nu), w_mu), shift(w_nu, mu, 1))
        K = K + qconj(M1) + M2
    return K
CG = np.linspace(-1.0, 1.0, 401); SQ = np.sqrt(np.maximum(1.0 - CG ** 2, 1e-300))
def heatbath_sample(K, beta):
    flatK = K.reshape(-1, 4)
    kmag = np.linalg.norm(flatK, axis=-1)
    a = beta * kmag
    logp = a[:, None] * CG[None, :] + np.log(SQ)[None, :]
    logp -= logp.max(axis=1, keepdims=True)
    p = np.exp(logp); cdf = np.cumsum(p, axis=1); cdf /= cdf[:, -1:]
    r = np.random.rand(flatK.shape[0])
    idx = np.clip((cdf < r[:, None]).sum(axis=1), 0, CG.size - 1)
    c = CG[idx]; s = np.sqrt(np.maximum(1.0 - c ** 2, 0.0))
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
    return (c[:, None] * kh + s[:, None] * w).reshape(K.shape)

U = [randq(L) for _ in range(D)]
PAR = ((np.indices(L).sum(axis=0)) % 2).astype(bool)
def sweep(beta):
    for par in (0, 1):
        mask = (PAR == bool(par))
        for mu in range(D):
            U[mu][mask] = heatbath_sample(staples_analytic(mu)[mask], beta)
            guard()

OFFS = [(dx, dy, dz) for dx in range(Ls) for dy in range(Ls) for dz in range(Ls)]
def measure():
    Q = qP_all()[0]                      # (Ls,Ls,Ls,LT) spatial plane (0,1)
    S0 = 0.0; S1 = 0.0
    B1 = np.roll(Q, -1, axis=3)
    for dx, dy, dz in OFFS:
        S0 += float((Q * np.roll(Q, (-dx, -dy, -dz), axis=(0, 1, 2))).mean())
        S1 += float((Q * np.roll(B1, (-dx, -dy, -dz), axis=(0, 1, 2))).mean())
    return S0, S1, float(Q.mean())

def fit(x, y):
    x = np.asarray(x); y = np.asarray(y)
    A = np.vstack([x, np.ones_like(x)]).T
    sol, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ sol
    ss_res = float(((y - pred) ** 2).sum()); ss_tot = float(((y - y.mean()) ** 2).sum())
    return float(sol[0]), float(sol[1]), (1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan"))

rows = []
print("\n=== rho(beta) ===")
print("%-6s %12s %12s %12s %10s %8s %10s" % ("beta", "K(0)", "K(1)", "rho", "e_rho", "rho/sig", "noise(q^2)"))
for beta in BETAS:
    U[:] = [randq(L) for _ in range(D)]
    for _ in range(NBURN):
        sweep(beta)
    S0s = np.empty(NMEAS); S1s = np.empty(NMEAS); Ms = np.empty(NMEAS)
    for i in range(NMEAS):
        sweep(beta)
        a0, a1, mm = measure()
        S0s[i] = a0; S1s[i] = a1; Ms[i] = mm
        if i % 200 == 0:
            guard()
    def rho_of(sel):
        S0 = S0s[sel].mean(); S1 = S1s[sel].mean(); m = Ms[sel].mean()
        K0 = S0 - len(OFFS) * m * m
        K1 = S1 - len(OFFS) * m * m
        return K0, K1
    K0, K1 = rho_of(slice(None))
    rho = K1 / K0 if K0 != 0 else np.nan
    blocks = np.array_split(np.arange(NMEAS), NB)
    jk = []
    for b in range(NB):
        keep = np.concatenate([blocks[i] for i in range(NB) if i != b])
        k0, k1 = rho_of(keep)
        jk.append(k1 / k0 if k0 != 0 else np.nan)
    jk = np.array(jk)
    er = float(np.sqrt((NB - 1.0) / NB * ((jk - jk.mean()) ** 2).sum()))
    noise = float(np.std(S1s))
    rows.append(dict(beta=beta, K0=float(K0), K1=float(K1), rho=float(rho), e_rho=er,
                     nsig=float(rho / er) if er > 0 else np.nan, noise=noise, N=NMEAS))
    print("%-6.2f %12.4e %12.4e %12.4e %10.2e %8.2f %10.3e"
          % (beta, K0, K1, rho, er, rho / er if er > 0 else np.nan, noise), flush=True)

pos = [r for r in rows if r["rho"] > 0]
allpos = len(pos) == len(rows)
print("\n[sign] rho > 0 at %d/%d betas ; strictly positive for ALL listed betas: %s"
      % (len(pos), len(rows), allpos))
res = [r for r in rows if abs(r["nsig"]) > 2.0 and r["rho"] > 0 and r["beta"] > 0]
if len(res) >= 3:
    sl, ic, r2 = fit(np.log([r["beta"] for r in res]), np.log([r["rho"] for r in res]))
    print("[fit] log rho vs log beta on %d resolvable betas (%s): slope = %.3f (R^2 = %.4f)"
          % (len(res), ",".join("%.2f" % r["beta"] for r in res), sl, r2))
else:
    sl = ic = r2 = float("nan")
    print("[fit] not enough resolvable betas (|rho| > 2 sigma): %d" % len(res))
print("[detectability] per-sample std of the K(1) estimator = %.3e ; sigma(rho) at N=%d = %.2e"
      % (rows[0]["noise"], NMEAS, rows[0]["e_rho"]))
print("                to resolve rho ~ %.1e at 3 sigma one needs N ~ %.1e samples"
      % (rows[0]["rho"], (3 * rows[0]["noise"] / max(rows[0]["rho"], 1e-12)) ** 2))

with open("research/cf/_c3b_m3up_rho.json", "w") as fh:
    json.dump(dict(rows=rows, slope=sl, intercept=ic, R2=r2, N=NMEAS, Ls=Ls, Lt=LT,
                   all_positive=allpos), fh, indent=1)
print("\n[written] research/cf/_c3b_m3up_rho.json\n[DONE %.1fs]" % (time.time() - t0))
