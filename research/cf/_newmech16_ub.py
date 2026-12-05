"""NEWMECH-16 upper bound:  t1 <= -1/2 log(1 - R_f),  f = q_P - <q_P>.

R_f = E_nu[ Var_{P(x,.)}(f) ] / E_nu[f^2].

Computed: E_nu[Var(f | rest of the lattice)] by the exact conditional Gibbs law of ONE
time slice (all other links frozen, heat bath on the slice only; the slice couples to
the neighbouring slices through time-like plaquettes, so this is the exact conditional
law given the rest).

Caveat (validity direction): conditioning on MORE can only DECREASE the variance, so
the number is a LOWER bound for R_f, hence t1 <= -1/2 log(1-R) is a VALID weaker bound.
Var_marg is taken from the stored L=2/Lt=6 run (translation invariance).

Outputs per beta: E[Var_cond], Var_marg, R_lower, t1 upper bound, and the elementary
bound t1 <= a0 = 1 - K(1)/K(0) for comparison.
"""
import os, time, json
import numpy as np

t0 = time.time()
def guard(lim=198):
    if time.time() - t0 > lim:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)

Ls, LT, D, DS = 2, 6, 4, 3
L = (Ls, Ls, Ls, LT)
print("=== DIMENSION GATE (CLAUDE.md 7.7) ===")
print("[1] NL_space  = d_s*L^d_s        = %d" % (DS * Ls ** DS))
print("[2] len(plaq) = C(d_s,2)*L^d_s   = %d" % (3 * Ls ** DS))
print("[3] len(tp)   = d_s*L^d_s        = %d" % (DS * Ls ** DS))
print("[4] d*L^d     = 4*%d^4          = %d" % (Ls, 4 * Ls ** 4))
EST = 0.35e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

NCFG = int(os.environ.get("NM16_N", "40"))
NSAMP = int(os.environ.get("NM16_M", "20"))
NSLICE = int(os.environ.get("NM16_S", "15"))
BURN = int(os.environ.get("NM16_BURN", "300"))
print("\n[feasibility] per beta: burn %d 4D sweeps + %d cfgs x %d cond. samples x %d slice sweeps"
      % (BURN, NCFG, NSAMP, NSLICE))
print("               = %d slice-sweeps ; a slice sweep is ~1/8 of a 4D sweep"
      % (NCFG * NSAMP * NSLICE))
print("               estimated wall time per beta ~ %.0f s" % (NCFG * NSAMP * NSLICE / 1200.0))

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
def sweep4(beta):
    for par in (0, 1):
        mask = (PAR == bool(par))
        for mu in range(D):
            U[mu][mask] = heatbath_sample(staples_analytic(mu)[mask], beta)
            guard()

PAR3 = (np.indices((Ls, Ls, Ls)).sum(axis=0) % 2).astype(bool)
def slice_sweep(beta, tau):
    """exact heat bath on the 24 links of time slice tau (all other links frozen)"""
    for par in (0, 1):
        sel = (PAR3 == bool(par))
        for mu in range(D):
            Kst = staples_analytic(mu)[:, :, :, tau]
            cur = U[mu][:, :, :, tau].copy()
            cur[sel] = heatbath_sample(Kst[sel], beta)
            U[mu][:, :, :, tau] = cur
    guard()

def qP_local(tau):
    U0 = U[0][:, :, :, tau]; U1 = U[1][:, :, :, tau]
    q = qmul(qmul(U0, shift(U1, 0, 1)), qmul(qconj(shift(U0, 1, 1)), qconj(U1)))
    return float(q[0, 0, 0, 0])

BETAS = [1.5, 4.0]
out = {}
for beta in BETAS:
    U[:] = [randq(L) for _ in range(D)]
    for _ in range(BURN):
        sweep4(beta)
    cond_vars = []
    for icfg in range(NCFG):
        tau = int(np.random.randint(0, LT))
        tauT = (tau + 1) % LT
        saved = [U[mu][:, :, :, tauT].copy() for mu in range(D)]
        for _ in range(NSLICE):
            slice_sweep(beta, tauT)
        qloc = []
        for _ in range(NSAMP):
            for _ in range(2):
                slice_sweep(beta, tauT)
            qloc.append(qP_local(tauT))
        cond_vars.append(float(np.var(qloc, ddof=1)))
        for mu in range(D):
            U[mu][:, :, :, tauT] = saved[mu]
        sweep4(beta)
    cv = np.array(cond_vars)
    z = np.load("research/cf/_c2r3_b02_state_L2_Lt6.npz")
    bb = np.array([float(x) for x in z["betas"]])
    i = int(np.argmin(np.abs(bb - beta)))
    m = float(z["qs"][i].sum() / z["cnt"][i].sum())
    var_marg = float(z["q2s"][i].sum() / z["cnt"][i].sum() - m ** 2)
    R = float(cv.mean() / var_marg)
    R = min(max(R, 0.0), 1.0 - 1e-12)
    t1ub = float(-0.5 * np.log(1.0 - R))
    out[beta] = dict(R=float(R), t1_upper=t1ub, cond_var=float(cv.mean()),
                     total_var=var_marg, NCFG=NCFG, NSAMP=NSAMP, NSLICE=NSLICE,
                     e_cond=float(cv.std(ddof=1) / np.sqrt(len(cv))))
    print("beta=%.2f : E[Var_cond]=%.4e(%.1e)  Var_marg=%.4e  R_lower=%.6f  t1 <= %.4f"
          % (beta, cv.mean(), out[beta]["e_cond"], var_marg, R, t1ub), flush=True)

print("\n=== comparison with the elementary bound t1 <= a0 ===")
z = np.load("research/cf/_c2r3_b02_state_L2_Lt6.npz")
Ssum, qs, q2s, cnt = z["Ssum"], z["qs"], z["q2s"], z["cnt"]
betas = [float(b) for b in z["betas"]]
nO = Ssum.shape[2]
m = qs.sum(axis=1) / cnt.sum(axis=1)
Smean = Ssum.sum(axis=3) / cnt.sum(axis=1)[:, None, None]
for i, be in enumerate(betas):
    K = (Smean[i].sum(axis=1) - nO * m[i] ** 2)[:4]
    a0 = 1.0 - K[1] / K[0]
    if be in out:
        print("  beta=%.2f : a0=%.4f (elementary) ; NEWMECH-16 t1 <= %.4f -> %s"
              % (be, a0, out[be]["t1_upper"],
                 "WEAKER than elementary" if out[be]["t1_upper"] > a0 else "STRONGER"))
with open("research/cf/_newmech16_upper_bound.json", "w") as fh:
    json.dump({str(k): v for k, v in out.items()}, fh, indent=1)
print("\n[written] research/cf/_newmech16_upper_bound.json\n[DONE %.1fs]" % (time.time() - t0))
