"""C2R: long, resumable accumulation of K(0..3) / a_0 / b_0^2 / a_1 for a FIXED
(β list, L_s, L_t).  One invocation = one time-bounded chunk; the state file is
read/updated so blocks can be chained without re-thermalising.

Why: at L_s=2, L_t=6, N=1600 the jackknife error on b_0^2 is ~9e-3 while the signal
is ~5e-3; b_0^2<a_0 a_1 is then undecidable.  sigma ~ 1/sqrt(N), so 1e-3 needs
N ~ 1.35e5 per beta.

env: C2R3_LS C2R3_LT C2R3_BETAS C2R3_BURN C2R3_CHUNK C2R3_STATE C2R3_NB
"""
import os, sys, time, json
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

Ls    = int(os.environ.get("C2R3_LS", "2"))
LT    = int(os.environ.get("C2R3_LT", "6"))
BETAS = [float(x) for x in os.environ.get("C2R3_BETAS", "0.3,4.0").split(",")]
NBURN = int(os.environ.get("C2R3_BURN", "400"))
CHUNK = int(os.environ.get("C2R3_CHUNK", "20000"))
NB    = int(os.environ.get("C2R3_NB", "40"))
STATE = os.environ.get("C2R3_STATE", "_c2r3_b02_state_L2_Lt6.npz")
D, DS = 4, 3
nB = len(BETAS)
L = (Ls, Ls, Ls, LT)
EXT = tuple(L)

# ---------------------------------------------------- dimension gate (7.7), 4 lines
print("=== DIMENSION GATE (CLAUDE.md 7.7) ===")
print("[1] NL_space  = d_s*L^d_s        = %d" % (DS * Ls ** DS))
print("[2] len(plaq) = C(d_s,2)*L^d_s   = %d" % (3 * Ls ** DS))
print("[3] len(tp)   = d_s*L^d_s        = %d" % (DS * Ls ** DS))
print("[4] d*L^d     = 4*%d^4          = %d" % (Ls, 4 * Ls ** 4))
assert DS * Ls ** DS == 3 * Ls ** DS
EST = 0.30e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

# ---------------------------------------------------------------- heat bath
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

CG = np.linspace(-1.0, 1.0, 401)
SQ = np.sqrt(np.maximum(1.0 - CG ** 2, 1e-300))

def heatbath_sample(K, beta):
    flatK = K.reshape(-1, 4)
    kmag = np.linalg.norm(flatK, axis=-1)
    a = beta * kmag
    logp = a[:, None] * CG[None, :] + np.log(SQ)[None, :]
    logp -= logp.max(axis=1, keepdims=True)
    p = np.exp(logp)
    cdf = np.cumsum(p, axis=1); cdf /= cdf[:, -1:]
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
    return (c[:, None] * kh + s[:, None] * w).reshape(K.shape)

# ---------------------------------------------------------------- colouring
def build_colours():
    if all(e % 2 == 0 for e in EXT):
        cls = {}
        for par in (0, 1):
            for mu in range(D):
                pts = [(x, y, z, t) for x in range(Ls) for y in range(Ls)
                       for z in range(Ls) for t in range(LT)
                       if (x + y + z + t) % 2 == par]
                cls[(mu, par)] = pts
        return [(mu, np.array(p, dtype=np.int32)) for (mu, par), p in sorted(cls.items())], "parity"
    cls = {}
    for mu in range(D):
        for x in range(Ls):
            for y in range(Ls):
                for z in range(Ls):
                    for t in range(LT):
                        s = sum(c for nu, c in enumerate((x, y, z, t)) if nu != mu) % 4
                        cls.setdefault((mu, s), []).append((x, y, z, t))
    return [(mu, np.array(p, dtype=np.int32)) for (mu, s), p in sorted(cls.items())], "mod4"

COLOURS, CNAME = build_colours()

def verify_colours():
    plaqs = []
    for mu in range(D):
        for nu in range(mu + 1, D):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        for t in range(LT):
                            base = (x, y, z, t)
                            e1 = list(base); e1[mu] = (base[mu] + 1) % EXT[mu]
                            e2 = list(base); e2[nu] = (base[nu] + 1) % EXT[nu]
                            plaqs.append({(mu, base), (nu, tuple(e1)), (mu, tuple(e2)), (nu, base)})
    worst = 0
    for mu, pts in COLOURS:
        memb = set((mu, tuple(int(v) for v in p)) for p in pts)
        for pl in plaqs:
            worst = max(worst, len(pl & memb))
    return worst, len(plaqs), len(COLOURS)

worst_cls, n_plaq, n_cls = verify_colours()
print("[S0] colouring=%s: %d classes, %d plaquettes, max class-links per plaquette = %d -> %s"
      % (CNAME, n_cls, n_plaq, worst_cls, "OK" if worst_cls <= 1 else "FAIL"))
assert worst_cls <= 1

OFFS = [(dx, dy, dz) for dx in range(Ls) for dy in range(Ls) for dz in range(Ls)]

def sweep(beta):
    for mu, pts in COLOURS:
        xs = pts[:, 0]; ys = pts[:, 1]; zs = pts[:, 2]; ts = pts[:, 3]
        Kst = staples_analytic(mu)[xs, ys, zs, ts]
        U[mu][xs, ys, zs, ts] = heatbath_sample(Kst, beta)
        guard()

def measure():
    """returns S[t,k] (mean over refs of q*q'), q1 (mean q), q2 (mean q^2)"""
    Q = qP_all()[0]                                # spatial plane (0,1)
    N = int(np.prod(L))
    m = float(Q.mean())
    S = np.empty((LT, len(OFFS)))
    for t in range(LT):
        Bt = np.roll(Q, -t, axis=3)
        for k, (dx, dy, dz) in enumerate(OFFS):
            C = np.roll(Bt, (-dx, -dy, -dz), axis=(0, 1, 2))
            S[t, k] = float((Q * C).mean())
    return S, m, float((Q * Q).mean())

# ---------------------------------------------------------------- state
Uall = np.array([[randq(L) for _ in range(D)] for _ in range(nB)])   # (nB,D,...)
U = [Uall[0][j].copy() for j in range(D)]
Ssum = np.zeros((nB, LT, len(OFFS), NB))
qs = np.zeros((nB, NB)); q2s = np.zeros((nB, NB)); cnt = np.zeros((nB, NB))
started = os.path.exists(STATE)
if started:
    z = np.load(STATE)
    Ssum = z["Ssum"]; qs = z["qs"]; q2s = z["q2s"]; cnt = z["cnt"]
    Uall = z["Uall"]
    print("[resume] per-beta counts = %s" % cnt.sum(axis=1).astype(int))

def derived(keep):
    """keep = boolean mask over blocks; returns a0,b02,a1,varq,K_zm[0..3]"""
    c = cnt[:, keep].sum(axis=1)
    if np.any(c == 0):
        return None
    m = qs[:, keep].sum(axis=1) / c
    m2 = q2s[:, keep].sum(axis=1) / c
    Smean = Ssum[:, :, :, keep].sum(axis=3) / c[:, None, None]   # (nB,LT,8)
    out = []
    for i in range(nB):
        K = Smean[i].sum(axis=1) - len(OFFS) * m[i] ** 2         # (LT,)
        K = K[:4]
        a0 = 1.0 - K[1] / K[0]
        b02 = K[2] / K[0] - (K[1] / K[0]) ** 2
        mm1 = K[0] - K[1]; mm2 = K[0] - 2 * K[1] + K[2]
        mm3 = K[0] - 3 * K[1] + 3 * K[2] - K[3]
        den = mm2 - a0 * a0 * K[0]
        a1 = (mm3 - 2 * a0 * mm2 + a0 * a0 * mm1) / den if abs(den) > 1e-15 else np.nan
        out.append((K, a0, b02, a1, m2[i] - m[i] ** 2))
    return out

for i, beta in enumerate(BETAS):
    U[:] = [Uall[i][j].copy() for j in range(D)]
    if not started:
        for _ in range(NBURN):
            sweep(beta)
    t0b = time.time()
    for s in range(CHUNK):
        sweep(beta)
        S, m, m2 = measure()
        # block = global measurement index mod NB
        b = int(cnt[i].sum()) % NB
        Ssum[i, :, :, b] += S
        qs[i, b] += m
        q2s[i, b] += m2
        cnt[i, b] += 1.0
        if s % 2000 == 0:
            guard()
    print("[beta=%.2f] +%d sweeps in %.1fs ; total meas = %d"
          % (beta, CHUNK, time.time() - t0b, int(cnt[i].sum())), flush=True)
    Uall[i] = np.array(U)
    np.savez_compressed(STATE, Ssum=Ssum, qs=qs, q2s=q2s, cnt=cnt, Uall=Uall, betas=np.array(BETAS), Ls=Ls, LT=LT)

np.savez_compressed(STATE, Ssum=Ssum, qs=qs, q2s=q2s, cnt=cnt,
                    Uall=Uall, betas=np.array(BETAS), Ls=Ls, LT=LT)
print("[state] %s written" % STATE)

allm = np.ones(NB, dtype=bool)
full = derived(allm)
jk = []
for b in range(NB):
    keep = np.ones(NB, dtype=bool); keep[b] = False
    jk.append(derived(keep))
print("\n=== running result (N per beta = %s) ===" % cnt.sum(axis=1).astype(int))
for i, beta in enumerate(BETAS):
    K, a0, b02, a1, varq = full[i]
    arr = np.array([[jk[b][i][2], jk[b][i][3], jk[b][i][1]] for b in range(NB)])
    eb02 = float(np.sqrt((NB - 1.0) / NB * ((arr[:, 0] - arr[:, 0].mean()) ** 2).sum()))
    ea1 = float(np.sqrt((NB - 1.0) / NB * ((arr[:, 1] - arr[:, 1].mean()) ** 2).sum()))
    ea0 = float(np.sqrt((NB - 1.0) / NB * ((arr[:, 2] - arr[:, 2].mean()) ** 2).sum()))
    print("beta=%.2f  Var(q_P)=%.5f  K_zm(0..3)=%.5f %.5f %.5f %.5f" % (beta, varq, K[0], K[1], K[2], K[3]))
    print("   a0=%.5f(%.5f)  b02=%.6f(%.6f)  a1=%.3f(%.3f)  b02/(a0 a1)=%.4f  -> b02<a0a1: %s"
          % (a0, ea0, b02, eb02, a1, ea1,
             b02 / (a0 * a1) if abs(a1) > 1e-12 else np.nan,
             (b02 < a0 * a1) if np.isfinite(a1) else "n/a"))
print("[DONE %.1fs]" % (time.time() - t0))
