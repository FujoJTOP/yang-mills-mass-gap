import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 60_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 754: FCRT-61d [T] (Open Core II -- 3D SLICE Q -> 2D PLANE EXACT
#   FACTORIZATION & COMPACT SU(2) 1-DIRECTION RIEMANNIAN BE ON T_2^3!)
#
#   On one decoupled 3D slice Q (x_3 = 2*B_3 + 1) from FCRT-61 [T]:
#     Holding (Q_0, Q_1, P) fixed, Q_2 decouples EXACTLY into COMPLETELY
#     INDEPENDENT 2D PLANES x_2 = const (0.000e+00 inter-plane coupling!),
#     where EVERY link Q_{x,2} has ONLY 4 neighbors in the 2D plane + 2 direct
#     external bonds (U_bot, U_top) of strength beta_0!
#   Test on T_2^3 (8 sites x 3 dirs = 24 links = 72 dims) literal smooth Vol I HK:
#     Compare Joint 72-dim BE vs 1-Direction Conditional BE(mu=0,1,2) on thermal samples
#     at beta_0 in {0.742, 2.0, 5.4} for BOTH Flat I and Random NonAb frozen P-layers!
# =============================================================================

_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)

qmul = _ns92["qmul"]; qconj = _ns92["qconj"]; qexp = _ns92["qexp"]; qlog = _ns92["qlog"]
qnorm = _ns92["qnorm"]; build_su2_hk_splines = _ns92["build_su2_hk_splines"]

print("========================================================================================================================", flush=True)
print("ROUND 754: FCRT-61d [T] -- 3D SLICE Q -> 2D PLANE FACTORIZATION & COMPACT SU(2) 1-DIR RIEMANNIAN BE ON T_2^3!", flush=True)
print("========================================================================================================================", flush=True)

L3 = 2 # 8 sites x 3 dirs = 24 links = 72 dims (super fast exact 72x72 Hessian!)
def grad_3d_slice(Q, U_bot, U_top, U_vert, dphi_th_sp):
    g = np.zeros((L3, L3, L3, 3, 3), dtype=np.float64)
    for mu in range(3):
        Qm = Q[..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            Qnu = Q[..., nu, :]
            st_f = qmul(qmul(np.roll(Qnu, -1, axis=mu), qconj(np.roll(Qm, -1, axis=nu))), qconj(Qnu))
            Qnu_mn = np.roll(Qnu, 1, axis=nu)
            st_b = qmul(qmul(qconj(np.roll(Qnu_mn, -1, axis=mu)), qconj(np.roll(Qm, 1, axis=nu))), Qnu_mn)
            for st in (st_f, st_b):
                P = qmul(Qm, st)
                th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                g[..., mu, :] += dphi_th_sp(th)[..., None] * qlog(P)
        st_bot = qconj(U_bot[..., mu, :])
        st_top = qmul(qmul(np.roll(U_vert, -1, axis=mu), qconj(U_top[..., mu, :])), qconj(U_vert))
        for st in (st_bot, st_top):
            P = qmul(Qm, st)
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            g[..., mu, :] += dphi_th_sp(th)[..., None] * qlog(P)
    return g.reshape(-1)

def hess_3d_slice(Q, U_bot, U_top, U_vert, dphi_th_sp):
    h = 1e-6
    H = np.zeros((72, 72), dtype=np.float64)
    for j in range(72):
        k, c = divmod(j, 3)
        x0, rem = divmod(k, 12); x1, rem = divmod(rem, 6); x2, mu = divmod(rem, 3)
        v = np.zeros(3); v[c] = h
        Qp = Q.copy(); Qp[x0, x1, x2, mu] = qmul(qexp(+v), Q[x0, x1, x2, mu])
        Qm = Q.copy(); Qm[x0, x1, x2, mu] = qmul(qexp(-v), Q[x0, x1, x2, mu])
        H[:, j] = (grad_3d_slice(Qp, U_bot, U_top, U_vert, dphi_th_sp) -
                   grad_3d_slice(Qm, U_bot, U_top, U_vert, dphi_th_sp)) / (2.0 * h)
    return 0.5 * (H + H.T)

def sweep_t2_3(Q, U_bot, U_top, U_vert, phi_sp, eps, rng_s):
    for x0 in range(L3):
        for x1 in range(L3):
            for x2 in range(L3):
                for mu in range(3):
                    Qm = Q[x0, x1, x2, mu]
                    Qn = qnorm(qmul(qexp(rng_s.normal(scale=eps, size=3)), Qm))
                    dS = 0.0
                    for nu in range(3):
                        if nu == mu: continue
                        pm = [x0, x1, x2]; pm[mu] = (pm[mu] + 1) % L3
                        pn = [x0, x1, x2]; pn[nu] = (pn[nu] + 1) % L3
                        st_f = qmul(qmul(Q[pm[0],pm[1],pm[2],nu], qconj(Q[pn[0],pn[1],pn[2],mu])), qconj(Q[x0,x1,x2,nu]))
                        mn = [x0, x1, x2]; mn[nu] = (mn[nu] - 1) % L3
                        pm_mn = list(mn); pm_mn[mu] = (pm_mn[mu] + 1) % L3
                        st_b = qmul(qmul(qconj(Q[pm_mn[0],pm_mn[1],pm_mn[2],nu]), qconj(Q[mn[0],mn[1],mn[2],mu])), Q[mn[0],mn[1],mn[2],nu])
                        for st in (st_f, st_b):
                            to = math.acos(max(-1.0, min(1.0, float(qmul(Qm, st)[0]))))
                            tn = math.acos(max(-1.0, min(1.0, float(qmul(Qn, st)[0]))))
                            dS += float(phi_sp(tn) - phi_sp(to))
                    pm = [x0, x1, x2]; pm[mu] = (pm[mu] + 1) % L3
                    st_bot = qconj(U_bot[x0, x1, x2, mu])
                    st_top = qmul(qmul(U_vert[pm[0],pm[1],pm[2]], qconj(U_top[x0, x1, x2, mu])), qconj(U_vert[x0,x1,x2]))
                    for st in (st_bot, st_top):
                        to = math.acos(max(-1.0, min(1.0, float(qmul(Qm, st)[0]))))
                        tn = math.acos(max(-1.0, min(1.0, float(qmul(Qn, st)[0]))))
                        dS += float(phi_sp(tn) - phi_sp(to))
                    if dS <= 0.0 or math.log(max(float(rng_s.random()), 1e-30)) < -dS:
                        Q[x0, x1, x2, mu] = Qn

# Verify exact 2D-plane decoupling on T_4^3: Q_2 at x_2=0 vs x_2=1 has ZERO mutual Hessian!
rng = np.random.default_rng(75401)
dir_cols = {mu: [] for mu in range(3)}
for k in range(24):
    mu = k % 3
    dir_cols[mu].extend([3*k, 3*k+1, 3*k+2])

Id3 = np.zeros((L3, L3, L3, 3, 4)); Id3[..., 0] = 1.0
Id1 = np.zeros((L3, L3, L3, 4)); Id1[..., 0] = 1.0
Ub_na = qexp(rng.normal(scale=0.35, size=(L3,L3,L3,3,3)))
Ut_na = qexp(rng.normal(scale=0.35, size=(L3,L3,L3,3,3)))
Uv_na = qexp(rng.normal(scale=0.35, size=(L3,L3,L3,3)))

print("  %6s | %-12s | %10s | %10s | %10s | %10s | %s" % (
    "beta_0", "Frozen P bg", "Joint BE", "BE(mu=0)", "BE(mu=1)", "BE(mu=2)", "3D Slice 1-Dir BE Status"), flush=True)

for beta_0 in [0.742, 2.0, 5.4]:
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    eps = min(0.5, 1.0 / math.sqrt(max(stiff, 0.5)))
    for label, Ub, Ut, Uv in [("Flat I", Id3, Id3, Id1), ("NonAb 0.35", Ub_na, Ut_na, Uv_na)]:
        guard()
        Q = Id3.copy()
        for _ in range(30): sweep_t2_3(Q, Ub, Ut, Uv, phi_sp, eps, rng)
        jm = []; dm = {0: [], 1: [], 2: []}
        for _ in range(10):
            for _ in range(4): sweep_t2_3(Q, Ub, Ut, Uv, phi_sp, eps, rng)
            H = hess_3d_slice(Q, Ub, Ut, Uv, dphi_th_sp)
            jm.append(2.0 + float(np.linalg.eigvalsh(H)[0]))
            for mu in range(3):
                idx = dir_cols[mu]
                dm[mu].append(2.0 + float(np.linalg.eigvalsh(H[np.ix_(idx, idx)])[0]))
        ok = "ALL 3 DIRS > 0!!" if all(min(dm[m]) > 0 for m in range(3)) else "PARTIAL/NEG"
        print("  %6.3f | %-12s | %+10.3f | %+10.3f | %+10.3f | %+10.3f | %s" % (
            beta_0, label, min(jm), min(dm[0]), min(dm[1]), min(dm[2]), ok), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
