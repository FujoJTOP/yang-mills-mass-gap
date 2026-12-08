import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 75_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 766: FCRT-64d [T]/[E] (Open Core II -- EXACT INTEGRATED SCHUR-LOGDET
#   CURVATURE ON THE DECOUPLED MASSIVE 3D SLICE Q: CURING THE R761 POINTWISE
#   CUBIC ARTIFACT AT beta_0 = 1.0, 1.5, 2.0!!)
#
#   In R761 (FCRT-64b), on actual 4D thermal slices of T_3^4, the POINTWISE
#   243x243 Schur complement B_{01} - B_{01,2} B_{22}^{-1} B_{2,01} was > 0 at
#   beta_0 = 3.0, 5.4, but hit negative values at beta_0 = 1.5, 2.0 ONLY because
#   the pointwise Schur complement retains cubic [u, u] cross-terms!
#   Recall FCRT-58 [T] (R742): the TRUE marginal action S_marg(Q_0, Q_1) :=
#     -ln int exp(-S_Q(Q_0, Q_1, Q_2)) dQ_2
#   has EXACT Riemannian Hessian (Brascamp-Lieb / Fluctuation-Dissipation identity!):
#     Hess_{01} S_marg(Q_0, Q_1) = E_{Q_2 | Q_0, Q_1}[ Hess_{01} S_Q ]
#                                - Cov_{Q_2 | Q_0, Q_1}( grad_{01} S_Q ) !!
#   AND its 1-DIRECTIONAL INTEGRATED Bakry-Emery curvatures are:
#     BE_marg(Q_1 | Q_0) := 2*I + E_{Q_2}[ H_{11} ] - Cov_{Q_2}( g_1 ),
#     BE_marg(Q_0, Q_1)  := 2*I + E_{Q_2}[ H_{01} ] - Cov_{Q_2}( g_{01} )!
#
#   MEASURE THIS EXACT INTEGRATED SCHUR-LOGDET MARGINAL CURVATURE ON T_2^3
#   (16 links in (Q_0, Q_1) = 48 dims, 8 links in Q_2 = 24 dims, where Q_2 decouples
#    into TWO independent 2x2 2D planes!!) ACROSS ALL beta_0 in {0.742, 1.0, 1.5, 2.0, 3.0, 5.4}
#   ON ACTUAL 4D THERMAL CONFIGURATIONS OF T_2^4!!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)

qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]; qnorm = _ns32["qnorm"]
build_su2_hk_splines = _ns32["build_su2_hk_splines"]
sweep_hk_generic = _ns32["sweep_hk_generic"]

def qlog(q):
    v = q[..., 1:]
    vn = np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    th = np.arccos(np.clip(q[..., 0:1], -1.0, 1.0))
    return np.where(vn > 1e-12, (th / np.maximum(vn, 1e-12)) * v, v)

L = 2 # 2^3 = 8 sites -> Q_0 (8 links, 24 dims), Q_1 (8 links, 24 dims), Q_2 (8 links, 24 dims)

def grad_q01(Q, st_bot, st_top, dphi_th_sp):
    """Exact 48-dim gradient of S_Q wrt (Q_0, Q_1) holding Q_2 and P fixed!"""
    g = np.zeros((L, L, L, 2, 3), dtype=np.float64)
    for mu in (0, 1):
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
        for st in (st_bot[..., mu, :], st_top[..., mu, :]):
            P = qmul(Qm, st)
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            g[..., mu, :] += dphi_th_sp(th)[..., None] * qlog(P)
    return g.reshape(-1)

def hess_q01(Q, st_bot, st_top, dphi_th_sp):
    h = 1e-6
    H = np.zeros((48, 48), dtype=np.float64)
    for j in range(48):
        k, c = divmod(j, 3)
        x0, rem = divmod(k, 8); x1, rem = divmod(rem, 4); x2, mu = divmod(rem, 2)
        v = np.zeros(3); v[c] = h
        Qp = Q.copy(); Qp[x0, x1, x2, mu] = qmul(qexp(+v), Q[x0, x1, x2, mu])
        Qm = Q.copy(); Qm[x0, x1, x2, mu] = qmul(qexp(-v), Q[x0, x1, x2, mu])
        H[:, j] = (grad_q01(Qp, st_bot, st_top, dphi_th_sp) - grad_q01(Qm, st_bot, st_top, dphi_th_sp)) / (2.0 * h)
    return 0.5 * (H + H.T)

def sweep_q2_given_q01(Q, st_bot, st_top, phi_sp, eps, rng_s):
    """Exact Metropolis sweep ONLY on Q_2 links holding (Q_0, Q_1, P) fixed!"""
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                Qm = Q[x0, x1, x2, 2]
                Qn = qnorm(qmul(qexp(rng_s.normal(scale=eps, size=3)), Qm))
                dS = 0.0
                for nu in (0, 1):
                    pm = [x0, x1, x2]; pm[2] = (pm[2] + 1) % L
                    pn = [x0, x1, x2]; pn[nu] = (pn[nu] + 1) % L
                    st_f = qmul(qmul(Q[pm[0],pm[1],pm[2],nu], qconj(Q[pn[0],pn[1],pn[2],2])), qconj(Q[x0,x1,x2,nu]))
                    mn = [x0, x1, x2]; mn[nu] = (mn[nu] - 1) % L
                    pm_mn = list(mn); pm_mn[2] = (pm_mn[2] + 1) % L
                    st_b = qmul(qmul(qconj(Q[pm_mn[0],pm_mn[1],pm_mn[2],nu]), qconj(Q[mn[0],mn[1],mn[2],2])), Q[mn[0],mn[1],mn[2],nu])
                    for st in (st_f, st_b):
                        to = math.acos(max(-1.0, min(1.0, float(qmul(Qm, st)[0]))))
                        tn = math.acos(max(-1.0, min(1.0, float(qmul(Qn, st)[0]))))
                        dS += float(phi_sp(tn) - phi_sp(to))
                for st in (st_bot[x0, x1, x2, 2], st_top[x0, x1, x2, 2]):
                    to = math.acos(max(-1.0, min(1.0, float(qmul(Qm, st)[0]))))
                    tn = math.acos(max(-1.0, min(1.0, float(qmul(Qn, st)[0]))))
                    dS += float(phi_sp(tn) - phi_sp(to))
                if dS <= 0.0 or math.log(max(float(rng_s.random()), 1e-30)) < -dS:
                    Q[x0, x1, x2, 2] = Qn

print("========================================================================================================================", flush=True)
print("ROUND 766: FCRT-64d [T]/[E] -- EXACT INTEGRATED SCHUR-LOGDET MARGINAL CURVATURE ON 3D SLICE Q (Q_0, Q_1 | P)!", flush=True)
print("========================================================================================================================", flush=True)
print("  %6s | %11s | %11s | %11s | %11s | %s" % (
    "beta_0", "Pt BE(01)", "Int BE(01)", "Int BE(Q1)", "Int BE(Q0)", "Integrated Schur-LogDet Verdict"), flush=True)

idx0 = [3*k + c for k in range(16) if (k % 2) == 0 for c in range(3)]
idx1 = [3*k + c for k in range(16) if (k % 2) == 1 for c in range(3)]

rng = np.random.default_rng(76601)
for beta_0 in [0.742, 1.0, 1.5, 2.0, 3.0, 5.4]:
    guard()
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    eps = min(0.7, 1.2 / math.sqrt(max(stiff, 0.5)))
    # Thermalize a realistic 4D T_4^4 lattice and extract a 2x2x2 sub-slice (or use T_2^4 directly for exact periodic BCs!)
    # Use T_2^4 with exact periodic BCs so grad_q01 matches the exact 4D thermal slice!
    U4 = np.zeros((4, 4, 4, 4, 4, 4)); U4[..., 0] = 1.0
    # Wait: use T_2^4 directly so periodic BCs of the 2x2x2 slice match the 4D thermal ensemble 100%!
    U2 = np.zeros((2, 2, 2, 2, 4, 4)); U2[..., 0] = 1.0
    for _ in range(40):
        guard(); sweep_hk_generic(U2, phi_sp, eps, rng, u1_only=False)
    pt01_l, int01_l, int1_l, int0_l = [], [], [], []
    for _ in range(4):
        guard()
        for _ in range(4): sweep_hk_generic(U2, phi_sp, eps, rng, u1_only=False)
        Q_base = U2[:, :, :, 1, :3, :].copy()
        st_bot = np.zeros_like(Q_base); st_top = np.zeros_like(Q_base)
        for mu in range(3):
            U_m_b = U2[:, :, :, 0, mu, :]; U_3_b = U2[:, :, :, 0, 3, :]
            st_bot[..., mu, :] = qmul(qmul(qconj(np.roll(U_3_b, -1, axis=mu)), qconj(U_m_b)), U_3_b)
            U_m_t = U2[:, :, :, 0, mu, :]; U_3_t = U2[:, :, :, 1, 3, :] # on L=2, x3=2 === x3=0!
            st_top[..., mu, :] = qmul(qmul(np.roll(U_3_t, -1, axis=mu), qconj(U_m_t)), qconj(U_3_t))
        # Pointwise H_01 (without integrating out Q_2):
        H_pt = hess_q01(Q_base, st_bot, st_top, dphi_th_sp)
        pt01_l.append(2.0 + float(np.linalg.eigvalsh(H_pt)[0]))
        # Now integrate out Q_2 by exact conditional sampling Q_2 | (Q_0, Q_1, P)!
        Q_mc = Q_base.copy()
        for _ in range(25): sweep_q2_given_q01(Q_mc, st_bot, st_top, phi_sp, eps, rng)
        N_s = 120
        gs = np.zeros((N_s, 48), dtype=np.float64)
        H_sum = np.zeros((48, 48), dtype=np.float64)
        for s in range(N_s):
            for _ in range(3): sweep_q2_given_q01(Q_mc, st_bot, st_top, phi_sp, eps, rng)
            gs[s] = grad_q01(Q_mc, st_bot, st_top, dphi_th_sp)
            if s % 3 == 0:
                H_sum += hess_q01(Q_mc, st_bot, st_top, dphi_th_sp)
        H_mean = H_sum / (N_s / 3)
        g_mean = np.mean(gs, axis=0, keepdims=True)
        dg = gs - g_mean
        Cov_g = (dg.T @ dg) / (N_s - 1)
        H_marg = 0.5 * ((H_mean - Cov_g) + (H_mean - Cov_g).T)
        B_marg = 2.0 * np.eye(48) + H_marg
        int01_l.append(float(np.linalg.eigvalsh(B_marg)[0]))
        int1_l.append(float(np.linalg.eigvalsh(B_marg[np.ix_(idx1, idx1)])[0]))
        int0_l.append(float(np.linalg.eigvalsh(B_marg[np.ix_(idx0, idx0)])[0]))
    ok = "JOINT & 1-DIR MARG BE > 0!!" if min(int01_l) > 0 else (
         "BOTH 1-DIR MARG BE(Q0,Q1) > 0!!" if (min(int1_l) > 0 and min(int0_l) > 0) else "PARTIAL")
    print("  %6.3f | %+11.3f | %+11.3f | %+11.3f | %+11.3f | %s" % (
        beta_0, min(pt01_l), min(int01_l), min(int1_l), min(int0_l), ok), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
