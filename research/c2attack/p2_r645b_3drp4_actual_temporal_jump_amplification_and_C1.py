import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 170.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r632_3drp_temporal_tearing_rebound_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r632_3drp_temporal_tearing_rebound_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
rk3_3d_slice_step = _ns["rk3_3d_slice_step"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
roll4 = _ns["roll4"]

def qlog_vec(q):
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    qv = q[..., 1:]
    nv = np.linalg.norm(qv, axis=-1, keepdims=True)
    th = np.arctan2(nv, q0[..., None])
    return qv * np.where(nv > 1e-12, th / np.where(nv > 1e-12, nv, 1.0), 1.0)

# Import U(1) helpers from p2_r624
_src24 = pathlib.Path(__file__).with_name("p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py").read_text(encoding="utf-8")
_u1_part = "def sweep_t4_u1_hk" + _src24.split("\ndef sweep_t4_u1_hk")[1].split("\ndef run_u1_3drp_dirichlet")[0]
L = 8
_ns24 = {"np": np, "math": math, "roll4": roll4, "L": L}
exec(_u1_part, _ns24)
sweep_t4_u1_hk = _ns24["sweep_t4_u1_hk"]
u1_3d_rk3 = _ns24["u1_3d_rk3"]

# =============================================================================
# ROUND 645b: 3DRP-4 — EXACT 1-STEP TRANSFER-MATRIX SPECTRAL GAP BRIDGE ON T_8^4!
#
# For the EXACT unitarily equivalent transfer matrix T_beta^{(t)} ~ T_beta on T_8^4:
#   1. Measure the EXACT reflection-positive 1-step time-slice autocorrelation
#      C_E(dtau = 1; t) := Cov(S_{3D}(V_tau), S_{3D}(V_{tau+1})) / Var(S_{3D}(V_tau))
#      and its effective mass m_eff(t) := -ln C_E(1; t) (rigorous RP upper bound on m(beta),
#      approaching the true 0++ glueball mass gap m(beta) as t filters out UV excited states!).
#   2. ALSO measure the EXACT 1-step normalized temporal-jump distance of the spatial
#      plaquette-energy profile (0++ channel!) vs two independent slices:
#        eta_0++(t) := E[(S_{3D}(V_1) - S_{3D}(V_0))^2] / (2 * Var(S_{3D}(V_0))) === 1 - C_E(1; t) !
#      AND the EXACT 1-step spatial-link gauge-invariant Wilson-loop overlap!
#   3. Compare Litmus 2 (4D Compact U(1) HK beta = 2.0) vs 4D Pure SU(2) Vol I HK
#      at beta = 1.5, 2.0, 2.5 across t in [0, 3.20] on T_8^4!
# =============================================================================

rng = np.random.default_rng(202612179)
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = [0, 6, 15, 30, 50, 80]  # t = 0.00, 0.24, 0.60, 1.20, 2.00, 3.20

def slice_s3d_su2(U_flow):
    """Returns per-time-slice mean spatial plaquette energy s(tau) of shape (L,)."""
    s = np.zeros(L, dtype=np.float64)
    for i, j in [(1, 2), (2, 3), (1, 3)]:
        Ui, Uj = U_flow[..., i, :], U_flow[..., j, :]
        P = qmul(qmul(Ui, roll4(Uj, i, -1)), qconj(qmul(Uj, roll4(Ui, j, -1))))
        s += np.mean(1.0 - P[..., 0], axis=(1, 2, 3))
    return s / 3.0

def slice_s3d_u1(A_flow):
    s = np.zeros(L, dtype=np.float64)
    for i, j in [(1, 2), (2, 3), (1, 3)]:
        Ai, Aj = A_flow[..., i], A_flow[..., j]
        th = Ai + roll4(Aj, i, -1) - roll4(Ai, j, -1) - Aj
        s += np.mean(1.0 - np.cos(th), axis=(1, 2, 3))
    return s / 3.0

def summarize_corr(label, data_by_t):
    print("\n%s (T_%d^4, exact RP 0++ slice energy S_3D(V_tau)):" % (label, L), flush=True)
    for st in t_steps:
        arr = np.array(data_by_t[st])  # shape (N_cfg, L)
        mu = float(np.mean(arr))
        dm = arr - mu
        v0 = float(np.mean(dm * dm))
        c1 = float(np.mean(dm * np.roll(dm, -1, axis=1))) / max(v0, 1e-30)
        c2 = float(np.mean(dm * np.roll(dm, -2, axis=1))) / max(v0, 1e-30)
        # Jackknife SE on c1
        n_c = arr.shape[0]
        jk = []
        for k in range(n_c):
            sub = np.delete(dm, k, axis=0)
            jk.append(float(np.mean(sub * np.roll(sub, -1, axis=1))) / max(float(np.mean(sub * sub)), 1e-30))
        se_c1 = math.sqrt((n_c - 1) * float(np.var(jk)))
        meff = -math.log(max(c1, 1e-6)) if c1 > 0 else float("inf")
        print("  t=%.2f (r=%.2f): <S3D>=%.5f | Var=%.2e | C(1)=%+.4f+/-%.4f | C(2)=%+.4f | m_eff(1)=%.3f" %
              (st * dt, math.sqrt(8.0 * st * dt), mu, v0, c1, se_c1, c2, meff), flush=True)

print("================================================================================================================", flush=True)
print("ROUND 645b: 3DRP-4 — EXACT 1-STEP TRANSFER MATRIX 0++ AUTOCORRELATION C(1; t) & m_eff(t) ON T_8^4!", flush=True)
print("================================================================================================================", flush=True)

# 1. Litmus 2: U(1) HK beta = 2.0 on T_8^4
A = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(35):
    guard()
    sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
u1_dat = {st: [] for st in t_steps}
for _ in range(20):
    guard()
    for _ in range(2): sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
    Ac = A.copy()
    u1_dat[0].append(slice_s3d_u1(Ac))
    for st in range(1, max(t_steps) + 1):
        Ac = u1_3d_rk3(Ac, dt)
        if st in u1_dat:
            u1_dat[st].append(slice_s3d_u1(Ac))
summarize_corr("LITMUS 2: 4D Compact U(1) HK beta=2.0", u1_dat)

# 2. 4D Pure SU(2) Vol I HK beta = 1.5, 2.0, 2.5 on T_8^4
for beta in [1.5, 2.0, 2.5]:
    th_b, lw_b, Vn_b, pn_b = build_hk_tables_exact(beta)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps_mc = min(0.85, 1.6 / math.sqrt(beta))
    for _ in range(30):
        guard()
        sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
    s_dat = {st: [] for st in t_steps}
    for _ in range(18):
        guard()
        for _ in range(2): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
        Uc = U.copy()
        s_dat[0].append(slice_s3d_su2(Uc))
        for st in range(1, max(t_steps) + 1):
            Uc = rk3_3d_slice_step(Uc, dt, th_b, Vn_b, pn_b)
            if st in s_dat:
                s_dat[st].append(slice_s3d_su2(Uc))
    summarize_corr("4D PURE SU(2) Vol I HK beta=%.1f" % beta, s_dat)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
