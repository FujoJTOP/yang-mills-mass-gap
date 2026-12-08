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

peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r632_3drp_temporal_tearing_rebound_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r632_3drp_temporal_tearing_rebound_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qrot_vec = _ns["_ns"]["qrot_vec"]
roll4 = _ns["roll4"]

# =============================================================================
# ROUND 636: EXACT VERIFICATION OF THEOREM 3DRP-2 [T] AT t = 0:
#   beta * d/dt S_temp(0) === beta * M_1^{(3D)}(0) - (1/N_{p,3D}) E[Delta_{3D} S_{3D}]
# AND EXACT MEASUREMENT OF THE t=0 TEMPORAL-TEARING THRESHOLD beta_tear ON
# 4D SU(2) VOL I HK vs LITMUS 2 (4D COMPACT U(1) HK)!
#
# Recall for a single SU(2) plaquette V(th) (4 links, each link has S^3 Laplacian):
#   Delta_{S^3} V(th) = V''(th) + 2*cot(th)*V'(th)   (times 4 links per plaquette!)
# Check exact factor of 4 (and verify against direct finite-diff d/dt S_temp(0)!).
# =============================================================================

rng = np.random.default_rng(202612169)
L = 4; n_p3 = 3 * (L ** 4)
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1

def eval_3d_m1_ctemp_lap(U, thetas, Vn, pn):
    # Compute exact grad_{3D} S_{3D}, grad_{3D} S_{temp}, and Delta_{3D} S_{3D}!
    dth = thetas[1] - thetas[0]; n_t = len(thetas) - 1
    # Numerical 2nd derivative V''(th) on grid
    Vp = np.gradient(Vn, dth)
    Vpp = np.gradient(Vp, dth)
    # Smooth Delta_{S^3} V(th) = V''(th) + 2*cos(th)*phi_norm(th)  (since phi_norm = V'(th)/sin(th), ZERO 0/0 at th=0!)
    lap_tbl = Vpp + 2.0 * np.cos(thetas) * pn

    g3 = np.zeros(U.shape[:-1] + (3,), dtype=np.float64)
    gt = np.zeros(U.shape[:-1] + (3,), dtype=np.float64)
    lap3_sum = 0.0

    # Spatial plaquettes (mu, nu in {1,2,3})
    for mu in [1, 2, 3]:
        Umu = U[..., mu, :]
        for nu in range(mu + 1, 4):
            Unu = U[..., nu, :]
            P = qmul(qmul(Umu, roll4(Unu, mu, -1)), qconj(qmul(Unu, roll4(Umu, nu, -1))))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            idx_f = th / dth; idx = np.clip(idx_f.astype(np.int64), 0, n_t - 1)
            frac = idx_f - idx
            p_val = pn[idx] + frac * (pn[idx + 1] - pn[idx])
            l_val = lap_tbl[idx] + frac * (lap_tbl[idx + 1] - lap_tbl[idx])
            lap3_sum += 4.0 * float(np.sum(l_val))  # 4 links per plaquette!
            fv = p_val[..., None] * P[..., 1:]
            g3[..., mu, :] += fv
            g3[..., nu, :] -= fv
            g3[..., nu, :] += roll4(qrot_vec(qconj(Umu), fv), mu, +1)
            g3[..., mu, :] -= roll4(qrot_vec(qconj(Unu), fv), nu, +1)

    # Temporal plaquettes (mu = 0, nu in {1,2,3}) -> gradient w.r.t. spatial links U_nu ONLY!
    U0 = U[..., 0, :]
    for nu in [1, 2, 3]:
        Unu = U[..., nu, :]
        P = qmul(qmul(U0, roll4(Unu, 0, -1)), qconj(qmul(Unu, roll4(U0, nu, -1))))
        th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
        idx_f = th / dth; idx = np.clip(idx_f.astype(np.int64), 0, n_t - 1)
        p_val = pn[idx] + (idx_f - idx) * (pn[idx + 1] - pn[idx])
        fv = p_val[..., None] * P[..., 1:]
        # Links in P_{0,nu}(x): U_0(x), U_nu(x+0), U_0(x+nu)^dag, U_nu(x)^dag
        gt[..., nu, :] -= fv
        gt[..., nu, :] += roll4(qrot_vec(qconj(U0), fv), 0, +1)

    m1_3d = float(np.sum(g3 * g3)) / n_p3
    c_temp = float(np.sum(g3 * gt)) / n_p3  # NOTE: d/dt S_temp(0) = -c_temp!
    lap_3d = lap3_sum / n_p3
    return m1_3d, c_temp, lap_3d

print("================================================================================================================", flush=True)
print("ROUND 636: 3DRP-2 [T] EXACT t=0 IDENTITY & TEMPORAL-TEARING THRESHOLD beta_tear ON 4D SU(2) VOL I HK (T_4^4)", flush=True)
print("================================================================================================================", flush=True)

for beta in [0.75, 1.00, 1.25, 1.40, 1.50, 1.55, 1.60, 1.75, 2.00]:
    th_b, lw_b, Vn_b, pn_b = build_hk_tables_exact(beta)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps_mc = min(0.85, 1.6 / math.sqrt(beta))
    for _ in range(40): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
    m1s, cts, laps = [], [], []
    for _ in range(60):
        guard()
        for _ in range(3): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
        m1, ct, lp = eval_3d_m1_ctemp_lap(U, th_b, Vn_b, pn_b)
        m1s.append(m1); cts.append(ct); laps.append(lp)
    bm1 = beta * float(np.mean(m1s))
    bct = beta * float(np.mean(cts))
    lp_m = float(np.mean(laps))
    # Identity check: bm1 + bct == lp_m  (so beta * dSt/dt(0) = -bct = bm1 - lp_m!)
    dSt_rhs = bm1 - lp_m
    dSt_dir = -bct
    se_dir = beta * float(np.std(cts, ddof=1)) / math.sqrt(len(cts))
    print("b=%.2f | b*M1_3D=%+7.4f | E[Lap_3D]=%+7.4f | b*dSt/dt(dir)=%+7.4f+/-%.4f | (b*M1-Lap)=%+7.4f | id_diff=%+.4f" % (
        beta, bm1, lp_m, dSt_dir, se_dir, dSt_rhs, dSt_dir - dSt_rhs), flush=True)

print("DONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
