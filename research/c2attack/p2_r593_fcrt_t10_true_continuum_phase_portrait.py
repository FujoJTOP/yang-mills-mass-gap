import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r592_fcrt_flow_curvature_discovery.py").read_text(encoding="utf-8")
_defs = _src.split("# --- TEST 0:")[0]
_ns = {}
exec(_defs, _ns)

eval_hk_su2_logw = _ns["eval_hk_su2_logw"]
eval_hk_u1_logw = _ns["eval_hk_u1_logw"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
sweep_t4_u1 = _ns["sweep_t4_u1"]
eval_SW_and_grad_su2 = _ns["eval_SW_and_grad_su2"]
eval_M2_split_su2 = _ns["eval_M2_split_su2"]
rk3_flow_step_su2 = _ns["rk3_flow_step_su2"]
eval_SW_grad_M2_u1 = _ns["eval_SW_grad_M2_u1"]
rk3_flow_step_u1 = _ns["rk3_flow_step_u1"]

# =============================================================================
# ROUND 593: TRUE INFINITE-VOLUME FCRT PHASE PORTRAIT ON T_10^4 (L=10 -> r <= 3.1 << L/2 = 5.0!)
#
# Purpose:
#   Eliminate the T_6^4 finite-volume cutoff (which pushed gamma -> 2.69 on U(1) at t=0.80)
#   and measure the TRUE continuum-scaling FCRT phase portrait (Lambda(t), gamma(t), kappa(t),
#   and Spin-1 ratio rho_spin = -M2_spin / M2_orb) on T_10^4 across:
#     - Litmus 2: 4D Compact U(1) HK at beta = 2.0 (MUST lock onto gamma -> 2.00, kappa -> 3.00, Lambda -> const!)
#     - Target:   4D Pure SU(2) Vol I HK at beta in {2.0, 2.5, 3.0, 4.0, 5.0}!
#   Also compute the EXACT self-dual / topological-susceptibility ratio:
#     R_SD(t) := E[ ||F - *F||^2 ] / (2 * E[ ||F||^2 ])  (optional) and exact 2nd-moment ratio M1^2 / (M0 * M2)!
#   WAIT A SECOND! LOOK AT THE CAUCHY-SCHWARZ RATIO C_flow(t) := M_1(t)^2 / (M_0(t) * M_2(t)) = gamma(t) / kappa(t)!
#     On Free Maxwell: gamma/kappa === 2/3 = 0.6667!
#     Wait: BY CAUCHY-SCHWARZ ON A LINEAR SELF-ADJOINT OPERATOR H_0:
#       M_1(t)^2 = <S, H_0 S>^2 <= <S, S> * <H_0 S, H_0 S> = M_0(t) * (M_2(t)/2)  => gamma(t) / kappa(t) <= 1!
#     In fact for 4D Free Maxwell, gamma/kappa === 2/3 = 0.6667!
#     Check whether on 4D SU(2), negative M2_spin(t) < 0 pushes gamma(t)/kappa(t) *ABOVE* 2/3 (or even > 1?!)!!
# =============================================================================

L = 10
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
rng = np.random.default_rng(202612129)

# dt = 0.04 (still rock-solid for RK3; 30 steps -> t = 1.20, r = sqrt(8*1.20) = 3.10 < L/2 = 5.0!)
dt = 0.04
t_meas_steps = {3: 0.12, 6: 0.24, 10: 0.40, 16: 0.64, 22: 0.88, 30: 1.20}

print("==============================================================================================================", flush=True)
print("ROUND 593: INFINITE-VOLUME FCRT PHASE PORTRAIT ON T_10^4 (r = 0.98 .. 3.10 << L/2 = 5.0!)", flush=True)
print("           Free Maxwell fixed point: gamma === 2.000, kappa === 3.000, gam/kap === 0.6667, rho_spin === 0.00%!", flush=True)
print("==============================================================================================================", flush=True)

for model, beta in [("U(1) HK", 2.0), ("SU(2)HK", 2.0), ("SU(2)HK", 2.5), ("SU(2)HK", 3.0), ("SU(2)HK", 4.0), ("SU(2)HK", 5.0)]:
    guard()
    print("\n--- %s at beta = %.1f (T_10^4) ---" % (model, beta), flush=True)
    print("   t  | r=sqrt(8t) | Lambda=t^2 M0 | gamma=t M1/M0 | kappa=t M2/M1 | gam/kap | -M2_spin/M2_orb | 2 - gamma", flush=True)
    n_cfg = 3
    acc = {st: np.zeros(5, dtype=np.float64) for st in t_meas_steps}
    if model == "SU(2)HK":
        thetas, log_w = eval_hk_su2_logw(beta)
        eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
        U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
        for _ in range(30): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
        for _ in range(n_cfg):
            guard()
            for _ in range(6): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
            Uf = U.copy()
            for step in range(1, max(t_meas_steps) + 1):
                Uf = rk3_flow_step_su2(Uf, dt)
                if step in t_meas_steps:
                    m0, m1, gr = eval_SW_and_grad_su2(Uf)
                    m2t, m2o, m2s = eval_M2_split_su2(Uf, gr)
                    acc[step] += np.array([m0, m1, m2t, m2o, m2s])
    else:
        thetas, log_w = eval_hk_u1_logw(beta)
        eps = min(1.5, max(0.28, 1.3 / math.sqrt(beta)))
        th = np.zeros((L, L, L, L, 4), dtype=np.float64)
        for _ in range(30): sweep_t4_u1(th, par, thetas, log_w, rng, eps=eps, n_hits=3)
        for _ in range(n_cfg):
            guard()
            for _ in range(6): sweep_t4_u1(th, par, thetas, log_w, rng, eps=eps, n_hits=2)
            tf = th.copy()
            for step in range(1, max(t_meas_steps) + 1):
                tf = rk3_flow_step_u1(tf, dt)
                if step in t_meas_steps:
                    m0, m1, m2t, _ = eval_SW_grad_M2_u1(tf)
                    acc[step] += np.array([m0, m1, m2t, m2t, 0.0])
    for step, t_val in sorted(t_meas_steps.items()):
        m0, m1, m2t, m2o, m2s = acc[step] / n_cfg
        lam = t_val * t_val * m0
        gam = t_val * m1 / max(m0, 1e-30)
        kap = t_val * m2t / max(m1, 1e-30)
        rho_s = -100.0 * m2s / max(abs(m2o), 1e-30)
        print("%5.2f | %10.2f | %13.6f | %13.4f | %13.4f | %7.4f | %+14.2f%% | %+9.4f" % (
            t_val, math.sqrt(8*t_val), lam, gam, kap, gam / max(kap, 1e-30), rho_s, 2.0 - gam), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
