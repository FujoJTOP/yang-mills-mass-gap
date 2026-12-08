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

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src6 = pathlib.Path(__file__).with_name("p2_r596_fcrt_geodesic_hk_u1_vs_su2.py").read_text(encoding="utf-8")
_defs6 = _src6.split("L = 4")[0]
_ns6 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r596_fcrt_geodesic_hk_u1_vs_su2.py"))}
exec(_defs6, _ns6)
eval_hk_u1_logw = _ns6["eval_hk_u1_logw"]
sweep_t4_u1 = _ns6["sweep_t4_u1"]
eval_Sgeo_and_grad_u1 = _ns6["eval_Sgeo_and_grad_u1"]
roll4 = _ns6["roll4"]

# =============================================================================
# ROUND 613: MANDATORY LITMUS 2 (4D COMPACT U(1) HK) AUDIT FOR FCRT-dT!
#
# Compare TWO local de Turck gauge-damping potentials on 4D Compact U(1) HK (beta=1.5, 2.0):
#   1. Geodesic-angle de Turck: divA = sum_mu (th_mu(x) - th_mu(x - mu))  [linear on U(1) -> alpha_B === 0!]
#   2. Sine de Turck:           divA = sum_mu (sin(th_mu(x)) - sin(th_mu(x - mu))) [check sine artifact!]
# =============================================================================

def eval_deturck_u1(th, mode="linear", alpha_dT=1.0):
    m0, m1, gr = eval_Sgeo_and_grad_u1(th)
    A = th if mode == "linear" else np.sin(th)
    divA = np.zeros(th.shape[:-1], dtype=np.float64)
    for mu in range(4):
        divA += A[..., mu] - roll4(A[..., mu], mu, +1)
    d_divA = np.empty_like(th)
    for mu in range(4):
        d_divA[..., mu] = divA - roll4(divA, mu, -1)
    return m0, m1, gr + alpha_dT * d_divA

def rk3_dt_u1(th, dt, mode="linear"):
    _, _, Z0 = eval_deturck_u1(th, mode)
    W1 = th - 0.25 * dt * Z0
    _, _, Z1 = eval_deturck_u1(W1, mode)
    W2 = W1 + dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)
    _, _, Z2 = eval_deturck_u1(W2, mode)
    W3 = W2 + dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)
    return (W3 + math.pi) % (2.0 * math.pi) - math.pi

rng = np.random.default_rng(202612149)
L = 4; n_plaq = 6 * (L ** 4)
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.03
t_steps = {3: 0.09, 6: 0.18, 12: 0.36, 24: 0.72}

print("================================================================================================================", flush=True)
print("ROUND 613: LITMUS 2 (4D COMPACT U(1) HK, beta=2.0) AUDIT FOR LOCAL DE TURCK FCRT-dT!", flush=True)
print("================================================================================================================", flush=True)

thetas_u, logw_u = eval_hk_u1_logw(2.0)
th = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(40): sweep_t4_u1(th, par, thetas_u, logw_u, rng, eps=0.9, n_hits=3)

for mode in ["linear", "sine"]:
    acc = {st: np.zeros(3) for st in t_steps}  # [M1, Term_A, Term_B]
    n_cfg = 4; n_pr = 5
    for _ in range(n_cfg):
        for _ in range(5): sweep_t4_u1(th, par, thetas_u, logw_u, rng, eps=0.9, n_hits=2)
        traj = {}; tc = th.copy()
        for st in range(1, max(t_steps) + 1):
            tc = rk3_dt_u1(tc, dt, mode)
            if st in t_steps:
                m0, m1, gr = eval_Sgeo_and_grad_u1(tc)
                traj[st] = (tc.copy(), m0, m1, gr)
                acc[st][0] += m1 / n_cfg
        for _ in range(n_pr):
            z = rng.choice([-1.0, 1.0], size=th.shape)
            ep = 5e-4
            tp = (th + ep * z + math.pi) % (2*math.pi) - math.pi
            tm = (th - ep * z + math.pi) % (2*math.pi) - math.pi
            for st in range(1, max(t_steps) + 1):
                tp = rk3_dt_u1(tp, dt, mode); tm = rk3_dt_u1(tm, dt, mode)
                if st in t_steps:
                    tb_c, m0b, _, grb = traj[st]
                    vp = (tp - tb_c + math.pi) % (2*math.pi) - math.pi
                    vm = (tm - tb_c + math.pi) % (2*math.pi) - math.pi
                    wt = (vp + vm) / (ep * ep)
                    tb_val = float(np.sum(grb * wt)) / n_plaq
                    ds = (eval_Sgeo_and_grad_u1(tp)[0] + eval_Sgeo_and_grad_u1(tm)[0] - 2.0*m0b) / (ep*ep)
                    acc[st][1] += (ds - tb_val) / (n_cfg * n_pr)
                    acc[st][2] += tb_val / (n_cfg * n_pr)
    print("\n--- 4D Compact U(1) HK @ beta = 2.0, de Turck mode = %s ---" % mode, flush=True)
    print("   t  |  M1(t)   | Term_A_dT |  Term_B_dT  | alpha_B_dT", flush=True)
    for st, tv in sorted(t_steps.items()):
        m1, ta, tb = acc[st]
        print("%5.2f | %8.5f | %+9.5f | %+11.2e | %+10.2e" % (tv, m1, ta, tb, tb / max(m1, 1e-30)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
