import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 100_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r594_fcrt_flow_laplacian_lyapunov_test.py").read_text(encoding="utf-8")
_defs = _src.split("# --- SELF-CHECK ON EXACT FLAT")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r594_fcrt_flow_laplacian_lyapunov_test.py"))}
exec(_defs, _ns)

sweep_t4_wilson_u1 = _ns["sweep_t4_wilson_u1"]
eval_SW_grad_M2_u1 = _ns["eval_SW_grad_M2_u1"]
rk3_flow_step_u1 = _ns["rk3_flow_step_u1"]
eval_exact_free_maxwell_t4 = _ns["eval_exact_free_maxwell_t4"]

# =============================================================================
# ROUND 595: LITMUS 2 (4D COMPACT U(1) WILSON) CHECK ON FCRT-3 & FCRT-4!
#
# CRITICAL LITMUS CHECK (AGENTS.md §2.1):
#   In R594, 4D SU(2) Wilson at beta=4.0 showed:
#     Term_B / (beta*M1): 8.9% -> 16.0% -> 22.8% -> 30.5%  (GROWING!)
#     L_A / Max:          1.18 -> 1.48  -> 2.56  -> 8.19   (EXPLODING!)
#     beta*M0 / Max:      1.30 -> 1.52  -> 1.77  -> 2.22   (GROWING!)
#   CHECK RIGHT NOW what 4D Compact U(1) Wilson (beta=1.5, 2.0, Coulomb phase!) gives on the EXACT SAME T_4^4!
# =============================================================================

def eval_fcrt_lyapunov_u1(th0, dt, t_steps, n_probes, rng, eps_fd=2e-3):
    L = th0.shape[0]; n_plaq = 6 * (L ** 4)
    # On periodic T_L^4 for U(1): gauge zero modes = L^4 - 1, flat Polyakov zero modes = 4 -> total = L^4 + 3!
    # (Remember on Abelian U(1), flat k=0 modes ALWAYS remain exact zero modes even for rough thermal configs!)
    n_zero = L ** 4 + 3
    traj = {}
    tc = th0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        tc = rk3_flow_step_u1(tc, dt)
        if st in t_steps:
            m0, m1, _, _ = eval_SW_grad_M2_u1(tc)
            traj[st] = (tc.copy(), m0, m1)
    out = {st: np.zeros(5, dtype=np.float64) for st in t_steps}
    for st in t_steps:
        out[st][0] = traj[st][1]; out[st][1] = traj[st][2]
    for _ in range(n_probes):
        z = rng.choice([-1.0, 1.0], size=th0.shape)
        tp = (th0 + eps_fd * z + math.pi) % (2*math.pi) - math.pi
        tm = (th0 - eps_fd * z + math.pi) % (2*math.pi) - math.pi
        for st in range(1, max_st + 1):
            tp = rk3_flow_step_u1(tp, dt)
            tm = rk3_flow_step_u1(tm, dt)
            if st in t_steps:
                tb, m0_b, _ = traj[st]
                m0_p, _, _, _ = eval_SW_grad_M2_u1(tp)
                m0_m, _, _, _ = eval_SW_grad_M2_u1(tm)
                ds = (m0_p + m0_m - 2.0 * m0_b) / (eps_fd * eps_fd)
                vp = (tp - tb + math.pi) % (2*math.pi) - math.pi
                vm = (tm - tb + math.pi) % (2*math.pi) - math.pi
                vt = (vp - vm) / (2.0 * eps_fd)
                tr_jtj = float(np.sum(vt * vt))
                la = (tr_jtj - n_zero) / (2.0 * n_plaq)
                h = 1e-3 / max(1.0, math.sqrt(tr_jtj / (L**4)))
                m0_hp, _, _, _ = eval_SW_grad_M2_u1(tb + h * vt)
                m0_hm, _, _, _ = eval_SW_grad_M2_u1(tb - h * vt)
                ta = (m0_hp + m0_hm - 2.0 * m0_b) / (h * h)
                out[st][2] += ds / n_probes
                out[st][3] += ta / n_probes
                out[st][4] += la / n_probes
    return out

L = 4
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
rng = np.random.default_rng(202612131)
dt = 0.03
t_steps = {2: 0.06, 5: 0.15, 10: 0.30, 18: 0.54}
max_ref = eval_exact_free_maxwell_t4(L, list(t_steps.values()))

print("============================================================================================================", flush=True)
print("ROUND 595: LITMUS 2 (4D COMPACT U(1) WILSON COULOMB PHASE) ON FCRT-3 & FCRT-4 (T_4^4)", flush=True)
print("           Compare against R594 4D SU(2) Wilson (where L_A/Max -> 8.19..149.2, Term_B/(bM1) -> 30.5%..326%!)", flush=True)
print("============================================================================================================", flush=True)

for beta in [1.5, 2.0]:
    eps = min(1.5, max(0.28, 1.3 / math.sqrt(beta)))
    th = np.zeros((L, L, L, L, 4), dtype=np.float64)
    for _ in range(50): sweep_t4_wilson_u1(th, par, beta, rng, eps=eps, n_hits=3)
    n_cfg = 12
    acc = {st: np.zeros(5, dtype=np.float64) for st in t_steps}
    for _ in range(n_cfg):
        for _ in range(8): sweep_t4_wilson_u1(th, par, beta, rng, eps=eps, n_hits=2)
        r = eval_fcrt_lyapunov_u1(th, dt, t_steps, n_probes=8, rng=rng)
        for st in t_steps: acc[st] += r[st] / n_cfg
    print("\n--- 4D Compact U(1) Wilson at beta = %.1f (T_4^4, Coulomb phase!) ---" % beta, flush=True)
    print("   t  | beta*M1 | Delta_S | Term_A  |  Term_B  | TB/bM1 || beta*M0 |  L_A(t) | L_A/Max | bM0/Max", flush=True)
    for st, tv in sorted(t_steps.items()):
        _, _, la_u1, ta_u1 = max_ref[tv]
        m0, m1, ds, ta, la = acc[st]
        tb = ds - ta
        bm0 = beta * m0; bm1 = beta * m1
        print("%5.2f | %7.4f | %7.4f | %7.4f | %+8.4f | %+5.1f%% || %7.4f | %7.4f | %7.3f | %7.3f" % (
            tv, bm1, ds, ta, tb, 100.0 * tb / max(bm1, 1e-12), bm0, la, la / la_u1, bm0 / la_u1), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
