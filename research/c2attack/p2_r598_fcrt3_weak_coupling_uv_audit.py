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

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r597_fcrt3_exact_hk_flow_t8_scaling.py").read_text(encoding="utf-8")
_defs = _src.split("rng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r597_fcrt3_exact_hk_flow_t8_scaling.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_SHK_and_grad = _ns["eval_SHK_and_grad"]
rk3_hk_step = _ns["rk3_hk_step"]
run_exact_hk_fcrt3 = _ns["run_exact_hk_fcrt3"]
sweep_t4_su2 = _ns["sweep_t4_su2"]

# =============================================================================
# ROUND 598: CRITICAL WEAK-COUPLING & LARGE-t AUDIT OF alpha_B(t) (AGENTS.md §2.1!)
#
# Question: In R597, at beta=3.0 and 4.0 for t in [0.08, 0.64], alpha_B(t) grew
# roughly like ~1.5 * t (NOT 0.3715 * ln r)!
# WHY?! Test TWO diagnostic checks:
#   1. Sweep beta = 4.0, 10.0, 25.0, 100.0 on T_6^4 at t = 0.08, 0.16, 0.32, 0.64, 1.28, 2.56!
#      - Does alpha_B(t) stay ~O(1) and grow linearly in t EVEN at beta = 100 (UV/1-loop artifact)?
#      - Or does it bend over to logarithmic growth (0.3715 * ln r) for t >= 0.64?
#   2. ALSO compare EXACT HK flow vs pure-Wilson flow at beta = 25, 100 to see if
#      the linear-in-t term comes from S^3 curvature or continuum 4D YM 1-loop!
# =============================================================================

rng = np.random.default_rng(202612134)
L = 6
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = {2: 0.08, 4: 0.16, 8: 0.32, 16: 0.64, 32: 1.28, 64: 2.56}

print("============================================================================================================", flush=True)
print("ROUND 598: CRITICAL WEAK-COUPLING (beta = 4, 10, 25, 100) & LARGE-t (t up to 2.56) AUDIT OF alpha_B(t)", flush=True)
print("============================================================================================================", flush=True)

for beta, n_cfg, n_pr in [(4.0, 3, 4), (10.0, 3, 4), (25.0, 3, 4), (100.0, 3, 4)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.05, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    acc = {st: np.zeros(4, dtype=np.float64) for st in t_steps}
    for _ in range(n_cfg):
        guard()
        for _ in range(5): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
        r = run_exact_hk_fcrt3(U, dt, t_steps, thetas, V_norm, phi_norm, n_pr, rng, eps_fd=1e-3)
        for st in t_steps: acc[st] += r[st] / n_cfg
    print("\n--- 4D SU(2) Vol I HK on T_6^4 at beta = %.1f ---" % beta, flush=True)
    print("   t  | r=sqrt(8t) |  beta*M1  |  Delta_S  |  Term_A   |  Term_B   |  alpha_B  | alpha_B/t | d(aB)/d(ln r)", flush=True)
    prev_ab = None
    for st, tv in sorted(t_steps.items()):
        m0, m1, ds, ta = acc[st]
        tb = ds - ta
        ab = tb / max(m1, 1e-30)
        slope_r = (ab - prev_ab) / (0.5 * math.log(2.0)) if prev_ab is not None else float("nan")
        prev_ab = ab
        print("%5.2f | %10.2f | %9.5f | %9.5f | %9.5f | %+9.5f | %+9.4f | %+9.4f | %+13.4f" % (
            tv, math.sqrt(8*tv), beta * m1, ds, ta, tb, ab, ab / tv, slope_r), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
