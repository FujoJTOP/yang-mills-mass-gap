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

_src = pathlib.Path(__file__).with_name("p2_r612_fcrt_local_deturck_zero_cg_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r612_fcrt_local_deturck_zero_cg_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_SHK_and_grad = _ns["eval_SHK_and_grad"]
rk3_deturck_step = _ns["rk3_deturck_step"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]

rng = np.random.default_rng(202612148)
L = 6; n_plaq = 6 * (L ** 4)
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.03
t_steps = {3: 0.09, 6: 0.18, 12: 0.36, 24: 0.72, 48: 1.44}

print("================================================================================================================", flush=True)
print("ROUND 612B: ZERO-CG LOCAL DE TURCK FCRT-dT AT beta = 4.0, 10.0, 25.0 ON T_6^4!", flush=True)
print("            Exact 4D continuum 1-loop prediction (R605B): c_B^{dT} = 13/(6*pi^2) = +0.2195!", flush=True)
print("================================================================================================================", flush=True)

for beta, n_cfg, n_pr in [(4.0, 3, 5), (10.0, 3, 5), (25.0, 3, 5)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.08, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    acc = {st: np.zeros(4, dtype=np.float64) for st in t_steps}
    for _ in range(n_cfg):
        guard()
        for _ in range(5): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
        traj = {}
        Uc = U.copy()
        max_st = max(t_steps)
        for st in range(1, max_st + 1):
            Uc = rk3_deturck_step(Uc, dt, thetas, V_norm, phi_norm, alpha_dT=1.0)
            if st in t_steps:
                m0, m1, gr = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
                traj[st] = (Uc.copy(), m0, m1, gr)
                acc[st][0] += m1 / n_cfg
        for _ in range(n_pr):
            z = rng.choice([-1.0, 1.0], size=U.shape[:-1] + (3,))
            ep = 5e-4
            Up = qmul(qexp(+ep * z), U); Um = qmul(qexp(-ep * z), U)
            for st in range(1, max_st + 1):
                Up = rk3_deturck_step(Up, dt, thetas, V_norm, phi_norm, alpha_dT=1.0)
                Um = rk3_deturck_step(Um, dt, thetas, V_norm, phi_norm, alpha_dT=1.0)
                if st in t_steps:
                    Ub, m0b, _, grb = traj[st]
                    vp = qlog_vec(qmul(Up, qconj(Ub))); vm = qlog_vec(qmul(Um, qconj(Ub)))
                    wt = (vp + vm) / (ep * ep)
                    tb = float(np.sum(grb * wt)) / n_plaq
                    ds = (eval_SHK_and_grad(Up, thetas, V_norm, phi_norm)[0]
                        + eval_SHK_and_grad(Um, thetas, V_norm, phi_norm)[0] - 2.0 * m0b) / (ep * ep)
                    acc[st][1] += ds / (n_cfg * n_pr)
                    acc[st][2] += (ds - tb) / (n_cfg * n_pr)
                    acc[st][3] += tb / (n_cfg * n_pr)
    print("\n--- 4D SU(2) Vol I HK on T_6^4 at beta = %.1f (ZERO-CG LOCAL DE TURCK FCRT-dT!) ---" % beta, flush=True)
    print("   t  | r=sqrt(8t) | beta*M1 | Delta_S | Term_A_dT | Term_B_dT | alpha_B_dT | d(aB_dT)/d(ln r) | beta_eff_dT", flush=True)
    prev_ab = None
    for st, tv in sorted(t_steps.items()):
        m1, ds, ta, tb = acc[st]
        ab = tb / max(m1, 1e-30)
        sl = (ab - prev_ab) / (0.5 * math.log(2.0)) if prev_ab is not None else float("nan")
        prev_ab = ab
        print("%5.2f | %10.2f | %7.4f | %7.4f | %+9.5f | %+9.5f | %+10.4f | %+16.4f | %+11.4f" % (
            tv, math.sqrt(8*tv), beta * m1, ds, ta, tb, ab, sl, beta - ab), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
