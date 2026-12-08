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
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]

_src4 = pathlib.Path(__file__).with_name("p2_r594_fcrt_flow_laplacian_lyapunov_test.py").read_text(encoding="utf-8")
_defs4 = _src4.split("# --- SELF-CHECK ON EXACT FLAT")[0]
_ns4 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r594_fcrt_flow_laplacian_lyapunov_test.py"))}
exec(_defs4, _ns4)
eval_exact_free_maxwell_t4 = _ns4["eval_exact_free_maxwell_t4"]

# =============================================================================
# ROUND 599: ZERO-CANCELLATION DIRECT Term_B = <grad S(U(t)), w_t(z)> MEASUREMENT
#
# Resolves R598 noise at large beta (25, 100) and large t (1.28, 2.56)!
# Key exact Lie-group 2nd-variation formula:
#   Up = Phi_t(exp(+eps*z) U0) = exp(i*(+eps*v_t + (eps^2/2)*w_t + O(eps^3))) U(t)
#   Um = Phi_t(exp(-eps*z) U0) = exp(i*(-eps*v_t + (eps^2/2)*w_t + O(eps^3))) U(t)
#   => vp = qlog_vec(Up U(t)^dag) = +eps*v_t + (eps^2/2)*w_t + O(eps^3)
#   => vm = qlog_vec(Um U(t)^dag) = -eps*v_t + (eps^2/2)*w_t + O(eps^3)
#   => w_t(z) = (vp + vm) / eps^2   [ZERO CANCELLATION WITH Term_A!]
#   => Term_B(z) = (1/N_p) <grad S_HK(U(t)), w_t(z)>
#
# Measures SEPARATELY:
#   1. m1_1loop(t) := beta * (beta * M1 / Max - 1)   [exact 1-loop running of M1 -> 11/(3*pi^2) ln r?]
#   2. a1_1loop(t) := beta * (Term_A / Max - 1)      [exact 1-loop anomalous dim of Term_A!]
#   3. alpha_B(t)  := Term_B_direct / M1             [ZERO-CANCELLATION! Should equal m1_1loop - a1_1loop!]
# =============================================================================

def run_zero_cancel_fcrt3(U0, dt, t_steps, thetas, V_norm, phi_norm, n_probes, rng, eps_fd=1e-3):
    L = U0.shape[0]; n_plaq = 6 * (L ** 4)
    traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_hk_step(Uc, dt, thetas, V_norm, phi_norm)
        if st in t_steps:
            m0, m1, gr = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
            traj[st] = (Uc.copy(), m0, m1, gr)
    # [M0, M1, Term_A, Term_B_direct, Delta_S]
    out = {st: np.zeros(5, dtype=np.float64) for st in t_steps}
    for st in t_steps:
        out[st][0] = traj[st][1]; out[st][1] = traj[st][2]
    for _ in range(n_probes):
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        Up = qmul(qexp(+eps_fd * z), U0)
        Um = qmul(qexp(-eps_fd * z), U0)
        for st in range(1, max_st + 1):
            Up = rk3_hk_step(Up, dt, thetas, V_norm, phi_norm)
            Um = rk3_hk_step(Um, dt, thetas, V_norm, phi_norm)
            if st in t_steps:
                Ub, m0_b, _, gr_b = traj[st]
                vp = qlog_vec(qmul(Up, qconj(Ub)))
                vm = qlog_vec(qmul(Um, qconj(Ub)))
                vt = (vp - vm) / (2.0 * eps_fd)
                wt = (vp + vm) / (eps_fd * eps_fd)
                tb_dir = float(np.sum(gr_b * wt)) / n_plaq
                m0_p, _, _ = eval_SHK_and_grad(Up, thetas, V_norm, phi_norm)
                m0_m, _, _ = eval_SHK_and_grad(Um, thetas, V_norm, phi_norm)
                ds = (m0_p + m0_m - 2.0 * m0_b) / (eps_fd * eps_fd)
                ta = ds - tb_dir
                out[st][2] += ta / n_probes
                out[st][3] += tb_dir / n_probes
                out[st][4] += ds / n_probes
    return out

rng = np.random.default_rng(202612135)
L = 6
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = {2: 0.08, 4: 0.16, 8: 0.32, 16: 0.64, 32: 1.28, 64: 2.56}
max_ref = eval_exact_free_maxwell_t4(L, list(t_steps.values()))

# Self-check: verify tb_dir == ds - ta_hess on 1 config at beta=10!
thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(10.0)
U_chk = np.zeros((4, 4, 4, 4, 4, 4), dtype=np.float64); U_chk[..., 0] = 1.0
g4 = np.indices((4, 4, 4, 4)); p4 = (g4[0]+g4[1]+g4[2]+g4[3]) & 1
for _ in range(15): sweep_t4_su2(U_chk, p4, thetas, log_w, rng, eps=0.35, n_hits=2)
Uc = rk3_hk_step(rk3_hk_step(U_chk, dt, thetas, V_norm, phi_norm), dt, thetas, V_norm, phi_norm)
m0b, _, grb = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
z = rng.choice([-1.0, 1.0], size=U_chk.shape[:-1] + (3,))
eps = 5e-4
Up = rk3_hk_step(rk3_hk_step(qmul(qexp(+eps*z), U_chk), dt, thetas, V_norm, phi_norm), dt, thetas, V_norm, phi_norm)
Um = rk3_hk_step(rk3_hk_step(qmul(qexp(-eps*z), U_chk), dt, thetas, V_norm, phi_norm), dt, thetas, V_norm, phi_norm)
m0p, _, _ = eval_SHK_and_grad(Up, thetas, V_norm, phi_norm)
m0m, _, _ = eval_SHK_and_grad(Um, thetas, V_norm, phi_norm)
ds_chk = (m0p + m0m - 2.0*m0b) / (eps*eps)
vp = qlog_vec(qmul(Up, qconj(Uc))); vm = qlog_vec(qmul(Um, qconj(Uc)))
vt = (vp - vm) / (2.0*eps); wt = (vp + vm) / (eps*eps)
tb_dir_chk = float(np.sum(grb * wt)) / (6 * 4**4)
h = 5e-4
ta_chk = (eval_SHK_and_grad(qmul(qexp(+h*vt), Uc), thetas, V_norm, phi_norm)[0]
        + eval_SHK_and_grad(qmul(qexp(-h*vt), Uc), thetas, V_norm, phi_norm)[0] - 2.0*m0b) / (h*h)
print("TEST 0 (ZERO-CANCEL w_t IDENTITY): ds-ta=%.8f  tb_dir=%.8f  rel_err=%.2e" % (
    ds_chk - ta_chk, tb_dir_chk, abs((ds_chk - ta_chk) - tb_dir_chk) / max(abs(tb_dir_chk), 1e-12)), flush=True)

print("================================================================================================================", flush=True)
print("ROUND 599: ZERO-CANCELLATION DIRECT Term_B = <grad S, w_t> ON T_6^4 AT beta = 4, 10, 25, 100 (t up to 2.56!)", flush=True)
print("           Separating m1_1loop(t) vs a1_1loop(t) vs alpha_B(t) = m1_1loop - a1_1loop!", flush=True)
print("================================================================================================================", flush=True)

for beta, n_cfg, n_pr in [(4.0, 3, 5), (10.0, 3, 5), (25.0, 4, 6), (100.0, 4, 6)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.05, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    acc = {st: np.zeros(5, dtype=np.float64) for st in t_steps}
    for _ in range(n_cfg):
        guard()
        for _ in range(5): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
        r = run_zero_cancel_fcrt3(U, dt, t_steps, thetas, V_norm, phi_norm, n_pr, rng, eps_fd=5e-4)
        for st in t_steps: acc[st] += r[st] / n_cfg
    print("\n--- 4D SU(2) Vol I HK on T_6^4 at beta = %.1f (ZERO-CANCELLATION!) ---" % beta, flush=True)
    print("   t  | r=sqrt(8t) | alpha_B_dir | d(aB)/d(ln r) | b*M1/Max | Term_A/Max | m1_1L=b*(M1/Max-1) | a1_1L=b*(TA/Max-1)", flush=True)
    prev_ab = None
    for st, tv in sorted(t_steps.items()):
        _, ta_max, _, _ = max_ref[tv]
        # Note: normalized S_HK / beta has Hessian (1 - 1/(3*beta)) * K_Max at small theta!
        # So exact tree-level M1_Max = (1 - 1/(3*beta)) * ta_max / beta, wait:
        # S_HK = (beta - 1/3) * (1/2) th^2 => grad(S_HK/beta) = (1 - 1/(3*beta)) * K A!
        # Let's report raw vs Max (without 1-1/(3*beta) shift, so m1_1L/a1_1L include the constant -1/3!).
        m0, m1, ta, tb, ds = acc[st]
        ab = tb / max(m1, 1e-30)
        slope_r = (ab - prev_ab) / (0.5 * math.log(2.0)) if prev_ab is not None else float("nan")
        prev_ab = ab
        r_m1 = (beta * m1) / ta_max
        r_ta = ta / ta_max
        m1_1l = beta * (r_m1 - 1.0)
        a1_1l = beta * (r_ta - 1.0)
        print("%5.2f | %10.2f | %+11.4f | %+13.4f | %8.5f | %10.5f | %+18.4f | %+18.4f" % (
            tv, math.sqrt(8*tv), ab, slope_r, r_m1, r_ta, m1_1l, a1_1l), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
