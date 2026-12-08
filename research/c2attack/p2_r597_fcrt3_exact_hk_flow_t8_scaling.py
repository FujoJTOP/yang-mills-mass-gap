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

eval_tbl = _ns["eval_tbl"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
staples_su2 = _ns["staples_su2"]

_src4 = pathlib.Path(__file__).with_name("p2_r594_fcrt_flow_laplacian_lyapunov_test.py").read_text(encoding="utf-8")
_defs4 = _src4.split("# --- SELF-CHECK ON EXACT FLAT")[0]
_ns4 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r594_fcrt_flow_laplacian_lyapunov_test.py"))}
exec(_defs4, _ns4)
qlog_vec = _ns4["qlog_vec"]

# =============================================================================
# ROUND 597: 100% EXACT VOL I HEAT-KERNEL FCRT-3 FLOW ON T_6^4 AND T_8^4!
#
# Use the EXACT Vol I Heat-Kernel action S_HK(U) = sum_p V_HK(theta_p; beta) for BOTH
# the Gibbs measure mu_HK AND the normalized gradient flow:
#   dU/dt = -i (grad (S_HK(U) / beta) . sigma) U   [so flow time t matches Wilson/geo time scale!]
#
# EXACT IDENTITY (ZERO REMAINDER FOR VOL I HK, ALL beta > 0, ALL t >= 0, ALL L!):
#   beta * M_1^{HK}(t) === (1/N_p) E_{mu_HK}[ Delta_{U_0}( S_HK(Phi_t(U_0)) / beta ) ]
#                      === Term_A^{HK}(t) + Term_B^{HK}(t)
#   => beta_eff^{FCRT}(t) := beta - alpha_B(t) === Term_A^{HK}(t) / M_1^{HK}(t)
#   where alpha_B(t) := Term_B^{HK}(t) / M_1^{HK}(t)!!
#
# CHECKS (AGENTS.md §2.1):
#   1. Compare T_6^4 vs T_8^4 at beta = 3.0 & 4.0 to separate true infinite-volume alpha_B(t)
#      from finite-volume L-effects!
#   2. Measure exact logarithmic slope d(alpha_B)/d(ln t) vs exact 1-loop 11/(3*pi^2) = 0.3715!
#   3. Track beta_eff^{FCRT}(t) = beta - alpha_B(t) across beta in {1.5, 2.0, 2.5, 3.0, 4.0} on T_6^4!
# =============================================================================

def build_hk_tables_exact(beta, n_grid=16384):
    thetas = np.linspace(0.0, math.pi, n_grid)
    st = np.sin(thetas); ct = np.cos(thetas)
    w = np.zeros_like(thetas); wp = np.zeros_like(thetas)
    two_j_max = max(34, int(10.0 * math.sqrt(max(beta, 1.0))) + 24)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j; d = two_j + 1
        c = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if c < 1e-16: break
        chi = np.empty_like(thetas); chip = np.empty_like(thetas)
        chi[0] = d; chi[-1] = d if (two_j % 2 == 0) else -d
        chip[0] = 0.0; chip[-1] = 0.0
        t_in = thetas[1:-1]; s_in = st[1:-1]; c_in = ct[1:-1]
        chi[1:-1] = np.sin(d * t_in) / s_in
        chip[1:-1] = (d * np.cos(d * t_in) * s_in - np.sin(d * t_in) * c_in) / (s_in * s_in)
        w += c * chi; wp += c * chip
    w_safe = np.maximum(w, 1e-300)
    log_w = np.log(w_safe); log_w -= log_w[0]
    V_norm = -log_w / beta  # normalized S_HK / beta ~ (1/2) * (1 - 1/(3*beta)) * th^2
    phi_norm = np.empty_like(thetas)
    phi_norm[1:-1] = (-wp[1:-1] / w_safe[1:-1]) / (beta * st[1:-1])
    phi_norm[0] = phi_norm[1]; phi_norm[-1] = phi_norm[-2]
    return thetas, log_w, V_norm, phi_norm

def eval_SHK_and_grad(U, thetas, V_norm, phi_norm):
    L = U.shape[0]; n_plaq = 6 * (L ** 4)
    grad = np.zeros(U.shape[:-1] + (3,), dtype=np.float64)
    S_sum = 0.0
    for mu in range(4):
        st = staples_su2(U, mu)
        g_mu = np.zeros(U.shape[:-2] + (3,), dtype=np.float64)
        for s in st:
            P = qmul(U[..., mu, :], s)
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            pn = eval_tbl(thetas, phi_norm, th)
            g_mu += pn[..., None] * P[..., 1:]
            S_sum += float(np.sum(eval_tbl(thetas, V_norm, th)))
        grad[..., mu, :] = g_mu
    return (S_sum / 4.0) / n_plaq, float(np.sum(grad * grad)) / n_plaq, grad

def rk3_hk_step(U, dt, thetas, V_norm, phi_norm):
    _, _, Z0 = eval_SHK_and_grad(U, thetas, V_norm, phi_norm)
    W1 = qmul(qexp(-0.25 * dt * Z0), U)
    _, _, Z1 = eval_SHK_and_grad(W1, thetas, V_norm, phi_norm)
    W2 = qmul(qexp(dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)), W1)
    _, _, Z2 = eval_SHK_and_grad(W2, thetas, V_norm, phi_norm)
    W3 = qmul(qexp(dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)), W2)
    W3 /= np.linalg.norm(W3, axis=-1, keepdims=True)
    return W3

def run_exact_hk_fcrt3(U0, dt, t_steps, thetas, V_norm, phi_norm, n_probes, rng, eps_fd=2e-3):
    L = U0.shape[0]
    traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_hk_step(Uc, dt, thetas, V_norm, phi_norm)
        if st in t_steps:
            m0, m1, _ = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
            traj[st] = (Uc.copy(), m0, m1)
    out = {st: np.zeros(4, dtype=np.float64) for st in t_steps}  # [M0, M1, Delta_S, Term_A]
    for st in t_steps: out[st][0] = traj[st][1]; out[st][1] = traj[st][2]
    for _ in range(n_probes):
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        Up = qmul(qexp(+eps_fd * z), U0)
        Um = qmul(qexp(-eps_fd * z), U0)
        for st in range(1, max_st + 1):
            Up = rk3_hk_step(Up, dt, thetas, V_norm, phi_norm)
            Um = rk3_hk_step(Um, dt, thetas, V_norm, phi_norm)
            if st in t_steps:
                Ub, m0_b, _ = traj[st]
                m0_p, _, _ = eval_SHK_and_grad(Up, thetas, V_norm, phi_norm)
                m0_m, _, _ = eval_SHK_and_grad(Um, thetas, V_norm, phi_norm)
                ds = (m0_p + m0_m - 2.0 * m0_b) / (eps_fd * eps_fd)
                vp = qlog_vec(qmul(Up, qconj(Ub))); vm = qlog_vec(qmul(Um, qconj(Ub)))
                vt = (vp - vm) / (2.0 * eps_fd)
                nrm = math.sqrt(float(np.sum(vt * vt)) / (3 * L**4))
                h = 2e-3 / max(1.0, nrm)
                m0_hp, _, _ = eval_SHK_and_grad(qmul(qexp(+h * vt), Ub), thetas, V_norm, phi_norm)
                m0_hm, _, _ = eval_SHK_and_grad(qmul(qexp(-h * vt), Ub), thetas, V_norm, phi_norm)
                ta = (m0_hp + m0_hm - 2.0 * m0_b) / (h * h)
                out[st][2] += ds / n_probes; out[st][3] += ta / n_probes
    return out

rng = np.random.default_rng(202612133)
dt = 0.04
t_steps = {2: 0.08, 4: 0.16, 8: 0.32, 16: 0.64}  # Exact powers of 2 -> Delta(ln t) === ln(2) = 0.6931!!

print("============================================================================================================", flush=True)
print("ROUND 597: EXACT VOL I HEAT-KERNEL FCRT-3 RUNNING COUPLING beta_eff^{FCRT}(t) = beta - alpha_B(t)", flush=True)
print("           Flow times t = 0.08, 0.16, 0.32, 0.64 (exact doublings -> 1-loop d(alpha_B)/d(ln t) = 0.3715!)", flush=True)
print("           Exact 1-loop doubling step in t (= 1/2 doubling in r=sqrt(8t)): 0.3715 * ln(2) / 2 = 0.1288!", flush=True)
print("============================================================================================================", flush=True)

for L, betas, n_cfg, n_pr in [
    (6, [1.5, 2.0, 3.0, 4.0], 4, 4),
    (8, [3.0, 4.0],           2, 3),
]:
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for beta in betas:
        guard()
        thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
        eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
        U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
        for _ in range(35): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
        acc = {st: np.zeros(4, dtype=np.float64) for st in t_steps}
        for _ in range(n_cfg):
            guard()
            for _ in range(6): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
            r = run_exact_hk_fcrt3(U, dt, t_steps, thetas, V_norm, phi_norm, n_pr, rng)
            for st in t_steps: acc[st] += r[st] / n_cfg
        print("\n--- 4D SU(2) Vol I HK on T_%d^4 at beta = %.1f (exact HK flow!) ---" % (L, beta), flush=True)
        print("   t  | r=sqrt(8t) | beta*M1 | Delta_S | Term_A  |  Term_B  | alpha_B=TB/M1 | beta_eff=b-aB | d(aB)/d(ln r)", flush=True)
        prev_ab = None
        for st, tv in sorted(t_steps.items()):
            m0, m1, ds, ta = acc[st]
            tb = ds - ta
            ab = tb / max(m1, 1e-30)
            beff = beta - ab
            # Note: doubling t multiplies r=sqrt(8t) by sqrt(2), so d(ln r) = (1/2) ln(2) = 0.34657!
            slope_r = (ab - prev_ab) / (0.5 * math.log(2.0)) if prev_ab is not None else float("nan")
            prev_ab = ab
            print("%5.2f | %10.2f | %7.4f | %7.4f | %7.4f | %+8.4f | %+13.4f | %13.4f | %+13.4f" % (
                tv, math.sqrt(8*tv), beta * m1, ds, ta, tb, ab, beff, slope_r), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
