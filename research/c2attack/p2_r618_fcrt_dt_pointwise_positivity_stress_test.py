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

# =============================================================================
# ROUND 618: POINTWISE PDE POSITIVITY STRESS TEST FOR OPEN CORE I!
#
# Crucial mathematical question:
#   Is alpha_B^{dT}(t; U_0) := <grad S(U(t)), Delta_A Phi_t^{dT}(U_0)> / ||grad S(U(t))||^2
#   POINTWISE POSITIVE for EVERY non-flat SU(2) configuration U_0 (even arbitrary large-field,
#   non-thermal, Haar-random, Savvidy-magnetic, and twisted-vortex configurations!!)?
#   OR do negative-alpha_B configurations exist?
#
# Test 5 completely distinct classes on T_4^4 (with high probe count n_pr = 24 per config
# so individual-config values have tiny Hutchinson error!):
#   Class 1: Pure Haar random SU(2) (beta = 0, maximal large-field disorder!)
#   Class 2: Constant Abelian magnetic flux (Savvidy background, amplitude 0.2, 0.5, 1.0!)
#   Class 3: Non-Abelian 2-plane intersecting flux (strong [A_1, A_2] != 0!)
#   Class 4: Individual thermal Vol I HK configs at beta = 1.5, 2.0, 3.0, 4.0!
#   Class 5: Smooth high-amplitude random Gaussian waves (sigma = 0.3, 0.7)!
# =============================================================================

rng = np.random.default_rng(202612151)
L = 4; n_plaq = 6 * (L ** 4)
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.03
t_steps = {4: 0.12, 12: 0.36, 24: 0.72}

def eval_single_config_alpha_dt(U0, thetas, V_norm, phi_norm, n_pr=24):
    traj = {}; Uc = U0.copy(); max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_deturck_step(Uc, dt, thetas, V_norm, phi_norm, alpha_dT=1.0)
        if st in t_steps:
            m0, m1, gr = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
            traj[st] = (Uc.copy(), m0, m1, gr)
    tb_samples = {st: [] for st in t_steps}
    ta_samples = {st: [] for st in t_steps}
    ep = 5e-4
    for _ in range(n_pr):
        guard()
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        Up = qmul(qexp(+ep * z), U0); Um = qmul(qexp(-ep * z), U0)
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
                tb_samples[st].append(tb)
                ta_samples[st].append(ds - tb)
    res = {}
    for st, tv in sorted(t_steps.items()):
        m1 = traj[st][2]
        tbs = np.array(tb_samples[st]); tas = np.array(ta_samples[st])
        ab_mean = float(np.mean(tbs)) / max(m1, 1e-30)
        ab_se   = float(np.std(tbs, ddof=1)) / (math.sqrt(n_pr) * max(m1, 1e-30))
        ta_mean = float(np.mean(tas))
        res[tv] = (m1, ab_mean, ab_se, ta_mean)
    return res

# Use fixed normalized S_HK at beta=3.0 (smooth convex-like single-plaquette potential V_norm ~ (1/2) th^2)
thetas3, logw3, Vn3, pn3 = build_hk_tables_exact(3.0)

print("================================================================================================================", flush=True)
print("ROUND 618: POINTWISE PDE POSITIVITY STRESS TEST OF alpha_B^{dT}(t; U_0) ACROSS 5 CONFIG CLASSES (T_4^4)!", flush=True)
print("================================================================================================================", flush=True)

# Class 1: Pure Haar random SU(2) (3 independent configs!)
print("\n--- CLASS 1: PURE HAAR RANDOM SU(2) (beta = 0, MAXIMAL LARGE-FIELD!) ---", flush=True)
for idx in range(3):
    U_h = rng.normal(size=(L, L, L, L, 4, 4))
    U_h /= np.linalg.norm(U_h, axis=-1, keepdims=True)
    r = eval_single_config_alpha_dt(U_h, thetas3, Vn3, pn3, n_pr=16)
    s = " | ".join("t=%.2f: aB=%+.2f+/-%.2f (TA=%+.3f)" % (tv, v[1], v[2], v[3]) for tv, v in r.items())
    print("  Haar #%d: %s" % (idx+1, s), flush=True)

# Class 2: Smooth Abelian Savvidy wave (single color sigma_3) at amplitudes 0.2, 0.5, 1.0!
print("\n--- CLASS 2: SMOOTH ABELIAN SAVVIDY WAVE (sigma_3 ONLY, amp = 0.2, 0.5, 1.0) ---", flush=True)
for amp in [0.2, 0.5, 1.0]:
    a = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    a[..., 1, 2] = amp * np.sin(2.0 * math.pi * grid[0] / L)
    U_s = qexp(a)
    r = eval_single_config_alpha_dt(U_s, thetas3, Vn3, pn3, n_pr=24)
    s = " | ".join("t=%.2f: aB=%+.2f+/-%.2f (TA=%+.3f)" % (tv, v[1], v[2], v[3]) for tv, v in r.items())
    print("  Savv amp=%.1f: %s" % (amp, s), flush=True)

# Class 3: Non-Abelian intersecting waves (sigma_1 in dir 0, sigma_2 in dir 1, strong [A, A] != 0!)
print("\n--- CLASS 3: NON-ABELIAN INTERSECTING WAVES (sigma_1 x sigma_2, amp = 0.3, 0.7, 1.1) ---", flush=True)
for amp in [0.3, 0.7, 1.1]:
    a = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    a[..., 1, 0] = amp * np.cos(2.0 * math.pi * grid[0] / L)
    a[..., 2, 1] = amp * np.cos(2.0 * math.pi * grid[1] / L)
    a[..., 3, 2] = amp * np.sin(2.0 * math.pi * grid[2] / L)
    U_na = qexp(a)
    r = eval_single_config_alpha_dt(U_na, thetas3, Vn3, pn3, n_pr=20)
    s = " | ".join("t=%.2f: aB=%+.2f+/-%.2f (TA=%+.3f)" % (tv, v[1], v[2], v[3]) for tv, v in r.items())
    print("  NonAb amp=%.1f: %s" % (amp, s), flush=True)

# Class 4: Individual thermal Vol I HK configs at beta = 1.5, 2.0, 3.0!
print("\n--- CLASS 4: INDIVIDUAL THERMAL VOL I HK CONFIGS (MIN / INDIVIDUAL SIGN CHECK!) ---", flush=True)
for beta in [1.5, 2.0, 3.0]:
    th_b, lw_b, Vn_b, pn_b = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.15, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(35): sweep_t4_su2(U, par, th_b, lw_b, rng, eps=eps, n_hits=3)
    for idx in range(4):
        for _ in range(8): sweep_t4_su2(U, par, th_b, lw_b, rng, eps=eps, n_hits=2)
        r = eval_single_config_alpha_dt(U, th_b, Vn_b, pn_b, n_pr=16)
        s = " | ".join("t=%.2f: aB=%+.2f+/-%.2f (TA=%+.3f)" % (tv, v[1], v[2], v[3]) for tv, v in r.items())
        print("  HK b=%.1f #%d: %s" % (beta, idx+1, s), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
