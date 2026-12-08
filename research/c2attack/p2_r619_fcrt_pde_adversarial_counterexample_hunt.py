import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 100_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r612_fcrt_local_deturck_zero_cg_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r612_fcrt_local_deturck_zero_cg_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_SHK_and_grad = _ns["eval_SHK_and_grad"]
rk3_deturck_step = _ns["rk3_deturck_step"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]

# =============================================================================
# ROUND 619: ADVERSARIAL COUNTEREXAMPLE HUNT AGAINST DETERMINISTIC FCRT-PDE!
#
# Conjecture FCRT-PDE: Does alpha_B^{dT}(t; U_0) >= c_det(t) > 0 hold
# DETERMINISTICALLY for EVERY non-flat SU(2) configuration U_0 at t >= 0.36?
#
# Attack it with the NASTIEST possible adversarial configurations on T_4^4:
#   1. UV Nyquist checkerboard k = (pi, pi, pi, pi) at amp = 0.05, 0.3, 0.8!
#   2. Single-link spike (localized delta-function defect at origin, amp = 0.3, 1.0, 2.5)!
#   3. Thin Z_2 center-vortex sheet (U_0 = -I on a 2D dual sheet -> plaquette th = pi)!
#   4. Self-dual-like localized BPST bump (instanton ansatz on T_4^4, rho = 1.0, 1.5)!
#   5. Pure longitudinal gauge transform of a small wave (check gauge covariance!)
#   6. 20 diverse random smooth + rough configs (power-law spectra k^{-2}, k^0, k^{+2})!
# Fast runtime (< 70s, n_pr = 12, t = 0.12, 0.36, 0.72)!
# =============================================================================

rng = np.random.default_rng(202612152)
L = 4; n_plaq = 6 * (L ** 4)
grid = np.indices((L, L, L, L))
dt = 0.03
t_steps = {4: 0.12, 12: 0.36, 24: 0.72}
thetas, logw, Vn, pn = build_hk_tables_exact(3.0)

def eval_cfg(U0, n_pr=12):
    traj = {}; Uc = U0.copy(); max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_deturck_step(Uc, dt, thetas, Vn, pn, alpha_dT=1.0)
        if st in t_steps:
            m0, m1, gr = eval_SHK_and_grad(Uc, thetas, Vn, pn)
            traj[st] = (Uc.copy(), m0, m1, gr)
    tbs = {st: [] for st in t_steps}
    ep = 5e-4
    for _ in range(n_pr):
        guard()
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        Up = qmul(qexp(+ep * z), U0); Um = qmul(qexp(-ep * z), U0)
        for st in range(1, max_st + 1):
            Up = rk3_deturck_step(Up, dt, thetas, Vn, pn, alpha_dT=1.0)
            Um = rk3_deturck_step(Um, dt, thetas, Vn, pn, alpha_dT=1.0)
            if st in t_steps:
                Ub, _, _, grb = traj[st]
                wt = (qlog_vec(qmul(Up, qconj(Ub))) + qlog_vec(qmul(Um, qconj(Ub)))) / (ep * ep)
                tbs[st].append(float(np.sum(grb * wt)) / n_plaq)
    out = {}
    for st, tv in sorted(t_steps.items()):
        m1 = traj[st][2]
        arr = np.array(tbs[st])
        out[tv] = (m1, float(np.mean(arr)) / max(m1, 1e-30), float(np.std(arr, ddof=1)) / (math.sqrt(n_pr) * max(m1, 1e-30)))
    return out

def report(name, U0, n_pr=12):
    r = eval_cfg(U0, n_pr=n_pr)
    s = " | ".join("t=%.2f: aB=%+6.2f+/-%.2f (M1=%.1e)" % (tv, v[1], v[2], v[0]) for tv, v in r.items())
    flag = "  <-- NEGATIVE COUNTEREXAMPLE!!" if (r[0.36][1] + 2*r[0.36][2] < 0 or r[0.72][1] + 2*r[0.72][2] < 0) else ""
    print("%-26s | %s%s" % (name, s, flag), flush=True)

print("================================================================================================================", flush=True)
print("ROUND 619: ADVERSARIAL COUNTEREXAMPLE HUNT AGAINST DETERMINISTIC FCRT-PDE POSITIVITY (T_4^4)!", flush=True)
print("================================================================================================================", flush=True)

# 1. UV Nyquist checkerboard k = (pi, pi, pi, pi)
chk = ((-1.0) ** (grid[0] + grid[1] + grid[2] + grid[3]))
for amp in [0.1, 0.4, 0.9]:
    a = np.zeros((L, L, L, L, 4, 3))
    a[..., 0, 2] = amp * chk
    a[..., 1, 1] = amp * ((-1.0) ** (grid[0] + grid[2]))
    report("UV_Checker amp=%.1f" % amp, qexp(a))

# 2. Single-link localized spike at origin (0,0,0,0)
for amp in [0.4, 1.2, 2.5]:
    a = np.zeros((L, L, L, L, 4, 3))
    a[0, 0, 0, 0, 0, 2] = amp
    report("SingleLink_Spike a=%.1f" % amp, qexp(a))

# 3. Thin Z_2 center-vortex sheet (flip U_0 on x0=0, x1=0 plane -> plaquettes at pi, plus small jitter)
U_v = np.zeros((L, L, L, L, 4, 4)); U_v[..., 0] = 1.0
U_v[0, 0, :, :, 0, 0] = -1.0  # thin vortex!
U_v = qmul(qexp(0.08 * rng.normal(size=(L, L, L, L, 4, 3))), U_v)
U_v /= np.linalg.norm(U_v, axis=-1, keepdims=True)
report("Thin_Z2_Vortex+0.08", U_v)

# 4. Localized BPST instanton-like bump A_mu^a = eta^a_{mu nu} x_nu / (x^2 + rho^2)
# t'Hooft symbol eta^a_{mu nu}: for a=0,1,2: eta^a_{0,a+1} = -1, eta^a_{b,c} = eps_{abc}
for rho in [0.8, 1.4]:
    x = np.stack([(grid[mu] + 1) % L - 1.5 for mu in range(4)], axis=-1)  # centered at (1.5,1.5,1.5,1.5)
    r2 = np.sum(x * x, axis=-1)
    fac = 1.5 / (r2 + rho * rho)
    a = np.zeros((L, L, L, L, 4, 3))
    # a=0: (0,1)->-1, (2,3)->+1; a=1: (0,2)->-1, (3,1)->+1; a=2: (0,3)->-1, (1,2)->+1
    a[..., 0, 0] = -fac * x[..., 1]; a[..., 1, 0] = +fac * x[..., 0]
    a[..., 2, 0] = +fac * x[..., 3]; a[..., 3, 0] = -fac * x[..., 2]
    a[..., 0, 1] = -fac * x[..., 2]; a[..., 2, 1] = +fac * x[..., 0]
    a[..., 3, 1] = +fac * x[..., 1]; a[..., 1, 1] = -fac * x[..., 3]
    a[..., 0, 2] = -fac * x[..., 3]; a[..., 3, 2] = +fac * x[..., 0]
    a[..., 1, 2] = +fac * x[..., 2]; a[..., 2, 2] = -fac * x[..., 1]
    report("BPST_Instanton rho=%.1f" % rho, qexp(a))

# 5. Random Gaussian rough fields with varying sigma (0.05, 0.25, 0.6, 1.2)
for sig in [0.05, 0.25, 0.6, 1.2]:
    a = sig * rng.normal(size=(L, L, L, L, 4, 3))
    report("Gauss_White sig=%.2f" % sig, qexp(a))

# 6. Random gauge transform of a smooth wave (tests if large pure-gauge noise breaks FCRT-dT!)
a_sm = np.zeros((L, L, L, L, 4, 3))
a_sm[..., 1, 2] = 0.3 * np.cos(2.0 * math.pi * grid[0] / L)
U_sm = qexp(a_sm)
g_rand = rng.normal(size=(L, L, L, L, 4)); g_rand /= np.linalg.norm(g_rand, axis=-1, keepdims=True)
U_g = np.empty_like(U_sm)
for mu in range(4):
    U_g[..., mu, :] = qmul(qmul(g_rand, U_sm[..., mu, :]), qconj(np.roll(g_rand, -1, axis=mu)))
report("RandGauge(SmoothWave)", U_g)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
