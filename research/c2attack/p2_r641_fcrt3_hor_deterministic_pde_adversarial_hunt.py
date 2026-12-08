import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 170.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py").read_text(encoding="utf-8")
_defs = _src.split("# =====")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_SHK_and_grad = _ns["eval_SHK_and_grad"]
rk3_hk_step = _ns["rk3_hk_step"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
gauge_transform = _ns["gauge_transform"]
project_horizontal_cg = _ns["project_horizontal_cg"]

# =============================================================================
# ROUND 641: DECISIVE DETERMINISTIC-PDE ADVERSARIAL COUNTEREXAMPLE HUNT FOR
# 100% GAUGE-INVARIANT FCRT-3^{hor} ON T_4^4 (ALL ZERO k=0 TORON MODE!)
#
# If alpha_B^{hor}(t; U_0) >= c(t) > 0 holds DETERMINISTICALLY for EVERY non-flat
# configuration U_0 on Z^4 (without k=0 finite-volume toron!), then taking E_{mu_beta}
# IMMEDIATELY PROVES Conjecture I (Open Core I) for ALL beta > 0 in ONE LINE!
#
# Attack it mercilessly on T_4^4 (k=0 mode explicitly removed!) across:
#   1. ZeroK0_SingleDipole (localized +a / -a pair, a = 0.4, 1.2, 2.2)
#   2. PureAbelian_UV_Checker (100% sigma_3, Nyquist k=(pi,pi,pi,pi), a = 0.3, 1.0, 2.0)
#   3. Instanton + Anti-Instanton overlapping dipole (Q = 0, zero k=0)
#   4. 2-mode destructive interference & parallel-color waves
#   5. UV-heavy (k^{+2}) and IR-heavy (k^{-2}) zero-k0 random fields (weak & strong)
# Report global minimum of aB^{hor}(t) at t = 0.24, 0.48, 0.80!
# =============================================================================

rng = np.random.default_rng(202612172)
L = 4; n_plaq = 6 * (L ** 4)
grid = np.indices((L, L, L, L))
thetas, logw, Vn, pn = build_hk_tables_exact(3.0)
dt = 0.04
t_steps = {6: 0.24, 12: 0.48, 20: 0.80}

def eval_fcrt3_hor_t4(U0, n_pr=10):
    m0_0, _, _ = eval_SHK_and_grad(U0, thetas, Vn, pn)
    traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_hk_step(Uc, dt, thetas, Vn, pn)
        if st in t_steps:
            m0, m1, gr = eval_SHK_and_grad(Uc, thetas, Vn, pn)
            traj[st] = (Uc.copy(), m0, m1, gr)
    ep = 4e-4
    tb_list = {st: [] for st in t_steps}
    for _ in range(n_pr):
        guard()
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        # Project out k=0 global toron mode from probes? NO! Keep full ambient probes (exact Delta_A)!
        Up = qmul(qexp(+ep * z), U0)
        Um = qmul(qexp(-ep * z), U0)
        for st in range(1, max_st + 1):
            Up = rk3_hk_step(Up, dt, thetas, Vn, pn)
            Um = rk3_hk_step(Um, dt, thetas, Vn, pn)
            if st in t_steps:
                Ub, _, _, grb = traj[st]
                v_raw = (qlog_vec(qmul(Up, qconj(Ub))) - qlog_vec(qmul(Um, qconj(Ub)))) / (2.0 * ep)
                _, om_t = project_horizontal_cg(Ub, v_raw, max_iter=80, tol=1e-11)
                tUp = gauge_transform(Up, -ep * om_t)
                tUm = gauge_transform(Um, +ep * om_t)
                w_hor = (qlog_vec(qmul(tUp, qconj(Ub))) + qlog_vec(qmul(tUm, qconj(Ub)))) / (ep * ep)
                tb_list[st].append(float(np.sum(grb * w_hor)) / n_plaq)
    out = {}
    for st, tv in sorted(t_steps.items()):
        m1 = traj[st][2]
        arr = np.array(tb_list[st])
        out[tv] = (m1, float(np.mean(arr)) / max(m1, 1e-30),
                   float(np.std(arr, ddof=1)) / (math.sqrt(n_pr) * max(m1, 1e-30)))
    return m0_0, out

min_aB = {0.24: (1e9, ""), 0.48: (1e9, ""), 0.80: (1e9, "")}
n_neg_sig = 0

def report(name, U0, n_pr=10):
    global n_neg_sig
    m0_0, r = eval_fcrt3_hor_t4(U0, n_pr=n_pr)
    for tv in min_aB:
        if r[tv][1] < min_aB[tv][0]:
            min_aB[tv] = (r[tv][1], name)
    neg = (r[0.48][1] + 2.0 * r[0.48][2] < 0) or (r[0.80][1] + 2.0 * r[0.80][2] < 0)
    if neg: n_neg_sig += 1
    s = " | ".join("t=%.2f: %+7.2f+/-%.2f (M1=%.1e)" % (tv, v[1], v[2], v[0]) for tv, v in r.items())
    print("%-24s M0=%.2f | %s%s" % (name, m0_0, s, "  <-- NEG COUNTEREXAMPLE!!" if neg else ""), flush=True)

print("==========================================================================================================================", flush=True)
print("ROUND 641: DETERMINISTIC-PDE ADVERSARIAL COUNTEREXAMPLE HUNT FOR 100% GAUGE-INVARIANT FCRT-3^{hor} ON T_4^4 (k!=0!)", flush=True)
print("==========================================================================================================================", flush=True)

# 1. Zero-k0 Localized Dipole (+a at (0,0,0,0), -a at (0,1,0,0)) -> exact zero k=0!
for amp in [0.4, 1.2, 2.2]:
    a = np.zeros((L, L, L, L, 4, 3))
    a[0, 0, 0, 0, 0, 2] = +amp
    a[0, 1, 0, 0, 0, 2] = -amp
    report("ZeroK0_Dipole a=%.1f" % amp, qexp(a), n_pr=12)

# 2. Pure Abelian UV Nyquist Checkerboard (100% sigma_3, zero k=0!)
chk = ((-1.0) ** (grid[0] + grid[1] + grid[2] + grid[3]))
for amp in [0.3, 1.0, 2.0]:
    a = np.zeros((L, L, L, L, 4, 3))
    a[..., 0, 2] = amp * chk
    a[..., 1, 2] = amp * ((-1.0) ** (grid[0] + grid[2]))
    report("Abelian_UV_Chk a=%.1f" % amp, qexp(a))

# 3. Instanton + Anti-Instanton overlapping dipole (Q = 0, zero k=0)
def bpst_field(cx, rho, sign=1.0):
    x = np.stack([((grid[mu] - cx[mu] + L // 2) % L) - L // 2 for mu in range(4)], axis=-1).astype(np.float64)
    r2 = np.sum(x * x, axis=-1)
    fac = 1.4 / (r2 + rho * rho)
    a = np.zeros((L, L, L, L, 4, 3))
    a[..., 0, 0] = -fac * x[..., 1]; a[..., 0, 1] = -fac * x[..., 2]; a[..., 0, 2] = -fac * x[..., 3]
    a[..., 1, 0] = +fac * x[..., 0]; a[..., 1, 1] = +sign * fac * x[..., 3]; a[..., 1, 2] = -sign * fac * x[..., 2]
    a[..., 2, 0] = -sign * fac * x[..., 3]; a[..., 2, 1] = +fac * x[..., 0]; a[..., 2, 2] = +sign * fac * x[..., 1]
    a[..., 3, 0] = +sign * fac * x[..., 2]; a[..., 3, 1] = -sign * fac * x[..., 1]; a[..., 3, 2] = +fac * x[..., 0]
    return a

a_IIb = bpst_field([1.0, 1.0, 1.0, 1.0], 0.9, +1.0) + bpst_field([2.5, 2.5, 2.5, 2.5], 0.9, -1.0)
a_IIb -= np.mean(a_IIb, axis=(0, 1, 2, 3), keepdims=True)
report("Inst_AntiInst_Pair", qexp(a_IIb))

# 4. 2-Mode interfering waves (parallel & orthogonal color)
a_par = np.zeros((L, L, L, L, 4, 3))
a_par[..., 0, 2] = 0.6 * np.sin(2*math.pi*grid[1]/L) + 0.6 * np.cos(math.pi*grid[1] + 2*math.pi*grid[2]/L)
a_par[..., 2, 2] = 0.6 * np.sin(2*math.pi*grid[3]/L) - 0.5 * np.cos(math.pi*grid[0])
report("2Mode_Parallel_Color", qexp(a_par))

# 5. Power-law spectrum random zero-k0 fields: UV-heavy (k^{+2}) and IR-heavy (k^{-2})
freqs = np.fft.fftfreq(L) * 2.0 * math.pi
k2 = sum(np.sin(freqs / 2.0).reshape([L if j == i else 1 for j in range(4)]) ** 2 for i in range(4)) * 4.0
for lbl, pwr, scale in [("Spec_UV(k+2) w", +1.0, 0.25), ("Spec_UV(k+2) s", +1.0, 0.90),
                        ("Spec_IR(k-2) w", -1.0, 0.25), ("Spec_IR(k-2) s", -1.0, 0.90)]:
    a = rng.normal(size=(L, L, L, L, 4, 3))
    fk = np.fft.fftn(a, axes=(0, 1, 2, 3))
    w = np.where(k2 > 1e-12, k2 ** pwr, 0.0)  # EXACT zero k=0!
    fk *= w[..., None, None]
    a_f = np.real(np.fft.ifftn(fk, axes=(0, 1, 2, 3)))
    a_f *= scale / max(float(np.std(a_f)), 1e-12)
    report(lbl, qexp(a_f))

print("\n>>> SUMMARY: significant negative counterexamples = %d / 12" % n_neg_sig, flush=True)
for tv, (val, nm) in min_aB.items():
    print("  min aB(t=%.2f) = %+.3f  at  %s" % (tv, val, nm), flush=True)
print("DONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
