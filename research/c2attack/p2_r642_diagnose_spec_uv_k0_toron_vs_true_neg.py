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

peak_bytes = 180_000_000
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
# ROUND 642: DECISIVE DIAGNOSIS OF R641's Spec_UV(k+2) w NEGATIVE COUNTEREXAMPLE!
#
# Tests THREE crisp hypotheses:
#   Hyp A (Finite-volume k=0 toron artifact):
#     Measure Polyakov-loop toron deviation & k=0 Fourier fraction of Ub(t=0.80)
#     and grb(t=0.80), AND repeat with k=0 projected out of probes z, AND on T_6^4!
#   Hyp B (Genuine UV-to-IR sign-adversarial deterministic PDE counterexample!):
#     Construct A_0(pm) = A_UV +/- eps * A_IR (with A_UV random UV-heavy, A_IR single
#     IR sin-wave, exact zero k=0). If <grad S(A_t), W_t> flips sign between +eps
#     and -eps (giving a huge NEGATIVE aB^{hor}!), then deterministic pointwise
#     positivity of Term_B^{hor}(t; U_0) is RIGOROUSLY FALSE ([NG]) even on Z^4!
#   Hyp C (Ensemble average over +/- eps & random phases):
#     Check whether averaging over +/- A_IR (symmetric ensemble) restores strictly
#     positive alpha_B^{hor} > 0!
# =============================================================================

thetas, logw, Vn, pn = build_hk_tables_exact(3.0)
dt = 0.04

def eval_fcrt3_hor_diag(U0, t_steps, n_pr=16, seed=202612173, proj_k0_probes=False):
    L = U0.shape[0]
    n_plaq = 6 * (L ** 4)
    r = np.random.default_rng(seed)
    traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_hk_step(Uc, dt, thetas, Vn, pn)
        if st in t_steps:
            m0, m1, gr = eval_SHK_and_grad(Uc, thetas, Vn, pn)
            # Check k=0 Fourier fraction of gr and Polyakov loops of Uc
            gr_k0 = np.mean(gr, axis=(0, 1, 2, 3), keepdims=True)
            k0_gr_frac = float(np.sum(gr_k0 ** 2) / max(np.sum(gr ** 2), 1e-30))
            # Polyakov loop mean deviation from 1 along mu=0
            P0 = Uc[..., 0, :]
            for _ in range(L - 1):
                P0 = qmul(P0, np.roll(Uc[..., 0, :], -1, axis=0))
            poly_dev = float(np.mean(1.0 - np.abs(P0[..., 0])))
            traj[st] = (Uc.copy(), m0, m1, gr, k0_gr_frac, poly_dev)
    ep = 4e-4
    tb_all = {st: [] for st in t_steps}
    tb_k0 = {st: [] for st in t_steps}
    tb_nz = {st: [] for st in t_steps}
    for _ in range(n_pr):
        guard()
        z = r.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        if proj_k0_probes:
            z = z - np.mean(z, axis=(0, 1, 2, 3), keepdims=True)
        Up = qmul(qexp(+ep * z), U0)
        Um = qmul(qexp(-ep * z), U0)
        for st in range(1, max_st + 1):
            Up = rk3_hk_step(Up, dt, thetas, Vn, pn)
            Um = rk3_hk_step(Um, dt, thetas, Vn, pn)
            if st in t_steps:
                Ub, _, _, grb, _, _ = traj[st]
                v_raw = (qlog_vec(qmul(Up, qconj(Ub))) - qlog_vec(qmul(Um, qconj(Ub)))) / (2.0 * ep)
                _, om_t = project_horizontal_cg(Ub, v_raw, max_iter=80, tol=1e-11)
                tUp = gauge_transform(Up, -ep * om_t)
                tUm = gauge_transform(Um, +ep * om_t)
                w_hor = (qlog_vec(qmul(tUp, qconj(Ub))) + qlog_vec(qmul(tUm, qconj(Ub)))) / (ep * ep)
                gr_k0 = np.mean(grb, axis=(0, 1, 2, 3), keepdims=True)
                w_k0 = np.mean(w_hor, axis=(0, 1, 2, 3), keepdims=True)
                tb_all[st].append(float(np.sum(grb * w_hor)) / n_plaq)
                tb_k0[st].append(float(np.sum(gr_k0 * w_k0) * (L ** 4)) / n_plaq)
                tb_nz[st].append(float(np.sum((grb - gr_k0) * (w_hor - w_k0))) / n_plaq)
    res = {}
    for st, tv in sorted(t_steps.items()):
        _, m0, m1, _, k0f, pdev = traj[st]
        a_all = np.array(tb_all[st])
        a_k0 = np.array(tb_k0[st])
        a_nz = np.array(tb_nz[st])
        res[tv] = {
            "m0": m0, "m1": m1, "k0_gr_frac": k0f, "poly_dev": pdev,
            "aB": float(np.mean(a_all)) / max(m1, 1e-30),
            "se": float(np.std(a_all, ddof=1)) / (math.sqrt(n_pr) * max(m1, 1e-30)),
            "aB_k0": float(np.mean(a_k0)) / max(m1, 1e-30),
            "aB_nz": float(np.mean(a_nz)) / max(m1, 1e-30),
            "se_nz": float(np.std(a_nz, ddof=1)) / (math.sqrt(n_pr) * max(m1, 1e-30)),
        }
    return res

def make_spec_uv(L, scale, seed):
    r = np.random.default_rng(seed)
    freqs = np.fft.fftfreq(L) * 2.0 * math.pi
    k2 = sum(np.sin(freqs / 2.0).reshape([L if j == i else 1 for j in range(4)]) ** 2 for i in range(4)) * 4.0
    a = r.normal(size=(L, L, L, L, 4, 3))
    fk = np.fft.fftn(a, axes=(0, 1, 2, 3))
    w = np.where(k2 > 1e-12, k2, 0.0)
    fk *= w[..., None, None]
    a_f = np.real(np.fft.ifftn(fk, axes=(0, 1, 2, 3)))
    a_f *= scale / max(float(np.std(a_f)), 1e-12)
    return a_f

print("========================================================================================================================", flush=True)
print("ROUND 642: DECISIVE DIAGNOSIS OF R641's Spec_UV(k+2) w NEGATIVE COUNTEREXAMPLE (HYP A: k=0 TORON vs HYP B: UV->IR SIGN!)", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: Reproduce Spec_UV(k+2) w on T_4^4 and T_6^4, decomposing k=0 vs k!=0!
t_steps_4 = {6: 0.24, 12: 0.48, 20: 0.80}
for L_cur, n_pr_cur in [(4, 24), (6, 12)]:
    a_uv = make_spec_uv(L_cur, 0.25, seed=7771)
    U_uv = qexp(a_uv)
    for pk0 in ([False, True] if L_cur == 4 else [False]):
        res = eval_fcrt3_hor_diag(U_uv, t_steps_4, n_pr=n_pr_cur, seed=9001, proj_k0_probes=pk0)
        print("\n--- PART 1: Spec_UV(k+2) w (scale=0.25) on T_%d^4 (proj_k0_probes=%s, n_pr=%d) ---" % (L_cur, pk0, n_pr_cur), flush=True)
        for tv, d in res.items():
            print("  t=%.2f: M1=%.2e | k0_gr=%.4f | poly=%.4f | aB=%+7.2f+/-%.2f | aB_k0=%+6.2f | aB_nz=%+7.2f+/-%.2f" %
                  (tv, d["m1"], d["k0_gr_frac"], d["poly_dev"], d["aB"], d["se"], d["aB_k0"], d["aB_nz"], d["se_nz"]), flush=True)

# PART 2: EXPLICIT HYPOTHESIS B TEST — UV-to-IR SIGN-ADVERSARIAL COUNTEREXAMPLE!
# A_0(s) = A_UV + s * eps * A_IR  (s in {+1, -1}, ZERO k=0!)
# Also test on BOTH T_4^4 AND T_6^4 (to prove it is NOT a finite-volume toron artifact)!
print("\n========================================================================================================================", flush=True)
print("PART 2: HYPOTHESIS B — EXPLICIT UV-TO-IR SIGN-ADVERSARIAL PDE TEST: A_0(pm) = A_UV +/- eps * A_IR (k!=0 ONLY!)", flush=True)
print("========================================================================================================================", flush=True)

for L_cur, n_pr_cur in [(4, 24), (6, 10)]:
    a_uv = make_spec_uv(L_cur, 0.35, seed=8881)
    grid = np.indices((L_cur, L_cur, L_cur, L_cur))
    a_ir = np.zeros((L_cur, L_cur, L_cur, L_cur, 4, 3))
    # Pure k_IR = (0, 2pi/L, 0, 0) transverse wave, strictly k != 0!
    a_ir[..., 0, 2] = np.sin(2.0 * math.pi * grid[1] / L_cur)
    a_ir[..., 2, 1] = np.cos(2.0 * math.pi * grid[3] / L_cur)
    # First measure induced IR gradient at t=0.80 from A_UV alone, then align A_IR!
    U_base = qexp(a_uv)
    Uc = U_base.copy()
    for _ in range(20): Uc = rk3_hk_step(Uc, dt, thetas, Vn, pn)
    _, m1_base, gr_base = eval_SHK_and_grad(Uc, thetas, Vn, pn)
    # Use a_ir aligned with the actual k_IR Fourier mode of W_t or just scan eps with +/- signs!
    # Even cleaner: compute W_t for A_UV alone (averaged over 16 probes), take its pure k!=0 IR component,
    # and set a_ir_adv = +/- eps * W_IR_hat!!
    r_w = np.random.default_rng(12345)
    ep = 4e-4
    w_sum = np.zeros_like(a_uv)
    n_w = 12 if L_cur == 4 else 6
    for _ in range(n_w):
        guard()
        z = r_w.choice([-1.0, 1.0], size=a_uv.shape)
        Up = qmul(qexp(+ep * z), U_base)
        Um = qmul(qexp(-ep * z), U_base)
        for _ in range(20):
            Up = rk3_hk_step(Up, dt, thetas, Vn, pn)
            Um = rk3_hk_step(Um, dt, thetas, Vn, pn)
        v_raw = (qlog_vec(qmul(Up, qconj(Uc))) - qlog_vec(qmul(Um, qconj(Uc)))) / (2.0 * ep)
        _, om_t = project_horizontal_cg(Uc, v_raw, max_iter=80, tol=1e-11)
        tUp = gauge_transform(Up, -ep * om_t)
        tUm = gauge_transform(Um, +ep * om_t)
        w_sum += (qlog_vec(qmul(tUp, qconj(Uc))) + qlog_vec(qmul(tUm, qconj(Uc)))) / (ep * ep)
    w_mean = w_sum / n_w
    # Extract ONLY lowest nonzero IR shell (k2 == 4*sin^2(pi/L)) of w_mean!
    freqs = np.fft.fftfreq(L_cur) * 2.0 * math.pi
    k2 = sum(np.sin(freqs / 2.0).reshape([L_cur if j == i else 1 for j in range(4)]) ** 2 for i in range(4)) * 4.0
    k2_min = 4.0 * (math.sin(math.pi / L_cur) ** 2)
    fk_w = np.fft.fftn(w_mean, axes=(0, 1, 2, 3))
    mask_ir = (np.abs(k2 - k2_min) < 1e-6)
    fk_ir = np.where(mask_ir[..., None, None], fk_w, 0.0)
    a_ir_adv = np.real(np.fft.ifftn(fk_ir, axes=(0, 1, 2, 3)))
    a_ir_adv /= max(float(np.std(a_ir_adv)), 1e-12)
    print("\n--- T_%d^4 ADVERSARIAL UV + s*eps*IR (s=+1 aligned, s=-1 ANTI-ALIGNED with W_IR; pure k2=%.4f!) ---" %
          (L_cur, k2_min), flush=True)
    eps_val = 0.06
    res_p = eval_fcrt3_hor_diag(qexp(a_uv + eps_val * a_ir_adv), {12: 0.48, 20: 0.80}, n_pr=n_pr_cur, seed=5555)
    res_m = eval_fcrt3_hor_diag(qexp(a_uv - eps_val * a_ir_adv), {12: 0.48, 20: 0.80}, n_pr=n_pr_cur, seed=5555)
    for tv in [0.48, 0.80]:
        dp, dm = res_p[tv], res_m[tv]
        # Ensemble average of Term_B and M1 over s in {+1, -1}:
        tb_p = dp["aB"] * dp["m1"]; tb_m = dm["aB"] * dm["m1"]
        aB_avg = (tb_p + tb_m) / max(dp["m1"] + dm["m1"], 1e-30)
        print("  t=%.2f | s=+1: aB=%+8.2f+/-%.2f (aB_nz=%+8.2f, M1=%.2e)" % (tv, dp["aB"], dp["se"], dp["aB_nz"], dp["m1"]), flush=True)
        print("  t=%.2f | s=-1: aB=%+8.2f+/-%.2f (aB_nz=%+8.2f, M1=%.2e)" % (tv, dm["aB"], dm["se"], dm["aB_nz"], dm["m1"]), flush=True)
        print("  t=%.2f | SYMMETRIC ENSEMBLE AVG (+1 & -1): aB_ens = %+8.2f" % (tv, aB_avg), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
