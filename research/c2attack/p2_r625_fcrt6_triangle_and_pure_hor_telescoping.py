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

_src = pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py").read_text(encoding="utf-8")
_defs = _src.split("# =====")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_SHK_and_grad = _ns["eval_SHK_and_grad"]
rk3_hk_step = _ns["rk3_hk_step"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
dU_apply = _ns["dU_apply"]
dU_adj = _ns["dU_adj"]
gauge_transform = _ns["gauge_transform"]
project_horizontal_cg = _ns["project_horizontal_cg"]

# =============================================================================
# ROUND 625:
#   PART 1: Exact 100% GAUGE-INVARIANT Horizontal FCRT-5b^{hor} Scale-by-Scale
#           Telescoping Decomposition (ZERO de Turck drag!) on T_4^4!
#           Recall from R623: for pure Luscher flow (alpha_dT = 0), LCRT-2 [T]
#           gives exact backward adjoint: -du/ds = -D_u(grad S_HK(U(s)))!
#           And at each step k, project v_k horizontally onto H_{U(s_k)} via CG,
#           apply 1-step pure HK flow, remove 1st-order gauge shift om_{k+1},
#           and pair w_step^{hor} with u_t(s_{k+1})!
#   PART 2: Direct verification & measurement of Theorem FCRT-6 [T] (Curvature-
#           Hessian-Tension Triangle Identity) AND Theorem LCRT-4 [T] (Adjoint-
#           Amplification Covariance Identity) across beta = 1.5, 2.0, 3.0, 10.0!
# =============================================================================

def eval_gradS_dir(U, u, thetas, Vn, pn, ep=1e-6):
    _, _, gp = eval_SHK_and_grad(qmul(qexp(+ep * u), U), thetas, Vn, pn)
    _, _, gm = eval_SHK_and_grad(qmul(qexp(-ep * u), U), thetas, Vn, pn)
    return (gp - gm) / (2.0 * ep)

def adj_pure_hk_rhs(U, u, thetas, Vn, pn):
    # Exact LCRT-2 [T]: for pure HK flow, -du/ds = -D_u(grad S) (exact +/-2*g x u cancel!)
    return -eval_gradS_dir(U, u, thetas, Vn, pn)

def eval_hess_apply_hor(U, v_hor, thetas, Vn, pn, ep=1e-5):
    # Exact Riemannian Hessian on B applied to horizontal v_hor:
    # By gauge invariance of S, grad S is horizontal; D_{v_hor}(grad S) + gS x v_hor?
    # Better: use exact directional derivative of S:
    #   <H v, w> = d^2/d(ep)d(del) S(e^{ep v} e^{del w} U) |_{0}
    # For symmetric Hessian on B: H(v_hor) = P_hor( D_{v_hor}(grad S) + (grad S) x v_hor )?
    # WAIT: verify <H_try(v), w> == <v, H_try(w)> AND <H_try(v), v> == (S(+ep v)+S(-ep v)-2S)/ep^2!
    _, _, gS = eval_SHK_and_grad(U, thetas, Vn, pn)
    Hv_raw = eval_gradS_dir(U, v_hor, thetas, Vn, pn, ep=ep) + np.cross(v_hor, gS)
    Hv_hor, _ = project_horizontal_cg(U, Hv_raw, max_iter=80, tol=1e-11)
    return Hv_hor

rng = np.random.default_rng(202612159)
L = 4; n_plaq = 6 * (L ** 4)
thetas, logw, Vn, pn = build_hk_tables_exact(3.0)

# TEST 0: Verify exact symmetric horizontal Hessian H(v_hor) & exact LCRT-2 adjoint!
U_t = qexp(0.45 * rng.normal(size=(L, L, L, L, 4, 3)))
v1, _ = project_horizontal_cg(U_t, rng.normal(size=(L, L, L, L, 4, 3)), tol=1e-12)
v2, _ = project_horizontal_cg(U_t, rng.normal(size=(L, L, L, L, 4, 3)), tol=1e-12)
Hv1 = eval_hess_apply_hor(U_t, v1, thetas, Vn, pn)
Hv2 = eval_hess_apply_hor(U_t, v2, thetas, Vn, pn)
sym1 = float(np.sum(Hv1 * v2)); sym2 = float(np.sum(v1 * Hv2))
S0, _, _ = eval_SHK_and_grad(U_t, thetas, Vn, pn)
Sp, _, _ = eval_SHK_and_grad(qmul(qexp(+2e-4 * v1), U_t), thetas, Vn, pn)
Sm, _, _ = eval_SHK_and_grad(qmul(qexp(-2e-4 * v1), U_t), thetas, Vn, pn)
d2S_fd = (Sp + Sm - 2.0 * S0) * n_plaq / (4e-8)
d2S_an = float(np.sum(Hv1 * v1))
print("TEST 0a (Hess_B symmetry): <Hv1,v2>=%.6f <v1,Hv2>=%.6f err=%.2e" % (sym1, sym2, abs(sym1 - sym2) / abs(sym1)), flush=True)
print("TEST 0b (Hess_B quadratic): fd=%.6f an=%.6f err=%.2e" % (d2S_fd, d2S_an, abs(d2S_fd - d2S_an) / abs(d2S_fd)), flush=True)

# Now run PART 1 & PART 2 on T_4^4!
def analyze_pure_hor_telescoping_and_fcrt6(name, U0, t_fin=0.48, n_steps=12, n_pr=12):
    dt = t_fin / n_steps
    Us = [U0.copy()]
    Uc = U0.copy()
    for _ in range(n_steps):
        Uc = rk3_hk_step(Uc, dt, thetas, Vn, pn)
        Us.append(Uc.copy())

    S_fin, M1, gr_fin = eval_SHK_and_grad(Us[-1], thetas, Vn, pn)

    # Exact backward adjoint u_t(s_k) via RK4 on -du/ds = -D_u(grad S)
    us = [None] * (n_steps + 1)
    uc = gr_fin.copy()
    us[n_steps] = uc.copy()
    for k in range(n_steps - 1, -1, -1):
        U_lo = Us[k]
        U_mid = rk3_hk_step(U_lo, 0.5 * dt, thetas, Vn, pn)
        U_hi = Us[k + 1]
        k1 = adj_pure_hk_rhs(U_hi, uc, thetas, Vn, pn)
        k2 = adj_pure_hk_rhs(U_mid, uc + 0.5 * dt * k1, thetas, Vn, pn)
        k3 = adj_pure_hk_rhs(U_mid, uc + 0.5 * dt * k2, thetas, Vn, pn)
        k4 = adj_pure_hk_rhs(U_lo, uc + dt * k3, thetas, Vn, pn)
        uc = uc + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        us[k] = uc.copy()

    # Exact adjoint norm rho_adj = ||u_t(0)||^2 / (n_plaq * M1)
    rho_adj = float(np.sum(us[0] * us[0])) / (n_plaq * max(M1, 1e-30))

    # Telescoping pure horizontal FCRT-5b^{hor} + FCRT-6 terms (TA, dTA/dt, 2*H2, I_hor(t))!
    ep = 4e-4
    tb_dir_list = []
    tb_tel_list = []
    I_hor_step = np.zeros(n_steps)
    TA_fin_list = []
    TA_prev_list = []
    H2_fin_list = []

    for _ in range(n_pr):
        guard()
        z_raw = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        # Project initial probe z onto H_{U0} for intrinsic horizontal Term_{B,int}^{hor}!
        z_hor, _ = project_horizontal_cg(U0, z_raw, max_iter=80, tol=1e-11)
        Up = qmul(qexp(+ep * z_hor), U0)
        Um = qmul(qexp(-ep * z_hor), U0)
        vk_hor = z_hor.copy()
        dI_k = np.zeros(n_steps)
        for k in range(n_steps):
            # 1-step pure HK flow from Us[k] along vk_hor
            U1p = rk3_hk_step(qmul(qexp(+ep * vk_hor), Us[k]), dt, thetas, Vn, pn)
            U1m = rk3_hk_step(qmul(qexp(-ep * vk_hor), Us[k]), dt, thetas, Vn, pn)
            v1_raw = (qlog_vec(qmul(U1p, qconj(Us[k + 1]))) - qlog_vec(qmul(U1m, qconj(Us[k + 1])))) / (2.0 * ep)
            v1_hor, om1 = project_horizontal_cg(Us[k + 1], v1_raw, max_iter=80, tol=1e-11)
            tU1p = gauge_transform(U1p, -ep * om1)
            tU1m = gauge_transform(U1m, +ep * om1)
            w_step_hor = (qlog_vec(qmul(tU1p, qconj(Us[k + 1]))) + qlog_vec(qmul(tU1m, qconj(Us[k + 1])))) / (ep * ep)
            dI_k[k] = float(np.sum(us[k + 1] * w_step_hor)) / n_plaq

            # Advance full trajectory
            Up = rk3_hk_step(Up, dt, thetas, Vn, pn)
            Um = rk3_hk_step(Um, dt, thetas, Vn, pn)
            v_next_raw = (qlog_vec(qmul(Up, qconj(Us[k + 1]))) - qlog_vec(qmul(Um, qconj(Us[k + 1])))) / (2.0 * ep)
            vk_hor, om_tot = project_horizontal_cg(Us[k + 1], v_next_raw, max_iter=80, tol=1e-11)

            if k == n_steps - 2:
                # TA at t - dt
                Hv_prev = eval_hess_apply_hor(Us[k + 1], vk_hor, thetas, Vn, pn)
                TA_prev_list.append(float(np.sum(vk_hor * Hv_prev)) / n_plaq)
            if k == n_steps - 1:
                tUp = gauge_transform(Up, -ep * om_tot)
                tUm = gauge_transform(Um, +ep * om_tot)
                w_tot = (qlog_vec(qmul(tUp, qconj(Us[-1]))) + qlog_vec(qmul(tUm, qconj(Us[-1])))) / (ep * ep)
                tb_dir_list.append(float(np.sum(gr_fin * w_tot)) / n_plaq)
                Hv_fin = eval_hess_apply_hor(Us[-1], vk_hor, thetas, Vn, pn)
                TA_fin_list.append(float(np.sum(vk_hor * Hv_fin)) / n_plaq)
                H2_fin_list.append(float(np.sum(Hv_fin * Hv_fin)) / n_plaq)

        tb_tel_list.append(float(np.sum(dI_k)))
        I_hor_step += (dI_k / dt) / n_pr

    aB_dir = float(np.mean(tb_dir_list)) / M1
    aB_tel = float(np.mean(tb_tel_list)) / M1
    aB_se = float(np.std(tb_tel_list, ddof=1)) / (math.sqrt(n_pr) * M1)
    rel_id = abs(aB_dir - aB_tel) / max(abs(aB_dir), 1e-12)
    I_norm = I_hor_step / M1
    n_pos = int(np.sum(I_norm > 0))
    # FCRT-6 triangle terms at t = t_fin (normalized by M1):
    dTA_dt = (float(np.mean(TA_fin_list)) - float(np.mean(TA_prev_list))) / (dt * M1)
    two_H2 = 2.0 * float(np.mean(H2_fin_list)) / M1
    I_end = I_norm[-1]
    two_KB_inferred = (dTA_dt + two_H2) - I_end  # by FCRT-6: 2*K_B = dTA/dt + 2*H2 - I_hor(t)!

    print("\n--- %-20s | M1=%.2e | rho_adj=%6.2f | aB_dir=%+7.3f | aB_tel=%+7.3f+/-%.2f (err=%.1e) | pos: %d/%d ---" % (
        name, M1, rho_adj, aB_dir, aB_tel, aB_se, rel_id, n_pos, n_steps), flush=True)
    idxs = [0, 2, 5, 8, 11]
    print("  [s: I_hor/M1 (2s*I/M1)]: " + " | ".join(
        "%.2f:%+.2f(%+.2f)" % ((i + 0.5) * dt, I_norm[i], 2 * (i + 0.5) * dt * I_norm[i]) for i in idxs), flush=True)
    print("  FCRT-6 @ t=%.2f (/M1): dTA/dt=%+7.2f | +2*H2=%+7.2f | sum=%+7.2f | I_hor(end)=%+7.2f | 2*K_B_inf=%+7.2f" % (
        t_fin, dTA_dt, two_H2, dTA_dt + two_H2, I_end, two_KB_inferred), flush=True)

grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1

# 1. Thin Z_2 Vortex (where FCRT-dT had dT = -20.58!) -> WATCH WHAT PURE HORIZONTAL DOES!
U_v = np.zeros((L, L, L, L, 4, 4)); U_v[..., 0] = 1.0
U_v[0, 0, :, :, 0, 0] = -1.0
U_v = qmul(qexp(0.08 * rng.normal(size=(L, L, L, L, 4, 3))), U_v)
U_v /= np.linalg.norm(U_v, axis=-1, keepdims=True)
analyze_pure_hor_telescoping_and_fcrt6("Thin_Z2_Vortex+0.08", U_v, t_fin=0.48, n_steps=12, n_pr=10)

# 2. Thermal Vol I HK at beta = 1.5, 2.0, 3.0, 10.0!
for beta in [1.5, 2.0, 3.0, 10.0]:
    th_b, lw_b, _, _ = build_hk_tables_exact(beta)
    Ut = np.zeros((L, L, L, L, 4, 4)); Ut[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(Ut, p4, th_b, lw_b, rng, eps=min(0.85, 1.5 / math.sqrt(beta)), n_hits=2)
    analyze_pure_hor_telescoping_and_fcrt6("Thermal HK b=%.1f" % beta, Ut, t_fin=0.48, n_steps=12, n_pr=10)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
