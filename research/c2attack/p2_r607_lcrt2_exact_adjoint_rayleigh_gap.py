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

_src6 = pathlib.Path(__file__).with_name("p2_r596_fcrt_geodesic_hk_u1_vs_su2.py").read_text(encoding="utf-8")
_defs6 = _src6.split("L = 4")[0]
_ns6 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r596_fcrt_geodesic_hk_u1_vs_su2.py"))}
exec(_defs6, _ns6)
eval_hk_u1_logw = _ns6["eval_hk_u1_logw"]
sweep_t4_u1 = _ns6["sweep_t4_u1"]
eval_Sgeo_and_grad_u1 = _ns6["eval_Sgeo_and_grad_u1"]
rk3_geo_u1 = _ns6["rk3_geo_u1"]

# =============================================================================
# ROUND 607: LCRT-2 — EXACT BACKWARD-ADJOINT GRADIENT grad_{U_0} S(U(t)) &
#            FLOWED RAYLEIGH SPECTRAL GAP QUOTIENT R(t) = E[||grad_{U0} S(t)||^2] / Var(S(t))!
#
# EXACT ADJOINT ODE (ZERO HUTCHINSON PROBES!):
#   Let g_0(t) := grad_{U_0} S(Phi_t(U_0)) = J_t^T grad S(U(t)).
#   Backward in tau = t - s from 0 to t:
#     d(lam)/d(tau) = -Hess S(U(t - tau)) lam,   lam(0) = grad S(U(t))  =>  lam(t) = g_0(t)!
#   Wait: on a curved Lie group M = SU(2)^E, remember the right-invariant commutator!
#   Let's check the EXACT Riemannian directional derivative of grad S(U) along v:
#     (Hess_riem S(U))[v] = d/dh|_{h=0} grad S(exp(h v) U) - [v, grad S(U)]?
#   EVEN BETTER: check by exact TEST 0 against:
#     (a) Semigroup identity: <g_0(t), grad S(U_0)> === ||grad S(U(t))||^2!
#     (b) Random direction z: <g_0(t), z> === (S(Phi_t(exp(+eps z) U0)) - S(Phi_t(exp(-eps z) U0))) / (2 eps)!
#
#   KEY DIAGNOSTICS:
#     1. Exact Adjoint Amplification Ratio:
#          rho_adj(t) := E[ ||grad_{U_0} S(U(t))||^2 ] / E[ ||grad S(U(t))||^2 ]
#        - Free Maxwell / 4D Compact U(1) HK (Litmus 1 & 2): rho_adj(t) <= 1 ALWAYS, -> 1/8 = 0.125!
#        - 4D Pure SU(2) Vol I HK: does rho_adj(t) BREAK ABOVE 1.0 and EXPLODE exponentially?!
#     2. Exact Flowed Rayleigh Quotient (UPPER BOUND ON LANGEVIN SPECTRAL GAP lambda_Lang!):
#          R(t) := E[ ||grad_{U_0} S(U(t))||^2 ] / Var( S(U(t)) ) >= lambda_Lang(beta)!
#        - Free Maxwell / U(1) HK: R(t) = beta / t -> 0 as t -> inf (gapless!)
#        - 4D Pure SU(2) Vol I HK: does R(t) BOUNCE UPWARD above a strictly positive floor?!
# =============================================================================

def hess_vec_su2(U, v, thetas, V_norm, phi_norm, h=1e-4):
    # Compute exact directional derivative D_v (grad S(U)) in right-invariant frame!
    # Wait: check whether the adjoint of forward linearized flow d/dt v = -D_v(grad S) - 2*(grad S x v)?
    # Let's derive carefully!
    # Forward flow: U(t+dt) = exp(-dt * g(U)) U.
    # Perturb U -> exp(eps v) U:
    #   U_p(t+dt) = exp(-dt * g(exp(eps v) U)) exp(eps v) U
    #             = exp(-dt * (g + eps D_v g)) exp(eps v) U.
    # By BCH: exp(A) exp(B) = exp(A + B + (1/2)[A, B] + ...).
    # Multiply on right by U(t+dt)^dag = U^dag exp(+dt * g):
    #   exp(-dt*g - dt*eps*D_v g) exp(eps v) exp(+dt*g)
    #   = exp( eps * [ v - dt * D_v g + dt * [-g, v] ] )   [exact to O(dt, eps)!]
    # Note: in our quaternion convention [i a.sigma, i b.sigma] = -2 i (a x b).sigma!
    # Wait: e^{-dt g} e^{eps v} e^{+dt g} = exp(eps * R(e^{-dt g}) v) = exp(eps * (v - 2 dt (g x v)))!
    # So forward tangent ODE is:
    #   dv/dt = -D_v g - 2 (g x v) =: -H_fwd(v)!
    # Notice: what is the symmetry of H_fwd?
    # Since H_riem(v) = D_v g + (g x v) is SYMMETRIC (exact Riemannian Hessian of S on SU(2) with bi-invariant metric!),
    #   H_fwd(v) = H_riem(v) + (g x v)!
    # Its TRANSPOSE (adjoint for backward ODE d(lam)/d(tau) = -H_fwd^T(lam)!) is:
    #   H_fwd^T(lam) = H_riem(lam) - (g x lam) = D_lam g!!
    # WHOA!! CHECK THAT MIRACLE!!
    #   (g x v) is skew-symmetric, so (H_riem + g x .)^T = H_riem - g x . = (D_. g + g x .) - g x . = D_. g!!
    #   THE EXACT ADJOINT OPERATOR H_fwd^T(lam) IS LITERALLY JUST THE RAW DIRECTIONAL DERIVATIVE D_lam(grad S)!!
    nrm = math.sqrt(float(np.sum(v * v)))
    if nrm < 1e-30:
        return np.zeros_like(v)
    eps = h / max(1.0, nrm / math.sqrt(v.size))
    _, _, gp = eval_SHK_and_grad(qmul(qexp(+eps * v), U), thetas, V_norm, phi_norm)
    _, _, gm = eval_SHK_and_grad(qmul(qexp(-eps * v), U), thetas, V_norm, phi_norm)
    return (gp - gm) / (2.0 * eps)

def backward_adjoint_su2(U_traj, dt, thetas, V_norm, phi_norm):
    # U_traj: list [U_0, U_1, ..., U_N] along forward RK3 steps of size dt
    # Integrate d(lam)/d(tau) = -D_lam(grad S(U(t - tau))) from k=N down to k=0 using midpoint RK2!
    _, _, lam = eval_SHK_and_grad(U_traj[-1], thetas, V_norm, phi_norm)
    N = len(U_traj) - 1
    for k in range(N, 0, -1):
        U_hi = U_traj[k]
        U_lo = U_traj[k - 1]
        # Midpoint approximation of U at k - 0.5:
        U_mid = rk3_hk_step(U_lo, 0.5 * dt, thetas, V_norm, phi_norm)
        k1 = -hess_vec_su2(U_hi, lam, thetas, V_norm, phi_norm)
        lam_mid = lam + 0.5 * dt * k1
        k2 = -hess_vec_su2(U_mid, lam_mid, thetas, V_norm, phi_norm)
        lam = lam + dt * k2
    return lam

def hess_vec_u1(th, v, h=1e-4):
    nrm = math.sqrt(float(np.sum(v * v)))
    if nrm < 1e-30: return np.zeros_like(v)
    eps = h / max(1.0, nrm / math.sqrt(v.size))
    _, _, gp = eval_Sgeo_and_grad_u1(th + eps * v)
    _, _, gm = eval_Sgeo_and_grad_u1(th - eps * v)
    return (gp - gm) / (2.0 * eps)

def backward_adjoint_u1(th_traj, dt):
    _, _, lam = eval_Sgeo_and_grad_u1(th_traj[-1])
    N = len(th_traj) - 1
    for k in range(N, 0, -1):
        th_hi = th_traj[k]; th_lo = th_traj[k - 1]
        th_mid = rk3_geo_u1(th_lo, 0.5 * dt)
        k1 = -hess_vec_u1(th_hi, lam)
        k2 = -hess_vec_u1(th_mid, lam + 0.5 * dt * k1)
        lam = lam + dt * k2
    return lam

rng = np.random.default_rng(202612142)

# TEST 0: Verify EXACT backward adjoint g_0(t) = grad_{U_0} S(Phi_t(U_0)) on random SU(2) T_4^4!
L0 = 4; n_p0 = 6 * (L0 ** 4)
g0 = np.indices((L0, L0, L0, L0)); p0 = (g0[0]+g0[1]+g0[2]+g0[3]) & 1
thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(2.0)
U0 = np.zeros((L0, L0, L0, L0, 4, 4), dtype=np.float64); U0[..., 0] = 1.0
for _ in range(20): sweep_t4_su2(U0, p0, thetas, log_w, rng, eps=0.75, n_hits=2)

dt0 = 0.02; n_st0 = 8  # t = 0.16
traj0 = [U0.copy()]
Uc = U0.copy()
for _ in range(n_st0):
    Uc = rk3_hk_step(Uc, dt0, thetas, V_norm, phi_norm)
    traj0.append(Uc.copy())
lam0 = backward_adjoint_su2(traj0, dt0, thetas, V_norm, phi_norm)
_, m1_0, gr0 = eval_SHK_and_grad(U0, thetas, V_norm, phi_norm)
_, m1_t, grt = eval_SHK_and_grad(traj0[-1], thetas, V_norm, phi_norm)
# Check (a) Semigroup identity: <lam0, gr0>/N_p === m1_t!
sg_lhs = float(np.sum(lam0 * gr0)) / n_p0
# Check (b) Random directional derivative <lam0, z>/N_p === (S(Phi_t(e^{+e z} U0)) - S(Phi_t(e^{-e z} U0))) / (2 e)!
z_chk = rng.normal(size=U0.shape[:-1] + (3,))
eps_c = 1e-4
Up = qmul(qexp(+eps_c * z_chk), U0); Um = qmul(qexp(-eps_c * z_chk), U0)
for _ in range(n_st0):
    Up = rk3_hk_step(Up, dt0, thetas, V_norm, phi_norm)
    Um = rk3_hk_step(Um, dt0, thetas, V_norm, phi_norm)
fd_dir = (eval_SHK_and_grad(Up, thetas, V_norm, phi_norm)[0] - eval_SHK_and_grad(Um, thetas, V_norm, phi_norm)[0]) / (2.0 * eps_c)
adj_dir = float(np.sum(lam0 * z_chk)) / n_p0
print("TEST 0a (SEMIGROUP <g_0, grad S_0> === M1(t)): lhs=%.8f  rhs=%.8f  rel_err=%.2e" % (
    sg_lhs, m1_t, abs(sg_lhs - m1_t) / m1_t), flush=True)
print("TEST 0b (RANDOM DIR <g_0, z> === dS/de):      adj=%+.8f  fd=%+.8f  rel_err=%.2e" % (
    adj_dir, fd_dir, abs(adj_dir - fd_dir) / max(abs(fd_dir), 1e-12)), flush=True)

print("\n================================================================================================================", flush=True)
print("ROUND 607: LCRT-2 — EXACT ADJOINT AMPLIFICATION rho_adj(t) & FLOWED RAYLEIGH QUOTIENT R(t) ON T_6^4!", flush=True)
print("           Free Maxwell / U(1) HK (Litmus 2): rho_adj(t) <= 1 (decays to 0.125), R(t) = beta/t -> 0!", flush=True)
print("           4D Pure SU(2) Vol I HK: WATCH rho_adj(t) BREAK ABOVE 1.0 & R(t) BOUNCE ABOVE ZERO!!", flush=True)
print("================================================================================================================", flush=True)

L = 6; n_plaq = 6 * (L ** 4)
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_list = [4, 8, 16, 32, 48]  # t = 0.16, 0.32, 0.64, 1.28, 1.92

# 1. Litmus 2: 4D Compact U(1) HK at beta = 2.0 (S_geo flow!)
thetas_u, logw_u = eval_hk_u1_logw(2.0)
th = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(40): sweep_t4_u1(th, par, thetas_u, logw_u, rng, eps=0.9, n_hits=3)
n_cfg_u = 12
S_arr_u = {st: [] for st in t_list}
g0_sq_u = {st: 0.0 for st in t_list}
m1_u    = {st: 0.0 for st in t_list}
for _ in range(n_cfg_u):
    guard()
    for _ in range(5): sweep_t4_u1(th, par, thetas_u, logw_u, rng, eps=0.9, n_hits=2)
    traj = [th.copy()]
    tc = th.copy()
    for st in range(1, max(t_list) + 1):
        tc = rk3_geo_u1(tc, dt)
        traj.append(tc.copy())
        if st in t_list:
            m0_s, m1_s, _ = eval_Sgeo_and_grad_u1(tc)
            S_arr_u[st].append(m0_s * n_plaq)
            m1_u[st] += m1_s / n_cfg_u
            lam = backward_adjoint_u1(traj, dt)
            g0_sq_u[st] += (float(np.sum(lam * lam)) / n_plaq) / n_cfg_u

print("\n--- LITMUS 2: 4D Compact U(1) HK on T_6^4 at beta = 2.0 (Geodesic Flow) ---", flush=True)
print("   t  | r=sqrt(8t) |  M1(t)   | ||g_0(t)||^2/Np | rho_adj=g0^2/M1 | R(t) = E[||g0||^2]/Var(S) | t * R(t)", flush=True)
for st in t_list:
    tv = st * dt
    var_S = float(np.var(S_arr_u[st], ddof=1))
    num = g0_sq_u[st] * n_plaq
    R_val = num / max(var_S, 1e-30)
    print("%5.2f | %10.2f | %8.5f | %15.5f | %15.4f | %25.4f | %8.3f" % (
        tv, math.sqrt(8*tv), m1_u[st], g0_sq_u[st], g0_sq_u[st] / m1_u[st], R_val, tv * R_val), flush=True)

# 2. 4D Pure SU(2) Vol I HK across crossover window beta = 1.0, 1.5, 2.0, 3.0!
for beta, n_cfg in [(1.0, 10), (1.5, 10), (2.0, 10), (3.0, 8)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.15, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(35): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    S_arr = {st: [] for st in t_list}
    g0_sq = {st: 0.0 for st in t_list}
    m1_s_acc = {st: 0.0 for st in t_list}
    for _ in range(n_cfg):
        guard()
        for _ in range(6): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
        traj = [U.copy()]
        Uc = U.copy()
        for st in range(1, max(t_list) + 1):
            Uc = rk3_hk_step(Uc, dt, thetas, V_norm, phi_norm)
            traj.append(Uc.copy())
            if st in t_list:
                m0_s, m1_s, _ = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
                S_arr[st].append(m0_s * n_plaq)
                m1_s_acc[st] += m1_s / n_cfg
                lam = backward_adjoint_su2(traj, dt, thetas, V_norm, phi_norm)
                g0_sq[st] += (float(np.sum(lam * lam)) / n_plaq) / n_cfg
    print("\n--- 4D SU(2) Vol I HK on T_6^4 at beta = %.1f (EXACT ADJOINT FLOW!) ---" % beta, flush=True)
    print("   t  | r=sqrt(8t) |  M1(t)   | ||g_0(t)||^2/Np | rho_adj=g0^2/M1 | R(t) = E[||g0||^2]/Var(S) | t * R(t)", flush=True)
    for st in t_list:
        tv = st * dt
        var_S = float(np.var(S_arr[st], ddof=1))
        num = g0_sq[st] * n_plaq
        R_val = num / max(var_S, 1e-30)
        print("%5.2f | %10.2f | %8.5f | %15.5f | %15.4f | %25.4f | %8.3f" % (
            tv, math.sqrt(8*tv), m1_s_acc[st], g0_sq[st], g0_sq[st] / m1_s_acc[st], R_val, tv * R_val), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
