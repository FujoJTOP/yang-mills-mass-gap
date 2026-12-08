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

_src = pathlib.Path(__file__).with_name("p2_r607_lcrt2_exact_adjoint_rayleigh_gap.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r607_lcrt2_exact_adjoint_rayleigh_gap.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_SHK_and_grad = _ns["eval_SHK_and_grad"]
rk3_hk_step = _ns["rk3_hk_step"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
hess_vec_su2 = _ns["hess_vec_su2"]
backward_adjoint_su2 = _ns["backward_adjoint_su2"]
eval_hk_u1_logw = _ns["eval_hk_u1_logw"]
sweep_t4_u1 = _ns["sweep_t4_u1"]
eval_Sgeo_and_grad_u1 = _ns["eval_Sgeo_and_grad_u1"]
rk3_geo_u1 = _ns["rk3_geo_u1"]
hess_vec_u1 = _ns["hess_vec_u1"]

# =============================================================================
# ROUND 608: LCRT-2 CROSSOVER COMPLETION (beta = 2.0, 2.5, 3.0, 4.0 on T_6^4) +
#            LOCAL SINGLE-SITE ADJOINT SENSITIVITY KERNEL G_t(R) = E[||grad_{U0(y)} E_0(U(t))||^2]!
#
#   Part A: Complete beta = 2.0, 2.5, 3.0, 4.0 for rho_adj(t) = E[||g_0(t)||^2] / M_1(t)
#           and flowed Rayleigh quotient R(t) = E[||g_0(t)||^2] / Var(S(t)) on T_6^4!
#   Part B: Local single-plaquette backward adjoint flow starting from grad E_{x=0}(U(t))
#           (at beta = 1.5, 2.0, 3.0 vs U(1) HK @ 2.0!) to measure the spatial profile G_t(R)
#           for Manhattan distances R = 0, 1, 2, 3, 4, 5, 6!
# =============================================================================

def backward_adjoint_general_su2(U_traj, lam_init, dt, thetas, V_norm, phi_norm):
    lam = lam_init.copy()
    N = len(U_traj) - 1
    for k in range(N, 0, -1):
        U_hi = U_traj[k]; U_lo = U_traj[k - 1]
        U_mid = rk3_hk_step(U_lo, 0.5 * dt, thetas, V_norm, phi_norm)
        k1 = -hess_vec_su2(U_hi, lam, thetas, V_norm, phi_norm)
        k2 = -hess_vec_su2(U_mid, lam + 0.5 * dt * k1, thetas, V_norm, phi_norm)
        lam = lam + dt * k2
    return lam

def backward_adjoint_general_u1(th_traj, lam_init, dt):
    lam = lam_init.copy()
    N = len(th_traj) - 1
    for k in range(N, 0, -1):
        th_hi = th_traj[k]; th_lo = th_traj[k - 1]
        th_mid = rk3_geo_u1(th_lo, 0.5 * dt)
        k1 = -hess_vec_u1(th_hi, lam)
        k2 = -hess_vec_u1(th_mid, lam + 0.5 * dt * k1)
        lam = lam + dt * k2
    return lam

def local_origin_grad_su2(U, thetas, V_norm, phi_norm):
    # Gradient of the 6 plaquettes anchored at origin (0,0,0,0) (with positive orientations mu < nu)!
    # Quick exact FD on the 12 links adjacent to origin? Even simpler & exact:
    # Only the 4 links at origin (0,0,0,0) and 12 shifted links touch those 6 plaquettes;
    # compute by exact formula or masking grad at site 0:
    # Actually, grad_e(E_0(U)) where E_0(U) = sum_{mu<nu} V_norm(P_{0, mu, nu})!
    # We can get it to 1e-12 using 16 links? Even faster: just mask grad of S_HK to site (0,0,0,0),
    # i.e. lam_init = grad S_HK(U) * 1_{x=(0,0,0,0)} (exact gradient of linear observable <grad_0, .>!).
    # Wait: better to take exact grad of E_0(U) = (1/4) sum_{p touching x=0} V_norm(P_p) so it is 100% gauge-invariant!
    # Compute exact grad of the 6 positive plaquettes at x=(0,0,0,0):
    qmul = _ns["qmul"]; qconj = _ns["qconj"]
    gr = np.zeros(U.shape[:-1] + (3,), dtype=np.float64)
    for mu in range(4):
        for nu in range(mu + 1, 4):
            # Plaquette P = U_mu(0) U_nu(e_mu) U_mu(e_nu)^dag U_nu(0)^dag
            e_mu = [0, 0, 0, 0]; e_mu[mu] = 1; t_mu = tuple(e_mu)
            e_nu = [0, 0, 0, 0]; e_nu[nu] = 1; t_nu = tuple(e_nu)
            U1 = U[0, 0, 0, 0, mu]
            U2 = U[t_mu + (nu,)]
            U3 = U[t_nu + (mu,)]
            U4 = U[0, 0, 0, 0, nu]
            P = qmul(qmul(U1, U2), qmul(qconj(U3), qconj(U4)))
            th = math.acos(max(-1.0, min(1.0, float(P[0]))))
            pn = float(np.interp(th, thetas, phi_norm))
            # Derivative w.r.t. left-perturbation exp(i v.sigma) U_k:
            # U1: P -> e^{iv} P => d/dv = pn * P[1:]
            gr[0, 0, 0, 0, mu] += pn * P[1:]
            # U2: P = U1 e^{iv} U2 U3^dag U4^dag -> rotate P to base U1^dag P U1!
            P2 = qmul(qmul(qconj(U1), P), U1)
            gr[t_mu + (nu,)] += pn * P2[1:]
            # U3: P = U1 U2 U3^dag e^{-iv} U4^dag -> base U4 P U4^dag, minus sign!
            P3 = qmul(qmul(U4, P), qconj(U4))
            gr[t_nu + (mu,)] -= pn * P3[1:]
            # U4: P = P_0 e^{-iv} -> minus sign!
            gr[0, 0, 0, 0, nu] -= pn * P[1:]
    return gr

def local_origin_grad_u1(th):
    gr = np.zeros_like(th)
    for mu in range(4):
        for nu in range(mu + 1, 4):
            e_mu = [0, 0, 0, 0]; e_mu[mu] = 1; t_mu = tuple(e_mu)
            e_nu = [0, 0, 0, 0]; e_nu[nu] = 1; t_nu = tuple(e_nu)
            p = (th[0,0,0,0,mu] + th[t_mu+(nu,)] - th[t_nu+(mu,)] - th[0,0,0,0,nu] + math.pi) % (2*math.pi) - math.pi
            gr[0,0,0,0,mu] += p
            gr[t_mu+(nu,)] += p
            gr[t_nu+(mu,)] -= p
            gr[0,0,0,0,nu] -= p
    return gr

rng = np.random.default_rng(202612143)
L = 6; n_plaq = 6 * (L ** 4)
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
# Manhattan distance from origin on periodic T_6^4
dist_m = (np.minimum(grid[0], L - grid[0]) + np.minimum(grid[1], L - grid[1])
        + np.minimum(grid[2], L - grid[2]) + np.minimum(grid[3], L - grid[3]))
dt = 0.04
t_list = [8, 16, 32, 48]  # t = 0.32, 0.64, 1.28, 1.92

print("================================================================================================================", flush=True)
print("ROUND 608 PART A: LCRT-2 CROSSOVER COMPLETION (beta = 2.0, 2.5, 3.0, 4.0 on T_6^4)", flush=True)
print("================================================================================================================", flush=True)

for beta, n_cfg in [(2.0, 6), (2.5, 5), (3.0, 5), (4.0, 4)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.15, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(35): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    S_arr = {st: [] for st in t_list}
    g0_sq = {st: 0.0 for st in t_list}
    m1_acc = {st: 0.0 for st in t_list}
    # Also accumulate local spatial profile at t = 0.64 (st=16) and t = 1.28 (st=32)!
    loc_prof = {16: np.zeros(7), 32: np.zeros(7)}
    loc_init = {16: 0.0, 32: 0.0}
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
                m1_acc[st] += m1_s / n_cfg
                lam = backward_adjoint_su2(traj, dt, thetas, V_norm, phi_norm)
                g0_sq[st] += (float(np.sum(lam * lam)) / n_plaq) / n_cfg
            if st in (16, 32):
                gloc_t = local_origin_grad_su2(Uc, thetas, V_norm, phi_norm)
                loc_init[st] += float(np.sum(gloc_t * gloc_t)) / n_cfg
                gloc_0 = backward_adjoint_general_su2(traj, gloc_t, dt, thetas, V_norm, phi_norm)
                site_e = np.sum(gloc_0 * gloc_0, axis=(-2, -1))
                for R in range(7):
                    loc_prof[st][R] += float(np.sum(site_e[dist_m == R])) / n_cfg
    print("\n--- 4D SU(2) Vol I HK on T_6^4 at beta = %.1f ---" % beta, flush=True)
    print("   t  | r=sqrt(8t) |  M1(t)   | ||g_0(t)||^2/Np | rho_adj=g0^2/M1 | R(t) = E[||g0||^2]/Var(S)", flush=True)
    for st in t_list:
        tv = st * dt
        var_S = float(np.var(S_arr[st], ddof=1))
        R_val = (g0_sq[st] * n_plaq) / max(var_S, 1e-30)
        print("%5.2f | %10.2f | %8.5f | %15.5f | %15.4f | %25.4f" % (
            tv, math.sqrt(8*tv), m1_acc[st], g0_sq[st], g0_sq[st] / m1_acc[st], R_val), flush=True)
    for st in (16, 32):
        tot_loc = float(np.sum(loc_prof[st]))
        rho_loc = tot_loc / max(loc_init[st], 1e-30)
        fracs = [100.0 * loc_prof[st][R] / max(tot_loc, 1e-30) for R in range(7)]
        print("  LOCAL E_0(t=%.2f): rho_loc=%.3f | R=0..6 share: %s" % (
            st * dt, rho_loc, " ".join("%4.1f%%" % f for f in fracs)), flush=True)

# Part B Reference: Local profile on 4D Compact U(1) HK at beta = 2.0!
thetas_u, logw_u = eval_hk_u1_logw(2.0)
th = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(35): sweep_t4_u1(th, par, thetas_u, logw_u, rng, eps=0.9, n_hits=3)
loc_prof_u = {16: np.zeros(7), 32: np.zeros(7)}
loc_init_u = {16: 0.0, 32: 0.0}
for _ in range(4):
    guard()
    for _ in range(5): sweep_t4_u1(th, par, thetas_u, logw_u, rng, eps=0.9, n_hits=2)
    traj = [th.copy()]; tc = th.copy()
    for st in range(1, 33):
        tc = rk3_geo_u1(tc, dt); traj.append(tc.copy())
        if st in (16, 32):
            gl_t = local_origin_grad_u1(tc)
            loc_init_u[st] += float(np.sum(gl_t * gl_t)) / 4.0
            gl_0 = backward_adjoint_general_u1(traj, gl_t, dt)
            site_e = np.sum(gl_0 * gl_0, axis=-1)
            for R in range(7):
                loc_prof_u[st][R] += float(np.sum(site_e[dist_m == R])) / 4.0

print("\n--- LITMUS 2: 4D Compact U(1) HK @ beta = 2.0 LOCAL PROFILE ---", flush=True)
for st in (16, 32):
    tot_loc = float(np.sum(loc_prof_u[st]))
    rho_loc = tot_loc / max(loc_init_u[st], 1e-30)
    fracs = [100.0 * loc_prof_u[st][R] / max(tot_loc, 1e-30) for R in range(7)]
    print("  LOCAL E_0(t=%.2f): rho_loc=%.3f | R=0..6 share: %s" % (
        st * dt, rho_loc, " ".join("%4.1f%%" % f for f in fracs)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
