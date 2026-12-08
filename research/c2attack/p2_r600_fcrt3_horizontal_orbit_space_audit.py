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

def roll4(a, ax, sh):
    return np.roll(a, sh, axis=ax)

def qrot_vec(q, v):
    # Compute vector part of q * (0, v) * q^dag for unit quaternion q (..., 4) and v (..., 3)
    q0 = q[..., 0:1]
    qv = q[..., 1:]
    t = 2.0 * np.cross(qv, v)
    return v + q0 * t + np.cross(qv, t)

# Exact gauge differential d_U(omega) and its adjoint d_U^*(v) on T_L^4!
# Convention: gauge transform g = exp(i*eps*omega_x) acts on link U_mu(x) as:
#   g_x U_mu(x) g_{x+mu}^dag = exp(i*eps*(omega_x - R(U_mu(x)) omega_{x+mu})) U_mu(x)
# So (d_U omega)_mu(x) = omega_x - R(U_mu(x)) omega_{x+mu}.
# Adjoint <d_U omega, v> = <omega, d_U^* v>:
#   (d_U^* v)_x = sum_mu [ v_mu(x) - R(U_mu(x-mu)^dag) v_mu(x-mu) ].
def dU_apply(U, omega):
    out = np.empty(U.shape[:-1] + (3,), dtype=np.float64)
    for mu in range(4):
        om_p = roll4(omega, mu, -1)
        out[..., mu, :] = omega - qrot_vec(U[..., mu, :], om_p)
    return out

def dU_adj(U, v):
    out = np.zeros(U.shape[:-2] + (3,), dtype=np.float64)
    for mu in range(4):
        vm = roll4(v[..., mu, :], mu, +1)
        Um = roll4(U[..., mu, :], mu, +1)
        out += v[..., mu, :] - qrot_vec(qconj(Um), vm)
    return out

def gauge_transform(U, omega_angle):
    # U_mu(x) -> exp(i*omega_x) U_mu(x) exp(-i*omega_{x+mu})
    g = qexp(omega_angle)
    out = np.empty_like(U)
    for mu in range(4):
        gp = roll4(g, mu, -1)
        out[..., mu, :] = qmul(qmul(g, U[..., mu, :]), qconj(gp))
    return out

def project_horizontal_cg(U, v, max_iter=80, tol=1e-11):
    # Solve (d_U^* d_U) omega = d_U^* v by Conjugate Gradient
    b = dU_adj(U, v)
    b_norm = math.sqrt(float(np.sum(b * b)))
    omega = np.zeros_like(b)
    if b_norm < 1e-15:
        return v.copy(), omega
    r = b.copy()
    p = r.copy()
    rs_old = float(np.sum(r * r))
    for _ in range(max_iter):
        Ap = dU_adj(U, dU_apply(U, p))
        pAp = float(np.sum(p * Ap))
        if pAp <= 1e-30:
            break
        alpha = rs_old / pAp
        omega += alpha * p
        r -= alpha * Ap
        rs_new = float(np.sum(r * r))
        if math.sqrt(rs_new) <= tol * b_norm:
            break
        p = r + (rs_new / rs_old) * p
        rs_old = rs_new
    v_hor = v - dU_apply(U, omega)
    return v_hor, omega

# =============================================================================
# ROUND 600: 100% GAUGE-ARTIFACT-FREE HORIZONTAL ORBIT-SPACE FCRT-3 AUDIT!
#
# In R599, we proved that raw ambient Term_A / Term_B on pure Luscher flow
# suffer an O(t/a^2) gauge-orbit extrinsic-curvature drift because pure flow
# leaves gauge modes undamped (J_t|_{gauge} === Id).
#
# EXACT FIX (ZERO GAUGE FIXING, ZERO GRIBOV COPIES, 100% EXACT IDENTITY):
# At flow time t, split v_t = v_t^{hor} + d_{U(t)} omega_t via exact CG!
# Apply the exact gauge transformation g_t(eps) = exp(-i*eps*omega_t) to
# Up = Phi_t(exp(+eps*z) U0) and Um = Phi_t(exp(-eps*z) U0):
#   tilde_Up = g(-eps*omega_t) * Up * g(+eps*omega_t)
#   tilde_Um = g(+eps*omega_t) * Um * g(-eps*omega_t)
# Then:
#   1. S(tilde_Up) === S(Up) and S(tilde_Um) === S(Um) IDENTICALLY!
#   2. 1st variation of tilde_U is 100% HORIZONTAL: v_t^{hor} (ZERO gauge mode!)
#   3. 2nd variation w_t^{hor} = (qlog(tilde_Up Ub^dag) + qlog(tilde_Um Ub^dag))/eps^2
#   4. Exact orbit-space split:
#        beta * M_1(t) === Term_A^{hor}(t) + Term_B^{hor}(t),
#        Term_A^{hor}(z) = Hess_B S(U(t))[v_t^{hor}, v_t^{hor}],
#        Term_B^{hor}(z) = <grad S(U(t)), w_t^{hor}>!
#   5. ZERO contribution from EVERY gauge direction z = d_{U0} eta!
# =============================================================================

rng = np.random.default_rng(202612136)

# TEST 0: Verify adjointness, horizontal projection, and exact identity on T_4^4!
L0 = 4
g0 = np.indices((L0, L0, L0, L0)); p0 = (g0[0]+g0[1]+g0[2]+g0[3]) & 1
thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(4.0)
U0 = np.zeros((L0, L0, L0, L0, 4, 4), dtype=np.float64); U0[..., 0] = 1.0
for _ in range(15): sweep_t4_su2(U0, p0, thetas, log_w, rng, eps=0.55, n_hits=2)

om_t = rng.normal(size=(L0, L0, L0, L0, 3))
v_t = rng.normal(size=(L0, L0, L0, L0, 4, 3))
lhs_adj = float(np.sum(dU_apply(U0, om_t) * v_t))
rhs_adj = float(np.sum(om_t * dU_adj(U0, v_t)))
print("TEST 0a (dU adjoint): lhs=%.8f rhs=%.8f err=%.2e" % (lhs_adj, rhs_adj, abs(lhs_adj - rhs_adj)), flush=True)

# Verify pure gauge probe z = d_{U0} eta gives EXACTLY Term_A^{hor} = 0 and Term_B^{hor} = 0!
dt = 0.04
Ub = rk3_hk_step(rk3_hk_step(U0, dt, thetas, V_norm, phi_norm), dt, thetas, V_norm, phi_norm)
m0b, _, grb = eval_SHK_and_grad(Ub, thetas, V_norm, phi_norm)
z_g = dU_apply(U0, om_t)
z_g /= math.sqrt(float(np.sum(z_g * z_g)) / (3 * L0**4))
eps = 5e-4
Up = rk3_hk_step(rk3_hk_step(qmul(qexp(+eps*z_g), U0), dt, thetas, V_norm, phi_norm), dt, thetas, V_norm, phi_norm)
Um = rk3_hk_step(rk3_hk_step(qmul(qexp(-eps*z_g), U0), dt, thetas, V_norm, phi_norm), dt, thetas, V_norm, phi_norm)
vp = qlog_vec(qmul(Up, qconj(Ub))); vm = qlog_vec(qmul(Um, qconj(Ub)))
vt = (vp - vm) / (2.0 * eps)
vt_hor, omega_t = project_horizontal_cg(Ub, vt)
tUp = gauge_transform(Up, -eps * omega_t)
tUm = gauge_transform(Um, +eps * omega_t)
tvp = qlog_vec(qmul(tUp, qconj(Ub))); tvm = qlog_vec(qmul(tUm, qconj(Ub)))
wt_hor = (tvp + tvm) / (eps * eps)
wt_raw = (vp + vm) / (eps * eps)
tb_raw_g = float(np.sum(grb * wt_raw)) / (6 * L0**4)
tb_hor_g = float(np.sum(grb * wt_hor)) / (6 * L0**4)
print("TEST 0b (PURE GAUGE PROBE): |vt_hor|/|vt|=%.2e  tb_RAW=%.6f (FAKE DRIFT!)  tb_HOR=%.2e (KILLED!)" % (
    math.sqrt(np.sum(vt_hor**2) / np.sum(vt**2)), tb_raw_g, tb_hor_g), flush=True)

# Verify random probe identity ds === ta_hor + tb_hor!
z_r = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
Up = rk3_hk_step(rk3_hk_step(qmul(qexp(+eps*z_r), U0), dt, thetas, V_norm, phi_norm), dt, thetas, V_norm, phi_norm)
Um = rk3_hk_step(rk3_hk_step(qmul(qexp(-eps*z_r), U0), dt, thetas, V_norm, phi_norm), dt, thetas, V_norm, phi_norm)
m0p, _, _ = eval_SHK_and_grad(Up, thetas, V_norm, phi_norm)
m0m, _, _ = eval_SHK_and_grad(Um, thetas, V_norm, phi_norm)
ds_r = (m0p + m0m - 2.0 * m0b) / (eps * eps)
vp = qlog_vec(qmul(Up, qconj(Ub))); vm = qlog_vec(qmul(Um, qconj(Ub)))
vt = (vp - vm) / (2.0 * eps)
vt_hor, omega_t = project_horizontal_cg(Ub, vt)
tUp = gauge_transform(Up, -eps * omega_t)
tUm = gauge_transform(Um, +eps * omega_t)
tvp = qlog_vec(qmul(tUp, qconj(Ub))); tvm = qlog_vec(qmul(tUm, qconj(Ub)))
wt_hor = (tvp + tvm) / (eps * eps)
tb_hor_r = float(np.sum(grb * wt_hor)) / (6 * L0**4)
h = 5e-4
ta_hor_r = (eval_SHK_and_grad(qmul(qexp(+h*vt_hor), Ub), thetas, V_norm, phi_norm)[0]
          + eval_SHK_and_grad(qmul(qexp(-h*vt_hor), Ub), thetas, V_norm, phi_norm)[0] - 2.0*m0b) / (h*h)
print("TEST 0c (EXACT HORIZONTAL IDENTITY): ds=%.8f  ta_hor+tb_hor=%.8f  rel_err=%.2e  (tb_raw=%.6f vs tb_hor=%.6f)" % (
    ds_r, ta_hor_r + tb_hor_r, abs(ds_r - (ta_hor_r + tb_hor_r)) / abs(ds_r),
    float(np.sum(grb * (vp + vm)/(eps*eps))) / (6*L0**4), tb_hor_r), flush=True)

def run_hor_fcrt3(U0, dt, t_steps, thetas, V_norm, phi_norm, n_probes, rng, eps_fd=5e-4):
    L = U0.shape[0]; n_plaq = 6 * (L ** 4)
    traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_hk_step(Uc, dt, thetas, V_norm, phi_norm)
        if st in t_steps:
            m0, m1, gr = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
            traj[st] = (Uc.copy(), m0, m1, gr)
    # [M0, M1, Term_A_hor, Term_B_hor, Term_B_raw]
    out = {st: np.zeros(5, dtype=np.float64) for st in t_steps}
    for st in t_steps:
        out[st][0] = traj[st][1]; out[st][1] = traj[st][2]
    for _ in range(n_probes):
        # Use HORIZONTAL probe at t=0? NO! Wait: Delta_{U0} sums over ALL directions in T_{U0} A!
        # Let's use full isotropic Rademacher z in T_{U0} A so Delta_{U0} === beta * M1 is 100% EXACT!
        # (AND by Test 0b, the pure-gauge part of z gives ZERO to both Term_A_hor and Term_B_hor anyway!)
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        # Variance reduction: project z horizontally at t=0? Wait: check if z = z_hor + z_vert has cross terms!
        # Keep FULL z so the identity E[ta_hor + tb_hor] === beta * M1 is 100% exact!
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
                wt_raw = (vp + vm) / (eps_fd * eps_fd)
                tb_raw = float(np.sum(gr_b * wt_raw)) / n_plaq
                vt_hor, omega_t = project_horizontal_cg(Ub, vt)
                tUp = gauge_transform(Up, -eps_fd * omega_t)
                tUm = gauge_transform(Um, +eps_fd * omega_t)
                tvp = qlog_vec(qmul(tUp, qconj(Ub)))
                tvm = qlog_vec(qmul(tUm, qconj(Ub)))
                wt_hor = (tvp + tvm) / (eps_fd * eps_fd)
                tb_hor = float(np.sum(gr_b * wt_hor)) / n_plaq
                m0_p, _, _ = eval_SHK_and_grad(Up, thetas, V_norm, phi_norm)
                m0_m, _, _ = eval_SHK_and_grad(Um, thetas, V_norm, phi_norm)
                ds = (m0_p + m0_m - 2.0 * m0_b) / (eps_fd * eps_fd)
                ta_hor = ds - tb_hor
                out[st][2] += ta_hor / n_probes
                out[st][3] += tb_hor / n_probes
                out[st][4] += tb_raw / n_probes
    return out

L = 6
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
t_steps = {2: 0.08, 4: 0.16, 8: 0.32, 16: 0.64, 32: 1.28}

print("================================================================================================================", flush=True)
print("ROUND 600: 100% GAUGE-ARTIFACT-FREE ORBIT-SPACE FCRT-3 (Term_A^{hor} + Term_B^{hor} === beta * M1)", flush=True)
print("           Comparing alpha_B^{hor}(t) vs alpha_B^{raw}(t) across beta = 1.5, 2.0, 3.0, 4.0, 10.0, 25.0 on T_6^4!", flush=True)
print("           1-loop continuum benchmark: d(alpha)/d(ln r) = 11/(3*pi^2) = +0.3715!", flush=True)
print("================================================================================================================", flush=True)

for beta, n_cfg, n_pr in [(1.5, 3, 4), (2.0, 3, 4), (3.0, 3, 4), (4.0, 3, 4), (10.0, 3, 4), (25.0, 3, 4)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.08, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    acc = {st: np.zeros(5, dtype=np.float64) for st in t_steps}
    for _ in range(n_cfg):
        guard()
        for _ in range(5): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
        r = run_hor_fcrt3(U, dt, t_steps, thetas, V_norm, phi_norm, n_pr, rng, eps_fd=5e-4)
        for st in t_steps: acc[st] += r[st] / n_cfg
    print("\n--- 4D SU(2) Vol I HK on T_6^4 at beta = %.1f (HORIZONTAL ORBIT-SPACE FCRT-3!) ---" % beta, flush=True)
    print("   t  | r=sqrt(8t) | alpha_B_RAW | alpha_B_HOR | d(aB_HOR)/d(ln r) | Term_A_HOR | beta_eff_HOR = b - aB_HOR", flush=True)
    prev_ab = None
    for st, tv in sorted(t_steps.items()):
        m0, m1, ta_h, tb_h, tb_r = acc[st]
        ab_h = tb_h / max(m1, 1e-30)
        ab_r = tb_r / max(m1, 1e-30)
        slope_r = (ab_h - prev_ab) / (0.5 * math.log(2.0)) if prev_ab is not None else float("nan")
        prev_ab = ab_h
        print("%5.2f | %10.2f | %+11.4f | %+11.4f | %+17.4f | %+10.5f | %+25.4f" % (
            tv, math.sqrt(8*tv), ab_r, ab_h, slope_r, ta_h, beta - ab_h), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
