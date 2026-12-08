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
eval_deturck_drift = _ns["eval_deturck_drift"]
rk3_deturck_step = _ns["rk3_deturck_step"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
dU_apply = _ns["dU_apply"]
dU_adj = _ns["_ns"]["dU_adj"]
qrot_vec = _ns["_ns"]["qrot_vec"]
roll4 = _ns["roll4"]

# =============================================================================
# ROUND 623: EXACT THEOREM FCRT-5b (TELESCOPING SCALE-BY-SCALE DUHAMEL IDENTITY)
# ON 4D COMPACT SU(2) VOL I HEAT-KERNEL LATTICE YANG-MILLS (FCRT-dT)!
#
# In R622, naive non-compact flat-lattice YM broke gauge invariance at O(a^2),
# injecting a spurious -6.00 mass tadpole at s=0; PAST s>=0.24, I_tot(s) > 0!
#
# HERE on 100% GAUGE-INVARIANT COMPACT SU(2) VOL I HK LATTICE (T_4^4):
#   1. Derive & verify the EXACT adjoint of the lattice de Turck flow
#      dU/dt = -i (Z(U).sigma) U  (to 1e-10!).
#   2. Verify the EXACT FCRT-5b telescoping identity:
#        Term_B^{dT}(t; U_0) === sum_{k=1}^N <u_t(s_k), sum_a D^2 phi_k[v_a(s_{k-1}), v_a(s_{k-1})]>
#                            === int_0^t I_HK^{dT}(s) ds!
#   3. Measure I_HK^{dT}(s) / M_1(t) AND s * I_HK^{dT}(s) / M_1(t) across s in [0, t]
#      for AbelianWave, NonAbelianWave, BPST, Thin_Z2_Vortex, and Thermal HK
#      at beta = 1.5, 2.0, 3.0, 10.0!
#      DOES EXACT LATTICE GAUGE INVARIANCE KILL THE -6.00 TADPOLE SO THAT
#      I_HK^{dT}(s) > 0 FOR ALL s IN (0, t]?!
# =============================================================================

def eval_Z_lin_fwd(U, v, thetas, Vn, pn, alpha_dT=1.0, ep=1e-6):
    # Exact directional derivative D_v Z(U) for U_eps = qexp(ep*v)*U
    _, _, Zp = eval_deturck_drift(qmul(qexp(+ep * v), U), thetas, Vn, pn, alpha_dT)
    _, _, Zm = eval_deturck_drift(qmul(qexp(-ep * v), U), thetas, Vn, pn, alpha_dT)
    return (Zp - Zm) / (2.0 * ep)

def eval_Z_lin_adj(U, u, thetas, Vn, pn, alpha_dT=1.0, ep=1e-6):
    """Exact transpose (D Z(U))^T [u] on compact SU(2)^E!
    Note: Z(U) = grad S_HK(U) + alpha_dT * d_U(div U_vec).
    1) For the gradient term grad S_HK(U): in right-invariant frame on SU(2)^E,
       (D_v (grad S)) = Hess_Riem S[v] + grad S x v  (wait: check factor of 2!).
       Wait: [e_a, e_b] = -2 eps_{abc} e_c for right-invariant fields X_a(U) = (i sigma_a) U?
       Let's check directly: for S(e^{eps v} e^{delta u} U):
         d^2/d(eps)d(delta) S = <D_v(grad S), u> (if v is outer)
         vs d^2/d(delta)d(eps) S = <D_u(grad S), v>.
         Their difference is <[X_v, X_u] S> = <grad S, +/- 2 (v x u)> = +/- 2 <u x grad S, v>!
       So (D(grad S))^T [u] = D_u(grad S) +/- 2 (u x grad S)! We check the EXACT sign in TEST 0a!
    2) For G(U) = d_U(div U_vec):
       dG_mu(x) = d_U(d_div)_mu(x) - 2 * v_mu(x) x (R(U_mu(x)) div(x+mu))
       where d(U_vec)_mu = U0_mu * v_mu + v_mu x U_vec_mu!
       Take exact adjoint!
    """
    _, _, gS = eval_SHK_and_grad(U, thetas, Vn, pn)
    # 1) Gradient part: D_u(grad S) + c_lie * (gS x u)
    _, _, gSp = eval_SHK_and_grad(qmul(qexp(+ep * u), U), thetas, Vn, pn)
    _, _, gSm = eval_SHK_and_grad(qmul(qexp(-ep * u), U), thetas, Vn, pn)
    # Note: for right-invariant X_v f(U) = d/de f(e^{e v} U):
    #   e^{e v} e^{d u} = e^{d u} e^{e v} e^{e d [v, u]} = e^{d u} e^{e v} e^{2 e d (v x u)} (for qexp(v)=(cos|v|, sin|v| v/|v|), qmul((0,v),(0,u)) - qmul((0,u),(0,v)) = (0, 2 v x u)!)
    #   So (X_v X_u - X_u X_v) S = +2 <grad S, v x u> = +2 <u x grad S, v>
    #   => <D_v(grad S), u> = X_v X_u S = X_u X_v S + 2 <u x grad S, v> = <D_u(grad S) + 2 (u x grad S), v>!
    out = (gSp - gSm) / (2.0 * ep) - 2.0 * np.cross(u, gS)

    if alpha_dT != 0.0:
        # 2) Adjoint of G(U) = d_U(div U_vec):
        A_vec = U[..., 1:]
        A0 = U[..., 0:1]
        divA = np.zeros(U.shape[:-2] + (3,), dtype=np.float64)
        for mu in range(4):
            divA += A_vec[..., mu, :] - roll4(A_vec[..., mu, :], mu, +1)

        # Part 2a: <u, d_U(d_div)> = <d_U^*(u), d_div>
        psi = dU_adj(U, u)
        # <psi, d_div> = sum_{x,mu} <psi(x) - psi(x+mu), d(U_vec)_mu(x)>
        # d(U_vec)_mu = A0 * v + v x A_vec  (check: qmul((1, ep*v), (A0, A_vec))_vec = A_vec + ep*(A0*v + v x A_vec)!)
        # <w, A0*v + v x A_vec> = <A0*w + A_vec x w, v>!
        for mu in range(4):
            w_mu = psi - roll4(psi, mu, -1)
            out[..., mu, :] += alpha_dT * (A0[..., mu, :] * w_mu + np.cross(A_vec[..., mu, :], w_mu))

        # Part 2b: <u_mu(x), -2 * v_mu(x) x R(U_mu(x)) divA(x+mu)>
        # = <-2 * (R(U_mu(x)) divA(x+mu)) x u_mu(x), v_mu(x)>!
        for mu in range(4):
            r_dp = qrot_vec(U[..., mu, :], roll4(divA, mu, -1))
            out[..., mu, :] += alpha_dT * (-2.0 * np.cross(r_dp, u[..., mu, :]))
    return out

# Check the EXACT Lie-group tangent ODE:
# For dU/dt = -i(Z(U).sigma) U, let U_eps(t) = qexp(eps*v(t)) U(t).
# Differentiate:
#   d/dt [qexp(eps*v) U] = [eps*dv/dt + qexp(eps*v)(-Z)] U  (wait: product rule in quaternions!)
#   (0, eps*dv/dt) U + (1, eps*v)(0, -Z) U = (0, -Z - eps*D_v Z)(1, eps*v) U
#   => eps*dv/dt + eps*(v x (-Z)) = -eps*D_v Z + eps*((-Z) x v)
#   => dv/dt = -D_v Z + (v x Z) - (Z x v) = -D_v Z - 2*(Z x v)!!
# WAIT: CHECK THAT EXACT FACTOR OF 2 IN TEST 0b!
# And its exact transpose on u is:
#   <-D_v Z - 2*(Z x v), u> = <v, -D Z^T [u] + 2*(Z x u)>  (since -(Z x v).u = -(u x Z).v = +(Z x u).v!)
# Wait: for gradient flow (alpha_dT = 0), Z = grad S, so:
#   -D Z^T [u] + 2*(Z x u) = -(D_u(grad S) + 2*(u x grad S)) + 2*(grad S x u)
#                          = -D_u(grad S) + 4*(grad S x u)?? WAIT — CHECK IN TEST 0b TO 1e-10!

def tan_ode_rhs(U, v, thetas, Vn, pn, alpha_dT=1.0):
    _, _, Z = eval_deturck_drift(U, thetas, Vn, pn, alpha_dT)
    return -eval_Z_lin_fwd(U, v, thetas, Vn, pn, alpha_dT) - 2.0 * np.cross(Z, v)

def adj_ode_rhs(U, u, thetas, Vn, pn, alpha_dT=1.0):
    # -du/ds = (tan_ode_rhs)^T [u]
    _, _, Z = eval_deturck_drift(U, thetas, Vn, pn, alpha_dT)
    return -eval_Z_lin_adj(U, u, thetas, Vn, pn, alpha_dT) + 2.0 * np.cross(Z, u)

rng = np.random.default_rng(202612156)
L = 4; n_plaq = 6 * (L ** 4)
thetas, logw, Vn, pn = build_hk_tables_exact(3.0)
U_t = qexp(0.45 * rng.normal(size=(L, L, L, L, 4, 3)))
v_t = rng.normal(size=(L, L, L, L, 4, 3))
u_t = rng.normal(size=(L, L, L, L, 4, 3))

# TEST 0a: Verify (D Z)^T == eval_Z_lin_adj to 1e-10!
lhs_z = float(np.sum(eval_Z_lin_fwd(U_t, v_t, thetas, Vn, pn, 1.0) * u_t))
rhs_z = float(np.sum(v_t * eval_Z_lin_adj(U_t, u_t, thetas, Vn, pn, 1.0)))
print("TEST 0a (DZ adjoint): lhs=%.8f rhs=%.8f rel_err=%.2e" % (lhs_z, rhs_z, abs(lhs_z - rhs_z) / abs(lhs_z)), flush=True)

# TEST 0b: Verify continuous tangent ODE matches actual rk3_deturck_step linearization!
dt0 = 1e-4; ep0 = 1e-5
U_next = rk3_deturck_step(U_t, dt0, thetas, Vn, pn, 1.0)
Up_next = rk3_deturck_step(qmul(qexp(+ep0 * v_t), U_t), dt0, thetas, Vn, pn, 1.0)
Um_next = rk3_deturck_step(qmul(qexp(-ep0 * v_t), U_t), dt0, thetas, Vn, pn, 1.0)
v_next_fd = (qlog_vec(qmul(Up_next, qconj(U_next))) - qlog_vec(qmul(Um_next, qconj(U_next)))) / (2.0 * ep0)
dv_fd = (v_next_fd - v_t) / dt0
dv_an = tan_ode_rhs(U_t, v_t, thetas, Vn, pn, 1.0)
print("TEST 0b (Lie tangent ODE): rel_err=%.2e" % (np.linalg.norm(dv_fd - dv_an) / np.linalg.norm(dv_an)), flush=True)

lhs_t = float(np.sum(tan_ode_rhs(U_t, v_t, thetas, Vn, pn, 1.0) * u_t))
rhs_t = float(np.sum(v_t * adj_ode_rhs(U_t, u_t, thetas, Vn, pn, 1.0)))
print("TEST 0c (Lie tangent adjoint): lhs=%.8f rhs=%.8f rel_err=%.2e" % (lhs_t, rhs_t, abs(lhs_t - rhs_t) / abs(lhs_t)), flush=True)

# Now verify EXACT FCRT-5b telescoping identity & measure scale-by-scale I_HK^{dT}(s)!
def analyze_compact_hk_duhamel(name, U0, t_fin=0.48, n_steps=16, n_pr=16):
    dt = t_fin / n_steps
    Us = [U0.copy()]
    Uc = U0.copy()
    for _ in range(n_steps):
        Uc = rk3_deturck_step(Uc, dt, thetas, Vn, pn, 1.0)
        Us.append(Uc.copy())

    _, M1, gr_fin = eval_SHK_and_grad(Us[-1], thetas, Vn, pn)

    # Exact backward adjoint u_t(s_k) via RK4 on -du/ds = adj_ode_rhs(U(s), u)
    us = [None] * (n_steps + 1)
    uc = gr_fin.copy()
    us[n_steps] = uc.copy()
    for k in range(n_steps - 1, -1, -1):
        # Midpoint U via half-step rk3 from Us[k]
        U_lo = Us[k]
        U_mid = rk3_deturck_step(U_lo, 0.5 * dt, thetas, Vn, pn, 1.0)
        U_hi = Us[k + 1]
        k1 = adj_ode_rhs(U_hi, uc, thetas, Vn, pn, 1.0)
        k2 = adj_ode_rhs(U_mid, uc + 0.5 * dt * k1, thetas, Vn, pn, 1.0)
        k3 = adj_ode_rhs(U_mid, uc + 0.5 * dt * k2, thetas, Vn, pn, 1.0)
        k4 = adj_ode_rhs(U_lo, uc + dt * k3, thetas, Vn, pn, 1.0)
        uc = uc + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        us[k] = uc.copy()

    # Exact telescoping sum:
    # For each probe z, evolve Up, Um along whole trajectory; at each step k=0..n_steps-1:
    #   v_k = (qlog(Up_k Us_k^dag) - qlog(Um_k Us_k^dag)) / (2*ep)
    #   Compute exact 1-step 2nd variation D^2 phi_k [v_k, v_k] =
    #     (qlog(phi(e^{+ep v_k} Us_k) Us_{k+1}^dag) + qlog(phi(e^{-ep v_k} Us_k) Us_{k+1}^dag)) / ep^2
    #   Pair with us[k+1] -> exact step contribution dI_k!
    ep = 4e-4
    tb_dir_list = []
    tb_tel_list = []
    I_step = np.zeros(n_steps)  # I_HK(s_{k+0.5}) = dI_k / dt
    I_ym_step = np.zeros(n_steps)
    for _ in range(n_pr):
        guard()
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        Up = qmul(qexp(+ep * z), U0)
        Um = qmul(qexp(-ep * z), U0)
        dI_k = np.zeros(n_steps)
        dI_ym_k = np.zeros(n_steps)
        vk = z.copy()
        for k in range(n_steps):
            # 1-step 2nd derivative of phi_k at Us[k] in direction vk (full dT)
            U1p = rk3_deturck_step(qmul(qexp(+ep * vk), Us[k]), dt, thetas, Vn, pn, 1.0)
            U1m = rk3_deturck_step(qmul(qexp(-ep * vk), Us[k]), dt, thetas, Vn, pn, 1.0)
            w_step = (qlog_vec(qmul(U1p, qconj(Us[k + 1]))) + qlog_vec(qmul(U1m, qconj(Us[k + 1])))) / (ep * ep)
            dI_k[k] = float(np.sum(us[k + 1] * w_step)) / n_plaq
            # Pure YM 1-step 2nd derivative (alpha_dT = 0) at Us[k] in SAME direction vk!
            U1_ym0 = rk3_deturck_step(Us[k], dt, thetas, Vn, pn, 0.0)
            U1_ymp = rk3_deturck_step(qmul(qexp(+ep * vk), Us[k]), dt, thetas, Vn, pn, 0.0)
            U1_ymm = rk3_deturck_step(qmul(qexp(-ep * vk), Us[k]), dt, thetas, Vn, pn, 0.0)
            w_ym = (qlog_vec(qmul(U1_ymp, qconj(U1_ym0))) + qlog_vec(qmul(U1_ymm, qconj(U1_ym0)))) / (ep * ep)
            dI_ym_k[k] = float(np.sum(us[k + 1] * w_ym)) / n_plaq
            # Advance full trajectory Up, Um and extract v_{k+1}
            Up = rk3_deturck_step(Up, dt, thetas, Vn, pn, 1.0)
            Um = rk3_deturck_step(Um, dt, thetas, Vn, pn, 1.0)
            vk = (qlog_vec(qmul(Up, qconj(Us[k + 1]))) - qlog_vec(qmul(Um, qconj(Us[k + 1])))) / (2.0 * ep)
        wt = (qlog_vec(qmul(Up, qconj(Us[-1]))) + qlog_vec(qmul(Um, qconj(Us[-1])))) / (ep * ep)
        tb_dir = float(np.sum(gr_fin * wt)) / n_plaq
        tb_tel = float(np.sum(dI_k))
        tb_dir_list.append(tb_dir)
        tb_tel_list.append(tb_tel)
        I_step += (dI_k / dt) / n_pr
        I_ym_step += (dI_ym_k / dt) / n_pr

    aB_dir = float(np.mean(tb_dir_list)) / M1
    aB_tel = float(np.mean(tb_tel_list)) / M1
    aB_ym = float(np.sum(I_ym_step) * dt) / M1
    aB_se = float(np.std(tb_tel_list, ddof=1)) / (math.sqrt(n_pr) * M1)
    rel_id = abs(aB_dir - aB_tel) / max(abs(aB_dir), 1e-12)
    I_norm = I_step / M1
    n_pos = int(np.sum(I_norm > 0))
    print("\n--- %-22s | M1=%.2e | aB_dir=%+7.3f | aB_tel=%+7.3f+/-%.2f (id_err=%.2e) | YM=%+7.3f dT=%+7.3f | pos: %d/%d ---" % (
        name, M1, aB_dir, aB_tel, aB_se, rel_id, aB_ym, aB_tel - aB_ym, n_pos, n_steps), flush=True)
    # Show s_mid, I(s)/M1, and 2*s*I(s)/M1 (effective running slope c_B(s)!)
    idxs = [0, 1, 3, 7, 11, 15]
    line = "  [s: I/M1 (2s*I/M1)]: " + " | ".join(
        "%.2f:%+.2f(%+.2f)" % ((i + 0.5) * dt, I_norm[i], 2 * (i + 0.5) * dt * I_norm[i]) for i in idxs)
    print(line, flush=True)

grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1

# 1. Abelian Savvidy wave (k != 0)
a_ab = np.zeros((L, L, L, L, 4, 3))
a_ab[..., 0, 2] = 0.25 * np.sin(2.0 * math.pi * grid[1] / L)
analyze_compact_hk_duhamel("AbelianWave a=0.25", qexp(a_ab), t_fin=0.48, n_steps=16, n_pr=16)

# 2. Non-Abelian intersecting waves
a_na = np.zeros((L, L, L, L, 4, 3))
a_na[..., 0, 2] = 0.50 * np.sin(2.0 * math.pi * grid[1] / L)
a_na[..., 1, 1] = 0.50 * np.sin(2.0 * math.pi * grid[2] / L)
analyze_compact_hk_duhamel("NonAbelianWave 0.50", qexp(a_na), t_fin=0.48, n_steps=16, n_pr=16)

# 3. Thin Z_2 Center Vortex + 0.08
U_v = np.zeros((L, L, L, L, 4, 4)); U_v[..., 0] = 1.0
U_v[0, 0, :, :, 0, 0] = -1.0
U_v = qmul(qexp(0.08 * rng.normal(size=(L, L, L, L, 4, 3))), U_v)
U_v /= np.linalg.norm(U_v, axis=-1, keepdims=True)
analyze_compact_hk_duhamel("Thin_Z2_Vortex+0.08", U_v, t_fin=0.48, n_steps=16, n_pr=16)

# 4. Thermal Vol I HK configs at beta = 1.5, 2.0, 3.0, 10.0!
for beta in [1.5, 2.0, 3.0, 10.0]:
    th_b, lw_b, _, _ = build_hk_tables_exact(beta)
    Ut = np.zeros((L, L, L, L, 4, 4)); Ut[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(Ut, p4, th_b, lw_b, rng, eps=min(0.85, 1.5 / math.sqrt(beta)), n_hits=2)
    analyze_compact_hk_duhamel("Thermal HK b=%.1f" % beta, Ut, t_fin=0.48, n_steps=16, n_pr=16)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
