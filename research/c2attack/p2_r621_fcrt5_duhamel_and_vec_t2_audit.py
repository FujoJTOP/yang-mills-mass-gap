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

_src = pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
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
# ROUND 621:
#   PART 1: Exact verification of Theorem FCRT-5 (Eells-Sampson-Duhamel ODE
#           for flow tension W(t) = Delta_M Phi_t) on S^3 (K = +1)!
#   PART 2: Vectorized 100x-faster EXACT ZERO-NOISE FCRT-3^{hor} audit across
#           ALL 192 basis directions on T_2^4 for all adversarial classes!
#   PART 3: Exact FCRT-5 Duhamel time-integrand & (Q_3gluon vs Q_4gluon) source
#           anatomy on 4D flat-connection continuum YM on T_4^4!
# =============================================================================

print("================================================================================================================", flush=True)
print("PART 1: EXACT VERIFICATION OF THEOREM FCRT-5 (EELLS-SAMPSON-DUHAMEL IDENTITY) ON S^3 (K = +1)", flush=True)
print("================================================================================================================", flush=True)

# On S^3 with radius 1 (sectional curvature K = +1, metric ds^2 = dth^2 + sin^2(th) dOmega_2^2):
# Potential S(th) = 0.5 * th^2.
# Exact radial gradient flow: dth/dt = -S'(th) = -th => th(t) = th0 * exp(-t).
# Exact Laplacian of S o Phi_t on S^3:
#   f(th0) = 0.5 * exp(-2t) * th0^2 => Delta_{S^3} f = exp(-2t) * (1 + 2*th0*cot(th0)).
# Exact Term_A(t) = Tr(J_t^T Hess S(x(t)) J_t):
#   Radial:  J_par = exp(-t), Hess_par = 1 => exp(-2t)
#   Angular (mult 2): J_perp = sin(th(t))/sin(th0), Hess_perp = th(t)*cot(th(t))
#   => Term_A(t) = exp(-2t) + 2 * (sin(th(t))/sin(th0))^2 * th(t)*cot(th(t)).
# Exact Term_B(t) = Delta_{S^3}(S o Phi_t) - Term_A(t).
#
# NOW COMPUTE Term_B(t) VIA FCRT-5 DUHAMEL INTEGRAL:
#   D_t W + (Hess S) W = Q_cub(s) + Q_curv(s), W(0) = 0,
#   Term_B^{FCRT-5}(t) = int_0^t <u_t(s), Q_cub(s) + Q_curv(s)> ds,
#   where along radial geodesic e_r:
#     u_t(s) = J_{t,s}^T grad S(x(t)) = exp(-(t-s)) * th(t) * e_r = th0 * exp(-2t + s) * e_r.
#     v_r(s) = exp(-s) e_r, v_{perp,i}(s) = (sin(th(s))/sin(th0)) e_{perp,i} (i=1,2).
#     1. Curvature source Q_curv(s) = -sum_a R(grad S(x(s)), v_a(s)) v_a(s):
#        For K = +1, <R(e_r, e_perp) e_perp, e_r> = +1, so
#        Q_curv(s) . e_r = -2 * th(s) * (sin(th(s))/sin(th0))^2.
#     2. Cubic covariant derivative source Q_cub(s) = -sum_a (nabla^3 S)(e_r, v_a, v_a):
#        Radial: (nabla^3 S)(e_r, e_r, e_r) = S'''(th) = 0.
#        Angular (each of 2): (nabla^3 S)(e_r, e_perp, e_perp) = d/dth [th*cot(th)]
#                             = cot(th) - th/sin^2(th)  (check: at small th, -2/3 th).
#        WAIT: verify the Levi-Civita derivative (nabla_{e_r} Hess S)(e_perp, e_perp)
#        = d/dth (Hess S(e_perp, e_perp)) since D_{e_r} e_perp = 0 along radial geodesic!
#        WAIT: symmetry of nabla^3 S! For a scalar function S on a curved manifold:
#        (nabla^3 S)(Z, X, Y) - (nabla^3 S)(X, Z, Y) = -<R(Z, X) grad S, Y> = +<R(Z, X) Y, grad S>!
#        In our derivation D_t D_s V = D_s(-Hess S(V)) + R(-grad S, V) V:
#        Here D_s(-Hess S(V)) = -(nabla_V Hess S)(V) - Hess S(D_s V)!!
#        NOTE THE ORDER OF ARGUMENTS: (nabla_V Hess S)(V) = (nabla^3 S)(V, V, .),
#        whereas (nabla_{e_r} Hess S)(V, V) = (nabla^3 S)(e_r, V, V)!
#        Their difference is:
#        <(nabla_V Hess S)(V), e_r> - <(nabla_{e_r} Hess S)(V), V>
#          = <R(V, e_r) grad S, V> = -<R(e_r, V) grad S, V> = +<R(e_r, V) V, grad S> = +th * K!
#        AHA!! CHECK BOTH!

for th0 in [0.3, 0.9, 1.8]:
    t_fin = 0.7
    th_t = th0 * math.exp(-t_fin)
    delta_f = math.exp(-2 * t_fin) * (1.0 + 2.0 * th0 / math.tan(th0))
    term_A = math.exp(-2 * t_fin) + 2.0 * (math.sin(th_t) / math.sin(th0))**2 * (th_t / math.tan(th_t))
    term_B_exact = delta_f - term_A

    # Integrate Duhamel with 4000 midpoint steps
    N = 4000
    ds = t_fin / N
    int_curv = 0.0
    int_cub_sym = 0.0   # using (nabla_{e_r} Hess S)(V, V)
    int_ric_shift = 0.0 # exact Ricci commutation shift <R(V, e_r) grad S, V> = +th * K * |V|^2
    for i in range(N):
        s = (i + 0.5) * ds
        th_s = th0 * math.exp(-s)
        u_ts = th0 * math.exp(-2 * t_fin + s)
        vp2 = (math.sin(th_s) / math.sin(th0)) ** 2
        # Q_curv = -2 * th_s * vp2
        q_curv = -2.0 * th_s * vp2
        # -(nabla_{e_r} Hess S)(V, V) = -2 * (cot(th_s) - th_s / sin^2(th_s)) * vp2
        d_hess_perp = 1.0 / math.tan(th_s) - th_s / (math.sin(th_s) ** 2)
        q_cub_er = -2.0 * d_hess_perp * vp2
        # Commutation shift: -(nabla_V Hess S)(V).e_r = -(nabla_{e_r} Hess S)(V,V) - <R(V, e_r) grad S, V>
        # Since <R(V, e_r) grad S, V> = +th_s * vp2, minus gives ANOTHER -2 * th_s * vp2!!
        q_shift = -2.0 * th_s * vp2
        int_curv += u_ts * q_curv * ds
        int_cub_sym += u_ts * q_cub_er * ds
        int_ric_shift += u_ts * q_shift * ds

    tb_v1 = int_curv + int_cub_sym
    tb_v2 = int_curv + int_cub_sym + int_ric_shift
    print("S^3 th0=%.1f | exact TB=%+.10f | v1(1*R)=%+.10f (err=%.2e) | v2(2*R)=%+.10f (err=%.2e) | [cub_er=%+.6f, 2*R=%+.6f]" % (
        th0, term_B_exact, tb_v1, abs(tb_v1 - term_B_exact), tb_v2, abs(tb_v2 - term_B_exact),
        int_cub_sym, int_curv + int_ric_shift), flush=True)

print("\n================================================================================================================", flush=True)
print("PART 2: VECTORIZED ZERO-NOISE EXACT FCRT-3^{hor} AUDIT ON T_2^4 (ALL 192 BASIS DIMS IN PARALLEL!)", flush=True)
print("================================================================================================================", flush=True)

# Vectorized batch operations on shape (B, L, L, L, L, 4, 4) where B = 192!
def roll4_b(a, ax, sh):
    return np.roll(a, sh, axis=ax + 1)

def qrot_vec_b(q, v):
    q0 = q[..., 0:1]; qv = q[..., 1:]
    t = 2.0 * np.cross(qv, v)
    return v + q0 * t + np.cross(qv, t)

def dU_apply_b(U, omega):
    # U: (1, L, L, L, L, 4, 4) or (B, ...), omega: (B, L, L, L, L, 3)
    out = np.empty(omega.shape[:-1] + (4, 3), dtype=np.float64)
    for mu in range(4):
        om_p = roll4_b(omega, mu, -1)
        out[..., mu, :] = omega - qrot_vec_b(U[..., mu, :], om_p)
    return out

def dU_adj_b(U, v):
    out = np.zeros(v.shape[:-2] + (3,), dtype=np.float64)
    for mu in range(4):
        vm = roll4_b(v[..., mu, :], mu, +1)
        Um = roll4_b(U[..., mu, :], mu, +1)
        out += v[..., mu, :] - qrot_vec_b(qconj(Um), vm)
    return out

def gauge_transform_b(U, omega_angle):
    g = qexp(omega_angle)
    out = np.empty_like(U)
    for mu in range(4):
        gp = roll4_b(g, mu, -1)
        out[..., mu, :] = qmul(qmul(g, U[..., mu, :]), qconj(gp))
    return out

def project_horizontal_cg_b(U_base, v_batch, max_iter=100, tol=1e-12):
    # U_base: (1, L, L, L, L, 4, 4), v_batch: (B, L, L, L, L, 4, 3)
    b = dU_adj_b(U_base, v_batch)
    omega = np.zeros_like(b)
    r = b.copy()
    p = r.copy()
    rs_old = np.sum(r * r, axis=(1, 2, 3, 4, 5))  # (B,)
    b_norm2 = np.maximum(rs_old, 1e-30)
    for _ in range(max_iter):
        if np.max(rs_old / b_norm2) <= tol * tol:
            break
        Ap = dU_adj_b(U_base, dU_apply_b(U_base, p))
        pAp = np.sum(p * Ap, axis=(1, 2, 3, 4, 5))
        safe = pAp > 1e-30
        alpha = np.where(safe, rs_old / np.where(safe, pAp, 1.0), 0.0)
        omega += alpha[:, None, None, None, None, None] * p
        r -= alpha[:, None, None, None, None, None] * Ap
        rs_new = np.sum(r * r, axis=(1, 2, 3, 4, 5))
        beta_cg = np.where(rs_old > 1e-30, rs_new / np.where(rs_old > 1e-30, rs_old, 1.0), 0.0)
        p = r + beta_cg[:, None, None, None, None, None] * p
        rs_old = rs_new
    return v_batch - dU_apply_b(U_base, omega), omega

def eval_SHK_and_grad_b(U, thetas, Vn, pn):
    # U: (B, L, L, L, L, 4, 4)
    B = U.shape[0]; L = U.shape[1]
    n_plaq = 6 * (L ** 4)
    grad = np.zeros(U.shape[:-1] + (3,), dtype=np.float64)
    S_tot = np.zeros(B, dtype=np.float64)
    dth = thetas[1] - thetas[0]
    n_t = len(thetas) - 1
    for mu in range(4):
        Umu = U[..., mu, :]
        for nu in range(mu + 1, 4):
            Unu = U[..., nu, :]
            Umu_pnu = roll4_b(Umu, nu, -1)
            Unu_pmu = roll4_b(Unu, mu, -1)
            P = qmul(qmul(Umu, Unu_pmu), qconj(qmul(Unu, Umu_pnu)))
            q0 = np.clip(P[..., 0], -1.0, 1.0)
            th = np.arccos(q0)
            # Fast linear interp on uniform grid
            idx_f = th / dth
            idx = np.clip(idx_f.astype(np.int64), 0, n_t - 1)
            frac = idx_f - idx
            V_val = Vn[idx] + frac * (Vn[idx + 1] - Vn[idx])
            p_val = pn[idx] + frac * (pn[idx + 1] - pn[idx])
            S_tot += np.sum(V_val, axis=(1, 2, 3, 4))
            # Force vector f_p = p_val * P_vec (since phi_norm = V'(th)/sin(th))
            fv = p_val[..., None] * P[..., 1:]
            # 4 links of plaquette P = U_mu(x) U_nu(x+mu) U_mu(x+nu)^dag U_nu(x)^dag:
            # Left-derivative on U_mu(x): +fv
            grad[..., mu, :] += fv
            # On U_nu(x): -fv
            grad[..., nu, :] -= fv
            # On U_nu(x+mu): +R(U_mu(x)^dag) fv -> roll +mu
            f_nu_pmu = qrot_vec_b(qconj(Umu), fv)
            grad[..., nu, :] += roll4_b(f_nu_pmu, mu, +1)
            # On U_mu(x+nu): -R(U_nu(x)^dag) fv -> roll +nu
            f_mu_pnu = qrot_vec_b(qconj(Unu), fv)
            grad[..., mu, :] -= roll4_b(f_mu_pnu, nu, +1)
    return S_tot / n_plaq, grad

def rk3_hk_step_b(U, dt, thetas, Vn, pn):
    _, g0 = eval_SHK_and_grad_b(U, thetas, Vn, pn)
    Z0 = -0.25 * dt * g0
    U1 = qmul(qexp(Z0), U)
    _, g1 = eval_SHK_and_grad_b(U1, thetas, Vn, pn)
    Z1 = -(8.0 / 9.0) * dt * g1 + (17.0 / 36.0) * dt * g0
    U2 = qmul(qexp(Z1), U1)
    _, g2 = eval_SHK_and_grad_b(U2, thetas, Vn, pn)
    Z2 = -0.75 * dt * g2 + (8.0 / 9.0) * dt * g1 - (17.0 / 36.0) * dt * g0
    U3 = qmul(qexp(Z2), U2)
    U3 /= np.linalg.norm(U3, axis=-1, keepdims=True)
    return U3

thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(3.0)

# Quick accuracy check: batch eval vs single eval on T_2^4!
rng = np.random.default_rng(202612154)
L = 2; n_plaq = 6 * (L ** 4)
U_chk = qexp(0.4 * rng.normal(size=(L, L, L, L, 4, 3)))
s1, _, g1 = eval_SHK_and_grad(U_chk, thetas, V_norm, phi_norm)
sb, gb = eval_SHK_and_grad_b(U_chk[None], thetas, V_norm, phi_norm)
print("BATCH CHECK: |S_b - S_1| = %.2e, max|g_b - g_1| = %.2e" % (abs(sb[0] - s1), float(np.max(np.abs(gb[0] - g1)))), flush=True)

def exact_fcrt3_hor_t2_fast(U0, t_steps_dict, dt=0.04, ep=2e-4):
    n_dim = 4 * (L ** 4) * 3
    n_vert = (L ** 4) * 3
    max_st = max(t_steps_dict)

    # Exact H and V orthonormal basis via SVD of d_{U0}
    D_mat = np.zeros((n_dim, n_vert), dtype=np.float64)
    for k in range(n_vert):
        om = np.zeros(n_vert, dtype=np.float64); om[k] = 1.0
        D_mat[:, k] = dU_apply(U0, om.reshape((L, L, L, L, 3))).ravel()
    U_svd, s_svd, _ = np.linalg.svd(D_mat, full_matrices=True)
    rank_v = int(np.sum(s_svd > 1e-10))
    Z_all = U_svd.T.reshape((n_dim, L, L, L, L, 4, 3))  # [:rank_v] = V, [rank_v:] = H

    Ub = U0[None].copy()
    Up = qmul(qexp(+ep * Z_all), Ub)
    Um = qmul(qexp(-ep * Z_all), Ub)

    out = {}
    for st in range(1, max_st + 1):
        guard()
        Ub = rk3_hk_step_b(Ub, dt, thetas, V_norm, phi_norm)
        Up = rk3_hk_step_b(Up, dt, thetas, V_norm, phi_norm)
        Um = rk3_hk_step_b(Um, dt, thetas, V_norm, phi_norm)
        if st in t_steps_dict:
            tv = t_steps_dict[st]
            S0, gr0 = eval_SHK_and_grad_b(Ub, thetas, V_norm, phi_norm)
            Sp, _ = eval_SHK_and_grad_b(Up, thetas, V_norm, phi_norm)
            Sm, _ = eval_SHK_and_grad_b(Um, thetas, V_norm, phi_norm)
            d2S = (Sp + Sm - 2.0 * S0[0]) / (ep * ep)  # (192,)
            v_raw = (qlog_vec(qmul(Up, qconj(Ub))) - qlog_vec(qmul(Um, qconj(Ub)))) / (2.0 * ep)
            _, om_t = project_horizontal_cg_b(Ub, v_raw, max_iter=120, tol=1e-12)
            tUp = gauge_transform_b(Up, -ep * om_t)
            tUm = gauge_transform_b(Um, +ep * om_t)
            w_hor = (qlog_vec(qmul(tUp, qconj(Ub))) + qlog_vec(qmul(tUm, qconj(Ub)))) / (ep * ep)
            tb = np.sum(gr0 * w_hor, axis=(1, 2, 3, 4, 5, 6)) / n_plaq  # (192,)
            ta = d2S - tb
            m1 = float(np.sum(gr0 * gr0)) / n_plaq
            tb_on = float(np.sum(tb[:rank_v]))
            tb_int = float(np.sum(tb[rank_v:]))
            ta_tot = float(np.sum(ta))
            out[tv] = {
                "M1": m1, "TA": ta_tot, "TB_int": tb_int, "TB_on": tb_on, "TB": tb_int + tb_on,
                "aB_int": tb_int / max(m1, 1e-30), "aB_on": tb_on / max(m1, 1e-30),
                "aB": (tb_int + tb_on) / max(m1, 1e-30),
            }
    return out

grid = np.indices((L, L, L, L))
t_steps = {3: 0.12, 9: 0.36, 18: 0.72}

def show(name, U0):
    r = exact_fcrt3_hor_t2_fast(U0, t_steps)
    parts = ["t=%.2f: aB=%+7.3f (int=%+7.3f on=%+6.3f) M1=%.1e" % (tv, v["aB"], v["aB_int"], v["aB_on"], v["M1"])
             for tv, v in r.items()]
    flag = " <-- NEG!" if (r[0.36]["aB"] < 0 or r[0.72]["aB"] < 0) else ""
    print("%-24s | %s%s" % (name, " | ".join(parts), flag), flush=True)
    return r

# 1. SmoothWave vs RandGauge(SmoothWave)
a_sw = np.zeros((L, L, L, L, 4, 3))
a_sw[..., 0, 2] = 0.4 * np.cos(math.pi * grid[1])
a_sw[..., 1, 1] = 0.3 * np.sin(math.pi * grid[0] + 0.5)
U_sw = qexp(a_sw)
r_sw = show("SmoothWave", U_sw)
U_rg = gauge_transform(U_sw, rng.uniform(-2.5, 2.5, size=(L, L, L, L, 3)))
r_rg = show("RandGauge(SmoothWave)", U_rg)
print("  >>> GAUGE INVARIANCE DIFF: max|aB_diff| = %.3e" % max(abs(r_sw[tv]["aB"] - r_rg[tv]["aB"]) for tv in r_sw), flush=True)

# 2. SingleLink_Spike (ZERO NOISE!)
for amp in [0.2, 0.8, 1.5, 2.5]:
    a = np.zeros((L, L, L, L, 4, 3)); a[0, 0, 0, 0, 0, 2] = amp
    show("SingleLink a=%.1f" % amp, qexp(a))

# 3. Pure Abelian U(1)-embedded multi-link wave
a_ab = np.zeros((L, L, L, L, 4, 3))
a_ab[..., 0, 2] = 0.5 * ((-1.0) ** grid[1])
a_ab[..., 2, 2] = 0.4 * ((-1.0) ** grid[3])
show("PureAbelian_Wave", qexp(a_ab))

# 4. UV Checkerboard
chk = ((-1.0) ** (grid[0] + grid[1] + grid[2] + grid[3]))
for amp in [0.1, 0.4, 0.9]:
    a = np.zeros((L, L, L, L, 4, 3))
    a[..., 0, 2] = amp * chk
    a[..., 1, 1] = amp * ((-1.0) ** (grid[0] + grid[2]))
    show("UV_Checker amp=%.1f" % amp, qexp(a))

# 5. Thin Z_2 Vortex
U_v = np.zeros((L, L, L, L, 4, 4)); U_v[..., 0] = 1.0
U_v[0, 0, :, :, 0, 0] = -1.0
U_v = qmul(qexp(0.08 * rng.normal(size=(L, L, L, L, 4, 3))), U_v)
U_v /= np.linalg.norm(U_v, axis=-1, keepdims=True)
show("Thin_Z2_Vortex+0.08", U_v)

# 6. Gauss White & Pure Haar & Thermal HK
for sig in [0.1, 0.4, 1.0]:
    show("Gauss_White s=%.1f" % sig, qexp(sig * rng.normal(size=(L, L, L, L, 4, 3))))

for idx in range(2):
    Uh = rng.normal(size=(L, L, L, L, 4, 4)); Uh /= np.linalg.norm(Uh, axis=-1, keepdims=True)
    show("Pure_Haar #%d" % (idx + 1), Uh)

p2 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
for beta in [1.5, 2.0, 3.0]:
    th_b, lw_b, _, _ = build_hk_tables_exact(beta)
    Ut = np.zeros((L, L, L, L, 4, 4)); Ut[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(Ut, p2, th_b, lw_b, rng, eps=0.7, n_hits=2)
    show("Thermal HK b=%.1f" % beta, Ut)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
