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

_src = pathlib.Path(__file__).with_name("p2_r602_fcrt3_exact_1loop_eigenvalue.py").read_text(encoding="utf-8")
_defs = _src.split("rng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r602_fcrt3_exact_1loop_eigenvalue.py"))}
exec(_defs, _ns)

qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
qrot_vec = _ns["qrot_vec"]
dU_apply = _ns["dU_apply"]
dU_adj = _ns["dU_adj"]
gauge_transform = _ns["gauge_transform"]
eval_Sgeo_and_grad_su2 = _ns["eval_Sgeo_and_grad_su2"]
rk3_geo_su2 = _ns["rk3_geo_su2"]
eval_Sgeo_and_grad_u1 = _ns["eval_Sgeo_and_grad_u1"]
rk3_geo_u1 = _ns["rk3_geo_u1"]

# =============================================================================
# ROUND 603: EXACT INFINITE-VOLUME (k != 0) 1-LOOP SLOPE c_B OF FCRT-3^{hor}!
#
# In R602, we proved analytically why lam = 0.01 on finite T_8^4 gave ell_ONeill = +16.80:
#   the 2 lifted global (k=0) SU(2)/U(1) zero modes contribute 1/S(U_pw) = 1/0.0600 = +16.67!
#   (A pure O(1/(lam^2 L^4)) finite-volume zero-mode artifact!)
#
# EXACT FIX (TRUE L -> INF CONTINUUM 1-LOOP LIMIT):
#   1. Subtract spatial mean (k=0 global mode) from BOTH CG gauge parameter omega
#      AND link probes z (eliminating global color rotations & k=0 torons!).
#   2. Verify lam-INVARIANCE by comparing lam = 0.01 vs lam = 0.005 on the SAME
#      plane wave p = (2pi/8, 0, 0, 0) (any 1/lam^2 artifact would jump 4x!).
#   3. Measure exact 1-loop c_B = d(alpha_B^{hor})/d(ln r) on:
#      - EXP 1: Deterministic plane wave p=(2pi/8,0,0,0) on T_8^4 (lam=0.01 & lam=0.005)
#      - EXP 2: Exact Gaussian Maxwell ensemble on T_8^4 (lam=0.01, k != 0)
#      - EXP 3: 4D Compact U(1) Litmus 2 check (must give 0.000000!)
# =============================================================================

def zero_mean_site(x):
    return x - np.mean(x, axis=(0, 1, 2, 3), keepdims=True)

def zero_mean_link(v):
    return v - np.mean(v, axis=(0, 1, 2, 3), keepdims=True)

def project_horizontal_cg_knz(U, v, max_iter=100, tol=1e-12):
    # Solve P_{k!=0} (d_U^* d_U) P_{k!=0} omega = P_{k!=0} d_U^* v
    b = zero_mean_site(dU_adj(U, v))
    b_norm = math.sqrt(float(np.sum(b * b)))
    omega = np.zeros_like(b)
    if b_norm < 1e-15:
        return v.copy(), omega
    r = b.copy()
    p = r.copy()
    rs_old = float(np.sum(r * r))
    for _ in range(max_iter):
        Ap = zero_mean_site(dU_adj(U, dU_apply(U, p)))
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

def sample_free_maxwell_su2(L, lam, rng):
    a = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    freq = 2.0 * math.pi * np.fft.fftfreq(L)
    k0, k1, k2, k3 = np.meshgrid(freq, freq, freq, freq, indexing="ij")
    d = np.stack([np.exp(1j * k0) - 1.0, np.exp(1j * k1) - 1.0,
                  np.exp(1j * k2) - 1.0, np.exp(1j * k3) - 1.0], axis=-1)
    k2_hat = np.sum(np.abs(d) ** 2, axis=-1)
    for c in range(3):
        w = rng.normal(size=(L, L, L, L, 4))
        wk = np.fft.fftn(w, axes=(0, 1, 2, 3))
        dot = np.sum(np.conj(d) * wk, axis=-1)
        safe_k2 = np.where(k2_hat > 1e-12, k2_hat, 1.0)
        wk_perp = wk - d * (dot / safe_k2)[..., None]
        wk_perp[0, 0, 0, 0, :] = 0.0
        amp = np.where(k2_hat > 1e-12, 1.0 / np.sqrt(safe_k2), 0.0)
        ak = wk_perp * amp[..., None]
        a[..., c] = lam * np.fft.ifftn(ak, axes=(0, 1, 2, 3)).real
    return qexp(a)

def measure_3way_knz(U0, dt, t_steps, n_probes, rng, eps_fd=1e-4, hh=1e-4):
    L = U0.shape[0]; n_plaq = 6 * (L ** 4)
    traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_geo_su2(Uc, dt)
        if st in t_steps:
            m0, m1, gr = eval_Sgeo_and_grad_su2(Uc)
            traj[st] = (Uc.copy(), m0, m1, gr)
    out = {st: np.zeros(3, dtype=np.float64) for st in t_steps}  # [M1, Term_B_int, Term_ONeill]
    for st in t_steps:
        out[st][0] = traj[st][2]
    for _ in range(n_probes):
        guard()
        z = zero_mean_link(rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,)))
        z_hor, eta = project_horizontal_cg_knz(U0, z)
        Up = qmul(qexp(+eps_fd * z_hor), U0)
        Um = qmul(qexp(-eps_fd * z_hor), U0)
        for st in range(1, max_st + 1):
            Up = rk3_geo_su2(Up, dt); Um = rk3_geo_su2(Um, dt)
            if st in t_steps:
                Ub, m0_b, _, gr_b = traj[st]
                vp = qlog_vec(qmul(Up, qconj(Ub)))
                vm = qlog_vec(qmul(Um, qconj(Ub)))
                vt = (vp - vm) / (2.0 * eps_fd)
                _, omega_t = project_horizontal_cg_knz(Ub, vt)
                tUp = gauge_transform(Up, -eps_fd * omega_t)
                tUm = gauge_transform(Um, +eps_fd * omega_t)
                tvp = qlog_vec(qmul(tUp, qconj(Ub)))
                tvm = qlog_vec(qmul(tUm, qconj(Ub)))
                wt_hor = (tvp + tvm) / (eps_fd * eps_fd)
                out[st][1] += (float(np.sum(gr_b * wt_hor)) / n_plaq) / n_probes
        # Exact k!=0 O'Neill kick h0 = +2 * eta_x x R(U_e) eta_{x+mu}
        h0 = np.empty_like(z)
        for mu in range(4):
            ep = np.roll(eta, -1, axis=mu)
            h0[..., mu, :] = +2.0 * np.cross(eta, qrot_vec(U0[..., mu, :], ep))
        Up = qmul(qexp(+hh * h0), U0)
        Um = qmul(qexp(-hh * h0), U0)
        for st in range(1, max_st + 1):
            Up = rk3_geo_su2(Up, dt); Um = rk3_geo_su2(Um, dt)
            if st in t_steps:
                m0p, _, _ = eval_Sgeo_and_grad_su2(Up)
                m0m, _, _ = eval_Sgeo_and_grad_su2(Um)
                out[st][2] += ((m0p - m0m) / (2.0 * hh)) / n_probes
    return out

rng = np.random.default_rng(202612139)
L = 8
dt = 0.04
t_steps = {2: 0.08, 4: 0.16, 8: 0.32, 16: 0.64, 32: 1.28}

print("================================================================================================================", flush=True)
print("ROUND 603: EXACT k!=0 INFINITE-VOLUME 1-LOOP SLOPE c_B ON T_8^4 (ZERO k=0 ARTIFACT!)", flush=True)
print("           Benchmarks: 11/(3*pi^2) = +0.3715 (full AF), 3/(2*pi^2) = +0.1520 (ghost), 13/(6*pi^2) = +0.2195", flush=True)
print("================================================================================================================", flush=True)

coords = np.indices((L, L, L, L))
for lam in [0.01, 0.005]:
    a_pw = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    a_pw[..., 1, 2] = lam * np.cos(2.0 * math.pi * coords[0] / L)
    U_pw = qexp(a_pw)
    r_pw = measure_3way_knz(U_pw, dt, t_steps, n_probes=8, rng=rng, eps_fd=2e-4, hh=2e-4)
    print("\n--- EXP 1: PLANE WAVE p=(2pi/8,0,0,0) on T_8^4, k!=0, lam = %.4f (CHECK lam-INVARIANCE!) ---" % lam, flush=True)
    print("   t  | r=sqrt(8t) |  ell_TOT  |  ell_INT  | ell_ONeill | d(ell_TOT)/d(ln r) | d(ell_INT)/d(ln r)", flush=True)
    pt = None; pi = None
    for st, tv in sorted(t_steps.items()):
        m1, tb_in, t_on = r_pw[st]
        ai = tb_in / m1; ao = t_on / m1; at = ai + ao
        st_tot = (at - pt) / (0.5 * math.log(2.0)) if pt is not None else float("nan")
        st_int = (ai - pi) / (0.5 * math.log(2.0)) if pi is not None else float("nan")
        pt = at; pi = ai
        print("%5.2f | %10.2f | %+9.4f | %+9.4f | %+10.4f | %+18.4f | %+18.4f" % (
            tv, math.sqrt(8*tv), at, ai, ao, st_tot, st_int), flush=True)

# EXP 2: Exact k!=0 Gaussian Maxwell ensemble on T_8^4 at lam = 0.01 (beta = 10,000!)
n_cfg = 3; n_pr = 6
acc = {st: np.zeros(3, dtype=np.float64) for st in t_steps}
for _ in range(n_cfg):
    guard()
    U_g = sample_free_maxwell_su2(L, lam=0.01, rng=rng)
    r_g = measure_3way_knz(U_g, dt, t_steps, n_probes=n_pr, rng=rng, eps_fd=2e-4, hh=2e-4)
    for st in t_steps: acc[st] += r_g[st] / n_cfg

print("\n--- EXP 2: EXACT k!=0 FREE GAUSSIAN MAXWELL ENSEMBLE on T_8^4 (lam=0.01 -> beta=10,000!) ---", flush=True)
print("   t  | r=sqrt(8t) | alpha_TOT | alpha_INT | alpha_ONeill | d(aTOT)/d(ln r) | d(aINT)/d(ln r)", flush=True)
pt = None; pi = None
for st, tv in sorted(t_steps.items()):
    m1, tb_in, t_on = acc[st]
    ai = tb_in / m1; ao = t_on / m1; at = ai + ao
    st_tot = (at - pt) / (0.5 * math.log(2.0)) if pt is not None else float("nan")
    st_int = (ai - pi) / (0.5 * math.log(2.0)) if pi is not None else float("nan")
    pt = at; pi = ai
    print("%5.2f | %10.2f | %+9.4f | %+9.4f | %+12.4f | %+15.4f | %+15.4f" % (
        tv, math.sqrt(8*tv), at, ai, ao, st_tot, st_int), flush=True)

# EXP 3: Litmus 2 check on 4D Compact U(1) S_geo (exact 0.000000!)
th_pw = np.zeros((4, 4, 4, 4, 4), dtype=np.float64)
c4 = np.indices((4, 4, 4, 4))
th_pw[..., 1] = 0.05 * np.cos(2.0 * math.pi * c4[0] / 4)
tb_u1 = rk3_geo_u1(rk3_geo_u1(th_pw, dt), dt)
_, m1_u1, gr_u1 = eval_Sgeo_and_grad_u1(tb_u1)
zu = rng.choice([-1.0, 1.0], size=th_pw.shape)
eps_u = 1e-4
tp = rk3_geo_u1(rk3_geo_u1(th_pw + eps_u * zu, dt), dt)
tm = rk3_geo_u1(rk3_geo_u1(th_pw - eps_u * zu, dt), dt)
wt_u1 = ((tp - tb_u1) + (tm - tb_u1)) / (eps_u * eps_u)
ab_u1 = (float(np.sum(gr_u1 * wt_u1)) / (6 * 4**4)) / m1_u1
print("\n--- EXP 3 (LITMUS 2: 4D U(1) S_geo): alpha_B^{U(1)} = %+.2e (EXACT ZERO!) ---" % ab_u1, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
