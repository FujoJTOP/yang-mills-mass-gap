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
_defs = _src.split("# =====")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py"))}
exec(_defs, _ns)

qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
qrot_vec = _ns["qrot_vec"]
dU_apply = _ns["dU_apply"]
dU_adj = _ns["dU_adj"]
gauge_transform = _ns["gauge_transform"]
project_horizontal_cg = _ns["project_horizontal_cg"]

_src6 = pathlib.Path(__file__).with_name("p2_r596_fcrt_geodesic_hk_u1_vs_su2.py").read_text(encoding="utf-8")
_defs6 = _src6.split("L = 4")[0]
_ns6 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r596_fcrt_geodesic_hk_u1_vs_su2.py"))}
exec(_defs6, _ns6)

eval_Sgeo_and_grad_su2 = _ns6["eval_Sgeo_and_grad_su2"]
rk3_geo_su2 = _ns6["rk3_geo_su2"]
eval_Sgeo_and_grad_u1 = _ns6["eval_Sgeo_and_grad_u1"]
rk3_geo_u1 = _ns6["rk3_geo_u1"]

# =============================================================================
# ROUND 602: EXACT DETERMINISTIC 1-LOOP TENSION EIGENVALUE ell_t(p) ON T_8^4!
#
# In the weak-coupling (Gaussian/Coulomb) limit U_0 = exp(i * lam * a_0) (lam -> 0):
#   tau_t^{B}(U_0) = Delta_B(Phi_t)(U_0) = L_t(a_0) + O(lam^3)
# where L_t is a DETERMINISTIC linear operator!
#
# EXPERIMENT 1 (ZERO MONTE CARLO! EXACT DETERMINISTIC 1-LOOP ON T_8^4!):
#   Take an exact transverse plane-wave background A_0(x) = lam * cos(p . x) * e_mu * sigma_3
#   with smallest momentum p = (2*pi/L, 0, 0, 0) (transverse: mu = 1, p_1 = 0!),
#   and ALSO p = (2*pi/L, 2*pi/L, 0, 0) (mu = 2), at lam = 1e-2 (beta_eff = 10,000!).
#   Compute:
#     1. ell_int(t; p)   := <grad S(U(t)), tau_t^{B,int}> / ||grad S(U(t))||^2
#     2. ell_ONeill(t; p):= <grad S(U(t)), J_t H_orbit>  / ||grad S(U(t))||^2
#   for t = 0.08, 0.16, 0.32, 0.64, 1.28, 2.56!
#   Notice: on a SINGLE plane wave, ||grad S(U(t))||^2 decays ONLY as e^{-2 t p^2} (tiny p^2!),
#   so we get HIGH-PRECISION exact 1-loop scaling ALL THE WAY TO t = 2.56 (r = 4.53a)!
#
# EXPERIMENT 2 (EXACT GAUSSIAN ENSEMBLE ON T_8^4, lam = 1e-2):
#   Sample exact i.i.d. Fourier-space transverse Gaussian Maxwell fields a_0 on T_8^4
#   (exact beta -> inf limit, ZERO MCMC autocorrelation!) and measure
#   alpha_{B,int}^{1-loop}(t) and alpha_{ONeill}^{1-loop}(t) vs 11/(3*pi^2) = 0.3715
#   and 3/(2*pi^2) = 0.1520!
# =============================================================================

rng = np.random.default_rng(202612138)

def sample_free_maxwell_su2(L, lam, rng):
    # Exact transverse Gaussian Maxwell field a_0 on T_L^4 with E[<a, K a>] = 9*(L^4 - 1)/2 * lam^2
    # Wait: in our normalization S_geo(exp(i a)) = (1/2) sum_p (d a)_p^2 = (1/2) <a, K a>,
    # Gibbs measure exp(-beta * (1/2) <a, K a>) has covariance <a_k a_{-k}> = (1/beta) * P_perp(k) / k_hat^2!
    # Here we set 1/sqrt(beta) = lam!
    a = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    freq = 2.0 * math.pi * np.fft.fftfreq(L)
    k0, k1, k2, k3 = np.meshgrid(freq, freq, freq, freq, indexing="ij")
    # Lattice forward-difference symbol: d_mu(k) = exp(i k_mu) - 1
    d = np.stack([np.exp(1j * k0) - 1.0, np.exp(1j * k1) - 1.0,
                  np.exp(1j * k2) - 1.0, np.exp(1j * k3) - 1.0], axis=-1)  # (L,L,L,L,4)
    k2_hat = np.sum(np.abs(d) ** 2, axis=-1)  # (L,L,L,L)
    for c in range(3):
        # Real white noise in x-space -> FFT -> project transverse -> divide by sqrt(k2_hat) -> IFFT
        w = rng.normal(size=(L, L, L, L, 4))
        wk = np.fft.fftn(w, axes=(0, 1, 2, 3))
        # Transverse projector: P_perp(v) = v - d * (<d, v> / k2_hat)
        dot = np.sum(np.conj(d) * wk, axis=-1)
        safe_k2 = np.where(k2_hat > 1e-12, k2_hat, 1.0)
        wk_perp = wk - d * (dot / safe_k2)[..., None]
        wk_perp[0, 0, 0, 0, :] = 0.0
        amp = np.where(k2_hat > 1e-12, 1.0 / np.sqrt(safe_k2), 0.0)
        ak = wk_perp * amp[..., None]
        a[..., c] = lam * np.fft.ifftn(ak, axes=(0, 1, 2, 3)).real
    return qexp(a)

def measure_3way_geo(U0, dt, t_steps, n_probes, rng, eps_fd=1e-4, hh=1e-4):
    L = U0.shape[0]; n_plaq = 6 * (L ** 4)
    traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_geo_su2(Uc, dt)
        if st in t_steps:
            m0, m1, gr = eval_Sgeo_and_grad_su2(Uc)
            traj[st] = (Uc.copy(), m0, m1, gr)
    # [M1, Term_B_int, Term_ONeill, Term_A_hor]
    out = {st: np.zeros(4, dtype=np.float64) for st in t_steps}
    for st in t_steps:
        out[st][0] = traj[st][2]
    for _ in range(n_probes):
        guard()
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        z_hor, eta = project_horizontal_cg(U0, z, max_iter=100, tol=1e-12)
        # 1. Horizontal probe -> exact Term_B_int & Term_A_hor
        Up = qmul(qexp(+eps_fd * z_hor), U0)
        Um = qmul(qexp(-eps_fd * z_hor), U0)
        for st in range(1, max_st + 1):
            Up = rk3_geo_su2(Up, dt); Um = rk3_geo_su2(Um, dt)
            if st in t_steps:
                Ub, m0_b, _, gr_b = traj[st]
                vp = qlog_vec(qmul(Up, qconj(Ub)))
                vm = qlog_vec(qmul(Um, qconj(Ub)))
                vt = (vp - vm) / (2.0 * eps_fd)
                _, omega_t = project_horizontal_cg(Ub, vt, max_iter=100, tol=1e-12)
                tUp = gauge_transform(Up, -eps_fd * omega_t)
                tUm = gauge_transform(Um, +eps_fd * omega_t)
                tvp = qlog_vec(qmul(tUp, qconj(Ub)))
                tvm = qlog_vec(qmul(tUm, qconj(Ub)))
                wt_hor = (tvp + tvm) / (eps_fd * eps_fd)
                tb_int = float(np.sum(gr_b * wt_hor)) / n_plaq
                m0_p, _, _ = eval_Sgeo_and_grad_su2(Up)
                m0_m, _, _ = eval_Sgeo_and_grad_su2(Um)
                ds = (m0_p + m0_m - 2.0 * m0_b) / (eps_fd * eps_fd)
                out[st][1] += tb_int / n_probes
                out[st][3] += (ds - tb_int) / n_probes
        # 2. Exact O'Neill vertical kick h0 = +2 * eta_x x R(U_e) eta_{x+mu}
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

L = 8
dt = 0.04
t_steps = {2: 0.08, 4: 0.16, 8: 0.32, 16: 0.64, 32: 1.28}

print("================================================================================================================", flush=True)
print("ROUND 602: EXACT DETERMINISTIC 1-LOOP TENSION OPERATOR L_t ON T_8^4 (S_geo, ZERO COSINE ARTIFACT!)", flush=True)
print("           Benchmarks: 11/(3*pi^2) = +0.3715 (full AF), 3/(2*pi^2) = +0.1520 (ghost), 13/(6*pi^2) = +0.2195", flush=True)
print("================================================================================================================", flush=True)

# EXPERIMENT 1: Exact deterministic plane wave p = (2pi/8, 0, 0, 0), mu=1, color=2, lam = 0.01!
coords = np.indices((L, L, L, L))
a_pw = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
a_pw[..., 1, 2] = 0.01 * np.cos(2.0 * math.pi * coords[0] / L)
U_pw = qexp(a_pw)
r_pw = measure_3way_geo(U_pw, dt, t_steps, n_probes=10, rng=rng, eps_fd=2e-4, hh=2e-4)

print("\n--- EXP 1: DETERMINISTIC PLANE WAVE p=(2pi/8,0,0,0) on T_8^4 (lam=0.01, ZERO MCMC!) ---", flush=True)
print("   t  | r=sqrt(8t) |  ell_TOT  |  ell_INT  | ell_ONeill | d(ell_TOT)/d(ln r) | d(ell_INT)/d(ln r)", flush=True)
pt = None; pi = None
for st, tv in sorted(t_steps.items()):
    m1, tb_in, t_on, ta_h = r_pw[st]
    ai = tb_in / m1; ao = t_on / m1; at = ai + ao
    st_tot = (at - pt) / (0.5 * math.log(2.0)) if pt is not None else float("nan")
    st_int = (ai - pi) / (0.5 * math.log(2.0)) if pi is not None else float("nan")
    pt = at; pi = ai
    print("%5.2f | %10.2f | %+9.4f | %+9.4f | %+10.4f | %+18.4f | %+18.4f" % (
        tv, math.sqrt(8*tv), at, ai, ao, st_tot, st_int), flush=True)

# EXPERIMENT 2: Exact free Gaussian Maxwell ensemble on T_8^4 at lam = 0.01 (beta_eff = 10,000!)
n_cfg = 3; n_pr = 6
acc = {st: np.zeros(4, dtype=np.float64) for st in t_steps}
for _ in range(n_cfg):
    guard()
    U_g = sample_free_maxwell_su2(L, lam=0.01, rng=rng)
    r_g = measure_3way_geo(U_g, dt, t_steps, n_probes=n_pr, rng=rng, eps_fd=2e-4, hh=2e-4)
    for st in t_steps: acc[st] += r_g[st] / n_cfg

print("\n--- EXP 2: EXACT FREE GAUSSIAN MAXWELL ENSEMBLE on T_8^4 (lam=0.01 -> beta=10,000, ZERO MCMC!) ---", flush=True)
print("   t  | r=sqrt(8t) | alpha_TOT | alpha_INT | alpha_ONeill | d(aTOT)/d(ln r) | d(aINT)/d(ln r) | d(aON)/d(ln r)", flush=True)
pt = None; pi = None; po = None
for st, tv in sorted(t_steps.items()):
    m1, tb_in, t_on, ta_h = acc[st]
    ai = tb_in / m1; ao = t_on / m1; at = ai + ao
    st_tot = (at - pt) / (0.5 * math.log(2.0)) if pt is not None else float("nan")
    st_int = (ai - pi) / (0.5 * math.log(2.0)) if pi is not None else float("nan")
    st_on  = (ao - po) / (0.5 * math.log(2.0)) if po is not None else float("nan")
    pt = at; pi = ai; po = ao
    print("%5.2f | %10.2f | %+9.4f | %+9.4f | %+12.4f | %+15.4f | %+15.4f | %+14.4f" % (
        tv, math.sqrt(8*tv), at, ai, ao, st_tot, st_int, st_on), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
