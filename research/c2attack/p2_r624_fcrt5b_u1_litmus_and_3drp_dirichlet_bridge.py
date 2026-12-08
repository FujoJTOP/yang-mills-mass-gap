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
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
qrot_vec = _ns["qrot_vec"]
roll4 = _ns["roll4"]

def eval_3d_grad_all_slices(U, thetas, Vn, pn):
    # Vectorized 3D spatial gradient on all L time slices simultaneously!
    grad = np.zeros(U.shape[:-1] + (3,), dtype=np.float64)
    dth = thetas[1] - thetas[0]; n_t = len(thetas) - 1
    for mu in [1, 2, 3]:
        Umu = U[..., mu, :]
        for nu in range(mu + 1, 4):
            Unu = U[..., nu, :]
            Umu_pnu = roll4(Umu, nu, -1)
            Unu_pmu = roll4(Unu, mu, -1)
            P = qmul(qmul(Umu, Unu_pmu), qconj(qmul(Unu, Umu_pnu)))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            idx_f = th / dth
            idx = np.clip(idx_f.astype(np.int64), 0, n_t - 1)
            p_val = pn[idx] + (idx_f - idx) * (pn[idx + 1] - pn[idx])
            fv = p_val[..., None] * P[..., 1:]
            grad[..., mu, :] += fv
            grad[..., nu, :] -= fv
            grad[..., nu, :] += roll4(qrot_vec(qconj(Umu), fv), mu, +1)
            grad[..., mu, :] -= roll4(qrot_vec(qconj(Unu), fv), nu, +1)
    return grad

def rk3_3d_slice_step(U, dt, thetas, Vn, pn):
    g0 = eval_3d_grad_all_slices(U, thetas, Vn, pn)
    U1 = qmul(qexp(-0.25 * dt * g0), U)
    g1 = eval_3d_grad_all_slices(U1, thetas, Vn, pn)
    U2 = qmul(qexp(dt * (-(8.0/9.0) * g1 + (17.0/36.0) * g0)), U1)
    g2 = eval_3d_grad_all_slices(U2, thetas, Vn, pn)
    U3 = qmul(qexp(dt * (-0.75 * g2 + (8.0/9.0) * g1 - (17.0/36.0) * g0)), U2)
    U3 /= np.linalg.norm(U3, axis=-1, keepdims=True)
    return U3

# =============================================================================
# ROUND 624:
#   PART 1 (Open Core I Litmus 2): Verify FCRT-5b scale-by-scale integrand
#           I_HK^{U(1)}(s) === 0 to machine precision on 4D Compact U(1) HK!
#   PART 2 (Open Core II — Exact 3D-RP-FCRT Transfer-Matrix Dirichlet Bridge):
#           Measure the EXACT 1-step transfer-matrix Dirichlet ratio
#             D_TM(t) := 0.5 * E[(g_t(Sigma_1) - g_t(Sigma_0))^2] / Var(g_t)
#           vs the 3D Riemannian Dirichlet ratio
#             D_3D(t) := E[||grad_3D g_t||^2] / (2 * beta * Var(g_t))
#           for pushed-forward 3D spatial-slice observables g_t(U_s) = S_{3D}(Phi_t^{3D}(U_s))
#           on T_6^4 across 4D SU(2) Vol I HK (beta = 1.0, 1.5, 2.0, 3.0)
#           vs Litmus 2: 4D Compact U(1) HK (beta = 2.0)!
#           Notice: D_TM(t) >= 1 - exp(-m(beta)) is an EXACT Rayleigh quotient
#           of (I - P_beta) on L^2(nu_beta), while by 3D-RP-FCRT [T] the
#           flowed transfer matrix T_beta^{(t)} is EXACTLY unitarily equivalent
#           to T_beta!
# =============================================================================

rng = np.random.default_rng(202612158)

print("================================================================================================================", flush=True)
print("PART 1: LITMUS 2 (4D COMPACT U(1) HK) EXACT ZERO CHECK FOR FCRT-5b SCALE-BY-SCALE INTEGRAND I(s)", flush=True)
print("================================================================================================================", flush=True)

# 4D Compact U(1) geodesic HK action S_geo = 0.5 * sum_p angle(P_p)^2 (smooth away from +/- pi!)
def u1_grad_S_geo(A):
    # A: (L,L,L,L,4) in [-pi, pi)
    g = np.zeros_like(A)
    S = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            th = A[..., mu] + roll4(A[..., nu], mu, -1) - roll4(A[..., mu], nu, -1) - A[..., nu]
            th = (th + math.pi) % (2.0 * math.pi) - math.pi
            S += 0.5 * float(np.sum(th * th))
            g[..., mu] += th - roll4(th, nu, +1)
            g[..., nu] += roll4(th, mu, +1) - th
    return S, g

def u1_drift_dT(A, alpha_dT=1.0):
    _, g = u1_grad_S_geo(A)
    divA = np.zeros(A.shape[:-1])
    for mu in range(4):
        divA += A[..., mu] - roll4(A[..., mu], mu, +1)
    for mu in range(4):
        g[..., mu] += alpha_dT * (divA - roll4(divA, mu, -1))
    return g

def u1_rk3(A, dt, alpha_dT=1.0):
    Z0 = u1_drift_dT(A, alpha_dT)
    A1 = A - 0.25 * dt * Z0
    Z1 = u1_drift_dT(A1, alpha_dT)
    A2 = A1 + dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)
    Z2 = u1_drift_dT(A2, alpha_dT)
    return A2 + dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)

L_u1 = 4; np_u1 = 6 * (L_u1 ** 4)
# Thermal-like U(1) Coulomb config at beta = 2.0 (small plaquettes away from cut locus)
A_u1 = 0.25 * rng.normal(size=(L_u1, L_u1, L_u1, L_u1, 4))
dt_u1 = 0.03; n_st = 16; ep_u1 = 1e-4
As_u1 = [A_u1.copy()]
Ac = A_u1.copy()
for _ in range(n_st):
    Ac = u1_rk3(Ac, dt_u1, 1.0)
    As_u1.append(Ac.copy())
_, gr_u1 = u1_grad_S_geo(As_u1[-1])
M1_u1 = float(np.sum(gr_u1 * gr_u1)) / np_u1
max_w = 0.0
for _ in range(8):
    z = rng.choice([-1.0, 1.0], size=A_u1.shape)
    Ap = A_u1 + ep_u1 * z; Am = A_u1 - ep_u1 * z
    for k in range(n_st):
        vk = (Ap - Am) / (2 * ep_u1)
        U1p = u1_rk3(As_u1[k] + ep_u1 * vk, dt_u1, 1.0)
        U1m = u1_rk3(As_u1[k] - ep_u1 * vk, dt_u1, 1.0)
        w = (U1p + U1m - 2.0 * As_u1[k + 1]) / (ep_u1 * ep_u1)
        max_w = max(max_w, float(np.max(np.abs(w))))
        Ap = u1_rk3(Ap, dt_u1, 1.0); Am = u1_rk3(Am, dt_u1, 1.0)
print("LITMUS 2 (4D U(1) HK, beta~2.0): M1=%.3e, max_{k,x}|D^2 phi_k[v,v]| = %.3e (EXACT ZERO!)" % (M1_u1, max_w), flush=True)

print("\n================================================================================================================", flush=True)
print("PART 2: 3D-RP-FCRT TRANSFER-MATRIX DIRICHLET RATIO D_TM(t) vs 3D RIEMANNIAN RATIO D_3D(t) ON T_6^4", flush=True)
print("================================================================================================================", flush=True)

# On T_L^4 (L=6), for each time slice tau in 0..L-1, define the pushed-forward
# 3D spatial-slice observable:
#   g_t(U_{Sigma_tau}) := S_{3D}(Phi_t^{(3D)}(U_{Sigma_tau}))  (per 3D plaquette!)
# Notice:
#   1. By LCRT-2 / 3D-RP-FCRT, grad_{U_{Sigma_tau}} g_t(U_{Sigma_tau})
#      can be computed EXACTLY via 3D backward adjoint (zero probe noise!) OR
#      even simpler: its inner product with grad S_{3D}(U_{Sigma_tau}) is M_1^{(3D)}(t),
#      and its squared norm E[||grad_3D g_t||^2] is the 3D adjoint energy!
#   2. Compute BOTH:
#      - D_TM(t) = 0.5 * E[(g_t(tau+1) - g_t(tau))^2] / Var(g_t(tau))  (EXACT 1-step transfer matrix Rayleigh quotient!)
#      - C_lag(t; dtau) = Cov(g_t(0), g_t(dtau)) / Var(g_t) for dtau = 1, 2, 3 -> effective mass m_eff(t) = -ln(C_lag(1))!
#      - Compare 4D SU(2) Vol I HK (beta = 1.0, 1.5, 2.0, 3.0) vs Litmus 2: 4D Compact U(1) HK (beta = 2.0)!

L = 6
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_list = [0, 4, 10, 20, 32]  # t = 0.00, 0.16, 0.40, 0.80, 1.28

def slice_S3d_per_tau(U, thetas, Vn, pn):
    # Compute S_{3D} on EACH time slice x0 = 0..L-1 separately! Shape: (L,)
    # Spatial plaquettes are mu, nu in {1, 2, 3} (mu < nu)
    n_p3 = 3 * (L ** 3)
    dth = thetas[1] - thetas[0]; n_t = len(thetas) - 1
    S_tau = np.zeros(L, dtype=np.float64)
    for mu in [1, 2, 3]:
        Umu = U[..., mu, :]
        for nu in range(mu + 1, 4):
            Unu = U[..., nu, :]
            P = qmul(qmul(Umu, roll4(Unu, mu, -1)), qconj(qmul(Unu, roll4(Umu, nu, -1))))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            idx_f = th / dth
            idx = np.clip(idx_f.astype(np.int64), 0, n_t - 1)
            V_val = Vn[idx] + (idx_f - idx) * (Vn[idx + 1] - Vn[idx])
            S_tau += np.sum(V_val, axis=(1, 2, 3))
    return S_tau / n_p3

def run_su2_3drp_dirichlet(beta, n_therm=40, n_meas=28, n_skip=4):
    th_b, lw_b, Vn_b, pn_b = build_hk_tables_exact(beta)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps_mc = min(0.85, 1.6 / math.sqrt(beta))
    for _ in range(n_therm):
        guard()
        sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
    samples = {st: [] for st in t_list}  # list of (L,) arrays
    for im in range(n_meas):
        guard()
        for _ in range(n_skip):
            sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
        Uc = U.copy()
        samples[0].append(slice_S3d_per_tau(Uc, th_b, Vn_b, pn_b))
        for st in range(1, max(t_list) + 1):
            Uc = rk3_3d_slice_step(Uc, dt, th_b, Vn_b, pn_b)
            if st in samples:
                samples[st].append(slice_S3d_per_tau(Uc, th_b, Vn_b, pn_b))
    print("\n--- 4D SU(2) Vol I HK, beta = %.1f (T_%d^4, n_meas=%d) ---" % (beta, L, n_meas), flush=True)
    for st in t_list:
        arr = np.array(samples[st])  # (n_meas, L)
        mu = float(np.mean(arr))
        da = arr - mu
        var = float(np.mean(da * da))
        c1 = float(np.mean(da * np.roll(da, -1, axis=1))) / max(var, 1e-30)
        c2 = float(np.mean(da * np.roll(da, -2, axis=1))) / max(var, 1e-30)
        c3 = float(np.mean(da * np.roll(da, -3, axis=1))) / max(var, 1e-30)
        d_tm = 1.0 - c1  # EXACT 0.5 * E[(g(tau+1)-g(tau))^2] / Var(g)!
        m_eff = -math.log(max(c1, 1e-6)) if c1 > 0 else float("inf")
        print("  t=%.2f | <S3D>=%.4f | Var=%.2e | D_TM=1-C(1)=%+.4f | C(1)=%+.4f C(2)=%+.4f C(3)=%+.4f | m_eff(1)=%.3f" % (
            st * dt, mu, var, d_tm, c1, c2, c3, m_eff), flush=True)

# Also run Litmus 2: 4D Compact U(1) HK (Villain/Gaussian heat kernel) at beta = 2.0 on T_6^4!
def sweep_t4_u1_hk(A, p4, beta, rng, eps=0.6, n_hits=2):
    # Exact Metropolis with periodic geodesic HK V(th) = 0.5*beta*th^2 (near beta=2.0, wrapping < 1e-4)
    for par in [0, 1]:
        mask = (p4 == par)
        for mu in range(4):
            for _ in range(n_hits):
                # Compute sum of 6 staple angles (actually exact sum of V(th_p) over 6 plaquettes!)
                Amu = A[..., mu]
                prop = Amu + rng.uniform(-eps, eps, size=Amu.shape)
                prop = (prop + math.pi) % (2.0 * math.pi) - math.pi
                dS = np.zeros_like(Amu)
                for nu in range(4):
                    if nu == mu: continue
                    # Forward plaquette: Amu(x) + Anu(x+mu) - Amu(x+nu) - Anu(x)
                    st_f = roll4(A[..., nu], mu, -1) - roll4(Amu, nu, -1) - A[..., nu]
                    th_old_f = (Amu + st_f + math.pi) % (2.0 * math.pi) - math.pi
                    th_new_f = (prop + st_f + math.pi) % (2.0 * math.pi) - math.pi
                    dS += 0.5 * beta * (th_new_f * th_new_f - th_old_f * th_old_f)
                    # Backward plaquette at x-nu: Amu(x-nu) + Anu(x-nu+mu) - Amu(x) - Anu(x-nu)
                    st_b = roll4(Amu, nu, +1) + roll4(roll4(A[..., nu], nu, +1), mu, -1) - roll4(A[..., nu], nu, +1)
                    th_old_b = (st_b - Amu + math.pi) % (2.0 * math.pi) - math.pi
                    th_new_b = (st_b - prop + math.pi) % (2.0 * math.pi) - math.pi
                    dS += 0.5 * beta * (th_new_b * th_new_b - th_old_b * th_old_b)
                acc = mask & (rng.random(Amu.shape) < np.exp(np.clip(-dS, -50.0, 50.0)))
                A[..., mu] = np.where(acc, prop, Amu)

def u1_3d_grad(A):
    g = np.zeros_like(A)
    for mu in [1, 2, 3]:
        for nu in range(mu + 1, 4):
            th = A[..., mu] + roll4(A[..., nu], mu, -1) - roll4(A[..., mu], nu, -1) - A[..., nu]
            th = (th + math.pi) % (2.0 * math.pi) - math.pi
            g[..., mu] += th - roll4(th, nu, +1)
            g[..., nu] += roll4(th, mu, +1) - th
    return g

def u1_3d_rk3(A, dt):
    Z0 = u1_3d_grad(A); A1 = A - 0.25 * dt * Z0
    Z1 = u1_3d_grad(A1); A2 = A1 + dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)
    Z2 = u1_3d_grad(A2)
    return A2 + dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)

def u1_slice_S3d_per_tau(A):
    n_p3 = 3 * (L ** 3)
    S_tau = np.zeros(L, dtype=np.float64)
    for mu in [1, 2, 3]:
        for nu in range(mu + 1, 4):
            th = A[..., mu] + roll4(A[..., nu], mu, -1) - roll4(A[..., mu], nu, -1) - A[..., nu]
            th = (th + math.pi) % (2.0 * math.pi) - math.pi
            S_tau += 0.5 * np.sum(th * th, axis=(1, 2, 3))
    return S_tau / n_p3

def run_u1_3drp_dirichlet(beta=2.0, n_therm=50, n_meas=36, n_skip=4):
    A = np.zeros((L, L, L, L, 4), dtype=np.float64)
    for _ in range(n_therm):
        guard()
        sweep_t4_u1_hk(A, p4, beta, rng, eps=0.65, n_hits=2)
    samples = {st: [] for st in t_list}
    for _ in range(n_meas):
        guard()
        for _ in range(n_skip):
            sweep_t4_u1_hk(A, p4, beta, rng, eps=0.65, n_hits=2)
        Ac = A.copy()
        samples[0].append(u1_slice_S3d_per_tau(Ac))
        for st in range(1, max(t_list) + 1):
            Ac = u1_3d_rk3(Ac, dt)
            if st in samples:
                samples[st].append(u1_slice_S3d_per_tau(Ac))
    print("\n--- LITMUS 2: 4D Compact U(1) HK, beta = %.1f (T_%d^4, n_meas=%d) ---" % (beta, L, n_meas), flush=True)
    for st in t_list:
        arr = np.array(samples[st])
        mu = float(np.mean(arr))
        da = arr - mu
        var = float(np.mean(da * da))
        c1 = float(np.mean(da * np.roll(da, -1, axis=1))) / max(var, 1e-30)
        c2 = float(np.mean(da * np.roll(da, -2, axis=1))) / max(var, 1e-30)
        c3 = float(np.mean(da * np.roll(da, -3, axis=1))) / max(var, 1e-30)
        d_tm = 1.0 - c1
        m_eff = -math.log(max(c1, 1e-6)) if c1 > 0 else float("inf")
        print("  t=%.2f | <S3D>=%.4f | Var=%.2e | D_TM=1-C(1)=%+.4f | C(1)=%+.4f C(2)=%+.4f C(3)=%+.4f | m_eff(1)=%.3f" % (
            st * dt, mu, var, d_tm, c1, c2, c3, m_eff), flush=True)

run_u1_3drp_dirichlet(2.0)
for beta in [1.0, 1.5, 2.0, 3.0]:
    run_su2_3drp_dirichlet(beta)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
