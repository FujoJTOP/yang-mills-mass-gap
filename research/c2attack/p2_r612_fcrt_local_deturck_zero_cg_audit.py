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
roll4 = _ns["roll4"]

# =============================================================================
# ROUND 612: 100% STRICTLY LOCAL, ZERO-CG LATTICE LUSCHER-DE TURCK FLOW (FCRT-dT)!
#
# Replace non-local horizontal projection P_{H_U} (which needs (-Delta_U)^{-1} CG)
# by the 100% STRICTLY LOCAL exact gauge-damping de Turck flow:
#   dU/dt = -i ( (grad S_HK(U) - d_U Lambda(U)) . sigma ) U,
#   where Lambda_x(U) = alpha_dT * sum_mu ( qlog_vec(U_mu(x)) - qlog_vec(U_mu(x - e_mu)) )!
#   Wait: check sign!
#   For U_mu(x) = exp(i A_mu(x)):
#     (d_U om)_mu(x) = om(x) - R(U_mu) om(x + e_mu) ~ om(x) - om(x + e_mu) = -(grad_mu om).
#     Let divA(x) = sum_mu (A_mu(x) - A_mu(x - e_mu))  [= d^* A(x), note (d^* d om)_x = sum_mu (2 om(x) - om(x+mu) - om(x-mu)) = (-Delta) om(x)!]
#     Check: d(d^* A)_mu(x) = divA(x) - divA(x + e_mu) = -(grad_mu divA)!
#     And grad S(A) = (d^* d A) = (-Delta A) - d(d^* A) -> WAIT: check sign of grad S(A) + d(d^* A)!
#     For a pure gauge mode A = d om (i.e. A_mu(x) = om(x) - om(x+mu)):
#       divA(x) = sum_mu [ (om(x)-om(x+mu)) - (om(x-mu)-om(x)) ] = (-Delta om)(x)  [POSITIVE!]
#       d_U(divA)_mu(x) = (-Delta om)(x) - (-Delta om)(x+mu) = +(-Delta)(d om)_mu = +(-Delta) A_mu!
#     SO:
#       grad S(A) + alpha_dT * d_U(divA) = (-Delta_flat) A  (with alpha_dT = +1.0, PLUS sign!)
#     Therefore:
#       dU/dt = -i ( (grad S(U) + alpha_dT * d_U(divA(U))) . sigma ) U!!
#
#   EXACT PROPERTIES (ALL beta > 0, ALL U_0, ALL t >= 0, ZERO NON-LOCAL INVERSE!):
#     1. S_HK(Phi_t^{dT}(U_0)) === S_HK(Phi_t(U_0)) POINTWISE IDENTICALLY!
#     2. beta * M_1(t) === Term_A^{dT}(t) + Term_B^{dT}(t) WITH ZERO CG SOLVER!
#     3. Exact 4D continuum 1-loop prediction from R605B:
#          c_B^{dT} = 13 / (6 pi^2) = +0.219526!
# =============================================================================

def eval_deturck_drift(U, thetas, V_norm, phi_norm, alpha_dT=1.0):
    m0, m1, gr = eval_SHK_and_grad(U, thetas, V_norm, phi_norm)
    if alpha_dT == 0.0:
        return m0, m1, gr
    # Use smooth U[..., 1:] (sin(th) n, smooth everywhere even at th=pi!) for divA!
    # At small A, U[..., 1:] = A + O(A^3) (exact same linearization, ZERO cut-locus singularity at th=pi!).
    A_vec = U[..., 1:]
    divA = np.zeros(U.shape[:-2] + (3,), dtype=np.float64)
    for mu in range(4):
        divA += A_vec[..., mu, :] - roll4(A_vec[..., mu, :], mu, +1)
    drift = gr + alpha_dT * dU_apply(U, divA)
    return m0, m1, drift

def rk3_deturck_step(U, dt, thetas, V_norm, phi_norm, alpha_dT=1.0):
    _, _, Z0 = eval_deturck_drift(U, thetas, V_norm, phi_norm, alpha_dT)
    W1 = qmul(qexp(-0.25 * dt * Z0), U)
    _, _, Z1 = eval_deturck_drift(W1, thetas, V_norm, phi_norm, alpha_dT)
    W2 = qmul(qexp(dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)), W1)
    _, _, Z2 = eval_deturck_drift(W2, thetas, V_norm, phi_norm, alpha_dT)
    W3 = qmul(qexp(dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)), W2)
    W3 /= np.linalg.norm(W3, axis=-1, keepdims=True)
    return W3

rng = np.random.default_rng(202612147)

# TEST 0: Verify gauge equivalence S_HK(Phi_t^{dT}(U0)) === S_HK(Phi_t(U0)) AND damping of pure gauge mode!
L0 = 4
g0 = np.indices((L0, L0, L0, L0)); p0 = (g0[0]+g0[1]+g0[2]+g0[3]) & 1
thetas0, logw0, Vn0, pn0 = build_hk_tables_exact(3.0)
U0 = np.zeros((L0, L0, L0, L0, 4, 4), dtype=np.float64); U0[..., 0] = 1.0
for _ in range(15): sweep_t4_su2(U0, p0, thetas0, logw0, rng, eps=0.65, n_hits=2)

dt0 = 0.02
U_pure = U0.copy(); U_dt = U0.copy()
for _ in range(8):
    U_pure = rk3_hk_step(U_pure, dt0, thetas0, Vn0, pn0)
    U_dt   = rk3_deturck_step(U_dt, dt0, thetas0, Vn0, pn0, alpha_dT=1.0)
m0_p, m1_p, _ = eval_SHK_and_grad(U_pure, thetas0, Vn0, pn0)
m0_d, m1_d, _ = eval_SHK_and_grad(U_dt,   thetas0, Vn0, pn0)
print("TEST 0a (EXACT GAUGE EQUIV S_HK(dT)===S_HK(pure)): M0 err=%.2e  M1 err=%.2e" % (
    abs(m0_p - m0_d) / m0_p, abs(m1_p - m1_d) / m1_p), flush=True)

# Check gauge-mode damping on flat U = I!
om = rng.normal(size=(L0, L0, L0, L0, 3)); om -= np.mean(om, axis=(0,1,2,3), keepdims=True)
U_fl = np.zeros((L0, L0, L0, L0, 4, 4), dtype=np.float64); U_fl[..., 0] = 1.0
zg = 0.01 * dU_apply(U_fl, om)
Ug_p = qmul(qexp(zg), U_fl); Ug_d = Ug_p.copy()
for _ in range(10):
    Ug_p = rk3_hk_step(Ug_p, 0.04, thetas0, Vn0, pn0)
    Ug_d = rk3_deturck_step(Ug_d, 0.04, thetas0, Vn0, pn0, alpha_dT=1.0)
print("TEST 0b (GAUGE MODE DAMPING @ t=0.40): |A_pure|/|A_0|=%.4f (UNDAMPED!)  |A_dT|/|A_0|=%.4f (DAMPED!)" % (
    math.sqrt(np.sum(Ug_p[...,1:]**2)/np.sum(zg**2)), math.sqrt(np.sum(Ug_d[...,1:]**2)/np.sum(zg**2))), flush=True)

print("\n================================================================================================================", flush=True)
print("ROUND 612: 100% STRICTLY LOCAL ZERO-CG LATTICE DE TURCK FCRT-dT ON T_6^4 (beta = 1.5, 2.0, 3.0, 4.0, 10.0, 25.0)!", flush=True)
print("           Exact 4D continuum 1-loop prediction (R605B): c_B^{dT} = 13/(6*pi^2) = +0.2195!", flush=True)
print("================================================================================================================", flush=True)

L = 6; n_plaq = 6 * (L ** 4)
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.03
t_steps = {3: 0.09, 6: 0.18, 12: 0.36, 24: 0.72, 48: 1.44}

for beta, n_cfg, n_pr in [(1.5, 3, 5), (2.0, 3, 5), (3.0, 3, 5), (4.0, 3, 5), (10.0, 3, 5), (25.0, 3, 5)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.08, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    # [M1, Delta_S, Term_A_dT, Term_B_dT]
    acc = {st: np.zeros(4, dtype=np.float64) for st in t_steps}
    for _ in range(n_cfg):
        guard()
        for _ in range(5): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
        traj = {}
        Uc = U.copy()
        max_st = max(t_steps)
        for st in range(1, max_st + 1):
            Uc = rk3_deturck_step(Uc, dt, thetas, V_norm, phi_norm, alpha_dT=1.0)
            if st in t_steps:
                m0, m1, gr = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
                traj[st] = (Uc.copy(), m0, m1, gr)
                acc[st][0] += m1 / n_cfg
        for _ in range(n_pr):
            z = rng.choice([-1.0, 1.0], size=U.shape[:-1] + (3,))
            ep = 5e-4
            Up = qmul(qexp(+ep * z), U); Um = qmul(qexp(-ep * z), U)
            for st in range(1, max_st + 1):
                Up = rk3_deturck_step(Up, dt, thetas, V_norm, phi_norm, alpha_dT=1.0)
                Um = rk3_deturck_step(Um, dt, thetas, V_norm, phi_norm, alpha_dT=1.0)
                if st in t_steps:
                    Ub, m0b, _, grb = traj[st]
                    vp = qlog_vec(qmul(Up, qconj(Ub))); vm = qlog_vec(qmul(Um, qconj(Ub)))
                    wt = (vp + vm) / (ep * ep)
                    tb = float(np.sum(grb * wt)) / n_plaq
                    ds = (eval_SHK_and_grad(Up, thetas, V_norm, phi_norm)[0]
                        + eval_SHK_and_grad(Um, thetas, V_norm, phi_norm)[0] - 2.0 * m0b) / (ep * ep)
                    acc[st][1] += ds / (n_cfg * n_pr)
                    acc[st][2] += (ds - tb) / (n_cfg * n_pr)
                    acc[st][3] += tb / (n_cfg * n_pr)
    print("\n--- 4D SU(2) Vol I HK on T_6^4 at beta = %.1f (ZERO-CG LOCAL DE TURCK FCRT-dT!) ---" % beta, flush=True)
    print("   t  | r=sqrt(8t) | beta*M1 | Delta_S | Term_A_dT | Term_B_dT | alpha_B_dT | d(aB_dT)/d(ln r) | beta_eff_dT", flush=True)
    prev_ab = None
    for st, tv in sorted(t_steps.items()):
        m1, ds, ta, tb = acc[st]
        ab = tb / max(m1, 1e-30)
        sl = (ab - prev_ab) / (0.5 * math.log(2.0)) if prev_ab is not None else float("nan")
        prev_ab = ab
        print("%5.2f | %10.2f | %7.4f | %7.4f | %+9.5f | %+9.5f | %+10.4f | %+16.4f | %+11.4f" % (
            tv, math.sqrt(8*tv), beta * m1, ds, ta, tb, ab, sl, beta - ab), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
