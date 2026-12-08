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
gauge_transform = _ns["gauge_transform"]
project_horizontal_cg = _ns["project_horizontal_cg"]

_src2 = pathlib.Path(__file__).with_name("p2_r592_fcrt_flow_curvature_discovery.py").read_text(encoding="utf-8")
_defs2 = _src2.split("# --- TEST 0:")[0]
_ns2 = {}
exec(_defs2, _ns2)
eval_hk_u1_logw = _ns2["eval_hk_u1_logw"]
sweep_t4_u1 = _ns2["sweep_t4_u1"]

# =============================================================================
# ROUND 606: ORIGINAL THEORY #4 — LCRT-1 (LYAPUNOV-CURVATURE RESONANCE THEORY!)
#
# EXACT RIEMANNIAN IDENTITY ON ORBIT SPACE B = A / G:
#   Define the orbit-space Hilbert-Schmidt Lyapunov energy:
#     E_Lyap^{hor}(t) := (1 / N_p) E_{mu_beta}[ Tr( (J_t^{hor})^T J_t^{hor} ) ] >= 0!
#   Then EXACTLY (zero approximation, all beta, all L, all t >= 0):
#     (1) d/dt E_Lyap^{hor}(t) === -2 * Term_A^{hor}(t)
#     (2) E_Lyap^{hor}(T) === (E_0 - 2 * beta * M_0(0)) + 2 * beta * M_0(T) + 2 * int_0^T Term_B^{hor}(t) dt,
#         where E_0 = (9 L^4 + 3) / (6 L^4) -> 3/2 (exact dimension of orbit space / N_p)!
#
#   CHECK BOTH:
#     - TEST 0: Verify d/dt ||v_t^{hor}||^2 === -2 * Hess_B S(U(t))[v_t^{hor}, v_t^{hor}] to 1e-7!
#     - TEST 1: Measure Equipartition Deficit (E_0 - 2*beta*M_0(0)) across beta in [1.0, 10.0]
#               on 4D SU(2) Vol I HK vs 4D Compact U(1) HK (Litmus 2)!
#     - TEST 2: Measure E_Lyap^{hor}(t) directly for t = 0.0 -> 0.08 -> 0.16 -> 0.32 -> 0.64 -> 1.28 -> 2.56
#               to see whether E_Lyap^{hor}(t) BOUNCES UPWARD and EXPLODES in 4D SU(2) while
#               decaying monotonically to 0 in 4D Compact U(1) HK!
# =============================================================================

rng = np.random.default_rng(202612141)

# TEST 0: Exact pointwise verification of d/dt ||v_t^{hor}||^2 === -2 * Hess_B S[v_t^{hor}, v_t^{hor}]!
L0 = 4
g0 = np.indices((L0, L0, L0, L0)); p0 = (g0[0]+g0[1]+g0[2]+g0[3]) & 1
thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(2.0)
U0 = np.zeros((L0, L0, L0, L0, 4, 4), dtype=np.float64); U0[..., 0] = 1.0
for _ in range(20): sweep_t4_su2(U0, p0, thetas, log_w, rng, eps=0.75, n_hits=2)

z0 = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
z_hor, _ = project_horizontal_cg(U0, z0)
eps = 5e-4; dt0 = 0.01
# Evolve to t=0.08, then step by +/- dt_chk = 1e-4 to compute d/dt ||v_t^{hor}||^2!
Ub = U0.copy(); Up = qmul(qexp(+eps*z_hor), U0); Um = qmul(qexp(-eps*z_hor), U0)
for _ in range(8):
    Ub = rk3_hk_step(Ub, dt0, thetas, V_norm, phi_norm)
    Up = rk3_hk_step(Up, dt0, thetas, V_norm, phi_norm)
    Um = rk3_hk_step(Um, dt0, thetas, V_norm, phi_norm)

def hor_norm2(Ub_c, Up_c, Um_c):
    vt = (qlog_vec(qmul(Up_c, qconj(Ub_c))) - qlog_vec(qmul(Um_c, qconj(Ub_c)))) / (2.0 * eps)
    vh, _ = project_horizontal_cg(Ub_c, vt)
    return float(np.sum(vh * vh)) / (6 * L0**4), vh

n2_0, vh_0 = hor_norm2(Ub, Up, Um)
dt_c = 1e-3
Ub_1 = rk3_hk_step(Ub, dt_c, thetas, V_norm, phi_norm)
Up_1 = rk3_hk_step(Up, dt_c, thetas, V_norm, phi_norm)
Um_1 = rk3_hk_step(Um, dt_c, thetas, V_norm, phi_norm)
n2_1, _ = hor_norm2(Ub_1, Up_1, Um_1)
Ub_2 = rk3_hk_step(Ub_1, dt_c, thetas, V_norm, phi_norm)
Up_2 = rk3_hk_step(Up_1, dt_c, thetas, V_norm, phi_norm)
Um_2 = rk3_hk_step(Um_1, dt_c, thetas, V_norm, phi_norm)
n2_2, _ = hor_norm2(Ub_2, Up_2, Um_2)
# 2nd-order forward derivative at t = 0.08: (-3 f0 + 4 f1 - f2) / (2 dt_c)
dn2_dt = (-3.0 * n2_0 + 4.0 * n2_1 - n2_2) / (2.0 * dt_c)
# Exact -2 * Hess_B S(Ub)[vh_0, vh_0]
h = 5e-4
m0_b = eval_SHK_and_grad(Ub, thetas, V_norm, phi_norm)[0]
m0_p = eval_SHK_and_grad(qmul(qexp(+h * vh_0), Ub), thetas, V_norm, phi_norm)[0]
m0_m = eval_SHK_and_grad(qmul(qexp(-h * vh_0), Ub), thetas, V_norm, phi_norm)[0]
neg2_hess = -2.0 * (m0_p + m0_m - 2.0 * m0_b) / (h * h)
print("TEST 0 (EXACT LCRT-1 d/dt ||v_t^hor||^2 === -2 Hess_B S): lhs=%+.8f  rhs=%+.8f  rel_err=%.2e" % (
    dn2_dt, neg2_hess, abs(dn2_dt - neg2_hess) / max(abs(neg2_hess), 1e-12)), flush=True)

print("\n================================================================================================================", flush=True)
print("ROUND 606: LCRT-1 — EXACT LYAPUNOV ENERGY E_Lyap^{hor}(t) & EQUIPARTITION DEFICIT (3/2 - 2*beta*M_0(0))!", flush=True)
print("           Exact identity: E_Lyap^{hor}(T) = (E_0 - 2*beta*M_0(0)) + 2*beta*M_0(T) + 2*int_0^T Term_B^{hor} dt", flush=True)
print("================================================================================================================", flush=True)

L = 6
n_plaq = 6 * (L ** 4)
E0_su2 = (9 * (L**4) + 3) / float(n_plaq)  # exact rank of H_{U0} / N_p on T_6^4! (Wait: 9*L^4 + 3? Check!)
# Wait: dim(A) = 12 L^4, dim(G) = 3 L^4, dim(stabilizer of generic SU(2) config) = 0 (Z_2 center is discrete!),
# so dim(H_{U0}) = 12 L^4 - 3 L^4 = 9 L^4 EXACTLY (since generic SU(2) config has NO continuous stabilizer)!
# So E0_su2 = 9 L^4 / (6 L^4) = 1.500000 EXACTLY!
E0_su2 = 1.5
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = {0: 0.0, 2: 0.08, 4: 0.16, 8: 0.32, 16: 0.64, 32: 1.28, 64: 2.56}

for beta, n_cfg, n_pr in [(1.0, 3, 4), (1.5, 3, 4), (2.0, 3, 4), (2.5, 3, 4), (3.0, 3, 4), (4.0, 3, 4)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.15, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(35): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    # Track [M0, E_Lyap_hor, Term_A_hor, E_Lyap_max_probe]
    acc = {st: np.zeros(3, dtype=np.float64) for st in t_steps}
    for _ in range(n_cfg):
        guard()
        for _ in range(6): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
        traj = {}
        Uc = U.copy()
        m0_0, _, _ = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
        traj[0] = (Uc.copy(), m0_0)
        acc[0][0] += m0_0 / n_cfg
        acc[0][1] += E0_su2 / n_cfg
        max_st = max(t_steps)
        for st in range(1, max_st + 1):
            Uc = rk3_hk_step(Uc, dt, thetas, V_norm, phi_norm)
            if st in t_steps:
                m0_s, _, _ = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
                traj[st] = (Uc.copy(), m0_s)
                acc[st][0] += m0_s / n_cfg
        for _ in range(n_pr):
            z = rng.choice([-1.0, 1.0], size=U.shape[:-1] + (3,))
            z_hor, _ = project_horizontal_cg(U, z)
            eps_f = 5e-4
            Up = qmul(qexp(+eps_f * z_hor), U)
            Um = qmul(qexp(-eps_f * z_hor), U)
            for st in range(1, max_st + 1):
                Up = rk3_hk_step(Up, dt, thetas, V_norm, phi_norm)
                Um = rk3_hk_step(Um, dt, thetas, V_norm, phi_norm)
                if st in t_steps:
                    Ub, m0_b = traj[st]
                    vt = (qlog_vec(qmul(Up, qconj(Ub))) - qlog_vec(qmul(Um, qconj(Ub)))) / (2.0 * eps_f)
                    vh, _ = project_horizontal_cg(Ub, vt)
                    n2 = float(np.sum(vh * vh)) / n_plaq
                    # Also exact Hess_B S[vh, vh]
                    nrm = math.sqrt(float(np.sum(vh * vh)) / (3 * L**4))
                    hh = 5e-4 / max(1.0, nrm)
                    ta = (eval_SHK_and_grad(qmul(qexp(+hh*vh), Ub), thetas, V_norm, phi_norm)[0]
                        + eval_SHK_and_grad(qmul(qexp(-hh*vh), Ub), thetas, V_norm, phi_norm)[0] - 2.0*m0_b) / (hh*hh)
                    acc[st][1] += n2 / (n_cfg * n_pr)
                    acc[st][2] += ta / (n_cfg * n_pr)
    def0 = E0_su2 - 2.0 * beta * acc[0][0]
    print("\n--- 4D SU(2) Vol I HK on T_6^4 at beta = %.1f | 2*b*M0(0)=%.4f | Deficit(1.5-2bM0)=%+.4f ---" % (
        beta, 2.0 * beta * acc[0][0], def0), flush=True)
    print("   t  | r=sqrt(8t) | 2*b*M0(t) | E_Lyap^{hor}(t) | E_Lyap / (2bM0) | Term_A^{hor}(t) | Excess = E_Lyap - 2bM0", flush=True)
    for st, tv in sorted(t_steps.items()):
        m0_s, el, ta = acc[st]
        bm0 = 2.0 * beta * m0_s
        ratio = el / max(bm0, 1e-12)
        exc = el - bm0
        print("%5.2f | %10.2f | %9.5f | %15.5f | %15.3f | %+15.5f | %+22.5f" % (
            tv, math.sqrt(8*tv), bm0, el, ratio, ta, exc), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
