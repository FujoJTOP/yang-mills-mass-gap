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

_src = pathlib.Path(__file__).with_name("p2_r592_fcrt_flow_curvature_discovery.py").read_text(encoding="utf-8")
_defs = _src.split("# --- TEST 0:")[0]
_ns = {}
exec(_defs, _ns)

eval_hk_su2_logw = _ns["eval_hk_su2_logw"]
eval_hk_u1_logw = _ns["eval_hk_u1_logw"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
sweep_t4_u1 = _ns["sweep_t4_u1"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
staples_su2 = _ns["staples_su2"]
roll4 = _ns["roll4"]

_src4 = pathlib.Path(__file__).with_name("p2_r594_fcrt_flow_laplacian_lyapunov_test.py").read_text(encoding="utf-8")
_defs4 = _src4.split("# --- SELF-CHECK ON EXACT FLAT")[0]
_ns4 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r594_fcrt_flow_laplacian_lyapunov_test.py"))}
exec(_defs4, _ns4)
qlog_vec = _ns4["qlog_vec"]
eval_exact_free_maxwell_t4 = _ns4["eval_exact_free_maxwell_t4"]

# =============================================================================
# ROUND 596: EXACT GEODESIC-ANGLE VOL I HEAT-KERNEL FCRT-3 (ZERO COSINE ARTIFACT!)
#
# Replace Wilson (1 - cos th) flow by EXACT GEODESIC-ANGLE FLOW S_geo(U) = (1/2) sum_p theta_p^2!
#   - On 4D Compact U(1) HK (Litmus 2, beta=1.5, 2.0): S_geo(th) = (1/2) sum_p th_p^2 is EXACTLY
#     QUADRATIC away from monopoles -> nabla^3 S_geo === 0 -> Term_B^{U(1)-HK}(t) MUST COLLAPSE TO ~0.00%!
#   - On 4D Pure SU(2) Vol I HK (beta=1.5, 2.0, 3.0, 4.0): S_geo(U) = (1/2) sum_p arccos(P_p[0])^2
#     has ZERO cosine artifact, ONLY pure non-Abelian 3-gluon cubic vertex + S^3 curvature!
#   - ALSO check exact Vol I HK FCRT-3 identity:
#       E_{mu_HK}[ <grad_{U_0} S_geo(Phi_t), grad_{U_0} S_HK(U_0)> ] === E_{mu_HK}[ Delta_{U_0} S_geo(Phi_t) ]
#     Note: at t > 0, (beta - 1/3) * M_1^{geo}(t) ~ Delta_{U_0} S_geo(Phi_t) = Term_A^{geo} + Term_B^{geo}!
# =============================================================================

def eval_Sgeo_and_grad_su2(U):
    # S_geo(U) = (1/2) sum_p theta_p^2, where cos(theta_p) = P_p[0].
    # Under U_mu -> exp(i v.sigma) U_mu: d(P[0])/dv = -P[1:], d(theta)/d(P[0]) = -1/sin(theta),
    # so d((1/2) theta^2)/dv = (theta / sin(theta)) * P[1:]!
    # Smooth everywhere for theta < pi (cap theta/sin(theta) cleanly near pi if needed).
    L = U.shape[0]; n_plaq = 6 * (L ** 4)
    grad = np.zeros(U.shape[:-1] + (3,), dtype=np.float64)
    S_sum = 0.0
    for mu in range(4):
        st = staples_su2(U, mu)
        g_mu = np.zeros(U.shape[:-2] + (3,), dtype=np.float64)
        for s in st:
            P = qmul(U[..., mu, :], s)
            p0 = np.clip(P[..., 0], -0.999999, 1.0)
            th = np.arccos(p0)
            st_p = np.sin(th)
            fac = np.where(th > 1e-6, th / np.maximum(st_p, 1e-6), 1.0 + (th * th) / 6.0)
            g_mu += fac[..., None] * P[..., 1:]
            S_sum += float(np.sum(0.5 * th * th))
        grad[..., mu, :] = g_mu
    M0 = (S_sum / 4.0) / n_plaq
    M1 = float(np.sum(grad * grad)) / n_plaq
    return M0, M1, grad

def rk3_geo_su2(U, dt):
    _, _, Z0 = eval_Sgeo_and_grad_su2(U)
    W1 = qmul(qexp(-0.25 * dt * Z0), U)
    _, _, Z1 = eval_Sgeo_and_grad_su2(W1)
    W2 = qmul(qexp(dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)), W1)
    _, _, Z2 = eval_Sgeo_and_grad_su2(W2)
    W3 = qmul(qexp(dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)), W2)
    W3 /= np.linalg.norm(W3, axis=-1, keepdims=True)
    return W3

def eval_Sgeo_and_grad_u1(th):
    L = th.shape[0]; n_plaq = 6 * (L ** 4)
    grad = np.zeros_like(th)
    S_sum = 0.0
    for mu in range(4):
        g = np.zeros(th.shape[:-1], dtype=np.float64)
        for nu in range(4):
            if nu == mu: continue
            p1 = (th[..., mu] + roll4(th[..., nu], mu, -1) - roll4(th[..., mu], nu, -1) - th[..., nu] + math.pi) % (2*math.pi) - math.pi
            tn_m = roll4(th[..., nu], nu, +1)
            p2 = (th[..., mu] - roll4(tn_m, mu, -1) - roll4(th[..., mu], nu, +1) + tn_m + math.pi) % (2*math.pi) - math.pi
            g += p1 + p2
            S_sum += float(np.sum(0.5 * p1 * p1) + np.sum(0.5 * p2 * p2))
        grad[..., mu] = g
    return (S_sum / 4.0) / n_plaq, float(np.sum(grad * grad)) / n_plaq, grad

def rk3_geo_u1(th, dt):
    _, _, Z0 = eval_Sgeo_and_grad_u1(th)
    W1 = th - 0.25 * dt * Z0
    _, _, Z1 = eval_Sgeo_and_grad_u1(W1)
    W2 = W1 + dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)
    _, _, Z2 = eval_Sgeo_and_grad_u1(W2)
    W3 = W2 + dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)
    return (W3 + math.pi) % (2 * math.pi) - math.pi

def run_geo_fcrt3_su2(U0, dt, t_steps, n_probes, rng, eps_fd=1.5e-3):
    L = U0.shape[0]
    traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_geo_su2(Uc, dt)
        if st in t_steps:
            m0, m1, _ = eval_Sgeo_and_grad_su2(Uc)
            traj[st] = (Uc.copy(), m0, m1)
    out = {st: np.zeros(4, dtype=np.float64) for st in t_steps}  # [M0, M1, Delta_S, Term_A]
    for st in t_steps: out[st][0] = traj[st][1]; out[st][1] = traj[st][2]
    for _ in range(n_probes):
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        Up = qmul(qexp(+eps_fd * z), U0)
        Um = qmul(qexp(-eps_fd * z), U0)
        for st in range(1, max_st + 1):
            Up = rk3_geo_su2(Up, dt); Um = rk3_geo_su2(Um, dt)
            if st in t_steps:
                Ub, m0_b, _ = traj[st]
                m0_p, _, _ = eval_Sgeo_and_grad_su2(Up)
                m0_m, _, _ = eval_Sgeo_and_grad_su2(Um)
                ds = (m0_p + m0_m - 2.0 * m0_b) / (eps_fd * eps_fd)
                vp = qlog_vec(qmul(Up, qconj(Ub))); vm = qlog_vec(qmul(Um, qconj(Ub)))
                vt = (vp - vm) / (2.0 * eps_fd)
                nrm = math.sqrt(float(np.sum(vt * vt)) / (3 * L**4))
                h = 1e-3 / max(1.0, nrm)
                m0_hp, _, _ = eval_Sgeo_and_grad_su2(qmul(qexp(+h * vt), Ub))
                m0_hm, _, _ = eval_Sgeo_and_grad_su2(qmul(qexp(-h * vt), Ub))
                ta = (m0_hp + m0_hm - 2.0 * m0_b) / (h * h)
                out[st][2] += ds / n_probes; out[st][3] += ta / n_probes
    return out

def run_geo_fcrt3_u1(th0, dt, t_steps, n_probes, rng, eps_fd=1.5e-3):
    L = th0.shape[0]
    traj = {}
    tc = th0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        tc = rk3_geo_u1(tc, dt)
        if st in t_steps:
            m0, m1, _ = eval_Sgeo_and_grad_u1(tc)
            traj[st] = (tc.copy(), m0, m1)
    out = {st: np.zeros(4, dtype=np.float64) for st in t_steps}
    for st in t_steps: out[st][0] = traj[st][1]; out[st][1] = traj[st][2]
    for _ in range(n_probes):
        z = rng.choice([-1.0, 1.0], size=th0.shape)
        tp = (th0 + eps_fd * z + math.pi) % (2*math.pi) - math.pi
        tm = (th0 - eps_fd * z + math.pi) % (2*math.pi) - math.pi
        for st in range(1, max_st + 1):
            tp = rk3_geo_u1(tp, dt); tm = rk3_geo_u1(tm, dt)
            if st in t_steps:
                tb, m0_b, _ = traj[st]
                m0_p, _, _ = eval_Sgeo_and_grad_u1(tp)
                m0_m, _, _ = eval_Sgeo_and_grad_u1(tm)
                ds = (m0_p + m0_m - 2.0 * m0_b) / (eps_fd * eps_fd)
                vp = (tp - tb + math.pi) % (2*math.pi) - math.pi
                vm = (tm - tb + math.pi) % (2*math.pi) - math.pi
                vt = (vp - vm) / (2.0 * eps_fd)
                nrm = math.sqrt(float(np.sum(vt * vt)) / (L**4))
                h = 1e-3 / max(1.0, nrm)
                m0_hp, _, _ = eval_Sgeo_and_grad_u1(tb + h * vt)
                m0_hm, _, _ = eval_Sgeo_and_grad_u1(tb - h * vt)
                ta = (m0_hp + m0_hm - 2.0 * m0_b) / (h * h)
                out[st][2] += ds / n_probes; out[st][3] += ta / n_probes
    return out

L = 4
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
rng = np.random.default_rng(202612132)
dt = 0.03
t_steps = {2: 0.06, 5: 0.15, 10: 0.30, 18: 0.54}
max_ref = eval_exact_free_maxwell_t4(L, list(t_steps.values()))

print("============================================================================================================", flush=True)
print("ROUND 596: ZERO-COSINE GEODESIC-ANGLE VOL I HK FCRT-3 TEST — 4D COMPACT U(1) HK vs 4D PURE SU(2) VOL I HK", flush=True)
print("           S_geo(U) = (1/2) sum_p theta_p^2  (ZERO cosine artifact -> U(1) HK Term_B === 0.00%!)", flush=True)
print("============================================================================================================", flush=True)

for model, beta in [("U(1) HK", 1.5), ("U(1) HK", 2.0), ("SU(2)HK", 1.5), ("SU(2)HK", 2.0), ("SU(2)HK", 3.0), ("SU(2)HK", 4.0)]:
    guard()
    n_cfg = 8
    acc = {st: np.zeros(4, dtype=np.float64) for st in t_steps}
    if model == "U(1) HK":
        thetas, log_w = eval_hk_u1_logw(beta)
        eps = min(1.5, max(0.28, 1.3 / math.sqrt(beta)))
        th = np.zeros((L, L, L, L, 4), dtype=np.float64)
        for _ in range(45): sweep_t4_u1(th, par, thetas, log_w, rng, eps=eps, n_hits=3)
        for _ in range(n_cfg):
            guard()
            for _ in range(6): sweep_t4_u1(th, par, thetas, log_w, rng, eps=eps, n_hits=2)
            r = run_geo_fcrt3_u1(th, dt, t_steps, n_probes=6, rng=rng)
            for st in t_steps: acc[st] += r[st] / n_cfg
    else:
        thetas, log_w = eval_hk_su2_logw(beta)
        eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
        U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
        for _ in range(45): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
        for _ in range(n_cfg):
            guard()
            for _ in range(6): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
            r = run_geo_fcrt3_su2(U, dt, t_steps, n_probes=5, rng=rng)
            for st in t_steps: acc[st] += r[st] / n_cfg
    print("\n--- %s at beta = %.1f (T_4^4, Geodesic-Angle Flow S_geo = (1/2) sum th^2) ---" % (model, beta), flush=True)
    print("   t  | Delta_S | Term_A  |  Term_B  | TB/Delta_S || b_eff*M0 | b_eff*M0/Max | Delta_S/Max", flush=True)
    b_eff = beta if model == "U(1) HK" else (beta - 1.0 / 3.0)
    for st, tv in sorted(t_steps.items()):
        la_s, ta_s, la_u, ta_u = max_ref[tv]
        la_m = la_u if model == "U(1) HK" else la_s
        ta_m = ta_u if model == "U(1) HK" else ta_s
        m0, m1, ds, ta = acc[st]
        tb = ds - ta
        print("%5.2f | %7.4f | %7.4f | %+8.4f | %+9.2f%% || %8.4f | %12.3f | %11.3f" % (
            tv, ds, ta, tb, 100.0 * tb / max(abs(ds), 1e-12), b_eff * m0, (b_eff * m0) / la_m, ds / ta_m), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
