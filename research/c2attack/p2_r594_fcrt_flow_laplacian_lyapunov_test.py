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

qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qrand_near = _ns["qrand_near"]
staples_su2 = _ns["staples_su2"]
eval_SW_and_grad_su2 = _ns["eval_SW_and_grad_su2"]
rk3_flow_step_su2 = _ns["rk3_flow_step_su2"]
eval_SW_grad_M2_u1 = _ns["eval_SW_grad_M2_u1"]
rk3_flow_step_u1 = _ns["rk3_flow_step_u1"]
roll4 = _ns["roll4"]

# =============================================================================
# ROUND 594: BRAND-NEW EXACT THEOREMS FCRT-3 & FCRT-4 (FLOW-LAPLACIAN & LYAPUNOV SPECTRUM!)
#
# Exact Pure-YM-Only Identity (FCRT-3 [T] — FAILS on N=4 SYM Litmus 4!!):
#   For mu_beta(dU) proportional to exp(-beta * S_W(U)) dU (4D SU(2) Wilson action S_W = sum_p (1 - P_p[0]))
#   and gradient flow Phi_t solving dU/dt = -grad S_W(U) U:
#     beta * M_1(t) === (1/N_p) * E_{mu_beta}[ Delta_{U_0}( S_W(Phi_t(U_0)) ) ]
#                   === Term_A(t) + Term_B(t)
#   where:
#     Term_A(t) = (1/N_p) E[ Tr( J_t^T Hess S_W(U(t)) J_t ) ] = -(1/(2 N_p)) d/dt E[ Tr_perp(J_t^T J_t) ]
#     Term_B(t) = (1/N_p) E[ <grad S_W(U(t)), Delta_{U_0} Phi_t(U_0)> ]
#
# Integrated Flow-Jacobian Energy Theorem (FCRT-4 [T]):
#   beta * M_0(t) === L_A(t) + L_B(t)
#   where:
#     L_A(t) := (1/(2 N_p)) E[ Tr_perp( J_t(U_0)^T J_t(U_0) ) ]  (EXACT linearized Lyapunov spectrum!)
#     L_B(t) := int_t^inf Term_B(s) ds                           (EXACT nonlinear flow-curvature integral!)
#
#   On 4D Free Maxwell (Litmus 1): L_A(t) === beta * M_0^{Max}(t), L_B(t) === 0.000000!
#   On 4D Pure SU(2) YM:
#     QUESTION 1: Verify FCRT-3 (beta * M_1(t) == Term_A(t) + Term_B(t)) numerically!
#     QUESTION 2: Does L_A(t) / L_A^{Max}(t) EXCEED 1.0 (Lyapunov anti-screening!) AND what is the sign
#                 and magnitude of L_B(t) = beta * M_0(t) - L_A(t) across beta in {1.5, 2.0, 2.5, 3.0, 4.0}?!
# =============================================================================

def sweep_t4_wilson_su2(U, par, beta, rng, eps, n_hits=3):
    # Exact 4D SU(2) Wilson action S_W = sum_p (1 - P_p[0]), weight exp(+beta * sum P_p[0])!
    for mu in range(4):
        for p in (0, 1):
            m = (par == p)
            st = staples_su2(U, mu)
            S_bar = qconj(np.stack([s[m] for s in st], axis=1))
            Uc = U[m, mu].copy()
            lw_c = beta * np.einsum('ni,nki->nk', Uc, S_bar).sum(axis=1)
            for _ in range(n_hits):
                Up = qmul(qrand_near(rng, (Uc.shape[0],), eps), Uc)
                Up /= np.linalg.norm(Up, axis=-1, keepdims=True)
                lw_p = beta * np.einsum('ni,nki->nk', Up, S_bar).sum(axis=1)
                dlog = lw_p - lw_c
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(Uc.shape[0]), 1e-300)) < dlog)
                Uc = np.where(acc[:, None], Up, Uc); lw_c = np.where(acc, lw_p, lw_c)
            U[m, mu] = Uc

def sweep_t4_wilson_u1(th, par, beta, rng, eps, n_hits=3):
    for mu in range(4):
        for p in (0, 1):
            m = (par == p)
            st = []
            for nu in range(4):
                if nu == mu: continue
                st.append(roll4(th[..., nu], mu, -1) - roll4(th[..., mu], nu, -1) - th[..., nu])
                tn_m = roll4(th[..., nu], nu, +1)
                st.append(-roll4(tn_m, mu, -1) - roll4(th[..., mu], nu, +1) + tn_m)
            Sa = np.stack([s[m] for s in st], axis=1)
            tc = th[m, mu].copy()
            lw_c = beta * np.cos(tc[:, None] + Sa).sum(axis=1)
            for _ in range(n_hits):
                tp = tc + rng.uniform(-eps, eps, size=tc.shape[0])
                lw_p = beta * np.cos(tp[:, None] + Sa).sum(axis=1)
                dlog = lw_p - lw_c
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(tc.shape[0]), 1e-300)) < dlog)
                tc = np.where(acc, tp, tc); lw_c = np.where(acc, lw_p, lw_c)
            th[m, mu] = (tc + math.pi) % (2*math.pi) - math.pi

def qlog_vec(q):
    # Inverse of qexp(v) = (cos|v|, sin|v| v/|v|): returns v in R^3 for q near I
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    qv = q[..., 1:]
    nrm = np.linalg.norm(qv, axis=-1, keepdims=True)
    th = np.arctan2(nrm, q0[..., None])
    return np.where(nrm > 1e-12, qv * (th / np.maximum(nrm, 1e-12)), qv)

def eval_exact_free_maxwell_t4(L, t_list):
    # Exact analytical Free Maxwell (3 color copies of SU(2), or 1 for U(1)) on periodic T_L^4!
    # Eigenvalues of lattice d^* d on 1-forms: 3 transverse modes per nonzero k with lambda(k) = sum_mu 4 sin^2(pi k_mu / L)
    # Wait: for Wilson flow S_W = sum_p (1 - cos(dA)) ~ (1/2) sum_p (dA)^2:
    #   For SU(2) with qexp(v) = (cos|v|, sin|v| v/|v|), 1 - P[0] = 1 - cos|dA| ~ (1/2) |dA|^2!
    #   So each of the 3 colors has EXACTLY the same eigenvalue lambda(k) = sum_mu 4 sin^2(pi k_mu / L)!
    #   At k = 0: there are 4 constant link modes (1 per direction, 3 colors = 12 modes) with lambda = 0!
    #   Wait: on periodic T_L^4, how many zero modes does Hess S_W have at U = I?
    #     - Gauge modes: 3 * (L^4 - 1)
    #     - Flat Polyakov holonomy modes (k=0): 3 * 4 = 12 (for SU(2)), 4 (for U(1))!
    #     - Total zero modes at U = I: 3 * (L^4 + 3) for SU(2), (L^4 + 3) for U(1)!
    #     - Nonzero transverse modes: 3 * (3 * (L^4 - 1)) for SU(2)!
    n_plaq = 6 * (L ** 4)
    ks = np.arange(L)
    k0, k1, k2, k3 = np.meshgrid(ks, ks, ks, ks, indexing='ij')
    lam = 4.0 * (np.sin(math.pi * k0 / L)**2 + np.sin(math.pi * k1 / L)**2
                 + np.sin(math.pi * k2 / L)**2 + np.sin(math.pi * k3 / L)**2)
    lam_nz = lam[lam > 1e-12]
    res = {}
    for t in t_list:
        # 3 transverse polarizations x 3 SU(2) colors = 9 modes per nonzero k!
        # L_A^{Max}(t) = (1 / (2 * n_plaq)) * 9 * sum_{k!=0} exp(-2 * t * lam(k)) = beta * M_0^{Max}(t)
        la_su2 = (9.0 / (2.0 * n_plaq)) * float(np.sum(np.exp(-2.0 * t * lam_nz)))
        # Term_A^{Max}(t) = (1 / n_plaq) * 9 * sum_{k!=0} lam(k) * exp(-2 * t * lam(k)) = beta * M_1^{Max}(t)
        ta_su2 = (9.0 / n_plaq) * float(np.sum(lam_nz * np.exp(-2.0 * t * lam_nz)))
        res[t] = (la_su2, ta_su2, la_su2 / 3.0, ta_su2 / 3.0)
    return res

# Exact measurement of (M0, M1, Delta_S, Term_A, Term_B, Tr_perp(J^T J)/(2 N_p)) via Hutchinson tangent probes!
def eval_fcrt_lyapunov_su2(U0, dt, t_steps, n_probes, rng, eps_fd=2e-3):
    L = U0.shape[0]; n_plaq = 6 * (L ** 4)
    # Note: on generic non-Abelian U0 on T_L^4, there are ONLY 3 * L^4 gauge zero modes
    # (NO flat k=0 zero modes once U0 is non-Abelian — wait: check if global conjugation is also a gauge mode!
    #  Global conjugation g(x)=g_0 fixes 3 modes, so dim(gauge orbit) = 3 * L^4 - 0?
    #  No: a generic non-Abelian config has trivial stabilizer {+-I}, so dim(gauge orbit) = 3 * L^4 EXACTLY!)
    n_gauge_zero = 3 * (L ** 4)
    # Flow base trajectory U(t)
    U_traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_flow_step_su2(Uc, dt)
        if st in t_steps:
            m0, m1, _ = eval_SW_and_grad_su2(Uc)
            U_traj[st] = (Uc.copy(), m0, m1)

    # Probe with n_probes Rademacher tangent vectors z in {-1, +1}^{L,L,L,L,4,3}
    # For each probe z, flow U0^+ = exp(+eps z) U0 and U0^- = exp(-eps z) U0!
    # At each measurement step st:
    #   Delta_S_est = (S(U^+) + S(U^-) - 2 S(U)) / (eps^2 * n_plaq)
    #   v_t = (qlog(U^+ U^dag) - qlog(U^- U^dag)) / (2 * eps)   [= J_t z!]
    #   Tr(J_t^T J_t)_est = sum(v_t^2)
    #   Term_A_est = [ S(exp(+h v_t) U) + S(exp(-h v_t) U) - 2 S(U) ] / (h^2 * n_plaq)
    out = {st: np.zeros(5, dtype=np.float64) for st in t_steps}  # [M0, M1, Delta_S, Term_A, L_A]
    for st in t_steps:
        out[st][0] = U_traj[st][1]
        out[st][1] = U_traj[st][2]

    for _ in range(n_probes):
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        Up = qmul(qexp(+eps_fd * z), U0)
        Um = qmul(qexp(-eps_fd * z), U0)
        for st in range(1, max_st + 1):
            Up = rk3_flow_step_su2(Up, dt)
            Um = rk3_flow_step_su2(Um, dt)
            if st in t_steps:
                U_base, m0_b, _ = U_traj[st]
                m0_p, _, _ = eval_SW_and_grad_su2(Up)
                m0_m, _, _ = eval_SW_and_grad_su2(Um)
                delta_s = (m0_p + m0_m - 2.0 * m0_b) / (eps_fd * eps_fd)
                # Right-invariant tangent vector v_t = J_t z
                vp = qlog_vec(qmul(Up, qconj(U_base)))
                vm = qlog_vec(qmul(Um, qconj(U_base)))
                vt = (vp - vm) / (2.0 * eps_fd)
                tr_jtj = float(np.sum(vt * vt))
                # Subtract exact gauge zero modes (3 * L^4) -> L_A = (Tr_perp(J^T J)) / (2 * n_plaq)
                la_est = (tr_jtj - n_gauge_zero) / (2.0 * n_plaq)
                # Term_A = <vt, Hess S_W(U_base) vt> / n_plaq
                h = 1e-3 / max(1.0, math.sqrt(tr_jtj / (3 * L**4)))
                m0_hp, _, _ = eval_SW_and_grad_su2(qmul(qexp(+h * vt), U_base))
                m0_hm, _, _ = eval_SW_and_grad_su2(qmul(qexp(-h * vt), U_base))
                term_a = (m0_hp + m0_hm - 2.0 * m0_b) / (h * h)
                out[st][2] += delta_s / n_probes
                out[st][3] += term_a / n_probes
                out[st][4] += la_est / n_probes
    return out

# --- SELF-CHECK ON EXACT FLAT U = I (FREE MAXWELL!) ---
L = 4
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
rng = np.random.default_rng(202612130)
dt = 0.03
t_steps = {2: 0.06, 5: 0.15, 10: 0.30, 18: 0.54}
max_ref = eval_exact_free_maxwell_t4(L, list(t_steps.values()))

# Check on U = I (note at flat U=I there are 3*(L^4 + 3) zero modes = 3*L^4 + 9 extra flat holonomy modes!)
U_flat = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U_flat[..., 0] = 1.0
res_fl = eval_fcrt_lyapunov_su2(U_flat, dt, t_steps, n_probes=16, rng=rng)
print("============================================================================================================", flush=True)
print("TEST 0: FLAT U=I FREE MAXWELL SELF-CHECK ON T_4^4 (note flat U=I has +9 extra k=0 modes => +9/(2*1536)=+0.00293)", flush=True)
print("============================================================================================================", flush=True)
for st, tv in sorted(t_steps.items()):
    la_m, ta_m, _, _ = max_ref[tv]
    _, _, ds, ta, la = res_fl[st]
    print("  t=%.2f: Term_A=%.5f (exact Max %.5f) | L_A - 9/(2Np)=%.5f (exact Max %.5f) | Term_B=%+.2e" % (
        tv, ta, ta_m, la - 9.0/(2*6*L**4), la_m, ds - ta), flush=True)

# --- TEST 1: REAL THERMAL 4D SU(2) WILSON ON T_4^4 ACROSS beta in {1.5, 2.0, 2.5, 3.0, 4.0}! ---
# Verify FCRT-3 (beta * M1 == Delta_S == Term_A + Term_B) AND measure FCRT-4 (beta * M0 == L_A + L_B)!
print("\n============================================================================================================", flush=True)
print("ROUND 594: EXACT FCRT-3 & FCRT-4 FLOW-LYAPUNOV SPECTRUM TEST ON 4D SU(2) WILSON (T_4^4)", flush=True)
print("           FCRT-3: beta*M1 === Term_A + Term_B   |   FCRT-4: beta*M0 === L_A(t) + L_B(t)", flush=True)
print("           FREE MAXWELL: L_A/L_A^{Max} === 1.000, Term_B === 0, L_B === 0!", flush=True)
print("============================================================================================================", flush=True)

for beta in [1.5, 2.0, 2.5, 3.0, 4.0]:
    guard()
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(50): sweep_t4_wilson_su2(U, par, beta, rng, eps=eps, n_hits=3)
    n_cfg = 12
    acc = {st: np.zeros(5, dtype=np.float64) for st in t_steps}
    for _ in range(n_cfg):
        guard()
        for _ in range(8): sweep_t4_wilson_su2(U, par, beta, rng, eps=eps, n_hits=2)
        r = eval_fcrt_lyapunov_su2(U, dt, t_steps, n_probes=6, rng=rng)
        for st in t_steps: acc[st] += r[st] / n_cfg
    print("\n--- 4D SU(2) Wilson at beta = %.1f (T_4^4, n_cfg=%d x 6 probes) ---" % (beta, n_cfg), flush=True)
    print("   t  | beta*M1 | Delta_S | Term_A  |  Term_B  || beta*M0 |  L_A(t) | L_A/Max |  L_B=bM0-LA | bM0/Max", flush=True)
    for st, tv in sorted(t_steps.items()):
        la_m, ta_m, _, _ = max_ref[tv]
        m0, m1, ds, ta, la = acc[st]
        tb = ds - ta
        bm0 = beta * m0; bm1 = beta * m1
        lb = bm0 - la
        print("%5.2f | %7.4f | %7.4f | %7.4f | %+8.4f || %7.4f | %7.4f | %7.3f | %+11.4f | %7.3f" % (
            tv, bm1, ds, ta, tb, bm0, la, la / la_m, lb, bm0 / la_m), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
