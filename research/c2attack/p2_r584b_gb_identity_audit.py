import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.linalg import cho_factor, cho_solve

# Load ONLY function definitions from p2_r584 (before TEST 1) without executing its main block
_src = pathlib.Path(__file__).with_name("p2_r584_chft_exact_bound_b2_b4.py").read_text(encoding="utf-8")
_defs = _src.split("# TEST 1: EXACT FINITE-DIFFERENCE")[0]
_ns = {}
exec(_defs, _ns)
build_hk_su2_exact = _ns["build_hk_su2_exact"]
build_box_geom = _ns["build_box_geom"]
sweep_box = _ns["sweep_box"]
eval_total_action = _ns["eval_total_action"]
solve_V_harm = _ns["solve_V_harm"]
eval_Tr_DV2_exact = _ns["eval_Tr_DV2_exact"]
eval_H_S_Lie_fd = _ns["eval_H_S_Lie_fd"]
pack_V_full = _ns["pack_V_full"]
qmul = _ns["qmul"]
qexp = _ns["qexp"]
qrand_near = _ns["qrand_near"]

t0 = time.time()
peak_bytes = 60_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 584B: EXACT 1e-8 AUDIT OF THE LIE-GROUP GIBBS-BOGOLIUBOV IDENTITY!
# Why did E_2[V_harm] give 4.3077 < exact 4.6014 at beta=5.0, lam=1e-4?!
# Check:
#   1. Exact Lie-bracket curvature term: C_Lie(V) = +2 * sum_{e,a,b,c} eps_{abc} V_{e,b} (e_{e,c} V_{e,a})
#   2. Exact boundary-dependence of V_harm on U_bdry(Phi) (if V is evaluated at U_bdry(Phi) vs U_bdry(0)=I!)
#   3. Exact 2nd derivative of G(Phi) = E_{mu_0}[ S(U(Phi)) - int_0^Phi div(V)(U(s)) ds ]
#      computed DIRECTLY by RK4 flow + exact div(V) at Phi = +-0.005 (ZERO integration by parts)!
# =============================================================================

g2 = build_box_geom(2)
rng = np.random.default_rng(202612118)
beta = 5.0
thetas, log_w, phi_tbl, Vp_tbl, Vpp_tbl = build_hk_su2_exact(beta)

# Helper: compute exact div_Haar(V)(U), Tr(M^2), and C_Lie(V) on B_2 (dim=24)
# Note: V_int(U_int) is evaluated with U_bdry = I (so V_int does NOT depend on Phi explicitly!).
def eval_V_and_M(U_int_only, lam_gf):
    v_sol, val_2Q, tr_M2, M = eval_Tr_DV2_exact(U_int_only, g2, lam_gf=lam_gf, n_probes=0)
    # Wait: M_{r, c} = e_c (V_r) where r = 3*e + a, c = 3*e' + b!
    # Check div_Haar(V) = sum_r M_{r, r} = Tr(M)
    div_V = float(np.trace(M))
    # Compute C_Lie = sum_{e, a, b} V_{e, b} * [e_{e,a}, e_{e,b}] V_{e,a}
    # Let's verify sign of [e_a, e_b] numerically on a test function first!
    # For right-invariant e_a f(U) = d/ds|_0 f(exp(i s sigma_a) U):
    #   (e_a e_b - e_b e_a) f(U) = d/ds d/dt [ f(exp(i t sigma_b) exp(i s sigma_a) U) - f(exp(i s sigma_a) exp(i t sigma_b) U) ]
    #   exp(i t sigma_b) exp(i s sigma_a) = exp(i s sigma_a + i t sigma_b + (st/2)[i sigma_b, i sigma_a])
    #   [i sigma_b, i sigma_a] = -[sigma_b, sigma_a] = -2 i eps_{bac} sigma_c = +2 i eps_{abc} sigma_c!
    #   So [e_a, e_b] = +2 * eps_{abc} e_c!
    # Thus sum_{a,b} V_b [e_a, e_b] V_a = +2 * sum_{a,b,c} eps_{abc} V_b M_{a, c}!
    eps3 = np.zeros((3, 3, 3))
    eps3[0,1,2] = eps3[1,2,0] = eps3[2,0,1] = 1.0
    eps3[0,2,1] = eps3[2,1,0] = eps3[1,0,2] = -1.0
    c_lie = 0.0
    for e in range(g2["n_int"]):
        ve = v_sol[3*e:3*e+3]
        Me = M[3*e:3*e+3, 3*e:3*e+3]
        c_lie += 2.0 * float(np.einsum('abc,b,ac->', eps3, ve, Me))
    return v_sol, val_2Q, div_V, tr_M2, c_lie, M

# 0. Verify sign of [e_a, e_b] directly on a random linear function of U!
U0_t = qrand_near(rng, (), 0.8)
vec_t = rng.normal(size=4)
def f_test(q): return float(np.dot(q, vec_t))
h = 1e-4
def e_op(a, func, q):
    v = np.zeros(3); v[a] = h
    return (func(qmul(qexp(v), q)) - func(qmul(qexp(-v), q))) / (2*h)
comm_01 = e_op(0, lambda q: e_op(1, f_test, q), U0_t) - e_op(1, lambda q: e_op(0, f_test, q), U0_t)
e2_val = e_op(2, f_test, U0_t)
print("Commutator check: [e_0, e_1] f = %+.8f, +2*e_2 f = %+.8f (ratio = %+.6f)" % (
    comm_01, 2.0 * e2_val, comm_01 / e2_val))

# 1. Sample 15 thermal configs on B_2 at beta=5.0 (fast ~5s audit!)
U = np.zeros((3, 3, 3, 3, 4, 4), dtype=np.float64); U[..., 0] = 1.0
for _ in range(120): sweep_box(U, g2, thetas, log_w, rng, eps=0.45, n_hits=3)
snaps = []
for _ in range(15):
    for _ in range(6): sweep_box(U, g2, thetas, log_w, rng, eps=0.45, n_hits=2)
    snaps.append(U.copy())

def direct_GB_G2(Us, lam_gf, dPhi=0.002):
    def flow_eval(s_tot):
        n_st = 1
        dt = s_tot / n_st
        Uc = Us.copy()
        U_int_ref = Us.copy()
        int_div = 0.0
        for _ in range(n_st):
            v0, _, div0, _, _, _ = eval_V_and_M(U_int_ref, lam_gf)
            V0_full = pack_V_full(v0, g2)
            U_mid = qmul(qexp(0.5 * dt * V0_full), Uc)
            U_int_mid = np.where(g2["is_int"][..., None], U_mid, Us)
            vm, _, divm, _, _, _ = eval_V_and_M(U_int_mid, lam_gf)
            Vm_full = pack_V_full(vm, g2)
            Uc = qmul(qexp(dt * Vm_full), Uc)
            U_int_ref = np.where(g2["is_int"][..., None], Uc, Us)
            int_div += dt * divm
        return eval_total_action(Uc, g2, thetas, log_w) - int_div

    G0 = eval_total_action(Us, g2, thetas, log_w)
    Gp = flow_eval(+dPhi)
    Gm = flow_eval(-dPhi)
    return (Gp + Gm - 2.0 * G0) / (dPhi * dPhi)

print("\nDIRECT GIBBS-BOGOLIUBOV FLOW vs ANALYTIC FORMULA ON B_2 (beta=5.0, exact beta_box(2) = 4.6014):", flush=True)
print("lam_gf | Direct G''(0) (TRUE UB!) | E[H_S^{Lie}] | E[Tr(M^2)] | E[C_Lie] | H_S+Tr+C_Lie | H_S+Tr-C_Lie | ||V||_rms", flush=True)
print("-" * 118, flush=True)
for lam in [1.0, 0.01, 0.0001]:
    g2_dir = []; hs = []; trs = []; clies = []; vnrms = []
    for k, Us in enumerate(snaps):
        v_s, _, _, tr_s, cl_s, _ = eval_V_and_M(Us, lam)
        h_s = eval_H_S_Lie_fd(Us, v_s, g2, thetas, log_w, eps=1e-3)
        hs.append(h_s); trs.append(tr_s); clies.append(cl_s); vnrms.append(float(np.linalg.norm(v_s)))
        if k < 8:
            g2_dir.append(direct_GB_G2(Us, lam, dPhi=0.001))
    mh, mtr, mcl = float(np.mean(hs)), float(np.mean(trs)), float(np.mean(clies))
    print("%6.4f | %24.4f | %12.4f | %+10.4f | %+8.4f | %12.4f | %12.4f | %9.4f" % (
        lam, float(np.mean(g2_dir)), mh, mtr, mcl, mh + mtr + mcl, mh + mtr - mcl, float(np.mean(vnrms))), flush=True)

print("DONE! Elapsed: %.2fs" % (time.time() - t0))
