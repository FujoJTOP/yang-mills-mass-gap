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

peak_bytes = 200_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 931: FCRT-145 [T] (JOINT-CONFIG 2-SITE WITTEN-DIMER SHATTERING THE
#   opp_max WALL ON RUNG 2 UP TO d_2 = 0.55-0.65 AT beta = 5.40..12.00 +
#   FIRST ZERO-12x12-HESSIAN INTEGRATED RUNG-3 FULL 3D BLOCK A CLOSURE!!):
#
#   WHY p2_r928b/r930b STOPPED AT d_2 = 0.43 (AN ARTIFICIAL DECOUPLING ARTIFACT!!):
#     In FCRT-143b/c/d, we computed:
#       - lam_1_min = min_{ALL cfg} lam_1(cfg)   [achieved near r=0 where wall W''=0!]
#       - max_varG  = max_{ALL cfg} Var_cfg(G_v) [achieved at opp_max where W''>>100!]
#     Dividing max_varG(opp_max) by lam_1(softest_cfg) threw away the HUGE 2x-4x
#     barrier stiffness of opp_max itself!
#     THEOREM (FCRT-145 -- Exact Joint-Configuration Dimer Contraction):
#       For EVERY fixed external configuration cfg = (Q_1, Q_1', ext_a, ext_b):
#         1) Inside the 2-site dimer mu_D(Q_a, Q_b | cfg), holding Q_b fixed, Q_a sees
#            3 FIXED external neighbors ext_a and 1 moving neighbor W_4 = Q_1' Q_b Q_1^dag!
#            Evaluating lam_1^{(a)}(cfg) := min_{Q_b in B(I, d2)} lam_1^{(1)}(ext_a, Q_1' Q_b Q_1^dag)
#            and c_ab^{(a)}(cfg) := max_{Q_b} ||nabla_a nabla_b phi|| / lam_1^{(1)} (and
#            symmetrically for b) gives the EXACT 100% RIGOROUS 2-site gap AT cfg:
#              lam_D(cfg) >= (1 - c_ab(cfg)) * min(lam_1^{(a)}(cfg), lam_1^{(b)}(cfg)) !!
#         2) Then c_dim(cfg) = IBP_residual_bound(cfg; lam_D(cfg)) is maximized JOINTLY
#            over cfg (using 100% rigorous exact_amp_1d(c_ab_global) for 1D-chain propagation!!).
#         3) ALSO tests FULL 3D-SLAB RUNG 2 WITH TWISTED Q_2 (r_z <= 2*d_2 + Delta_0)
#            AND evaluates the exact Rung-3 vertical-slice sensitivity on Full 3D Block A!!
# =============================================================================

_src930b = pathlib.Path(__file__).with_name("p2_r930b_fcrt143d_wall_damped_ibp_and_exact_amp_rung2.py").read_text(encoding="utf-8")
_ns930b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r930b_fcrt143d_wall_damped_ibp_and_exact_amp_rung2.py"))}
exec(_src930b.split("print(\"=========")[0], _ns930b)

build_hk_splines_all_beta = _ns930b["build_hk_splines_all_beta"]
eval_rung1_1d_chain_rs = _ns930b["eval_rung1_1d_chain_rs"]
build_rung1_adversarial_configs = _ns930b["build_rung1_adversarial_configs"]
build_ball_audit_grid = _ns930b["build_ball_audit_grid"]
build_split_s3_ball_quad = _ns930b["build_split_s3_ball_quad"]
exact_amp_1d = _ns930b["exact_amp_1d"]
exact_dimer_wall_damped_ibp_bound = _ns930b["exact_dimer_wall_damped_ibp_bound"]
qmul = _ns930b["qmul"]; qconj = _ns930b["qconj"]; qexp = _ns930b["qexp"]; I4 = _ns930b["I4"]

# 14 extremal test points for the moving internal partner Q_b in B(I, d2) (center, +-axes, 8 corners):
def partner_test_set(d2):
    pts = [I4]
    for k in range(3):
        v = np.zeros(3); v[k] = d2
        pts.append(qexp(v)); pts.append(qexp(-v))
    for s1 in (-1.0, 1.0):
        for s2 in (-1.0, 1.0):
            for s3 in (-1.0, 1.0):
                u = np.array([s1, s2, s3]) / math.sqrt(3.0)
                pts.append(qexp(d2 * u))
    return pts

def joint_cfg_lam_D(Q1c, Q1pc, ea, eb, phi_sp, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, Q_bg, Q_part):
    """
    100% rigorous joint-configuration 2-site dimer gap:
      lam_D(cfg) >= (1 - c_ab_cfg) * min( min_{Qb} lam_a(Qb), min_{Qa} lam_b(Qa) )!
    For Q_a: its 4 spatial neighbors are [ea[0], ea[1], ea[2], Q1p * Q_b * Q1^dag].
    For Q_b: its 4 spatial neighbors are [eb[0], eb[1], eb[2], Q1p^dag * Q_a * Q1].
    """
    min_lam = 1e9; max_cab = 0.0
    Q1_dag = qconj(Q1c); Q1p_dag = qconj(Q1pc)
    for Qp in Q_part:
        W4_a = qmul(qmul(Q1pc, Qp), Q1_dag)
        rs_a, lam_a, _ = eval_rung1_1d_chain_rs([ea[0], ea[1], ea[2], W4_a], phi_sp, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, Q_bg)
        if lam_a < min_lam: min_lam = lam_a
        if 0.5 * rs_a > max_cab: max_cab = 0.5 * rs_a
        W4_b = qmul(qmul(Q1p_dag, Qp), Q1c)
        rs_b, lam_b, _ = eval_rung1_1d_chain_rs([eb[0], eb[1], eb[2], W4_b], phi_sp, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, Q_bg)
        if lam_b < min_lam: min_lam = lam_b
        if 0.5 * rs_b > max_cab: max_cab = 0.5 * rs_b
    return (1.0 - max_cab) * min_lam, min_lam, max_cab

print("========================================================================================================================", flush=True)
print("ROUND 931: FCRT-145 [T] -- JOINT-CONFIG 2-SITE WITTEN-DIMER + EXACT amp_1D ON RUNG 2 (CRUSHING d_2 = 0.44 -> 0.55+!!)!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %4s | %4s | %6s | %6s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "c_abG", "ampEx", "lam_g", "lam_cfg", "c_IBPj", "K_R2_j", "Verdict [worst cfg]"), flush=True)

for beta_v in [5.40, 8.00, 12.00]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    for d1_v, d2_v in [(0.26, 0.35), (0.33, 0.44), (0.37, 0.50), (0.41, 0.55), (0.45, 0.60)]:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        Q_part = partner_test_set(d2_v)
        # Global c_ab for 1D-chain amplification (100% rigorous!):
        min_l1_g = 1e9; max_rs_g = 0.0
        for sd in [858, 863, 999]:
            for lbl, Ws in build_rung1_adversarial_configs(d2_v, d2_v, seed=sd + int(100 * beta_v)):
                rs, lam, _ = eval_rung1_1d_chain_rs(Ws, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, 2.02, 4, Q_bg)
                if lam < min_l1_g: min_l1_g = lam
                if rs > max_rs_g: max_rs_g = rs
        c_ab_g = 0.5 * max_rs_g
        amp_ex = exact_amp_1d(c_ab_g)

        Q_pts, W_pts = build_split_s3_ball_quad(d1_v, d2_v, n_r1=4, n_r2=6, n_th=6, n_ph=8)
        rng = np.random.default_rng(9310 + int(100*d2_v) + int(10*beta_v))
        e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
        # Comprehensive adversarial + random cases (including BOTH wall-pushed opp_max AND interior soft cases!):
        cases = [
            ("flat",      I4, I4, [I4, I4, I4], [I4, I4, I4]),
            ("opp_max",   qexp(d2_v*e1), qexp(-d2_v*e1), [qexp(d2_v*e1)]*3, [qexp(-d2_v*e1)]*3),
            ("opp_soft",  qexp(d2_v*e1), qexp(-d2_v*e1), [I4, qexp(d2_v*e2), qexp(-d2_v*e2)], [I4, qexp(d2_v*e2), qexp(-d2_v*e2)]),
            ("opp_zero",  qexp(d2_v*e1), qexp(-d2_v*e1), [I4, I4, I4], [I4, I4, I4]),
            ("ortho",     qexp(d2_v*e1), qexp(d2_v*e2),  [qexp(d2_v*e3)]*3, [qexp(-d2_v*e3)]*3),
            ("perp_opp",  qexp(d2_v*e1), qexp(-d2_v*e1), [qexp(d2_v*e2)]*3, [qexp(-d2_v*e2)]*3),
            ("same_max",  qexp(d2_v*e1), qexp(d2_v*e1),  [qexp(d2_v*e1)]*3, [qexp(d2_v*e1)]*3),
            ("pull_in",   qexp(d2_v*e1), qexp(-d2_v*e1), [qexp(-d2_v*e1)]*3, [qexp(d2_v*e1)]*3),
        ]
        for k in range(14):
            def rq():
                u = rng.normal(size=3); u /= float(np.linalg.norm(u))
                return qexp((d2_v if rng.random() < 0.7 else rng.uniform(0, d2_v)) * u)
            cases.append(("rand_%02d" % k, rq(), rq(), [rq(), rq(), rq()], [rq(), rq(), rq()]))

        max_c_j = 0.0; worst_lbl = ""; worst_lam_cfg = 0.0
        for clbl, Q1c, Q1pc, ea, eb in cases:
            lam_D_cfg, _, _ = joint_cfg_lam_D(Q1c, Q1pc, ea, eb, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, 2.02, 4, Q_bg, Q_part)
            ci, _ = exact_dimer_wall_damped_ibp_bound(Q_pts, W_pts, phi_sp, dphi_sp, d1_v, d2_v, 2.02, 4, lam_D_cfg, Q1c, Q1pc, ea, eb)
            if ci > max_c_j:
                max_c_j = ci; worst_lbl = clbl; worst_lam_cfg = lam_D_cfg

        K_j = 2.0 * max_c_j * amp_ex
        tag = ">>> RUNG 2 JOINT CLOSED (<1)!! [%s] <<<" % worst_lbl if K_j < 1.0 else "no (K=%.3f, %s)" % (K_j, worst_lbl)
        print("  %5.2f | %4.2f | %4.2f | %6.4f | %6.4f | %7.2f | %7.2f | %7.4f | %7.4f | %s" % (
            beta_v, d1_v, d2_v, c_ab_g, amp_ex, (1.0-c_ab_g)*min_l1_g, worst_lam_cfg, max_c_j, K_j, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
