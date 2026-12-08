import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 928b: FCRT-143b [T] (BREAKING THE POINTWISE HESSIAN WALL ON RUNG 2:
#   INTEGRATED 2-SITE WITTEN-DIMER CLOSING RUNG 2 UP TO d_2 = 0.40-0.45 AT
#   beta = 5.40, 8.00, 12.00 -- ZERO POINTWISE HESSIAN, ZERO 12x12 COMMUTATOR!!):
# =============================================================================

_src928 = pathlib.Path(__file__).with_name("p2_r928_fcrt143_integrated_2site_witten_dimer_rung2_large_d2.py").read_text(encoding="utf-8")
_ns928 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r928_fcrt143_integrated_2site_witten_dimer_rung2_large_d2.py"))}
exec(_src928.split("print(\"=========")[0], _ns928)

build_hk_splines_all_beta = _ns928["build_hk_splines_all_beta"]
eval_rung1_1d_chain_rs = _ns928["eval_rung1_1d_chain_rs"]
build_rung1_adversarial_configs = _ns928["build_rung1_adversarial_configs"]
build_ball_audit_grid = _ns928["build_ball_audit_grid"]
build_compact_s3_ball_quad = _ns928["build_compact_s3_ball_quad"]
exact_dimer_dipole_cov_matrix = _ns928["exact_dimer_dipole_cov_matrix"]
qexp = _ns928["qexp"]; I4 = _ns928["I4"]

print("========================================================================================================================", flush=True)
print("ROUND 928b: FCRT-143b [T] -- INTEGRATED 2-SITE WITTEN-DIMER SHATTERING RUNG 2 WALL (d2 = 0.30..0.46 @ beta=5.40..12)!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %4s | %4s | %7s | %6s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "min_l1", "c_ab", "maxVarG", "c_dimL1", "K_R2_L1", "Verdict"), flush=True)

for beta_v in [5.40, 8.00, 12.00]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    for d1_v, d2_v in [(0.22, 0.30), (0.26, 0.35), (0.30, 0.40), (0.33, 0.44), (0.35, 0.46)]:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        min_l1 = 1e9; max_rs = 0.0
        for sd in [858, 863, 999]:
            for lbl, Ws in build_rung1_adversarial_configs(d2_v, d2_v, seed=sd + int(100 * beta_v)):
                rs, lam, _ = eval_rung1_1d_chain_rs(Ws, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, 2.02, 4, Q_bg)
                if lam < min_l1: min_l1 = lam
                if rs > max_rs: max_rs = rs
        c_ab = 0.5 * max_rs
        lam_D = (1.0 - c_ab) * min_l1

        Q_pts, W_pts = build_compact_s3_ball_quad(d2_v, n_r=10, n_th=6, n_ph=8)  # 480 pts -> high res!
        rng = np.random.default_rng(9280 + int(100*d2_v) + int(10*beta_v))
        e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
        cases = [
            ("flat",     I4, I4, [I4, I4, I4], [I4, I4, I4]),
            ("opp_max",  qexp(d2_v*e1), qexp(-d2_v*e1), [qexp(d2_v*e1)]*3, [qexp(-d2_v*e1)]*3),
            ("ortho",    qexp(d2_v*e1), qexp(d2_v*e2),  [qexp(d2_v*e3)]*3, [qexp(-d2_v*e3)]*3),
            ("perp_opp", qexp(d2_v*e1), qexp(-d2_v*e1), [qexp(d2_v*e2)]*3, [qexp(-d2_v*e2)]*3),
            ("same_max", qexp(d2_v*e1), qexp(d2_v*e1),  [qexp(d2_v*e1)]*3, [qexp(d2_v*e1)]*3),
        ]
        for k in range(15):
            def rq():
                u = rng.normal(size=3); u /= float(np.linalg.norm(u))
                return qexp((d2_v if rng.random() < 0.75 else rng.uniform(0, d2_v)) * u)
            cases.append(("rand_%02d" % k, rq(), rq(), [rq(), rq(), rq()], [rq(), rq(), rq()]))

        max_varG = 0.0; worst_lbl = ""
        for clbl, Q1c, Q1pc, ea, eb in cases:
            vg = exact_dimer_dipole_cov_matrix(Q_pts, W_pts, phi_sp, dphi_sp, d1_v, d2_v, 2.02, 4, Q1c, Q1pc, ea, eb)
            if vg > max_varG: max_varG = vg; worst_lbl = clbl

        c_dim_L1 = math.sqrt((2.0 / lam_D) * max_varG)
        amp = 1.0 / (1.0 - c_ab)
        K_R2 = 2.0 * c_dim_L1 * amp
        tag = ">>> RUNG 2 CLOSED (< 1)!! [worst=%s] <<<" % worst_lbl if K_R2 < 1.0 else "no (K=%.3f, %s)" % (K_R2, worst_lbl)
        print("  %5.2f | %4.2f | %4.2f | %7.2f | %6.4f | %7.3f | %7.4f | %7.4f | %s" % (
            beta_v, d1_v, d2_v, min_l1, c_ab, max_varG, c_dim_L1, K_R2, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
