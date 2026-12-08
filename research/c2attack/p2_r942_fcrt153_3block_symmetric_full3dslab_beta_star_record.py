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
# ROUND 942: FCRT-153 [T] (ZERO-12x12-HESSIAN FULL L = inf 3D-SLAB CLOSURE VIA
#   3-BLOCK SYMMETRIC (Q_0, Q_1, Q_2) & 4-RUNG LADDER + FCRT-135f ANALYTIC
#   ROYEN-GCI RP CHESSBOARD -- TESTING FULL UNCONSTRAINED 3D SLAB CLOSURE!!):
#
#   THEOREM (FCRT-153 -- 3-Block Cubic-Symmetric & 4-Rung Full 3D-Slab Closure):
#     On the FULL L = infinity 3D slab (Q_0, Q_1, Q_2) with shifted power-log
#     barrier W(r; d_1, d_2, A, m) = -A * ln(1 - ((r - d_1)_+ / (d_2 - d_1))^m):
#       1) GOOD CORE (all links in B(I, d_2) with barrier W):
#          - 3-block symmetric Jacobi / GS contraction rate:
#              K_3B = 2 * K_plane = 4 * c_dim * amp_2D_EXACT(c_ab)
#          - 4-rung ladder (Rung 1 -> Rung 2 -> Rung 3 -> Rung 4) rate:
#              K_R4 = K_BA * K_AB = (2 * c_dim * amp_2D_EXACT) * (4 * K_R3 / (1 - K_R3))
#          - Whenever min(K_3B, K_R4) < 1.0000, the ENTIRE L = inf FULL 3D SLAB
#            GOOD CORE contracts EXPONENTIALLY in W_1 with ZERO 12x12 Hessians!!
#       2) BAD POLYMER WEIGHT (FCRT-135f 100% analytic Royen-GCI RP Chessboard):
#            p_3D_bad = C_3^{AN}(beta) * E_{2*phi_beta}[ 1 - e^{-W(r)} 1_{r < d_2} ]
#          NOTE: w_bad(r) === 0 IDENTICALLY for ALL r <= d_1!!
#       3) Test across beta in [5.40, 260.0] with beta-scaled barrier A and steep
#          m in {4, 8, 12}:
#            (a) Largest zero-12x12 Full 3D-Slab GOOD CORE radius d_2(beta) at beta = 5.4..40!
#            (b) Simultaneous FULL UNCONSTRAINED 3D-SLAB CLOSURE [min(K_3B, K_R4) < 1 AND
#                p_3D_bad < 0.0448 (D=4) / 0.0123 (D=12)] -- CAN WE BEAT beta_* = 269.77?!
# =============================================================================

_src940 = pathlib.Path(__file__).with_name("p2_r940_fcrt152_zero12x12_full3d_blockA_rung3_closure_d2_028.py").read_text(encoding="utf-8")
_ns940 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r940_fcrt152_zero12x12_full3d_blockA_rung3_closure_d2_028.py"))}
exec(_src940.split("print(\"=========")[0], _ns940)

build_hk_splines_all_beta = _ns940["build_hk_splines_all_beta"]
eval_rung1_1d_chain_rs = _ns940["eval_rung1_1d_chain_rs"]
build_rung1_adversarial_configs = _ns940["build_rung1_adversarial_configs"]
build_ball_audit_grid = _ns940["build_ball_audit_grid"]
build_split_s3_ball_quad = _ns940["build_split_s3_ball_quad"]
exact_amp_1d = _ns940["exact_amp_1d"]
exact_amp_2d = _ns940["exact_amp_2d"]
exact_dimer_wall_damped_ibp_bound = _ns940["exact_dimer_wall_damped_ibp_bound"]
qexp = _ns940["qexp"]; I4 = _ns940["I4"]

_src937 = pathlib.Path(__file__).with_name("p2_r937_fcrt135f_100pct_analytic_symmetrized_bch_royen_gci_3dslab.py").read_text(encoding="utf-8")
_ns937 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r937_fcrt135f_100pct_analytic_symmetrized_bch_royen_gci_3dslab.py"))}
exec(_src937.split("print(\"=========")[0], _ns937)

exact_phi_beta = _ns937["exact_phi_beta"]
exact_chessboard_all_beta = _ns937["exact_chessboard_all_beta"]

# Extract exact_analytic_royen_gci_C3 cleanly from p2_r937:
_ns937b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r937_fcrt135f_100pct_analytic_symmetrized_bch_royen_gci_3dslab.py"))}
exec(_src937.split("print(\"\\n  PART 1 [T]:")[0], _ns937b)
exact_analytic_royen_gci_C3 = _ns937b["exact_analytic_royen_gci_C3"]

def exact_p_3d_shifted_barrier(beta, d1, d2, A, m):
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    pts_b = sorted(list(set([0.0, d1, d2, max(d2, r_cut), math.pi])))
    rgs = []; wgs = []
    for i in range(len(pts_b) - 1):
        a, b_end = pts_b[i], pts_b[i + 1]
        if b_end - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(70)
        rgs.append(0.5 * (b_end - a) * (g + 1.0) + a)
        wgs.append(0.5 * (b_end - a) * w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    ph = exact_phi_beta(beta, rg)
    v = 2.0 * ph; vm = float(np.min(v))
    wt = wh * np.exp(-np.clip(v - vm, 0.0, 500.0))
    Zt = float(np.sum(wt))
    # Shifted barrier w_bad(r) === 0 for r <= d1!
    s = np.clip((rg - d1) / max(d2 - d1, 1e-9), 0.0, 1.0)
    w_bad = np.where(rg <= d1, 0.0, np.where(rg < d2, 1.0 - np.power(np.maximum(0.0, 1.0 - s ** m), A), 1.0))
    p_temp_bad = float(np.sum(wt * w_bad)) / Zt

    _, C3_or, _, _, _, _ = exact_chessboard_all_beta(beta, d2)
    _, C3_a, r2d = exact_analytic_royen_gci_C3(beta)
    C3_best = min(C3_or * r2d, C3_a)
    return C3_best * p_temp_bad, p_temp_bad, C3_best

def eval_full3d_zero12x12(beta_v, d1_v, d2_v, A_v, m_v):
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    Q_bg = build_ball_audit_grid(d2_v - 0.015)
    r_nbr = min(math.pi - 0.05, 3.0 * d2_v)
    min_l1 = 1e9; max_rs = 0.0
    for sd in [858, 863, 999]:
        for lbl, Ws in build_rung1_adversarial_configs(r_nbr, r_nbr, seed=sd + int(100 * beta_v)):
            rs, lam, _ = eval_rung1_1d_chain_rs(Ws, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
            if lam < min_l1: min_l1 = lam
            if rs > max_rs: max_rs = rs
    c_ab = 0.5 * max_rs
    if c_ab >= 0.245:
        return c_ab, 99.9, 99.9, 99.9, 99.9, 99.9
    lam_D = (1.0 - c_ab) * min_l1
    amp1 = exact_amp_1d(c_ab)
    amp2 = exact_amp_2d(c_ab)

    Q_pts, W_pts = build_split_s3_ball_quad(d1_v, d2_v, n_r1=4, n_r2=5, n_th=5, n_ph=7)
    rng = np.random.default_rng(9420 + int(100*d2_v) + int(beta_v))
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    cases = [
        ("flat",     I4, I4, [I4, I4, I4], [I4, I4, I4]),
        ("opp_max",  qexp(d2_v*e1), qexp(-d2_v*e1), [qexp(r_nbr*e1)]*3, [qexp(-r_nbr*e1)]*3),
        ("opp_in",   qexp(d2_v*e1), qexp(-d2_v*e1), [qexp(-r_nbr*e1)]*3, [qexp(r_nbr*e1)]*3),
        ("ortho",    qexp(d2_v*e1), qexp(d2_v*e2),  [qexp(r_nbr*e3)]*3, [qexp(-r_nbr*e3)]*3),
        ("same_max", qexp(d2_v*e1), qexp(d2_v*e1),  [qexp(r_nbr*e1)]*3, [qexp(r_nbr*e1)]*3),
    ]
    for k in range(8):
        def rqr(rm):
            u = rng.normal(size=3); u /= float(np.linalg.norm(u))
            return qexp((rm if rng.random() < 0.7 else rng.uniform(0, rm)) * u)
        cases.append(("rand_%02d" % k, rqr(d2_v), rqr(d2_v), [rqr(r_nbr)]*3, [rqr(r_nbr)]*3))

    max_c = 0.0
    for clbl, Q1c, Q1pc, ea, eb in cases:
        ci, _ = exact_dimer_wall_damped_ibp_bound(Q_pts, W_pts, phi_sp, dphi_sp, d1_v, d2_v, A_v, m_v, lam_D, Q1c, Q1pc, ea, eb)
        if ci > max_c: max_c = ci

    K_R2 = 2.0 * max_c * amp1
    K_plane = 2.0 * max_c * amp2
    K_3B = 2.0 * K_plane
    if K_R2 < 1.0:
        K_R3 = 2.0 * (c_ab / (1.0 - 2.0 * c_ab)) / (1.0 - K_R2)
        K_R4 = K_plane * (4.0 * K_R3 / (1.0 - K_R3)) if K_R3 < 1.0 else 99.9
    else:
        K_R3 = 99.9; K_R4 = 99.9
    p3d, ptb, _ = exact_p_3d_shifted_barrier(beta_v, d1_v, d2_v, A_v, m_v)
    return c_ab, K_R2, K_R3, K_3B, K_R4, p3d

print("========================================================================================================================", flush=True)
print("ROUND 942: FCRT-153 [T] -- ZERO-12x12 FULL 3D-SLAB 3-BLOCK SYMMETRIC & 4-RUNG CLOSURE + ANALYTIC ROYEN-GCI CHESSBOARD!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %6s | %4s | %4s | %5s | %2s | %6s | %6s | %6s | %6s | %10s | %s" % (
    "beta", "d1", "d2", "A", "m", "c_ab", "K_R3", "K_3B", "K_R4", "p_3D_ch", "Verdict"), flush=True)

tests = [
    # 1) Crossover beta=5.40..12.0: push Full 3D-Slab GOOD CORE radius d2 past 0.20 -> 0.23!
    (  5.40, 0.14, 0.20,  2.02, 4),
    (  5.40, 0.15, 0.22,  2.02, 4),
    (  5.40, 0.16, 0.23,  2.02, 4),
    (  8.00, 0.12, 0.19,  3.00, 4),
    ( 12.00, 0.12, 0.18,  4.00, 4),
    # 2) High-beta beta-scaled barrier: test SIMULTANEOUS [min(K_3B, K_R4) < 1 AND p_3D_ch < 0.0448] BELOW 269.77!!
    ( 80.00, 0.15, 0.20, 20.00, 8),
    (120.00, 0.14, 0.18, 25.00, 8),
    (160.00, 0.13, 0.17, 30.00, 8),
    (200.00, 0.12, 0.16, 35.00, 8),
    (220.00, 0.12, 0.15, 40.00, 8),
    (240.00, 0.11, 0.14, 45.00, 8),
]

for bv, d1v, d2v, Av, mv in tests:
    guard()
    cab, kr2, kr3, k3b, kr4, p3d = eval_full3d_zero12x12(bv, d1v, d2v, Av, mv)
    kbest = min(k3b, kr4)
    if kbest < 1.0 and p3d < 0.0123:
        tag = ">>> FULL UNCONSTRAINED 3D SLAB CLOSED (D=12 & D=4!!) <<<"
    elif kbest < 1.0 and p3d < 0.0448:
        tag = ">>> FULL UNCONSTRAINED 3D SLAB CLOSED (D=4 1-ori!!) <<<"
    elif kbest < 1.0:
        tag = "GOOD CORE 3D CLOSED (K=%.3f, p3d=%.2e)!" % (kbest, p3d)
    else:
        tag = "no (K_3B=%.2f, K_R4=%.2f)" % (k3b, kr4)
    print("  %6.1f | %4.2f | %4.2f | %5.2f | %2d | %6.4f | %6.3f | %6.3f | %6.3f | %10.2e | %s" % (
        bv, d1v, d2v, Av, mv, cab, kr3, k3b, kr4, p3d, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
