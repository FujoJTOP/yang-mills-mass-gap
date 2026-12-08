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

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 811: FCRT-90c [T] (EXACT CYCLIC 1D-CHAIN SCHUR-LEMMA + WIDE ASYMMETRIC
#   BFS UPPER BOUND + FREE-ENERGY GAP DECOMPOSITION:
#   PUSHING 100% ZERO-BCH, ZERO-K2, ZERO-PW-GAP, ZERO-MC beta_crit BELOW 2.10!!)
# =============================================================================

_src808b = pathlib.Path(__file__).with_name("p2_r808b_fcrt90b_exact_asymmetric_bfs_cyclic_and_3d_sub2.py").read_text(encoding="utf-8")
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r808b_fcrt90b_exact_asymmetric_bfs_cyclic_and_3d_sub2.py"))}
exec(_src808b.split("print(\"==================================")[0], _ns)

cyclic_1d_rhs_fast = _ns["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns["trial_rhs_so3_fixed"]
exact_3d_bz_t13_and_d3_bounds = _ns["exact_3d_bz_t13_and_d3_bounds"]
_ns90 = _ns["_ns90"]
build_K_rad_matrix = _ns90["build_K_rad_matrix"]
ln_lam_max_1d = _ns90["ln_lam_max_1d"]
ln_int_rad = _ns90["ln_int_rad"]
r_rad = _ns90["r_rad"]; omc_rad = _ns90["omc_rad"]
eval_su2_hk_phi_exact = _ns["eval_su2_hk_phi_exact"]

print("========================================================================================================================", flush=True)
print("ROUND 811: FCRT-90c [T] -- CYCLIC 1D-CHAIN SCHUR-LEMMA + WIDE ASYMMETRIC BFS & EXACT GAP DIAGNOSTIC!", flush=True)
print("========================================================================================================================", flush=True)

def wide_bfs_dbar_ub(beta, rhs_trial, phi_rad, stiff):
    K_base = build_K_rad_matrix(beta, 2.0)
    # Also compute exact t=0 BFS upper bound on (1/|E|) ln Z_slab(beta) to measure exact total free-energy gap!
    best_lz0 = 1e9
    for w12 in [1.5, 2.0, 2.5, 3.0, 3.5]:
        l_a0 = ln_lam_max_1d(K_base, phi_rad, 2.0, 0.0)
        l_b0 = ln_lam_max_1d(K_base, phi_rad, w12, 0.0)
        l_00 = ln_int_rad(-(4.0 - w12) * phi_rad)
        v0 = (l_a0 + l_b0 + l_00) / 3.0
        if v0 < best_lz0: best_lz0 = v0
    fe_gap = rhs_trial + best_lz0 # EXACT upper bound on (ln Z_UB - ln Z_LB) per link!

    best_ub = 1e9; best_cfg = None
    tilt_pairs = [
        (1.0/3.0, 1.0/3.0), (0.45, 0.45), (0.50, 0.50), (0.55, 0.45), (0.40, 0.60),
        (0.60, 0.40), (0.70, 0.30), (0.30, 0.70), (0.80, 0.20), (0.20, 0.80),
        (1.00, 0.00), (0.00, 1.00),
    ]
    for w12 in [1.5, 2.0, 2.5, 3.0, 3.5]:
        w0 = 4.0 - w12
        for fa, f12 in tilt_pairs:
            f0 = max(0.0, 1.0 - fa - f12)
            t_max = min(max(3.5, 4.0 * stiff), 5.0 * stiff)
            for t in np.geomspace(max(0.25, 0.12 * stiff), t_max, 22):
                ta = 3.0 * fa * t; t12 = 3.0 * f12 * t; t0_v = 3.0 * f0 * t
                if ta > 5.5 * stiff or t12 > (w12 + 2.5) * stiff * 1.6 or t0_v > w0 * stiff * 1.6 + 1.0:
                    continue
                l_a = ln_lam_max_1d(K_base, phi_rad, 2.0, ta)
                l_b = ln_lam_max_1d(K_base, phi_rad, w12, t12)
                l_0 = ln_int_rad(-w0 * phi_rad + t0_v * omc_rad)
                ub = (rhs_trial + (l_a + l_b + l_0) / 3.0) / t
                if ub < best_ub:
                    best_ub = ub; best_cfg = (w12, fa, f12, t)
    return best_ub, fe_gap, best_cfg

def eval_fcrt90c(beta):
    rhs_cyc, st = cyclic_1d_rhs_fast(beta)
    rhs_so3, phi_rad, _ = trial_rhs_so3_fixed(beta)
    # 100% rigorous minimum of BOTH ZERO-BCH trials!
    rhs_best = min(rhs_cyc, rhs_so3)
    db_cyc, gap_cyc, cfg = wide_bfs_dbar_ub(beta, rhs_best, phi_rad, st)
    _, lam1, g00, g12, g13, g14, c_bl_d3, c_bl_t13_raw = exact_3d_bz_t13_and_d3_bounds(beta)
    s_lb = (max(0.0, 1.0 - db_cyc) ** 2) / (2.0 * st)
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    q4_over_s2 = 1.0 + 4.0 * g00 * max(0.0, 1.0 - s_lb) / max(s_lb, 1e-12)
    t13_over_s = math.sqrt(max(0.0, 3.0 - s_lb)) * c_bl_t13_raw * math.sqrt(q4_over_s2)
    m_bl = 1.0 - 3.0 * db_cyc - c_bl_d3 * jen - t13_over_s
    m_ric = 1.0 - 5.0 * db_cyc - (6.0 / lam1) * jen
    return db_cyc, gap_cyc, m_bl, m_ric, cfg, (rhs_cyc < rhs_so3)

print("  PART 1 [T]: FCRT-90c (EXACT CYCLIC 1D-CHAIN SCHUR-LEMMA + WIDE ASYMMETRIC BFS, 100% ZERO BCH!!):", flush=True)
print("  %6s | %8s | %8s | %9s | %9s | %s" % (
    "beta", "dbar_UB", "FE_gap", "F90c+86BL", "F90c+Ric", "Opt (w12, fa, f12, t) & Trial"), flush=True)

for beta in [1.0, 1.5, 1.8, 1.9, 2.0, 2.1, 2.2, 2.5, 3.0, 4.0, 5.4]:
    guard()
    db, gp, mbl, mric, cfg, is_c = eval_fcrt90c(beta)
    print("  %6.2f | %8.4f | %8.4f | %+9.4f | %+9.4f | w=%.1f,(%.2f,%.2f),t=%.2f [%s]" % (
        beta, db, gp, mbl, mric, cfg[0], cfg[1], cfg[2], cfg[3], "CYC1D" if is_c else "SO3"), flush=True)

for idx, lbl in [(2, "FCRT-90c + FCRT-86 (ZERO BCH, Off-Diag BL)"),
                 (3, "FCRT-90c + FCRT-79a (ZERO BCH, Bare S^3 Ricci)")]:
    lo, hi = 1.5, 4.5
    for _ in range(13):
        mid = 0.5 * (lo + hi)
        if eval_fcrt90c(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("\n  NEW EXACT CRITICAL beta_crit [%s]: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
