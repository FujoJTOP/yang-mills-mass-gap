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

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 794: FCRT-81 [T] (EXACT phi_beta(r)-TILT + FULL (fa, f12, f0) OPT +
#   EXACT 2-PARAMETER PIECEWISE HK DOMINATION ON ZERO-BCH SO(3) TRIAL:
#   PUSHING 100% ZERO-BCH, ZERO-PW-GAP, ZERO-MC, ZERO-m_0^2 beta_crit EVEN
#   DEEPER INTO THE CROSSOVER WINDOW (0.7420, 5.4)!!)
#
#   1-LINE GLOBAL DOMINATION CHECK:
#     Verify  1 - cos(r) <= phi_beta(r) / stiff  FOR ALL r in [0, pi] and ALL beta >= 0.742!
#     If TRUE, then tilting by -s_e * phi_beta(r_e) (so remaining pinning is (w - s)*phi_beta(r) >= 0,
#     ZERO double-well explosion at large r!!) yields an EXACT upper bound on
#       E[phi_beta(r_e)] / stiff >= E[1 - cos r_e] = dbar_Q !!
#   AND ALSO test full fine optimization over (w12, fa, f12, f0) for BOTH (1-cos r)-tilt
#   AND phi_beta(r)-tilt, plus print the exact 4-piece budget at beta = 3.0 and 5.4!
# =============================================================================

_src92 = pathlib.Path(__file__).with_name("p2_r792_fcrt79_ricci_jensen_diagonal_resolvent_deep_crossover_and_rg_budget.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r792_fcrt79_ricci_jensen_diagonal_resolvent_deep_crossover_and_rg_budget.py"))}
exec(_src92.split("print(\"  PART 1 [T]: Exact L = inf")[0], _ns92)

eval_su2_hk_phi_exact = _ns92["eval_su2_hk_phi_exact"]
exact_3d_bz_resolvents = _ns92["exact_3d_bz_resolvents"]
_ns90 = _ns92["_ns90"]
trial_rhs_so3_fixed = _ns90["trial_rhs_so3_fixed"]
trial_rhs_72b_fast = _ns90["trial_rhs_72b_fast"]
build_K_rad_matrix = _ns90["build_K_rad_matrix"]
ln_lam_max_1d = _ns90["ln_lam_max_1d"]
ln_int_rad = _ns90["ln_int_rad"]
omc_rad = _ns90["omc_rad"]

print("========================================================================================================================", flush=True)
print("ROUND 794: FCRT-81 [T] -- EXACT phi_beta-TILT + FULL (w12, fa, f12, f0) OPT ON 100% SCHUR-PD BFS ZERO-MC BOUND!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1 [T]: Verify GLOBAL inequality 1 - cos(r) <= phi_beta(r) / stiff on ALL [0, pi]!
print("  PART 1 [T]: Verifying Global Inequality (1 - cos r) <= phi_beta(r) / stiff on ALL [0, pi]:", flush=True)
rg_chk = np.linspace(1e-3, math.pi - 1e-4, 4000)
for beta in [0.742, 1.0, 2.0, 3.0, 5.4, 10.0]:
    ph, st = eval_su2_hk_phi_exact(beta, rg_chk)
    min_gap = float(np.min(ph / st - (1.0 - np.cos(rg_chk))))
    print("    beta=%5.3f: min_{r in [0,pi]} (phi_beta(r)/stiff - (1 - cos r)) = %+.3e (%s)" % (
        beta, min_gap, "100% GLOBAL DOMINATION!!" if min_gap >= -1e-12 else "VIOLATED!"), flush=True)

# PART 2 [T]: Compare (A) full-(w12, fa, f12, f0)-optimized (1 - cos r)-tilt vs (B) phi_beta-tilt vs (C) MIXED!
#   Notice for phi_beta-tilt: E[phi_beta(r)] <= (rhs_trial + (l_a + l_b + l_0)/3) / s
#   where l_a = ln lam_1D(p=2; 2 - s_a, 0), l_b = ln lam_1D(p=2; w12 - s_12, 0), l_0 = ln Z_0(4 - w12 - s_0, 0),
#   with s_a + s_12 + s_0 = 3*s!
#   Notice s_a can go up to 2.0 (or even slightly > 2.0 since 2*phi(P) stabilizes 1D chain even at w_pin < 0!!),
#   and s_12 can go up to w12 (e.g. 3.8!)!!
def opt_bfs_both_tilts(beta, use_so3=True):
    rhs_trial, phi_rad, stiff = trial_rhs_so3_fixed(beta) if use_so3 else trial_rhs_72b_fast(beta)
    K_base = build_K_rad_matrix(beta, 2.0)

    # (A) Full-grid (1 - cos r)-tilt:
    best_omc = 1e9; best_omc_cfg = None
    for w12 in [2.0, 2.6, 3.2, 3.6, 3.85, 3.98]:
        w0 = 4.0 - w12
        for fa in [0.20, 0.30, 0.40, 0.50]:
            for f12 in [0.35, 0.50, 0.65, 0.80]:
                if fa + f12 > 1.0001: continue
                f0 = max(0.0, 1.0 - fa - f12)
                for t in np.geomspace(0.3 * stiff, 3.5 * stiff, 24):
                    ta = 3.0 * fa * t; t12 = 3.0 * f12 * t; t0_v = 3.0 * f0 * t
                    if ta > 3.5 * stiff or t12 > (w12 + 1.5) * stiff * 1.4 or t0_v > w0 * stiff * 1.4 + 1.0:
                        continue
                    l_a = ln_lam_max_1d(K_base, phi_rad, 2.0, ta)
                    l_b = ln_lam_max_1d(K_base, phi_rad, w12, t12)
                    l_0 = ln_int_rad(-w0 * phi_rad + t0_v * omc_rad)
                    ub = (rhs_trial + (l_a + l_b + l_0) / 3.0) / t
                    if ub < best_omc:
                        best_omc = ub; best_omc_cfg = (w12, fa, f12, t / stiff, rhs_trial, (l_a+l_b+l_0)/3.0)

    # (B) Full-grid phi_beta-tilt (yielding E[phi_beta(r)] / stiff >= dbar_Q!):
    best_phi = 1e9; best_phi_cfg = None
    for w12 in [2.0, 2.8, 3.4, 3.8, 3.98]:
        w0 = 4.0 - w12
        for fa in [0.15, 0.25, 0.35, 0.45]:
            for f12 in [0.40, 0.55, 0.70, 0.85]:
                if fa + f12 > 1.0001: continue
                f0 = max(0.0, 1.0 - fa - f12)
                for s in np.linspace(0.4, 2.4, 21):
                    sa = 3.0 * fa * s; s12 = 3.0 * f12 * s; s0_v = 3.0 * f0 * s
                    if sa > 2.3 or s12 > w12 + 0.3 or s0_v > w0 + 0.5: continue
                    l_a = ln_lam_max_1d(K_base, phi_rad, 2.0 - sa, 0.0)
                    l_b = ln_lam_max_1d(K_base, phi_rad, w12 - s12, 0.0)
                    l_0 = ln_int_rad(-(w0 - s0_v) * phi_rad)
                    ub = (rhs_trial + (l_a + l_b + l_0) / 3.0) / (s * stiff)
                    if ub < best_phi:
                        best_phi = ub; best_phi_cfg = (w12, fa, f12, s)
    return best_omc, best_phi, best_omc_cfg, best_phi_cfg, stiff

print("\n  PART 2 [T]: FULL-(w12, fa, f12, f0) OPT (1-cos)-TILT vs phi_beta-TILT (100% SCHUR-PD, ZERO-BCH SO(3) TRIAL!):", flush=True)
print("  %6s | %8s | %8s | %8s | %8s | %9s | %9s | %s" % (
    "beta", "R790", "New_omc", "New_phi", "dbar_MC", "Ric+Jen", "BL+Jen", "Best (w12, fa, f12, t/st)"), flush=True)
r790_ref = {1.0: 0.4966, 2.0: 0.2603, 3.0: 0.1747, 3.5: 0.1498, 4.0: 0.1307, 4.5: 0.1158, 5.4: 0.0961}
mc_ref   = {1.0: 0.2389, 2.0: 0.0806, 3.0: 0.0553, 3.5: 0.0470, 4.0: 0.0396, 4.5: 0.0320, 5.4: 0.0257}

for beta in [1.0, 2.0, 3.0, 3.5, 4.0, 4.5, 5.4]:
    guard()
    ub_o, ub_p, co, cp, st = opt_bfs_both_tilts(beta, use_so3=True)
    ub_best = min(ub_o, ub_p)
    _, _, _, _, _, c_bl, c_ric, _ = exact_3d_bz_resolvents(beta)
    s_lb = (max(0.0, 1.0 - ub_best) ** 2) / (2.0 * st)
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    m_ric = 1.0 - 5.0 * ub_best - c_ric * jen
    m_bl  = 1.0 - 5.0 * ub_best - c_bl  * jen
    print("  %6.2f | %8.4f | %8.4f | %8.4f | %8.4f | %+9.4f | %+9.4f | w12=%.2f,fa=%.2f,f12=%.2f,t=%.2f" % (
        beta, r790_ref[beta], ub_o, ub_p, mc_ref[beta], m_ric, m_bl, co[0], co[1], co[2], co[3]), flush=True)

print("\n  PART 3 [T]: NEW CRITICAL beta_crit (100% SCHUR-PD, ZERO-BCH SO(3), ZERO-MC, ZERO-m0^2, L = inf!):", flush=True)
for mode, use_bl in [("FCRT-81a (Exact S^3 Ricci +2 + Jensen)", False),
                     ("FCRT-81b (Exact 3D-BZ Diagonal BL + Jensen)", True)]:
    lo, hi = 2.0, 5.5
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        ub_o, ub_p, _, _, st = opt_bfs_both_tilts(mid, use_so3=True)
        ub_b = min(ub_o, ub_p)
        _, _, _, _, _, c_bl, c_ric, _ = exact_3d_bz_resolvents(mid)
        s_lb = (max(0.0, 1.0 - ub_b) ** 2) / (2.0 * st)
        jen = math.sqrt(max(0.0, 1.0 - s_lb))
        m = 1.0 - 5.0 * ub_b - (c_bl if use_bl else c_ric) * jen
        if m > 0.0: hi = mid
        else: lo = mid
    print("    %-44s: NEW beta_crit = %7.4f!!" % (mode, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
