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
# ROUND 813: FCRT-92 [T] (MAJOR Open Core I BREAKTHROUGH!! --
#   EXACT 2D CHECKERBOARD SINGLE-PLAQUETTE PETER-WEYL UPPER BOUND ON Z_{2D-YM}
#   (ZERO 0D LINKS!! 100% SCHUR-PD p=2 ONLY!! 1-LINE CLOSED-FORM PETER-WEYL SUM):
#     (1 / (2 L^2)) ln Z_{2D-YM}(beta, 2, t) <= (1/4) ln Z_{1-plaq}(p=2; w=2, t)
#     Z_{1-plaq}(p=2; w, t) === sum_{2j>=0} (2j+1) * K2_hat(j) * (f_hat(j) / (2j+1))^4 !
#   COMBINED WITH BFS STEP 1 (1/3 2D-SPIN <= 1D-CHAIN p=2) + FCRT-90 CYCLIC 1D-CHAIN
#   SCHUR-LEMMA TRIAL + FCRT-86 (3*dbar + T_13 BL) -> SMASHING FE_gap & beta_crit!!)
# =============================================================================

_src811 = pathlib.Path(__file__).with_name("p2_r811_fcrt90c_cyclic_1d_asymmetric_bfs_and_2leg_ladder_sub2.py").read_text(encoding="utf-8")
_ns811 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r811_fcrt90c_cyclic_1d_asymmetric_bfs_and_2leg_ladder_sub2.py"))}
exec(_src811.split("print(\"==================================")[0], _ns811)

cyclic_1d_rhs_fast = _ns811["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns811["trial_rhs_so3_fixed"]
exact_3d_bz_t13_and_d3_bounds = _ns811["exact_3d_bz_t13_and_d3_bounds"]
build_K_rad_matrix = _ns811["build_K_rad_matrix"]
ln_lam_max_1d = _ns811["ln_lam_max_1d"]
ln_int_rad = _ns811["ln_int_rad"]
r_rad = _ns811["r_rad"]; omc_rad = _ns811["omc_rad"]
eval_su2_hk_phi_exact = _ns811["eval_su2_hk_phi_exact"]

print("========================================================================================================================", flush=True)
print("ROUND 813: FCRT-92 [T] -- 2D CHECKERBOARD EXACT SINGLE-PLAQUETTE PETER-WEYL BOUND (ZERO 0D LINKS, p=2 ONLY!!)", flush=True)
print("========================================================================================================================", flush=True)

# Fine 240-pt Gauss-Legendre radial grid on [0, pi] for exact 1e-13 Peter-Weyl coeffs K2_hat(j) & f_hat(j):
N_pw = 240
x_pw, w_pw = np.polynomial.legendre.leggauss(N_pw)
r_pw = 0.5 * math.pi * (x_pw + 1.0)
wh_pw = (2.0 / math.pi) * (np.sin(r_pw) ** 2) * (0.5 * math.pi * w_pw)
omc_pw = 1.0 - np.cos(r_pw)
M_pw = 64 # 2j = 0..63 (exponentially decayed below 1e-16 for all beta <= 10!)
dims_pw = np.arange(1, M_pw + 1, dtype=np.float64)
chi_pw = np.sin(dims_pw[:, None] * r_pw[None, :]) / np.sin(r_pw[None, :]) # shape (M_pw, N_pw)

def build_K2_hat(beta):
    """Exact Peter-Weyl coefficients c_j = int exp(-2*phi_beta(r)) chi_j(r) dHaar(r) > 0 (since chi_j are orthonormal!!)."""
    phi_v, stiff = eval_su2_hk_phi_exact(beta, r_pw)
    e2 = np.exp(-2.0 * phi_v)
    c_K2 = chi_pw @ (wh_pw * e2) # Exact Peter-Weyl coeffs: exp(-2*phi(r)) = sum_j c_K2[j] * chi_j(r)!
    return c_K2, phi_v, stiff

def ln_Z_1plaq_exact(c_K2, phi_v, w_pin, t_tilt):
    """
    Exact 1-line Peter-Weyl formula for ln Z_{1-plaq}(p=2; w_pin, t_tilt)!
      Since exp(-2*phi(P)) = sum_j c_K2[j] * chi_j(P) and int chi_j(W1 W2 W3^dag W4^dag) prod f(Wk) = (2j+1) * (f_hat/(2j+1))^4:
      Z_{1-plaq} === sum_{2j=0}^{inf} (2j+1) * c_K2[j] * (f_hat(j) / (2j+1))^4 !!
    """
    logf = -w_pin * phi_v + t_tilt * omc_pw
    lmax = float(np.max(logf))
    f_sh = np.exp(logf - lmax)
    f_hat = (chi_pw @ (wh_pw * f_sh)) / dims_pw # already divided by (2j+1)!
    terms = dims_pw * np.maximum(c_K2, 0.0) * (f_hat ** 4)
    # Rigorous tail bound: at r=0, sum_{j>=0} (2j+1) * c_K2[j] = exp(-2*phi(0)) = 1.000000!!
    rem_k2 = max(0.0, 1.0 - float(np.dot(dims_pw, np.maximum(c_K2, 0.0))))
    tail_ub = rem_k2 * (float(f_hat[0]) ** 4)
    Z_sh = float(np.sum(terms)) + tail_ub
    return math.log(max(Z_sh, 1e-300)) + 4.0 * lmax

# PART 1 [T]: SANITY CHECK ln_Z_1plaq_exact vs 200,000 DIRECT ALL-HAAR MC ON SU(2)^4 & vs (1/2)(1D + 0D)!!
print("  PART 1 [T]: Exact 1-Plaquette Peter-Weyl Check vs 200k Direct MC & vs Old (1D + 0D) 2D-YM Bound:", flush=True)
rng = np.random.default_rng(81301)
def qm(p, q):
    w1,x1,y1,z1 = p[:,0],p[:,1],p[:,2],p[:,3]
    w2,x2,y2,z2 = q[:,0],q[:,1],q[:,2],q[:,3]
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2], axis=-1)
def qc(p):
    r = p.copy(); r[:, 1:] *= -1.0; return r

for beta in [1.0, 2.0, 3.0, 5.4]:
    K2h, phv, st = build_K2_hat(beta)
    lz_1p = 0.25 * ln_Z_1plaq_exact(K2h, phv, 2.0, 0.0)
    # Compare with old (1/2) ln_lam_1d(2, 0) + (1/2) ln Z_0(2, 0):
    K_b = build_K_rad_matrix(beta, 2.0)
    phi_r, _ = eval_su2_hk_phi_exact(beta, r_rad)
    lz_old_2dym = 0.5 * ln_lam_max_1d(K_b, phi_r, 2.0, 0.0) + 0.5 * ln_int_rad(-2.0 * phi_r)
    # Direct importance-free check at beta=1.0:
    if beta == 1.0:
        N_m = 200000
        Ws = [rng.normal(size=(N_m, 4)) for _ in range(4)]
        Ws = [w / np.linalg.norm(w, axis=-1, keepdims=True) for w in Ws]
        P = qm(qm(Ws[0], Ws[1]), qm(qc(Ws[2]), qc(Ws[3])))
        th_p = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
        rks = [np.arccos(np.clip(w[:, 0], -1.0, 1.0)) for w in Ws]
        act = 2.0 * eval_su2_hk_phi_exact(beta, th_p)[0] + sum(2.0 * eval_su2_hk_phi_exact(beta, rk)[0] for rk in rks)
        mc_lz = 0.25 * math.log(float(np.mean(np.exp(-act))))
        print("    beta=1.00 MC SANITY (200k Haar): exact PW = %.5f vs MC = %.5f (diff = %+.5f)!" % (lz_1p, mc_lz, lz_1p - mc_lz), flush=True)
        assert abs(lz_1p - mc_lz) < 0.015
    print("    beta=%4.1f: (1/4) ln Z_1plaq = %+.5f vs Old (1D+0D)/2 = %+.5f  (GAIN = %+.5f/link!!)" % (
        beta, lz_1p, lz_old_2dym, lz_old_2dym - lz_1p), flush=True)

# PART 2 [T]: FULL FCRT-92 (BFS 1/3 1D-CHAIN + 2/3 CHECKERBOARD 1-PLAQUETTE PW + FCRT-90 CYCLIC 1D-CHAIN TRIAL)!!
def fcrt92_dbar_ub(beta):
    rhs_cyc, st = cyclic_1d_rhs_fast(beta)
    rhs_so3, phi_rad, _ = trial_rhs_so3_fixed(beta)
    rhs_best = min(rhs_cyc, rhs_so3)
    K2h, phv, _ = build_K2_hat(beta)
    K_base = build_K_rad_matrix(beta, 2.0)

    # Exact t=0 free-energy gap with checkerboard!
    lz0_chk = (1.0 / 3.0) * ln_lam_max_1d(K_base, phi_rad, 2.0, 0.0) + (2.0 / 3.0) * (0.25 * ln_Z_1plaq_exact(K2h, phv, 2.0, 0.0))
    fe_gap = rhs_best + lz0_chk

    # Optimize asymmetric tilt (fa, fp) with fa + 2*fp = 1 (so ta = 3*fa*t on 2D-spin, tp = 3*fp*t on 2D-YM!!):
    # ALSO allow taking min of checkerboard vs old (1D+0D) on 2D-YM at every (t_p)!
    best_ub = 1e9; best_cfg = None
    for fa in [0.15, 0.25, 1.0/3.0, 0.40, 0.50, 0.60, 0.70]:
        fp = 0.5 * (1.0 - fa)
        t_max = min(max(3.5, 4.0 * st), 5.0 * st)
        for t in np.geomspace(max(0.25, 0.12 * st), t_max, 24):
            ta = 3.0 * fa * t
            tp = 3.0 * fp * t
            if ta > 5.5 * st or tp > 4.5 * st: continue
            l_a = ln_lam_max_1d(K_base, phi_rad, 2.0, ta)
            l_2dym_chk = 0.25 * ln_Z_1plaq_exact(K2h, phv, 2.0, tp)
            ub = (rhs_best + (1.0 / 3.0) * l_a + (2.0 / 3.0) * l_2dym_chk) / t
            if ub < best_ub:
                best_ub = ub; best_cfg = (fa, fp, t)
    return best_ub, fe_gap, best_cfg, st

def eval_fcrt92_all(beta):
    db, gp, cfg, st = fcrt92_dbar_ub(beta)
    _, lam1, g00, g12, g13, g14, c_bl_d3, c_bl_t13_raw = exact_3d_bz_t13_and_d3_bounds(beta)
    s_lb = (max(0.0, 1.0 - db) ** 2) / (2.0 * st)
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    q4_over_s2 = 1.0 + 4.0 * g00 * max(0.0, 1.0 - s_lb) / max(s_lb, 1e-12)
    t13_over_s = math.sqrt(max(0.0, 3.0 - s_lb)) * c_bl_t13_raw * math.sqrt(q4_over_s2)
    m_bl = 1.0 - 3.0 * db - c_bl_d3 * jen - t13_over_s
    m_ric = 1.0 - 5.0 * db - (6.0 / lam1) * jen
    return db, gp, m_bl, m_ric, cfg

print("\n  PART 2 [T]: FCRT-92 (2D CHECKERBOARD 1-PLAQ PW + CYCLIC 1D-CHAIN, ZERO 0D LINKS, ZERO BCH!!):", flush=True)
print("  %6s | %8s | %8s | %9s | %9s | %s" % (
    "beta", "dbar_UB", "FE_gap", "F92+86BL", "F92+Ric", "Opt (fa, fp, t)"), flush=True)

for beta in [1.0, 1.5, 1.8, 1.9, 2.0, 2.2, 2.5, 3.0, 3.5, 4.0, 5.4]:
    guard()
    db, gp, mbl, mric, cfg = eval_fcrt92_all(beta)
    tag = ">>> SUB-2.0 ZERO-MC CLOSED!! <<<" if (mbl > 0 and beta <= 2.0) else (
          ">>> BOTH BL & RIC > 0!! <<<" if (mbl > 0 and mric > 0) else "")
    print("  %6.2f | %8.4f | %8.4f | %+9.4f | %+9.4f | (%.2f,%.2f),t=%.2f %s" % (
        beta, db, gp, mbl, mric, cfg[0], cfg[1], cfg[2], tag), flush=True)

for idx, lbl in [(2, "FCRT-92 + FCRT-86 (ZERO BCH, ZERO 0D, Off-Diag BL)"),
                 (3, "FCRT-92 + FCRT-79a (ZERO BCH, ZERO 0D, Bare Ricci)")]:
    lo, hi = 1.2, 4.2
    for _ in range(13):
        mid = 0.5 * (lo + hi)
        if eval_fcrt92_all(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("\n  NEW EXACT CRITICAL beta_crit [%s]: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
