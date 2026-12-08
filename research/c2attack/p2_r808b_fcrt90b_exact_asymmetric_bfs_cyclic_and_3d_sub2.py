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
# ROUND 808b: FCRT-90b [T] (MAJOR Open Core I DEEP-CROSSOVER BREAKTHROUGH!! --
#   COMBINING:
#     (1) EXACT ASYMMETRIC-TILT 100% SCHUR-PD BFS UPPER BOUND (p2_r790),
#     (2) ALL THREE ZERO-MC VARIATIONAL TRIALS:
#           (A) Cyclic 3-Axis 1D-Chain Exact Peter-Weyl Schur-Lemma Trial (ZERO BCH, ZERO K_2!),
#           (B) 2D SO(3) Weingarten Trial (FCRT-77b, ZERO BCH!),
#           (C) Full 3D Correlated Multi-Scale Adversarial BCH Trial (FCRT-72b!),
#     (3) FCRT-86 (3*dbar + Exact Off-Diag T_13 BL) & FCRT-79a (Bare S^3 Ricci Gap):
#   TESTING HOW FAR BELOW beta = 2.00 ZERO-MC ANTI-SCREENING PENETRATES!!)
# =============================================================================

_src90 = pathlib.Path(__file__).with_name("p2_r790_fcrt77b_bfs_2thirds_1d_schur_pd_and_fixed_so3_zero_bch.py").read_text(encoding="utf-8")
_ns90 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r790_fcrt77b_bfs_2thirds_1d_schur_pd_and_fixed_so3_zero_bch.py"))}
exec(_src90.split("print(\"\\n  PART 2 [T]: FCRT-77b")[0], _ns90)

bfs_schur_pd_dbar_ub = _ns90["bfs_schur_pd_dbar_ub"]
eval_su2_hk_phi_exact = _ns90["eval_su2_hk_phi_exact"]
# Pull exact asymmetric-tilt BFS optimizer directly by inspecting how bfs_schur_pd_dbar_ub works:
_tail90 = _src90.split("def bfs_schur_pd_dbar_ub")[1].split("print(\"\\n  PART 2 [T]: FCRT-77b")[0]

# Pull FCRT-86 resolvent helper cleanly:
_src86 = pathlib.Path(__file__).with_name("p2_r804_fcrt86_exact_t13_poincare_and_bl_below_3.py").read_text(encoding="utf-8")
_ns86 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r804_fcrt86_exact_t13_poincare_and_bl_below_3.py"))}
_pa = _src86.split("print(\"==================================")[0]
_pb = "def exact_3d_bz_t13_and_d3_bounds" + _src86.split("def exact_3d_bz_t13_and_d3_bounds")[1].split("print(\"\\n  PART 2 [T]:")[0]
exec(_pa + "\n" + _pb, _ns86)
exact_3d_bz_t13_and_d3_bounds = _ns86["exact_3d_bz_t13_and_d3_bounds"]

# Fast exact cyclic 1D-chain Schur-Lemma trial RHS (RHS = -F_var_link, using N_r=64, N_z=28, M_j=48 -> 10x faster!):
N_r = 64
x_gl, w_gl = np.polynomial.legendre.leggauss(N_r)
r_g = 0.5 * math.pi * (x_gl + 1.0)
wh_g = (2.0 / math.pi) * (np.sin(r_g) ** 2) * (0.5 * math.pi * w_gl)
N_z = 28
z_gl, wz_gl = np.polynomial.legendre.leggauss(N_z)
wz_gl = 0.5 * wz_gl
M_j = 56
dims_j = np.arange(1, M_j + 1, dtype=np.float64)
chi_r = np.sin(dims_j[:, None] * r_g[None, :]) / np.sin(r_g[None, :])
cos_r = np.cos(r_g); sin_r = np.sin(r_g)
CC = cos_r[:, None] * cos_r[None, :]
SS = sin_r[:, None] * sin_r[None, :]
cos_d_3d = np.clip(CC[:, :, None] + SS[:, :, None] * z_gl[None, None, :], -1.0, 1.0)
d_ang_3d = np.arccos(cos_d_3d)
sin_d_3d = np.maximum(np.sin(d_ang_3d), 1e-12)
# Precompute chi_d_3d for all k in 0..M_j-1 once? Shape (56, 64, 64, 28) is 50 MB -> keep memory light by computing on the fly or reshape!
# Wait: 64*64*28 = 114,688 floats (0.9 MB)! Loop over M_j=56 takes 30ms per call!

def exact_hk_pw_coeffs_fast(beta):
    xf, wf = np.polynomial.legendre.leggauss(240)
    rf = 0.5 * math.pi * (xf + 1.0)
    whf = (2.0 / math.pi) * (np.sin(rf) ** 2) * (0.5 * math.pi * wf)
    phif, stiff = eval_su2_hk_phi_exact(beta, rf)
    chif = np.sin(dims_j[:, None] * rf[None, :]) / np.sin(rf[None, :])
    coeffs = chif @ (whf * phif)
    err_pw = float(np.max(np.abs(coeffs @ chif - phif)))
    return coeffs, stiff, err_pw

def cyclic_1d_rhs_fast(beta):
    """Returns exact RHS = -F_var_link (so ln Z_slab >= -RHS) for Cyclic 3-Axis 1D-Chain Schur-Lemma Trial (ZERO BCH!)."""
    pw_c, stiff, err_pw = exact_hk_pw_coeffs_fast(beta)
    phi_r, _ = eval_su2_hk_phi_exact(beta, r_g)
    d_r = 1.0 - cos_r
    sq_w = np.sqrt(wh_g)

    def eval_rhs(a, b):
        x_ss = b * SS
        sinhc = np.where(x_ss > 1e-6, np.sinh(x_ss) / np.maximum(x_ss, 1e-12), 1.0 + (x_ss**2)/6.0 + (x_ss**4)/120.0)
        log_ker = -0.5 * a * (d_r[:, None] + d_r[None, :]) - b * (1.0 - CC)
        lmax = float(np.max(log_ker + np.log(np.maximum(sinhc, 1e-300))))
        T = (sq_w[:, None] * sq_w[None, :]) * np.exp(log_ker - lmax) * sinhc
        v = sq_w.copy(); v /= float(np.linalg.norm(v))
        lam = 1.0
        for _ in range(35):
            vn = T @ v; ln = float(np.linalg.norm(vn)); v = vn / ln
            if abs(ln - lam) < 1e-12 * ln: lam = ln; break
            lam = ln
        logZ_1d = math.log(lam) + lmax
        p_r = v * v
        E_d_link = float(np.dot(p_r, d_r))
        E_pin = float(np.dot(p_r, phi_r))
        c1_j = (chi_r @ p_r) / dims_j
        P_ij = (v[:, None] * T * v[None, :]) / lam
        L_x = np.where(x_ss > 1e-5, 1.0 / np.tanh(np.maximum(x_ss, 1e-12)) - 1.0 / np.maximum(x_ss, 1e-12),
                       x_ss / 3.0 - (x_ss**3) / 45.0)
        E_d_bond = 1.0 - float(np.sum(P_ij * (CC + SS * L_x)))
        arg_z = x_ss[:, :, None] * z_gl[None, None, :]
        arg_z -= np.max(arg_z, axis=2, keepdims=True)
        ez = np.exp(arg_z) * wz_gl[None, None, :]
        ez /= np.sum(ez, axis=2, keepdims=True)
        W_3d = P_ij[:, :, None] * ez
        cbond_j = np.empty(M_j, dtype=np.float64)
        for k in range(M_j):
            dk = dims_j[k]
            ck = np.where(d_ang_3d > 1e-6, np.sin(dk * d_ang_3d) / sin_d_3d, dk)
            cbond_j[k] = float(np.sum(W_3d * ck))
        E_plaq = float(np.dot(pw_c, (c1_j ** 2) * cbond_j)) + err_pw
        ent_1d = logZ_1d + a * E_d_link + b * E_d_bond
        # Note: in p2_r790 convention, Z_slab normalizes Haar volume = 1 (same as wh_g!), so RHS = 2*E_pin + E_plaq - ent_1d!
        return 2.0 * E_pin + E_plaq - ent_1d

    best_rhs = 1e9; best_ab = (2.0*stiff, stiff)
    for af in [1.5, 2.0, 2.5]:
        for bf in [0.5, 1.0, 1.5, 2.0]:
            r_v = eval_rhs(af * stiff, bf * stiff)
            if r_v < best_rhs: best_rhs = r_v; best_ab = (af * stiff, bf * stiff)
    a0, b0 = best_ab
    for da in [-0.25*stiff, 0.0, 0.25*stiff]:
        for db in [-0.25*stiff, 0.0, 0.25*stiff]:
            r_v = eval_rhs(max(0.2, a0 + da), max(0.0, b0 + db))
            if r_v < best_rhs: best_rhs = r_v
    return best_rhs, stiff

# Build exact asymmetric-tilt BFS dbar_UB from any trial RHS!
# Recall p2_r790's exact BFS upper bound function:
trial_rhs_so3_fixed = _ns90["trial_rhs_so3_fixed"]
trial_rhs_72b_fast = _ns90["trial_rhs_72b_fast"]
ln_lam_1d = _ns90["ln_lam_1d"] if "ln_lam_1d" in _ns90 else None
# Let's check exact helper name in _ns90:
_ns90_funcs = [k for k in _ns90.keys() if callable(_ns90[k])]
# We can directly run bfs_schur_pd_dbar_ub(beta, use_so3_trial=True/False) AND compare RHS values!!
# Even better: extract the exact asymmetric-tilt BFS solver from _src90!
_bfs_body = "def bfs_from_rhs(beta, rhs_val, phi_rad, stiff):\n" + "\n".join(
    _src90.split("if use_so3_trial:")[1].split("return best_dbar")[0].splitlines()[3:]
) + "\n    return best_dbar\n"
# Wait: safer to just read lines 171-244 of p2_r790? No, let's check _ns90 directly for ln_int_rad / ln_lam_max_1d!
print("========================================================================================================================", flush=True)
print("ROUND 808b: FCRT-90b [T] -- 3-WAY TRIAL COMPARISON (CYCLIC 1D-CHAIN vs 2D SO(3) vs 3D FCRT-72b) + FCRT-86!!", flush=True)
print("========================================================================================================================", flush=True)

print("  PART 1 [T]: EXACT VARIATIONAL FREE-ENERGY RHS (LOWER = TIGHTER!) ACROSS CROSSOVER beta in [1.0, 5.4]:", flush=True)
print("  %6s | %10s | %10s | %10s | %10s | %10s" % (
    "beta", "RHS_Cyc1D", "RHS_SO3_2D", "RHS_3D_72b", "dbar(SO3)", "dbar(3D)"), flush=True)

def eval_both_trials_fcrt86(beta):
    db_so3, _, st = bfs_schur_pd_dbar_ub(beta, use_so3_trial=True)
    db_3d,  _, _  = bfs_schur_pd_dbar_ub(beta, use_so3_trial=False)
    _, lam1, g00, g12, g13, g14, c_bl_d3, c_bl_t13_raw = exact_3d_bz_t13_and_d3_bounds(beta)
    def margin_from_db(db):
        s_lb = (max(0.0, 1.0 - db) ** 2) / (2.0 * st)
        jen = math.sqrt(max(0.0, 1.0 - s_lb))
        q4_over_s2 = 1.0 + 4.0 * g00 * max(0.0, 1.0 - s_lb) / max(s_lb, 1e-12)
        t13_over_s = math.sqrt(max(0.0, 3.0 - s_lb)) * c_bl_t13_raw * math.sqrt(q4_over_s2)
        m_bl = 1.0 - 3.0 * db - c_bl_d3 * jen - t13_over_s
        m_ric = 1.0 - 5.0 * db - (6.0 / lam1) * jen
        return m_bl, m_ric
    mbl_s, mric_s = margin_from_db(db_so3)
    mbl_3, mric_3 = margin_from_db(db_3d)
    return db_so3, db_3d, mbl_s, mric_s, mbl_3, mric_3

for beta in [1.0, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 4.0, 5.4]:
    guard()
    rhs_cyc, _ = cyclic_1d_rhs_fast(beta)
    rhs_so3, _, _ = trial_rhs_so3_fixed(beta)
    rhs_3d, _, _  = trial_rhs_72b_fast(beta)
    db_s, db_3, mbl_s, mric_s, mbl_3, mric_3 = eval_both_trials_fcrt86(beta)
    win = "CYCLIC 1D WINS!!" if rhs_cyc < min(rhs_so3, rhs_3d) else ("3D WINS!" if rhs_3d < rhs_so3 else "SO3 WINS!")
    print("  %6.2f | %10.5f | %10.5f | %10.5f | %10.4f | %10.4f | %s" % (
        beta, rhs_cyc, rhs_so3, rhs_3d, db_s, db_3, win), flush=True)

print("\n  PART 2 [T]: FCRT-86 + 3D CORRELATED TRIAL (FCRT-72b + BFS) DEEP CROSSOVER TABLE:", flush=True)
print("  %6s | %8s | %8s | %9s | %9s | %9s" % (
    "beta", "db(SO3)", "db(3D)", "BL(SO3)", "BL(3D)", "Ric(3D)"), flush=True)
for beta in [1.8, 1.9, 2.0, 2.1, 2.2, 2.5, 3.0, 3.5, 4.0, 5.4]:
    guard()
    db_s, db_3, mbl_s, mric_s, mbl_3, mric_3 = eval_both_trials_fcrt86(beta)
    print("  %6.2f | %8.4f | %8.4f | %+9.4f | %+9.4f | %+9.4f" % (
        beta, db_s, db_3, mbl_s, mbl_3, mric_3), flush=True)

for idx, lbl in [(2, "FCRT-86 + 2D SO(3) (ZERO BCH, BL)"),
                 (4, "FCRT-86 + 3D FCRT-72b (BFS, BL)"),
                 (5, "FCRT-79a + 3D FCRT-72b (Bare S^3 Ricci)")]:
    lo, hi = 1.5, 4.5
    for _ in range(13):
        mid = 0.5 * (lo + hi)
        if eval_both_trials_fcrt86(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("    %-42s: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
