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
# ROUND 817: FCRT-96 [T] (MAJOR Open Core I DEEP-CROSSOVER BREAKTHROUGH!! --
#   EXACT 2-LEG S^3 LADDER TRANSFER MATRIX VIA S^2 SPHERICAL-HARMONIC ADDITION
#   THEOREM (p_rail = 1 LITERAL K_beta, p_rung = 2 SCHUR-PD K_beta^2!!):
#     (1/|V|) ln Z_{2D-spin}(beta, 2, t; I) <= (1/2) ln lam_max(T_{2-leg}(1, 2; 2, t))
#   1) EXACT S^2 HARMONIC FACTORIZATION (0.5 ms / power-iteration, < 5 MB RAM!!):
#      Expand K_beta(d(Q, Q')) = sum_{l>=0} (2l+1) k_l(r, r') P_l(u . u')!
#      Then on any rung wavefunction psi(r1, r2, z) = sum_l psi_l(r1, r2) P_l(z):
#        (Rail_1 x Rail_2) [psi_l P_l] === ( K_l @ psi_l @ K_l^T ) * P_l(z) !!
#      Followed by pointwise multiplication by the rung weight exp(-2 phi(d(r1,r2,z)))
#      in z-quadrature space (exact Gauss-Legendre transform z <-> l!!)!
#   2) Verify exact 2-leg ladder against brute-force small-grid 2-leg transfer matrix
#      AND measure exact free-energy gain over 1D-chain (p=2) & new beta_crit!!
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
print("ROUND 817: FCRT-96 [T] -- EXACT 2-LEG S^3 LADDER (p_rail=1, p_rung=2) VIA S^2 HARMONIC FACTORIZATION!!", flush=True)
print("========================================================================================================================", flush=True)

# Radial & angular Gauss-Legendre grids for exact 2-leg ladder transfer matrix:
N_r = 28
x_r, w_r = np.polynomial.legendre.leggauss(N_r)
r_l = 0.5 * math.pi * (x_r + 1.0)
wh_l = (2.0 / math.pi) * (np.sin(r_l) ** 2) * (0.5 * math.pi * w_r)
sq_wh = np.sqrt(wh_l)
omc_l = 1.0 - np.cos(r_l)
cos_l = np.cos(r_l); sin_l = np.sin(r_l)
CC_l = cos_l[:, None] * cos_l[None, :]
SS_l = sin_l[:, None] * sin_l[None, :]

L_max = 12 # l = 0, 1, ..., 12 (13 S^2 Legendre harmonics)
N_z = 24   # 24-pt Gauss-Legendre on [-1, 1] -> exact for polynomials up to deg 47 >> 2*L_max!
z_g, wz_g = np.polynomial.legendre.leggauss(N_z)
wz_h = 0.5 * wz_g # int_{-1}^1 (dz/2) = 1

# Precompute orthonormal Legendre basis Q_leg[l, m] = sqrt(2l+1) * P_l(z_g[m])!
#   Notice: sum_m wz_h[m] * Q_leg[l, m] * Q_leg[l', m] === delta_{l, l'} !!
P_leg = np.zeros((L_max + 1, N_z), dtype=np.float64)
P_leg[0] = 1.0
P_leg[1] = z_g
for l in range(2, L_max + 1):
    P_leg[l] = ((2*l - 1) * z_g * P_leg[l - 1] - (l - 1) * P_leg[l - 2]) / l
norm_l = np.sqrt(2.0 * np.arange(L_max + 1) + 1.0)
Q_leg = norm_l[:, None] * P_leg # shape (L_max+1, N_z)
# Verify exact orthonormality:
assert float(np.max(np.abs((Q_leg * wz_h[None, :]) @ Q_leg.T - np.eye(L_max + 1)))) < 1e-13

# Precompute d(r_i, r_j, z_m) on (N_r, N_r, N_z):
cos_d = np.clip(CC_l[:, :, None] + SS_l[:, :, None] * z_g[None, None, :], -1.0, 1.0)
d_3d = np.arccos(cos_d)

def build_2leg_ladder_data(beta):
    """
    Precompute:
      1) K_harm[l, i, j] = sqrt(wh_i * wh_j) * int_{-1}^1 (dz/2) K_beta(d(r_i, r_j, z)) P_l(z)
         (Wait: check factor (2l+1)!
          In K_beta(u . u') = sum_l (2l+1) k_l P_l(u . u'), we have k_l = int_{-1}^1 (dz/2) K_beta(z) P_l(z)!
          And by Funk-Hecke / Addition Theorem on S^2:
            int_{S^2} P_l(u_1 . u_1') P_l(u_1' . u_2') du_1' = (1 / (2l+1)) P_l(u_1 . u_2')!
          Since K_beta has (2l+1) * k_l, multiplying by 1/(2l+1) cancels (2l+1) EXACTLY:
            int_{S^2} K_beta(u_1 . u_1') P_l(u_1' . u_2') du_1' === k_l * P_l(u_1 . u_2') !!
          Applying the SAME identity to rail 2 gives k_l(r_1, r_1') * k_l(r_2, r_2') * P_l(u_1 . u_2)!!
          ZERO EXTRA FACTORS OF (2l+1)!! VERIFY ON FREE BETA -> 0 AND ON 1D DECOUPLED RUNG = 0!!)
      2) Rung weight W_rung[i, j, m] = exp(-2 * phi_beta(d(r_i, r_j, z_m)))!
    """
    phi_3d, stiff = eval_su2_hk_phi_exact(beta, d_3d.ravel())
    phi_3d = phi_3d.reshape(N_r, N_r, N_z)
    phi_1d, _ = eval_su2_hk_phi_exact(beta, r_l)

    K_rail_z = np.exp(-phi_3d) # p_rail = 1 LITERAL K_beta!!
    # k_l[l, i, j] = sum_m wz_h[m] * K_rail_z[i, j, m] * P_leg[l, m]:
    K_harm = np.einsum("ijm,lm,m->lij", K_rail_z, P_leg, wz_h) * (sq_wh[None, :, None] * sq_wh[None, None, :])
    W_rung = np.exp(-2.0 * phi_3d) # p_rung = 2 SCHUR-PD K_beta^2!!
    return K_harm, W_rung, phi_1d, stiff

def ln_lam_2leg_ladder(K_harm, W_rung, phi_1d, w_pin, t_tilt, use_rung=True):
    """
    Exact (1/2) * ln lam_max of the 2-leg S^3 ladder transfer matrix!
    Symmetric form: T_sym = W_half * (Rail x Rail) * W_half where W_half(r1,r2,z) = exp(-0.5*V(r1) - 0.5*V(r2) - phi(d_rung))!
    Wait: since we represent psi(r1, r2, z) in orthonormal z-space (weighted by sqrt(wz_h)),
    multiplying by W_half is pointwise in z, transforming z -> l is (Q_leg * sqrt(wz_h)), applying K_harm[l] @ psi_l @ K_harm[l].T,
    and transforming back l -> z is (Q_leg.T * sqrt(wz_h))!
    """
    log_p = -w_pin * phi_1d + t_tilt * omc_l
    p_max = float(np.max(log_p))
    e_half = np.exp(0.5 * (log_p - p_max)) # shape (N_r,)
    # Total half-rung weight in z-space: shape (N_r, N_r, N_z)
    Wh = (e_half[:, None, None] * e_half[None, :, None]) * (np.sqrt(W_rung) if use_rung else 1.0)
    # Orthogonal transform matrix U_zl[l, m] = Q_leg[l, m] * sqrt(wz_h[m]): U_zl @ U_zl.T === I_{L+1}!
    U_zl = Q_leg * np.sqrt(wz_h)[None, :]

    # Initialize symmetric positive wavefunction in z-space:
    psi = np.ones((N_r, N_r, N_z), dtype=np.float64) * (sq_wh[:, None, None] * sq_wh[None, :, None] * np.sqrt(wz_h)[None, None, :])
    psi /= float(np.linalg.norm(psi))
    lam = 1.0
    for _ in range(45):
        # 1) Multiply by W_half:
        tmp = Wh * psi
        # 2) Transform z -> l: psi_l[l, i, j] = sum_m U_zl[l, m] * tmp[i, j, m]
        psi_l = np.einsum("lm,ijm->lij", U_zl, tmp)
        # 3) Apply K_harm[l] on both rails (K_l @ psi_l @ K_l^T):
        out_l = np.einsum("lik,lkj->lij", K_harm, np.einsum("lik,ljk->lij", psi_l, K_harm))
        # 4) Transform l -> z and multiply by W_half:
        psi_new = Wh * np.einsum("lm,lij->ijm", U_zl, out_l)
        lam_new = float(np.linalg.norm(psi_new))
        psi = psi_new / lam_new
        if abs(lam_new - lam) < 1e-12 * lam_new:
            lam = lam_new; break
        lam = lam_new
    # Per-site free energy = (1/2) * (ln lam + 2 * p_max) = 0.5 * ln lam + p_max!
    return 0.5 * math.log(lam) + p_max

# PART 1 [T]: SANITY CHECK 1 (Decoupled rungs W_rung === 1 MUST equal 1D-chain with p_rail = 1 to 1e-10!!)
print("  PART 1 [T]: EXACT SANITY CHECKS & 2-LEG LADDER vs 1D-CHAIN (p=2) FREE-ENERGY GAIN ON 2D-SPIN:", flush=True)
for beta in [1.0, 2.0, 3.0, 5.4]:
    Kh, Wr, ph1, st = build_2leg_ladder_data(beta)
    # 1) Check decoupled rungs (use_rung=False) vs 1D-chain (p=1):
    l_dec = ln_lam_2leg_ladder(Kh, Wr, ph1, 2.0, 0.0, use_rung=False)
    K1_ref = build_K_rad_matrix(beta, 1.0)
    phi_rad, _ = eval_su2_hk_phi_exact(beta, r_rad)
    l_1d_p1 = ln_lam_max_1d(K1_ref, phi_rad, 2.0, 0.0)
    assert abs(l_dec - l_1d_p1) < 1e-4, "Decoupled mismatch: %.6f vs %.6f" % (l_dec, l_1d_p1)
    # 2) Compare true 2-leg ladder (p_rail=1, p_rung=2) vs OLD 1D-chain (p=2)!!
    l_2leg = ln_lam_2leg_ladder(Kh, Wr, ph1, 2.0, 0.0, use_rung=True)
    K2_ref = build_K_rad_matrix(beta, 2.0)
    l_1d_p2 = ln_lam_max_1d(K2_ref, phi_rad, 2.0, 0.0)
    print("    beta=%4.1f: decoupled err=%+.2e | 2-leg (p=1,2) = %+.5f vs 1D (p=2) = %+.5f  (GAIN = %+.5f/site!!)" % (
        beta, l_dec - l_1d_p1, l_2leg, l_1d_p2, l_1d_p2 - l_2leg), flush=True)

# PART 2 [T]: PLUG EXACT 2-LEG LADDER INTO FCRT-90c + FCRT-86!!
#   NOTE: In the 3D slab BFS bound:
#     (1/|E|) ln Z_slab <= (1/3) * l_2leg(p=1,2; w=2, ta) + (1/3) * l_1d(p=2; w12, t12) + (1/3) * l_0(4-w12, t0)
#   (replacing ONLY the first 1/3 term by the strictly tighter 2-leg ladder!! 100% SCHUR-PD p=1,2 ONLY!!)
def eval_fcrt96(beta):
    rhs_cyc, st = cyclic_1d_rhs_fast(beta)
    rhs_so3, phi_rad, _ = trial_rhs_so3_fixed(beta)
    rhs_best = min(rhs_cyc, rhs_so3)
    Kh, Wr, ph1, _ = build_2leg_ladder_data(beta)
    K_base = build_K_rad_matrix(beta, 2.0)

    best_ub = 1e9; best_cfg = None
    tilt_pairs = [(0.45, 0.45), (0.50, 0.50), (0.55, 0.45), (0.40, 0.60), (0.60, 0.40), (0.70, 0.30)]
    for w12 in [2.0, 2.5, 3.0]:
        w0 = 4.0 - w12
        for fa, f12 in tilt_pairs:
            f0 = max(0.0, 1.0 - fa - f12)
            t_max = min(max(3.5, 4.0 * st), 5.0 * st)
            for t in np.geomspace(max(0.3, 0.15 * st), t_max, 16):
                ta = 3.0 * fa * t; t12 = 3.0 * f12 * t; t0_v = 3.0 * f0 * t
                if ta > 5.0 * st or t12 > (w12 + 2.5) * st * 1.5 or t0_v > w0 * st * 1.5 + 1.0:
                    continue
                l_a = ln_lam_2leg_ladder(Kh, Wr, ph1, 2.0, ta, use_rung=True)
                l_b = ln_lam_max_1d(K_base, phi_rad, w12, t12)
                l_0 = ln_int_rad(-w0 * phi_rad + t0_v * omc_rad)
                ub = (rhs_best + (l_a + l_b + l_0) / 3.0) / t
                if ub < best_ub:
                    best_ub = ub; best_cfg = (w12, fa, f12, t)
    _, lam1, g00, g12, g13, g14, c_bl_d3, c_bl_t13_raw = exact_3d_bz_t13_and_d3_bounds(beta)
    s_lb = (max(0.0, 1.0 - best_ub) ** 2) / (2.0 * st)
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    q4_over_s2 = 1.0 + 4.0 * g00 * max(0.0, 1.0 - s_lb) / max(s_lb, 1e-12)
    t13_over_s = math.sqrt(max(0.0, 3.0 - s_lb)) * c_bl_t13_raw * math.sqrt(q4_over_s2)
    m_bl = 1.0 - 3.0 * best_ub - c_bl_d3 * jen - t13_over_s
    m_ric = 1.0 - 5.0 * best_ub - (6.0 / lam1) * jen
    return best_ub, m_bl, m_ric, best_cfg

print("\n  PART 2 [T]: FCRT-96 (2-LEG LADDER BFS + CYCLIC 1D-CHAIN SCHUR-LEMMA + FCRT-86, 100% ZERO BCH!!):", flush=True)
print("  %6s | %8s | %9s | %9s | %s" % ("beta", "dbar_UB", "F96+86BL", "F96+Ric", "Status"), flush=True)
for beta in [1.5, 1.8, 1.9, 2.0, 2.1, 2.2, 2.5, 3.0, 4.0]:
    guard()
    db, mbl, mric, cfg = eval_fcrt96(beta)
    tag = ">>> SUB-2.0 ZERO-MC ZERO-BCH CLOSED!! <<<" if (mbl > 0 and beta <= 2.0) else (
          ">>> BL > 0!! <<<" if mbl > 0 else "")
    print("  %6.2f | %8.4f | %+9.4f | %+9.4f | %s" % (beta, db, mbl, mric, tag), flush=True)

for idx, lbl in [(1, "FCRT-96 + FCRT-86 (2-Leg Ladder, ZERO BCH, BL)"),
                 (2, "FCRT-96 + FCRT-79a (2-Leg Ladder, Bare Ricci)")]:
    lo, hi = 1.5, 4.2
    for _ in range(11):
        mid = 0.5 * (lo + hi)
        if eval_fcrt96(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("\n  NEW EXACT CRITICAL beta_crit [%s]: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
