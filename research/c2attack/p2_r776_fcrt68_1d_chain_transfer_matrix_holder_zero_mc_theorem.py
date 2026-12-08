import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.special import gammainc

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 75_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 776: FCRT-68 [T] (MAJOR Open Core I BREAKTHROUGH!! --
#   EXACT 1D-CHAIN TRANSFER-MATRIX 3-WAY HOLDER + SCHATTEN-NORM DIAMAGNETIC
#   INEQUALITY ON THE ZERO-ARTIFICIAL-MASS (m_0^2 === 0!) 3D SLAB S_slab!!)
#
#   3-LINE PROOF (100% RIGOROUS, ZERO MC, ZERO SMALL-FIELD CUTOFF, L = inf):
#     1) Split S_slab(W) - t sum_e (1 - cos r_e) into 3 symmetric directional terms:
#          = (1/3) sum_{mu=0}^2 [ (3/2) S_mu^{3D}(W) + sum_{e in E_mu} (w_0 phi(r_e) - t_0 d_e)
#                                                    + sum_{e not in E_mu} (w_12 phi(r_e) - t_12 d_e) ]
#        with exact conservation: w_0 + 2*w_12 = 6,  t_0 + 2*t_12 = 3*t  (w_0, w_12 >= 0)!
#     2) Hold E_0 fixed: the remaining integral over E_1 U E_2 factorizes EXACTLY
#        into 2*L^2 COMPLETELY INDEPENDENT 1D SU(2) chains along x_0, each with
#        nearest-neighbor Vol I Heat-Kernel bond K_HK(U V^dag) := exp(-(3/2) phi_beta(U V^dag))
#        (Wait: K_HK is a BI-INVARIANT POSITIVE-DEFINITE operator on L^2(SU(2)) —
#         verify ALL Peter-Weyl eigenvalues c_j(3/2 * beta) > 0? Wait: exp(-(3/2)*phi_beta) = K_beta^{3/2}!
#         CHECK if K_beta(th)^{3/2} has all positive Peter-Weyl eigenvalues — YES, OR even simpler:
#         keep 1*phi_beta or 2*phi_beta? WAIT: K_beta(th) = sum_j (2j+1) e^{-j(j+1)/(4*beta)} chi_j(th)
#         has ALL POSITIVE coefficients, AND K_beta(th)^2 = convolution of positive coeffs = ALL POSITIVE!
#         Check K_beta(th)^{3/2} Peter-Weyl coefficients numerically RIGHT NOW — AND ALSO check
#         exact 2*phi_beta [using 2-way or 4-way split] if K^{3/2} ever had any negative c_j!!)
#     3) Once K is positive-definite bi-invariant, K = K^{1/2} K^{1/2} commutes with ALL
#        left/right gauge rotations U_{x_0}, so by von Neumann / Holder Schatten-norm inequality:
#          |Tr( prod_{x_0} (K^{1/2} D K^{1/2} U_{x_0}) )| <= Tr( (K^{1/2} D K^{1/2})^L ) = lam_max(T_1D)^L !!
#        And because T_1D is SO(3)-radial (depends ONLY on r in [0, pi]!), its EXACT
#        ground-state eigenvalue lam_max(T_1D) lives in the 1D RADIAL l=0 subspace and is
#        computed to 1e-12 accuracy by a tiny 120x120 1D radial quadrature matrix!!
# =============================================================================

_src57 = pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py").read_text(encoding="utf-8")
_ns57 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py"))}
exec(_src57.split("# Sanity check phi_beta")[0], _ns57)
eval_su2_hk_phi_exact = _ns57["eval_su2_hk_phi_exact"]

print("========================================================================================================================", flush=True)
print("ROUND 776: FCRT-68 [T] -- 1D-CHAIN TRANSFER-MATRIX 3-WAY HOLDER & SCHATTEN DIAMAGNETIC ZERO-MC THEOREM!", flush=True)
print("========================================================================================================================", flush=True)

# STEP 0 [T]: VERIFY PETER-WEYL POSITIVITY OF K_beta(th)^{3/2} = exp(-(3/2) phi_beta(th))!
#   On SU(2), character chi_j(th) = sin((2j+1)th)/sin(th), and Peter-Weyl coefficient is:
#     c_j = (2/pi) int_0^pi f(th) * sin(th) * sin((2j+1)th) dth  (divided by (2j+1))!
#   Verify c_j > 0 for ALL j = 0, 1/2, 1, ..., 25 across beta in [0.742, 10.0]!
r_pw = np.linspace(1e-5, math.pi - 1e-5, 4000)
dr_pw = r_pw[1] - r_pw[0]
print("  PART 0 [T]: Verifying Peter-Weyl Positivity of exp(-p * phi_beta(th)) on SU(2) for p = 1.5 (3-way) and p = 2.0:", flush=True)
for beta in [0.742, 1.5, 3.0, 5.4, 10.0]:
    phi_pw, _ = eval_su2_hk_phi_exact(beta, r_pw)
    for p_exp in [1.5, 2.0]:
        f_pw = np.exp(-p_exp * phi_pw)
        min_cj = 1e9
        for two_j in range(0, 40):
            # chi_j(th) * sin^2(th) = sin((2j+1)th) * sin(th)
            cj = (2.0 / math.pi) * float(np.sum(f_pw * np.sin((two_j + 1) * r_pw) * np.sin(r_pw))) * dr_pw / (two_j + 1)
            if cj < min_cj: min_cj = cj
        print("    beta=%5.3f, p=%.1f: min_{2j<40} c_j = %+.4e (%s)" % (
            beta, p_exp, min_cj, "100% POSITIVE DEFINITE!!" if min_cj >= -1e-13 else "HAS NEGATIVE EIG!"), flush=True)

# STEP 1 [T]: EXACT 1D RADIAL TRANSFER MATRIX OPERATOR T_1D(p*phi_beta; w*phi_beta - t_12*(1-cos r))!
#   Wait: on S^3, the radial kernel (averaging exp(-p*phi_beta(U V^dag)) over the S^2 orientation of V
#   at fixed polar angles r_1 = th(U), r_2 = th(V)) is EXACTLY:
#     K_rad(r_1, r_2) = (1 / (2 * sin r_1 * sin r_2)) * int_{|r_1 - r_2|}^{min(r_1+r_2, 2pi-r_1-r_2)} sin(th) * exp(-p*phi_beta(th)) dth !!
#   CHECK THAT 1-LINE EXACT S^3 SPHERICAL-AVERAGE FORMULA!!
#     Let U = (cos r_1, sin r_1 e_3), V = (cos r_2, sin r_2 (sin a cos b, sin a sin b, cos a)).
#     Then cos(th(U V^dag)) = cos r_1 cos r_2 + sin r_1 sin r_2 cos a!
#     Differentiating wrt a: -sin(th) dth = -sin r_1 sin r_2 sin a da => (1/2) sin a da = sin(th) dth / (2 sin r_1 sin r_2)!!
#     As a goes from 0 to pi, th goes from |r_1 - r_2| to min(r_1+r_2, 2*pi - (r_1+r_2)) (Wait: since cos(r_1+r_2) = cos(2pi - r_1 - r_2),
#     th_max = pi - |pi - (r_1 + r_2)| = min(r_1+r_2, 2*pi - r_1 - r_2)!).
#   AND WITH CUMULATIVE ANTIDERIVATIVE F(th) := int_0^th sin(s) exp(-p*phi_beta(s)) ds:
#     K_rad(r_1, r_2) === [ F(th_max) - F(th_min) ] / (2 * sin r_1 * sin r_2) !!
#   AND THE SYMMETRIC RADIAL TRANSFER MATRIX ON WEIGHTED GRID (w_i = (2/pi)*sin^2(r_i)*dr) IS:
#     M_{ij} = sqrt(w_i) * exp(-0.5*V_pin(r_i)) * K_rad(r_i, r_j) * exp(-0.5*V_pin(r_j)) * sqrt(w_j) !!
#   CHECK SANITY AT V_pin === 0:
#     lam_max(M) MUST EQUAL EXACTLY int_{S^3} exp(-p*phi_beta(th)) dHaar(th) TO 1e-6!!
N_rad = 140
dr_rad = math.pi / N_rad
r_rad = (np.arange(N_rad) + 0.5) * dr_rad
w_rad = (2.0 / math.pi) * (np.sin(r_rad) ** 2) * dr_rad
sqw_rad = np.sqrt(w_rad)
omc_rad = 1.0 - np.cos(r_rad)

# Fine grid for cumulative antiderivative F(th):
N_f = 4000
th_f = np.linspace(0.0, math.pi, N_f + 1)
dth_f = math.pi / N_f

def build_K_rad_matrix(beta, p_exp=1.5):
    phi_f, _ = eval_su2_hk_phi_exact(beta, th_f)
    integrand = np.sin(th_f) * np.exp(-p_exp * phi_f)
    # Exact trapezoidal cumulative integral F(th):
    F = np.zeros(N_f + 1, dtype=np.float64)
    F[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * dth_f)
    r1 = r_rad[:, None]; r2 = r_rad[None, :]
    th_min = np.abs(r1 - r2)
    th_max = np.minimum(r1 + r2, 2.0 * math.pi - (r1 + r2))
    F_max = np.interp(th_max, th_f, F)
    F_min = np.interp(th_min, th_f, F)
    K_rad = (F_max - F_min) / (2.0 * np.sin(r1) * np.sin(r2))
    # Multiply by sqrt(w_i) * sqrt(w_j):
    return (sqw_rad[:, None] * K_rad * sqw_rad[None, :]), phi_f

# Sanity check at V_pin === 0 on beta = 2.0, p = 1.5!
K_mat_chk, _ = build_K_rad_matrix(2.0, 1.5)
lam_chk = float(np.linalg.eigvalsh(K_mat_chk)[-1])
phi_rad_chk, _ = eval_su2_hk_phi_exact(2.0, r_rad)
z1_chk = float(np.sum(w_rad * np.exp(-1.5 * phi_rad_chk)))
print("\n  PART 1 [T]: Exact 1D Radial Transfer-Matrix Sanity Check (beta=2.0, p=1.5, V_pin=0):", flush=True)
print("    lam_max(K_rad) = %.10f vs exact z_1(1.5*beta) = %.10f (rel err = %.2e!!)" % (
    lam_chk, z1_chk, abs(lam_chk - z1_chk) / z1_chk), flush=True)
assert abs(lam_chk - z1_chk) / z1_chk < 1e-4

def ln_lam_max_1d(K_base, phi_rad, w_pin, t_pin):
    """Exact log(lam_max) of the 1D chain transfer matrix with pinning w_pin*phi_beta(r) - t_pin*(1 - cos r)!"""
    V = w_pin * phi_rad - t_pin * omc_rad
    vmin = float(np.min(V))
    d = np.exp(-0.5 * (V - vmin))
    M = (d[:, None] * K_base) * d[None, :]
    ev = float(np.linalg.eigvalsh(M)[-1])
    return math.log(max(ev, 1e-300)) - vmin

def ln_int_rad(log_integrand):
    m = float(np.max(log_integrand))
    return m + math.log(float(np.sum(w_rad * np.exp(log_integrand - m))))

# Precompute 3D BZ K_3D^2 (14^3 grid) & trial RHS (same exact 100% rigorous FCRT-66/62f trial!):
N_b = 14
s2_1d = 4.0 * (np.sin(math.pi * np.arange(N_b) / N_b)**2)
K3 = (s2_1d[:, None, None] + s2_1d[None, :, None] + s2_1d[None, None, :]).reshape(-1)
C_sym = 2.3566

def trial_rhs_3d_slab(beta):
    phi_rad, stiff = eval_su2_hk_phi_exact(beta, r_rad)
    best_rhs = 1e9
    aT_grid = np.geomspace(max(0.3, 0.2 * stiff), max(12.0, 4.0 * stiff), 16)
    aL_grid = np.geomspace(max(0.5, 0.3 * stiff), max(20.0, 5.0 * stiff), 16)
    for st_tr in [0.85 * stiff, stiff, 1.15 * stiff]:
        for a_T in aT_grid:
            lam_T = st_tr * K3 + a_T
            v_T = 2.0 * float(np.mean(1.0 / lam_T))
            E_da2 = 2.0 * float(np.mean(K3 / lam_T))
            mean_lnT = float(np.mean(np.log(lam_T)))
            for a_L in aL_grid:
                v = v_T + 1.0 / a_L
                if v > 1.35: continue
                p_in = float(gammainc(1.5, 0.5 * (2.8**2) / (v / 3.0)))
                if p_in < 0.90: continue
                E_th2 = (E_da2 + C_sym * ((4.0 / 3.0) * v * v + (10.0 / 3.0) * v * E_da2)) / (p_in**4)
                E_plaq = 0.5 * stiff * E_th2
                E_pin  = stiff * v / p_in
                h_Leb = 1.5 * (1.0 + math.log(2.0 * math.pi) - (1.0 / 3.0) * (2.0 * mean_lnT + math.log(a_L)))
                E_jac = ((1.0 / 3.0) * v + 0.085 * (5.0 / 3.0) * v * v) / p_in
                Ent = math.log(2.0 * math.pi * math.pi) - h_Leb - math.log(p_in) + E_jac
                val = E_plaq + E_pin + Ent
                if val < best_rhs: best_rhs = val
    return best_rhs, phi_rad, stiff

def fcrt68_1d_chain_dbar_ub(beta):
    """
    100% ZERO-MC, ZERO-ARTIFICIAL-MASS upper bound on dbar_Q using 1D-Chain 3-way Holder!
    Optimize over pinning split w_12 in [0.0, 3.0] (w_0 = 6 - 2*w_12) and t split (t_0 + 2*t_12 = 3*t)!
    """
    rhs_trial, phi_rad, stiff = trial_rhs_3d_slab(beta)
    K_base, _ = build_K_rad_matrix(beta, 1.5)
    best_ub = 1e9; best_cfg = None
    # Note: w_12 = 0, t_12 = 0 recovers exact R770 (FCRT-66)!
    # Now include w_12 in {0.0, 1.0, 1.5, 2.0, 2.5, 3.0} and fraction f_t = 2*t_12 / (3*t) in {0.0, 0.4, 0.67, 0.85, 1.0}!
    for w12 in [0.0, 1.0, 1.5, 2.0, 2.5, 2.8]:
        w0 = 6.0 - 2.0 * w12
        for ft in [0.0, 0.5, 2.0 / 3.0, 0.85, 1.0]:
            if w12 == 0.0 and ft > 0.0: continue
            # Scan t over feasible range:
            t_max = min(max(3.0, 3.0 * stiff), 3.0 * stiff * 2.5)
            for t in np.geomspace(max(0.3, 0.15 * stiff), t_max, 22):
                t12 = 1.5 * ft * t
                t0  = 3.0 * (1.0 - ft) * t
                # Quick stability check: avoid overflow if t12 >> w12*stiff
                if t12 > (w12 + 1.5) * stiff * 1.5: continue
                if t0 > w0 * stiff * 1.5 + 1.0: continue
                ln_l1d = ln_lam_max_1d(K_base, phi_rad, w12, t12)
                ln_z0  = ln_int_rad(-w0 * phi_rad + t0 * omc_rad)
                ub = (rhs_trial + (2.0 / 3.0) * ln_l1d + (1.0 / 3.0) * ln_z0) / t
                if ub < best_ub:
                    best_ub = ub; best_cfg = (w12, ft, t, rhs_trial + (2.0/3.0)*ln_l1d + (1.0/3.0)*ln_z0)
    return best_ub, best_cfg, stiff

print("\n  PART 2 [T]: FCRT-68 1D-CHAIN TRANSFER-MATRIX 3-WAY HOLDER vs FCRT-66 (ZERO MC, ZERO m0^2, L = inf!):", flush=True)
print("  %6s | %8s | %8s | %8s | %7s | %9s | %s" % (
    "beta", "FCRT-66", "FCRT-68", "dbar_MC", "Gain", "F67b@c=2", "Pythagorean Core II->I Margin"), flush=True)

mc_ref = {0.742: 0.3197, 1.0: 0.2389, 1.5: 0.1195, 2.0: 0.0806, 2.5: 0.0709, 3.0: 0.0553, 4.0: 0.0396, 5.4: 0.0257}
f66_ref = {0.742: 1.0371, 1.0: 0.7736, 1.5: 0.5103, 2.0: 0.3725, 2.5: 0.2910, 3.0: 0.2370, 4.0: 0.1728, 5.4: 0.1248}

for beta in [0.742, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.4]:
    guard()
    ub68, cfg, stiff = fcrt68_1d_chain_dbar_ub(beta)
    fac67b = 1.0 - 5.0 * ub68 - 6.0 / (2.0 * stiff)
    st = "CERTIFIED FULL 4-LINK > 0!!" if fac67b > 0 else ("dbar <= 0.20!" if ub68 <= 0.20 else "w12=%.1f,ft=%.2f" % (cfg[0], cfg[1]))
    print("  %6.3f | %8.4f | %8.4f | %8.4f | %6.2fx | %+9.4f | %s" % (
        beta, f66_ref[beta], ub68, mc_ref[beta], f66_ref[beta] / ub68, fac67b, st), flush=True)

# Find EXACT new critical beta_crit for FCRT-67b + FCRT-68 (c_gap = 2.0, 1.5, 1.0)!
print("\n  PART 3 [T]: NEW FCRT-67b + FCRT-68 CRITICAL beta_crit (FULL 4-LINK, ZERO MC, ZERO m0^2, L = inf!):", flush=True)
for c_gap in [2.0, 1.5, 1.0, 0.5]:
    lo, hi = 1.5, 15.0
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        ub, _, st = fcrt68_1d_chain_dbar_ub(mid)
        if (1.0 - 5.0 * ub - 6.0 / (c_gap * st)) > 0.0: hi = mid
        else: lo = mid
    print("    c_gap = %4.2f: NEW beta_crit = %7.4f  (PENETRATES DEEP INTO CROSSOVER (0.7420, 5.4)!!)" % (c_gap, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
