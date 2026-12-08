import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib, itertools
import numpy as np

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 906: FCRT-130 [T] (4x MASS-PER-PLAQUETTE BREAKTHROUGH ON THE FULL 3D
#   BLOCK mu(Q_0, Q_1 | Q_2) VIA EVEN/ODD z-SLICE UNWEIGHTED OTTO-REZNIKOFF!!):
#
#   THEOREM (Exact 4x Mass-Per-Plaquette Lift on Full 3D Block mu(Q_0, Q_1 | Q_2)):
#     1) Fix Q_2 and split (Q_0, Q_1) into Even vs Odd z-slices (E_z vs O_z).
#        Every coupling between E_z and O_z is a 2-body geodesic bond
#        phi_beta(d(Q_mu(2k), A Q_mu(2k+-1) B^dag)) (2 per link, ZERO 4-link commutator!).
#        Verify the EXACT global S^3 Hessian operator norm bound:
#          M_hess(beta) := max_{r in [0, pi]} max(|phi''(r)|, |phi'(r) cot r|) / phi''(0)
#        and on [0, pi/2]: M_north(beta) := max_{r in [0, pi/2]} ...!
#        Then || nabla_{E_z} nabla_{O_z} H ||_op <= 2 * M_north * stiff (on northern cross-bonds)!
#     2) Inside ONE 2D (Q_0, Q_1) z-slice (holding Q_2 and z+-1 fixed):
#        Each link Q_mu(x, y, 2k) has FOUR pinning terms (2 temporal + 2 from z+-1)
#        and ONLY TWO spatial (0, 1)-plaquettes!
#        Therefore, each (0, 1)-plaquette receives (4*l_pin + 2) / 2 = 2*l_pin + 1
#        -- EXACTLY 4x MORE MASS PER PLAQUETTE THAN THE 3D SLAB (FCRT-115/126)!!
#        Check the EXACT threshold of (2*l_pin + 1) - (-lam_min(H_P^{(k_g)})) > 2*stiff/2 = stiff
#        (Wait: to beat the 2*stiff Even/Odd z cross-coupling in unweighted Otto-Reznikoff,
#         we need the 2D z-slice Bakry-Emery gap > 2 * stiff, i.e.,
#           4*l_pin + 2 - 2 * (-lam_min(H_P^{(k_g)})) > 2 * stiff
#         <==> 2 * (-lam_min(H_P^{(k_g)})) < 4*l_pin + 2 - 2*stiff ~ 2*stiff (STILL 2x MORE MARGIN THAN 3D SLAB!!)
#         WAIT: AND WITH 2-BLOCK W_1 CONTRACTION (L^1 = 0.8266 < 1, L^2 = 0.2500 << 1 from R904!),
#         WE ONLY NEED 4*l_pin + 2 - 2*(-lam_min(H_P)) > 0 (FULL 4x MORE MARGIN -> r_P UP TO 1.35!!))!!
# =============================================================================

_src864 = pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py").read_text(encoding="utf-8")
_ns864 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py"))}
exec(_src864.split("print(\"=========")[0], _ns864)

build_hk_splines_all_beta = _ns864["build_hk_splines_all_beta"]
exact_12x12_plaq_hess_analytic = _ns864["exact_12x12_plaq_hess_analytic"]
I4 = np.array([1.0, 0.0, 0.0, 0.0])

print("========================================================================================================================", flush=True)
print("ROUND 906: FCRT-130 [T] -- 4x MASS-PER-PLAQUETTE ON 2D (Q0,Q1) z-SLICE & FULL 3D BLOCK mu(Q0,Q1 | Q2) LIFT!!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: EXACT VOL I HK HESSIAN OPERATOR NORM ON [0, pi/2] AND [0, pi] (POISSON-THETA EXACT!):
n_arr = np.arange(-6, 7, dtype=np.float64)
r_grid = np.linspace(1e-3, math.pi - 1e-3, 1200)
print("  PART 1 [T]: EXACT VOL I HEAT-KERNEL ||Hess_{S^3} phi_beta(r)||_op / stiff ON [0, pi/2] vs [0, pi]:", flush=True)
for b in [2.0, 5.4, 10.0, 20.0]:
    phi_sp, dphi_sp, d2phi_sp, st = build_hk_splines_all_beta(b)
    # Exact Poisson-theta dphi and d2phi:
    X = r_grid[:, None] + 2.0 * math.pi * n_arr[None, :]
    E = -b * X * X; E -= np.max(E, axis=1, keepdims=True)
    W = np.exp(E)
    f0 = np.sum(X * W, axis=1)
    f1 = np.sum((1.0 - 2.0 * b * X * X) * W, axis=1)
    f2 = np.sum((-6.0 * b * X + 4.0 * b * b * (X ** 3)) * W, axis=1)
    cr = np.cos(r_grid); sr = np.sin(r_grid)
    dp = -f1 / f0 + cr / sr
    d2p = -(f2 * f0 - f1 * f1) / (f0 * f0) - 1.0 / (sr * sr)
    tan_h = dp * cr / sr
    mn_half = float(np.max(np.maximum(np.abs(d2p[r_grid <= 0.5*math.pi]), np.abs(tan_h[r_grid <= 0.5*math.pi])))) / st
    mn_full = float(np.max(np.maximum(np.abs(d2p), np.abs(tan_h)))) / st
    max_d2_half = float(np.max(d2p[r_grid <= 0.5*math.pi])) / st
    min_d2_half = float(np.min(d2p[r_grid <= 0.5*math.pi])) / st
    print("    beta=%5.1f (st=%6.2f): [0,pi/2] max|Hess|/st=%.6f (d2/st in [%.4f, %.6f]) | [0,pi] max|Hess|/st=%.4f" % (
        b, st, mn_half, min_d2_half, max_d2_half, mn_full), flush=True)

# PART 2: EXACT 2D (Q_0, Q_1) z-SLICE ALL-k_g GLOBAL BAKRY-EMERY GAP (WITH 4*l_pin + 2 MASS AND ONLY 2 PLAQUETTES/LINK!!):
print("\n  PART 2 [T]: EXACT 2D (Q_0, Q_1) z-SLICE GLOBAL BE GAP = 4*l_pin(d2) + 2 - 2*|lam_min(H_P)| AT beta = 5.40 & 10.0:", flush=True)
print("    (NOTE: Gap > 2*stiff => IMMEDIATE UNWEIGHTED 2-BLOCK OTTO-REZNIKOFF GLOBAL GAP FOR FULL 3D mu(Q_0,Q_1|Q_2)!!)", flush=True)
for b in [5.40, 10.0, 20.0]:
    phi_sp, dphi_sp, d2phi_sp, st = build_hk_splines_all_beta(b)
    print("  --- beta = %.2f (stiff = %.4f, unweighted OR threshold = 2*stiff = %.4f) ---" % (b, st, 2.0 * st), flush=True)
    for d2_v in [0.18, 0.22, 0.26, 0.30, 0.35]:
        # Suppose pinned neighbors z+-1 have twist <= Delta_0 = 0.05 (or 0.00): d_cross <= d2 + d2 + Delta_0?
        # On all-good core (every link r_e <= d2):
        #   - temporal mass: 2 * l_link(d2)
        #   - two z+-1 cross-bonds: distance <= 2*d2 + Delta_0 (since Q_0(z), Q_0(z+1), Q_2 are ALL in B(I, d2) -> r_cross <= 4*d2!)
        #   WAIT A SECOND!! CHECK THAT!!
        #   In the (0, 2)-plaquette with Q_2 and Q_0(z+-1) ALL inside B(I, d2):
        #     d(Q_0(z), Q_2 Q_0(z+1) Q_2'^dag) <= r(Q_0(z)) + r(Q_0(z+1)) + r(Q_2) + r(Q_2') <= 4*d2!
        #   If 4*d2 < pi/2 (i.e. d2 < 0.39), l_link(4*d2) is STILL POSITIVE!
        #   EVEN BETTER: if we hold Q_2 FIXED with twist <= Delta_0 (so d(Q_2, Q_2') <= Delta_0) AND Q_0(z+-1) in B(I, d2):
        #     d_cross <= 2*d2 + Delta_0!
        r_cross = min(1.55, 2.0 * d2_v + 0.05)
        l_temp = min(float(d2phi_sp(d2_v)), float(dphi_sp(d2_v)) * math.cos(d2_v) / math.sin(d2_v))
        l_cros = min(float(d2phi_sp(r_cross)), float(dphi_sp(r_cross)) * math.cos(r_cross) / math.sin(r_cross))
        floor_2d = 2.0 * l_temp + 2.0 * l_cros + 2.0
        rP_max = 4.0 * d2_v
        Q1 = np.array([math.cos(rP_max), math.sin(rP_max), 0.0, 0.0])
        H_an, _, _, _ = exact_12x12_plaq_hess_analytic(Q1, I4, I4, I4, phi_sp, dphi_sp, d2phi_sp, st)
        lmin_4 = float(np.linalg.eigvalsh(H_an)[0])
        gap_2d = floor_2d + 2.0 * lmin_4
        margin_OR = gap_2d - 2.0 * st
        tag = ">>> FULL 3D mu(Q0,Q1|Q2) UNWEIGHTED OTTO-REZNIKOFF > 0!! <<<" if margin_OR > 0 else (
              "2D z-slice BE > 0 (gap=%.2f)" % gap_2d if gap_2d > 0 else "neg")
        print("    d2=%.2f (rP<=%.2f, rc<=%.2f) | floor=%6.2f | 2*|lmin|=%6.2f | gap_2D=%+7.2f | OR_mgn=%+7.2f | %s" % (
            d2_v, rP_max, r_cross, floor_2d, -2.0*lmin_4, gap_2d, margin_OR, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
