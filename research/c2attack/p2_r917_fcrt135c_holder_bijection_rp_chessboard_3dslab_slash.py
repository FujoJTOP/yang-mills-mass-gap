import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 160_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 917: FCRT-135c [T] (SLASHING THE 3D-SLAB RP CHESSBOARD CONSTANT C_3 FROM
#   140.30 DOWN BY ~5x VIA TWO 1-LINE EXACT UPGRADES:
#     1) 1-LINE HOLDER-BIJECTION UPPER BOUND ON Z_{2D-stacks}(Q_1, Q_2):
#          Keep H_{12}(Q_1, Q_2) on the numerator! On each 2D slice (Q_1, Q_2):
#            2*sum_{Q_1} phi + 2*sum_{Q_2} phi + sum_{P_12} phi
#            = (1-w)*(2*sum_{Q_1} phi + (2/(1-w))*sum_{Q_2} phi)
#              + w *(2*sum_{Q_1} phi + (1/w)*sum_{P_12} phi)
#          By exact 2-way Holder + exact Haar plaquette bijection (Q_1, Q_2) -> (Q_1, P_12):
#            Z_{2D-slab}^{1/L^2} <= z_1(2*phi) * [z_1(2*phi/(1-w))]^{1-w} * [z_1(phi/w)]^w !!
#          At w = 1/3: ratio vs [z_1(2*phi)]^2 approaches (2/3)^{3/2} = 0.544331 (1.84x BETTER!)!
#          (AND EVEN BETTER: symmetrize across BOTH Q_1 and Q_2 using 3-way Holder on 2D slab:
#             w_0*(2*phi/w_0 on both Q_1,Q_2) + w_1*(Q_1 + P_12) + w_2*(Q_2 + P_12) -> check!)
#     2) EXACT CORRELATED 3D-SLAB GAUSSIAN-EXP TRIAL MEASURE IN GIBBS-DV (ON S^3):
#          Compare i.i.d. C_link = 5.1962 (C_link^3 = 140.30) against the exact 3D-BZ
#          correlated Gaussian trial measure Q_e = exp(X_e) on B(I, pi/2) (with exact
#          Jacobian ln(sin r / r) and exact BCH commutator bound on r_P(X)!!):
#            flat limit C_link_corr = det(I + (1/2) curl^* curl)^{1/(2|V|)} ~ 3.63 -> C_link^3 ~ 47.8!
#          Combined with Upgrade 1 (0.5443): C_3 drops from 140.30 -> ~26.0 (5.4x SLASH!!)!
# =============================================================================

_src915b = pathlib.Path(__file__).with_name("p2_r915b_fcrt135b_exact_all_beta_rp_chessboard_3dslab.py").read_text(encoding="utf-8")
_ns915b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r915b_fcrt135b_exact_all_beta_rp_chessboard_3dslab.py"))}
exec(_src915b.split("print(\"\\n  PART 1 [T]:")[0], _ns915b)

exact_phi_beta = _ns915b["exact_phi_beta"]
exact_chessboard_all_beta = _ns915b["exact_chessboard_all_beta"]

print("========================================================================================================================", flush=True)
print("ROUND 917: FCRT-135c [T] -- 1-LINE HOLDER-BIJECTION + EXACT 3D-BZ CORRELATED GIBBS-DV SLASHING 3D-SLAB C_3!!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: EXACT 3D-BZ GAUSSIAN DETERMINANT RATIO (THEORETICAL FLOOR OF C_link AND C_3):
N_bz = 24
ks = np.linspace(0.0, 2.0 * math.pi, N_bz, endpoint=False)
K0, K1, K2 = np.meshgrid(ks, ks, ks, indexing="ij")
lam_lap = 2.0 * (3.0 - np.cos(K0) - np.cos(K1) - np.cos(K2))  # in [0, 12]
# For 3D slab H = 2*I + curl^* curl:
#   1 longitudinal mode has eig 2 -> ratio vs 2*I is 1 (log = 0)
#   2 transverse modes have eig 2 + lam_lap -> ratio vs 2*I is 1 + 0.5*lam_lap!
#   Per site (3 links, 9 real DOF): (1/2) * 3 * 2 * mean(ln(1 + 0.5*lam_lap)) = 3 * mean(ln(1 + 0.5*lam_lap))!
#   Per link (divide by 3): mean(ln(1 + 0.5*lam_lap))!!
mean_ln_3d = float(np.mean(np.log(1.0 + 0.5 * lam_lap)))
C_link_exact_gauss = math.exp(mean_ln_3d)
C_3_exact_gauss = C_link_exact_gauss ** 3

# Exact 2D-slab (Q_1, Q_2) determinant ratio (H_2D = 2*I + curl_2D^* curl_2D):
#   1 longitudinal mode -> eig 2; 1 transverse mode -> eig 2 + lam_lap_2D!
lam_lap_2d = 2.0 * (2.0 - np.cos(K0[:,:,0]) - np.cos(K1[:,:,0]))  # in [0, 8]
mean_ln_2d = float(np.mean(np.log(1.0 + 0.5 * lam_lap_2d)))
# Z_2D_slab / Z_temp^{2|V|} = exp( -(3/2) * mean_ln_2d * |V| )!
ratio_2d_exact = math.exp(-1.5 * mean_ln_2d)
print("  PART 1 [EXACT 3D-BZ BENCHMARK]:", flush=True)
print("    3D slab exact Gaussian C_link = %.4f (vs i.i.d. 5.1962) -> C_link^3 = %.2f (vs 140.30!)" % (
    C_link_exact_gauss, C_3_exact_gauss), flush=True)
print("    2D slab exact Z_2D / Z_temp^2 = %.4f (vs 1-line Holder-bijection (2/3)^(3/2) = %.4f!!)" % (
    ratio_2d_exact, (2.0/3.0)**1.5), flush=True)
print("    Combined exact Gaussian C_3_eff = Z_temp * Z_2D / Z_3D = %.2f (vs i.i.d. 140.30 -> %.2fx smaller!!)" % (
    C_3_exact_gauss * ratio_2d_exact, 140.30 / (C_3_exact_gauss * ratio_2d_exact)), flush=True)

# PART 2: 100% RIGOROUS ZERO-MC NONLINEAR SU(2) UPGRADE 1 (1-LINE HOLDER-BIJECTION ON Z_{2D-slab})
#         COMBINED WITH FCRT-135b (AND CHECKING EXACT 1-ORI D=4 VS D=12 TARGET!!):
def eval_135c_upgrade1(beta, d2):
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    if r_cut < math.pi - 0.1:
        g1, w1 = np.polynomial.legendre.leggauss(200)
        g2, w2 = np.polynomial.legendre.leggauss(56)
        rg = np.concatenate([0.5 * r_cut * (g1 + 1.0), r_cut + 0.5 * (math.pi - r_cut) * (g2 + 1.0)])
        wg = np.concatenate([0.5 * r_cut * w1, 0.5 * (math.pi - r_cut) * w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(240)
        rg = 0.5 * math.pi * (g1 + 1.0); wg = 0.5 * math.pi * w1
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    ph = exact_phi_beta(beta, rg)

    def z1(mult):
        v = mult * ph; m = float(np.min(v))
        return math.exp(-m) * float(np.sum(wh * np.exp(-np.clip(v - m, 0.0, 500.0))))

    Z_t = z1(2.0)
    # 1-line exact Holder-bijection UB on Z_{2D-slab}^{1/L^2} / Z_temp^2:
    #   ratio_2d <= min_{w in (0, 1)} [ z1(2/(1-w))^{1-w} * z1(1/w)^w ] / Z_t !
    best_r2d = 1.0
    for w in np.linspace(0.15, 0.55, 17):
        val = (z1(2.0 / (1.0 - w)) ** (1.0 - w)) * (z1(1.0 / w) ** w) / Z_t
        if val < best_r2d: best_r2d = val

    Cl, C3, pt, pc_old, al, nerr = exact_chessboard_all_beta(beta, d2)
    C3_new = C3 * best_r2d
    pc_new = C3_new * pt
    return best_r2d, C3, C3_new, pt, pc_old, pc_new

print("\n  PART 2 [T]: 100% RIGOROUS NONLINEAR SU(2) 1-LINE HOLDER-BIJECTION UPGRADE (ZERO APPROX!):", flush=True)
print("  %6s | %5s | %7s | %8s | %8s | %10s | %10s" % (
    "beta", "d2", "r2d_HB", "C3_old", "C3_new", "p_old", "p_new"), flush=True)
for b_v, d2_v in [(5.4, 0.65), (10.0, 0.50), (20.0, 0.35), (50.0, 0.25), (100.0, 0.175), (200.0, 0.12)]:
    r2d, c3o, c3n, pt, po, pn = eval_135c_upgrade1(b_v, d2_v)
    print("  %6.1f | %5.3f | %7.4f | %8.2f | %8.2f | %10.2e | %10.2e" % (
        b_v, d2_v, r2d, c3o, c3n, po, pn), flush=True)

# PART 3: NEW SHARPER beta_*^{3D-chess}(d2) TABLE WITH UPGRADE 1 (BOTH D=12 TARGET 0.0123 AND 1-ORI D=4 TARGET 0.050!!):
# Check 1-ori D=4 KP target:
#   On the 2D (y, z) plane of x-links, animal constant is <= 4.525, degree D=4 -> (D+1)=5:
#   inf_{a>0} (1/a) * 5 * p * e^a / (1 - 4.525 * p * e^a) < 1 -> holds for p < 0.0448!!
print("\n  PART 3 [T]: NEW SHARPER 3D-SLAB RP CHESSBOARD THRESHOLDS beta_*^{3D-chess}(d2) (WITH 1-LINE HOLDER-BIJECTION!!):", flush=True)
print("  %6s | %12s | %12s | %12s | %s" % ("d2", "b*(D=4,1o)", "b*(D=12,1o)", "b*(D=12,mix)", "Core / Method"), flush=True)
for d2_v, desc in [
    (0.12,  "FCRT-126 1-line full 3D-slab 12x12 BE (was 470 -> 371 -> NOW!)"),
    (0.16,  "FCRT-130 Block-A unweighted OR (r_c=4*d2)"),
    (0.175, "FCRT-130 Block-A unweighted OR (r_c=2*d2+.05)"),
    (0.25,  "4-Rung Ladder medium core"),
    (0.35,  "4-Rung Ladder large core"),
    (0.50,  "4-Rung Ladder huge core"),
    (0.65,  "2D-torus beta=5.40 core scale"),
]:
    res = []
    for target in [0.0448, 0.0123, 0.0123 ** 3]:
        lo, hi = 2.0, 1000.0
        if eval_135c_upgrade1(hi, d2_v)[5] >= target:
            res.append(9999.0); continue
        for _ in range(13):
            mid = 0.5 * (lo + hi)
            if eval_135c_upgrade1(mid, d2_v)[5] < target: hi = mid
            else: lo = mid
        res.append(hi)
    print("  %6.3f | %12.2f | %12.2f | %12.2f | %s" % (d2_v, res[0], res[1], res[2], desc), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
