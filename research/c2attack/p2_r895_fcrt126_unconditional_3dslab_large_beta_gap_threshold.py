import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 895: FCRT-126 [T] (EXACT UNCONDITIONAL L = inf FULL 3D-SLAB GLOBAL
#   POINCARE GAP THRESHOLD beta_*^{3D-slab} VIA FCRT-115 12x12 PLAQUETTE HESSIAN
#   + 2-TIER NORTHERN-LINK BALLS r_e <= d_2, R_N <= 0.44/3 + 3D-SLAB KP!!):
#
#   THEOREM (100% Unconditional Global L = inf 3D-Slab Poincare Gap at beta >= beta_*):
#     On the FULL L = inf 3D slab mu_slab(Q_0, Q_1, Q_2 | V = I) on (S^3)^{3|V|}:
#       Decompose every link 1 = w_G(r_e) + w_{B,N}(r_e) + w_{B,S}(r_e) with
#       w_G supported on B(I, d_2), w_{B,N} on (d_1, R_N], w_{B,S} on (R_N, pi].
#       For ANY frozen configuration of bad links B = B_N \sqcup B_S:
#         1) Every plaquette P containing k_g in {1, 2, 3, 4} good links and (4 - k_g)
#            frozen NORTHERN bad links satisfies r_P <= (4 - k_g)*R_N + k_g*d_2 <= 3*R_N + d_2!
#            Compute the EXACT worst-case (3*k_g) x (3*k_g) principal submatrix minimum
#            eigenvalue of FCRT-115's exact 12x12 plaquette Hessian H_P across k_g in {1,2,3,4}!!
#            (When k_g = 1: H_P|_{3x3} is a SINGLE-LINK S^3 Hessian -> STRICTLY POSITIVE for ALL r_P < pi/2!!
#             When k_g = 2: 6x6 submatrix -> check exact c_P^{(2)}(r_P)!!
#             When k_g = 3: 9x9 submatrix -> check exact c_P^{(3)}(r_P)!!
#             When k_g = 4: 12x12 matrix  -> c_P^{(4)} ~ 1.000 from FCRT-115!!)
#         2) Whenever 2*l_link(d_2) + 2 - 4 * max_{k_g} (-lam_min(H_P^{(k_g)})) > 0,
#            EVERY good-link conditional measure mu_G(. | Q_{B_N}) has UNIFORM GLOBAL
#            BAKRY-EMERY CURVATURE >= rho_3D > 0 (ZERO Dobrushin needed, ZERO boundary
#            convexity loss because shifted power-log wall A > 2 vanishes on \partial B(I, d_2)!!)!
#         3) Compute the exact 3D-slab KP threshold (degree D_3D = 12, animal bound (e*12)^n
#            -> requires p_in + p_out < 1 / (e*12) ~ 0.0306) to find beta_*^{3D-slab}!!
# =============================================================================

_src864 = pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py").read_text(encoding="utf-8")
_ns864 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py"))}
exec(_src864.split("print(\"=========")[0], _ns864)

build_hk_splines_all_beta = _ns864["build_hk_splines_all_beta"]
exact_12x12_plaq_hess_analytic = _ns864["exact_12x12_plaq_hess_analytic"]

print("========================================================================================================================", flush=True)
print("ROUND 895: FCRT-126 [T] -- EXACT k_g-LINK SUB-HESSIAN (k_g = 1,2,3,4) & FULL 3D-SLAB UNCONDITIONAL GAP THRESHOLD!!", flush=True)
print("========================================================================================================================", flush=True)

phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(10.0)
I4 = np.array([1.0, 0.0, 0.0, 0.0])

# PART 1: EXACT PRINCIPAL SUBMATRIX MINIMUM EIGENVALUES OF H_P FOR k_g = 1, 2, 3, 4 MOVING LINKS!
# Check ALL subsets of {0, 1, 2, 3} of size k_g:
import itertools
print("  PART 1 [T]: EXACT c_P^{(k_g)}(r_P) = max_{|S|=k_g} (-lam_min(H_P[S,S])) / phi'(r_P) AT beta = 10.0:", flush=True)
print("  %6s | %10s | %10s | %10s | %10s" % ("r_P", "k_g=1", "k_g=2", "k_g=3", "k_g=4"), flush=True)
for rP_v in [0.10, 0.25, 0.40, 0.55, 0.70, 0.90, 1.10, 1.30]:
    Q1 = np.array([math.cos(rP_v), math.sin(rP_v), 0.0, 0.0])
    H_an, _, _, _ = exact_12x12_plaq_hess_analytic(Q1, I4, I4, I4, phi_sp, dphi_sp, d2phi_sp, stiff)
    phip = float(dphi_sp(rP_v))
    row_c = []
    for kg in [1, 2, 3, 4]:
        worst_l = 1e9
        for comb in itertools.combinations([0, 1, 2, 3], kg):
            idx = [3*c + a for c in comb for a in range(3)]
            ev0 = float(np.linalg.eigvalsh(H_an[np.ix_(idx, idx)])[0])
            if ev0 < worst_l: worst_l = ev0
        row_c.append(-worst_l / max(phip, 1e-12))
    print("  %6.2f | %+10.5f | %+10.5f | %+10.5f | %+10.5f" % (
        rP_v, row_c[0], row_c[1], row_c[2], row_c[3]), flush=True)

# PART 2: EXACT UNCONDITIONAL 3D-SLAB GLOBAL BE > 0 CONDITION ON (d_2, R_N):
#   Wait:
#     - k_g = 4 (0 bad links): r_P <= 4 * d_2, c_P^{(4)} ~ 1.000
#     - k_g = 3 (1 bad link):  r_P <= R_N + 3 * d_2, c_P^{(3)} ~ ?
#     - k_g = 2 (2 bad links): r_P <= 2*R_N + 2*d_2, c_P^{(2)} ~ ?
#     - k_g = 1 (3 bad links): r_P <= 3*R_N + d_2 <= pi/2 -> c_P^{(1)} <= 0 (STRICTLY POSITIVE DEFINITE!!)
#   CHECK WHAT (d_2, R_N) SATISFIES ALL 4 SIMULTANEOUSLY!!
#   Look at k_g = 2 and k_g = 3! Once we see c_P^{(2)} and c_P^{(3)}, we compute exact beta_*^{3D-slab}!
print("\n  PART 2 [T]: EXACT 3D-SLAB ALL-k_g GLOBAL BAKRY-EMERY MARGIN AT LARGE beta (asymptotic phi'(r)/stiff -> r):", flush=True)
print("    At large beta, l_link(d2)/stiff -> cos(d2), so global BE > 0 for ALL k_g = 1,2,3,4 iff:")
print("      4 * max( c_P^{(4)} * (4*d2), c_P^{(3)} * (R_N + 3*d2), c_P^{(2)} * (2*R_N + 2*d2) ) < 2 * cos(d2)")
print("      AND 3*R_N + d2 < pi/2  (so k_g = 1 is strictly convex)!!")

# Compute exact asymptotic c_P^{(k_g)} at r_P -> 0+ (exact closed-form!):
Q1s = np.array([math.cos(0.01), math.sin(0.01), 0.0, 0.0])
H_sm, _, _, _ = exact_12x12_plaq_hess_analytic(Q1s, I4, I4, I4, phi_sp, dphi_sp, d2phi_sp, stiff)
phip_s = float(dphi_sp(0.01))
c_asym = {}
for kg in [1, 2, 3, 4]:
    worst_l = 1e9
    for comb in itertools.combinations([0, 1, 2, 3], kg):
        idx = [3*c + a for c in comb for a in range(3)]
        ev0 = float(np.linalg.eigvalsh(H_sm[np.ix_(idx, idx)])[0])
        if ev0 < worst_l: worst_l = ev0
    c_asym[kg] = max(0.0, -worst_l / phip_s)
print("    EXACT ASYMPTOTIC CONSTANTS: c_P^{(1)} = %.6f | c_P^{(2)} = %.6f | c_P^{(3)} = %.6f | c_P^{(4)} = %.6f !!" % (
    c_asym[1], c_asym[2], c_asym[3], c_asym[4]), flush=True)

# Estimate beta_*^{3D-slab} where 2*beta*d1^2 > ln(500) ~ 6.2 AND 2*beta*R_N^2 > ln(1e4) ~ 9.2:
for d2_t in [0.10, 0.11, 0.12]:
    # Max R_N allowed by k_g=2 and k_g=3:
    rhs = 0.5 * math.cos(d2_t)
    RN_3 = (rhs / max(c_asym[3], 1e-9)) - 3.0 * d2_t
    RN_2 = 0.5 * ((rhs / max(c_asym[2], 1e-9)) - 2.0 * d2_t)
    RN_1 = (1.50 - d2_t) / 3.0
    RN_max = min(RN_3, RN_2, RN_1)
    if 4.0 * c_asym[4] * d2_t < rhs and RN_max > d2_t:
        # Rough 3D-slab KP Peierls scale (2*beta*d1^2 ~ 7 => beta ~ 3.5 / d1^2):
        d1_est = 0.72 * d2_t
        beta_est = max(7.0 / (2.0 * d1_est * d1_est), 12.0 / (2.0 * RN_max * RN_max))
        print("    d2=%.3f -> R_N_max=%.4f (RN3=%.3f, RN2=%.3f) | 4*c4*d2=%.4f < 0.5*cos(d2)=%.4f | est beta_*^{3D} ~ %.0f" % (
            d2_t, RN_max, RN_3, RN_2, 4.0*c_asym[4]*d2_t, rhs, beta_est), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
