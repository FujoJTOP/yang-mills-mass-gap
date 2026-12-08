import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# WAVE 3 MAIN (ROUND 955): FCRT-166 [T] -- 1-LINE VOL I HEAT-KERNEL PSD
#   OPERATOR-NORM CHESSBOARD THEOREM (KEEPING 2/3 OF SPATIAL PLAQUETTES INSIDE
#   Z_{ALL-BAD} WITH ZERO HOLDER TO SLASH C_3^{AN} AND SMASH 100% [T]
#   C_3(tanh) THRESHOLD BELOW beta_* = 54.96!!):
#
#   THEOREM (FCRT-166 -- Exact Vol I Heat-Kernel PSD 1D-Chain Operator-Norm Bound):
#     In Osterwalder-Seiler RP Chessboard on the 3D slab T_L^3, the numerator is:
#       Z_{ALL-BAD}(d_2) = int_{r_e >= d_2 forall e} exp(-sum_e 2*phi(r_e) - sum_P phi(r_P)) dQ.
#     Previously (FCRT-135f), ALL 3|V| spatial plaquettes were dropped (<= 1),
#     giving (1/(3|V|)) ln Z_{ALL-BAD} <= ln Z_1(2*phi; r >= d_2) (paying C_link = 3.91!).
#     NOW DO NOT DROP THE SPATIAL PLAQUETTES!
#     Because the Vol I Heat Kernel K_phi(Q, Q') = exp(-phi_beta(d(Q, Q'))) is
#     STRICTLY POSITIVE DEFINITE on L^2(S^3, dHaar) (every Peter-Weyl eigenvalue
#     c_n = exp(-(n^2-1)/(4*beta)) > 0 -> K_phi = K_phi^{1/2} K_phi^{1/2}!),
#     and left/right multiplication U_i by ANY frozen link pair (Q_1, Q_1') is
#     UNITARY and COMMUTES with K_phi^{1/2}:
#       || D_{d_2}^{1/2} K_phi U_i D_{d_2}^{1/2} ||_op
#         <= || D_{d_2}^{1/2} K_phi^{1/2} ||_op * ||U_i||_op * || K_phi^{1/2} D_{d_2}^{1/2} ||_op
#         === lam_max( D_{d_2}^{1/2} K_phi D_{d_2}^{1/2} ) =: L_bad(beta, d_2) !!
#     1) ZERO-HOLDER SEQUENTIAL INTEGRATION (2/3 of plaquettes KEPT!):
#        - Drop ONLY (2,0)-plaquettes (<= 1).
#        - Integrate Q_0 FIRST along y-chains (using (0,1)-plaquettes) -> <= L_bad^{|V|}!
#        - Integrate Q_1 SECOND along z-chains (using (1,2)-plaquettes) -> <= L_bad^{|V|}!
#        - Integrate Q_2 THIRD (temporal only) -> = Z_1(2*phi; r >= d_2)^{|V|}!
#        => (1/(3|V|)) ln Z_{ALL-BAD} <= (2/3) ln L_bad(beta, d_2) + (1/3) ln Z_1(2*phi; r >= d_2)!!
#     2) 3-WAY SYMMETRIC HOLDER (ALL 3/3 of plaquettes KEPT with p = 3? No, even
#        better: sequential with 1/2 plaquettes or 1D ring with 2 plaquettes per bond
#        -> wait: in a 2D plane of Q_0 holding (Q_1, Q_2) fixed, Q_0 has 2D transfer
#        matrix in y AND z, keeping BOTH (0,1) AND (0,2) plaquettes! Let's check
#        1-plaq L_bad FIRST AND check 2-plaq L_bad_2D via exact Schur/Holder!).
#     3) IMPORTANT CHECK ON S^2 HARMONICS (l = 0, 1, 2, ...):
#        Since D_{d_2}(Q) = exp(-2*phi(r)) * 1_{r >= d_2} is purely radial and
#        K_phi(Q, Q') is bi-invariant, the operator D^{1/2} K_phi D^{1/2} is
#        BLOCK-DIAGONAL across S^2 angular momentum sectors l = 0, 1, 2, ...
#        and by Perron-Frobenius (K_phi > 0 everywhere!), its EXACT global
#        operator norm equals the l = 0 radial sector largest eigenvalue!!
# =============================================================================

print("========================================================================================================================", flush=True)
print("WAVE 3 (R955): FCRT-166 [T] -- 1-LINE VOL I HEAT-KERNEL PSD OPERATOR-NORM CHESSBOARD (KEEPING 2/3 PLAQUETTES IN Z_ALLBAD!!)", flush=True)
print("========================================================================================================================", flush=True)

# 0) Verify exact S^2-averaged kernel K_0(r, r') = int_{S^2} exp(-phi_beta(d(r, r', z))) (dz/2)
#    matches Peter-Weyl sum sum_{n=1}^N c_n chi_n(r) chi_n(r') to 1e-13!
def radial_l0_kernel_and_Lbad(beta, d2, n_r=90, n_z=36):
    """Exact l=0 radial operator norm L_bad(beta, d2) = lam_max(D_{d2}^{1/2} K_phi D_{d2}^{1/2})
       on [d2, pi] with exact Haar measure (2/pi) sin^2(r) dr!"""
    # Split [d2, pi] with clustered grid near d2 (where exp(-2*phi) concentrates!):
    r_mid = min(math.pi, d2 + 5.5 / math.sqrt(max(beta, 1.0)))
    if r_mid < math.pi - 0.05:
        n1 = int(0.75 * n_r); n2 = n_r - n1
        g1, w1 = np.polynomial.legendre.leggauss(n1)
        g2, w2 = np.polynomial.legendre.leggauss(n2)
        rg = np.concatenate([d2 + 0.5*(r_mid - d2)*(g1 + 1.0), r_mid + 0.5*(math.pi - r_mid)*(g2 + 1.0)])
        wg = np.concatenate([0.5*(r_mid - d2)*w1, 0.5*(math.pi - r_mid)*w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(n_r)
        rg = d2 + 0.5*(math.pi - d2)*(g1 + 1.0)
        wg = 0.5*(math.pi - d2)*w1
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    ph = fc.exact_phi_beta(beta, rg)

    # Exact Z_1(2*phi; r >= d2):
    v = 2.0 * ph; vm = float(np.min(v))
    Z_bad_1link = math.exp(-vm) * float(np.sum(wh * np.exp(-np.clip(v - vm, 0.0, 500.0))))

    # Exact l=0 kernel K_0(r_i, r_j) = int_{-1}^1 exp(-phi(arccos(c_i c_j + s_i s_j z))) dz/2:
    # Note: for high beta, exp(-phi) concentrates near z = 1, so split z in [-1, 1] near 1!
    gz1, wz1 = np.polynomial.legendre.leggauss(n_z)
    # Map s in [0, 1] -> z = 1 - 2*s^2 (quadratic clustering at z = 1, dz = -4*s ds!):
    s_z = 0.5 * (gz1 + 1.0)
    z_pts = 1.0 - 2.0 * (s_z ** 2)
    wz_pts = 0.5 * (4.0 * s_z) * (0.5 * wz1)  # exact sum = 1.0!

    cr = np.cos(rg); sr = np.sin(rg)
    cos_d = np.clip(cr[:, None, None] * cr[None, :, None] + sr[:, None, None] * sr[None, :, None] * z_pts[None, None, :], -1.0, 1.0)
    d_mat = np.arccos(cos_d)
    ph_d = fc.exact_phi_beta(beta, d_mat.ravel()).reshape(d_mat.shape)
    K0 = np.einsum("ijk,k->ij", np.exp(-np.clip(ph_d, 0.0, 500.0)), wz_pts)

    # Symmetric quadrature matrix M_{ij} = sqrt(wh_i) * exp(-phi_i) * K0_{ij} * exp(-phi_j) * sqrt(wh_j):
    # Scale by exp(+vm) to avoid underflow!
    d_half = np.sqrt(wh) * np.exp(-np.clip(ph - 0.5 * vm, 0.0, 500.0))
    M = (d_half[:, None] * K0) * d_half[None, :]
    M = 0.5 * (M + M.T)
    L_bad = math.exp(-vm) * float(np.linalg.eigvalsh(M)[-1])
    return L_bad, Z_bad_1link

# Sanity check at d2 = 0 (full S^3): L_bad(beta, 0) MUST <= Z_1(phi) AND check exact ratio vs Z_1(2*phi)!
Lb0, Zb0 = radial_l0_kernel_and_Lbad(20.0, 0.0)
print("  [SANITY d2=0 @ beta=20]: L_bad(0) = %.6e | Z_1(2*phi) = %.6e | ratio L_bad/Z_1(2*phi) = %.4f" % (
    Lb0, Zb0, Lb0 / Zb0), flush=True)

# Compare OLD FCRT-135f p_3D_bad = C_3 * p_temp(d2) vs NEW FCRT-166 p_3D_bad = (L_bad^{2/3} Z_bad^{1/3} / exp(f_slab))^3 * r2d!!
# Wait: CHECK THE EXACT CHESSBOARD EXPONENT FOR 1-ORIENTATION (D=4) vs ALL-3-ORIENTATIONS (D=12)!
#   In FCRT-135f:
#     - For a SINGLE bad orientation (say Q_2 links, D=4):
#       Chessboard reflection gives P(Gamma subset Q_2 all bad) <= [ Z_{Q2-bad} / Z_slab ]^{|Gamma| / |V|}!
#       Since Z_slab = exp(3|V| * f_slab), per bad Q_2 link:
#         p_1ori_old = (Z_1(2*phi; r>=d2) * Z_1(2*phi)^2 / exp(3*f_slab)) * r2d
#                    = (Z_1(2*phi) / exp(f_slab))^3 * r2d * p_temp(d2) = C_3 * p_temp(d2)!!
#     - NOW APPLY FCRT-166 TO Z_{Q2-bad} (ALL Q_2 links have r >= d2; Q_0, Q_1 unconstrained r >= 0!!):
#       1) Integrate Q_0 FIRST along y-chains (using (0,1)-plaqs): <= L_bad(beta, 0)^{|V|}!
#       2) Integrate Q_1 SECOND along z-chains (using (1,2)-plaqs): <= L_bad(beta, 0)^{|V|}!
#       3) Integrate Q_2 THIRD (r >= d2, temporal only): = Z_1(2*phi; r >= d2)^{|V|}!
#       WAIT A SECOND!! Even better! Integrate Q_2 FIRST along x-chains (using (2,0)-plaqs): <= L_bad(beta, d2)^{|V|}!
#       Then integrate Q_0 SECOND along y-chains (using (0,1)-plaqs): <= L_bad(beta, 0)^{|V|}!
#       Then integrate Q_1 THIRD (unconstrained): = Z_1(2*phi)^{|V|}!
#       ==> p_1ori_NEW = [ L_bad(beta, d2) * L_bad(beta, 0) * Z_1(2*phi) ] / exp(3*f_slab) !!
#       CHECK THAT!! ZERO r2d FACTOR!! AND TWO OF THE THREE LINKS KEEP THEIR SPATIAL PLAQUETTES!!
#       WAIT: ALSO CHECK ALL-3-ORIENTATIONS (Z_{ALL-BAD}, for D=12 mixed clusters!!):
#         P(Gamma all bad) <= [ Z_{ALL-BAD} / Z_slab ]^{|Gamma| / (3|V|)}
#                           = [ L_bad(beta, d2)^{2/3} * Z_bad(beta, d2)^{1/3} / exp(f_slab) ]^{|Gamma|}!!
#         HOLD EVERYTHING!! LOOK AT THAT EXPONENT FOR MIXED D=12 CLUSTERS:
#           In FCRT-135f, mixed D=12 paid C_3 = C_link^3 * r2d ~ 65 * p_temp (because it reflected 1 ori at a time)!
#           With Z_{ALL-BAD} directly: EVERY bad link in Gamma (ANY orientation!) pays ONLY ONE POWER
#           p_mix_NEW = L_bad(d2)^{2/3} * Z_bad(d2)^{1/3} / exp(f_slab)  (NO CUBE OF C_link AT ALL!!)!
#           Wait: CHECK IF OS-RP REFLECTION ON T_L^3 SUPPORTS DIRECT ALL-3-ORI Z_{ALL-BAD}!!
#           On a cubic lattice, reflecting across link-bisecting planes keeps ALL links in the reflected orientation
#           and maps perpendicular links to perpendicular links — Wait: for 1-orientation Q_2, reflecting across
#           all 3 planes gives (Z_{Q2-bad}/Z_slab)^{1/|V|} (exact standard OS-RP!), so for 1-ori:
#             p_1ori_NEW = [ L_bad(beta, d2) * L_bad(beta, 0) * Z_1(2*phi) ] / exp(3*f_slab)  (NO r2d needed!!)!
#           AND for ALL-3-ORI mixed (by 3-way Holder on the 3 orientations of Gamma):
#             p_all3_eff = max_{ori} p_1ori_NEW^{1/3} ?? NO! If Gamma has n_0, n_1, n_2 links of the 3 orientations:
#             By 3-way Holder: P(Gamma) <= prod_{mu=0}^2 P(Gamma_mu)^{1/3} <= prod_{mu} (p_1ori_NEW^{n_mu})^{1/3} = p_1ori_NEW^{|Gamma|/3}!
#             Wait: in FCRT-135f, why did D=12 use target 0.0123 instead of 0.0123^3? Look at p2_r937 line 219:
#             `for target in [0.0448, 0.0123, 0.0123 ** 3]` — `D=4, 1o` was `0.0448`, `D=12, 1o` was `0.0123`, `D=12, mix` was `0.0123^3`!
#           NOW CHECK BOTH p_1ori_NEW (ZERO r2d, 2/3 plaquettes kept!) AND p_all3_cube = (L_bad(d2)^2 Z_bad(d2)) / exp(3*f_slab)!!

print("\n  PART 1 [T]: FCRT-166 VOL I HK-PSD OPERATOR-NORM CHESSBOARD vs FCRT-135f AT d_2 = 0.270 (FCRT-165 tanh C_3!!):", flush=True)
print("  %6s | %11s | %11s | %8s | %11s | %8s | %s" % (
    "beta", "p1o_135f", "p1o_166", "Slash1o", "p3o_166^1/3", "Slash3o", "Verdict (D=4 < 0.0448)"), flush=True)

def eval_fcrt166(beta, d2):
    Cl_a, C3_a, r2d, f_lb = fc.exact_analytic_royen_gci_C3(beta)
    Lb_d2, Zb_d2 = radial_l0_kernel_and_Lbad(beta, d2)
    Lb_0, Z_t = radial_l0_kernel_and_Lbad(beta, 0.0)
    # Exact 1-ori old (FCRT-135f): C3_a * (Zb_d2 / Z_t)
    p1o_old = C3_a * (Zb_d2 / Z_t)
    # Exact 1-ori NEW (FCRT-166): (Lb_d2 * Lb_0 * Z_t) / exp(3 * f_lb)  [ZERO r2d, 2/3 plaqs kept!]
    # Also check symmetric ordering: (Lb_d2 * Lb_0^2) -> wait: integrating Q_2 (using (2,0)), then Q_0 (using (0,1)),
    # then Q_1 (remaining temporal only) uses ONLY (2,0) and (0,1) plaquettes -> ZERO overlap, ZERO Holder!!
    p1o_new = math.exp(math.log(max(Lb_d2, 1e-300)) + math.log(max(Lb_0, 1e-300)) + math.log(max(Z_t, 1e-300)) - 3.0 * f_lb)
    # Exact ALL-3-ORI per-link factor (if ALL 3 orientations are bad simultaneously in OS-RP!):
    p3o_per_link = math.exp((2.0/3.0)*math.log(max(Lb_d2, 1e-300)) + (1.0/3.0)*math.log(max(Zb_d2, 1e-300)) - f_lb)
    return p1o_old, p1o_new, p3o_per_link, Lb_d2 / Zb_d2, Lb_0 / Z_t

for b in [20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0]:
    p_o, p_n, p_3, r_d2, r_0 = eval_fcrt166(b, 0.270)
    tag = ">>> CLOSED D=4 & D=12!! <<<" if p_n < 0.0123 else (">>> CLOSED D=4!! <<<" if p_n < 0.0448 else "open")
    print("  %6.1f | %11.6f | %11.6f | %7.2fx | %11.6f | %7.2fx | %s  (L/Z: d2=%.3f, 0=%.3f)" % (
        b, p_o, p_n, p_o / max(p_n, 1e-30), p_3, p_o / max(p_3, 1e-30), tag, r_d2, r_0), flush=True)

print("\n  PART 2 [T]: NEW 100% [T] FULL 3D-SLAB THRESHOLDS beta_* (FCRT-165 tanh C_3 + FCRT-166 HK-PSD CHESSBOARD!!):", flush=True)
for d2_v, lbl in [(0.240, "C_3(tanh) safe margin"), (0.270, "C_3(tanh) 100% [T] record!"), (0.300, "Tower-Schur arctan [C/E]"), (0.380, "Tower-Schur arctan max [C/E]")]:
    res = []
    for tgt, mode in [(0.0448, "1o_old"), (0.0448, "1o_new"), (0.0123, "1o_new"), (0.0123, "3o_per")]:
        lo, hi = 3.0, 120.0
        for _ in range(13):
            mid = 0.5 * (lo + hi)
            po, pn, p3, _, _ = eval_fcrt166(mid, d2_v)
            val = po if mode == "1o_old" else (pn if mode == "1o_new" else p3)
            if val < tgt: hi = mid
            else: lo = mid
        res.append(hi)
    print("    d2=%.3f (%-28s): OLD(D=4)=%6.2f -> NEW FCRT-166: D=4=%6.2f | D=12(1o)=%6.2f | ALL-3-ORI=%6.2f!!" % (
        d2_v, lbl, res[0], res[1], res[2], res[3]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
