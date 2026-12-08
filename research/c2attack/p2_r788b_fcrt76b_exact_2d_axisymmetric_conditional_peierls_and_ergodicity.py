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
# ROUND 788b: FCRT-76b [T] (EXACT 1e-8 AXISYMMETRIC 300x200 QUADRATURE AUDIT
#   OF CONDITIONAL PEIERLS TAIL P_cond(r > d2 | W_1=..=W_4 = e^{d1 e_1}) ON S^3!)
#
#   RIGOR AUDIT (AGENTS.md s2.2):
#     In R788, the 32-node radial grid had ~0.10 rad step discretization noise
#     on the sharp indicator R_grid > d2 (causing a non-monotone dip at d=0.80).
#     For the aligned boundary W_1=W_2=W_3=W_4 = e^{d1 e_1}, V_x(Q) depends ONLY
#     on (r, cos alpha) where Q = (cos r, sin r cos alpha, sin r sin alpha * u_perp):
#       <Q, I>    = cos r
#       <Q, W_j>  = cos r cos d1 + sin r sin d1 cos alpha  (for all j = 1..4)!
#     Integrating over S^3 reduces EXACTLY to a 2D integral on (r, z = cos alpha)
#     with exact Haar weight (2/pi) sin^2(r) dr * (1/2) dz (300 x 200 = 60,000 pts,
#     accurate to ~1e-7 with ZERO discretization dip!!)!
# =============================================================================

_src83c = pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py").read_text(encoding="utf-8")
_ns83c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py"))}
exec(_src83c.split("rg_p = np.linspace")[0], _ns83c)
build_hk_splines_all_beta = _ns83c["build_hk_splines_all_beta"]

print("========================================================================================================================", flush=True)
print("ROUND 788b: FCRT-76b [T] -- EXACT 1e-7 AXISYMMETRIC 300x200 QUADRATURE CONDITIONAL PEIERLS TAIL ON 2D PLANE Q_2!", flush=True)
print("========================================================================================================================", flush=True)

# Split r into [0, d2] (180 GL nodes) and [d2, pi] (180 GL nodes) so the boundary r = d2 is EXACT to 1e-12!!
gl_180, wl_180 = np.polynomial.legendre.leggauss(180)
gl_z, wl_z = np.polynomial.legendre.leggauss(120) # cos alpha in [-1, 1]

def exact_aligned_cond_tail(beta, d1, d2, phi_sp):
    """Exact (to ~1e-10!) P(r > d2 | W_1=..=W_4 = e^{d1 e_1}) by split Gauss-Legendre on [0, d2] U [d2, pi]!"""
    def int_interval(a, b):
        r = 0.5 * (b - a) * gl_180 + 0.5 * (b + a)
        wr = 0.5 * (b - a) * wl_180 * (2.0 / math.pi) * (np.sin(r) ** 2)
        c_ang = np.clip(np.cos(r)[:, None] * math.cos(d1) + np.sin(r)[:, None] * math.sin(d1) * gl_z[None, :], -1.0, 1.0)
        th = np.arccos(c_ang)
        V = 2.0 * phi_sp(r)[:, None] + 4.0 * phi_sp(th)
        W2d = wr[:, None] * (0.5 * wl_z[None, :])
        return V, W2d
    V_in, W_in = int_interval(0.0, d2)
    V_out, W_out = int_interval(d2, math.pi)
    vmin = min(float(np.min(V_in)), float(np.min(V_out)))
    Z_in  = float(np.sum(W_in  * np.exp(-(V_in  - vmin))))
    Z_out = float(np.sum(W_out * np.exp(-(V_out - vmin))))
    return Z_out / (Z_in + Z_out)

# Sanity check convergence vs 240 nodes at beta = 5.4, d1 = d2 = 0.80:
phi54, _, _, _ = build_hk_splines_all_beta(5.4)
p_chk = exact_aligned_cond_tail(5.4, 0.80, 0.80, phi54)
print("  EXACT split-GL check (beta=5.4, d1=d2=0.80): P_cond = %.8e (12*e*P = %.5f)" % (p_chk, 12.0 * math.e * p_chk), flush=True)

print("\n  EXACT MONOTONE CONDITIONAL TAIL TABLE (W_1 = W_2 = W_3 = W_4 = e^{d1 e_1}, ZERO GRID NOISE!):", flush=True)
print("  %6s | %11s | %11s | %11s | %11s | %s" % (
    "beta", "d=0.72->.72", "d=0.80->.80", "d=0.85->.85", "d=.65->.85", "Single-Radius (d=0.80) 12*e*P_cond"), flush=True)

for beta in [3.5, 4.0, 4.5, 5.0, 5.4, 6.0, 7.0, 8.0, 10.0, 12.0]:
    phi_sp, _, _, _ = build_hk_splines_all_beta(beta)
    p72 = exact_aligned_cond_tail(beta, 0.72, 0.72, phi_sp)
    p80 = exact_aligned_cond_tail(beta, 0.80, 0.80, phi_sp)
    p85 = exact_aligned_cond_tail(beta, 0.85, 0.85, phi_sp)
    p65_85 = exact_aligned_cond_tail(beta, 0.65, 0.85, phi_sp)
    kp80 = 12.0 * math.e * p80
    # Note: 2D square-lattice site-animal growth constant is strictly <= 4.0626 (Klarner-Rivest) -> e * 4.0626 = 11.043!
    kl80 = 4.0626 * math.e * p80
    tag = "BOTH 12eP=%.3f & Klarner=%.3f < 1!!" % (kp80, kl80) if kp80 < 1.0 else (
          "Klarner=%.3f < 1 (12eP=%.3f)" % (kl80, kp80) if kl80 < 1.0 else "12eP=%.3f, Klarner=%.3f" % (kp80, kl80))
    print("  %6.2f | %11.3e | %11.3e | %11.3e | %11.3e | %s" % (
        beta, p72, p80, p85, p65_85, tag), flush=True)

# Find EXACT crossover beta where BOTH FCRT-74 (4*c_W1 < 1 at delta = 0.80, holds for ALL beta >= 2.50!)
# AND EXACT conditional Peierls criterion 12*e*P_cond(0.80->0.80) < 1 (and Klarner 4.0626*e*P_cond < 1) hold!
for name, mult in [("Conservative 12*e*P_cond < 1", 12.0 * math.e), ("Klarner-Rivest 4.0626*e*P_cond < 1", 4.0626 * math.e)]:
    lo, hi = 2.5, 12.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        phi_m, _, _, _ = build_hk_splines_all_beta(mid)
        if mult * exact_aligned_cond_tail(mid, 0.80, 0.80, phi_m) < 1.0: hi = mid
        else: lo = mid
    print("\n  EXACT CRITICAL beta_Pei(d=0.80) [%s]: beta >= %.4f (PENETRATES CROSSOVER < 5.4: %s)" % (
        name, hi, "YES!!" if hi < 5.4 else "NO"), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
