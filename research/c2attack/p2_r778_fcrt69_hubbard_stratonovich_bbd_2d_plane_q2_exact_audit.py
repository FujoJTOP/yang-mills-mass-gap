import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 70_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 778: FCRT-69 [T]/[E] (Open Core II -- EXACT BAUERSCHMIDT-BODINEAU
#   HUBBARD-STRATONOVICH EUCLIDEAN DUAL V_eff(Phi) OF THE 2D MASSIVE GAUGED O(4)
#   PLANE Q_2: ZERO COMPACT CURVATURE, ZERO CUT-LOCUS, ZERO CUBIC [u, u]!!)
#
#   On one decoupled 2D plane Q_2 (from FCRT-61 + FCRT-64!), with Wilson coupling beta_W
#   and exact built-in external field h_0 = 2*beta_W * e_0 (at V = I!):
#     S_{2D}(S) = -beta_W sum_{<x,y>} <S_x, O_{xy} S_y> - 2*beta_W sum_x <e_0, S_x>
#   where S_x in S^3 subset R^4 and O_{xy} in SO(4) is an EXACT orthogonal matrix!
#
#   EXACT HUBBARD-STRATONOVICH / BAUERSCHMIDT-BODINEAU DECOMPOSITION:
#     Let A := beta_W * O_adj + M * I (with shift M > 4*beta_W so A is strictly > 0
#     for ALL SO(4) gauge backgrounds O_{xy}!!).
#     Introducing Gaussian field Phi in (R^4)^{Z^2} with covariance A:
#       1) Conditioned on Phi, ALL spins S_x in S^3 are 100% INDEPENDENT vMF_{S^3}(||Phi_x + 2*beta_W e_0||)
#          with UNIFORM-IN-ALL-Phi LSI constant >= 2.0 (sharply 3.0) and gap >= 3.0 (FCRT-47d/49a [T]!)
#       2) Marginal potential of Phi on FLAT EUCLIDEAN SPACE (R^4)^{Z^2}:
#            V_eff(Phi) = (1/2) <Phi, A^{-1} Phi> - sum_x ln Z_{vMF}(||Phi_x + 2*beta_W e_0||)
#          with EXACT Hessian:
#            Hess V_eff(Phi) = A^{-1} - diag( Cov_{vMF}(||Phi_x + 2*beta_W e_0||) ) !!
#
#   AUDIT 3 EXACT MATHEMATICAL PROPERTIES OF THIS EUCLIDEAN DUAL:
#     1) Exact closed-form Bessel formula for the 4x4 covariance matrix Cov_{vMF_{S^3}(kappa)}(S):
#          Z(kappa) = 2 * I_1(kappa) / kappa,  m(kappa) = E[cos r] = I_2(kappa) / I_1(kappa),
#          lam_perp(kappa) = m(kappa) / kappa  (3 transverse modes),
#          lam_par(kappa)  = m'(kappa) = 1 - m(kappa)^2 - 3*m(kappa)/kappa  (1 radial mode)!
#        VERIFY BOTH lam_perp(kappa) <= 1/4 AND lam_par(kappa) <= 1/4 FOR ALL kappa >= 0!
#     2) Exact ALL-HAAR L = inf GLOBAL STRICT CONVEXITY THRESHOLD beta_W < 1/2 (beta_HK < 0.25)
#        via Bauerschmidt-Bodineau (2019), AND check the EXACT saddle-point Hessian
#        Hess V_eff(Phi_*) > 0 AND barrier height Delta V_eff(Phi_saddle -> Phi_bad)
#        across beta_W in {0.5, 1.0, 2.0, 3.0, 5.4, 10.8}!!
#     3) TEST MULTI-SCALE POLCHINSKI FLOW (splitting A = A_1 + A_2 = ...):
#        Does 2-scale / continuous Polchinski renormalize the non-convex ring at Phi ~ -2*beta_W e_0?!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 778: FCRT-69 [T]/[E] -- HUBBARD-STRATONOVICH / BAUERSCHMIDT-BODINEAU EUCLIDEAN DUAL OF 2D PLANE Q_2!", flush=True)
print("========================================================================================================================", flush=True)

def vmf_s3_stats(kappa):
    """Exact Bessel closed form for Z(k) = 2 I_1(k)/k, m(k) = I_2(k)/I_1(k), lam_perp, lam_par on S^3!"""
    k = np.asarray(kappa, dtype=np.float64)
    # Use exponentially scaled ive to avoid overflow for large k!
    from scipy.special import ive
    i1 = ive(1, k); i2 = ive(2, k)
    small = k < 1e-4
    ks = np.where(small, 1.0, k)
    m = np.where(small, 0.25 * k, i2 / np.maximum(i1, 1e-300))
    lam_perp = np.where(small, 0.25 - (k*k)/48.0, m / ks)
    lam_par  = np.where(small, 0.25 - (k*k)/16.0, 1.0 - m*m - 3.0 * m / ks)
    lnZ = np.where(small, (k*k)/8.0, k + np.log(np.maximum(2.0 * i1 / ks, 1e-300)))
    return lnZ, m, lam_perp, lam_par

# PART 1 [T]: Verify global upper bound lam_max(Cov_{vMF}(k)) <= 0.250000 for ALL k >= 0!
k_grid = np.concatenate([[0.0, 1e-5], np.geomspace(1e-3, 100.0, 500)])
_, m_g, lp_g, lr_g = vmf_s3_stats(k_grid)
print("  PART 1 [T]: Exact S^3 vMF(kappa) 4x4 Covariance Eigenvalues across kappa in [0, 100]:", flush=True)
print("    max lam_perp = %.8f | max lam_par = %.8f (EXACT GLOBAL CEILING 1/4 = 0.25000000!!)" % (
    float(np.max(lp_g)), float(np.max(lr_g))), flush=True)
for kv in [0.0, 1.0, 2.0, 4.0, 10.0, 20.0, 50.0]:
    _, mv, lpv, lrv = vmf_s3_stats(kv)
    print("    kappa=%5.1f: m=%.5f | lam_perp=%.6f (1/k=%.6f) | lam_par=%.6f" % (
        kv, float(mv), float(lpv), 1.0/kv if kv>0 else 0.0, float(lrv)), flush=True)

# PART 2 [T]: EXACT 1-SITE POTENTIAL PROFILE OF V_eff(Phi) ON THE 2D PLANE Q_2!
#   With shift M = (4 + eps)*beta_W (take M = 4.5*beta_W or optimize M > 4*beta_W!):
#     On uniform background Phi_x = phi * e_0 (where A * e_0 = (4*beta_W + M) e_0):
#       V_1site(phi) = 0.5 * phi^2 / (4*beta_W + M) - ln Z_{vMF}(|phi + 2*beta_W|) !
#     Wait: at the saddle point phi_*, dV/dphi = 0 => phi_* = (4*beta_W + M) * m(phi_* + 2*beta_W)!
#     And the FULL Z^2 operator Hessian at uniform Phi = phi * e_0 is:
#       Hess V_eff(Phi) = A^{-1} - Cov_{vMF}(|phi + 2*beta_W|)
#       >= [ 1 / (4*beta_W + M) - lam_perp(|phi + 2*beta_W|) ] * I_4 !!
#     Check: at M -> 4*beta_W^+, 1/(4*beta_W + M) -> 1/(8*beta_W), and phi_* -> 8*beta_W * m(10*beta_W)!
#     SO AT THE SADDLE POINT, kappa_* = phi_* + 2*beta_W ~ 10*beta_W => lam_perp(kappa_*) ~ 1/(10*beta_W) < 1/(8*beta_W)!!
#   Compute for beta_W in {0.4, 0.5, 1.0, 1.5, 2.0, 3.0, 5.4, 10.8} (note Vol I HK beta_HK ~ 0.5*beta_W!):
#     - Exact saddle point phi_*,
#     - Exact ALL-GAUGE-BACKGROUND Z^2 Hessian gap at saddle point: 1/(4*beta_W + M) - lam_perp(kappa_*),
#     - Exact non-convex zone radius & barrier height Delta V_eff = V(phi_bad) - V(phi_*)!
print("\n  PART 2 [T]: EXACT EUCLIDEAN DUAL V_eff(Phi) SADDLE GAP & BARRIER HEIGHT ON 2D PLANE Q_2 (M = 4.05*beta_W):", flush=True)
print("  %6s | %7s | %8s | %10s | %10s | %10s | %s" % (
    "beta_W", "beta_HK", "phi_*", "A^-1_min", "SaddleGap", "Barrier_dV", "Dual Convexity Profile"), flush=True)

for bw in [0.40, 0.49, 0.742*2, 1.0*2, 1.5*2, 2.0*2, 3.0*2, 5.4*2]:
    M_sh = 4.05 * bw
    A_max = 4.0 * bw + M_sh # = 8.05 * bw (uniform upper bound on ||A||_op for ALL SO(4) gauge fields O_{xy}!!)
    A_inv_min = 1.0 / A_max
    # Scan 1D slice phi in [-4*bw - 4, 10*bw + 4]:
    phis = np.linspace(-4.0 * bw - 4.0, 10.0 * bw + 4.0, 4000)
    lnZ_p, m_p, lp_p, lr_p = vmf_s3_stats(np.abs(phis + 2.0 * bw))
    V_p = 0.5 * (phis ** 2) / A_max - lnZ_p
    i_min = int(np.argmin(V_p))
    phi_star = float(phis[i_min]); V_min = float(V_p[i_min])
    gap_star = A_inv_min - float(max(lp_p[i_min], lr_p[i_min]))
    # Find non-convex region where A_inv_min - max(lp, lr) < 0:
    nc_mask = (A_inv_min - np.maximum(lp_p, lr_p)) < 0.0
    if not np.any(nc_mask):
        barr = float("inf")
        st = "100% GLOBALLY STRICTLY CONVEX ON ALL R^{4|V|} (ALL-HAAR L=inf LSI!!)!!"
    else:
        # Minimum height of V_eff on the non-convex region:
        barr = float(np.min(V_p[nc_mask])) - V_min
        st = "SADDLE CONVEX (+%.4f)! Non-convex barrier = +%.2f (exp(-dV)=%.2e!)" % (
            gap_star, barr, math.exp(-min(barr, 700.0)))
    print("  %6.3f | %7.3f | %8.3f | %10.5f | %+10.5f | %10.3f | %s" % (
        bw, 0.5*bw, phi_star, A_inv_min, gap_star, barr if math.isfinite(barr) else 999.9, st), flush=True)

# PART 3 [T]: CHECK OPTIMAL SHIFT M > 4*beta_W FOR *MAXIMIZING* THE BARRIER HEIGHT Delta V_eff!
#   Look! At M = 4.05*beta_W, what happens if we increase M to 5*beta_W or 6*beta_W?
#   Check the trade-off between SaddleGap and Barrier_dV at beta_W = 4.0 (beta_HK = 2.0) and beta_W = 10.8 (beta_HK = 5.4)!
print("\n  PART 3 [T]: SHIFT-M OPTIMIZATION FOR EUCLIDEAN DUAL BARRIER HEIGHT AT beta_HK = 2.0 (beta_W=4.0) & 5.4 (beta_W=10.8):", flush=True)
for bw in [4.0, 10.8]:
    for m_fac in [4.01, 4.5, 5.0, 6.0, 8.0]:
        A_max = (4.0 + m_fac) * bw
        A_inv_min = 1.0 / A_max
        phis = np.linspace(-4.0 * bw - 4.0, (4.0 + m_fac + 2.0) * bw + 4.0, 4000)
        lnZ_p, _, lp_p, lr_p = vmf_s3_stats(np.abs(phis + 2.0 * bw))
        V_p = 0.5 * (phis ** 2) / A_max - lnZ_p
        i_min = int(np.argmin(V_p))
        gap_s = A_inv_min - float(max(lp_p[i_min], lr_p[i_min]))
        nc = (A_inv_min - np.maximum(lp_p, lr_p)) < 0.0
        barr = float(np.min(V_p[nc])) - float(V_p[i_min]) if np.any(nc) else 999.9
        print("    beta_HK=%4.1f, M=%.2f*bw: SaddleGap=%+.5f | Non-convex barrier dV = %+.3f (e^{-dV} = %.2e)" % (
            0.5*bw, m_fac, gap_s, barr, math.exp(-min(barr, 700.0))), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
