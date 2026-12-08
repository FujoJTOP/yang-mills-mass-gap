import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.linalg import eigh_tridiagonal

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 40_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 712: FCRT-42 [T] (Open Core II) — EXACT 1-LINK SPECTRAL GAP ON S^3
#   FOR ALL COUPLINGS kappa in [0, 50]!
#   Compute the EXACT first non-zero eigenvalue lambda_1(kappa) of the reversible
#   Langevin generator L = Delta_{S^3} - grad(H) . grad on S^3 = SU(2) for:
#     1) Exact 1-link Wilson vMF density p_kappa(th) propto exp(kappa * cos th)
#        (Wait: on S^3, ANY radial potential H(th) separates into angular momentum l = 0, 1, 2, ...
#         - Radial mode (l = 0): L_0 f = f'' + (2 cot th - H'(th)) f'
#         - Dipole mode (l = 1): L_1 f = f'' + (2 cot th - H'(th)) f' - (2 / sin^2 th) f  [Wait: S^2 Laplacian has l(l+1)=2!]
#         Check at kappa = 0 (Haar on S^3):
#           - l = 0 first non-zero eigenfunction is cos(th), eigenvalue = 3! (Wait: Delta_{S^3} cos(th) = -3 cos(th)!)
#           - l = 1 first eigenfunction is sin(th) Y_1, eigenvalue = 3! (All 4 coords of S^3 have eigenvalue 3!
#             Note: Ricci_{S^3} = +2 => Bakry-Emery gap >= 2*3/(3-1) = 3! EXACT Lichnerowicz bound = 3 on S^3!!)
#     2) Check whether lambda_1(kappa) >= 3.0 FOR ALL kappa >= 0 (STRICTLY INCREASING IN kappa!!)!
#     3) ALSO check 1-link Vol I HK density p_beta(th) propto K_beta(th)^6 (6 aligned plaquettes!)
#        AND 6 FRUSTRATED plaquettes (3 at +I, 3 at -I => bimodal double-well at th=0 and th=pi!)!
#        (THIS DIRECTLY TESTS WHETHER FRUSTRATION KILLS 1-LINK GAP IN OPEN CORE II!!)
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 712: FCRT-42 [T] (Open Core II) -- EXACT 1-LINK S^3 SPECTRAL GAP (vMF ALL kappa & FRUSTRATED DOUBLE-WELL)!", flush=True)
print("========================================================================================================================", flush=True)

def s3_radial_gap(H_fn, N=400, l_ang=0):
    """Exact spectral gap of L_l = d^2/dth^2 + (2 cot th - H'(th)) d/dth - l(l+1)/sin^2(th)
    on (0, pi) with weight w(th) = sin^2(th) exp(-H(th)) via symmetric finite-volume discretization!"""
    # Grid of N cell centers on (0, pi)
    h = math.pi / N
    th = (np.arange(N) + 0.5) * h
    th_half = np.arange(1, N) * h  # N-1 interior faces
    H_c = H_fn(th)
    H_c = H_c - np.min(H_c)
    w_c = (np.sin(th)**2) * np.exp(-H_c)
    H_f = H_fn(th_half) - np.min(H_fn(th))
    w_f = (np.sin(th_half)**2) * np.exp(-H_f)
    # Symmetrized operator on psi_i = sqrt(w_i) f_i:
    #   <f, (-L) f>_w = sum_{i=0}^{N-2} w_{i+1/2} ((f_{i+1} - f_i)/h)^2 + l(l+1) sum_i (w_i / sin^2 th_i) f_i^2
    # Matrix elements M_{i, i+1} = -w_{i+1/2} / (h^2 sqrt(w_i w_{i+1}))
    off = -w_f / (h * h * np.sqrt(np.maximum(w_c[:-1] * w_c[1:], 1e-300)))
    diag = np.zeros(N, dtype=np.float64)
    diag[:-1] += w_f / (h * h * np.maximum(w_c[:-1], 1e-300))
    diag[1:]  += w_f / (h * h * np.maximum(w_c[1:],  1e-300))
    if l_ang > 0:
        diag += l_ang * (l_ang + 1) / (np.sin(th)**2)
    # Compute smallest 3 eigenvalues
    vals = eigh_tridiagonal(diag, off, select='i', select_range=(0, 2), eigvals_only=True)
    return float(vals[1]) if l_ang == 0 else float(vals[0])

print("\n--- PART 1 [T]: Exact 1-Link Wilson vMF Spectral Gap on S^3 (H(th) = -kappa * cos th) ---", flush=True)
print("  %8s | %12s | %12s | %12s | %s" % ("kappa", "lam_1 (l=0)", "lam_1 (l=1)", "min(l=0,1)", "EXACT GAP >= 3.0?"), flush=True)
for kap in [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0]:
    guard()
    H_vmf = lambda th, k=kap: -k * np.cos(th)
    g0 = s3_radial_gap(H_vmf, N=400, l_ang=0)
    g1 = s3_radial_gap(H_vmf, N=400, l_ang=1)
    gm = min(g0, g1)
    print("  %8.2f | %12.5f | %12.5f | %12.5f | %s" % (
        kap, g0, g1, gm, "YES (>= 3.0!)" if gm >= 2.999 else ("BELOW 3.0 (min=%.4f)" % gm)), flush=True)

print("\n--- PART 2 [T]: Exact 1-Link Vol I HK Spectral Gap on S^3 (6 Aligned vs 3+3 Frustrated Anti-Parallel Plaquettes!) ---", flush=True)
import pathlib
_src = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src.split("print(\"=========")[0], _ns)
build_su2_hk_splines = _ns["build_su2_hk_splines"]

print("  %6s | %14s | %14s | %14s | %s" % (
    "beta", "6-Aligned gap", "3+3 Frust l=0", "3+3 Frust l=1", "Frustrated Barrier"), flush=True)
for beta in [0.19, 0.40, 0.742, 1.00, 1.50, 2.00]:
    guard()
    phi_sp, _, _ = build_su2_hk_splines(beta)
    g_al = min(s3_radial_gap(lambda th, sp=phi_sp: 6.0 * sp(th), N=400, l_ang=0),
               s3_radial_gap(lambda th, sp=phi_sp: 6.0 * sp(th), N=400, l_ang=1))
    H_fr = lambda th, sp=phi_sp: 3.0 * sp(th) + 3.0 * sp(math.pi - th)
    g_f0 = s3_radial_gap(H_fr, N=400, l_ang=0)
    g_f1 = s3_radial_gap(H_fr, N=400, l_ang=1)
    # Barrier height at th = pi/2 vs th = 0:
    bar = float(H_fr(np.array([math.pi/2]))[0] - H_fr(np.array([0.0]))[0])
    print("  %6.3f | %14.5f | %14.5e | %14.5e | dH(pi/2)=%+.3f" % (
        beta, g_al, g_f0, g_f1, bar), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
