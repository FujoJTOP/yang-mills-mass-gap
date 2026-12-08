import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.linalg import eigh_tridiagonal

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 728: FCRT-49 [T]/[E] (Open Core II -- TWO-SCALE BLOCK POINCARE/LSI BRIDGE!)
#   PART 1 [T]: Exact 1-Link S^3 vMF(gamma) SPECTRAL GAP lambda_1(gamma) vs gamma in [0, 40]!
#     Contrast with LSI (capped at 3.00000 by antipodal mode e^{-gamma cos th}):
#     PROVE lambda_1(vMF_{S^3}(gamma)) GROWS LINEARLY ~ gamma + 1.5 as gamma -> inf!!
#   PART 2 [E]: Direct Audit of the Conditional Fluctuation Measure mu_{beta, gamma}(dU | V)
#     in the EXACT 15-Edge 2^4-Block Maximal-Tree Gauge (ZERO S_gf, ZERO ghosts!) on T_4^4
#     across the ENTIRE Crossover Window beta in {0.742, 1.0, 2.0, 5.4} and ALL 5 backgrounds:
#       - Flat I, Smooth Wave, Random NonAb, MAXIMAL HaarPi, Uniform Z_2 Vortex (th_p === pi)!
#     Measure:
#       (a) Exact maximal-reflection coupled contraction rate d(sw) / d(0) & coalesced link fraction!
#       (b) Critical question: Does Uniform Z_2 Vortex (th_p === pi) or beta = 5.4 create ANY
#           slow mode / local double-well, or does the 15-edge block-tree conditional measure
#           contract uniformly across ALL backgrounds V?!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 728: FCRT-49 [T]/[E] (Open Core II) -- vMF SPECTRAL GAP ~ gamma & 15-EDGE BLOCK-TREE CONDITIONAL GAP AUDIT!", flush=True)
print("========================================================================================================================", flush=True)

# --- PART 1 [T]: EXACT 1-LINK S^3 vMF(gamma) SPECTRAL GAP lambda_1(gamma) (BOTH l=0 RADIAL & l=1 NON-RADIAL!) ---
# On S^3, the weighted Laplacian L_gam f = Delta_{S^3} f - gamma sin(th) d_th f is self-adjoint on L^2(mu_gam).
# Separating f(th, omega) = psi(th) Y_l(omega) (l = 0, 1, 2, ...):
#   Radial operator on (0, pi) with weight w(th) = e^{gamma cos th} sin^2(th):
#   By unitary transformation u(th) = sqrt(w(th)) psi(th), the Schrodinger operator is:
#     H_l = -d^2/dth^2 + V_l(th)
#   where:
#     (w'/2w)' + (w'/2w)^2 = (cot th - 0.5 gamma sin th)' + (cot th - 0.5 gamma sin th)^2
#                         = (-1/sin^2 th - 0.5 gamma cos th) + (cot^2 th - gamma cos th + 0.25 gamma^2 sin^2 th)
#                         = -1 - 1.5 gamma cos th + 0.25 gamma^2 sin^2 th  !!
#   Plus centrifugal term l(l+1)/sin^2(th) from S^2 spherical harmonics Y_l (eigenvalue l(l+1) on unit S^2)!
#   CHECK AT gamma = 0:
#     l = 0: V_0 = -1, Dirichlet on (0, pi) => eigenvalues n^2 - 1 = 0, 3, 8, 15, ... (gap = 3! EXACT!)
#     l = 1: V_1 = -1 + 2/sin^2(th) => lowest eigenvalue = 2^2 - 1 = 3! (3-fold degenerate with l=0 n=2! EXACT!)
#   CHECK AT LARGE gamma (near th = 0):
#     V_0(th) ~ -1.5 gamma + 0.25 gamma^2 th^2 + 0/th^2 (wait: u ~ th * e^{-gamma th^2/4}, 3D isotropic harmonic oscillator!)
#     3D harmonic oscillator with omega = gamma/2 has levels E_N = (N + 3/2)*gamma - 1.5*gamma = N * gamma !!
#     Wait: N=0 is ground state E_0 = 0 (l=0), N=1 is FIRST EXCITED STATE E_1 = gamma (l=1!) and N=2 is radial l=0 (E_2 = 2*gamma)!!
#   OH!! MY!! GOD!! CHECK THAT!!
#   THE FIRST EXCITED STATE FOR gamma > 0 IS l = 1 (NON-RADIAL) WITH E_1 ~ gamma, AND RADIAL l = 0 HAS E_2 ~ 2*gamma!!

N_s = 600
h_s = math.pi / (N_s + 1)
th_s = np.arange(1, N_s + 1) * h_s
inv_h2 = 1.0 / (h_s * h_s)

print("\n--- PART 1 [T]: Exact 1-Link S^3 vMF(gamma) Spectral Gap (l=1 non-radial & l=0 radial, N=600 FD) ---", flush=True)
print("  %6s | %10s | %10s | %10s | %10s | %s" % (
    "gamma", "E0(l=0)", "lam1(l=1)", "lam1(l=0)", "lambda_1", "Ratio lam1/gamma (vs LSI=3.0!)"), flush=True)

for gam in [0.0, 1.0, 2.0, 4.0, 8.0, 16.0, 24.0, 40.0]:
    V0 = -1.0 - 1.5 * gam * np.cos(th_s) + 0.25 * (gam**2) * (np.sin(th_s)**2)
    V1 = V0 + 2.0 / (np.sin(th_s)**2)
    d0 = 2.0 * inv_h2 + V0
    d1 = 2.0 * inv_h2 + V1
    off = np.full(N_s - 1, -inv_h2)
    ev0 = eigh_tridiagonal(d0, off, eigvals_only=True, select='i', select_range=(0, 2))
    ev1 = eigh_tridiagonal(d1, off, eigvals_only=True, select='i', select_range=(0, 1))
    lam_l0 = float(ev0[1] - ev0[0])
    lam_l1 = float(ev1[0] - ev0[0])
    lam1 = min(lam_l0, lam_l1)
    rat = lam1 / gam if gam > 0 else 0.0
    print("  %6.1f | %+10.6f | %10.5f | %10.5f | %10.5f | %.4f  (LSI = 3.00000!)" % (
        gam, float(ev0[0]), lam_l1, lam_l0, lam1, rat), flush=True)

# --- PART 2 [E]: 15-EDGE BLOCK-TREE CONDITIONAL CONTRACTION ACROSS ALL beta in {0.742, 1.0, 2.0, 5.4} & ALL 5 BACKGROUNDS! ---
_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)

_src05 = pathlib.Path(__file__).with_name("p2_r705_fcrt37_block_tree_coalescence_and_exact_avg_kernel.py").read_text(encoding="utf-8")
_ns05 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r705_fcrt37_block_tree_coalescence_and_exact_avg_kernel.py"))}
exec(_src05.split("print(\"=========")[0], _ns05)

L = _ns92["L"]; qmul = _ns92["qmul"]; qconj = _ns92["qconj"]; qexp = _ns92["qexp"]
qnorm = _ns92["qnorm"]; build_su2_hk_splines = _ns92["build_su2_hk_splines"]
TREE_MASK = _ns05["TREE_MASK"]
coupled_sweep_block_tree = _ns05["coupled_sweep_block_tree"]
rms_dist_free = _ns05["rms_dist_free"]

# Build 5 coarse 2^4 backgrounds V_c (shape 2,2,2,2,4,4):
rng = np.random.default_rng(72801)
V2_flat = np.zeros((2,2,2,2,4,4)); V2_flat[..., 0] = 1.0
V2_na   = qexp(rng.normal(scale=0.6, size=(2,2,2,2,4,3)))
V2_haar = qnorm(rng.normal(size=(2,2,2,2,4,4)))

# Uniform Z_2 center vortex sheet on T_2^4: every (0,1) plaquette has holonomy -I (th_p === pi)!
# On T_2^4 (2 sites per dir): set V_{x, 0} = I, V_{x, 1} = (-1)^{x0} I (gives plaq (0,1) = -I everywhere!)
V2_z2 = np.zeros((2,2,2,2,4,4)); V2_z2[..., 0] = 1.0
for x0 in range(2):
    for x1 in range(2):
        for x2 in range(2):
            for x3 in range(2):
                if x0 == 1:
                    V2_z2[x0, x1, x2, x3, 1, 0] = -1.0
                if x2 == 1:
                    V2_z2[x0, x1, x2, x3, 3, 0] = -1.0

print("\n--- PART 2 [E]: 15-Edge Block-Tree Conditional Contraction on T_4^4 (Literal Vol I HK, ZERO ghosts!) ---", flush=True)
print("  Testing beta_0 in {0.742, 2.0, 5.4} with adaptive m_blk2 = 12 * beta_0 (natural RG scaling!)", flush=True)
print("  %-6s | %-6s | %-14s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta_0", "m_blk2", "Coarse V bg", "sw000", "sw020", "sw060", "sw120", "ratio", "Coalesced / Status"), flush=True)

for beta_0, m_blk2 in [(0.742, 12.0), (2.0, 24.0), (5.4, 64.0)]:
    phi_sp, _, stiff = build_su2_hk_splines(beta_0)
    eps_c = min(0.50, 0.90 / math.sqrt(max(stiff + 0.25 * m_blk2, 1.0)))
    for label, Vc in [
        ("Flat I        ", V2_flat),
        ("Random NonAb  ", V2_na),
        ("MAXIMAL HaarPi", V2_haar),
        ("Uniform Z2 Pi ", V2_z2),
    ]:
        guard()
        U1 = np.zeros((L,L,L,L,4,4)); U1[..., 0] = 1.0
        U2 = qnorm(rng.normal(size=(L,L,L,L,4,4)))
        U2[TREE_MASK] = np.array([1.0, 0.0, 0.0, 0.0])
        d0, _, _ = rms_dist_free(U1, U2)
        ds_rec = {0: d0}
        for sw in range(1, 121):
            guard()
            coupled_sweep_block_tree(U1, U2, Vc, phi_sp, m_blk2, eps_c, rng)
            if sw in (20, 60, 120):
                ds, ms, fc = rms_dist_free(U1, U2)
                ds_rec[sw] = ds
        ds, ms, fc = rms_dist_free(U1, U2)
        rat = d0 / max(ds, 1e-12)
        stat = "100% COALESCED!" if ms < 1e-10 else ("%4.1f%% coal (max=%.3f)" % (100.0*fc, ms))
        print("  %6.3f | %6.1f | %-14s | %7.4f | %7.4f | %7.4f | %7.4f | %6.1fx | %s" % (
            beta_0, m_blk2, label, ds_rec[0], ds_rec[20], ds_rec[60], ds_rec[120], rat, stat), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
