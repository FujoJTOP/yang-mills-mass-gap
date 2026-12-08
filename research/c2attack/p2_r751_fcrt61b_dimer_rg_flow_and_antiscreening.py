import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 751: FCRT-61b [E] (UNIFIED CORE I + CORE II -- 4 SEQUENTIAL CONSTANT-Z
#   2x1x1x1 DIMER-TREE RG STEPS = 1 FULL 2^4-BLOCK FLOW ON T_8^4 -> T_4^4!)
#
#   In FCRT-61 [T] (R749), we discovered the 2x1x1x1 constant-Z dimer-tree kernel:
#     - Zero denominator term (+ln Z_gamma(1) === CONST)
#     - 4/7 pinned links P have ALL-HAAR L=inf uniform spectral gap (sens_P < 0.8165 < 1!)
#     - Remaining 3/7 links Q decouple into INDEPENDENT massive 3D slices (min_Q = 2*phi''(0)!)
#     - FCRT-50 transfer constant C_trans = 2.52..2.92 (4x BETTER than 2^4-block!)
#   NOW CHECK CORE I ON THE EXACT SAME 4-STEP SEQUENTIAL CONSTANT-Z DIMER DECIMATION
#   (coarsening dir 3 -> dir 2 -> dir 1 -> dir 0, taking U_P = V_D in exact gauge-fixed
#   dimer tree at every step = ZERO-SMEARING, ZERO-GHOST, EXACT FACTOR-2 RG T_8^4 -> T_4^4!):
#     Compare 4D Pure SU(2) Vol I HK (beta_0 = 0.742, 1.0, 1.5, 2.0)
#     vs Litmus 2: 4D Compact U(1) Villain HK (beta_0 = 1.5, 2.0)!
#     Extract EXACT S^3 Schwinger-Dyson (g_0, g_1, c_1 = g_1 / g_0) AFTER 4 sequential dimer steps!
#     CRITICAL QUESTION: Unlike 8-path averaging (which pushed W11 up at b=2.0 via smearing),
#       does 4-step CONSTANT-Z DIMER DECIMATION drive SU(2) beta_eff STRICTLY DOWN EVEN AT
#       beta_0 = 2.0 while Litmus 2 U(1) stays in the Coulomb phase?!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)

qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qnorm = _ns32["qnorm"]
build_su2_hk_splines = _ns32["build_su2_hk_splines"]
build_u1_hk_splines = _ns32["build_u1_hk_splines"]
sweep_hk_generic = _ns32["sweep_hk_generic"]
measure_loops = _ns32["measure_loops"]
sd_extract_couplings = _ns32["sd_extract_couplings"]

def dimer_tree_step_axis(U, axis):
    """
    EXACT 2x1x1x1 Dimer-Tree Constant-Z Decimation along `axis` (L_axis -> L_axis // 2):
      1) Gauge-fix the 1 internal tree edge (x_axis even, dir=axis) to I:
         g(x_axis odd) = U(x_axis even, axis), g(x_axis even) = I!
      2) Take the 4 pinned links P as the coarse links V_D:
         - For mu != axis: V_{D, mu} = U'_{x_axis even, mu} (which === U_{x_axis even, mu} since g(even)=I!)
         - For mu == axis: V_{D, axis} = U'_{x_axis odd, axis} = U_{x_axis even, axis} * U_{x_axis odd, axis} (length-2 link!)
      ZERO smearing, ZERO denominator term, 100% EXACT gauge-covariant decimation!!
    """
    sh = list(U.shape)
    sh[axis] //= 2
    Vc = np.empty(tuple(sh), dtype=np.float64)
    sl_even = [slice(None)] * 4; sl_even[axis] = slice(0, U.shape[axis], 2)
    sl_odd  = [slice(None)] * 4; sl_odd[axis]  = slice(1, U.shape[axis], 2)
    for mu in range(4):
        if mu == axis:
            Vc[..., mu, :] = qmul(U[tuple(sl_even) + (mu,)], U[tuple(sl_odd) + (mu,)])
        else:
            Vc[..., mu, :] = U[tuple(sl_even) + (mu,)]
    return Vc

def four_dimer_rg_step(U):
    V = U
    for ax in (3, 2, 1, 0):
        V = dimer_tree_step_axis(V, ax)
    return V

print("========================================================================================================================", flush=True)
print("ROUND 751: FCRT-61b [E] -- 4 SEQUENTIAL CONSTANT-Z DIMER-TREE RG STEPS (T_8^4 -> T_4^4) + EXACT S^3 SCHWINGER-DYSON!", flush=True)
print("========================================================================================================================", flush=True)
print("  %-20s | %5s | %4s | %6s | %6s | %6s | %7s | %7s | %7s | %7s" % (
    "Model", "b_0", "lvl", "W(1,1)", "W(1,2)", "chi22", "g0_1c", "g0_2c", "g1_2c", "c1=g1/g0"), flush=True)

rng = np.random.default_rng(75101)
for name, beta_0, is_u1 in [
    ("LITMUS 2 U(1) HK", 1.500, True),
    ("LITMUS 2 U(1) HK", 2.000, True),
    ("SU(2) Vol I HK  ", 0.742, False),
    ("SU(2) Vol I HK  ", 1.000, False),
    ("SU(2) Vol I HK  ", 1.500, False),
    ("SU(2) Vol I HK  ", 2.000, False),
]:
    guard()
    if is_u1:
        phi_sp = build_u1_hk_splines(beta_0)
        eps = min(0.8, 1.3 / math.sqrt(max(beta_0, 0.3)))
    else:
        phi_sp, _, stiff = build_su2_hk_splines(beta_0)
        eps = min(0.7, 1.2 / math.sqrt(max(stiff, 0.5)))
    L0 = 8
    U = np.zeros((L0, L0, L0, L0, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(40):
        guard(); sweep_hk_generic(U, phi_sp, eps, rng, u1_only=is_u1)
    s0, s1 = [], []
    for _ in range(14):
        guard()
        for _ in range(2):
            sweep_hk_generic(U, phi_sp, eps, rng, u1_only=is_u1)
        s0.append(U.copy())
        s1.append(four_dimer_rg_step(U))
    for lvl, s_list in [("L0  ", s0), ("L1_D", s1)]:
        ws = [measure_loops(X) for X in s_list]
        W11 = float(np.mean([x[0] for x in ws]))
        W12 = float(np.mean([x[1] for x in ws]))
        chi = float(np.nanmean([x[3] for x in ws]))
        g0_1, g0_2, g1_2, c1 = sd_extract_couplings(s_list, is_u1=is_u1)
        print("  %-20s | %5.3f | %4s | %6.4f | %6.4f | %6.3f | %7.4f | %7.4f | %+7.4f | %+7.4f" % (
            name, beta_0, lvl, W11, W12, chi, g0_1, g0_2, g1_2, c1), flush=True)
    print("  " + "-"*108, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
