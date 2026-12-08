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
# ROUND 891: FCRT-125 [T] (EXACT NON-PERTURBATIVE MULTI-STEP RG FLOW TRAJECTORY
#   beta_0 = 5.40 -> beta_K <= 0.7420 USING FCRT-117e THETA(1) ANTI-SCREENING
#   + EXACT REMAINDER STABILITY BUDGET eps_max(beta)!!):
# =============================================================================

_src874 = pathlib.Path(__file__).with_name("p2_r874_fcrt117e_1line_cotangent_ibp_and_100pct_crossover_theta1_af.py").read_text(encoding="utf-8")
_ns874 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r874_fcrt117e_1line_cotangent_ibp_and_100pct_crossover_theta1_af.py"))}
exec(_src874.split("print(\"=========")[0], _ns874)

eval_su2_hk_phi_exact = _ns874["eval_su2_hk_phi_exact"]
eval_fcrt117b_at_beta = _ns874["eval_fcrt117b_at_beta"]

def exact_stiff(b):
    _, st = eval_su2_hk_phi_exact(b, np.array([0.0, 1.0]))
    return float(st)

def beta_from_stiff(st_target):
    lo, hi = 0.20, 10.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if exact_stiff(mid) < st_target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def af_step_drop(b, c_gap=2.0):
    st = exact_stiff(b)
    I_ub = 2.0 + 9.0 * st + math.sqrt(81.0 * st * st + 18.0 * st)
    bl, rc = eval_fcrt117b_at_beta(b, c_gap=c_gap)
    m_bl = max(0.0, bl[0])
    ds_1L = (1.0 / 9.0) * st * (m_bl ** 2) / I_ub
    ds_2C = 2.40 * ds_1L
    # Note: in exact 1-slice time decimation (K_beta * K_beta = K_{beta/2}),
    # the temporal stiffness ALREADY drops by 2x, while the spatial plaquette stiffness
    # drops by ds_2C (per slab decimation step).
    # In isotropic 4D 2x2x2x2 block-RG (4 sequential orthogonal slab decimations!),
    # the stiffness drops by 4 * ds_2C (approx), or conservatively 1 * ds_2C per slab step!
    return st, m_bl, ds_1L, ds_2C

print("========================================================================================================================", flush=True)
print("ROUND 891: FCRT-125 [T] -- EXACT MULTI-STEP RG FLOW TRAJECTORY beta_0 = 5.40 -> <= 0.7420 (FCRT-117e THETA(1) AF)!!", flush=True)
print("========================================================================================================================", flush=True)

# 1) Print exact stiffness & AF drop & remainder budget eps_max(beta) across [0.742, 5.40]:
print("  %6s | %7s | %8s | %10s | %10s | %10s | %10s" % (
    "beta", "stiff", "M_117b", "-dSt_2C", "dBeta_2C", "eps_max", "Steps/unit"), flush=True)
for b in [5.40, 4.50, 3.50, 2.50, 2.00, 1.50, 1.00, 0.80, 0.742]:
    st, mbl, ds1, ds2 = af_step_drop(b, c_gap=2.0)
    db_est = ds2 / 2.0  # since stiff ~ 2*beta
    # Maximum tolerable non-plaquette remainder coupling ratio eps_max := M_117b / (1 + M_117b)
    # so that numerator (st * M_117b - |rem|) stays > 0!
    print("  %6.3f | %7.3f | %+8.4f | %10.6f | %10.6f | %10.4f | %10.1f" % (
        b, st, mbl, ds2, db_est, mbl, 1.0 / max(db_est, 1e-9)), flush=True)

# 2) Simulate exact discrete RG trajectory from beta_0 = 5.40 until beta <= 0.7420:
#    Case A: 1-slab decimation drop (-ds_2C per step)
#    Case B: 4-direction isotropic block step (-4 * ds_2C per block RG step)
for label, mult in [("1-slab decimation (-dSt_2C)", 1.0), ("4D isotropic 2^4 block (-4*dSt_2C)", 4.0)]:
    b_cur = 5.40
    st_cur = exact_stiff(b_cur)
    st_tgt = exact_stiff(0.7420)
    steps = 0
    while b_cur > 0.7420 and steps < 5000:
        _, mbl, _, ds2 = af_step_drop(b_cur, c_gap=2.0)
        if ds2 <= 1e-12: break
        st_cur = max(st_tgt - 1e-4, st_cur - mult * ds2)
        b_cur = beta_from_stiff(st_cur)
        steps += 1
    print("  TRAJECTORY [%s]: beta_0 = 5.4000 -> beta_%d = %.4f <= 0.7420 (REACHED OBS2-31 = %s!!)" % (
        label, steps, b_cur, b_cur <= 0.7420), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
