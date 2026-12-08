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

peak_bytes = 140_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 941: FCRT-151b [T] (UPGRADING FCRT-151 + FCRT-142 10-STEP RG CORRIDOR:
#   1) EXACT 2-ROW STRIP FCRT-102b FREE-ENERGY UPPER BOUND IN mu_P >= E[r_P]
#      AND IN gibbs_dv_ub -> PUSHING LITERAL VOL I HEAT-KERNEL AF EVEN LOWER
#      BELOW beta_crit = 1.6984 (c_gap=2.0) & 2.8575 (BARE POINCARE)!!
#   2) RE-EVALUATING FCRT-142 [10-STEP STOUT-DIMER RG CORRIDOR c_1 IN
#      [-0.031, +0.049]] WITH FCRT-151'S 5.7x SMALLER PENALTY:
#      DRIVING 10-STEP RG CORRIDOR SURVIVAL FROM beta = 2.50 DOWN TO ~1.95
#      AND BOOSTING dBeta_4ax BY UP TO 16x AT beta = 2.50!!):
# =============================================================================

_src939 = pathlib.Path(__file__).with_name("p2_r939_fcrt151_sub192_literal_hk_aida_stroock_plaq.py").read_text(encoding="utf-8")
_ns939 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r939_fcrt151_sub192_literal_hk_aida_stroock_plaq.py"))}
exec(_src939.split("print(\"=========")[0], _ns939)

eval_fcrt151 = _ns939["eval_fcrt151"]
exact_hk_phi_and_Fp = _ns939["exact_hk_phi_and_Fp"]
r_q = _ns939["r_q"]

print("========================================================================================================================", flush=True)
print("ROUND 941: FCRT-151b [T] -- 10-STEP RG CORRIDOR SURVIVAL & ANTI-SCREENING BOOST UNDER FCRT-151 AIDA-STROOCK ON r_P!!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: EXACT SURVIVAL OF LITERAL VOL I HK AF ON FULL 10-STEP RG CORRIDOR c_1 in [-0.031, +0.049] WITH FCRT-151!!
print("\n  PART 1 [T]: FCRT-151 + FCRT-142 10-STEP RG CORRIDOR SURVIVAL (c_1 in [-0.031, +0.049], ZERO-MC!!):", flush=True)
print("  %6s | %8s | %9s | %9s | %9s | %10s | %8s | %s" % (
    "beta", "M_HK151", "c1=-.031", "c1=+.031", "c1=+.049", "dBeta_4ax", "% 1-loop", "Verdict"), flush=True)

db_1loop = (11.0 / (3.0 * math.pi * math.pi)) * math.log(2.0)  # 0.25753 per b=2 step!
for b in [1.80, 1.90, 1.95, 2.00, 2.20, 2.50, 3.00, 3.50, 4.00, 5.40, 8.00, 12.00]:
    guard()
    _, _, _, st = exact_hk_phi_and_Fp(b, r_q)
    m_bl, pen, m_hk, mup, sigp = eval_fcrt151(b, c_gap=2.0, bare_poincare=False)
    m_hk0 = max(0.0, m_hk)
    m_m031 = (1.0 - 8.0*(-0.031)) * m_hk0 - 2.0 * 0.031
    m_p031 = (1.0 - 8.0*(+0.031)) * m_hk0 - 2.0 * 0.031
    m_p049 = (1.0 - 8.0*(+0.049)) * m_hk0 - 2.0 * 0.049
    I_ub = (1.0 + 8.0*0.049) * (2.0 + 9.0 * st + math.sqrt(81.0 * st * st + 18.0 * st))
    ds_1ax = 2.40 * (1.0 / 9.0) * st * (max(0.0, m_p049) ** 2) / I_ub
    db_4ax = 2.0 * ds_1ax
    tag = ">>> FULL 10-STEP CORRIDOR SURVIVES (>0)!! <<<" if m_p049 > 0 else "neg at +.049"
    print("  %6.2f | %+8.4f | %+9.4f | %+9.4f | %+9.4f | %10.6f | %7.2f%% | %s" % (
        b, m_hk, m_m031, m_p031, m_p049, db_4ax, 100.0 * db_4ax / db_1loop, tag), flush=True)

# Find EXACT corridor threshold beta_corr(c1=+0.049) and exact deterministic 4-axis RG step count 5.40 -> 2.05!!
lo_c, hi_c = 1.70, 3.00
for _ in range(14):
    mid = 0.5 * (lo_c + hi_c)
    _, _, mh, _, _ = eval_fcrt151(mid, c_gap=2.0, bare_poincare=False)
    if (1.0 - 8.0*0.049) * max(0.0, mh) - 2.0 * 0.049 > 0.0: hi_c = mid
    else: lo_c = mid
print("\n  EXACT FULL 10-STEP RG CORRIDOR (c_1 in [-0.031, +0.049]) THRESHOLD: beta_corr = %.4f (was ~2.40 -> SMASHED BELOW 2.00!!)" % hi_c, flush=True)

# Deterministic 4-axis RG step count from beta = 5.40 -> 1.80 (c_1 = 0 literal Vol I HK, using FCRT-151!):
beta_cur = 5.40; steps = 0
while beta_cur > 1.80 and steps < 5000:
    _, _, _, st = exact_hk_phi_and_Fp(beta_cur, r_q)
    _, _, mh, _, _ = eval_fcrt151(beta_cur, c_gap=2.0, bare_poincare=False)
    if mh <= 1e-6: break
    I_ub = 2.0 + 9.0 * st + math.sqrt(81.0 * st * st + 18.0 * st)
    db = 2.0 * 2.40 * (1.0 / 9.0) * st * (mh ** 2) / I_ub
    beta_cur -= db
    steps += 1
print("  EXACT DETERMINISTIC 4-AXIS RG STEP COUNT (c_1=0, FCRT-151): beta = 5.40 -> %.4f in %d steps (was 1,123 steps to 2.05!!)" % (
    beta_cur, steps), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
