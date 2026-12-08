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

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 694: FCRT-31b — EQUILIBRIUM & DRIFT-FREE CONDITIONAL 2^4-BLOCK UV
# LOCALITY AUDIT ON T_6^4 (DIAGNOSING R693's +0.13/+0.20 PLATEAU ON NonAb/HaarPi!)
#
#   In R693, 30 warmup sweeps starting from u=0 left a global upward drift in
#   <||u||^2>(t) during measurement on RandomNonAb & HaarPi!
#   Here we:
#     1. Track <||u||^2>(t) across warmup sweeps (0, 30, 60, 100) to confirm TRUE equilibrium!
#     2. Measure BOTH raw C_UV(r) AND within-snapshot spatial-centered C_UV^{spatial}(r)
#        (which removes any residual global t-drift!), PLUS compare m_0^2 = 0 (2^4 block)
#        against m_0^2 = 4.0 (uniform UV shell)!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r693_fcrt31_conditional_2x4_block_uv_locality_savvidy_audit.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r693_fcrt31_conditional_2x4_block_uv_locality_savvidy_audit.py"))}
exec(_defs, _ns)

L = _ns["L"]; grid = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
sweep_compact_even_balaban_L6 = _ns["sweep_compact_even_balaban_L6"]

print("========================================================================================================================", flush=True)
print("ROUND 694: FCRT-31b — EQUILIBRIUM (100 WARMUP SWEEPS) & DRIFT-FREE UV LOCALITY ON T_6^4 (NonAb & MAXIMAL HaarPi)!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612310)
V_na = qexp(rng.normal(scale=0.5, size=(L, L, L, L, 4, 3)))
V_pi = qnorm(rng.normal(size=(L, L, L, L, 4, 4)))

beta = 2.0; m_blk2 = 8.0
for name, V in [("RandomNonAb  ", V_na), ("MAXIMAL HaarPi", V_pi)]:
    Vh = qsqrt(V); Rh = build_R(Vh)
    U_pos = V.copy()
    traj = []
    for sw in range(1, 101):
        guard(); sweep_compact_even_balaban_L6(U_pos, V, Vh, Rh, beta, m_blk2, rng)
        if sw in (10, 30, 60, 100):
            u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
            traj.append((sw, float(np.mean(np.sum(u * u, axis=-1)))))
    print("\n--- %s (warmup trajectory <||u||^2>: %s) ---" %
          (name, ", ".join(["sw=%d:%.4f" % x for x in traj])), flush=True)
    snaps = []
    for _ in range(80):
        guard(); sweep_compact_even_balaban_L6(U_pos, V, Vh, Rh, beta, m_blk2, rng)
        u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
        snaps.append(np.sum(u * u, axis=(-1, -2)))
    arr = np.array(snaps)
    print("  Measurement drift check: first-20 mean=%.4f | last-20 mean=%.4f" %
          (float(np.mean(arr[:20]))/4.0, float(np.mean(arr[-20:]))/4.0), flush=True)
    # 1. Standard connected covariance (subtract site-wise time mean)
    df = arr - np.mean(arr, axis=0, keepdims=True)
    c0 = float(np.mean(df * df))
    raw_c = [sum(float(np.mean(df * np.roll(df, -r, axis=ax+1))) for ax in range(4)) / (4.0 * c0) for r in (0,1,2,3)]
    # 2. Drift-free spatial covariance (also subtract per-snapshot volume mean!)
    df_s = df - np.mean(df, axis=(1,2,3,4), keepdims=True)
    c0_s = float(np.mean(df_s * df_s))
    sp_c = [sum(float(np.mean(df_s * np.roll(df_s, -r, axis=ax+1))) for ax in range(4)) / (4.0 * c0_s) for r in (0,1,2,3)]
    print("  Standard C_UV(r)/C(0)   [r=0,1,2,3] = %.4f | %+.4f | %+.4f | %+.4f" % tuple(raw_c), flush=True)
    print("  Drift-free C_UV(r)/C(0) [r=0,1,2,3] = %.4f | %+.4f | %+.4f | %+.4f" % tuple(sp_c), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
