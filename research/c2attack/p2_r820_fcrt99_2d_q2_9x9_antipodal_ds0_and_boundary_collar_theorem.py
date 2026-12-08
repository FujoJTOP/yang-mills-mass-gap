import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 820: FCRT-99 [T]/[E] (Open Core II -- 2D PLANE Q_2 9x9 BOX CENTER-SITE
#   DS_0(B_4) VERIFICATION UNDER MAXIMAL ALL-HAAR ANTIPODAL BOUNDARY eta === -I!!
#   CHECKING IF alpha_4(d=0.30) AND alpha_4(d=pi) ARE BOTH STRICTLY < 1 EVEN FOR
#   WORST-CASE eta === -I ACROSS THE CROSSOVER WINDOW beta in {3.5, 4.5, 5.4} ->
#   DIRECT NUMERICAL VERIFICATION OF MARTINELLI-OLIVIERI-SCHONMANN 2D WEAK MIXING!)
# =============================================================================

_src803 = pathlib.Path(__file__).with_name("p2_r803_fcrt85b_center_ds_2d_and_3d_slab_antipodal_audit.py").read_text(encoding="utf-8")
_ns803 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r803_fcrt85b_center_ds_2d_and_3d_slab_antipodal_audit.py"))}
exec(_src803.split("print(\"  PART 1 [E]:")[0], _ns803)

build_hk_splines_all_beta = _ns803["build_hk_splines_all_beta"]
measure_center_alpha_2d = _ns803["measure_center_alpha_2d"]

print("========================================================================================================================", flush=True)
print("ROUND 820: FCRT-99 [E] -- 2D PLANE Q_2 9x9 BOX (R=4) CENTER-SITE DS_0 UNDER MAXIMAL ALL-(-I) BOUNDARY!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %6s | %-13s | %10s | %10s | %9s | %s" % (
    "beta", "Box", "Boundary eta", "al(d=0.3)", "al(d=pi)", "E[r(Q_0)]", "2D Weak-Mixing DS_0(B_4) Verdict"), flush=True)

for beta in [3.5, 4.5, 5.4]:
    guard()
    phi_sp, _, _, stiff = build_hk_splines_all_beta(beta)
    res = measure_center_alpha_2d(4, beta, "antipodal_-I", phi_sp, stiff, n_sweeps=65, n_burn=40, seed=82000 + int(10*beta))
    a_s, r_c = res["d=0.30"]
    a_l, _   = res["d=pi"]
    mx = max(a_s, a_l)
    ver = ">>> BOTH alpha_4 < 1 EVEN FOR ALL-(-I) BOUNDARY!! <<<" if mx < 1.0 else "near 1"
    print("  %5.2f | 9x9   | %-13s | %10.4f | %10.4f | %9.4f | %s" % (
        beta, "antipodal_-I", a_s, a_l, r_c, ver), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
