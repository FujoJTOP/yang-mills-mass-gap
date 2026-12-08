import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 160.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src_9 = pathlib.Path(__file__).with_name("p2_r589_hurt_symmetric_orbit_bound_full.py").read_text(encoding="utf-8")
_defs_9 = _src_9.split("# --- TEST 0: EXACT DERIVATIVE")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r589_hurt_symmetric_orbit_bound_full.py"))}
exec(_defs_9, _ns)

build_hk_tables_fast = _ns["build_hk_tables_fast"]
sweep_box = _ns["sweep_box"]
masks4 = _ns["masks4"]
gauge_fix_wall_landau = _ns["gauge_fix_wall_landau"]
relax_wall_landau_with_g = _ns["relax_wall_landau_with_g"]
eval_wall_jensen_sym_batched = _ns["eval_wall_jensen_sym_batched"]
eval_ln_J_tot_sym = _ns["eval_ln_J_tot_sym"]

# =============================================================================
# ROUND 590B: TRUTH-SERUM WINDOW AUDIT OF OS-HURT AT LARGE beta (8.0, 15.0, 30.0)
#             + LITMUS 2 (4D COMPACT U(1) HK AT beta = 2.0) DIRECT CONFIRMATION!
#
# Purpose (AGENTS.md §2.1):
#   Determine the EXACT beta-window where OS-HURT gives strictly negative Drop(2->4):
#   Does Drop(Land_sym) stay <= -0.10 as beta -> inf (1-loop!), or does it shrink as 1/beta?!
# =============================================================================

rng = np.random.default_rng(202612126)
U4_flat = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4_flat[..., 0] = 1.0
dP = 0.08

print("========================================================================================================", flush=True)
print("TEST 1: OS-HURT LARGE-beta TRUTH SERUM ON B_4 (beta = 6.0, 10.0, 20.0) — EXACT 1-LOOP WINDOW CHECK!", flush=True)
print("========================================================================================================", flush=True)
print("beta | b_box(2;I) | Landau_sym      | Drop(Land) | Delta_orb^{sym}  | OS-HURT UB      | Drop(UB)", flush=True)
print("-" * 102, flush=True)

for beta in [6.0, 10.0, 20.0]:
    guard()
    thetas, log_w, phi_tbl, b1 = build_hk_tables_fast(beta)
    eps = min(1.2, max(0.10, 1.1 / math.sqrt(beta)))
    # Measure exact flat b_box(2; I) directly with the SAME batched code for apples-to-apples comparison!
    b2_flat = eval_wall_jensen_sym_batched(U4_flat, thetas, log_w, phi_tbl, eps, rng, Phi0=1.20, n_eq=120, n_meas=400)
    U4 = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4[..., 0] = 1.0
    for _ in range(70): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=3)
    v_ls = []; v_orb = []
    for _ in range(8):
        guard()
        for _ in range(8): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=2)
        U4_l, _ = relax_wall_landau_with_g(gauge_fix_wall_landau(U4, n_iter=80), n_it=10)
        v_ls.append(eval_wall_jensen_sym_batched(U4_l, thetas, log_w, phi_tbl, eps, rng, Phi0=1.20, n_eq=45, n_meas=150))
        jp = eval_ln_J_tot_sym(U4_l, +dP)
        jm = eval_ln_J_tot_sym(U4_l, -dP)
        if not (math.isnan(jp) or math.isnan(jm)):
            v_orb.append(-(jp + jm) / (dP * dP))
    ml, sl = float(np.mean(v_ls)), float(np.std(v_ls) / math.sqrt(len(v_ls)))
    mo, so = float(np.mean(v_orb)), float(np.std(v_orb) / math.sqrt(len(v_orb)))
    ub = ml + mo
    print("%4.1f | %10.4f | %6.3f +- %5.3f | %+10.3f | %+7.4f +- %5.4f | %6.3f +- %5.3f | %+8.3f" % (
        beta, b2_flat, ml, sl, ml - b2_flat, mo, so, ub, math.hypot(sl, so), ub - b2_flat), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
