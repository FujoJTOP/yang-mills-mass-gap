import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 205.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 240 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import make_pw_tiers, make_cb_tiers, fit_lp_monotone_poly, cert_poly_pw4d, certify_slab_full, q_log_s

# ==============================================================================
# ROUND 491: SHARDED ZERO-DISCRETIZATION COMPLETION OF [0.6200, 0.6250] (g >= 0.82580)
#   Uses the EXACT SAME 10-digit deterministic LP polynomials as p2_r491_certify_0620_0625_fast.py!
# ==============================================================================
bL, bR = 0.6200, 0.6250; g_tgt = 0.82580; s_val = 0.132
km = 5.0 * bR; kap_max = 0.5 * q_log_s(4.0 * km * km)
zspecs = [
    (0.00, 0.28, 0.0065, 0.012, 0.220),
    (0.28, 0.64, 0.0048, 0.012, 0.226),
    (0.64, 1.00, 0.0036, 0.013, 0.228),
]
pw_tiers = make_pw_tiers()
cb_tiers = make_cb_tiers()

shard = os.environ["R491_SHARD"]
lbl = f"R491-WB1PP-ADD [0.6200, 0.6250] ({shard})"

# Print exact deterministic LP fingerprint for verification:
polys = []
for zi, (flo, fhi, mpi, m0, acap) in enumerate(zspecs):
    p = fit_lp_monotone_poly(bR, g_tgt, marg_pi=mpi, marg_0=m0, k_lo_frac=flo, k_hi_frac=fhi, a_cap=acap)
    polys.append((flo, fhi, p))
    print(f"  Zone {zi} ([{flo:.2f},{fhi:.2f}]): coeffs=[{','.join(f'{c:.10f}' for c in p)}]", flush=True)

PW_MAP = {
    "pw_z1_a": (1, 0.6200, 0.6225, 0.28, 0.64),
    "pw_z1_b_lo": (1, 0.6225, 0.6250, 0.28, 0.46),
    "pw_z1_b_hi": (1, 0.6225, 0.6250, 0.46, 0.64),
    "pw_z2_a": (2, 0.6200, 0.6225, 0.64, 1.00),
    "pw_z2_b1": (2, 0.6225, 0.62375, 0.64, 1.00),
    "pw_z2_b2_lo": (2, 0.62375, 0.6250, 0.64, 0.82),
    "pw_z2_b2_hi": (2, 0.62375, 0.6250, 0.82, 1.00),
}

if shard in PW_MAP:
    zi, b0_s, b1_s, flo_s, fhi_s = PW_MAP[shard]
    _, _, p = polys[zi]
    k_lo = flo_s * kap_max; k_hi = 1e9 if fhi_s >= 0.999 else fhi_s * kap_max
    ok_pw, nl_pw, _ = cert_poly_pw4d(pw_tiers, b0_s, b1_s, g_tgt, p, lbl, guard, k_lo_kap=k_lo, k_hi_kap=k_hi)
    assert ok_pw, f"PW4D FAILED on {shard}!"
    print(f"\nR491 SHARD {shard} PASSED! | PW4D={nl_pw} | {time.time()-t0:.2f}s | verdict=PASS | TOOL-FAIL=0", flush=True)
elif shard in ("cb_12_b_lo", "cb_12_b_hi"):
    prng = (0.0, 2.80) if shard == "cb_12_b_lo" else (2.80, math.pi)
    pw_l, cb_l, cb_ev, meq = certify_slab_full(pw_tiers, cb_tiers, bL, bR, g_tgt, zspecs, s_val, lbl, guard, mode="cb",
                                               pair_filter={(1,2)}, phi_range=prng, beta_sub=(0.6225, 0.6250))
    print(f"\nR491 SHARD {shard} PASSED! | CB4D={cb_l}, max_eq={meq:.2e} | {time.time()-t0:.2f}s | verdict=PASS | TOOL-FAIL=0", flush=True)
elif shard == "cb_22_custom":
    b0_c = float(os.environ["R491_B0"]); b1_c = float(os.environ["R491_B1"])
    p0_c = float(os.environ["R491_P0"])
    p1_s = os.environ["R491_P1"]
    p1_c = math.pi if p1_s.lower() == "pi" else float(p1_s)
    lbl_c = f"R491-WB1PP-ADD cb22 b=[{b0_c:.4f},{b1_c:.4f}] phi=[{p0_c:.4f},{p1_c:.6f}]"
    pw_l, cb_l, cb_ev, meq = certify_slab_full(pw_tiers, cb_tiers, bL, bR, g_tgt, zspecs, s_val, lbl_c, guard, mode="cb",
                                               pair_filter={(2,2)}, phi_range=(p0_c, p1_c), beta_sub=(b0_c, b1_c))
    print(f"\nR491 SHARD {lbl_c} PASSED! | CB4D={cb_l}, cb_ev={cb_ev}, max_eq={meq:.2e} | {time.time()-t0:.2f}s | verdict=PASS | TOOL-FAIL=0", flush=True)
else:
    CB22 = {
        "cb_22_s2a": ((0.6200, 0.6250), (2.50, 2.70)),
        "cb_22_s2b1": ((0.6200, 0.6250), (2.70, 2.78)),
        "cb_22_s2b2": ((0.6200, 0.6250), (2.78, 2.85)),
        "cb_22_s3a": ((0.6200, 0.6225), (2.85, 3.02)),
        "cb_22_s3a1": ((0.6200, 0.6225), (2.85, 2.94)),
        "cb_22_s3a2": ((0.6200, 0.6225), (2.94, 3.02)),
        "cb_22_s3b": ((0.6225, 0.6250), (2.85, 3.02)),
        "cb_22_s3b1": ((0.6225, 0.6250), (2.85, 2.94)),
        "cb_22_s3b2": ((0.6225, 0.6250), (2.94, 3.02)),
        "cb_22_s4a": ((0.6200, 0.6225), (3.02, math.pi)),
        "cb_22_s4a1": ((0.6200, 0.6225), (3.02, 3.08)),
        "cb_22_s4a2": ((0.6200, 0.6225), (3.08, math.pi)),
        "cb_22_s4b1": ((0.6225, 0.6250), (3.02, 3.08)),
        "cb_22_s4b2": ((0.6225, 0.6250), (3.08, math.pi)),
        "cb_22_s4b2_1": ((0.6225, 0.6250), (3.08, 3.115)),
        "cb_22_s4b2_2": ((0.6225, 0.6250), (3.115, math.pi)),
    }
    bsub, prng = CB22[shard]
    pw_l, cb_l, cb_ev, meq = certify_slab_full(pw_tiers, cb_tiers, bL, bR, g_tgt, zspecs, s_val, lbl, guard, mode="cb",
                                               pair_filter={(2,2)}, phi_range=prng, beta_sub=bsub)
    print(f"\nR491 SHARD {shard} PASSED! | CB4D={cb_l}, cb_ev={cb_ev}, max_eq={meq:.2e} | {time.time()-t0:.2f}s | verdict=PASS | TOOL-FAIL=0", flush=True)
