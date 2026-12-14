"""
Track B147 PART 0 (p2_r1442a0):
  1. Unit-test continuous-(beta, r) Lipschitz-guarded [U39-C2-KR-LIP [T]] & [U38B-WH-LIP [T]] vs D8a benchmark (0/6 viols!).
  2. Check Peierls legality of [1.1875, 1.203125]@1.260 vs @1.265.
  3. Test ZERO-NEW-SEAL closures on MID gaps:
     - Existing D8b same-rc 2-pt KR: [1.625, 1.660]@1.140 & [1.875, 1.900]@1.100!
     - Free 1-pt WH_lip sub-split: [1.203125, 1.2109375] & [1.2109375, 1.218750] (E11 1.203125@1.260)!
     - Free 1-pt WH_lip sub-split: [1.40625, 1.421875] & [1.421875, 1.4375] (E10 1.375@1.180)!
"""
import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()

print("\n=== PART 0A [T]: CONTINUOUS (beta, r) LIPSCHITZ GUARD AUDIT FOR [U39-C2-KR-LIP] & [U38B-WH-LIP] ===", flush=True)
for bL, bR, rc, live_sag in [
    (1.2500, 1.28125, 1.260, (2.29 - 2.21) * 0.03125),
    (1.5000, 1.56250, 1.140, (2.44 - 2.36) * 0.06250),
    (2.0000, 2.06250, 1.110, (0.10 - 0.00) * 0.06250),
    (2.5000, 2.62500, 1.020, (1.99 - 1.89) * 0.12500),
    (3.0000, 3.25000, 0.960, (5.14 - 4.69) * 0.25000),
    (4.5000, 5.40000, 0.850, (14.15 - 11.40) * 0.9000),
]:
    r_lip = H.compute_rigorous_M2_KR_lip(bL, bR, rc)
    r_d8 = H.d8a.compute_rigorous_M2_KR(bL, bR, rc)
    sag_lip = ((bR - bL) ** 2) * r_lip["M2"] / 8.0
    assert sag_lip >= live_sag and r_lip["M2"] >= r_d8["M2"] * 0.99
    print("  [%.4f,%.5f]@%.3f: M2_d8=%.1f -> M2_lip=%.1f (n_b=%d, +%.2f%%) | sag_lip=%.4f >= live=%.4f (%.1fx) -> PASS" % (
        bL, bR, rc, r_d8["M2"], r_lip["M2"], r_lip["n_b"], 100.*(r_lip["M2"]/r_d8["M2"] - 1.), sag_lip, live_sag, sag_lip/max(1e-6, live_sag)), flush=True)

print("\n=== PART 0B: PEIERLS LEGALITY CHECK [1.1875, 1.203125]@1.260 vs @1.265 ===", flush=True)
eng118, db118, _, _ = E.get_eng_pk6(1.1875)
Fub1203 = H.ensure_fub_knot(1.203125)
for rc_t in (1.260, 1.265):
    ic, mc, _ = E.best_I_u37(eng118, db118, Fub1203, rc_t)
    print("  [1.187500, 1.203125]_V1 @rc=%.3f: I_U37D=%.5f M=%d -> %s" % (rc_t, ic, mc, "LEGAL*" if (ic > 1e-5 and mc <= 12) else "ILLEGAL"), flush=True)

print("\n=== PART 0C [T]: ZERO-NEW-SEAL CLOSURES (D8b SAME-rc 2-PT KR + FREE SUB-SPLITS, ZERO-CUTOFF 2S_Full) ===", flush=True)
E4_1500 = [(0.05, 16.85), (0.50, 16.40), (1.00, 15.80), (1.50, 15.01), (2.00, 14.13), (2.50, 12.99)]
D8B_1750_114 = [(2.50, 8.85)]
E4_1750 = [(0.05, 18.73), (0.50, 18.13), (1.00, 17.32), (1.50, 16.37), (2.00, 14.97)]
D8B_2000_110 = [(2.00, 10.93)]
E11_1203 = [(0.05, 11.95), (1.00, 11.09), (1.50, 10.38), (2.00, 9.52), (2.50, 8.37)]
E10_1375 = [(0.05, 14.12), (1.00, 12.94), (1.50, 12.18), (2.00, 11.21), (2.50, 9.95)]

# 1. Existing D8b same-rc 2-pt KR on [1.625, 1.660]@1.140 and [1.875, 1.900]@1.100:
H.audit_capw_2s_full_kr(1.625000, 1.660000, 1.500000, 1.750000, 1.140, E4_1500, D8B_1750_114, "E4+D8b(1.50/1.75@1.14)", do_mc=True)
H.audit_capw_2s_full_kr(1.875000, 1.900000, 1.750000, 2.000000, 1.100, E4_1750, D8B_2000_110, "E4+D8b(1.75/2.00@1.10)", do_mc=True)
# 2. Free 1-pt WH_lip sub-splits on [1.203125, 1.21875] and [1.40625, 1.4375]:
H.audit_capw_2s_full_kr(1.203125, 1.2109375, 1.203125, 1.2109375, 1.260, E11_1203, None, "E11(1.203@1.260) half1", do_mc=True)
H.audit_capw_2s_full_kr(1.2109375, 1.218750, 1.203125, 1.218750,  1.260, E11_1203, None, "E11(1.203@1.260) half2", do_mc=True)
H.audit_capw_2s_full_kr(1.406250, 1.421875, 1.375000, 1.421875, 1.180, E10_1375, None, "E10(1.375@1.180) half1", do_mc=True)
H.audit_capw_2s_full_kr(1.421875, 1.437500, 1.375000, 1.437500, 1.180, E10_1375, None, "E10(1.375@1.180) half2", do_mc=True)

E.run_litmus_4()
