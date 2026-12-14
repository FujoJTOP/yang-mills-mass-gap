"""
Track B147 PART 2 RIGHT-ENDPOINT SAME-rc 4/4 V_4 ZERO-MC CERTIFIER (p2_r1442b_seal_batch.py):
  Uses Track E4's G23_5-fixed (<= 1e-14 D_4 exact!) solver with fast exact square closure J1=3/JB=5/J2=10/Jc=6
  (e2c === 0!) to certify ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0, 0 MC!) for the exact same-rc right endpoints
  closing EVERY remaining open [U38B-WH] gap under ZERO-CUTOFF [U35-FULL-2SIDED] + [U39-C2-KR-LIP]!
"""
import os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "research", "c2attack"))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

BATCH = int(os.environ.get("B147_BATCH", "1"))
peak_bytes = int(1.30e9); assert peak_bytes < 3e9
print("EST PEAK: %.4f GB (B147_BATCH=%d)" % (peak_bytes / 1e9, BATCH), flush=True)
t0 = time.time(); e4.t0 = t0; e4.e2.t0 = t0
def guard(lbl=""):
    if time.time() - t0 > 225.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, lbl), flush=True)
        raise SystemExit(3)

def ensure_1l_cache(bV1_z, rc_z, Ds_req, J2_z=10, J2c_z=6):
    bf_z = 0.5 * bV1_z; _, p20_z, _ = e4.e2.get_phi_cs(bf_z); p1p_z = e4.e2.exact_P1p_ball(bf_z, rc_z)
    en_z, ln_z, v4_z, kn_z = e4.e2.solve_1link_VI_ball(bf_z, rc_z, M=55)
    cnd_z, ecp_z = e4.e2.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = e4.e2.expand_Ds_full_shell(cnd_z, Ds_req)
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = e4.e2.get_M_use_full_shell(cnd_use, kn_z)
    os.makedirs(e4.e2.CACHE_DIR, exist_ok=True)
    cache_fp = os.path.join(e4.e2.CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf_z, rc_z, M_use, J2_z, J2c_z))
    if not os.path.exists(cache_fp):
        tb0 = time.time()
        M0_z, MAd_z, Mg_z, Mgg_z = e4.e2.compute_1link_det_PW_integrals_tau(bf_z, rc_z, kn_z, M_use, J2_z, J_crs_max=J2c_z)
        with open(cache_fp, "wb") as fh:
            pickle.dump((M0_z, MAd_z, Mg_z, Mgg_z), fh, protocol=pickle.HIGHEST_PROTOCOL)
        print("  [BUILT 1L CACHE %.1fs | b_Vol1=%.6f(b_fc=%.6f) rc=%.3f Ds=%d M_use=%d E_next=%.2f 16*p20=%.3f]" % (
            time.time() - tb0, bV1_z, bf_z, rc_z, Ds_z, M_use, E_next_z, 16.0*p20_z), flush=True)
    else:
        print("  [1L CACHE READY | b_Vol1=%.6f(b_fc=%.6f) rc=%.3f Ds=%d M_use=%d E_next=%.2f 16*p20=%.3f]" % (
            bV1_z, bf_z, rc_z, Ds_z, M_use, E_next_z, 16.0*p20_z), flush=True)

def seal_anchor(bV1, rc, Ds_ch1, mw_kr_list, cc=24.0, cp=16.0, bhi=26.0, tau=0.28, csat=0.08, ei=0.62):
    guard("a_%.4f" % bV1)
    print("\n--- SEALING SAME-rc RIGHT ENDPOINT: b_Vol1=%.6f (b_fc=%.6f) @ rc=%.3f (Ds=%d/455, 4/4 V_4) ---" % (
        bV1, 0.5*bV1, rc, Ds_ch1), flush=True)
    ensure_1l_cache(bV1, rc, Ds_ch1, J2_z=10, J2c_z=6)
    configs = [(mw, kr, tau, csat, cc, cp, ei, bhi, 1.0) for (mw, kr) in mw_kr_list]
    if Ds_ch1 == 455:
        e4.run_e4_superseal(bV1, rc, 455, 3, 5, 10, 6, [1, 0], configs, dsm_z=2.0)
    else:
        e4.run_e4_superseal(bV1, rc, Ds_ch1, 3, 5, 10, 6, [1], configs, dsm_z=2.0)
        e4.run_e4_superseal(bV1, rc, 455, 3, 5, 10, 6, [0], configs, dsm_z=2.0)

if BATCH == 1:
    # Mid 1: 1.3125@1.235 (matches A163b 1.280@1.235), 1.4375@1.180 (matches E10 1.375@1.180), 1.900@1.100 (matches E4 1.750@1.100)
    seal_anchor(1.3125, 1.235, 455, [
        (0.05, 0.820), (0.05, 0.855),
        (1.00, 0.700), (1.00, 0.735),
        (1.50, 0.615), (1.50, 0.650),
        (2.00, 0.520), (2.00, 0.560),
        (2.50, 0.420), (2.50, 0.460),
    ], cc=23.0, cp=14.0, bhi=25.0, tau=0.30, ei=0.58)
    seal_anchor(1.4375, 1.180, 455, [
        (0.05, 0.820), (0.05, 0.855),
        (1.00, 0.710), (1.00, 0.750),
        (1.50, 0.640), (1.50, 0.680),
        (2.00, 0.560), (2.00, 0.600),
        (2.50, 0.470), (2.50, 0.515),
    ], cc=24.0, cp=15.0, bhi=26.0, tau=0.29, ei=0.60)
    seal_anchor(1.9000, 1.100, 455, [
        (0.05, 0.760), (0.05, 0.810),
        (0.50, 0.720), (0.50, 0.770),
        (1.00, 0.660), (1.00, 0.710),
        (1.50, 0.600), (1.50, 0.650),
        (2.00, 0.530), (2.00, 0.580),
    ], cc=26.0, cp=16.0, bhi=28.0, tau=0.28, ei=0.65)
elif BATCH == 2:
    # Mid 2: 2.000@1.080 (E8 1.900@1.080), 2.250@1.045 (E7 2.125@1.045), 2.375@1.030 (E7 2.250@1.030), 2.440@1.040 (E4 2.375@1.040)
    seal_anchor(2.0000, 1.080, 455, [
        (0.05, 0.750), (0.05, 0.800),
        (1.00, 0.650), (1.00, 0.700),
        (1.50, 0.590), (1.50, 0.640),
        (2.00, 0.520), (2.00, 0.570),
        (2.50, 0.440), (2.50, 0.490),
    ], cc=26.0, cp=16.0, bhi=28.0)
    seal_anchor(2.2500, 1.045, 455, [
        (0.05, 0.720), (0.05, 0.775),
        (1.00, 0.630), (1.00, 0.680),
        (1.50, 0.575), (1.50, 0.625),
        (2.00, 0.510), (2.00, 0.560),
    ], cc=27.0, cp=16.0, bhi=30.0)
    seal_anchor(2.3750, 1.030, 455, [
        (0.05, 0.710), (0.05, 0.765),
        (1.00, 0.620), (1.00, 0.675),
        (1.50, 0.565), (1.50, 0.620),
        (2.00, 0.500), (2.00, 0.555),
    ], cc=28.0, cp=16.0, bhi=30.0)
    seal_anchor(2.4400, 1.040, 455, [
        (0.05, 0.690), (0.05, 0.745),
        (0.50, 0.650), (0.50, 0.705),
        (1.00, 0.600), (1.00, 0.655),
        (1.50, 0.545), (1.50, 0.600),
        (2.00, 0.480), (2.00, 0.535),
    ], cc=28.0, cp=16.0, bhi=30.0)
elif BATCH == 3:
    # UV 1: 2.640@1.010, 2.750@0.995, 2.870@0.980, 3.000@0.970
    seal_anchor(2.6400, 1.010, 455, [
        (0.05, 0.680), (0.05, 0.735),
        (1.00, 0.590), (1.00, 0.645),
        (2.00, 0.480), (2.00, 0.535),
    ], cc=28.0, cp=17.0, bhi=32.0)
    seal_anchor(2.7500, 0.995, 455, [
        (0.05, 0.680), (0.05, 0.735),
        (1.00, 0.590), (1.00, 0.645),
        (2.00, 0.480), (2.00, 0.535),
    ], cc=29.0, cp=17.0, bhi=32.0)
    seal_anchor(2.8700, 0.980, 455, [
        (0.05, 0.680), (0.05, 0.735),
        (1.00, 0.590), (1.00, 0.645),
        (2.00, 0.480), (2.00, 0.535),
    ], cc=30.0, cp=17.0, bhi=34.0)
    seal_anchor(3.0000, 0.970, 455, [
        (0.05, 0.670), (0.05, 0.725),
        (1.00, 0.580), (1.00, 0.635),
        (2.00, 0.470), (2.00, 0.525),
    ], cc=30.0, cp=18.0, bhi=34.0)
elif BATCH == 4:
    # UV 2: 3.170@0.960, 3.330@0.950, 3.500@0.935, 3.750@0.920
    seal_anchor(3.1700, 0.960, 455, [
        (0.05, 0.660), (0.05, 0.715),
        (1.00, 0.575), (1.00, 0.630),
        (2.00, 0.465), (2.00, 0.520),
    ], cc=31.0, cp=18.0, bhi=36.0)
    seal_anchor(3.3300, 0.950, 455, [
        (0.05, 0.650), (0.05, 0.705),
        (1.00, 0.565), (1.00, 0.620),
    ], cc=32.0, cp=18.0, bhi=36.0)
    seal_anchor(3.5000, 0.935, 455, [
        (0.05, 0.650), (0.05, 0.705),
        (1.00, 0.565), (1.00, 0.620),
    ], cc=33.0, cp=19.0, bhi=38.0)
    seal_anchor(3.7500, 0.920, 455, [
        (0.05, 0.640), (0.05, 0.695),
        (1.00, 0.555), (1.00, 0.610),
        (2.00, 0.455), (2.00, 0.510),
    ], cc=34.0, cp=19.0, bhi=40.0)

e4.run_4_litmus_audit()
print("TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
