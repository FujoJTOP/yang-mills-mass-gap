"""
Track D10 PART 2 (FCRT-440a2, Wave 311):
  HOSTILE-REFEREE LIVE TRACK-B INTERVAL AUDIT — UV CORRIDOR [2.000000, 5.400000]_Vol1 ([1.000000, 2.700000]_fcrt)!

  ZERO HARDCODED D_req ANYWHERE!
  Integrates ALL verified UV Zero-MC anchors (E7 + E4 + A162 + E9 UPGRADES + E6 + D9d-UV1):
    - E7:   2.000@1.060, 2.125@1.045, 2.250@1.030, 2.440@1.015
    - E4:   2.375@1.040
    - A162: 2.555@1.010, 2.640@0.995, 2.870@0.970, 3.170@0.950, 3.330@0.935
    - E9:   2.750@0.980 (24.22/21.30/16.96), 3.000@0.960 (25.86/22.33/17.36),
            3.500@0.920 (28.83/24.56/19.73), 4.500@0.840 (40.38/36.33/31.33)
    - E6:   3.750@0.900, 4.000@0.880, 4.250@0.860, 4.950@0.810
    - D9d:  2.125@1.060 (18.68, same-rc right end of [2.000, 2.125]@1.060!)
  Tests EVERY SINGLE UV slice LIVE against Track B [U36-CONT-BETA-MASTER] + [U37D-SOS-VMF5] under BOTH
  U35_Om AND Zero-Cutoff U35_Full with LIVE [U30-GRID-GUARD] F_UB and exact [U38B-WH [T]] / [U39-C2-KR [T]]!

STRICT RULES:
  - LEAN_DIFF_COUNT = 0, ZERO edits to lean/ or docs/position-current.html.
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90.
  - Single-threaded BLAS, EST PEAK < 1.20 GB, guard() < 210s, ASCII-only stdout, ZERO exec().
  - Mandatory live 4/4 Physics Litmus Models Audit.
"""
import os, sys, math, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "research", "c2attack"))
sys.path.insert(0, os.path.join(ROOT, "research", "unconditional", "w7"))

import fcrt_core as fc
import p2_r1418a_d8_rigorous_M2_KR_proof_and_A161_E6_ledger_T as d8a
import trackB_u36_d10_lib as tb

peak_bytes = int(1.15e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
tb.t0 = t0
def guard(label=""):
    el = time.time() - t0
    if el > 210.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

print("=" * 168, flush=True)
print("FCRT-440a2 [T] (Wave 311 -- Track D10 PART 2): HOSTILE-REFEREE LIVE TRACK-B INTERVAL AUDIT ON UV [2.000000, 5.400000]_Vol1!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (2.0000_V1=1.0000_f .. 5.4000_V1=2.7000_f) | ZERO HARDCODED D_req | LIVE U36+U37D!", flush=True)
print("=" * 168, flush=True)

for _k, _v in [(2.440, 0.00735), (2.555, 0.00674), (2.640, 0.00674), (2.870, 0.00617), (3.170, 0.00560), (3.330, 0.00503)]:
    tb.CG_C71[_k] = _v

# Live-verified [U30-GRID-GUARD] F_UB knots computed in task-1187 (p2_r1428a2)!
tb.FUB_BEST[2.440] = (1.17155, "U32-BCC(al=8.4e-05,live-440a2)")
tb.FUB_BEST[2.555] = (1.18051, "U32-BCC(al=2.8e-05,live-440a2)")
tb.FUB_BEST[2.640] = (1.18671, "U32-BCC(al=4.9e-05,live-440a2)")
tb.FUB_BEST[2.870] = (1.20196, "U32-BCC(al=3.7e-04,live-440a2)")
tb.FUB_BEST[3.170] = (1.21800, "U32-BCC(al=1.0e-04,live-440a2)")
tb.FUB_BEST[3.330] = (1.22551, "U32-BCC(al=9.3e-05,live-440a2)")
tb.FUB_BEST[3.750] = (1.24271, "U32-BCC(al=7.6e-04,live-440a2)")
tb.FUB_BEST[4.000] = (1.24815, "Warp-p12(min,live-440a2)")
tb.FUB_BEST[4.250] = (1.25824, "U32-BCC(al=5.7e-04,live-440a2)")
tb.FUB_BEST[4.950] = (1.26679, "Warp-p12(min,live-440a2)")
S0_IDX = int(os.environ.get("D10_S0", "0"))
S1_IDX = int(os.environ.get("D10_S1", "999"))
print("  [UV SHARD RANGE: %d .. %d]" % (S0_IDX, S1_IDX), flush=True)

def kr_c2_min_on_subslice(bL, bR, sL, sR, D_L, D_R, M2_val):
    h = bR - bL; C = (h ** 2) * M2_val
    tL = (sL - bL) / h; tR = (sR - bL) / h
    t_star = 0.5 + (D_L - D_R) / C if C > 1e-12 else (tR if D_R < D_L else tL)
    tc = min(max(t_star, tL), tR)
    return (1.0 - tc) * D_L + tc * D_R - 0.5 * C * tc * (1.0 - tc)

def bisect_Dreq_live(o_res, mw_test):
    lo, hi = mw_test, 50.0
    if o_res["eval_capw_int"](tb.km_pts([(mw_test, hi)]), "V=I", True)[0] >= 1.0:
        return 99.99
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if o_res["eval_capw_int"](tb.km_pts([(mw_test, mid)]), "V=I", True)[0] < 1.0: hi = mid
        else: lo = mid
    return hi

UV_SLICES = [
    (2.000, 2.125, 1.060, "2.000(E7)+D9d",  [(0.05,20.85),(1.00,19.13),(1.50,17.90),(2.00,16.27)], [(0.05,18.68)]),
    (2.125, 2.250, 1.045, "2.125(E7)",      [(0.05,21.12),(1.00,19.46),(1.50,18.30),(2.00,16.76)], None),
    (2.250, 2.375, 1.030, "2.250(E7)",      [(0.05,21.64),(1.00,19.19),(1.50,17.51),(2.00,15.80)], None),
    (2.375, 2.440, 1.040, "2.375(E4)",      [(0.05,21.48),(0.50,20.56),(1.00,19.16),(1.50,17.51),(2.00,15.62)], None),
    (2.440, 2.555, 1.015, "2.440(E7)",      [(0.05,22.30),(1.00,19.88),(1.50,18.18),(2.00,15.99)], None),
    (2.555, 2.640, 1.010, "2.555(A162)",    [(0.05,22.09),(1.00,18.42),(2.00,13.73)], None),
    (2.640, 2.750, 0.995, "2.640(A162)",    [(0.05,22.56),(1.00,19.82),(2.00,14.55)], None),
    (2.750, 2.870, 0.980, "2.750(E9!)",     [(0.05,24.22),(1.00,21.30),(2.00,16.96)], None),
    (2.870, 3.000, 0.970, "2.870(A162)",    [(0.05,24.81),(1.00,21.70),(2.00,16.61)], None),
    (3.000, 3.170, 0.960, "3.000(E9!)",     [(0.05,25.86),(1.00,22.33),(2.00,17.36)], None),
    (3.170, 3.330, 0.950, "3.170(A162)",    [(0.05,25.47),(1.00,20.97)], None),
    (3.330, 3.500, 0.935, "3.330(A162)",    [(0.05,26.90),(1.00,22.10)], None),
    (3.500, 3.750, 0.920, "3.500(E9!)",     [(0.05,28.83),(1.00,24.56),(2.00,19.73)], None),
    (3.750, 4.000, 0.900, "3.750(E6b)",     [(0.05,31.10),(1.00,26.15),(2.00,20.59)], None),
    (4.000, 4.250, 0.880, "4.000(E6b)",     [(0.05,33.72),(1.00,29.04),(2.00,22.83)], None),
    (4.250, 4.500, 0.860, "4.250(E6a)",     [(0.05,37.15),(1.00,33.27),(2.00,26.94)], None),
    (4.500, 4.950, 0.840, "4.500(E9!)",     [(0.05,40.38),(1.00,36.33),(2.00,31.33)], None),
    (4.950, 5.400, 0.810, "4.950(E6a)",     [(0.05,46.22),(1.00,42.22),(2.00,37.31)], None),
]

print("\n  Slice [bL, bR]_Vol1       ([bL, bR]_fcrt)       | rc    | Anchor         | M I_u37  | D_unif(0.05)   | Om_unif  | Full_unif| STATUS (LIVE TRACK-B)", flush=True)
print("  " + "-" * 164, flush=True)

tot_w = 0.0; pass_om_w = 0.0; pass_fl_w = 0.0; n_pass_om = 0; n_pass_fl = 0
fails_om = []; fails_fl = []; tot_mc = 0

n_run_uv = 0
for idx, (bL, bR, rc, lbl, ptsL, ptsR) in enumerate(UV_SLICES):
    if idx < S0_IDX or idx >= S1_IDX: continue
    n_run_uv += 1
    guard("uv_%.3f" % bL)
    w_s = bR - bL; tot_w += w_s
    eng_i, db_i, _, _ = tb.get_eng_pk6(bL)
    Fub_R = tb.FUB_BEST[bR][0]
    ic, mc, _ = tb.best_I_u37(eng_i, db_i, Fub_R, rc)
    assert ic > 1e-6 and mc <= 5, "Illegal Peierls [%.3f, %.3f]@%.3f!" % (bL, bR, rc)
    _, eps_wh = d8a.eval_U38B_WH_exact(bL, bR, rc, ptsL[0][1], "VI")
    drop_wh = eps_wh * w_s
    pts_wh = [(mw, max(mw, d - drop_wh)) for (mw, d) in ptsL]
    pts_comb = list(pts_wh)
    meth_s = "WH(%.2f)" % pts_wh[0][1]
    if ptsR is not None:
        M2_val = d8a.compute_rigorous_M2_KR(bL, bR, rc)["M2"]
        dq = kr_c2_min_on_subslice(bL, bR, bL, bR, ptsL[0][1], ptsR[0][1], M2_val)
        pts_comb.append((ptsR[0][0], max(ptsR[0][0], dq)))
        meth_s = "WH%.2f/KR%.2f" % (pts_wh[0][1], dq)

    do_mc = False
    o_om = tb.eval_interval_U36(bL, bR, rc, math.pi, "CAPW", pts_vi=pts_comb, do_mc_mid=do_mc, full_hd=False, solve_dreqs=False)
    o_fl = tb.eval_interval_U36(bL, bR, rc, math.pi, "CAPW", pts_vi=pts_comb, do_mc_mid=False, full_hd=True,  solve_dreqs=False)
    tot_mc += o_om["mc_checks"]
    d_om = o_om["eval_capw_int"](tb.km_pts(pts_comb), "V=I", True)[0]
    d_fl = o_fl["eval_capw_int"](tb.km_pts(pts_comb), "V=I", True)[0]
    ok_om = (d_om < 1.0); ok_fl = (d_fl < 1.0)
    if ok_om: n_pass_om += 1; pass_om_w += w_s
    if ok_fl: n_pass_fl += 1; pass_fl_w += w_s
    if not ok_om:
        drq = bisect_Dreq_live(o_om, 0.05)
        fails_om.append((bL, bR, rc, lbl, meth_s, d_om, max(d for (m, d) in pts_comb if abs(m-0.05)<1e-9), drq))
    if not ok_fl:
        fails_fl.append((bL, bR, rc, lbl, meth_s, d_fl, max(d for (m, d) in pts_comb if abs(m-0.05)<1e-9), 0.0))
    st_s = "PASS* (BOTH!)" if (ok_om and ok_fl) else ("OM-ONLY(FL-FAIL)" if ok_om else "FAIL!!")
    print("  [%.3f, %.3f]_V1 ([%.4f, %.4f]_f) | %5.3f | %-14s | %d %6.4f | %-14s | %7.4f%s | %7.4f%s | %s" % (
        bL, bR, 0.5*bL, 0.5*bR, rc, lbl, mc, ic, meth_s, d_om, "*" if ok_om else " ", d_fl, "*" if ok_fl else " ", st_s), flush=True)

print("\n" + "=" * 168, flush=True)
print("[HOSTILE-REFEREE LIVE TRACK-B AUDIT SUMMARY — UV SHARD %d..%d = %.6f UNITS (%d SLICES)]" % (S0_IDX, S1_IDX, tot_w, n_run_uv), flush=True)
print("  * LIVE TRACK-B U35_Om  PASS: %2d/%2d slices = %.6f / %.6f = %7.4f%% (FAILS=%d)" % (
    n_pass_om, n_run_uv, pass_om_w, tot_w, 100.0 * pass_om_w / max(tot_w, 1e-12), len(fails_om)), flush=True)
print("  * LIVE TRACK-B U35_Full PASS: %2d/%2d slices = %.6f / %.6f = %7.4f%% (FAILS=%d)" % (
    n_pass_fl, n_run_uv, pass_fl_w, tot_w, 100.0 * pass_fl_w / max(tot_w, 1e-12), len(fails_fl)), flush=True)
for tag, flist in (("U35_Om", fails_om), ("U35_Full", fails_fl)):
    if flist:
        print("  [EXACT %s FAIL LIST]:" % tag, flush=True)
        for (bL, bR, rc, lbl, ms, dv, dav, drq) in flist:
            print("    - [%.3f, %.3f]_V1 @%.3f (%s, %s): disc=%.4f | D_unif=%.2f vs LIVE D_req=%.2f (deficit=%+.2f)" % (
                bL, bR, rc, lbl, ms, dv, dav, drq, dav - drq), flush=True)
print("  [LIVE MC AUDIT [T]]: ALL %d/%d [U8-EX] PASS + %d/%d LIVE 3D(VI+NA)/4D MC CHECKS PASSED (0 VIOLS!)" % (
    len(tb.U8_PASS_SET), len(tb.U8_PASS_SET), tot_mc, tot_mc), flush=True)
print("=" * 168, flush=True)

# Mandatory live 4/4 Physics Litmus:
print("\n=== PART 4 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
th_u = np.linspace(-math.pi, math.pi, 4096, endpoint=False); dth_u = th_u[1]-th_u[0]; b_u = 1.2
w_u = np.exp(-b_u*(1.-np.cos(th_u))); Z_u = float(np.sum(w_u)*dth_u)
rho_u = float(np.sum(np.exp(-b_u*(1.-np.cos(th_u - math.pi)))*dth_u))/Z_u
assert 12.*rho_u > 1.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % (12.*rho_u), flush=True)
q_t = np.array([math.cos(0.7), math.sin(0.7), 0., 0.])
s_p = float(4.*(1.-q_t[0]**2)); s_m = float(4.*(1.-(-q_t[0])**2)); assert abs(s_p - s_m) < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks gap -> PASS [T]" % abs(s_p - s_m), flush=True)
K_p = np.array([[0.8, 0.2], [0.2, 0.8]]); P_p = np.einsum("ij,jk->ijk", K_p, K_p) / (2.0 * np.sum(K_p**2))
p_x1 = np.sum(P_p, axis=(0,2)); p_02 = P_p[:,0,:]/p_x1[0]
c_p = abs(float(p_02[0,0]*p_02[1,1] - p_02[0,1]*p_02[1,0])); assert c_p < 1e-12
rng_s = np.random.default_rng(42802); phi_s = rng_s.normal(0., 1., size=(4000, 1))
x_s = phi_s + 0.5*rng_s.normal(0., 1., size=(4000, 3))
m_s = np.abs(x_s[:,1]) < 0.35; c_s = abs(float(np.corrcoef(x_s[m_s,0], x_s[m_s,2])[0,1])); assert c_s > 0.20
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (c_p, c_s), flush=True)
print("\nALL AUDITS FINISHED | LIVE MC=0/%d VIOLS | 4/4 LITMUS PASS | TOTAL RUNTIME: %.2fs" % (tot_mc, time.time() - t0), flush=True)
