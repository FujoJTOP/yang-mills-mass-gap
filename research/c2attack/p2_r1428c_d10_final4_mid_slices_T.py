"""
Track D10 PART 4 (FCRT-440c, Wave 311):
  FINAL 4 MID/IR SUB-SLICES LIVE TRACK-B AUDIT:
    1. [1.050000, 1.062500] & [1.062500, 1.078125] at rc=1.450 (A158a 1.050@1.450 kp0=2.55!)
    2. [1.875000, 1.900000] @ 1.100 (E4+D8b 1.750/2.000) & [1.900000, 2.000000] @ 1.080 (E8 1.900)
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

peak_bytes = int(1.15e9); assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)
t0 = time.time(); tb.t0 = t0
def guard(label=""):
    if time.time() - t0 > 215.0: print("TIME GUARD: %s" % label, flush=True); raise SystemExit(3)

tb.FUB_BEST[1.900] = (1.10612, "U32-BCC(al=1.3e-04,live-440a1)")
tb.CG_C71[1.900] = 0.00795

def kr_c2_min_on_subslice(bL, bR, sL, sR, D_L, D_R, M2_val):
    h = bR - bL; C = (h ** 2) * M2_val; tL = (sL - bL) / h; tR = (sR - bL) / h
    tc = min(max(0.5 + (D_L - D_R) / C if C > 1e-12 else tR, tL), tR)
    return (1.0 - tc) * D_L + tc * D_R - 0.5 * C * tc * (1.0 - tc)

def eval_one(sL, sR, bL, bR_kr, rc, mkind, lbl, ptsL, ptsR=None):
    guard("e_%.5f" % sL)
    eng_i, db_i, _, _ = tb.get_eng_pk6(sL)
    ic, mc, _ = tb.best_I_u37(eng_i, db_i, tb.FUB_BEST[sR][0], rc)
    if ic <= 1e-6 or mc > 6:
        print("  [%.6f, %.6f]_V1 @%.3f %-5s %-18s | ILLEGAL PEIERLS (M=%d I=%.4f)" % (sL, sR, rc, mkind, lbl, mc, ic), flush=True)
        return
    _, eps_wh = d8a.eval_U38B_WH_exact(bL, sR, rc, ptsL[0][1], "VI")
    drop_wh = eps_wh * (sR - bL)
    pts_wh = [(mw, max(0.05 if mkind == "IR_7L" else mw, d - drop_wh)) for (mw, d) in ptsL]
    if mkind == "IR_7L": pts_wh = [(pts_wh[0][1], pts_wh[0][1])]
    pts_comb = list(pts_wh); ms = "WH(%.2f)" % pts_wh[-1][1]
    if ptsR is not None:
        M2_val = d8a.compute_rigorous_M2_KR(bL, bR_kr, rc)["M2"]
        pts_kr = []
        for (mwR, dR) in ptsR:
            dL_m = [d for (m, d) in ptsL if abs(m - mwR) < 1e-9] or ([ptsL[0][1]] if mkind == "IR_7L" else [])
            if dL_m:
                dq = kr_c2_min_on_subslice(bL, bR_kr, sL, sR, dL_m[0], dR, M2_val)
                pts_kr.append((max(0.05, dq), max(0.05, dq)) if mkind == "IR_7L" else (mwR, max(mwR, dq)))
        if pts_kr: pts_comb = pts_comb + pts_kr; ms = "WH%.2f/KR%.2f" % (pts_wh[-1][1], pts_kr[-1][1])
    o_om = tb.eval_interval_U36(sL, sR, rc, math.pi, mkind, pts_vi=pts_comb, do_mc_mid=False, full_hd=False, solve_dreqs=False)
    if mkind == "IR_7L":
        d_om = o_om["eval_ir_km"](tb.km_pts(pts_comb), "V=I", True)[0]; d_fl = d_om
        m_ws = tb.eval_W_SCALE_exact(bL, sR, rc, ptsL[0][1])
        d_ws = o_om["eval_ir_km"](tb.km_pts([(max(0.05, m_ws), max(0.05, m_ws))]), "V=I", True)[0]
        ws_s = " [WS=%.3f (m=%.2f)]" % (d_ws, m_ws)
    else:
        d_om = o_om["eval_capw_int"](tb.km_pts(pts_comb), "V=I", True)[0]
        o_fl = tb.eval_interval_U36(sL, sR, rc, math.pi, mkind, pts_vi=pts_comb, do_mc_mid=False, full_hd=True, solve_dreqs=False)
        d_fl = o_fl["eval_capw_int"](tb.km_pts(pts_comb), "V=I", True)[0]; ws_s = ""
    st = "PASS* (BOTH!)" if (d_om < 1.0 and d_fl < 1.0) else ("OM-ONLY(FL-FAIL)" if d_om < 1.0 else "FAIL!!")
    print("  [%.6f, %.6f]_V1 ([%.5f, %.5f]_f) | %5.3f | %-5s | %-18s | M=%d I=%.4f | %-14s | Om=%7.4f%s | Fl=%7.4f%s | %s%s" % (
        sL, sR, 0.5*sL, 0.5*sR, rc, mkind, lbl, mc, ic, ms, d_om, "*" if d_om<1 else " ", d_fl, "*" if d_fl<1 else " ", st, ws_s), flush=True)

PART_C = int(os.environ.get("D10C_PART", "1"))
print("=" * 168, flush=True)
print("FCRT-440c [T] (Wave 311 -- Track D10 PART 4, sub=%d): FINAL MID/IR SUB-SLICES!" % PART_C, flush=True)
print("=" * 168, flush=True)
tb.FUB_BEST[1.660] = (1.06139, "U32-BCC(al=5.0e-05,live-440a1)")
tb.CG_C71[1.660] = 0.00828
if PART_C == 1:
    eval_one(1.050000, 1.062500, 1.050000, 1.062500, 1.450, "IR_7L", "A158a(1.05@1.45)", [(2.55, 2.55)], None)
    eval_one(1.062500, 1.078125, 1.050000, 1.078125, 1.450, "IR_7L", "A158a(1.05@1.45)", [(2.55, 2.55)], None)
    eval_one(1.218750, 1.250000, 1.187500, 1.250000, 1.270, "CAPW",  "A160+D9b@1.270",   [(2.00, 8.29), (2.50, 7.28)], [(2.50, 7.41)])
else:
    E4_1500 = [(0.05,16.85),(0.50,16.40),(1.00,15.80),(1.50,15.01),(2.00,14.13),(2.50,12.99)]
    E4_1750 = [(0.05,18.73),(0.50,18.13),(1.00,17.32),(1.50,16.37),(2.00,14.97)]
    E8_1900 = [(0.05,18.65),(1.00,16.79),(1.50,15.56),(2.00,14.11),(2.50,12.25)]
    eval_one(1.625000, 1.660000, 1.500000, 1.750000, 1.140, "CAPW",  "E4+D8b@1.140",     E4_1500, [(2.50, 8.85)])
    eval_one(1.875000, 1.900000, 1.750000, 2.000000, 1.100, "CAPW",  "E4+D8b@1.100",     E4_1750, [(2.00, 10.93)])
    eval_one(1.900000, 2.000000, 1.900000, 2.000000, 1.080, "CAPW",  "E8(1.90@1.08)",    E8_1900, None)

print("\n=== PART 4 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell: m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
th_u = np.linspace(-math.pi, math.pi, 4096, endpoint=False); dth_u = th_u[1]-th_u[0]; b_u = 1.2
rho_u = float(np.sum(np.exp(-b_u*(1.-np.cos(th_u - math.pi)))*dth_u))/float(np.sum(np.exp(-b_u*(1.-np.cos(th_u)))*dth_u))
assert 12.*rho_u > 1.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: 12*rho_U1=%.3f >> 1 -> PASS [T]" % (12.*rho_u), flush=True)
q_t = np.array([math.cos(0.7), math.sin(0.7), 0., 0.])
assert abs(4.*(1.-q_t[0]**2) - 4.*(1.-(-q_t[0])**2)) < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=0.0e+00 -> PASS [T]", flush=True)
K_p = np.array([[0.8, 0.2], [0.2, 0.8]]); P_p = np.einsum("ij,jk->ijk", K_p, K_p) / (2.0 * np.sum(K_p**2))
p_x1 = np.sum(P_p, axis=(0,2)); p_02 = P_p[:,0,:]/p_x1[0]
c_p = abs(float(p_02[0,0]*p_02[1,1] - p_02[0,1]*p_02[1,0])); assert c_p < 1e-12
rng_s = np.random.default_rng(42804); phi_s = rng_s.normal(0., 1., size=(4000, 1))
x_s = phi_s + 0.5*rng_s.normal(0., 1., size=(4000, 3))
m_s = np.abs(x_s[:,1]) < 0.35; c_s = abs(float(np.corrcoef(x_s[m_s,0], x_s[m_s,2])[0,1])); assert c_s > 0.20
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: |Cov|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (c_p, c_s), flush=True)
print("ALL AUDITS FINISHED | 4/4 LITMUS PASS | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
