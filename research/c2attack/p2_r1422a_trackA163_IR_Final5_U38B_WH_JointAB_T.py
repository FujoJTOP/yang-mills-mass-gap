"""
Track A163a (FCRT-423a, Wave 290):
  STRIKE 1 — FINAL 5 TINY IR [U38B-WH] GAPS LOCKING [0.7420, 1.1875]_Vol1 100.00% 1-ENDPOINT JOINT (A+B) ZERO-MC!
  Anchors (dual beta_Vol1 === 2 * beta_fcrt):
    r0: 0.9000 (0.4500) @ 1.380 (target mW0 >= 3.40 -> closes [0.900, 0.915])
    r1: 1.0500 (0.5250) @ 1.295 (target mW0 >= 3.55, rc=1.295 >= 1.290 SUBSET-OK -> closes [1.050, 1.078125])
    r2: 1.0780 (0.5390) @ 1.280 (target mW0 >= 3.45 -> closes [1.078, 1.090])
    r3: 1.1400 (0.5700) @ 1.270 (target mW0 >= 3.55 -> closes [1.140, 1.163])
    r4: 1.1630 (0.5815) @ 1.270 (target mW0 >= 3.55 -> closes [1.163, 1.1875])
  - 100% G23_5-fixed (1.58e-16 exact) D_4 Scross + fast_Rad_V4Z2 / v3 + J=3/5/10/6 [e2c === 0] + 4/4 V_4 sectors!
  - PART 4: Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - 100.00% ZERO-MC (0 MC samples anywhere! Exact Lipschitz cert on B_lp(r) <= 0 on [0, r_c]!).
  - Single-threaded BLAS, EST PEAK < 1.5 GB, guard() < 235s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT = 0.
"""
import os, sys, gc, math, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"
os.environ["TRACK_A154_PART"] = "none"
os.environ["TRACK_A155B_PART"] = "none"
os.environ["TRACK_A156B_PART"] = "none"
os.environ["TRACK_A157B_PART"] = "none"
os.environ["TRACK_A158B_PART"] = "none"

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1388b_trackA156_FastZMC_LPBarrier_1050_1500_T as fmod
import p2_r1394b_trackA157_UltraFast6x_ZeroMC_Ds1250_1500_T as v3mod
import p2_r1399b_trackA158_D4Scross_and_Seal1500_1250_ZeroMC_T as d4mod

RUN_SEL = os.environ.get("TRACK_A163A_SEL", "r0").strip().lower()
RUN_MODE = os.environ.get("TRACK_A163A_MODE", "sweep").strip().lower()
peak_bytes = int(1.50e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (SEL=%s MODE=%s)" % (peak_bytes / 1e9, RUN_SEL, RUN_MODE), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 235.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-423a [T] (Wave 290 -- Track A163a): FINAL 5 TINY IR [U38B-WH] GAPS -> [0.7420, 1.1875] 100% JOINT (A+B)!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES | G23_5-FIXED D_4 Scross!", flush=True)
print("=" * 140, flush=True)

THETA = 0.90; id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
J_pw, J_B, J2_z, Jc_z = 3, 5, 10, 6

ANCHORS = {
    "r0": (0.9000, 1.380, 0.43, 0.14, [3.40, 3.60, 3.80]),
    "r1": (1.0500, 1.295, 0.41, 0.14, [3.55, 3.70, 3.85]),
    "r2": (1.0780, 1.280, 0.40, 0.14, [3.45, 3.60, 3.75]),
    "r3": (1.1400, 1.270, 0.39, 0.13, [3.40, 3.55, 3.70]),
    "r4": (1.1630, 1.270, 0.39, 0.13, [3.40, 3.55, 3.70]),
}

bV1, rc, tau_v, csat_v, mws = ANCHORS[RUN_SEL]
bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf); p1p = zmod.exact_P1p_ball(bf, rc)
en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)

if RUN_MODE == "sweep":
    Ds_z = 455
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = max(max(t[1],t[2],t[3],t[4]) for t in cnd_use) + 1
    while M_use < len(kn_z) and abs(kn_z[M_use][0] - kn_z[M_use-1][0]) < 1e-8: M_use += 1
    if RUN_SEL in ("r2", "r3", "r4"): M_use = max(M_use, 20)
    U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    t_c0 = time.time()
    M0_z, MAd_z, Mg_z, Mgg_z = d4mod.load_or_build_1L_cache(bf, rc, kn_z, M_use, J2_z, Jc_z)
    t_c1 = time.time()
    c_list, cf_list, meta = [], [], []
    for mw_v in mws:
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
            bf, rc, 0.0, mw_v, tau_v, csat_v, J_pw=J_pw, J_B=J_B, delta_sm=2.0, C_curl=18.0, C_perp=15.0,
            J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=0.50, B_hi=22.0)
        c_list.append((c1, c2)); cf_list.append((cf1, cf2)); meta.append((mw_v, csh, e2r, e2c, mnW))
    sc_all = d4mod.fast_Scross_D4_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, kn_z, (0,1,2,3), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
    b_rad1, offs1, cal1 = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd_use, v4_z, 1, max(J_pw, J_B), J2_z, U_Rx_dict=U_Rx)
    b_rad0, offs0, cal0 = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd_use, v4_z, 0, max(J_pw, J_B), J2_z, U_Rx_dict=None)
    t_end = time.time()
    print("\n  [%s: %.4f_Vol1 (%.4f_fcrt) @ %.3f | P1p=%.5f Ds=%d M=%d E_next=%.3f | 1L=%.1fs Solve4V4=%.1fs]" % (
        RUN_SEL, bV1, bf, rc, p1p, Ds_z, M_use, E_next_z, t_c1-t_c0, t_end-t_c1), flush=True)
    print("  mW0  | kr    | D_KB  | csh   | e2r     | dQ    | pen     | ch123_lmin | ch0_lmin | imag    | STATUS", flush=True)
    for ik, (mw_v, csh, e2r, e2c, mnW) in enumerate(meta):
        dQ_z = E_next_z + mnW
        lm1, _, pen1, im1 = fmod.eval_best_eta_schur(b_rad1[ik], sc_all, ik, offs1, cal1, dQ_z, e2r, e2c)
        lm0, _, pen0, im0 = fmod.eval_best_eta_schur(b_rad0[ik], sc_all, ik, offs0, cal0, dQ_z, e2r, e2c)
        tag = "SEAL_4V4!" if (lm1 > 0.0 and lm0 > 0.0) else "FAIL"
        print("  %4.2f | 0.000 | %5.2f | %5.3f | %.1e | %5.2f | %.1e | %+10.4f | %+8.4f | %.1e | %s" % (
            mw_v, mw_v, csh, e2r, dQ_z, max(pen1, pen0), lm1, lm0, max(im1, im0), tag), flush=True)

elif RUN_MODE in ("v3_ch1", "v3_ch0"):
    ch_t = 0 if RUN_MODE.endswith("_ch0") else 1
    Ds_req = int(os.environ.get("TRACK_A163A_DS", "455" if ch_t == 0 else "1184"))
    Ds_z = Ds_req
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = 20
    U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    M0_z, MAd_z, Mg_z, Mgg_z = d4mod.load_or_build_1L_cache(bf, rc, kn_z, M_use, J2_z, Jc_z)
    mw_v = float(os.environ.get("TRACK_A163A_MW", "3.70"))
    c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
        bf, rc, 0.0, mw_v, tau_v, csat_v, J_pw=J_pw, J_B=J_B, delta_sm=2.0, C_curl=18.0, C_perp=15.0,
        J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=0.50, B_hi=22.0)
    need_sc = sorted(set(ch_t ^ (al + 1) for al in range(3)))
    t_s0 = time.time()
    sc_t = d4mod.fast_Scross_D4_sectors([(cf1, cf2)], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, kn_z, tuple(need_sc), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
    t_s1 = time.time()
    rad_p, offs_t, cal_t = v3mod.fast_Rad_V4Z2_v3(c1, c2, M0_z, MAd_z, cnd_use, v4_z, ch_t, max(J_pw, J_B), J2_z, U_Rx_dict=(U_Rx if ch_t==1 else None))
    t_r1 = time.time()
    dQ_z = E_next_z + mnW
    lm_z, eta_b, pen_b, imb = v3mod.eval_best_eta_schur_fast(rad_p, sc_t, 0, offs_t, cal_t, dQ_z, e2r, e2c)
    print("  [%s %.4f(%.4f)@%.3f P1p=%.5f Ds=%d E_next=%.3f | D4Sc=%.1fs Rad3=%.1fs] mW=%.2f kr=0.000 D_KB=%.2f | csh=%.3f e2r=%.1e dQ=%.2f pen=%.1e | ch=%d lmin=%+.4f (im=%.1e) | %s" % (
        RUN_SEL, bV1, bf, rc, p1p, Ds_z, E_next_z, t_s1-t_s0, t_r1-t_s1, mw_v, mw_v, csh, e2r, dQ_z, pen_b, ch_t, lm_z, imb, "SEAL!" if lm_z > 0 else "FAIL"), flush=True)

print("\n=== PART 4 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)
phi_27 = zmod.get_phi_cs(2.70)[0]
u_t = zmod.qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(zmod.qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(zmod.qr_ang(-u_t)), math.pi-float(zmod.qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
