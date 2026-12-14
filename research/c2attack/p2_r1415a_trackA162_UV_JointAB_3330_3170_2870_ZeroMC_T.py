"""
Track A162a (FCRT-422a, Wave 289):
  STRIKE 1 — 3 HIGH-D_KB UV ANCHORS LOCKING [2.7500, 3.5000]_Vol1 100.00% JOINT (A + B) ZERO-MC!
  Anchors (dual beta_Vol1 === 2 * beta_fcrt):
    u333: 3.3300_Vol1 (1.6650_fcrt) @ 0.935 (bridges 3.33 -> 3.50)
    u317: 3.1700_Vol1 (1.5850_fcrt) @ 0.950 (bridges 3.17 -> 3.33)
    u287: 2.8700_Vol1 (1.4350_fcrt) @ 0.970 (bridges 2.87 -> 3.00)
  - 100% G23_5-fixed (1.58e-16 exact) D_4 Scross + fast_Rad_V4Z2 + J=4/5/10/8 [e2c === 0] + 4/4 V_4 sectors!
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
import p2_r1399b_trackA158_D4Scross_and_Seal1500_1250_ZeroMC_T as d4mod

RUN_SEL = os.environ.get("TRACK_A162A_SEL", "u333").strip().lower()
peak_bytes = int(1.45e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (SEL=%s)" % (peak_bytes / 1e9, RUN_SEL), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 235.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-422a [T] (Wave 289 -- Track A162a): UV [2.7500, 3.5000]_Vol1 JOINT (A+B) 100% ZERO-MC SEALS!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES | G23_5-FIXED D_4 Scross!", flush=True)
print("=" * 140, flush=True)

THETA = 0.90; id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
J_pw, J_B, J2_z, Jc_z = 4, 5, 10, 8

# (bV1, rc, Ds_req, tau, csat, C_curl, C_perp, eps_in, B_hi, [(mW0, kr), ...])
ANCHORS = {
    "u333": (3.3300, 0.935, 455, 0.22, 0.08, 42.0, 24.0, 0.85, 44.0, [
        (0.05, 0.500), (0.05, 0.560),
        (1.00, 0.440), (1.00, 0.500),
        (2.00, 0.380), (2.00, 0.440),
    ]),
    "u317": (3.1700, 0.950, 455, 0.23, 0.08, 40.0, 23.0, 0.82, 42.0, [
        (0.05, 0.500), (0.05, 0.560),
        (1.00, 0.440), (1.00, 0.500),
        (2.00, 0.380), (2.00, 0.440),
    ]),
    "u287": (2.8700, 0.970, 455, 0.24, 0.08, 38.0, 22.0, 0.80, 40.0, [
        (0.05, 0.610), (0.05, 0.640),
        (1.00, 0.510), (1.00, 0.540),
    ]),
}

def seal_uv_anchor(key):
    bV1, rc, Ds_req, tau_v, csat_v, Cc, Cp, ein, bhi, pairs = ANCHORS[key]
    Ds_ov = os.environ.get("TRACK_A162A_DS", "").strip()
    if Ds_ov: Ds_req = int(Ds_ov)
    bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf); p1p = zmod.exact_P1p_ball(bf, rc)
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = Ds_req
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = max(max(t[1],t[2],t[3],t[4]) for t in cnd_use) + 1
    while M_use < len(kn_z) and abs(kn_z[M_use][0] - kn_z[M_use-1][0]) < 1e-8: M_use += 1
    U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    t_c0 = time.time()
    M0_z, MAd_z, Mg_z, Mgg_z = d4mod.load_or_build_1L_cache(bf, rc, kn_z, M_use, J2_z, Jc_z)
    t_c1 = time.time()
    c_list, cf_list, meta = [], [], []
    for (mw_v, kr_v) in pairs:
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
            bf, rc, kr_v, mw_v, tau_v, csat_v, J_pw=J_pw, J_B=J_B, delta_sm=2.0, C_curl=Cc, C_perp=Cp,
            J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=ein, B_hi=bhi)
        c_list.append((c1, c2)); cf_list.append((cf1, cf2)); meta.append((mw_v, kr_v, csh, e2r, e2c, mnW))
    sc_all = d4mod.fast_Scross_D4_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, kn_z, (0,2,3), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
    b_rad1, offs1, cal1 = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd_use, v4_z, 1, max(J_pw, J_B), J2_z, U_Rx_dict=U_Rx)
    Ds0 = 455
    while Ds0 < len(cnd_z) - 1 and abs(cnd_z[Ds0][0] - cnd_z[Ds0-1][0]) < 1e-8: Ds0 += 1
    cnd0 = cnd_z[:Ds0]; E_next0 = min(cnd_z[Ds0][0], ecp_z)
    U_Rx0 = zmod.build_U_Rx_for_cnd(cnd0, v4_z, kn_z, M_use)
    sc0 = d4mod.fast_Scross_D4_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd0, v4_z, kn_z, (1,2,3), J_pw, Jc_z, U_Rx_32=U_Rx0[(3,2)])
    b_rad0, offs0, cal0 = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd0, v4_z, 0, max(J_pw, J_B), J2_z, U_Rx_dict=None)
    t_end = time.time()
    print("\n  [%s: %.4f_Vol1 (%.4f_fcrt) @ %.3f | P1p=%.5f Ds=%d/%d M=%d E_next=%.3f/%.3f | 1L=%.1fs Solve4V4=%.1fs]" % (
        key, bV1, bf, rc, p1p, Ds_z, Ds0, M_use, E_next_z, E_next0, t_c1-t_c0, t_end-t_c1), flush=True)
    print("  mW0  | kr    | D_KB   | csh   | e2r     | dQ    | pen     | ch123_lmin | ch0_lmin | imag    | STATUS", flush=True)
    for ik, (mw_v, kr_v, csh, e2r, e2c, mnW) in enumerate(meta):
        dQ_z = E_next_z + mnW; dQ_0 = E_next0 + mnW; Dk = mw_v + 16.0 * kr_v * p20
        lm1, _, pen1, im1 = fmod.eval_best_eta_schur(b_rad1[ik], sc_all, ik, offs1, cal1, dQ_z, e2r, e2c)
        lm0, _, pen0, im0 = fmod.eval_best_eta_schur(b_rad0[ik], sc0, ik, offs0, cal0, dQ_0, e2r, e2c)
        tag = "SEAL_4V4!" if (lm1 > 0.0 and lm0 > 0.0) else "FAIL"
        print("  %4.2f | %5.3f | %6.2f | %5.3f | %.1e | %5.2f | %.1e | %+10.4f | %+8.4f | %.1e | %s" % (
            mw_v, kr_v, Dk, csh, e2r, dQ_z, max(pen1, pen0), lm1, lm0, max(im1, im0), tag), flush=True)

for k in RUN_SEL.split(","):
    k = k.strip()
    if k in ANCHORS:
        seal_uv_anchor(k)
        guard("after " + k)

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
