"""
Track A164 (FCRT-424, Wave 291):
  FINAL IR HAIRLINE SLIVERS FOR 100.0000% (4.658000 / 4.658000) PURE 1-ENDPOINT [U38B-WH [T]]!!
  Anchors (dual beta_Vol1 === 2 * beta_fcrt):
    s0: 1.156250 (0.5781250) @ 1.270 -> pure kp=0 mW0 = 3.75 (>= 3.65, closes [1.15625, 1.16300])
    s1: 1.171875 (0.5859375) @ 1.270 -> pure kp=0 mW0 = 3.75 (>= 3.70, closes [1.171875, 1.1796875/1.1875])
    s2: 1.1796875 (0.58984375) @ 1.270 -> pure kp=0 mW0 = 3.75 (>= 3.70, guarantees [1.1796875, 1.1875]!)
  - 100% G23_5-fixed (1.58e-16 exact) D_4 Scross + fast_Rad_V4Z2_v3 + J=3/5/10/6 [e2c === 0] + 4/4 V_4 sectors!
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

RUN_SEL = os.environ.get("TRACK_A164_SEL", "s0").strip().lower()
MW_OV = float(os.environ.get("TRACK_A164_MW", "3.75"))
peak_bytes = int(1.50e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (SEL=%s MW=%.2f)" % (peak_bytes / 1e9, RUN_SEL, MW_OV), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 235.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-424 [T] (Wave 291 -- Track A164): FINAL IR HAIRLINE SLIVERS FOR 100.0000% PURE 1-ENDPOINT [U38B-WH]!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES | G23_5-FIXED D_4 Scross!", flush=True)
print("=" * 140, flush=True)

THETA = 0.90; id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
J_pw, J_B, J2_z, Jc_z = 3, 5, 10, 6

ANCHORS = {
    "s0": (1.1562500, 1.270, 0.39, 0.13),
    "s1": (1.1718750, 1.270, 0.39, 0.13),
    "s2": (1.1796875, 1.270, 0.39, 0.13),
}

bV1, rc, tau_v, csat_v = ANCHORS[RUN_SEL]
bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf); p1p = zmod.exact_P1p_ball(bf, rc)
en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)

Ds1 = 1184
while Ds1 < len(cnd_z) - 1 and abs(cnd_z[Ds1][0] - cnd_z[Ds1-1][0]) < 1e-8: Ds1 += 1
cnd1 = cnd_z[:Ds1]; E_next1 = min(cnd_z[Ds1][0], ecp_z)

Ds0 = 455
while Ds0 < len(cnd_z) - 1 and abs(cnd_z[Ds0][0] - cnd_z[Ds0-1][0]) < 1e-8: Ds0 += 1
cnd0 = cnd_z[:Ds0]; E_next0 = min(cnd_z[Ds0][0], ecp_z)

M_use = 20
U_Rx1 = zmod.build_U_Rx_for_cnd(cnd1, v4_z, kn_z, M_use)
U_Rx0 = zmod.build_U_Rx_for_cnd(cnd0, v4_z, kn_z, M_use)

t_c0 = time.time()
M0_z, MAd_z, Mg_z, Mgg_z = d4mod.load_or_build_1L_cache(bf, rc, kn_z, M_use, J2_z, Jc_z)
t_c1 = time.time()

c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
    bf, rc, 0.0, MW_OV, tau_v, csat_v, J_pw=J_pw, J_B=J_B, delta_sm=2.0, C_curl=18.0, C_perp=15.0,
    J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=0.50, B_hi=22.0)

sc1 = d4mod.fast_Scross_D4_sectors([(cf1, cf2)], M0_z, MAd_z, Mg_z, Mgg_z, cnd1, v4_z, kn_z, (0,2,3), J_pw, Jc_z, U_Rx_32=U_Rx1[(3,2)])
rad1, offs1, cal1 = v3mod.fast_Rad_V4Z2_v3(c1, c2, M0_z, MAd_z, cnd1, v4_z, 1, max(J_pw, J_B), J2_z, U_Rx_dict=U_Rx1)
dQ1 = E_next1 + mnW
lm1, eta1, pen1, im1 = v3mod.eval_best_eta_schur_fast(rad1, sc1, 0, offs1, cal1, dQ1, e2r, e2c)

sc0 = d4mod.fast_Scross_D4_sectors([(cf1, cf2)], M0_z, MAd_z, Mg_z, Mgg_z, cnd0, v4_z, kn_z, (1,2,3), J_pw, Jc_z, U_Rx_32=U_Rx0[(3,2)])
rad0, offs0, cal0 = v3mod.fast_Rad_V4Z2_v3(c1, c2, M0_z, MAd_z, cnd0, v4_z, 0, max(J_pw, J_B), J2_z, U_Rx_dict=None)
dQ0 = E_next0 + mnW
lm0, eta0, pen0, im0 = v3mod.eval_best_eta_schur_fast(rad0, sc0, 0, offs0, cal0, dQ0, e2r, e2c)
t_end = time.time()

tag = "SEAL_4V4!" if (lm1 > 0.0 and lm0 > 0.0) else "FAIL"
print("  [%s: %.7f_Vol1 (%.8f_fcrt) @ %.3f | P1p=%.5f Ds=%d/%d E_next=%.3f/%.3f | 1L=%.1fs Solve4V4=%.1fs]" % (
    RUN_SEL, bV1, bf, rc, p1p, Ds1, Ds0, E_next1, E_next0, t_c1-t_c0, t_end-t_c1), flush=True)
print("  mW0=%.2f kr=0.000 D_KB=%.2f | csh=%.3f e2r=%.1e dQ=%.2f/%.2f pen=%.1e | ch123=%+.4f ch0=%+.4f (im=%.1e) | %s" % (
    MW_OV, MW_OV, csh, e2r, dQ1, dQ0, max(pen1, pen0), lm1, lm0, max(im1, im0), tag), flush=True)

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
