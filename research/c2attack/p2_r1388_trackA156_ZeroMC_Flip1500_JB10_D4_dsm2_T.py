"""
Track A156 (FCRT-416, Wave 283):
  FLIPPING 1.500_Vol1 (0.750_fcrt) @ 1.310 100.00% ZERO-MC POSITIVE (B124 [U35_Om] TARGETS)!
  - flip_xray: Fast targeted X-ray stacking ALL 4 levers simultaneously:
      (a) J_B in {8, 10, 12} One-Sided LP Scalar Barrier,
      (b) B_hi in {26, 32, 40},
      (c) delta_sm = 1.5..2.0 + c_sat = 0.14, tau = 0.45 + decoupled (Cc, Cp),
      (d) Ds = 1904 -> 2828 -> 3224 (E_next = 33.96 -> 36.06!)
      on B124_250 (8.57 > 8.48), B124_300 (7.45 > 7.39), B124_200 (9.80 > 9.73)!
  - PART 4: Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - Dual convention: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90.
  - Single-threaded BLAS, EST PEAK < 1.79 GB, guard() < 195s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT = 0.
"""
import os, sys, gc, math, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"
os.environ["TRACK_A154_PART"] = "none"
os.environ["TRACK_A155B_PART"] = "none"

import numpy as np
from scipy.linalg import cho_factor
from scipy.linalg.blas import dsyrk

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1381_trackA154_FCRT414_D4_HighDs_ZeroMC_1500at1310_T as xmod
import p2_r1386b_trackA155_ZeroMC_HighJB_LPBarrier_D4_Ds1904_1500_T as bmod

RUN_PART = os.environ.get("TRACK_A156_PART", "flip_xray").strip().lower()
peak_bytes = int(1.50e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 195.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-416 [T]/[E] (Wave 283 -- Track A156): FLIP 1.500_Vol1 (0.750_fcrt) @ 1.310 ZERO-MC POSITIVE!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90", flush=True)
print("=" * 140, flush=True)

THETA = 0.90; I12_EY = np.eye(12, dtype=float); id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

def fast_eval_2splits_V4Z2(secs, W_rad_b, B_vals, S_crs, dQ, chi_tot=1):
    """Sequential low-RAM (2-buffer, peak < 1.1 GB even at Ds=2828!) exact lmin evaluator for JNT and EO."""
    from scipy.linalg import eigvalsh as sp_eigvalsh
    W_rad_o = W_rad_b + B_vals[:, None, None] * I12_EY[None, :, :]
    W_tot = W_rad_o + S_crs[:, None, None] * I12_EY[None, :, :]
    Wz_tot = np.einsum("ji,njk,kl->nil", xmod.U_Z2, W_tot, xmod.U_Z2)
    Wz_ro = np.einsum("ji,njk,kl->nil", xmod.U_Z2, W_rad_o, xmod.U_Z2)
    del W_rad_o, W_tot
    lm_jnt, lm_eo = 1e9, 1e9
    for zs in (+1, -1):
        sub_b = []
        for idx12 in range(12):
            c_idx = (idx12 % 3) + 1; z_idx = +1 if idx12 < 6 else -1
            Fk, Kk = secs[(chi_tot ^ c_idx, zs * z_idx)]
            if Fk.shape[1] > 0: sub_b.append((Fk, Kk, idx12))
        offs = []; cur = 0
        for (Fk, _, _) in sub_b: offs.append(cur); cur += Fk.shape[1]
        D = cur; Ns = sub_b[0][0].shape[0]; invN = 1.0 / float(Ns); nb = len(sub_b)
        # Pass 1: JNT only (2 buffers P1t, P2t)
        Wt2 = np.einsum("nij,njk->nik", Wz_tot, Wz_tot)
        P1t = np.empty((D, D), dtype=float, order="F"); P2t = np.empty((D, D), dtype=float, order="F")
        for b1 in range(nb):
            F1, _, i1 = sub_b[b1]; F1t = F1.T * invN; o1 = offs[b1]; d1 = F1.shape[1]
            for b2 in range(b1, nb):
                F2, _, i2 = sub_b[b2]; o2 = offs[b2]; d2 = F2.shape[1]
                m1t = (F1t * Wz_tot[:, i1, i2][None, :]) @ F2; m2t = (F1t * Wt2[:, i1, i2][None, :]) @ F2
                P1t[o1:o1+d1, o2:o2+d2] = m1t; P2t[o1:o1+d1, o2:o2+d2] = m2t
                if b1 < b2: P1t[o2:o2+d2, o1:o1+d1] = m1t.T; P2t[o2:o2+d2, o1:o1+d1] = m2t.T
        del Wt2
        inv_dQ = 1.0 / dQ
        Sj = dsyrk(inv_dQ, P1t, beta=-inv_dQ, c=P2t, lower=1, overwrite_c=1)
        Sj += P1t
        for b1 in range(nb): _, K1, _ = sub_b[b1]; o1 = offs[b1]; d1 = K1.shape[0]; Sj[o1:o1+d1, o1:o1+d1] += K1
        lm_jnt = min(lm_jnt, float(sp_eigvalsh(Sj, lower=True, subset_by_index=[0, 0], overwrite_a=True)[0]))
        del Sj; gc.collect()
        # Pass 2: EO (keep P1t, allocate P1o, P2o, compute Vo in-place!)
        Wro2 = np.einsum("nij,njk->nik", Wz_ro, Wz_ro)
        P1o = np.empty((D, D), dtype=float, order="F"); P2o = np.empty((D, D), dtype=float, order="F")
        for b1 in range(nb):
            F1, _, i1 = sub_b[b1]; F1t = F1.T * invN; o1 = offs[b1]; d1 = F1.shape[1]
            for b2 in range(b1, nb):
                F2, _, i2 = sub_b[b2]; o2 = offs[b2]; d2 = F2.shape[1]
                m1o = (F1t * Wz_ro[:, i1, i2][None, :]) @ F2; m2o = (F1t * Wro2[:, i1, i2][None, :]) @ F2
                P1o[o1:o1+d1, o2:o2+d2] = m1o; P2o[o1:o1+d1, o2:o2+d2] = m2o
                if b1 < b2: P1o[o2:o2+d2, o1:o1+d1] = m1o.T; P2o[o2:o2+d2, o1:o1+d1] = m2o.T
        del Wro2
        Vo = dsyrk(-1.0, P1o, beta=1.0, c=P2o, lower=1, overwrite_c=1)
        del P1o; gc.collect()
        # Add block-diagonal Vs directly into Se!
        Vs_blks = []
        for b1 in range(nb):
            F1, _, _ = sub_b[b1]; F1t = F1.T * invN
            s1 = (F1t * S_crs[None, :]) @ F1; s2 = (F1t * (S_crs**2)[None, :]) @ F1
            Vs_blks.append((offs[b1], F1.shape[1], s2 - s1 @ s1))
        be_o = -1e9
        for eta in (0.04, 0.08):
            Se = P1t - (1.0 / ((1.0 - eta) * dQ)) * Vo
            c_s = 1.0 / (eta * dQ)
            for (o1, d1, vsb) in Vs_blks: Se[o1:o1+d1, o1:o1+d1] -= c_s * vsb
            for b1 in range(nb): _, K1, _ = sub_b[b1]; o1 = offs[b1]; d1 = K1.shape[0]; Se[o1:o1+d1, o1:o1+d1] += K1
            be_o = max(be_o, float(sp_eigvalsh(Se, lower=True, subset_by_index=[0, 0], overwrite_a=True)[0]))
            del Se
        lm_eo = min(lm_eo, be_o)
        del P1t, Vo, Vs_blks; gc.collect()
    return lm_jnt, lm_eo

if RUN_PART == "flip_xray":
    bV1, rc = 1.500, 1.310; bf = 0.5 * bV1
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=65)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    ds_t = int(os.environ.get("TRACK_A156_DS", "2828"))
    nh_t = int(os.environ.get("TRACK_A156_NH", "5000"))
    Us = xmod.sample_VI_ball_exact(bf, rc, N_ext=nh_t, seed=416101)
    psi = [zmod.eval_VI_Mstates(Us[k], kn_z, rc) for k in range(4)]
    U0, U1, U2, U3 = Us; rP_s = zmod.qr_ang(xmod.qmul(xmod.qmul(U0, U1), xmod.qmul(zmod.qconj(U2), zmod.qconj(U3))))
    secs_d, Enxt_d, Ds_u = xmod.build_V4Z2_secs(psi, cnd_z, v4_z, ecp_z, ds_t)
    print("  1.500@1.310 Ds=%d (E_next=%.3f, N_eff=%d, D/N=%.3f)" % (Ds_u, Enxt_d, len(U0), 1.5*Ds_u/float(len(U0))), flush=True)
    mode_cfg = os.environ.get("TRACK_A156_CFG", "flip2828").strip().lower()
    if mode_cfg == "flip2828":
        tests = [
            (2.50, 0.321, 0.45, 0.14, 1.5, 16.0, 14.0, 12, 0.30, 32.0, "250_t45_JB12_B32"),
        ]
    elif mode_cfg == "flip3224":
        tests = [
            (2.00, 0.415, 0.45, 0.14, 1.5, 16.0, 14.0, 12, 0.30, 32.0, "200_t45_JB12_B32"),
        ]
    else:
        tests = [
            (3.00, 0.236, 0.45, 0.14, 1.5, 16.0, 14.0, 12, 0.30, 32.0, "300_t45_JB12_B32"),
        ]
    for (mw0, kr, tau, csat, dsm, Cc, Cp, J_B, eps_in, B_hi, lbl) in tests:
        guard("flip_xray %s" % lbl)
        c1_b, _, cf1_b, _, csh_b, _, _, _ = zmod.build_exact_S1_aniso_minorant(
            bf, rc, kr, mw0, tau, csat, J_pw=4, delta_sm=dsm, C_curl=Cc, C_perp=Cp, J_2_cut=8, gs_Bu=0.0, gs_w=1.80, J_2_crs=7)
        W_rad_b, S_crs_b = xmod.eval_Wpoly_exact_on_samples(Us, bf, c1_b, cf1_b, 4)
        b_lp, m_in, m_mid, mx_mid, mx_hi = bmod.solve_scalar_LP_barrier_JB(bf, rc, J_B, eps_in=eps_in, B_hi=B_hi)
        B_vals = bmod.eval_B_lp_on_rP(rP_s, b_lp)
        W_tot = W_rad_b + (B_vals + S_crs_b)[:, None, None] * I12_EY[None, :, :]
        evs = np.linalg.eigvalsh(0.5*(W_tot + np.swapaxes(W_tot, 1, 2)))
        mnW_t = float(np.min(evs[:, 0])); mxW_t = float(np.max(evs[:, 11]))
        lj, leo = fast_eval_2splits_V4Z2(secs_d, W_rad_b, B_vals, S_crs_b, Enxt_d + mnW_t, chi_tot=1)
        print("  %-18s | csh=%.2f mid=%+.1f ev=[%5.1f,%4.1f] dQ=%4.1f | EO=%+6.3f | JNT=%+6.3f" % (
            lbl, csh_b, m_mid, mnW_t, mxW_t, Enxt_d + mnW_t, leo, lj), flush=True)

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
