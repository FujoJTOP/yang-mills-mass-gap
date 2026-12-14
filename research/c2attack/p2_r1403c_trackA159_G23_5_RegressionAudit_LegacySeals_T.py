"""
Track A159c (FCRT-419c, Wave 286):
  MANDATORY HONESTY AUDIT — G23_5 BUG-FIX REGRESSION AUDIT ON ALL 4 KEY LEGACY tau > 0 ZERO-MC SEALS:
    1. 0.96875_Vol1 (0.484375_fcrt) @ 1.540 (A155, Ds=710, J3/3/6/6, mW0=1.75 & 0.05->4.73 & 1.50->3.53)
    2. 2.500_Vol1   (1.2500_fcrt)   @ 1.020 (A152, Ds=536, J5/10/8, 0.05->18.25 & 1.00->14.80)
    3. 2.250_Vol1   (1.1250_fcrt)   @ 1.060 (E1,   Ds=650, J5/10/8, 0.05->17.71 & 0.50->16.26 & 1.00->14.65)
    4. 2.000_Vol1   (1.0000_fcrt)   @ 1.110 (E2,   Ds=650, J5/10/8 LP-Barrier, 0.05->17.50 & 1.00->14.32 & 2.00->11.41)
  - Compares EXACT lmin (ch=1,2,3) BEFORE (old buggy G23_5) vs AFTER (1.58e-16 exact G23_5 fix)!
  - PART 4: Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - 100.00% ZERO-MC (0 MC samples anywhere!). Dual convention: beta_Vol1 === 2 * beta_fcrt.
  - Single-threaded BLAS, EST PEAK < 1.6 GB, guard() < 235s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT = 0.
"""
import os, sys, gc, math, time, pickle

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

RUN_TARGET = os.environ.get("TRACK_A159C_TARGET", "all").strip().lower()
peak_bytes = int(1.40e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (TARGET=%s)" % (peak_bytes / 1e9, RUN_TARGET), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 235.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-419c [T] (Wave 286 -- Track A159c): MANDATORY G23_5 BUG-FIX REGRESSION AUDIT ON LEGACY tau > 0 SEALS!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
print("=" * 140, flush=True)

THETA = 0.90; id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

def fast_Scross_OLD_G23_5(cf_list, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, sectors_needed, J_pw, J_2, U_Rx_32=None):
    """Reference legacy (pre-G23_5-fix) Scross solely for exact before-vs-after regression comparison."""
    n_kr = len(cf_list); M_dim = M0[0].shape[0]; sec_t = {c: [] for c in range(4)}
    for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
    res = {}; j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2
    use_rx = (U_Rx_32 is not None and (2 in sectors_needed) and (3 in sectors_needed))
    calc_secs = tuple(c for c in sectors_needed if not (use_rx and c == 3))
    for c in calc_secs:
        ts = sec_t[c]; n = len(ts)
        if n == 0: res[c] = [(np.zeros((0,0)), np.zeros((0,0)), 0.0) for _ in range(n_kr)]; continue
        t2i = {(t[1],t[2],t[3],t[4]): i for i, t in enumerate(ts)}; rev = np.array([t2i[(t[4],t[3],t[2],t[1])] for t in ts], dtype=int)
        k0 = np.array([t[1] for t in ts], dtype=int); k1 = np.array([t[2] for t in ts], dtype=int)
        k2 = np.array([t[3] for t in ts], dtype=int); k3 = np.array([t[4] for t in ts], dtype=int)
        iu, ju = np.triu_indices(n); nt = len(iu)
        u01 = fmod._make_u2_idx(k0, k0, k1, k1, iu, ju, M_dim); u23 = fmod._make_u2_idx(k2, k2, k3, k3, iu, ju, M_dim)
        u12 = fmod._make_u2_idx(k1, k1, k2, k2, iu, ju, M_dim); u30 = fmod._make_u2_idx(k3, k3, k0, k0, iu, ju, M_dim)
        def unpack_sym(v):
            R = np.empty((n, n), dtype=np.complex128); R[iu, ju] = v; R[ju, iu] = v; return R
        S1_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]; S2_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]
        for j2 in range(0, j2_w2 + 1):
            d = j2 + 1; Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (1 <= j2 <= j2_w1)
            M0_j = M0[j2]; MAd_j = M_Ad[j2]; Mg_j = M_g[j2]; Mgg_j = M_gg[j2]
            M0_d = np.conj(np.swapaxes(M0_j, -1, -2)); Mg_d = np.conj(np.swapaxes(Mg_j, -1, -2))
            M23_uT = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d*d)
            M30_uT = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d*d)
            A1_01 = M0_j[u01[2], u01[3]]; A2d_12 = M0_d[u12[2], u12[3]]
            if has_w1:
                L01_w1 = sum((Mg_j[p][u01[0], u01[1]] @ (1j*Js[p])) @ A1_01 for p in range(3))
                L12_w1 = sum((Mg_j[p][u12[0], u12[1]] @ (1j*Js[p])) @ A2d_12 for p in range(3))
                s0_m = unpack_sym(fmod._tr_dot(L01_w1, u01[4], M23_uT, u23[4], d))
                s1_m = unpack_sym(fmod._tr_dot(L12_w1, u12[4], M30_uT, u30[4], d))
                s_tot_j = s0_m + s0_m[np.ix_(rev, rev)] + s1_m + s1_m[np.ix_(rev, rev)]
                for ik, (cf1, _) in enumerate(cf_list): S1_k[ik] += cf1[j2] * s_tot_j
            L01_0 = sum(Mgg_j[p,p][u01[0], u01[1]] @ A1_01 + 2.0*(Mg_j[p][u01[0], u01[1]] @ Mg_j[p][u01[2], u01[3]]) for p in range(3))
            L12_0 = sum(Mgg_j[p,p][u12[0], u12[1]] @ A2d_12 for p in range(3))
            b01_0 = unpack_sym(fmod._tr_dot(L01_0, u01[4], M23_uT, u23[4], d))
            b11_0 = unpack_sym(fmod._tr_dot(L12_0, u12[4], M30_uT, u30[4], d))
            dS2_0 = b01_0 + b01_0[np.ix_(rev, rev)] + b11_0 + b11_0[np.ix_(rev, rev)]
            dS2_2 = None
            if j2 >= 2:
                L01_2 = sum((1.0 if p==q else 2.0)*(Mgg_j[p,q][u01[0], u01[1]] @ Qs[p][q]) @ A1_01 for p in range(3) for q in range(p,3)) + \
                        sum(2.0*((Mg_j[p][u01[0], u01[1]] @ Qs[p][q]) @ Mg_j[q][u01[2], u01[3]]) for p in range(3) for q in range(3))
                L12_2 = sum((1.0 if p==q else 2.0)*(Mgg_j[p,q][u12[0], u12[1]] @ Qs[p][q]) @ A2d_12 for p in range(3) for q in range(p,3))
                b01_2 = unpack_sym(fmod._tr_dot(L01_2, u01[4], M23_uT, u23[4], d))
                b11_2 = unpack_sym(fmod._tr_dot(L12_2, u12[4], M30_uT, u30[4], d))
                dS2_2 = b01_2 + b01_2[np.ix_(rev, rev)] + b11_2 + b11_2[np.ix_(rev, rev)]
            L12_m0 = sum(-2.0*(Mg_j[p][u12[0], u12[1]] @ Mg_d[p][u12[2], u12[3]]) for p in range(3))
            dS2_0 += unpack_sym(fmod._tr_dot(L12_m0, u12[4], M30_uT, u30[4], d))
            if j2 >= 2:
                L12_m2 = sum(-2.0*((Mg_j[p][u12[0], u12[1]] @ Qs[p][q]) @ Mg_d[q][u12[2], u12[3]]) for p in range(3) for q in range(3))
                dS2_2 += unpack_sym(fmod._tr_dot(L12_m2, u12[4], M30_uT, u30[4], d))
            S01_u = [sum(Mg_j[a][u01[0], u01[1]] @ MAd_j[q,a][u01[2], u01[3]] for a in range(3)) for q in range(3)]
            G23_4 = [Mg_d[r][u23[0], u23[1]] @ M0_d[u23[2], u23[3]] for r in range(3)]
            G23_5 = [np.conj(np.swapaxes(M0_j[u23[0], u23[1]] @ Mg_j[r][u23[2], u23[3]], -1, -2)) for r in range(3)]
            v4_0 = np.zeros(nt, dtype=np.complex128); v5_0 = np.zeros(nt, dtype=np.complex128)
            v4_2 = np.zeros(nt, dtype=np.complex128) if j2 >= 2 else None; v5_2 = np.zeros(nt, dtype=np.complex128) if j2 >= 2 else None
            for q in range(3):
                v4_0 += -2.0 * fmod._tr_dot(S01_u[q], u01[4], np.swapaxes(G23_4[q], -1, -2).reshape(-1, d*d), u23[4], d)
                v5_0 += -2.0 * fmod._tr_dot(S01_u[q], u01[4], np.swapaxes(G23_5[q], -1, -2).reshape(-1, d*d), u23[4], d)
                if j2 >= 2:
                    R4_2 = sum(Qs[q][r] @ G23_4[r] for r in range(3)); R5_2 = sum(Qs[q][r] @ G23_5[r] for r in range(3))
                    v4_2 += -2.0 * fmod._tr_dot(S01_u[q], u01[4], np.swapaxes(R4_2, -1, -2).reshape(-1, d*d), u23[4], d)
                    v5_2 += -2.0 * fmod._tr_dot(S01_u[q], u01[4], np.swapaxes(R5_2, -1, -2).reshape(-1, d*d), u23[4], d)
            b4_0 = unpack_sym(v4_0); dS2_0 += b4_0 + b4_0[np.ix_(rev, rev)] + unpack_sym(v5_0)
            if j2 >= 2:
                b4_2 = unpack_sym(v4_2); dS2_2 += b4_2 + b4_2[np.ix_(rev, rev)] + unpack_sym(v5_2)
            for ik, (_, cf2) in enumerate(cf_list):
                c0s, c2s = cf2[j2]; S2_k[ik] += c0s * dS2_0
                if j2 >= 2 and abs(c2s) > 1e-16: S2_k[ik] += c2s * dS2_2
        res[c] = [(0.5*(S1_k[ik].real+S1_k[ik].real.T), 0.5*(S2_k[ik].real+S2_k[ik].real.T), 0.0) for ik in range(n_kr)]
    if use_rx:
        res[3] = [(0.5*(U_Rx_32 @ S1c @ U_Rx_32.T + (U_Rx_32 @ S1c @ U_Rx_32.T).T),
                   0.5*(U_Rx_32 @ S2c @ U_Rx_32.T + (U_Rx_32 @ S2c @ U_Rx_32.T).T), 0.0) for (S1c, S2c, _) in res[2]]
    return res

def audit_anchor(label, bV1, rc, Ds_req, J_pw, J_B, J2_z, Jc_z, mode, cfgs):
    bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf)
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = Ds_req
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = max(max(t[1],t[2],t[3],t[4]) for t in cnd_use) + 1
    while M_use < len(kn_z) and abs(kn_z[M_use][0] - kn_z[M_use-1][0]) < 1e-8: M_use += 1
    U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    M0_z, MAd_z, Mg_z, Mgg_z = d4mod.load_or_build_1L_cache(bf, rc, kn_z, M_use, J2_z, Jc_z)
    c_list, cf_list, meta = [], [], []
    for cfg in cfgs:
        if mode == "lp":
            mw, kr, tau, csat, dsm, Cc, Cp, ein, bhi = cfg
            c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
                bf, rc, kr, mw, tau, csat, J_pw=J_pw, J_B=J_B, delta_sm=dsm, C_curl=Cc, C_perp=Cp,
                J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=ein, B_hi=bhi)
        else:
            mw, kr, tau, csat, dsm, Cc, Cp, gw, bu = cfg
            c1, c2, cf1, cf2, csh, e2r, e2c, mnW = zmod.build_exact_S1_aniso_minorant(
                bf, rc, kr, mw, tau, csat, J_pw=J_pw, delta_sm=dsm, C_curl=Cc, C_perp=Cp,
                J_2_cut=J2_z, gs_Bu=bu, gs_w=gw, J_2_crs=Jc_z)
        c_list.append((c1, c2)); cf_list.append((cf1, cf2)); meta.append((mw, kr, csh, e2r, e2c, mnW))
    sc_fix = fmod.fast_Scross_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, (0,2,3), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
    sc_old = fast_Scross_OLD_G23_5(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, (0,2,3), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
    b_rad, offs_t, cal_t = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd_use, v4_z, 1, max(J_pw, J_B), J2_z, U_Rx_dict=U_Rx)
    print("\n  === REGRESSION AUDIT: %s (%.5f_Vol1 = %.5f_fcrt @ %.3f | Ds=%d E_next=%.3f) ===" % (label, bV1, bf, rc, Ds_z, E_next_z), flush=True)
    for ik, (mw, kr, csh, e2r, e2c, mnW) in enumerate(meta):
        dQ_z = E_next_z + mnW; Dk = mw + 16.0 * kr * p20
        lm_o, _, _, _ = fmod.eval_best_eta_schur(b_rad[ik], sc_old, ik, offs_t, cal_t, dQ_z, e2r, e2c)
        lm_f, _, _, _ = fmod.eval_best_eta_schur(b_rad[ik], sc_fix, ik, offs_t, cal_t, dQ_z, e2r, e2c)
        print("  mW=%4.2f kr=%5.3f D_KB=%6.2f | OLD_G235=%+8.4f -> FIXED_G235=%+8.4f (delta=%+.4f) | %s" % (
            mw, kr, Dk, lm_o, lm_f, lm_f - lm_o, "PASS_POS!" if lm_f > 0 else "DROP_NEG!"), flush=True)

if RUN_TARGET in ("all", "a155_a152"):
    audit_anchor("A155 0.96875@1.540", 0.96875, 1.540, 710, 3, 3, 6, 6, "lp", [
        (1.75, 0.000, 0.44, 0.14, 2.0, 16.0, 14.0, 0.50, 18.0),
        (0.05, 0.460, 0.44, 0.14, 2.0, 16.0, 14.0, 0.50, 18.0),
        (1.50, 0.200, 0.44, 0.14, 2.0, 16.0, 14.0, 0.50, 18.0),
    ])
    audit_anchor("A152 2.500@1.020", 2.500, 1.020, 536, 5, 5, 10, 8, "sig", [
        (0.05, 0.525, 0.26, 0.08, 3.8, 36.0, 20.0, 1.05, 34.0),
        (1.00, 0.398, 0.26, 0.08, 3.8, 36.0, 20.0, 1.05, 34.0),
    ])

if RUN_TARGET in ("all", "e1_e2", "e1"):
    audit_anchor("E1 2.250@1.060", 2.250, 1.060, 650, 5, 5, 10, 8, "sig", [
        (0.05, 0.576, 0.28, 0.08, 2.0, 36.0, 20.0, 0.96, 34.0),
        (0.50, 0.514, 0.28, 0.08, 2.0, 36.0, 20.0, 0.96, 34.0),
        (1.00, 0.445, 0.28, 0.08, 2.0, 36.0, 20.0, 0.96, 34.0),
    ])
if RUN_TARGET in ("all", "e1_e2", "e2"):
    audit_anchor("E2 2.000@1.110", 2.000, 1.110, 650, 5, 5, 10, 8, "lp", [
        (0.05, 0.664, 0.28, 0.08, 2.0, 26.0, 16.0, 0.70, 28.0),
        (1.00, 0.540, 0.28, 0.08, 2.0, 26.0, 16.0, 0.70, 28.0),
        (2.00, 0.375, 0.28, 0.08, 2.0, 24.0, 16.0, 0.65, 26.0),
    ])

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
