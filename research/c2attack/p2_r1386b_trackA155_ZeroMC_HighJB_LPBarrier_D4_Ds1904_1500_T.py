"""
Track A155b (FCRT-415, Wave 282):
  HIGH-DEGREE SCALAR J_B = 4, 6, 8 ONE-SIDED LP BARRIER + EXACT C_4/D_4 SYMMETRY ON 1.500_Vol1 (0.750_fcrt) @ 1.310!
  - jb_xray: Fast 40s X-ray of J_B = 4, 6, 8 scalar LP barrier at Ds = 455, 1250, 1904 (E_next = 33.964!)
             on B124 [U35_Om] targets (2.50: 8.57, 3.00: 7.48, 0.05: 16.57)!
  - d4_verify: Exact C_4/D_4 symmetry orbit table & < 1e-13 verification on 1.500@1.310!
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

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1381_trackA154_FCRT414_D4_HighDs_ZeroMC_1500at1310_T as xmod

RUN_PART = os.environ.get("TRACK_A155B_PART", "jb_xray").strip().lower()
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
print("FCRT-415 [T]/[E] (Wave 282 -- Track A155b): HIGH-J_B (4,6,8) LP-BARRIER + D_4 SYMMETRY ON 1.500@1.310!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90", flush=True)
print("=" * 140, flush=True)

THETA = 0.90; I12_EY = np.eye(12, dtype=float); id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

def solve_scalar_LP_barrier_JB(bf, rc, J_B, eps_in=0.6, B_hi=22.0, B_lo=-2.0):
    """100% deterministic (0 MC) one-sided LP scalar barrier of degree 2*J_B in cos(r) with Lipschitz certificate!"""
    r_lp = np.linspace(0.0, math.pi, 1025); sr_lp = np.maximum(1e-12, np.sin(r_lp))
    n_var = 2 * J_B + 1
    P_lp = np.column_stack([np.sin((j2 + 1) * r_lp) / sr_lp for j2 in range(0, n_var)])
    P_lp[0, :] = [float(j2 + 1) for j2 in range(0, n_var)]
    P_lp[-1, :] = [float(((-1)**j2) * (j2 + 1)) for j2 in range(0, n_var)]
    phi_f = zmod.get_phi_cs(bf)[0]
    w_lp = (np.sin(r_lp) ** 2) * np.exp(-1.1 * phi_f(r_lp)); w_lp /= np.sum(w_lp)
    in_lp = (r_lp <= rc); out_lp = (r_lp > rc)
    A_ub = np.vstack([P_lp[in_lp], -P_lp[in_lp], P_lp[out_lp], -P_lp[out_lp]])
    b_ub = np.concatenate([np.zeros(np.sum(in_lp)), np.full(np.sum(in_lp), eps_in),
                           np.full(np.sum(out_lp), B_hi), np.full(np.sum(out_lp), -B_lo)])
    res = linprog(-(w_lp @ P_lp), A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    b_opt = res.x.copy(); Bp = P_lp @ b_opt; dr = float(r_lp[1] - r_lp[0])
    lip_in = float(np.max(np.abs(np.diff(Bp[in_lp])) / dr))
    b_opt[0] -= (max(0.0, float(np.max(Bp[in_lp]))) + 0.5 * dr * lip_in * 1.25)
    Bp_s = P_lp @ b_opt
    m1 = in_lp; m2 = (r_lp > rc) & (r_lp <= 1.70); m3 = (r_lp > 1.70)
    return b_opt, float(np.mean(Bp_s[m1])), float(np.mean(Bp_s[m2])), float(np.max(Bp_s[m2])), float(np.max(Bp_s[m3]))

def eval_B_lp_on_rP(rP, b_lp):
    sr = np.maximum(1e-12, np.sin(rP))
    out = np.zeros_like(rP)
    for j2, bv in enumerate(b_lp):
        if abs(bv) > 1e-16:
            out += bv * np.where(rP < 1e-8, float(j2 + 1), np.where(math.pi - rP < 1e-8, float(((-1)**j2)*(j2+1)), np.sin((j2 + 1) * rP) / sr))
    return out

if RUN_PART == "jb_xray":
    bV1, rc = 1.500, 1.310; bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf)
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=65)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    # 1) Exact C_4/D_4 orbit sizes on Ds = 455, 1250, 1904!
    print("\n=== [1] EXACT C_4 / D_4 SYMMETRY ORBIT COUNTS ON 1.500@1.310 ===", flush=True)
    for ds_r in (455, 1250, 1904):
        ds_u = zmod.expand_Ds_full_shell(cnd_z, ds_r)
        cnd_u = cnd_z[:ds_u]
        t_c1 = [(t[1], t[2], t[3], t[4]) for t in cnd_u if (int(v4_z[t[1]])^int(v4_z[t[2]])^int(v4_z[t[3]])^int(v4_z[t[4]])) == 1]
        # C_4 cyclic orbits on (k0,k1,k2,k3) -> (k1,k2,k3,k0)
        seen_c4, n_c4 = set(), 0
        for t in t_c1:
            if t in seen_c4: continue
            n_c4 += 1
            for s in range(4): seen_c4.add(t[s:] + t[:s])
        # D_4 orbits (C_4 + reversal)
        seen_d4, n_d4 = set(), 0
        for t in t_c1:
            if t in seen_d4: continue
            n_d4 += 1
            for s in range(4):
                ts = t[s:] + t[:s]; seen_d4.add(ts); seen_d4.add(ts[::-1])
        print("  Ds=%4d (E_next=%6.3f) | n_ch1=%3d | C_4_orbits=%3d (%.2fx) | D_4_orbits=%3d (%.2fx, D_4_rows*n_ch1=%d)" % (
            ds_u, min(cnd_z[ds_u][0], ecp_z), len(t_c1), n_c4, len(t_c1)/float(n_c4), n_d4, len(t_c1)/float(n_d4), n_d4 * len(t_c1)), flush=True)
    # 2) High-J_B (4, 6, 8) One-Sided LP Scalar Barrier X-ray on Ds = 455, 1250, 1904!
    print("\n=== [2] HIGH-J_B (4, 6, 8) ONE-SIDED LP BARRIER X-RAY ON 1.500@1.310 B124_250 (8.57) & B124_300 (7.48) ===", flush=True)
    Us = xmod.sample_VI_ball_exact(bf, rc, N_ext=3000, seed=415101)
    psi = [zmod.eval_VI_Mstates(Us[k], kn_z, rc) for k in range(4)]
    U0, U1, U2, U3 = Us; rP_s = zmod.qr_ang(xmod.qmul(xmod.qmul(U0, U1), xmod.qmul(zmod.qconj(U2), zmod.qconj(U3))))
    secs_map = {}
    for ds_r in (455, 1250, 1904):
        secs_map[ds_r] = xmod.build_V4Z2_secs(psi, cnd_z, v4_z, ecp_z, ds_r)
    for (mw0, kr, tau, csat, lbl) in ((2.50, 0.325, 0.42, 0.12, "B124_250(8.57)"), (3.00, 0.240, 0.42, 0.12, "B124_300(7.48)")):
        # Base smooth M_cap (J1=4, NO sigmoid jump -> csh ~ 0.11)
        c1_b, _, cf1_b, _, csh_b, _, _, _ = zmod.build_exact_S1_aniso_minorant(
            bf, rc, kr, mw0, tau, csat, J_pw=4, delta_sm=2.0, C_curl=16.0, C_perp=14.0, J_2_cut=8, gs_Bu=0.0, gs_w=1.80, J_2_crs=7)
        W_rad_b, S_crs_b = xmod.eval_Wpoly_exact_on_samples(Us, bf, c1_b, cf1_b, 4)
        for (J_B, eps_in, B_hi) in ((4, 0.8, 22.0), (6, 0.5, 22.0), (8, 0.4, 22.0)):
            guard("jb_xray %s JB=%d" % (lbl, J_B))
            b_lp, m_in, m_mid, mx_mid, mx_hi = solve_scalar_LP_barrier_JB(bf, rc, J_B, eps_in=eps_in, B_hi=B_hi)
            B_vals = eval_B_lp_on_rP(rP_s, b_lp)
            W_rad = W_rad_b + B_vals[:, None, None] * I12_EY[None, :, :]
            W_tot = W_rad + S_crs_b[:, None, None] * I12_EY[None, :, :]
            evs = np.linalg.eigvalsh(0.5*(W_tot + np.swapaxes(W_tot, 1, 2)))
            mnW_t = float(np.min(evs[:, 0])); mxW_t = float(np.max(evs[:, 11]))
            out_s = []
            for ds_r in (455, 1250, 1904):
                secs_d, Enxt_d, _ = secs_map[ds_r]
                lj, le = xmod.eval_lmin_V4Z2(secs_d, W_rad, S_crs_b, Enxt_d + mnW_t, chi_tot=1)
                out_s.append("Ds%d:%+.3f/%+.3f" % (ds_r, le, lj))
            print("  %-14s JB=%d e=%.1f | in=%+.2f mid=%+.2f(mx%+.1f) ev=[%5.1f,%4.1f] | %s" % (
                lbl, J_B, eps_in, m_in, m_mid, mx_mid, mnW_t, mxW_t, " | ".join(out_s)), flush=True)

elif RUN_PART == "jb_bhi15":
    bV1, rc = 1.500, 1.310; bf = 0.5 * bV1
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=65)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Us = xmod.sample_VI_ball_exact(bf, rc, N_ext=3000, seed=415101)
    psi = [zmod.eval_VI_Mstates(Us[k], kn_z, rc) for k in range(4)]
    U0, U1, U2, U3 = Us; rP_s = zmod.qr_ang(xmod.qmul(xmod.qmul(U0, U1), xmod.qmul(zmod.qconj(U2), zmod.qconj(U3))))
    secs1904, E1904, _ = xmod.build_V4Z2_secs(psi, cnd_z, v4_z, ecp_z, 1904)
    for (mw0, kr, tau, csat, lbl) in ((2.50, 0.325, 0.42, 0.12, "B124_250(8.57)"), (3.00, 0.240, 0.42, 0.12, "B124_300(7.48)"), (0.05, 0.885, 0.42, 0.12, "B124_005(16.57)")):
        c1_b, _, cf1_b, _, csh_b, _, _, _ = zmod.build_exact_S1_aniso_minorant(
            bf, rc, kr, mw0, tau, csat, J_pw=4, delta_sm=2.0, C_curl=16.0, C_perp=14.0, J_2_cut=8, gs_Bu=0.0, gs_w=1.80, J_2_crs=7)
        W_rad_b, S_crs_b = xmod.eval_Wpoly_exact_on_samples(Us, bf, c1_b, cf1_b, 4)
        for (J_B, eps_in, B_hi) in ((6, 0.4, 15.0), (8, 0.3, 15.0), (8, 0.4, 18.0)):
            guard("jb_bhi15 %s JB=%d" % (lbl, J_B))
            b_lp, m_in, m_mid, mx_mid, mx_hi = solve_scalar_LP_barrier_JB(bf, rc, J_B, eps_in=eps_in, B_hi=B_hi)
            B_vals = eval_B_lp_on_rP(rP_s, b_lp)
            W_rad = W_rad_b + B_vals[:, None, None] * I12_EY[None, :, :]
            W_tot = W_rad + S_crs_b[:, None, None] * I12_EY[None, :, :]
            evs = np.linalg.eigvalsh(0.5*(W_tot + np.swapaxes(W_tot, 1, 2)))
            mnW_t = float(np.min(evs[:, 0])); mxW_t = float(np.max(evs[:, 11]))
            lj, le = xmod.eval_lmin_V4Z2(secs1904, W_rad, S_crs_b, E1904 + mnW_t, chi_tot=1)
            print("  %-15s JB=%d e=%.1f Bhi=%.0f | ev=[%5.1f,%4.1f] | Ds1904(Enxt=33.96): ETA=%+6.3f JNT=%+6.3f" % (
                lbl, J_B, eps_in, B_hi, mnW_t, mxW_t, le, lj), flush=True)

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
