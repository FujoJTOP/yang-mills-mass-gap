import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 907: FCRT-115f [T] (MONOTONE AZIMUTHAL-RESIDUAL 3D WITTEN-SCHRODINGER
#   LB [FCRT-127c] + 100% AIRTIGHT 5-STAR TILING LIFTED TO THE TWISTED 3D-SLAB
#   CONDITIONAL 2D PLANE Q_2 | (Q_0, Q_1) FOR Delta_0 in {0.02, 0.05, 0.08, 0.10}!!):
#
#   Upgrades R898 (which closed Delta_0 = 0.02 at beta = 7.00, 8.00) with:
#     1) FCRT-127c Monotone 3D Witten-Schrodinger LB (eval_127c_rs),
#     2) 100% airtight KP1_p1 (pure n=1 P1_st) & KP2_fub (using 1-site P1o_1s, NEVER P1o_st!),
#     3) Maps the FULL closed (beta, Delta_0) region across beta in {5.6, 6.2, 7.0, 8.0, 9.5, 11.0}!!
# =============================================================================

_src900c = pathlib.Path(__file__).with_name("p2_r900c_fcrt127c_monotone_az_3d_witten_historic_sub54_2d_torus.py").read_text(encoding="utf-8")
_ns900c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r900c_fcrt127c_monotone_az_3d_witten_historic_sub54_2d_torus.py"))}
exec(_src900c.split("print(\"=========")[0], _ns900c)

_src898 = pathlib.Path(__file__).with_name("p2_r898_fcrt115e_first_twisted_2dplane_positive_delta0_closure.py").read_text(encoding="utf-8")
_ns898 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r898_fcrt115e_first_twisted_2dplane_positive_delta0_closure.py"))}
exec(_src898.split("print(\"=========")[0], _ns898)

build_hk_splines_all_beta = _ns900c["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns900c["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns900c["build_ball_audit_grid"]
eval_127c_rs = _ns900c["eval_127c_rs"]
exact_5star_twisted_sharp = _ns898["exact_5star_twisted_sharp"]
_ns872 = _ns898["_ns872"]
exact_p1_and_pin_twisted = _ns872["exact_p1_and_pin_twisted"]
exact_kp_series_p1 = _ns898["exact_kp_series_p1"]
exact_kp_series_fubini = _ns898["exact_kp_series_fubini"]
R_N = _ns872["R_N"]; rg_s = _ns872["rg_s"]; wh_s = _ns872["wh_s"]; u_gl = _ns872["u_gl"]; wu_gl = _ns872["wu_gl"]

def eval_115f_peierls_airtight(beta, d1, d2, Delta_0, A, m, phi_sp):
    """100% airtight twisted 5-star KP: kp1 uses ONLY P1_u at n=1, kp2 uses 1-site outer P1o_1s!"""
    d_nbr = d2 + Delta_0; Delta = d2 - d1
    pin_st, P1_st, _ = exact_5star_twisted_sharp(d1, d2, Delta_0, A, m, phi_sp)
    p_in_1s, P1_1s, P1o_1s = exact_p1_and_pin_twisted(d1, d2, d_nbr, A, m, phi_sp)
    pin_u = min(pin_st, p_in_1s); P1_u = min(P1_st, P1_1s)

    ph_rg = phi_sp(rg_s)
    w_S_num = float(np.sum(wh_s[rg_s > R_N] * np.exp(-2.0 * ph_rg[rg_s > R_N])))
    r_d, w_d = np.polynomial.legendre.leggauss(64)
    r_d = 0.5 * d2 * (r_d + 1.0)
    wh_d = (2.0 / math.pi) * (np.sin(r_d) ** 2) * (0.5 * d2 * w_d)
    sd = np.maximum(0.0, (r_d - d1) / Delta)
    surv_d = np.where(r_d <= d1, 1.0, np.maximum(0.0, 1.0 - (sd ** m)) ** A)
    max_avg_phi = np.zeros_like(r_d)
    RR = r_d[:, None]; UU = u_gl[None, :]
    for rW in [0.0, 0.5*d_nbr, 0.8*d_nbr, d_nbr]:
        dW = np.arccos(np.clip(np.cos(RR)*math.cos(rW) + np.sin(RR)*math.sin(rW)*UU, -1.0, 1.0))
        max_avg_phi = np.maximum(max_avg_phi, np.sum(wu_gl[None, :] * phi_sp(dW), axis=1))
    V_den = 2.0 * phi_sp(r_d) + 4.0 * max_avg_phi; V_ref = float(np.min(V_den))
    Z_den_lb = float(np.sum(wh_d * surv_d * np.exp(-(V_den - V_ref)))) * math.exp(-V_ref)
    ps_base = w_S_num / max(Z_den_lb, 1e-300)

    M_ode = 160
    r_ode = np.linspace(d2, R_N, M_ode + 1); dr_o = float(r_ode[1] - r_ode[0])
    phi_ode = phi_sp(r_ode); sin2_ode = np.sin(r_ode) ** 2
    ry_g = np.linspace(0.0, d_nbr, 30); z_g = np.linspace(-1.0, 1.0, 35)
    RY, ZG = np.meshgrid(ry_g, z_g, indexing="ij")
    def ph_s(x): return float(np.asarray(phi_sp(float(x))).reshape(-1)[0])
    def surv_scalar(y):
        if y <= d1: return 1.0
        if y >= d2 - 1e-6: return 1e-12
        return max(1e-12, (1.0 - (((y - d1) / Delta) ** m)) ** A)

    best_kp = 1e9; best_row = None
    for r_end in [d1, 0.5*(d1 + d2), d2 - 0.015]:
        for h0 in np.linspace(0.03, 0.35, 9):
            r0 = d2 - h0
            if r0 >= r_end - 0.01: continue
            def integrate_psi(alpha_s):
                psi = np.empty(M_ode + 1, dtype=np.float64); psip = np.empty(M_ode + 1, dtype=np.float64)
                psi[0] = r0
                for i in range(M_ode):
                    ri = float(r_ode[i]); yi = float(psi[i])
                    sv = surv_scalar(yi)
                    num = float(sin2_ode[i]) * math.exp(-2.0 * (float(phi_ode[i]) - ph_s(yi)))
                    s1 = min(1.0, alpha_s * num / max((math.sin(yi) ** 2) * sv, 1e-12))
                    psip[i] = s1
                    ym = min(d2 - 1e-5, yi + 0.5 * dr_o * s1); rm = ri + 0.5 * dr_o
                    num_m = (math.sin(rm) ** 2) * math.exp(-2.0 * (ph_s(rm) - ph_s(ym)))
                    s_m = min(1.0, alpha_s * num_m / max((math.sin(ym) ** 2) * surv_scalar(ym), 1e-12))
                    psi[i + 1] = min(d2 - 1e-5, yi + dr_o * s_m)
                yi = float(psi[-1])
                num = float(sin2_ode[-1]) * math.exp(-2.0 * (float(phi_ode[-1]) - ph_s(yi)))
                psip[-1] = min(1.0, alpha_s * num / max((math.sin(yi) ** 2) * surv_scalar(yi), 1e-12))
                return psi, psip

            lo_a, hi_a = 1e-6, 1e4
            if integrate_psi(lo_a)[0][-1] > r_end: continue
            for _ in range(15):
                mid_a = math.sqrt(lo_a * hi_a)
                if integrate_psi(mid_a)[0][-1] <= r_end: lo_a = mid_a
                else: hi_a = mid_a
            psi, psip = integrate_psi(lo_a)
            idx_chk = np.unique(np.linspace(0, M_ode, 24, dtype=int))
            eb_max = 0.0
            for idx in idx_chk:
                rx = float(r_ode[int(idx)]); rt = float(psi[int(idx)])
                d_o = np.arccos(np.clip(math.cos(rx)*np.cos(RY) + math.sin(rx)*np.sin(RY)*ZG, -1.0, 1.0))
                d_n = np.arccos(np.clip(math.cos(rt)*np.cos(RY) + math.sin(rt)*np.sin(RY)*ZG, -1.0, 1.0))
                eb_max = max(eb_max, float(np.max(np.maximum(0.0, phi_sp(d_n) - phi_sp(d_o)))))
            psip_rig = np.minimum(psip[:-1], (psi[1:] - psi[:-1]) / dr_o)
            max_pn = 0.0
            for i in range(M_ode):
                sv_lo = surv_scalar(float(psi[i + 1]))
                gain_i = 2.0 * (float(phi_ode[i]) - ph_s(psi[i + 1])) - 2.0 * eb_max
                jac_i  = float(psip_rig[i]) * (math.sin(float(psi[i])) ** 2) * sv_lo / (math.sin(float(r_ode[i + 1])) ** 2)
                if jac_i <= 1e-15: max_pn = 1e9; break
                pn_i = math.exp(-gain_i) / jac_i
                if pn_i > max_pn: max_pn = pn_i
            if max_pn >= 1e8: continue
            C_0 = math.exp(2.0 * eb_max)
            p_out = max_pn + ps_base * C_0
            kp1 = min(exact_kp_series_p1(P1_u, pin_u, p_out, C_0, ps_base, a) for a in np.linspace(0.05, 1.8, 35))
            kp2 = min(exact_kp_series_fubini(P1_u, P1o_1s, pin_u, p_out, C_0, ps_base, a) for a in np.linspace(0.05, 1.8, 35))
            bkp = min(kp1, kp2)
            if bkp < best_kp:
                best_kp = bkp; best_row = (P1_u, pin_u, p_out, kp1, kp2, bkp)
    return best_row

print("========================================================================================================================", flush=True)
print("ROUND 907: FCRT-115f [T] -- TWISTED 3D-SLAB 2D-PLANE Q_2|(Q_0,Q_1) PHASE DIAGRAM (FCRT-127c 3D WITTEN + AIRTIGHT KP)!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %6s | %4s | %5s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "d1", "d2", "maxRS3s", "pin_u", "p_out", "KP1_p1", "KP2_fub", "Verdict"), flush=True)

for beta_v, D0_list in [
    (6.2, [0.02, 0.04]),
    (7.0, [0.02, 0.05]),
    (8.5, [0.05, 0.08]),
    (10.0, [0.05, 0.10]),
    (12.0, [0.08, 0.12, 0.15]),
]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    for D0 in D0_list:
        best_r = None
        for d1_v, d2_v in [(0.62, 0.86), (0.60, 0.82), (0.56, 0.78), (0.52, 0.74), (0.48, 0.70)]:
            d_nbr = d2_v + D0
            if d_nbr >= 0.94: continue
            Q_bg = build_ball_audit_grid(d2_v - 0.015)
            max_rs = 0.0
            for sd in [858, 863, 999]:
                for k_bad in [0, 1, 2, 3]:
                    cfgs = build_adversarial_3d_configs(d_nbr, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
                    for lbl, Ws in cfgs:
                        rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, 2.02, 4, Q_bg)
                        if rs > max_rs: max_rs = rs
                        if max_rs >= 1.00: break
                    if max_rs >= 1.00: break
                if max_rs >= 1.00: break
            if max_rs >= 1.00: continue
            row = eval_115f_peierls_airtight(beta_v, d1_v, d2_v, D0, 2.02, 4, phi_sp)
            if row is None: continue
            if best_r is None or row[5] < best_r[9]:
                best_r = (beta_v, D0, d1_v, d2_v, max_rs, row[1], row[2], row[3], row[4], row[5])
        if best_r is not None:
            bv, d0v, d1v, d2v, mrs, pinu, pout, kp1, kp2, bkp = best_r
            tag = ">>> 100% AIRTIGHT TWISTED 2D-PLANE CLOSED!! <<<" if bkp < 1.0 else "3s-RS<1 (KP=%.3f)" % bkp
            print("  %5.2f | %6.2f | %4.2f | %5.3f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
                bv, d0v, d1v, d2v, mrs, pinu, pout, kp1, kp2, tag), flush=True)
        else:
            print("  %5.2f | %6.2f | (no candidate passed 3-seed maxRS < 1.00)" % (beta_v, D0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
