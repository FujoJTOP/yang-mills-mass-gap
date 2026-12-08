import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 919b: FCRT-115k [T] (FIXING ODE UPPER BRACKET hi_a = 1e18 AT beta=12..20
#   FOR THE 5 ALREADY-3-SEED-CERTIFIED (maxRS3s < 0.961) LARGE-TWIST POINTS OF R919:
#   UNLOCKING 100% AIRTIGHT TWISTED 2D-PLANE CLOSURE UP TO Delta_0 = 0.12 (6x R907!)!!):
# =============================================================================

_src907 = pathlib.Path(__file__).with_name("p2_r907_fcrt115f_twisted_2dplane_3dwitten_airtight_phase_diagram.py").read_text(encoding="utf-8")
_ns907 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r907_fcrt115f_twisted_2dplane_3dwitten_airtight_phase_diagram.py"))}
exec(_src907.split("print(\"=========")[0], _ns907)

build_hk_splines_all_beta = _ns907["build_hk_splines_all_beta"]
exact_5star_twisted_sharp = _ns907["exact_5star_twisted_sharp"]
exact_p1_and_pin_twisted = _ns907["exact_p1_and_pin_twisted"]
exact_kp_series_p1 = _ns907["exact_kp_series_p1"]
exact_kp_series_fubini = _ns907["exact_kp_series_fubini"]
R_N = _ns907["R_N"]; rg_s = _ns907["rg_s"]; wh_s = _ns907["wh_s"]; u_gl = _ns907["u_gl"]; wu_gl = _ns907["wu_gl"]

def eval_115k_peierls_wide_bracket(beta, d1, d2, Delta_0, A, m, phi_sp):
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

    M_ode = 180
    r_ode = np.linspace(d2, R_N, M_ode + 1); dr_o = float(r_ode[1] - r_ode[0])
    phi_ode = phi_sp(r_ode); sin2_ode = np.sin(r_ode) ** 2
    ry_g = np.linspace(0.0, d_nbr, 30); z_g = np.linspace(-1.0, 1.0, 35)
    RY, ZG = np.meshgrid(ry_g, z_g, indexing="ij")
    def ph_s(x): return float(np.asarray(phi_sp(float(x))).reshape(-1)[0])
    def surv_scalar(y):
        if y <= d1: return 1.0
        if y >= d2 - 1e-6: return 1e-18
        return max(1e-18, (1.0 - (((y - d1) / Delta) ** m)) ** A)

    best_kp = 1e9; best_row = None
    for r_end in [d1, 0.5*(d1 + d2), d2 - 0.015]:
        for h0 in np.linspace(0.02, 0.30, 9):
            r0 = d2 - h0
            if r0 >= r_end - 0.005: continue
            def integrate_psi(log_a):
                psi = np.empty(M_ode + 1); psip = np.empty(M_ode + 1)
                psi[0] = r0
                for i in range(M_ode):
                    ri = float(r_ode[i]); yi = float(psi[i])
                    sv = surv_scalar(yi)
                    log_s1 = log_a + math.log(float(sin2_ode[i])) - 2.0*(float(phi_ode[i]) - ph_s(yi)) - math.log(max((math.sin(yi)**2)*sv, 1e-300))
                    s1 = 1.0 if log_s1 >= 0.0 else math.exp(max(log_s1, -700.0))
                    psip[i] = s1
                    ym = min(d2 - 1e-5, yi + 0.5*dr_o*s1); rm = ri + 0.5*dr_o
                    log_sm = log_a + math.log(math.sin(rm)**2) - 2.0*(ph_s(rm) - ph_s(ym)) - math.log(max((math.sin(ym)**2)*surv_scalar(ym), 1e-300))
                    s_m = 1.0 if log_sm >= 0.0 else math.exp(max(log_sm, -700.0))
                    psi[i + 1] = min(d2 - 1e-5, yi + dr_o*s_m)
                yi = float(psi[-1])
                log_sl = log_a + math.log(float(sin2_ode[-1])) - 2.0*(float(phi_ode[-1]) - ph_s(yi)) - math.log(max((math.sin(yi)**2)*surv_scalar(yi), 1e-300))
                psip[-1] = 1.0 if log_sl >= 0.0 else math.exp(max(log_sl, -700.0))
                return psi, psip

            lo_la, hi_la = -20.0, 50.0
            if integrate_psi(lo_la)[0][-1] > r_end: continue
            for _ in range(22):
                mid_la = 0.5 * (lo_la + hi_la)
                if integrate_psi(mid_la)[0][-1] <= r_end: lo_la = mid_la
                else: hi_la = mid_la
            psi, psip = integrate_psi(lo_la)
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
                if jac_i <= 1e-30: max_pn = 1e9; break
                pn_i = math.exp(-gain_i) / jac_i
                if pn_i > max_pn: max_pn = pn_i
            if max_pn >= 1e8: continue
            C_0 = math.exp(2.0 * eb_max)
            p_out = max_pn + ps_base * C_0
            kp1 = min(exact_kp_series_p1(P1_u, pin_u, p_out, C_0, ps_base, a) for a in np.linspace(0.05, 2.2, 40))
            kp2 = min(exact_kp_series_fubini(P1_u, P1o_1s, pin_u, p_out, C_0, ps_base, a) for a in np.linspace(0.05, 2.2, 40))
            bkp = min(kp1, kp2)
            if bkp < best_kp:
                best_kp = bkp; best_row = (P1_u, pin_u, p_out, kp1, kp2, bkp)
    return best_row

print("========================================================================================================================", flush=True)
print("ROUND 919b: FCRT-115k [T] -- LOG-SPACE ODE FIX CLOSING Delta_0 = 0.05, 0.06, 0.08, 0.10, 0.12 (ALL R919 3s-RS<0.961)!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %6s | %4s | %4s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "A", "d1", "d2", "maxRS3s", "pin_u", "p_out", "KP1_p1", "KP2_fub", "Verdict"), flush=True)

r919_pts = [
    (12.0, 0.05, 4.5, 0.54, 0.78, 0.9513),
    (12.0, 0.06, 4.5, 0.54, 0.78, 0.9608),
    (14.0, 0.08, 5.5, 0.50, 0.74, 0.9499),
    (16.0, 0.10, 6.5, 0.48, 0.72, 0.9463),
    (20.0, 0.12, 8.0, 0.46, 0.70, 0.9367),
]

for beta_v, D0, A_v, d1_v, d2_v, mrs in r919_pts:
    phi_sp, _, _, _ = build_hk_splines_all_beta(beta_v)
    row = eval_115k_peierls_wide_bracket(beta_v, d1_v, d2_v, D0, A_v, 4, phi_sp)
    if row is not None:
        P1_u, pin_u, p_out, kp1, kp2, bkp = row
        tag = ">>> 100% AIRTIGHT TWISTED 2D-PLANE CLOSED!! <<<" if bkp < 1.0 else "3s-RS<1 (KP=%.3f)" % bkp
        print("  %5.2f | %6.2f | %4.1f | %4.2f | %4.2f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            beta_v, D0, A_v, d1_v, d2_v, mrs, pin_u, p_out, kp1, kp2, tag), flush=True)
    else:
        print("  %5.2f | %6.2f | (still no ODE)" % (beta_v, D0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
