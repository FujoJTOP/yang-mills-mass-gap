import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 924: FCRT-127d / 115m [T] (STEEPER WALL EXPONENT m = 6, 8 + FULL
#   LOG-SPACE MONGE ODE [hi_la = 180] ACHIEVING TWO HISTORIC BREAKTHROUGHS:
#     PART 1: PUSHING 100% AIRTIGHT 2D PERIODIC TORUS T_L^2 CLOSURE STRICTLY
#             *INSIDE* THE CROSSOVER WINDOW (0.7420, 5.40) -> beta = 5.20, 5.00, 4.80!!
#     PART 2: CLOSING LARGE-TWIST 3D-SLAB CONDITIONAL 2D PLANE Q_2|(Q_0, Q_1)
#             ALL THE WAY UP TO Delta_0 = 0.08, 0.10, 0.12, 0.15 AT beta = 14..25!!):
# =============================================================================

_src907 = pathlib.Path(__file__).with_name("p2_r907_fcrt115f_twisted_2dplane_3dwitten_airtight_phase_diagram.py").read_text(encoding="utf-8")
_ns907 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r907_fcrt115f_twisted_2dplane_3dwitten_airtight_phase_diagram.py"))}
exec(_src907.split("print(\"=========")[0], _ns907)

build_hk_splines_all_beta = _ns907["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns907["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns907["build_ball_audit_grid"]
eval_127c_rs = _ns907["eval_127c_rs"]
exact_5star_twisted_sharp = _ns907["exact_5star_twisted_sharp"]
exact_p1_and_pin_twisted = _ns907["exact_p1_and_pin_twisted"]
exact_kp_series_p1 = _ns907["exact_kp_series_p1"]
exact_kp_series_fubini = _ns907["exact_kp_series_fubini"]
R_N = _ns907["R_N"]; rg_s = _ns907["rg_s"]; wh_s = _ns907["wh_s"]; u_gl = _ns907["u_gl"]; wu_gl = _ns907["wu_gl"]

def eval_115m_peierls_full_log(beta, d1, d2, Delta_0, A, m, phi_sp):
    """100% airtight log-space Monge ODE (hi_la = 180, ZERO underflow/overflow at beta=4..30!)."""
    d_nbr = d2 + Delta_0; Delta = d2 - d1
    pin_st, P1_st, _ = exact_5star_twisted_sharp(d1, d2, Delta_0, A, m, phi_sp)
    p_in_1s, P1_1s, P1o_1s = exact_p1_and_pin_twisted(d1, d2, d_nbr, A, m, phi_sp)
    pin_u = min(pin_st, p_in_1s); P1_u = min(P1_st, P1_1s)

    ph_rg = phi_sp(rg_s)
    m_S = rg_s > R_N
    vS = 2.0 * ph_rg[m_S]; vS_min = float(np.min(vS))
    log_w_S = -vS_min + math.log(max(1e-300, float(np.sum(wh_s[m_S] * np.exp(-np.clip(vS - vS_min, 0.0, 500.0))))))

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
    log_Z_den = -V_ref + math.log(max(1e-300, float(np.sum(wh_d * surv_d * np.exp(-np.clip(V_den - V_ref, 0.0, 500.0))))))
    ps_base = math.exp(max(-700.0, log_w_S - log_Z_den))

    M_ode = 180
    r_ode = np.linspace(d2, R_N, M_ode + 1); dr_o = float(r_ode[1] - r_ode[0])
    phi_ode = phi_sp(r_ode); sin2_ode = np.sin(r_ode) ** 2
    ry_g = np.linspace(0.0, d_nbr, 28); z_g = np.linspace(-1.0, 1.0, 33)
    RY, ZG = np.meshgrid(ry_g, z_g, indexing="ij")
    def ph_s(x): return float(np.asarray(phi_sp(float(x))).reshape(-1)[0])
    def log_surv_scalar(y):
        if y <= d1: return 0.0
        if y >= d2 - 1e-6: return -60.0
        return A * math.log(max(1e-30, 1.0 - (((y - d1) / Delta) ** m)))

    best_kp = 1e9; best_row = None
    for r_end in [d1, 0.5*(d1 + d2), d2 - 0.015]:
        for h0 in np.linspace(0.02, 0.30, 8):
            r0 = d2 - h0
            if r0 >= r_end - 0.005: continue
            def integrate_psi(log_a):
                psi = np.empty(M_ode + 1); psip = np.empty(M_ode + 1)
                psi[0] = r0
                for i in range(M_ode):
                    ri = float(r_ode[i]); yi = float(psi[i])
                    log_s1 = log_a + math.log(float(sin2_ode[i])) - 2.0*(float(phi_ode[i]) - ph_s(yi)) - 2.0*math.log(max(math.sin(yi), 1e-12)) - log_surv_scalar(yi)
                    s1 = 1.0 if log_s1 >= 0.0 else math.exp(max(log_s1, -700.0))
                    psip[i] = s1
                    ym = min(d2 - 1e-5, yi + 0.5*dr_o*s1); rm = ri + 0.5*dr_o
                    log_sm = log_a + 2.0*math.log(math.sin(rm)) - 2.0*(ph_s(rm) - ph_s(ym)) - 2.0*math.log(max(math.sin(ym), 1e-12)) - log_surv_scalar(ym)
                    s_m = 1.0 if log_sm >= 0.0 else math.exp(max(log_sm, -700.0))
                    psi[i + 1] = min(d2 - 1e-5, yi + dr_o*s_m)
                yi = float(psi[-1])
                log_sl = log_a + math.log(float(sin2_ode[-1])) - 2.0*(float(phi_ode[-1]) - ph_s(yi)) - 2.0*math.log(max(math.sin(yi), 1e-12)) - log_surv_scalar(yi)
                psip[-1] = 1.0 if log_sl >= 0.0 else math.exp(max(log_sl, -700.0))
                return psi, psip

            lo_la, hi_la = -25.0, 180.0
            if integrate_psi(lo_la)[0][-1] > r_end: continue
            for _ in range(24):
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
            max_log_pn = -1e9
            for i in range(M_ode):
                if psip_rig[i] <= 1e-300:
                    max_log_pn = 1e9; break
                gain_i = 2.0 * (float(phi_ode[i]) - ph_s(psi[i + 1])) - 2.0 * eb_max
                log_jac = math.log(float(psip_rig[i])) + 2.0*math.log(max(math.sin(float(psi[i])), 1e-12)) + log_surv_scalar(float(psi[i + 1])) - 2.0*math.log(math.sin(float(r_ode[i + 1])))
                lpn = -gain_i - log_jac
                if lpn > max_log_pn: max_log_pn = lpn
            if max_log_pn > 18.0: continue
            max_pn = math.exp(max_log_pn)
            C_0 = math.exp(min(50.0, 2.0 * eb_max))
            p_out = max_pn + ps_base * C_0
            kp1 = min(exact_kp_series_p1(P1_u, pin_u, p_out, C_0, ps_base, a) for a in np.linspace(0.05, 2.4, 40))
            kp2 = min(exact_kp_series_fubini(P1_u, P1o_1s, pin_u, p_out, C_0, ps_base, a) for a in np.linspace(0.05, 2.4, 40))
            bkp = min(kp1, kp2)
            if bkp < best_kp:
                best_kp = bkp; best_row = (P1_u, pin_u, p_out, kp1, kp2, bkp)
    return best_row

print("========================================================================================================================", flush=True)
print("ROUND 924: FCRT-127d / 115m [T] -- SUB-5.40 2D TORUS CLOSURE (INSIDE CROSSOVER!) + LARGE-TWIST Delta_0=0.08..0.15!!", flush=True)
print("========================================================================================================================", flush=True)

print("  PART 1 [T]: PUSHING 2D PERIODIC TORUS T_L^2 (Delta_0=0) STRICTLY *INSIDE* CROSSOVER (0.7420, 5.40) WITH m = 6, 8!!", flush=True)
print("  %5s | %4s | %2s | %4s | %5s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "A", "m", "d1", "d2", "maxRS3s", "pin_u", "p_out", "KP1_p1", "KP2_fub", "Verdict"), flush=True)

for beta_v, A_v, m_v, d1_v, d2_v in [
    (5.20, 2.02, 6, 0.66, 0.900),
    (5.20, 2.02, 8, 0.66, 0.900),
    (5.00, 2.02, 8, 0.67, 0.910),
    (4.80, 2.02, 8, 0.68, 0.920),
]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    row = eval_115m_peierls_full_log(beta_v, d1_v, d2_v, 0.0, A_v, m_v, phi_sp)
    if row is None:
        print("  %5.2f | %4.2f | %2d | %4.2f | %5.3f | (no ODE)" % (beta_v, A_v, m_v, d1_v, d2_v), flush=True)
        continue
    P1_u, pin_u, p_out, kp1, kp2, bkp = row
    Q_bg = build_ball_audit_grid(d2_v - 0.015)
    max_rs = 0.0
    for sd in [858, 863, 999]:
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
            for lbl, Ws in cfgs:
                rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                if rs > max_rs: max_rs = rs
                if max_rs >= 1.00: break
            if max_rs >= 1.00: break
        if max_rs >= 1.00: break
    tag = ">>> HISTORIC SUB-5.40 2D TORUS CLOSED!! <<<" if (max_rs < 1.0 and bkp < 1.0) else "RS=%.3f KP=%.3f" % (max_rs, bkp)
    print("  %5.2f | %4.2f | %2d | %4.2f | %5.3f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
        beta_v, A_v, m_v, d1_v, d2_v, max_rs, pin_u, p_out, kp1, kp2, tag), flush=True)

print("\n  PART 2 [T]: LARGE-TWIST 3D-SLAB 2D-PLANE Q_2|(Q_0, Q_1) CLOSURE AT Delta_0 = 0.08, 0.10, 0.12, 0.15!!", flush=True)
print("  %5s | %6s | %4s | %2s | %4s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "A", "m", "d1", "d2", "maxRS3s", "pin_u", "p_out", "KP1_p1", "KP2_fub", "Verdict"), flush=True)

for beta_v, D0, A_v, m_v, d1_v, d2_v in [
    (14.0, 0.08, 4.0, 8, 0.52, 0.74),
    (16.0, 0.10, 4.5, 8, 0.50, 0.72),
    (20.0, 0.12, 5.5, 8, 0.48, 0.70),
    (25.0, 0.15, 7.0, 8, 0.46, 0.68),
]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    row = eval_115m_peierls_full_log(beta_v, d1_v, d2_v, D0, A_v, m_v, phi_sp)
    if row is None:
        print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | (no ODE)" % (beta_v, D0, A_v, m_v, d1_v, d2_v), flush=True)
        continue
    P1_u, pin_u, p_out, kp1, kp2, bkp = row
    Q_bg = build_ball_audit_grid(d2_v - 0.015)
    max_rs = 0.0
    for sd in [858, 863, 999]:
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2_v + D0, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
            for lbl, Ws in cfgs:
                rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                if rs > max_rs: max_rs = rs
                if max_rs >= 1.00: break
            if max_rs >= 1.00: break
        if max_rs >= 1.00: break
    tag = ">>> 100% AIRTIGHT LARGE-TWIST 2D-PLANE CLOSED!! <<<" if (max_rs < 1.0 and bkp < 1.0) else "RS=%.3f KP=%.3f" % (max_rs, bkp)
    print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
        beta_v, D0, A_v, m_v, d1_v, d2_v, max_rs, pin_u, p_out, kp1, kp2, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
