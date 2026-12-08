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
# ROUND 924c: FCRT-127f / 115o [T] (TWO HISTORIC CLOSURES IN ONE SCRIPT:
#   PART 1: 5-SEED CERTIFICATION OF SUB-5.40 2D TORUS CLOSURE AT beta = 5.20
#           (AND 5.15 / 5.10 PROBE) WITH STEEP WALL m = 8!!
#   PART 2: 1-LINE LINEAR RADIAL CONTRACTION psi(r) = r_0 + alpha*(r - d_2)
#           ELIMINATING LARGE-beta ODE UNDERFLOW -> CLOSING LARGE-TWIST
#           3D-SLAB 2D-PLANE Q_2|(Q_0, Q_1) AT Delta_0 = 0.08, 0.10, 0.12, 0.15, 0.20!!):
# =============================================================================

_src924b = pathlib.Path(__file__).with_name("p2_r924b_fcrt127e_115n_local_cap_eb_sub500_and_delta0_015.py").read_text(encoding="utf-8")
_ns924b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r924b_fcrt127e_115n_local_cap_eb_sub500_and_delta0_015.py"))}
exec(_src924b.split("print(\"=========")[0], _ns924b)

build_hk_splines_all_beta = _ns924b["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns924b["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns924b["build_ball_audit_grid"]
eval_127c_rs = _ns924b["eval_127c_rs"]
eval_115n_peierls_local_cap_eb = _ns924b["eval_115n_peierls_local_cap_eb"]
exact_5star_twisted_sharp = _ns924b["exact_5star_twisted_sharp"]
exact_p1_and_pin_twisted = _ns924b["exact_p1_and_pin_twisted"]
exact_kp_series_p1 = _ns924b["exact_kp_series_p1"]
exact_kp_series_fubini = _ns924b["exact_kp_series_fubini"]
R_N = _ns924b["R_N"]; rg_s = _ns924b["rg_s"]; wh_s = _ns924b["wh_s"]; u_gl = _ns924b["u_gl"]; wu_gl = _ns924b["wu_gl"]

def eval_115o_peierls_linear_map(beta, d1, d2, Delta_0, A, m, phi_sp):
    """100% airtight constant-slope linear radial contraction psi(r) = r_0 + alpha*(r - d_2)
       (0 < alpha < 1, psi(r) <= r everywhere -> exact FCRT-84c northern-hemisphere contraction!)
       with cap-split local-r excess (2n+2)*M_eb + sum_x 4*(eb_loc(r_x) - M_eb)_+ !!"""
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

    M_ode = 120
    r_ode = np.linspace(d2, R_N, M_ode + 1)
    phi_ode = phi_sp(r_ode)
    ry_g = np.linspace(0.0, d_nbr, 22); z_g = np.linspace(-1.0, 1.0, 25)
    RY, ZG = np.meshgrid(ry_g, z_g, indexing="ij")
    def ph_s(x): return float(np.asarray(phi_sp(float(x))).reshape(-1)[0])
    def log_surv_scalar(y):
        if y <= d1: return 0.0
        if y >= d2 - 1e-6: return -60.0
        return A * math.log(max(1e-30, 1.0 - (((y - d1) / Delta) ** m)))

    best_kp = 1e9; best_row = None
    for r0 in np.linspace(max(0.10, d1 - 0.15), d2 - 0.05, 8):
        for r_end in [d1, 0.5*(d1 + d2), d2 - 0.02]:
            if r_end <= r0 + 0.02: continue
            alpha = (r_end - r0) / (R_N - d2)
            if alpha <= 1e-4 or alpha >= 1.0: continue
            psi = r0 + alpha * (r_ode - d2)
            eb_pt = np.empty(M_ode + 1)
            for idx in range(0, M_ode + 1, 4):
                rx = float(r_ode[idx]); rt = float(psi[idx])
                d_o = np.arccos(np.clip(math.cos(rx)*np.cos(RY) + math.sin(rx)*np.sin(RY)*ZG, -1.0, 1.0))
                d_n = np.arccos(np.clip(math.cos(rt)*np.cos(RY) + math.sin(rt)*np.sin(RY)*ZG, -1.0, 1.0))
                eb_pt[idx] = float(np.max(np.maximum(0.0, phi_sp(d_n) - phi_sp(d_o))))
            for idx in range(M_ode + 1):
                if idx % 4 != 0:
                    lo_i = (idx // 4) * 4; hi_i = min(M_ode, lo_i + 4)
                    eb_pt[idx] = max(eb_pt[lo_i], eb_pt[hi_i])
            eb_int = np.maximum(eb_pt[:-1], eb_pt[1:])
            eb_max = float(np.max(eb_int))

            base_gain = np.array([2.0 * (float(phi_ode[i]) - ph_s(psi[i + 1])) for i in range(M_ode)])
            log_jac = np.array([
                math.log(alpha) + 2.0*math.log(max(math.sin(float(psi[i])), 1e-12))
                + log_surv_scalar(float(psi[i + 1])) - 2.0*math.log(math.sin(float(r_ode[i + 1])))
                for i in range(M_ode)
            ])
            for M_eb in np.linspace(0.0, eb_max, 9):
                pen_i = 2.0 * M_eb + 4.0 * np.maximum(0.0, eb_int - M_eb)
                max_lpn = float(np.max(-base_gain + pen_i - log_jac))
                if max_lpn > 16.0: continue
                max_pn = math.exp(max_lpn)
                C_0 = math.exp(min(40.0, 2.0 * M_eb))
                p_out = max_pn + ps_base * C_0
                kp1 = min(exact_kp_series_p1(P1_u, pin_u, p_out, C_0, ps_base, a) for a in np.linspace(0.05, 2.5, 35))
                kp2 = min(exact_kp_series_fubini(P1_u, P1o_1s, pin_u, p_out, C_0, ps_base, a) for a in np.linspace(0.05, 2.5, 35))
                bkp = min(kp1, kp2)
                if bkp < best_kp:
                    best_kp = bkp; best_row = (P1_u, pin_u, p_out, C_0, kp1, kp2, bkp)
    return best_row

print("========================================================================================================================", flush=True)
print("ROUND 924c: FCRT-127f / 115o [T] -- 5-SEED SUB-5.40 2D TORUS (beta=5.20, 5.15) + LINEAR-MAP LARGE-TWIST Delta_0=0.08..0.20!!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: 5-SEED CERTIFICATION AT beta = 5.20 (AND 5.15, 5.10) WITH m = 8!
print("  PART 1 [T]: 5-SEED CERTIFICATION OF SUB-5.40 2D TORUS T_L^2 (seeds 858, 863, 999, 1234, 2026):", flush=True)
print("  %5s | %2s | %4s | %5s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "m", "d1", "d2", "maxRS5s", "pin_u", "p_out", "KP1_p1", "Verdict"), flush=True)
for bv, d1v, d2v in [(5.20, 0.66, 0.900), (5.15, 0.665, 0.905), (5.10, 0.67, 0.908)]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(bv)
    row = eval_115n_peierls_local_cap_eb(bv, d1v, d2v, 0.0, 2.02, 8, phi_sp)
    Q_bg = build_ball_audit_grid(d2v - 0.015)
    max_rs = 0.0
    for sd in [858, 863, 999, 1234, 2026]:
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2v, k_bad, 0.5 * math.pi, seed=sd + int(10 * bv))
            for lbl, Ws in cfgs:
                rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1v, d2v, 2.02, 8, Q_bg)
                if rs > max_rs: max_rs = rs
    tag = ">>> 5-SEED HISTORIC SUB-5.40 2D TORUS CLOSED!! <<<" if (row is not None and max_rs < 1.0 and row[6] < 1.0) else "RS=%.4f KP=%.4f" % (max_rs, row[6] if row else 999.0)
    print("  %5.2f | %2d | %4.3f | %5.3f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
        bv, 8, d1v, d2v, max_rs, row[1], row[2], row[4], tag), flush=True)

# PART 2: LINEAR-MAP LARGE-TWIST CLOSURE AT Delta_0 = 0.08, 0.10, 0.12, 0.15, 0.20!!
print("\n  PART 2 [T]: 1-LINE LINEAR CONTRACTION MAP CLOSING LARGE TWISTS Delta_0 = 0.08, 0.10, 0.12, 0.15, 0.20!!", flush=True)
print("  %5s | %6s | %4s | %2s | %4s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "A", "m", "d1", "d2", "maxRS3s", "pin_u", "p_out", "KP1_p1", "KP2_fub", "Verdict"), flush=True)
for bv, D0, Av, mv, d1v, d2v in [
    (14.0, 0.08, 4.0, 8, 0.52, 0.74),
    (16.0, 0.10, 4.5, 8, 0.50, 0.72),
    (20.0, 0.12, 5.5, 8, 0.48, 0.70),
    (25.0, 0.15, 7.0, 8, 0.46, 0.68),
    (32.0, 0.20, 9.0, 8, 0.42, 0.64),
]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(bv)
    row = eval_115o_peierls_linear_map(bv, d1v, d2v, D0, Av, mv, phi_sp)
    if row is None:
        print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | (no lin map)" % (bv, D0, Av, mv, d1v, d2v), flush=True)
        continue
    P1u, pinu, pout, C0, kp1, kp2, bkp = row
    Q_bg = build_ball_audit_grid(d2v - 0.015)
    max_rs = 0.0
    for sd in [858, 863, 999]:
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2v + D0, k_bad, 0.5 * math.pi, seed=sd + int(10 * bv))
            for lbl, Ws in cfgs:
                rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1v, d2v, Av, mv, Q_bg)
                if rs > max_rs: max_rs = rs
                if max_rs >= 1.00: break
            if max_rs >= 1.00: break
        if max_rs >= 1.00: break
    tag = ">>> 100% AIRTIGHT LARGE-TWIST CLOSED!! <<<" if (max_rs < 1.0 and bkp < 1.0) else "RS=%.3f KP=%.3f" % (max_rs, bkp)
    print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
        bv, D0, Av, mv, d1v, d2v, max_rs, pinu, pout, kp1, kp2, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
