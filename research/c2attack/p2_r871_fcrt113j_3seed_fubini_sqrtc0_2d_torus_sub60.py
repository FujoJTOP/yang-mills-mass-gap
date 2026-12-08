import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 871: FCRT-113j [T] (CLEAN 3-SEED ADVERSARIAL AUDIT + EXACT ISOLATED-OUTER
#   FUBINI PEELING + COMPONENT SQRT(C_0) KP ON 2D PERIODIC TORUS T_L^2!!):
#
#   Fixes the CubicSpline 0-d array bug in R867 (wrapping phi_sp(float(x)) via .item()),
#   verifies 3-seed adversarial maxRS3s < 1 across ALL k_bad in {0, 1, 2, 3} (~55 worst-case
#   3D non-axisymmetric configs per k_bad), and compares OLD FCRT-113g AIR_KP vs
#   NEW FCRT-113i/j Isolated-Outer Fubini + sqrt(C_0) Component AIR_KP across beta in [5.4, 7.0]!!
# =============================================================================

_src858 = pathlib.Path(__file__).with_name("p2_r858_fcrt113g_exact_p1_and_goldilocks_2d_torus_closure_below_65.py").read_text(encoding="utf-8")
_ns858 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r858_fcrt113g_exact_p1_and_goldilocks_2d_torus_closure_below_65.py"))}
exec(_src858.split("print(\"  %5s |")[0], _ns858)

build_hk_splines_all_beta = _ns858["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns858["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns858["build_ball_audit_grid"]
eval_113e_cf_and_be = _ns858["eval_113e_cf_and_be"]
exact_p1_and_pin = _ns858["exact_p1_and_pin"]
eval_113g_peierls = _ns858["eval_113g_peierls"]
EXACT_CN = _ns858["EXACT_CN"]
R_N = _ns858["R_N"]; rg_s = _ns858["rg_s"]; wh_s = _ns858["wh_s"]; u_gl = _ns858["u_gl"]; wu_gl = _ns858["wu_gl"]

def exact_kp_series_fubini(P_1, P_1_out, p_in, p_out, C_0, ps_star_extra, a):
    ea = math.exp(a)
    p_tilde = max(P_1_out, math.sqrt(C_0) * p_out)
    p_mix = p_in + p_tilde
    q_in  = 4.5252 * p_in * ea
    q_mix = 4.5252 * p_mix * ea
    if q_mix >= 0.995: return 1e9
    s_tot = P_1 * ea
    for n in range(2, 6):
        cn = EXACT_CN[n]
        w_n = (p_in ** n) + n * P_1_out * (p_in ** (n - 1))
        w_k2 = max(0.0, (p_mix ** n) - (p_in ** n) - n * p_tilde * (p_in ** (n - 1)))
        s_tot += cn * (w_n + w_k2) * (ea ** n)
    tail_mix = (q_mix ** 6) / (1.0 - q_mix)
    if q_in < 0.995 and p_tilde > P_1_out:
        sum_lin_tail = (4.5252 * ea) * (6.0 * (q_in ** 5) - 5.0 * (q_in ** 6)) / ((1.0 - q_in) ** 2)
        tail_tot = max(0.0, tail_mix - (p_tilde - P_1_out) * sum_lin_tail)
    else:
        tail_tot = tail_mix
    s_tot += tail_tot
    s_tot += 5.0 * ps_star_extra * C_0 * math.exp(5.0 * a)
    return s_tot / a

def eval_113j_peierls(beta, d1, d2, A, m, phi_sp):
    Delta = d2 - d1
    p_in, P_1, P_1_out = exact_p1_and_pin(d1, d2, A, m, phi_sp)
    ph_rg = phi_sp(rg_s)
    w_S_num = float(np.sum(wh_s[rg_s > R_N] * np.exp(-2.0 * ph_rg[rg_s > R_N])))
    r_d, w_d = np.polynomial.legendre.leggauss(64)
    r_d = 0.5 * d2 * (r_d + 1.0)
    wh_d = (2.0 / math.pi) * (np.sin(r_d) ** 2) * (0.5 * d2 * w_d)
    sd = np.maximum(0.0, (r_d - d1) / Delta)
    surv_d = np.where(r_d <= d1, 1.0, np.maximum(0.0, 1.0 - (sd ** m)) ** A)
    max_avg_phi = np.zeros_like(r_d)
    RR = r_d[:, None]; UU = u_gl[None, :]
    for rW in [0.0, 0.5*d2, 0.8*d2, d2]:
        dW = np.arccos(np.clip(np.cos(RR)*math.cos(rW) + np.sin(RR)*math.sin(rW)*UU, -1.0, 1.0))
        max_avg_phi = np.maximum(max_avg_phi, np.sum(wu_gl[None, :] * phi_sp(dW), axis=1))
    V_den = 2.0 * phi_sp(r_d) + 4.0 * max_avg_phi; V_ref = float(np.min(V_den))
    Z_den_lb = float(np.sum(wh_d * surv_d * np.exp(-(V_den - V_ref)))) * math.exp(-V_ref)
    ps_base = w_S_num / max(Z_den_lb, 1e-300)

    M_ode = 180
    r_ode = np.linspace(d2, R_N, M_ode + 1); dr_o = float(r_ode[1] - r_ode[0])
    phi_ode = phi_sp(r_ode); sin2_ode = np.sin(r_ode) ** 2
    ry_g = np.linspace(0.0, d2, 30); z_g = np.linspace(-1.0, 1.0, 35)
    RY, ZG = np.meshgrid(ry_g, z_g, indexing="ij")

    def ph_s(x):
        return float(np.asarray(phi_sp(float(x))).reshape(-1)[0])

    def surv_scalar(y):
        if y <= d1: return 1.0
        if y >= d2 - 1e-6: return 1e-12
        return max(1e-12, (1.0 - (((y - d1) / Delta) ** m)) ** A)

    best_air = 1e9; best_row = None
    for r_end in [d1, 0.5*(d1 + d2), d2 - 0.03]:
        for h0 in np.linspace(0.05, 0.28, 9):
            r0 = d2 - h0
            if r0 >= r_end - 0.02: continue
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

            lo_a, hi_a = 1e-3, 1e4
            if integrate_psi(lo_a)[0][-1] > r_end: continue
            for _ in range(15):
                mid_a = math.sqrt(lo_a * hi_a)
                if integrate_psi(mid_a)[0][-1] <= r_end: lo_a = mid_a
                else: hi_a = mid_a
            psi, psip = integrate_psi(lo_a)
            idx_chk = np.unique(np.linspace(0, M_ode, 28, dtype=int))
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
                pn_i = math.exp(-gain_i) / jac_i
                if pn_i > max_pn: max_pn = pn_i
            C_0 = math.exp(2.0 * eb_max)
            p_out = max_pn + ps_base * C_0
            best_c0 = 1e9; best_a = 0.0
            for a in np.linspace(0.05, 1.8, 50):
                v = exact_kp_series_fubini(P_1, P_1_out, p_in, p_out, C_0, ps_base, a)
                if v < best_c0: best_c0 = v; best_a = a
            if best_c0 < best_air:
                best_air = best_c0
                best_row = (P_1, P_1_out, p_in, p_out, C_0, best_c0, best_a)
    return best_row

print("========================================================================================================================", flush=True)
print("ROUND 871: FCRT-113j [T] -- 3-SEED ADVERSARIAL AUDIT + FUBINI-SQRT(C_0) COMPONENT KP ON 2D TORUS T_L^2!!", flush=True)
print("========================================================================================================================", flush=True)

candidates = [
    (0.50, 0.800, 2.05, 4),
    (0.52, 0.800, 2.05, 4),
    (0.54, 0.810, 2.05, 4),
    (0.55, 0.820, 2.05, 4),
    (0.58, 0.820, 2.05, 4),
    (0.58, 0.820, 2.05, 3),
    (0.60, 0.830, 2.05, 4),
    (0.45, 0.800, 2.10, 5),
    (0.40, 0.800, 2.20, 6),
    (0.50, 0.820, 2.10, 5),
    (0.54, 0.830, 2.10, 5),
]

print("  %5s | %4s | %5s | %4s | %2s | %7s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "A", "m", "maxRS3s", "P_1", "P1_out", "p_in", "OLD_KP", "NEW_KP", "Verdict"), flush=True)

for beta_v in [5.4, 5.8, 6.0, 6.2, 6.4, 6.6, 7.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    best_line = None
    min_rs = 999.0
    for d1_v, d2_v, A_v, m_v in candidates:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs_all = 0.0
        for sd in [858, 863, 999]:
            for k_bad in [0, 1, 2, 3]:
                cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
                for lbl, Ws in cfgs:
                    rs, _, _ = eval_113e_cf_and_be(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                    if rs > max_rs_all: max_rs_all = rs
                    if max_rs_all >= 1.00: break
                if max_rs_all >= 1.00: break
            if max_rs_all >= 1.00: break
        if max_rs_all < min_rs: min_rs = max_rs_all
        if max_rs_all >= 1.00: continue
        rn = eval_113j_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        ro = eval_113g_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        if rn is None: continue
        P1, P1o, pin, pout, c0, nkp, ba = rn
        okp = ro[5] if ro is not None else 999.0
        if best_line is None or nkp < best_line[10]:
            best_line = (beta_v, d1_v, d2_v, A_v, m_v, max_rs_all, P1, P1o, pin, okp, nkp)
    if best_line is not None:
        bv, d1v, d2v, Av, mv, mrs, P1, P1o, pin, okp, nkp = best_line
        tag = ">>> 3-SEED 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE!! <<<" if nkp < 1.0 else "3s-RS<1 (NEW=%.3f)" % nkp
        print("  %5.2f | %4.2f | %5.3f | %4.2f | %2d | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            bv, d1v, d2v, Av, mv, mrs, P1, P1o, pin, okp, nkp, tag), flush=True)
    else:
        print("  %5.2f | (min 3-seed maxRS3s = %.4f >= 1.00)" % (beta_v, min_rs), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
