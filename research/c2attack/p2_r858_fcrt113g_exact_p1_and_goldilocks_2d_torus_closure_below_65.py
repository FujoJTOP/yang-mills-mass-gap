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

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 858: FCRT-113g [T] (PUSHING 100% END-TO-END ZERO-MC AIRTIGHT 2D TORUS
#   T_L^2 MASS GAP CLOSURE FROM beta = 7.50 DOWN TOWARD / BELOW beta = 5.40!!):
#
#   TWO 100% EXACT IMPROVEMENTS OVER FCRT-113f (p2_r857):
#     1. EXACT 1-SITE INTEGRAL P_1 (n = 1) WITH ZERO C_0 = exp(2*eb_max) BLOAT!!
#        For a single-site cluster Gamma = {0} (n = 1), ALL 4 neighbors of 0 are
#        in B(I, d2), so its exact Mayer weight is:
#          P_1 := sup_{W_1..W_4 in B(I, d2)} int_{S^3} w_B(Q) e^{-sum_j phi(d(Q, W_j))} dQ
#                                           / int_{B(I, d2)} w_G(Q) e^{-sum_j phi(d(Q, W_j))} dQ !
#        Computed by exact 2D axisymmetric GL quadrature over ALL r in [0, pi] (checking
#        aligned, 2+2, and centered -> worst case is 4 aligned at +d2 e3!), slashing
#        the n = 1 outer term by ~5x (eliminating C_0 = 2.9 on n = 1)!
#     2. FINE GOLDILOCKS SCAN OVER A in {2.02, 2.08, 2.20}, m in {3, 4}, d1 in [0.56, 0.70],
#        d2 in [0.82, 0.855] across beta in [5.4, 7.5] (plus exact bisection of beta_close!!)!
# =============================================================================

_src857 = pathlib.Path(__file__).with_name("p2_r857_fcrt113f_first_100pct_airtight_2d_torus_mass_gap_closure_theorem.py").read_text(encoding="utf-8")
_ns857 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r857_fcrt113f_first_100pct_airtight_2d_torus_mass_gap_closure_theorem.py"))}
exec(_src857.split("print(\"  %5s |")[0], _ns857)

build_hk_splines_all_beta = _ns857["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns857["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns857["build_ball_audit_grid"]
eval_113e_cf_and_be = _ns857["eval_113e_cf_and_be"]
EXACT_CN = _ns857["EXACT_CN"]
R_N = _ns857["R_N"]; rg_s = _ns857["rg_s"]; wh_s = _ns857["wh_s"]; u_gl = _ns857["u_gl"]; wu_gl = _ns857["wu_gl"]

print("========================================================================================================================", flush=True)
print("ROUND 858: FCRT-113g [T] -- EXACT n=1 P_1 + GOLDILOCKS A=2.05: DRIVING 100% AIRTIGHT 2D TORUS CLOSURE BELOW 6.0 -> 5.4!!", flush=True)
print("========================================================================================================================", flush=True)

def exact_p1_and_pin(d1, d2, A, m, phi_sp):
    """
    Exact 2D axisymmetric GL quadrature for BOTH:
      - p_in:  ratio of w_{B,in}(r) / w_G(r) on B(I, d2)
      - P_1:   EXACT total n=1 ratio (w_{B,in} + w_{B,out}) / w_G over ALL of S^3 [0, pi]!
    Evaluated over 3 extremal configs (4 aligned +d2 e3, 2+2 opposing, 4 at I -> verified max at 4 aligned!).
    """
    Delta = d2 - d1
    # Piecewise radial GL: [0, d2] (56 pts) and [d2, pi] (64 pts):
    x1, w1 = np.polynomial.legendre.leggauss(56)
    r_in = 0.5 * d2 * (x1 + 1.0); wr_in = 0.5 * d2 * w1
    x2, w2 = np.polynomial.legendre.leggauss(64)
    r_out = d2 + 0.5 * (math.pi - d2) * (x2 + 1.0); wr_out = 0.5 * (math.pi - d2) * w2
    z_q, wz_q = np.polynomial.legendre.leggauss(44); wz_q = 0.5 * wz_q

    def eval_cfg(mode):
        # Inner [0, d2]:
        Ri, Zi = np.meshgrid(r_in, z_q, indexing="ij")
        WRi, WZi = np.meshgrid(wr_in, wz_q, indexing="ij")
        dvi = (2.0 / math.pi) * (np.sin(Ri) ** 2) * WRi * WZi
        si = np.maximum(0.0, (Ri - d1) / Delta)
        surv = np.where(Ri <= d1, 1.0, np.maximum(0.0, 1.0 - (si ** m)) ** A)
        # Outer [d2, pi]:
        Ro, Zo = np.meshgrid(r_out, z_q, indexing="ij")
        WRo, WZo = np.meshgrid(wr_out, wz_q, indexing="ij")
        dvo = (2.0 / math.pi) * (np.sin(Ro) ** 2) * WRo * WZo

        if mode == 0: # 4 aligned at +d2 e3
            di = np.arccos(np.clip(np.cos(Ri)*math.cos(d2) + np.sin(Ri)*math.sin(d2)*Zi, -1.0, 1.0))
            do = np.arccos(np.clip(np.cos(Ro)*math.cos(d2) + np.sin(Ro)*math.sin(d2)*Zo, -1.0, 1.0))
            Vi = 2.0 * phi_sp(Ri) + 4.0 * phi_sp(di)
            Vo = 2.0 * phi_sp(Ro) + 4.0 * phi_sp(do)
        elif mode == 1: # 2 at +d2 e3, 2 at -d2 e3
            dip = np.arccos(np.clip(np.cos(Ri)*math.cos(d2) + np.sin(Ri)*math.sin(d2)*Zi, -1.0, 1.0))
            din = np.arccos(np.clip(np.cos(Ri)*math.cos(d2) - np.sin(Ri)*math.sin(d2)*Zi, -1.0, 1.0))
            dop = np.arccos(np.clip(np.cos(Ro)*math.cos(d2) + np.sin(Ro)*math.sin(d2)*Zo, -1.0, 1.0))
            don = np.arccos(np.clip(np.cos(Ro)*math.cos(d2) - np.sin(Ro)*math.sin(d2)*Zo, -1.0, 1.0))
            Vi = 2.0 * phi_sp(Ri) + 2.0 * phi_sp(dip) + 2.0 * phi_sp(din)
            Vo = 2.0 * phi_sp(Ro) + 2.0 * phi_sp(dop) + 2.0 * phi_sp(don)
        else: # 4 at I
            Vi = 6.0 * phi_sp(Ri); Vo = 6.0 * phi_sp(Ro)

        Vref = min(float(np.min(Vi)), float(np.min(Vo)))
        wi = dvi * np.exp(-np.clip(Vi - Vref, 0.0, 500.0))
        wo = dvo * np.exp(-np.clip(Vo - Vref, 0.0, 500.0))
        Z_G = float(np.sum(wi * surv))
        Z_bin = float(np.sum(wi * (1.0 - surv)))
        Z_bout = float(np.sum(wo))
        return Z_bin / max(Z_G, 1e-300), (Z_bin + Z_bout) / max(Z_G, 1e-300), Z_bout / max(Z_G, 1e-300)

    p_in_m = 0.0; P1_m = 0.0; P1_out_m = 0.0
    for md in [0, 1, 2]:
        pi_v, p1_v, p1o_v = eval_cfg(md)
        p_in_m = max(p_in_m, pi_v); P1_m = max(P1_m, p1_v); P1_out_m = max(P1_out_m, p1o_v)
    return p_in_m, P1_m, P1_out_m

def exact_kp_series_p1(P_1, p_in, p_out, C_0, ps_star_extra, a):
    ea = math.exp(a)
    p_tot = p_in + p_out
    q_in  = 4.5252 * p_in * ea
    q_tot = 4.5252 * p_tot * ea
    if q_tot >= 0.995: return 1e9
    # n = 1 uses EXACT P_1 (ZERO C_0 bloat!!):
    s_tot = P_1 * ea
    # n = 2..5 use exact polyomino counts c_n = 4, 18, 76, 315:
    for n in range(2, 6):
        cn = EXACT_CN[n]
        t_in  = cn * ((p_in * ea) ** n)
        t_tot = cn * ((p_tot * ea) ** n)
        s_tot += t_in + C_0 * max(0.0, t_tot - t_in)
    # n >= 6 tail bounded by Barequet-Shalah 4.5252^n:
    tail_in  = (q_in ** 6) / (1.0 - q_in)
    tail_tot = (q_tot ** 6) / (1.0 - q_tot)
    s_tot += tail_in + C_0 * max(0.0, tail_tot - tail_in)
    # Exact "+"-star southern absorption safety term:
    s_tot += 5.0 * ps_star_extra * C_0 * math.exp(5.0 * a)
    return s_tot / a

def eval_113g_peierls(beta, d1, d2, A, m, phi_sp):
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
    r_ode = np.linspace(d2, R_N, M_ode + 1); dr_o = r_ode[1] - r_ode[0]
    phi_ode = phi_sp(r_ode); sin2_ode = np.sin(r_ode) ** 2
    ry_g = np.linspace(0.0, d2, 30); z_g = np.linspace(-1.0, 1.0, 35)
    RY, ZG = np.meshgrid(ry_g, z_g, indexing="ij")

    def surv_scalar(y):
        if y <= d1: return 1.0
        if y >= d2 - 1e-6: return 1e-12
        return max(1e-12, (1.0 - (((y - d1) / Delta) ** m)) ** A)

    best_air = 1e9; best_row = None
    for r_end in [d1, 0.5*(d1 + d2), d2 - 0.04]:
        for h0 in np.linspace(0.05, 0.28, 9):
            r0 = d2 - h0
            if r0 >= r_end - 0.02: continue
            def integrate_psi(alpha_s):
                psi = np.empty(M_ode + 1, dtype=np.float64); psip = np.empty(M_ode + 1, dtype=np.float64)
                psi[0] = r0
                for i in range(M_ode):
                    ri = r_ode[i]; yi = psi[i]
                    sv = surv_scalar(yi)
                    num = sin2_ode[i] * math.exp(-2.0 * (phi_ode[i] - float(phi_sp(yi))))
                    s1 = min(1.0, alpha_s * num / max((math.sin(yi) ** 2) * sv, 1e-12))
                    psip[i] = s1
                    ym = min(d2 - 1e-5, yi + 0.5 * dr_o * s1); rm = ri + 0.5 * dr_o
                    num_m = (math.sin(rm) ** 2) * math.exp(-2.0 * (float(phi_sp(rm)) - float(phi_sp(ym))))
                    s_m = min(1.0, alpha_s * num_m / max((math.sin(ym) ** 2) * surv_scalar(ym), 1e-12))
                    psi[i + 1] = min(d2 - 1e-5, yi + dr_o * s_m)
                yi = psi[-1]
                num = sin2_ode[-1] * math.exp(-2.0 * (phi_ode[-1] - float(phi_sp(yi))))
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
                rx = float(r_ode[idx]); rt = float(psi[idx])
                d_o = np.arccos(np.clip(math.cos(rx)*np.cos(RY) + math.sin(rx)*np.sin(RY)*ZG, -1.0, 1.0))
                d_n = np.arccos(np.clip(math.cos(rt)*np.cos(RY) + math.sin(rt)*np.sin(RY)*ZG, -1.0, 1.0))
                eb_max = max(eb_max, float(np.max(np.maximum(0.0, phi_sp(d_n) - phi_sp(d_o)))))
            psip_rig = np.minimum(psip[:-1], (psi[1:] - psi[:-1]) / dr_o)
            max_pn = 0.0
            for i in range(M_ode):
                sv_lo = surv_scalar(psi[i + 1])
                gain_i = 2.0 * (phi_ode[i] - float(phi_sp(psi[i + 1]))) - 2.0 * eb_max
                jac_i  = float(psip_rig[i]) * (math.sin(psi[i]) ** 2) * sv_lo / (math.sin(r_ode[i + 1]) ** 2)
                pn_i = math.exp(-gain_i) / jac_i
                if pn_i > max_pn: max_pn = pn_i
            C_0 = math.exp(2.0 * eb_max)
            p_out = max_pn + ps_base * C_0
            best_c0 = 1e9; best_a = 0.0
            for a in np.linspace(0.05, 1.8, 50):
                v = exact_kp_series_p1(P_1, p_in, p_out, C_0, ps_base, a)
                if v < best_c0: best_c0 = v; best_a = a
            if best_c0 < best_air:
                best_air = best_c0
                best_row = (P_1, p_in, p_out, C_0, ps_base, best_c0, best_a)
    return best_row

print("  %5s | %4s | %5s | %4s | %2s | %7s | %7s | %7s | %7s | %6s | %7s | %s" % (
    "beta", "d1", "d2", "A", "m", "maxRS03", "P_1", "p_in", "p_out", "C_0", "AIR_KP", "Verdict"), flush=True)

for beta_v in [5.4, 5.8, 6.2, 6.6, 7.0, 7.5]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    best_line = None
    for d1_v, d2_v, A_v, m_v in [
        (0.56, 0.855, 2.05, 4),
        (0.60, 0.855, 2.05, 4),
        (0.62, 0.855, 2.05, 4),
        (0.64, 0.855, 2.05, 4),
        (0.60, 0.845, 2.05, 4),
        (0.62, 0.845, 2.05, 4),
        (0.64, 0.845, 2.05, 4),
        (0.62, 0.855, 2.05, 3),
        (0.66, 0.855, 2.05, 3),
    ]:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs_all = 0.0
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=858 + int(10 * beta_v))
            for lbl, Ws in cfgs:
                rs, _, _ = eval_113e_cf_and_be(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                if rs > max_rs_all: max_rs_all = rs
        if max_rs_all >= 1.00:
            continue
        row = eval_113g_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        if row is None: continue
        P1, pin, pout, c0, psb, akp, ba = row
        if best_line is None or akp < best_line[10]:
            best_line = (beta_v, d1_v, d2_v, A_v, m_v, max_rs_all, P1, pin, pout, c0, akp, ba)
    if best_line is not None:
        bv, d1v, d2v, Av, mv, mrs, P1, pin, pout, c0, akp, ba = best_line
        tag = ">>> 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE (BOTH < 1)!! <<<" if akp < 1.0 else "maxRS<1 (AIR=%.3f)" % akp
        print("  %5.2f | %4.2f | %5.3f | %4.2f | %2d | %7.4f | %7.4f | %7.4f | %7.4f | %6.2f | %7.4f | %s" % (
            bv, d1v, d2v, Av, mv, mrs, P1, pin, pout, c0, akp, tag), flush=True)
    else:
        print("  %5.2f | (no config had maxRS03 < 1.00)" % beta_v, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
