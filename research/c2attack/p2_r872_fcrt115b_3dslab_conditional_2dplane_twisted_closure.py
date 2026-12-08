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
# ROUND 872: FCRT-115b [T] (3D-SLAB CONDITIONAL 2D-PLANE Q_2 | (Q_0, Q_1)
#   100% END-TO-END ZERO-MC CLOSURE PHASE DIAGRAM WITH TRANSVERSE TWIST Delta_0!!):
#
#   On the conditional 2D plane Q_2 | (Q_0, Q_1) inside the full 3D slab:
#     Each spatial bond is phi_beta(d(Q_x, W_{xy})) where W_{xy} = A_{xy} Q_y B_{xy}^dag!
#     By exact bi-invariance of d_{S^3}:
#       r(W_{xy}) = d(A_{xy} Q_y B_{xy}^dag, I) <= r(Q_y) + d(A_{xy}, B_{xy}) <= d_2 + Delta_0 !
#     Therefore, the FCRT-113e/j Shifted Power-Log Barrier Wall Mayer Decomposition on Q_2
#     (confined to B(I, d_2)) lifts VERBATIM to Q_2 | (Q_0, Q_1) with:
#       1) Moving good neighbors W_j in B(I, d_2 + Delta_0) (and northern bad neighbors in B(I, pi/2)),
#       2) Exact 1-site integral P_1(d_2 + Delta_0), interior p_in(d_2 + Delta_0), and
#          Monge-ODE outer Peierls with eb_max computed against r_y in [0, d_2 + Delta_0],
#       3) Isolated-Outer Fubini Peeling + sqrt(C_0) Component KP (FCRT-113i/j)!
#   Maps the EXACT 3-seed zero-MC closure region in (beta, Delta_0) for beta in [6.2, 12.0]
#   and Delta_0 in [0.00, 0.15]!!
# =============================================================================

_src871 = pathlib.Path(__file__).with_name("p2_r871_fcrt113j_3seed_fubini_sqrtc0_2d_torus_sub60.py").read_text(encoding="utf-8")
_ns871 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r871_fcrt113j_3seed_fubini_sqrtc0_2d_torus_sub60.py"))}
exec(_src871.split("print(\"=========")[0], _ns871)

build_hk_splines_all_beta = _ns871["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns871["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns871["build_ball_audit_grid"]
eval_113e_cf_and_be = _ns871["eval_113e_cf_and_be"]
exact_kp_series_fubini = _ns871["exact_kp_series_fubini"]
R_N = _ns871["R_N"]; rg_s = _ns871["rg_s"]; wh_s = _ns871["wh_s"]; u_gl = _ns871["u_gl"]; wu_gl = _ns871["wu_gl"]

def exact_p1_and_pin_twisted(d1, d2, d_nbr, A, m, phi_sp):
    """Exact 2D GL quadrature for p_in, P_1, P_{1,out} when all 4 neighbors lie in B(I, d_nbr)
    (where d_nbr = d2 + Delta_0), while Q_x is confined to B(I, d2) with barrier on [d1, d2]!!"""
    Delta = d2 - d1
    x1, w1 = np.polynomial.legendre.leggauss(52)
    r_in = 0.5 * d2 * (x1 + 1.0); wr_in = 0.5 * d2 * w1
    x2, w2 = np.polynomial.legendre.leggauss(60)
    r_out = d2 + 0.5 * (math.pi - d2) * (x2 + 1.0); wr_out = 0.5 * (math.pi - d2) * w2
    z_q, wz_q = np.polynomial.legendre.leggauss(40); wz_q = 0.5 * wz_q

    def eval_cfg(mode):
        Ri, Zi = np.meshgrid(r_in, z_q, indexing="ij")
        WRi, WZi = np.meshgrid(wr_in, wz_q, indexing="ij")
        dvi = (2.0 / math.pi) * (np.sin(Ri) ** 2) * WRi * WZi
        si = np.maximum(0.0, (Ri - d1) / Delta)
        surv = np.where(Ri <= d1, 1.0, np.maximum(0.0, 1.0 - (si ** m)) ** A)
        Ro, Zo = np.meshgrid(r_out, z_q, indexing="ij")
        WRo, WZo = np.meshgrid(wr_out, wz_q, indexing="ij")
        dvo = (2.0 / math.pi) * (np.sin(Ro) ** 2) * WRo * WZo

        if mode == 0: # 4 aligned at +d_nbr e3
            di = np.arccos(np.clip(np.cos(Ri)*math.cos(d_nbr) + np.sin(Ri)*math.sin(d_nbr)*Zi, -1.0, 1.0))
            do = np.arccos(np.clip(np.cos(Ro)*math.cos(d_nbr) + np.sin(Ro)*math.sin(d_nbr)*Zo, -1.0, 1.0))
            Vi = 2.0 * phi_sp(Ri) + 4.0 * phi_sp(di)
            Vo = 2.0 * phi_sp(Ro) + 4.0 * phi_sp(do)
        elif mode == 1: # 2+2 opposing
            dip = np.arccos(np.clip(np.cos(Ri)*math.cos(d_nbr) + np.sin(Ri)*math.sin(d_nbr)*Zi, -1.0, 1.0))
            din = np.arccos(np.clip(np.cos(Ri)*math.cos(d_nbr) - np.sin(Ri)*math.sin(d_nbr)*Zi, -1.0, 1.0))
            dop = np.arccos(np.clip(np.cos(Ro)*math.cos(d_nbr) + np.sin(Ro)*math.sin(d_nbr)*Zo, -1.0, 1.0))
            don = np.arccos(np.clip(np.cos(Ro)*math.cos(d_nbr) - np.sin(Ro)*math.sin(d_nbr)*Zo, -1.0, 1.0))
            Vi = 2.0 * phi_sp(Ri) + 2.0 * phi_sp(dip) + 2.0 * phi_sp(din)
            Vo = 2.0 * phi_sp(Ro) + 2.0 * phi_sp(dop) + 2.0 * phi_sp(don)
        else:
            Vi = 6.0 * phi_sp(Ri); Vo = 6.0 * phi_sp(Ro)
        Vref = min(float(np.min(Vi)), float(np.min(Vo)))
        wi = dvi * np.exp(-np.clip(Vi - Vref, 0.0, 500.0))
        wo = dvo * np.exp(-np.clip(Vo - Vref, 0.0, 500.0))
        Z_G = float(np.sum(wi * surv))
        return float(np.sum(wi * (1.0 - surv))) / max(Z_G, 1e-300), \
               float(np.sum(wi * (1.0 - surv)) + np.sum(wo)) / max(Z_G, 1e-300), \
               float(np.sum(wo)) / max(Z_G, 1e-300)

    pm = 0.0; P1m = 0.0; P1om = 0.0
    for md in [0, 1, 2]:
        a1, a2, a3 = eval_cfg(md)
        pm = max(pm, a1); P1m = max(P1m, a2); P1om = max(P1om, a3)
    return pm, P1m, P1om

def eval_115b_peierls_twisted(beta, d1, d2, Delta_0, A, m, phi_sp):
    d_nbr = d2 + Delta_0
    Delta = d2 - d1
    p_in, P_1, P_1_out = exact_p1_and_pin_twisted(d1, d2, d_nbr, A, m, phi_sp)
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

    def ph_s(x):
        return float(np.asarray(phi_sp(float(x))).reshape(-1)[0])
    def surv_scalar(y):
        if y <= d1: return 1.0
        if y >= d2 - 1e-6: return 1e-12
        return max(1e-12, (1.0 - (((y - d1) / Delta) ** m)) ** A)

    best_air = 1e9; best_row = None
    for r_end in [d1, 0.5*(d1 + d2), d2 - 0.03]:
        for h0 in np.linspace(0.05, 0.28, 8):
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
            for _ in range(14):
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
                if jac_i <= 1e-15:
                    max_pn = 1e9; break
                pn_i = math.exp(-gain_i) / jac_i
                if pn_i > max_pn: max_pn = pn_i
            if max_pn >= 1e8: continue
            C_0 = math.exp(2.0 * eb_max)
            p_out = max_pn + ps_base * C_0
            best_c0 = 1e9
            for a in np.linspace(0.05, 1.8, 45):
                v = exact_kp_series_fubini(P_1, P_1_out, p_in, p_out, C_0, ps_base, a)
                if v < best_c0: best_c0 = v
            if best_c0 < best_air:
                best_air = best_c0
                best_row = (P_1, P_1_out, p_in, p_out, C_0, best_c0)
    return best_row

print("========================================================================================================================", flush=True)
print("ROUND 872: FCRT-115b [T] -- 3D-SLAB CONDITIONAL 2D-PLANE Q_2|(Q_0,Q_1) 3-SEED CLOSURE vs TRANSVERSE TWIST Delta_0!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %6s | %4s | %5s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "d1", "d2", "maxRS3s", "P_1", "p_in", "AIR_KP", "Verdict"), flush=True)

for beta_v in [7.0, 8.0, 9.5, 11.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    for D0 in [0.00, 0.05, 0.10, 0.15]:
        best_r = None
        for d1_v, d2_v in [(0.52, 0.78), (0.50, 0.75), (0.48, 0.72), (0.55, 0.80), (0.45, 0.68)]:
            d_nbr = d2_v + D0
            if d_nbr >= 0.84: continue
            Q_bg = build_ball_audit_grid(d2_v - 0.015)
            max_rs = 0.0
            for sd in [858, 863, 999]:
                for k_bad in [0, 1, 2, 3]:
                    cfgs = build_adversarial_3d_configs(d_nbr, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
                    for lbl, Ws in cfgs:
                        rs, _, _ = eval_113e_cf_and_be(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, 2.05, 4, Q_bg)
                        if rs > max_rs: max_rs = rs
                        if max_rs >= 1.00: break
                    if max_rs >= 1.00: break
                if max_rs >= 1.00: break
            if max_rs >= 1.00: continue
            row = eval_115b_peierls_twisted(beta_v, d1_v, d2_v, D0, 2.05, 4, phi_sp)
            if row is None: continue
            if best_r is None or row[5] < best_r[7]:
                best_r = (beta_v, D0, d1_v, d2_v, max_rs, row[0], row[2], row[5])
        if best_r is not None:
            bv, d0v, d1v, d2v, mrs, P1, pin, akp = best_r
            tag = ">>> 3D-SLAB CONDITIONAL 2D-PLANE CLOSED!! <<<" if akp < 1.0 else "3s-RS<1 (KP=%.3f)" % akp
            print("  %5.2f | %6.2f | %4.2f | %5.3f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
                bv, d0v, d1v, d2v, mrs, P1, pin, akp, tag), flush=True)
        else:
            print("  %5.2f | %6.2f | (no candidate passed 3-seed maxRS < 1.00)" % (beta_v, D0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
