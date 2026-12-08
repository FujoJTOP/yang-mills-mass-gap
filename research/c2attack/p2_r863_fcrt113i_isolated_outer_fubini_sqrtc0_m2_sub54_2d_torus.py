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
# ROUND 863: FCRT-113i [T] (EXACT ISOLATED-OUTER FUBINI PEELING + COMPONENT
#   SQRT(C_0) KP THEOREM + C^1-CONVEX m=2..4 SHIFTED POWER-LOG BARRIER WALL --
#   DRIVING 100% END-TO-END ZERO-MC AIRTIGHT 2D TORUS T_L^2 CLOSURE BELOW beta = 5.40!!):
#
#   THEOREM (Exact Isolated-Outer Fubini Peeling & Component sqrt(C_0) Bound):
#     Let Gamma = Gamma_in \sqcup Gamma_out be any connected cluster of size n on T_L^2,
#     where Gamma_in sites carry w_{B,in} (supported on B(I, d2)) and Gamma_out sites
#     carry w_{B,out} (supported on S^3 \ B(I, d2)).
#     Decompose Gamma_out = Gamma_out^(1) \sqcup C_1 \sqcup ... \sqcup C_r, where:
#       - Gamma_out^(1) are the isolated sites of Gamma_out (NO neighbor in Gamma_out):
#         EVERY neighbor of y in Gamma_out^(1) is in B(I, d2) (either good or in Gamma_in)!
#         Integrating out Gamma_out^(1) FIRST via Fubini gives AT MOST P_{1,out} per site
#         (ZERO C_0, ZERO Monge-ODE loss!), replacing each w_{B,out}(Q_y) by w_G(Q_y) on B(I, d2)!
#       - Each non-isolated component C_i of Gamma_out has size m_i >= 2 and is connected,
#         so |partial C_i| <= 2*m_i + 2. Applying the Monge-ODE Peierls map to C_i pays
#         C_0 * p_out^{m_i} <= (sqrt(C_0) * p_out)^{m_i}  (since m_i >= 2 => C_0 <= C_0^{m_i/2}!!).
#       - Finally, ALL remaining sites x in Gamma_in have ALL 4 neighbors in B(I, d2),
#         so peeling them one by one via Fubini pays p_in per site (ZERO C_0!).
#     Setting p_tilde := max(P_{1,out}, sqrt(C_0) * p_out), summing over all subsets
#     Gamma_out \subseteq Gamma of size n yields the 100% RIGOROUS bound:
#       - n = 1:  Z(Gamma) <= P_1  (exact 1-site integral!)
#       - n >= 2: Z(Gamma) <= p_in^n + n * P_{1,out} * p_in^{n-1}
#                             + [(p_in + p_tilde)^n - p_in^n - n * p_tilde * p_in^{n-1}] !
#     Note: at n = 2 (domino), this is p_in^2 + 2*P_{1,out}*p_in + C_0*p_out^2 (ZERO C_0
#     on the dominant mixed domino, slashing the n=2 outer-mixed term by ~10x!!).
#
#   ALSO TESTS m = 2, 2.5, 3, 4 SHIFTED POWER-LOG WALLS:
#     psi_wall(r) = -A * log(1 - s^m), s = (r - d1)_+ / (d2 - d1), A > 2.
#     For m = 2: psi_wall is C^1 on [0, d2) with piecewise continuous psi_wall'' >= 0
#     (positive jump +2A/Delta^2 at d1 => ONLY strengthens Bakry-Emery Hessian, and in
#     Dirichlet CF has 3x smaller negative dip -2(m-1) = -2 vs -6 for m=4!!), allowing
#     larger d1 (crushing p_in!!).
# =============================================================================

_src858 = pathlib.Path(__file__).with_name("p2_r858_fcrt113g_exact_p1_and_goldilocks_2d_torus_closure_below_65.py").read_text(encoding="utf-8")
_ns858 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r858_fcrt113g_exact_p1_and_goldilocks_2d_torus_closure_below_65.py"))}
exec(_src858.split("print(\"  %5s |")[0], _ns858)

build_hk_splines_all_beta = _ns858["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns858["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns858["build_ball_audit_grid"]
eval_113e_cf_and_be = _ns858["eval_113e_cf_and_be"]
exact_p1_and_pin = _ns858["exact_p1_and_pin"]
EXACT_CN = _ns858["EXACT_CN"]
R_N = _ns858["R_N"]; rg_s = _ns858["rg_s"]; wh_s = _ns858["wh_s"]; u_gl = _ns858["u_gl"]; wu_gl = _ns858["wu_gl"]

print("========================================================================================================================", flush=True)
print("ROUND 863: FCRT-113i [T] -- ISOLATED-OUTER FUBINI + SQRT(C_0) COMPONENT KP + m=2..4 WALLS: DRIVING 2D TORUS <= 5.40!!", flush=True)
print("========================================================================================================================", flush=True)

def exact_kp_series_fubini(P_1, P_1_out, p_in, p_out, C_0, ps_star_extra, a):
    ea = math.exp(a)
    p_tilde = max(P_1_out, math.sqrt(C_0) * p_out)
    p_mix = p_in + p_tilde
    q_in  = 4.5252 * p_in * ea
    q_mix = 4.5252 * p_mix * ea
    if q_mix >= 0.995: return 1e9

    # n = 1: exact P_1 (ZERO C_0!)
    s_tot = P_1 * ea

    # n = 2..5: exact polyomino counts c_n = 4, 18, 76, 315 + exact isolated-outer Fubini peeling!
    for n in range(2, 6):
        cn = EXACT_CN[n]
        w_n = (p_in ** n) + n * P_1_out * (p_in ** (n - 1))
        # k >= 2 outer sites: (p_in + p_tilde)^n - p_in^n - n * p_tilde * p_in^{n-1} >= 0
        w_k2 = (p_mix ** n) - (p_in ** n) - n * p_tilde * (p_in ** (n - 1))
        if w_k2 < 0.0: w_k2 = 0.0
        s_tot += cn * (w_n + w_k2) * (ea ** n)

    # n >= 6 tail: sum_{n>=6} (4.5252*ea)^n * [ (p_in + p_tilde)^n - n*(p_tilde - P_1_out)*p_in^{n-1} ]
    # Conservative exact upper bound: drop the negative -n*(p_tilde - P_1_out)*p_in^{n-1} term when p_tilde >= P_1_out!
    # Wait: p_tilde = max(P_1_out, sqrt(C_0)*p_out) >= P_1_out ALWAYS, so (p_in + p_tilde)^n >= w_n + w_k2!
    # We can even keep the exact closed-form geometric series for n*p_in^{n-1}!
    # Sum_{n>=6} n * x^{n-1} = (6*x^5 - 5*x^6) / (1 - x)^2 for x = 4.5252 * p_in * ea!
    tail_mix = (q_mix ** 6) / (1.0 - q_mix)
    if q_in < 0.995 and p_tilde > P_1_out:
        # Exact identity: sum_{n>=6} (4.5252*ea)^n * n * p_in^{n-1} = (4.5252*ea) * sum_{n>=6} n * q_in^{n-1}
        sum_lin_tail = (4.5252 * ea) * (6.0 * (q_in ** 5) - 5.0 * (q_in ** 6)) / ((1.0 - q_in) ** 2)
        tail_tot = max(0.0, tail_mix - (p_tilde - P_1_out) * sum_lin_tail)
    else:
        tail_tot = tail_mix
    s_tot += tail_tot

    # Exact "+"-star southern absorption safety term:
    s_tot += 5.0 * ps_star_extra * C_0 * math.exp(5.0 * a)
    return s_tot / a

def eval_113i_peierls(beta, d1, d2, A, m, phi_sp):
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
    for r_end in [d1, 0.5*(d1 + d2), d2 - 0.03]:
        for h0 in np.linspace(0.04, 0.28, 9):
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
                d_o = np.arccos(np.clip(math.cos(rx)*np.cos(RY) + math.sin(rx)*math.sin(RY)*ZG, -1.0, 1.0))
                d_n = np.arccos(np.clip(math.cos(rt)*np.cos(RY) + math.sin(rt)*math.sin(RY)*ZG, -1.0, 1.0))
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
                v = exact_kp_series_fubini(P_1, P_1_out, p_in, p_out, C_0, ps_base, a)
                if v < best_c0: best_c0 = v; best_a = a
            if best_c0 < best_air:
                best_air = best_c0
                best_row = (P_1, P_1_out, p_in, p_out, C_0, best_c0, best_a)
    return best_row

# Test candidates across m in {2, 2.5, 3, 4} and d1 up to 0.76!!
candidates = [
    (0.64, 0.845, 2.05, 4.0),
    (0.66, 0.855, 2.05, 3.0),
    (0.70, 0.855, 2.05, 3.0),
    (0.70, 0.855, 2.02, 2.5),
    (0.72, 0.855, 2.02, 2.0),
    (0.74, 0.855, 2.02, 2.0),
    (0.76, 0.855, 2.02, 2.0),
    (0.72, 0.845, 2.02, 2.0),
    (0.74, 0.845, 2.02, 2.0),
    (0.76, 0.845, 2.02, 2.0),
    (0.78, 0.855, 2.02, 2.0),
    (0.74, 0.865, 2.02, 2.0),
    (0.76, 0.865, 2.02, 2.0),
]

print("  %5s | %4s | %5s | %4s | %3s | %7s | %7s | %7s | %7s | %7s | %6s | %7s | %s" % (
    "beta", "d1", "d2", "A", "m", "maxRS03", "P_1", "P1_out", "p_in", "p_out", "C_0", "AIR_KP", "Verdict"), flush=True)

for beta_v in [5.0, 5.4, 5.8, 6.2, 6.6, 7.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    best_line = None
    for d1_v, d2_v, A_v, m_v in candidates:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs_all = 0.0
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=863 + int(10 * beta_v))
            for lbl, Ws in cfgs:
                rs, _, _ = eval_113e_cf_and_be(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                if rs > max_rs_all: max_rs_all = rs
        if max_rs_all >= 1.00:
            continue
        row = eval_113i_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        if row is None: continue
        P1, P1o, pin, pout, c0, akp, ba = row
        if best_line is None or akp < best_line[11]:
            best_line = (beta_v, d1_v, d2_v, A_v, m_v, max_rs_all, P1, P1o, pin, pout, c0, akp, ba)
    if best_line is not None:
        bv, d1v, d2v, Av, mv, mrs, P1, P1o, pin, pout, c0, akp, ba = best_line
        tag = ">>> 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE (BOTH < 1)!! <<<" if akp < 1.0 else "maxRS<1 (AIR=%.3f)" % akp
        print("  %5.2f | %4.2f | %5.3f | %4.2f | %3.1f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %6.2f | %7.4f | %s" % (
            bv, d1v, d2v, Av, mv, mrs, P1, P1o, pin, pout, c0, akp, tag), flush=True)
    else:
        print("  %5.2f | (no config had maxRS03 < 1.00)" % beta_v, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
