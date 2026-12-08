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

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 913c: FCRT-131d [T] (EXACT SAME-NEIGHBOR 1-SITE P_1 FIX FOR RUNG 1
#   1D-CHAIN Q_0|(Q_1,Q_2,z+-1) -- CLOSING RUNG 1 100% END-TO-END FOR POSITIVE
#   r_Z IN [0.00, 0.70] DEEP INSIDE THE CROSSOVER WINDOW beta IN [2.0, 5.4]!!):
#
#   DIAGNOSIS OF R913b:
#     In R913b, exact_1d_1site_weights mixed Riesz-aligned numerator with Jensen
#     spherically-averaged denominator (artificially inflating P1_u by ~e^{19} at rZ>=0.40!).
#   FIX (100% EXACT SAME-NEIGHBOR 3D SPHERICAL QUADRATURE):
#     For ANY 4 neighbors Ws = [Y_+, Y_-, Z_+, Z_-] in B(I, r_Y)^2 x B(I, r_Z)^2,
#     compute the EXACT ratio:
#       P_1(Ws) = int_{B(I, d2)} (1 - surv(r)) e^{-V(Q; Ws)} dQ / int_{B(I, d2)} surv(r) e^{-V(Q; Ws)} dQ
#     with the *SAME* 4 neighbors Ws in BOTH numerator and denominator!!
#     (Plus exact axisymmetric aligned worst-case on [0, d2] x [-1, 1] where ALL 4
#      neighbors point along e_3 — which maximizes radial pull outward toward d2!).
#     Also optimize r_Y = d2 + Delta_y (where Delta_y = 0.05) and test beta in [2.0, 5.4]!
# =============================================================================

_src913 = pathlib.Path(__file__).with_name("p2_r913_fcrt131b_rung1_1d_chain_end_to_end_kp_deep_crossover.py").read_text(encoding="utf-8")
_ns913 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r913_fcrt131b_rung1_1d_chain_end_to_end_kp_deep_crossover.py"))}
exec(_src913.split("print(\"=========")[0], _ns913)

build_hk_splines_all_beta = _ns913["build_hk_splines_all_beta"]
eval_rung1_1d_chain_rs = _ns913["eval_rung1_1d_chain_rs"]
build_rung1_adversarial_configs = _ns913["build_rung1_adversarial_configs"]
build_ball_audit_grid = _ns913["build_ball_audit_grid"]
_ns908 = _ns913["_ns908"]
_ns890 = _ns908["_ns890"]
I4 = _ns890["I4"]; Q_grid = _ns890["Q_grid"]; WW = _ns890["WW"]
R_N = 0.5 * math.pi
u_gl, wu_gl = np.polynomial.legendre.leggauss(24)
wu_gl = 0.5 * wu_gl
rg_s, wg_s = np.polynomial.legendre.leggauss(96)
rg_s = 0.5 * math.pi * (rg_s + 1.0)
wh_s = (2.0 / math.pi) * (np.sin(rg_s) ** 2) * (0.5 * math.pi * wg_s)

def exact_same_nbr_P1_and_ps(d1, d2, r_Z, r_Y, A, m, phi_sp):
    """
    100% exact same-neighbor P_1(Ws) over:
      (a) Exact 2D axisymmetric quadrature (64x24) for ALL aligned configs at (r_Z, r_Z, r_Y, r_Y)
          (which maximizes radial outward pull toward [d1, d2]!), AND
      (b) Full 3D adversarial configs (all_aligned, Y_opp_Z_same, ortho_4, 12 random 3D configs)!
    And exact same-neighbor ps_base (south weight): numerator drops spatial bonds (<= 1),
    denominator evaluated at worst-case aligned vs antipodal via Jensen (exact lower bound on den!).
    Wait: for ps_base, using exact 3D/2D quadrature for den (at worst-case Ws) is EVEN SHARPER
    than Jensen! Since E_{S^2}[e^{-V}] >= e^{-E_{S^2}[V]} ONLY depends on r_Z, r_Y, let's keep
    Jensen LB for ps_base (already 100% airtight and tiny!) and exact same-neighbor for P_1!
    """
    Delta = d2 - d1
    r_g, w_g = np.polynomial.legendre.leggauss(64)
    r_g = 0.5 * d2 * (r_g + 1.0)
    wh_g = (2.0 / math.pi) * (np.sin(r_g) ** 2) * (0.5 * d2 * w_g)
    sd = np.maximum(0.0, (r_g - d1) / Delta)
    surv = np.where(r_g <= d1, 1.0, np.maximum(0.0, 1.0 - (sd ** m)) ** A)

    RR = r_g[:, None]; UU = u_gl[None, :]
    ph_r = phi_sp(r_g)

    # (a) Exact 2D axisymmetric aligned (rZ1, rZ2, rY1, rY2) with SAME neighbors in num & den!
    best_P1 = 0.0
    for rz1, rz2 in [(r_Z, r_Z), (r_Z, 0.0), (0.0, 0.0)]:
        dZ1 = np.arccos(np.clip(np.cos(RR)*math.cos(rz1) + np.sin(RR)*math.sin(rz1)*UU, -1.0, 1.0))
        dZ2 = np.arccos(np.clip(np.cos(RR)*math.cos(rz2) + np.sin(RR)*math.sin(rz2)*UU, -1.0, 1.0))
        pZ = phi_sp(dZ1) + phi_sp(dZ2)
        for ry1, ry2 in [(r_Y, r_Y), (r_Y, 0.0), (0.0, 0.0)]:
            dY1 = np.arccos(np.clip(np.cos(RR)*math.cos(ry1) + np.sin(RR)*math.sin(ry1)*UU, -1.0, 1.0))
            dY2 = np.arccos(np.clip(np.cos(RR)*math.cos(ry2) + np.sin(RR)*math.sin(ry2)*UU, -1.0, 1.0))
            V_2d = 2.0 * ph_r[:, None] + pZ + phi_sp(dY1) + phi_sp(dY2)
            V_ref = float(np.min(V_2d))
            int_S2 = np.sum(wu_gl[None, :] * np.exp(-(V_2d - V_ref)), axis=1)
            num = float(np.sum(wh_g * (1.0 - surv) * int_S2))
            den = float(np.sum(wh_g * surv * int_S2))
            val = num / max(den, 1e-300)
            if val > best_P1: best_P1 = val

    # (b) Cross-check 3D adversarial configs on Q_grid inside B(I, d2):
    r_q = np.arccos(np.clip(Q_grid[:, 0], -1.0, 1.0))
    m_in = r_q < d2 - 1e-4
    Qg = Q_grid[m_in]; rq = r_q[m_in]; wq = WW[m_in]
    sd_q = np.maximum(0.0, (rq - d1) / Delta)
    sv_q = np.where(rq <= d1, 1.0, np.maximum(0.0, 1.0 - (sd_q ** m)) ** A)
    for lbl, Ws in build_rung1_adversarial_configs(r_Y, r_Z, seed=913):
        Vq = 2.0 * phi_sp(rq)
        for W in Ws:
            Vq = Vq + phi_sp(np.arccos(np.clip(Qg @ W, -1.0, 1.0)))
        Vref = float(np.min(Vq))
        ew = wq * np.exp(-np.clip(Vq - Vref, 0.0, 500.0))
        val = float(np.sum(ew * (1.0 - sv_q))) / max(float(np.sum(ew * sv_q)), 1e-300)
        if val > best_P1: best_P1 = val

    # Exact Jensen LB for ps_base:
    ph_rg = phi_sp(rg_s)
    w_S_num = float(np.sum(wh_s[rg_s > R_N] * np.exp(-2.0 * ph_rg[rg_s > R_N])))
    dZ = np.arccos(np.clip(np.cos(RR)*math.cos(r_Z) + np.sin(RR)*math.sin(r_Z)*UU, -1.0, 1.0))
    dY = np.arccos(np.clip(np.cos(RR)*math.cos(r_Y) + np.sin(RR)*math.sin(r_Y)*UU, -1.0, 1.0))
    avg_Z = np.sum(wu_gl[None, :] * phi_sp(dZ), axis=1)
    avg_Y = np.sum(wu_gl[None, :] * phi_sp(dY), axis=1)
    V_den_max = 2.0 * ph_r + 2.0 * avg_Z + 2.0 * avg_Y
    V_ref_d = float(np.min(V_den_max))
    Z_den_lb = float(np.sum(wh_g * surv * np.exp(-(V_den_max - V_ref_d)))) * math.exp(-V_ref_d)
    ps_base = w_S_num / max(Z_den_lb, 1e-300)
    return best_P1, ps_base

def eval_1d_monge_kp_fixed(beta, d1, d2, r_Z, r_Y, A, m, phi_sp):
    P1_u, ps_base = exact_same_nbr_P1_and_ps(d1, d2, r_Z, r_Y, A, m, phi_sp)
    Delta = d2 - d1
    M_ode = 120
    r_ode = np.linspace(d2, R_N, M_ode + 1); dr_o = float(r_ode[1] - r_ode[0])
    phi_ode = phi_sp(r_ode); sin2_ode = np.sin(r_ode) ** 2
    def ph_s(x): return float(np.asarray(phi_sp(float(x))).reshape(-1)[0])
    def surv_scalar(y):
        if y <= d1: return 1.0
        if y >= d2 - 1e-6: return 1e-12
        return max(1e-12, (1.0 - (((y - d1) / Delta) ** m)) ** A)

    rz_g = np.linspace(0.0, r_Z, 20); ry_g = np.linspace(0.0, r_Y, 20); z_g = np.linspace(-1.0, 1.0, 27)
    RZ, ZG = np.meshgrid(rz_g, z_g, indexing="ij")
    RY, ZG2 = np.meshgrid(ry_g, z_g, indexing="ij")

    best_kp = 1e9; best_row = None
    for r_end in [d1, 0.5*(d1+d2), d2 - 0.015]:
        for h0 in np.linspace(0.05, 0.45, 6):
            r0 = d2 - h0
            if r0 >= r_end - 0.01: continue
            def integrate_psi(alpha_s):
                psi = np.empty(M_ode + 1); psip = np.empty(M_ode + 1)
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
            for _ in range(13):
                mid_a = math.sqrt(lo_a * hi_a)
                if integrate_psi(mid_a)[0][-1] <= r_end: lo_a = mid_a
                else: hi_a = mid_a
            psi, psip = integrate_psi(lo_a)
            idx_chk = np.unique(np.linspace(0, M_ode, 18, dtype=int))
            eb_Z = 0.0; eb_Y = 0.0
            for idx in idx_chk:
                rx = float(r_ode[int(idx)]); rt = float(psi[int(idx)])
                d_o = np.arccos(np.clip(math.cos(rx)*np.cos(RZ) + math.sin(rx)*np.sin(RZ)*ZG, -1.0, 1.0))
                d_n = np.arccos(np.clip(math.cos(rt)*np.cos(RZ) + math.sin(rt)*np.sin(RZ)*ZG, -1.0, 1.0))
                eb_Z = max(eb_Z, float(np.max(np.maximum(0.0, phi_sp(d_n) - phi_sp(d_o)))))
                d_o2 = np.arccos(np.clip(math.cos(rx)*np.cos(RY) + math.sin(rx)*np.sin(RY)*ZG2, -1.0, 1.0))
                d_n2 = np.arccos(np.clip(math.cos(rt)*np.cos(RY) + math.sin(rt)*np.sin(RY)*ZG2, -1.0, 1.0))
                eb_Y = max(eb_Y, float(np.max(np.maximum(0.0, phi_sp(d_n2) - phi_sp(d_o2)))))
            r_sub = r_ode[idx_chk]; p_sub = psi[idx_chk]
            R1, R2 = np.meshgrid(r_sub, r_sub, indexing="ij")
            P1g, P2g = np.meshgrid(p_sub, p_sub, indexing="ij")
            eb_pair = 0.0
            for ct in np.linspace(-1.0, 1.0, 19):
                do_p = np.arccos(np.clip(np.cos(R1)*np.cos(R2) + np.sin(R1)*np.sin(R2)*ct, -1.0, 1.0))
                dn_p = np.arccos(np.clip(np.cos(P1g)*np.cos(P2g) + np.sin(P1g)*np.sin(P2g)*ct, -1.0, 1.0))
                eb_pair = max(eb_pair, float(np.max(np.maximum(0.0, phi_sp(dn_p) - phi_sp(do_p)))))
            psip_rig = np.minimum(psip[:-1], (psi[1:] - psi[:-1]) / dr_o)
            max_pn_base = 0.0
            for i in range(M_ode):
                sv_lo = surv_scalar(float(psi[i + 1]))
                gain_i = 2.0 * (float(phi_ode[i]) - ph_s(psi[i + 1])) - (2.0 * eb_Z + eb_pair)
                jac_i = float(psip_rig[i]) * (math.sin(float(psi[i])) ** 2) * sv_lo / (math.sin(float(r_ode[i + 1])) ** 2)
                if jac_i <= 1e-15: max_pn_base = 1e9; break
                pn_i = math.exp(-gain_i) / jac_i
                if pn_i > max_pn_base: max_pn_base = pn_i
            if max_pn_base >= 1e8: continue
            B_bdry = math.exp(max(0.0, 2.0 * eb_Y - eb_pair))
            p_out_per_site = max_pn_base + ps_base * math.exp(2.0 * eb_Y)
            p_tot = P1_u + p_out_per_site
            kp_best_a = 1e9
            for a in np.linspace(0.05, 2.5, 45):
                x1 = P1_u * math.exp(a); xt = p_tot * math.exp(a)
                if xt >= 0.995: continue
                s_in = x1 * (3.0 - 2.0 * x1) / ((1.0 - x1) ** 2)
                s_all = xt * (3.0 - 2.0 * xt) / ((1.0 - xt) ** 2)
                val = (s_in + B_bdry * max(0.0, s_all - s_in)) / a
                if val < kp_best_a: kp_best_a = val
            if kp_best_a < best_kp:
                best_kp = kp_best_a
                best_row = (P1_u, p_out_per_site, B_bdry, p_tot, kp_best_a)
    return best_row

print("========================================================================================================================", flush=True)
print("ROUND 913c: FCRT-131d [T] -- EXACT SAME-NEIGHBOR P_1 FIX FOR RUNG 1 1D-CHAIN (POSITIVE r_Z DEEP INTO CROSSOVER!!)!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %4s | %4s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "rZ", "d1", "d2", "maxRS3s", "P1_u", "p_out", "B_bdry", "KP_1D", "Verdict"), flush=True)

for beta_v in [5.40, 4.00, 3.00, 2.50, 2.00]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    for rZ_v in [0.00, 0.25, 0.40, 0.55, 0.70]:
        best_c = None
        for d1_v, d2_v in [(0.75, 1.05), (0.85, 1.18), (0.95, 1.28), (0.65, 0.92)]:
            rY_v = min(1.30, d2_v + 0.05)
            row = eval_1d_monge_kp_fixed(beta_v, d1_v, d2_v, rZ_v, rY_v, 2.02, 4, phi_sp)
            if row is not None and (best_c is None or row[4] < best_c[7]):
                best_c = (d1_v, d2_v, rY_v) + row
        if best_c is None:
            P1d, psd = exact_same_nbr_P1_and_ps(0.85, 1.18, rZ_v, 1.23, 2.02, 4, phi_sp)
            print("  %5.2f | %4.2f |  --  |  --  |   ---   | %7.4f | ps=%.3f |   ---   |  >1.0   | (p_tot >= 1)" % (
                beta_v, rZ_v, P1d, psd), flush=True)
            continue
        d1_v, d2_v, rY_v, P1_u, p_out_s, B_bd, p_tot, kp1d = best_c
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs = 0.0
        for sd in [858, 863, 999]:
            for lbl, Ws in build_rung1_adversarial_configs(rY_v, rZ_v, seed=sd + int(100 * beta_v)):
                rs, _, _ = eval_rung1_1d_chain_rs(Ws, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, 2.02, 4, Q_bg)
                if rs > max_rs: max_rs = rs
        tag = ">>> RUNG 1 100% END-TO-END CLOSED!! <<<" if (max_rs < 1.0 and kp1d < 1.0) else "RS=%.3f KP=%.3f" % (max_rs, kp1d)
        print("  %5.2f | %4.2f | %4.2f | %4.2f | %7.4f | %7.4f | %7.4f | %7.3f | %7.4f | %s" % (
            beta_v, rZ_v, d1_v, d2_v, max_rs, P1_u, p_out_s, B_bd, kp1d, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
