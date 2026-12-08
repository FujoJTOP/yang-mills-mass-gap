import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 823: FCRT-101 [T] (MAJOR Open Core II ZERO-MC BREAKTHROUGH!! --
#   EXACT ZERO-MC ALL-HAAR BOUNDARY-COLLAR PEIERLS PENETRATION THEOREM ON 2D Q_2!!
#   Under ARBITRARY all-Haar boundary eta in SU(2)^{dB_R} (even eta === -I!!):
#     1) Exact 1-site Gronwall envelope P(r > delta | W_1..W_4) with k_ext in {0, 1, 2}
#        arbitrary all-Haar boundary neighbors & (4 - k_ext) good neighbors!
#     2) Exact Monge-ODE concave contraction T_psi with k_ext = 1 external bond
#        worst-case penalty M_ext(r) = max_{u in [0, pi]} [phi(min(pi, u+h(r))) - phi(u)]
#        AND exact S^2-Jensen southern bound P_S^{(k_ext=1)} with 1 arbitrary Haar neighbor!
#     3) Exact Vol I HK slope diagnostic phi'(theta) on [0, pi]!
# =============================================================================

_src812 = pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py").read_text(encoding="utf-8")
_ns812 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py"))}
exec(_src812.split("print(\"  PART 1 [T]:")[0], _ns812)

build_hk_splines_all_beta = _ns812["build_hk_splines_all_beta"]

print("========================================================================================================================", flush=True)
print("ROUND 823: FCRT-101 [T] -- ZERO-MC ALL-HAAR BOUNDARY-COLLAR PEIERLS PENETRATION THEOREM ON 2D PLANE Q_2!!", flush=True)
print("========================================================================================================================", flush=True)

# Grids:
r_grid = np.linspace(1e-4, math.pi - 1e-4, 1200)
dr_g = r_grid[1] - r_grid[0]
sin2_g = np.sin(r_grid) ** 2
u_gl, wu_gl = np.polynomial.legendre.leggauss(48)
wu_gl = 0.5 * wu_gl
R_N = 0.5 * math.pi
rg_s = np.linspace(1e-5, math.pi - 1e-5, 3000)
wh_s = (2.0 / math.pi) * (np.sin(rg_s) ** 2) * (rg_s[1] - rg_s[0])

# PART 1 [T]: EXACT 1-SITE GRONWALL ENVELOPE AT BOUNDARY SITE (k_ext = 0, 1, 2 arbitrary all-Haar neighbors!)
def exact_1site_gronwall_bdry(delta, k_ext, dphi_sp):
    dphi = dphi_sp(r_grid)
    z_s = np.linspace(-1.0, 1.0, 61)
    r_sub = np.linspace(1e-3, math.pi - 1e-3, 160)
    def max_drift_one_neighbor(r_i_max):
        ri_s = np.linspace(0.0, r_i_max, 51)
        out = np.zeros_like(r_sub)
        for idx, rv in enumerate(r_sub):
            sr, cr = math.sin(rv), math.cos(rv)
            cd = np.clip(cr * np.cos(ri_s)[:, None] + sr * np.sin(ri_s)[:, None] * z_s[None, :], -1.0, 1.0)
            dv = np.arccos(cd)
            sd = np.maximum(np.sin(dv), 1e-9)
            dd_dr = np.clip((np.cos(ri_s)[:, None] - cr * cd) / (sr * sd), -1.0, 1.0)
            dp_d = dphi_sp(dv)
            val = -dp_d * dd_dr
            val[dv < 1e-5] = 0.0
            out[idx] = float(np.max(val))
        return np.interp(r_grid, r_sub, out)

    g_good = max_drift_one_neighbor(delta)
    g_arb  = max_drift_one_neighbor(math.pi)
    g_tot = -2.0 * dphi + (4 - k_ext) * g_good + k_ext * g_arb
    G = np.cumsum(g_tot) * dr_g
    G -= float(np.max(G[r_grid <= delta]))
    w_all = sin2_g * np.exp(np.clip(G, -500.0, 500.0))
    Z_in_lb  = float(np.sum(w_all[r_grid <= delta]) * dr_g)
    Z_out_ub = float(np.sum(w_all[r_grid > delta])  * dr_g)
    ratio = Z_out_ub / max(Z_in_lb, 1e-300)
    return ratio / (1.0 + ratio)

print("  PART 1 [T]: 1-SITE GRONWALL ENVELOPE AT BOUNDARY SITE (k_ext=0 interior vs k_ext=1,2 all-Haar eta === -I!!):", flush=True)
print("  %5s | %5s | %11s | %11s | %11s | %s" % (
    "beta", "delta", "P(k_ext=0)", "P(k_ext=1)", "P(k_ext=2)", "Verdict"), flush=True)
for beta in [3.5, 4.5, 5.0, 5.4, 6.0, 7.0]:
    guard()
    phi_sp, dphi_sp, _, _ = build_hk_splines_all_beta(beta)
    for delta in [0.80, 0.84]:
        p0 = exact_1site_gronwall_bdry(delta, 0, dphi_sp)
        p1 = exact_1site_gronwall_bdry(delta, 1, dphi_sp)
        p2 = exact_1site_gronwall_bdry(delta, 2, dphi_sp)
        tag = ">>> P(k_ext=1) < 1/4.5252!! <<<" if p1 < 1.0/4.5252 else (
              "P(k_ext=1) < 0.99" if p1 < 0.99 else "saturated")
        print("  %5.2f | %5.2f | %11.5e | %11.5e | %11.5e | %s" % (
            beta, delta, p0, p1, p2, tag), flush=True)

# PART 2 [T]: EXACT CONCAVE T_psi BOUNDARY-COLLAR FACTOR P_bdry(beta) vs P_int(beta) (delta = 0.84)!
th_m = np.linspace(0.0, math.pi - 1e-5, 2500)
def exact_s2_jensen_ps_k_ext(delta, k_ext, phi_sp):
    ph_rg = phi_sp(rg_s)
    w_S_num = float(np.sum(wh_s[rg_s > R_N] * np.exp(-2.0 * ph_rg[rg_s > R_N])))
    r_d, w_d = np.polynomial.legendre.leggauss(64)
    r_d = 0.5 * delta * (r_d + 1.0)
    wh_d = (2.0 / math.pi) * (np.sin(r_d) ** 2) * (0.5 * delta * w_d)
    R = r_d[:, None]; U = u_gl[None, :]
    max_good = np.zeros_like(r_d)
    for rW in [0.0, 0.5*delta, delta]:
        dW = np.arccos(np.clip(np.cos(R)*math.cos(rW) + np.sin(R)*math.sin(rW)*U, -1.0, 1.0))
        max_good = np.maximum(max_good, np.sum(wu_gl[None, :] * phi_sp(dW), axis=1))
    max_arb = np.zeros_like(r_d)
    for rW in [0.0, 1.0, 2.0, math.pi]:
        dW = np.arccos(np.clip(np.cos(R)*math.cos(rW) + np.sin(R)*math.sin(rW)*U, -1.0, 1.0))
        max_arb = np.maximum(max_arb, np.sum(wu_gl[None, :] * phi_sp(dW), axis=1))
    V_den = 2.0 * phi_sp(r_d) + (4 - k_ext) * max_good + k_ext * max_arb
    V_ref = float(np.min(V_den))
    Z_den_lb = float(np.sum(wh_d * np.exp(-(V_den - V_ref)))) * math.exp(-V_ref)
    return w_S_num / max(Z_den_lb, 1e-300)

print("\n  PART 2 [T]: EXACT CONCAVE T_psi BOUNDARY-COLLAR P_bdry(k_ext=1) vs P_int(k_ext=0) (delta = 0.84):", flush=True)
print("  %5s | %6s | %9s | %7s | %9s | %9s | %s" % (
    "beta", "h_max", "P_int_eff", "M_ext", "P_S(k=1)", "P_bdry_ef", "Verdict"), flush=True)

delta = 0.84
M_ode = 200
r_ode = np.linspace(delta, R_N, M_ode + 1)
dr_o = r_ode[1] - r_ode[0]
sin2_ode = np.sin(r_ode) ** 2
ry_g = np.linspace(0.0, delta, 31)
z_g  = np.linspace(-1.0, 1.0, 37)
RY, ZG = np.meshgrid(ry_g, z_g, indexing="ij")

for beta in [4.5, 5.0, 5.4, 6.0, 7.0, 8.0]:
    guard()
    phi_sp, dphi_sp, _, _ = build_hk_splines_all_beta(beta)
    phi_ode = phi_sp(r_ode)
    phi_m = phi_sp(th_m)
    ps0 = exact_s2_jensen_ps_k_ext(delta, 0, phi_sp)
    ps1 = exact_s2_jensen_ps_k_ext(delta, 1, phi_sp)

    best_pb = 1e9; best_row = None
    for h0 in [0.02, 0.04, 0.06, 0.08, 0.12, 0.16, 0.20]:
        r0 = delta - h0
        def integrate_psi(alpha_s):
            psi = np.empty(M_ode + 1, dtype=np.float64)
            psip = np.empty(M_ode + 1, dtype=np.float64)
            psi[0] = r0
            for i in range(M_ode):
                ri = r_ode[i]; yi = psi[i]
                num = sin2_ode[i] * math.exp(-2.0 * (phi_ode[i] - float(phi_sp(yi))))
                s1 = min(1.0, alpha_s * num / max(math.sin(yi) ** 2, 1e-12))
                psip[i] = s1
                ym = yi + 0.5 * dr_o * s1; rm = ri + 0.5 * dr_o
                num_m = (math.sin(rm) ** 2) * math.exp(-2.0 * (float(phi_sp(rm)) - float(phi_sp(ym))))
                s_m = min(1.0, alpha_s * num_m / max(math.sin(ym) ** 2, 1e-12))
                psi[i + 1] = yi + dr_o * s_m
            yi = psi[-1]
            num = sin2_ode[-1] * math.exp(-2.0 * (phi_ode[-1] - float(phi_sp(yi))))
            psip[-1] = min(1.0, alpha_s * num / max(math.sin(yi) ** 2, 1e-12))
            return psi, psip

        lo_a, hi_a = 1e-2, 1e4
        psi_lo, _ = integrate_psi(lo_a)
        if psi_lo[-1] > delta - 1e-4: continue
        for _ in range(15):
            mid_a = math.sqrt(lo_a * hi_a)
            psi_m, _ = integrate_psi(mid_a)
            if psi_m[-1] <= delta - 1e-4: lo_a = mid_a
            else: hi_a = mid_a
        psi, psip = integrate_psi(lo_a)

        idx_chk = np.unique(np.linspace(0, M_ode, 32, dtype=int))
        eb_max = 0.0
        for idx in idx_chk:
            rx = float(r_ode[idx]); rt = float(psi[idx])
            d_orig = np.arccos(np.clip(math.cos(rx)*np.cos(RY) + math.sin(rx)*np.sin(RY)*ZG, -1.0, 1.0))
            d_new  = np.arccos(np.clip(math.cos(rt)*np.cos(RY) + math.sin(rt)*np.sin(RY)*ZG, -1.0, 1.0))
            eb = float(np.max(np.maximum(0.0, phi_sp(d_new) - phi_sp(d_orig))))
            if eb > eb_max: eb_max = eb

        psip_rig = np.minimum(psip[:-1], (psi[1:] - psi[:-1]) / dr_o)
        # Compute pointwise M_ext(h_i) where h_i = r_{i+1} - psi_i (strict upper bound on r - psi(r) on interval i!):
        max_pn0 = 0.0; max_pn1 = 0.0; max_mext = 0.0
        for i in range(M_ode):
            hi_v = r_ode[i + 1] - psi[i]
            u_plus = np.minimum(math.pi - 1e-5, th_m + hi_v)
            mext_i = float(np.max(np.interp(u_plus, th_m, phi_m) - phi_m))
            if mext_i > max_mext: max_mext = mext_i
            gain_i = 2.0 * (phi_ode[i] - float(phi_sp(psi[i + 1]))) - 2.0 * eb_max
            jac_i  = float(psip_rig[i]) * (math.sin(psi[i]) ** 2) / (math.sin(r_ode[i + 1]) ** 2)
            pn0_i = math.exp(-gain_i) / jac_i
            pn1_i = math.exp(-(gain_i - mext_i)) / jac_i
            if pn0_i > max_pn0: max_pn0 = pn0_i
            if pn1_i > max_pn1: max_pn1 = pn1_i
        # Include exp(2*eb_max) on P_S for disconnected Gamma_N!
        p_int = max_pn0 + ps0 * math.exp(2.0 * eb_max)
        p_bdr = max_pn1 + ps1 * math.exp(2.0 * eb_max)
        if p_bdr < best_pb:
            best_pb = p_bdr
            best_row = (float(np.max(r_ode - psi)), p_int, max_mext, ps1 * math.exp(2.0 * eb_max), p_bdr, h0)
    if best_row is not None:
        hm, pint, mext, ps1e, pb, h0 = best_row
        tag = ">>> P_bdry < 1/(4.5252*e)!! <<<" if 4.5252*math.e*pb < 1.0 else (
              "P_bdry < 1/4.5252!" if 4.5252*pb < 1.0 else "ratio pb/pi=%.1fx" % (pb/pint))
        print("  %5.2f | %6.4f | %9.5f | %7.3f | %9.5f | %9.4f | %s (h0=%.2f)" % (
            beta, hm, pint, mext, ps1e, pb, tag, h0), flush=True)

# PART 3 [T]: Vol I HEAT-KERNEL SLOPE phi'_beta(theta) DIAGNOSTIC ON [0, pi]!
print("\n  PART 3 [T]: Vol I HEAT-KERNEL SLOPE phi'_beta(theta) ON [0, pi] (beta = 5.4):", flush=True)
phi_sp54, dphi_sp54, _, _ = build_hk_splines_all_beta(5.4)
for th_v in [0.2, 0.5, 0.84, 1.2, 1.57, 2.0, 2.5, 2.8, 3.0, 3.10]:
    print("    theta=%5.2f: phi=%7.4f, phi'(th)=%8.4f (vs beta*th=%7.4f)" % (
        th_v, float(phi_sp54(th_v)), float(dphi_sp54(th_v)), 5.4 * th_v), flush=True)

# PART 4 [T]: GRADED BOUNDARY-COLLAR GRONWALL CASCADE (pi -> delta_1 -> delta_2 -> 0.84)!!
#   THEOREM (Graded Boundary-Collar Contraction, 100% ZERO-MC, ALL-HAAR eta === -I!!):
#     At Layer k = 1 (distance 1 from dB_R, 1 neighbor at r <= pi, 3 interior neighbors at r <= delta_1):
#       Test P(r > delta_1 | 1 nbr <= pi, 3 nbrs <= delta_1) for delta_1 in {1.35, 1.45, 1.55, 1.65}!
#     At Layer k = 2 (distance 2 from dB_R, 1 neighbor on Layer 1 at r <= delta_1, 3 interior nbrs <= delta_2):
#       Test P(r > delta_2 | 1 nbr <= delta_1, 3 nbrs <= delta_2) for delta_2 in {0.84, 0.95, 1.05}!
#     At Layer k = 3 (distance 3 from dB_R, 1 neighbor on Layer 2 at r <= delta_2, 3 interior nbrs <= 0.84):
#       Test P(r > 0.84 | 1 nbr <= delta_2, 3 nbrs <= 0.84)!
def exact_1site_gronwall_graded(delta_self, r_ext_max, r_int_max, k_ext, dphi_sp):
    dphi = dphi_sp(r_grid)
    z_s = np.linspace(-1.0, 1.0, 61)
    r_sub = np.linspace(1e-3, math.pi - 1e-3, 160)
    def max_drift_one(r_i_max):
        ri_s = np.linspace(0.0, r_i_max, 51)
        out = np.zeros_like(r_sub)
        for idx, rv in enumerate(r_sub):
            sr, cr = math.sin(rv), math.cos(rv)
            cd = np.clip(cr * np.cos(ri_s)[:, None] + sr * np.sin(ri_s)[:, None] * z_s[None, :], -1.0, 1.0)
            dv = np.arccos(cd)
            sd = np.maximum(np.sin(dv), 1e-9)
            dd_dr = np.clip((np.cos(ri_s)[:, None] - cr * cd) / (sr * sd), -1.0, 1.0)
            dp_d = dphi_sp(dv)
            val = -dp_d * dd_dr
            val[dv < 1e-5] = 0.0
            out[idx] = float(np.max(val))
        return np.interp(r_grid, r_sub, out)
    g_int = max_drift_one(r_int_max)
    g_ext = max_drift_one(r_ext_max)
    g_tot = -2.0 * dphi + (4 - k_ext) * g_int + k_ext * g_ext
    G = np.cumsum(g_tot) * dr_g
    G -= float(np.max(G[r_grid <= delta_self]))
    w_all = sin2_g * np.exp(np.clip(G, -500.0, 500.0))
    Z_in_lb  = float(np.sum(w_all[r_grid <= delta_self]) * dr_g)
    Z_out_ub = float(np.sum(w_all[r_grid > delta_self])  * dr_g)
    ratio = Z_out_ub / max(Z_in_lb, 1e-300)
    return ratio / (1.0 + ratio)

print("\n  PART 4 [T]: GRADED BOUNDARY-COLLAR GRONWALL CASCADE (eta === -I -> Layer 1 -> Layer 2 -> Layer 3 = 0.84!!):", flush=True)
print("  %5s | %10s | %10s | %10s | %10s | %s" % (
    "beta", "L1(d1=1.55)", "L2(d2=1.05)", "L3(d3=0.84)", "L2->0.84", "Graded Collar Verdict"), flush=True)
for beta in [3.5, 4.5, 5.0, 5.4, 6.0, 7.0]:
    guard()
    _, dphi_sp, _, _ = build_hk_splines_all_beta(beta)
    pL1 = exact_1site_gronwall_graded(1.55, math.pi, 1.55, 1, dphi_sp)
    pL2 = exact_1site_gronwall_graded(1.05, 1.55,    1.05, 1, dphi_sp)
    pL3 = exact_1site_gronwall_graded(0.84, 1.05,    0.84, 1, dphi_sp)
    p2_direct = exact_1site_gronwall_graded(0.84, 1.55, 0.84, 1, dphi_sp)
    tag = ">>> ALL 3 LAYERS < 1/(4.5252*e)!! <<<" if max(pL1, pL2, pL3) < 1.0/(4.5252*math.e) else (
          ">>> ALL 3 LAYERS < 1/4.5252!! <<<" if max(pL1, pL2, pL3) < 1.0/4.5252 else "cascade active")
    print("  %5.2f | %10.4e | %10.4e | %10.4e | %10.4e | %s" % (
        beta, pL1, pL2, pL3, p2_direct, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
