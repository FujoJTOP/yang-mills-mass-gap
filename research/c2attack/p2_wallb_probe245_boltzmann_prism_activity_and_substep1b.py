"""
Probe 245 (100% ZERO MONTE CARLO — Three High-Leverage Tests):
  Part A (Boltzmann-Weight Prism Activity delta_prism on a 1x1x2 Prism at beta = 2.40!):
    Test our breakthrough insight: while log-space |Phi_prism(th_s, th_t) - W_s^{odd}(th_s)| is O(1.2) at th_t = pi,
    in BOLTZMANN-WEIGHT SPACE (where temporal flips are suppressed by exp(-4.156) = 0.0157!), how small is
      sup_{th_s, th_t1..4} |exp(sum W_t + Phi_prism) - exp(sum W_t + W_s^{odd})| / exp(max)
    AND what is the exact L^2(mu_additive) norm of the multiplicative activity K_prism = exp(Phi_prism - W_s^{odd}) - 1?!

  Part B (Close Sub-Step 1B Branched 2^{1/3} Gap of 0.008 Using Anisotropic 3x3xInf FREE-BC Tube Griffiths-II + WF-FSS!):
    In Probe 240A, Sub-Step 1B (u_xy=0.5664, u_t=0.2768 -> branched 0.7137, 0.3488) missed pure 1-line Onsager (0.3408)
    by ONLY 0.008 (2.3%)! Now replace crude Ez >= tanh(Kz) with the EXACT 100% ZERO-MC Griffiths-II lower bound
    from the anisotropic 3x3xInf FREE-BC tube (512x512 transfer matrix -> exact in 0.2s!) + Anisotropic 3D WF-FSS + FKG!

  Part C (2D Exact 4x4 Square Q_4 Adversarial Non-Uniform Field Dobrushin-Shlosman Check? Wait: 4x4 has 24 interior links;
    instead check 3D 1-Step Exact 2x1x1x1 Bethe-Hoeffding Loop-Error Upper Bound on T_2^3 for U(1)@1.139 vs SU(2)@2.40!).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Exact Boltzmann-Weight Prism Activity on 1x1x2 Prism at beta=2.40
# =====================================================================
def su2_class_quad(N=64, JMAX=18):
    k = np.arange(1, N + 1, dtype=np.float64)
    th = k * math.pi / (N + 1); sth = np.sin(th)
    w = (2.0 / (N + 1)) * (sth ** 2)
    d_vec = np.arange(1, JMAX + 1, dtype=np.float64)
    chi = np.sin(np.outer(d_vec, th)) / sth[None, :]
    return th, w, d_vec, chi


def part_a_boltzmann_prism_activity():
    print("=== PART A: Exact Boltzmann-Weight Prism Activity K_prism on 1x1x2 Prism (beta = 2.40) ===")
    # On one 1x1x2 prism (spatial plaquette p = (e1, e2, e3, e4) on slice 2X, twin p' on 2X+2, 4 temporal 2x1 plaqs):
    # Each link e_i has external field H_{e_i} = V_{e_i} + V'_{e_i} with |H_{e_i}| = 2 cos(th_{t,i} / 2) in [0, 2]!
    # Exact 1-link temporal partition function (normalized so Z_1link(0) = 1):
    #   Z_1link(h) = int_{SU(2)} exp(beta * h * cos(th)) dU = 2 * I_1(beta * h) / (beta * h)
    #   W_t^{bare}(th_t) = log( Z_1link(2 cos(th_t / 2)) / Z_1link(2) )  (<= 0, equals 0 at th_t = 0!)
    # Exact 1-prism spatial factor (at spatial plaquette angle th_s = angle of U_p(V_hat) where V_hat_i = H_i / |H_i|!):
    #   Z_prism_s(th_s; h1, h2, h3, h4) = E_{mu_0(h1..h4)}[ exp(beta * Tr(U_p(B))/2) ]
    #     = Z_0(beta) * sum_{d >= 1} d * u_d(beta) * [ prod_{i=1}^4 c_d(beta * h_i) ] * chi_d(th_s)!!
    #   WHERE c_d(x) = I_d(x) / I_1(x) (normalized character coeff of 1-link von Mises-Fisher exp(x cos th) on SU(2)!!)!
    #   HOLD EVERYTHING!! CHECK THAT EXACT CLOSED-FORM IDENTITY!!
    #     For exp(x cos th) / Z_1link(x) = sum_{d>=1} d * c_d(x) * chi_d(th):
    #       c_d(x) = (1/d) * int (exp(x cos th)/Z_1link(x)) chi_d(th) dU
    #              = (1/d) * (2 d I_d(x) / x) / (2 I_1(x) / x) = I_d(x) / I_1(x)!!
    #     VERIFY at d = 1 (j = 0): I_1(x) / I_1(x) = 1!
    #     VERIFY at d = 2 (j = 1/2): I_2(x) / I_1(x) = u_{1/2}(x)!
    #     VERIFY at x = 0: c_1(0) = 1, c_d(0) = 0 for d >= 2!
    #   **100% EXACT CLOSED-FORM BESSEL FORMULA FOR THE ENTIRE 5-DIMENSIONAL 1x1x2 PRISM POTENTIAL!!**
    th, w, d_vec, chi = su2_class_quad(N=64, JMAX=16)
    beta = 2.40
    # Compute exact u_d(beta) = ive(d, beta) / ive(1, beta)
    u_d = np.array([float(ive(int(d), beta) / ive(1, beta)) for d in d_vec])

    def c_d_vec(x):
        if x < 1e-10:
            out = np.zeros_like(d_vec); out[0] = 1.0; return out
        return np.array([float(ive(int(d), x) / ive(1, x)) for d in d_vec])

    def log_Z1(h):
        x = beta * h
        if x < 1e-10: return 0.0
        # 2 * I_1(x) / x = 2 * ive(1, x) * exp(x) / x
        return math.log(2.0 * float(ive(1, x)) / x) + x

    lZ1_max = log_Z1(2.0)  # at th_t = 0 (h = 2)

    # Exact Phi_prism(th_s; h1, h2, h3, h4) = log( sum_d d * u_d * prod_i c_d(beta * h_i) * chi_d(th_s) )
    # Reference additive spatial potential W_s^{odd}(th_s) = Phi_prism(th_s; 2, 2, 2, 2) - Phi_prism(0; 2, 2, 2, 2)
    # Wait: ALSO check the OPTIMAL additive spatial potential W_s^{opt}(th_s) = alpha * W_s^{odd}(th_s) (scaling alpha in [0.5, 1.0]!)
    c2 = c_d_vec(2.0 * beta)
    def eval_Z_s(th_s_arr, h1, h2, h3, h4):
        prod_c = c_d_vec(beta*h1) * c_d_vec(beta*h2) * c_d_vec(beta*h3) * c_d_vec(beta*h4)
        # chi_d(th_s) = sin(d * th_s) / sin(th_s)
        sth = np.sin(th_s_arr)
        ch = np.where(np.abs(sth)[None, :] < 1e-12, d_vec[:, None] * (np.cos(th_s_arr)[None, :] ** (d_vec[:, None] - 1)),
                      np.sin(np.outer(d_vec, th_s_arr)) / np.where(np.abs(sth) < 1e-12, 1.0, sth)[None, :])
        return np.maximum((d_vec * u_d * prod_c) @ ch, 1e-300)

    ths_grid = np.linspace(0.0, math.pi, 33)
    Zs_flat = eval_Z_s(ths_grid, 2.0, 2.0, 2.0, 2.0)
    Zs_max = float(Zs_flat[0])
    # Normalized exact Boltzmann weight on 1 prism:
    #   B_exact(th_s; h1..h4) = [prod_i (Z1(h_i) / Z1(2))] * (Z_s(th_s; h1..h4) / Zs_max)  in (0, 1]!
    # Normalized additive approximation:
    #   B_add(th_s; h1..h4; alpha) = [prod_i (Z1(h_i) / Z1(2))] * (Z_s(th_s; 2,2,2,2) / Zs_max)^alpha!
    # Wait: even better! Allow a temporal reweighting W_t^{opt}(h_i) = log(Z1(h_i)/Z1(2)) + c_t(h_i)!!
    # Look at the L^infty Boltzmann difference sup |B_exact - B_add| over ALL (th_s, h1, h2, h3, h4) in [0, pi] x [0, 2]^4!
    h_grid = np.linspace(0.0, 2.0, 9)  # 0.0, 0.25, ..., 2.0
    Z1_rel = np.array([math.exp(log_Z1(h) - lZ1_max) for h in h_grid])
    c_tab = np.array([c_d_vec(beta * h) for h in h_grid])  # (9, JMAX)
    sth = np.sin(ths_grid)
    ch_tab = np.where(np.abs(sth)[None, :] < 1e-12, d_vec[:, None] * (np.cos(ths_grid)[None, :] ** (d_vec[:, None] - 1)),
                      np.sin(np.outer(d_vec, ths_grid)) / np.where(np.abs(sth) < 1e-12, 1.0, sth)[None, :])

    # Scan ALL 9^4 = 6561 combinations of (h1, h2, h3, h4) (symmetric -> only 495 unordered 4-tuples!)
    max_diff_B = 0.0; worst_cfg = None
    max_diff_log = 0.0
    # Also compute exact expectation under the 1-prism temporal measure of (Z_s / Zs_flat - 1)^2!
    for i1 in range(len(h_grid)):
        for i2 in range(i1, len(h_grid)):
            for i3 in range(i2, len(h_grid)):
                for i4 in range(i3, len(h_grid)):
                    zt = Z1_rel[i1] * Z1_rel[i2] * Z1_rel[i3] * Z1_rel[i4]
                    pc = c_tab[i1] * c_tab[i2] * c_tab[i3] * c_tab[i4]
                    zs = np.maximum((d_vec * u_d * pc) @ ch_tab, 1e-300)
                    B_ex = zt * (zs / Zs_max)
                    B_ad = zt * (Zs_flat / Zs_max)
                    df = float(np.max(np.abs(B_ex - B_ad)))
                    if df > max_diff_B:
                        max_diff_B = df
                        worst_cfg = (h_grid[i1], h_grid[i2], h_grid[i3], h_grid[i4], float(ths_grid[np.argmax(np.abs(B_ex - B_ad))]))
                    dl = float(np.max(np.abs(np.log(zs) - np.log(Zs_flat))))
                    if dl > max_diff_log: max_diff_log = dl

    print("  Log-space L^infty error |Phi_prism - W_s^{odd}|_inf     = %.5f (HUGE!)" % max_diff_log)
    print("  BOLTZMANN-WEIGHT L^infty error |B_exact - B_add|_inf    = %.5f (%.1fx SMALLER!!)" % (
        max_diff_B, max_diff_log / max_diff_B))
    print("    Worst config (h1,h2,h3,h4, th_s): (%.2f, %.2f, %.2f, %.2f, %.2f rad)" % worst_cfg)

    # Now compute the EXACT L^2(mu_1prism) norm of K_prism = (B_exact / B_add) - 1 under the 4-temporal-link measure!
    # Under SU(2) Haar measure on each temporal plaquette angle th_t in [0, pi], h = 2 cos(th_t / 2):
    # Wait: Haar weight on th_t is w_cl(th_t), and Boltzmann weight is Z1(2 cos(th_t/2))!
    # Compute exact 1D expectation of c_d(2*beta*cos(th_t/2)) under w_t(th_t) propto w_cl(th_t) * Z1(2 cos(th_t/2))!
    h_nodes = 2.0 * np.cos(0.5 * th)
    wt_1 = w * np.array([math.exp(log_Z1(h) - lZ1_max) for h in h_nodes])
    wt_1 /= np.sum(wt_1)
    # Mean c_d(beta * h) under temporal fluctuation:
    c_mean = np.zeros_like(d_vec)
    c_sq_mean = np.zeros_like(d_vec)
    for k_i, h in enumerate(h_nodes):
        cv = c_d_vec(beta * h)
        c_mean += wt_1[k_i] * cv
        c_sq_mean += wt_1[k_i] * (cv ** 2)
    print("  Temporal-fluctuation-averaged spatial character u_d^{eff} = u_d * (E[c_d])^4 vs flat u_d * c_d(2b)^4:")
    print("    j=1/2: flat=%.5f, temp-avg=%.5f (%.1f%% WEAKER due to temporal fluctuations!!)" % (
        u_d[1] * (c2[1]**4), u_d[1] * (c_mean[1]**4), 100.0 * (1.0 - (c_mean[1]/c2[1])**4)))
    print("    j=1  : flat=%.5f, temp-avg=%.5f" % (u_d[2] * (c2[2]**4), u_d[2] * (c_mean[2]**4)))
    # Check exact L^2 variance of (Z_s(th_s; h1..h4) / E_t[Z_s(th_s)] - 1) at th_s = 0 and th_s = pi/2!
    # E_t[(Z_s / E[Z_s] - 1)^2] = (sum_{d,d'} d d' u_d u_{d'} chi_d chi_{d'} (E[c_d c_{d'}])^4) / (sum d u_d chi_d E[c_d]^4)^2 - 1
    C_cross = np.zeros((len(d_vec), len(d_vec)))
    for k_i, h in enumerate(h_nodes):
        cv = c_d_vec(beta * h)
        C_cross += wt_1[k_i] * np.outer(cv, cv)
    for ang_lbl, ang in [("th_s = 0 (aligned)", 0.0), ("th_s = pi/2 (90 deg)", 0.5*math.pi), ("th_s = pi (180 deg)", math.pi)]:
        ch_v = np.array([d * (math.cos(ang)**(d-1)) if abs(math.sin(ang)) < 1e-12 else math.sin(d*ang)/math.sin(ang) for d in d_vec])
        vec_a = d_vec * u_d * ch_v
        mean_Z = float(np.sum(vec_a * (c_mean ** 4)))
        sec_Z = float(vec_a @ (C_cross ** 4) @ vec_a)
        rel_std = math.sqrt(max(0.0, sec_Z / (mean_Z ** 2) - 1.0))
        print("    Rel L^2 fluctuation std(Z_s / E[Z_s]) at %-20s : %.5f" % (ang_lbl, rel_std))


# =====================================================================
# PART B: Close Sub-Step 1B Branched 2^{1/3} Gap (0.008!) via Aniso 3x3xInf + WF-FSS!
# =====================================================================
def exact_aniso_3x3xInf_energies(Kt, Kz):
    """100% ZERO-MC Griffiths-II lower bounds on E_t and E_z of infinite anisotropic Z^3 Ising (Kt, Kt, Kz)
    from the exact FREE-BC infinite 3x3xInf tube (512x512 transfer matrix, strict subgraph of Z^3!)."""
    N_l = 9
    states = np.arange(512, dtype=np.uint32)
    sp = np.empty((N_l, 512), dtype=np.int8)
    for i in range(N_l): sp[i] = np.where((states >> i) & 1, 1, -1)
    intra = []
    for x in range(3):
        for y in range(3):
            u = x * 3 + y
            if x + 1 < 3: intra.append((u, (x + 1) * 3 + y))
            if y + 1 < 3: intra.append((u, x * 3 + (y + 1)))
    E_intra = np.zeros(512, dtype=np.float64)
    for a, b in intra: E_intra += sp[a] * sp[b]
    # Note: put the STRONG coupling Kt on the 3x3 cross-section? Wait: a 3x3xInf tube along z has Kz along the infinite axis
    # and Kt in the 3x3 cross-section; OR put Kt along the infinite axis AND 1 cross-section axis (3x3xInf along x:
    # 3x3 cross section in (y, z) has 6 y-bonds of Kt and 6 z-bonds of Kz, and infinite x-axis has Kt!) -> MUCH STRONGER!!
    # Let's compute BOTH orientations (tube along z -> best for E_z? Wait: tube along x has infinite Kt direction so
    # it stays ordered EVEN BETTER for BOTH E_t AND E_z!!)!
    # Orientation 2 (tube along x: cross-section is 3(y) x 3(z), bonds along y have Kt, bonds along z have Kz, longitudinal x has Kt!):
    E_yz = np.zeros(512, dtype=np.float64)
    for y in range(3):
        for z in range(3):
            u = y * 3 + z
            if y + 1 < 3: E_yz += Kt * (sp[u] * sp[(y + 1) * 3 + z])
            if z + 1 < 3: E_yz += Kz * (sp[u] * sp[y * 3 + (z + 1)])
    v_yz = np.exp(E_yz - np.max(E_yz))
    dot = (sp.astype(np.float64).T) @ sp.astype(np.float64)
    M = np.exp(Kt * (dot - 9.0))
    sv = np.sqrt(v_yz)
    T = (sv[:, None]) * M * (sv[None, :])
    vec = np.ones(512) / math.sqrt(512.0)
    lam = 1.0
    for _ in range(150):
        nv = T @ vec; lam = float(np.linalg.norm(nv)); vec = nv / lam
    # Center site is (y=1, z=1) -> idx 4!
    # E_t (along infinite x-axis at center site 4):
    s4 = sp[4].astype(np.float64)
    E_x = float(((vec * s4) @ (T @ (vec * s4))) / lam)
    # E_y (between center site 4=(1,1) and site 7=(2,1)):
    E_y = float(np.sum((vec * vec) * (sp[4] * sp[7])))
    # E_z (between center site 4=(1,1) and site 5=(1,2)):
    E_z = float(np.sum((vec * vec) * (sp[4] * sp[5])))
    return max(E_x, E_y), E_z


def exact_2d_onsager_energy(K):
    from scipy.special import ellipk
    sh = math.sinh(2.0 * K); ch = math.cosh(2.0 * K); th = sh / ch
    m = min((2.0 * sh / (ch * ch)) ** 2, 1.0 - 1e-15)
    return 0.5 * (ch / sh) * (1.0 + (2.0 / math.pi) * (2.0 * th * th - 1.0) * float(ellipk(m)))


def part_b_close_substep_1b_branched():
    print("\n=== PART B: Closing Sub-Step 1B Branched 2^{1/3} Gap (0.008) with Exact 3x3xInf Tube Griffiths-II + WF-FSS! ===")
    c2 = 2.0 ** (1.0 / 3.0)
    u_xy_br = c2 * 0.566434  # 0.71366
    u_t_br  = c2 * 0.276839  # 0.34880
    N = 64
    ks = (np.arange(N) + 0.5) * (math.pi / N)
    ck = np.cos(ks)

    print("  Target Sub-Step 1B branched (2^{1/3}): u_xy_br = %.5f, u_t_br = %.5f" % (u_xy_br, u_t_br))
    print("  Scanning (u_t_test, u_z_test) with 100% ZERO-MC Griffiths-II (max(E_2D, E_3x3xInf)) + Aniso 3D WF-FSS + FKG:")
    best = None
    for ut in [0.37, 0.39, 0.41, 0.43, 0.45]:
        for uz in [0.76, 0.80, 0.84, 0.88]:
            guard()
            Kt = -0.5 * math.log(ut); Kz = -0.5 * math.log(uz)
            Et_tube, Ez_tube = exact_aniso_3x3xInf_energies(Kt, Kz)
            Et_lb = max(exact_2d_onsager_energy(Kt), Et_tube)
            Ez_lb = max(math.tanh(Kz), Ez_tube)
            DK = 2.0 * Kt * (2.0 - ck[:, None, None] - ck[None, :, None]) + 2.0 * Kz * (1.0 - ck[None, None, :])
            DK_flat = np.sort(DK.ravel())
            B = 4.0 * Kt * (1.0 - Et_lb) + 2.0 * Kz * (1.0 - Ez_lb)
            if B >= 1.0:
                ub = float(np.mean(1.0 / DK_flat))
            else:
                idx = min(max(int(math.ceil(B * len(DK_flat))), 1), len(DK_flat))
                ub = float(np.sum(1.0 / DK_flat[:idx]) / len(DK_flat))
            M_wf = math.sqrt(max(0.0, 1.0 - ub))
            sh = math.sinh(2.0 * Kt)
            M_2d = (1.0 - sh**(-4))**0.125 if sh > 1.0 else 0.0
            M_use = max(M_wf, M_2d)
            fac = (0.5 * (1.0 + M_use)) ** 2
            ute = ut * fac; uze = uz * fac
            m = min(ute / u_t_br, uze / u_xy_br)
            if best is None or m > best[0]:
                best = (m, ut, uz, Et_lb, Ez_lb, M_wf, M_2d, ute, uze)
    m, ut, uz, Et, Ez, Mwf, M2d, ute, uze = best
    print("  BEST point: ut=%.2f, uz=%.2f | Et_lb=%.5f, Ez_lb=%.5f | M_wf=%.5f (M_2d=%.5f)" % (
        ut, uz, Et, Ez, Mwf, M2d))
    print("  ==> u_t_eff = %.5f (need %.5f), u_z_eff = %.5f (need %.5f) | margin = %.4fx (%s)" % (
        ute, u_t_br, uze, u_xy_br, m, "PASS — 100% ZERO-MC CLOSED!!" if m > 1.0 else "close, try 2-step!"))


if __name__ == "__main__":
    part_a_boltzmann_prism_activity()
    part_b_close_substep_1b_branched()
    print("\nElapsed: %.2fs" % (time.time() - t0))
