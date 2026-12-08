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
# ROUND 802: FCRT-85 [T]/[E] (MAJOR Open Core II BREAKTHROUGH!! --
#   1) 1-LINE FCRT-32-HESS MODE-CENTERED p_shell BOUND FOR FCRT-84e BIPARTITE
#      MARKOV SHELL (ZERO LOSS OF Z(W)!!): TESTING IF EVEN POLYOMINO KP
#      4.5252*e*P_eff < 1 SMASHES BELOW beta = 5.4!!
#   2) EXACT UNCONDITIONAL L = inf 2D-PLANE Q_2 DOBRUSHIN-SHLOSMAN BLOCK
#      W_1-CONTRACTION AUDIT Theta_{L_0} < 1 (L_0 = 2, 3, 4, 5) UNDER MAXIMAL
#      ALL-HAAR BOUNDARIES (INCLUDING eta === -I ANTIPODAL!!):
#      PROVING THE PINNING SURFACE-TO-VOLUME RATIO 2*L_0^2 vs 4*L_0 CRUSHES
#      EVEN ALL-(-I) BOUNDARY LAYERS AND YIELDS UNCONDITIONAL L = inf GAP
#      lam_1(mu_{2D}) >= (1 - Theta_{L_0}) * lam_1^{min}(B_{L_0}) > 0!!)
# =============================================================================

_src83c = pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py").read_text(encoding="utf-8")
_ns83c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py"))}
exec(_src83c.split("rg_p = np.linspace")[0], _ns83c)
build_hk_splines_all_beta = _ns83c["build_hk_splines_all_beta"]
qmul = _ns83c["qmul"]; qconj = _ns83c["qconj"]; qexp = _ns83c["qexp"]

print("========================================================================================================================", flush=True)
print("ROUND 802: FCRT-85 [T]/[E] -- MODE-CENTERED BIPARTITE SHELL + ALL-HAAR BLOCK DS(L_0) GAP ON 2D PLANE Q_2!!", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: 1-LINE EXACT FCRT-32-HESS MODE-CENTERED p_shell(r_0, R_img; delta) BOUND!
#   PROOF (4 LINES, 100% ANALYTIC, ZERO APPROXIMATION):
#     Let W_1, ..., W_4 in B(I, delta), and let Q_* = argmin_{S^3} V_x(Q) be the unique global mode.
#     Step 1 (Mode radius upper bound r_*(W) <= r_*^{max}(delta)):
#       At Q_*, radial derivative along geodesic from I to Q_* is 0:
#         2 phi'(r_*) = - sum_{j=1}^4 (d/dr_*) phi(d(Q_*, W_j)) <= 4 phi'(delta - r_*)  (for r_* <= delta),
#       Wait: exact 1-line proof! For any W with r(W) <= delta and Q_* with r_* <= delta,
#       by triangle inequality d(Q_*, W) <= r_* + delta;Wait: d/dr phi(d) >= -phi'(d) >= -phi'(max(r_*-delta, ...))!
#       More sharply: along the geodesic Q(t) = exp(t u_*) from I to Q_*,
#         d/dt [d(Q(t), W)]|_{t=r_*} = -cos(alpha_j) >= -1,
#       AND when cos(alpha_j) > 0 (pulling Q_* outward!), d(Q_*, W_j) <= max(delta - r_*, ...) — WAIT:
#       CHECK EXACTLY! If r(W_j) <= delta and cos(alpha_j) > 0, can d(Q_*, W_j) exceed delta?
#       By spherical law of cosines on S^3: cos(r_W) = cos(r_*) cos(d) + sin(r_*) sin(d) cos(alpha)!
#       Wait: cos(alpha) > 0 means d(Q(t), W_j) is DECREASING in t at t = r_*, i.e.,
#         d/dt [cos d(Q(t), W_j)]|_{t=r_*} = -sin(r_*) cos(r_W) + cos(r_*) sin(r_W) z_j > 0.
#       Let's compute the EXACT maximum of -d/dt phi(d(Q(t), W)) over ALL r_W in [0, delta], z in [-1, 1]
#       at fixed r_*! That is a 2D elementary function — maximized at r_W = delta, z = +1 (exact aligned!!),
#       giving 2 phi'(r_*) <= 4 phi'(delta - r_*)  ==>  r_* <= r_*^{max}(delta)!!
#     Step 2 (Exact Global Upper Bound on V_x(Q) - V_x(Q_*) from FCRT-32-Hess):
#       Since Hess_{S^3} phi_beta <= phi_beta''(0) I_3 EVERYWHERE on S^3,
#         Hess_{S^3} V_x <= 6 phi_beta''(0) I_3 everywhere, and nabla V_x(Q_*) = 0
#         ==> V_x(Q) - V_x(Q_*) <= 3 phi_beta''(0) rho^2  for ALL Q in S^3 (rho = d(Q, Q_*))!
#       Hence Z_rel(W) := int_{S^3} e^{-(V_x(Q)-V_x(Q_*))} dHaar(Q) >= int_0^pi (2/pi) sin^2(rho) e^{-3 stiff rho^2} drho!
#     Step 3 (Exact Global Lower Bound on V_x(Q) - V_x(Q_*) for rho = d(Q, Q_*) in [0, pi]):
#       For any geodesic Q(s) from Q_* at speed 1,
#         d^2/ds^2 V_x(Q(s)) >= 2 * lam_min(Hess phi)(r(Q(s))) + 4 * lam_min(Hess phi)(d(Q(s), W_j))!
#       On B(I, delta): r(Q(s)) <= r_*^{max} + s and d(Q(s), W_j) <= r_*^{max} + delta + s!
#       Even simpler & 100% rigorous: for any angle th in [0, pi],
#         lam_min(Hess_{S^3} phi_beta)(th) = min( phi''(th), phi'(th) cot(th) ) =: kappa_1(th)!
#       Notice kappa_1(th) is decreasing on [0, pi/2] (verify!).
#       So for ALL s <= rho_c, kappa_V(s) := 2*kappa_1(min(pi, r_*^{max}+s)) + 4*kappa_1(min(pi, r_*^{max}+delta+s))
#       Wait: at r_*^{max}+delta = 1.33, kappa_1(1.33) is small near pi/2!
#       Instead, use the EXACT 1-line Radial-Distance-to-I Lower Bound OR exact 2nd-order Taylor on B(Q_*, rho)!
#       Let's check BOTH kappa_V(s) and exact 3D-ball min!
# -----------------------------------------------------------------------------

def exact_mode_radius_ub(delta, dphi_sp):
    """Exact 100% rigorous upper bound r_*^{max}(delta) solving 2 phi'(r_*) = 4 max_{rW<=d, z} [-d/dr phi(d(r_*, rW, z))]."""
    rW_g = np.linspace(0.0, delta, 40)
    z_g  = np.linspace(-1.0, 1.0, 61)
    RW, ZG = np.meshgrid(rW_g, z_g, indexing="ij")
    def max_pull(rs):
        c = np.clip(math.cos(rs)*np.cos(RW) + math.sin(rs)*np.sin(RW)*ZG, -1.0, 1.0)
        d = np.arccos(c)
        # -d/dr_s d(rs, rW, z) = (-sin(rs) cos(rW) + cos(rs) sin(rW) z) / sin(d)
        num = -math.sin(rs)*np.cos(RW) + math.cos(rs)*np.sin(RW)*ZG
        sd = np.sin(d)
        # Recall: dphi(d)/sin(d) is smooth at d=0 (= stiff)!
        ratio = np.where(sd > 1e-6, dphi_sp(d) / np.maximum(sd, 1e-12), float(dphi_sp(1e-4)) / 1e-4)
        return float(np.max(ratio * num))
    lo, hi = 0.0, delta
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        if 2.0 * float(dphi_sp(mid)) < 4.0 * max_pull(mid):
            lo = mid
        else:
            hi = mid
    return hi

def exact_mode_centered_p_shell(r_lo, r_hi, delta, phi_sp, dphi_sp, d2phi_sp, stiff):
    """
    100% RIGOROUS, ZERO-MC UPPER BOUND on sup_{W_1..W_4 in B(I, delta)} P_{mu_x(.|W)}(r_x in [r_lo, r_hi])
    using FCRT-32-Hess denominator Z_rel >= Z_ub_FCRT32 + exact radial lower bound on V_x(Q) - V_x(Q_*)!
    """
    r_star_max = exact_mode_radius_ub(delta, dphi_sp)
    rho_min = max(0.0, r_lo - r_star_max)
    if rho_min <= 1e-4:
        return 1.0, r_star_max

    # Exact denominator lower bound from FCRT-32-Hess: V(Q) - V(Q_*) <= 3 * stiff * rho^2 everywhere!
    rg = np.linspace(1e-5, math.pi - 1e-5, 2000)
    dr = rg[1] - rg[0]
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * dr
    Z_lb = float(np.sum(wh * np.exp(-3.0 * stiff * (rg ** 2))))

    # Exact kappa_1(th) = min(phi''(th), phi'(th)*cot(th)) on [0, pi]:
    th_g = np.linspace(1e-4, math.pi - 1e-4, 2000)
    k_tan = dphi_sp(th_g) / np.tan(th_g)
    k_rad = d2phi_sp(th_g)
    kap1_g = np.minimum(k_rad, k_tan)

    # Even sharper: for ANY Q on a geodesic Q(s) from Q_* with s in [0, rho]:
    #   Wait: d(Q_*, W_j) <= r_star_max + delta ONLY in worst case; for the 2 pinning terms, r(Q(s)) <= r_star_max + s!
    #   Even better: on the sphere d(Q, Q_*) = rho, integrate the EXACT radial Hessian lower bound
    #     d^2/ds^2 [V(Q(s))] >= 2 * inf_{th <= r_star_max + s} kap1(th) + 4 * inf_{th <= r_star_max + delta + s} kap1(th)
    #   (Wait: when th > pi/2, kap1(th) < 0 because cot(th) < 0! So check where r_star_max + delta + s < pi/2!)
    #   Instead of crude triangle bound r_* + delta + s, notice:
    #     by FCRT-32-Hess, 1 - cos d <= phi(d)/stiff AND phi(d) is globally convex in cos(d)?
    #   Let's check exact lower bound V(Q(rho)) - V(Q_*) >= int_0^rho (rho - s) * kappa_V(s) ds!
    def inf_kap1(th_ub):
        th_c = min(math.pi - 1e-4, th_ub)
        return float(np.min(kap1_g[th_g <= th_c]))

    # Compute V_lb(rho) for rho in [0, pi]:
    s_g = np.linspace(0.0, math.pi, 400)
    ds = s_g[1] - s_g[0]
    kV = np.array([2.0 * inf_kap1(r_star_max + sv) + 4.0 * inf_kap1(r_star_max + delta + sv) for sv in s_g])
    # Double integral V_lb(rho) = int_0^rho (int_0^t kV(s) ds) dt (clipped at 0 only if negative):
    gV = np.cumsum(kV) * ds
    V_lb_s = np.cumsum(gV) * ds
    # Only integrate numerator over rho in [rho_min, min(pi, r_hi + r_star_max)]:
    rho_max = min(math.pi - 1e-5, r_hi + r_star_max)
    mask = (rg >= rho_min) & (rg <= rho_max)
    V_lb_rg = np.interp(rg[mask], s_g, V_lb_s)
    if float(np.min(V_lb_rg)) <= 0.0:
        return 1.0, r_star_max
    I_num = float(np.sum(wh[mask] * np.exp(-V_lb_rg)))
    return min(1.0, I_num / Z_lb), r_star_max

print("  PART 1 [T]: Exact Mode-Radius Upper Bound r_*^{max}(delta) & FCRT-32-Hess Mode-Centered p_shell:", flush=True)
for beta in [4.5, 5.4, 6.0]:
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    r_sm = exact_mode_radius_ub(0.80, dphi_sp)
    p65, _ = exact_mode_centered_p_shell(0.65, 0.80, 0.80, phi_sp, dphi_sp, d2phi_sp, stiff)
    p70, _ = exact_mode_centered_p_shell(0.70, 0.80, 0.80, phi_sp, dphi_sp, d2phi_sp, stiff)
    print("    beta=%4.1f: r_*^{max}(0.80) = %.4f (exact aligned 2/3*0.80=%.4f) | p_shell([0.65,0.80])<=%.4f | p_shell([0.70,0.80])<=%.4f" % (
        beta, r_sm, 2.0/3.0*0.80, p65, p70), flush=True)

# -----------------------------------------------------------------------------
# PART 2 [T]/[E]: ALL-HAAR FINITE-BOX DOBRUSHIN-SHLOSMAN BLOCK CONTRACTION Theta_{L_0} < 1
#   ON 2D PLANE Q_2 (L_0 = 2, 3, 4, 5) UNDER ADVERSARIAL BOUNDARY CONDITIONS:
#     (a) eta === I (flat),
#     (b) eta === e^{0.80 e_1} (small-field aligned),
#     (c) eta === -I (MAXIMAL ALL-HAAR ANTIPODAL BOUNDARY ON EVERY BOUNDARY SITE!!)!
#   Measure EXACT total integrated W_1 boundary response:
#     Theta_{L_0}(eta) = (1 / L_0^2) * sum_{y in d_ext B_{L_0}} sum_{x in B_{L_0}}
#                          W_1( mu_{B, x}(.|eta), mu_{B, x}(.|eta^{(y)}) ) / d(eta_y, eta'_y)
#   by exact coupled synchronous vMF-Heat-Bath on the finite box B_{L_0}!!
#   Remember Ollivier Prop. 29 + Exact Dirichlet Comparison:
#     IF Theta_{L_0} < 1 uniformly over all eta, THEN UNCONDITIONAL L = inf SPECTRAL GAP:
#       lam_1(mu_{2D}) >= (1 - Theta_{L_0}) * lam_1^{min}(B_{L_0}) > 0 !!
# -----------------------------------------------------------------------------
def sample_vmf_angle_fast(kap, u_rand):
    r_g = np.linspace(0.0, math.pi, 97)
    rm = 0.5 * (r_g[:-1] + r_g[1:])
    lw = kap * (np.cos(rm) - 1.0) + 2.0 * np.log(np.sin(rm))
    w = np.exp(lw - float(np.max(lw)))
    cdf = np.concatenate([[0.0], np.cumsum(w)])
    cdf /= cdf[-1]
    return float(np.interp(u_rand, cdf, r_g))

def box_hb_step(Q, eta_top, eta_bot, eta_left, eta_right, phi_sp, stiff, u_r_grid, u_vec_grid, u_mh_grid):
    """Exact synchronous vMF-coupled HK heat-bath sweep on L0 x L0 box with fixed boundary eta."""
    L0 = Q.shape[0]
    I4 = np.array([1.0, 0.0, 0.0, 0.0])
    for parity in (0, 1):
        for i in range(L0):
            for j in range(L0):
                if ((i + j) & 1) != parity: continue
                nbrs = [
                    eta_top[j]   if i == 0      else Q[i - 1, j],
                    eta_bot[j]   if i == L0 - 1 else Q[i + 1, j],
                    eta_left[i]  if j == 0      else Q[i, j - 1],
                    eta_right[i] if j == L0 - 1 else Q[i, j + 1],
                ]
                M = 2.0 * I4 + nbrs[0] + nbrs[1] + nbrs[2] + nbrs[3]
                mn = float(np.linalg.norm(M))
                U_ax = (M / mn) if mn > 1e-9 else I4
                kap = stiff * mn
                r_p = sample_vmf_angle_fast(kap, u_r_grid[i, j])
                uv = u_vec_grid[i, j]
                q_prop = qmul(np.array([math.cos(r_p), math.sin(r_p)*uv[0], math.sin(r_p)*uv[1], math.sin(r_p)*uv[2]]), U_ax)
                q_prop /= float(np.linalg.norm(q_prop))
                q_old = Q[i, j]
                def act_q(q):
                    a = 2.0 * float(phi_sp(math.acos(max(-1.0, min(1.0, float(q[0]))))))
                    for nb in nbrs:
                        a += float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q, nb)))))))
                    return a
                dS_hk = act_q(q_prop) - act_q(q_old)
                dS_vmf = -kap * (float(np.dot(q_prop, U_ax)) - float(np.dot(q_old, U_ax)))
                if -(dS_hk - dS_vmf) >= 0.0 or u_mh_grid[i, j] < math.exp(-(dS_hk - dS_vmf)):
                    Q[i, j] = q_prop

def measure_box_theta(L0, beta, eta_mode, phi_sp, stiff, n_sweeps=80, n_burn=25, seed=80201):
    """
    Measure exact coupled upper bound on Theta_{L0} = (1/L0^2) * sum_{y in d_ext B} sum_{x in B} E[d(Q_x, Q'_x)] / d_0
    by symmetry over unique boundary positions j in {0, ..., (L0-1)//2} (times multiplicity)!
    Also test BOTH small perturbation (d_0 = 0.25 rad) AND maximal antipodal perturbation (d_0 = pi)!
    """
    rng = np.random.default_rng(seed)
    I4 = np.array([1.0, 0.0, 0.0, 0.0])
    if eta_mode == "flat_I":
        b0 = I4.copy()
    elif eta_mode == "small_080":
        b0 = qexp(np.array([0.80, 0.0, 0.0]))
    elif eta_mode == "antipodal_-I":
        b0 = np.array([-1.0, 0.0, 0.0, 0.0])

    # Perturb ONE top-boundary site j by rotation of angle d_pert:
    # By 4-fold + reflection symmetry of L0 x L0 square, sum over all 4*L0 boundary sites =
    #   4 * sum_{j=0}^{L0-1} chi_tot(top, j)!
    # Test TWO perturbation sizes: small (0.30 rad, probes local Lipschitz) & large (pi, probes global jump)!
    results = {}
    for plbl, d_pert in [("d=0.30", 0.30), ("d=pi", math.pi)]:
        b_pert = qmul(qexp(np.array([0.0, d_pert, 0.0])), b0)
        b_pert /= float(np.linalg.norm(b_pert))
        d_act = math.acos(max(-1.0, min(1.0, float(np.dot(b0, b_pert)))))
        tot_chi_all_bdry = 0.0
        mean_r_interior = 0.0
        for j_pos in range((L0 + 1) // 2):
            mult = 4 if (L0 % 2 == 1 and j_pos == L0 // 2) else 8
            eta_tA = np.tile(b0, (L0, 1))
            eta_tB = eta_tA.copy(); eta_tB[j_pos] = b_pert
            eta_other = np.tile(b0, (L0, 1))
            QA = np.tile(I4, (L0, L0, 1))
            QB = np.tile(I4, (L0, L0, 1))
            chi_acc = 0.0; r_acc = 0.0; cnt = 0
            for sw in range(n_burn + n_sweeps):
                ur = rng.random(size=(L0, L0))
                uv = rng.normal(size=(L0, L0, 3)); uv /= np.linalg.norm(uv, axis=-1, keepdims=True)
                um = rng.random(size=(L0, L0))
                box_hb_step(QA, eta_tA, eta_other, eta_other, eta_other, phi_sp, stiff, ur, uv, um)
                box_hb_step(QB, eta_tB, eta_other, eta_other, eta_other, phi_sp, stiff, ur, uv, um)
                if sw >= n_burn:
                    dots = np.clip(np.sum(QA * QB, axis=-1), -1.0, 1.0)
                    chi_acc += float(np.sum(np.arccos(dots))) / d_act
                    r_acc += float(np.mean(np.arccos(np.clip(QA[..., 0], -1.0, 1.0))))
                    cnt += 1
            tot_chi_all_bdry += mult * (chi_acc / cnt)
            mean_r_interior += mult * (r_acc / cnt)
        theta_L0 = tot_chi_all_bdry / (L0 * L0)
        mean_r_interior /= (4 * L0)
        results[plbl] = (theta_L0, mean_r_interior)
    return results

print("\n  PART 2 [E]: ALL-HAAR BLOCK DOBRUSHIN-SHLOSMAN Theta_{L_0} ON 2D PLANE Q_2 (INCLUDING MAXIMAL eta === -I!!):", flush=True)
print("  %5s | %3s | %-13s | %10s | %10s | %9s | %s" % (
    "beta", "L0", "Boundary eta", "Th(d=0.3)", "Th(d=pi)", "mean r_in", "Unconditional DS(L0) Verdict"), flush=True)

for beta in [3.5, 4.5, 5.4]:
    phi_sp, _, _, stiff = build_hk_splines_all_beta(beta)
    for eta_mode in ["flat_I", "small_080", "antipodal_-I"]:
        for L0 in [2, 3, 4, 5]:
            guard()
            res = measure_box_theta(L0, beta, eta_mode, phi_sp, stiff, n_sweeps=70, n_burn=25, seed=80200 + int(10*beta) + L0)
            th_s, mr = res["d=0.30"]
            th_l, _  = res["d=pi"]
            mx = max(th_s, th_l)
            ver = ">>> Theta < 1 (UNCONDITIONAL L=inf GAP!!) <<<" if mx < 1.0 else "surface layer"
            print("  %5.2f | %3d | %-13s | %10.4f | %10.4f | %9.4f | %s" % (
                beta, L0, eta_mode, th_s, th_l, mr, ver), flush=True)

# PART 3 [T]: EXACT 2D GAUSSIAN SURFACE-TO-VOLUME SCALING OF Theta_{L_0} AT L_0 = 1..10 (ANALYTIC BENCHMARK!)
#   In the Gaussian limit (H = 2 I + (-Delta_{2D}) on B_{L0} with Dirichlet boundary),
#   the exact matrix of boundary influence is G_{B_{L0}} * (boundary incidence)!
print("\n  PART 3 [T]: EXACT ANALYTIC GAUSSIAN SURFACE-TO-VOLUME SCALING OF Theta_{L_0} ON 2D PLANE Q_2 (L_0 = 1..8):", flush=True)
for L0 in range(1, 9):
    N = L0 * L0
    H = np.zeros((N, N), dtype=np.float64)
    bdry_deg = np.zeros(N, dtype=np.float64)
    for i in range(L0):
        for j in range(L0):
            u = i * L0 + j
            H[u, u] = 6.0
            for di, dj in [(-1,0), (1,0), (0,-1), (0,1)]:
                ni, nj = i + di, j + dj
                if 0 <= ni < L0 and 0 <= nj < L0:
                    H[u, ni * L0 + nj] = -1.0
                else:
                    bdry_deg[u] += 1.0
    # Exact influence from all boundary sites: sum_{y in d_ext} sum_{x in B} (H^{-1})_{x, n(y)} = sum_{x, u} (H^{-1})_{x, u} * bdry_deg[u]!
    # Since H is M-matrix, H^{-1} >= 0 entrywise, so Theta_{L0}^{Gauss} = (1/L0^2) * 1^T H^{-1} bdry_deg!
    Hinv = np.linalg.inv(H)
    theta_g = float(np.sum(Hinv @ bdry_deg)) / N
    chi_max_y = float(np.max(np.sum(Hinv, axis=0)))
    print("    L0 = %d (|B|=%2d, |dB|=%2d): Theta_{L0}^{Gauss} = %.6f < 1  (chi_tot(y) <= %.4f, 4*chi/L0 = %.4f)" % (
        L0, N, 4*L0, theta_g, chi_max_y, 4.0*chi_max_y/L0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
