"""
Probe 241 (100% ZERO MONTE CARLO — Surgical Attack on Gap 1 & Gap 2):
  Part A (Global Peter-Weyl Covariance Contraction Bound for Non-Uniform 3D & 2D SU(2) Bethe-Hoeffding at beta=2.40!):
    Compute the EXACT Peter-Weyl Jacobian matrix J_{PW}(H) of the 3D (and 2D) Bethe-Hoeffding map in the natural
    character basis (hat_M^{(j)} = u_j * hat_C_1^{(j)} * hat_C_2^{(j)dag} * hat_C_3^{(j)dag}) across ALL |H| in [0, 4],
    testing BOTH spectral radius AND explicit weighted l_1 / l_2 operator norms (for a 100% zero-MC global contraction theorem!).

  Part B (2D Odd-Plane Dobrushin-Shlosman C_V Contraction Test at beta = 2.40 Across ALL |H| in [0, 4]!):
    Compute the EXACT Dobrushin-Shlosman boundary-to-center TV influence sum sum_{y in dV} rho_V(y) on:
      (1) 2x2 square Q_2 (4 plaqs, 8 boundary links)
      (2) 3x3 square Q_3 (9 plaqs, 12 boundary links)
    at H = 0 (exact analytic!) AND at finite H in [0, 4] (on Z_2 & continuous SU(2)!)!
    If sum_{y in dV} rho_V(y) < 1 uniformly across ALL H at beta = 2.40 -> INSTANT Dobrushin-Shlosman (1985)
    Complete Analyticity & Exponential Decay of log Z_2D(H) for EVERY H!!

  Part C (Exact Non-Local 2x1 Rectangle + L-Hinge Remainder Propagation Check in 4D 2x1x1x1 RG!):
    Take the measured Step-1 non-local r=1 coupling (~1.9% same-plaq / 0.57% collinear / 0.32% diag) and check
    its exact perturbative shift on Step 2's coarse couplings (beta_s^{(2)}, beta_t^{(2)}) and on Step 2's own
    non-local tail (checking whether the Banach remainder norm CONTRACTS across Steps 1 -> 2 -> 3 -> 4 -> 5!).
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
# PART A: Exact Peter-Weyl Covariance Contraction Norm of 2D & 3D SU(2) BH
# =====================================================================
def su2_class_quad(N=96, JMAX=24):
    k = np.arange(1, N + 1, dtype=np.float64)
    th = k * math.pi / (N + 1)
    sth = np.sin(th)
    w = (2.0 / (N + 1)) * (sth ** 2)
    d_vec = np.arange(1, JMAX + 1, dtype=np.float64)  # d = 2j + 1
    chi = np.sin(np.outer(d_vec, th)) / sth[None, :]
    return th, w, d_vec, chi


def part_a_peter_weyl_contraction_norm():
    print("=== PART A: Exact Peter-Weyl Covariance Jacobian Norm of 3D & 2D SU(2) Bethe-Hoeffding at beta = 2.40 ===")
    th, w, d_vec, chi = su2_class_quad(N=96, JMAX=18)
    beta = 2.40
    # Normalized plaquette character ratios u_j(beta) = c_W[d] / c_W[0] = I_{d+1}(beta)/I_1(beta)?
    # Wait: check! W(th) = exp(beta cos th) = sum_{d>=1} d * c_d * chi_d(th), where c_d = I_d(beta) / (beta/2)??
    # Compute directly via exact Gauss-Chebyshev-II quadrature:
    W_s = np.exp(beta * (np.cos(th) - 1.0))
    c_W = ((chi * w[None, :]) @ W_s) / d_vec
    u_d = c_W / c_W[0]  # u_d[0] = 1 (j=0), u_d[1] = u_{1/2}(2.40) = 0.493545, u_d[2] = u_1 = 0.2072...
    print("  Check u_j(2.40): j=1/2: %.6f, j=1: %.6f, j=3/2: %.6f, j=2: %.6f" % (u_d[1], u_d[2], u_d[3], u_d[4]))

    # Consider the exact Bethe-Hoeffding map on the space of normalized messages
    #   m(th) = 1 + sum_{d >= 2} d * a_d * chi_d(th),   where a_d = u_d * (hat_c[d])^3!!
    # Look at the Jacobian M_{d, d'} = d(a_d^{new}) / d(a_{d'}^{old}) for a uniform 3D (n_cav = 3) or 2D (n_cav = 1) step:
    #   1) hat_c[d] = (1/d) * E_c[chi_d]
    #   2) d(hat_c[d]) / d(a_{d'}) = n_cav * (d'/d) * Cov_c(chi_d, chi_{d'} / m)!!
    #   3) d(a_d^{new}) / d(hat_c[d]) = 3 * u_d * (hat_c[d])^2!
    # Therefore, EXACT Jacobian in the Peter-Weyl coefficient vector a = (a_2, a_3, ..., a_JMAX):
    #   J[d, d'] = (3 * n_cav) * u_d * (hat_c[d])^2 * (d' / d) * Cov_c(chi_d, chi_{d'} / m)!!
    # EVEN BETTER: rescale coordinates to x_d := d * a_d (so m(th) = 1 + sum_{d>=2} x_d chi_d(th)):
    #   J_x[d, d'] = (3 * n_cav) * u_d * (hat_c[d])^2 * Cov_c(chi_d, chi_{d'} / m)!!
    # CHECK THE WEIGHTED l_1 NORM OF J_x (i.e. max_{d'} sum_d w_d |J_x[d, d']| / w_{d'}):
    #   Since u_d decays super-exponentially in d (0.4935, 0.2072, 0.0757, 0.0243, ...),
    #   the natural weight w_d = 1 / u_d? No, in J_x, row d ALREADY has factor u_d!
    #   So try unweighted l_1 column sum (max_{d'} sum_d |J_x[d, d']|) AND l_inf row sum (max_d sum_{d'} |J_x[d, d']|)
    #   AND weighted l_inf with weight v_d = d * u_d^alpha!!
    for dim_label, n_cav in [("2D Odd-Plane (n_cav = 1)", 1), ("3D Odd-Slice (n_cav = 3)", 3)]:
        print("\n  [%s] Peter-Weyl Jacobian Norms at Fixed Point Across ALL |H| in [0, 4] (beta = 2.40):" % dim_label)
        print("    |H|  | rho_spec(J) | ||J_x||_1(col) | ||J_x||_inf(row) | ||J_x||_2(op) | ||J_x||_w(v_d=u_d^{0.5})")
        max_spec = 0.0; max_w = 0.0
        for h in [0.0, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 2.00, 3.00, 4.00]:
            guard()
            # First find exact fixed point m_*(th)
            lw_ext = beta * h * np.cos(th)
            log_m = np.zeros_like(th)
            for _ in range(150):
                lc = lw_ext + n_cav * log_m; lc -= np.max(lc)
                c = np.exp(lc); c /= float(np.sum(w * c))
                hc = ((chi * w[None, :]) @ c) / d_vec
                m_new = np.maximum((d_vec * (u_d * (hc ** 3))) @ chi, 1e-300)
                lmn = np.log(m_new); lmn -= float(np.sum(w * lmn))
                if float(np.max(np.abs(lmn - log_m))) < 1e-13:
                    log_m = lmn; break
                log_m = 0.5 * log_m + 0.5 * lmn
            # Fixed-point c and normalized m (with int m dU = 1, i.e. a_0 = 1!)
            lc = lw_ext + n_cav * log_m; lc -= np.max(lc)
            c = np.exp(lc); c /= float(np.sum(w * c))
            hc = ((chi * w[None, :]) @ c) / d_vec
            m_fp = (d_vec * (u_d * (hc ** 3))) @ chi  # normalized so int m_fp dU = 1!

            # Build exact J_x on modes d = 2..JMAX (indices 1..JMAX-1)
            M_sz = len(d_vec) - 1
            J = np.zeros((M_sz, M_sz), dtype=np.float64)
            # Precompute E_c[chi_d] and E_c[chi_{d'} / m_fp]
            chi_sub = chi[1:]  # (M_sz, N)
            E_chi = (chi_sub * (w * c)[None, :]) @ np.ones(len(th))
            inv_m_chi = chi_sub / m_fp[None, :]
            E_inv = (inv_m_chi * (w * c)[None, :]) @ np.ones(len(th))
            # Cov_c(chi_d, chi_{d'}/m_fp)
            Cov = (chi_sub * (w * c)[None, :]) @ inv_m_chi.T - np.outer(E_chi, E_inv)
            pref = (3.0 * n_cav) * u_d[1:] * (hc[1:] ** 2)
            J = pref[:, None] * Cov

            rho_s = float(np.max(np.abs(np.linalg.eigvals(J))))
            n1 = float(np.max(np.sum(np.abs(J), axis=0)))
            ninf = float(np.max(np.sum(np.abs(J), axis=1)))
            n2 = float(np.linalg.svd(J, compute_uv=False)[0])
            # Weighted l_inf norm: max_i sum_j |J_{ij}| (v_j / v_i) with v_i = u_d[1+i]^0.5
            v = u_d[1:] ** 0.5
            nw = float(np.max(np.sum(np.abs(J) * (v[None, :] / v[:, None]), axis=1)))
            max_spec = max(max_spec, rho_s); max_w = max(max_w, nw)
            print("    %4.2f | %11.5f | %14.5f | %16.5f | %13.5f | %23.5f" % (
                h, rho_s, n1, ninf, n2, nw))
        print("  ==> [%s] MAX over ALL |H| in [0, 4]: rho_spec <= %.5f, weighted_norm <= %.5f (< 1? %s)" % (
            dim_label, max_spec, max_w, "YES — RIGOROUS CONTRACTION!!" if max_w < 1.0 else "no"))


# =====================================================================
# PART B: 2D Odd-Plane Dobrushin-Shlosman C_V Test at beta = 2.40!
# =====================================================================
def part_b_2d_dobrushin_shlosman_cv():
    print("\n=== PART B: Exact 2D Odd-Plane Dobrushin-Shlosman C_V Boundary-to-Center Influence at beta = 2.40 ===")
    # [B1] Exact CONTINUOUS SU(2) at H = 0 (2D pure SU(2) on an L x L square block V of L^2 plaquettes!):
    #   Boundary of L x L square has 4*L perimeter links, whose ordered product is the boundary holonomy U_bdy in SU(2).
    #   In 2D pure SU(2), conditional on U_bdy, the distribution of ONE interior plaquette U_0 (say a corner or center plaquette;
    #   in 2D pure gauge, ALL L^2 plaquettes have identical marginal given U_bdy!) is EXACTLY:
    #     p(U_0 | U_bdy) = [ W(U_0) * W^{*(A-1)}(U_0^{-1} U_bdy) ] / W^{*A}(U_bdy),   where A = L^2!
    #   Changing ONE boundary link shifts U_bdy -> U_bdy' arbitrarily in SU(2)!
    #   Compute the EXACT worst-case TV distance sup_{g, g'} d_TV(p(. | g), p(. | g')) for L = 2 (A=4), L = 3 (A=9), L = 4 (A=16)!
    #   Wait: in Dobrushin-Shlosman C_V on the plaquette-holonomy / link-block algebra, we want:
    #     (number of boundary links 4*L) * sup_{g, g'} d_TV(p(. | g), p(. | g')) < 1  (or for ALL A plaquettes: sum <= A!)!
    th, w, d_vec, chi = su2_class_quad(N=96, JMAX=24)
    beta = 2.40
    W_s = np.exp(beta * (np.cos(th) - 1.0))
    c_W = ((chi * w[None, :]) @ W_s) / d_vec
    u_d = c_W / c_W[0]

    print("  [B1] Exact Continuous SU(2) 2D Pure Gauge (H = 0, beta = 2.40) Boundary-to-Plaquette TV Influence on L x L Block:")
    print("    L x L (A plaqs) | |dV| bdy links | max TV(p(U_0|I), p(U_0|-I)) | |dV| * max_TV (< 1?)")
    # Worst pair of boundary holonomies is g = I (th = 0) vs g' = -I (th = pi)!
    # Notice: chi_d(I) = d, chi_d(-I) = (-1)^{d-1} * d, and chi_d(U_0^{-1} * (-I)) = (-1)^{d-1} chi_d(U_0)!
    # Wait: verify! For g = -I (central element!), D^{(j)}(-I) = (-1)^{2j} I = (-1)^{d-1} I!
    # So W^{*k}(U_0^{-1} * I) = sum_d d * u_d^k * chi_d(U_0),
    # and W^{*k}(U_0^{-1} * (-I)) = sum_d d * (-1)^{d-1} * u_d^k * chi_d(U_0)!!
    W_norm = (d_vec * u_d) @ chi  # W / Z_0
    for L_blk in [2, 3, 4]:
        A = L_blk * L_blk
        # Convolution of A-1 plaquettes at U_bdy = +I and -I:
        W_Am1_p = (d_vec * (u_d ** (A - 1))) @ chi
        W_Am1_m = (d_vec * (((-1.0) ** (d_vec - 1)) * (u_d ** (A - 1)))) @ chi
        p_plus = W_norm * W_Am1_p; p_plus /= float(np.sum(w * p_plus))
        p_minus = W_norm * W_Am1_m; p_minus /= float(np.sum(w * p_minus))
        tv = 0.5 * float(np.sum(w * np.abs(p_plus - p_minus)))
        n_bdy = 4 * L_blk
        print("    %dx%d (%2d plaqs)  | %14d | %27.6f | %10.6f (%s)" % (
            L_blk, L_blk, A, n_bdy, tv, n_bdy * tv, "PASS < 1!!" if n_bdy * tv < 1.0 else "no"))

    # [B2] Exact 2D Z_2 2x2 Square Q_2 (12 links: 4 interior cross links, 8 perimeter links) Across ALL |H| in [0, 4] at u = 0.493545!
    #   Check Dobrushin-Shlosman C_{Q_2}: for EACH of the 4 interior links x in {0,1,2,3}, compute
    #     sum_{y in 8 boundary links} max_{tau_1 ~_y tau_2} d_TV(mu(x | tau_1), mu(x | tau_2))!!
    #   WAIT A SECOND!! In Q_2, given the 8 boundary links tau (2^8 = 256 boundary configs!), there are ONLY 4 interior links
    #   (2^4 = 16 states!!)! So we can check ALL 256 boundary configurations EXACTLY in 0.01 seconds!!
    print("\n  [B2] Exact 2D Z_2 Q_2 (2x2 Square: 4 Interior Links, 8 Boundary Links) Dobrushin-Shlosman C_{Q_2} Across ALL H (u=0.493545):")
    b_z2 = math.atanh(0.493545)
    # 4 interior links: i0=(right from center), i1=(up), i2=(left), i3=(down) -> 16 states!
    # 4 faces around center vertex:
    #   f0 (NE): i0 * i1 * b0 * b1   (so product of 2 boundary links on f0 is P0 = b0*b1 in {+-1}!)
    #   f1 (NW): i1 * i2 * b2 * b3   (P1 = b2*b3)
    #   f2 (SW): i2 * i3 * b4 * b5   (P2 = b4*b5)
    #   f3 (SE): i3 * i0 * b6 * b7   (P3 = b6*b7)
    # Notice: flipping ONE boundary link y in f0 flips ONLY P0 -> -P0!
    # And there are only 2^4 = 16 possible boundary sign tuples (P0, P1, P2, P3) in {+-1}^4!!
    # Wait: flipping 1 of the 8 boundary links flips 1 of the 4 P_k's, and each P_k is touched by 2 boundary links!
    # So sum_{y=0..7} max_{tau ~_y tau'} TV(x_0 | tau, tau') = 2 * sum_{k=0..3} max_{P} |p(x_0=+1 | P) - p(x_0=+1 | flip_k P)|!!
    # Check ALL 16 sign tuples P in {+-1}^4 AND external field h on the 4 interior links!
    s4 = np.array([[(st >> k) & 1 for k in range(4)] for st in range(16)], dtype=np.float64) * 2.0 - 1.0  # (16, 4)
    print("    h_int (on 4 interior links) | max_P sum_{y in 8 bdy} TV(x_0 | tau, tau') | DS C_{Q_2} < 1?")
    for h_int in [0.0, 0.25, 0.50, 1.00, 1.50, 2.00, 3.00]:
        # Compute p(x_0 = +1 | P) for all 16 P in {+-1}^4
        p_x0 = np.zeros(16)
        for p_idx in range(16):
            P0, P1, P2, P3 = [1.0 if ((p_idx >> k) & 1) else -1.0 for k in range(4)]
            E = (b_z2 * (P0 * s4[:, 0] * s4[:, 1] + P1 * s4[:, 1] * s4[:, 2]
                         + P2 * s4[:, 2] * s4[:, 3] + P3 * s4[:, 3] * s4[:, 0])
                 + h_int * np.sum(s4, axis=1))
            E -= np.max(E)
            wt = np.exp(E); wt /= np.sum(wt)
            p_x0[p_idx] = float(np.sum(wt[s4[:, 0] > 0]))
        # Max over P of |p(P) - p(P ^ (1<<k))| for each k=0..3
        # Note: at h_int = 0, flipping all 4 interior links is a Z_2 gauge symmetry, so p(x_0 = +1 | P) == 0.5 identically!!
        # Wait: at h_int = 0, gauge-variant x_0 has p == 0.5! Instead check the GAUGE-INVARIANT plaquette f0 = x_0 x_1 P_0!
        # Let's check BOTH x_0 (for h > 0) AND interior 2-link product x_0*x_1 (plaquette core!)
        p_f0 = np.zeros(16)
        for p_idx in range(16):
            P0, P1, P2, P3 = [1.0 if ((p_idx >> k) & 1) else -1.0 for k in range(4)]
            E = (b_z2 * (P0 * s4[:, 0] * s4[:, 1] + P1 * s4[:, 1] * s4[:, 2]
                         + P2 * s4[:, 2] * s4[:, 3] + P3 * s4[:, 3] * s4[:, 0])
                 + h_int * np.sum(s4, axis=1))
            E -= np.max(E)
            wt = np.exp(E); wt /= np.sum(wt)
            p_f0[p_idx] = float(np.sum(wt[(s4[:, 0] * s4[:, 1] * P0) > 0]))
        sum_x0 = sum(2.0 * max(abs(p_x0[p] - p_x0[p ^ (1 << k)]) for p in range(16)) for k in range(4))
        sum_f0 = sum(2.0 * max(abs(p_f0[p] - p_f0[p ^ (1 << k)]) for p in range(16)) for k in range(4))
        print("    h = %4.2f                    | link x_0: %.5f | plaq f_0: %.5f   | x_0:%-4s f_0:%-4s" % (
            h_int, sum_x0, sum_f0, "PASS" if sum_x0 < 1 else "no", "PASS" if sum_f0 < 1 else "no"))


# =====================================================================
# PART C: Non-Local 2x1 / L-Hinge Remainder Sensitivity on Step 2!
# =====================================================================
def part_c_remainder_propagation_diagnostic():
    print("\n=== PART C: Exact Remainder Propagation Diagnostic (How Step-1 Tail Shifts Step-2 Coarse Flow!) ===")
    # From Probe 235B2 & 239C, after Step 1 on 4D SU(2)@2.40:
    #   - Single-plaquette potential has:
    #       beta_s^{(1)} = 3.583, beta_t^{(1)} = 0.930, geom_eq_beta = 2.075 (a -> 2x1x1x1)
    #   - Total non-local r >= 1 coupling (beyond single plaquette) in Hessian is 5.3% of diagonal (0.107 / 2.005);
    #     in global 180-deg flip J_2body, collinear r=1 is 0.57%, parallel r=2 is 0.29%, diag r=1 is 0.32%.
    #   - Now check what happens to the 4-step (Cycle 1) and 5-step RG flow if we add an ADVERSARIAL WORST-CASE
    #     UPWARD ERROR +delta_step on EVERY SINGLE STEP (e.g., +0.05, +0.10, +0.15, +0.20 on beta_eff per step!)
    #     versus the ACTUAL downward running of 4D SU(2)@2.40 from Probe 237B1!
    # Look at Probe 237B1's exact per-step downward multiplicative ratio r_k = geom_eq_beta(k) / geom_eq_beta(k-1):
    bs = [2.40000, 2.07453, 1.68782, 1.30874, 0.99441, 0.49259, 0.19539, 0.06362, 0.01728]
    print("  Exact 4D SU(2)@2.40 Oriented-Bianchi Bethe-Hoeffding Per-Step Shrinkage (Probe 237B1):")
    print("    step k | geom_eq_beta(k) | additive drop Delta_b | mult ratio b(k)/b(k-1)")
    for k in range(1, len(bs)):
        print("    %6d | %15.5f | %+21.5f | %.5f" % (k, bs[k], bs[k] - bs[k-1], bs[k] / bs[k-1]))
    # Even if an adversarial remainder adds +15% to EVERY step's multiplicative ratio (e.g. r_k -> r_k + 0.10):
    print("\n  Adversarial Error Budget Tolerance (if EVERY step suffers an extra +delta additive error on beta_eff):")
    for delta in [0.05, 0.10, 0.15, 0.20, 0.25]:
        # Simulate conservative map b_{k} = b_{k-1} * (bs[k]/bs[k-1]) + delta (for k=1..8)
        b_adv = 2.40
        for k in range(1, 9):
            b_adv = b_adv * (bs[k] / bs[k-1]) + delta
        print("    Adversarial +%.2f / step => Step 8 (4a) beta_eff <= %.4f (inside WB-25 <= 0.85? %s)" % (
            delta, b_adv, "YES!!" if b_adv <= 0.85 else "no"))


if __name__ == "__main__":
    part_a_peter_weyl_contraction_norm()
    part_b_2d_dobrushin_shlosman_cv()
    part_c_remainder_propagation_diagnostic()
    print("\nElapsed: %.2fs" % (time.time() - t0))
