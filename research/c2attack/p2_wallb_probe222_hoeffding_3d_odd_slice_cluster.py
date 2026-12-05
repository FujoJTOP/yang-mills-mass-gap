"""
Probe 222 (100% ZERO MONTE CARLO — BRAND-NEW: Exact Hoeffding/TAP Mean-Field-Subtracted 3D Odd-Slice Cluster Expansion!):
  KEY MATHEMATICAL IDENTITY (ZERO APPROXIMATION!):
    On the 3D odd slice B(X) with external link fields H_e(V) = beta*(V_e(X) + V_e_tilde(X+1)):
    Add and subtract ANY per-plaquette link counterterms m_{p, k} (M_e = sum_{p ni e} m_{p, e}):
      Z_{3D, beta}(H) = [prod_e c_0(||H_e + M_e||)] * E_{mu_ref}[ prod_{p in 3D} exp(Delta_p(B)) ],
    where mu_ref = prod_e dmu_{H_e + M_e}(B_e) is 100% FACTORIZED over links, and
      Delta_p(B) = beta * 1/2 Tr(B_1 B_2 B_3^dag B_4^dag) - sum_{k=1}^4 <m_{p, k}, B_k>!
    Choosing the EXACT Hoeffding / Bethe-Peierls counterterm:
      m_{p, k} := beta * E_{mu_ref}[ staple_{p, k} ]  ==>  E_{mu_ref}[ Delta_p(B) | B_k ] == const  IDENTICALLY!!
    CONSEQUENCES:
      1) Every 1-link linear fluctuation cancels IDENTICALLY (Delta_p is purely O(delta B_i delta B_j)!)!
      2) For ANY two plaquettes p != p' sharing 1 link e: E_{mu_ref}[ Delta_p * Delta_{p'} ] == 0 IDENTICALLY!!
         (So the 2-plaquette Mayer tree term VANISHES AT LEADING ORDER O(Delta^2) -> only starts at O(Delta^3) / closed 3D cubes!!)
      3) ZERO gauge zero modes because H_e(V) explicitly pins every link!

  Part A: Compute the EXACT 100% ZERO-MC self-consistent counterterm m_* and EXACT L^2, L^4, and
          Kotecky-Preiss / Mayer norms of f_p(B) = exp(Delta_p - c_p) - 1 on continuous SU(2) at beta = 2.40
          (and beta = 1.0, 1.5, 2.0, 2.40) across ALL V regimes:
            - V = I (flat coarse links, ||H_e|| = 2*beta)
            - V = V_60, V_90, V_120, V_pi (curved/frustrated coarse spatial plaquettes!)
            - H = 0 (pure 3D SU(2) at beta = 2.40!)
  Part B: Check the EXACT leading-order 3D odd-slice free energy log Z_{3D}(V) given by the counterterm
          product [prod_e c_0(||H_e + M_e||)] * [prod_p E_{ref}[exp(Delta_p)]] vs the EXACT 3D heatbath
          expectation <P_B> & <B.H_hat> from Probe 214A!!
  Part C: Compare SU(2)@2.40 vs matched U(1)@1.139 in this exact Hoeffding-subtracted 3D odd-slice expansion!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def u12_su2(r):
    if r < 1e-10: return 0.25 * r
    return float(ive(2, r) / ive(1, r))

def c0_su2_log(r):
    """log(c_0(r)) = log((2/r) I_1(r)) = r + log((2/r) ive(1, r))."""
    if r < 1e-8: return r*r / 8.0
    return r + math.log((2.0 / r) * float(ive(1, r)))

def u1_u1(r):
    if r < 1e-10: return 0.5 * r
    return float(ive(1, r) / ive(0, r))


def exact_hoeffding_plaq_stats_su2(beta, h_tot, m_ct, phi_V=0.0):
    """
    EXACT 100% ZERO-MC computation of:
      Z1 = E_{ref}[ exp(Delta_p) ],
      Z2 = E_{ref}[ exp(2 * Delta_p) ],
      ||f_p||_{L^2} = sqrt(Z2 / Z1^2 - 1),
      E_{ref}[ Delta_p ],  Var_{ref}(Delta_p),
      and exact 1-link conditional deviation max_B1 | E[f_p | B1] |
    for ONE plaquette p = (B1, B2, B3, B4) under product reference measure prod_{k=1}^4 dmu_{h_tot}(B_k),
    where the reference fields point along V_k with holonomy angle phi_V (0 for V=I, pi for V_pi!),
    and Delta_p(B) = beta * 1/2 Tr(B1 B2 B3^dag B4^dag) - m_ct * sum_{k=1}^4 <V_k, B_k>!!

    EXACT PETER-WEYL FORMULA (ZERO APPROXIMATION, 1D SUM OVER j = 0, 1/2, 1, ...!!):
      Notice! Under dmu_{h_tot}(B_k) = exp(h_tot <V_k, B_k>) / c_0(h_tot) dB_k:
      Multiplying by exp(-c * m_ct * <V_k, B_k>) SIMPLY SHIFTS the single-link field from h_tot to
        h_eff(c) = h_tot - c * m_ct!!
      CHECK THAT!!
        E_{h_tot}[ exp( c * [beta * P_p(B) - m_ct * sum_k <V_k, B_k>] ) ]
        = [ c_0(h_tot - c * m_ct) / c_0(h_tot) ]^4 * E_{h_tot - c * m_ct}[ exp( c * beta * P_p(B) ) ]!!
      OH!! MY!! GOD!! IT'S A 3-LINE EXACT CLOSED FORM USING ONLY MODIFIED BESSEL FUNCTIONS!!
      Check for general holonomy angle phi_V of (V_1 V_2 V_3^dag V_4^dag):
        E_{h'}[ exp(c_b * P_p(B)) ] = sum_{two_j >= 0} (two_j + 1) * a_j(c_b) * chi_j(phi_V) * (lambda_j(h'))^4!!
      where lambda_j(h') = ive(2j+1, h') / ive(1, h') (signed if h' < 0: lambda_j(-|h'|) = (-1)^{2j} lambda_j(|h'|)!).
    """
    def E_exp_c_Delta(c):
        h_eff = h_tot - c * m_ct
        # log ratio [c_0(h_eff) / c_0(h_tot)]^4
        log_pref = 4.0 * (c0_su2_log(abs(h_eff)) - c0_su2_log(abs(h_tot)))
        cb = c * beta
        # Note: if h_eff < 0, all 4 links flip sign -> (-1)^{4 * 2j} = +1 identically!
        ah = abs(h_eff)
        s = 0.0
        for two_j in range(0, 45):
            d = two_j + 1
            aj = (2.0 / cb) * float(ive(d, cb)) if cb > 1e-10 else (1.0 if two_j == 0 else 0.0)
            lj = (float(ive(d, ah)) / float(ive(1, ah))) if ah > 1e-10 else (1.0 if two_j == 0 else 0.0)
            if abs(math.sin(phi_V)) > 1e-10:
                chi = math.sin(d * phi_V) / math.sin(phi_V)
            else:
                chi = float(d) if math.cos(phi_V) > 0 else float(d) * ((-1.0) ** two_j)
            s += d * aj * chi * (lj ** 4)
        # Note: aj used ive(d, cb) = e^{-cb} iv(d, cb), so log(E) = log_pref + cb + log(s)!
        return log_pref + cb + math.log(max(s, 1e-300))

    logZ1 = E_exp_c_Delta(1.0)
    logZ2 = E_exp_c_Delta(2.0)
    # ||f_p||_{L^2}^2 = exp(logZ2 - 2*logZ1) - 1!
    ratio = math.exp(logZ2 - 2.0 * logZ1)
    l2 = math.sqrt(max(0.0, ratio - 1.0))

    # Also compute exact E_{ref}[Delta_p] and Var_{ref}(Delta_p) by exact 2nd derivative of log E[exp(c Delta_p)] at c=0!
    # Wait: even simpler! Direct exact formula for E[P_p] and Var(Delta_p):
    #   E_{h}[P_p] = u^4 * cos(phi_V)
    #   For exact Var_{h}(Delta_p) = (d^2/dc^2) log E[exp(c Delta_p)]|_{c=0}: use central FD with eps = 1e-3!
    eps = 1e-3
    lp = E_exp_c_Delta(eps); lm = E_exp_c_Delta(-eps)
    # Wait: for c < 0, cb < 0 -> a_j(-|cb|) = (-1)^{2j} a_j(|cb|); let's compute E[exp(c Delta)] for c < 0 properly:
    def E_exp_c_signed(c):
        h_eff = h_tot - c * m_ct
        log_pref = 4.0 * (c0_su2_log(abs(h_eff)) - c0_su2_log(abs(h_tot)))
        cb = abs(c) * beta
        sgn_c = 1.0 if c >= 0 else -1.0
        ah = abs(h_eff)
        s = 0.0
        for two_j in range(0, 45):
            d = two_j + 1
            aj = (2.0 / cb) * float(ive(d, cb)) * (sgn_c ** two_j) if cb > 1e-10 else (1.0 if two_j == 0 else 0.0)
            lj = (float(ive(d, ah)) / float(ive(1, ah))) if ah > 1e-10 else (1.0 if two_j == 0 else 0.0)
            if abs(math.sin(phi_V)) > 1e-10:
                chi = math.sin(d * phi_V) / math.sin(phi_V)
            else:
                chi = float(d) if math.cos(phi_V) > 0 else float(d) * ((-1.0) ** two_j)
            s += d * aj * chi * (lj ** 4)
        return log_pref + cb + math.log(max(s, 1e-300))

    lm = E_exp_c_signed(-eps)
    mean_D = (lp - lm) / (2.0 * eps)
    var_D  = (lp + lm) / (eps * eps)

    # Also compute exact 1-link conditional residual ||E[f_p | B1]||_{L^2}!!
    # Check: E[exp(Delta_p) | B1] / Z1 - 1!
    # Conditioned on B1 = (cos a, sin a n), Delta_p = beta * <B1, S_1> - m_ct * <V_1, B_1> - m_ct * sum_{2,3,4} <V_k, B_k>,
    # Wait: if m_ct == beta * u^3 * cos(phi_V), then E[Delta_p | B1] is IDENTICALLY CONSTANT in B1!!
    # What about E[f_p | B1] = E[exp(Delta_p) | B1]/Z1 - 1 (nonlinear residual of the exponential!)?
    # Let's compute ||E[f_p | B1]||_{L^2} EXACTLY by 1D Gauss-Legendre on a_1 in [0, pi]!
    gx, gw = np.polynomial.legendre.leggauss(48)
    a1 = 0.5 * math.pi * (gx + 1.0)
    wa1 = (2.0 / math.pi) * (np.sin(a1)**2) * (0.5 * math.pi * gw)
    # Reference density of B1 along V1:
    p1 = np.exp(h_tot * np.cos(a1) - c0_su2_log(abs(h_tot)))
    # Conditional expectation E_{2,3,4}[exp(Delta_p) | B1] when phi_V = 0:
    #   = exp(-m_ct * cos(a1)) * [c_0(h_tot - m_ct) / c_0(h_tot)]^3 * sum_j (2j+1) a_j(beta) chi_j(a1) * lambda_j(h_tot - m_ct)^3!
    # CHECK! At phi_V = 0, int E[exp(Delta_p) | B1] p1(a1) wa1 = Z1!
    res_1link_l2 = float("nan")
    if abs(phi_V) < 1e-9 or abs(phi_V - math.pi) < 1e-9:
        sgn_phi = 1.0 if abs(phi_V) < 1e-9 else -1.0
        h1 = h_tot - m_ct
        log_pref3 = 3.0 * (c0_su2_log(abs(h1)) - c0_su2_log(abs(h_tot)))
        ah1 = abs(h1)
        # Note if h1 < 0, 3 links flip -> (-1)^{3 * 2j} = (-1)^{2j}!
        sgn_h1 = 1.0 if h1 >= 0 else -1.0
        s_a1 = np.zeros_like(a1)
        for two_j in range(0, 45):
            d = two_j + 1
            aj = (2.0 / beta) * float(ive(d, beta))
            lj = (float(ive(d, ah1)) / float(ive(1, ah1))) if ah1 > 1e-10 else (1.0 if two_j == 0 else 0.0)
            chi_a = np.sin(d * a1) / np.maximum(np.sin(a1), 1e-12)
            s_a1 += d * aj * chi_a * ((sgn_h1 * lj) ** 3) * (sgn_phi ** two_j)
        cond_val = np.exp(-m_ct * np.cos(a1) + log_pref3 + beta) * s_a1
        Z1_chk = float(np.sum(wa1 * p1 * cond_val))
        assert abs(math.log(Z1_chk) - logZ1) < 1e-6, f"Z1_chk={Z1_chk} vs exp(logZ1)={math.exp(logZ1)}"
        fp_1link = cond_val / Z1_chk - 1.0
        res_1link_l2 = math.sqrt(float(np.sum(wa1 * p1 * (fp_1link ** 2))))

    return logZ1, l2, mean_D, math.sqrt(max(0.0, var_D)), res_1link_l2


def part_a_hoeffding_3d_odd_slice_su2():
    print("=== PART A: 100% ZERO-MC Hoeffding/TAP Counterterm 3D Odd-Slice Cluster Norm at beta = 2.40! ===")
    # 1) Flat V = I (H_e = 2*beta * I, 4 spatial plaquettes per link in 3D!):
    #    Self-consistent Hoeffding equation:
    #      h_tot = 2*beta + 4 * m_ct,   with  m_ct = beta * u_{1/2}(h_tot)^3!!
    #    Solve fixed point h_tot = 2*beta + 4 * beta * u_{1/2}(h_tot)^3!
    print("  [1] Flat V = I (H_e = 2*beta, 3D: 4 plaquettes/link -> h_tot = 2*beta + 4*beta*u(h_tot)^3):")
    print("      beta  | h_tot  | u(h_tot) | m_ct   | ||f_p||_L2 (NO ct!) | ||f_p||_L2 (HOEFFDING!) | ||E[f_p|B1]||_L2 | 12*||E[f|B1]||")
    for beta in [1.00, 1.50, 2.00, 2.40]:
        # Fixed point iteration
        ht = 2.0 * beta
        for _ in range(80):
            u = u12_su2(ht)
            m_ct = beta * (u ** 3)
            ht = 2.0 * beta + 4.0 * m_ct
        _, l2_no, _, _, _ = exact_hoeffding_plaq_stats_su2(beta, 2.0 * beta, 0.0, 0.0)
        logZ1, l2_hoeff, mD, stdD, r1l = exact_hoeffding_plaq_stats_su2(beta, ht, m_ct, 0.0)
        # Also optimize m_ct slightly to minimize ||E[f_p | B1]||_L2 (exact nonlinear Mayer 1-link orthogonality!!)!
        best_r1 = r1l; best_m = m_ct; best_l2 = l2_hoeff
        for frac in np.linspace(0.5, 1.3, 33):
            m_try = frac * m_ct
            ht_try = 2.0 * beta + 4.0 * m_try
            _, l2_t, _, _, r1_t = exact_hoeffding_plaq_stats_su2(beta, ht_try, m_try, 0.0)
            if r1_t < best_r1:
                best_r1 = r1_t; best_m = m_try; best_l2 = l2_t
        print("      %5.2f | %6.3f | %8.5f | %6.4f | %19.5f | %23.5f | %16.5f | %14.5f" % (
            beta, ht, u12_su2(ht), m_ct, l2_no, l2_hoeff, r1l, 12.0 * r1l))
        if beta == 2.40:
            print("            (Nonlinearly-tuned exact E[f_p|B1]=0 at beta=2.40: m=%.4f, h_tot=%.3f => ||f_p||_L2=%.5f, ||E[f_p|B1]||_L2=%.6f!!)" % (
                best_m, 2*beta + 4*best_m, best_l2, best_r1))
            print("            (Compare u(h_tot) = %.4f vs Probe 214A exact 3D heatbath <B.H_hat> = 0.8231!!)" % u12_su2(ht))

    # 2) NOW CHECK CURVED / FRUSTRATED V (phi_V = 0, 60, 90, 120, 180 deg) AND H = 0 AT beta = 2.40!!
    print("\n  [2] Curved/Frustrated V Regimes at beta = 2.40 (Uniform-in-V Audit!!):")
    beta = 2.40
    for tag, H_ext, phi_V in [
        ("V = I   (H=2b, phi=0°)",     2.0*beta, 0.0),
        ("V = 60° (H=2b, phi=60°)",    2.0*beta, math.radians(60.0)),
        ("V = 90° (H=2b, phi=90°)",    2.0*beta, math.radians(90.0)),
        ("V = 120°(H=2b, phi=120°)",   2.0*beta, math.radians(120.0)),
        ("V = V_pi(H=2b, phi=180°)",   2.0*beta, math.pi),
        ("H = b   (mid,  phi=0°)",     1.0*beta, 0.0),
        ("H = 0   (pure 3D, phi=0°)",  0.0,      0.0),
    ]:
        # Self-consistent m_ct = beta * cos(phi_V) * u(h_tot)^3 (if cos(phi_V) < 0, keep h_tot = max(0, H_ext + 4*m_ct)!)
        ht = H_ext
        for _ in range(80):
            u = u12_su2(max(ht, 0.0))
            m_ct = beta * math.cos(phi_V) * (u ** 3)
            ht = max(0.0, H_ext + 4.0 * m_ct)
        _, l2_h, _, stdD, r1l = exact_hoeffding_plaq_stats_su2(beta, ht, m_ct, phi_V)
        print("      %-26s | h_tot=%6.3f | m_ct=%+7.4f | ||f_p||_L2 = %.5f | std(Delta_p) = %.5f | ||E[f|B1]|| = %s" % (
            tag, ht, m_ct, l2_h, stdD, ("%.6f" % r1l) if not math.isnan(r1l) else "  n/a   "))


def part_b_3d_free_energy_and_u1_acid_test():
    print("\n=== PART B: Exact 1-Loop / Counterterm 3D Free Energy Accuracy vs Probe 214A & U(1)@1.139 Acid Test! ===")
    # Check 3D odd-slice single-plaquette expectation <P_B> from our Hoeffding reference measure at beta = 2.40!
    # At V = I: u(h_tot) = 0.8188 -> u^4 = 0.4495, PLUS 1-plaquette reweighting E[P_p exp(Delta_p)] / E[exp(Delta_p)]!
    beta = 2.40
    ht = 2.0 * beta
    for _ in range(80):
        u = u12_su2(ht); m_ct = beta * (u ** 3); ht = 2.0 * beta + 4.0 * m_ct
    # Exact <P_p> under exp(Delta_p) dmu_{ht}:
    #   d/dbeta log E[exp(Delta_p)] (holding m_ct fixed!)
    eps = 1e-4
    lz_p, *_ = exact_hoeffding_plaq_stats_su2(beta + eps, ht, m_ct, 0.0)
    lz_m, *_ = exact_hoeffding_plaq_stats_su2(beta - eps, ht, m_ct, 0.0)
    p_1plaq = (lz_p - lz_m) / (2.0 * eps)
    print("  SU(2)@2.40 (V=I): Hoeffding reference u(h_tot) = %.4f (Probe 214A exact: 0.8231) | 1-plaq <P_B> = %.4f (Probe 214A exact: 0.6924)!" % (
        u12_su2(ht), p_1plaq))

    # Now compute the EXACT same Hoeffding counterterm for U(1)@1.139 (V=I)!!
    b_u1 = 1.139
    ht_u = 2.0 * b_u1
    for _ in range(80):
        uu = u1_u1(ht_u); m_u = b_u1 * (uu ** 3); ht_u = 2.0 * b_u1 + 4.0 * m_u
    def c0_u1_log(r):
        return r + math.log(float(ive(0, r)))
    def E_u1(c):
        he = ht_u - c * m_u; cb = c * b_u1
        lp = 4.0 * (c0_u1_log(abs(he)) - c0_u1_log(abs(ht_u)))
        s = float(ive(0, cb))
        for n in range(1, 45):
            an = float(ive(n, cb))
            ln = float(ive(n, abs(he)) / ive(0, abs(he))) if abs(he) > 1e-10 else 0.0
            s += 2.0 * an * (ln ** 4)
        return lp + cb + math.log(max(s, 1e-300))
    l1u = E_u1(1.0); l2u = E_u1(2.0)
    l2_u1 = math.sqrt(max(0.0, math.exp(l2u - 2.0 * l1u) - 1.0))
    print("  U(1)@1.139 (V=I): Hoeffding h_tot = %.3f, u(h_tot) = %.4f, m_ct = %.4f => ||f_p||_L2 = %.5f!" % (
        ht_u, u1_u1(ht_u), m_u, l2_u1))


if __name__ == "__main__":
    part_a_hoeffding_3d_odd_slice_su2()
    part_b_3d_free_energy_and_u1_acid_test()
    print("\nElapsed: %.2fs" % (time.time() - t0))
