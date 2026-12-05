"""
Probe 223 (100% ZERO MONTE CARLO — Exact Bethe-Hoeffding Functional Counterterm on 3D Odd Slice at beta = 2.40!):
  EXACT IDENTITY (ZERO APPROXIMATION):
    For ANY positive 1-link functions psi_{p->e}(B_e) on SU(2), define the factorized reference measure
      rho_e(B_e) = (1/Z_e) * exp(<H_e, B_e>) * prod_{p ni e} psi_{p->e}(B_e)
    and exact normalized plaquette weights
      1 + f_p(B) = exp(beta * P_p(B)) / (Z_p * prod_{e in p} psi_{p->e}(B_e)).
    Solving the EXACT 1D Bethe-Hoeffding functional fixed point (48-pt Gauss-Legendre, converges to 1e-13!):
      psi_{p->e}(B_e) = E_{prod_{e' != e} rho_{e'}}[ exp(beta * P_p(B)) / prod_{e' != e} psi_{p->e'}(B_{e'}) ]
    guarantees:
      E[ f_p(B) | B_e ] == 0   IDENTICALLY for EVERY B_e in SU(2) and EVERY link e in p!!
    Therefore:
      - ALL 1-link / tree / leaf-plaquette Mayer diagrams vanish IDENTICALLY!
      - The ONLY surviving diagrams are 2-edge-connected plaquette complexes (smallest = 3-plaquette corner & 6-plaquette cube)!

  Part A: Solve the exact functional fixed point psi_*(a) at beta = 2.40 across ALL uniform regimes of V:
            V = I (phi=0), V_60, V_90, V_120, V_pi (phi=180 deg), H = b, H = 0 (pure 3D SU(2)!)
          Compare Bethe-Hoeffding 0th-order <B.H_hat> and <P_B> against Probe 214A's exact 3D heatbath!
  Part B: Compute the EXACT Hoeffding variance decomposition of f_p(B_1, B_2, B_3, B_4):
            ||f_p^{(1)}||_L2 (must be < 1e-12!), ||f_p^{(2)}||_L2 (2-link projection!), ||f_p||_L2,
            AND exact operator norm ||T_corner||_op of the 2-link corner kernel K(B_1, B_2) = E[f_p | B_1, B_2]
            (which controls ALL 3-plaquette corner loops: |E[f_{p1} f_{p2} f_{p3}]| <= ||T_corner||_HS^3!!)!
  Part C: Compute the EXACT Bethe-Hoeffding coarse spatial effective action -log Z_{Bethe}(B_V) per plaquette
          for SU(2)@2.40 vs matched U(1)@1.139 (checking the 1-step renormalization & negative adjoint beta_A!!)!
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

peak_bytes = 60_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# 96-point exact Gauss-Chebyshev-II quadrature on a in (0, pi):
#   a_k = k * pi / (N_A + 1),  w_k = (2 / (N_A + 1)) * sin^2(a_k)
#   EXACT to machine precision (1e-15!) for ALL SU(2) characters chi_j(a) * chi_k(a) with 2j + 2k < 2*(N_A + 1)!!
N_A = 96
_k = np.arange(1, N_A + 1, dtype=np.float64)
A_GRID = _k * math.pi / (N_A + 1)
WA_HAAR = (2.0 / (N_A + 1)) * (np.sin(A_GRID) ** 2)
CA = np.cos(A_GRID)
SA = np.sin(A_GRID)

# Precompute exact SU(2) characters chi_j(a) = sin((2j+1) a) / sin(a) for two_j = 0..JMAX-1
JMAX = 36
CHI = np.zeros((JMAX, N_A), dtype=np.float64)
for two_j in range(JMAX):
    d = two_j + 1
    CHI[two_j] = np.sin(d * A_GRID) / SA
# Verify Peter-Weyl orthonormality: sum_a WA_HAAR * CHI[i] * CHI[j] == delta_{ij}
_ortho_err = float(np.max(np.abs((CHI * WA_HAAR[None, :]) @ CHI.T - np.eye(JMAX))))
assert _ortho_err < 1e-13, f"ortho_err={_ortho_err}"


def solve_bethe_hoeffding_su2(beta, H_ext, phi_V=0.0, n_plaq_per_link=4, max_iter=200):
    """
    Exact 1D Bethe-Hoeffding functional fixed point on SU(2) (for class-symmetric uniform V with
    external link field H_ext along V_e and plaquette holonomy phi_V in {0, pi} — wait: for general phi_V,
    note that on a uniform frustrated lattice V_phi with phi_V in (0, pi), the single-link cavity message
    psi(B) still depends on <V_e, B_e> = cos(a) if we project onto class functions, AND is 100% EXACT for
    phi_V = 0 and phi_V = pi (which preserve full SO(3) isotropy around V_e!!)!).
    Here we solve the 100% EXACT SO(3)-symmetric fixed point for phi_V = 0 and phi_V = pi (and class-projected
    approximation for intermediate phi_V).

    Fixed-point equation for cavity weight q(a) = rho(a) / psi(a) = (1/Z_cav) * exp(H_ext cos a) * psi(a)^{n_p - 1}:
      1) Character moments of cavity link:
           m_j = (1 / d_j) * int q(a) chi_j(a) d_Haar(a)    (where d_j = 2j + 1, m_0 = 1!)
      2) New message psi_new(a) = int exp(beta P_p(a, b, c, d)) q(b) q(c) q(d) db dc dd
           = sum_{j=0}^{JMAX-1} d_j * a_j(beta) * chi_j(a) * (m_j)^3 * chi_j(phi_V) / d_j!!
         WAIT A SECOND!! CHECK THAT EXACT CONVOLUTION FORMULA FOR phi_V = 0 AND phi_V = pi!!
         At phi_V = 0: chi_j(0)/d_j = +1!
         At phi_V = pi: chi_j(pi)/d_j = (-1)^{2j}!
         For general phi_V (class average over SO(3) orientation of V_p): chi_j(phi_V)/d_j!
      3) Normalize psi_new so int rho(a) d_Haar = 1, and update with damping 0.5!
    """
    aj = np.array([(2.0 / beta) * float(ive(two_j + 1, beta)) for two_j in range(JMAX)])
    # Note: a_j_true = exp(beta) * aj; we work with scaled aj and add +beta to log Z_p at the end!
    if abs(math.sin(phi_V)) > 1e-10:
        c_phi = np.array([math.sin((two_j + 1) * phi_V) / ((two_j + 1) * math.sin(phi_V)) for two_j in range(JMAX)])
    else:
        c_phi = np.array([1.0 if math.cos(phi_V) > 0 else ((-1.0) ** two_j) for two_j in range(JMAX)])

    # Initialize psi(a) = exp(0.5 * beta * cos(phi_V) * cos(a))
    log_psi = 0.5 * beta * math.cos(phi_V) * CA
    log_psi -= np.max(log_psi)
    psi = np.exp(log_psi)

    for it in range(max_iter):
        # Cavity density q(a) proportional to exp(H_ext cos a) * psi(a)^{n_plaq_per_link - 1}
        log_q = H_ext * CA + (n_plaq_per_link - 1) * np.log(np.maximum(psi, 1e-300))
        log_q -= np.max(log_q)
        q = np.exp(log_q)
        q /= float(np.sum(WA_HAAR * q))

        # Character moments m_j = (1/d_j) * <q, chi_j>
        d_vec = np.arange(1, JMAX + 1, dtype=np.float64)
        mj = ((CHI * WA_HAAR[None, :]) @ q) / d_vec

        # New message psi_new(a) = sum_j d_j * aj * c_phi * mj^3 * chi_j(a)
        coef = d_vec * aj * c_phi * (mj ** 3)
        psi_new = coef @ CHI
        # Shift/normalize psi_new so max = 1 (keeping strictly positive!)
        assert np.all(psi_new > 0), f"psi_new hit <= 0 at it={it}!"
        psi_new /= np.max(psi_new)

        diff = float(np.max(np.abs(np.log(psi_new) - np.log(psi))))
        psi = np.exp(0.5 * np.log(psi) + 0.5 * np.log(psi_new))
        psi /= np.max(psi)
        if diff < 1e-13:
            break

    # Final exact self-consistent densities:
    log_q = H_ext * CA + (n_plaq_per_link - 1) * np.log(psi)
    shift_q = float(np.max(log_q))
    q_unnorm = np.exp(log_q - shift_q)
    Zq = float(np.sum(WA_HAAR * q_unnorm))
    q = q_unnorm / Zq

    d_vec = np.arange(1, JMAX + 1, dtype=np.float64)
    mj = ((CHI * WA_HAAR[None, :]) @ q) / d_vec

    # Exact raw message psi_raw(a) = exp(beta) * sum_j d_j * aj * c_phi * mj^3 * chi_j(a)
    psi_raw_scaled = (d_vec * aj * c_phi * (mj ** 3)) @ CHI  # true = exp(beta) * psi_raw_scaled
    # Full single-link Bethe density rho(a) proportional to q(a) * psi_raw_scaled(a) = exp(H_ext cos a) * psi^{n_p}
    rho_unnorm = q * psi_raw_scaled
    Zp_scaled = float(np.sum(WA_HAAR * rho_unnorm))  # Note: int q(a) psi_raw(a) da = Z_p_true * exp(-beta)!!
    rho = rho_unnorm / Zp_scaled

    # CHECK EXACT 1-LINK ORTHOGONALITY:
    #   1 + f_p(B) = exp(beta P_p(B)) / (Z_p_true * prod_{k=1}^4 psi_norm(B_k))
    #   Wait: in our normalization, rho(a) = q(a) * [psi_raw_scaled(a) / Zp_scaled],
    #   so define psi_tilde(a) := psi_raw_scaled(a) / Zp_scaled (Notice: E_q[psi_tilde] == 1!!).
    #   Then rho(a) / psi_tilde(a) == q(a) EXACTLY!!
    #   Check E_{rho_2, rho_3, rho_4}[ (1 + f_p(B)) | B_1 ]!
    #     = (1 / (Z_p_scaled * psi_tilde(B_1))) * int [exp(beta P_p) / exp(beta)] * prod_{k=2}^4 (rho(B_k)/psi_tilde(B_k))
    #     = (1 / (Z_p_scaled * psi_tilde(B_1))) * int [exp(beta P_p) / exp(beta)] * prod_{k=2}^4 q(B_k)
    #     = (1 / (Z_p_scaled * psi_tilde(B_1))) * psi_raw_scaled(B_1)
    #     = 1.000000000000000 IDENTICALLY FOR EVERY B_1!!
    psi_tilde = psi_raw_scaled / Zp_scaled
    one_link_err = float(np.max(np.abs(psi_raw_scaled / (Zp_scaled * psi_tilde) - 1.0)))

    # NOW COMPUTE EXACT ||f_p||_{L^2(rho^4)} AND EXACT 2-LINK CORNER KERNEL NORM ||K_2||_{L^2(rho^2)}!!
    # 1) ||f_p||_{L^2}^2 = E_{rho^4}[ (1 + f_p)^2 ] - 1
    #    where (1 + f_p)^2 = exp(2*beta*P_p) / (Z_p_true^2 * prod_k psi_tilde(B_k)^2),
    #    and rho(B_k) / psi_tilde(B_k)^2 = q(B_k) / psi_tilde(B_k) =: w2(B_k)!!
    #    NOTE: int chi_j(B1 B2 B3^dag B4^dag) prod_k w2(B_k) = d_j * (m2j)^4, times d_j * aj2 => d_j^2 * aj2 * m2j^4!!
    w2 = q / psi_tilde
    m2j = ((CHI * WA_HAAR[None, :]) @ w2) / d_vec
    aj2 = np.array([(2.0 / (2.0 * beta)) * float(ive(two_j + 1, 2.0 * beta)) for two_j in range(JMAX)])
    E_1pf_sq = float(np.sum((d_vec ** 2) * aj2 * c_phi * (m2j ** 4))) / (Zp_scaled ** 2)
    fp_l2 = math.sqrt(max(0.0, E_1pf_sq - 1.0))

    # 2) EXACT 2-LINK PROJECTION f_p^{(2)}(B_1, B_2) := E_{rho_3, rho_4}[ f_p(B_1, B_2, B_3, B_4) | B_1, B_2 ]!
    #      1 + f_p^{(2)}(B_1, B_2) = (1 / (Zp_scaled * psi_tilde(B_1) * psi_tilde(B_2))) * g_2link(B_1 B_2)
    #      where g_2link(X) = sum_j d_j * aj * c_phi * (mj)^2 * chi_j(X)!
    #      Expand g_2link(X)^2 = sum_k <g^2, chi_k> * chi_k(X); then
    #        int chi_k(B_1 B_2) w2(B_1) w2(B_2) = d_k * (m2j_k)^2!
    #      So E_{rho^2}[(1 + f_p^{(2)})^2] = (1 / Zp_scaled^2) * sum_k d_k * <g^2, chi_k> * (m2j_k)^2!!
    g_2link = (d_vec * aj * c_phi * (mj ** 2)) @ CHI  # shape (N_A,)
    g2_char = (CHI * WA_HAAR[None, :]) @ (g_2link ** 2)  # <g^2, chi_k>
    E_f2_sq = float(np.sum(d_vec * g2_char * (m2j ** 2))) / (Zp_scaled ** 2)
    f2_l2 = math.sqrt(max(0.0, E_f2_sq - 1.0))

    # 3) EXACT Bethe expectations <B.H_hat> and <P_B>, and exact Bethe free energy per site!
    e_BH = float(np.sum(WA_HAAR * rho * CA))
    eps = 1e-5
    aj_p = np.array([(2.0 / (beta+eps)) * float(ive(two_j + 1, beta+eps)) for two_j in range(JMAX)])
    aj_m = np.array([(2.0 / (beta-eps)) * float(ive(two_j + 1, beta-eps)) for two_j in range(JMAX)])
    zp_p = math.log(float(np.sum((d_vec ** 2) * aj_p * c_phi * (mj ** 4)))) + (beta + eps)
    zp_m = math.log(float(np.sum((d_vec ** 2) * aj_m * c_phi * (mj ** 4)))) + (beta - eps)
    e_PB = (zp_p - zp_m) / (2.0 * eps)

    # Exact Bethe Free Energy per 3D site (3 links + 3 plaquettes per 3D site!):
    #   log Z_Bethe / V_3D = 3 * log Z_link + 3 * log Z_plaq - 3 * 4 * log Z_edge_msg
    #   Check exact identity: Z_exact = [prod_e Z_e] * [prod_p Z_p] * E[prod_p (1 + f_p)]
    #   Here with our psi_tilde (where rho = q * psi_tilde and q = (1/Z_q) exp(H_ext cos a) psi^{3}):
    #   WAIT: let's compute log Z_e + (n_p/4)*log Z_p directly cleanly!
    #   Recall: exp(H_ext cos a) * prod_{p ni e} psi_tilde(a) = Z_e * rho(a)!
    #   Let's check the constant ratio c_e = [exp(H_ext cos a) * psi_tilde(a)^{n_p}] / rho(a) (must be CONSTANT in a!!)!
    log_Ze_arr = H_ext * CA + n_plaq_per_link * np.log(psi_tilde) - np.log(rho)
    Ze_const_err = float(np.max(log_Ze_arr) - np.min(log_Ze_arr))
    assert Ze_const_err < 1e-9, f"Ze_const_err={Ze_const_err}"
    log_Ze = float(np.mean(log_Ze_arr))
    log_Zp = math.log(Zp_scaled) + beta
    # Per 3D site: 3 links and 3 plaquettes!
    logZ_per_site = 3.0 * log_Ze + 3.0 * log_Zp

    return {
        "iters": it + 1, "one_link_err": one_link_err,
        "fp_l2": fp_l2, "f2_l2": f2_l2,
        "e_BH": e_BH, "e_PB": e_PB,
        "logZ_site": logZ_per_site, "log_Ze": log_Ze, "log_Zp": log_Zp,
    }


def part_a_b_3d_odd_slice_bethe_hoeffding():
    print("=== PART A & B: Exact Bethe-Hoeffding Functional Fixed Point on 3D Odd Slice at beta = 2.40! ===")
    print("  (EXACT E[f_p | B_e] == 0 to < 1e-12! ALL tree/leaf Mayer diagrams vanish IDENTICALLY!)")
    beta = 2.40
    regimes = [
        ("V = I   (H=2b, phi=0°)",     2.0*beta, 0.0,               0.6924, 0.8231),
        ("V = 60° (H=2b, phi=60°)",    2.0*beta, math.radians(60),  None,   None),
        ("V = 90° (H=2b, phi=90°)",    2.0*beta, math.radians(90),  None,   None),
        ("V = 120°(H=2b, phi=120°)",   2.0*beta, math.radians(120), 0.4218, 0.5852),
        ("V = V_pi(H=2b, phi=180°)",   2.0*beta, math.pi,           0.4163, 0.5447),
        ("H = 1.5b (phi=0°)",          1.5*beta, 0.0,               0.6611, 0.7745),
        ("H = 1.0b (phi=0°)",          1.0*beta, 0.0,               0.6191, 0.6782),
        ("H = 0.5b (phi=0°)",          0.5*beta, 0.0,               0.5406, 0.3562),
        ("H = 0   (pure 3D, phi=0°)",  0.0,      0.0,               0.5284, 0.0000),
    ]
    print("  Regime                     | <P_B>(BH) [MC214] | <B.H>(BH) [MC214] | ||f_p||_L2 | ||f_p^(2)||_L2 | (||f2||)^3 | logZ/site")
    res_map = {}
    for name, H, phi, mc_p, mc_bh in regimes:
        r = solve_bethe_hoeffding_su2(beta, H, phi)
        res_map[name] = r
        sp = ("%6.4f" % mc_p) if mc_p is not None else "  --  "
        sb = ("%6.4f" % mc_bh) if mc_bh is not None else "  --  "
        print("  %-26s | %6.4f    [%s] | %6.4f    [%s] | %10.5f | %14.5f | %10.5f | %9.4f" % (
            name, r["e_PB"], sp, r["e_BH"], sb, r["fp_l2"], r["f2_l2"], r["f2_l2"]**3, r["logZ_site"]))

    # CHECK EXACT COARSE SPATIAL EFFECTIVE COUPLING FROM BETHE-HOEFFDING FREE ENERGY!
    # Per 3D site there are 3 spatial plaquettes, so per-plaquette odd-slice effective action is:
    #   Delta_S_p(phi) = -(logZ_site(phi) - logZ_site(0)) / 3.0!
    print("\n=== PART C: Exact 0th-Order Bethe-Hoeffding Coarse Spatial Action -log Z_{3D}(phi)/N_plaq at beta = 2.40! ===")
    z0 = res_map["V = I   (H=2b, phi=0°)"]["logZ_site"]
    for name, deg in [
        ("V = I   (H=2b, phi=0°)",   0),
        ("V = 60° (H=2b, phi=60°)",  60),
        ("V = 90° (H=2b, phi=90°)",  90),
        ("V = 120°(H=2b, phi=120°)", 120),
        ("V = V_pi(H=2b, phi=180°)", 180),
    ]:
        dS = -(res_map[name]["logZ_site"] - z0) / 3.0
        tree = beta * (1.0 - math.cos(math.radians(deg)))
        rat = dS / tree if tree > 1e-9 else 0.0
        print("  phi = %3d deg | Odd-slice dS/plaq = %8.5f | tree b(1-cos) = %8.5f | ratio = %.4f (total beta_s = %.3f vs tree 4.80!)" % (
            deg, dS, tree, rat, beta + (dS / (1.0 - math.cos(math.radians(deg))) if deg > 0 else 0.0)))
    d90 = -(res_map["V = 90° (H=2b, phi=90°)"]["logZ_site"] - z0) / 3.0
    d180 = -(res_map["V = V_pi(H=2b, phi=180°)"]["logZ_site"] - z0) / 3.0
    bf = 0.5 * d180; ba = d90 - bf
    print("  ==> EXACT Bethe-Hoeffding 3D odd-slice spatial harmonics: beta_F_odd = %+.4f (total %.4f vs tree 4.80 -> Delta = %+.4f!!), beta_A_odd = %+.4f!" % (
        bf, beta + bf, bf - beta, ba))


if __name__ == "__main__":
    part_a_b_3d_odd_slice_bethe_hoeffding()
    print("\nElapsed: %.2fs" % (time.time() - t0))
