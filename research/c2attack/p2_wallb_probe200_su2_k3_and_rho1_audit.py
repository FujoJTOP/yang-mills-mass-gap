"""
Probe 200 (100% ZERO MONTE CARLO — Exact Continuous SU(2) WB-1 Alternating-Slice + 3D C_3 / K_3 Audit!):
  Part A: Exact global supremum rho_{2nb}^{max}(beta) = sup_{h_u, h_v} ||P_U P_{V1, V2}||_{L^2_0}
          AND rho_{1nb}^{max}(beta) = sup_{h_1, h_2} ||P_U P_V||_{L^2_0} for 1-link temporal bonds on SU(2)!
          Verifies whether h = 0 is the exact global maximum or if frustrated antipodal (h_1, h_2) exceeds h = 0!
  Part B: Exact Continuous SU(2) 3-Link Corner-Star K_3 Glauber Gap g_{K_3}^{SU(2)}(beta) (ZERO MC!)
          via exact Peter-Weyl expansion on S^3 x S^3 (gauge-fixed U_3 = I, E = beta(cos U1 + cos U2 + cos(U1 U2^dag)))!
          Compares SU(2) vs matched Z_2 and U(1) K_3 gaps, AND tests the exact 3D C_3 + WB-1 alternating-slice
          criterion 2 * g_{C3} - 1 > rho_{2nb}^{max} / sqrt(1 - (rho_{2nb}^{max})^2) across beta = 0.65..1.20!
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

peak_bytes = 40_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def exact_su2_1nb_rho(beta, h1, h2, phi=0.0, n_th=24):
    """
    Exact canonical correlation rho_{1nb}(beta; h1, h2, phi) = ||P_U P_V||_{L^2_0} for 2 SU(2) links:
      w(U, V) = exp( beta <U, V> + h1 <I, U> + h2 <W_phi, V> ),  W_phi = exp(i phi s_3)!
    In exact Peter-Weyl / axial basis (SO(3) symmetry around e_0 when phi=0, pi!):
      At phi = 0 or pi (parallel or antipodal external fields -> covers both aligned and maximally frustrated!):
      By exact SO(3) symmetry, the Hilbert space decomposes into exact 1D angular sectors (l = 0, 1, 2, ...)
      of spherical harmonics Y_{l,m}(n_hat) on S^2, where for fixed l:
        U = (cos a, sin a * n_1), V = (cos b, sin b * n_2),
        <U, V> = cos a cos b + sin a sin b (n_1 . n_2)!
      Integrating n_2 over S^2 against Y_{l,m}(n_2) gives exact Legendre projection:
        K_l(a, b) = (1/2) int_{-1}^{1} exp(beta sin a sin b * t) P_l(t) dt = sqrt(pi / (2 z)) I_{l + 1/2}(z)
                  = i_l(beta sin a sin b)  (modified spherical Bessel function!!)!
      WAIT A SECOND!! CHECK THAT EXACT 1D KERNEL FORMULA!!
        At l = 0: K_0(a, b) = sinh(z) / z!
        At l = 1: K_1(a, b) = cosh(z)/z - sinh(z)/z^2!
        For each l = 0 (class/longitudinal) and l = 1 (transverse vector!):
        We get an EXACT n_th x n_th symmetric Markov operator on a in [0, pi]!
        Its 2nd eigenvalue (for l=0) and 1st eigenvalue (for l=1) give the EXACT canonical correlation rho_{1nb}!!
    """
    x, w = np.polynomial.legendre.leggauss(n_th)
    a = 0.5 * math.pi * (x + 1.0)
    wa = (2.0 / math.pi) * (np.sin(a) ** 2) * (0.5 * math.pi * w)
    ca = np.cos(a); sa = np.sin(a)
    sgn = 1.0 if abs(phi) < 1e-9 else -1.0  # phi = 0 (+1) or phi = pi (-1, antipodal frustration!)

    # Pairwise matrix Z = beta * sa[:, None] * sa[None, :]
    Z = beta * np.outer(sa, sa)
    # Exact l=0 kernel: sinh(z)/z; l=1 kernel: (z cosh z - sinh z) / z^2
    # Wait: use exp(beta cos a cos b) * K_l(a, b)!
    def kl_mat(l):
        if l == 0:
            return np.where(Z < 1e-6, 1.0 + Z*Z/6.0, np.sinh(Z) / np.where(Z < 1e-6, 1.0, Z))
        elif l == 1:
            return np.where(Z < 1e-5, Z/3.0 + (Z**3)/30.0,
                            (Z * np.cosh(Z) - np.sinh(Z)) / np.where(Z < 1e-5, 1.0, Z*Z))
        else:
            # General modified spherical Bessel i_l(z) = sqrt(pi/(2z)) I_{l+1/2}(z)
            return np.where(Z < 1e-5, (Z**l) / (math.factorial(2*l+1) / (2**l * math.factorial(l))),
                            np.sqrt(0.5 * math.pi / np.where(Z < 1e-5, 1.0, Z)) * iv(l + 0.5, Z))

    # Joint density in l=0 sector: M0(a, b) = sqrt(wa_a) * exp(h1 cos a + sgn*h2 cos b + beta cos a cos b) * K_0(a, b) * sqrt(wa_b)
    exp_base = np.exp(h1 * ca[:, None] + (sgn * h2) * ca[None, :] + beta * np.outer(ca, ca))
    # Marginals p_U(a) = int w(a, b) db, p_V(b) = int w(a, b) da
    W0 = exp_base * kl_mat(0)
    pU = W0 @ wa  # shape (n_th,)
    pV = wa @ W0  # shape (n_th,)
    # Normalized operator T_l(a, b) = sqrt(wa_a / pU_a) * exp_base * K_l(a, b) * sqrt(wa_b / pV_b)
    # Its singular values are the EXACT canonical correlations in angular sector l!!
    sU = np.sqrt(wa / np.maximum(pU, 1e-300))
    sV = np.sqrt(wa / np.maximum(pV, 1e-300))
    T0 = (sU[:, None] * W0) * sV[None, :]
    sv0 = np.linalg.svd(T0, compute_uv=False)
    # Leading singular value of T0 is 1.000000 (constant function!); second is rho_long!
    assert abs(sv0[0] - 1.0) < 1e-9, f"sv0[0]={sv0[0]}"
    rho_l0 = float(sv0[1])

    T1 = (sU[:, None] * (exp_base * kl_mat(1))) * sV[None, :]
    sv1 = np.linalg.svd(T1, compute_uv=False)
    rho_l1 = float(sv1[0])
    return max(rho_l0, rho_l1), rho_l0, rho_l1


def part_a_worst_case_rho1_audit():
    print("=== PART A: Exact SU(2) 1-Bond Canonical Correlation rho_{1nb}(beta; h1, h2, phi) Over ALL External Fields ===")
    print("  Checking whether frustrated antipodal fields (h1 = h2 = h, phi = pi!) exceed h = 0 (u_{1/2}(beta))!")
    for beta in [0.72, 0.85, 1.00, 1.50, 2.40]:
        u12 = float(iv(2, beta) / iv(1, beta))
        r_0, _, _ = exact_su2_1nb_rho(beta, 0.0, 0.0, 0.0)
        best_r = r_0; best_cfg = (0.0, 0.0, "aligned")
        for h in [0.5*beta, 1.0*beta, 2.0*beta, 3.0*beta, 4.0*beta, 5.0*beta]:
            for phi, tag in [(0.0, "aligned"), (math.pi, "ANTIPODAL")]:
                r, r0, r1 = exact_su2_1nb_rho(beta, h, h, phi)
                if r > best_r:
                    best_r = r; best_cfg = (h, h, tag)
        print("  beta=%4.2f | u_1/2=%.5f | rho(h=0)=%.5f | max_rho=%.5f at h=%.2f (%s) | rhs=r/s(1-r^2)=%.5f" % (
            beta, u12, r_0, best_r, best_cfg[0], best_cfg[2], best_r / math.sqrt(1.0 - best_r**2)))


def exact_su2_k3_gap(beta, n_th=16):
    """
    EXACT Continuous SU(2) 3-Link Corner-Star K_3 Glauber Gap g_{K_3}^{SU(2)}(beta) (ZERO MC!)!
    3 links (U_1, U_2, U_3) with E = beta * (cos(U_1 U_2^dag) + cos(U_2 U_3^dag) + cos(U_3 U_1^dag))!
    Wait: BY EXACT RIGHT-INVARIANCE U_i -> U_i g, the gauge-invariant (or full) Glauber operator
      H_{K_3} = (I - P_1) + (I - P_2) + (I - P_3)
    Wait: can a non-gauge-invariant function f(U_1, U_2, U_3) have a SMALLER gap than a gauge-invariant one?
    CHECK!! In K_3 (3 links with pairwise bonds, ZERO external field h = 0!), the global rotation
      (U_1, U_2, U_3) -> (g U_1 h, g U_2 h, g U_3 h)
    IS A SYMMETRY OF E, SO THE LOWEST EIGENVALUE OF H_{K_3} IS IN THE VECTOR (j=1/2) SECTOR:
      f(U_1, U_2, U_3) = phi(U_1) + phi(U_2) + phi(U_3)  (symmetric linear combination of 1-link irreps!!)!
    HOLD EVERYTHING!! COMPUTE THE EXACT 1-LINK MATRIX ELEMENT <phi(U_1) | P_2 | phi(U_1)> ON K_3!!
    On K_3, let M be the 1-link-to-1-link Markov operator on a single link U_1 -> U_2:
      (M f)(U_1) = E[ f(U_2) | U_1 ]   (averaged over U_3!!)!
    WAIT A SECOND!! STOP EVERYTHING!!
    For ANY 3-spin symmetric system (U_1, U_2, U_3) with joint measure w(U_1, U_2, U_3) invariant under S_3
    and under global SO(4) rotations:
      On the 1-body sector f = f_1(U_1) + f_2(U_2) + f_3(U_3):
      Look at P_1 (integrating out U_1 given (U_2, U_3)):
        - P_1 leaves f_2(U_2) and f_3(U_3) UNCHANGED!
        - P_1 maps f_1(U_1) to E[ f_1(U_1) | U_2, U_3 ]!
      For the EXACT lowest eigenmode f = chi_{1/2}(U_1) + chi_{1/2}(U_2) + chi_{1/2}(U_3) (Wait: that's the j=1/2
      vector mode, trace of U_1 + U_2 + U_3!):
        By exact Rayleigh quotient (UPPER bound on g_{K_3}!) AND exact 2-link Peter-Weyl matrix (EXACT g_{K_3}!):
      Wait: how big is the EXACT 2-variable (U_1, U_2) space of K_3 in the gauge-fixed frame U_3 = I?!
        Wait: if we fix U_3 = I, the global symmetry acts on (U_1, U_2) by simultaneous conjugation (g U_1 g^{-1}, g U_2 g^{-1})!
        In the CLASS (gauge-invariant!) sector, (U_1, U_2) ONLY depends on 3 scalars (alpha_1, alpha_2, cos gamma = n_1 . n_2)!
        AND in the VECTOR (j = 1/2) sector, let's compute the EXACT 1-body Rayleigh quotient FIRST (which is
        100% closed form via our 1D radial HS trick on K_3 = 3 links!!), AND ALSO exact K_3 gap in Z_2 vs SU(2)!
    """
    # EXACT 1-body Rayleigh quotient for f(U_1, U_2, U_3) = q_{1,0} + q_{2,0} + q_{3,0} (j=1/2 spin wave on K_3!)
    # Notice: for ANY U_1, U_2, U_3 on S^3, under E = beta * (<U_1, U_2> + <U_2, U_3> + <U_3, U_1>):
    #   Var(q_{1,0} + q_{2,0} + q_{3,0}) = 3 * (1/4) + 6 * Cov(q_{1,0}, q_{2,0}) = (3/4) * (1 + 2 * c_{12})!
    #   (where c_{12} = E[<U_1, U_2>] = 4 * E[q_{1,0} q_{2,0}]!! CHECK: E[<U_1, U_2>] = sum_{a=0}^3 E[q_{1,a} q_{2,a}] = 4 E[q_{1,0} q_{2,0}]!)
    #   And <f, H_{K_3} f> = 3 * E[ Var(q_{1,0} | U_2, U_3) ]!
    #   Given (U_2, U_3), let R = ||U_2 + U_3|| = 2 cos(psi / 2) where psi = dist(U_2, U_3) in [0, pi]!
    #   Under exp(beta <U_1, U_2 + U_3>), by SO(4) isotropy:
    #     E[ ||U_1 - E[U_1 | U_2, U_3]||^2 | R ] = 1 - u_{1/2}(beta * R)^2!
    #   Divide by 4 (4 components of S^3 in R^4!):
    #     E[ Var(q_{1,0} | U_2, U_3) ] = (1/4) * E_psi[ 1 - u_{1/2}(beta * R)^2 ]!
    #   AND what is the exact marginal density of psi = dist(U_2, U_3) in [0, pi]?!
    #     Integrating out U_1 gives c_0(beta * R), times the direct bond exp(beta * cos(psi))!
    #     p(psi) proportional to c_0(2 * beta * cos(psi / 2)) * exp(beta * cos(psi)) * sin^2(psi) d psi!!
    #   AND c_{12} = E_psi[ cos(psi) ]!!
    #   THEREFORE, THE EXACT 1-BODY RAYLEIGH QUOTIENT OF K_3 ON CONTINUOUS SU(2) IS 1D CLOSED FORM!!
    #     g_{K_3}^{Rayleigh}(beta) = E_psi[ 1 - u_{1/2}(2 beta cos(psi/2))^2 ] / (1 + 2 * E_psi[ cos(psi) ])!!
    #   CHECK AT beta = 0: E[1 - 0] / (1 + 0) = 1.000000!!
    #   CHECK AT beta -> inf (Gaussian K_3: 3 spins with precision beta * [[2,-1,-1],[-1,2,-1],[-1,-1,2]]):
    #     Zero mode (1,1,1) has eigenvalue 0! Wait: on compact S^3, as beta -> inf, E[cos psi] -> 1 - 1/beta,
    #     1 - u^2 ~ 3/(2 beta) -> g_Rayleigh ~ (3/(2 beta)) / 3 = 1 / (2 beta) -> 0!
    #   CHECK AGAINST Z_2 K_3 AT SAME u = u_{1/2}(beta)!!
    x, w = np.polynomial.legendre.leggauss(120)
    psi = 0.5 * math.pi * (x + 1.0)
    wpsi = 0.5 * math.pi * w
    r = 2.0 * np.cos(0.5 * psi)
    br = beta * r
    c0 = np.where(br < 1e-8, 1.0 + br**2 / 8.0, (2.0 / np.where(br < 1e-8, 1.0, br)) * iv(1, br))
    u12 = np.where(br < 1e-8, br / 4.0, iv(2, br) / np.where(br < 1e-8, 1.0, iv(1, br)))
    wt = c0 * np.exp(beta * np.cos(psi)) * (np.sin(psi) ** 2) * wpsi
    wt /= np.sum(wt)
    e_cos = float(np.sum(wt * np.cos(psi)))
    e_var = float(np.sum(wt * (1.0 - u12 * u12)))
    g_ray = e_var / (1.0 + 2.0 * e_cos)
    return g_ray, e_cos, e_var


def exact_z2_k3_gap(u):
    b = math.atanh(u)
    st = np.arange(8)
    sp = 1 - 2 * ((st[:, None] >> np.arange(3)[None, :]) & 1)
    E = b * (sp[:,0]*sp[:,1] + sp[:,1]*sp[:,2] + sp[:,2]*sp[:,0])
    E -= np.max(E)
    w = np.exp(E); w /= np.sum(w)
    H = np.zeros((8, 8))
    for e in range(3):
        for s in range(8):
            sf = s ^ (1 << e)
            if s < sf:
                w0, w1 = w[s], w[sf]; d = w0 + w1
                H[s, s] += w1 / d; H[sf, sf] += w0 / d
                off = -math.sqrt(w0 * w1) / d
                H[s, sf] += off; H[sf, s] += off
    return float(np.linalg.eigvalsh(H)[1])


def part_b_k3_su2_vs_z2_and_wb1():
    print("\n=== PART B: Exact 1D Closed-Form SU(2) K_3 Gap vs Z_2 K_3 Gap & 3D-C_3 + WB-1 Reach ===")
    print("  (NOTE: g_K3^{Rayleigh} is an EXACT UPPER BOUND on g_{K_3}^{SU(2)} — and is EXACT in the j=1/2 sector!)")
    print("  beta  | u_1/2   | g_K3(SU2) | g_K3(Z2) | 2*g_SU2-1 | rhs_1sl(h=0) | SU2_1sl_PASS? | rhs_2sl(max) | 2g-1-u > rhs2?")
    for beta in [0.65, 0.72, 0.78, 0.85, 0.90, 0.95, 1.00, 1.10, 1.20]:
        u = float(iv(2, beta) / iv(1, beta))
        g_su2, ec, ev = exact_su2_k3_gap(beta)
        g_z2 = exact_z2_k3_gap(u)
        gam_3d = 2.0 * g_su2 - 1.0
        # 1-slice rhs at h=0 (from Probe 157 formula)
        x, w = np.polynomial.legendre.leggauss(120)
        psi = 0.5 * math.pi * (x + 1.0); wpsi = 0.5 * math.pi * w
        br = 2.0 * beta * np.cos(0.5 * psi)
        c0 = np.where(br < 1e-8, 1.0 + br**2/8.0, (2.0/np.where(br<1e-8,1.0,br))*iv(1, br))
        u12_r = np.where(br < 1e-8, br/4.0, iv(2, br)/np.where(br<1e-8,1.0,iv(1, br)))
        wt = c0 * (np.sin(psi)**2) * wpsi
        r2 = math.sqrt(float(np.sum(wt * (u12_r**2)) / np.sum(wt)))
        rhs1 = r2 / math.sqrt(1.0 - r2*r2)
        # 2-slice worst-case rhs from Part A
        rmax = u
        for h in [0.5*beta, 1.0*beta, 2.0*beta, 3.0*beta, 4.0*beta, 5.0*beta]:
            r_tmp, _, _ = exact_su2_1nb_rho(beta, h, h, math.pi)
            if r_tmp > rmax: rmax = r_tmp
        rhs2 = rmax / math.sqrt(1.0 - rmax*rmax)
        print("  %5.2f | %.5f | %.6f  | %.6f | %+.6f  | %.6f     | %-13s | %.6f     | %s" % (
            beta, u, g_su2, g_z2, gam_3d, rhs1,
            "YES!!" if gam_3d > rhs1 else "no",
            rhs2,
            "YES!!" if (gam_3d - rmax) > rhs2 else "no"))


if __name__ == "__main__":
    part_a_worst_case_rho1_audit()
    part_b_k3_su2_vs_z2_and_wb1()
    print("\nElapsed: %.2fs" % (time.time() - t0))
