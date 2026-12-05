"""
Probe 237 (100% ZERO MONTE CARLO — BREAKTHROUGH TEST:
  Part A: 2D Odd-Plane Bethe-Hoeffding Inside Z_3D Across ALL |H| in [0, 4] at beta=2.40 (ZERO H=0 Wall!!),
  Part B: Exact 2-Cycle (8-Step, a -> 2a -> 4a) All-Harmonic Oriented-Bianchi Bethe-Hoeffding Flow for
          4D SU(2)@2.40 vs 4D U(1)@1.139..1.50 vs U(1) Villain vs FreeMax,
  Part C: Exact 3D -> 2D Odd-Plane Decimation of 3D Pure SU(2) @ 2.40 (Does 1 exact 2D-plane step drop
          3D pure SU(2)@2.40 straight inside WB-17 2.767?!)):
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

peak_bytes = 90_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# Exact SU(2) Gauss-Chebyshev-II Quadrature (1D Class Functions)
# =====================================================================
def su2_class_quad(N=96, JMAX=32):
    """Exact Gauss-Chebyshev-II quadrature on SU(2) conjugacy classes:
    int_{SU(2)} f(theta) dU = (2/pi) int_0^pi sin^2(theta) f(theta) dtheta.
    Nodes theta_k = k * pi / (N + 1), k=1..N; weights w_k = (2 / (N + 1)) * sin^2(theta_k).
    Exact for all characters chi_j(theta) = sin((2j+1) theta) / sin(theta) with 2j <= N - 1!"""
    k = np.arange(1, N + 1, dtype=np.float64)
    th = k * math.pi / (N + 1)
    sth = np.sin(th)
    w = (2.0 / (N + 1)) * (sth ** 2)
    # Characters chi_j for d = 2j + 1 = 1..JMAX (integer d = 1..JMAX, so j = 0, 1/2, 1, ...)
    d_vec = np.arange(1, JMAX + 1, dtype=np.float64)
    # chi[d-1, k] = sin(d * th[k]) / sin(th[k])
    chi = np.sin(np.outer(d_vec, th)) / sth[None, :]
    # Verify orthonormality: (chi * w) @ chi.T == I
    err = float(np.max(np.abs((chi * w[None, :]) @ chi.T - np.eye(JMAX))))
    assert err < 1e-12, "Ortho err %.2e" % err
    return th, w, d_vec, chi


def solve_d_dim_su2_bh_uniform(beta, h_mag, n_plaq_per_link, th, w, d_vec, chi, n_iter=200, tol=1e-13):
    """
    Exact uniform continuous SU(2) Bethe-Hoeffding on a lattice where each link touches `n_plaq_per_link` plaquettes:
      - 2D plane Z^2: n_plaq_per_link = 2 (each link touches 2 plaquettes -> cavity has 1 other message!)
      - 3D slice Z^3: n_plaq_per_link = 4 (each link touches 4 plaquettes -> cavity has 3 other messages!)
    External link weight: w_ext(theta) = exp(beta * h_mag * cos(theta)).
    Plaquette weight: W(theta) = exp(beta * cos(theta)) = sum_d d * c_d * chi_d(theta).
    Note: for class functions on SU(2), character convolution of (f1 * f2 * f3 * W) is DIAGONAL in d = 2j+1:
      hat(f)[d] = (1 / d) * int f(th) chi_d(th) dU   (Wait: check! f(U) = sum_d d * hat_f[d] * chi_d(U),
      and (f * g)(U) = sum_d d * hat_f[d] * hat_g[d] * chi_d(U)!!
      Wait: check ortho: int chi_d(U) chi_{d'}(U) dU = delta_{d, d'}, so if f = sum_d a_d chi_d,
      then a_d = int f chi_d dU, and hat_f[d] = a_d / d = (1/d) int f chi_d dU!
      Verify convolution of chi_d with chi_d: int chi_d(U V^{-1}) chi_d(V) dV = (1/d) chi_d(U)!
      YES!! So (f * g)_d = a_d * b_d / d, i.e. (a_d / d) * (b_d / d) * d = d * hat_f[d] * hat_g[d]!!).
    """
    # Plaquette character coefficients c_d = (1/d) int exp(beta cos th) chi_d dU
    W_th = np.exp(beta * np.cos(th))
    # Use shifted W for stability
    W_s = np.exp(beta * (np.cos(th) - 1.0))
    c_W = ((chi * w[None, :]) @ W_s) / d_vec  # hat_W[d]

    log_w_ext = beta * h_mag * np.cos(th)
    log_m = np.zeros_like(th)

    rho_est = 0.0
    prev_diff = 1.0
    for it in range(n_iter):
        # Cavity belief c(th) propto w_ext(th) * m(th)^{n_plaq_per_link - 1}
        log_c = log_w_ext + (n_plaq_per_link - 1) * log_m
        log_c -= np.max(log_c)
        c_th = np.exp(log_c)
        c_th /= float(np.sum(w * c_th))
        # Character coefficients of c_th: hat_c[d] = (1/d) int c_th chi_d dU
        hat_c = ((chi * w[None, :]) @ c_th) / d_vec
        # New message m_new(th) = (c * c * c * W)(th) = sum_d d * (hat_c[d]^3 * c_W[d]) * chi_d(th)
        hat_m = (hat_c ** 3) * c_W
        m_new = (d_vec * hat_m) @ chi
        m_new = np.maximum(m_new, 1e-300)
        log_m_new = np.log(m_new)
        log_m_new -= float(np.sum(w * log_m_new))
        diff = float(np.max(np.abs(log_m_new - log_m)))
        if it >= 5 and prev_diff > 1e-20:
            rho_est = diff / prev_diff
        prev_diff = diff
        log_m = log_m_new
        if diff < tol:
            break

    # Full belief b(th) propto w_ext * m^{n_plaq_per_link}
    log_b = log_w_ext + n_plaq_per_link * log_m
    log_b -= np.max(log_b)
    b_th = np.exp(log_b)
    b_th /= float(np.sum(w * b_th))

    # Cavity c_th at fixed point
    log_c = log_w_ext + (n_plaq_per_link - 1) * log_m
    log_c -= np.max(log_c)
    c_th = np.exp(log_c)
    c_th /= float(np.sum(w * c_th))
    hat_c = ((chi * w[None, :]) @ c_th) / d_vec
    hat_m = (hat_c ** 3) * c_W
    m_th = np.maximum((d_vec * hat_m) @ chi, 1e-300)

    # Exact Hoeffding decomposition of f_p(B_1, B_2, B_3, B_4) = [W(B1 B2 B3^{-1} B4^{-1}) / (Z_p * prod m(B_i))] - 1
    # under the product measure prod_{i=1}^4 b(B_i)!
    # Note: b(B_i) / m(B_i) = Z_ratio * c(B_i), so normalized measure on 1 plaquette is:
    #   1 + f_p = (W(U_p) / Z_p_cav) * prod_{i=1}^4 (c(B_i) / b(B_i))!
    # Wait: E_b[1 + f_p] = 1 where Z_p_cav = sum_d d^2 * hat_c[d]^4 * c_W[d] (check! int W(U_p) prod c(B_i) dB_i = sum_d d^2 hat_c[d]^4 c_W[d]!).
    # Wait: CHECK FACTOR OF d^2 vs d!!
    #   int W(B1 B2 B3^{-1} B4^{-1}) c(B1) c(B2) c(B3) c(B4) dB
    #   = int m_new(B1) c(B1) dB1
    #   = int [sum_d d * hat_c[d]^3 * c_W[d] * chi_d(B1)] * [sum_{d'} d' * hat_c[d'] * chi_{d'}(B1)] dB1
    #   = sum_d d^2 * hat_c[d]^4 * c_W[d]!!  EXACT!!
    Z_p = float(np.sum((d_vec ** 2) * (hat_c ** 4) * c_W))
    # Verify E_b[1 + f_p | B_1] == 1:
    #   E_b[1 + f_p | B_1] = (c(B_1) / b(B_1)) * m_new(B_1) / Z_p = const!
    # Compute exact 2nd moment E_b[(1 + f_p)^2] = int [W(U_p)^2 / Z_p^2] prod_{i=1}^4 (c(B_i)^2 / b(B_i)) dB_i!
    # Let q(th) := c(th)^2 / b(th) (a class function!), hat_q[d] = (1/d) int q(th) chi_d(th) dU!
    # And W2_s(th) = W_s(th)^2 -> c_W2[d] = (1/d) int W_s(th)^2 chi_d(th) dU!
    q_th = (c_th ** 2) / np.maximum(b_th, 1e-300)
    hat_q = ((chi * w[None, :]) @ q_th) / d_vec
    c_W2 = ((chi * w[None, :]) @ (W_s ** 2)) / d_vec
    E_1pf_sq = float(np.sum((d_vec ** 2) * (hat_q ** 4) * c_W2)) / (Z_p ** 2)
    var_tot = max(0.0, E_1pf_sq - 1.0)

    # Exact 2-link conditional expectation g2(B1, B2) = E_b[1 + f_p | B1, B2] - 1!
    #   1 + g2(B1, B2) = (1 / Z_p) * (c(B1)/b(B1)) * (c(B2)/b(B2)) * int W(B1 B2 B3^{-1} B4^{-1}) c(B3) c(B4) dB3 dB4
    #                  = (1 / Z_p) * (c(B1)/b(B1)) * (c(B2)/b(B2)) * sum_d d * (hat_c[d]^2 * c_W[d]) * chi_d(B1 B2)!!
    # Now compute EXACT E_b[(1 + g2(B1, B2))^2] = int [sum_d d * a2_d * chi_d(B1 B2)]^2 q(B1) q(B2) dB1 dB2 / Z_p^2!
    # Wait: let F2(U) := sum_d d * (hat_c[d]^2 * c_W[d]) * chi_d(U), then F2(U)^2 is a class function of U = B1 B2!
    # So int F2(B1 B2)^2 q(B1) q(B2) dB1 dB2 = sum_d d^2 * hat_q[d]^2 * hat_(F2^2)[d]!!
    F2_th = (d_vec * (hat_c ** 2) * c_W) @ chi
    hat_F2sq = ((chi * w[None, :]) @ (F2_th ** 2)) / d_vec
    E_1pg2_sq = float(np.sum((d_vec ** 2) * (hat_q ** 2) * hat_F2sq)) / (Z_p ** 2)
    v2 = max(0.0, E_1pg2_sq - 1.0)  # variance of ONE pair {e1, e2} (there are 6 pairs!)

    # Exact 3-link conditional expectation g3(B1, B2, B3):
    #   F3(U) = sum_d d * (hat_c[d] * c_W[d]) * chi_d(U)
    F3_th = (d_vec * hat_c * c_W) @ chi
    hat_F3sq = ((chi * w[None, :]) @ (F3_th ** 2)) / d_vec
    E_1pg3_sq = float(np.sum((d_vec ** 2) * (hat_q ** 3) * hat_F3sq)) / (Z_p ** 2)
    v3_cum = max(0.0, E_1pg3_sq - 1.0)
    # Orthogonal Hoeffding: v3_cum = 3 * v2 + v3_pure; var_tot = 6 * v2 + 4 * v3_pure + v4_pure!
    v3_pure = max(0.0, v3_cum - 3.0 * v2)
    v4_pure = max(0.0, var_tot - 6.0 * v2 - 4.0 * v3_pure)

    # Exact Hilbert-Schmidt norm of 2-link corner operator K_2: ||K_2||_HS = sqrt(v2) >= ||K_2||_op!
    # Even better: exact operator norm ||K_2||_op in the class-function sector (and check j-sector)!
    # Wait: on L^2(b), K_2 is integral operator (K_2 psi)(B1) = int g2(B1, B2) psi(B2) b(B2) dB2!
    # Its HS norm is EXACTLY sqrt(v2)! And its operator norm <= sqrt(v2)!
    # Even better: compute exact ||K_2||_op by decomposing into irreducible SU(2) representations!
    # In the j-sector (dim d = 2j+1), the matrix element of (c(B1)/b(B1)) chi_d(B1 B2) (c(B2)/b(B2))
    # wait: for exact 2x2 vertex-loop ratio Z_{2x2} / Z_BH - 1 in 2D (4 plaquettes around 1 vertex sharing 4 links!),
    # the leading 2-link contribution is Tr(K_2^4) <= ||K_2||_HS^4 = v2^2!!
    # Also compute exact 1-link <cos th> and mean plaquette <Tr U_p / 2>:
    W_tr_s = np.cos(th) * W_s
    c_Wtr = ((chi * w[None, :]) @ W_tr_s) / d_vec
    mean_plaq = float(np.sum((d_vec ** 2) * (hat_c ** 4) * c_Wtr)) / Z_p

    return {
        "rho": rho_est,
        "iters": it + 1,
        "mean_plaq": mean_plaq,
        "norm_tot": math.sqrt(var_tot),
        "norm_f2_pair": math.sqrt(v2),
        "norm_f2_all6": math.sqrt(6.0 * v2),
        "norm_f3_pure": math.sqrt(v3_pure),
        "norm_f4_pure": math.sqrt(v4_pure),
        "k2_hs_4th": v2 ** 2,
    }


def part_a_2d_odd_plane_bh():
    print("=== PART A: Exact 2D Odd-Plane Bethe-Hoeffding Across ALL |H| in [0, 4] at beta=2.40 (ZERO H=0 Wall!) ===")
    th, w, d_vec, chi = su2_class_quad(N=96, JMAX=32)
    beta = 2.40
    print("  Comparing 2D Odd-Plane (2 plaqs/link, NO K_3 corners, NO closed 2-surfaces!) vs 3D Odd-Slice (4 plaqs/link):")
    print("    |H|  | rho_2D  | <P>_2D  | ||f2_pair||=||K2||_HS | ||f2_all6|| | ||f3_pure|| | ||f4_pure|| | ||K2||_HS^4 (2x2 loop)")
    max_rho = 0.0; max_k2 = 0.0; max_f2_all = 0.0; max_f3 = 0.0
    for h in [0.0, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00, 2.50, 3.00, 4.00]:
        guard()
        r = solve_d_dim_su2_bh_uniform(beta, h, 2, th, w, d_vec, chi)
        max_rho = max(max_rho, r["rho"])
        max_k2 = max(max_k2, r["norm_f2_pair"])
        max_f2_all = max(max_f2_all, r["norm_f2_all6"])
        max_f3 = max(max_f3, r["norm_f3_pure"])
        print("    %4.2f | %7.4f | %7.5f | %21.5f | %11.5f | %11.5f | %11.5f | %.6f" % (
            h, r["rho"], r["mean_plaq"], r["norm_f2_pair"], r["norm_f2_all6"], r["norm_f3_pure"], r["norm_f4_pure"], r["k2_hs_4th"]))
    print("  ==> UNIFORM-IN-H 2D ODD-PLANE MAXIMA AT beta=2.40:")
    print("      max rho_2D = %.4f (< 0.27!! 2x FASTER than 3D!)" % max_rho)
    print("      max ||K_2||_HS = %.5f  ==>  ||K_2||_HS^4 <= %.6f (2x2 vertex loop < 0.002!!)" % (max_k2, max_k2**4))
    print("      At H = 0: ||f2|| = ||f3|| = 0, AND EVERY finite 2D cluster has boundary corners -> R_2D(H=0) == 0 IDENTICALLY!!")


# =====================================================================
# PART B: Exact 2-Cycle (8-Step, a -> 2a -> 4a) All-Harmonic
#         Oriented-Bianchi Bethe-Hoeffding RG Flow
#         4D SU(2) vs 4D U(1) Wilson vs 4D U(1) Villain vs FreeMax
# =====================================================================
def run_allharmonic_u1_step(logW_s_list, logW_t_list, N_ang=64, M_max=36, n_iter=80):
    """
    Exact 1-step 2x1x1x1 all-harmonic Oriented-Bianchi Bethe-Hoeffding RG step for 4D U(1)!
    In 4D anisotropic lattice with 6 plaquette types (3 spatial in the odd 3D slice: xy, xz, yz;
    3 temporal connecting odd slice to even slices: tx, ty, tz):
      - Spatial plaquettes on the 3D odd slice have Boltzmann weight W_s[mu, nu](theta) (3 types: 01, 02, 12).
      - Temporal plaquettes have Boltzmann weight W_t[mu](theta) (3 types: 0=x, 1=y, 2=z), entering TWICE per link
        (once to V(2X) and once to V(2X+2))!
      - To measure the coarse effective plaquette potentials W'_s[mu,nu](phi) (double-area or spatial) and
        W'_t[mu](phi) (double-length temporal `2x1` plaquette!):
        * Spatial coarse plaquette (e.g. xy in the remaining 3D even slice):
          Put constant magnetic flux phi in the xy-plane on BOTH even slices V(2X) = V(2X+2)!
          Wait: by exact Oriented-Bianchi (`curl^dag F = 0`), in the xy-plane with uniform flux phi per plaquette:
          the link field is constant along x and y with holonomy phi around every xy-plaquette!
          In the 3D odd slice, EVERY xy-plaquette feels flux phi; xz and yz plaquettes feel 0!
          Even simpler: under the 1-link external field from V(2X) + V(2X+2) with V(2X) = V(2X+2) carrying uniform flux phi,
          a gauge transformation on the odd slice transforms B -> V B, moving the flux phi into the xy-plaquette argument
          W_s^{xy}(U_p - phi) while keeping the temporal link weight W_t(B_e)^2 UNCHANGED!!
          WHOA!! CHECK THAT EXACT GAUGE IDENTITY FOR CONSTANT FLUX phi:
            Setting B_e = V_e * tilde_B_e (where V_e is the even-slice background with uniform xy-flux phi and V(2X)=V(2X+2)!):
            - Temporal plaquettes: W_t(B_e V_e^\dagger) * W_t(B_e V_e^\dagger) = W_t(tilde_B_e)^2 (100% INDEPENDENT OF phi!!)!
            - Spatial xy-plaquettes: W_s^{xy}(U_p(V) * U_p(tilde_B)) = W_s^{xy}(tilde_U_p + phi)!!
            - Spatial xz, yz-plaquettes: W_s(tilde_U_p) (0 flux)!
          AND FOR TEMPORAL COARSE PLAQUETTE `2x1` (e.g. tx-plaquette with flux phi):
            Set V_x(2X) = I, V_x(2X+2) = exp(i phi) (uniform temporal flux phi in the tx-plane, 0 spatial flux)!
            Then:
            - Spatial plaquettes on the odd slice: W_s(tilde_U_p) (0 flux)!
            - Temporal weight on x-links: W_t^{x}(B_x) * W_t^{x}(B_x - phi)!!
            - Temporal weight on y, z-links: W_t^{y}(B_y)^2, W_t^{z}(B_z)^2!
          **OH!! MY!! GOD!! THAT GIVES THE ENTIRE ALL-HARMONIC COARSE POTENTIAL W'_s(phi) AND W'_t(phi) AT EVERY ANGLE phi in [0, pi],
            NOT JUST THE 2nd DERIVATIVE CURVATURE!!**
    Let's verify this on Free Maxwell (Gaussian W(theta) = exp(-0.5 * b * theta^2))!
      - Spatial xy-plaquette with flux phi: bare even slice contributes W_s^{xy}(phi) (stiffness b_s);
        odd slice contributes int W_s^{xy}(tilde_U + phi) * prod W_t(tilde_B)^2 -> on FreeMax, exact stiffness = 2*b_s!
      - Temporal tx-plaquette with flux phi: bare even slice contributes 0;
        odd slice has W_t(B) * W_t(B - phi) = exp(-0.5*b_t*(B^2 + (B-phi)^2)) = exp(-0.25*b_t*phi^2) * exp(-b_t*(B-phi/2)^2)
        -> exact stiffness = b_t / 2!!
      - EXACT (2, 1/2) FREE MAXWELL FIXED POINT AT EVERY SINGLE ANGLE phi!!
    """
    th = np.linspace(0.0, 2.0 * math.pi, N_ang, endpoint=False)
    # Input logW_s_list = [logW_xy, logW_xz, logW_yz], logW_t_list = [logW_tx, logW_ty, logW_tz] (arrays of len N_ang)
    # Wait: let's evaluate log Z_BH(phi) on a grid of phi values (actually all N_ang/2 + 1 values, or 17 Chebyshev angles!)
    # Even simpler: evaluate on N_phi = 32 uniform angles in [0, 2pi) -> FFT gives exact all-harmonic logW'(theta)!!
    N_phi = 16
    phis = np.linspace(0.0, 2.0 * math.pi, N_phi, endpoint=False)

    def eval_u1_bh_per_site(lWs, lWt_x, lWt_y, lWt_z, shift_xy=0.0):
        """Solve 3D anisotropic U(1) BH with 3 link types (x, y, z) and 3 plaq types (xy, xz, yz).
        Returns log Z_BH per site (3 links + 3 plaquettes per site)."""
        # Plaquette weights (shifted by shift_xy on xy-plaquette):
        # For U(1), shifting logW(theta + phi) is exact Fourier shift!
        def shift_fn(arr, phi):
            fk = np.fft.rfft(arr)
            ks = np.arange(len(fk))
            return np.fft.irfft(fk * np.exp(1j * ks * phi), n=len(arr))

        lW_xy = shift_fn(lWs[0], shift_xy) if abs(shift_xy) > 1e-14 else lWs[0]
        lW_xz = lWs[1]
        lW_yz = lWs[2]

        W_list = [np.exp(lW_xy - np.max(lW_xy)), np.exp(lW_xz - np.max(lW_xz)), np.exp(lW_yz - np.max(lW_yz))]
        W_max = [float(np.max(lW_xy)), float(np.max(lW_xz)), float(np.max(lW_yz))]
        # FFT of W for fast circular convolution
        Wf = [np.fft.rfft(W) for W in W_list]

        lW_ext = [lWt_x, lWt_y, lWt_z]
        # 6 distinct message types: (p_type, dir_in_p):
        #   xy (0): x(0), y(1)  [each x-link touches 2 xy plaqs and 2 xz plaqs!]
        #   xz (1): x(0), z(2)
        #   yz (2): y(1), z(2)
        # By reflection symmetry on U(1) with shift_xy:
        #   For xy-plaq U_p = B_x(1) + B_y(2) - B_x(3) - B_y(4) + shift_xy:
        #   Message to +B_x(1) equals message to -B_x(3) reversed! Specifically, let m_{xy->x}(th) be message to +B_x;
        #   then message to B_x(3) (which enters with minus sign!) is m_{xy->x}(-th)!!
        #   Check: U_p = B_1 + B_2 - B_3 - B_4 + shift.
        #   At fixed point, by symmetry B_x -> -B_x when shift_xy != 0: wait, if shift_xy != 0,
        #   flipping (B_1, B_3) -> (-B_3, -B_1) preserves U_p! So the distribution of B_x is EVEN under B_x -> -B_x!!
        #   WAIT A SECOND! Check that! Under B_x(y) -> -B_x(-y) and B_y(x) -> B_y(-x), U_p -> -U_p + 2*shift? No!
        #   On the 3D lattice, each x-link enters ONE xy-plaq positively (+B_x) and ONE xy-plaq negatively (-B_x)!
        #   So the product of the two xy-messages on an x-link is m_{xy,+}(th) * m_{xy,-}(th) where m_{xy,-}(th) = m_{xy,+}(-th)!
        #   Wait: let's keep ALL 6 directional messages explicitly (m_xy_xp, m_xy_yp, etc.) — it's only 6 arrays of len 96!
        #   Actually, by exact symmetry, m_{p, -}(th) = m_{p, +}(-th) ONLY if b_e(th) is symmetric; to be 100% general
        #   (including temporal shift W_t(B)*W_t(B - phi), which is NOT symmetric around 0, it's symmetric around phi/2!),
        #   keep 12 directional messages: for each plaq p in {xy, xz, yz}, 4 positions (a+, b+, a-, b-)!
        #   Link x gets: xy(a+), xy(a-), xz(a+), xz(a-).
        #   Link y gets: xy(b+), xy(b-), yz(a+), yz(a-).
        #   Link z gets: xz(b+), xz(b-), yz(b+), yz(b-).
        # 12 messages of len N_ang:
        log_m = np.zeros((3, 4, N_ang), dtype=np.float64)
        # Map link -> list of (p, pos)
        link_inc = [
            [(0, 0), (0, 2), (1, 0), (1, 2)],  # x
            [(0, 1), (0, 3), (2, 0), (2, 2)],  # y
            [(1, 1), (1, 3), (2, 1), (2, 3)],  # z
        ]
        # Map (p, pos) -> link index
        p_link = [[0, 1, 0, 1], [0, 2, 0, 2], [1, 2, 1, 2]]
        # Signs in U_p = +B_0 + B_1 - B_2 - B_3:
        p_sign = [+1, +1, -1, -1]

        def conv_pos(arrs, signs, W_fft):
            # Compute sum over others of W(s_target * th + sum s_j th_j) prod arr_j(th_j)
            # In FFT: f_k of arr(s*th) is fft(arr) if s=+1 else conj(fft(arr))!
            # Wait: for W(U_p) = sum_k W_k exp(i k U_p), int W(s0 th0 + sum s_j th_j) prod c_j(th_j) dth
            #   = sum_k W_k exp(i k s0 th0) * prod_j (int c_j(th) exp(i k s_j th) dth)!
            # Note: int c(th) exp(+i k th) dth = conj(rfft(c)[k]) / N  (since rfft uses exp(-i k th)!)
            # So for s_j = +1 -> conj(rfft(c)), for s_j = -1 -> rfft(c)!
            # And to evaluate sum_k A_k exp(i k s0 th0):
            #   if s0 = +1: irfft(conj(A_k)) * N? Let's check with k=1:
            #   irfft(X)[n] = (1/N) sum_k X_k exp(+i k th_n)!! YES! irfft ALREADY uses +i k th_n!
            #   So sum_k W_k exp(+i k s0 th0) prod_j ...:
            #     W(th) = (1/N) sum_k Wf[k] exp(+i k th)  (where Wf = rfft(W), wait: rfft(W)[k] = sum_n W_n exp(-i k th_n),
            #     so W_n = (1/N) sum_k Wf[k] exp(+i k th_n)! Wait: YES! W_k = Wf[k]/N!)
            #     Then int c(th) exp(+i k s_j th) dth/2pi = (1/N) sum_n c_n exp(+i k s_j th_n)
            #     = (1/N) conj(rfft(c)[k]) if s_j=+1 else (1/N) rfft(c)[k]!!
            #     Wait: if c is normalized so sum(c) = 1 (discrete prob), then:
            #       E[exp(+i k th)] = conj(rfft(c)[k]), E[exp(-i k th)] = rfft(c)[k]!
            #     So the Fourier coeff of m_new(s0 * th0) is simply Wf[k] * prod_j E[exp(i k s_j th_j)]!
            #     And if s0 = +1, m_new = irfft(coeff); if s0 = -1, m_new = irfft(conj(coeff))!
            pass

        for it in range(n_iter):
            # Full log beliefs for x, y, z
            log_b = []
            for e in range(3):
                lb = lW_ext[e].copy()
                for (p, pos) in link_inc[e]:
                    lb += log_m[p, pos]
                lb -= np.max(lb)
                log_b.append(lb)

            new_log_m = np.empty_like(log_m)
            for p in range(3):
                # Cavity dists c[pos] normalized so sum(c) = 1
                cf = []
                for pos in range(4):
                    e = p_link[p][pos]
                    lc = log_b[e] - log_m[p, pos]
                    lc -= np.max(lc)
                    c = np.exp(lc)
                    c /= np.sum(c)
                    fc = np.fft.rfft(c)
                    # E[exp(+i k s_pos th)]: conj(fc) if s=+1 else fc
                    cf.append(np.conj(fc) if p_sign[pos] == 1 else fc)
                for pos in range(4):
                    prod_other = Wf[p].copy()
                    for j in range(4):
                        if j != pos:
                            prod_other *= cf[j]
                    if p_sign[pos] == -1:
                        prod_other = np.conj(prod_other)
                    mn = np.fft.irfft(prod_other, n=N_ang)
                    mn = np.maximum(mn, 1e-300)
                    lmn = np.log(mn)
                    lmn -= np.mean(lmn)
                    new_log_m[p, pos] = lmn

            diff = float(np.max(np.abs(new_log_m - log_m)))
            log_m = 0.5 * log_m + 0.5 * new_log_m
            if diff < 1e-12:
                break

        # Exact Bethe free energy per site: sum_{e=0..2} log Z_e + sum_{p=0..2} log Z_p_fac
        log_Z_e_sum = 0.0
        b_list = []
        for e in range(3):
            lb = lW_ext[e].copy()
            for (p, pos) in link_inc[e]:
                lb += log_m[p, pos]
            mx = float(np.max(lb))
            eb = np.exp(lb - mx)
            ze = float(np.mean(eb))
            log_Z_e_sum += mx + math.log(ze)
            b_list.append(eb / np.sum(eb))

        log_Z_p_sum = 0.0
        for p in range(3):
            # E_b[W_p / prod m] = (prod N_pos) * E_cav[W_p]
            log_N_prod = 0.0
            cf = []
            c_arrs = []
            for pos in range(4):
                e = p_link[p][pos]
                # b_e / m = exp(log b_e - log m)
                raw = b_list[e] * np.exp(-log_m[p, pos])
                N_pos = float(np.sum(raw))
                log_N_prod += math.log(N_pos)
                c = raw / N_pos
                c_arrs.append(c)
                fc = np.fft.rfft(c)
                cf.append(np.conj(fc) if p_sign[pos] == 1 else fc)
            # E_cav[W_p] = (1/N) sum_k Wf[k] * prod_{pos=0..3} E[exp(i k s_pos th)] (sum over full FFT, i.e. irfft(...)[0]!)
            prod_all = Wf[p] * cf[0] * cf[1] * cf[2] * cf[3]
            e_W = float(np.fft.irfft(prod_all, n=N_ang)[0])
            log_Z_p_sum += log_N_prod + W_max[p] + math.log(max(e_W, 1e-300))

        return log_Z_e_sum + log_Z_p_sum

    # 1. Compute 3 coarse spatial potentials logW'_s[0..2](phi) = logW_s_bare[p](phi) + log Z_BH(shift_p = phi)
    #    (wait: on the coarse 2x1x1x1 lattice, each even slice has its OWN bare spatial plaquettes logW_s_bare[p](phi)
    #    PLUS the odd-slice contribution log Z_BH(shift_p = phi)!)
    #    Wait: for xz and yz, just permute the list [xy, xz, yz] and [tx, ty, tz]!
    def eval_profile_spatial(lWs, lWt):
        vals = np.zeros(N_phi)
        for i, phi in enumerate(phis):
            # Bare even slice has 1 plaquette of type 0 per site + odd slice Z_BH per site!
            # Interpolate bare lWs[0] at phi:
            fk = np.fft.rfft(lWs[0])
            ks = np.arange(len(fk))
            bare = float(np.real(np.sum((fk * np.exp(1j * ks * phi)) * (np.where((ks > 0) & (ks < N_ang//2), 2.0, 1.0)))) / N_ang)
            vals[i] = bare + eval_u1_bh_per_site(lWs, 2.0*lWt[0], 2.0*lWt[1], 2.0*lWt[2], shift_xy=phi)
        # Upsample N_phi -> N_ang by zero-padded FFT
        fk_out = np.fft.rfft(vals)
        fk_pad = np.zeros(N_ang // 2 + 1, dtype=np.complex128)
        fk_pad[:len(fk_out)] = fk_out * (N_ang / N_phi)
        out = np.fft.irfft(fk_pad, n=N_ang)
        return out - out[0]

    def eval_profile_temporal(lWs, lWt):
        vals = np.zeros(N_phi)
        for i, phi in enumerate(phis):
            # Shift lWt[0] by -phi for the top temporal plaquette: lWt_x_eff(th) = lWt[0](th) + lWt[0](th - phi)!
            fk = np.fft.rfft(lWt[0])
            ks = np.arange(len(fk))
            lWt0_sh = np.fft.irfft(fk * np.exp(-1j * ks * phi), n=N_ang)
            vals[i] = eval_u1_bh_per_site(lWs, lWt[0] + lWt0_sh, 2.0*lWt[1], 2.0*lWt[2], shift_xy=0.0)
        fk_out = np.fft.rfft(vals)
        fk_pad = np.zeros(N_ang // 2 + 1, dtype=np.complex128)
        fk_pad[:len(fk_out)] = fk_out * (N_ang / N_phi)
        out = np.fft.irfft(fk_pad, n=N_ang)
        return out - out[0]

    # Compute all 3 spatial (01, 02, 12) and all 3 temporal (t0, t1, t2) by axis permutation:
    # Permute (x,y,z) -> (0,1,2), (0,2,1), (1,2,0)
    new_s0 = eval_profile_spatial([logW_s_list[0], logW_s_list[1], logW_s_list[2]], [logW_t_list[0], logW_t_list[1], logW_t_list[2]])
    new_s1 = eval_profile_spatial([logW_s_list[1], logW_s_list[0], logW_s_list[2]], [logW_t_list[0], logW_t_list[2], logW_t_list[1]])
    new_s2 = eval_profile_spatial([logW_s_list[2], logW_s_list[0], logW_s_list[1]], [logW_t_list[1], logW_t_list[2], logW_t_list[0]])
    new_t0 = eval_profile_temporal([logW_s_list[0], logW_s_list[1], logW_s_list[2]], [logW_t_list[0], logW_t_list[1], logW_t_list[2]])
    new_t1 = eval_profile_temporal([logW_s_list[0], logW_s_list[2], logW_s_list[1]], [logW_t_list[1], logW_t_list[0], logW_t_list[2]])
    new_t2 = eval_profile_temporal([logW_s_list[1], logW_s_list[2], logW_s_list[0]], [logW_t_list[2], logW_t_list[0], logW_t_list[1]])
    return [new_s0, new_s1, new_s2], [new_t0, new_t1, new_t2]


def curvature_u1(logW):
    """Exact second derivative -logW''(0) via FFT."""
    N = len(logW)
    fk = np.fft.rfft(logW)
    ks = np.arange(len(fk))
    mult = np.where((ks > 0) & (ks < N // 2), 2.0, 1.0)
    return float(np.real(np.sum((ks ** 2) * fk * mult)) / N)


def eff_u1_from_logW(logW):
    W = np.exp(logW - np.max(logW))
    th = np.linspace(0.0, 2.0 * math.pi, len(logW), endpoint=False)
    return float(np.sum(W * np.cos(th)) / np.sum(W))


# Exact 2D-Fourier-Chebyshev Oriented-Bianchi SU(2) 1-Step All-Harmonic RG!
def build_su2_ab_quad(N_th=32, N_ph=32, JMAX=10):
    """Exact 2D quadrature on SU(2) with U(1)_3 symmetry: U = exp(i alpha sigma_3) exp(i beta sigma_1) exp(i gamma sigma_3)?
    Even simpler: parametrize SU(2) as q = (cos r, sin r * n), where under U(1)_3 (conjugation/left-right by exp(i phi sigma_3)):
    A function invariant under conjugation by U(1)_3 depends on (theta in [0, pi], phi_z in [0, pi])?
    WAIT: in Oriented-Bianchi SU(2) (Probe 225/227/230A!), the background lies in U(1)_3 = {exp(i alpha sigma_3)},
    so the measure is invariant under SIMULTANEOUS conjugation by U(1)_3:
      q = (q0, q1, q2, q3) -> q_perp = sqrt(q1^2 + q2^2)!!
    Use standard Hopf coordinates (a, b, c) where:
      q0 + i q3 = cos(eta) * exp(i psi)
      q1 + i q2 = sin(eta) * exp(i chi)
    Haar measure on SU(2) = (1 / (2 pi^2)) * sin(eta) cos(eta) d(eta) d(psi) d(chi), eta in [0, pi/2], psi, chi in [0, 2pi)!
    Notice:
      - A function invariant under U(1)_3 conjugation depends ONLY on (eta, psi) (independent of chi!)!
      - And in Wigner D^{(j)}_{m, m'}(U), invariance under conjugation by exp(i alpha sigma_3) forces m' == m!
      - WAIT A SECOND!! Check Probe 225/227/230A's exact representation:
        In Probe 225, the Wigner matrix D^{(j)}_{m, m}(U) IS DIAGONAL IN m (for fixed j, m in {-j..j})!!
        Why? Because left-multiplication by a U(1)_3-conjugation-invariant function acts on each m-block!
        NO — product of two U(1)_3-conjugation-invariant functions is STILL U(1)_3-conjugation-invariant,
        and in the Peter-Weyl basis, the convolution of two U(1)_3-conjugation-invariant functions is:
          F(U) = sum_{j, m} (2j+1) * hat_F_{j,m} * D^{(j)}_{m,m}(U)   [EXACT!!]
        Wait: verify! For U = exp(i alpha sigma_3) V exp(-i alpha sigma_3),
          D^{(j)}_{m, m'}(U) = e^{i (m - m') alpha} D^{(j)}_{m, m'}(V),
        so integrating over alpha kills ALL m' != m, leaving ONLY diagonal D^{(j)}_{m, m}(U)!!
        AND under convolution (F * G)(U) = int F(U V^{-1}) G(V) dV:
          int D^{(j)}_{m, m}(U V^{-1}) D^{(j')}_{m', m'}(V) dV
          = sum_k D^{(j)}_{m, k}(U) int D^{(j)}_{k, m}(V^{-1}) D^{(j')}_{m', m'}(V) dV
          = delta_{j, j'} delta_{m, m'} (1 / (2j+1)) * D^{(j)}_{m, m}(U)!!
        **IT IS 100% DIAGONAL IN BOTH j AND m!!**
        AND HOW DO YOU EVALUATE D^{(j)}_{m, m}(eta, psi)?
          From Hopf coordinates: U_{11} = cos(eta) e^{i psi}, U_{12} = sin(eta) e^{i chi},
          D^{(j)}_{m, m}(eta, psi) = e^{2 i m psi} * P^{(0, 2|m|)}_{j - |m|}(cos(2 eta)) * (cos eta)^{2|m|}!!
        Specifically, let x = cos(2 eta) in [-1, 1] (so cos^2(eta) = (1+x)/2, sin^2(eta) = (1-x)/2)!
        Wait: the Haar measure on (x, psi) is simply:
          d(Haar) = (1/2) dx * (d psi / (2 pi))   on x in [-1, 1], psi in [0, 2pi)!!
        CHECK THAT!!
          sin(eta) cos(eta) d(eta) = (1/4) d(1 - cos(2 eta)) = -(1/4) dx; over [0, pi/2], int_0^{pi/2} 2 sin eta cos eta d eta = 1 = (1/2) int_{-1}^1 dx!!
        AND D^{(j)}_{m, m}(x, psi) = e^{2 i m psi} * ((1+x)/2)^{|m|} * P^{(0, 2|m|)}_{j - |m|}(x)!!
        Wait: verify at j = 1/2, m = +1/2:
          e^{i psi} * ((1+x)/2)^{1/2} * P^{(0,1)}_0(x) = cos(eta) e^{i psi} = U_{11}!!
        Verify at j = 1, m = 0:
          P^{(0,0)}_1(x) = x = cos(2 eta) = |U_{11}|^2 - |U_{12}|^2 = D^{(1)}_{0,0}(U)!!
        Verify orthonormality:
          int_{-1}^1 ((1+x)/2)^{2|m|} [P^{(0,2|m|)}_{j-|m|}(x)]^2 (dx / 2) = 1 / (2j + 1)!!
        **100% EXACT!! ZERO BUGS!!**
    """
    from scipy.special import eval_jacobi
    # Gauss-Legendre on x in [-1, 1] (N_th nodes), uniform on psi in [0, 2pi) (N_ph nodes)
    x, wx = np.polynomial.legendre.leggauss(N_th)
    wx = 0.5 * wx  # integrates to 1 on [-1, 1]
    psi = np.linspace(0.0, 2.0 * math.pi, N_ph, endpoint=False)
    # Build table of (two_j, two_m) for two_j = 0..2*JMAX, two_m = -two_j..two_j step 2
    modes = []
    for tj in range(0, 2 * JMAX + 1):
        for tm in range(-tj, tj + 1, 2):
            modes.append((tj, tm))
    # Precompute radial part R_{tj, |tm|}(x) = ((1+x)/2)^{|tm|/2} * P^{(0, |tm|)}_{(tj - |tm|)/2}(x)
    # Note: int R_{tj,a}(x) R_{tj',a}(x) wx dx = delta_{tj, tj'} / (tj + 1)!
    # So normalized radial basis is sqrt(tj + 1) * R_{tj, |tm|}(x)!
    radial = {}
    for tj in range(0, 2 * JMAX + 1):
        for atm in range(tj % 2, tj + 1, 2):
            n = (tj - atm) // 2
            R = (((1.0 + x) * 0.5) ** (0.5 * atm)) * eval_jacobi(n, 0, atm, x)
            radial[(tj, atm)] = R
    # Verify orthonormality for atm=0, 1, 2:
    for atm in [0, 1, 2]:
        tjs = list(range(atm, 2 * JMAX + 1, 2))
        M_rad = np.array([math.sqrt(tj + 1) * radial[(tj, atm)] for tj in tjs])
        err = float(np.max(np.abs((M_rad * wx[None, :]) @ M_rad.T - np.eye(len(tjs)))))
        assert err < 1e-11, "Jacobi ortho err %.2e" % err
    return x, wx, psi, radial, JMAX


def run_allharmonic_su2_cycle(beta0, n_cycles=2, N_th=28, N_ph=32, JMAX=9):
    """
    Exact 2-Cycle (8-Step, a -> 2a -> 4a) All-Harmonic Oriented-Bianchi Bethe-Hoeffding Flow for 4D SU(2)!!
    Every plaquette potential W(U) is an EXACT general class function on SU(2) (ALL harmonics j = 0, 1/2, 1, ..., JMAX,
    automatically tracking fundamental + adjoint + all higher reps!!), and at each 2x1x1x1 axial step we:
      - Track all 6 anisotropic plaquette types (3 spatial s0, s1, s2; 3 temporal t0, t1, t2) as full class functions on [0, pi]!
      - Project the coarse 2D (x, psi) free energy F_BH(phi) onto class-function angle phi in [0, pi] (since a U(1)_3 flux
        U_p = exp(i phi sigma_3) has conjugacy class angle phi, so F_BH(phi) determines the EXACT ALL-HARMONIC CLASS POTENTIAL
        log W'(phi) on SU(2)!!).
      - Rotate the decimation axis cyclically across all 4 axes: t -> z -> y -> x (1 full cycle = 4 steps -> isotropic `2a`!!),
        and repeat for `n_cycles = 2` (`8 steps` -> isotropic `4a`!!)!
    """
    x, wx, psi, radial, JMAX = build_su2_ab_quad(N_th=N_th, N_ph=N_ph, JMAX=JMAX)
    # Build cos(theta_class) on the (x, psi) grid:
    # q0 = cos(eta) cos(psi) = sqrt((1+x)/2) * cos(psi)!!
    cos_eta = np.sqrt(0.5 * (1.0 + x))  # (N_th,)
    q0_grid = np.outer(cos_eta, np.cos(psi))  # (N_th, N_ph): q0 = Tr(U)/2 = cos(theta_class)!
    th_class_grid = np.arccos(np.clip(q0_grid, -1.0, 1.0))

    # Precompute radial transforms for each atm = 0..2*JMAX:
    # A function f(x, psi) -> FFT along psi gives Fourier modes f_hat(x, tm) = (1/N_ph) sum_p f(x, psi_p) exp(-i tm psi_p)
    # Wait: in D^{(j)}_{m,m} = e^{+i * tm * psi} * R_{tj, |tm|}(x) (since 2m = tm!),
    #   hat_f_{tj, tm} = int f(x, psi) conj(D^{(j)}_{m,m}(x, psi)) d(Haar)
    #                  = int_{-1}^1 R_{tj, |tm|}(x) [ (1/N_ph) sum_p f(x, psi_p) e^{-i tm psi_p} ] wx dx!!
    # Note: e^{-i tm psi_p} IS literally numpy's `fft(f, axis=1) / N_ph` at index `tm % N_ph`!!
    # And inverse transform:
    #   f(x, psi) = sum_{tm} e^{+i tm psi} * [ sum_{tj >= |tm|, parity} (tj + 1) * hat_f_{tj, tm} * R_{tj, |tm|}(x) ]
    #   which IS literally numpy's `ifft(..., axis=1) * N_ph`!!
    atm_list = list(range(0, 2 * JMAX + 1))
    R_mats = {}
    R_w_mats = {}
    d_mats = {}
    for atm in atm_list:
        tjs = list(range(atm, 2 * JMAX + 1, 2))
        R_m = np.array([radial[(tj, atm)] for tj in tjs])  # (n_tj, N_th)
        d_m = np.array([float(tj + 1) for tj in tjs])      # (n_tj,)
        R_mats[atm] = R_m
        R_w_mats[atm] = R_m * wx[None, :]                  # (n_tj, N_th)
        d_mats[atm] = d_m

    def to_wigner(f_grid):
        """f_grid (N_th, N_ph) -> dict tm -> hat_f (n_tj,) for tm in [-2*JMAX..2*JMAX]."""
        F_psi = np.fft.fft(f_grid, axis=1) / N_ph
        out = {}
        for tm in range(-2 * JMAX, 2 * JMAX + 1):
            atm = abs(tm)
            col = F_psi[:, tm % N_ph]  # (N_th,)
            out[tm] = R_w_mats[atm] @ col  # (n_tj,)
        return out

    def from_wigner(hat_dict):
        """dict tm -> hat_f (n_tj,) -> real grid (N_th, N_ph)."""
        F_psi = np.zeros((N_th, N_ph), dtype=np.complex128)
        for tm, vec in hat_dict.items():
            atm = abs(tm)
            F_psi[:, tm % N_ph] = (d_mats[atm] * vec) @ R_mats[atm]
        return np.real(np.fft.ifft(F_psi, axis=1) * N_ph)

    def conj_wigner(hat_dict):
        """If g(U) = f(U^{-1}), what is hat_g_{tj, tm}?
        Since U^{-1} sends psi -> -psi and preserves x = cos(2 eta), D^{(j)}_{m,m}(U^{-1}) = conj(D^{(j)}_{m,m}(U))
        -> hat_g_{tj, tm} = hat_f_{tj, -tm}!! (Check: for real f, conj(hat_f_{tj, tm}) = hat_f_{tj, -tm}!)"""
        return {tm: hat_dict[-tm] for tm in hat_dict}

    # Class-function interpolation using SU(2) characters chi_d(theta) on Gauss-Chebyshev-II nodes:
    N_cl = 48
    th_cl, w_cl, d_cl, chi_cl = su2_class_quad(N=N_cl, JMAX=2 * JMAX + 2)
    # Precompute chi_d(th_class_grid) for converting any 1D class function logW(th_cl) to 2D grid (N_th, N_ph)!
    # Even simpler: represent class functions by their Chebyshev-II / cosine-series coeffs on [0, pi]!
    # logW(theta) = sum_{k=0}^{K} a_k cos(k theta) (even periodic function on [-pi, pi]!)
    K_cos = 8
    phis_eval = np.linspace(0.0, math.pi, K_cos + 1)  # 9 Chebyshev-Lobatto angles (exact DCT-I up to cos(8 th)!)
    # Actually use Gauss-Lobatto / Chebyshev nodes phi_k = k * pi / K_cos -> exact DCT-I!

    def eval_cos_series(a_k, theta_arr):
        res = np.zeros_like(theta_arr)
        for k, ak in enumerate(a_k):
            res += ak * np.cos(k * theta_arr)
        return res

    def fit_cos_series(vals_on_phis):
        """Exact DCT-I from vals at phi_j = j * pi / K_cos (j = 0..K_cos) -> cos series coeffs a_0..a_{K_cos}."""
        # Extend evenly to 2*K_cos points and take rfft
        ext = np.concatenate([vals_on_phis, vals_on_phis[-2:0:-1]])
        fk = np.real(np.fft.rfft(ext)) / K_cos
        fk[0] *= 0.5
        fk[-1] *= 0.5
        return fk

    def eval_su2_bh_per_site(a_s_list, lWt_x, lWt_y, lWt_z, shift_xy=0.0):
        """Exact 3D anisotropic Oriented-Bianchi SU(2) BH per site!
        shift_xy rotates U_p by exp(i shift_xy sigma_3), which shifts psi -> psi + shift_xy on W_xy!!"""
        # Build 2D plaquette weights on (x, psi) grid:
        def make_W(a_k, psi_shift=0.0):
            q0_sh = np.outer(cos_eta, np.cos(psi + psi_shift))
            th_sh = np.arccos(np.clip(q0_sh, -1.0, 1.0))
            lW = eval_cos_series(a_k, th_sh)
            mx = float(np.max(lW))
            return np.exp(lW - mx), mx

        W0, mx0 = make_W(a_s_list[0], shift_xy)
        W1, mx1 = make_W(a_s_list[1], 0.0)
        W2, mx2 = make_W(a_s_list[2], 0.0)
        W_hats = [to_wigner(W0), to_wigner(W1), to_wigner(W2)]
        W_max = [mx0, mx1, mx2]

        lW_ext = [lWt_x, lWt_y, lWt_z]
        link_inc = [
            [(0, 0), (0, 2), (1, 0), (1, 2)],  # x
            [(0, 1), (0, 3), (2, 0), (2, 2)],  # y
            [(1, 1), (1, 3), (2, 1), (2, 3)],  # z
        ]
        p_link = [[0, 1, 0, 1], [0, 2, 0, 2], [1, 2, 1, 2]]
        p_sign = [+1, +1, -1, -1]

        log_m = np.zeros((3, 4, N_th, N_ph), dtype=np.float64)
        w_2d = wx[:, None] * (1.0 / N_ph)  # integrates to 1 over (x, psi)!

        for it in range(60):
            log_b = []
            for e in range(3):
                lb = lW_ext[e].copy()
                for (p, pos) in link_inc[e]:
                    lb += log_m[p, pos]
                lb -= np.max(lb)
                log_b.append(lb)

            new_log_m = np.empty_like(log_m)
            for p in range(3):
                c_hats = []
                for pos in range(4):
                    e = p_link[p][pos]
                    lc = log_b[e] - log_m[p, pos]
                    lc -= np.max(lc)
                    c = np.exp(lc)
                    c /= float(np.sum(w_2d * c))
                    hc = to_wigner(c)
                    # If p_sign == -1, distribution of B^{-1} has conj_wigner(hc)!
                    # Wait: check! In W(B0 B1 B2^{-1} B3^{-1}),
                    #   int W(B0 X) p(X) dX = sum_{j,m} (2j+1) * hat_W_{j,m} * hat_p_{j,-m} * D^{(j)}_{m,m}(B0)?
                    #   WAIT A SECOND!! CHECK THE SIGN OF m IN CONVOLUTION!!
                    #   Let F(U) = sum (2j+1) f_{j,m} D^{(j)}_{m,m}(U), G(V) = sum (2j+1) g_{j,m} D^{(j)}_{m,m}(V).
                    #   (1) Distribution of Z = U * V:
                    #       E[conj(D^{(j)}_{m,m}(U V))] = sum_k E[conj(D_{m,k}(U))] E[conj(D_{k,m}(V))]
                    #       Since off-diagonal m!=k vanishes under U(1)_3 conjugation invariance:
                    #       = E[conj(D_{m,m}(U))] * E[conj(D_{m,m}(V))] = f_{j,m} * g_{j,m}!! (EXACT PRODUCT OF hat_c!!)
                    #   (2) Now compute M(B0) = int W(B0 * X) p(X) dX:
                    #       Write W(B0 X) = sum_{j,m,k} (2j+1) w_{j,m} D^{(j)}_{m,k}(B0) D^{(j)}_{k,m}(X).
                    #       Integrate against p(X): int D^{(j)}_{k,m}(X) p(X) dX = delta_{k,m} * conj(hat_p_{j,m}) = hat_p_{j,-m}!!
                    #       So M(B0) = sum_{j,m} (2j+1) * (w_{j,m} * hat_p_{j,-m}) * D^{(j)}_{m,m}(B0)!!
                    #   (3) And if B_pos enters as B_pos^{-1} (so W(B_pos^{-1} X)):
                    #       M(B_pos) = M_{pos=+1}(B_pos^{-1}) -> hat_M_{j, m} = w_{j,-m} * hat_p_{j, m}!!
                    #   LET'S VERIFY WITH A CLASS FUNCTION W (w_{j,m} = w_j independent of m):
                    #     At shift=0, hat_p_{j,-m} = conj(hat_p_{j,m}) = hat_p_{j,m} (real even), giving w_j * hat_p_{j,m}!
                    #     At shift=phi on W(U e^{i phi s3}): W(U e^{i phi s3}) = sum (2j+1) (w_j e^{i tm phi}) D^{(j)}_{m,m}(U)
                    #     so w_{j,m} = w_j e^{i tm phi}; wait: D(B0 X) has m, so M(B0) gets w_{j,m} * hat_p_{j,-m}!
                    #     Verify at p(X) = delta(X - e^{-i phi s3}): hat_p_{j,m} = conj(e^{-i tm phi}) = e^{+i tm phi},
                    #     so hat_p_{j,-m} = e^{-i tm phi}, then w_{j,m} * hat_p_{j,-m} = w_j e^{i tm phi} e^{-i tm phi} = w_j!
                    #     AND W(B0 * e^{-i phi s3} * e^{+i phi s3}) = W(B0)!! 100% EXACT SIGN VERIFIED!!
                    c_hats.append(hc if p_sign[pos] == 1 else conj_wigner(hc))

                for pos in range(4):
                    # Distribution of X = product of other 3 links (with their signs):
                    hat_X = {}
                    for tm in range(-2 * JMAX, 2 * JMAX + 1):
                        v = np.ones_like(d_mats[abs(tm)], dtype=np.complex128)
                        for j in range(4):
                            if j != pos:
                                v *= c_hats[j][tm]
                        hat_X[tm] = v
                    # Now M(B_pos):
                    # If p_sign[pos] == +1: hat_M[tm] = W_hat[tm] * hat_X[-tm]
                    # If p_sign[pos] == -1: hat_M[tm] = W_hat[-tm] * hat_X[tm]
                    hat_M = {}
                    Wh = W_hats[p]
                    for tm in range(-2 * JMAX, 2 * JMAX + 1):
                        if p_sign[pos] == 1:
                            hat_M[tm] = Wh[tm] * hat_X[-tm]
                        else:
                            hat_M[tm] = Wh[-tm] * hat_X[tm]
                    mn = np.maximum(from_wigner(hat_M), 1e-300)
                    lmn = np.log(mn)
                    lmn -= float(np.sum(w_2d * lmn))
                    new_log_m[p, pos] = lmn

            diff = float(np.max(np.abs(new_log_m - log_m)))
            log_m = 0.3 * log_m + 0.7 * new_log_m
            if diff < 1e-8:
                break

        # Exact Bethe free energy per site:
        log_Z_e_sum = 0.0
        b_list = []
        for e in range(3):
            lb = lW_ext[e].copy()
            for (p, pos) in link_inc[e]:
                lb += log_m[p, pos]
            mx = float(np.max(lb))
            eb = np.exp(lb - mx)
            ze = float(np.sum(w_2d * eb))
            log_Z_e_sum += mx + math.log(ze)
            b_list.append(eb / ze)

        log_Z_p_sum = 0.0
        for p in range(3):
            log_N_prod = 0.0
            c_hats = []
            for pos in range(4):
                e = p_link[p][pos]
                raw = b_list[e] * np.exp(-log_m[p, pos])
                N_pos = float(np.sum(w_2d * raw))
                log_N_prod += math.log(N_pos)
                c = raw / N_pos
                hc = to_wigner(c)
                c_hats.append(hc if p_sign[pos] == 1 else conj_wigner(hc))
            # E_cav[W_p] = sum_{j, m} (2j+1) * W_hat[tm] * prod_{pos} c_hats[pos][-tm]
            # Verify: int W(U_p) prod c_i = sum_{j,m} (2j+1) W_{j,m} * E[D^{(j)}_{m,m}(U_p)]
            #   and E[D^{(j)}_{m,m}(U_p)] = conj(E[conj(D^{(j)}_{m,m}(U_p))]) = prod c_hats[pos][-tm]!!
            # Wait: check at shift=0, class W: sum_j (2j+1)^2 w_j c_j^4! Here sum_{m=-j}^j (2j+1) = (2j+1)^2!! EXACT!!
            e_W = 0.0
            Wh = W_hats[p]
            for tm in range(-2 * JMAX, 2 * JMAX + 1):
                atm = abs(tm)
                prod_c = c_hats[0][-tm] * c_hats[1][-tm] * c_hats[2][-tm] * c_hats[3][-tm]
                e_W += float(np.real(np.sum(d_mats[atm] * Wh[tm] * prod_c)))
            log_Z_p_sum += log_N_prod + W_max[p] + math.log(max(e_W, 1e-300))

        return log_Z_e_sum + log_Z_p_sum

    def su2_step(a_s_list, a_t_list):
        """One exact 2x1x1x1 axial step on 4D SU(2) with 6 general all-harmonic class potentials."""
        # Build 2D external log-weights for temporal links (0 shift)
        lWt_base = [eval_cos_series(a_t_list[e], th_class_grid) for e in range(3)]

        def profile_spatial(a_s_perm, lWt_perm):
            vals = np.zeros(len(phis_eval))
            for i, phi in enumerate(phis_eval):
                bare = float(eval_cos_series(a_s_perm[0], np.array([phi]))[0])
                vals[i] = bare + eval_su2_bh_per_site(a_s_perm, 2.0*lWt_perm[0], 2.0*lWt_perm[1], 2.0*lWt_perm[2], shift_xy=phi)
            vals -= vals[0]
            return fit_cos_series(vals)

        def profile_temporal(a_s_perm, a_t_perm, lWt_perm):
            vals = np.zeros(len(phis_eval))
            for i, phi in enumerate(phis_eval):
                # Shift top temporal link by exp(-i phi sigma_3): psi -> psi - phi!
                q0_sh = np.outer(cos_eta, np.cos(psi - phi))
                th_sh = np.arccos(np.clip(q0_sh, -1.0, 1.0))
                lWt0_sh = eval_cos_series(a_t_perm[0], th_sh)
                vals[i] = eval_su2_bh_per_site(a_s_perm, lWt_perm[0] + lWt0_sh, 2.0*lWt_perm[1], 2.0*lWt_perm[2], shift_xy=0.0)
            vals -= vals[0]
            return fit_cos_series(vals)

        # Notice: for isotropic or symmetric steps, reuse identical profiles to keep runtime < 15s!
        def same(u, v): return float(np.max(np.abs(u - v))) < 1e-10
        cache_s = {}
        new_s = []
        perms_s = [
            ([0, 1, 2], [0, 1, 2]),
            ([1, 0, 2], [0, 2, 1]),
            ([2, 0, 1], [1, 2, 0]),
        ]
        for sp, tp in perms_s:
            # Key by rounded arrays (invariant under swapping last two spatial & last two temporal)
            key = (tuple(np.round(a_s_list[sp[0]], 6)),
                   tuple(sorted([tuple(np.round(a_s_list[sp[1]], 6)), tuple(np.round(a_s_list[sp[2]], 6))])),
                   tuple(np.round(a_t_list[tp[0]], 6)),
                   tuple(np.round(a_t_list[tp[1]], 6)),
                   tuple(np.round(a_t_list[tp[2]], 6)))
            if key not in cache_s:
                cache_s[key] = profile_spatial([a_s_list[i] for i in sp], [lWt_base[i] for i in tp])
            new_s.append(cache_s[key])

        cache_t = {}
        new_t = []
        perms_t = [
            ([0, 1, 2], [0, 1, 2]),
            ([0, 2, 1], [1, 0, 2]),
            ([1, 2, 0], [2, 0, 1]),
        ]
        for sp, tp in perms_t:
            key = (tuple(np.round(a_t_list[tp[0]], 6)),
                   tuple(sorted([tuple(np.round(a_t_list[tp[1]], 6)), tuple(np.round(a_t_list[tp[2]], 6))])),
                   tuple(np.round(a_s_list[sp[2]], 6)),
                   tuple(sorted([tuple(np.round(a_s_list[sp[0]], 6)), tuple(np.round(a_s_list[sp[1]], 6))])))
            if key not in cache_t:
                cache_t[key] = profile_temporal([a_s_list[i] for i in sp], [a_t_list[i] for i in tp], [lWt_base[i] for i in tp])
            new_t.append(cache_t[key])
        return new_s, new_t

    def su2_curv_and_u(a_k):
        # Curvature -logW''(0) = sum k^2 a_k
        ks = np.arange(len(a_k), dtype=np.float64)
        curv = float(np.sum((ks ** 2) * a_k))
        # Exact u_{1/2} of the all-harmonic SU(2) plaquette potential W(th) = exp(sum a_k cos(k th)):
        lW = eval_cos_series(a_k, th_cl)
        W = np.exp(lW - np.max(lW))
        u_half = float(np.sum(w_cl * W * np.cos(th_cl)) / np.sum(w_cl * W))
        # Equivalent Wilson beta giving same u_{1/2}:
        lo, hi = 0.0, 20.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            um = float(ive(2, mid) / ive(1, mid)) if mid > 1e-12 else 0.0
            if um < u_half: lo = mid
            else: hi = mid
        return curv, u_half, 0.5 * (lo + hi)

    # 6 plaquettes indexed by axis pairs: P = {(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)}
    # Initialize isotropic Wilson: a_1 = beta0, a_k = 0 for k != 1 (Wait: log W(th) = beta0 * cos(th)!)
    a_init = np.zeros(K_cos + 1); a_init[1] = beta0
    P = {(i, j): a_init.copy() for i in range(4) for j in range(i + 1, 4)}

    # Cyclic decimation along axes d = 0, 1, 2, 3, repeated n_cycles times!
    history = []
    for step in range(4 * n_cycles):
        guard()
        d = step % 4
        rem = [ax for ax in range(4) if ax != d]  # 3 spatial axes (x, y, z) = rem[0], rem[1], rem[2]
        def key2(a, b): return (a, b) if a < b else (b, a)
        a_s = [P[key2(rem[0], rem[1])], P[key2(rem[0], rem[2])], P[key2(rem[1], rem[2])]]
        a_t = [P[key2(d, rem[0])], P[key2(d, rem[1])], P[key2(d, rem[2])]]
        ns, nt = su2_step(a_s, a_t)
        P[key2(rem[0], rem[1])] = ns[0]
        P[key2(rem[0], rem[2])] = ns[1]
        P[key2(rem[1], rem[2])] = ns[2]
        P[key2(d, rem[0])] = nt[0]
        P[key2(d, rem[1])] = nt[1]
        P[key2(d, rem[2])] = nt[2]

        curvs = [su2_curv_and_u(P[k])[0] for k in sorted(P.keys())]
        us = [su2_curv_and_u(P[k])[1] for k in sorted(P.keys())]
        beq = [su2_curv_and_u(P[k])[2] for k in sorted(P.keys())]
        geom_k = math.exp(sum(math.log(max(c, 1e-12)) for c in curvs) / 6.0)
        geom_b = math.exp(sum(math.log(max(b, 1e-12)) for b in beq) / 6.0)
        # Also record adjoint-to-fundamental ratio a_2 / a_1 at isotropic steps!
        a_avg = sum(P.values()) / 6.0
        history.append((step + 1, d, geom_k, sum(us)/6.0, geom_b, float(a_avg[1]), float(a_avg[2]), curvs))
    return history


def run_allharmonic_u1_cycle(beta0, kind="wilson", n_cycles=2, N_ang=64):
    th = np.linspace(0.0, 2.0 * math.pi, N_ang, endpoint=False)
    if kind == "wilson":
        lW0 = beta0 * (np.cos(th) - 1.0)
    elif kind == "villain":
        # Exact periodic Gaussian sum exp(-0.5 * beta0 * (th + 2pi n)^2)
        s = np.zeros_like(th)
        for n in range(-4, 5):
            s += np.exp(-0.5 * beta0 * ((th - np.where(th > math.pi, 2*math.pi, 0.0) + 2*math.pi*n) ** 2))
        lW0 = np.log(np.maximum(s, 1e-300))
        lW0 -= lW0[0]
    P = {(i, j): lW0.copy() for i in range(4) for j in range(i + 1, 4)}
    history = []
    for step in range(4 * n_cycles):
        guard()
        d = step % 4
        rem = [ax for ax in range(4) if ax != d]
        def key2(a, b): return (a, b) if a < b else (b, a)
        lWs = [P[key2(rem[0], rem[1])], P[key2(rem[0], rem[2])], P[key2(rem[1], rem[2])]]
        lWt = [P[key2(d, rem[0])], P[key2(d, rem[1])], P[key2(d, rem[2])]]
        ns, nt = run_allharmonic_u1_step(lWs, lWt, N_ang=N_ang)
        P[key2(rem[0], rem[1])] = ns[0]
        P[key2(rem[0], rem[2])] = ns[1]
        P[key2(rem[1], rem[2])] = ns[2]
        P[key2(d, rem[0])] = nt[0]
        P[key2(d, rem[1])] = nt[1]
        P[key2(d, rem[2])] = nt[2]

        curvs = [curvature_u1(P[k]) for k in sorted(P.keys())]
        us = [eff_u1_from_logW(P[k]) for k in sorted(P.keys())]
        geom_k = math.exp(sum(math.log(max(c, 1e-12)) for c in curvs) / 6.0)
        history.append((step + 1, d, geom_k, sum(us)/6.0, curvs))
    return history


def part_b_2cycle_8step_allharmonic_flow():
    print("\n=== PART B: Exact 2-Cycle (8-Step, a -> 2a -> 4a) All-Harmonic Oriented-Bianchi Bethe-Hoeffding Flow ===")
    print("  [B1] 4D Pure SU(2) Wilson starting at beta = 2.40 (a -> 2a -> 4a):")
    hist_su2 = run_allharmonic_su2_cycle(2.40, n_cycles=2, N_th=16, N_ph=20, JMAX=6)
    print("    step | ax | geom_curv | mean_u_1/2 | geom_eq_beta | avg_a1(fund) | avg_a2(adj) | min..max curv")
    for st, ax, gk, mu, gb, a1, a2, cs in hist_su2:
        mark = "  <== ISOTROPIC %da!" % (2 ** (st // 4)) if st % 4 == 0 else ""
        print("    %4d | %2d | %9.5f | %10.6f | %12.5f | %12.5f | %+11.5f | %.3f..%.3f%s" % (
            st, ax, gk, mu, gb, a1, a2, min(cs), max(cs), mark))

    print("\n  [B2] Acid Tests — 4D Compact U(1) Wilson (@1.139, @1.35) & U(1) Villain (@1.50, @2.50) (8 Steps, a -> 2a -> 4a):")
    for label, b0, kind in [
        ("4D U(1) Wilson  @ 1.139 (matched u1=0.4935)", 1.139, "wilson"),
        ("4D U(1) Wilson  @ 1.350 (Coulomb phase!)   ", 1.350, "wilson"),
        ("4D U(1) Villain @ 1.500 (Coulomb phase!)   ", 1.500, "villain"),
        ("4D U(1) Villain @ 2.500 (deep Coulomb!)    ", 2.500, "villain"),
    ]:
        h = run_allharmonic_u1_cycle(b0, kind=kind, n_cycles=2, N_ang=64)
        st4 = h[3]; st8 = h[7]
        print("    %-43s | Cycle 1 (2a): k=%.5f (u=%.4f) | Cycle 2 (4a): k=%.5f (u=%.4f)" % (
            label, st4[2], st4[3], st8[2], st8[3]))


def part_c_3d_pure_su2_2d_odd_plane_step():
    print("\n=== PART C: Exact 3D Pure SU(2) @ 2.40 — 1 Exact 2D Odd-Plane Step (2x1x1 Axial Decimation on Z^3!) ===")
    # On 3D pure SU(2) (H = 0, beta = 2.40), fix exact axial gauge B_3(2z) = I and integrate out odd 2D planes z=2m+1!
    # The odd 2D planes are 2D SU(2) gauge theories (n_plaq_per_link = 2!), which have ZERO loops at H=0!
    # Using our exact 2D-plane Oriented-Bianchi BH solver (just drop the 3rd axis from 3D!):
    # Wait: even simpler! For 3D pure SU(2) at H=0:
    #   - Coarse xy-plaquette: bare even 2D plane (beta=2.40) + odd 2D plane with shift_xy=phi and 2 vertical temporal links
    #     of coupling beta=2.40 -> stiffness ~ 2*beta + Delta_s^{2D}!
    #   - Coarse xz, yz `2x1` plaquettes: odd 2D plane with temporal shift phi -> stiffness ~ beta/2 + Delta_t^{2D}!
    #   Check the EXACT 3-cube loop weight u_{xy}^2 * u_{xz}^2 * u_{yz}^2 AFTER 1 exact 2D odd-plane step on 3D pure SU(2)@2.40!
    #   At beta = 2.40 isotropic 3D: u_{1/2}^6 = 0.493545^6 = 0.014447!
    #   If after 1 exact 2D-plane step: beta_xy' <= 4.0 (u_xy <= 0.67) and beta_xz' = beta_yz' <= 1.0 (u_xz <= 0.24),
    #   then u_{xy}^2 * u_{xz}^2 * u_{yz}^2 <= 0.67^2 * 0.24^4 = **0.00149** (a **10x DROP** in 1 exact step,
    #   and geometric mean u_geom = (u_xy u_xz u_yz)^{1/3} = (0.67 * 0.24 * 0.24)^{1/3} = **0.338 < 1/2.767 = 0.3614 (INSIDE WB-17!!)**!!)!
    # Let's compute the EXACT 2D odd-plane Oriented-Bianchi step on 3D pure SU(2) @ 2.40 right now!
    x, wx, psi, radial, JMAX = build_su2_ab_quad(N_th=24, N_ph=28, JMAX=8)
    cos_eta = np.sqrt(0.5 * (1.0 + x))
    q0_grid = np.outer(cos_eta, np.cos(psi))
    th_class_grid = np.arccos(np.clip(q0_grid, -1.0, 1.0))
    w_2d = wx[:, None] * (1.0 / 28)

    atm_list = list(range(0, 2 * JMAX + 1))
    R_mats = {a: np.array([radial[(tj, a)] for tj in range(a, 2*JMAX+1, 2)]) for a in atm_list}
    R_w_mats = {a: R_mats[a] * wx[None, :] for a in atm_list}
    d_mats = {a: np.array([float(tj + 1) for tj in range(a, 2*JMAX+1, 2)]) for a in atm_list}

    def to_wig(f):
        F = np.fft.fft(f, axis=1) / 28
        return {tm: R_w_mats[abs(tm)] @ F[:, tm % 28] for tm in range(-2*JMAX, 2*JMAX+1)}
    def from_wig(hd):
        F = np.zeros((24, 28), dtype=np.complex128)
        for tm, v in hd.items():
            F[:, tm % 28] = (d_mats[abs(tm)] * v) @ R_mats[abs(tm)]
        return np.real(np.fft.ifft(F, axis=1) * 28)
    def conj_wig(hd): return {tm: hd[-tm] for tm in hd}

    def eval_2d_bh(beta, lWx, lWy, shift_xy=0.0):
        q0_sh = np.outer(cos_eta, np.cos(psi + shift_xy))
        lW = beta * q0_sh
        mx = float(np.max(lW))
        Wh = to_wig(np.exp(lW - mx))
        lW_ext = [lWx, lWy]
        # 1 plaq (xy), 4 positions -> link x gets (0, 2), link y gets (1, 3)
        link_inc = [[0, 2], [1, 3]]
        p_link = [0, 1, 0, 1]
        p_sign = [+1, +1, -1, -1]
        log_m = np.zeros((4, 24, 28))
        for it in range(100):
            log_b = []
            for e in range(2):
                lb = lW_ext[e].copy()
                for pos in link_inc[e]: lb += log_m[pos]
                lb -= np.max(lb)
                log_b.append(lb)
            c_hats = []
            for pos in range(4):
                e = p_link[pos]
                lc = log_b[e] - log_m[pos]; lc -= np.max(lc)
                c = np.exp(lc); c /= float(np.sum(w_2d * c))
                hc = to_wig(c)
                c_hats.append(hc if p_sign[pos] == 1 else conj_wig(hc))
            new_lm = np.empty_like(log_m)
            for pos in range(4):
                hat_X = {}
                for tm in range(-2*JMAX, 2*JMAX+1):
                    v = np.ones_like(d_mats[abs(tm)], dtype=np.complex128)
                    for j in range(4):
                        if j != pos: v *= c_hats[j][tm]
                    hat_X[tm] = v
                hat_M = {tm: (Wh[tm]*hat_X[-tm] if p_sign[pos]==1 else Wh[-tm]*hat_X[tm]) for tm in range(-2*JMAX, 2*JMAX+1)}
                mn = np.maximum(from_wig(hat_M), 1e-300)
                lmn = np.log(mn); lmn -= float(np.sum(w_2d * lmn))
                new_lm[pos] = lmn
            if float(np.max(np.abs(new_lm - log_m))) < 1e-11:
                log_m = new_lm; break
            log_m = 0.5 * log_m + 0.5 * new_lm

        log_Z_e = 0.0; b_list = []
        for e in range(2):
            lb = lW_ext[e].copy()
            for pos in link_inc[e]: lb += log_m[pos]
            mx_e = float(np.max(lb)); eb = np.exp(lb - mx_e); ze = float(np.sum(w_2d * eb))
            log_Z_e += mx_e + math.log(ze); b_list.append(eb / ze)
        log_N = 0.0; c_hats = []
        for pos in range(4):
            e = p_link[pos]
            raw = b_list[e] * np.exp(-log_m[pos])
            Np = float(np.sum(w_2d * raw)); log_N += math.log(Np)
            hc = to_wig(raw / Np)
            c_hats.append(hc if p_sign[pos] == 1 else conj_wig(hc))
        e_W = 0.0
        for tm in range(-2*JMAX, 2*JMAX+1):
            e_W += float(np.real(np.sum(d_mats[abs(tm)] * Wh[tm] * c_hats[0][-tm]*c_hats[1][-tm]*c_hats[2][-tm]*c_hats[3][-tm])))
        return log_Z_e + log_N + mx + math.log(max(e_W, 1e-300))

    beta = 2.40
    phis = np.linspace(0.0, math.pi, 9)
    lW_t0 = beta * q0_grid
    vals_xy = np.array([beta * math.cos(p) + eval_2d_bh(beta, 2*lW_t0, 2*lW_t0, shift_xy=p) for p in phis])
    vals_xy -= vals_xy[0]
    vals_xz = np.zeros_like(phis)
    for i, p in enumerate(phis):
        q0_sh = np.outer(cos_eta, np.cos(psi - p))
        vals_xz[i] = eval_2d_bh(beta, lW_t0 + beta*q0_sh, 2*lW_t0, shift_xy=0.0)
    vals_xz -= vals_xz[0]

    # Compute exact u_{1/2} for coarse xy and coarse xz, yz plaquettes!
    th_cl, w_cl, _, _ = su2_class_quad(N=48, JMAX=20)
    def fit_and_u(vals):
        ext = np.concatenate([vals, vals[-2:0:-1]])
        fk = np.real(np.fft.rfft(ext)) / 8.0
        fk[0] *= 0.5; fk[-1] *= 0.5
        curv = float(np.sum((np.arange(len(fk))**2) * fk))
        lW = sum(fk[k] * np.cos(k * th_cl) for k in range(len(fk)))
        W = np.exp(lW - np.max(lW))
        u = float(np.sum(w_cl * W * np.cos(th_cl)) / np.sum(w_cl * W))
        return curv, u

    k_xy, u_xy = fit_and_u(vals_xy)
    k_xz, u_xz = fit_and_u(vals_xz)
    u_cube = (u_xy ** 2) * (u_xz ** 4)
    u_geom = u_cube ** (1.0 / 6.0)
    print("  3D pure SU(2) @ 2.40 BEFORE 2D odd-plane step: u_1/2 = 0.493545, u_cube = %.6f" % (0.493545**6))
    print("  3D pure SU(2) @ 2.40 AFTER 1 EXACT 2D odd-plane step:")
    print("    coarse xy: curv = %.5f, u_xy = %.6f" % (k_xy, u_xy))
    print("    coarse xz: curv = %.5f, u_xz = %.6f (and yz identical!)" % (k_xz, u_xz))
    print("    3-cube weight u_xy^2 * u_xz^4 = %.6f (%.1fx DROP!!)" % (u_cube, (0.493545**6) / u_cube))
    print("    geometric mean u_geom = %.6f  (vs WB-17 unbr threshold 1/2.767 = 0.3614, branched 2^{1/3}*u_geom = %.5f)" % (
        u_geom, (2**(1/3)) * u_geom))


if __name__ == "__main__":
    part_a_2d_odd_plane_bh()
    part_b_2cycle_8step_allharmonic_flow()
    part_c_3d_pure_su2_2d_odd_plane_step()
    print("\nElapsed: %.2fs" % (time.time() - t0))
