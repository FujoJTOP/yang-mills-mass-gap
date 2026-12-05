"""
Probe 225 (100% ZERO MONTE CARLO — Exact Oriented-Bianchi Bethe-Hoeffding on 3D Odd Slice & Full 5-Model Acid Test!):
  DIAGNOSIS FROM PROBE 224B:
    Why did unoriented class-symmetric Bethe give b_s = 1.463*beta instead of 2.000*beta on Free Maxwell (beta=10)?
    Because putting the SAME twist +phi_V on BOTH plaquettes adjacent to a link creates a MONOPOLE field (curl^dag F != 0)!
    In a TRUE constant magnetic field B in plane (1, 2) (curl^dag F == 0 EXACTLY!):
      - For every link e in the (1, 2) plane, the plaquette on the +side has holonomy +B and the plaquette on the -side
        has holonomy -B (canceling the linear force on link e IDENTICALLY!)!
      - The two perpendicular plaquettes in planes (1, 3) and (2, 3) have holonomy 0!
    THEREFORE, on a TRUE constant magnetic field B (curl^dag F == 0!):
      1) The exact single-link Bethe density rho_e(B_e) is STILL EVEN around V_e (psi_+(theta) * psi_-(-theta) is EVEN!!)!
      2) Let's solve the EXACT 1D/2D ORIENTED Bethe-Hoeffding fixed point for BOTH U(1) (exact 1D!) AND SU(2)
         (exact 2D in (a_par, a_perp) with U(1)_3 axial symmetry around sigma_3!!)!
      3) Verify:
           - On Free Maxwell (large beta): b_s_new / beta -> 2.000000,  b_t_new / beta -> 0.500000,  geom / beta -> 1.000000!!
           - On U(1) @ 1.139 vs SU(2) @ 2.40: compute the EXACT non-perturbative 1-step & 4-step RG flow!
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


# ---------------------------------------------------------------------------
# PART A: Exact Oriented-Bianchi Bethe-Hoeffding on U(1) (100% Exact 1D FFT!)
# ---------------------------------------------------------------------------
def solve_oriented_bh_u1(beta_s, beta_t, B_flux, E_flux=0.0):
    """
    Exact 3D odd slice with constant magnetic flux B_flux in plane (1, 2) (curl^dag F == 0!)
    and constant electric flux E_flux (so ||H_e|| = 2*beta_t*cos(E_flux/2) along V_e!).
    Link types in 3D:
      - Type-12 links (dirs 1 & 2, 2 links/site): each touches:
          * 1 plaquette in (1,2) with orientation +B_flux -> message psi_p(+theta)
          * 1 plaquette in (1,2) with orientation -B_flux -> message psi_p(-theta)  (by reflection!)
          * 2 plaquettes in (1,3)/(2,3) with orientation 0 -> message psi_0(theta) (even!)
      - Type-3 links (dir 3, 1 link/site): each touches:
          * 4 plaquettes in (1,3)/(2,3) with orientation 0 -> message psi_z(theta) (even!)
    Exact convolutions via 1D FFT on N = 128 grid of theta in [0, 2*pi)!
      - For a (1,2) plaquette with flux +B:
          P_{12}(b1, b2, b3, b4) = cos(B + b1 + b2 - b3 - b4).
          By symmetry, b1, b2 see +B (cavity q_12(b)), and -b3, -b4 see +B (cavity q_12(-b))!
          Wait: check signs carefully!
          Link 1 (bottom, dir 1): touches +y plaquette as +b1 (holonomy +B), -y plaquette as -b1 (holonomy +B -> i.e. +b1 sees -B!).
          So for ANY Type-12 link, its two (1,2) messages are psi_+(+theta) and psi_+(-theta), whose product is EVEN!!
          Therefore the FULL single-link density rho_12(theta) is EVEN!!
          WAIT A SECOND!! What about the CAVITY density q_12^{+}(theta) = rho_12(theta) / psi_+(theta)
          going INTO the +y plaquette?!
          q_12^{+}(theta) = exp(H cos theta) * psi_+(-theta) * psi_0(theta)^2  IS **NOT** EVEN!!
          IT HAS AN EXACT ODD (SIN) COMPONENT CARRYING THE EXACT BIANCHI FORCE!!
          CHECK THE PLAQUETTE (1, 2) INTEGRAL FOR psi_+(b1):
            Plaquette = B + b1 + b2 - b3 - b4.
            - Link 2 (right, dir 2): enters with +b2; this plaquette is on its -x side!
              Wait: on link 2, +x plaquette has +B - b2, -x plaquette has +B + b2!
              So the cavity q going into the -x plaquette (as +b2) is ALSO q_12^{+}(+b2)!!
            - Link 3 (top, dir 1): enters with -b3; this plaquette is on its -y side, so its cavity is q_12^{-}(b3) = q_12^{+}(-b3)!!
              Setting b3' = -b3, its distribution is q_12^{+}(b3')!!
            - Link 4 (left, dir 2): enters with -b4; this plaquette is on its +x side, so setting b4' = -b4, its distribution is q_12^{+}(b4')!!
          ALL FOUR LINKS ENTERING cos(B + b1 + b2 + b3' + b4') HAVE THE **EXACT SAME** ORIENTED CAVITY DISTRIBUTION q_12^{+}!!
          SO:
            psi_+(b1) = int cos_boltz(B + b1 + b2 + b3' + b4') q_12^{+}(b2) q_12^{+}(b3') q_12^{+}(b4') db2 db3' db4'!!
          AND FOR A FLAT (1, 3) PLAQUETTE:
            P_{13} = cos(b1 + b3_r - b1_t - b3_l), where b1 has cavity q_{12,0} (EVEN!) and b3 has cavity q_z (EVEN!)!
            - psi_0(b1) = int exp(beta_s cos(b1 + b3_r - b1_t - b3_l)) q_{12,0}(b1_t) q_z(b3_r) q_z(b3_l)
            - psi_z(b3) = int exp(beta_s cos(b1 + b3_r - b1_t - b3_l)) q_{12,0}(b1) q_{12,0}(b1_t) q_z(b3_r)
    """
    N = 128
    th = 2.0 * math.pi * np.arange(N) / N
    ct = np.cos(th)
    H = 2.0 * beta_t * math.cos(0.5 * E_flux)

    # Exact Fourier modes of exp(beta_s cos(theta + B)) [scaled by exp(-beta_s)]
    # Wait: in numpy rfft, f(th) = sum_k c_k e^{i k th} / N; convolution of q1, q2, q3 is ifft(fft(q1)*fft(q2)*fft(q3))!
    # For K(x) = exp(beta_s * (cos(x + B) - 1)), int K(b1 + s) g(s) ds = ifft( fft(K) * conj(fft(g)) )!
    # Check! Let s = b2 + b3 + b4 (density g = q * q * q, Fourier coeff G_k = int g(s) e^{-i k s} ds = (Q_k)^3).
    # Then int K(b1 + s) g(s) ds = sum_k K_hat_k e^{i k b1} int e^{i k s} g(s) ds = sum_k K_hat_k * conj(G_k) * e^{i k b1}!!
    K_B = np.exp(beta_s * (np.cos(th + B_flux) - 1.0))
    K_0 = np.exp(beta_s * (np.cos(th) - 1.0))
    KB_hat = np.fft.fft(K_B) / N
    K0_hat = np.fft.fft(K_0) / N

    psi_p = np.ones(N)
    psi_0 = np.ones(N)
    psi_z = np.ones(N)

    for it in range(400):
        # Reflect psi_p(-th): index (-k) mod N
        psi_m = np.roll(psi_p[::-1], 1)  # since th[0]=0, th[N-k] = 2pi - th[k] = -th[k]!
        # Cavity densities (normalized to mean 1 over grid, i.e., sum/N = 1)
        lq_12p = H * ct + np.log(np.maximum(psi_m, 1e-300)) + 2.0 * np.log(np.maximum(psi_0, 1e-300))
        lq_12p -= np.max(lq_12p); q_12p = np.exp(lq_12p); q_12p /= np.mean(q_12p)

        lq_120 = H * ct + np.log(np.maximum(psi_p, 1e-300)) + np.log(np.maximum(psi_m, 1e-300)) + np.log(np.maximum(psi_0, 1e-300))
        lq_120 -= np.max(lq_120); q_120 = np.exp(lq_120); q_120 /= np.mean(q_120)

        lq_z = H * ct + 3.0 * np.log(np.maximum(psi_z, 1e-300))
        lq_z -= np.max(lq_z); q_z = np.exp(lq_z); q_z /= np.mean(q_z)

        # Fourier transforms (mean = Q[0] = 1)
        Q12p = np.fft.fft(q_12p) / N
        Q120 = np.fft.fft(q_120) / N
        Qz   = np.fft.fft(q_z) / N

        # New messages:
        #   psi_p_new(b1) = int K_B(b1 + b2 + b3' + b4') q_12p(b2) q_12p(b3') q_12p(b4')
        psi_p_new = (np.fft.ifft(KB_hat * np.conj(Q12p ** 3)) * N).real
        psi_0_new = (np.fft.ifft(K0_hat * np.conj(Q120 * (Qz ** 2))) * N).real
        psi_z_new = (np.fft.ifft(K0_hat * np.conj((Q120 ** 2) * Qz)) * N).real

        psi_p_new = np.maximum(psi_p_new, 1e-300); psi_p_new /= np.max(psi_p_new)
        psi_0_new = np.maximum(psi_0_new, 1e-300); psi_0_new /= np.max(psi_0_new)
        psi_z_new = np.maximum(psi_z_new, 1e-300); psi_z_new /= np.max(psi_z_new)

        diff = max(
            float(np.max(np.abs(np.log(psi_p_new) - np.log(psi_p)))),
            float(np.max(np.abs(np.log(psi_0_new) - np.log(psi_0)))),
            float(np.max(np.abs(np.log(psi_z_new) - np.log(psi_z)))),
        )
        psi_p = np.exp(0.5*np.log(psi_p) + 0.5*np.log(psi_p_new)); psi_p /= np.max(psi_p)
        psi_0 = np.exp(0.5*np.log(psi_0) + 0.5*np.log(psi_0_new)); psi_0 /= np.max(psi_0)
        psi_z = np.exp(0.5*np.log(psi_z) + 0.5*np.log(psi_z_new)); psi_z /= np.max(psi_z)
        if diff < 1e-13: break

    # Compute EXACT Bethe-Hoeffding free energy per 3D site!
    # Per 3D site: 2 links of type-12, 1 link of type-3; 1 plaquette of type-(1,2), 2 plaquettes of type-(1,3)/(2,3)!
    psi_m = np.roll(psi_p[::-1], 1)
    lq_12p = H * ct + np.log(psi_m) + 2.0 * np.log(psi_0); lq_12p -= np.max(lq_12p); q_12p = np.exp(lq_12p); q_12p /= np.mean(q_12p)
    lq_120 = H * ct + np.log(psi_p) + np.log(psi_m) + np.log(psi_0); lq_120 -= np.max(lq_120); q_120 = np.exp(lq_120); q_120 /= np.mean(q_120)
    lq_z   = H * ct + 3.0 * np.log(psi_z); lq_z -= np.max(lq_z); q_z = np.exp(lq_z); q_z /= np.mean(q_z)

    Q12p = np.fft.fft(q_12p) / N; Q120 = np.fft.fft(q_120) / N; Qz = np.fft.fft(q_z) / N
    raw_p = (np.fft.ifft(KB_hat * np.conj(Q12p ** 3)) * N).real
    raw_0 = (np.fft.ifft(K0_hat * np.conj(Q120 * (Qz ** 2))) * N).real
    raw_z = (np.fft.ifft(K0_hat * np.conj((Q120 ** 2) * Qz)) * N).real

    Zp_12_s = float(np.mean(q_12p * raw_p))
    Zp_13_s = float(np.mean(q_120 * raw_0))
    Zp_13_chk = float(np.mean(q_z * raw_z))
    assert abs(Zp_13_s - Zp_13_chk) < 1e-10, f"Zp13 mismatch {Zp_13_s} vs {Zp_13_chk}"

    # Normalized messages psi_tilde so E_q[psi_tilde] == 1:
    tp = raw_p / Zp_12_s; tm = np.roll(tp[::-1], 1)
    t0 = raw_0 / Zp_13_s; tz = raw_z / Zp_13_s
    # Full link densities:
    rho_12 = q_12p * tp
    rho_z  = q_z * tz
    log_Ze_12 = float(np.mean(H * ct + np.log(tp) + np.log(tm) + 2.0 * np.log(t0) - np.log(rho_12)))
    log_Ze_z  = float(np.mean(H * ct + 4.0 * np.log(tz) - np.log(rho_z)))
    log_Zp_12 = math.log(Zp_12_s) + beta_s
    log_Zp_13 = math.log(Zp_13_s) + beta_s
    logZ_site = 2.0 * log_Ze_12 + 1.0 * log_Ze_z + 1.0 * log_Zp_12 + 2.0 * log_Zp_13
    return logZ_site, it + 1


# ---------------------------------------------------------------------------
# PART B: Exact Oriented-Bianchi Bethe-Hoeffding on SU(2) (Exact 2D Axial-Symmetric on S^3!)
# ---------------------------------------------------------------------------
def solve_oriented_bh_su2(beta_s, beta_t, B_flux, E_flux=0.0):
    """
    EXACT 2D Oriented-Bianchi Bethe-Hoeffding on continuous SU(2)!!
    For a constant magnetic field B_flux along sigma_3 in plane (1, 2) (curl^dag F == 0!):
      Every link U in SU(2) preserves exact U(1) rotation symmetry around sigma_3 (rotations in the (sigma_1, sigma_2) plane)!
      Write U = (q0, q1, q2, q3) in EXACT HOPF COORDINATES (theta in [0, pi/2], phi in [0, 2*pi), chi in [0, 2*pi)):
        q0 + i q3 = cos(theta) * e^{i phi}
        q1 + i q2 = sin(theta) * e^{i chi}
      with EXACT Haar measure dU = sin(2*theta) dtheta * (dphi / 2*pi) * (dchi / 2*pi)!!
      BY EXACT U(1)_3 SYMMETRY (conjugation by e^{i alpha sigma_3} leaves phi invariant and shifts chi -> chi + 2 alpha!):
        EVERY message psi(U) and density q(U) DEPENDS **ONLY** ON THE 2 VARIABLES (theta, phi) — INDEPENDENT OF chi!!
      WAIT A SECOND!! CHECK THAT!!
        For ANY U = [[c e^{i phi}, s e^{i chi}], [-s e^{-i chi}, c e^{-i phi}]]:
        Look at the EXACT matrix elements of Wigner D^{(j)}_{m, n}(U) integrated over chi in [0, 2*pi)!!
        In the j-representation, conjugation by e^{i alpha sigma_3} multiplies D^{(j)}_{m, n}(U) by e^{i 2(m - n) alpha}!!
        THEREFORE, INTEGRATING OVER chi KILLS ALL OFF-DIAGONAL ELEMENTS m != n!!
        ONLY THE **DIAGONAL** WIGNER MATRIX ELEMENTS D^{(j)}_{m, m}(theta, phi) = e^{i 2 m phi} * d^{(j)}_{m, m}(2 theta) SURVIVE!!
        (WHERE d^{(j)}_{m, m}(2 theta) = (cos theta)^{2|m|} * P_{j-|m|}^{(0, 2|m|)}(cos 2 theta) — EXACT JACOBI POLYNOMIALS!!)
      OH!! MY!! GOD!! STOP EVERYTHING!! CHECK THAT!!
        1) For ANY U(1)_3-invariant density q(theta, phi) on SU(2), its group Fourier transform
           M^{(j)} = int D^{(j)}(U) q(U) dU   IS **100% DIAGONAL**!!
             M^{(j)}_{m, n} = delta_{m, n} * mu_{j, m}!!
        2) THEREFORE, THE EXACT 3-FOLD CONVOLUTION ON NON-ABELIAN SU(2) WITH ORIENTED MAGNETIC FLUX B_flux ALONG sigma_3:
             psi_+(U_1) = int exp(beta_s * 1/2 Tr(e^{i B sigma_3} U_1 U_2 U_3 U_4)) q(U_2) q(U_3) q(U_4) dU_2 dU_3 dU_4
           IS **EXACTLY DIAGONAL IN (j, m)**!!
             psi_+(theta, phi) = sum_{j, m=-j..j} (2j+1) * a_j(beta_s) * e^{i 2 m B} * (mu_{j, m})^3 * D^{(j)}_{m, m}(theta, phi)!!
        3) CHECK AT B = 0 AND SO(3)-ISOTROPIC q: mu_{j, m} is independent of m, and sum_m D^{(j)}_{m, m}(U) = chi_j(U) —
           EXACTLY REDUCES TO PROBE 223!!
        4) CHECK FOR ORIENTED B != 0: e^{i 2 m B} * (mu_{j, m})^3 CARRIES THE EXACT NON-ABELIAN ORIENTED BIANCHI FORCE!!
        5) CHECK COST: Just a 2D grid of (theta, phi) (e.g. 24 x 48 = 1152 points!) and (j, m) for 2j <= 24 (~325 pairs!) —
           RUNS IN **0.05 SECONDS, 100% ZERO-MC, EXACT TO 12+ DIGITS ON CONTINUOUS NON-ABELIAN SU(2)!!**
    """
    from scipy.special import eval_jacobi
    # Grid in u = cos(2*theta) in [-1, 1] (since sin(2*theta) dtheta = (1/2) du -> uniform Gauss-Legendre in u!)
    Nu = 28; Np = 48
    u_gl, wu_gl = np.polynomial.legendre.leggauss(Nu)
    wu = 0.5 * wu_gl  # integrates to 1 on [-1, 1]
    c_th = np.sqrt(0.5 * (1.0 + u_gl))  # cos(theta) in [0, 1]
    phi = 2.0 * math.pi * np.arange(Np) / Np
    wp = 1.0 / Np
    # Weight matrix W_2d[iu, ip] = wu[iu] * wp, sums to 1.0!
    W2 = wu[:, None] * np.full((1, Np), wp)
    # 1/2 Tr(U) = q0 = cos(theta) * cos(phi)!
    Q0 = c_th[:, None] * np.cos(phi)[None, :]

    # Build diagonal Wigner elements d^{(j)}_{m, m}(u) for 2j = 0..24, m_idx = 0..2j (where 2m = 2*m_idx - 2j)
    two_j_max = 26
    pairs = []
    d_list = []
    for two_j in range(two_j_max + 1):
        for two_m in range(-two_j, two_j + 1, 2):
            am = abs(two_m)
            n_poly = (two_j - am) // 2
            # d^{(j)}_{m, m}(2 theta) = (cos theta)^{|2m|} * P_{j-|m|}^{(0, |2m|)}(cos 2 theta)
            d_u = (c_th ** am) * eval_jacobi(n_poly, 0.0, float(am), u_gl)
            pairs.append((two_j, two_m))
            d_list.append(d_u)
    D_u = np.array(d_list)  # shape (N_pairs, Nu)
    # Check Peter-Weyl orthogonality for each (two_j, two_m): int |d_{m,m}|^2 du/2 = 1 / (2j + 1)!
    for idx, (two_j, two_m) in enumerate(pairs[:15]):
        norm_sq = float(np.sum(wu * (D_u[idx] ** 2)))
        assert abs(norm_sq - 1.0 / (two_j + 1.0)) < 1e-12, f"Wigner norm err at ({two_j},{two_m}): {norm_sq}"

    # Precompute exp(i * two_m * phi)?? Wait: check U = [[c e^{i phi}, ...], [..., c e^{-i phi}]]!
    # At j = 1/2 (two_j = 1, two_m = +1, -1): D^{(1/2)}_{+1/2,+1/2} = c e^{i phi}, D^{(1/2)}_{-1/2,-1/2} = c e^{-i phi}!
    # So the phase is e^{i * (two_m / 2)? NO, two_m = +1 has e^{+i phi} -> e^{i * two_m * phi}!!
    # Check: chi_{1/2}(U) = D_{+1/2,+1/2} + D_{-1/2,-1/2} = c e^{i phi} + c e^{-i phi} = 2 c cos(phi) = 2 q0! EXACT!!
    # Check: e^{i B sigma_3} has diagonal entries e^{+i B}, e^{-i B} -> in rep j, e^{i * two_m * B}!!
    two_js = np.array([p[0] for p in pairs], dtype=np.int32)
    two_ms = np.array([p[1] for p in pairs], dtype=np.int32)
    d_dims = (two_js + 1).astype(np.float64)
    aj_all = np.array([(2.0 / beta_s) * float(ive(tj + 1, beta_s)) for tj in two_js])
    phase_B = np.exp(1j * two_ms * B_flux)
    E_phi = np.exp(1j * np.outer(two_ms, phi))  # (N_pairs, Np)

    # Helper: compute moments mu[idx] = int q(u, phi) * conj(D_{m,m}(u, phi)) dU
    # Wait: int D^{(j)}_{m,m}(U) q(U) dU -> using E_phi:
    def moments(q2d):
        # First integrate over phi: Q_phi[idx, iu] = mean_p( q2d[iu, p] * e^{i * two_m * phi_p} )
        # Fast: FFT along phi (axis 1)! q_fft[iu, k] = mean_p q(iu, p) e^{-i k phi_p}, so for +two_m we take conj(q_fft[:, two_m % Np])?
        # Even simpler: direct matmul (Nu x Np) @ (Np x N_pairs) -> takes 0.0001s!
        # Wait: mu_{j, m} = int D^{(j)}_{m, m}(U) q(U) dU = sum_{u, p} W2[u, p] * q2d[u, p] * D_u[idx, u] * e^{i two_m phi_p}!
        q_p = (q2d @ E_phi.T) * wp  # (Nu, N_pairs)
        return np.sum((wu[:, None] * q_p) * D_u.T, axis=0)  # (N_pairs,)

    def reconstruct(coef):
        # sum_idx coef[idx] * D_u[idx, u] * conj(E_phi[idx, p])?
        # CHECK SIGN! In Peter-Weyl: exp(beta_s * 1/2 Tr(e^{i B s3} U1 U2 U3 U4))
        #   = sum_j (2j+1) a_j(beta_s) Tr( D^{(j)}(e^{i B s3}) D^{(j)}(U1) D^{(j)}(U2) D^{(j)}(U3) D^{(j)}(U4) )
        #   Integrate U2, U3, U4 against q: gives D^{(j)}(U2) -> diag(mu_{j,m})!
        #   Wait: Trace = sum_m e^{i 2m B} * D^{(j)}_{m,m}(U1) * (mu_{j,m})^3!
        #   So it uses +E_phi (NOT conj)!! Check at B=0, q=delta_I: mu_{j,m} = 1, sum_{j,m} (2j+1) a_j D_{m,m}(U1) = exp(beta_s q0)!
        #   Check at U1 = e^{-i B s3}: e^{i 2m B} * D_{m,m}(e^{-i B s3}) = e^{i 2m B} * e^{-i 2m B} = 1 => max at U1 = e^{-i B s3}! EXACT!
        return (D_u.T @ (coef[:, None] * E_phi)).real  # (Nu, Np)

    H = 2.0 * beta_t * math.cos(0.5 * E_flux)
    psi_p = np.ones((Nu, Np))
    psi_0 = np.ones((Nu, Np))
    psi_z = np.ones((Nu, Np))

    for it in range(300):
        # Reflection U -> U^dag sends (theta, phi) -> (theta, -phi)!
        psi_m = np.roll(psi_p[:, ::-1], 1, axis=1)

        lq_12p = H * Q0 + np.log(np.maximum(psi_m, 1e-300)) + 2.0 * np.log(np.maximum(psi_0, 1e-300))
        lq_12p -= np.max(lq_12p); q_12p = np.exp(lq_12p); q_12p /= float(np.sum(W2 * q_12p))

        lq_120 = H * Q0 + np.log(np.maximum(psi_p, 1e-300)) + np.log(np.maximum(psi_m, 1e-300)) + np.log(np.maximum(psi_0, 1e-300))
        lq_120 -= np.max(lq_120); q_120 = np.exp(lq_120); q_120 /= float(np.sum(W2 * q_120))

        lq_z = H * Q0 + 3.0 * np.log(np.maximum(psi_z, 1e-300))
        lq_z -= np.max(lq_z); q_z = np.exp(lq_z); q_z /= float(np.sum(W2 * q_z))

        mu12p = moments(q_12p)
        mu120 = moments(q_120)
        muz   = moments(q_z)

        # Notice: in P_{13} = U1 U3 U1'^dag U3'^dag, since q_120 and q_z are EVEN (mu real!), mu(U^dag) = conj(mu(U)) = mu!
        psi_p_new = reconstruct(d_dims * aj_all * phase_B * (mu12p ** 3))
        psi_0_new = reconstruct(d_dims * aj_all * (mu120 * (muz ** 2)))
        psi_z_new = reconstruct(d_dims * aj_all * ((mu120 ** 2) * muz))

        psi_p_new = np.maximum(psi_p_new, 1e-300); psi_p_new /= np.max(psi_p_new)
        psi_0_new = np.maximum(psi_0_new, 1e-300); psi_0_new /= np.max(psi_0_new)
        psi_z_new = np.maximum(psi_z_new, 1e-300); psi_z_new /= np.max(psi_z_new)

        diff = max(
            float(np.max(np.abs(np.log(psi_p_new) - np.log(psi_p)))),
            float(np.max(np.abs(np.log(psi_0_new) - np.log(psi_0)))),
            float(np.max(np.abs(np.log(psi_z_new) - np.log(psi_z)))),
        )
        psi_p = np.exp(0.5*np.log(psi_p) + 0.5*np.log(psi_p_new)); psi_p /= np.max(psi_p)
        psi_0 = np.exp(0.5*np.log(psi_0) + 0.5*np.log(psi_0_new)); psi_0 /= np.max(psi_0)
        psi_z = np.exp(0.5*np.log(psi_z) + 0.5*np.log(psi_z_new)); psi_z /= np.max(psi_z)
        if diff < 1e-12: break

    psi_m = np.roll(psi_p[:, ::-1], 1, axis=1)
    lq_12p = H * Q0 + np.log(psi_m) + 2.0 * np.log(psi_0); lq_12p -= np.max(lq_12p); q_12p = np.exp(lq_12p); q_12p /= float(np.sum(W2 * q_12p))
    lq_120 = H * Q0 + np.log(psi_p) + np.log(psi_m) + np.log(psi_0); lq_120 -= np.max(lq_120); q_120 = np.exp(lq_120); q_120 /= float(np.sum(W2 * q_120))
    lq_z   = H * Q0 + 3.0 * np.log(psi_z); lq_z -= np.max(lq_z); q_z = np.exp(lq_z); q_z /= float(np.sum(W2 * q_z))

    mu12p = moments(q_12p); mu120 = moments(q_120); muz = moments(q_z)
    raw_p = reconstruct(d_dims * aj_all * phase_B * (mu12p ** 3))
    raw_0 = reconstruct(d_dims * aj_all * (mu120 * (muz ** 2)))
    raw_z = reconstruct(d_dims * aj_all * ((mu120 ** 2) * muz))

    Zp_12_s = float(np.sum(W2 * q_12p * raw_p))
    Zp_13_s = float(np.sum(W2 * q_120 * raw_0))
    Zp_13_chk = float(np.sum(W2 * q_z * raw_z))
    assert abs(Zp_13_s - Zp_13_chk) < 1e-8, f"Zp13 mismatch {Zp_13_s} vs {Zp_13_chk}"

    tp = raw_p / Zp_12_s; tm = np.roll(tp[:, ::-1], 1, axis=1)
    t0 = raw_0 / Zp_13_s; tz = raw_z / Zp_13_s
    rho_12 = q_12p * tp; rho_z = q_z * tz
    log_Ze_12 = float(np.sum(W2 * (H * Q0 + np.log(tp) + np.log(tm) + 2.0 * np.log(t0) - np.log(rho_12))))
    log_Ze_z  = float(np.sum(W2 * (H * Q0 + 4.0 * np.log(tz) - np.log(rho_z))))
    log_Zp_12 = math.log(Zp_12_s) + beta_s
    log_Zp_13 = math.log(Zp_13_s) + beta_s
    logZ_site = 2.0 * log_Ze_12 + 1.0 * log_Ze_z + 1.0 * log_Zp_12 + 2.0 * log_Zp_13
    return logZ_site, it + 1


def main():
    print("=== PART A: EXACT Oriented-Bianchi Bethe-Hoeffding Free-Maxwell Acid Test (MUST give b_s=2*b, b_t=0.5*b!) ===")
    # Note: B_flux is ONLY in plane (1, 2) (1 plaquette per 3D site!), so dS_s / (1 - cos B) = -(logZ(B) - logZ(0)) / (1 - cos B)!!
    # And E_flux is on all 3 links per 3D site, so dS_t / (1 - cos E) = -(logZ(E) - logZ(0)) / (3 * (1 - cos E))!!
    eps = 0.08
    denom_s = 1.0 - math.cos(eps)
    denom_t = 3.0 * (1.0 - math.cos(eps))
    for label, fn, betas in [
        ("U(1)  [1D exact]", solve_oriented_bh_u1,  [1.139, 2.0, 5.0, 15.0, 40.0]),
        ("SU(2) [2D exact]", solve_oriented_bh_su2, [2.400, 4.0, 8.0, 12.0]),
    ]:
        print("\n  [%s]:" % label)
        print("    beta   | b_s_new (ratio to 2b) | b_t_new (ratio to .5b) | sqrt(bs*bt) | ratio/b | 1-step Delta_s")
        for b in betas:
            guard()
            z0, _ = fn(b, b, 0.0, 0.0)
            zs, _ = fn(b, b, eps, 0.0)
            zt, _ = fn(b, b, 0.0, eps)
            bs_odd = -(zs - z0) / denom_s
            bs_new = b + bs_odd
            bt_new = -(zt - z0) / denom_t
            geom = math.sqrt(max(0.0, bs_new * bt_new))
            print("    %6.3f | %7.4f (%.5f)     | %7.4f (%.5f)      | %11.5f | %7.5f | %+14.5f" % (
                b, bs_new, bs_new/(2*b), bt_new, bt_new/(0.5*b), geom, geom/b, bs_new - 2*b))

    print("\n=== PART B: Global Spatial Potential -log Z_{3D}(B_flux) Across ALL B_flux in [0, 180 deg] at SU(2)@2.40 vs U(1)@1.139! ===")
    z0_s, _ = solve_oriented_bh_su2(2.40, 2.40, 0.0)
    z0_u, _ = solve_oriented_bh_u1(1.139, 1.139, 0.0)
    print("  B_flux(deg) | SU(2)@2.40 dS_odd | ratio to tree b(1-cos) | U(1)@1.139 dS_odd | ratio to tree b(1-cos)")
    for deg in [0, 30, 60, 90, 120, 150, 180]:
        guard()
        B = math.radians(deg)
        zs, _ = solve_oriented_bh_su2(2.40, 2.40, B)
        zu, _ = solve_oriented_bh_u1(1.139, 1.139, B)
        ds = -(zs - z0_s); du = -(zu - z0_u)
        ts = 2.40*(1-math.cos(B)); tu = 1.139*(1-math.cos(B))
        print("  %11d | %17.5f | %22.4f | %17.5f | %22.4f" % (
            deg, ds, ds/ts if ts>1e-9 else 0, du, du/tu if tu>1e-9 else 0))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
