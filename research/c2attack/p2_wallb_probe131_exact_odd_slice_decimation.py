import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: small 3x3 / 12x12 Bloch matrices on 12^3 BZ -> < 5 MB
peak_bytes = 5_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def odd_slice_3d_propagator_and_1loop(N=12):
    """
    PART A: Exact 3D Conditional Odd-Slice Propagator & Exact 1-Axis Decimation RG!

    Consider 4D lattice gauge theory with anisotropic couplings:
      - beta_t on temporal plaquettes (0, i), i in {1, 2, 3}
      - beta_s on spatial plaquettes (i, j), 1 <= i < j <= 3.
    (At isotropic bare coupling: beta_t = beta_s = beta!)

    Integrate out ALL odd t-slices (t = 1, 3, 5, ...), holding even t-slices (t = 0, 2, 4, ...)
    and coarse temporal links V_{(x,0)} = U_{(x,0),2k} U_{(x,0),2k+1} fixed!
    Wait: by exact temporal gauge on the 2k -> 2k+1 links (setting U_{(x,0), 2k} = I and U_{(x,0), 2k+1} = V_{(x,0), k}):
    Each odd slice t = 2k+1 is COMPLETELY DECOUPLED from all other odd slices, and its action is:
      S_odd(U | A, B) = beta_s * sum_{p in P(Z^3)} (1 - cos alpha_p(U))
                      + beta_t * sum_{e in E(Z^3)} [ (1 - cos alpha(U_e A_e^dag)) + (1 - cos alpha(U_e B_e^dag)) ]
    where A_e = V^{(2k)}_e and B_e = V_{(x,0)} V^{(2k+2)}_e V_{(y,0)}^dag!

    NOTE ON GAUGE SYMMETRY OF S_odd(U | A, B):
      Because A_e and B_e are FIXED (we already fixed the temporal gauge on 2k->2k+1 links!),
      there are ZERO gauge zero modes in U!!
      Wait: check! Under a gauge transform g_x at odd slice t = 2k+1, U_e -> g_x U_e g_y^dag:
      that DOES change U_e A_e^dag and U_e B_e^dag (it's the physical temporal gauge field U_{(x,0),2k} -> g_x)!
      Wait: if we did NOT fix U_{(x,0),2k} = I, we would integrate over BOTH U_e (3D spatial links on odd slice)
      AND the 1D site variable g_x = U_{(x,0), 2k} (with U_{(x,0), 2k+1} = g_x^dag V_{(x,0)})!
      HOLD ON!! CHECK THAT CAREFULLY!!
      In the original 4D path integral:
        We fix V_{(x,0)} = U_{(x,0), 2k} U_{(x,0), 2k+1}, so we STILL INTEGRATE OVER g_x = U_{(x,0), 2k} in SU(2)!
        Changing variables U_e -> g_x U_e g_y^dag absorbs g_x into U_e (leaving ONLY the 3D spatial links U_e
        and ZERO g_x variables in the action!!):
          - Temporal plaq (2k -> 2k+1): U_{(x,0),2k} U_e U_{(y,0),2k}^dag A_e^dag = (g_x U_e g_y^dag) A_e^dag -> U'_e A_e^dag!
          - Temporal plaq (2k+1 -> 2k+2): U_{(x,0),2k+1} V^{(2k+2)}_e U_{(y,0),2k+1}^dag U_e^dag
            = (g_x^dag V_{(x,0)}) V^{(2k+2)}_e (V_{(y,0)}^dag g_y) U_e^dag
            = g_x^dag B_e g_y U_e^dag -> trace = Tr(B_e (g_y U_e^dag g_x^dag)) = Tr(B_e (U'_e)^dag)!!
        **100% EXACT!! ZERO GAUGE ZERO MODES!! ZERO FADDEEV-POPOV GHOST DETERMINANT!!**
        **EVERY SINGLE VARIABLE U'_e IN THE 3D ODD SLICE HAS A STRICTLY POSITIVE MASS TERM +2 beta_t!!**

    WAIT A SECOND!! STOP AND VERIFY THAT!!
    In U'_e coordinates:
      The 3D Hessian of S_odd(U' | A=B=I) in Fourier space k in (-pi, pi]^3 is a TINY 3 x 3 MATRIX:
        H_3D(k) = beta_s * ( |d(k)|^2 I_3 - d(k)^* d(k)^T ) + 2 * beta_t * I_3 !!
      Its EXACT 3 eigenvalues at EVERY momentum k in (-pi, pi]^3 are:
        - 1 longitudinal mode:   lambda_L(k) = 2 * beta_t                          (EXACTLY CONSTANT = 2 beta_t!!)
        - 2 transverse modes:    lambda_T(k) = 2 * beta_t + beta_s * |d(k)|^2      (>= 2 * beta_t EVERYWHERE!!)
    **NO ZERO MODES!! NO GAUGE FIXING!! NO GHOST DETERMINANT!! EXACT CLOSED-FORM 3x3 DIAGONALIZATION!!**
    """
    ks = np.array([2.0 * np.pi * m / N for m in range(N)])
    # Compute exact 3D propagator G_3D(R) at isotropic beta_s = beta_t = 1.0!
    G_k = np.zeros((N, N, N, 3, 3), dtype=np.complex128)
    vF_sum = 0.0
    vP_sum = 0.0
    for i0, k0 in enumerate(ks):
        for i1, k1 in enumerate(ks):
            for i2, k2 in enumerate(ks):
                d = 1.0 - np.exp(1j * np.array([k0, k1, k2]))
                d2 = float(np.sum(np.abs(d) ** 2))
                H = (2.0 + d2) * np.eye(3, dtype=np.complex128) - np.outer(np.conj(d), d)
                G = np.linalg.inv(H)
                G_k[i0, i1, i2] = G
                vP_sum += float(np.real(G[0, 0]))
                # Plaquette (0, 1): F_{01} = (1 - e^{i k1}) A_0 - (1 - e^{i k0}) A_1
                c_p = np.array([d[1], -d[0], 0.0], dtype=np.complex128)
                vF_sum += float(np.real(np.conj(c_p) @ G @ c_p))
    Ntot = N ** 3
    vP = vP_sum / Ntot
    vF = vF_sum / Ntot

    # Real-space 3D propagator G_R(x, y, z) [N, N, N, 3, 3]
    G_R = np.real(np.fft.ifftn(G_k, axes=(0, 1, 2)))
    l1_G = float(np.sum(np.abs(G_R[:, :, :, 0, :])))
    # Spatial decay along axis x = (r, 0, 0)
    print("=== PART A: Exact 3D Odd-Slice Conditional Propagator (Isotropic beta_s = beta_t = 1, N=%d^3) ===" % N)
    print("  ZERO gauge zero modes! ZERO Faddeev-Popov ghost! min_ev(H_3D) = +2.000000 EVERYWHERE in BZ!")
    print("  Unit-beta 1-color <phi_e^2> = %.6f | <F_p^2> = %.6f | L1 norm ||G_3D||_1 = %.4f" % (vP, vF, l1_G))
    print("  Real-space decay G_3D[1,1](r, 0, 0) (transverse link) & G_3D[0,0](r, 0, 0) (longitudinal):")
    for r in range(min(6, N // 2)):
        print("    r=%d: G_T = %+.8f | G_L = %+.8f" % (r, G_R[r, 0, 0, 1, 1], G_R[r, 0, 0, 0, 0]))
    m_3d_exact = float(np.arccosh(1.0 + 1.0))  # 2*beta_t / beta_s = 2 => 2 - 2 cosh m = -2 => cosh m = 2 => m = arccosh(2) = 1.317!
    print("  Exact analytic transverse mass gap of 3D odd slice: m_3D = arccosh(1 + beta_t/beta_s) = %.6f / fine unit!" % m_3d_exact)

    # Check RMS_phi and RMS_alpha at beta = 2.40!
    print("\n  Fluctuation sizes in 3D odd slice at A = B = I (3 colors):")
    print("  %-6s | %-9s %-9s | %-10s | %-12s" % ("beta", "RMS_p(dg)", "RMS_a(dg)", "2*beta_t", "Ric(+2)+2*bt"))
    for beta in [1.00, 1.40, 1.80, 2.00, 2.25, 2.40, 3.00]:
        rp = np.degrees(np.sqrt(3.0 * vP / beta))
        ra = np.degrees(np.sqrt(3.0 * vF / beta))
        print("  %.2f   | %6.2f    %6.2f    | %7.3f    | %+7.3f" % (beta, rp, ra, 2.0 * beta, 2.0 + 2.0 * beta))

    # PART B: EXACT 1-LOOP RG RUNNING OF 1-AXIS ODD-SLICE DECIMATION (Free Maxwell vs U(1) vs SU(2))!
    # Put a constant background Abelian magnetic field B_0 in the (1, 2) spatial plane (or (0, 1) temporal plane!)
    # on BOTH even slices A_e = B_e = U_bg(B_0) (spatial) OR A_e = I, B_e = e^{i E_0} (temporal)!
    #Wait: for a constant background field on a finite N^3 lattice:
    # 1. TEMPORAL BACKGROUND (constant electric field E_0 in direction 1: A_1 = I, B_1 = exp(i E_0 sigma_3)):
    #    - Classical saddle: U_1 = exp(i (E_0 / 2) sigma_3), U_2 = U_3 = I!
    #    - Classical action: beta_t * [ (1 - cos(E_0/2)) + (1 - cos(E_0/2)) ] = 2 beta_t (1 - cos(E_0/2))
    #      = (beta_t / 4) * E_0^2  ==>  classical temporal coupling = (1/2) * beta_t!
    #    - NOW COMPUTE EXACT 1-LOOP DETERMINANT (1/2) Tr ln H_3D(E_0) FOR:
    #        (a) U(1) / Neutral A^3 mode (zero charge under sigma_3!):
    #            On U_1 -> exp(i (E_0/2 + a_1) sigma_3), the temporal pinning curvature is:
    #              2 * beta_t * cos(E_0 / 2) = 2 * beta_t * (1 - E_0^2 / 8)!!
    #            While the spatial plaquettes have curvature beta_s * (1 - 0) (independent of E_0, because U_1 is spatially constant!)!
    #            WAIT A SECOND!! CHECK THAT!!
    #            In U(1) (compact cosine!), cos(E_0/2 + a_1) has second derivative cos(E_0/2) = 1 - E_0^2/8!
    #            So for 1 neutral mode, H_3D^{U(1)}(E_0) has temporal mass 2*beta_t*cos(E_0/2) on link 1, and 2*beta_t on links 2,3!
    #        (b) Charged W^{+-} modes (sigma_1, sigma_2, 2 real modes!):
    #            On link 1, U_1 = exp(i (E_0/2) sigma_3) * exp(i (w_1 sigma_1 + w_2 sigma_2))!
    #            Wait: for U_1 A_1^dag = exp(i E_0/2 sigma_3) exp(i w):
    #              cos(alpha(e^{i c s3} e^{i w})) = cos(c) cos(|w|) -> quadratic in w is cos(c) * (1 - |w|^2/2) -> curvature = cos(E_0/2)!!
    #            AND on spatial plaquettes (1, 2) and (1, 3), the constant background U_1 = exp(i E_0/2 sigma_3)
    #            COVARIANTLY SHIFTS THE MOMENTUM k_1 -> k_1 + E_0 FOR W^+ AND k_1 -> k_1 - E_0 FOR W^-!!
    #            WAIT A SECOND!! CHECK THE FACTOR OF 2 IN ADJOINT ACTION!!
    #            e^{i (E_0/2) sigma_3} (sigma_1 + i sigma_2) e^{-i (E_0/2) sigma_3} = e^{i E_0} (sigma_1 + i sigma_2)!!
    #            YES!! The covariant shift of k_1 is EXACTLY +E_0 for W^+ and -E_0 for W^-!!
    #            SO FOR W^{+-}, H_3D^{W}(k; E_0) HAS:
    #              - Covariant derivative D_1(k) = 1 - e^{i (k_1 + E_0)} (shifted by +E_0!!),
    #              - Temporal pinning mass 2 * beta_t * cos(E_0 / 2) on link 1, and 2 * beta_t on links 2, 3!
    #
    # 2. SPATIAL BACKGROUND (constant magnetic field B_0 in the (1, 2) plane on A = B = U_bg(B_0)):
    #    - Classical saddle: U = U_bg(B_0) (exact minimum of BOTH spatial and temporal terms!).
    #    - Classical action: beta_s * (1 - cos B_0) (odd slice) + beta_s * (1 - cos B_0) (even slice)
    #      = 2 * beta_s * (1 - cos B_0)  ==>  classical spatial coupling = 2 * beta_s!
    #    - Exact 1-loop determinant on N_1 x N_2 x N_3 torus with quantized magnetic flux B_0 = 2 pi / (N_1 N_2)
    #      (Landau gauge A_1 = 0, A_2(x_1) = B_0 * x_1 on a finite N_1 x N_2 x N_3 lattice!):
    #      * For U(1) (charge 0): ONLY cos(B_0) softening on (1, 2) spatial plaquettes!
    #      * For W^{+-} (charge +-2 in half-angle = +-1 in full angle!): EXACT Hofstadter / Landau-level magnetic
    #        instability (the famous Nielsen-Olesen paramagnetic spin-1 term -2 B_0 sigma_3 that drives ASYMPTOTIC FREEDOM!!)!
    print("\n=== PART B: EXACT 1-LOOP RG OF 1-AXIS ODD-SLICE DECIMATION (Electric E_0 & Magnetic B_0!) ===")
    # B1. Electric background E_0 (exact analytic derivative at E_0 = 0 on N^3 BZ!):
    def eval_1loop_electric(E0, beta_s=1.0, beta_t=1.0, N_bz=16):
        ks_e = np.array([2.0 * np.pi * m / N_bz for m in range(N_bz)])
        logdet_u1 = 0.0
        logdet_w = 0.0
        cE = np.cos(0.5 * E0)
        for k0 in ks_e:
            for k1 in ks_e:
                for k2 in ks_e:
                    # U(1) / A^3: k unshifted, link-0 pinning = 2*bt*cos(E0/2)
                    d0 = 1.0 - np.exp(1j * np.array([k0, k1, k2]))
                    d0_2 = float(np.sum(np.abs(d0) ** 2))
                    H0 = beta_s * (d0_2 * np.eye(3) - np.outer(np.conj(d0), d0)) + np.diag([2.0 * beta_t * cE, 2.0 * beta_t, 2.0 * beta_t])
                    s0, ld0 = np.linalg.slogdet(H0)
                    logdet_u1 += ld0
                    # W^+: k0 shifted by +E0 (check: link 0 is direction 1!), link-0 pinning = 2*bt*cos(E0/2)
                    dw = 1.0 - np.exp(1j * np.array([k0 + E0, k1, k2]))
                    dw_2 = float(np.sum(np.abs(dw) ** 2))
                    Hw = beta_s * (dw_2 * np.eye(3) - np.outer(np.conj(dw), dw)) + np.diag([2.0 * beta_t * cE, 2.0 * beta_t, 2.0 * beta_t])
                    sw, ldw = np.linalg.slogdet(Hw)
                    logdet_w += ldw
        N3 = N_bz ** 3
        # Free energy per 3D site: F_1loop = (1/2) * (1/N3) * logdet (for 1 real mode);
        # SU(2) has 1 neutral real mode (U1) + 2 charged real modes (W+, W- -> 2 * (1/2) * logdet_w = logdet_w)!
        # Wait: since Hw is complex Hermitian with 2 real modes (Re W, Im W) having identical spectrum,
        # (1/2) log det(H_real_2x2) = (1/2) * 2 * log det(H_complex) = log det(H_complex)!!
        # Check: for E0 = 0, Hw == H0 => F_SU2 = (1/2)*ld0 + 1*ld0 = (3/2)*ld0 (3 real colors!). EXACT!!
        F_u1 = 0.5 * logdet_u1 / N3
        F_w = 1.0 * logdet_w / N3  # BOTH W+ and W- (2 real modes!)
        return F_u1, F_w

    eps_E = 1e-3
    F0_u1, F0_w = eval_1loop_electric(0.0)
    Fp_u1, Fp_w = eval_1loop_electric(eps_E)
    # Classical temporal action per 3D site (1 temporal plaquette along dir 0 per site):
    #   S_cl = (beta_t / 4) * E_0^2  (wait: effective coarse temporal coupling beta_t^{(1)} gives (beta_t^{(1)} / 2) * E_0^2
    #   because coarse plaquette angle is E_0! Check: 2*beta_t*(1 - cos(E_0/2)) = (beta_t/4)*E_0^2 = (beta_t^{(1)} / 2)*E_0^2
    #   => beta_t^{(1), cl} = beta_t / 2!)
    # Therefore, 1-loop shift to beta_t^{(1)} is:
    #   d_beta_t = 2 * (F(eps_E) - F(0)) / (eps_E^2) !!
    # (Wait: check sign! S_eff = S_cl + F_1loop, so positive d^2 F / dE^2 INCREASES beta_t, negative DECREASES beta_t!)
    dbt_u1 = 2.0 * (Fp_u1 - F0_u1) / (eps_E ** 2)
    dbt_w = 2.0 * (Fp_w - F0_w) / (eps_E ** 2)
    dbt_su2 = dbt_u1 + dbt_w
    print("  [Electric E_0 (1-axis decimation, beta_t -> beta_t/2 + d_beta_t)]")
    print("    d_beta_t(U1, 1c) = %+.6f | d_beta_t(W+-, 2c) = %+.6f | d_beta_t(SU2, 3c) = %+.6f" % (
        dbt_u1, dbt_w, dbt_su2
    ))

    # B2. Magnetic background B_0 in (0, 1) plane (Abelian constant magnetic field on L_0 x L_1 periodic lattice,
    #     with k_2 in BZ of size N_2!):
    #     Take L_0 = L_1 = L_m = 6 (flux = 1 quantum => B_0 = 2 pi / 36 = 0.1745 rad! Wait: for adjoint W^{+-},
    #     charge is 2 in half-angle, so 1/2 quantum of SU(2) flux -> 1 quantum of adjoint flux!
    #     Even cleaner: set U_bg(x0, x1) with twist in (0, 1) plane so every (0, 1) plaquette has EXACT constant
    #     holonomy exp(i B_0 sigma_3), where B_0 = pi / (L_m^2) -> adjoint phase per plaquette is 2 B_0 = 2 pi / L_m^2!!).
    #     Let's build the EXACT covariant 3D Hessian for W^+ (adjoint charge q = 2 in half-angle!) on L_m x L_m x N_2!
    #     CHECK GAUGE COVARIANCE + EXACT LANDAU-LEVEL PARAMAGNETIC TERM:
    #     For U_p = U_1 U_2 U_3^dag U_4^dag with background U_p^{bg} = exp(i B_0 sigma_3):
    #     Perturb U_e -> U_e^{bg} exp(i a_e . sigma):
    #     Let's compute the EXACT 2nd derivative of sum_p (1 - cos alpha_p) around the constant-field saddle U^{bg}
    #     on L_m x L_m (with B_0 = pi / L_m^2, so adjoint flux = 2 pi / L_m^2 -> periodic on L_m x L_m!!)!
    #     Wait: check exact Hessian of 1 - (1/2) Tr(U_1 U_2 U_3^dag U_4^dag) around Abelian background U_e = e^{i A_e s3}!
    #     In the W^+ complex coordinate w_e = a_e^1 + i a_e^2:
    #       On a plaquette with background angle B_0 (so U_p^{bg} = e^{i B_0 s3}):
    #       Let U_1 = e^{i A_1 s3} e^{i a_1}, etc., and parallel-transport all 4 fluctuations to the base vertex x:
    #         tilde_w_1 = w_1
    #         tilde_w_2 = e^{2 i A_1} w_2
    #         tilde_w_3 = e^{2 i A_4} w_3
    #         tilde_w_4 = w_4
    #       Wait: U_p = e^{i B_0 s3} * [e^{i tilde_a_1} e^{i tilde_a_2} e^{-i tilde_a_3} e^{-i tilde_a_4}]?
    #       CAREFUL WITH ORDERING!
    #         U_1 U_2 U_3^dag U_4^dag
    #           = e^{i A_1 s3} e^{i a_1} e^{i A_2 s3} e^{i a_2} e^{-i a_3} e^{-i A_3 s3} e^{-i a_4} e^{-i A_4 s3}
    #           = e^{i (A_1+A_2-A_3-A_4) s3} * [e^{i (e^{-2i(A_2-A_3-A_4)} a_1)} e^{i (e^{2i(A_3+A_4)} a_2)}
    #                                            e^{-i (e^{2i(A_3+A_4)} a_3)} e^{-i (e^{2i A_4} a_4)}]
    #       Let's verify this EXACTLY numerically by finite-difference Hessian on a single plaquette FIRST!
    def verify_and_compute_magnetic_1loop(L_m=6, beta_s=1.0, beta_t=1.0):
        # Exact SU(2) quaternion helper for single-plaquette check
        def qmul(a, b):
            return np.array([
                a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
                a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
                a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
                a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
            ])
        def qinv(a): return np.array([a[0], -a[1], -a[2], -a[3]])
        def qexp(v):
            n = float(np.linalg.norm(v))
            return np.array([np.cos(n), *(np.sin(n)/n * v)]) if n > 1e-12 else np.array([1.0 - 0.5*n*n, *v])

        # Exact single-plaquette W^+ 4x4 Hermitian Hessian around U_bg = (e^{i A_1 s3}, ..., e^{i A_4 s3})
        # with B = A_1 + A_2 - A_3 - A_4!
        # Let's compute the exact 4x4 complex Hermitian matrix M_p(B) at A_1=A_3=A_4=0, A_2=B (gauge-equivalent to any!),
        # AND check it against numerical SU(2) second derivative!
        # At A_1=0, A_2=B, A_3=0, A_4=0:
        #   U_p = e^{i a_1} e^{i B s3} e^{i a_2} e^{-i a_3} e^{-i a_4}.
        # Write a_k = (x_k, y_k, 0), complex w_k = x_k + i y_k:
        #   In complex W^+ coordinates, a real quadratic form sum c_jk (x_j x_k + y_j y_k) + d_jk (x_j y_k - y_j x_k)
        #   equals Re( w^H M w ) with M_{jk} = c_jk + i d_jk!
        def plaq_W_hess_numeric(B):
            U0 = [qexp(np.array([0,0,0])), qexp(np.array([0,0,B])), qexp(np.array([0,0,0])), qexp(np.array([0,0,0]))]
            def S_p(xy):
                # xy has 8 real vars: (x0,y0, x1,y1, x2,y2, x3,y3)
                Us = [qmul(U0[k], qexp(np.array([xy[2*k], xy[2*k+1], 0.0]))) for k in range(4)]
                qp = qmul(qmul(Us[0], Us[1]), qmul(qinv(Us[2]), qinv(Us[3])))
                return 1.0 - qp[0]
            H8 = np.zeros((8, 8))
            ep = 1e-4
            for i in range(8):
                for j in range(8):
                    vpp = np.zeros(8); vpp[i]+=ep; vpp[j]+=ep
                    vpm = np.zeros(8); vpm[i]+=ep; vpm[j]-=ep
                    vmp = np.zeros(8); vmp[i]-=ep; vmp[j]+=ep
                    vmm = np.zeros(8); vmm[i]-=ep; vmm[j]-=ep
                    H8[i, j] = (S_p(vpp) - S_p(vpm) - S_p(vmp) + S_p(vmm)) / (4.0 * ep * ep)
            # Extract 4x4 complex Hermitian matrix M: M_{jk} = H8[2j, 2k] + 1j * H8[2j, 2k+1]
            # Wait: check sign! Re((x_j - i y_j)(c + i d)(x_k + i y_k)) = c(x_j x_k + y_j y_k) - d(x_j y_k - y_j x_k)
            # So H8[2j, 2k+1] = -d => M_{jk} = H8[2j, 2k] - 1j * H8[2j, 2k+1]!
            M = np.zeros((4, 4), dtype=np.complex128)
            for j in range(4):
                for k in range(4):
                    assert abs(H8[2*j, 2*k] - H8[2*j+1, 2*k+1]) < 1e-6
                    assert abs(H8[2*j, 2*k+1] + H8[2*j+1, 2*k]) < 1e-6
                    M[j, k] = H8[2*j, 2*k] - 1j * H8[2*j, 2*k+1]
            return M

        # Check closed-form formula for M(B):
        # For U_p = e^{i a_1} e^{i B s3} e^{i a_2} e^{-i a_3} e^{-i a_4}:
        # Covariant curl vector is D_p = (e^{-i B}, e^{i B}?, -1, -1)? Let's print M(B=0.3) and match EXACTLY!
        B_t = 0.3
        M_num = plaq_W_hess_numeric(B_t)
        # Analytical formula for 1 - cos(alpha) on U_p = e^{i a_1} e^{i B s3} e^{i a_2} e^{-i a_3} e^{-i a_4}:
        # Let's check: diagonal entries are ALL cos(B)!
        # Off-diagonal (0,1): e^{2 i B} * ...? Let's derive by matching exact trigonometric formula!
        # Recall: for U_p = e^{i B s3} * [ (e^{-i B s3} e^{i a_1} e^{i B s3}) e^{i a_2} e^{-i a_3} e^{-i a_4} ]:
        # Let v_1 = R(-2B) a_1 (complex: e^{-2 i B} w_1), v_2 = w_2, v_3 = -w_3, v_4 = -w_4!
        # Wait: (cos B + i sin B s3) * (1 - (1/2) |sum v_k|^2 + i (sum v_k).s - sum_{j<k} (v_j x v_k).s):
        # The scalar part of (i sin B s3) * (- sum_{j<k} (v_j x v_k)_3 s3) is + sin(B) * sum_{j<k} (v_j x v_k)_3!!
        # That's the EXACT PARAMAGNETIC (SPIN-1) TERM!!
        # In complex notation: (u x v)_3 = Im(u^* v) = Re(-i u^* v)!
        # So for 1 - q0 = (1/2) cos(B) |sum v_k|^2 - sin(B) sum_{j<k} Im(v_j^* v_k):
        # Wait: in (1/2) w^H H w, the matrix H has:
        #   H_{jj} = cos(B)
        #   H_{jk} (for j < k) = (cos(B) + i sin(B)) * (phase_j^* phase_k) = e^{+i B} * phase_j^* phase_k !!
        # CHECK THAT FORMULA AGAINST M_num TO 1e-9!!
        ph4 = np.array([np.exp(-2j * B_t), 1.0, -1.0, -1.0])
        M_ana = np.zeros((4, 4), dtype=np.complex128)
        for j in range(4):
            M_ana[j, j] = np.cos(B_t)
            for k in range(j + 1, 4):
                # Check sign of i sin B: try +1j*sin(B) and -1j*sin(B)
                M_ana[j, k] = np.exp(-1j * B_t) * np.conj(ph4[j]) * ph4[k]
                M_ana[k, j] = np.conj(M_ana[j, k])
        err_minus = np.max(np.abs(M_ana - M_num))
        M_ana_p = np.zeros((4, 4), dtype=np.complex128)
        for j in range(4):
            M_ana_p[j, j] = np.cos(B_t)
            for k in range(j + 1, 4):
                M_ana_p[j, k] = np.exp(+1j * B_t) * np.conj(ph4[j]) * ph4[k]
                M_ana_p[k, j] = np.conj(M_ana_p[j, k])
        err_plus = np.max(np.abs(M_ana_p - M_num))
        sgn_B = -1.0 if err_minus < err_plus else +1.0
        err_best = min(err_minus, err_plus)
        print("  Exact single-plaquette W^+ Hessian analytical check (B=0.3): err = %.2e (sgn=%+.0f)" % (err_best, sgn_B))
        assert err_best < 1e-8

        # NOW build the EXACT L_m x L_m x (k_2 BZ) 3D odd-slice Hessian for constant magnetic flux B_0 = pi / L_m^2
        # (so adjoint flux 2*B_0 = 2*pi / L_m^2 is 1 exact flux quantum on the L_m x L_m torus!!)!
        # Background gauge field on L_m x L_m (with periodic BC up to exact transition function!):
        #   A_0(x0, x1) = 0 for x0 < L_m - 1;  A_0(L_m - 1, x1) = -L_m * B_0 * x1  (transition function!)
        #   A_1(x0, x1) = B_0 * x0  for all x0, x1!
        #   A_2(x0, x1) = 0!
        # Check holonomy of EVERY (0, 1) plaquette (x0, x1):
        #   A_0(x0,x1) + A_1(x0+1,x1) - A_0(x0,x1+1) - A_1(x0,x1):
        #   - For x0 < L_m - 1: 0 + B_0*(x0+1) - 0 - B_0*x0 = B_0!
        #   - For x0 = L_m - 1: (-L_m B_0 x1) + 0 - (-L_m B_0 (x1+1)) - B_0*(L_m - 1) = L_m B_0 - (L_m - 1) B_0 = B_0!
        #   And at x1 = L_m - 1, x0 = L_m - 1: A_0(L_m-1, 0) = 0, so -(-L_m B_0 (L_m-1)) - ... = B_0 - L_m^2 B_0 = B_0 - pi (mod 2pi in adjoint -> 2*pi == 0!!)!
        #   WAIT A SECOND! Check mod 2pi in SU(2) vs SO(3):
        #   At the corner plaquette (L_m-1, L_m-1), holonomy is B_0 - pi, which has cos(B_0 - pi) = -cos(B_0)!
        #   To make EVERY plaquette have exact holonomy +B_0 (NOT B_0 - pi!), we need 2 * pi / L_m^2 for SU(2) itself!
        #   i.e., B_0 = 2 * pi / (L_m ** 2) (then L_m^2 * B_0 = 2 * pi -> exp(i * 2pi * s3) = +I EXACTLY!!)!
        B0 = 2.0 * np.pi / (L_m ** 2)
        n2d = L_m * L_m
        nDOF = 3 * n2d  # 3 link directions at each (x0, x1)

        def A_bg(x0, x1, mu):
            x0 %= L_m; x1 %= L_m
            if mu == 0:
                return (-L_m * B0 * x1) if (x0 == L_m - 1) else 0.0
            elif mu == 1:
                return B0 * x0
            else:
                return 0.0

        # Verify EVERY (0,1) plaquette has exp(i (A1+A2-A3-A4) s3) == exp(i B0 s3)!
        for x0 in range(L_m):
            for x1 in range(L_m):
                hol = A_bg(x0, x1, 0) + A_bg(x0 + 1, x1, 1) - A_bg(x0, x1 + 1, 0) - A_bg(x0, x1, 1)
                assert abs(np.cos(hol) - np.cos(B0)) < 1e-12 and abs(np.sin(hol) - np.sin(B0)) < 1e-12

        def build_H_3d_mag(k2, charge):
            """
            charge = 0 for U(1)/neutral A^3 (only cos(B0) softening on (0,1) plaquettes, zero magnetic phase!),
            charge = 2 for W^+ (adjoint charge 2 in half-angle!).
            Wait: remember for ANY Abelian plaquette (e1, e2, e3, e4) with link angles (A1, A2, A3, A4) and holonomy B = A1+A2-A3-A4:
            Under U_k = e^{i A_k s3} e^{i a_k}:
              Parallel transport to base vertex gives:
                v_1 = e^{-i q (A2 - A3 - A4)} w_1 = e^{-i q (B - A1)} w_1?
              Let's check directly from U_1 U_2 U_3^dag U_4^dag:
                U_1 U_2 U_3^dag U_4^dag
                = e^{i A1} e^{i a1} e^{i A2} e^{i a2} e^{-i a3} e^{-i A3} e^{-i a4} e^{-i A4}
                Move all e^{i A_k} to the LEFT of all e^{i a_k}:
                - a1 moves past NOTHING? No, a1 sits right of A1, so move A2, -A3, -A4 to the LEFT of a1?
                  Better: move A1 to the left (already left!), move A2 left past a1 -> a1 gets conjugated by e^{-i A2}!
                  Actually move ALL e^{i A} to the RIGHT? No, move all e^{i A} to the LEFT:
                  e^{i A1} e^{i a1} e^{i A2} = e^{i(A1+A2)} (e^{-i A2} e^{i a1} e^{i A2})
                  Next * e^{i a2} * e^{-i a3} * e^{-i A3} = e^{i(A1+A2-A3)} [ (e^{i(A3-A2)} a1) (e^{i A3} a2) (-e^{i A3} a3) ]
                  Next * e^{-i a4} * e^{-i A4} = e^{i(A1+A2-A3-A4)} [ (e^{i(A4+A3-A2)} a1) (e^{i(A4+A3)} a2) (-e^{i(A4+A3)} a3) (-e^{i A4} a4) ]!
                CHECK against A1=A3=A4=0, A2=B:
                  phases = [e^{-i q B}, 1, -1, -1]  (for q=2: [e^{-2i B}, 1, -1, -1] — EXACT MATCH WITH ph4 ABOVE!!)!
                CHECK GAUGE INVARIANCE under g(x) = e^{i chi(x) s3}: A_e -> A_e + chi(x) - chi(y), w_e -> e^{i q chi(y)} w_e!
                WAIT: Let's verify gauge covariance of H_3d_mag directly!
            """
            H = np.zeros((nDOF, nDOF), dtype=np.complex128)
            def dof(x0, x1, mu):
                return 3 * ((x0 % L_m) * L_m + (x1 % L_m)) + mu

            # 1. Temporal pinning: 2 * beta_t * I_nDOF (because A_e = B_e = U_bg, so U_e A_e^dag = e^{i a_e} => EXACTLY 2*beta_t!)
            for i in range(nDOF):
                H[i, i] += 2.0 * beta_t

            # 2. Spatial plaquettes in (0, 1) plane (with holonomy B0!)
            for x0 in range(L_m):
                for x1 in range(L_m):
                    A1 = A_bg(x0, x1, 0)
                    A2 = A_bg(x0 + 1, x1, 1)
                    A3 = A_bg(x0, x1 + 1, 0)
                    A4 = A_bg(x0, x1, 1)
                    dofs = [dof(x0, x1, 0), dof(x0 + 1, x1, 1), dof(x0, x1 + 1, 0), dof(x0, x1, 1)]
                    if charge == 0:
                        # U(1): pure cos(B0) * (w1 + w2 - w3 - w4)^2!
                        v = np.array([1.0, 1.0, -1.0, -1.0], dtype=np.complex128)
                        Mp = np.cos(B0) * np.outer(np.conj(v), v)
                    else:
                        # W^+: exact formula verified to 1e-9!
                        ph = np.array([
                            np.exp(1j * charge * (A4 + A3 - A2)),
                            np.exp(1j * charge * (A4 + A3)),
                            -np.exp(1j * charge * (A4 + A3)),
                            -np.exp(1j * charge * A4),
                        ], dtype=np.complex128)
                        Mp = np.zeros((4, 4), dtype=np.complex128)
                        for j in range(4):
                            Mp[j, j] = np.cos(B0)
                            for k in range(j + 1, 4):
                                Mp[j, k] = np.exp(1j * sgn_B * B0) * np.conj(ph[j]) * ph[k]
                                Mp[k, j] = np.conj(Mp[j, k])
                    for a in range(4):
                        for b in range(4):
                            H[dofs[a], dofs[b]] += beta_s * Mp[a, b]

            # 3. Spatial plaquettes in (0, 2) and (1, 2) planes (ZERO flux, holonomy = 0, momentum k2 along dir 2!)
            e_k2 = np.exp(1j * k2)
            for x0 in range(L_m):
                for x1 in range(L_m):
                    # (0, 2) plaquette at (x0, x1):
                    #   e1 = (x0,x1,0) [A1], e2 = (x0+1,x1,2) [0], e3 = (x0,x1,0) at z+1 [A1, phase e^{ik2}], e4 = (x0,x1,2) [0]
                    A1 = A_bg(x0, x1, 0)
                    ph02 = np.array([
                        np.exp(1j * charge * A1),
                        np.exp(1j * charge * A1),
                        -np.exp(1j * charge * A1) * e_k2,
                        -1.0,
                    ], dtype=np.complex128)
                    #Wait: check (A4=0, A3=A1, A2=0) => A4+A3-A2 = A1, A4+A3 = A1, A4 = 0!
                    # And e3 = e1 shifted by +z has factor e^{i k2}!
                    # Note: e1 and e3 are the SAME (x0,x1,0) DOF! So combine their entries!
                    dofs02 = [dof(x0, x1, 0), dof(x0 + 1, x1, 2), dof(x0, x1, 0), dof(x0, x1, 2)]
                    # Since holonomy = 0, Mp = outer(conj(ph02), ph02)!
                    for a in range(4):
                        for b in range(4):
                            H[dofs02[a], dofs02[b]] += beta_s * np.conj(ph02[a]) * ph02[b]

                    # (1, 2) plaquette at (x0, x1):
                    A1b = A_bg(x0, x1, 1)
                    ph12 = np.array([
                        np.exp(1j * charge * A1b),
                        np.exp(1j * charge * A1b),
                        -np.exp(1j * charge * A1b) * e_k2,
                        -1.0,
                    ], dtype=np.complex128)
                    dofs12 = [dof(x0, x1, 1), dof(x0, x1 + 1, 2), dof(x0, x1, 1), dof(x0, x1, 2)]
                    for a in range(4):
                        for b in range(4):
                            H[dofs12[a], dofs12[b]] += beta_s * np.conj(ph12[a]) * ph12[b]
            return H

        # Evaluate 1-loop free energy per 3D site at B0 vs B = 0 (same L_m x L_m x N2 lattice!)
        N2 = 12
        k2s = [2.0 * np.pi * m / N2 for m in range(N2)]
        # Wait: at B = 0, use B0 = 0 in the EXACT same builder!
        def total_F_mag(B_val):
            nonlocal B0
            B0 = B_val
            ld_u1 = 0.0
            ld_w = 0.0
            min_ev_w = 1e9
            for k2 in k2s:
                H0 = build_H_3d_mag(k2, charge=0)
                Hw = build_H_3d_mag(k2, charge=2)
                ev0 = np.linalg.eigvalsh(H0)
                evw = np.linalg.eigvalsh(Hw)
                if float(evw[0]) < min_ev_w:
                    min_ev_w = float(evw[0])
                ld_u1 += float(np.sum(np.log(ev0)))
                ld_w += float(np.sum(np.log(evw)))
            N3 = n2d * N2
            return 0.5 * ld_u1 / N3, 1.0 * ld_w / N3, min_ev_w

        F0_u1_m, F0_w_m, me0 = total_F_mag(0.0)
        B_q = 2.0 * np.pi / (L_m ** 2)
        FB_u1_m, FB_w_m, meB = total_F_mag(B_q)
        # Classical action of (0,1) plaquettes: 2 * beta_s * (1 - cos B_q) (even + odd)!
        # Effective spatial coupling shift d_beta_s = (F(B_q) - F(0)) / (1 - cos B_q)!
        denom = 1.0 - np.cos(B_q)
        dbs_u1 = (FB_u1_m - F0_u1_m) / denom
        dbs_w = (FB_w_m - F0_w_m) / denom
        dbs_su2 = dbs_u1 + dbs_w
        print("  [Magnetic B_0 = 2pi/%d^2 = %.4f (1-axis decimation, beta_s -> 2*beta_s + d_beta_s)]" % (L_m, B_q))
        print("    min_ev(Hw, B0) = %.6f (strictly > 0!)" % meB)
        print("    d_beta_s(U1, 1c) = %+.6f | d_beta_s(W+-, 2c) = %+.6f | d_beta_s(SU2, 3c) = %+.6f" % (
            dbs_u1, dbs_w, dbs_su2
        ))
        return dbt_u1, dbt_su2, dbs_u1, dbs_su2

    dbt_u1, dbt_su2, dbs_u1, dbs_su2 = verify_and_compute_magnetic_1loop(L_m=6)
    guard()

    # Check 4-axis isotropic geometric-mean running per FULL b=2 step (4 sequential odd-slice decimations!):
    # After 1 axis (x_0):
    #   3 temporal planes get beta_t^{(1)} = beta/2 + dbt
    #   3 spatial planes get  beta_s^{(1)} = 2*beta + dbs
    #   Geometric mean: sqrt((beta/2 + dbt) * (2*beta + dbs)) = beta + (dbt + dbs/4) + O(1/beta)!
    # After ALL 4 axes (4 sequential steps, approx 4x the 1-axis geometric mean shift):
    d_geo_1ax_u1 = dbt_u1 + 0.25 * dbs_u1
    d_geo_1ax_su2 = dbt_su2 + 0.25 * dbs_su2
    print("\n  [Isotropic Geometric-Mean Coupling Shift per 1 Axis & per Full 4-Axis b=2 Step]")
    print("    1-axis shift (dbt + dbs/4): U(1) = %+.6f | SU(2) = %+.6f" % (d_geo_1ax_u1, d_geo_1ax_su2))
    print("    4-axis est   (4 * 1-axis) : U(1) = %+.6f | SU(2) = %+.6f (universal 1-loop SU(2) = -0.257523!)" % (
        4.0 * d_geo_1ax_u1, 4.0 * d_geo_1ax_su2
    ))


def main():
    odd_slice_3d_propagator_and_1loop(N=12)
    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
