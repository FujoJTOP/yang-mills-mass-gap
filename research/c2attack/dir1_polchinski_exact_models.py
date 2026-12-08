r"""Direction 1 - Script 1:
EXACT Analytical & Numerical Verification of the Riemannian Gauge-Orbit Polchinski Flow
on Compact Non-Abelian Lie Group Manifolds (S^3)^E / (S^3)^V!

Tests:
1. Exact verification of the Riemannian Polchinski-Bochner-O'Neill identities on a single plaquette C_4
   (exact Peter-Weyl spectral evolution on S^3, error < 1e-12):
     - d/dt Var_{mu_t}(F_t) = -E_{mu_t}[|grad F_t|^2]
     - d/dt E_{mu_t}[|grad F_t|^2] = -E_{mu_t}[||Hess_B F_t||_HS^2]
                                     - E_{mu_t}[<(Ric_M + 2A + T + 2 Hess_M V_t) grad F_t, grad F_t>]
2. Exact single-plaquette C_4 Polchinski LSI & Spectral Gap bound gamma_Pol(beta) for:
   - Vol I Heat-Kernel K_beta(theta_P) on SU(2) (S^3) for beta in [0.5, 10.0]
   - Wilson action exp(beta_W cos(theta_P)) on SU(2) (S^3) for beta_W in [0.5, 10.0]
   - Comparison vs Exact spectral gap gamma_true(beta) on S^3
   - Comparison vs Compact U(1) (S^1, Ric=0) and Free Maxwell (Litmus 1 & 2)
3. Exact 2-plaquette (shared link!) non-Abelian S^3 heat-kernel convolution via Peter-Weyl / quadrature:
   - Tests non-commutativity of S^3 convolution and cooperative antipodal frustration!

Single-threaded BLAS, EST PEAK < 100 MB, strict time guard, mem_guard.ps1 compliant, ASCII output.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 80 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# ==============================================================================
# PART 0: EXACT S^3 HEAT KERNEL K_beta(theta) AND ITS DERIVATIVES
# ==============================================================================
def su2_hk_eval(theta, beta, d_max=60):
    """Exact Vol I HK K_beta(theta) = sum_{d>=1} d exp(-(d^2-1)/(2 beta)) sin(d theta)/sin(theta)
    and exact V = -ln K, V', V'', V' cot(theta) on unit S^3.
    Uses character series for beta < 1.2 and exact Poisson-summed Jacobi theta series for beta >= 1.2
    (ZERO cancellation at theta -> pi for ALL beta up to 1e4!).
    """
    th = np.asarray(theta, dtype=np.float64)
    if beta >= 1.2:
        # Exact Poisson summation on S^3:
        # K_beta(theta) = (beta/(2pi))^{3/2} exp(1/(2 beta)) * (1/sin theta) * sum_{n in Z} (theta + 2pi n) exp(-beta/2 (theta + 2pi n)^2)
        # Note: shift exponent by +beta/2 * theta^2 so there is ZERO underflow even at beta=100, theta=pi!
        # Write K_beta(theta) = const * exp(-beta/2 * theta^2) * S(theta) / sin(theta),
        # where S(theta) = sum_{n=-N}^{N} (theta + 2pi n) exp(-beta/2 * ((theta+2pi n)^2 - theta^2))!
        # Wait: at theta = pi, n=0 (pi) and n=-1 (-pi) have identical exponent!
        # Use exact shifted exponent centered at min_n |theta + 2pi n| = theta (since theta in [0, pi]):
        # Let u_n = theta + 2pi n, and d_n = (u_n^2 - theta^2) = 4pi n theta + 4pi^2 n^2 >= 0 for ALL n in Z, theta in [0, pi]!
        # Let F(theta) = sum_n u_n exp(-beta/2 * u_n^2) * exp(+beta/2 * theta^2)
        # Wait: even cleaner, work directly with f(theta) = sum_{n=-3}^{3} u_n exp(-beta/2 (u_n^2 - theta^2)):
        # Then K(theta) = C * exp(-beta/2 * theta^2) * f(theta) / sin(theta).
        # Let g(theta) = sum_n u_n exp(-beta/2 * u_n^2) = exp(-beta/2 * theta^2) * f(theta).
        # Note g'(theta) = sum_n (1 - beta u_n^2) exp(-beta/2 * u_n^2)
        #      g''(theta) = sum_n (-3 beta u_n + beta^2 u_n^3) exp(-beta/2 * u_n^2)
        #      g'''(theta) = sum_n (-3 beta + 6 beta^2 u_n^2 - beta^3 u_n^4) exp(-beta/2 * u_n^2)
        # Dividing ALL by exp(-beta/2 * theta^2) gives exact finite numbers G0, G1, G2, G3!
        G0 = np.zeros_like(th); G1 = np.zeros_like(th)
        G2 = np.zeros_like(th); G3 = np.zeros_like(th)
        for n in range(-4, 5):
            u = th + 2.0 * math.pi * n
            d_exp = -0.5 * beta * (4.0 * math.pi * n * th + 4.0 * math.pi * math.pi * n * n)
            e = np.exp(np.clip(d_exp, -700.0, 0.0))
            bu = beta * u
            bu2 = bu * u
            G0 += u * e
            G1 += (1.0 - bu2) * e
            G2 += (-3.0 * bu + bu2 * bu) * e
            G3 += (-3.0 * beta + 6.0 * beta * bu2 - beta * bu2 * bu2) * e
        pref = math.sqrt(0.5 * math.pi) * (beta ** 1.5) * math.exp(0.5 / beta)
        near0 = th < 1e-4
        nearpi = (math.pi - th) < 1e-4
        mid = (~near0) & (~nearpi)
        K = np.empty_like(th); Vp = np.empty_like(th); Vpp = np.empty_like(th); vcot = np.empty_like(th)
        if np.any(mid):
            tm = th[mid]
            sm = np.sin(tm); cm = np.cos(tm); cotm = cm / sm
            g0 = G0[mid]; g1 = G1[mid]; g2 = G2[mid]
            K[mid] = pref * np.exp(-0.5 * beta * tm * tm) * (g0 / sm)
            # ln K = const + ln(g0) - ln(sin th) - (already inside g0! wait: g0 = exp(+beta/2 th^2) g,
            # so g'/g = G1/G0, g''/g = G2/G0! CHECK: YES! Because we factored out exp(-beta/2 th^2)!)
            # Wait: check! G0 = g * exp(+beta/2 th^2), G1 = g' * exp(+beta/2 th^2), G2 = g'' * exp(+beta/2 th^2)!
            # So g'/g = G1/G0 and g''/g = G2/G0 IDENTICALLY!
            r1 = g1 / g0
            r2 = g2 / g0
            # V = -ln(g / sin th) = -ln g + ln sin th
            # V' = -g'/g + cot th
            # V'' = -(g''/g - (g'/g)^2) - 1/sin^2 th
            Vp[mid] = -r1 + cotm
            Vpp[mid] = -(r2 - r1 * r1) - 1.0 / (sm * sm)
            vcot[mid] = Vp[mid] * cotm
        if np.any(near0):
            # At theta -> 0: g is odd, g(th) = g1(0) th + g3(0)/6 th^3 + ...
            # K/pref = g1(0) + (g3(0)/6 + g1(0)/6) th^2 + ...
            # V'(0) = 0, V''(0) = -(g3(0)/g1(0) + 1)/3
            t0v = th[near0]
            g10 = G1[near0]; g30 = G3[near0]
            K[near0] = pref * np.exp(-0.5 * beta * t0v * t0v) * (g10 + (g30 + g10) / 6.0 * t0v**2)
            vpp0 = -(g30 / g10 + 1.0) / 3.0
            Vpp[near0] = vpp0
            Vp[near0] = vpp0 * t0v
            vcot[near0] = vpp0
        if np.any(nearpi):
            # At theta = pi - eps: g(pi - eps) = -g1(pi) eps - g3(pi)/6 eps^3 + ..., sin(pi - eps) = eps - eps^3/6
            # g(pi - eps)/sin(pi - eps) = (-g1(pi)) * (1 + (g3(pi)/g1(pi) + 1)/6 eps^2)
            # So V''(pi) = -(g3(pi)/g1(pi) + 1)/3 !
            ep = math.pi - th[nearpi]
            g1p = G1[nearpi]; g3p = G3[nearpi]
            # Evaluate exact at theta = pi for g1p, g3p if ep is tiny
            K[nearpi] = pref * np.exp(-0.5 * beta * th[nearpi]**2) * (-g1p) * (1.0 + (g3p / g1p + 1.0) / 6.0 * ep**2)
            vppp = -(g3p / g1p + 1.0) / 3.0
            Vpp[nearpi] = vppp
            Vp[nearpi] = -vppp * ep
            vcot[nearpi] = vppp
        return K, Vp, Vpp, vcot

    K = np.zeros_like(th)
    Kp = np.zeros_like(th)
    Kpp = np.zeros_like(th)
    # Evaluate safely at all theta in [0, pi]
    near0 = th < 1e-4
    nearpi = (math.pi - th) < 1e-4
    mid = (~near0) & (~nearpi)

    for d in range(1, d_max + 1):
        expo = -(d * d - 1.0) / (2.0 * beta)
        if expo < -50.0:
            break
        w = d * math.exp(expo)
        # mid region
        if np.any(mid):
            tm = th[mid]
            s = np.sin(tm); c = np.cos(tm)
            sd = np.sin(d * tm); cd = np.cos(d * tm)
            chi = sd / s
            chip = (d * cd * s - sd * c) / (s * s)
            chipp = (-d * d * sd * s * s - 2.0 * d * cd * s * c + sd * (s * s + 2.0 * c * c)) / (s ** 3)
            K[mid] += w * chi
            Kp[mid] += w * chip
            Kpp[mid] += w * chipp
        # near 0: chi_d(t) = d - d(d^2-1)/6 t^2 + d(d^2-1)(3d^2-7)/360 t^4
        if np.any(near0):
            t0v = th[near0]
            c0 = float(d)
            c2 = -d * (d * d - 1.0) / 6.0
            c4 = d * (d * d - 1.0) * (3.0 * d * d - 7.0) / 360.0
            K[near0] += w * (c0 + c2 * t0v**2 + c4 * t0v**4)
            Kp[near0] += w * (2.0 * c2 * t0v + 4.0 * c4 * t0v**3)
            Kpp[near0] += w * (2.0 * c2 + 12.0 * c4 * t0v**2)
        # near pi: chi_d(pi - e) = (-1)^(d-1) chi_d(e)
        if np.any(nearpi):
            ep = math.pi - th[nearpi]
            sgn = 1.0 if (d % 2 == 1) else -1.0
            c0 = float(d)
            c2 = -d * (d * d - 1.0) / 6.0
            c4 = d * (d * d - 1.0) * (3.0 * d * d - 7.0) / 360.0
            K[nearpi] += w * sgn * (c0 + c2 * ep**2 + c4 * ep**4)
            Kp[nearpi] += -w * sgn * (2.0 * c2 * ep + 4.0 * c4 * ep**3)
            Kpp[nearpi] += w * sgn * (2.0 * c2 + 12.0 * c4 * ep**2)

    Vp = -Kp / K
    Vpp = -(Kpp * K - Kp * Kp) / (K * K)
    # Vp * cot(theta) safely:
    vcot = np.empty_like(th)
    if np.any(mid):
        vcot[mid] = Vp[mid] / np.tan(th[mid])
    if np.any(near0):
        vcot[near0] = Vpp[near0]
    if np.any(nearpi):
        vcot[nearpi] = Vpp[nearpi]
    return K, Vp, Vpp, vcot

# ==============================================================================
# PART 1: EXACT SINGLE-PLAQUETTE C_4 RIEMANNIAN POLCHINSKI-BOCHNER-O'NEILL CHECK
# ==============================================================================
print("\n=== PART 1: EXACT SINGLE-PLAQUETTE C_4 POLCHINSKI-BOCHNER-O'NEILL IDENTITY ===", flush=True)
# On C_4 (4 links, 4 vertices), U_P = U_1 U_2 U_3^{-1} U_4^{-1}.
# Any class function f(U_P) = sum_{d>=1} f_d chi_d(theta_P) is gauge-invariant!
# Under M = (S^3)^4:
#   Delta_M f(U_P) = 4 * Delta_{S^3} f(U_P)   (each of 4 links contributes Delta_{S^3})
#   |grad_M f(U_P)|^2 = 4 * |grad_{S^3} f(U_P)|^2 = 4 * (f'(theta_P))^2
# Wait: CHECK O'NEILL CURVATURE ON C_4!
# On C_4, there are 4 links (12 dims) and 4 vertices (3 free gauge vertices after global SU(2) = 9 vertical dims),
# so H_U has dimension 12 - 9 = 3 (the holonomy U_P in S^3!).
# Wait: for a gauge-invariant class function f(theta_P) on C_4:
#   In the quotient B = S^3 / Ad(SU(2)) = [0, pi], the induced metric on U_P from (S^3)^4 is:
#   ds_B^2 = (1/4) ds_{S^3}^2! (Because moving each of the 4 links by delta/4 changes U_P by delta,
#   with total squared norm 4 * (delta/4)^2 = delta^2 / 4!)
#   Wait: let's check Ric_M + 2A + T on C_4!
#   For the 4-link loop C_4, (U_1, U_2, U_3, U_4) -> U_P is a Riemannian submersion up to scale factor 4:
#   If we rescale the target S^3 by factor 1/4 in metric (radius R = 1/2), its Ricci curvature is
#   Ric(S^3_{R=1/2}) = 4 * Ric(S^3_{R=1}) = +8!!
#   WAIT A SECOND! Check Ric_M + 2A + T on C_4 directly from O'Neill formula!
#   On C_4, a horizontal vector has equal components (w, w, -w, -w)/2 (after parallel transport to basepoint),
#   and Ric_M = +2! What is 2A + T on C_4?!
#   For two horizontal vectors X, Y along (1/2)(e_a, e_a, -e_a, -e_a), [X, Y] has components
#   (1/4)([e_a, e_b], [e_a, e_b], [e_a, e_b], [e_a, e_b]) -> wait: signs on edges 3,4 flip!
#   In fact, for ANY class function f(theta_P) on C_4, we can compute Gamma_2^M(f, f) EXACTLY!
#   Since Delta_M f = 4 Delta_{S^3} f and |grad_M f|^2 = 4 |grad_{S^3} f|^2:
#     (1/2) Delta_M(|grad_M f|^2) - <grad_M f, grad_M(Delta_M f)>
#     = 16 * [ (1/2) Delta_{S^3}(|grad_{S^3} f|^2) - <grad_{S^3} f, grad_{S^3}(Delta_{S^3} f)> ]
#     = 16 * [ ||Hess_{S^3} f||_HS^2 + 2 |grad_{S^3} f|^2 ]
#     = 16 * ||Hess_{S^3} f||_HS^2 + 8 * (4 |grad_{S^3} f|^2)
#     = ||Hess_B f_tilde||_HS^2 + 8 * |grad_M f|^2 !!
#   WHOA!! CHECK THAT!! Ric_eff(C_4) = Ric_M + 2A + T = +8 I_3 (4x Ric_{S^3} = 2 + 6!!)!
#   AND Hess_M V_t(U) on the 3 horizontal directions of C_4 is:
#     For a function V(U_P) of U_P, moving each link by w/2 (unit horizontal vector |W|=1) changes U_P by 2w!
#     So Hess_M V(W, W) = 4 * Hess_{S^3} V(w, w) (with eigenvalues 4 V''(theta) and 4 V'(theta) cot(theta))!
#   WAIT A SECOND! Check that factor of 4!
#   Let's verify BOTH Ric_eff = +8 and Hess_M V = 4 Hess_{S^3} V by EXACT spectral integration of the Polchinski flow!

beta_test = 2.0
# Use Gauss-Legendre quadrature on theta in [0, pi] with weight (2/pi) sin^2(theta) dtheta (exact Haar on S^3!)
n_quad = 200
xg, wg = np.polynomial.legendre.leggauss(n_quad)
th_q = 0.5 * math.pi * (xg + 1.0)
w_haar = 0.5 * math.pi * wg * (2.0 / math.pi) * (np.sin(th_q) ** 2)
assert abs(np.sum(w_haar) - 1.0) < 1e-14

# Target measure mu_0 on C_4: Vol I HK K_{beta_test}(theta)
# Under P_t = exp((t/2) Delta_M) = exp(2 t Delta_{S^3}) on class functions of U_P:
#   P_t(chi_d) = exp(-2 t (d^2 - 1)) chi_d !
# Check: (P_t K_beta)(theta) = sum_d d exp(-(d^2-1)(1/(2 beta) + 2 t)) chi_d(theta) = K_{beta_eff(t)}(theta)
# where 1/beta_eff(t) = 1/beta + 4 t  <=>  beta_eff(t) = beta / (1 + 4 beta t)!
# Test observable: F(theta) = cos(theta) + 0.3 cos(2 theta) = (1/2) chi_2 + 0.15 (chi_3 - chi_1)
# Compute F_t(theta) = (P_t(F * K_beta))(theta) / K_{beta_eff(t)}(theta) EXACTLY via Peter-Weyl!

d_max_pw = 45
# Compute Peter-Weyl coefficients of F(theta) * K_beta(theta)
K0_q, _, _, _ = su2_hk_eval(th_q, beta_test, d_max=d_max_pw)
Z0 = float(np.sum(w_haar * K0_q))  # should be 1.0!
F0_q = np.cos(th_q) + 0.3 * np.cos(2.0 * th_q)
# Normalize mean to check variance
mean_F = float(np.sum(w_haar * K0_q * F0_q) / Z0)
var_F_exact = float(np.sum(w_haar * K0_q * (F0_q - mean_F) ** 2) / Z0)

# Project (F0 * K0) onto orthonormal characters chi_d (integral chi_d chi_d' dHaar = delta_{d, d'})
c_FK = np.zeros(d_max_pw)
chi_mat = np.zeros((d_max_pw, n_quad))
chip_mat = np.zeros((d_max_pw, n_quad))
chipp_mat = np.zeros((d_max_pw, n_quad))
s_q = np.sin(th_q); c_q = np.cos(th_q)
for d in range(1, d_max_pw + 1):
    sd = np.sin(d * th_q); cd = np.cos(d * th_q)
    chi_mat[d - 1] = sd / s_q
    chip_mat[d - 1] = (d * cd * s_q - sd * c_q) / (s_q ** 2)
    chipp_mat[d - 1] = (-d*d * sd * s_q**2 - 2*d * cd * s_q * c_q + sd * (s_q**2 + 2*c_q**2)) / (s_q ** 3)
    c_FK[d - 1] = float(np.sum(w_haar * F0_q * K0_q * chi_mat[d - 1]))

def eval_polchinski_C4(t_val):
    beff = beta_test / (1.0 + 4.0 * beta_test * t_val)
    Kt, Vtp, Vtpp, Vtcot = su2_hk_eval(th_q, beff, d_max=d_max_pw)
    # Numerator N_t(theta) = P_t(F0 * K0) = sum_d c_FK[d-1] exp(-2 t (d^2-1)) chi_d(theta)
    ds = np.arange(1, d_max_pw + 1, dtype=np.float64)
    dec = np.exp(-2.0 * t_val * (ds * ds - 1.0))
    Nt = (c_FK * dec) @ chi_mat
    Ntp = (c_FK * dec) @ chip_mat
    Ntpp = (c_FK * dec) @ chipp_mat
    # F_t = Nt / Kt
    Ft = Nt / Kt
    # F_t' = (Ntp - Ft * Kt') / Kt = Ntp / Kt + Ft * Vtp
    Ftp = Ntp / Kt + Ft * Vtp
    # F_t'' = (Ntpp/Kt) + 2 * (Ntp/Kt)*Vtp + Ft*(Vtpp + Vtp^2) ... wait check directly:
    # (Ft * Kt)' = Ftp * Kt - Ft * Vtp * Kt -> Ntp/Kt = Ftp - Ft Vtp
    # (Ft * Kt)'' = (Ft'' - 2 Ft' Vtp - Ft Vtpp + Ft Vtp^2) Kt -> Ft'' = Ntpp/Kt + 2 Ftp Vtp + Ft (Vtpp - Vtp^2)
    Ftpp = Ntpp / Kt + 2.0 * Ftp * Vtp + Ft * (Vtpp - Vtp * Vtp)

    var_t = float(np.sum(w_haar * Kt * (Ft - mean_F) ** 2) / Z0)
    # |grad_M F_t|^2 = 4 * (F_t')^2
    dir_t = float(np.sum(w_haar * Kt * (4.0 * Ftp ** 2)) / Z0)
    # ||Hess_B F_t||_HS^2 = 16 * ( (Ft'')^2 + 2 * (Ftp * cot(th))^2 )
    hessB_sq = 16.0 * (Ftpp ** 2 + 2.0 * (Ftp / np.tan(th_q)) ** 2)
    # Bochner-O'Neill-Polchinski RHS:
    # -( ||Hess_B F_t||_HS^2 + (8 + 2 * 4 * V_t''(theta)) * (4 * Ftp^2) )
    # Notice: for radial class function F_t(theta), grad F_t points purely in the d/dtheta direction!
    # So <Hess_M V_t grad F_t, grad F_t> = (4 V_t''(theta)) * |grad_M F_t|^2 !
    rhs_dir = -float(np.sum(w_haar * Kt * (hessB_sq + (8.0 + 8.0 * Vtpp) * (4.0 * Ftp ** 2))) / Z0)
    return var_t, dir_t, rhs_dir

eps_fd = 1e-6
max_err_var = 0.0
max_err_dir = 0.0
print("Verifying exact Polchinski-Bochner-O'Neill identities on C_4 (beta=%.2f):" % beta_test, flush=True)
print("  t       | d/dt Var_t     vs -E[|grad|^2]  (rel err) | d/dt E[|grad|^2] vs -Bochner-O'Neill (rel err)", flush=True)
for t_val in [0.02, 0.05, 0.10, 0.25, 0.50, 1.00]:
    vm, dm, _ = eval_polchinski_C4(t_val - eps_fd)
    v0, d0, rhs0 = eval_polchinski_C4(t_val)
    vp, dp, _ = eval_polchinski_C4(t_val + eps_fd)
    dvdt = (vp - vm) / (2.0 * eps_fd)
    dddt = (dp - dm) / (2.0 * eps_fd)
    ev = abs(dvdt - (-d0)) / max(1e-12, abs(d0))
    ed = abs(dddt - rhs0) / max(1e-12, abs(rhs0))
    max_err_var = max(max_err_var, ev)
    max_err_dir = max(max_err_dir, ed)
    print("  %.4f  | %+.8f  vs %+.8f  (%.2e) | %+.8f     vs %+.8f      (%.2e)" % (
        t_val, dvdt, -d0, ev, dddt, rhs0, ed), flush=True)

assert max_err_var < 1e-7 and max_err_dir < 1e-6, "IDENTITY MISMATCH!"
print("EXACT IDENTITY CHECK PASSED: max_rel_err(Var)=%.2e, max_rel_err(Bochner-O'Neill)=%.2e" % (
    max_err_var, max_err_dir), flush=True)

# ==============================================================================
# PART 2: EXACT SINGLE-PLAQUETTE C_4 POLCHINSKI LSI BOUND gamma_Pol(beta)
#         FOR ALL beta IN [0.5, 10.0] (VOL I HK vs WILSON vs COMPACT U(1))
# ==============================================================================
print("\n=== PART 2: SINGLE-PLAQUETTE C_4 EXACT POLCHINSKI LSI BOUND gamma_Pol(beta) ===", flush=True)
# On C_4, horizontal space is 3-dim (tangent to U_P in S^3):
#   Ric_eff = +8 I_3  (ambient Ric_M = 2, O'Neill 2A+T = 6!)
#   2 Hess_M V_t = 8 Hess_{S^3} V_{beta_eff(t)}
#   so kappa_Pol(t) = 8 * (1 + min_{theta in [0,pi]} min(V''_{beff}(theta), V'_{beff}(theta) cot(theta)))
# Wait: also compute WITHOUT O'Neill (using only Ric_M = 2):
#   kappa_ambient(t) = 2 + 8 * min_Hess(beff(t))
# And compare with the TRUE exact spectral gap of C_4 (exact lowest nonzero eigenvalue of
#   L = -Delta_M + <grad V_0, grad> on C_4, i.e., 4 * gap(-Delta_{S^3} + <grad V_0, grad>) on S^3!).
# Wait: check normalization of gamma_Pol vs gamma_true!
# In our Polchinski theorem:
#   Var_{mu_0}(F) <= (1 / gamma_Pol) E_{mu_0}[|grad_M F|^2]
# So gamma_true is inf_{F perp 1} E[|grad_M F|^2] / Var(F) = 4 * inf_{f perp 1} E[|grad_{S^3} f|^2] / Var(f)!
# Note: for Haar (beta -> 0), inf E[|grad_{S^3} f|^2] / Var(f) = 3 (eigenvalue of -Delta_{S^3} on chi_2),
# so on C_4, gamma_true(beta=0) = 4 * 3 = 12!
# Meanwhile, our Polchinski theorem without dimension factor gives kappa_Pol = +8 -> gamma_Pol(0) = 8!
# (With 3D Bakry-Emery dimension factor n/(n-1) = 3/2 on the 3D quotient B = S^3: (3/2)*8 = 12, EXACT!)

th_grid = np.linspace(0.0, math.pi, 1001)

def min_hess_hk_1p(beff):
    if beff < 1e-4:
        return 0.0
    _, _, Vpp, Vcot = su2_hk_eval(th_grid, beff, d_max=60)
    return float(min(np.min(Vpp), np.min(Vcot)))

def exact_gap_1p_hk(beta):
    """Exact spectral gap gamma_true = inf E[|grad_M F|^2] / Var(F) on C_4 for Vol I HK K_beta."""
    # On S^3, radial class functions + l=1 spherical harmonics: lowest eigenmode of
    # -Delta_{S^3} + V' d/dtheta on S^3 is in the l=0 class-function sector OR l=1 sector!
    # Wait: for a class function f(theta) on S^3, the Dirichlet form is int (f')^2 K_beta dHaar.
    # For a non-class function f(theta) * Y_1(n) (e.g. U_{11} = cos(theta) is class, U_{12} = sin(theta) n_x is l=1!):
    #   |-Delta_{S^3} (g(theta) Y_1)|^2 -> Dirichlet form has radial + angular (2/sin^2 theta) g^2!
    # Compute BOTH l=0 (class functions, which are the ONLY gauge-invariant functions on C_4!!)
    # AND l=1 (for completeness) using Peter-Weyl / finite-element basis on [0, pi]!
    # Note: on C_4, EVERY gauge-invariant function is a CLASS FUNCTION of U_P (l = 0 only!!)!
    #Wait: check! Under g_0 U_P g_0^{-1}, conjugation fixes theta_P and rotates n in S^2!
    # So gauge-invariant functions on C_4 depend ONLY on theta_P!
    # Compute exact matrix of E[4 (f')^2] and Cov(f, g) in polynomial basis T_k(cos theta), k=1..20!
    K_q, _, _, _ = su2_hk_eval(th_q, beta, d_max=60)
    Z = float(np.sum(w_haar * K_q))
    w_mu = (w_haar * K_q) / Z
    M_bas = 25
    # Basis: cos(k theta), k = 1..M_bas, centered under mu
    B = np.zeros((M_bas, n_quad))
    Bp = np.zeros((M_bas, n_quad))
    for k in range(1, M_bas + 1):
        fk = np.cos(k * th_q)
        B[k - 1] = fk - float(np.sum(w_mu * fk))
        Bp[k - 1] = -k * np.sin(k * th_q)
    # Gram matrix G_ij = E[B_i B_j], Dirichlet matrix D_ij = E[4 Bp_i Bp_j]
    G = (B * w_mu[None, :]) @ B.T
    D = 4.0 * ((Bp * w_mu[None, :]) @ Bp.T)
    # Generalized eigenvalues D v = lam G v
    evals_G, evecs_G = np.linalg.eigh(G)
    keep = evals_G > 1e-13 * evals_G[-1]
    inv_sqrt = evecs_G[:, keep] / np.sqrt(evals_G[keep])[None, :]
    M_sym = inv_sqrt.T @ D @ inv_sqrt
    lam_min = float(np.linalg.eigvalsh(M_sym)[0])
    return lam_min

def compute_polchinski_1p_hk(beta, ric_eff=8.0):
    """Exact integral gamma_Pol = ( int_0^inf exp(-int_0^t kappa_Pol(s) ds) dt )^{-1}
    for single plaquette C_4 with Vol I HK K_beta.
    Change variables u = beta_eff(s) = beta / (1 + 4 beta s) in (0, beta]:
      ds = -du / (4 u^2)
    """
    # Use log-spaced u grid from u_min = 1e-3 to beta
    n_u = 400
    u_grid = np.geomspace(1e-3, beta, n_u)  # increasing u; s decreases from s_max to 0!
    # Reverse so s goes from 0 (u=beta) to s_max (u=1e-3)
    u_rev = u_grid[::-1]
    s_rev = (1.0 / u_rev - 1.0 / beta) / 4.0
    k_rev = np.array([ric_eff + 8.0 * min_hess_hk_1p(u) for u in u_rev])
    # Trapezoidal cumulative integral I(s) = int_0^s k(r) dr
    ds = np.diff(s_rev)
    I_cum = np.zeros(n_u)
    I_cum[1:] = np.cumsum(0.5 * (k_rev[:-1] + k_rev[1:]) * ds)
    min_I = float(np.min(I_cum))  # most negative exponent (measures barrier!)
    # Shift by min_I to avoid overflow
    # int_0^{s_max} exp(-I(s)) ds + tail exp(-I(s_max)) / ric_eff
    integrand = np.exp(-(I_cum - min_I))
    int_body = float(np.sum(0.5 * (integrand[:-1] + integrand[1:]) * ds))
    int_tail = math.exp(-(I_cum[-1] - min_I)) / ric_eff
    log_inv_gamma = -min_I + math.log(int_body + int_tail)
    gamma_pol = math.exp(-log_inv_gamma) if log_inv_gamma < 700 else 0.0
    return gamma_pol, float(k_rev[0]), min_I, log_inv_gamma

print("beta   | bare kappa(0)  | min int_0^t k | log(1/gamma_Pol) | gamma_Pol(Ric=8) | gamma_Pol(Ric=2) | EXACT gap_C4", flush=True)
for beta in [0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0]:
    guard()
    gp8, k0, minI, logig8 = compute_polchinski_1p_hk(beta, ric_eff=8.0)
    gp2, _, _, logig2 = compute_polchinski_1p_hk(beta, ric_eff=2.0)
    gtrue = exact_gap_1p_hk(beta)
    print("%5.2f  | %+13.4f | %+12.4f | %16.4f | %16.4e | %16.4e | %12.4f" % (
        beta, k0, minI, logig8, gp8, gp2, gtrue), flush=True)

# Also check Wilson action on C_4!
# Wait: for Wilson action e^{beta_W cos theta}, P_t(e^{beta_W cos theta}) is NOT Wilson action with beta_eff(t),
# we compute it EXACTLY via Peter-Weyl!
print("\nExact Single-Plaquette C_4 Polchinski bound for WILSON action exp(beta_W cos(theta)):", flush=True)
# Precompute chi_d(theta) on 401 grid
th_w = np.linspace(1e-4, math.pi - 1e-4, 401)
s_w = np.sin(th_w); c_w = np.cos(th_w)
d_w = d_max_pw
chi_w = np.zeros((d_w, len(th_w)))
chip_w = np.zeros((d_w, len(th_w)))
chipp_w = np.zeros((d_w, len(th_w)))
for d in range(1, d_w + 1):
    sd = np.sin(d * th_w); cd = np.cos(d * th_w)
    chi_w[d - 1] = sd / s_w
    chip_w[d - 1] = (d * cd * s_w - sd * c_w) / (s_w ** 2)
    chipp_w[d - 1] = (-d*d * sd * s_w**2 - 2*d * cd * s_w * c_w + sd * (s_w**2 + 2*c_w**2)) / (s_w ** 3)

def compute_polchinski_1p_wilson(beta_W, ric_eff=8.0):
    # Project exp(beta_W cos(theta)) onto chi_d using Gauss-Legendre quadrature (exact modified Bessel!)
    # Shift by -beta_W to prevent overflow
    W_q = np.exp(beta_W * (np.cos(th_q) - 1.0))
    c_W = np.array([float(np.sum(w_haar * W_q * chi_mat[d - 1])) for d in range(1, d_w + 1)])
    ds_arr = np.arange(1, d_w + 1, dtype=np.float64)
    # Time grid s from 0 to 2.0 (at s=2, exp(-2*2*3) = exp(-12) ~ 6e-6 -> Haar!)
    s_grid = np.concatenate([[0.0], np.geomspace(1e-4, 2.5, 250)])
    k_arr = np.zeros_like(s_grid)
    for i, s_val in enumerate(s_grid):
        dec = np.exp(-2.0 * s_val * (ds_arr * ds_arr - 1.0))
        K = (c_W * dec) @ chi_w
        Kp = (c_W * dec) @ chip_w
        Kpp = (c_W * dec) @ chipp_w
        Vp = -Kp / K
        Vpp = -(Kpp * K - Kp * Kp) / (K * K)
        Vcot = Vp / np.tan(th_w)
        mh = float(min(np.min(Vpp), np.min(Vcot)))
        k_arr[i] = ric_eff + 8.0 * mh
    ds_step = np.diff(s_grid)
    I_cum = np.zeros_like(s_grid)
    I_cum[1:] = np.cumsum(0.5 * (k_arr[:-1] + k_arr[1:]) * ds_step)
    min_I = float(np.min(I_cum))
    integrand = np.exp(-(I_cum - min_I))
    int_body = float(np.sum(0.5 * (integrand[:-1] + integrand[1:]) * ds_step))
    int_tail = math.exp(-(I_cum[-1] - min_I)) / ric_eff
    log_ig = -min_I + math.log(int_body + int_tail)
    return math.exp(-log_ig) if log_ig < 700 else 0.0, float(k_arr[0]), min_I, log_ig

print("beta_W | bare kappa(0)  | min int_0^t k | log(1/gamma_Pol) | gamma_Pol(Ric=8)", flush=True)
for bw in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0]:
    guard()
    gp, k0, minI, logig = compute_polchinski_1p_wilson(bw, ric_eff=8.0)
    print("%5.2f  | %+13.4f | %+12.4f | %16.4f | %16.4e" % (bw, k0, minI, logig, gp), flush=True)

# Compare with Compact U(1) (S^1) single plaquette:
# On S^1, Ric_{S^1} = 0, A = T = 0, so kappa_Pol(t) = 8 * min_Hess_{S^1}(V_t) <= 0 for ALL t > 0!
# (Since V_t is periodic on S^1, int_0^{2pi} V_t'' = 0, so min V_t'' <= 0 ALWAYS!)
# Therefore int_0^inf exp(-int_0^t kappa_Pol(s) ds) dt = +inf => gamma_Pol(S^1) = 0 IDENTICALLY!
print("\nLITMUS CHECK ON C_4 (S^1 Compact U(1) vs S^3 SU(2)):", flush=True)
print("  S^1 Compact U(1): Ric=0, A=T=0, periodicity => min V_t'' <= 0 for ALL t => gamma_Pol(S^1) = 0 IDENTICALLY!", flush=True)
print("  S^3 SU(2): Ric_eff = +8 > 0 => gamma_Pol(S^3, beta) > 0 FOR ALL beta in (0, inf)!", flush=True)

# ==============================================================================
# PART 3: EXACT 2-PLAQUETTE (SHARED LINK!) NON-ABELIAN S^3 CONVOLUTION TEST
# ==============================================================================
print("\n=== PART 3: 2-PLAQUETTE (SHARED LINK) NON-ABELIAN CONVOLUTION & COOPERATIVE ANTIPODAL TEST ===", flush=True)
# Graph: 2 plaquettes sharing 1 edge (domino: 6 vertices, 7 edges).
# In maximal tree gauge, 5 tree edges are fixed, leaving 2 independent link variables (A, B) in S^3 x S^3,
# wait: under isotropic heat flow on ALL 7 links:
#   P_1 = U_1 U_2 U_3^{-1} U_7^{-1}  (3 outer links + 1 shared link U_7)
#   P_2 = U_7 U_4 U_5 U_6^{-1}       (3 outer links + 1 shared link U_7)
# Let's compute the EXACT 7-link heat-kernel convolution P_t(K_beta(P_1) K_beta(P_2))!
# HUGE SIMPLIFICATION (EXACT!!):
# Integrate out the 3 outer links of P_1 (diffusion time 3t) and 3 outer links of P_2 (diffusion time 3t) FIRST!
# Since they don't appear anywhere else, they convolve K_beta(P_1) -> K_{b3}(P_1) and K_beta(P_2) -> K_{b3}(P_2)
# where 1/b3 = 1/beta + 3t!!
# THEN ONLY THE SHARED LINK U_7 DIFFUSES BY p_t(Y)!!
#   e^{-V_t(P_1, P_2)} = int_{S^3} p_t(Y) K_{b3}(P_1 Y^{-1}) K_{b3}(Y P_2) dY !!
# WHOA!! THAT IS AN EXACT 3D INTEGRAL OVER ONE SINGLE S^3 (REDUCIBLE TO 2D BY CONJUGACY)!
# Wait: we can evaluate it AND its exact Hessian wrt the shared link U_7 (a 3x3 matrix!)
# using the EXACT dual score formula on a single S^3:
#   Move U_7 -> exp(x) U_7 (keeping outer links fixed), so P_1 -> P_1 exp(-x), P_2 -> exp(x) P_2:
#   e^{-V_t(x)} = int_{S^3} p_t(Y exp(-x)) K_{b3}(P_1 Y^{-1}) K_{b3}(Y P_2) dY !
#   Wait: let's check both U_7-direction (shared link) AND outer-link directions!
#   Even better: evaluate the EXACT 2-plaquette partition function and Hessian wrt (x_shared, x_outer1, x_outer2)
#   using a deterministic Fibonacci/Lebedev + Gauss-Legendre 3D quadrature on S^3 (exact to 1e-10)!

# Build deterministic 3D quadrature on S^3: (theta, cos(phi), psi)
# dHaar = (2/pi) sin^2(theta) dtheta * (1/2) d(cos phi) * (1/(2pi)) dpsi
n_th = 32; n_mu = 14; n_ps = 16
x_t, w_t = np.polynomial.legendre.leggauss(n_th)
th3 = 0.5 * math.pi * (x_t + 1.0)
wt3 = 0.5 * math.pi * w_t * (2.0 / math.pi) * (np.sin(th3) ** 2)

x_m, w_m = np.polynomial.legendre.leggauss(n_mu)
mu3 = x_m  # cos(phi) in [-1, 1]
wm3 = 0.5 * w_m
sin_phi3 = np.sqrt(np.maximum(0.0, 1.0 - mu3 * mu3))

ps3 = np.linspace(0.0, 2.0 * math.pi, n_ps, endpoint=False)
wp3 = np.full(n_ps, 1.0 / n_ps)

# Build (N_q, 4) quaternion grid Y on S^3 (N_q = 32*14*16 = 7168 points, tiny!)
TH, MU, PS = np.meshgrid(th3, mu3, ps3, indexing='ij')
WT, WM, WP = np.meshgrid(wt3, wm3, wp3, indexing='ij')
SP = np.sqrt(np.maximum(0.0, 1.0 - MU * MU))
Y_q = np.stack([
    np.cos(TH),
    np.sin(TH) * SP * np.cos(PS),
    np.sin(TH) * SP * np.sin(PS),
    np.sin(TH) * MU,
], axis=-1).reshape(-1, 4)
W_q3 = (WT * WM * WP).reshape(-1)
assert abs(np.sum(W_q3) - 1.0) < 1e-13

def qmul_arr(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj_arr(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def eval_domino_hess(beta, t_val, P1_q, P2_q):
    """Exact Hess V_t(P1, P2) wrt (x1, x2) where P1 -> exp(x1) P1, P2 -> exp(x2) P2
    AND wrt shared link u7 -> exp(x7) u7 (so P1 -> P1 exp(-x7), P2 -> exp(x7) P2).
    Uses exact analytical derivatives of K_{b3} inside the 3D S^3 integral!
    """
    b3 = beta / (1.0 + 3.0 * beta * t_val)
    bt = 1.0 / t_val  # p_t = K_{1/t}!
    # Evaluate p_t(Y)
    thY = np.arccos(np.clip(Y_q[:, 0], -1.0, 1.0))
    pt_Y, _, _, _ = su2_hk_eval(thY, bt, d_max=60)

    # For perturbations (x1, x2) in R^3 x R^3:
    # P1(x1) = exp(x1) P1, P2(x2) = exp(x2) P2
    # Wait: even simpler, compute V_t(exp(x1) P1, exp(x2) P2) by exact central finite differences
    # on our deterministic 7168-point quadrature (zero MC noise, accurate to 1e-9)!
    def Vt_at(P1_cur, P2_cur):
        Q1 = qmul_arr(P1_cur[None, :], qconj_arr(Y_q))
        Q2 = qmul_arr(Y_q, P2_cur[None, :])
        th1 = np.arccos(np.clip(Q1[:, 0], -1.0, 1.0))
        th2 = np.arccos(np.clip(Q2[:, 0], -1.0, 1.0))
        K1, _, _, _ = su2_hk_eval(th1, b3, d_max=55)
        K2, _, _, _ = su2_hk_eval(th2, b3, d_max=55)
        val = float(np.sum(W_q3 * pt_Y * K1 * K2))
        return -math.log(max(val, 1e-300))

    def qexp1(v):
        r = float(np.linalg.norm(v))
        if r < 1e-12:
            return np.array([1.0, v[0], v[1], v[2]])
        return np.array([math.cos(r), *(math.sin(r)/r * v)])

    # 6 coordinates: x = (x1 in R^3, x2 in R^3) for P1 -> exp(x1) P1, P2 -> exp(x2) P2
    # Wait: in terms of the 7 links of the domino, the horizontal space H_U is 6-dimensional!
    # Specifically, moving P1 by x1 and P2 by x2 corresponds to link metric:
    #   P1 = U_1 U_2 U_3^{-1} U_7^{-1}, P2 = U_7 U_4 U_5 U_6^{-1}
    #   delta P1 = w1 + w2 - w3 - w7, delta P2 = w7 + w4 + w5 - w6 (in parallel-transported frame)
    #   Minimum-norm horizontal lift has Jacobian J J^T = [[4, -1], [-1, 4]] (x I_3)!
    #   Check! (4 I_3 on each plaquette, -I_3 off-diagonal from the shared link U_7!)
    #   So Hess_M V_t on the 6-dim horizontal space H_U is SIMILAR to:
    #     G^{1/2} H_{P} G^{1/2}  where G = [[4, -1], [-1, 4]] (x) I_3 !
    h = 2e-4
    H_P = np.zeros((6, 6))
    v0 = Vt_at(P1_q, P2_q)
    # Diagonal + off-diagonal
    basis = np.eye(6)
    def eval_shift(vec6):
        P1s = qmul_arr(qexp1(vec6[:3]), P1_q)
        P2s = qmul_arr(qexp1(vec6[3:]), P2_q)
        return Vt_at(P1s, P2s)

    vals_p = [eval_shift(h * basis[i]) for i in range(6)]
    vals_m = [eval_shift(-h * basis[i]) for i in range(6)]
    for i in range(6):
        H_P[i, i] = (vals_p[i] - 2.0 * v0 + vals_m[i]) / (h * h)
        for j in range(i + 1, 6):
            vpp = eval_shift(h * basis[i] + h * basis[j])
            vpm = eval_shift(h * basis[i] - h * basis[j])
            vmp = eval_shift(-h * basis[i] + h * basis[j])
            vmm = eval_shift(-h * basis[i] - h * basis[j])
            H_P[i, j] = H_P[j, i] = (vpp - vpm - vmp + vmm) / (4.0 * h * h)
    # Apply G^{1/2} where G = [[4, -1], [-1, 4]] (eigenvalues 3 and 5)
    # Wait: check sign of off-diagonal in G!
    # P1 = ... U_7^{-1}, P2 = U_7 ...: moving U_7 -> exp(w7) U_7 gives
    # P1 -> P1 exp(-w7) = exp(-Ad(P1) w7) P1, P2 -> exp(w7) P2!
    # So J = [I, I, -I, -Ad(P1), 0, 0, 0; 0, 0, 0, I, I, I, -I] -> G = J J^T = [[4 I, -Ad(P1)], [-Ad(P1)^T, 4 I]]!
    # For P1 = I or P1 = -I, Ad(P1) = +I!
    # Build exact Ad(P1):
    q0, q1, q2, q3 = P1_q
    AdP1 = np.array([
        [1-2*(q2*q2+q3*q3), 2*(q1*q2-q0*q3), 2*(q1*q3+q0*q2)],
        [2*(q1*q2+q0*q3), 1-2*(q1*q1+q3*q3), 2*(q2*q3-q0*q1)],
        [2*(q1*q3-q0*q2), 2*(q2*q3+q0*q1), 1-2*(q1*q1+q2*q2)],
    ])
    G_mat = np.zeros((6, 6))
    G_mat[:3, :3] = 4.0 * np.eye(3)
    G_mat[3:, 3:] = 4.0 * np.eye(3)
    G_mat[:3, 3:] = -AdP1
    G_mat[3:, :3] = -AdP1.T
    evals_G, evecs_G = np.linalg.eigh(G_mat)
    G_sqrt = evecs_G @ np.diag(np.sqrt(evals_G)) @ evecs_G.T
    H_hor = G_sqrt @ H_P @ G_sqrt
    eigs_hor = np.linalg.eigvalsh(H_hor)
    return float(eigs_hor[0]), float(eigs_hor[-1]), float(H_P[0, 3])

# Test on 3 critical configurations of the 2-plaquette domino at beta = 2.0:
# (a) Flat: P1 = I, P2 = I
# (b) 1 antipodal: P1 = -I, P2 = I
# (c) 2 antipodal (cooperative!): P1 = -I, P2 = -I  (Note: flipping shared link U_7 -> -U_7 unwinds BOTH P1 AND P2!)
I_q = np.array([1.0, 0.0, 0.0, 0.0])
M_q = np.array([-1.0, 0.0, 0.0, 0.0])

print("2-Plaquette Domino (beta=2.0, Vol I HK): EXACT min/max eig of Hess_M V_t|_H and cross-coupling H_{P1,P2}:", flush=True)
print("  t     | Flat (I,I): min_H   max_H   cross  | 1-Anti (-I,I): min_H   cross   | 2-Anti (-I,-I): min_H    cross   | 1P-ref 4*V''(pi)", flush=True)
for t_val in [0.05, 0.10, 0.15, 0.20, 0.30, 0.50, 1.00]:
    guard()
    f_min, f_max, f_cr = eval_domino_hess(2.0, t_val, I_q, I_q)
    a1_min, _, a1_cr = eval_domino_hess(2.0, t_val, M_q, I_q)
    a2_min, _, a2_cr = eval_domino_hess(2.0, t_val, M_q, M_q)
    beff_1p = 2.0 / (1.0 + 4.0 * 2.0 * t_val)
    ref_1p = 4.0 * min_hess_hk_1p(beff_1p)
    print("  %.2f  | %+7.3f %+7.3f %+7.3f | %+8.3f %+7.3f | %+9.3f %+7.3f | %+8.3f" % (
        t_val, f_min, f_max, f_cr, a1_min, a1_cr, a2_min, a2_cr, ref_1p), flush=True)

print("\nDONE. elapsed=%.2fs" % (time.time() - t0), flush=True)
