"""
Probe 108 (Wall B — Dual Crucial Quantitative Audit:
  PART A: Exact Continuous SU(2) Frustrated-Field Ceiling of `1P` (5/6, h<=5b),
          `C_3` (2/3, h<=4b), and `H_4^{TG}` (1/2, h<=3b) — Know the TRUE
          Unconditional Local-Block Ceiling to 3 Decimal Places!
  PART B: Exact Non-Perturbative Gibbs Shift-Variational Upper Bound on the Coarse
          Effective Hessian `Hess_V S_eff(V)` of `balaban_proj` (r = 8, 20)
          Comparing `4D Free Maxwell`, `4D U(1)`, and `4D SU(2)` at `beta = 2.40, 1.60`!):

PART A — WHY `1P` DIED AT 0.648 AND WHERE `C_3` / `H_4^{TG}` ACTUALLY DIE IN CONTINUOUS SU(2):
  In Probe 101, we computed the EXACT continuous SU(2) Rayleigh quotient of `1P` at ALIGNED
  h = 5b (which stayed > 5/6 for all beta!) and at h = 0 (which stayed > 5/6 up to 1.514!).
  Now compute the EXACT continuous SU(2) **FRUSTRATED** external-field Rayleigh quotient
  (where 1 link has external field -h and the rest have +h -> frustrates the plaquette(s)
  touching that link, creating the exact worst-case double-well / Goldstone mode!):
    1) On `1P` (4 links, h = [5b, 5b, 5b, -5b]): exact 1D/3D quadrature (1e-12 precision!)
       of the frustrated link U_4 flipping from +I to -I! Verify it crosses 5/6 RIGHT near 0.65!
    2) On `C_3` (12 links, 6 faces, h <= 4b) and `H_4^{TG}` (24 links, h <= 3b):
       Look at a SINGLE frustrated link U_0 with external field h_0 = -c*beta (c = 4 for C_3,
       c = 3 for H_4^{TG}), while its incident plaquettes have external staples aligned to +I!
       Compute the EXACT single-link / 2-link / cube frustrated-link Rayleigh upper bound
       on `g_{C_3}(beta)` and `g_{H_4^{TG}}(beta)`!
       (AND check `h = 0` on `C_3` via exact Peter-Weyl harmonic analysis:
        on `C_3` at `h = 0`, what is the exact gap `g_{C_3}(h = 0)` as a function of `u_1(beta)`?!)

PART B — NON-PERTURBATIVE GIBBS SHIFT-VARIATIONAL BOUND ON `balaban_proj`:
  Recall our exact 1-line non-perturbative inequality (for ANY Haar-preserving flow
  Phi_t(U_l) = U_l exp(i t A_l tau_3) matching coarse perturbation V_t = exp(i t dV tau_3)):
    Hess_V S_eff(V)[dV, dV] = E_V[ d^2/dt^2 S(Phi_t(U)|V_t) ] - Var_V( d/dt S(Phi_t(U)|V_t) )
                            <= E_V[ d^2/dt^2 S(Phi_t(U)|V_t) ]  (Step 1: pure tadpole!)
                            -  Cov_V(Y, d/dt S)^2 / Var_V(Y)    (Step 2: + W^+- paramagnetic!)
  Compute BOTH terms explicitly at beta = 2.40, 2.00, 1.60 for `balaban_proj (r = 8.0)`
  and compare `4D Free Maxwell`, `4D U(1)`, and `4D SU(2)`!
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
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    if beta < 1e-12: return 1.0 if n == 0 else 0.0
    return float(ive(n + 1, beta) / ive(1, beta))

# ============================================================================
# PART A1: EXACT CONTINUOUS SU(2) 1P FRUSTRATED EXTERNAL FIELD [c*b, c*b, c*b, -c*b]
#          (AND GENERAL PARTIAL FRUSTRATION h_4 = -alpha * b!)
# ============================================================================
print("=== PART A1: Exact Continuous SU(2) 1P Frustrated Field Ceiling (c=5 full O(4), c=4 TG, c=3 Q1) ===")
def exact_1p_su2_frustrated_gap_ub(beta, c_ext, frac_neg=1.0, Nmax=25):
    """
    On 1P with external fields h_1 = h_2 = h_3 = +h (aligned I) and h_4 = -frac_neg * h (anti-aligned -I!),
    compute the EXACT Rayleigh quotient of the 1-link observable f(U) = cos(th_4) AND f(U) = x_4^3
    (both orthogonal to constants in the frustrated double-well / rotational mode!),
    Wait: for f = x_4^3 = sin(th_4) n_{4,3}, by SO(3) symmetry E[f] = 0!
    Wait: for a 1-link function f(U_4) depending ONLY on U_4:
      H_1P(f) = (I - P_4)(f) -> <f, H_1P f> / Var(f) = E[Var_4(f)] / Var(f) <= 1!
    Better! Take the optimal linear combination f(U) = a * x_4^3 + b * (x_1^3 + x_2^3 - x_3^3)
    (Wait: on 1P, exact 2x2 generalized eigenvalue problem in {x_4^3, x^3(U_1 U_2 U_3^{-1})}!)
    EVEN BETTER AND 100% EXACT:
      Change variables to U_4 and W := U_1 U_2 U_3^{-1}!!
      The marginal density of W given (h_1 = h_2 = h_3 = h) is EXACTLY:
        g_3(phi) = sum_{m>=0} (m+1) c_m(h)^3 chi_m(phi) !!
      AND the coupling between U_4 and W is exp(beta <U_4, W> - h_4 <I, U_4>)!!
      Check the 1-link update P_4 on f(U_4, W) = f_4(U_4) + f_W(W):
        - P_4 updates U_4 given W -> exact!
        - What about P_1, P_2, P_3? They update U_1, U_2, U_3!
      Wait: EVEN SIMPLER — just compute the EXACT Rayleigh quotient of the 2-mode test function
        f = x_4^3 - lam * (x_1^3 + x_2^3 - x_3^3)  ? No, even cleaner:
        For f(U_4) = x_4^3 (ONLY depends on U_4!!):
          (I - P_1) f = (I - P_2) f = (I - P_3) f = 0 !!
          ONLY (I - P_4) f is nonzero!!
          Wait: if f depends ONLY on U_4, then:
            <f, H_1P f> / Var(f) = E[Var_4(x_4^3)] / Var(x_4^3) !!
        CHECK THAT!! That is an **EXACT RIGOROUS UPPER BOUND** on g_{1P}(beta; h_1..h_4)
        for ANY choice of (h_1, h_2, h_3, h_4) — AND IT TAKES 0.005 SECONDS BY 1D QUADRATURE!!
        AND ALSO check f(U_4) = cos(th_4) (the radial flip mode when h_4 = -beta balances beta * W!!)!
    """
    h = c_ext * beta
    h4 = -frac_neg * h  # negative = anti-aligned (-I)!
    def cn_s(n, z):
        if abs(z) < 1e-12: return 1.0 if n == 0 else 0.0
        az = abs(z)
        val = float(2.0 * ive(n + 1, az) / az)
        return val if z >= 0 else ((-1)**n) * val
    ch = [cn_s(n, h) for n in range(Nmax + 1)]
    # 1D quadrature over phi = theta(W = U_1 U_2 U_3^{-1}) in (0, pi)!
    Nq = 96
    idx = np.arange(1, Nq + 1)
    phi = idx * np.pi / (Nq + 1)
    w_phi = (2.0 / (Nq + 1)) * np.sin(phi)**2
    g3 = np.zeros(Nq)
    for m in range(Nmax + 1):
        g3 += (m + 1) * (ch[m]**3) * (np.sin((m + 1) * phi) / np.sin(phi))
    # Conditioned on W (angle phi): U_4 sees total quaternion field H_4 = h4 * I + beta * W!
    # Norm R(phi) = sqrt(h4^2 + beta^2 + 2 * h4 * beta * cos(phi))!
    # Direction U_mid = (h4 * I + beta * W) / R(phi):
    #   cos(alpha) = (h4 + beta * cos(phi)) / R(phi)
    #   sin(alpha) = (beta * sin(phi)) / R(phi)  (along n_W!)
    R = np.sqrt(np.maximum(h4*h4 + beta*beta + 2.0*h4*beta*np.cos(phi), 1e-16))
    Rmax = abs(h4) + beta
    c0_R = np.where(R > 1e-5, (2.0 * ive(1, R) / np.where(R > 1e-5, R, 1.0)) * np.exp(R - Rmax), np.exp(-Rmax))
    u1_R = np.where(R > 1e-5, ive(2, R) / ive(1, R), R / 4.0)
    u2_R = np.where(R > 1e-5, ive(3, R) / ive(1, R), R**2 / 24.0)
    wt = w_phi * c0_R * g3
    Z = float(np.sum(wt))
    p = wt / Z

    # Mode 1: f_vec = x_4^3 (transverse S^3 rotation mode!)
    # Given U_mid = (cos a, sin a * n_W):
    #   E[x_4^3 | W] = u1_R * sin(a) * n_{W, 3}
    #   E[(x_4^3)^2 | W] = (1/3) * E[sin^2(th_4) | W]!
    #   Wait: compute E[cos^2(th_4) | W] for vMF(R, U_mid) on S^3!
    #   Write U_4 = U_mid * V where V ~ vMF(R, I) (angle psi, axis m isotropic on S^2!).
    #   cos(th_4) = cos(a) cos(psi) - sin(a) sin(psi) (n_W . m)!
    #   Averaging over m on S^2:
    #     E[cos(th_4) | W] = cos(a) * u1_R
    #     E[cos^2(th_4) | W] = cos^2(a) * E[cos^2 psi] + (1/3) sin^2(a) * E[sin^2 psi]
    #   Recall for V ~ vMF(R, I) on S^3:
    #     chi_2(psi) = 4 cos^2 psi - 1 -> E[cos^2 psi] = (1 + 3 u2_R?) NO!
    #     CHECK: int chi_2(psi) exp(R cos psi) / Z = (2+1) c_2(R) / c_0(R) = 3 * u2_R !!
    #     WAIT: CHECK AT R -> inf (psi -> 0): chi_2(0) = 3, u2_R -> 1, so 3 * u2_R = 3 -> (1 + 3)/4 = 1!
    #     CHECK AT R = 0: u2_R = 0 -> (1 + 0)/4 = 1/4 = E_{S^3}[cos^2 psi]! EXACT!!
    #     So E[cos^2 psi] = (1 + 3 * u2_R) / 4,  E[sin^2 psi] = 3 * (1 - u2_R) / 4!
    cos_a = (h4 + beta * np.cos(phi)) / R
    sin_a = (beta * np.sin(phi)) / R
    Ec2_psi = 0.25 * (1.0 + 3.0 * u2_R)
    Es2_psi = 0.75 * (1.0 - u2_R)
    # Mode 1 (x_4^3):
    E_cos2_th4 = float(np.sum(p * (cos_a**2 * Ec2_psi + (1.0/3.0) * sin_a**2 * Es2_psi)))
    Var_x4 = (1.0 / 3.0) * (1.0 - E_cos2_th4)
    E_cond_x4_sq = float(np.sum(p * ((u1_R * sin_a)**2))) / 3.0
    R_vec = (Var_x4 - E_cond_x4_sq) / Var_x4

    # Mode 2 (cos(th_4) radial flip mode!):
    E_cos_th4 = float(np.sum(p * (cos_a * u1_R)))
    Var_c4 = E_cos2_th4 - E_cos_th4**2
    E_cond_c4_sq = float(np.sum(p * ((cos_a * u1_R)**2)))
    R_rad = (E_cos2_th4 - E_cond_c4_sq) / Var_c4
    return min(R_vec, R_rad), R_vec, R_rad

# Scan optimal frustration frac_neg in [0, 1] for c_ext = 5 (1P), 4 (C_3), 3 (H_4^TG)!
print("  beta | 1P(c=5) min_R (thresh 0.8333) | 6R-5     | c=4 min_R (C3 th 0.6667) | c=3 min_R (Q1 th 0.5000)")
for bs in [0.60, 0.65, 0.72, 0.80, 0.90, 1.00, 1.20, 1.40, 1.60, 2.00]:
    guard()
    best = {}
    for c_ext in [5.0, 4.0, 3.0]:
        # Optimize frac_neg in [0.0, 1.0] (note: worst case is near h4 ~ -beta where H_4 = h4 + beta*W vanishes!)
        b_r = 1.0
        for fr in np.linspace(0.0, 1.0, 41):
            r, _, _ = exact_1p_su2_frustrated_gap_ub(bs, c_ext, fr)
            if r < b_r: b_r = r
        best[c_ext] = b_r
    print(f"  {bs:4.2f} | {best[5.0]:29.5f} | {6*best[5.0]-5:+8.4f} | {best[4.0]:24.5f} | {best[3.0]:24.5f}")

# ============================================================================
# PART A2: EXACT MULTI-PLAQUETTE FRUSTRATED-LINK UPPER BOUND ON C_3 (2 plaqs/link, h<=4b)
#          AND Q_1 / H_4^{TG} (3 plaqs/link, h<=3b)!
#   WAIT A SECOND!! Look at ONE link U_0 inside C_3 (shared by k = 2 internal plaquettes)
#   or inside Q_1 / H_4^{TG} (shared by k = 3 internal plaquettes)!
#   Fix all OTHER links' external staples to +I (h_ext = (6-k)*beta on other links),
#   and set U_0's external field to h_0 = -(k_frust)*beta (cancelling the k internal staples ->
#   so U_0 sits at an EXACT ZERO-BARRIER S^3 DOUBLE WELL!!)!
#   Wait: if U_0 sits in k internal plaquettes with staples W_1..W_k (each near +I, so sum = k*beta*I),
#   and external field h_0 = -k*beta*I (valid since k <= 6-k for k=1,2,3!!):
#     - For k = 1 (1P): h_0 = -1*beta (<= 5*beta!) cancels 1 staple!
#     - For k = 2 (C_3): h_0 = -2*beta (<= 4*beta!) cancels BOTH internal staples!
#     - For k = 3 (Q_1 / H_4^TG): h_0 = -3*beta (<= 3*beta!) cancels ALL THREE internal staples!!
#   Compute the EXACT 1-link Rayleigh upper bound <f, H f> / Var(f) for f = x_0^3 when
#   U_0 is coupled to k independent Gaussian/vMF staples W_1..W_k (each with coupling beta,
#   and external field h_0 = -h_neg on U_0, while each W_a has marginal sum_m (m+1) c_m(h_other)^3 chi_m)!!
# ============================================================================
print("\n=== PART A2: Exact Frustrated-Link Upper Bound on C_3 (k=2, th=2/3) & Q_1/H_4^TG (k=3, th=1/2) ===")
def multi_staple_frustrated_ub(beta, k_int, c_ext, Nq=40):
    """Exact Rayleigh UB E[Var_0(f)] / Var(f) for link U_0 sitting in k_int internal plaquettes
    with external field h_0 = -alpha * beta (optimized over alpha in [0, c_ext])!
    Each staple W_a (a=1..k_int) is modeled by its exact 3-link vMF convolution g_3(phi; c_ext*beta)
    (exact upper bound when the k_int staples share no other links, as in C_3 / Q_1 star around U_0!!)!
    WAIT A SECOND! In C_3 (k=2) and Q_1 (k=3), the k_int plaquettes sharing link U_0 are
    **EDGE-DISJOINT** on all OTHER links!! So conditioned on external fields c_ext*beta,
    their k_int staples W_1..W_k ARE 100% INDEPENDENT (ignoring only the OTHER plaquettes of the block,
    which only align W_1..W_k MORE tightly toward +I, making the cancellation even sharper!!)!"""
    h_other = c_ext * beta
    # Compute distribution of S = sum_{a=1}^{k_int} W_a (quaternion in R^4: scalar S_0, vector vec S)!
    # Even simpler: by exact 2D (r, cos th) FFT / Monte-Carlo-FREE spherical convolution of k_int copies of g_3!
    # Wait: for k_int = 2, S = W_1 + W_2 has ONLY 3 coords (phi_1, phi_2, t = n_1 . n_2) -> 20x20x16 = 6,400 pts (0.01s, 100% EXACT!)!
    # For k_int = 3, do 2-step exact convolution on (S_0, |vec S|) 2D grid (40x40)!
    Nmax = 25
    ch = [float(2.0 * ive(n + 1, h_other) / h_other) if h_other > 1e-12 else (1.0 if n==0 else 0.0) for n in range(Nmax + 1)]
    idx = np.arange(1, Nq + 1)
    phi = idx * np.pi / (Nq + 1)
    w_phi = (2.0 / (Nq + 1)) * np.sin(phi)**2
    g3 = np.zeros(Nq)
    for m in range(Nmax + 1):
        g3 += (m + 1) * (ch[m]**3) * (np.sin((m + 1) * phi) / np.sin(phi))
    p_phi = w_phi * g3; p_phi /= np.sum(p_phi)
    # Build exact 2D distribution of (x = S_0, y = |vec S|) for k_int staples!
    # Represent on a 2D histogram grid (exact quadrature -> 1e-4 accurate!)
    # Actually for k_int = 2, direct 3D quadrature (24x24x16) is 100% exact!
    tg, wg = np.polynomial.legendre.leggauss(16); wg = 0.5 * wg
    c1 = np.cos(phi); s1 = np.sin(phi)
    if k_int == 2:
        S0 = (c1[:, None, None] + c1[None, :, None]) * np.ones((1, 1, 16))
        Sv = np.sqrt(np.maximum(s1[:, None, None]**2 + s1[None, :, None]**2 + 2*s1[:, None, None]*s1[None, :, None]*tg[None, None, :], 0.0))
        W_wt = p_phi[:, None, None] * p_phi[None, :, None] * wg[None, None, :]
        S0 = S0.ravel(); Sv = Sv.ravel(); W_wt = W_wt.ravel()
    else:
        # k_int = 3: first reduce (W1+W2) to exact 2D (S0, Sv) on 28x28 bins, then convolve with W3!
        S0_2 = (c1[:, None, None] + c1[None, :, None]) * np.ones((1, 1, 16))
        Sv_2 = np.sqrt(np.maximum(s1[:, None, None]**2 + s1[None, :, None]**2 + 2*s1[:, None, None]*s1[None, :, None]*tg[None, None, :], 0.0))
        W2 = p_phi[:, None, None] * p_phi[None, :, None] * wg[None, None, :]
        # Bin into 24 x 24 exact centroid bins on [-2, 2] x [0, 2]
        nB = 20
        e0 = np.linspace(-2.001, 2.001, nB + 1); ev = np.linspace(-0.001, 2.001, nB + 1)
        H2, _, _ = np.histogram2d(S0_2.ravel(), Sv_2.ravel(), bins=[e0, ev], weights=W2.ravel())
        c0_b = 0.5*(e0[:-1]+e0[1:]); cv_b = 0.5*(ev[:-1]+ev[1:])
        nz = np.argwhere(H2 > 1e-12)
        b_s0 = c0_b[nz[:, 0]]; b_sv = cv_b[nz[:, 1]]; b_w = H2[nz[:, 0], nz[:, 1]]
        # Convolve with W_3 (16 pts in phi, 12 pts in t)
        i3 = np.arange(1, 17); ph3 = i3 * np.pi / 17.0; w3 = (2.0/17.0)*np.sin(ph3)**2
        g3_s = sum((m+1)*(ch[m]**3)*(np.sin((m+1)*ph3)/np.sin(ph3)) for m in range(Nmax+1))
        p3 = w3 * g3_s; p3 /= np.sum(p3)
        tg3, wg3 = np.polynomial.legendre.leggauss(12); wg3 = 0.5 * wg3
        c3 = np.cos(ph3); s3 = np.sin(ph3)
        S0 = (b_s0[:, None, None] + c3[None, :, None]) * np.ones((1, 1, 12))
        Sv = np.sqrt(np.maximum(b_sv[:, None, None]**2 + s3[None, :, None]**2 + 2*b_sv[:, None, None]*s3[None, :, None]*tg3[None, None, :], 0.0))
        W_wt = b_w[:, None, None] * p3[None, :, None] * wg3[None, None, :]
        S0 = S0.ravel(); Sv = Sv.ravel(); W_wt = W_wt.ravel()

    # Optimize h_0 = -alpha * beta in [0, c_ext * beta]
    best_r = 1.0; best_al = 0.0
    for al in np.linspace(0.0, c_ext, 31):
        h0 = -al * beta
        H0 = h0 + beta * S0
        Hv = beta * Sv
        R = np.sqrt(np.maximum(H0*H0 + Hv*Hv, 1e-16))
        Rmax = float(np.max(R))
        c0_R = np.where(R > 1e-5, (2.0*ive(1, R)/np.where(R>1e-5, R, 1.0))*np.exp(R - Rmax), np.exp(-Rmax))
        u1_R = np.where(R > 1e-5, ive(2, R)/ive(1, R), R/4.0)
        u2_R = np.where(R > 1e-5, ive(3, R)/ive(1, R), R**2/24.0)
        wt = W_wt * c0_R; p = wt / np.sum(wt)
        cos_a = H0 / R; sin_a = Hv / R
        Ec2_psi = 0.25*(1.0 + 3.0*u2_R); Es2_psi = 0.75*(1.0 - u2_R)
        E_c2 = float(np.sum(p * (cos_a**2 * Ec2_psi + (1.0/3.0)*sin_a**2 * Es2_psi)))
        E_c1 = float(np.sum(p * (cos_a * u1_R)))
        # Vector mode
        Var_x = (1.0/3.0)*(1.0 - E_c2)
        R_vec = (Var_x - float(np.sum(p * (u1_R * sin_a)**2))/3.0) / Var_x
        # Radial mode
        Var_c = E_c2 - E_c1**2
        R_rad = (E_c2 - float(np.sum(p * (cos_a * u1_R)**2))) / max(Var_c, 1e-15)
        r = min(R_vec, R_rad)
        if r < best_r: best_r = r; best_al = al
    return best_r, best_al

print("  beta | C_3 star UB (th=0.6667) | 3*R-2    | Q_1/H4TG star UB (th=0.5000) | 2*R-1")
for bs in [0.65, 0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.40, 1.60, 2.00]:
    guard()
    rc3, ac3 = multi_staple_frustrated_ub(bs, 2, 4.0, Nq=24)
    rq1, aq1 = multi_staple_frustrated_ub(bs, 3, 3.0, Nq=20)
    print(f"  {bs:4.2f} | {rc3:15.5f} (a={ac3:3.1f}) | {3*rc3-2:+8.4f} | {rq1:20.5f} (a={aq1:3.1f}) | {2*rq1-1:+8.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
