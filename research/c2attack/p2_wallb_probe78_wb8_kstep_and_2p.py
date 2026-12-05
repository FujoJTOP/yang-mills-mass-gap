"""
Probe 78 (Wall B, Track 1):
Exact continuous SU(2) vs U(1) quotient WB-8 / WB-8b on 1P and 2P (with full
non-Abelian relative axis angle psi), plus exact k-step T^k Bellman-Lipschitz
and L2-gradient scaling on 1P, 2P, and 4D Proca (m=0.20, xi=5).

Key questions:
(A) On continuous 1P and 2P, how does the exact quotient L2-gradient Bellman
    contraction Theta_2(T^k) and L_score^(k) / kappa^(k) scale with k = 1,2,4,8
    for SU(2)@2.40 vs matched U(1)@1.139 (and U(1)@1.011)?
(B) Does the 2P relative non-Abelian axis angle psi (absent in U(1)!) make
    SU(2) contract STRICTLY faster than U(1) in WB-8 / WB-8b, and what is the
    exact slack vs true spectral gap lambda_2(T^k) = lambda_2^k?
(C) For 4D Proca at m = 0.20 (xi = 5), verify exact k-step WB-8b (T_1 + T_2)
    and check whether k-step T^k pushes the 3D quotient score norm L_score^(k)
    below kappa_3D^(k) with growing margin!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: largest matrix is ~600x600 float64 (~2.9 MB)
peak_bytes = 600 * 600 * 8 * 10
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    """Exact character ratio u_n(beta) = I_{n+1}(beta)/I_1(beta) for SU(2) spin j=n/2."""
    # Note: Wilson weight exp(beta * cos(theta)) = exp((beta/2) * tr(U)) has
    # c_n(beta) = (2/beta) * (n+1) * I_{n+1}(beta) for character chi_n(theta) = sin((n+1)theta)/sin(theta).
    # Wait: normalize Wilson action S_p = beta * (1/2) tr(U_p) = beta * cos(theta).
    # int_0^pi (2/pi) sin^2(theta) exp(beta cos theta) chi_n(theta) dtheta = (2/beta)(n+1) I_{n+1}(beta).
    # So u_n(beta) = c_n / ((n+1) c_0) = I_{n+1}(beta) / I_1(beta).
    if beta == 0:
        return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

def u1_u(m, beta):
    """Exact Fourier ratio I_m(beta)/I_0(beta) for U(1) weight exp(beta cos theta)."""
    if beta == 0:
        return 1.0 if m == 0 else 0.0
    return float(iv(m, beta) / iv(0, beta))

def matched_u1_beta(beta_su2):
    """Find beta_U1 such that u_1^{U(1)}(beta_U1) = u_1^{SU(2)}(beta_su2)."""
    target = su2_u(1, beta_su2)
    lo, hi = 0.01, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# ============================================================================
# PART A: Exact 1P continuous transfer operator T (SU(2) vs U(1))
# Exact 1P (single spatial plaquette with 4 temporal plaquettes = 1 spatial
# holonomy theta in [0, pi] for SU(2), or [-pi, pi] for U(1)):
#   K_1P(theta, theta') = int dg exp(beta * ...)
# In exact character basis:
#   SU(2): T_1P = V^{1/2} K V^{1/2}, where
#     V(theta) = exp(beta cos(theta))  (from two half-spatial plaquettes = 1 full spatial plaq)
#     Wait: in 4D 1-plaquette cell (1 spatial plaquette, 4 temporal plaquettes around it):
#     Temporal kernel is K_4(theta, theta') = sum_{n>=0} (n+1) u_n(beta)^4 chi_n(theta) chi_n(theta')
#     normalized by c_0(beta)^4.
#     In character basis (orthonormal under Haar):
#     K_diag[n] = u_n(beta)^4  (for SU(2) and U(1), with m in Z for U(1)).
#     V_{n,n'} = int dU chi_n(U) exp(beta cos theta) chi_{n'}(U).
# Let's work on Gauss-Legendre / Chebyshev-2 quadrature grid on [0, pi] so we can
# directly compute EXACT continuous derivatives, gradients, scores, and Poincare
# constants of the k-step conditional measure P^{(k)}(theta, dtheta')!
# ============================================================================
print("\n=== PART A: Continuous 1P Exact k-Step WB-8 & WB-8b (SU(2) vs U(1)) ===")

def build_1p_su2(beta, Nq=64, Nchar=36):
    # Chebyshev-Gauss of 2nd kind: theta_i = i*pi/(Nq+1), w_i = (2/(Nq+1)) sin^2(theta_i)
    # Exact for polynomials in cos(theta) up to degree 2*Nq - 1!
    idx = np.arange(1, Nq + 1)
    th = idx * np.pi / (Nq + 1)
    w = (2.0 / (Nq + 1)) * np.sin(th)**2  # Haar measure weights, sum(w) = 1
    # Characters chi_n(theta) = sin((n+1)theta)/sin(theta), orthonormal wrt w
    n_arr = np.arange(Nchar)
    chi = np.sin(np.outer(th, n_arr + 1)) / np.sin(th)[:, None]  # (Nq, Nchar)
    u4 = np.array([su2_u(n, beta)**4 for n in n_arr])
    # Temporal kernel K(th, th') = sum_n u_n^4 chi_n(th) chi_n(th') (positive definite!)
    K = (chi * u4[None, :]) @ chi.T
    # Spatial weight V(th) = exp(beta * cos(th)) (one full spatial plaquette = 2 halves)
    V = np.exp(beta * np.cos(th))
    # Symmetrized operator on L2(Haar): A_ij = sqrt(w_i V_i) K_ij sqrt(V_j w_j)
    swV = np.sqrt(w * V)
    A = (swV[:, None] * K) * swV[None, :]
    evals, evecs = eigh(A)
    evals = evals[::-1]
    evecs = evecs[:, ::-1]
    lam0 = evals[0]
    lam2 = evals[1] / lam0
    psi0 = evecs[:, 0] / np.sqrt(w)  # wavefunction in L2(Haar)
    if psi0[0] < 0:
        psi0 = -psi0
    # Exact 1-step Markov transition kernel P(i -> j) = (psi0_j / (lam0 psi0_i)) * sqrt(V_i) K_ij sqrt(V_j) w_j
    # Check: sum_j P_ij = 1, stationary pi_i = w_i * psi0_i^2.
    T_unnorm = (np.sqrt(V)[:, None] * K) * (np.sqrt(V) * w)[None, :]  # (T f)(i) = sum_j T_unnorm[i,j] f_j
    P = (T_unnorm / (lam0 * psi0[:, None])) * psi0[None, :]
    # Exact stationary pi
    pi = w * psi0**2
    pi /= pi.sum()
    return th, w, pi, P, lam2, T_unnorm, psi0, lam0

def build_1p_u1(beta, Nq=64, Nchar=36):
    # Cosine-even subspace on [0, pi] (by charge conjugation theta -> -theta,
    # Wait: the first excited state of 1P U(1) could be odd sin(theta) or even cos(theta)!
    # So use FULL circle [-pi, pi) with uniform grid of M = 2*Nq points!)
    M = 2 * Nq
    th = np.linspace(-np.pi, np.pi, M, endpoint=False)
    w = np.full(M, 1.0 / M)
    # Fourier modes m = -Nchar..Nchar
    ms = np.arange(-Nchar, Nchar + 1)
    u4 = np.array([u1_u(abs(int(m)), beta)**4 for m in ms])
    # K(th, th') = sum_m u_|m|^4 cos(m (th - th'))
    diff = th[:, None] - th[None, :]
    K = np.zeros((M, M))
    for m, val in zip(ms, u4):
        K += val * np.cos(m * diff)
    V = np.exp(beta * np.cos(th))
    swV = np.sqrt(w * V)
    A = (swV[:, None] * K) * swV[None, :]
    evals, evecs = eigh(A)
    evals = evals[::-1]
    evecs = evecs[:, ::-1]
    lam0 = evals[0]
    lam2 = evals[1] / lam0
    psi0 = evecs[:, 0] / np.sqrt(w)
    if psi0[Nq] < 0:
        psi0 = -psi0
    T_unnorm = (np.sqrt(V)[:, None] * K) * (np.sqrt(V) * w)[None, :]
    P = (T_unnorm / (lam0 * psi0[:, None])) * psi0[None, :]
    pi = w * psi0**2
    pi /= pi.sum()
    return th, w, pi, P, lam2, T_unnorm, psi0, lam0

def compute_1p_wb8_metrics(th, P_k, is_su2=True):
    """
    For a k-step Markov kernel P_k(theta_i, dtheta_j) on 1P (with Riemannian metric dtheta^2),
    compute:
      1) Exact L2-gradient Bellman norm:
         Theta_2(k) = sup_theta sup_{f: int |f'|^2 dP_k(theta,.) = 1} |d/dtheta (P_k f)(theta)|
         Notice: d/dtheta (P_k f)(theta) = Cov_{P_k(theta,.)}(f, score_k(theta, .)),
         where score_k(theta, theta') = d/dtheta log P_k(theta, theta')!
         By Poincare for P_k(theta, .):
           |d/dtheta (P_k f)(theta)|^2 <= Var_{P_k}(f) * Var_{P_k}(score_k)
                                       <= (1/kappa_k(theta)) * Var_{P_k}(score_k) * E_{P_k}[|f'|^2]
         Wait! Even sharper (exact variational norm!):
           sup_{E[|f'|^2]=1} |Cov(f, score_k)|^2 = <score_k, (-L_{P_k})^{-1} score_k>_{P_k}
         where L_{P_k} is the 1D Langevin generator on the conditional measure P_k(theta, .)!
         Let's compute BOTH:
           - exact_Th2(k) = sup_theta sqrt( <score, (-L)^{-1} score> )  [EXACT WB-8!]
           - wb8b_ratio(k) = sup_theta sqrt( Var(score) / kappa )       [WB-8b Poincare bound!]
    """
    M = len(th)
    # Build discrete finite-difference gradient on th grid
    if is_su2:
        # Interior points 1..M-2; use centered differences
        # 1D Dirichlet energy E(f) = sum_{j=0}^{M-2} rho_mid[j] * ((f[j+1]-f[j])/dth[j])^2
        dth = np.diff(th)
        def lang_op(rho):
            # Reversible birth-death / FEM discretization of -L on [0, pi] with measure rho
            # E(f) = sum_{j=0}^{M-2} c_j (f[j+1]-f[j])^2 where c_j = (rho_j + rho_{j+1}) / (2 * dth_j^2) * ...
            # Wait: rho is already discrete probability summing to 1 (rho_j = p(th_j) * dth_j)!
            # So int p(th) (f'(th))^2 dth ~ sum_j (rho_j / dth_j) ((f[j+1]-f[j])/dth_j)^2 * dth_j
            #   = sum_j rho_mid_j * ((f[j+1]-f[j]) / dth_j)^2 !
            # Check: on uniform grid dth = const, int p (f')^2 dth = sum_j (p_j dth) ((f_{j+1}-f_j)/dth)^2 = sum_j rho_j ((f_{j+1}-f_j)/dth)^2.
            rho_mid = 0.5 * (rho[:-1] + rho[1:])
            c = rho_mid / (dth**2)
            # Symmetric matrix L_mat such that f^T L_mat f = E(f)
            L_mat = np.zeros((M, M))
            for j in range(M - 1):
                L_mat[j, j] += c[j]
                L_mat[j + 1, j + 1] += c[j]
                L_mat[j, j + 1] -= c[j]
                L_mat[j + 1, j] -= c[j]
            # Generalized eigenproblem L_mat v = mu * diag(rho) v
            srho = np.sqrt(np.maximum(rho, 1e-300))
            inv_s = 1.0 / srho
            S = (inv_s[:, None] * L_mat) * inv_s[None, :]
            ev, U = eigh(S)
            return ev, U, srho
        # Derivative of log P_k(th_i, th_j) wrt th_i (centered on interior i=1..M-2)
        dlogP = np.zeros((M, M))
        logP = np.log(np.maximum(P_k, 1e-300))
        for i in range(1, M - 1):
            dlogP[i] = (logP[i + 1] - logP[i - 1]) / (th[i + 1] - th[i - 1])
        i_range = range(1, M - 1)
    else:
        # Periodic circle [-pi, pi)
        dth = th[1] - th[0]
        def lang_op(rho):
            rho_mid = 0.5 * (rho + np.roll(rho, -1))
            c = rho_mid / (dth**2)
            L_mat = np.zeros((M, M))
            for j in range(M):
                jn = (j + 1) % M
                L_mat[j, j] += c[j]
                L_mat[jn, jn] += c[j]
                L_mat[j, jn] -= c[j]
                L_mat[jn, j] -= c[j]
            srho = np.sqrt(np.maximum(rho, 1e-300))
            inv_s = 1.0 / srho
            S = (inv_s[:, None] * L_mat) * inv_s[None, :]
            ev, U = eigh(S)
            return ev, U, srho
        logP = np.log(np.maximum(P_k, 1e-300))
        dlogP = (np.roll(logP, -1, axis=0) - np.roll(logP, 1, axis=0)) / (2.0 * dth)
        i_range = range(M)

    max_th2 = 0.0
    max_wb8b = 0.0
    min_kap = 1e9
    max_vscore = 0.0
    # Sample every 2nd point for speed (still checks full domain including 0 and pi)
    pts = list(i_range)[::2]
    if is_su2 and (M - 2) not in pts:
        pts.append(M - 2)
    for i in pts:
        rho = P_k[i]
        ev, U, srho = lang_op(rho)
        kap = float(ev[1])
        sc = dlogP[i]
        sc = sc - np.dot(rho, sc)
        vsc = float(np.dot(rho, sc**2))
        # Exact <sc, (-L)^{-1} sc>_rho = sum_{m>=1} (<u_m, srho*sc>^2 / ev[m])
        proj = U[:, 1:].T @ (srho * sc)
        exact_sq = float(np.sum((proj**2) / ev[1:]))
        th2 = math.sqrt(max(exact_sq, 0.0))
        wb8b = math.sqrt(max(vsc / kap, 0.0))
        if th2 > max_th2:
            max_th2 = th2
        if wb8b > max_wb8b:
            max_wb8b = wb8b
        if kap < min_kap:
            min_kap = kap
        if vsc > max_vscore:
            max_vscore = vsc
    return max_th2, max_wb8b, min_kap, max_vscore

beta_su2 = 2.40
beta_u1_match = matched_u1_beta(beta_su2)
print(f"beta_SU2 = {beta_su2:.4f} (u1 = {su2_u(1, beta_su2):.5f})  <=>  matched beta_U1 = {beta_u1_match:.5f} (u1 = {u1_u(1, beta_u1_match):.5f})")

for label, is_su2, bval in [("SU(2)@2.40", True, 2.40), ("U(1)@1.139(match)", False, beta_u1_match), ("U(1)@1.011(crit)", False, 1.011)]:
    guard()
    if is_su2:
        th, w, pi, P, lam2, T_un, psi0, lam0 = build_1p_su2(bval, Nq=64, Nchar=36)
    else:
        th, w, pi, P, lam2, T_un, psi0, lam0 = build_1p_u1(bval, Nq=48, Nchar=32)
    print(f"\n--- 1P {label} (exact lam2 = {lam2:.6f}) ---")
    print("  k |  lam2^k   | Exact_Th2 | ratio(Th2/lam2^k) | WB8b(L/kap) | min_kap | max_Var(sc)")
    P_k = P.copy()
    for k in [1, 2, 4, 8]:
        if k == 1:
            P_k = P
        else:
            P_k = np.linalg.matrix_power(P, k)
        th2, wb8b, mkap, mvsc = compute_1p_wb8_metrics(th, P_k, is_su2=is_su2)
        lk = lam2**k
        print(f"  {k} | {lk:9.6f} | {th2:9.6f} | {th2/lk:17.4f} | {wb8b:11.6f} | {mkap:7.4f} | {mvsc:11.6f}")

# Also test the UNMODIFIED (psi0-free, Doob u=0) kernel Q(i->j) = T_un[i,j] / (T_un 1)_i!
# Remember Theorem WB-6 / WB-8a: T f / T 1 = Q f does NOT need psi0 if we include the
# exact multiplier (T 1)(theta), OR Wait: for WB-8a on T directly:
#   d/dtheta (T^k f) / (T^k 1) = Q_k f' + ... (wait: in the exact Bellman-Doob transform
#   with u_m = log(T^m 1), Q_m(theta, dtheta') = T^m(theta, dtheta') / (T^m 1)(theta) converges
#   exponentially to P^m, and ALREADY at m=1 it requires ZERO knowledge of psi0!).
print("\n--- Check psi0-FREE kernel Q_k(theta, .) = T^k(theta, .) / (T^k 1)(theta) on 1P SU(2)@2.40 ---")
th, w, pi, P, lam2, T_un, psi0, lam0 = build_1p_su2(2.40, Nq=64, Nchar=36)
for k in [1, 2, 4]:
    Tk = np.linalg.matrix_power(T_un, k)
    Qk = Tk / Tk.sum(axis=1, keepdims=True)
    th2, wb8b, mkap, mvsc = compute_1p_wb8_metrics(th, Qk, is_su2=True)
    print(f"  k={k}: psi0-FREE Q_k: Exact_Th2 = {th2:.6f} (vs lam2^k = {lam2**k:.6f}), WB8b = {wb8b:.6f}, min_kap = {mkap:.4f}")

# ============================================================================
# PART B: 4D Proca at m = 0.20 (xi = 5) — k-step WB-8b (T_1 + T_2) & L_score^(k)/kappa^(k)
# ============================================================================
print("\n=== PART B: 4D Proca (m=0.20, xi=5) Exact k-Step WB-8b Scaling ===")
# In 4D Proca on T_L^3, at each 3D Fourier momentum p, the 1-step transfer matrix
# is Gaussian with kernel:
#   K_1(x, y) ~ exp( -1/2 [ (2 + m^2 + omega_p^2)/2 * (x^2 + y^2) - 2 x y ] )
# Actually, let's use exact lattice Proca dispersion:
#   2 cosh(E_p) = 2 + m^2 + 4 sum_{i=1}^3 sin^2(p_i/2) =: 2 * a_p
#   theta_p = exp(-E_p) = a_p - sqrt(a_p^2 - 1).
# Under the exact stationary Gaussian measure pi_p = N(0, sigma_p^2) with sigma_p^2 = 1 / (2 sinh E_p),
# the k-step conditional measure P_p^{(k)}(x, dy) is Gaussian:
#   mean = theta_p^k * x,   variance = sigma_p^2 * (1 - theta_p^{2k}).
# Therefore:
#   score_p^{(k)}(x, y) = (theta_p^k / (sigma_p^2 (1 - theta_p^{2k}))) * (y - theta_p^k x)
#   Var(score_p^{(k)}) = theta_p^{2k} / (sigma_p^2 (1 - theta_p^{2k}))
#   Poincare kappa_p^{(k)} = 1 / (sigma_p^2 (1 - theta_p^{2k}))
#   Ratio sqrt(Var(score)/kappa) = theta_p^k   (EXACT ZERO SLACK for EVERY k and EVERY p!)
# NOW CHECK THE NON-TRIVIAL PART: what is the MAXIMUM over ALL p of Var(score_p^{(k)})
# vs the MINIMUM over ALL p of kappa_p^{(k)} (i.e. if we bound the full 3D slice
# globally via L_score^{(k)} / kappa_3D^{(k)} WITHOUT diagonalizing Fourier modes!)?
# Wait: for a multi-mode Gaussian, ||grad_x log P^{(k)}||^2 = sum_p |score_p|^2,
# and by Theorem WB-8b, we need:
#   Theta_2^{WB8b}(k) = sup_{||v||=1} sqrt( Var(v . score^{(k)}) / kappa_3D^{(k)} )
#                     = max_p sqrt( Var(score_p^{(k)}) ) / sqrt( min_q kappa_q^{(k)} ) !
# WAIT A SECOND! CHECK THAT NUMBER AT m = 0.20 (xi = 5) AS A FUNCTION OF k!!
for m in [0.20, 0.50, 1.00]:
    print(f"\n  4D Proca m = {m:.2f} (e^(-m_lat) = {math.exp(-math.acosh(1 + 0.5*m**2)):.6f}):")
    # p = 0 has omega^2 = 0 (min E_p), p = (pi,pi,pi) has omega^2 = 12 (max E_p)
    a0 = 1.0 + 0.5 * m**2
    E0 = math.acosh(a0)
    th0 = math.exp(-E0)
    sig0_sq = 1.0 / (2.0 * math.sinh(E0))
    # Scan omega^2 in [0, 12]
    om2_grid = np.linspace(0.0, 12.0, 241)
    ap = 1.0 + 0.5 * (m**2 + om2_grid)
    Ep = np.arccosh(ap)
    thp = np.exp(-Ep)
    sigp_sq = 1.0 / (2.0 * np.sinh(Ep))
    for k in [1, 2, 4, 8, 12, 16]:
        # Var(score_p^{(k)}) = thp^{2k} / (sigp_sq * (1 - thp^{2k}))
        vsc_p = (thp**(2*k)) / (sigp_sq * (1.0 - thp**(2*k)))
        kap_p = 1.0 / (sigp_sq * (1.0 - thp**(2*k)))
        # Mode-by-mode exact:
        exact_k = float(np.max(np.sqrt(vsc_p / kap_p)))
        # Global naive WB-8b (max_p Var(score) / min_q kap):
        global_wb8b = math.sqrt(float(np.max(vsc_p)) / float(np.min(kap_p)))
        print(f"    k={k:2d}: exact th0^k = {exact_k:.6f} | global naive sqrt(max_Vsc/min_kap) = {global_wb8b:.6f} "
              f"(max_Vsc at om2={om2_grid[np.argmax(vsc_p)]:.2f}, min_kap at om2={om2_grid[np.argmin(kap_p)]:.2f})")

# ============================================================================
# PART C: Continuous 2P (2 plaquettes sharing 1 edge) SU(2) vs U(1)
# Compare exact 2P spectral gap lambda_2(T^k) and non-Abelian enhancement!
# In 2P (two plaquettes sharing 1 spatial edge, 7 temporal plaquettes):
# Wait: for SU(2), a gauge-invariant state on 2P is parameterized by (theta_1, theta_2, psi)
# where cos(theta_1) = (1/2) tr(W_1), cos(theta_2) = (1/2) tr(W_2), and psi is the relative
# axis angle between n_1 and n_2 in S^2!
# In exact spin-network basis |j1, j2; k> (with |j1-j2| <= k <= j1+j2, j1+j2+k integer),
# Probe 57B ALREADY proved the exact commuting positive-entry transfer matrix!
# Let's compute the exact 2P SU(2) vs U(1) spectral gap AND the exact 2P
# non-Abelian spin-network (dual) and real-space contraction as a function of beta!
# ============================================================================
print("\n=== PART C: Exact 2P Continuous SU(2) vs Matched U(1) Spectral Gap & Spin-Network Ratio ===")
# Using Wigner 6j via exact Racah formula (pure numpy, zero external deps!)
def fact_log(n):
    return math.lgamma(n + 1)

def wigner_6j(j1, j2, j3, j4, j5, j6):
    """Exact Wigner 6j symbol for half-integers (passed as floats, e.g. 0.5, 1.0)."""
    def tri_ok(a, b, c):
        s = a + b + c
        if abs(s - round(s)) > 1e-9:
            return False
        return (a + b >= c - 1e-9) and (b + c >= a - 1e-9) and (c + a >= b - 1e-9)
    if not (tri_ok(j1, j2, j3) and tri_ok(j1, j5, j6) and tri_ok(j4, j2, j6) and tri_ok(j4, j5, j3)):
        return 0.0
    def delta_log(a, b, c):
        return 0.5 * (fact_log(int(round(a + b - c))) + fact_log(int(round(a - b + c)))
                      + fact_log(int(round(-a + b + c))) - fact_log(int(round(a + b + c + 1))))
    pref = delta_log(j1, j2, j3) + delta_log(j1, j5, j6) + delta_log(j4, j2, j6) + delta_log(j4, j5, j3)
    t_min = int(round(max(j1 + j2 + j3, j1 + j5 + j6, j4 + j2 + j6, j4 + j5 + j3)))
    t_max = int(round(min(j1 + j2 + j4 + j5, j2 + j3 + j5 + j6, j3 + j1 + j6 + j4)))
    total = 0.0
    for t in range(t_min, t_max + 1):
        denom = (fact_log(t - int(round(j1 + j2 + j3)))
                 + fact_log(t - int(round(j1 + j5 + j6)))
                 + fact_log(t - int(round(j4 + j2 + j6)))
                 + fact_log(t - int(round(j4 + j5 + j3)))
                 + fact_log(int(round(j1 + j2 + j4 + j5)) - t)
                 + fact_log(int(round(j2 + j3 + j5 + j6)) - t)
                 + fact_log(int(round(j3 + j1 + j6 + j4)) - t))
        term = math.exp(pref + fact_log(t + 1) - denom)
        if t % 2 == 1:
            total -= term
        else:
            total += term
    return total

def build_2p_su2_exact(beta, Jmax=4):
    """Exact 2P SU(2) transfer matrix in orthonormal spin-network basis (j1, j2, k) with 2*j in 0..Jmax."""
    # Wait: use 2*j = n in 0..Nmax (integers). Basis: (n1, n2, nk) with |n1-n2| <= nk <= n1+n2, n1+n2+nk even.
    states = []
    for n1 in range(Jmax + 1):
        for n2 in range(Jmax + 1):
            for nk in range(abs(n1 - n2), n1 + n2 + 1, 2):
                states.append((n1, n2, nk))
    dim = len(states)
    # Temporal kernel K is diagonal in (n1, n2, nk):
    #   2P has 7 spatial edges: 3 outer on P1 (carry spin n1), 3 outer on P2 (carry spin n2),
    #   1 shared middle edge (carries coupled spin nk)!
    #   So K_diag = u_{n1}^3 * u_{n2}^3 * u_{nk} !
    u = [su2_u(n, beta) for n in range(2 * Jmax + 4)]
    K_diag = np.array([u[n1]**3 * u[n2]**3 * u[nk] for (n1, n2, nk) in states])
    # Spatial operator V = V_1 * V_2 where V_1 = exp(beta cos theta_1), V_2 = exp(beta cos theta_2)
    # Wait: in (n1, n2, nk) basis, V_1 acts ONLY on n1 (mixing n1 <-> n1' with fixed n2, nk? NO!
    # Wait: V_1(W_1) = sum_{l>=0} (l+1) u_l(beta) chi_l(W_1) * c_0(beta).
    # Multiplication by chi_l(W_1) changes n1 -> n1' with |n1-n1'| <= l <= n1+n1' AND leaves n2, nk?
    # NO! Because W_1 = U_out1 * U_shared, multiplying by chi_l(W_1) changes n1 -> n1' AND nk -> nk'
    # via the exact 6j recoupling matrix M_1 (Probe 57B):
    #   <n1', n2', nk' | chi_l(W_1) | n1, n2, nk> = delta_{n2, n2'} * ... wait:
    # Actually even simpler: on the character basis |n1, n2; nk> for W_1, W_2 (the TWO plaquette holonomies!):
    # Wait: if we gauge-fix a maximal tree of 2P (6 vertices, 7 edges -> tree has 5 edges -> 2 independent
    # loop holonomies W_1, W_2!), then V_1(W_1) = exp(beta/2 tr W_1) and V_2(W_2) = exp(beta/2 tr W_2)
    # act DIAGONALLY in the (W_1, W_2) holonomy basis, AND in the spin-network basis |n1, n2; nk>
    # where n1 is the spin on W_1, n2 on W_2, and nk is the coupled spin on the shared edge:
    #   V_1 ONLY changes n1 and nk (keeping n2 fixed!), with exact matrix element from
    #   |n1, n2; nk> = sum_{m} C^{nk}_{n1, n2} |n1> |n2>:
    #   actually in the basis of W_1, W_2, the shared edge carries the product representation
    #   n1 x n2 -> nk! So multiplying by chi_l(W_1) changes n1 -> n1' with Clebsch-Gordan / 6j:
    #   Let's check directly with the Probe 57B verified formula:
    #     M_1[(n1,n2,nk), (n1',n2',nk')] = delta_{n2,n2'} * sum_l (l+1) u_l * sqrt((n1+1)(n1'+1)(nk+1)(nk'+1)) * {n1/2, n1'/2, l/2; nk'/2, nk/2, n2/2}^2
    # Wait: check that M_1 and M_2 COMMUTE!
    M1 = np.zeros((dim, dim))
    M2 = np.zeros((dim, dim))
    # Precompute index by (n1,n2,nk)
    for a, (n1, n2, nk) in enumerate(states):
        for b, (m1, m2, mk) in enumerate(states):
            if n2 == m2:
                # sum over l with |n1-m1| <= l <= n1+m1, step 2, and |nk-mk| <= l <= nk+mk
                l_lo = max(abs(n1 - m1), abs(nk - mk))
                l_hi = min(n1 + m1, nk + mk)
                s = 0.0
                for l in range(l_lo, l_hi + 1, 2):
                    w6 = wigner_6j(n1/2, m1/2, l/2, mk/2, nk/2, n2/2)
                    if w6 != 0.0:
                        s += (l + 1) * u[l] * (w6 * w6)
                if s != 0.0:
                    M1[a, b] = math.sqrt((n1 + 1) * (m1 + 1) * (nk + 1) * (mk + 1)) * s
            if n1 == m1:
                l_lo = max(abs(n2 - m2), abs(nk - mk))
                l_hi = min(n2 + m2, nk + mk)
                s = 0.0
                for l in range(l_lo, l_hi + 1, 2):
                    w6 = wigner_6j(n2/2, m2/2, l/2, mk/2, nk/2, n1/2)
                    if w6 != 0.0:
                        s += (l + 1) * u[l] * (w6 * w6)
                if s != 0.0:
                    M2[a, b] = math.sqrt((n2 + 1) * (m2 + 1) * (nk + 1) * (mk + 1)) * s
    # Verify commutation on interior (small J states unaffected by Jmax truncation)
    int_idx = [i for i, (n1, n2, nk) in enumerate(states) if n1 <= 1 and n2 <= 1]
    comm_err = np.max(np.abs((M1 @ M2 - M2 @ M1)[np.ix_(int_idx, int_idx)]))
    # Symmetrized transfer matrix T_dual = K^{1/2} (M1 @ M2 + M2 @ M1)/2 K^{1/2}
    V_mat = 0.5 * (M1 @ M2 + M2 @ M1)
    sK = np.sqrt(K_diag)
    T = (sK[:, None] * V_mat) * sK[None, :]
    ev = eigh(T, eigvals_only=True)[::-1]
    return dim, comm_err, ev[1] / ev[0], ev[2] / ev[0]

def build_2p_u1_exact(beta, Mmax=8):
    """Exact 2P U(1) transfer matrix in Fourier basis (m1, m2) with shared edge m1 - m2."""
    states = [(m1, m2) for m1 in range(-Mmax, Mmax + 1) for m2 in range(-Mmax, Mmax + 1)]
    dim = len(states)
    u = {m: u1_u(abs(m), beta) for m in range(-4 * Mmax - 2, 4 * Mmax + 3)}
    # Temporal kernel diagonal: u_{m1}^3 * u_{m2}^3 * u_{m1 - m2}
    K_diag = np.array([u[m1]**3 * u[m2]**3 * u[m1 - m2] for (m1, m2) in states])
    # Spatial V = exp(beta cos th1) * exp(beta cos th2):
    # Matrix element <m1', m2' | V | m1, m2> = u_{m1'-m1} * u_{m2'-m2} (up to I_0^2 constant)
    V = np.zeros((dim, dim))
    for a, (m1, m2) in enumerate(states):
        for b, (n1, n2) in enumerate(states):
            V[a, b] = u[n1 - m1] * u[n2 - m2]
    sK = np.sqrt(K_diag)
    T = (sK[:, None] * V) * sK[None, :]
    ev = eigh(T, eigvals_only=True)[::-1]
    return dim, ev[1] / ev[0], ev[2] / ev[0]

print("  beta_SU2 | beta_U1(m) | 2P_SU2_lam2 | 2P_U1_lam2 | U1/SU2 | comm_err")
for b_su2 in [1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    b_u1 = matched_u1_beta(b_su2)
    dim_s, cerr, l2_s, l3_s = build_2p_su2_exact(b_su2, Jmax=5)
    dim_u, l2_u, l3_u = build_2p_u1_exact(b_u1, Mmax=8)
    print(f"  {b_su2:8.2f} | {b_u1:10.4f} | {l2_s:11.6f} | {l2_u:10.6f} | {l2_u/l2_s:6.3f} | {cerr:.2e}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
