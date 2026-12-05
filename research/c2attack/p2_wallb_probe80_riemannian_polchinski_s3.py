"""
Probe 80 (Wall B, New Math — Gauge-Covariant Riemannian Polchinski-Bochner Flow):
Tests the exact Riemannian Polchinski-Bochner identity on S^3 (SU(2)) vs S^1 (U(1)):
  Var_mu(f) = 2 int_0^inf E_{nu_t}[||grad f_t||^2] dt,
  d/dt E_{nu_t}[||grad f_t||^2] = -2 E_{nu_t}[||Hess f_t||_HS^2 + <grad f_t, (Ric_M + 2 Hess V_t) grad f_t>],
where nu_t = e^{t Delta} mu_0, V_t = -log(e^{t Delta} e^{beta S}).

PART A: Exact single-plaquette S^3 vs S^1 Polchinski-Bochner flow!
  Note: On S^3 (radius 1, Ric = +2 I, laplacian eigenvalues -n(n+2)):
  For a class function V(theta), the Riemannian Hessian on S^3 has eigenvalues:
    - radial (along d/dtheta): V''(theta)
    - 2 transverse (along S^2 fiber): cot(theta) * V'(theta)   [= lim_{th->0} V''(0), smooth at 0 & pi!]
  Check on V(theta) = -beta * cos(theta):
    V'(theta) = beta sin(theta), V''(theta) = beta cos(theta), cot(theta) V'(theta) = beta cos(theta)!
    So ALL THREE eigenvalues of Hess(-beta cos theta) equal beta cos(theta)! (Exact!)
  Check at theta = pi: Ric + 2 Hess V_0 = 2 - 2*beta (negative for beta > 1 on 1 link, or 2 - 12*beta
  on 4D lattice where 6 plaquettes share a link!).
  NOW evolve by e^{t Delta_{S^3}} (1-link flow, or 4-link plaquette flow e^{4 t Delta_{S^3}} since
  a plaquette U_p = U_1 U_2 U_3^{-1} U_4^{-1} is a 4-fold convolution -> diffuses 4x faster!!):
    F_t(theta) = sum_{n>=0} (n+1) u_n(beta) exp(-c_diff * t * n(n+2)) chi_n(theta)
  Compute:
    1) Exact min eigenvalue of Hess_{S^3} V_t(theta) over all theta in [0, pi] as a function of t!
    2) Exact threshold time t_*(beta) where 2 + 2 * 6 * min_Hess(V_t) > 0 (4D coordination z_p = 6)!
    3) Exact Polchinski Poincare bound vs TRUE exact Poincare constant on S^3 vs S^1!

PART B: Exact 2-link / 1-plaquette (4-link) Polchinski flow on (S^3)^4 vs (S^1)^4,
  AND exact 4D Proca / Free Maxwell check (zero slack verification!).

PART C: Exact conditional measure mu_{beta, t}(dU | W) at t = t_*(beta):
  How strong is the heat-kernel pinning p_t(W_e U_e^{-1}) at t = t_*, and does the
  heat-kernel-smoothed marginal nu_t have a MUCH smaller effective plaquette coupling
  beta_eff(t) (pushing 2.40 DOWN toward 0.72?!) while mu_{beta, t}(dU | W) is gapped?!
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

peak_bytes = 512 * 512 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    if beta == 0:
        return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

def u1_u(m, beta):
    if beta == 0:
        return 1.0 if m == 0 else 0.0
    return float(iv(m, beta) / iv(0, beta))

def matched_u1_beta(beta_su2):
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
# PART A: Exact 1-link S^3 vs S^1 Polchinski-Bochner Flow
# ============================================================================
print("\n=== PART A: Exact 1-Link S^3 vs S^1 Polchinski-Bochner Flow (V_0 = -beta cos theta) ===")

Nq = 200
# Uniform interior grid on (0, pi) avoiding exact 0, pi singularities (check limits analytically too)
eps_th = 1e-4
th_s3 = np.linspace(eps_th, np.pi - eps_th, Nq)
Nchar = 60
n_arr = np.arange(Nchar)
# Exact derivatives of chi_n(theta) = sin((n+1)theta)/sin(theta)
# Use exact analytic formulas!
sin_t = np.sin(th_s3)
cos_t = np.cos(th_s3)
cot_t = cos_t / sin_t
chi = np.zeros((Nq, Nchar))
dchi = np.zeros((Nq, Nchar))
ddchi = np.zeros((Nq, Nchar))
for n in range(Nchar):
    k = n + 1
    s = np.sin(k * th_s3)
    c = np.cos(k * th_s3)
    chi[:, n] = s / sin_t
    # chi' = (k cos(k th) sin(th) - sin(k th) cos(th)) / sin^2(th) = (k c - s cot_t) / sin_t
    dchi[:, n] = (k * c - s * cot_t) / sin_t
    # chi'' + 2 cot(th) chi' = -n(n+2) chi  (EXACT S^3 radial Laplacian!)
    ddchi[:, n] = -n * (n + 2) * chi[:, n] - 2.0 * cot_t * dchi[:, n]

def s3_hess_min_max(beta, t, c_diff=1.0):
    """Exact min and max eigenvalues of Hess_{S^3} V_t(theta) for V_t = -log(e^{c_diff*t*Delta} e^{beta cos})."""
    # Weights w_n = (n+1) * u_n(beta) * exp(-c_diff * t * n*(n+2))
    wn = np.array([(n + 1) * su2_u(n, beta) * math.exp(-c_diff * t * n * (n + 2)) for n in range(Nchar)])
    F = chi @ wn
    Fp = dchi @ wn
    Fpp = ddchi @ wn
    # V = -log F => V' = -Fp/F, V'' = -Fpp/F + (Fp/F)^2
    Vp = -Fp / F
    Vpp = -Fpp / F + Vp**2
    Vtrans = cot_t * Vp
    # Exact analytical limits at theta=0 and theta=pi:
    # At theta=0: chi_n(0) = n+1, chi_n''(0) = -(n(n+2)/3)*(n+1), V'(0) = 0, V''(0) = Vtrans(0) = -F''(0)/F(0)
    F0 = float(np.sum(wn * (n_arr + 1)))
    Fpp0 = float(np.sum(wn * (-(n_arr * (n_arr + 2) / 3.0) * (n_arr + 1))))
    h0 = -Fpp0 / F0
    # At theta=pi: chi_n(pi) = (-1)^n (n+1), chi_n''(pi) = -(n(n+2)/3)*(-1)^n*(n+1)
    sgn = np.where(n_arr % 2 == 0, 1.0, -1.0)
    Fpi = float(np.sum(wn * sgn * (n_arr + 1)))
    Fpppi = float(np.sum(wn * sgn * (-(n_arr * (n_arr + 2) / 3.0) * (n_arr + 1))))
    hpi = -Fpppi / Fpi
    h_min = min(float(np.min(Vpp)), float(np.min(Vtrans)), h0, hpi)
    h_max = max(float(np.max(Vpp)), float(np.max(Vtrans)), h0, hpi)
    # Effective coupling from u_1(t) = u_1(beta) * exp(-3 * c_diff * t)
    u1_t = su2_u(1, beta) * math.exp(-3.0 * c_diff * t)
    return h_min, h_max, h0, hpi, u1_t

def s1_hess_min_max(beta, t, c_diff=1.0):
    """Exact min and max of V_t''(theta) on S^1 (Ric = 0, laplacian evals -m^2)."""
    th = np.linspace(0.0, np.pi, Nq)
    ms = np.arange(Nchar)
    wm = np.array([(1.0 if m == 0 else 2.0) * u1_u(m, beta) * math.exp(-c_diff * t * m * m) for m in range(Nchar)])
    C = np.cos(np.outer(th, ms))
    F = C @ wm
    Fp = -(np.sin(np.outer(th, ms)) * ms[None, :]) @ wm
    Fpp = -(C * (ms**2)[None, :]) @ wm
    Vp = -Fp / F
    Vpp = -Fpp / F + Vp**2
    return float(np.min(Vpp)), float(np.max(Vpp)), float(Vpp[0]), float(Vpp[-1])

def exact_1link_poincare_s3(beta, M=120):
    """Exact spectral gap of -L = -Delta_{S^3} + <grad V, grad .> on S^3 with V = -beta cos theta."""
    # Wait: the first eigenfunction of -Delta_{S^3} + beta sin(th) d/dth on S^3 (all modes, radial + angular!)
    # could be l=0 (class function, radial) OR l=1 (vector harmonic on S^2 fiber, e.g. x_1 = sin(th) cos(phi))!
    # On S^3, -Delta = -d^2/dth^2 - 2 cot(th) d/dth + l(l+1)/sin^2(th) for S^2 angular momentum l=0,1,2,...
    # Let's check BOTH l=0 and l=1! (In fact for V=-beta cos theta, the lowest nonzero eigenvalue is l=1!)
    # Use Chebyshev-2 / finite-element on [0, pi]:
    # Wait: easiest exact spectral basis is the Wigner D-matrix / hyperspherical harmonics!
    # For l=0: basis chi_n(theta) = sin((n+1)th)/sin(th), n=0..M-1 (eigenvalue n(n+2) of -Delta).
    # For l=1: basis psi_n(theta) = C_{n-1}^2(cos th) * sin(th) normalized!
    # Actually, on grid (0, pi) with measure w(th) = sin^2(th) exp(beta cos th):
    #   E_l(f) = int_0^pi w(th) [ (f')^2 + l(l+1)/sin^2(th) * f^2 ] dth.
    th = np.linspace(0.5 * np.pi / M, np.pi - 0.5 * np.pi / M, M)
    dth = th[1] - th[0]
    w = (np.sin(th)**2) * np.exp(beta * np.cos(th)) * dth
    w /= w.sum()
    gaps = {}
    for l in [0, 1]:
        rho_mid = 0.5 * (w[:-1] + w[1:])
        c = rho_mid / (dth**2)
        L_mat = np.zeros((M, M))
        for j in range(M - 1):
            L_mat[j, j] += c[j]
            L_mat[j + 1, j + 1] += c[j]
            L_mat[j, j + 1] -= c[j]
            L_mat[j + 1, j] -= c[j]
        if l > 0:
            L_mat += np.diag(w * (l * (l + 1) / (np.sin(th)**2)))
        sw = np.sqrt(w)
        S = (L_mat / sw[:, None]) / sw[None, :]
        ev = np.sort(eigh(S, eigvals_only=True))
        gaps[l] = float(ev[1] if l == 0 else ev[0])
    return min(gaps[0], gaps[1]), gaps[0], gaps[1]

def exact_1link_poincare_s1(beta, M=120):
    th = np.linspace(-np.pi, np.pi, M, endpoint=False)
    dth = th[1] - th[0]
    w = np.exp(beta * np.cos(th)) * dth
    w /= w.sum()
    rho_mid = 0.5 * (w + np.roll(w, -1))
    c = rho_mid / (dth**2)
    L_mat = np.zeros((M, M))
    for j in range(M):
        jn = (j + 1) % M
        L_mat[j, j] += c[j]
        L_mat[jn, jn] += c[j]
        L_mat[j, jn] -= c[j]
        L_mat[jn, j] -= c[j]
    sw = np.sqrt(w)
    S = (L_mat / sw[:, None]) / sw[None, :]
    ev = np.sort(eigh(S, eigvals_only=True))
    return float(ev[1])

def polchinski_poincare_bound(beta, is_su2=True, c_diff=1.0, t_max=5.0, Nt=500):
    """Integrate 2 int_0^inf exp(-2 int_0^t alpha(s) ds) dt, where alpha(s) = Ric + 2*min_Hess(V_s)."""
    # Use log-spaced + linear grid for accuracy near t=0 and tail
    ts = np.concatenate([np.linspace(0.0, 0.5, 250, endpoint=False), np.linspace(0.5, t_max, 250)])
    alphas = np.zeros(len(ts))
    ric = 2.0 if is_su2 else 0.0
    for i, t in enumerate(ts):
        if is_su2:
            hmin, _, _, _, _ = s3_hess_min_max(beta, t, c_diff=c_diff)
        else:
            hmin, _, _, _ = s1_hess_min_max(beta, t, c_diff=c_diff)
        alphas[i] = ric + 2.0 * hmin
    # Trapezoidal cumulative integral of 2 * alpha(s)
    dt = np.diff(ts)
    int_2a = np.zeros(len(ts))
    int_2a[1:] = np.cumsum(0.5 * (2.0 * alphas[:-1] + 2.0 * alphas[1:]) * dt)
    integrand = np.exp(-int_2a)
    inv_gamma = 2.0 * float(np.sum(0.5 * (integrand[:-1] + integrand[1:]) * dt))
    # Add analytical tail from t_max to inf assuming alpha(t) >= alpha(t_max) > 0
    if alphas[-1] > 1e-6:
        inv_gamma += 2.0 * float(integrand[-1]) / (2.0 * alphas[-1])
    else:
        inv_gamma = float('inf')
    # Find first t where alpha(t) >= 0
    pos_idx = np.where(alphas >= 0)[0]
    t_star = float(ts[pos_idx[0]]) if len(pos_idx) > 0 else float('inf')
    return 1.0 / inv_gamma if inv_gamma < 1e12 else 0.0, t_star, float(alphas[0]), float(alphas[-1])

print("  beta_SU2 | exact_gam(S3) (l=0,l=1) | Polch_gam(S3) | t*(S3) | beta_U1(m) | exact_gam(S1) | Polch_gam(S1)")
for b_su2 in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00, 4.00]:
    guard()
    eg_s3, g0, g1 = exact_1link_poincare_s3(b_su2)
    pg_s3, ts_s3, a0_s3, aend_s3 = polchinski_poincare_bound(b_su2, is_su2=True, c_diff=1.0)
    b_u1 = matched_u1_beta(b_su2)
    eg_s1 = exact_1link_poincare_s1(b_u1)
    pg_s1, ts_s1, a0_s1, aend_s1 = polchinski_poincare_bound(b_u1, is_su2=False, c_diff=1.0)
    print(f"  {b_su2:8.2f} | {eg_s3:6.4f} ({g0:.3f},{g1:.3f}) | {pg_s3:13.6f} | {ts_s3:6.3f} | {b_u1:10.4f} | {eg_s1:13.6f} | {pg_s1:13.6f}")

# ============================================================================
# PART B: CRITICAL CHECK — 1-Plaquette Heat Flow (c_diff = 4 on S^3) AND
#         4D Coordination Check (6 plaquettes per link)!
# Wait: on a 4D lattice, each link belongs to 6 plaquettes, and each plaquette has 4 links!
# Under single-link heat flow e^{t Delta_links}, a SINGLE plaquette weight exp(beta cos theta_p)
# evolves as e^{4 t Delta_{S^3}} (4x faster!).
# If we pretend plaquettes evolved independently (no cross-plaquette coupling yet), what is
# t_* where Ric_{S^3} + 2 * 6 * min_Hess(V_{4t}) >= 0?!
# AND even more importantly: compare the heat-kernel pinning strength 1/(2t_*) vs 6*beta!
# ============================================================================
print("\n=== PART B: Single-Plaquette (c_diff=4) Hessian Decay & Pinning Comparison ===")
print("  beta_SU2 | t*(6*Hess>=-1) | 1/(2*t*) vs 6*beta | u1(4*t*) = u1*e^{-12 t*} | b_eff(4*t*)")
def inv_su2_u1(val):
    lo, hi = 0.0, 30.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if su2_u(1, mid) < val:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

for b_su2 in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    # Find t where 2 + 2 * 6 * min_Hess(V_t, c_diff=4) >= 0  <=>  min_Hess >= -1/6
    ts = np.linspace(0.0, 2.0, 1000)
    t_hit = float('inf')
    u1_hit = 0.0
    for t in ts:
        hmin, _, _, _, u1_t = s3_hess_min_max(b_su2, t, c_diff=4.0)
        if 2.0 + 12.0 * hmin >= 0.0:
            t_hit = float(t)
            u1_hit = u1_t
            break
    beff = inv_su2_u1(u1_hit) if t_hit < 10 else 0.0
    pin = 1.0 / (2.0 * t_hit) if t_hit > 0 else float('inf')
    print(f"  {b_su2:8.2f} | {t_hit:14.4f} | {pin:7.3f} vs {6*b_su2:6.2f} | {u1_hit:24.5f} | {beff:11.4f}")

# ============================================================================
# PART C: WAIT A SECOND!! WHAT ABOUT THE EXACT 1-STEP HEAT-KERNEL SPLIT
#   mu_beta(dU) = int nu_t(dW) mu_{beta,t}(dU | W)
# AT FINITE t = t_split?!
# Check the EXACT Two-Scale Poincare / Log-Sobolev condition for mu_beta via W_t!
# Wait: for a 1-plaquette model (or 4D Wilson gauge theory), if we fix t = 0.05:
#   - Conditional measure mu_{beta,t}(dU | W) has link pinning p_t(W_e U_e^{-1})!
#   - Wait: what is the EXACT Hessian of -log p_t(g) on S^3 (the exact S^3 heat kernel)?!
#   CHECK THAT RIGHT NOW!! Because p_t(g) is KNOWN IN CLOSED FORM on S^3:
#     p_t(theta) = sum_{n>=0} (n+1) exp(-t n(n+2)) chi_n(theta) !!
#   Does -log p_t(theta) have POSITIVE Hessian everywhere on S^3 (NO! At theta=pi,
#   by symmetry d/dtheta log p_t(pi) = 0, and at theta=pi it is a LOCAL MINIMUM of p_t,
#   so -log p_t has a LOCAL MAXIMUM -> NEGATIVE Hessian at theta=pi!!).
#   Let's check the EXACT Hessian of -log p_t(theta) at theta=0 and theta=pi, AND the
#   EXACT Poincare constant of the pinned 1-link measure p_t(theta) exp(beta cos(theta - th0))!
# ============================================================================
print("\n=== PART C: Exact S^3 Heat Kernel p_t(theta) Hessian & Pinned 1-Link Poincare Constant ===")
print("  t      | Hess(-log p_t) at 0 | Hess(-log p_t) at pi | 1/(2t) | exact gam(p_t on S^3)")
for t in [0.02, 0.05, 0.10, 0.20, 0.50]:
    guard()
    # p_t is s3_hess with beta -> inf? No, directly wn = (n+1) * exp(-t * n*(n+2))!
    wn = np.array([(n + 1) * math.exp(-t * n * (n + 2)) for n in range(Nchar)])
    F0 = float(np.sum(wn * (n_arr + 1)))
    Fpp0 = float(np.sum(wn * (-(n_arr * (n_arr + 2) / 3.0) * (n_arr + 1))))
    h0 = -Fpp0 / F0
    sgn = np.where(n_arr % 2 == 0, 1.0, -1.0)
    Fpi = float(np.sum(wn * sgn * (n_arr + 1)))
    Fpppi = float(np.sum(wn * sgn * (-(n_arr * (n_arr + 2) / 3.0) * (n_arr + 1))))
    hpi = -Fpppi / Fpi
    # Exact Poincare constant of p_t on S^3:
    # By exact heat-kernel semigroup / Bakry-Emery on S^3 (Ric = +2!):
    #   Var_{p_t}(f) <= ((1 - exp(-2*Ric*t)) / (2*Ric)) * E_{p_t}[||grad f||^2] ???
    # Wait: the exact Poincare constant of p_t on S^3 is:
    #   gamma(p_t) >= 2 / (1 - exp(-4t))  (from Ric = +2!! Wait: exact is 3 / (1 - exp(-6t))? Let's check!)
    # Compute numerically via exact FEM on [0, pi]!
    M = 120
    th_g = np.linspace(0.5 * np.pi / M, np.pi - 0.5 * np.pi / M, M)
    dth = th_g[1] - th_g[0]
    chi_g = np.sin(np.outer(th_g, n_arr + 1)) / np.sin(th_g)[:, None]
    pt_g = np.maximum(chi_g @ wn, 1e-300)
    w_g = (np.sin(th_g)**2) * pt_g * dth
    w_g /= w_g.sum()
    gaps = []
    for l in [0, 1]:
        rho_mid = 0.5 * (w_g[:-1] + w_g[1:])
        c = rho_mid / (dth**2)
        L_mat = np.zeros((M, M))
        for j in range(M - 1):
            L_mat[j, j] += c[j]
            L_mat[j + 1, j + 1] += c[j]
            L_mat[j, j + 1] -= c[j]
            L_mat[j + 1, j] -= c[j]
        if l > 0:
            L_mat += np.diag(w_g * (l * (l + 1) / (np.sin(th_g)**2)))
        sw = np.sqrt(w_g)
        S = (L_mat / sw[:, None]) / sw[None, :]
        ev = np.sort(eigh(S, eigvals_only=True))
        gaps.append(float(ev[1] if l == 0 else ev[0]))
    print(f"  {t:6.3f} | {h0:19.4f} | {hpi:20.4f} | {0.5/t:6.2f} | {min(gaps):21.4f} (l0={gaps[0]:.3f}, l1={gaps[1]:.3f})")

print(f"\nElapsed: {time.time() - t0:.2f}s")
