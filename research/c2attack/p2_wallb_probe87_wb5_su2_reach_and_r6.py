"""
Probe 87 (Wall B — Exact Continuous SU(2) WB-5 Direct HTG Star-Knabe Reach &
2-Step Transfer-Star Correlation Audit, WITH Full 4D U(1) & Free Maxwell Acid Tests):

PART A: Evaluate our Lean-verified WB-5 direct HTG star-Knabe bound:
  gamma_4D^{HTG}(beta) >= gamma_3D^{star}(beta/2) - 2 * r_6(beta)   [Probe 75 exact 1-line!]
  AND the sharper Halmos version (Probe 63/75) on CONTINUOUS 4D SU(2) for beta in [0.65, 2.40]!
  1) Compute EXACT r_6(beta) for continuous SU(2) vs U(1)!
     Wait: what IS r_6(beta) in WB-5?
     In HTG (half-temporal gauge: temporal links on EVEN vertices = I, temporal links on ODD
     vertices = g_x in SU(2) free!), the vertical interaction between slice t and slice t+1 is
     a product over ODD vertices x of the 6-link temporal star:
       K_star(U_star, U'_star) = int_{SU(2)} dg_x exp(beta * sum_{i=1}^6 (1/2) tr(U_i g_x U'_i^{-1}))
     Its exact 2-color correlation (between slice t and slice t+1 on ONE 6-link star, given
     worst-case spatial fields on the 6 links!) is:
       Wait: CAREFUL! In WB-5, we decompose the 4D HTG Glauber/block operator H = H_3D + H_vert,
       where H_3D resamples spatial stars (or plaquettes) on each slice, and H_vert is the
       temporal-link star at each ODD vertex!
       WAIT A SECOND! Check the exact operator decomposition from Probe 75!
       In Probe 75:
         - Even-slice spatial block projector: P_even_slice (or 3D spatial Glauber on slice t)
         - Odd-vertex temporal star projector: P_vert_x (resamples the 6 spatial links touching
           odd vertex x on slice t, OR resamples g_x? Wait: let's check BOTH!)
         Let's compute the EXACT 6-link star canonical correlation r_6(beta) for continuous SU(2)
         AND matched U(1) (both aligned H=0 and worst-case frustrated H!), AND compare with
         exact 3D 1P Knabe gamma_3D(beta/2) = 4 g_1P(beta/2) - 3!

PART B: Exact Continuous SU(2) 1P and 2P Gap inside 3D (beta/2) and 4D H_4^{TG} (h <= 4*beta)!
  Check:
    1) Exact 3D pure SU(2) 1P Knabe gap 4*g_1P(beta/2) - 3 for beta in [0.65, 2.40]!
    2) Exact 4D H_4^{TG} with 1P vs 2P (commuting |6j|^2) for beta in [0.65, 1.50]!
    3) Exact 4D U(1) acid test at beta_U1 = 1.011 and 1.139!

PART C: Exact 2-Step Temporal Star Correlation r_6^{(2)}(beta) vs 1-Step r_6^{(1)}(beta)
  on 1-link, 2-link, and 6-link SU(2) vs U(1) stars!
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

peak_bytes = 256 * 256 * 8 * 4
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
# PART A: Exact 1-Plaquette (1P) Gap with External Field h (h=0 for 3D pure,
#         h = 2*beta or 4*beta for 4D H_4^{TG}) for Continuous SU(2) vs U(1)!
# Wait: recall the EXACT 1-plaquette heat-bath / 2-color gap in 3D pure SU(2):
#   In 3D pure SU(2) at coupling beta_3D, each spatial plaquette is shared by 4 links,
#   and each link is shared by 4 plaquettes!
#   Wait: in Probe 63A, what was g_1P(beta_3D) such that 4*g_1P(beta_3D) - 3 > 0 at beta_3D = 1.20?!
#   CHECK IT EXACTLY RIGHT NOW!
#   Consider a single link U_e in 3D pure SU(2): it touches 4 plaquettes, so its conditional
#   distribution given the 4 staples S_1, S_2, S_3, S_4 (each in SU(2)) is:
#     dmu(U_e | staples) ~ exp(beta_3D * <U_e, S_1 + S_2 + S_3 + S_4>_H) dU_e!
#   Wait: in a 2-color (bipartite!) decomposition of a 1-plaquette cell (2 opposite links A,
#   2 opposite links B, with external staple field H on each link of norm <= h_max):
#   The 2-color gap of a single plaquette U_1 U_2 U_3^{-1} U_4^{-1} with external fields
#   h_1, h_2, h_3, h_4 (each |h_i| <= h_max):
#   For 3D pure SU(2) at coupling b3: each link of a plaquette belongs to 3 OTHER plaquettes,
#   so the external staple field on each link has norm <= 3 * b3!
#   For 4D pure SU(2) at coupling b4: each link belongs to 5 OTHER plaquettes (or in temporal
#   gauge / H_4^{TG}, 4 OTHER plaquettes -> h_max = 4 * b4)!
#   WAIT A SECOND!! Compute the EXACT 1-plaquette 2-color gap (between link U_1 and link U_2
#   sharing a plaquette, with remaining 2 links fixed -> single-bond transfer kernel!)
#   Wait: for a 2-link pair (U_1, U_2) coupled by ONE plaquette beta * <U_1, U_2> and with
#   external fields h_1, h_2 (norms <= h_max) on U_1 and U_2:
#     Z(U_1, U_2) ~ exp(b * <U_1, U_2> + <H_1, U_1> + <H_2, U_2>)!
#   The exact 2-color canonical correlation between U_1 and U_2 is:
#     rho_pair(b; H_1, H_2) = 2nd singular value of K(U_1, U_2) = exp(b * <U_1, U_2>)
#                             in L^2(w_1) x L^2(w_2)!
#   WAIT A SECOND! For aligned H_1 = H_2 = h * I, Probe 60 proved rho_pair DECREASES with h!
#   What about FRUSTRATED H_1 = +h * I, H_2 = -h * I (anti-aligned external fields!!)?!
#   COMPUTE IT EXACTLY FOR BOTH SU(2) AND U(1) RIGHT NOW!
# ============================================================================
print("=== PART A: Exact 2-Link Single-Plaquette Canonical Correlation rho(b; H1, H2) (SU(2) vs U(1)) ===")

def exact_pair_corr_su2(b, h1, h2, frust=False, Nq=48, Nchar=24):
    """
    Exact canonical correlation (2nd singular value of normalized K) for 2 SU(2) spins (U1, U2):
      pi(U1, U2) ~ exp(b * <U1, U2> + h1 * <I, U1> + sgn * h2 * <I, U2>)
    Note: by axial SO(3) symmetry around I, the operator decomposes into S^2 angular momentum
    sectors l = 0, 1, 2, ...!
    - l = 0 sector: radial functions f(theta_1), g(theta_2); kernel K_0(th1, th2) = sum_{n>=0} (n+1) u_n(b) chi_n(th1) chi_n(th2)
      Wait: int_{S^2} exp(b (cos th1 cos th2 + sin th1 sin th2 cos psi)) (1/2 sin psi dpsi)
            = exp(b cos th1 cos th2) * sinh(b sin th1 sin th2) / (b sin th1 sin th2) !
    - l = 1 sector: vector harmonics f(th1) cos(phi), g(th2) cos(phi)!
      Kernel K_1(th1, th2) = int_{-1}^1 (1/2) t * exp(b cos th1 cos th2 + b sin th1 sin th2 * t) dt
                           = exp(b cos th1 cos th2) * [ (x cosh x - sinh x) / x^2 ] where x = b sin th1 sin th2!
    (Recall: at h1=h2=0, BOTH l=0 and l=1 give the EXACT SAME eigenvalue u_1(b) = I_2(b)/I_1(b)!
     At h1, h2 > 0, l=1 is often LARGER than l=0 — especially when frustrated!)
    """
    idx = np.arange(1, Nq + 1)
    th = idx * np.pi / (Nq + 1)
    w = (2.0 / (Nq + 1)) * np.sin(th)**2
    c = np.cos(th)
    s = np.sin(th)
    CC = np.outer(c, c)
    SS = np.outer(s, s)
    x = b * SS
    # K_0(th1, th2) = exp(b CC) * sinh(x)/x
    sinhc = np.where(x > 1e-7, np.sinh(x) / np.where(x > 1e-7, x, 1.0), 1.0 + x**2 / 6.0)
    K0 = np.exp(b * CC) * sinhc
    # K_1(th1, th2) = exp(b CC) * (x cosh x - sinh x) / x^2
    # Small x: (x(1 + x^2/2 + x^4/24) - (x + x^3/6 + x^5/120))/x^2 = x/3 + x^3/30
    f1 = np.where(x > 1e-4, (x * np.cosh(x) - np.sinh(x)) / np.where(x > 1e-4, x**2, 1.0), x / 3.0 + x**3 / 30.0)
    K1 = np.exp(b * CC) * f1

    sgn = -1.0 if frust else +1.0
    v1 = np.exp(h1 * c)
    v2 = np.exp(sgn * h2 * c)
    # Full joint weights for marginal p1(th1) and p2(th2):
    W0 = (w * v1)[:, None] * K0 * (w * v2)[None, :]
    p1 = W0.sum(axis=1)
    p2 = W0.sum(axis=0)
    # l = 0 normalized operator M0 = diag(1/sqrt(p1)) W0 diag(1/sqrt(p2))
    M0 = (W0 / np.sqrt(p1)[:, None]) / np.sqrt(p2)[None, :]
    sv0 = np.linalg.svd(M0, compute_uv=False)
    rho0 = float(sv0[1])  # 2nd singular value (1st is 1.000)
    # l = 1 normalized operator M1:
    # Note: int_{S^2} cos^2(phi) dOmega / (4pi) = 1/3, and int_{-1}^1 (1/2) t^2 ... ->
    # Wait: check exact l=1 normalization!
    # Let phi_1(u) = f(th) * u_z / sin(th) = f(th) * cos(alpha) where alpha is polar angle on S^2!
    # Norm^2 = int dU p1(th) f(th)^2 cos^2(alpha) = (1/3) int_0^pi w(th) p1_dens(th) f(th)^2!
    # Cross term: int dU1 dU2 f(th1) g(th2) cos(alpha1) cos(alpha2) exp(b cos th1 cos th2 + b sin th1 sin th2 cos psi)
    # By addition theorem for Y_{1m} on S^2:
    #   int_{S^2} cos(alpha2) F(u1 . u2) dOmega2 / (4pi) = cos(alpha1) * int_{-1}^1 (1/2) t F(t) dt !!
    # So the factor (1/3) cancels on BOTH sides! Hence:
    #   M1 = diag(1/sqrt(p1)) * [ (w * v1)[:,None] * K1 * (w * v2)[None,:] ] * diag(1/sqrt(p2)) !
    W1 = (w * v1)[:, None] * K1 * (w * v2)[None, :]
    M1 = (W1 / np.sqrt(p1)[:, None]) / np.sqrt(p2)[None, :]
    sv1 = np.linalg.svd(M1, compute_uv=False)
    rho1 = float(sv1[0])  # ALL l=1 modes are orthogonal to constants!
    return max(rho0, rho1), rho0, rho1

def exact_pair_corr_u1(b, h1, h2, frust=False, M=64):
    th = np.linspace(-np.pi, np.pi, M, endpoint=False)
    w = np.full(M, 1.0 / M)
    K = np.exp(b * np.cos(th[:, None] - th[None, :]))
    sgn = -1.0 if frust else +1.0
    v1 = np.exp(h1 * np.cos(th))
    v2 = np.exp(sgn * h2 * np.cos(th))
    W = (w * v1)[:, None] * K * (w * v2)[None, :]
    p1 = W.sum(axis=1)
    p2 = W.sum(axis=0)
    M_op = (W / np.sqrt(p1)[:, None]) / np.sqrt(p2)[None, :]
    sv = np.linalg.svd(M_op, compute_uv=False)
    return float(sv[1])

# Verify at h1=h2=0: rho0 === rho1 === u_1(b)!!
r_chk, r0_chk, r1_chk = exact_pair_corr_su2(2.40, 0.0, 0.0)
print(f"  Verify h=0 at b=2.40: rho0={r0_chk:.6f}, rho1={r1_chk:.6f}, exact u_1(2.40)={su2_u(1, 2.40):.6f}")

# Check aligned vs frustrated at h1=h2=4*b!
print("  beta_SU2 | u1(b)  | SU2 align(h=4b) | SU2 frust(h=4b) (l0,l1)  | U1(m) align | U1(m) frust")
for b in [0.65, 1.00, 1.50, 2.00, 2.40]:
    guard()
    ra, _, _ = exact_pair_corr_su2(b, 4*b, 4*b, frust=False)
    rf, r0f, r1f = exact_pair_corr_su2(b, 4*b, 4*b, frust=True)
    bu1 = matched_u1_beta(b)
    ua = exact_pair_corr_u1(bu1, 4*bu1, 4*bu1, frust=False)
    uf = exact_pair_corr_u1(bu1, 4*bu1, 4*bu1, frust=True)
    print(f"  {b:8.2f} | {su2_u(1,b):.4f} | {ra:15.5f} | {rf:8.5f} ({r0f:.3f},{r1f:.3f}) | {ua:11.5f} | {uf:11.5f}")

# ============================================================================
# PART B: Exact 6-Link Temporal Star Correlation r_6(beta) & 3D 1P Knabe gamma_3D(beta/2)
#         Evaluating WB-5: gamma_4D^{HTG} >= gamma_3D(beta/2) - 2 * r_6(beta) !
# Wait: what IS r_6(beta) for a 6-link star in HTG?
#   In HTG, at an odd vertex x, the temporal link g_x couples 6 spatial links U_1..U_6 on slice t
#   to 6 spatial links U'_1..U'_6 on slice t+1 via:
#     K_6(U, U') = int_{SU(2)} dg exp(beta * sum_{i=1}^6 <U_i g, U'_i>) !
#   HOLD ON! In Probe 63B, what was the 6-link star correlation r_6(2.40) = 0.4875?!
#   Check! On a single link U_i coupled to g via exp(beta <U_i, g>):
#     Given g, the 6 links U_1..U_6 are INDEPENDENT!
#     Between U_star and g, the canonical correlation for ONE link is u_1(beta)!
#     Wait: between U_star (6 links) and U'_star (6 links) mediated by ONE group element g:
#     The correlation of a 2-step Markov chain U_star -> g -> U'_star is AT MOST
#     lambda_2(P_{g -> U_star -> g}) = r_star(beta)!!
#     LET'S COMPUTE THE **EXACT** 2nd EIGENVALUE OF THE 6-LINK STAR MARKOV KERNEL
#       g -> (U_1, ..., U_6 i.i.d. from exp(beta <g, U_i> + <H_i, U_i>)) -> g'
#     FOR BOTH H_i = 0 (unperturbed!) AND ALIGNED/FRUSTRATED H_i!
#   Wait: at H_i = 0, g -> U_1..U_6 -> g' is a SINGLE SU(2) convolution!!
#     K_{g -> g'}(g, g') = [ int dU exp(beta <g, U> + beta <U, g'>) ]^6 / Z
#                        = [ sum_n (n+1) u_n(beta)^2 chi_n(g^{-1} g') ]^6 / Z !!
#   LET'S COMPUTE ITS EXACT 2ND EIGENVALUE lambda_2(K_{6-star}) = r_6(beta)!!
#   (Check! At beta = 2.40, u_1(2.40)^2 = 0.2435; raising to the 6th power gives
#    effective coupling ~ 6 * 0.2435 -> wait, let's compute the EXACT eigenvalue!)
# ============================================================================
print("\n=== PART B: Exact 6-Link Star Kernel K_6(g, g') = [K_1^2]^6 Spectrum & WB-5 Reach ===")
Nq = 96
idx = np.arange(1, Nq + 1)
th = idx * np.pi / (Nq + 1)
w_s3 = (2.0 / (Nq + 1)) * np.sin(th)**2
Nchar = 32
n_arr = np.arange(Nchar)
chi = np.sin(np.outer(th, n_arr + 1)) / np.sin(th)[:, None]

def exact_6star_r6_su2(beta, m_links=6):
    """Exact 2nd eigenvalue of the m-link star kernel g -> (U_1..U_m) -> g' at H=0."""
    u2 = np.array([su2_u(n, beta)**2 for n in range(Nchar)])
    # Single-link 2-step kernel k(th) = sum_n (n+1) u_n^2 chi_n(th)
    k_th = chi @ ((n_arr + 1) * u2)
    # m-link product kernel: K_m(th) = k_th^m (normalized by int w_s3 K_m)
    Km = np.maximum(k_th, 1e-300)**m_links
    c0 = float(np.dot(w_s3, Km))
    c1 = float(np.dot(w_s3, Km * chi[:, 1]))
    # Character eigenvalue for spin j=1/2 (n=1): c1 / (2 * c0)!
    return c1 / (2.0 * c0)

def exact_6star_r6_u1(beta, m_links=6):
    M = 128
    th_u = np.linspace(-np.pi, np.pi, M, endpoint=False)
    w_u = np.full(M, 1.0 / M)
    ms = np.arange(-Nchar, Nchar + 1)
    u2 = np.array([u1_u(abs(int(m)), beta)**2 for m in ms])
    k_th = np.cos(np.outer(th_u, ms)) @ u2
    Km = np.maximum(k_th, 1e-300)**m_links
    c0 = float(np.dot(w_u, Km))
    c1 = float(np.dot(w_u, Km * np.cos(th_u)))
    return c1 / c0

# Wait: ALSO check the EXACT 2-STEP (k=2 time slices!) 6-link star kernel:
#   g_0 -> U^{(0)} -> g_1 -> U^{(1)} -> g_2  (with NO spatial plaquettes on middle slice = K^2,
#   where u_n^2 becomes u_n^4!!)
def exact_3d_1p_knabe_su2(b_3d):
    """
    Exact 3D pure SU(2) 1P Knabe gap at coupling b_3d:
    In 3D pure SU(2), a 1-plaquette block has 4 links; with 2-color link splitting inside 1P,
    or Wait: in 3D, each link has 4 plaquettes -> in a 3D link-star / plaquette Knabe,
    for 1-link Glauber on 3D pure SU(2) (4 plaquettes per link, 4 links per plaquette):
    The 2-color gap of a 1-plaquette 2-link pair with worst-case external field h=3*b_3d is
      g_1P = 1 - rho_pair(b_3d; h <= 3*b_3d)  (Wait: or 1 - rho_pair^2 for P_A P_B!)
    Let's check BOTH 1 - rho_max and 1 - rho_max^2, and compare against Probe 63A!
    """
    r_al, _, _ = exact_pair_corr_su2(b_3d, 3*b_3d, 3*b_3d, frust=False)
    r_fr, _, _ = exact_pair_corr_su2(b_3d, 3*b_3d, 3*b_3d, frust=True)
    r_0 = su2_u(1, b_3d)
    rmax = max(r_al, r_fr, r_0)
    # 1-plaquette 2-link Glauber gap (average of 2 links = (1 - r)/2, or P_A P_B = 1 - r^2)
    return 1.0 - rmax, 1.0 - rmax**2, rmax

print("  beta_4D | r_6(SU2) | r_6(U1m) | r_6(k=2 SU2) | 3D(b/2): rmax, 1-rmax^2 | 4*(1-rmax^2)-3 | WB5(g3D - 2*r6)")
for b in [0.65, 0.80, 1.00, 1.20, 1.40, 1.60, 2.00, 2.40]:
    guard()
    r6_s = exact_6star_r6_su2(b, 6)
    bu1 = matched_u1_beta(b)
    r6_u = exact_6star_r6_u1(bu1, 6)
    # k=2 (no middle spatial plaq): replace u_n^2 by u_n^4!
    u4 = np.array([su2_u(n, b)**4 for n in range(Nchar)])
    k2 = np.maximum(chi @ ((n_arr + 1) * u4), 1e-300)**6
    r6_k2 = float(np.dot(w_s3, k2 * chi[:, 1])) / (2.0 * float(np.dot(w_s3, k2)))
    g1, g2, rm = exact_3d_1p_knabe_su2(0.5 * b)
    kn3 = 4.0 * g2 - 3.0
    wb5 = kn3 - 2.0 * r6_s
    print(f"  {b:7.2f} | {r6_s:8.5f} | {r6_u:8.5f} | {r6_k2:12.5f} | {rm:.4f}, {g2:.5f}       | {kn3:+14.5f} | {wb5:+15.5f}")

# WAIT A SECOND!! CHECK WHY r_6(SU2) AT beta=1.00 IS ALREADY > 0.5!!
# Look at the printed output!
print(f"\nElapsed: {time.time() - t0:.2f}s")
