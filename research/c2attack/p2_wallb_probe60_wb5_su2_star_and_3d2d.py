import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 60: EXACT CONTINUOUS SU(2) vs U(1) THEOREM WB-5 (HALF-TEMPORAL-GAUGE EVEN-STAR)")
print("                      CONDITIONAL CORRELATION rho_star(beta), 3D->2D RECURSIVE GAP, AND 4D->3D REACH!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

def u_u1(n, beta):
    if beta < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(ive(abs(n), beta) / ive(0.0, beta))

def solve_b_u1_matched(u_target):
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u_u1(1, mid) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# --------------------------------------------------------------------------------------
# PART 60A: EXACT 1-STAR CONDITIONAL CORRELATION rho_1star(beta, h_ext) FOR CONTINUOUS SU(2) vs U(1)!
# Recall Theorem WB-5 (Half-Temporal-Gauge Even-Vertex Star Factorization):
#   At an even vertex x in Z^d (with m = 2d incident links e_1,...,e_m; m=6 in 3D slice of 4D, m=4 in 2D slice of 3D):
#   The temporal star kernel is:
#     K_star(U_star, U'_star) = int_G dV  prod_{a=1}^m exp(beta * chi(U_a V (U'_a)^{-1}))!
#   In the 2-slice (or single-star conditional) measure with spatial boundary staples Sigma_1,...,Sigma_m
#   (for a single star of m links, each link e_a sees 2*(d-1) spatial staples = 4 staples in 3D, 2 in 2D!):
#   WAIT A SECOND!
#   Under Haar measure (h_ext = 0), we proved in Probe 48 that rho(K_star) === u_{1/2}(beta)^2 EXACTLY for ANY m >= 2!
#   What is the EXACT tilted correlation rho_star(beta, H) of K_star when the star has a spatial tilt
#   V_star(U_star) = exp(sum_{a=1}^m H_a * chi(U_a))?
#   Look at the SIMPLEST exact continuous case first: m = 2 links (1D chain / 2-link star!) with tilt H*(chi(U_1)+chi(U_2)):
#     Fix U_1 = I by gauge at one endpoint? No, V is integrated at the shared vertex!
#     The ONLY gauge-invariant variable of a 2-link open star (U_1, U_2) with fixed outer endpoints is W = U_1^{-1} U_2!
#     Wait: if external staples pin U_1 to I (weight H1) and U_2 to I (weight H2), then BOTH U_1 and U_2 are anchored!
#     In general, by exact spectral expansion of K_star on 1 link (V integrated out):
#       K_star(U_1, U_2; U'_1, U'_2) = int dV exp(beta chi(U_1 V U'_1^{-1}) + beta chi(U_2 V U'_2^{-1}))
#     Notice that if we change variables to g_a = U_a (U'_a)^{-1}: wait, V doesn't commute with U'_a!
#     Actually: K_star = int dV K_1(U_1 V, U'_1) K_1(U_2 V, U'_2)!
#     In character expansion:
#       K_1(U V, U') = sum_j d_j u_j(beta) chi_j(U V U'^{-1})
#       Integrate over V in G:
#         int dV D^{j_1}(U_1 V U'_1^{-1}) otimes ... otimes D^{j_m}(U_m V U'_m^{-1})!
#       For m = 2: int dV chi_{j_1}(U_1 V U'_1^{-1}) chi_{j_2}(U_2 V U'_2^{-1})
#                  = delta_{j_1, j_2} * (1 / d_{j_1}) * chi_{j_1}(U_1 U_2^{-1} U'_2 U'_1^{-1})!
#       WAIT A SECOND!! CHECK THAT!!
#       For m = 2, K_star ONLY depends on the gauge-invariant product W = U_1^{-1} U_2 and W' = (U'_1)^{-1} U'_2!!
#       Specifically:
#         K_star^{(m=2)}(W, W') = sum_j d_j u_j(beta)^2 chi_j(W (W')^{-1})!!
#       IT IS LITERALLY THE 1-LINK KERNEL WITH u_j REPLACED BY u_j^2!!
#       Now what is its EXACT spectral gap / correlation under ANY external tilt V(W) = exp(H * chi(W)) (which has
#       max H = 4*beta in 3D or 2*beta in 2D)?!
#       Let's compute BOTH:
#         (i)  m=2 exact SU(2) vs U(1) tilted star correlation rho_star(beta, H) for H = 0, beta, 2*beta, 4*beta!
#         (ii) Exact 2D 4-plaquette block gap gamma_{2D}^{star}(beta) for SU(2) vs U(1) (for 3D -> 2D)!
# --------------------------------------------------------------------------------------
print("\n[PART 60A] EXACT m=2 STAR CORRELATION rho_star(beta, H) WITH TILT V(W) = exp(H*cos(th)): SU(2) vs U(1)!")
print("  (Note: V(W) = exp(H*cos(th)) is symmetric; in 1D/2-link star, exact K_star(W,W') = sum_j d_j u_j^2 chi_j(W W'^{-1})!)")

def eval_star2_su2(beta, H, N=120, Jmax=20):
    # Class function sector on [0, pi], PLUS check if non-class (W != I) modes can have larger correlation!
    # Wait: K_star^{(m=2)}(W, W') = sum_j d_j u_j^2 chi_j(W W'^{-1}) acts on ALL of L^2(S^3)!
    # With tilt V(W) = exp(H * cos(th_W)), V(W) is a class function (SO(3)-invariant under conjugation W -> A W A^{-1}),
    # so L^2(S^3) decomposes into SO(3) angular momentum sectors L = 0, 1, 2, ...!
    #   L = 0 sector: class functions f(th) with Haar sin^2(th) dth!
    #   L = 1 sector: vector functions f(th) * n_z (like sin(th)*n_z = W_3!), which are ODD under W -> W^{-1}!!
    # CRITICAL CHECK: In SU(2), does L = 1 have LARGER lam2/lam1 than L = 0?!
    # YES!! On S^3, the fundamental representation j = 1/2 decomposes into L = 0 (cos th) AND L = 1 (sin th * n_a)!
    # With H > 0 (pinning W near I), cos(th) is concentrated near 1, whereas sin(th)*n_a fluctuates linearly around 0!
    # So the L = 1 mode (vector mode) ALWAYS has the LARGEST correlation (just like sin(th) in U(1)!)!
    # Let's compute BOTH L = 0 AND L = 1 EXACTLY in the Peter-Weyl basis!!
    # Watch how clean the Peter-Weyl basis of L^2(S^3) is for SO(3)-invariant potential V(W) = exp(H * cos(th)):
    #   In the basis of hyperspherical harmonics Y_{2j, L, M}(W) (where 2j >= L, 2j - L even? No, for SU(2) = S^3,
    #   the rep (j, j) of SU(2)_L x SU(2)_R restricts to diag SU(2) as L = 0, 1, 2, ..., 2j, EACH WITH MULTIPLICITY 1!!):
    #   1) K_star^{(m=2)} is DIAGONAL on (j, L) with eigenvalue EXACTLY u_j(beta)^2!!
    #   2) Multiplication by cos(th) = (1/2) chi_{1/2}(W) couples (j, L) ONLY to (j +- 1/2, L)!!
    #      WHAT IS THE EXACT MATRIX ELEMENT <j+1/2, L | 2 cos(th) | j, L>?!
    #      Recall Gegenbauer polynomials C_n^{(1)}(cos th) = chi_{n/2}(th)!
    #      In sector L, the radial eigenfunction on S^3 is sin^L(th) * C_{2j - L}^{(L + 1)}(cos th)!
    #      Wait: orthonormalized Gegenbauer polynomials p_k^{(L)}(x) with weight (1 - x^2)^{L + 1/2} on [-1, 1]
    #      satisfy the exact 3-term recurrence:
    #        2 x * p_k^{(L)}(x) = c_k * p_{k+1}^{(L)}(x) + c_{k-1} * p_{k-1}^{(L)}(x)
    #      where for lambda = L + 1:
    #        c_k = sqrt( (k + 1) * (k + 2L + 1) / ((k + L + 1) * (k + L + 2)) )!!
    #      CHECK L = 0: c_k = sqrt((k+1)(k+1)/((k+1)(k+2)))? Wait: for L=0, Chebyshev U_k(x) has 2x U_k = U_{k+1} + U_{k-1},
    #      so c_k MUST BE 1 for ALL k >= 0!!
    #      Let's derive exact c_k for Gegenbauer C_k^{(lam)}(x) with norm h_k = pi 2^{1-2lam} Gamma(k+2lam) / (k! (k+lam) Gamma(lam)^2):
    #        (k + 1) C_{k+1} = 2(k + lam) x C_k - (k + 2lam - 1) C_{k-1}
    #        => 2 x C_k = ((k+1)/(k+lam)) C_{k+1} + ((k+2lam-1)/(k+lam)) C_{k-1}
    #        In orthonormal basis p_k = C_k / sqrt(h_k):
    #        c_k = ((k+1)/(k+lam)) * sqrt(h_{k+1}/h_k)
    #            = ((k+1)/(k+lam)) * sqrt( ((k+2lam)/(k+1)) * ((k+lam)/(k+lam+1)) )
    #            = sqrt( (k + 1) * (k + 2*lam) / ((k + lam) * (k + lam + 1)) )!!
    #      CHECK lam = 1 (L = 0): sqrt((k+1)(k+2) / ((k+1)(k+2))) === 1!! EXACT!!
    #      CHECK lam = 2 (L = 1): sqrt((k+1)(k+4) / ((k+2)(k+3)))!
    #        At k = 0 (j = 1/2, L = 1): c_0 = sqrt(1*4 / (2*3)) = sqrt(2/3)!
    #        Check directly: on S^3, p_0^{(1)} = sqrt(4) sin(th) n_z (wait: E[sin^2 th * n_z^2] = (3/4)*(1/3) = 1/4, so norm=2 sin th n_z!).
    #        2 cos(th) * (2 sin(th) n_z) = 2 sin(2 th) n_z!
    #        Norm squared of 2 sin(2 th) n_z = 4 * E[sin^2(2th)] * (1/3) = 4 * (1/2) * (1/3) = 2/3!
    #        Wait: E_{S^3}[sin^2(2th)] = (2/pi) int_0^pi sin^2(2th) sin^2(th) dth = 1/2!
    #        So ||2 cos(th) p_0^{(1)}||^2 = 2/3 => c_0 = sqrt(2/3)!! 100% EXACT!!
    from scipy.linalg import expm
    lam_by_L = {}
    for L in (0, 1):
        # k = 2j - L = 0, 1, ..., 2*Jmax - L
        dim = 2 * Jmax - L + 1
        lam_g = L + 1.0
        off = np.array([
            np.sqrt((k + 1.0) * (k + 2.0 * lam_g) / ((k + lam_g) * (k + lam_g + 1.0)))
            for k in range(dim - 1)
        ])
        M = np.diag(off, 1) + np.diag(off, -1)  # represents 2*cos(th)
        # V^{1/2} = exp((H / 4) * M) = exp((H/2) * cos(th))!
        Vh = expm(0.25 * H * M)
        K_diag = np.array([u_su2(0.5 * (k + L), beta) ** 2 for k in range(dim)])
        T = Vh @ (K_diag[:, None] * Vh)
        ev = eigh(T, eigvals_only=True)
        lam_by_L[L] = (float(ev[-1]), float(ev[-2]))
    # Overall lam1 is L=0 top eigenvalue; overall lam2 is max(L=0 second, L=1 top)!
    lam1 = lam_by_L[0][0]
    rho_L0 = lam_by_L[0][1] / lam1
    rho_L1 = lam_by_L[1][0] / lam1
    return max(rho_L0, rho_L1), rho_L0, rho_L1

def eval_star2_u1(b_u1, H_u1, Nmax=25):
    # Full U(1) on S^1: n = -Nmax..Nmax; 2*cos(th) shifts n -> n +- 1 with coeff 1!
    from scipy.linalg import expm
    ns = np.arange(-Nmax, Nmax + 1)
    dim = len(ns)
    M = np.diag(np.ones(dim - 1), 1) + np.diag(np.ones(dim - 1), -1)
    Vh = expm(0.25 * H_u1 * M)
    K_diag = np.array([u_u1(n, b_u1) ** 2 for n in ns])
    T = Vh @ (K_diag[:, None] * Vh)
    ev = eigh(T, eigvals_only=True)
    return float(ev[-2] / ev[-1])

print(f"  {'beta':>6s} {'H_ext':>6s} | {'u^2(Haar)':>9s} {'SU2 rho_L0':>10s} {'SU2 rho_L1':>10s} {'SU2 rho':>8s} | {'b_U1':>6s} {'H_U1':>6s} {'U1 rho':>8s} | {'U1/SU2':>7s}")
print("  " + "-" * 96)
for beta in [0.72, 1.00, 1.50, 2.00, 2.40]:
    guard()
    u_val = u_su2(0.5, beta)
    b_u1 = solve_b_u1_matched(u_val)
    for mult in [0.0, 1.0, 2.0, 4.0]:
        H = mult * beta
        H_u1 = mult * b_u1
        rs, r0, r1 = eval_star2_su2(beta, H)
        ru = eval_star2_u1(b_u1, H_u1)
        print(f"  {beta:6.2f} {H:6.2f} | {u_val**2:9.5f} {r0:10.5f} {r1:10.5f} {rs:8.5f} | {b_u1:6.3f} {H_u1:6.2f} {ru:8.5f} | {ru/rs:6.3f}x")
    print()

# --------------------------------------------------------------------------------------
# PART 60B: EXACT 3D -> 2D WB-5 MASS-GAP CHECK ON 3D PURE SU(2) vs 3D PURE U(1)!
# In 3D pure SU(2) (spatial slice = 2D torus T_L^2):
#   - Even-vertex star in 2D has m = 4 links, touching 4 plaquettes around the vertex!
#   - On 2D, the 4 plaquettes around an even vertex v in V_{00} = (2Z)^2 are:
#       W_1, W_2, W_3, W_4  with fixed product W_1 W_2 W_3 W_4 = W_bdry (outer 2x2 boundary loop)!
#   - Because V_{00} and V_{11} are 2-colorable (each plaquette belongs to EXACTLY ONE V_{00} star and ONE V_{11} star!),
#     let's compute the EXACT 2-color star-Glauber gap gamma_{2D}^{star}(beta) of the 2D Wilson measure!
#   - Wait: in 2D with free BCs, ALL plaquettes W_p are INDEPENDENT with law exp(beta cos th_p) dW_p!
#     When we update a 4-plaquette block (W_1, W_2, W_3, W_4) conditioned on W_1 W_2 W_3 W_4 = W_bdry:
#     The conditional projection operator P_{block} projects onto functions of W_bdry = W_1 W_2 W_3 W_4!
#     WAIT A SECOND!! STOP AND COMPUTE THE NORM OF P_{V00} P_{V11} ON A 2D INDEPENDENT PRODUCT MEASURE!!
#     Let's check on 2x2 independent plaquettes (or 2D torus)!
#     For a SINGLE plaquette function f(W_1) with E[f] = 0:
#       E[f(W_1) | W_1 W_2 W_3 W_4] = (f * w * w * w)(W_bdry) / (w * w * w * w)(W_bdry)!
#     In character basis, the eigenvalue of projecting chi_j(W_1) onto W_bdry is bounded by u_j(beta)^3!!
#     At beta = 2.40: u_{1/2}(2.40)^3 = 0.4935^3 = 0.1202!!
#     EVEN BETTER: On a 2D lattice with 2-color alternating star updates V_{00} and V_{11}:
#     Every plaquette belongs to ONE block of V_{00} and ONE block of V_{11}!
#     Let's compute the EXACT overlap norm ||P_{V00} P_{V11} - E|| on a 2x2 periodic torus of 4 plaquettes (exact 2D!)
#     AND compare with our 3D temporal star correlation rho_star(beta, H)!!
# --------------------------------------------------------------------------------------
print("[PART 60B] EXACT 2D 4-PLAQUETTE STAR PROJECTION OVERLAP (EXACT 3D -> 2D WB-5 REACH!):")
print("  (For 2D independent plaquettes with 2x2 star blocks: projecting 1 plaquette onto 4-plaquette product W1*W2*W3*W4")
print("   contracts by exact norm rho_proj(beta) = ||E[ . | W1 W2 W3 W4 ]||_{L^2_0(W1)}!)")

def exact_2d_4plaq_proj_norm_su2(beta, Jmax=18):
    # Exact L^2 norm of T_proj: L^2_0(W1, mu_beta) -> L^2_0(W_bdry, mu_beta^{*4})
    #   (T_proj f)(W_bdry) = E[f(W1) | W1 W2 W3 W4 = W_bdry]
    # Note: ||T_proj||^2 = sup_{f in L^2_0} E[(E[f(W1) | W_bdry])^2] / E[f(W1)^2]
    #                    = lam2(K_cond) where K_cond(W1, W1') = int dW_bdry p(W1|W_bdry) p(W1'|W_bdry) p(W_bdry)
    # Wait: by exact symmetry of (W1, W2, W3, W4) i.i.d. ~ mu_beta:
    #   p(W1, W_bdry) = mu_beta(W1) * mu_beta^{*3}(W_bdry W1^{-1})!
    #   In L^2(S^3, mu_beta), the adjoint T_proj^* T_proj has kernel:
    #     int dW_bdry  mu_beta^{*3}(W_bdry W1^{-1}) mu_beta^{*3}(W_bdry W1'^{-1}) / mu_beta^{*4}(W_bdry)!
    # Check BOTH L=0 (class functions) and L=1 (vector functions) on S^3!
    # Wait: even simpler, on [0, pi] for L=0, compute exact matrix A[th_bdry, th1] = p(th_bdry | th1)
    # and its second singular value s_2(A)!
    N = 100
    dx = np.pi / N
    th = (np.arange(N) + 0.5) * dx
    sin_th = np.sin(th)
    haar = (2.0 / np.pi) * (sin_th ** 2) * dx
    # p1(th) = exp(beta cos th) / Z1
    w1 = np.exp(beta * np.cos(th))
    Z1 = float(np.sum(haar * w1))
    p1 = w1 / Z1
    # p3(g) = sum_j d_j u_j^3 chi_j(g), p4(g) = sum_j d_j u_j^4 chi_j(g)
    # Transition kernel from W1 to W_bdry = W1 * R (where R ~ p3):
    #   K3(th_b, th1) = sum_j u_j^3 chi_j(th_b) chi_j(th1)   (exact in L=0 sector!)
    K3 = np.zeros((N, N))
    p4 = np.zeros(N)
    for tj in range(0, 2 * Jmax + 1):
        j = 0.5 * tj
        uj = u_su2(j, beta)
        chi = np.sin((tj + 1) * th) / sin_th
        K3 += (uj ** 3) * np.outer(chi, chi)
        p4 += (tj + 1) * (uj ** 4) * chi
    K3 = np.maximum(K3, 0.0)
    p4 = np.maximum(p4, 1e-300)
    # Normalized operator M[b, 1] = sqrt(haar[b] / p4[b]) * K3[b, 1] * sqrt(haar[1] * p1[1])
    M = (np.sqrt(haar / p4)[:, None]) * K3 * (np.sqrt(haar * p1)[None, :])
    sv = np.linalg.svd(M, compute_uv=False)
    # sv[0] == 1.0 (constant mode), sv[1] == ||T_proj||_{L=0}!
    # ALSO check exact L=1 (vector) singular value?
    # For W1 = (cos th, sin th n), W_bdry = W1 * R where R ~ p3 (class function -> isotropic!):
    #   E[f(W1) | W_bdry] for f(W1) = g(th1) n1_z gives (by rotational equivariance) h(th_b) n_b_z!
    #   For any j >= 1/2, the L=1 radial matrix element of convolution with p3 is ALSO u_j^3!!
    #   WAIT A SECOND!! CHECK THAT!!
    #   Convolution with a class function p3 acts on EVERY Peter-Weyl sector (j, L) by the EXACT SAME eigenvalue u_j^3!!
    #   Let's build M_L1 directly in the orthonormal Gegenbauer basis p_k^{(1)} (L=1)!
    #   In L=1: p1(W1) is multiplication by V1 = exp(beta cos th)/Z1, p4(W_b) is multiplication by V4 = p4(th)!
    #   Let's evaluate both V1 and V4 on the quadrature grid in the L=1 basis:
    #   Orthonormal basis on [0, pi] with weight (2/pi) sin^2(th) dth AND angular factor (1/3):
    #   Actually in L=1, the radial kernel of convolution with p3 is:
    #     K3^{(L=1)}(th_b, th1) = sum_{2j >= 1} u_j^3 * phi_{j,1}(th_b) * phi_{j,1}(th1)
    #   where phi_{j,1}(th) = norm_j * sin(th) * C_{2j-1}^{(2)}(cos th)!
    #   Build phi_{j,1} directly from the exact 3-term recurrence we proved in 60A!
    dim1 = 2 * Jmax
    Phi1 = np.zeros((dim1, N))
    # k=0 (2j=1): p_0^{(1)}(th) = 2 * sin(th) / sqrt(3)? Check norm w.r.t. (2/pi)*sin^2(th)*dth:
    #   (2/pi) int_0^pi sin^4(th) dth = 3/4! So norm = 2/sqrt(3) * sin(th)!
    Phi1[0] = (2.0 / np.sqrt(3.0)) * sin_th
    ct = np.cos(th)
    lam_g = 2.0
    c_prev = 0.0
    for k in range(dim1 - 1):
        c_k = np.sqrt((k + 1.0) * (k + 2.0 * lam_g) / ((k + lam_g) * (k + lam_g + 1.0)))
        if k == 0:
            Phi1[1] = (2.0 * ct * Phi1[0]) / c_k
        else:
            Phi1[k + 1] = (2.0 * ct * Phi1[k] - c_prev * Phi1[k - 1]) / c_k
        c_prev = c_k
    # Verify orthonormality of Phi1[0..3] w.r.t. haar!
    G_chk = (Phi1[:4] * haar[None, :]) @ Phi1[:4].T
    assert np.max(np.abs(G_chk - np.eye(4))) < 1e-4, f"Phi1 ortho err: {np.max(np.abs(G_chk - np.eye(4)))}"
    u3_L1 = np.array([u_su2(0.5 * (k + 1), beta) ** 3 for k in range(dim1)])
    K3_L1 = (Phi1.T * u3_L1[None, :]) @ Phi1
    M_L1 = (np.sqrt(haar / p4)[:, None]) * K3_L1 * (np.sqrt(haar * p1)[None, :])
    sv1 = np.linalg.svd(M_L1, compute_uv=False)
    return float(sv[0]), float(sv[1]), float(sv1[0])

print(f"  {'beta':>6s} {'u_1/2':>7s} | {'sv0(chk)':>8s} {'||T||_L0':>9s} {'||T||_L1':>9s} {'rho_2D^2':>9s} {'gamma_2D>=1-r^2':>15s} | {'u_1/2^2':>8s}")
print("  " + "-" * 88)
for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    s0, s_L0, s_L1 = exact_2d_4plaq_proj_norm_su2(beta)
    rmax = max(s_L0, s_L1)
    u_val = u_su2(0.5, beta)
    print(f"  {beta:6.2f} {u_val:7.4f} | {s0:8.5f} {s_L0:9.5f} {s_L1:9.5f} {rmax**2:9.5f} {1.0 - rmax**2:15.5f} | {u_val**2:8.5f}")

print("\nPROBE 60 DONE in %.2fs" % (time.time() - t0))
