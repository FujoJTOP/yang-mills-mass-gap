import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh, solve

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 64: THEOREM WB-8 — EXACT GAUGE-COVARIANT L^2 GRADIENT BELLMAN CONTRACTION Theta_2^GI(U)!")
print("  64A: Exact 1-link Witten Laplacian Theta_2(beta) on S^3 (SU(2)) vs S^1 (U(1)): exact 1 - 2/beta vs 1 - O(1/b^2)!")
print("  64B: Exact 1-Plaquette (1P) continuous SU(2) vs U(1) Theta_2^GI(U) vs lam2/lam1 across beta in [0.65, 5.00]!")
print("  64C: Exact 1-link S^3 vs S^1 WITH external spatial field H_ext (checks worst-case U in P_{u*}(U, dU')!)")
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
# PART 64A: EXACT 1-LINK WITTEN LAPLACIAN L_beta ON S^3 vs S^1!
# Consider K_1(g, h) propto exp(beta * <g, h>) on S^3 (unit sphere in R^4) vs S^1 (unit circle in R^2).
# At g = e_0 = (1, 0, 0, 0), perturb g(t) = (cos t, sin t, 0, 0) (unit speed on S^3!).
# Then d/dt|_{t=0} (beta * <g(t), h>) = beta * h_1 = beta * sin(th) * n_1!
# So:
#   Theta_2(beta)^2 = beta^2 * < h_1, L_beta^{-1} h_1 >_{nu_beta}
# where L_beta is the exact self-adjoint Witten Laplacian of d nu_beta(h) propto exp(beta * h_0) dh:
#   < f, L_beta f >_{nu_beta} = E_{nu_beta}[ ||grad_{S^3} f||^2 ]!
# Note: h_1 = sin(th) * n_1 lies purely in the SO(3) L = 1 angular momentum sector of L^2(S^3)!
# Wait: for ANY function f(th, n) = r(th) * n_1 in the L = 1 sector of S^3:
#   ||grad_{S^3} f||^2 = (r'(th))^2 * n_1^2 + (r(th)^2 / sin^2(th)) * ||grad_{S^2} n_1||^2
#   Averaging over n in S^2 (E[n_1^2] = 1/3, E[||grad_{S^2} n_1||^2] = 2/3):
#   E_{S^2}[ ||grad_{S^3} f||^2 ] = (1/3) * ( (r'(th))^2 + 2 * r(th)^2 / sin^2(th) )!
#   And E_{S^2}[ f^2 ] = (1/3) * r(th)^2!
#   So the exact radial Dirichlet form on [0, pi] with measure w(th) dth = Z^{-1} exp(beta cos th) sin^2(th) dth is:
#     E(r) = int_0^pi ( (r')^2 + 2 r^2 / sin^2(th) ) w(th) dth!
#   CHECK ON r(th) = sin(th) (i.e. f = h_1):
#     (r')^2 + 2 r^2 / sin^2(th) = cos^2(th) + 2 = 3 - sin^2(th)!
#     Wait: ||grad_{S^3} h_1||^2 = 1 - h_1^2 = 1 - sin^2(th) n_1^2!
#     Average over S^2: E[1 - sin^2(th) n_1^2] = 1 - (1/3) sin^2(th) = (1/3) * (3 - sin^2(th))!!
#     EXACT MATCH!!
#   And in our exact orthonormal Gegenbauer basis Phi_k^{(L=1)}(th) (k = 0, 1, ..., K-1):
#     At beta = 0 (Haar): -Delta_{S^3} Phi_k^{(1)} = (2j)(2j+2) Phi_k^{(1)} = (k+1)(k+3) Phi_k^{(1)}!!
#     CHECK k = 0 (2j = 1, h_1): (1)*(3) = 3! Exact eigenvalue of -Delta_{S^3} on linear coords is d = 3!!
#   Let's discretize directly with high-order finite-element / finite-difference on [0, pi] (N = 200)
#   to compute the EXACT <h_1, L_beta^{-1} h_1> on S^3 (and on S^1) to 8+ digits!
# --------------------------------------------------------------------------------------
def exact_1link_theta2_s3(beta, N=200):
    # Finite-element / midpoint discretization of radial L=1 Dirichlet form on [0, pi]
    # Nodes th_i = (i + 0.5) * dx, i = 0..N-1
    # Note: r(0) = r(pi) = 0 automatically in L=1 (since r(th) ~ sin(th))!
    dx = np.pi / N
    th = (np.arange(N) + 0.5) * dx
    logw = beta * np.cos(th)
    w = (np.sin(th) ** 2) * np.exp(logw - np.max(logw))
    w /= np.sum(w)  # sum(w) == 1 (normalized probability weights, dx absorbed!)
    # Wait: for Dirichlet form int (r'^2 + 2 r^2/sin^2) w dth / int w dth:
    # Edge weights at midpoints th_{i+1/2} = (i + 1) * dx for i = 0..N-2:
    th_mid = (np.arange(1, N)) * dx
    w_mid = (np.sin(th_mid) ** 2) * np.exp(beta * np.cos(th_mid) - np.max(logw))
    # Normalize w_mid by the SAME Z = sum((sin^2)*exp(logw-max))!
    Z = float(np.sum((np.sin(th) ** 2) * np.exp(logw - np.max(logw))))
    w_mid /= Z
    # Build symmetric positive-definite Dirichlet matrix A such that r^T A r = E(r):
    A = np.diag(w * (2.0 / (np.sin(th) ** 2)))
    # Boundary terms at th=0 and th=pi: w_mid(0) = 0, w_mid(pi) = 0 (since sin^2(0)=sin^2(pi)=0!)
    # Interior derivative terms: w_mid[i] * ((r[i+1] - r[i])/dx)^2
    c_edge = w_mid / (dx * dx)
    for i in range(N - 1):
        A[i, i] += c_edge[i]
        A[i + 1, i + 1] += c_edge[i]
        A[i, i + 1] -= c_edge[i]
        A[i + 1, i] -= c_edge[i]
    # RHS vector for <f, h_1> = (1/3) sum_i w_i r_i sin(th_i) -> in (1/3)-factored units:
    # We want beta^2 * sup_r (sum_i w_i r_i sin(th_i))^2 / (r^T A r) * (1/3)!
    # WAIT CHECK FACTOR OF 1/3!!
    #   <h_1, r n_1> = (1/3) * sum w_i r_i sin(th_i)
    #   <r n_1, L (r n_1)> = (1/3) * (r^T A r)
    #   Ratio = ((1/3) b^T r)^2 / ((1/3) r^T A r) = (1/3) * b^T A^{-1} b!!
    b = w * np.sin(th)
    r_sol = solve(A, b, assume_a="pos")
    quad_val = float(np.dot(b, r_sol)) / 3.0
    theta2_sq = (beta ** 2) * quad_val
    # Also Rayleigh bound from r = sin(th) itself:
    r_lin = np.sin(th)
    ray_sq = (beta ** 2) * ((float(np.dot(b, r_lin)) ** 2) / float(r_lin @ (A @ r_lin))) / 3.0
    return math.sqrt(theta2_sq), math.sqrt(ray_sq), theta2_sq

def exact_1link_theta2_s1(beta, N=200):
    # On S^1 = [-pi, pi), perturb g = 1 -> e^{i t}: score = beta * sin(th) (ODD function of th!).
    # So r(th) is ODD on [-pi, pi) -> r(th) on [0, pi] with r(0) = r(pi) = 0!
    # E(r) = int_0^pi (r'(th))^2 w(th) dth / int_0^pi w(th) dth!
    # Note: at th=0 and th=pi, w(0) > 0, w(pi) > 0 and r(0)=r(pi)=0, so boundary half-intervals contribute!
    dx = np.pi / N
    th = (np.arange(N) + 0.5) * dx
    logw = beta * np.cos(th)
    Z = float(np.sum(np.exp(logw - np.max(logw))))
    w = np.exp(logw - np.max(logw)) / Z
    th_mid = np.arange(0, N + 1) * dx
    w_mid = np.exp(beta * np.cos(th_mid) - np.max(logw)) / Z
    A = np.zeros((N, N))
    # Left boundary i=0: distance dx/2 to th=0 where r(0)=0 -> (r[0] / (dx/2))^2 * (w_mid[0] * 1/2)?
    # Better: use exact interior nodes th_j = j * dx for j = 1..N-1 (where r(0)=r(pi)=0 EXACTLY!!)!
    M = N - 1
    th_in = np.arange(1, N) * dx
    logw_in = beta * np.cos(th_in)
    # Normalization int_0^pi exp(beta cos th) dth / dx: trapezoid rule on 0..N
    th_all = np.arange(0, N + 1) * dx
    w_all = np.exp(beta * np.cos(th_all) - beta)
    Z_trap = float(0.5 * w_all[0] + np.sum(w_all[1:-1]) + 0.5 * w_all[-1])
    w_in = np.exp(beta * np.cos(th_in) - beta) / Z_trap
    th_e = (np.arange(0, N) + 0.5) * dx
    w_e = np.exp(beta * np.cos(th_e) - beta) / Z_trap
    A = np.zeros((M, M))
    c_e = w_e / (dx * dx)
    for j in range(M):
        A[j, j] += c_e[j] + c_e[j + 1]
        if j + 1 < M:
            A[j, j + 1] -= c_e[j + 1]
            A[j + 1, j] -= c_e[j + 1]
    b = w_in * np.sin(th_in)
    r_sol = solve(A, b, assume_a="pos")
    theta2_sq = (beta ** 2) * float(np.dot(b, r_sol))
    r_lin = np.sin(th_in)
    ray_sq = (beta ** 2) * (float(np.dot(b, r_lin)) ** 2) / float(r_lin @ (A @ r_lin))
    return math.sqrt(theta2_sq), math.sqrt(ray_sq), theta2_sq

print("\n[PART 64A] EXACT 1-LINK WITTEN LAPLACIAN Theta_2(beta) ON S^3 vs S^1:")
print(f"  {'beta':>6s} | {'S^3 Th2(EX)':>11s} {'S^3 Th2(Ray)':>12s} {'1-Th2^2':>9s} {'b*(1-Th2^2)':>11s} | {'S^1 Th2(EX)':>11s} {'b*(1-Th2^2)':>11s} | {'u_1/2(b)':>8s}")
print("  " + "-" * 96)
for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00, 5.00, 10.0, 20.0]:
    guard()
    t3, r3, t3sq = exact_1link_theta2_s3(beta)
    t1, r1, t1sq = exact_1link_theta2_s1(beta)
    print(f"  {beta:6.2f} | {t3:11.6f} {r3:12.6f} {1-t3sq:9.5f} {beta*(1-t3sq):11.5f} | {t1:11.6f} {beta*(1-t1sq):11.5f} | {u_su2(0.5, beta):8.5f}")

# --------------------------------------------------------------------------------------
# PART 64B: EXACT 1-LINK S^3 vs S^1 WITH EXTERNAL FIELD H_ext (vMF(R) FOR ARBITRARY RESULTANT R!)
# WAIT A SECOND!! Look at P_u(U, dU') on Z^3:
#   On a single link U'_e, the conditional measure given U_e and all spatial neighbors U'_{-e} is vMF(R_e)
#   where R_e = beta * U_e + sum_{p ni e} beta * Sigma_p!!
#   Compute the EXACT 1-link Witten-Laplacian sensitivity:
#     alpha_2(r) := sqrt( < h_1, L_{vMF(r)}^{-1} h_1 >_{vMF(r)} )   (tangential!)
#     alpha_2_rad(r) := sqrt( < h_0 - E[h_0], L_{vMF(r)}^{-1} (h_0 - E[h_0]) >_{vMF(r)} )   (radial!)
#   Notice that:
#     - At r = 0 (Haar S^3): -Delta_{S^3} h_1 = 3 h_1 => <h_1, L_0^{-1} h_1> = (1/3) * E[h_1^2] = (1/3)*(1/4) = 1/12!!
#       So alpha_2(r=0) = 1 / sqrt(12) = 0.288675!!
#     - At r = 0 (Haar S^1): -Delta_{S^1} sin(th) = 1 * sin(th) => <sin, L_0^{-1} sin> = 1/2!!
#       So alpha_2(r=0) = 1 / sqrt(2) = 0.707107!!
#     - RATIO S^1 / S^3 AT r = 0: sqrt(6) = 2.4495x!! (EVEN BIGGER THAN W_1's 2.25x!!)
#   CHECK BOTH RADIAL AND TANGENTIAL FOR ALL r >= 0!!
# --------------------------------------------------------------------------------------
def exact_1link_rad_s3(r, N=200):
    # Radial perturbation h_0 = cos(th) in L = 0 sector on [0, pi], Neumann BCs at 0 and pi!
    dx = np.pi / N
    th = (np.arange(N) + 0.5) * dx
    logw = r * np.cos(th)
    Z = float(np.sum((np.sin(th) ** 2) * np.exp(logw - np.max(logw))))
    w = (np.sin(th) ** 2) * np.exp(logw - np.max(logw)) / Z
    th_mid = np.arange(1, N) * dx
    w_mid = (np.sin(th_mid) ** 2) * np.exp(r * np.cos(th_mid) - np.max(logw)) / Z
    A = np.zeros((N, N))
    c_e = w_mid / (dx * dx)
    for i in range(N - 1):
        A[i, i] += c_e[i]
        A[i + 1, i + 1] += c_e[i]
        A[i, i + 1] -= c_e[i]
        A[i + 1, i] -= c_e[i]
    # Gauge-fix zero mode (constant vector) by adding small rank-1 projection w w^T (since b is orthogonal to 1!)
    ct = np.cos(th)
    b = w * (ct - float(np.sum(w * ct)))
    A_reg = A + np.outer(w, w)
    sol = solve(A_reg, b, assume_a="pos")
    return math.sqrt(max(float(np.dot(b, sol)), 0.0))

print("\n[PART 64B] EXACT vMF(r) L^2 WITTEN-LAPLACIAN SENSITIVITY alpha_2(r) = sqrt(<h, L_r^{-1} h>) ON S^3 vs S^1:")
print(f"  {'r=||R||':>7s} | {'S^3 tang':>9s} {'S^3 rad':>9s} {'beta=2.4*a':>10s} | {'S^1 tang':>9s} {'b_U1*a':>8s} | {'S^1/S^3':>8s}")
print("  " + "-" * 74)
for r in [0.001, 0.5, 1.0, 1.5, 2.0, 2.4, 3.0, 4.0, 6.0, 10.0]:
    guard()
    t3, _, _ = exact_1link_theta2_s3(r)
    a3_t = t3 / r
    a3_r = exact_1link_rad_s3(r)
    t1, _, _ = exact_1link_theta2_s1(r)
    a1_t = t1 / r
    print(f"  {r:7.3f} | {a3_t:9.5f} {a3_r:9.5f} {2.40*max(a3_t, a3_r):10.5f} | {a1_t:9.5f} {1.139*a1_t:8.5f} | {a1_t/max(a3_t, a3_r):7.3f}x")

# --------------------------------------------------------------------------------------
# PART 64C: EXACT CONTINUOUS 1-PLAQUETTE (1P) THEOREM WB-8 (Theta_2^GI) FOR SU(2) vs FULL U(1)!
# On 1P:
#   SU(2): 1 gauge-invariant coordinate th in [0, pi], K_1P(th, th') = sum_j u_j^4 chi_j(th) chi_j(th').
#   For ANY fixed th in [0, pi], P_{u*}(th, dth') has density p(th' | th) = K_1P(th, th') * wt(th') / Z(th).
#   The exact 1D score is g(th' | th) = d/dth log K_1P(th, th'), and the exact 1D Witten Laplacian on [0, pi]
#   for measure p(th' | th) dth' has Dirichlet form E(f) = int (f'(th'))^2 p(th' | th) dth'!!
#   Compute EXACT Theta_2^GI(th) = sqrt( < g(.|th), L_{p(.|th)}^{-1} g(.|th) > ) for ALL th in [0, pi],
#   and compare max_th Theta_2^GI(th) with exact lam2/lam1 and WB-6 W_1 contraction!
# --------------------------------------------------------------------------------------
print("\n[PART 64C] EXACT CONTINUOUS 1-PLAQUETTE (1P) THEOREM WB-8 (Theta_2^GI) vs WB-6 (W_1) vs EXACT lam2/lam1:")

def eval_1p_wb8_su2(beta, N=120, Jmax=18):
    dx = np.pi / N
    th = (np.arange(N) + 0.5) * dx
    sin_th = np.sin(th)
    haar = (2.0 / np.pi) * (sin_th ** 2) * dx
    K = np.zeros((N, N))
    dK = np.zeros((N, N))
    for tj in range(0, 2 * Jmax + 1):
        j = 0.5 * tj
        uj4 = u_su2(j, beta) ** 4
        chi = np.sin((tj + 1) * th) / sin_th
        # d/dth chi(th) = ((tj+1) cos((tj+1)th) sin(th) - sin((tj+1)th) cos(th)) / sin^2(th)
        dchi = ((tj + 1) * np.cos((tj + 1) * th) * sin_th - np.sin((tj + 1) * th) * np.cos(th)) / (sin_th ** 2)
        K += uj4 * np.outer(chi, chi)
        dK += uj4 * np.outer(dchi, chi)
    K = np.maximum(K, 1e-300)
    V = np.exp(beta * np.cos(th))
    sw = np.sqrt(haar * V)
    ev, U = eigh((sw[:, None] * K) * sw[None, :])
    lam2_1 = float(ev[-2] / ev[-1])
    psi0 = np.abs(U[:, -1])
    wt = sw * psi0  # = sqrt(haar*V) * psi0 (exact weight of P_{u*}(th, dth') propto K(th, th') * wt(th')!)
    P = K * wt[None, :]
    P /= P.sum(axis=1, keepdims=True)
    # For each row i (input th_i), solve 1D Neumann Witten Laplacian of P[i, :]!
    # Wait: in 1D [0, pi], L^{-1} g is an EXACT 1D INTEGRAL (no linear solve needed!!):
    #   (L f = g) <=> -(p f')' = p g  =>  f'(x) = -(1/p(x)) int_0^x p(y) g(y) dy = -G(x) / p(x)!
    #   => <g, L^{-1} g> = int_0^pi (f'(x))^2 p(x) dx = int_0^pi (G(x)^2 / p(x)) dx!!
    #   OH!! WHAT A 1-LINE EXACT FORMULA IN 1D!!
    #   WAIT: check G(x) = int_0^x (d/dth P(th, y)) dy = d/dth CDF_P(th, x)!!
    #   AND compare with W_1:
    #     W_1 = int_0^pi |G(x)| dx    (L^1 norm of G!)
    #     Theta_2 = sqrt( int_0^pi (G(x)^2 / p(x)) dx )  (L^2(1/p) norm of G — EXACT 1D W_2 / Benamou-Brenier!!)
    th2_max = 0.0
    th2_0 = 0.0
    for i in range(N):
        p = P[i]  # sum(p) == 1; density is p / dx
        g = dK[i] / K[i]
        g = g - float(np.sum(p * g))
        G = np.cumsum(p * g)[:-1]  # at midpoints i+1/2
        p_mid = 0.5 * (p[:-1] + p[1:]) / dx
        # int G(x)^2 / p_dens(x) dx = sum (G^2 / p_mid) * dx
        val = math.sqrt(float(np.sum((G ** 2) / np.maximum(p_mid, 1e-300)) * dx))
        if val > th2_max:
            th2_max = val
        if i == 0:
            th2_0 = val
    return lam2_1, th2_0, th2_max

def eval_1p_wb8_u1(b_u1, N=120, Nmax=22):
    dx = 2.0 * np.pi / N
    th = -np.pi + (np.arange(N) + 0.5) * dx
    diff = th[:, None] - th[None, :]
    K = np.ones((N, N))
    dK = np.zeros((N, N))
    for n in range(1, Nmax + 1):
        un4 = u_u1(n, b_u1) ** 4
        K += 2.0 * un4 * np.cos(n * diff)
        dK += -2.0 * n * un4 * np.sin(n * diff)
    K = np.maximum(K, 1e-300)
    V = np.exp(b_u1 * np.cos(th))
    sw = np.sqrt(V * (dx / (2.0 * np.pi)))
    ev, U = eigh((sw[:, None] * K) * sw[None, :])
    lam2_1 = float(ev[-2] / ev[-1])
    psi0 = np.abs(U[:, -1])
    wt = sw * psi0
    P = K * wt[None, :]
    P /= P.sum(axis=1, keepdims=True)
    th2_max = 0.0
    for i in range(N):
        p = P[i]
        g = dK[i] / K[i]
        g = g - float(np.sum(p * g))
        G = np.cumsum(p * g)
        # On circle S^1, minimize int (G - c)^2 / p dx over c:
        # Optimal c = (sum G / p) / (sum 1 / p)!
        p_dens = np.maximum(0.5 * (p + np.roll(p, -1)) / dx, 1e-300)
        inv_p = 1.0 / p_dens
        c_opt = float(np.sum(G * inv_p) / np.sum(inv_p))
        val = math.sqrt(float(np.sum(((G - c_opt) ** 2) * inv_p) * dx))
        if val > th2_max:
            th2_max = val
    return lam2_1, th2_max

print(f"  {'beta_SU2':>8s} | {'SU2 lam2':>9s} {'SU2 Th2(0)':>10s} {'SU2 Th2(MAX)':>12s} | {'b_U1':>6s} {'U1 lam2':>9s} {'U1 Th2(MAX)':>11s} | {'U1/SU2':>7s}")
print("  " + "-" * 88)
for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00, 4.00]:
    guard()
    l2s, t20, t2m = eval_1p_wb8_su2(beta)
    b_u1 = solve_b_u1_matched(u_su2(0.5, beta))
    l2u, t2u = eval_1p_wb8_u1(b_u1)
    print(f"  {beta:8.2f} | {l2s:9.5f} {t20:10.5f} {t2m:12.5f} | {b_u1:6.3f} {l2u:9.5f} {t2u:11.5f} | {t2u/t2m:6.2f}x")

print("\nPROBE 64 DONE in %.2fs" % (time.time() - t0))
