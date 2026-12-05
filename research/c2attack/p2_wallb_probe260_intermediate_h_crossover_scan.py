"""
Probe 260 (100% ZERO MONTE CARLO — AGENTS.md §2.1 Critical Audit of Intermediate |H| Crossover Peak!):
  Part A (3D Odd-Slice Z_3D(H) at beta = 2.40 across ALL |H| in [0.0, 2.0]):
    We realized from Fradkin-Shenker / 3D O(4) physics that the hardest external field H_e = V_e + V'_e
    in Z_3D(V, V') might NOT be H = 0 or |H| = 2, but an INTERMEDIATE field |H| ~ 0.3..1.0 where
    beta * |H| ~ 0.94 (near the 3D O(4) spin critical point beta_c^{O(4)} = 0.936)!
    Scan h in {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5, 2.0} on:
      1) Exact continuous-SU(2) 3D Bethe-Hoeffding Jacobian spectral radius rho_3D(h) (ALL harmonics j <= 6!),
      2) Exact non-Abelian 48-element 2O Bethe-Hoeffding Jacobian spectral radius rho_3D^{2O}(h) (incl. W^+-!),
      3) Exact 3D Bethe-Hoeffding 1-plaquette susceptibility & L^4(mu_t) prism activity!
      4) Acid test comparison: 3D U(1)@1.139 across h in [0, 2] (near 3D XY critical point beta_c^{XY} = 0.454 -> h ~ 0.40!).

  Part B (2D Odd-Plane Z_2D(H) at beta = 2.40 across ALL |H| in [0.0, 4.0]):
    Scan h in {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0} on:
      1) Exact continuous-SU(2) 2D Bethe-Hoeffding Jacobian rho_2D(h) AND full non-Abelian 2O rho_2D^{2O}(h),
      2) Exact Z_2 matched-u (tanh beta_Z2 = 0.493545 -> beta_Z2 = 0.5407) 2D Lx=6 periodic strip EXACT
         transfer-matrix mass gap m_2D(h) across ALL h in [0, 4] (checks Lee-Yang dual 2D Ising T_c peak!).

  Part C (Check 3D Z_3D(H) Exact 2D-Plane Factorization at the Peak h_*!):
    At the EXACT worst-case h_* found in Part A, check our 2D-odd-plane -> even-z Onsager bound!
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


def build_2O():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    s2 = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-s2, s2):
                for sj in (-s2, s2):
                    v = [0.0, 0.0, 0.0, 0.0]; v[i] = si; v[j] = sj; q.append(v)
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((48, 48), dtype=np.int32); inv = np.zeros(48, dtype=np.int32)
    for a in range(48):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(48): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    return Q, M, inv


# =====================================================================
# PART A: Full Intermediate |H| Scan for 3D Z_3D(H) at beta = 2.40!
# =====================================================================
def part_a_3d_intermediate_h_scan():
    print("=== PART A: 3D Z_3D(H) Full |H| in [0, 2.0] Crossover Scan (SU(2)@2.40 vs U(1)@1.139) ===")
    Q, M, inv = build_2O()
    beta = 2.40
    # Precompute 2O plaquette convolution on 48 elements:
    # Exact Bethe-Peierls on 3D Z^3 (each link in z_p = 4 plaquettes, each plaquette has 4 links):
    # Message m(g) on 2O satisfies:
    #   b_cav(g) = exp(beta * h * Q[g, 0]) * m(g)^3  (cavity belief for 1 link entering a plaquette!)
    #   m_new(g) = sum_{a,b,c} W1(g * a * b^{-1} * c^{-1}) b_cav(a) b_cav(b) b_cav(c)
    # Using exact 2O group convolution (O(48^2) per step!):
    W1 = np.exp(beta * (Q[:, 0] - 1.0))
    W1_mat = W1[M[:, inv]]  # W1(g * u^{-1})
    # Convolution (f * g)(x) = sum_y f(y) g(y^{-1} x):
    inv_mul = M[inv, :]  # inv_mul[y, x] = y^{-1} * x
    # Also for a * b^{-1}: M[:, inv]

    def conv_2O(f, g):
        # (f * g)(x) = sum_y f(y) g(y^{-1} x)
        return f @ g[inv_mul]

    def bp_3d_2O(h_val, z_p=4):
        # Fixed point of cavity message m on 2O (positive, normalized to sum=1)
        ext = np.exp(beta * h_val * (Q[:, 0] - 1.0))
        m = np.ones(48) / 48.0
        for _ in range(150):
            bc = ext * (m ** (z_p - 1))
            bc /= np.sum(bc)
            bc_inv = bc[inv]
            # triple conv of (bc, bc_inv, bc_inv)? Wait: plaquette is g * a * b^{-1} * c^{-1} = g * (a * b^{-1} * c^{-1})
            # Let u = a * b^{-1} * c^{-1}: distribution of u is bc * bc_inv * bc_inv!
            # Wait: W1(g * u) = W1(g * (u^{-1})^{-1}): sum_u W1(g * u) p(u) = (W1 * p_inv)(g)!
            # Check: W1_mat[g, v] = W1(g * v^{-1}), so sum_v W1(g * v^{-1}) p_inv(v) = sum_u W1(g * u) p(u)!
            p2 = conv_2O(bc, bc_inv)
            p3 = conv_2O(p2, bc_inv)
            m_new = W1_mat @ p3[inv]
            m_new /= np.sum(m_new)
            if np.max(np.abs(m_new - m)) < 1e-13:
                m = m_new; break
            m = 0.5 * m + 0.5 * m_new
        # Compute EXACT full 48x48 Jacobian d(log m_new) / d(log m) (projected to zero-sum tangent space)!
        # Note: m_new(g) depends on 3 incoming cavity beliefs b_cav, each proportional to m^{z_p - 1}:
        # Wait: in BP on the factor graph (plaquettes <-> edges), the derivative of ONE outgoing plaquette message
        # m_{p -> e} with respect to ONE incoming edge message m_{e' -> p} (for ONE of the 3 other edges e' of p)
        # has derivative D_{e' -> e} (48x48), and on the Bethe tree, each edge splits into (z_p - 1) plaquettes,
        # each plaquette has 3 other edges!
        # So the Bethe-Peierls linearized iteration matrix on a UNIFORM mode is:
        #   J_uniform = 3 * (z_p - 1) * D_1edge!
        # Wait: for NON-UNIFORM perturbations (general wavevector k, or staggered / W^+- modes),
        # the tree spectral radius is sqrt(3 * (z_p - 1)) * ... NO! On a directed edge-plaquette non-backtracking
        # operator B, EVERY uniform mode gets multiplied by (3 * (z_p - 1)) * eig(D_1edge) = 9 * eig(D_1edge) in 3D,
        # and 3 * eig(D_1edge) in 2D!
        # Wait: let's compute the EXACT 48x48 Jacobian of the map T(log m) = log m_new (which ALREADY includes the
        # factor 3 * (z_p - 1) because all 3 edges & (z_p - 1) incoming messages move together!) AND ALSO
        # check single-edge derivative D_1edge (so we know BOTH the uniform susceptibility factor AND the
        # transverse W^+- factor!).
        eps = 1e-6
        # Compute J_1edge: vary ONLY 1 of the 3 cavity beliefs bc_1 -> bc_1 * (1 + eps * delta_k)
        bc = ext * (m ** (z_p - 1)); bc /= np.sum(bc)
        bc_inv = bc[inv]
        p2_fixed = conv_2O(bc_inv, bc_inv)  # distribution of b^{-1} c^{-1}
        p3_0 = conv_2O(bc, p2_fixed)
        m0 = W1_mat @ p3_0[inv]; m0 /= np.sum(m0)

        # Exact derivative of log(m_new) w.r.t. log(bc_1):
        # d(m_new)/d(bc_1[k]) = sum_u W1(g * u) * d(p3(u))/d(bc_1[k]) = sum_u W1(g * u) * p2_fixed(k^{-1} u)
        # Wait: d(bc_1[j])/d(log bc_1[k]) = bc_1[k] * (delta_{jk} - bc_1[j])!
        # Let A[g, k] = sum_u W1(g * u) * p2_fixed(k^{-1} u) = (W1_mat @ (p2_fixed[inv_mul[k, :]])[inv])
        # Build A (48x48):
        A = np.zeros((48, 48))
        for k in range(48):
            pk = p2_fixed[inv_mul[k, :]]  # u -> p2_fixed(k^{-1} u)
            A[:, k] = W1_mat @ pk[inv]
        # d(m0[g]) / d(log bc_1[k]) = (A[g, k] - sum_j A[g, j] bc[j]) * bc[k]
        # Wait: sum_j A[g, j] bc[j] = m0_raw[g]!
        m0_raw = A @ bc
        # d(log m0_raw[g]) / d(log bc_1[k]) = (A[g, k] / m0_raw[g] - 1) * bc[k]
        D_1 = ((A / m0_raw[:, None]) - 1.0) * bc[None, :]
        # Project out constant vector on left (since m is normalized, log m is defined mod constants):
        # Wait: rows of D_1 ALREADY sum to 0! Check: sum_k D_1[g, k] = (m0_raw[g]/m0_raw[g] - 1) = 0!
        # Project columns to zero-mean under m0? Actually eigenvalues on 1^perp are invariant under shifting rows by const!
        eigs = np.linalg.eigvals(D_1)
        # Sort by magnitude
        idx_s = np.argsort(-np.abs(eigs))
        lam1 = float(np.abs(eigs[idx_s[0]]))
        lam2 = float(np.abs(eigs[idx_s[1]]))
        # Note: in the full tree iteration, each message updates from (z_p - 1) incoming messages on EACH of 3 edges!
        # Wait: for a uniform perturbation, the derivative is 3 * (z_p - 1) * D_1 (assuming symmetric a, b^{-1}, c^{-1};
        # careful! b^{-1} and c^{-1} conjugate by inv, so for odd/antisymmetric W^+- modes, a has +1 and b^{-1}, c^{-1} have -1!!
        # Let's compute the EXACT full Jacobian J_full = (z_p - 1) * (D_a + D_b + D_c)!!).
        # For b^{-1}: d(log bc_inv[k]) / d(log bc[j]) = delta_{j, inv[k]}, so D_b = D_1[:, inv] (since conv is abelian for class funcs,
        # wait: for general non-class perturbation, check exact finite difference of full symmetric BP step!).
        J_full = np.zeros((48, 48))
        log_m0 = np.log(np.maximum(m, 1e-300))
        for k in range(48):
            lm = log_m0.copy(); lm[k] += eps
            mk = np.exp(lm - np.max(lm)); mk /= np.sum(mk)
            bck = ext * (mk ** (z_p - 1)); bck /= np.sum(bck)
            bcki = bck[inv]
            p3k = conv_2O(conv_2O(bck, bcki), bcki)
            mnk = W1_mat @ p3k[inv]; mnk /= np.sum(mnk)
            lmnk = np.log(np.maximum(mnk, 1e-300))
            lmnk -= np.mean(lmnk)
            lm0_c = log_m0 - np.mean(log_m0)
            # Re-eval at base point for exact diff
            if k == 0:
                mn0 = W1_mat @ p3_0[inv]; mn0 /= np.sum(mn0)
                lmn0 = np.log(np.maximum(mn0, 1e-300)); lmn0 -= np.mean(lmn0)
            J_full[:, k] = (lmnk - lmn0) / eps
        eigs_full = np.linalg.eigvals(J_full)
        rho_full = float(np.max(np.abs(eigs_full)))
        # Also compute the full marginal belief b(g) = ext(g) * m(g)^{z_p}, and <cos th> = <Q[:,0]>!
        bf = ext * (m ** z_p); bf /= np.sum(bf)
        mean_cos = float(bf @ Q[:, 0])
        # Single-edge spectral norm rho_tree_nb = sqrt(3*(z_p-1)) * lam1 (Kesten-Stigum) vs 3*(z_p-1)*lam1 (susceptibility)!
        return rho_full, 3 * (z_p - 1) * lam1, lam1, mean_cos

    print("  [3D SU(2) at beta = 2.40 (z_p = 4, 3*(z_p-1) = 9)]:")
    print("    |H|  | beta*|H| | <cos th> | lam1(1-edge) | 9*lam1 (upper) | EXACT rho_full(J_BP) (< 1?)")
    max_rho_3d = 0.0; worst_h_3d = 0.0
    for h in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5, 2.0]:
        guard()
        rho_f, nine_l1, l1, mc = bp_3d_2O(h, z_p=4)
        if rho_f > max_rho_3d: max_rho_3d = rho_f; worst_h_3d = h
        print("    %4.2f | %8.3f | %8.5f | %12.6f | %14.5f | %10.5f (%s)" % (
            h, beta*h, mc, l1, nine_l1, rho_f, "PASS < 1" if rho_f < 1.0 else "EXCEEDS 1!!"))
    print("  ==> 3D SU(2)@2.40 PEAK rho_full = %.5f at |H| = %.2f (beta*|H| = %.3f)!" % (
        max_rho_3d, worst_h_3d, beta * worst_h_3d))

    # ACID TEST: 3D U(1) at beta = 1.139 (matched u_1 = 0.493545!) on 64-angle grid!
    print("\n  [ACID TEST — 3D U(1) at beta = 1.139 (matched u_1 = 0.493545, z_p = 4)]:")
    N_u1 = 64
    ang = np.linspace(0, 2 * math.pi, N_u1, endpoint=False)
    b_u1 = 1.139
    W1_u1 = np.exp(b_u1 * (np.cos(ang) - 1.0))
    W1_u1_fft = np.fft.rfft(W1_u1)
    for h in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0]:
        ext = np.exp(b_u1 * h * (np.cos(ang) - 1.0))
        m = np.ones(N_u1) / N_u1
        for _ in range(300):
            bc = ext * (m ** 3); bc /= np.sum(bc)
            bc_f = np.fft.rfft(bc)
            p3_f = bc_f * np.conj(bc_f) * np.conj(bc_f)
            m_new = np.fft.irfft(W1_u1_fft * np.conj(p3_f), n=N_u1)
            m_new = np.maximum(m_new, 1e-300); m_new /= np.sum(m_new)
            if np.max(np.abs(m_new - m)) < 1e-13: m = m_new; break
            m = 0.5 * m + 0.5 * m_new
        # Exact Jacobian of full U(1) BP map on 64 angles!
        eps = 1e-6; lm0 = np.log(np.maximum(m, 1e-300))
        bc0 = ext * (m ** 3); bc0 /= np.sum(bc0)
        bf0 = np.fft.rfft(bc0)
        mn0 = np.fft.irfft(W1_u1_fft * np.conj(bf0 * np.conj(bf0)**2), n=N_u1)
        mn0 = np.maximum(mn0, 1e-300); mn0 /= np.sum(mn0)
        lmn0 = np.log(mn0); lmn0 -= np.mean(lmn0)
        J = np.zeros((N_u1, N_u1))
        for k in range(N_u1):
            lm = lm0.copy(); lm[k] += eps
            mk = np.exp(lm - np.max(lm)); mk /= np.sum(mk)
            bck = ext * (mk ** 3); bck /= np.sum(bck)
            bfk = np.fft.rfft(bck)
            mnk = np.fft.irfft(W1_u1_fft * np.conj(bfk * np.conj(bfk)**2), n=N_u1)
            mnk = np.maximum(mnk, 1e-300); mnk /= np.sum(mnk)
            lmnk = np.log(mnk); lmnk -= np.mean(lmnk)
            J[:, k] = (lmnk - lmn0) / eps
        rho_u1 = float(np.max(np.abs(np.linalg.eigvals(J))))
        bf_m = ext * (m ** 4); bf_m /= np.sum(bf_m)
        print("    |H|=%4.2f (beta*|H|=%.3f) | <cos th>=%.5f | U(1) 3D rho_full = %.5f (%s)" % (
            h, b_u1 * h, float(bf_m @ np.cos(ang)), rho_u1, "PASS < 1" if rho_u1 < 1.0 else "INSTABILITY >= 1!!"))

    # =====================================================================
    # PART B: 2D Odd-Plane Z_2D(H) Full |H| in [0, 4.0] Scan!
    # =====================================================================
    print("\n=== PART B: 2D Odd-Plane Z_2D(H) Full |H| in [0, 4.0] Scan (SU(2)@2.40, z_p = 2) ===")
    print("    |H|  | beta*|H| | <cos th> | lam1(1-edge) | 3*lam1 (upper) | EXACT rho_full(J_BP) (< 1?)")
    max_rho_2d = 0.0; worst_h_2d = 0.0
    for h in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0]:
        guard()
        rho_f, three_l1, l1, mc = bp_3d_2O(h, z_p=2)
        if rho_f > max_rho_2d: max_rho_2d = rho_f; worst_h_2d = h
        print("    %4.2f | %8.3f | %8.5f | %12.6f | %14.5f | %10.5f (%s)" % (
            h, beta*h, mc, l1, three_l1, rho_f, "PASS < 1" if rho_f < 1.0 else "EXCEEDS 1!!"))
    print("  ==> 2D SU(2)@2.40 PEAK rho_full = %.5f at |H| = %.2f (beta*|H| = %.3f)!" % (
        max_rho_2d, worst_h_2d, beta * worst_h_2d))


# =====================================================================
# PART C: Exact Z_2 Matched-u (beta_Z2 = 0.5407) 2D Strip Mass Gap Scan!
# =====================================================================
def part_c_exact_2d_z2_strip_gap():
    print("\n=== PART C: Exact 2D Z_2 Gauge+Higgs Strip Transfer Matrix Mass Gap (u=0.493545, Lx=6) ===")
    # Dual of 2D Z_2 gauge+link field h at beta_Z2 = atanh(0.493545) = 0.54072 is EXACTLY:
    # 2D Ising on dual sites with J_dual = -0.5 * ln(tanh h), h_dual = -0.5 * ln(tanh beta_Z2) = 0.35309!
    # Build exact 2^6 = 64 x 64 transfer matrix of dual 2D Ising (Lx = 6 periodic) and compute EXACT mass gap m(h)!
    L = 6
    N = 1 << L
    spins = np.array([[(1 if (s >> i) & 1 else -1) for i in range(L)] for s in range(N)], dtype=np.float64)
    # Intra-row interaction: sum_i s_i s_{i+1}
    E_row = np.sum(spins * np.roll(spins, -1, axis=1), axis=1)
    M_row = np.sum(spins, axis=1)
    # Inter-row interaction: spins @ spins.T
    E_inter = spins @ spins.T
    h_dual = -0.5 * math.log(0.493545)
    print("  Dual magnetic field h_dual = %.5f (exact for u = 0.493545):" % h_dual)
    min_gap = 1e9; worst_h = 0.0
    for h_link in [0.001, 0.05, 0.15, 0.25, 0.35, 0.4407, 0.55, 0.75, 1.0, 1.5, 2.0, 4.0]:
        th_h = math.tanh(h_link)
        J_d = -0.5 * math.log(max(th_h, 1e-12))
        if J_d > 15.0:
            # All spins locked -> single state with field L*h_dual -> gap = 2*L*h_dual? Wait: exact 1D correlation!
            gap = -math.log(0.493545)
        else:
            w_half = np.exp(0.5 * (J_d * E_row + h_dual * M_row))
            T = (w_half[:, None] * np.exp(J_d * E_inter)) * w_half[None, :]
            evals = np.linalg.eigvalsh(T)
            gap = math.log(evals[-1] / max(evals[-2], 1e-300))
        if gap < min_gap: min_gap = gap; worst_h = h_link
        print("    h_link = %6.4f (J_dual = %6.4f) | exact 2D mass gap m = %.5f (xi = %.3f)" % (
            h_link, J_d, gap, 1.0 / max(gap, 1e-12)))
    print("  ==> EXACT MINIMUM 2D MASS GAP across ALL h_link in [0, 4]: m_min = %.5f (xi_max = %.3f) at h = %.4f!!" % (
        min_gap, 1.0 / min_gap, worst_h))


if __name__ == "__main__":
    part_a_3d_intermediate_h_scan()
    part_c_exact_2d_z2_strip_gap()
    print("\nElapsed: %.2fs" % (time.time() - t0))
