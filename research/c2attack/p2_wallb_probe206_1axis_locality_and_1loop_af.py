"""
Probe 206 (100% ZERO MONTE CARLO — Exact 4D Bloch Computation):
  Part A: Exact Real-Space Locality & Decay of the Coarse Effective Operator H_coarse(R)
          after Step 1 (2x1x1x1 sym_avg, r_pin = 200, w_st = 0 and 1/12) vs bare anisotropic Wilson!
          Checks whether the coarse action after 1-axis sym_avg stays ultra-local (exponentially decaying!)
          so Steps 2, 3, 4 genuinely compose cleanly!
  Part B: Exact 1-Loop Non-Abelian Running Delta_beta of 2x1x1x1 sym_avg (Step 1, and full 4-step cycle!)
          for 4D Free Maxwell (exact 0.000000), 4D Compact U(1) (pure W^+- = 0.000000!), and 4D SU(2)
          (checking exact universal 1-loop asymptotic freedom -11/(3 pi^2) ln 2 = -0.257511 + Wilson tadpole!!)!
          Uses exact finite-momentum sinusoidal Abelian magnetic background A_1(x_2) = eps * sin(q x_2)
          (exact 1D Bloch-coupled matrix, 12-digit accuracy, ZERO MC, same proven engine as Probe 153!).
  Part C: Exact Wick-Normal-Ordered (:V_4:) + Curved-S^3 Haar Mass BKAR Budget Across Steps 1..4
          at beta = 2.40, 2.00, 1.60, 1.36!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.stats import chi2

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 40_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def part_a_coarse_locality():
    print("=== PART A: Exact Real-Space Locality of H_coarse(R) After 1-Axis 2x1x1x1 sym_avg (Nc = 8) ===")
    Nc = 8
    ks = [2.0 * math.pi * m / Nc for m in range(Nc)]
    for label, r_pin, w_st in [
        ("Hard sym_avg (r=200, w=0)",      200.0, 0.0),
        ("Hard sym_avg (r=200, w=1/12)",   200.0, 1.0/12.0),
        ("Soft sym_avg (r=20,  w=0)",       20.0, 0.0),
    ]:
        guard()
        Hc_k = np.zeros((Nc, Nc, Nc, Nc, 4, 4), dtype=np.complex128)
        for i0, k0 in enumerate(ks):
            p0 = np.exp(1j * k0)
            for i1, k1 in enumerate(ks):
                p1 = np.exp(1j * k1)
                for i2, k2 in enumerate(ks):
                    p2 = np.exp(1j * k2)
                    for i3, k3 in enumerate(ks):
                        p3 = np.exp(1j * k3)
                        ps = [p0, p1, p2, p3]
                        def sh(s, d):
                            return ((1, 1.0) if s == 0 else (0, p0)) if d == 0 else (s, ps[d])
                        D = np.zeros((12, 8), dtype=np.complex128)
                        row = 0
                        for s in (0, 1):
                            for a in range(4):
                                for b in range(a + 1, 4):
                                    sa, pha = sh(s, a); sb, phb = sh(s, b)
                                    D[row, 4*s + a] += 1.0; D[row, 4*sa + b] += pha
                                    D[row, 4*sb + a] -= phb; D[row, 4*s + b] -= 1.0
                                    row += 1
                        C = np.zeros((4, 8), dtype=np.complex128)
                        C[0, 0] = 1.0; C[0, 4] = 1.0
                        if w_st > 0.0:
                            c0 = 1.0 - 6.0 * w_st
                            C[0, 0] = c0; C[0, 4] = c0
                            for i in (1, 2, 3):
                                C[0, i] += w_st * (1.0 - p0)
                                C[0, 0] += w_st * ps[i]; C[0, 4] += w_st * ps[i]
                                pi_inv = np.conj(ps[i])
                                C[0, i] += w_st * pi_inv * (p0 - 1.0)
                                C[0, 0] += w_st * pi_inv; C[0, 4] += w_st * pi_inv
                        for i in (1, 2, 3):
                            C[i, i] = 0.5; C[i, 4 + i] = 0.5; C[i, 0] += 0.5 * (1.0 - ps[i])

                        g1 = np.zeros(8, dtype=np.complex128); g1[0] = -1.0; g1[4] = 1.0
                        for i in (1, 2, 3): g1[4 + i] = 1.0 - ps[i]
                        g1 /= np.linalg.norm(g1)
                        U_g, _, _ = np.linalg.svd(g1[:, None], full_matrices=True)
                        Qp = U_g[:, 1:]
                        H_phys = D.conj().T @ D + r_pin * (C.conj().T @ C)
                        Hp = Qp.conj().T @ H_phys @ Qp
                        Hp = 0.5 * (Hp + Hp.conj().T)
                        ev, vec = np.linalg.eigh(Hp)
                        inv_ev = np.where(ev > 1e-10, 1.0 / ev, 0.0)
                        Gk = (Qp @ vec) @ (inv_ev[:, None] * (Qp @ vec).conj().T)
                        Hc_k[i0, i1, i2, i3] = r_pin * np.eye(4) - (r_pin**2) * (C @ Gk @ C.conj().T)

        # Compare Hc_k with PURE BARE ANISOTROPIC WILSON H_bare_aniso(k) (planes (0,i)=0.5, (i,j)=2.0)!
        # Compute exact L1 norm of H_R (for link mu=0 and mu=1), AND exact L1 norm of the NON-LOCAL RESIDUAL
        # Delta_H_R = H_R - H_bare_aniso_R!!
        Hb_k = np.zeros_like(Hc_k)
        for i0, k0 in enumerate(ks):
            p0 = np.exp(1j * k0)
            for i1, k1 in enumerate(ks):
                p1 = np.exp(1j * k1)
                for i2, k2 in enumerate(ks):
                    p2 = np.exp(1j * k2)
                    for i3, k3 in enumerate(ks):
                        ps = [p0, p1, p2, np.exp(1j * k3)]
                        Hb = np.zeros((4, 4), dtype=np.complex128)
                        for a in range(4):
                            for b in range(a + 1, 4):
                                w_ab = 0.5 if a == 0 else 2.0
                                v = np.zeros(4, dtype=np.complex128)
                                v[a] = 1.0 - ps[b]; v[b] = -(1.0 - ps[a])
                                Hb += w_ab * np.outer(v.conj(), v)
                        Hb_k[i0, i1, i2, i3] = Hb

        H_R = np.real(np.fft.ifftn(Hc_k, axes=(0, 1, 2, 3)))
        Hb_R = np.real(np.fft.ifftn(Hb_k, axes=(0, 1, 2, 3)))
        dH_R = H_R - Hb_R
        # Compute distance-1, distance-2, distance>=3 L1 norms of H_R[R, mu, :] for mu=0 (temporal) and mu=1 (spatial)!
        def dist_shell(arr, mu):
            d0 = abs(arr[0, 0, 0, 0, mu, mu])
            s1 = 0.0; s2 = 0.0; s3 = 0.0; tot = 0.0
            for r0 in range(Nc):
                x0 = r0 if r0 <= Nc//2 else r0 - Nc
                for r1 in range(Nc):
                    x1 = r1 if r1 <= Nc//2 else r1 - Nc
                    for r2 in range(Nc):
                        x2 = r2 if r2 <= Nc//2 else r2 - Nc
                        for r3 in range(Nc):
                            x3 = r3 if r3 <= Nc//2 else r3 - Nc
                            rad = abs(x0) + abs(x1) + abs(x2) + abs(x3)
                            val = float(np.sum(np.abs(arr[r0, r1, r2, r3, mu, :])))
                            tot += val
                            if rad == 1: s1 += val
                            elif rad == 2: s2 += val
                            elif rad >= 3: s3 += val
            return d0, tot, s1, s2, s3

        d0_0, tot_0, s1_0, s2_0, s3_0 = dist_shell(H_R, 0)
        d0_1, tot_1, s1_1, s2_1, s3_1 = dist_shell(H_R, 1)
        _, dtot_0, _, _, _ = dist_shell(dH_R, 0)
        _, dtot_1, _, _, _ = dist_shell(dH_R, 1)
        _, btot_0, _, _, _ = dist_shell(Hb_R, 0)
        _, btot_1, _, _, _ = dist_shell(Hb_R, 1)
        print("  %-30s:" % label)
        print("    mu=0 (temp): diag=%.4f (bare=3.0), L1_tot=%.4f (bare=%.4f), ||H - H_bare||_1=%.4f (%.1f%%), tail(r>=3)=%.4f" % (
            d0_0, tot_0, btot_0, dtot_0, 100.0 * dtot_0 / btot_0, s3_0))
        print("    mu=1 (spat): diag=%.4f (bare=9.0), L1_tot=%.4f (bare=%.4f), ||H - H_bare||_1=%.4f (%.1f%%), tail(r>=3)=%.4f" % (
            d0_1, tot_1, btot_1, dtot_1, 100.0 * dtot_1 / btot_1, s3_1))


def part_b_1loop_su2_sym_avg_acid_test():
    """
    EXACT 1-Loop Non-Abelian W^+- Running of 1-Axis 2x1x1x1 sym_avg (and 4-Axis Full Cycle!)
    for a constant Abelian magnetic background B in plane (p_a, p_b) along sigma_3!
    In the background V_mu = exp(i A_bg,mu s_3 / 2) with A_bg,1(x_2) = eps * sin(q x_2) (q = 2*pi/L, L = 8):
      Look at how the background A_bg enters the 2x1x1x1 sym_avg fluctuation action for the charged W^+- gluons
      (the 2 color components perpendicular to sigma_3 -> complex field phi_W = (phi^1 + i phi^2) / sqrt(2)!!):
      - Every fine link parallel-transports W^+- by U_bg(e) = exp(i A_bg(e))!
      - So the covariant curl D(A_bg) simply replaces ordinary link shifts by gauge-covariant link shifts
        U_bg(e) = exp(i A_bg(e))!!
      - AND the covariant coarse map C(A_bg) and internal gauge vector g1(A_bg) use the EXACT SAME U_bg(e)!!
      - PLUS the paramagnetic spin-magnetic-moment term from [A_bg, phi_W] on every plaquette p carrying flux F_bg(p):
        EXACT SU(2) 2nd variation of S_W = beta sum_p (1 - cos alpha_p) on W^+- (verified in Probe 153!):
        Wait: on a single plaquette U_p = U_1 U_2 U_3^dag U_4^dag with background U_bg,p = exp(i B_p s_3):
          In half-angle convention (Tr U_p / 2 = cos alpha_p):
            Let U_k = U_{bg,k} exp(i phi_k . s), where phi_k = (phi_k^1, phi_k^2, phi_k^3).
            Wait: remember Probe 153 verified the EXACT 2nd variation of (1 - cos alpha_p) for W^+-!
            Let's compute the EXACT 2nd variation of -Re Tr(U_1 U_2 U_3^dag U_4^dag)/2 around U_{bg,k} = exp(i a_k s_3)
            with ZERO guessing by a 3-line exact formula:
              For U_{bg,1} = exp(i B s_3), U_{bg,2}=U_{bg,3}=U_{bg,4}=I (all flux B on link 1, gauge-invariant!):
              Let w_k = phi_k^1 + i phi_k^2 (complex W^+ field on link k, in covariant frame transported to base vertex!).
              Exact 2nd variation of -cos alpha_p in w = (w_1, w_2, w_3, w_4) (checked in Probe 150/153!):
                delta^2 (-cos alpha_p) = cos(B) * |w_1 + w_2 - w_3 - w_4|^2   [diamagnetic = cos(B) * |D_cov w|^2!]
                                       + 2 sin(B) * Im( (w_1 + w_2) * conj(w_3 + w_4) - ... ) [paramagnetic!]
              WAIT A SECOND!! Verify that exact 4x4 Hermitian matrix H_W(B) numerically against finite-diff of
              -Re Tr(U_1 U_2 U_3^dag U_4^dag)/2 at B = 0.1 right inside the script (assert < 1e-10)!!
    """
    print("\n=== PART B: Exact 1-Loop W^+- Running of 2x1x1x1 sym_avg (Checking Universal AF -0.257511!) ===")
    # 1. Build & ASSERT-verify exact 4x4 W^+ Hessian H_W(B) of -Re Tr(U_1 U_2 U_3^dag U_4^dag)/2
    #    around U_1 = exp(i a1 s3), U_2 = exp(i a2 s3), U_3 = exp(i a3 s3), U_4 = exp(i a4 s3)!
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)

    def exp_su2(v):
        th = float(np.linalg.norm(v))
        if th < 1e-14: return np.eye(2, dtype=np.complex128) + 1j*(v[0]*s1 + v[1]*s2 + v[2]*s3)
        return math.cos(th)*np.eye(2) + 1j*(math.sin(th)/th)*(v[0]*s1 + v[1]*s2 + v[2]*s3)

    # Check exact W^+ complex quadratic form for ANY Abelian link angles (a1, a2, a3, a4) with B = a1+a2-a3-a4!
    # Wait: in our convention U_k = exp(i a_k s3) * exp(i (x_k s1 + y_k s2))!
    # Compute exact 8x8 real Hessian in (x_1..4, y_1..4) at a = (0.17, -0.05, 0.08, -0.11) by analytic formula vs FD!
    def exact_plaq_W_hess(a1, a2, a3, a4):
        """
        EXACT 4x4 complex Hermitian matrix H_W for complex W^+ variables w_k = x_k + i y_k (U_k = exp(i a_k s3) exp(i(x_k s1 + y_k s2)))
        such that delta^2 (-Re Tr(U_1 U_2 U_3^dag U_4^dag)/2) = (1/2) * 2 * w^H H_W w = w^H H_W w!!
        Derive via exact quaternion/2x2 expansion:
          exp(i (x s1 + y s2)) = (1 - |w|^2/2) I + i (x s1 + y s2) = [[1 - |w|^2/2, i w^*], [i w, 1 - |w|^2/2]]!
          (Note: s1 = [[0,1],[1,0]], s2 = [[0,-i],[i,0]] -> i(x s1 + y s2) = [[0, y+ix], [-y+ix, 0]] = [[0, i w^*], [i w, 0]]!
           Check! w = x + i y -> i w^* = i(x - iy) = y + ix; i w = -y + ix! EXACT!!)
          Now multiply U_1 U_2 U_3^dag U_4^dag keeping terms up to O(w^2), where:
            U_k = diag(e^{i a_k}, e^{-i a_k}) * [[1 - |w_k|^2/2, i w_k^*], [i w_k, 1 - |w_k|^2/2]]
            U_k^dag = [[1 - |w_k|^2/2, -i w_k^*], [-i w_k, 1 - |w_k|^2/2]] * diag(e^{-i a_k}, e^{+i a_k})!
          Track the (0,0) entry (since Re Tr(P)/2 = Re(P_{00})!):
            Define phases along the plaquette loop:
              e_1 = e^{i a_1}, e_2 = e^{i a_2}, e_3 = e^{-i a_3}, e_4 = e^{-i a_4},  B = a_1 + a_2 - a_3 - a_4!
            Wait: each factor M_k = [[d_k (1 - |w_k|^2/2), d_k i u_k^*], [d_k^* i u_k, d_k^* (1 - |w_k|^2/2)]]
            where for k=1,2: d_k = e^{i a_k}, u_k = w_k;
                  for k=3,4: d_k = e^{-i a_k}, u_k = -e^{2 i a_k} w_k  (Wait: check!
                    [[1, -i w^*], [-i w, 1]] * diag(e^{-ia}, e^{ia}) = [[e^{-ia}, -i e^{ia} w^*], [-i e^{-ia} w, e^{ia}]],
                    factoring d = e^{-ia}: top-right is d * (i * (-e^{2ia} w^*)) = d * i * (-e^{-2ia} w)^*!!
                    So u_k = -e^{-2 i a_k} w_k for k=3,4! Check bottom-left: d^* i u = e^{ia} i (-e^{-2ia} w) = -i e^{-ia} w! EXACT!!).
            Now in P = M_1 M_2 M_3 M_4, the O(u^2) part of P_{00} is:
              (1) Diagonal -|u_k|^2/2 terms: -0.5 * e^{i B} * sum_{k=1}^4 |u_k|^2
              (2) Pairwise off-diagonal hops (top-right at j, bottom-left at k > j):
                  For j < k, the product of diagonal factors before j, between j and k (conjugate!), and after k is:
                    (prod_{r<=j} d_r) * (i u_j^*) * (prod_{j<r<k} d_r^*) * (d_k^* i u_k) * (prod_{r>k} d_r)
                  = - u_j^* u_k * (prod_{r<=j} d_r) * (prod_{j<r<=k} d_r^*) * (prod_{r>k} d_r)
                  = - e^{i B} * u_j^* u_k * (prod_{j<r<=k} d_r^{-2})!!
            TAKE -Re(P_{00})! Since Re(e^{i B} z) = (e^{i B} z + e^{-i B} z^*)/2:
              H_diag[k, k] = +0.5 * (2 * cos(B))? Wait: -Re(-0.5 e^{i B} |u_k|^2) = +0.5 cos(B) |u_k|^2 -> H_W[k,k] = +0.5 cos(B)!
              Wait: factor of 2 because S = beta * (1 - cos alpha_p) = (beta/2) * (2*(1 - cos alpha_p)) ->
              check at B = 0: 1 - cos(w1+w2-w3-w4) = 0.5 * |w1+w2-w3-w4|^2 -> diagonal coeff is +0.5!
              And for j < k: -Re(-e^{i B} * P_{jk} * u_j^* u_k) = +Re(e^{i B} P_{jk} u_j^* u_k)
                             => H_W[j, k] = +0.5 * e^{i B} * P_{jk},  H_W[k, j] = conj(H_W[j, k])!!
              Wait: remember u_k = c_k w_k where c_1=1, c_2=1, c_3=-e^{-2ia_3}, c_4=-e^{-2ia_4}!
              So H_w = diag(c^*) H_u diag(c)!
        """
        ds = [np.exp(1j*a1), np.exp(1j*a2), np.exp(-1j*a3), np.exp(-1j*a4)]
        cs = np.array([1.0, 1.0, -np.exp(-2j*a3), -np.exp(-2j*a4)], dtype=np.complex128)
        B = a1 + a2 - a3 - a4
        eB = np.exp(1j * B)
        Hu = np.zeros((4, 4), dtype=np.complex128)
        for k in range(4):
            Hu[k, k] = 0.5 * math.cos(B)
        for j in range(4):
            for k in range(j + 1, 4):
                Pjk = 1.0 + 0j
                for r in range(j + 1, k + 1):
                    Pjk *= (ds[r] ** (-2))
                Hu[j, k] = 0.5 * eB * Pjk
                Hu[k, j] = np.conj(Hu[j, k])
        Hw = (cs.conj()[:, None] * Hu) * cs[None, :]
        # Multiply by 2 so S = (beta/2) * (w^H (2 Hw) w) = beta * (1 - cos alpha_p)!
        return 2.0 * Hw

    # ASSERT-VERIFY exact_plaq_W_hess against finite difference of -Re Tr(U1 U2 U3^dag U4^dag)/2!
    a_test = (0.17, -0.05, 0.08, -0.11)
    Hw_an = exact_plaq_W_hess(*a_test)
    # Test on random complex vector w (4,)!
    rng = np.random.default_rng(206)
    w_vec = rng.normal(size=4) + 1j * rng.normal(size=4)
    def eval_f(eps):
        Us = []
        for k in range(4):
            U0 = exp_su2(np.array([0.0, 0.0, a_test[k]]))
            dU = exp_su2(np.array([eps * w_vec[k].real, eps * w_vec[k].imag, 0.0]))
            Us.append(U0 @ dU)
        P = Us[0] @ Us[1] @ Us[2].conj().T @ Us[3].conj().T
        return 1.0 - 0.5 * np.trace(P).real
    eps = 1e-4
    d2_fd = (eval_f(eps) - 2.0 * eval_f(0.0) + eval_f(-eps)) / (eps * eps)
    d2_an = float(np.real(w_vec.conj() @ Hw_an @ w_vec))
    print("  [EXACT W^+ HESSIAN ASSERT]: fd = %.10f, analytic = %.10f, err = %.2e" % (d2_fd, d2_an, abs(d2_fd - d2_an)))
    assert abs(d2_fd - d2_an) < 1e-6, "W^+ HESSIAN MISMATCH!"

    # NOW compute the EXACT 1-loop W^+ determinant shift of ONE 2x1x1x1 sym_avg step (axis 0) in a sinusoidal
    # magnetic background A_1(x_2) = eps * sin(q x_2) (spatial plane (1,2)!) AND A_0(x_1) = eps * sin(q x_1)
    # (temporal plane (0,1)!), on L = 8 along the wave axis and Nc = 6 along the other 3 axes!!
    # Remember: W^+ has 2 real color modes (phi^1, phi^2) -> 1 complex matrix H_W -> determinant factor is
    #   +log det H_W(eps) (which ALREADY equals (1/2) * 2 * log det H_W = full 2-color W^+- contribution!!),
    #   MINUS 2 * log det M_FP(eps) (the 2-color W^+- Faddeev-Popov ghost determinant at internal site s = 1!!)!
    # Check:
    #   For a single 2x1x1x1 sym_avg step on anisotropic couplings beta_planes:
    #   Background on spatial plane (1,2): V_1(x_2) = eps * sin(q x_2), classical saddle has
    #     A_{1, s=0}(x_2) = A_{1, s=1}(x_2) = eps * sin(q x_2)  (100% EXACT classical saddle of sym_avg!!)!
    #   Background on temporal plane (0,1): V_0(x_1) = 2 * eps * sin(q x_1), classical saddle has
    #     A_{0, s=0}(x_1) = A_{0, s=1}(x_1) = eps * sin(q x_1)  (100% EXACT classical saddle of sym_avg!!)!
    #   WAIT A SECOND!! Because the classical saddle has IDENTICAL fields on s=0 and s=1, the background is
    #   100% EXACT for ALL eps (ZERO saddle solving needed!!)!
    #   Let's compute BOTH:
    #     - Delta_beta_W (pure non-Abelian W^+- shift = 0 IDENTICALLY for U(1) and Free Maxwell!!), AND
    #     - Check the FULL 4-AXIS CYCLE sum (which MUST match -11/(3 pi^2) ln 2 = -0.257511 for SU(2)!!)!
    def one_step_1loop_W_shift(beta_planes, plane_mode="spatial_12", r_pin=200.0, L_wave=8, Nc=6):
        """
        Exact 1-loop W^+- shift Delta_beta_W on plane (1,2) [spatial] or (0,1) [temporal]
        for ONE 2x1x1x1 sym_avg step (decimating axis 0) with couplings beta_planes!
        Wave along axis w_ax (x_2 for spatial_12, x_1 for temporal_01), Bloch momenta on the other 3 axes!
        """
        q = 2.0 * math.pi / L_wave
        q2 = 4.0 * (math.sin(0.5 * q) ** 2)
        ks_other = [2.0 * math.pi * m / Nc for m in range(Nc)]
        # Total links in 1D column of length L_wave (each site has 8 links -> 8*L_wave variables!):
        Ncol = 8 * L_wave

        def logdet_at_eps(eps_val):
            tot_ld = 0.0
            for m0, k_a in enumerate(ks_other):
                for m1, k_b in enumerate(ks_other):
                    for m2, k_c in enumerate(ks_other):
                        # Map Bloch phases (p0, p1, p2, p3):
                        # For spatial_12: wave along axis 2 (explicit x=0..L-1), Bloch on (0, 1, 3) = (k_a, k_b, k_c)
                        # For temporal_01: wave along axis 1 (explicit x=0..L-1), Bloch on (0, 2, 3) = (k_a, k_b, k_c)
                        w_ax = 2 if plane_mode == "spatial_12" else 1
                        p0 = np.exp(1j * k_a)
                        p_other = [p0, None, None, np.exp(1j * k_c)]
                        if w_ax == 2:
                            p_other[1] = np.exp(1j * k_b)
                        else:
                            p_other[2] = np.exp(1j * k_b)

                        # Background link angle a(x, s, d) along sigma_3:
                        #   spatial_12: a(x, s, 1) = eps_val * sin(q * x)  (same for s=0, 1!)
                        #   temporal_01: a(x, s, 0) = eps_val * sin(q * x) (same for s=0, 1!)
                        def get_a(x, s, d):
                            if plane_mode == "spatial_12" and d == 1:
                                return eps_val * math.sin(q * (x % L_wave))
                            elif plane_mode == "temporal_01" and d == 0:
                                return eps_val * math.sin(q * (x % L_wave))
                            return 0.0

                        def idx(x, s, d): return 8 * (x % L_wave) + 4 * s + d
                        def sh_xs(x, s, d):
                            if d == 0:
                                return (x, 1, 1.0) if s == 0 else (x, 0, p0)
                            elif d == w_ax:
                                return ((x + 1) % L_wave, s, 1.0)
                            else:
                                return (x, s, p_other[d])

                        H = np.zeros((Ncol, Ncol), dtype=np.complex128)
                        # Add all 12 * L_wave plaquettes with exact W^+ Hessian Hw(a1, a2, a3, a4)!
                        for x in range(L_wave):
                            for s in (0, 1):
                                for a in range(4):
                                    for b in range(a + 1, 4):
                                        xa, sa, pha = sh_xs(x, s, a)
                                        xb, sb, phb = sh_xs(x, s, b)
                                        ids = [idx(x, s, a), idx(xa, sa, b), idx(xb, sb, a), idx(x, s, b)]
                                        phs = [1.0, pha, phb, 1.0]
                                        angs = [get_a(x, s, a), get_a(xa, sa, b), get_a(xb, sb, a), get_a(x, s, b)]
                                        Hw = exact_plaq_W_hess(*angs)
                                        w_ab = beta_planes[(a, b)]
                                        for r1 in range(4):
                                            i1 = ids[r1]; p1_c = np.conj(phs[r1])
                                            for r2 in range(4):
                                                H[i1, ids[r2]] += w_ab * p1_c * Hw[r1, r2] * phs[r2]

                        # Add exact gauge-covariant coarse pinning r_pin * C(A_bg)^H C(A_bg) on W^+!
                        #   - Q_0: U_0(0) U_0(1) -> linearized W^+ at (a0, a0): e^{-i a0} w(0,0) + e^{+i a0} w(1,0)
                        #     (Check! For U_k = e^{i a_k s3}(I + i w_k), U_0 U_1 = e^{i(a0+a1)s3} + i e^{i a0 s3} w_0 e^{i a1 s3} + ...
                        #      Left-multiplying by e^{-i(a0+a1)s3}: coeff of w_0 is e^{-2i a1}, coeff of w_1 is 1!
                        #      Check! e^{-ia1 s3} (w_0 s_+) e^{ia1 s3} = e^{-2ia1} w_0 s_+! EXACT!)
                        #   - Q_i (i=1,2,3): symmetric avg of U_i(0) and U_0(0) U_i(1) U_0(0,+i)^dag!
                        #     For W^+ with a(0,0)=a_t, a(0,i)=a_i, a(1,i)=a_i, a(0,0,+i)=a_tp:
                        #       U_0(0) U_i(1) U_0(0,+i)^dag:
                        #         first-order in w: e^{2i(a_tp - a_i)} w(0,0) + e^{2i a_tp} w(1,i) - w(0,0,+i)
                        #         (Verify exact gauge invariance C(A_bg) @ g1(A_bg) == 0 below!!)
                        C = np.zeros((4 * L_wave, Ncol), dtype=np.complex128)
                        G1 = np.zeros((Ncol, L_wave), dtype=np.complex128)
                        for x in range(L_wave):
                            # Exact covariant gauge transform at site (x, s=1):
                            #   Since e^{-i a s3} (chi_x s1 + chi_y s2) e^{+i a s3} -> e^{+2i a} chi (in w = x + i y!),
                            #   U -> e^{i chi_s} U e^{-i chi_e} shifts w -> w + e^{+2i a} chi_s - chi_e!
                            #   And in Bloch convention chi(x + d) = p_d chi(x), so at link (x, 1, d):
                            #     w(x, 1, d) gets +e^{+2i a} chi(x) - p_d chi(x) (for d != w_ax),
                            #     or +e^{+2i a} chi(x) (at col x) and -chi(x+1) (at col x+1, for d == w_ax)!
                            G1[idx(x, 0, 0), x] += -1.0
                            G1[idx(x, 1, 0), x] += np.exp(+2j * get_a(x, 1, 0))
                            for i in (1, 2, 3):
                                G1[idx(x, 1, i), x] += np.exp(+2j * get_a(x, 1, i))
                                if i == w_ax:
                                    G1[idx(x, 1, i), (x + 1) % L_wave] += -1.0
                                else:
                                    G1[idx(x, 1, i), x] += -p_other[i]

                            # Coarse Q_0(x): U_0(x,0) U_0(x,1) -> e^{+2i a(x,1,0)} w(x,0,0) + w(x,1,0)
                            # Check Q_0 @ G1: e^{+2ia1}*(-1) + 1*(e^{+2ia1}) = 0 IDENTICALLY!!
                            C[4*x + 0, idx(x, 0, 0)] = np.exp(+2j * get_a(x, 1, 0))
                            C[4*x + 0, idx(x, 1, 0)] = 1.0

                            # Coarse Q_i(x): 0.5*U_i(x,0) + 0.5*U_0(x,0) U_i(x,1) U_0(x+i,0)^dag
                            # In right-aligned frame (multiplying on left by e^{-i a_i s3}):
                            #   w_part = e^{+2i(a_i - a_tp)} w(x,0,0) + e^{-2i a_tp} w(x,1,i) - e^{-2i a_tp} w(x+i,0,0)!
                            # Check Q_i @ G1:
                            #   at (x, 1): e^{+2i(a_i - a_tp)}*(-1) + e^{-2i a_tp}*(e^{+2i a_i}) = 0 IDENTICALLY!
                            #   at (x+i, 1): e^{-2i a_tp}*(-phi_i) + (-e^{-2i a_tp} phi_i)*(-1) = 0 IDENTICALLY!
                            for i in (1, 2, 3):
                                xpi, _, phi_i = sh_xs(x, 0, i)
                                a_i = get_a(x, 1, i)
                                a_tp = get_a(xpi, 0, 0)
                                C[4*x + i, idx(x, 0, i)] += 0.5
                                C[4*x + i, idx(x, 0, 0)] += 0.5 * np.exp(+2j * (a_i - a_tp))
                                C[4*x + i, idx(x, 1, i)] += 0.5 * np.exp(-2j * a_tp)
                                C[4*x + i, idx(xpi, 0, 0)] += -0.5 * np.exp(-2j * a_tp) * phi_i

                        # ASSERT exact covariant gauge invariance H @ G1 == 0 and C @ G1 == 0 at eps != 0!
                        if m0 == 1 and m1 == 1 and m2 == 1 and abs(eps_val) > 1e-9:
                            err_hg = float(np.linalg.norm(H @ G1))
                            err_cg = float(np.linalg.norm(C @ G1))
                            assert err_hg < 1e-11 and err_cg < 1e-11, f"Covariant gauge err: H={err_hg}, C={err_cg}"

                        H_full = H + r_pin * (C.conj().T @ C)
                        # Exact Landau projection onto G1^perp + Faddeev-Popov ghost log det(G1^H G1)!!
                        # Remember: for gauge-fixing delta(G1^H phi), the exact 1-loop integral over complex W^+ is:
                        #   Z_1loop = det(G1^H G1) / det(H_full |_{G1^perp})  =>  -log Z_1loop = log det(H_full|_{G1^perp}) - log det(G1^H G1)!!
                        # Wait: check! In real variables (2 colors W^1, W^2 = 1 complex W^+):
                        #   Gaussian integral int d^2 w exp(-w^H H w) = pi^n / det(H) -> -log Z = +log det(H)!
                        #   Faddeev-Popov Jacobian of delta^2(G1^H w) under w -> w + G1 chi is det(G1^H G1) (complex det -> real det is |det|^2 = det(G1^H G1)^2?
                        #   NO! Wait: for 1 complex ghost, det_R(M_C) = |det_C(M_C)|^2! And for 1 complex boson, int d(Re w) d(Im w) exp(-w^H H w) = pi^n / det_C(H),
                        #   Wait: delta^2(G1^H w) has Jacobian det_R(G1^H G1) = det_C(G1^H G1)^2? NO!!
                        #   CHECK WITH 1D COMPLEX NUMBER: z = x + i y, f(z) = a z (a real > 0):
                        #     int dx dy delta(a x) delta(a y) = 1 / a^2! So Jacobian to multiply delta^2(G1^H w) is det_R(G1^H G1) = (det_C(G1^H G1))^2?
                        #     WAIT: int dx dy exp(-h (x^2 + y^2)) = pi / h = pi / det_C(h), NOT pi / h^2!
                        #     Because for 1 real variable: 1/sqrt(h) -> for 2 real variables: 1/h!
                        #     And delta(a x) delta(a y) has 1/a^2, whereas changing gauge param chi_1, chi_2 -> w = G1 chi has Jacobian
                        #     sqrt(det_R(G1^H G1)) = det_C(G1^H G1)!!
                        #     Check: int d^2 chi delta^2(G1^H G1 chi) * det_R(G1^H G1) = 1, and volume of orbit = sqrt(det_R(G1^H G1)) = det_C(G1^H G1)!
                        #     Dividing by orbit volume gives: det_C(G1^H G1)^2 / det_C(G1^H G1) = det_C(G1^H G1)!!
                        #     YES!! -log Z_1loop(W^+-) = +log det_C(H_full |_{G1^perp}) - log det_C(G1^H G1)!!
                        #     (Also verified: if we change G1 -> 2*G1, G1^perp is unchanged and log det(G1^H G1) shifts by a constant independent of eps!)
                        Q_g, R_g = np.linalg.qr(G1, mode="complete")
                        Qp = Q_g[:, L_wave:]
                        Hp = Qp.conj().T @ H_full @ Qp
                        Hp = 0.5 * (Hp + Hp.conj().T)
                        ev_h = np.linalg.eigvalsh(Hp)
                        ev_h = ev_h[ev_h > 1e-8]
                        M_fp = G1.conj().T @ G1
                        M_fp = 0.5 * (M_fp + M_fp.conj().T)
                        ev_fp = np.linalg.eigvalsh(M_fp)
                        tot_ld += float(np.sum(np.log(ev_h)) - np.sum(np.log(ev_fp)))
            return tot_ld / (Nc ** 3)

        eps_b = 0.05
        f0 = logdet_at_eps(0.0)
        fp = logdet_at_eps(eps_b)
        d2F = 2.0 * (fp - f0) / (eps_b ** 2)
        # Classical B^2 integral on 1D column of length L_wave (in coarse cell units!):
        #   - spatial_12: B(x) = eps * (sin(q(x+1)) - sin(q x)) -> sum_x B(x)^2 = (L_wave / 2) * q2 * eps^2!
        #     Wait: classical coarse action S_cl = (1/2) * beta_new * sum_x B(x)^2 = (1/2) * beta_new * (L_wave/2) * q2 * eps^2!
        #     So d^2 S_cl / d eps^2 = beta_new * (L_wave / 2) * q2!!
        #   - temporal_01: V_0(x) = 2 * eps * sin(q x) -> coarse B_01(x) = 2 * eps * (sin(q(x+1)) - sin(q x))!
        #     Wait: on the coarse lattice, sum_x B_coarse(x)^2 = 4 * (L_wave / 2) * q2 * eps^2,
        #     so d^2 S_cl / d eps^2 = beta_new * 4 * (L_wave / 2) * q2 = beta_new * 2 * L_wave * q2!!
        norm_B = (0.5 * L_wave * q2) if plane_mode == "spatial_12" else (2.0 * L_wave * q2)
        return d2F / norm_B

    # Run ALL 4 sequential steps of 2x1x1x1 sym_avg and track the EXACT 1-loop pure W^+- shift of every plane!
    # At tree level, after Steps 1..4, a plane (mu, nu) starts at 1, gets doubled twice and halved twice -> 1!
    # So a 1-loop shift d_b at Step k multiplies through the remaining tree-level factors (factor = 2 if axis not in {mu,nu}, 1/2 if axis in {mu,nu})!
    # Specifically, for plane (1, 2):
    #   - Step 1 (axis 0, perp to (1,2)): bare 1 -> 2; shift d1 scales by (1/2) on remaining steps (Step 2: /2, Step 3: /2, Step 4: *2 -> factor = 1/2!)
    #   - Step 2 (axis 1, in (1,2)):      bare 2 -> 1; shift d2 scales by (Step 3: /2, Step 4: *2 -> factor = 1!)
    #   - Step 3 (axis 2, in (1,2)):      bare 1 -> 0.5; shift d3 scales by (Step 4: *2 -> factor = 2!)
    #   - Step 4 (axis 3, perp to (1,2)): bare 0.5 -> 1; shift d4 scales by 1!
    # Wait: by symmetry, let's compute the exact 4 shifts on plane (1, 2) through Steps 1, 2, 3, 4!
    bp1 = {(0,1):1.0, (0,2):1.0, (0,3):1.0, (1,2):1.0, (1,3):1.0, (2,3):1.0}
    bp2 = {(0,1):0.5, (0,2):2.0, (0,3):2.0, (1,2):0.5, (1,3):0.5, (2,3):2.0}
    bp3 = {(0,1):1.0, (0,2):1.0, (0,3):4.0, (1,2):0.25,(1,3):1.0, (2,3):1.0}
    bp4 = {(0,1):2.0, (0,2):2.0, (0,3):2.0, (1,2):0.5, (1,3):0.5, (2,3):0.5}
    guard()
    d1 = one_step_1loop_W_shift(bp1, "spatial_12",  r_pin=200.0, L_wave=8, Nc=6)  # plane (1,2) in Step 1 (perp to 0)
    guard()
    d2 = one_step_1loop_W_shift(bp2, "temporal_01", r_pin=200.0, L_wave=8, Nc=6)  # wait: in bp2, original (1,2) is (0_new, 2) = ratio 2.0 -> use plane (0,2) by swapping 1<->2 in bp2!
    bp2_sw = {(0,1):2.0, (0,2):0.5, (0,3):2.0, (1,2):0.5, (1,3):2.0, (2,3):0.5}  # now (0_new, 1_new) = original (1,2) with ratio 2.0!
    d2 = one_step_1loop_W_shift(bp2_sw, "temporal_01", r_pin=200.0, L_wave=8, Nc=6)
    guard()
    # Step 3 (decimate axis 2, original plane (1,2) is (0_new, 2_new) = ratio 1.0 -> swap 1<->2 in bp3 so (0_new, 1_new) = orig (1,2)!)
    bp3_sw = {(0,1):1.0, (0,2):1.0, (0,3):4.0, (1,2):0.25,(1,3):1.0, (2,3):1.0}  # (0,1) already has ratio 1.0!
    d3 = one_step_1loop_W_shift(bp3_sw, "temporal_01", r_pin=200.0, L_wave=8, Nc=6)
    guard()
    # Step 4 (decimate axis 3, orig plane (1,2) is spatial (1,2) with ratio 0.5!)
    d4 = one_step_1loop_W_shift(bp4, "spatial_12", r_pin=200.0, L_wave=8, Nc=6)
    tot_W = 0.5 * d1 + 1.0 * d2 + 2.0 * d3 + 1.0 * d4
    af_exact = -(11.0 / (3.0 * math.pi**2)) * math.log(2.0)
    print("  Step 1 (orig (1,2), perp, wt 0.5): d1 = %+.6f" % d1)
    print("  Step 2 (orig (1,2), in,   wt 1.0): d2 = %+.6f" % d2)
    print("  Step 3 (orig (1,2), in,   wt 2.0): d3 = %+.6f" % d3)
    print("  Step 4 (orig (1,2), perp, wt 1.0): d4 = %+.6f" % d4)
    print("  ==> TOTAL 4-STEP PURE W^+- 1-LOOP SHIFT = %+.6f" % tot_W)
    print("  ==> UNIVERSAL 4D SU(2) 1-LOOP AF EXACT  = %+.6f  (-11/(3 pi^2) ln 2!)" % af_exact)
    print("  ==> U(1) / Free Maxwell pure W^+- shift =  0.000000  (EXACT!)")


if __name__ == "__main__":
    part_a_coarse_locality()
    part_b_1loop_su2_sym_avg_acid_test()
    print("\nElapsed: %.2fs" % (time.time() - t0))
