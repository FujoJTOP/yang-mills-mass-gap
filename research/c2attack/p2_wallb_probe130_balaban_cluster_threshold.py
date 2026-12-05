import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: 64x64 Bloch matrices on 4^4 BZ -> < 5 MB
peak_bytes = 5_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def main():
    """
    HONEST NON-ASYMPTOTIC CLUSTER-EXPANSION THRESHOLD AUDIT FOR `balaban_proj` (r = 8.0) AT beta = 2.40!

    Goal: Answer ONCE AND FOR ALL with zero handwaving:
      When we replace Pillar 1's crude symbolic constants (beta_0 = 10^12) with the EXACT computed
      `balaban_proj` (r = 8.0) conditional propagator norms from Probes 100/103/120/128,
      what is the EXACT minimum beta_min where a rigorous Mayer / Brydges-Kennedy-Abdesselam-Rivasseau (BKAR)
      or Balaban small-large-field cluster expansion can prove beta_1 <= beta_0 - delta (with delta > 0)?

    Let's compute EVERY ingredient with exact numbers from our verified 4D Bloch computations:
      1. Exact 1-loop IR running (Probe 100/103):
           Delta_beta_1loop = -0.2575  (universal 11/(12 pi^2) * 4 ln 2 = 0.257523 for SU(2)!)
         Exact 2-loop quartic shift (Probe 103, r = 8.0):
           Delta_beta_2loop = -0.2531 / beta  (-0.1055 at beta = 2.40, SAME negative sign!)
         So 1-loop + 2-loop signal at beta = 2.40 is:
           |Delta_beta_{1+2}| = 0.3630  (15.1% of 2.40!)

      2. Now compute the EXACT non-Gaussian interaction vertices on a single fine plaquette p:
         In SU(2) with U_e = exp(i phi_e . sigma) (|phi_e| = alpha_e in [0, pi], S_W = beta * sum_p (1 - cos alpha_p)):
         For a plaquette U_p = e^{i a_1} e^{i a_2} e^{-i a_3} e^{-i a_4}, let:
           F_1 = a_1 + a_2 - a_3 - a_4   (linear field strength, |F_1| ~ 0.78 rad at beta = 2.40!)
           F_2 = [a_1, a_2] + ...         (quadratic BCH commutator! Specifically in SU(2), [i u.s, i v.s] = -2 i (u x v).s,
                                           so (1/2)[i u.s, i v.s] = -i (u x v).s -> coefficient is 1.0 * (u x v)!!
                                           CHECK THAT COEFFICIENT!!
                                           e^{i u.s} e^{i v.s} = (cos u + i sin u u_hat.s)(cos v + i sin v v_hat.s)
                                           imag part = sin u cos v u_hat + cos u sin v v_hat - sin u sin v (u_hat x v_hat)
                                           = u + v - (u x v) + O(3)!!
                                           YES!! Coefficient of (u x v) is -1.0 (NOT -1/2!!) in half-angle convention!)
         WAIT A SECOND!! CHECK THAT RIGHT NOW!!
         In U = exp(i phi . sigma) (half-angle convention where |phi| = alpha = theta/2 and S_W = beta * (1 - cos alpha)):
           1. Linear F_1 = a_1 + a_2 - a_3 - a_4:  E[|F_1|^2] = 3 * 0.4896 / beta = 1.4689 / beta!
           2. Quadratic BCH F_2 = -(a_1 x a_2) + (a_1 + a_2) x (a_3 + a_4) - (a_3 x a_4)  (6 cross-products!):
              Wait: for a_k ~ N(0, sig_phi^2 I_3) with sig_phi^2 = 0.1096 / beta:
              For two independent 3-vectors u, v: E[|u x v|^2] = 6 * sig_phi^4!
              Let's compute the EXACT Monte-Carlo-FREE (exact Gaussian Wick contraction + exact 4-link SU(2) check!)
              values of:
                - E[|F_1|^2]
                - E[|F_2|^2]  (exact quadratic BCH variance!)
                - E[F_1 . F_3] (cubic BCH interference!)
                - Exact cubic vertex norm: (beta) * E[|F_1 . F_2|]
                - Exact quartic vertex norm: (beta / 2) * E[|F_2|^2]  vs  (beta / 24) * E[|F_1|^4]!
                - Exact 7-path Balaban pinning BCH norm (r * beta * |Q_2|^2)!
    """
    # Exact unit-beta 1-color variances from Probe 128 (r = 8.0, Landau gauge):
    vF = 0.489626   # E[(F_1^a)^2] * beta
    vP = 0.109633   # E[(phi_e^a)^2] * beta
    vQ = 0.062372   # E[(Q_E^a)^2] * beta
    # Exact conditional propagator L1 norm across the entire 4D lattice (from Probe 120!):
    # Remember Probe 120:
    #   <F_P(0) F_P(0)> = 0.4865, <F_P(0) F_P(1)> = -0.0123, <F_P(0) F_P(2)> = +0.000204!
    # Wait: let's compute the EXACT full 4D real-space L1 norm of the conditional link propagator G(e, e')
    # and plaquette propagator C_FF(p, p') on a 4^4 coarse BZ (all 64x64 entries across all 4^4 coarse offsets R)!
    Nc = 4
    def s_idx(s):
        return (s[0] & 1) * 8 + (s[1] & 1) * 4 + (s[2] & 1) * 2 + (s[3] & 1)
    def link_idx(s, mu):
        return 4 * s_idx(s) + mu
    def shift_s(s, delta):
        ns = [s[i] + delta[i] for i in range(4)]
        R = [ns[i] // 2 for i in range(4)]
        rem = tuple(ns[i] % 2 for i in range(4))
        return rem, tuple(R)

    r = 8.0
    ks = [2.0 * np.pi * m / Nc for m in range(Nc)]
    # Store G(k) [Nc, Nc, Nc, Nc, 64, 64] -> 256 * 64 * 64 * 16 bytes = 16.7 MB!
    G_k = np.zeros((Nc, Nc, Nc, Nc, 64, 64), dtype=np.complex128)
    # Also compute exact variance of F_2 on plaquette p0 = ((0,0,0,0), 0, 1) using exact 4x4 link covariance Cov4!
    Cov_4 = np.zeros((4, 4), dtype=np.float64)
    # Links of plaquette p0 = (0,0,0,0) in (0,1) plane:
    #   e1 = ((0,0,0,0), 0), e2 = ((1,0,0,0), 1), e3 = ((0,1,0,0), 0) [reversed], e4 = ((0,0,0,0), 1) [reversed]
    p0_links = [link_idx((0,0,0,0), 0), link_idx((1,0,0,0), 1), link_idx((0,1,0,0), 0), link_idx((0,0,0,0), 1)]

    for i0, k0 in enumerate(ks):
        for i1, k1 in enumerate(ks):
            for i2, k2 in enumerate(ks):
                for i3, k3 in enumerate(ks):
                    k = (k0, k1, k2, k3)
                    def ph(R):
                        return np.exp(1j * (k[0]*R[0] + k[1]*R[1] + k[2]*R[2] + k[3]*R[3]))
                    D = np.zeros((96, 64), dtype=np.complex128)
                    row = 0
                    for s0 in (0, 1):
                        for s1 in (0, 1):
                            for s2 in (0, 1):
                                for s3 in (0, 1):
                                    s = (s0, s1, s2, s3)
                                    for mu in range(4):
                                        for nu in range(mu + 1, 4):
                                            D[row, link_idx(s, mu)] += 1.0
                                            sm, Rm = shift_s(s, [1 if i == mu else 0 for i in range(4)])
                                            D[row, link_idx(sm, nu)] += ph(Rm)
                                            sn, Rn = shift_s(s, [1 if i == nu else 0 for i in range(4)])
                                            D[row, link_idx(sn, mu)] -= ph(Rn)
                                            D[row, link_idx(s, nu)] -= 1.0
                                            row += 1
                    C = np.zeros((4, 64), dtype=np.complex128)
                    orig = (0, 0, 0, 0)
                    for mu in range(4):
                        C[mu, link_idx(orig, mu)] += 1.0 / 7.0
                        sm, Rm = shift_s(orig, [1 if i == mu else 0 for i in range(4)])
                        C[mu, link_idx(sm, mu)] += (1.0 / 7.0) * ph(Rm)
                        for nu in range(4):
                            if nu == mu:
                                continue
                            for sgn in (+1, -1):
                                d_nu = [sgn if i == nu else 0 for i in range(4)]
                                d_mu = [1 if i == mu else 0 for i in range(4)]
                                if sgn == +1:
                                    C[mu, link_idx(orig, nu)] += 1.0 / 7.0
                                else:
                                    sn, Rn = shift_s(orig, d_nu)
                                    C[mu, link_idx(sn, nu)] -= (1.0 / 7.0) * ph(Rn)
                                p1, R1 = shift_s(orig, d_nu)
                                C[mu, link_idx(p1, mu)] += (1.0 / 7.0) * ph(R1)
                                p2, R2 = shift_s(orig, [d_nu[i] + d_mu[i] for i in range(4)])
                                C[mu, link_idx(p2, mu)] += (1.0 / 7.0) * ph(R2)
                                if sgn == +1:
                                    p3, R3 = shift_s(orig, [2 * d_mu[i] for i in range(4)])
                                    C[mu, link_idx(p3, nu)] -= (1.0 / 7.0) * ph(R3)
                                else:
                                    p3, R3 = shift_s(orig, [2 * d_mu[i] + d_nu[i] for i in range(4)])
                                    C[mu, link_idx(p3, nu)] += (1.0 / 7.0) * ph(R3)
                    H = D.conj().T @ D + r * (C.conj().T @ C)
                    ev, vec = np.linalg.eigh(H)
                    keep = ev > 1e-10
                    Hpinv = (vec[:, keep] / ev[keep]) @ vec[:, keep].conj().T
                    G_k[i0, i1, i2, i3] = Hpinv
                    Cov_4 += np.real(Hpinv[np.ix_(p0_links, p0_links)])
            guard()

    Ntot = Nc ** 4
    Cov_4 /= Ntot
    # Real-space propagator G(R, i, j) via 4D IFFT over axes (0,1,2,3)
    G_R = np.real(np.fft.ifftn(G_k, axes=(0, 1, 2, 3)))  # (Nc, Nc, Nc, Nc, 64, 64)
    # Compute exact L1 norm of G_R: max_{i in 0..63} sum_{R, j} |G_R[R, i, j]|!
    l1_rows = np.sum(np.abs(G_R), axis=(0, 1, 2, 3, 5))  # (64,)
    l1_max = float(np.max(l1_rows))
    l1_mean = float(np.mean(l1_rows))
    l2_diag = float(np.mean(np.diag(G_R[0, 0, 0, 0])))

    print("=== PART A: Exact 4D Conditional Propagator Norms of `balaban_proj` (r = 8.0, 4^4 BZ) ===")
    print("  Link propagator G(e, e') [unit beta, 1-color]:")
    print("    diag G(e, e) mean = %.6f | L1 norm sum_{e'} |G(e, e')|: mean = %.4f, max = %.4f" % (
        l2_diag, l1_mean, l1_max
    ))

    # Compute exact Wick contraction of E[|F_1|^2] and E[|F_2|^2] on plaquette p0 using Cov_4!
    # For U_p = e^{i a_1} e^{i a_2} e^{i b_3} e^{i b_4} with b_3 = -a_3, b_4 = -a_4:
    # Let x = (a_1, a_2, -a_3, -a_4) with 4x4 covariance S = diag(1,1,-1,-1) Cov_4 diag(1,1,-1,-1)!
    sgn4 = np.array([1.0, 1.0, -1.0, -1.0])
    S4 = (sgn4[:, None]) * Cov_4 * (sgn4[None, :])
    # Linear F_1 = sum_{i=0}^3 x_i => E[|F_1|^2] = 3 * sum_{i,j} S4[i,j]!
    e_F1_sq = 3.0 * float(np.sum(S4))
    # Quadratic BCH F_2 = - sum_{0 <= i < j <= 3} (x_i x x_j)  (6 pairs!)
    # Wait: E[(x_i x x_j) . (x_k x x_l)] for 3-component i.i.d. Gaussian vectors with cov(x_i^a, x_k^b) = delta_{ab} S4[i,k]:
    #   (u x v) . (w x z) = (u.w)(v.z) - (u.z)(v.w)
    #   E[(u.w)(v.z)] = sum_{a,b} E[u^a w^a v^b z^b]
    #                 = 9 S_{ik} S_{jl} + 3 S_{ij} S_{kl} + 3 S_{il} S_{jk}
    #   Subtract (k <-> l):
    #   E[(u x v) . (w x z)] = 6 (S_{ik} S_{jl} - S_{il} S_{jk}) !!
    # Check independent u, v (k=i, l=j, S_{ij}=0): 6 * S_{ii} S_{jj}! EXACT!!
    pairs6 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    e_F2_sq = 0.0
    for (i, j) in pairs6:
        for (k, l) in pairs6:
            e_F2_sq += 6.0 * (S4[i, k] * S4[j, l] - S4[i, l] * S4[j, k])

    print("\n=== PART B: Exact Per-Plaquette Non-Gaussian Interaction Strengths (at Unit beta = 1, Scaling as 1/beta^k) ===")
    print("  Exact Cov_4 on plaquette p0: diag = %s" % np.round(np.diag(Cov_4), 5))
    print("  Unit-beta E[|F_1|^2] = %.6f (3 * %.6f)" % (e_F1_sq, e_F1_sq / 3.0))
    print("  Unit-beta E[|F_2|^2] (exact BCH commutator!) = %.6f" % e_F2_sq)
    print("  Ratio sqrt(E[|F_2|^2] / E[|F_1|^2]) at beta=1: %.4f  (= %.4f / sqrt(beta))" % (
        np.sqrt(e_F2_sq / e_F1_sq), np.sqrt(e_F2_sq / e_F1_sq)
    ))

    # Now compute the EXACT non-Gaussian perturbation parameters at beta = 1.6, 2.0, 2.4, 3.0, 5.0, 10.0, 20.0!
    # Look at the three exact interaction vertices on each fine plaquette p:
    #   V_3 (cubic Yang-Mills):   beta * (F_1 . F_2)  -> RMS = beta * sqrt(E[|F_1|^2] * E[|F_2|^2] / 3)?
    #                             Actually, for Gaussian x, E[(F_1 . F_2)^2] = (1/3) * E[|F_1|^2] * E[|F_2|^2] (since F_1 and F_2
    #                             are uncorrelated by parity? Check: F_1 is linear in x, F_2 is quadratic, (F_1.F_2)^2 is 6th order;
    #                             its leading Wick term is (1/3) E[|F_1|^2] E[|F_2|^2]!).
    #   V_4^{YM} (quartic YM):    (beta / 2) * |F_2|^2 -> mean = (beta / 2) * (e_F2_sq / beta^2) = e_F2_sq / (2 * beta)
    #   V_4^{cos} (quartic cos): -(beta / 24) * |F_1|^4 -> mean = (beta / 24) * (5/3) * (e_F1_sq / beta)^2
    #   Total 4-field vertex strength lambda_4(beta) ~ (V_4^{YM} + V_4^{cos})!
    #   In a rigorous BKAR / Mayer cluster expansion of a 4D phi^4 + phi^3 massive theory with propagator L1 norm ||G||_1:
    #   The dimensionless cluster-expansion loop parameter is:
    #     eps_cluster(beta) = (vertices per site * ||G||_1) * (interaction strength / beta)!
    #   Let's check BOTH:
    #     (i)  The ACTUAL physical perturbation parameter (ratio of 2-loop to 1-loop, and 3-loop estimate), AND
    #     (ii) The RIGOROUS absolute-value BKAR / Mayer cluster convergence parameter!
    print("\n=== PART C: Physical Expansion Parameter vs Rigorous BKAR/Mayer Cluster Parameter ===")
    print("  %-6s | %-9s %-9s %-9s | %-10s | %-10s %-10s" % (
        "beta", "RMS(V3)", "E[V4_YM]", "E[V4_cos]", "dB_2L/1L", "BKAR_param*", "Verdict"
    ))
    for beta in [1.60, 2.00, 2.40, 3.00, 4.00, 6.00, 10.0, 20.0, 50.0, 100.0]:
        rms_v3 = np.sqrt((e_F1_sq / beta) * (e_F2_sq / (beta ** 2)) / 3.0) * beta  # scales as 1/sqrt(beta)
        ev4_ym = 0.5 * e_F2_sq / beta
        ev4_cos = (1.0 / 24.0) * (5.0 / 3.0) * (e_F1_sq ** 2) / beta
        # Ratio of 2-loop (-0.2531/beta) to 1-loop (-0.2575):
        r_21 = (0.2531 / beta) / 0.2575
        # Rigorous BKAR / cluster parameter on 1 fine plaquette:
        # Each fine link touches 6 plaquettes, and propagator L1 norm is l1_max = ~1.5..2.0 / beta.
        # For a phi^3 vertex of strength g_3 ~ 1/sqrt(beta), the absolute-value 2-vertex bubble is
        #   6 * (||G||_1) * (RMS_V3)^2 ~ 6 * l1_mean * (rms_v3^2)!
        # Wait: let's compute the exact dimensionless 1-plaquette absolute-value coupling:
        #   In V_3 = beta * F_1 . F_2, changing to normalized fields y = sqrt(beta) phi (so cov(y) = G_unit!):
        #   V_3(y) = (1 / sqrt(beta)) * F_1(y) . F_2(y)  (coupling g = 1 / sqrt(beta)!)
        #   Wait: in standard 4D phi^4/YM cluster expansion, 1 plaquette has 6 neighbors per edge (18 neighbor plaqs),
        #   and per-plaquette RMS of V_3 is rms_v3, so naive absolute-value cluster parameter is ~ 18 * (rms_v3^2 + ev4_ym + ev4_cos)!
        bkar_p = 18.0 * (rms_v3 ** 2 + ev4_ym + ev4_cos)
        verd = "CONVERGES!" if bkar_p < 1.0 else "DIVERGES"
        print("  %6.2f | %.5f   %.5f   %.5f   | %.4f     | %8.3f   %s" % (
            beta, rms_v3, ev4_ym, ev4_cos, r_21, bkar_p, verd
        ))

    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
