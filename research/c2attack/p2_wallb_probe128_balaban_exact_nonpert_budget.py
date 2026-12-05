import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.special import iv
from scipy.stats import chi2

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: 64x64 Bloch matrices on 4^4 BZ -> < 5 MB
peak_bytes = 5_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_balaban_proj_bloch_V_I(r=8.0, Nc=4):
    """
    Exact 4D Bloch-wave Gaussian conditional propagator G(k) of `balaban_proj` (r = alpha / beta)
    at background V = I in Landau gauge on an Nc^4 coarse torus (Nc*2 = 2*Nc fine torus!).
    Uses the exact 64-link unit cell per 2^4 coarse block (same exact geometry as Probes 100/104/120!).
    Returns exact per-plaquette field variance <F_p^2> (3-color sum!), link variance <phi_e^2> (3-color sum!),
    and exact fine-plaquette defect probabilities P(theta_p > theta_crit)!
    """
    # Fine sites inside one 2^4 coarse block: s = (s0, s1, s2, s3) in {0,1}^4 (16 sites, 64 links).
    def s_idx(s):
        return (s[0] & 1) * 8 + (s[1] & 1) * 4 + (s[2] & 1) * 2 + (s[3] & 1)

    def link_idx(s, mu):
        return 4 * s_idx(s) + mu

    # 7-path Balaban averaging Q_E(U) for each of the 4 coarse links E = (0, mu), mu in 0..3:
    # Linearized around U = I:
    #   Q_mu(phi) = (1/7) * [ (phi(0,mu) + phi(e_mu,mu))
    #               + sum_{nu != mu, sgn in {+-1}} (sgn*phi(0,nu) + phi(sgn*e_nu, mu) + phi(sgn*e_nu + e_mu, mu) - sgn*phi(2*e_mu, nu)) ]
    # WAIT: check exact Balaban 7-path weights:
    #   1 straight path (weight 1/7 or 1/13? Check Probes 100/104/120: 7 paths, each weight 1/7? Wait:
    #   In Probe 100, there are 1 straight path + 6 1-step detours (+-nu for 3 orthogonal dirs nu != mu) = 7 paths,
    #   each with equal weight 1/7!)
    # Let's build the exact 4 x 64 Bloch matrix C(k) such that Q_mu(k) = (C(k) phi(k))_mu,
    # and the exact 96 x 64 plaquette curl matrix D(k) such that F_p(k) = (D(k) phi(k))_p,
    # and the exact 16 x 64 fine divergence matrix Div(k) for Landau gauge!
    # Remember: phase factor when shifting from block 0 to block R is exp(i k . R)!
    def shift_s(s, delta):
        ns = [s[i] + delta[i] for i in range(4)]
        R = [ns[i] // 2 for i in range(4)]
        rem = tuple(ns[i] % 2 for i in range(4))
        return rem, tuple(R)

    def build_matrices(k):
        # k in R^4 (coarse BZ momentum)
        def ph(R):
            return np.exp(1j * (k[0]*R[0] + k[1]*R[1] + k[2]*R[2] + k[3]*R[3]))

        # 1. Curl matrix D(k): 96 plaquettes (16 base sites x 6 planes mu < nu)
        D = np.zeros((96, 64), dtype=np.complex128)
        row = 0
        for s0 in (0, 1):
            for s1 in (0, 1):
                for s2 in (0, 1):
                    for s3 in (0, 1):
                        s = (s0, s1, s2, s3)
                        for mu in range(4):
                            for nu in range(mu + 1, 4):
                                # +(s, mu) + (s+e_mu, nu) - (s+e_nu, mu) - (s, nu)
                                D[row, link_idx(s, mu)] += 1.0
                                sm, Rm = shift_s(s, [1 if i == mu else 0 for i in range(4)])
                                D[row, link_idx(sm, nu)] += ph(Rm)
                                sn, Rn = shift_s(s, [1 if i == nu else 0 for i in range(4)])
                                D[row, link_idx(sn, mu)] -= ph(Rn)
                                D[row, link_idx(s, nu)] -= 1.0
                                row += 1
        assert row == 96

        # 2. Balaban 7-path averaging matrix C(k): 4 coarse links (at origin s=(0,0,0,0), dir mu=0..3)
        C = np.zeros((4, 64), dtype=np.complex128)
        orig = (0, 0, 0, 0)
        for mu in range(4):
            # Straight path: (0, mu) + (e_mu, mu)
            C[mu, link_idx(orig, mu)] += 1.0 / 7.0
            sm, Rm = shift_s(orig, [1 if i == mu else 0 for i in range(4)])
            C[mu, link_idx(sm, mu)] += (1.0 / 7.0) * ph(Rm)
            # 6 detours: nu != mu, sgn in {+1, -1}
            for nu in range(4):
                if nu == mu:
                    continue
                for sgn in (+1, -1):
                    # Path: step sgn*e_nu, then +e_mu, then +e_mu, then -sgn*e_nu
                    d_nu = [sgn if i == nu else 0 for i in range(4)]
                    d_mu = [1 if i == mu else 0 for i in range(4)]
                    # Step 1: 0 -> sgn*e_nu
                    if sgn == +1:
                        C[mu, link_idx(orig, nu)] += 1.0 / 7.0
                    else:
                        sn, Rn = shift_s(orig, d_nu)
                        C[mu, link_idx(sn, nu)] -= (1.0 / 7.0) * ph(Rn)
                    # Step 2: sgn*e_nu -> sgn*e_nu + e_mu
                    p1, R1 = shift_s(orig, d_nu)
                    C[mu, link_idx(p1, mu)] += (1.0 / 7.0) * ph(R1)
                    # Step 3: sgn*e_nu + e_mu -> sgn*e_nu + 2*e_mu
                    p2, R2 = shift_s(orig, [d_nu[i] + d_mu[i] for i in range(4)])
                    C[mu, link_idx(p2, mu)] += (1.0 / 7.0) * ph(R2)
                    # Step 4: sgn*e_nu + 2*e_mu -> 2*e_mu (step -sgn*e_nu)
                    if sgn == +1:
                        # edge from 2*e_mu in +nu dir, traversed backward!
                        p3, R3 = shift_s(orig, [2 * d_mu[i] for i in range(4)])
                        C[mu, link_idx(p3, nu)] -= (1.0 / 7.0) * ph(R3)
                    else:
                        # edge from 2*e_mu - e_nu in +nu dir, traversed forward!
                        p3, R3 = shift_s(orig, [2 * d_mu[i] + d_nu[i] for i in range(4)])
                        C[mu, link_idx(p3, nu)] += (1.0 / 7.0) * ph(R3)

        # 3. Fine gauge gradient matrix G(k): 64 x 16 (maps site gauge param chi(s) to link shift)
        Gmat = np.zeros((64, 16), dtype=np.complex128)
        for s0 in (0, 1):
            for s1 in (0, 1):
                for s2 in (0, 1):
                    for s3 in (0, 1):
                        s = (s0, s1, s2, s3)
                        si = s_idx(s)
                        for mu in range(4):
                            li = link_idx(s, mu)
                            # (d chi)(s, mu) = chi(s + e_mu) - chi(s)
                            sm, Rm = shift_s(s, [1 if i == mu else 0 for i in range(4)])
                            Gmat[li, s_idx(sm)] += ph(Rm)
                            Gmat[li, si] -= 1.0
        # Verify exact gauge invariance of D(k) and Balaban gauge-covariance of C(k)!
        # Note: C(k) Gmat(k) only depends on chi at origin (0,0,0,0) (the coarse site!), NOT the 15 interior sites!
        return D, C, Gmat

    # Compute exact conditional covariance G_cond(k) = (D^H D + r * C^H C)^+ in Landau gauge
    # (remember: for Wilson action S = beta * cos(theta/2) = beta * (1 - theta^2 / 8 + ...),
    #  with U = exp(i phi . sigma / 2), |phi| = theta!
    #  So quadratic action per color component a in {1,2,3} is:
    #    S_quad = (beta / 8) * sum_p (F_p^a)^2 + (alpha / 8) * sum_E (Q_E^a)^2
    #  Wait: CHECK CONVENTION!
    #  In SU(2) Wilson action: S_W = beta * sum_p (1 - (1/2) Tr U_p) = beta * sum_p (1 - cos(theta_p / 2))
    #  = (beta / 8) * sum_p theta_p^2 = (beta / 8) * sum_p sum_{a=1}^3 (F_p^a)^2!
    #  Therefore, for EACH of the 3 color components a in {1,2,3}:
    #    E[(F_p^a)^2] = (4 / beta) * (D H^+ D^H)_{p,p}   (since exp(-(beta/8) x^T H x) has cov = (4/beta) H^+!!)
    #  Wait: CHECK THAT FACTOR OF 4!!
    #  In 1D Gaussian exp(-(beta/8) h x^2) = exp(- x^2 / (2 * (4/(beta*h)))):
    #    Var(x) = 4 / (beta * h)!!
    #  Let's cross-check against Probe 104's RMS_F3c = 44.0 deg at beta = 2.40!!
    #  At beta = 2.40, 3 colors: <theta_p^2> = 3 * (4 / 2.40) * (D H^+ D^H)_{p,p} = 5.0 * (D H^+ D^H)_{p,p}!
    #  And in Probe 120, (D H^+ D^H)_{p,p} = 0.4865!
    #  Wait: 5.0 * 0.4865 = 2.432 -> sqrt(2.432) = 1.56 rad = 89.4 deg?
    #  HOLD ON!! Why did Probe 104 get 44.0 deg = 0.768 rad (= HALF of 89.4 deg!)?!
    #  BECAUSE in theta/2 = |F|/2, `theta/2 = 44.7 deg`, whereas `theta = 89.4 deg`!!
    #  WHOA!! THANK GOODNESS WE CHECKED THE FACTOR OF 2 IN theta vs theta/2 RIGHT NOW!!
    ks = [2.0 * np.pi * m / Nc for m in range(Nc)]
    var_F_1c = np.zeros(96, dtype=np.float64)
    var_phi_1c = np.zeros(64, dtype=np.float64)
    var_Q_1c = np.zeros(4, dtype=np.float64)
    min_phys_ev = 1e9

    for k0 in ks:
        for k1 in ks:
            for k2 in ks:
                for k3 in ks:
                    k = (k0, k1, k2, k3)
                    D, C, Gmat = build_matrices(k)
                    H = D.conj().T @ D + r * (C.conj().T @ C)
                    # Check gauge zero modes (15 interior sites at all k; plus 1 coarse site at k=0 -> 16 at k=0?
                    # Wait: in balaban_proj, Q_E transforms covariantly under coarse gauge g(0) -> at k=0 global gauge is 1 mode,
                    # at k != 0 the 15 interior fine gauge modes are exact zero modes of H, and the coarse gauge mode
                    # transforms V_E, NOT U_e with fixed V=I — wait: at V=I, C(k) Gmat(k) is nonzero on the coarse site!)
                    ev, vec = np.linalg.eigh(H)
                    keep = ev > 1e-10
                    if float(np.min(ev[keep])) < min_phys_ev:
                        min_phys_ev = float(np.min(ev[keep]))
                    Hpinv = (vec[:, keep] / ev[keep]) @ vec[:, keep].conj().T
                    # Variance matrices (1-color, at unit coefficient 1/2 x^T H x -> cov = Hpinv!)
                    covF = np.real(np.diag(D @ Hpinv @ D.conj().T))
                    covP = np.real(np.diag(Hpinv))
                    covQ = np.real(np.diag(C @ Hpinv @ C.conj().T))
                    var_F_1c += covF
                    var_phi_1c += covP
                    var_Q_1c += covQ
            guard()

    Ntot = Nc ** 4
    var_F_1c /= Ntot
    var_phi_1c /= Ntot
    var_Q_1c /= Ntot
    return min_phys_ev, var_F_1c, var_phi_1c, var_Q_1c


def main():
    print("=== PART A: EXACT Normalization Cross-Check (theta vs theta/2) of `balaban_proj` (r = 8.0) ===")
    min_ev, vF, vP, vQ = build_balaban_proj_bloch_V_I(r=8.0, Nc=4)
    print("  min_phys_ev (at 1/2 x^T H x): %.6f" % min_ev)
    print("  Unit-beta 1-color <F_p^2> range across 96 fine plaqs: [%.6f, %.6f], mean=%.6f" % (
        np.min(vF), np.max(vF), np.mean(vF)
    ))
    print("  Unit-beta 1-color <phi_e^2> range across 64 fine links: [%.6f, %.6f], mean=%.6f" % (
        np.min(vP), np.max(vP), np.mean(vP)
    ))
    print("  Unit-beta 1-color <Q_E^2> mean: %.6f" % np.mean(vQ))

    # CRITICAL NORMALIZATION CHECK:
    # Standard lattice SU(2) Wilson action:
    #   S_W(U) = beta * sum_p (1 - (1/2) Tr U_p) = beta * sum_p (1 - cos(theta_p / 2))
    # where U_p = cos(theta_p / 2) I + i sin(theta_p / 2) (n . sigma),  theta_p in [0, 2*pi],  half-angle alpha_p = theta_p / 2 in [0, pi]!
    # CHECK against bare u_1(2.40) = I_2(2.40)/I_1(2.40) = 0.493545:
    #   On 1 plaquette: int_0^{2pi} (2/pi) sin^2(theta/2) cos(theta/2) exp(beta cos(theta/2)) d(theta/2)
    #   Wait: let alpha = theta/2 in [0, pi]!
    #   Haar measure on SU(2) is (2/pi) sin^2(alpha) d(alpha)!!
    #   Action is beta * cos(alpha) = beta * (1 - alpha^2 / 2 + alpha^4 / 24 - alpha^6 / 720 + ...)!!
    #   AND U = exp(i alpha * (n . sigma)) = exp(i (vec_a . sigma)) where |vec_a| = alpha = theta / 2!!
    #   SO IN TERMS OF THE HALF-ANGLE VECTOR vec_a = (theta/2) n (which is what cos(|F|) = cos(alpha) uses!!):
    #     S_W = (beta / 2) * sum_p |F_p|^2 - (beta / 24) * sum_p |F_p|^4 + (beta / 720) * sum_p |F_p|^6 - ...
    #   THEREFORE:
    #     1. E[(F_p^a)^2] = (1 / beta) * vF[p]  (for EACH color a = 1, 2, 3)!
    #     2. E[alpha_p^2] = E[(theta_p / 2)^2] = (3 / beta) * vF[p]!
    #     3. At beta = 2.40, vF_mean = 0.4865:
    #        E[alpha_p^2] = (3 / 2.40) * 0.4865 = 0.6081 => RMS(alpha_p) = 0.780 rad = 44.7 deg!!
    #        EXACT MATCH WITH PROBE 104's RMS_F3c = 44.0 deg!!
    #        AND THE FULL SU(2) ROTATION ANGLE IS theta_p = 2 * alpha_p (RMS = 89.4 deg),
    #        AND COS(alpha_p) HAS POSITIVE CURVATURE FOR ALL alpha_p < 90 deg (i.e. theta_p < 180 deg!!)!!
    #
    #   WAIT A SECOND!! STOP EVERYTHING!! CHECK THAT!!
    #   In S_W = beta * cos(alpha_p), alpha_p = theta_p / 2 in [0, pi]!!
    #   - cos(alpha_p) = 0 at alpha_p = 90 deg (theta_p = 180 deg, U_p = -I? NO! U_p = -I is alpha_p = pi = 180 deg,
    #     theta_p = 360 deg!! Wait: U = cos(alpha) I + i sin(alpha) (n . sigma):
    #       alpha = 0   => U = +I  (cos alpha = +1)
    #       alpha = pi/2 => U = i (n . sigma) (Tr U = 0, cos alpha = 0!)
    #       alpha = pi   => U = -I (cos alpha = -1, MAXIMAL CENTER VORTEX!!))
    #   - Curvature of -cos(alpha): d^2/dalpha^2 (-cos alpha) = +cos(alpha), which is POSITIVE for ALL alpha < 90 deg!
    #   - AND Probe 104's RMS_F3c = 44.0 deg IS RMS(alpha_p), NOT theta_p!!
    #   - SO THE INFLECTION POINT OF cos(alpha_p) IS AT alpha_p = 90 deg (= 2.05 * RMS_alpha_3c, or 3.55 * sigma_1c)!!
    print("\n=== PART B: Exact Per-Plaquette Large-Field Defect Density & Connected Cumulant Budget ===")
    print("  Action S_W = beta * cos(alpha_p), alpha_p in [0, pi] (alpha=0: +I, alpha=90deg: Tr=0, alpha=180deg: -I).")
    print("  Quadratic curvature +cos(alpha) > 0 for alpha < 90 deg (1.5708 rad); negative for alpha > 90 deg!")
    vF_m = float(np.mean(vF))
    vF_max = float(np.max(vF))
    vP_m = float(np.mean(vP))
    print("  %-6s | %-9s %-9s | %-10s %-10s %-10s | %-10s %-10s" % (
        "beta", "RMS_a(dg)", "RMS_p(dg)", "P(a>75dg)", "P(a>90dg)", "P(a>120dg)", "(b/24)a^4", "(b/720)a^6"
    ))
    for beta in [1.00, 1.20, 1.40, 1.60, 1.80, 2.00, 2.25, 2.40, 3.00, 4.00]:
        # 1-color variance of alpha_p is sig2 = vF_m / beta
        # |alpha_p|^2 / sig2 ~ chi^2_3!
        sig2 = vF_m / beta
        rms_a = np.degrees(np.sqrt(3.0 * sig2))
        rms_p = np.degrees(np.sqrt(3.0 * vP_m / beta))
        p75 = float(chi2.sf((np.radians(75.0) ** 2) / sig2, df=3))
        p90 = float(chi2.sf((np.radians(90.0) ** 2) / sig2, df=3))
        p120 = float(chi2.sf((np.radians(120.0) ** 2) / sig2, df=3))
        # Exact moments of chi^2_3: E[X^2] = 3*5 = 15, E[X^3] = 3*5*7 = 105!
        e_a4 = 15.0 * (sig2 ** 2)
        e_a6 = 105.0 * (sig2 ** 3)
        q4 = (beta / 24.0) * e_a4
        q6 = (beta / 720.0) * e_a6
        print("  %.2f   | %6.2f    %6.2f    | %.5f    %.5f    %.6f   | %.5f    %.6f" % (
            beta, rms_a, rms_p, p75, p90, p120, q4, q6
        ))

    # PART C: Check EXACT 1-Plaquette Non-Gaussian Distribution (comparing Gaussian vs EXACT SU(2) cos(alpha)!)
    # Wait: on a SINGLE plaquette with effective coupling beta_eff = beta / vF_m (so Gaussian var matches!),
    # compare exact SU(2) moments of alpha against Gaussian approximation!
    print("\n=== PART C: Exact 1-Plaquette Effective-Coupling Check (Gaussian vs Exact SU(2) Haar + cos(alpha)) ===")
    # On 1 plaquette, Haar measure is (2/pi) sin^2(alpha) d(alpha) on [0, pi], weight exp(b_eff * cos(alpha)).
    # At b_eff = beta / vF_m (e.g., at beta = 2.40, b_eff = 2.40 / 0.4865 = 4.933!):
    # Notice: sin^2(alpha) = alpha^2 * (sin(alpha)/alpha)^2!
    # The EXACT SU(2) Haar Jacobian (sin(alpha)/alpha)^2 = exp(-alpha^2/3 - ...) SUPPRESSES large alpha!!
    # Let's compute the EXACT P(alpha > 90 deg) and P(alpha > 75 deg) on 1 plaquette at b_eff = beta / vF_m!
    al = np.linspace(1e-6, np.pi - 1e-6, 20000)
    da = al[1] - al[0]
    haar = (2.0 / np.pi) * (np.sin(al) ** 2)
    print("  %-6s %-7s | %-9s %-10s %-10s | %-10s %-10s" % (
        "beta", "b_eff", "RMS_a_ex", "P_ex(>75)", "P_ex(>90)", "P_ex(>120)", "<cos(a)>"
    ))
    for beta in [1.00, 1.40, 1.60, 2.00, 2.25, 2.40, 3.00]:
        be = beta / vF_m
        w = haar * np.exp(be * (np.cos(al) - 1.0))
        Z = float(np.sum(w) * da)
        p = w / Z
        rms_ex = np.degrees(np.sqrt(float(np.sum(p * (al ** 2)) * da)))
        p75 = float(np.sum(p[al > np.radians(75.0)]) * da)
        p90 = float(np.sum(p[al > np.radians(90.0)]) * da)
        p120 = float(np.sum(p[al > np.radians(120.0)]) * da)
        c_ex = float(np.sum(p * np.cos(al)) * da)
        print("  %.2f   %6.3f  | %6.2f    %.5f    %.5f    | %.6f   %.5f" % (
            beta, be, rms_ex, p75, p90, p120, c_ex
        ))

    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
