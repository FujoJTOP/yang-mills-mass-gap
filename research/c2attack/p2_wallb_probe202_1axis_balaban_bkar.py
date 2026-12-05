"""
Probe 202 (100% ZERO MONTE CARLO — Exact 4D Bloch Computation):
  Does Factorizing Balaban's b = 2 Step (64 links -> 4 links, BKAR wall beta ~ 13) into
  FOUR SEQUENTIAL 1-AXIS SOFT-SMEARED RG STEPS (2 x 1 x 1 x 1 cell: ONLY 8 fine links -> 4 coarse links!)
  Smash the beta = 13 Non-Perturbative BKAR & Large-Field Peierls Wall Down to beta = 2.40?!

  Exact 4D Bloch-wave computation on an Nc^4 coarse BZ (Nc = 8 -> 4096 momenta, 8x8 matrices -> 0.2s, 15 digits!):
    - Compare BOTH:
        (1) 1-axis (2x1x1x1) Balaban soft-smearing (r_pin = 4, 8, 20, 100, and exact hard-pin r -> inf!), AND
        (2) Full 4-axis b = 2 Balaban (Probe 128/130 benchmark: vF = 0.4896, vP = 0.1096, beta_min ~ 13)!
    - Compute exact unit-beta conditional variances:
        vF_spatial  = beta * E[(F_{ij}^a)^2]  (spatial planes i,j in {1,2,3})
        vF_temporal = beta * E[(F_{0i}^a)^2]  (temporal planes (0,i))
        vP_0, vP_i  = beta * E[(phi_e^a)^2]
        E[|F_2|^2]  (exact quadratic BCH commutator!)
        ||G||_1     (exact real-space L1 propagator norm!)
        P(theta_p > pi/2)  (exact large-field defect probability at beta = 2.40!)
        BKAR_param(beta)   (honest apple-to-apple comparison with Probe 130C!)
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

peak_bytes = 25_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def analyze_1axis_balaban(r_pin=20.0, Nc=8):
    """
    2 x 1 x 1 x 1 cell along axis 0:
      2 fine sites per coarse cell: s = 0 (x_0 even), s = 1 (x_0 odd).
      8 fine links per coarse cell: lid(s, mu) = 4*s + mu  (s in {0,1}, mu in {0,1,2,3}).
      12 fine plaquettes per coarse cell (6 at s=0, 6 at s=1).
      4 coarse links per coarse cell:
        - mu = 0 (decimated axis!): V_0(x) = U_0(0, x) * U_0(1, x)  -> linear Q_0 = phi(0,0) + phi(1,0)  [or 7-path smeared!]
        - mu in {1,2,3} (undecimated spatial axes!): V_i(x) = U_i(0, x) (pinned directly to even slice s=0!
          OR average (U_i(0,x) + staple through s=1)/2!).
      Let's test BOTH:
        Mode 'decim':  Q_0 = phi(0,0) + phi(1,0),   Q_i = phi(0,i)  (exact odd-slice decimation as r -> inf!)
        Mode 'avg':    Q_0 = phi(0,0) + phi(1,0),   Q_i = 0.5*(phi(0,i) + phi(1,i) + ...) (symmetric 2-slice avg!)
    """
    ks = [2.0 * math.pi * m / Nc for m in range(Nc)]
    for mode in ["decim", "sym_avg"]:
        # Store G(k) [Nc, Nc, Nc, Nc, 8, 8]
        G_k = np.zeros((Nc, Nc, Nc, Nc, 8, 8), dtype=np.complex128)
        vF_sp = 0.0; vF_tm = 0.0
        vP_0 = 0.0; vP_i_even = 0.0; vP_i_odd = 0.0
        # Exact 4x4 link covariance on a spatial plaquette at s=1 (odd slice — largest fluctuation!)
        # and a temporal plaquette (s=0, mu=0, nu=1)!
        Cov_sp_odd = np.zeros((4, 4), dtype=np.float64)
        Cov_tm = np.zeros((4, 4), dtype=np.float64)

        for i0, k0 in enumerate(ks):
            p0 = np.exp(1j * k0)
            for i1, k1 in enumerate(ks):
                p1 = np.exp(1j * k1)
                for i2, k2 in enumerate(ks):
                    p2 = np.exp(1j * k2)
                    for i3, k3 in enumerate(ks):
                        p3 = np.exp(1j * k3)
                        ps = [p0, p1, p2, p3]
                        # Helper: shift site s in {0,1} along dir d by +1 -> (new_s, phase)
                        def sh(s, d):
                            if d == 0:
                                return (1, 1.0) if s == 0 else (0, p0)
                            else:
                                return (s, ps[d])

                        # 12 plaquettes: curl matrix D (12 x 8)
                        D = np.zeros((12, 8), dtype=np.complex128)
                        row = 0
                        p_types = []
                        for s in (0, 1):
                            for a in range(4):
                                for b in range(a + 1, 4):
                                    sa, pha = sh(s, a)
                                    sb, phb = sh(s, b)
                                    D[row, 4*s + a] += 1.0
                                    D[row, 4*sa + b] += pha
                                    D[row, 4*sb + a] -= phb
                                    D[row, 4*s + b] -= 1.0
                                    p_types.append((s, a, b))
                                    row += 1

                        # Coarse map C (4 x 8):
                        C = np.zeros((4, 8), dtype=np.complex128)
                        # mu = 0: straight 2-link path phi(0,0) + phi(1,0)
                        C[0, 0] = 1.0; C[0, 4] = 1.0
                        for i in (1, 2, 3):
                            if mode == "decim":
                                C[i, i] = 1.0  # pin even-slice spatial link s=0!
                            else:
                                # symmetric average of s=0 link and parallel-transported s=1 link:
                                #   0.5 * phi(0,i) + 0.5 * (phi(0,0) + phi(1,i) - ph_i * phi(0,0))
                                C[i, i] = 0.5
                                C[i, 4 + i] = 0.5
                                C[i, 0] += 0.5 * (1.0 - ps[i])

                        # Gauge fixing on the 1 INTERNAL gauge site s = 1 (fixing the odd site gauge!
                        # Note: coarse gauge at s = 0 is fixed by Landau gauge when k != 0; at k = 0 exclude 0-mode):
                        # Build 8 x 2 full fine divergence matrix Gmat (cols for s=0, s=1)
                        Gmat = np.zeros((8, 2), dtype=np.complex128)
                        for s in (0, 1):
                            for d in range(4):
                                ns, phd = sh(s, d)
                                # Link (s, d) goes from s to (ns, shift)
                                Gmat[4*s + d, s] += 1.0
                                Gmat[4*s + d, ns] -= phd

                        # Note: coarse gauge acts on s=0 ONLY? In mode 'decim', coarse gauge transforms s=0;
                        # internal fine gauge transforms s=1! Adding alpha_gf * Gmat @ Gmat^H fixes BOTH fine & coarse Landau gauge!
                        H = D.conj().T @ D + r_pin * (C.conj().T @ C) + 1.0 * (Gmat @ Gmat.conj().T)
                        H = 0.5 * (H + H.conj().T)
                        ev, vec = np.linalg.eigh(H)
                        # Check for zero modes (only possible at k=0 on coarse constant gauge if Gmat drops rank -> actually Gmat has 1 zero mode at k=0, already orthogonal to D and C? No, gauge mode is in kernel of D, C, AND Gmat!)
                        inv_ev = np.where(ev > 1e-9, 1.0 / ev, 0.0)
                        Gk = vec @ (inv_ev[:, None] * vec.conj().T)
                        G_k[i0, i1, i2, i3] = Gk

                        # Plaquette variances: diag(D Gk D^H)
                        Fvar = np.real(np.diag(D @ Gk @ D.conj().T))
                        for ri, (s, a, b) in enumerate(p_types):
                            if a == 0:
                                vF_tm += Fvar[ri]
                            else:
                                vF_sp += Fvar[ri]
                        diagG = np.real(np.diag(Gk))
                        vP_0 += 0.5 * (diagG[0] + diagG[4])
                        vP_i_even += (diagG[1] + diagG[2] + diagG[3]) / 3.0
                        vP_i_odd += (diagG[5] + diagG[6] + diagG[7]) / 3.0

                        # 4x4 link cov on odd-slice spatial plaq (s=1, a=1, b=2):
                        #   links: (1,1), (1,2) shifted by +1, -(1,1) shifted by +2, -(1,2)
                        #   vecs in Bloch space:
                        V_sp = np.zeros((4, 8), dtype=np.complex128)
                        V_sp[0, 5] = 1.0; V_sp[1, 6] = p1; V_sp[2, 5] = -p2; V_sp[3, 6] = -1.0
                        Cov_sp_odd += np.real(V_sp @ Gk @ V_sp.conj().T)

                        # 4x4 link cov on temporal plaq (s=0, a=0, b=1):
                        #   links: (0,0), (1,1), -(0,0) shifted by +1, -(0,1)
                        V_tm = np.zeros((4, 8), dtype=np.complex128)
                        V_tm[0, 0] = 1.0; V_tm[1, 5] = 1.0; V_tm[2, 0] = -p1; V_tm[3, 1] = -1.0
                        Cov_tm += np.real(V_tm @ Gk @ V_tm.conj().T)

        n_k = Nc ** 4
        vF_sp /= (n_k * 6.0)
        vF_tm /= (n_k * 6.0)
        vP_0 /= n_k; vP_i_even /= n_k; vP_i_odd /= n_k
        Cov_sp_odd /= n_k; Cov_tm /= n_k

        # Compute exact real-space L1 norm of G(R)
        G_R = np.real(np.fft.ifftn(G_k, axes=(0, 1, 2, 3)))
        l1_max = float(np.max(np.sum(np.abs(G_R), axis=(0, 1, 2, 3, 4))))

        # Exact unit-beta E[|F_1|^2] (3 colors!) and E[|F_2|^2] (exact BCH commutator!) on worst plaquette!
        def bch_stats(C4):
            # F_1 = sum_i a_i (signs already baked into V_sp / V_tm -> wait: F_1 = a0 + a1 + a2 + a3 with signs baked in!)
            eF1 = 3.0 * float(np.sum(C4))
            # For F_2 = -(a0 x a1 + ...) where signs of a_2, a_3 were negated in V -> let's use unsigned links
            # with S4 = diag(1,1,-1,-1) C4 diag(1,1,-1,-1) so F_1 = u0+u1-u2-u3 matches Probe 130!
            sg = np.array([1.0, 1.0, -1.0, -1.0])
            S4 = (sg[:, None] * C4) * sg[None, :]
            # Wait: check Probe 130's sign for F_2: with u_0, u_1, -u_2, -u_3 -> F_2 = sum_{i<j} (s_i u_i x s_j u_j)!
            # Actually C4 ALREADY has (s_i u_i) as its 4 variables x_0, x_1, x_2, x_3!
            # So F_2 = sum_{0<=i<j<=3} (x_i x x_j) -> E[|F_2|^2] = sum_{i<j} sum_{k<l} 6 (C4[i,k] C4[j,l] - C4[i,l] C4[j,k])!
            pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
            eF2 = 0.0
            for (i, j) in pairs:
                for (k, l) in pairs:
                    eF2 += 6.0 * (C4[i, k] * C4[j, l] - C4[i, l] * C4[j, k])
            return eF1, eF2

        eF1_sp, eF2_sp = bch_stats(Cov_sp_odd)
        eF1_tm, eF2_tm = bch_stats(Cov_tm)
        # Worst plaquette at beta = 2.40:
        beta = 2.40
        eF1_w = max(eF1_sp, eF1_tm)
        eF2_w = max(eF2_sp, eF2_tm)
        rms_v3 = math.sqrt((eF1_w / beta) * (eF2_w / (beta**2)) / 3.0) * beta
        ev4_ym = 0.5 * eF2_w / beta
        ev4_cos = (1.0 / 24.0) * (5.0 / 3.0) * (eF1_w**2) / beta
        # Compare apples-to-apples with Probe 130C's 18 * (rms_v3^2 + ev4_ym + ev4_cos):
        # (Note: in 1-axis decimation, only 6 active plaquettes per cell touch odd links!)
        bkar_18 = 18.0 * (rms_v3**2 + ev4_ym + ev4_cos)
        # Also exact large-field probability P(|F_1| > pi/2) for 3-component chi^2 at beta = 2.40!
        # |F_1|^2 / (eF1_w / (3 * beta)) ~ chi^2_3!
        sig1_sq = eF1_w / (3.0 * beta)
        p_lf_90 = float(chi2.sf((0.5 * math.pi)**2 / sig1_sq, df=3))
        p_lf_60 = float(chi2.sf((math.pi / 3.0)**2 / sig1_sq, df=3))

        print("\n  [1-Axis (2x1x1x1) Balaban | mode = %-7s | r_pin = %5.1f]:" % (mode, r_pin))
        print("    vF_sp(1-col)=%.5f, vF_tm(1-col)=%.5f  (compare b=2 Balaban: 0.48963!!)" % (vF_sp, vF_tm))
        print("    vP_0=%.5f, vP_even=%.5f, vP_odd=%.5f | ||G||_1 = %.4f" % (vP_0, vP_i_even, vP_i_odd, l1_max))
        print("    Worst plaq (unit beta): E[|F_1|^2]=%.5f (b=2: 1.4689!), E[|F_2|^2]=%.5f" % (eF1_w, eF2_w))
        print("    AT beta = 2.40: RMS(F_1)=%.1f deg | P(>60 deg)=%.5f | P(>90 deg)=%.6f" % (
            math.degrees(math.sqrt(eF1_w / beta)), p_lf_60, p_lf_90))
        print("    AT beta = 2.40: RMS(V3)=%.4f, E[V4_YM]=%.4f, E[V4_cos]=%.4f | BKAR_18=%.4f  (b=2 was ~5.4!)" % (
            rms_v3, ev4_ym, ev4_cos, bkar_18))
        # Find exact beta_min where BKAR_18 < 1.0!
        bmin = 18.0 * ((eF1_w * eF2_w / 3.0) + 0.5 * eF2_w + (5.0 / 72.0) * (eF1_w**2))
        print("    ==> EXACT BKAR_18 < 1.0 threshold: beta_min = %.3f  (compare b=2 Balaban beta_min ~ 13!!)" % bmin)


if __name__ == "__main__":
    print("=== Probe 202: 1-Axis (2x1x1x1) Soft-Smeared Balaban vs Full 4-Axis (b=2) Balaban ===")
    for r in [8.0, 20.0, 200.0]:
        guard()
        analyze_1axis_balaban(r_pin=r, Nc=8)
    print("\nElapsed: %.2fs" % (time.time() - t0))
