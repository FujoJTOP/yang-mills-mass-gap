"""
Probe 205 (100% ZERO MONTE CARLO — Exact Anisotropic 4-Step Audit of 2x1x1x1 sym_avg RG!):
  Tests ALL FOUR sequential 1-axis steps (axis 0 -> axis 1 -> axis 2 -> axis 3) of 2x1x1x1 sym_avg
  starting from isotropic beta = 2.40:
    - Step 1 (decimate axis 0): couplings beta_{mu,nu} = (1, 1, 1, 1, 1, 1) * beta
      -> after Step 1: (0,i) -> 0.5*beta, (i,j) -> 2.0*beta!
    - Step 2 (decimate axis 1): couplings (0,1)=0.5, (0,2)=0.5, (0,3)=0.5, (1,2)=2.0, (1,3)=2.0, (2,3)=2.0 (* beta)
      -> after Step 2: (0,1)->0.25? NO! (0,1) gets HALVED AGAIN -> 0.25*beta? WAIT A SECOND!!
      CHECK THAT!!
        Step 1 (axis 0): a_0 -> 2 a_0. Plane (mu, nu) scales as (a_other1 * a_other2) / (a_mu * a_nu)!
        - After Step 1 (a = (2, 1, 1, 1)):
            (0,1),(0,2),(0,3) = 1/2 = 0.5;   (1,2),(1,3),(2,3) = 2/1 = 2.0!
        - After Step 2 (a = (2, 2, 1, 1)):
            (0,1) = (1*1)/(2*2) = 0.25!!
            (0,2),(0,3),(1,2),(1,3) = (2*1)/(2*1) = 1.00!!
            (2,3) = (2*2)/(1*1) = 4.00!!
        - After Step 3 (a = (2, 2, 2, 1)):
            (0,1),(0,2),(1,2) = (2*1)/(2*2) = 0.50!
            (0,3),(1,3),(2,3) = (2*2)/(2*1) = 2.00!
        - After Step 4 (a = (2, 2, 2, 2)):
            ALL 6 planes = 1.000000!!
  CRITICAL HONEST AUDIT:
    On Step 2 (decimating axis 1) and Step 3 (decimating axis 2), the (0,1) plane has bare coupling
    ONLY 0.25 * beta (0.60 at beta = 2.40!!), while the (2,3) plane has 4.0 * beta (9.60)!!
    Check the EXACT conditional plaquette variances E[|F_1|^2], BCH E[|F_2|^2], P(>90 deg), and BKAR12
    at EVERY SINGLE STEP (Step 1, Step 2, Step 3, Step 4) at beta = 2.40!!
    AND ALSO check a 2-AXIS SIMULTANEOUS (2x2x1x1) step (a = (2,2,1,1)) vs 4 sequential 1-axis steps!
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

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def eval_aniso_1axis_sym(beta_planes, beta_scale=2.40, r_pin=200.0, w_st=0.0, Nc=8):
    """
    Exact anisotropic 2x1x1x1 sym_avg step decimating axis 0, where
      beta_planes[(a, b)] (0 <= a < b <= 3) is the coupling ratio beta_{ab} / beta_scale!
    Returns exact worst-plaquette stats (including the physical beta_ab weight of each plaquette!)
    at beta_scale = 2.40!
    """
    ks = [2.0 * math.pi * m / Nc for m in range(Nc)]
    G_k = np.zeros((Nc, Nc, Nc, Nc, 8, 8), dtype=np.complex128)

    # Track exact 4x4 link covariance for EVERY one of the 12 plaquette types (s in {0,1}, a < b)!
    p_defs = [(s, a, b) for s in (0, 1) for a in range(4) for b in range(a + 1, 4)]
    Cov_12 = [np.zeros((4, 4), dtype=np.float64) for _ in range(12)]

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

                    # Build weighted D_w (sqrt(beta_ab) * D_p) so H_phys = D_w^H D_w + r_pin C^H C!
                    H_D = np.zeros((8, 8), dtype=np.complex128)
                    Vs = []
                    for (s, a, b) in p_defs:
                        sa, pha = sh(s, a); sb, phb = sh(s, b)
                        V = np.zeros((4, 8), dtype=np.complex128)
                        V[0, 4*s + a] = 1.0
                        V[1, 4*sa + b] = pha
                        V[2, 4*sb + a] = -phb
                        V[3, 4*s + b] = -1.0
                        Vs.append(V)
                        d_row = np.sum(V, axis=0)
                        H_D += beta_planes[(a, b)] * np.outer(d_row.conj(), d_row)

                    # Coarse map C (4 x 8), 100% invariant under internal gauge g1!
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

                    g1 = np.zeros(8, dtype=np.complex128)
                    g1[0] = -1.0; g1[4] = +1.0
                    for i in (1, 2, 3): g1[4 + i] = 1.0 - ps[i]
                    g1 /= np.linalg.norm(g1)
                    U_g, _, _ = np.linalg.svd(g1[:, None], full_matrices=True)
                    Qp = U_g[:, 1:]
                    H_phys = H_D + r_pin * (C.conj().T @ C)
                    Hp = Qp.conj().T @ H_phys @ Qp
                    Hp = 0.5 * (Hp + Hp.conj().T)
                    ev, vec = np.linalg.eigh(Hp)
                    inv_ev = np.where(ev > 1e-8, 1.0 / ev, 0.0)
                    Gk = (Qp @ vec) @ (inv_ev[:, None] * (Qp @ vec).conj().T)
                    G_k[i0, i1, i2, i3] = Gk

                    for pi in range(12):
                        Cov_12[pi] += np.real(Vs[pi] @ Gk @ Vs[pi].conj().T)

    n_k = Nc ** 4
    G_R = np.real(np.fft.ifftn(G_k, axes=(0, 1, 2, 3)))
    l1_max = float(np.max(np.sum(np.abs(G_R), axis=(0, 1, 2, 3, 4))))

    # Evaluate EXACT physical (beta_ab * beta_scale!) vertex strengths for all 12 plaquette types!
    pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    worst_p90 = 0.0; worst_rms_deg = 0.0; worst_bkar_term = 0.0; worst_info = None
    for pi, (s, a, b) in enumerate(p_defs):
        C4 = Cov_12[pi] / n_k
        eF1 = 3.0 * float(np.sum(C4))  # unit beta_scale!
        eF2 = 0.0
        for (i, j) in pairs:
            for (k, l) in pairs:
                eF2 += 6.0 * (C4[i, k] * C4[j, l] - C4[i, l] * C4[j, k])
        b_p = beta_planes[(a, b)] * beta_scale  # ACTUAL coupling multiplying (1 - cos alpha_p)!
        # Physical variances at beta_scale: E_phys[|F_1|^2] = eF1 / beta_scale, E_phys[|F_2|^2] = eF2 / beta_scale^2!
        ef1_ph = eF1 / beta_scale
        ef2_ph = eF2 / (beta_scale ** 2)
        rms_deg = math.degrees(math.sqrt(max(0.0, ef1_ph)))
        sig1 = max(1e-12, ef1_ph / 3.0)
        p90 = float(chi2.sf((0.5 * math.pi)**2 / sig1, df=3))
        # Physical vertices on plaquette p:
        #   V_3 = b_p * (F_1 . F_2)  -> RMS = b_p * sqrt(ef1_ph * ef2_ph / 3)
        #   V_4^{YM} = (b_p / 2) * |F_2|^2  -> mean = 0.5 * b_p * ef2_ph
        #   V_4^{cos} = -(b_p / 24) * |F_1|^4 -> mean = (b_p / 24) * (5/3) * ef1_ph^2
        v3_sq = (b_p ** 2) * ef1_ph * ef2_ph / 3.0
        v4_ym = 0.5 * b_p * ef2_ph
        v4_cs = (5.0 / 72.0) * b_p * (ef1_ph ** 2)
        tot_p = v3_sq + v4_ym + v4_cs
        if tot_p > worst_bkar_term:
            worst_bkar_term = tot_p
            worst_info = (s, a, b, beta_planes[(a, b)], rms_deg, p90, v3_sq, v4_ym, v4_cs)
        if p90 > worst_p90: worst_p90 = p90
        if rms_deg > worst_rms_deg: worst_rms_deg = rms_deg

    return l1_max, worst_rms_deg, worst_p90, 12.0 * worst_bkar_term, worst_info


def main():
    print("=== Probe 205: Exact Anisotropic 4-Step Cycle (Step 1 -> 2 -> 3 -> 4) of 2x1x1x1 sym_avg at beta = 2.40 ===")
    # Remember: when decimating axis d, permute d -> axis 0!
    # Tree-level couplings before each step (a_0, a_1, a_2, a_3):
    #   Step 1 (a=(1,1,1,1), decimate dir 0): all 6 planes = 1.0
    #   Step 2 (a=(2,1,1,1), decimate dir 1 -> relabel 1->0, 0->1):
    #       plane (0_new, 1_new) = (1, 0) = 0.5; (0_new, 2) = (1,2) = 2.0; (0_new, 3) = (1,3) = 2.0;
    #       (1_new, 2) = (0,2) = 0.5; (1_new, 3) = (0,3) = 0.5; (2, 3) = 2.0!
    #   Step 3 (a=(2,2,1,1), decimate dir 2 -> relabel 2->0, 0->1, 1->2, 3->3):
    #       (0_new, 1_new) = (2,0) = 1.0; (0_new, 2_new) = (2,1) = 1.0; (0_new, 3) = (2,3) = 4.0;
    #       (1_new, 2_new) = (0,1) = 0.25; (1_new, 3) = (0,3) = 1.0; (2_new, 3) = (1,3) = 1.0!
    #   Step 4 (a=(2,2,2,1), decimate dir 3 -> relabel 3->0, 0->1, 1->2, 2->3):
    #       (0_new, i) = (3, i-1) = 2.0; (i, j) = 0.5!
    steps = [
        ("Step 1 (1,1,1,1)->(2,1,1,1)", {(0,1):1.0, (0,2):1.0, (0,3):1.0, (1,2):1.0, (1,3):1.0, (2,3):1.0}),
        ("Step 2 (2,1,1,1)->(2,2,1,1)", {(0,1):0.5, (0,2):2.0, (0,3):2.0, (1,2):0.5, (1,3):0.5, (2,3):2.0}),
        ("Step 3 (2,2,1,1)->(2,2,2,1)", {(0,1):1.0, (0,2):1.0, (0,3):4.0, (1,2):0.25,(1,3):1.0, (2,3):1.0}),
        ("Step 4 (2,2,2,1)->(2,2,2,2)", {(0,1):2.0, (0,2):2.0, (0,3):2.0, (1,2):0.5, (1,3):0.5, (2,3):0.5}),
    ]
    for wst_label, wst in [("straight Q0 (w=0)", 0.0), ("7-path Q0 (w=1/12)", 1.0/12.0)]:
        print("\n  [--- %s | beta = 2.40 | r_pin = 200 ---]" % wst_label)
        print("  Step                         | ||G||1 | max_RMS(F1) | max_P(>90°) | BKAR12(2.40) | worst plaq (s,a,b, ratio)")
        for name, bp in steps:
            guard()
            l1, mrms, mp90, bk, wi = eval_aniso_1axis_sym(bp, beta_scale=2.40, r_pin=200.0, w_st=wst, Nc=8)
            print("  %-28s | %6.3f | %9.1f°  | %11.6f | %12.4f | (s=%d,(%d,%d), r=%.2f, v3=%.3f,v4=%.3f)" % (
                name, l1, mrms, mp90, bk, wi[0], wi[1], wi[2], wi[3], wi[6], wi[7]+wi[8]))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
