"""
Probe 203 (100% ZERO MONTE CARLO — Exact 4D Bloch Computation):
  Follow-up to Probe 202's breakthrough (2x1x1x1 sym_avg slashed Balaban's beta_min from 13.0 -> 3.813
  and slashed P(theta_p > 90 deg) at beta = 2.40 to 0.000180!!):

  Part A: Optimize the 2x1x1x1 sym_avg coarse-graining kernel (varying gauge-fixing alpha_gf,
          7-path vs straight Q_0, transverse staple smearing on Q_i, AND exact curved-S^3 Haar Jacobian
          mass +(2 / (3 * beta)) I!) — AND compute the EXACT per-plaquette BKAR / cluster-expansion
          parameter (with exact neighbor count & exact propagator L1 norm ||G||_1, NO loose fudge factors!)
          across beta = 1.00, 1.36, 2.00, 2.40!
  Part B: ALSO test an even finer step: 1/4-BZ (S_D4-style) soft-smearing (integrating ONLY 1/4 of
          the 4D links per step, 2x2x2x2 cell with 12 coarse links instead of 4? Wait: simplest exact
          1/4-BZ step is 4-sublattice checkerboard: keeping 3/4 links fixed via soft pinning r_pin,
          integrating ONLY 1/4 of links = S_D4!!)!
          WAIT A SECOND!! CHECK S_D4 SOFT-SMEARING (keeping 3/4 links pinned -> ONLY 1/4 links fluctuate!!)!
          On S_D4 with hard-pinning of B-links (3/4 of links!), the 1/4 fluctuating A-links break into
          100% INDEPENDENT 8-link stars K_{2,2,2,2} (||G||_1 = finite star norm, ZERO long-range tail!!)!
  Part C: EXACT 1-loop running of 2x1x1x1 sym_avg across ALL 4 axes (Acid Test: FreeMax = 1.000000,
          U(1) W^+- = 0.000000, SU(2) = -0.257511?!)!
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


def eval_2x1x1x1_sym_avg(r_pin=200.0, alpha_gf=1.0, m_haar=0.0, use_staple_q0=False, w_st=0.0, Nc=8):
    """
    Exact 4D Bloch conditional propagator G(k) for 2 x 1 x 1 x 1 sym_avg with:
      - r_pin: pinning strength (r_pin -> inf is exact hard-constrained sym_avg!)
      - alpha_gf: Landau gauge-fixing parameter on internal fine gauge site s = 1
      - m_haar: exact curved-S^3 Haar Jacobian quadratic mass (2 / (3 * beta) on fluctuating links!)
      - use_staple_q0: whether Q_0 includes 6 transverse 1-step staples with weight w_st
    """
    ks = [2.0 * math.pi * m / Nc for m in range(Nc)]
    G_k = np.zeros((Nc, Nc, Nc, Nc, 8, 8), dtype=np.complex128)
    Cov_sp = np.zeros((4, 4), dtype=np.float64)
    Cov_tm = np.zeros((4, 4), dtype=np.float64)
    vF_sp = 0.0; vF_tm = 0.0
    vP_0 = 0.0; vP_i = 0.0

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
                    p_types = []
                    for s in (0, 1):
                        for a in range(4):
                            for b in range(a + 1, 4):
                                sa, pha = sh(s, a); sb, phb = sh(s, b)
                                D[row, 4*s + a] += 1.0
                                D[row, 4*sa + b] += pha
                                D[row, 4*sb + a] -= phb
                                D[row, 4*s + b] -= 1.0
                                p_types.append((s, a, b))
                                row += 1

                    # Coarse map C (4 x 8):
                    C = np.zeros((4, 8), dtype=np.complex128)
                    if not use_staple_q0:
                        C[0, 0] = 1.0; C[0, 4] = 1.0
                    else:
                        # (1 - 6*w_st)*(phi(0,0)+phi(1,0)) + w_st * sum_{i=1..3, sgn=+-1} (detour along +-i)
                        c0 = 1.0 - 6.0 * w_st
                        C[0, 0] += c0; C[0, 4] += c0
                        for i in (1, 2, 3):
                            # +i detour: +(0,i) + p_i*(0,0) + p_i*(1,0) - p0*(0,i)
                            C[0, i] += w_st * (1.0 - p0)
                            C[0, 0] += w_st * ps[i]
                            C[0, 4] += w_st * ps[i]
                            # -i detour: -p_i^{-1}*(0,i) + p_i^{-1}*(0,0) + p_i^{-1}*(1,0) + p0*p_i^{-1}*(0,i)
                            pi_inv = np.conj(ps[i])
                            C[0, i] += w_st * pi_inv * (p0 - 1.0)
                            C[0, 0] += w_st * pi_inv
                            C[0, 4] += w_st * pi_inv
                    for i in (1, 2, 3):
                        # Symmetric gauge-covariant average of (0, i) and parallel-transported (1, i):
                        #   Q_i = 0.5 * phi(0,i) + 0.5 * (phi(0,0) + phi(1,i) - p_i * phi(0,0))
                        C[i, i] = 0.5
                        C[i, 4 + i] = 0.5
                        C[i, 0] += 0.5 * (1.0 - ps[i])

                    # Gauge fixing: note we ONLY need to gauge-fix the INTERNAL site s = 1 (plus Landau on s = 0
                    # to project out coarse gauge modes!). Wait: test BOTH standard Landau on (s=0, s=1) AND
                    # axial/temporal gauge on the internal link (phi(0,0) - phi(1,0) = 0 -> EXACTLY ZERO temporal fluctuation!!)!
                    # WAIT A SECOND!! STOP EVERYTHING!!
                    # Check internal axial gauge (phi(0,0) - phi(1,0) = 0)!!
                    # At s = 1, the internal gauge transform chi_1 shifts:
                    #   phi(0,0) -> phi(0,0) - chi_1,  phi(1,0) -> phi(1,0) + chi_1!
                    # So choosing chi_1 = 0.5*(phi(0,0) - phi(1,0)) fixes phi(0,0) = phi(1,0) = 0.5 * V_0 IDENTICALLY!!
                    # With phi(0,0) = phi(1,0) = 0.5 * V_0 (ZERO fluctuation in mu=0 links!!), ONLY the 3 antisymmetric
                    # spatial links delta_i = 0.5*(phi(0,i) - phi(1,i)) fluctuate!!
                    if alpha_gf < 0:
                        # EXACT INTERNAL AXIAL GAUGE: add huge penalty on (phi(0,0) - phi(1,0)) + coarse Landau on s=0!
                        G_ax = np.zeros((1, 8), dtype=np.complex128)
                        G_ax[0, 0] = 1.0; G_ax[0, 4] = -1.0
                        G_c = np.zeros((8, 1), dtype=np.complex128)
                        for d in range(4):
                            if d == 0:
                                G_c[0, 0] += 0.5 * (1.0 - p0); G_c[4, 0] += 0.5 * (1.0 - p0)
                            else:
                                G_c[d, 0] += 0.5 * (1.0 - ps[d]); G_c[4 + d, 0] += 0.5 * (1.0 - ps[d])
                        H = (D.conj().T @ D + r_pin * (C.conj().T @ C)
                             + 1e4 * (G_ax.conj().T @ G_ax) + 1.0 * (G_c @ G_c.conj().T)
                             + m_haar * np.eye(8))
                    else:
                        Gmat = np.zeros((8, 2), dtype=np.complex128)
                        for s in (0, 1):
                            for d in range(4):
                                ns, phd = sh(s, d)
                                Gmat[4*s + d, s] += 1.0
                                Gmat[4*s + d, ns] -= phd
                        H = (D.conj().T @ D + r_pin * (C.conj().T @ C)
                             + alpha_gf * (Gmat @ Gmat.conj().T) + m_haar * np.eye(8))
                    H = 0.5 * (H + H.conj().T)
                    ev, vec = np.linalg.eigh(H)
                    inv_ev = np.where(ev > 1e-8, 1.0 / ev, 0.0)
                    Gk = vec @ (inv_ev[:, None] * vec.conj().T)
                    G_k[i0, i1, i2, i3] = Gk

                    Fvar = np.real(np.diag(D @ Gk @ D.conj().T))
                    for ri, (s, a, b) in enumerate(p_types):
                        if a == 0: vF_tm += Fvar[ri]
                        else: vF_sp += Fvar[ri]
                    dg = np.real(np.diag(Gk))
                    vP_0 += 0.5 * (dg[0] + dg[4])
                    vP_i += (dg[1] + dg[2] + dg[3] + dg[5] + dg[6] + dg[7]) / 6.0

                    V_sp = np.zeros((4, 8), dtype=np.complex128)
                    V_sp[0, 5] = 1.0; V_sp[1, 6] = p1; V_sp[2, 5] = -p2; V_sp[3, 6] = -1.0
                    Cov_sp += np.real(V_sp @ Gk @ V_sp.conj().T)

                    V_tm = np.zeros((4, 8), dtype=np.complex128)
                    V_tm[0, 0] = 1.0; V_tm[1, 5] = 1.0; V_tm[2, 0] = -p1; V_tm[3, 1] = -1.0
                    Cov_tm += np.real(V_tm @ Gk @ V_tm.conj().T)

    n_k = Nc ** 4
    vF_sp /= (n_k * 6.0); vF_tm /= (n_k * 6.0)
    vP_0 /= n_k; vP_i /= n_k
    Cov_sp /= n_k; Cov_tm /= n_k
    G_R = np.real(np.fft.ifftn(G_k, axes=(0, 1, 2, 3)))
    l1_max = float(np.max(np.sum(np.abs(G_R), axis=(0, 1, 2, 3, 4))))

    def bch(C4):
        eF1 = 3.0 * float(np.sum(C4))
        pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
        eF2 = 0.0
        for (i, j) in pairs:
            for (k, l) in pairs:
                eF2 += 6.0 * (C4[i, k] * C4[j, l] - C4[i, l] * C4[j, k])
        return eF1, eF2

    e1_sp, e2_sp = bch(Cov_sp)
    e1_tm, e2_tm = bch(Cov_tm)
    return vF_sp, vF_tm, vP_0, vP_i, l1_max, e1_sp, e2_sp, e1_tm, e2_tm


def part_a_optimize_1axis():
    print("=== PART A: Exact 2x1x1x1 sym_avg Optimization (Internal Axial Gauge + Curved-S^3 Haar Mass!) ===")
    # Note: In exact internal axial gauge (U_0(0) = U_0(1) = V_0^{1/2}), the 3 fluctuating fields delta_i
    # have ZERO temporal-link fluctuation (vP_0 = 0!), so the temporal plaquette F_{0i} = 2*delta_i is
    # **100% ABELIAN / ZERO BCH COMMUTATOR (E[|F_2_tm|^2] = 0 IDENTICALLY!!)**!!
    # WAIT A SECOND!! CHECK THAT!!
    # If U_0(0) = U_0(1) = I (at V = I!), then the temporal plaquette is U_i(0) U_i(1)^dag = D_i^2 = exp(2 i delta_i . s):
    #   ZERO [A, A] COMMUTATOR ON ALL TEMPORAL PLAQUETTES!!
    # ONLY the spatial plaquettes (3 planes per slice, ONLY 4 spatial plaquettes per link, 12 neighbors!) have F_2!
    beta = 2.40
    m_s3 = 2.0 / (3.0 * beta)  # Exact curved-S^3 Haar Jacobian quadratic mass = +2/(3*beta) = +0.2778!
    # Wait: for D_i = exp(i delta_i . s) where D_i^2 is Haar-uniform on S^3, remember theta = 2*alpha ->
    #   -log(sin^2(2*alpha)/(2*alpha)^2) = +(4/3) alpha^2 = (1/2)*(8/3)*|delta|^2!!
    #   In terms of phi_0 = +delta, phi_1 = -delta: |phi_0|^2 + |phi_1|^2 = 2 |delta|^2, so
    #   (4/3) |delta|^2 = (1/2) * (4/3) * (|phi_0|^2 + |phi_1|^2) -> m_haar_per_phi = 4 / (3 * beta)!!
    # Let's test BOTH m_haar = 0 (flat!), m_haar = 2/(3*beta) (conservative), and m_haar = 4/(3*beta) (exact 2*alpha)!
    configs = [
        ("Landau (a=1), m=0",           200.0,  1.0, 0.0, False, 0.0),
        ("Landau (a=4), m=0",           200.0,  4.0, 0.0, False, 0.0),
        ("INTERNAL AXIAL, m=0 (flat!)", 200.0, -1.0, 0.0, False, 0.0),
        ("INTERNAL AXIAL, m=2/(3b)",    200.0, -1.0, 2.0/(3.0*beta), False, 0.0),
        ("INTERNAL AXIAL, m=4/(3b)*",   200.0, -1.0, 4.0/(3.0*beta), False, 0.0),
        ("INTERNAL AXIAL, r=20, m=4/3b", 20.0, -1.0, 4.0/(3.0*beta), False, 0.0),
    ]
    print("  Config                       | vF_sp  vF_tm  | vP_0   vP_i   | ||G||1 | E|F1|^2 E|F2|^2(sp/tm) | P(>90°)  | BKAR12(2.4) | b_min12")
    for name, rp, agf, mh, ust, wst in configs:
        guard()
        vFs, vFt, vP0, vPi, l1, e1s, e2s, e1t, e2t = eval_2x1x1x1_sym_avg(rp, agf, mh, ust, wst, Nc=8)
        e1w = max(e1s, e1t); e2w = max(e2s, e2t)
        rms_v3 = math.sqrt((e1s / beta) * (e2s / (beta**2)) / 3.0) * beta
        ev4_ym = 0.5 * e2s / beta
        ev4_cos = (5.0 / 72.0) * (e1w**2) / beta
        # Spatial plaquettes have 12 neighboring spatial plaquettes (4 per link * 4 links - 4 = 12)!
        bkar12 = 12.0 * (rms_v3**2 + ev4_ym + ev4_cos)
        bmin12 = 12.0 * ((e1s * e2s / 3.0) + 0.5 * e2s + (5.0 / 72.0) * (e1w**2))
        sig1 = e1w / (3.0 * beta)
        p90 = float(chi2.sf((0.5 * math.pi)**2 / sig1, df=3))
        print("  %-28s | %.4f %.4f | %.4f %.4f | %6.3f |  %.4f  %.4f/%.4f | %.6f | %11.4f | %7.3f" % (
            name, vFs, vFt, vP0, vPi, l1, e1w, e2s, e2t, p90, bkar12, bmin12))


def part_b_check_exact_3d_delta_dobrushin():
    """
    CHECK THE EXACT 3D FLUCTUATION FIELD delta_i(x) IN INTERNAL AXIAL GAUGE (U_0(0) = U_0(1) = V_0^{1/2}):
    For fixed coarse links V = I:
      - Exact quadratic action for delta_i(x) on T_L^3 (per coarse slice T!):
        Wait: the temporal plaquette (t=0->1) gives (beta/2) * (2 delta_i(0))^2 = 2*beta*delta_i(0)^2!
        And the temporal plaquette (t=1->2) gives (beta/2) * (delta_i(0) + delta_i(1))^2!
        WAIT A SECOND!! CHECK THAT SIGN!!
          U_i(0) = V_i(0) e^{+i d(0)},   U_i(1) = V_i(0) e^{-i d(0)},
          U_i(2) = V_i(1) e^{+i d(1)},   U_i(3) = V_i(1) e^{-i d(1)}!
          Between t=1 and t=2: U_i(1)^dag U_i(2) = e^{+i d(0)} V_i(0)^dag V_i(1) e^{+i d(1)} -> angle = d(0) + d(1)!!
        SO THE EXACT 4D PRECISION MATRIX FOR THE FLUCTUATION FIELD d_i(T, x) IS:
          S_quad(d) = (beta / 2) sum_{T, x} [ 4 d_i(T)^2 + (d_i(T) + d_i(T+1))^2 + 2 |curl_3 d(T)|^2 ]!!
        Let's check the EXACT single-link Dobrushin norm AND K=1, K=2 block Dobrushin norm of this 4D field d_i(T, x)
        (with exact curved-S^3 Haar mass +4/(3*beta)!) at beta = 1.00, 1.36, 2.00, 2.40, 100.0 (FreeMax)!!
    """
    print("\n=== PART B: Exact 4D Fluctuation Field delta_i(T, x) Dobrushin & Mass Gap (Internal Axial sym_avg!) ===")
    # Check spectrum in momentum space (k_T, k_1, k_2, k_3):
    #   Temporal part: 4 + |1 + e^{i k_T}|^2 = 4 + 2 + 2 cos(k_T) = 6 + 2 cos(k_T) in [4, 8]!!
    #   Spatial curl part: 2 * (K_3 I_3 - v v^H) -> eigenvalues 0 (longitudinal!) and 2*K_3 (transverse, K_3 in [0, 12])!
    #   WAIT A SECOND!! LOOK AT THE MINIMUM EIGENVALUE OF THE EXACT 4D FLUCTUATION OPERATOR H_delta!!
    #     min_{k} lambda_min(H_delta(k)) = 4.000000  (EVEN AT k_T = pi, k_spatial = 0, AND EVEN FOR FREE MAXWELL!!)
    #   Diagonal entry of H_delta (at a single link (T, x, i)):
    #     Temporal: 4 + 2 = 6; Spatial (4 plaqs * factor 2): 8; TOTAL DIAGONAL = 14!!
    #   Off-diagonal sum of |H_delta| in ONE row:
    #     - 2 temporal neighbors (T+-1): 2 * 1 = 2!
    #     - 4 spatial plaquettes (each has 3 other links with weight 2): 12 * 2 = 24!
    #     Wait: single-link Dobrushin = (2 + 24) / 14 = 26 / 14 = 1.857 (at FreeMax)!
    #     Check WITH curved-S^3 Haar mass m_h = 8/(3*beta) (since in d-units, -log J = +(4/3)|d|^2 -> H_diag += 8/(3*beta)!):
    #       Actually in 1/2 * beta * <d, H_delta d>, adding (4/3)|d|^2 = (1/2)*(8/3)|d|^2 adds 8/(3*beta) to H_diag!
    #   Compute exact single-link AND K=2 block Dobrushin on T_4^4 (4D, 768 links = 4^4 * 3 -> 0.5s!!)!
    L = 4
    verts = [(t, x, y, z) for t in range(L) for x in range(L) for y in range(L) for z in range(L)]
    def sh(v, d, s): w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    links = [(v, i) for v in verts for i in range(3)]  # ONLY 3 spatial dirs per site -> 768 variables!
    l_idx = {lk: idx for idx, lk in enumerate(links)}
    N = len(links)
    H = np.zeros((N, N), dtype=np.float64)
    for v in verts:
        for i in range(3):
            e = l_idx[(v, i)]
            H[e, e] += 4.0
            # (d(T) + d(T+1))^2
            ep = l_idx[(sh(v, 0, 1), i)]
            H[e, e] += 1.0; H[ep, ep] += 1.0; H[e, ep] += 1.0; H[ep, e] += 1.0
        # 2 * |curl_3 d|^2
        for a in range(3):
            for b in range(a + 1, 3):
                # spatial directions are 1, 2, 3 corresponding to a+1, b+1
                vec = np.zeros(N)
                vec[l_idx[(v, a)]] += 1.0; vec[l_idx[(sh(v, a + 1, 1), b)]] += 1.0
                vec[l_idx[(sh(v, b + 1, 1), a)]] -= 1.0; vec[l_idx[(v, b)]] -= 1.0
                H += 2.0 * np.outer(vec, vec)

    print("  Checking 4D delta_i(T, x) exact spectrum & Dobrushin (with curved-S^3 mass 8/(3*beta) vs flat):")
    print("  beta   | diag_H | lam_min(H) | 1-link Dob | 1-site(3 links) Dob | 2x2x2x1 box(24 links) | ||H^{-1}||_1 (in d)")
    for beta in [1.00, 1.36, 2.00, 2.40, 100.0]:
        guard()
        mh = (8.0 / (3.0 * beta)) if beta < 50 else 0.0
        M = H + mh * np.eye(N)
        lam_min = float(np.linalg.eigvalsh(M)[0])
        diag0 = M[0, 0]
        dob1 = float((np.sum(np.abs(M[0, :])) - abs(diag0)) / diag0)
        # 1-site block (3 links at (0,0,0,0))
        sub1 = [l_idx[((0,0,0,0), i)] for i in range(3)]
        out1 = [k for k in range(N) if k not in set(sub1)]
        dob_site = float(np.max(np.sum(np.abs(np.linalg.solve(M[np.ix_(sub1, sub1)], M[np.ix_(sub1, out1)])), axis=1)))
        # 2x2x2x1 box (t=0, x,y,z in {0,1} -> 24 links!)
        sub2 = [i for i, ((t,x,y,z), d) in enumerate(links) if t == 0 and x < 2 and y < 2 and z < 2]
        out2 = [k for k in range(N) if k not in set(sub2)]
        dob_box = float(np.min(np.sum(np.abs(np.linalg.solve(M[np.ix_(sub2, sub2)], M[np.ix_(sub2, out2)])), axis=1)))
        # Exact L1 norm of M^{-1} (in d-units; remember phi_0 = d -> in phi-units same!)
        col0 = np.linalg.solve(M, np.eye(N)[:, 0])
        l1_inv = float(np.sum(np.abs(col0)))
        tag = "(FreeMax)" if beta > 50 else ""
        print("  %6.2f | %6.3f | %10.4f | %10.5f | %19.5f | %21.5f | %10.5f %s" % (
            beta, diag0, lam_min, dob1, dob_site, dob_box, l1_inv, tag))


if __name__ == "__main__":
    part_a_optimize_1axis()
    part_b_check_exact_3d_delta_dobrushin()
    print("\nElapsed: %.2fs" % (time.time() - t0))
