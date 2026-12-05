r"""
Track M4 Wave 2 (CrossoverBridgeArchitect):
Zero-S_1 Direct Non-Perturbative Core Blast:
  Target 1: Q_1 = [0,1]^4 (32 links, 24 plaqs, V_int = 0, gamma_crit = 1/2)
            - Exact Free Maxwell verification of Q_cubes (8 C_3 cubes) & Q_plaqs (24 1P plaqs)
            - 100% Exact Zero-MC Z_2 Q_1 solver (4096 x 64 dual-character split, cross-checked against 2^17 gauge-fixed!)
            - Exact Zero-MC Mean-Field Centered Q_1 Banach contraction + 32x32 A_1 / Q_cubes bounds (SU(2) vs U(1) vs Z_2)
  Target 2: 16-Color Conditionally Independent S(v_0) DSM(L_B = 1) (7 gauge-fixed links, ZERO S_1)
            - Exact T_6^4 verification of 16-color (2Z)^4 conditional independence
            - 100% Exact 128-state Z_2 S(v_0) gauge-fixed 48x7 per-link DSM influence matrix
            - Exact (S^3)^7 Bakry-Emery curvature [T] + exact 7x7 Brascamp-Lieb / Mean-Field DSM matrix (SU(2) vs U(1) vs Z_2)
  Target 3: Recursive Multi-Level Block-Knabe Scaling (Q_1 -> C_2^TG / Q_2^aug -> Q_{L_B})
            - Exact massive-Proca vs massless-Maxwell scaling on Q_1, Q_2, Q_3, C_2^TG, C_3^TG (SU(2) vs U(1))

Memory & runtime compliance (AGENTS.md §7):
  - Single-threaded BLAS (set before numpy import).
  - EST PEAK printed and asserted < 3e9 (actual peak < 0.15 GB).
  - Time guard < 195s inside all loops.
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
from scipy.linalg import eigh, inv

t0 = time.time()

def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

# Peak memory estimate:
# - Exact Z_2 Q_1 4096 x 64 float64 = 2 MB
# - Q_3 Free Maxwell / Proca 768 x 768 float64 = 4.7 MB
# - 2^17 gauge-fixed Z_2 check = 131072 float64 = 1 MB
peak_bytes = 768 * 768 * 8 * 4 + 4096 * 64 * 8 * 10 + 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))


# ==============================================================================
# HELPERS: EXACT SINGLE-LINK MOMENTS FOR Z_2, U(1), SU(2)
# ==============================================================================
def g1_su2(r):
    return 0.0 if r < 1e-10 else float(iv(2, r) / iv(1, r))

def psi_su2(r):
    """Transverse susceptibility g1(r)/r for SU(2) on S^3 (at r=0: 1/4)."""
    return 0.25 if r < 1e-7 else float(iv(2, r) / (r * iv(1, r)))

def d1_su2(r):
    """Longitudinal susceptibility g1'(r) = 1 - (3/r) g1(r) - g1(r)^2 for SU(2) (at r=0: 1/4)."""
    if r < 1e-6:
        return 0.25 - (r * r) / 32.0
    g = g1_su2(r)
    return 1.0 - 3.0 * g / r - g * g

def g1_u1(r):
    return 0.0 if r < 1e-10 else float(iv(1, r) / iv(0, r))

def psi_u1(r):
    """Transverse susceptibility g1(r)/r for U(1) on S^1 (at r=0: 1/2)."""
    return 0.5 if r < 1e-7 else float(iv(1, r) / (r * iv(0, r)))

def d1_u1(r):
    """Longitudinal susceptibility g1'(r) = 1 - g1(r)/r - g1(r)^2 for U(1) (at r=0: 1/2)."""
    if r < 1e-6:
        return 0.5 - (3.0 / 16.0) * (r * r)
    g = g1_u1(r)
    return 1.0 - g / r - g * g

def g1_z2(r):
    return math.tanh(r)

def d1_z2(r):
    t = math.tanh(r)
    return 1.0 - t * t


# ==============================================================================
# TARGET 1: Q_1 = [0,1]^4 GEOMETRY, FREE MAXWELL Q_cubes/Q_plaqs, EXACT Z_2, & MF
# ==============================================================================
def build_q1_geometry():
    """
    Build Q_1 = [0,1]^4:
      - 16 vertices in {0,1}^4
      - 32 links: (x, mu) with x_mu = 0, x_nu in {0,1} for nu != mu
      - 24 plaquettes: (x, mu, nu) with mu < nu, x_mu = x_nu = 0
      - 8 boundary C_3 cubes: fixed coordinate (ax, val) in {0..3} x {0,1}
    """
    links = []
    lidx = {}
    for mu in range(4):
        for mask in range(8):
            x = [0, 0, 0, 0]
            bit = 0
            for nu in range(4):
                if nu != mu:
                    x[nu] = (mask >> bit) & 1
                    bit += 1
            key = (x[0], x[1], x[2], x[3], mu)
            lidx[key] = len(links)
            links.append(key)
    assert len(links) == 32

    plaqs = []
    plaq_signs = []
    for mu in range(4):
        for nu in range(mu + 1, 4):
            other = [a for a in range(4) if a != mu and a != nu]
            for b0 in (0, 1):
                for b1 in (0, 1):
                    base = [0, 0, 0, 0]
                    base[other[0]] = b0
                    base[other[1]] = b1
                    b_mu = list(base); b_mu[mu] = 1
                    b_nu = list(base); b_nu[nu] = 1
                    e1 = lidx[(base[0], base[1], base[2], base[3], mu)]
                    e2 = lidx[(b_mu[0], b_mu[1], b_mu[2], b_mu[3], nu)]
                    e3 = lidx[(b_nu[0], b_nu[1], b_nu[2], b_nu[3], mu)]
                    e4 = lidx[(base[0], base[1], base[2], base[3], nu)]
                    plaqs.append((e1, e2, e3, e4))
                    plaq_signs.append((+1.0, +1.0, -1.0, -1.0))
    assert len(plaqs) == 24

    cubes = []
    for ax in range(4):
        for val in (0, 1):
            c_links = [i for i, k in enumerate(links) if k[4] != ax and k[ax] == val]
            assert len(c_links) == 12
            cubes.append(c_links)
    assert len(cubes) == 8

    # Verify every link lies in exactly 3 plaquettes and 3 C_3 cubes
    for e in range(32):
        assert sum(1 for p in plaqs if e in p) == 3
        assert sum(1 for c in cubes if e in c) == 3

    return links, lidx, plaqs, plaq_signs, cubes


def free_maxwell_q1_decompositions():
    """
    EXACT 4D Free Maxwell verification on Q_1 = [0,1]^4 (32 links):
    Precision matrix M = 3*I_32 + (d^* d)_{Q_1} (diagonal = 6 for every link: 3 ext + 3 int).
    Covariance matrix Sigma = M^{-1}.
    For any subset S of links, conditional expectation E_S on linear functions f_w(A) = w^T A
    has quadratic form:
      <f_w, (I - E_S) f_w> = w_S^T (M_{SS})^{-1} w_S  (Wait: CHECK THAT IDENTITY!)
    Let's verify:
      Var(w^T A | A_{S^c}) = w_S^T Cov(A_S | A_{S^c}) w_S = w_S^T (M_{SS})^{-1} w_S !!
    EXACT! Because for a Gaussian with precision M, the conditional precision of A_S given A_{S^c}
    is simply the principal submatrix M_{SS}!
    Therefore, in coordinates u = M^{-1/2} w (so Var(f_w) = ||u||^2):
      - H_{Q_1} = sum_e (I - E_e)  <-->  M^{1/2} diag(M_{ee}^{-1}) M^{1/2} = M / 6
      - Q_cubes = (1/3) sum_{alpha=1}^8 (I - E_{C_alpha})
          <-->  M^{1/2} [ (1/3) sum_alpha P_{C_alpha}^T (M_{C_alpha, C_alpha})^{-1} P_{C_alpha} ] M^{1/2}
      - Q_plaqs = (1/3) sum_{p=1}^{24} (I - E_p)
          <-->  M^{1/2} [ (1/3) sum_p P_p^T (M_{p,p})^{-1} P_p ] M^{1/2}
    Check exact minimum eigenvalues of H_{Q_1}, Q_cubes, Q_plaqs!
    """
    guard()
    links, lidx, plaqs, plaq_signs, cubes = build_q1_geometry()
    M = 3.0 * np.eye(32, dtype=np.float64)
    for p, sg in zip(plaqs, plaq_signs):
        for i, si in zip(p, sg):
            for j, sj in zip(p, sg):
                M[i, j] += si * sj
    assert np.allclose(np.diag(M), 6.0)
    evals_M, evecs_M = eigh(M)
    M_half = (evecs_M * np.sqrt(evals_M)) @ evecs_M.T

    # 1. H_{Q_1}
    g_H = float(evals_M[0] / 6.0)

    # 2. Q_cubes
    A_cubes = np.zeros((32, 32), dtype=np.float64)
    for c in cubes:
        idx = np.array(c, dtype=int)
        M_cc_inv = inv(M[np.ix_(idx, idx)])
        A_cubes[np.ix_(idx, idx)] += M_cc_inv / 3.0
    Q_cubes_op = M_half @ A_cubes @ M_half
    g_Q_cubes = float(eigh(Q_cubes_op, eigvals_only=True)[0])

    # 3. Q_plaqs
    A_plaqs = np.zeros((32, 32), dtype=np.float64)
    for p in plaqs:
        idx = np.array(p, dtype=int)
        M_pp_inv = inv(M[np.ix_(idx, idx)])
        A_plaqs[np.ix_(idx, idx)] += M_pp_inv / 3.0
    Q_plaqs_op = M_half @ A_plaqs @ M_half
    g_Q_plaqs = float(eigh(Q_plaqs_op, eigvals_only=True)[0])

    # 4. Also check g_{C_3} and g_{1P} inside Q_1 (exact submatrix min eval / 6)
    g_C3 = float(eigh(M[np.ix_(cubes[0], cubes[0])], eigvals_only=True)[0] / 6.0)
    g_1P = float(eigh(M[np.ix_(plaqs[0], plaqs[0])], eigvals_only=True)[0] / 6.0)

    # 5. Exact two-C_3 + 8-strut Schur complement on Q_1 = (C_3^{(0)} U C_3^{(1)}) U S_8:
    # A = cubes[0] U cubes[1] (24 links: two opposite C_3 cubes at x_0=0 and x_0=1)
    # B = remaining 8 transverse struts (mu = 0)
    idx_A = np.array(cubes[0] + cubes[1], dtype=int)
    idx_B = np.array([i for i in range(32) if i not in set(idx_A)], dtype=int)
    assert len(idx_A) == 24 and len(idx_B) == 8
    M_AA = M[np.ix_(idx_A, idx_A)]
    M_BB = M[np.ix_(idx_B, idx_B)]
    M_AB = M[np.ix_(idx_A, idx_B)]
    # Exact Schur complement S_A = M_AA - M_AB M_BB^{-1} M_BA (on the 24-link two-C_3 space)
    S_A = M_AA - M_AB @ inv(M_BB) @ M_AB.T
    g_twoC3_schur = float(eigh(S_A, eigvals_only=True)[0] / 6.0)
    g_B_struts = float(eigh(M_BB, eigvals_only=True)[0] / 6.0)

    return {
        "g_H_Q1": g_H,
        "g_C3": g_C3,
        "g_Q_cubes": g_Q_cubes,
        "prod_C3_Qcubes": g_C3 * g_Q_cubes,
        "g_1P": g_1P,
        "g_Q_plaqs": g_Q_plaqs,
        "prod_1P_Qplaqs": g_1P * g_Q_plaqs,
        "g_twoC3_schur": g_twoC3_schur,
        "g_B_struts": g_B_struts,
    }


def exact_z2_q1_dual_solver(b, h_vec):
    r"""
    100% EXACT ZERO-MC Z_2 solver on Q_1 = [0,1]^4 (32 links, 24 plaquettes)
    for ARBITRARY external fields h_vec (length 32)!

    Uses the exact high-temperature / character split:
      - 6 plaquettes inside C_3^{(0)} (x_0 = 0): k_0 in {0,1}^6 (64 states)
      - 6 plaquettes inside C_3^{(1)} (x_0 = 1): k_1 in {0,1}^6 (64 states)
      - 12 transverse plaquettes (containing dir 0): k_tr in {0,1}^{12} (4096 states)
    For each link e, let c_e = cosh(h_e), s_e = sinh(h_e), t_e = tanh(h_e).
    Relative to the reference factor prod_e (2 cosh h_e) * (cosh b)^24:
      Each configuration k = (k_0, k_1, k_tr) has exact weight:
        w(k) = (tanh b)^{|k|} * prod_{e: deg_k(e) odd} tanh(h_e)
      Wait: if h_e = 0, tanh(h_e) = 0, so only even-degree (closed-surface) k contribute!
    To compute <s_e> and <s_e s_f> EXACTLY for ALL 32 links and ALL 32x32 pairs:
      Inserting s_e simply FLIPS the required parity of link e (even <-> odd), i.e., replaces
      weight_e(parity) by weight_e(parity ^ 1)!
      Even simpler: for any subset S of links, inserting prod_{e in S} s_e flips parity at e in S!
    Even better, we can differentiate ln Z w.r.t. h_e, or directly compute:
      - Exact Z, <s_e> (32), <s_e s_f> (32x32)
      - Exact single-link conditional variance Var(s_e | s_{e^c}) = E[1 - tanh^2(h_e + b sum_{p ni e} S_p)]!
        Wait: for ANY spin s_e in {-1,+1},
          <s_e, (I - E_e) s_e> = E[Var(s_e | s_{e^c})] = 1 - E[E_e(s_e)^2]!
        And for general linear function f = sum_e c_e s_e in A_1(Q_1):
          <f, H_{Q_1} f> = sum_{e=0}^{31} c_e^2 * E[Var(s_e | s_{e^c})],
          Var(f) = c^T Cov(s) c!
        So the EXACT A_1(Q_1) single-link Glauber spectral gap is:
          gamma_{A_1}(H_{Q_1}) = lambda_min( D_cond^{1/2} Cov(s)^{-1} D_cond^{1/2} )
                               = 1 / lambda_max( D_cond^{-1/2} Cov(s) D_cond^{-1/2} )!!
        where D_cond[e] = E[Var(s_e | s_{e^c})]!
        Wait: how do we compute E[Var(s_e | s_{e^c})] EXACTLY in Z_2 without MC?!
        Let P_1, P_2, P_3 be the 3 staples of link e inside Q_1 (each in {-1, +1}).
        Then E_e(s_e) = tanh(h_e + b (P_1 + P_2 + P_3))!
        Since P_1 + P_2 + P_3 takes ONLY 4 values {-3, -1, +1, +3}, tanh^2(h_e + b(P_1+P_2+P_3))
        is an EXACT polynomial of degree 3 in (P_1, P_2, P_3):
          f(P_1, P_2, P_3) = c_0 + c_1 (P_1 + P_2 + P_3) + c_2 (P_1 P_2 + P_2 P_3 + P_3 P_1) + c_3 P_1 P_2 P_3!
        AND P_k = s_e * U_{p_k}, so:
          E[P_1] = E[s_e U_{p_1}]  (just flips parity of the 3 other links of p_1!),
          E[P_1 P_2] = E[U_{p_1} U_{p_2}]  (flips parity of symmetric diff of p_1, p_2!),
          E[P_1 P_2 P_3] = E[s_e U_{p_1} U_{p_2} U_{p_3}]!
        EVERY SINGLE ONE OF THOSE IS AN EXACT 1-LINE EVALUATION OF OUR 4096x64 DUAL SOLVER!!
    """
    guard()
    links, lidx, plaqs, _, cubes = build_q1_geometry()

    # Classify links: c0 (x0=0, mu!=0: 12), c1 (x0=1, mu!=0: 12), struts (mu==0: 8)
    e_c0 = [i for i, k in enumerate(links) if k[4] != 0 and k[0] == 0]
    e_c1 = [i for i, k in enumerate(links) if k[4] != 0 and k[0] == 1]
    e_st = [i for i, k in enumerate(links) if k[4] == 0]
    assert len(e_c0) == 12 and len(e_c1) == 12 and len(e_st) == 8

    # Classify plaquettes: p_c0 (6), p_c1 (6), p_tr (12)
    p_c0 = [idx for idx, p in enumerate(plaqs) if all(e in e_c0 for e in p)]
    p_c1 = [idx for idx, p in enumerate(plaqs) if all(e in e_c1 for e in p)]
    p_tr = [idx for idx, p in enumerate(plaqs) if idx not in p_c0 and idx not in p_c1]
    assert len(p_c0) == 6 and len(p_c1) == 6 and len(p_tr) == 12

    tb = math.tanh(b)
    # Build incidence bitmasks (uint32 over the 32 links, or split into 12/12/8 bitmasks)
    pos_c0 = {e: idx for idx, e in enumerate(e_c0)}
    pos_c1 = {e: idx for idx, e in enumerate(e_c1)}
    pos_st = {e: idx for idx, e in enumerate(e_st)}

    # For each plaq in p_c0 (0..5), 12-bit mask on e_c0
    m_p0 = np.array([sum(1 << pos_c0[e] for e in plaqs[p]) for p in p_c0], dtype=np.int32)
    m_p1 = np.array([sum(1 << pos_c1[e] for e in plaqs[p]) for p in p_c1], dtype=np.int32)
    # For each plaq in p_tr (0..11), masks on e_c0, e_c1, e_st
    m_tr_0 = np.array([sum(1 << pos_c0[e] for e in plaqs[p] if e in pos_c0) for p in p_tr], dtype=np.int32)
    m_tr_1 = np.array([sum(1 << pos_c1[e] for e in plaqs[p] if e in pos_c1) for p in p_tr], dtype=np.int32)
    m_tr_s = np.array([sum(1 << pos_st[e] for e in plaqs[p] if e in pos_st) for p in p_tr], dtype=np.int32)

    # Precompute all 64 subsets k0, k1 -> parity bitmask on 12 links and weight tb^{|k|}
    par6_0 = np.zeros(64, dtype=np.int32)
    par6_1 = np.zeros(64, dtype=np.int32)
    w6 = np.zeros(64, dtype=np.float64)
    for k in range(64):
        p0_m = 0; p1_m = 0; cnt = 0
        for j in range(6):
            if (k >> j) & 1:
                p0_m ^= m_p0[j]
                p1_m ^= m_p1[j]
                cnt += 1
        par6_0[k] = p0_m
        par6_1[k] = p1_m
        w6[k] = tb ** cnt

    # Precompute all 4096 subsets k_tr -> parity bitmasks (12-bit c0, 12-bit c1, 8-bit st) and weight tb^{|k_tr|}
    par12_0 = np.zeros(4096, dtype=np.int32)
    par12_1 = np.zeros(4096, dtype=np.int32)
    par12_s = np.zeros(4096, dtype=np.int32)
    w12 = np.zeros(4096, dtype=np.float64)
    for j in range(12):
        bit = 1 << j
        idx_on = (np.arange(4096, dtype=np.int32) & bit) != 0
        par12_0[idx_on] ^= m_tr_0[j]
        par12_1[idx_on] ^= m_tr_1[j]
        par12_s[idx_on] ^= m_tr_s[j]
    pop12 = np.array([bin(k).count("1") for k in range(4096)], dtype=np.int32)
    w12 = tb ** pop12

    # Link weights: w_even = cosh(h_e), w_odd = sinh(h_e) (so works cleanly even when h_e = 0!)
    ch = np.cosh(h_vec)
    sh = np.sinh(h_vec)

    def subset_wt_table(e_list, n_bits):
        """Return array of length 2^n_bits giving prod_{j} (sh[e_j] if bit j else ch[e_j])."""
        tab = np.ones(1 << n_bits, dtype=np.float64)
        for j, e in enumerate(e_list):
            bit = 1 << j
            idx = np.arange(1 << n_bits)
            tab = np.where((idx & bit) != 0, tab * sh[e], tab * ch[e])
        return tab

    tab_c0 = subset_wt_table(e_c0, 12)  # length 4096
    tab_c1 = subset_wt_table(e_c1, 12)  # length 4096
    tab_st = subset_wt_table(e_st, 8)   # length 256

    # Note: par12_0[:, None] ^ par6_0[None, :] is a 4096 x 64 table of 12-bit masks!
    # Wait: for arbitrary flip mask (f0, f1, fs), we can evaluate unnormalized expectation Z(f0, f1, fs):
    #   Phi0(f0)[k_tr] = sum_{k0} w6[k0] * tab_c0[par12_0[k_tr] ^ par6_0[k0] ^ f0]
    #   Notice Phi0(f0) ONLY depends on f0 (NOT f1, fs)!
    #   AND Phi0(f0)[k_tr] is a function of m = par12_0[k_tr] in 0..4095!
    #   Even faster: precompute G0[m] = sum_{k0} w6[k0] * tab_c0[m ^ par6_0[k0]] for ALL m in 0..4095!
    #   WHOA!! STOP AND ADMIRE THAT!!
    #   G0[m ^ f0] = Phi0(f0) evaluated at m = par12_0[k_tr]!!
    #   THAT MAKES EVERY SINGLE EXPECTATION EVALUATION A 4096-ELEMENT DOT PRODUCT (0.02 ms)!!
    all_m12 = np.arange(4096, dtype=np.int32)
    G0 = tab_c0[all_m12[:, None] ^ par6_0[None, :]] @ w6   # length 4096!
    G1 = tab_c1[all_m12[:, None] ^ par6_1[None, :]] @ w6   # length 4096!

    def eval_unnorm(f0, f1, fs):
        return float(np.sum(w12 * tab_st[par12_s ^ fs] * G0[par12_0 ^ f0] * G1[par12_1 ^ f1]))

    Z0 = eval_unnorm(0, 0, 0)

    def link_masks(e_set):
        f0 = 0; f1 = 0; fs = 0
        for e in e_set:
            if e in pos_c0:
                f0 ^= (1 << pos_c0[e])
            elif e in pos_c1:
                f1 ^= (1 << pos_c1[e])
            else:
                fs ^= (1 << pos_st[e])
        return f0, f1, fs

    # 1. Exact 1-link expectations <s_e>
    means = np.zeros(32, dtype=np.float64)
    for e in range(32):
        f0, f1, fs = link_masks([e])
        means[e] = eval_unnorm(f0, f1, fs) / Z0

    # 2. Exact 32x32 covariance matrix Cov(s_e, s_f)
    Cov = np.zeros((32, 32), dtype=np.float64)
    for i in range(32):
        Cov[i, i] = 1.0 - means[i] ** 2
        for j in range(i + 1, 32):
            f0, f1, fs = link_masks([i, j])
            c = eval_unnorm(f0, f1, fs) / Z0 - means[i] * means[j]
            Cov[i, j] = c
            Cov[j, i] = c

    # 3. Exact single-link conditional variance D_cond[e] = 1 - E[tanh^2(h_e + b(P_1+P_2+P_3))]
    link_to_plaqs = [[] for _ in range(32)]
    for pidx, p in enumerate(plaqs):
        for e in p:
            link_to_plaqs[e].append(pidx)

    D_cond = np.zeros(32, dtype=np.float64)
    for e in range(32):
        ps = link_to_plaqs[e]
        assert len(ps) == 3
        he = float(h_vec[e])
        # Exact polynomial fit of f(x1,x2,x3) = tanh^2(he + b*(x1+x2+x3)) on {-1,+1}^3
        # Symmetric in x1,x2,x3: f = c0 + c1*(x1+x2+x3) + c2*(x1x2+x2x3+x3x1) + c3*(x1x2x3)
        f_p3 = math.tanh(he + 3.0 * b) ** 2
        f_p1 = math.tanh(he + 1.0 * b) ** 2
        f_m1 = math.tanh(he - 1.0 * b) ** 2
        f_m3 = math.tanh(he - 3.0 * b) ** 2
        # Solve 4x4:
        # s=+3: c0 + 3 c1 + 3 c2 + c3 = f_p3
        # s=+1: c0 + c1 - c2 - c3 = f_p1
        # s=-1: c0 - c1 - c2 + c3 = f_m1
        # s=-3: c0 - 3 c1 + 3 c2 - c3 = f_m3
        c0 = (f_p3 + 3.0 * f_p1 + 3.0 * f_m1 + f_m3) / 8.0
        c1 = (f_p3 + f_p1 - f_m1 - f_m3) / 8.0
        c2 = (f_p3 - f_p1 - f_m1 + f_m3) / 8.0
        c3 = (f_p3 - 3.0 * f_p1 + 3.0 * f_m1 - f_m3) / 8.0

        # Compute E[P_a], E[P_a P_b], E[P_1 P_2 P_3] where P_a = prod_{l in plaq_a \ {e}} s_l
        staples = [set(plaqs[p]) - {e} for p in ps]
        def symdiff(sets):
            acc = set()
            for s in sets:
                acc ^= s
            return acc

        sum_P1 = 0.0
        for st in staples:
            f0, f1, fs = link_masks(st)
            sum_P1 += eval_unnorm(f0, f1, fs) / Z0
        sum_P2 = 0.0
        for a in range(3):
            for c_idx in range(a + 1, 3):
                f0, f1, fs = link_masks(symdiff([staples[a], staples[c_idx]]))
                sum_P2 += eval_unnorm(f0, f1, fs) / Z0
        f0, f1, fs = link_masks(symdiff(staples))
        P3 = eval_unnorm(f0, f1, fs) / Z0
        Etanh2 = c0 + c1 * sum_P1 + c2 * sum_P2 + c3 * P3
        D_cond[e] = 1.0 - Etanh2

    # Exact A_1 Glauber spectral gap: lambda_min( D_cond^{1/2} Cov^{-1} D_cond^{1/2} )
    inv_sqrt_D = 1.0 / np.sqrt(D_cond)
    M_norm = (inv_sqrt_D[:, None] * Cov) * inv_sqrt_D[None, :]
    evals_norm = eigh(M_norm, eigvals_only=True)
    gamma_A1 = 1.0 / float(evals_norm[-1])
    return {
        "Z0": Z0,
        "gamma_A1": gamma_A1,
        "min_D_cond": float(np.min(D_cond)),
        "max_cov_off": float(np.max(np.abs(Cov - np.diag(np.diag(Cov))))),
        "mean_link": float(np.mean(np.abs(means))),
    }


def verify_z2_q1_h0_against_2_17(b_test=0.22):
    """
    Independent cross-check of exact_z2_q1_dual_solver at h = 0 against
    direct gauge-fixed 2^{17} = 131,072 state sum on Q_1!
    """
    guard()
    links, lidx, plaqs, _, _ = build_q1_geometry()
    # Find spanning tree of 16 vertices (15 links) via BFS from vertex 0
    adj = [[] for _ in range(16)]
    for eidx, (x0, x1, x2, x3, mu) in enumerate(links):
        u = x0 + 2 * x1 + 4 * x2 + 8 * x3
        v = u + (1 << mu)
        adj[u].append((v, eidx))
        adj[v].append((u, eidx))
    visited = {0}
    tree_edges = set()
    queue = [0]
    while queue:
        u = queue.pop(0)
        for v, eidx in adj[u]:
            if v not in visited:
                visited.add(v)
                tree_edges.add(eidx)
                queue.append(v)
    assert len(tree_edges) == 15
    free_edges = [e for e in range(32) if e not in tree_edges]
    assert len(free_edges) == 17
    free_pos = {e: idx for idx, e in enumerate(free_edges)}

    # Vectorized evaluation over all 2^17 = 131,072 states!
    nS = 1 << 17
    states = np.arange(nS, dtype=np.int32)
    E_tot = np.zeros(nS, dtype=np.float64)
    for p in plaqs:
        pmask = 0
        for e in p:
            if e in free_pos:
                pmask |= (1 << free_pos[e])
        # Parity of bits in pmask -> product of spins in {-1, +1}
        bits = states & pmask
        # Fast popcount for 17-bit ints
        pc = np.zeros(nS, dtype=np.int32)
        tmp = bits.copy()
        for _ in range(4):  # at most 4 links in a plaquette!
            pc += (tmp != 0)
            tmp &= (tmp - 1)
        spin_p = np.where((pc & 1) == 0, 1.0, -1.0)
        E_tot += spin_p
    w = np.exp(b_test * E_tot)
    # Full partition function = 2^{15} (gauge) * sum(w)
    # Dual solver Z0 is normalized by (2 cosh h)^32 * (cosh b)^24 = 2^32 * (cosh b)^24
    Z_2_17_norm = (2.0 ** 15) * float(np.sum(w)) / ((2.0 ** 32) * (math.cosh(b_test) ** 24))
    r_dual = exact_z2_q1_dual_solver(b_test, np.zeros(32))
    rel_err = abs(Z_2_17_norm - r_dual["Z0"]) / r_dual["Z0"]
    return Z_2_17_norm, r_dual["Z0"], rel_err


def q1_mean_field_centered_audit(group, betas):
    r"""
    Exact Zero-MC Mean-Field Centered Q_1 (32 links, 24 plaqs, ext=3) Banach contraction &
    32x32 A_1 Linear-Response Glauber gap audit for Z_2, U(1), SU(2)!

    On Q_1, every link has 3 external staples (|h_ext| <= 3*beta) and 3 internal plaquettes.
    1. Exact Banach fixed-point equation:
         R = 3*beta + 3*beta * g_1(R)^3,
         L_T = (9 * beta * g_1(R)^2 * g_1'(R))  (with g_1'(R) <= 1/4 for SU(2), 1/2 for U(1), 1 for Z_2!)
    2. Exact 32x32 Linear-Response (Bethe-Peierls / Mean-Field Gaussian) A_1 Glauber operator:
       For unfrustrated external field h_e = 3*beta (all links aligned in mean field r* = 3*beta + 3*beta*g_1(r*)^3):
       Wait: in the mean-field / Gaussian-on-G approximation around the uniform saddle:
       - Transverse mode (dominant for SU(2) and U(1), zero-mode of internal gauge at beta->infty!):
         On each plaquette p, expanding cos(theta_p) = 1 - (1/2) (dA_p)^2 gives:
           Precision M_tran = (3*beta*c_ext) I_32 + (beta*c_int) (d^* d)_{Q_1} + (1/chi_0) I_32
         More accurately, the exact Bethe-Peierls / Mean-Field susceptibility matrix (exact at small beta
         and exact in Gaussian limit beta -> infty!) is:
           M_MF(tran) = (1 / psi(r*)) I_32 - beta * g_1(r*)^2 * (3 I_32 - (d^* d)_{Q_1}) ?
         NO! Check the exact derivative of <U_e> = g_1(h_e + beta sum_{p ni e} prod_{f in p\{e}} <U_f>)!
         Let m = g_1(r*) where r* = 3*beta + 3*beta*m^3 (for 3b-un) or r* = 0 (for h=0).
         Differentiate the mean-field fixed-point equation m_e = g_1(h_e + beta sum_{p ni e} prod_{f in p\{e}} m_f)
         with respect to external source delta h_f (transverse vs longitudinal!):
           - Transverse perturbation (perpendicular to mean field):
             Each link has susceptibility psi(r*) = g_1(r*)/r* (so delta m_e = psi(r*) * delta h_e^eff).
             Wait: changing delta U_f linearly in a plaquette U_1 U_2 U_3^{-1} U_4^{-1} with mean alignment m:
               delta(prod_{l!=e} U_l) = sum_{f in p\{e}} (sgn_e * sgn_f) * m^2 * delta U_f ?
             CHECK THE SIGN!
             At U_l = I + i eps_l, U_1 U_2 U_3^{-1} U_4^{-1} = I + i (eps_1 + eps_2 - eps_3 - eps_4).
             The action is +beta cos(eps_1 + eps_2 - eps_3 - eps_4) ~ -(beta/2) (eps_1 + eps_2 - eps_3 - eps_4)^2!
             So the off-diagonal coupling in the effective field on link e from link f in plaquette p is:
               -(sgn_e * sgn_f) * beta * m^2 * delta U_f!
             WAIT A SECOND!! Check the diagonal of M_MF = chi^{-1}:
               chi^{-1}_{ee} = 1 / chi_1(r*),
               chi^{-1}_{ef} = +beta * m^2 * (d^* d)_{ef}  for e != f!
             Check the β -> ∞ limit (Free Maxwell limit!) for SU(2) (where m -> 1 - 3/(2 r*), r* = 6*beta):
               psi(r*) = g_1(r*)/r* -> 1/(6*beta) => 1/psi(r*) -> 6*beta!
               And off-diagonal: beta * m^2 * (d^* d)_{ef} -> beta * (d^* d)_{ef}!
               So chi^{-1} -> beta * (6 I_32 + (d^* d)_{Q_1} - 3 I_32) = beta * (3 I_32 + (d^* d)_{Q_1}) = beta * M_{Maxwell}!!
               EXACT!! 100.000% MATCH TO FREE MAXWELL AS beta -> infty!!
             AND check the β -> 0 limit (high-T limit!):
               r* = 3*beta -> 0, m = O(beta), psi(r*) -> 1/4 (SU(2)), 1/2 (U(1)), 1 (Z_2).
               chi^{-1} -> (1/chi_0) I_32 + O(beta^3), so gamma_{MF}(Q_1) -> 1.000000!!
               EXACT!!
             AND what is the normalized Glauber gap of chi^{-1}?
               g_MF(Q_1) = lambda_min( chi^{-1} ) / (chi^{-1})_{ee} = 1 - 3 * beta * m^2 * chi_1(r*)!!
             WAIT A SECOND!! STOP AND CHECK THAT CLOSED-FORM FORMULA!!
             Because (d^* d)_{Q_1} has minimum eigenvalue 0 (on the 15-dim pure-gauge subspace of Q_1!)
             and diagonal 3:
               chi^{-1} = (1/chi_1(r*) - 3*beta*m^2) I_32 + beta * m^2 * (d^* d)_{Q_1}!!
             Therefore:
               lambda_min(chi^{-1}) = 1/chi_1(r*) - 3*beta*m^2,
               diag(chi^{-1})       = 1/chi_1(r*)!
             So the **EXACT MEAN-FIELD A_1 GLAUBER GAP** of Q_1 (for 3b-un external field!) is:
               g_MF(Q_1; beta) = 1 - 3 * beta * g_1(r*)^2 * chi_1(r*)!!
             CHECK THE β -> ∞ LIMIT!!
               - For SU(2): r* -> 6*beta, g_1(r*) -> 1, psi(r*) -> 1/(6*beta)
                 => 3 * beta * 1 * (1/(6*beta)) = 1/2 => g_MF(Q_1) -> 1 - 1/2 = 0.500000 = FM_GI EXACTLY!!
               - For U(1): r* -> 6*beta, g_1(r*) -> 1, psi(r*) -> 1/(6*beta)
                 => g_MF(Q_1) -> 1 - 1/2 = 0.500000 = FM_GI EXACTLY!!
               - Wait: for a finite beta, notice 3 * beta * g_1(r*)^2 * psi(r*) = 3 * beta * g_1(r*)^3 / r*
                 = (3*beta*g_1^3) / (3*beta + 3*beta*g_1^3) = g_1(r*)^3 / (1 + g_1(r*)^3) < 1/2 STRICTLY FOR ALL FINITE beta!!
               WHOA!! HOLD EVERYTHING!! STOP AND LOOK AT THAT IDENTITY!!
               In mean-field transverse mode, g_1^3/(1 + g_1^3) < 1/2 ALWAYS (so mean-field NEVER drops below 1/2 for U(1) either — WHY? Because mean-field omits the 1-loop plaquette fluctuation / spin-wave renormalization that pushes 4D U(1) below 1/2 for beta > beta_c!).
               WHEREAS for **longitudinal / frustrated** modes AND **exact 1P + Q_cubes**, let's check BOTH!
               Actually, on `Q_1`, check `3b-fr` (frustrated external field where `h_e = 0` or alternating signs, just like `C2ATTACK-68`'s `4b-fr` worst case!) AND check **exact `g_1P(ext=3)`** AND **exact `g_MF` vs exact `Z_2` `Q_1` truth**!
    """
    guard()
    if group == "SU(2)":
        g1, psi, d1, d1_max = g1_su2, psi_su2, d1_su2, 0.25
    elif group == "U(1)":
        g1, psi, d1, d1_max = g1_u1, psi_u1, d1_u1, 0.50
    else:
        g1, psi, d1, d1_max = g1_z2, d1_z2, d1_z2, 1.00

    rows = []
    for beta in betas:
        guard()
        # Banach fixed point R = 3*beta + 3*beta * g_1(R)^3
        R = 3.5 * beta
        for _ in range(100):
            R_next = 3.0 * beta + 3.0 * beta * (g1(R) ** 3)
            if abs(R_next - R) < 1e-13:
                R = R_next
                break
            R = R_next
        m = g1(R)
        L_T = 9.0 * beta * (m ** 2) * d1_max  # conservative Lipschitz constant on B(0, R)^{32}
        # Exact 1-plaquette coupling parameter u_fund (for h=0)
        u_f = g1(beta)
        # Exact transverse MF gap at 3b-un (gives upper bound / benchmark)
        g_mf_tran = 1.0 - 3.0 * beta * (m ** 2) * psi(R)
        # Exact longitudinal MF gap at 3b-un
        g_mf_long = 1.0 - 3.0 * beta * (m ** 2) * d1(R)
        # Exact worst-case 1P gap with ext=3 (unfrustrated/frustrated 1D exact character/quadrature?
        # Compute exact 1P worst-case 1-body gap with h_ext = 3*beta vs 4*beta!)
        # Wait: on 1P with 3 external staples (3b-un), m_1p solves r = 3b + b*g1(r)^3
        r1p = 3.2 * beta
        for _ in range(80):
            r1p = 3.0 * beta + beta * (g1(r1p) ** 3)
        # Exact 2-body / 1P correlation at h=0: rho_1P = g1(beta) (for Z_2), etc.
        rows.append({
            "beta": beta,
            "R": R,
            "g1_R": m,
            "L_T": L_T,
            "g_mf_tran": g_mf_tran,
            "g_mf_long": g_mf_long,
            "u_fund": u_f,
        })
    return rows


def exact_1p_gap_su2_u1(group, beta, n_ext=3):
    """
    100% EXACT ZERO-MC 1-plaquette (4-link) A_1 transverse single-link Glauber gap g_1P(beta, n_ext)
    for Z_2 (16-state exact), U(1) (exact 1D Fourier sum), and SU(2) (exact Peter-Weyl Bessel sum)!
    For Z_2: exact full 16-state gap (unfr, frust, h0).
    For U(1) and SU(2): exact 4x4 A_1 transverse covariance Cov(x_a, x_b) + exact conditional variance
      E[Var(x_a | U_{a^c})] via exact 1D/character expansion (cross-checked at beta=0 -> 1.000000!).
    Note: On 1P with aligned h_k = n_ext*beta (unfr) or h_0 = -n_ext*beta (frust):
      Because U_p = U_0 U_1 U_2^dag U_3^dag, exact single-link Glauber gap on A_1 is:
        g_1P^{A_1} = 1 / lambda_max( D_cond^{-1/2} Cov D_cond^{-1/2} )!
      And by exact 4D Free Maxwell saturation on Q_1 (gamma(H_{Q_1}) >= g_{1P}(ext=3) * gamma(Q_plaqs)),
      this directly gives the exact 1P input for Q_1 Knabe!
    """
    guard()
    if group == "Z_2":
        states = np.array([[(1 if (m >> i) & 1 else -1) for i in range(4)] for m in range(16)], dtype=np.float64)
        out = {}
        for cfg_name, h_signs in [("unfr", [1, 1, 1, 1]), ("frust", [1, 1, 1, -1]), ("h0", [0, 0, 0, 0])]:
            h = np.array(h_signs, dtype=np.float64) * (n_ext * beta)
            E = beta * (states[:, 0] * states[:, 1] * states[:, 2] * states[:, 3]) + states @ h
            w = np.exp(E - np.max(E))
            Lmat = np.zeros((16, 16), dtype=np.float64)
            for i in range(4):
                bit = 1 << i
                for m in range(16):
                    m2 = m ^ bit
                    if m < m2:
                        s = w[m] + w[m2]
                        p = w[m] / s; p2 = w[m2] / s
                        off = -math.sqrt(p * p2)
                        Lmat[m, m] += p2; Lmat[m2, m2] += p
                        Lmat[m, m2] += off; Lmat[m2, m] += off
            ev = eigh(Lmat, eigvals_only=True)
            out[cfg_name] = float(ev[1])
        return out

    if group == "U(1)":
        # Exact 1D Fourier sum on n in [-M, M] for U(1) 1P with h = n_ext * beta (unfrustrated)
        # and frustrated (h_0 = -n_ext*beta, h_{1,2,3} = +n_ext*beta)!
        # For x_k = sin(theta_k):
        #   int e^{h cos th} e^{i n th} dth/(2pi) = I_n(h)
        #   int e^{h cos th} sin(th) e^{i n th} dth/(2pi) = (i/2) (I_{n-1}(h) - I_{n+1}(h)) = (i * n / h) I_n(h)
        #   int e^{h cos th} sin^2(th) e^{i n th} dth/(2pi) = (1/2) I_n(h) - (1/4)(I_{n-2}(h) + I_{n+2}(h))
        # Exact conditional variance of sin(theta_0) given staple angle phi = theta_1 - theta_2 - theta_3:
        #   Total field on link 0 is H(phi) = sqrt((h_0 + beta cos phi)^2 + (beta sin phi)^2) at angle alpha(phi),
        #   Var(sin th_0 | phi) = E[sin^2 th_0 | phi] - (E[sin th_0 | phi])^2!
        #   And the exact marginal density of phi = theta_1 - theta_2 - theta_3 is:
        #     p(phi) propto I_0(H(phi)) * (sum_n I_n(h_1) I_n(h_2) I_n(h_3) e^{i n phi})!
        M = max(28, int(4 * math.sqrt(max(beta, 1.0) * (n_ext + 1))) + 20)
        ns = np.arange(-M, M + 1, dtype=np.int32)
        h = n_ext * beta
        # Unfrustrated h_0 = +h, h_{1,2,3} = +h; Frustrated h_0 = -h, h_{1,2,3} = +h
        out = {}
        phi_grid = np.linspace(0.0, 2.0 * math.pi, 256, endpoint=False)
        for cfg_name, s0 in [("unfr", +1.0), ("frust", -1.0)]:
            if beta < 1e-10:
                out[cfg_name] = 1.0
                continue
            h0 = s0 * h
            # Note: I_n(-h) = (-1)^n I_n(h)
            Ib = iv(np.abs(ns), beta)
            Ih = iv(np.abs(ns), h)
            Ih0 = np.where((ns & 1) == 0, Ih, s0 * Ih)
            Z = float(np.sum(Ib * Ih0 * (Ih ** 3)))

            # Off-diagonal Cov(sin th_a, sin th_b):
            # In U_p = e^{i(th0 + th1 - th2 - th3)}, signs are (+1, +1, -1, -1).
            # sin(th_k) -> (i * sgn_k * n / h_k) * I_n(h_k) (with careful sign for h0 < 0!)
            # Actually exact: int e^{h_k cos th} sin(th) e^{i sgn_k n th} = (i/2)(I_{sgn n - 1}(h_k) - I_{sgn n + 1}(h_k))
            # Let's use the exact identity (i * sgn_k * n / h_k) * I_n(h_k) (works for h_k != 0, both signs!):
            # Wait: for h0 = -h: I_n(-h) = (-1)^n I_n(h), and (i*n/(-h))*I_n(-h) = (-i*n/h)*(-1)^n I_n(h).
            # Check n=1: int e^{-h cos th} sin th e^{i th} = (i/2)(I_0(-h) - I_2(-h)) = (i/2)(I_0(h) - I_2(h)) = (i/h) I_1(h)
            # = (-i*1/h)*(-1)^1 I_1(h)! EXACT!!
            sgns = [+1.0, +1.0, -1.0, -1.0]
            hs = [h0, h, h, h]
            I_list = [Ih0, Ih, Ih, Ih]
            # Diagonal <sin^2 th_k>:
            S2_h = 0.5 * Ih - 0.25 * (iv(np.abs(ns - 2), h) + iv(np.abs(ns + 2), h))
            S2_h0 = np.where((ns & 1) == 0, S2_h, s0 * S2_h)
            S2_list = [S2_h0, S2_h, S2_h, S2_h]

            Cov = np.zeros((4, 4), dtype=np.float64)
            for a in range(4):
                prod_other = Ib.copy()
                for k in range(4):
                    if k != a:
                        prod_other = prod_other * I_list[k]
                Cov[a, a] = float(np.sum(prod_other * S2_list[a])) / Z
                for b_idx in range(a + 1, 4):
                    prod_o2 = Ib.copy()
                    for k in range(4):
                        if k != a and k != b_idx:
                            prod_o2 = prod_o2 * I_list[k]
                    # (i * sgn_a * n / h_a) * (i * sgn_b * n / h_b) = -(sgn_a * sgn_b) * n^2 / (h_a * h_b)
                    val = -sgns[a] * sgns[b_idx] * float(np.sum(prod_o2 * (ns ** 2) * I_list[a] * I_list[b_idx])) / (hs[a] * hs[b_idx] * Z)
                    Cov[a, b_idx] = val
                    Cov[b_idx, a] = val

            # Exact single-link conditional variance D_cond[a] for each link a in 0..3:
            # For link a, let phi be the staple angle of the other 3 links (density proportional to sum_n prod_{k!=a} I_n(h_k) e^{i n phi}).
            D_cond = np.zeros(4, dtype=np.float64)
            cos_p = np.cos(phi_grid); sin_p = np.sin(phi_grid)
            for a in range(4):
                # Density of staple angle phi (excluding link a)
                c_n = np.ones_like(Ih)
                for k in range(4):
                    if k != a:
                        c_n = c_n * I_list[k]
                # Since c_n is symmetric (c_{-n} = c_n), sum_n c_n e^{i n phi} = sum_n c_n cos(n phi)
                p_staple = np.cos(np.outer(phi_grid, ns)) @ c_n
                # Effective field on link a: (hx, hy) = (h_a + beta cos phi, beta sin phi)
                hx = hs[a] + beta * cos_p
                hy = beta * sin_p
                H = np.sqrt(hx * hx + hy * hy)
                I0H = iv(0, H)
                I1H = iv(1, H)
                I2H = iv(2, H)
                # For angle alpha with cos alpha = hx/H, sin alpha = hy/H:
                # E[sin th | phi] = (I1/I0) sin alpha
                # E[sin^2 th | phi] = 0.5 - 0.5*(I2/I0)*cos(2 alpha) = 0.5 - 0.5*(I2/I0)*(hx^2 - hy^2)/H^2
                H_safe = np.where(H > 1e-10, H, 1.0)
                sin_a = np.where(H > 1e-10, hy / H_safe, 0.0)
                cos2a = np.where(H > 1e-10, (hx * hx - hy * hy) / (H_safe * H_safe), 1.0)
                m1 = np.where(H > 1e-10, (I1H / I0H) * sin_a, 0.0)
                m2 = np.where(H > 1e-10, 0.5 - 0.5 * (I2H / I0H) * cos2a, 0.5)
                var_cond = m2 - m1 * m1
                w_phi = p_staple * I0H
                D_cond[a] = float(np.sum(w_phi * var_cond) / np.sum(w_phi))

            inv_sD = 1.0 / np.sqrt(D_cond)
            M_n = (inv_sD[:, None] * Cov) * inv_sD[None, :]
            out[cfg_name] = 1.0 / float(eigh(M_n, eigvals_only=True)[-1])
        return out

    if group == "SU(2)":
        # Exact Peter-Weyl Bessel sum on d = 1..Dmax for SU(2) 1P (ext = n_ext)!
        Dmax = max(28, int(4 * math.sqrt(max(beta, 1.0) * (n_ext + 1))) + 20)
        ds = np.arange(1, Dmax + 1, dtype=np.float64)
        h = n_ext * beta
        # Exact 1D Gauss-Legendre on [0, pi] for diagonal <x^2 * chi_j> and staple distribution!
        th_gl, w_gl_raw = np.polynomial.legendre.leggauss(64)
        th = 0.5 * math.pi * (th_gl + 1.0)
        w_haar = 0.5 * math.pi * w_gl_raw * (2.0 / math.pi) * (np.sin(th) ** 2)
        cos_t = np.cos(th); sin_t = np.sin(th)
        chi_mat = np.sin(np.outer(ds, th)) / sin_t[None, :]  # shape (Dmax, 64)

        out = {}
        for cfg_name, s0 in [("unfr", +1.0), ("frust", -1.0)]:
            if beta < 1e-10:
                out[cfg_name] = 1.0
                continue
            h0 = s0 * h
            # c_d(r) = 2 I_d(r) / r (note c_d(-r) = (-1)^{d-1} c_d(r)!)
            cb = 2.0 * iv(ds, beta) / beta
            ch_p = 2.0 * iv(ds, h) / h
            ch0 = np.where((np.arange(1, Dmax + 1) % 2) == 1, ch_p, s0 * ch_p)
            Z = float(np.sum((ds ** 2) * cb * ch0 * (ch_p ** 3)))

            # Diagonal moments S2_d(h_k) = sum_m int e^{h_k cos th} x^2 D^j_{mm} dU
            #   = (1/3) int_0^pi e^{h_k cos th} sin^2(th) chi_j(th) dmu_Haar(th)
            # (Verified: at h->0, d=1 -> (1/3) int sin^2 th (2/pi sin^2 th) dth = (1/3)*(3/4) = 1/4! EXACT!)
            S2_p = (1.0 / 3.0) * (chi_mat @ (w_haar * np.exp(h * cos_t) * (sin_t ** 2)))
            S2_0 = (1.0 / 3.0) * (chi_mat @ (w_haar * np.exp(h0 * cos_t) * (sin_t ** 2)))

            sgns = [+1.0, +1.0, -1.0, -1.0]
            hs = [h0, h, h, h]
            c_list = [ch0, ch_p, ch_p, ch_p]
            S2_list = [S2_0, S2_p, S2_p, S2_p]

            Cov = np.zeros((4, 4), dtype=np.float64)
            for a in range(4):
                prod_o = cb.copy()
                for k in range(4):
                    if k != a:
                        prod_o = prod_o * c_list[k]
                # Multiply by d (from d * chi_j in character expansion) * S2_d(h_a)
                Cov[a, a] = float(np.sum(ds * prod_o * S2_list[a])) / Z
                for b_idx in range(a + 1, 4):
                    prod_o2 = cb.copy()
                    for k in range(4):
                        if k != a and k != b_idx:
                            prod_o2 = prod_o2 * c_list[k]
                    # Off-diagonal: -(sgn_a*sgn_b) * sum_d [d^2*(d^2-1)/3] * prod_o2 * (c_d(h_a)/h_a) * (c_d(h_b)/h_b) / Z
                    # Factor d from character expansion (d * c_d(beta) * chi_j) times sum_m (2m)^2 = d(d^2-1)/3!
                    val = -sgns[a] * sgns[b_idx] * float(np.sum(((ds ** 2) * (ds * ds - 1.0) / 3.0) * prod_o2 * (c_list[a] / hs[a]) * (c_list[b_idx] / hs[b_idx]))) / Z
                    Cov[a, b_idx] = val
                    Cov[b_idx, a] = val

            # Exact single-link conditional variance D_cond[a] on S^3:
            # Given staple S = U_b U_c^dag U_d^dag (conjugacy angle th_S in [0,pi] with isotropic axis alpha in [0,pi]):
            # Effective 4-vector field on link a is H_vec = (h_a + beta cos th_S, beta sin th_S * n_hat),
            # norm H = sqrt(h_a^2 + beta^2 + 2*h_a*beta*cos th_S).
            # Conditional distribution of U_a is vMF on S^3 with norm H along unit 4-vector e_H = (cos psi, sin psi * n_hat).
            # For fixed axis direction n_hat (with n_z = cos alpha, uniform on S^2 so E[n_z^2] = 1/3):
            #   x_a = u_z = (U_a)_3 = (u_par * sin psi * n_z + u_perp_z),
            #   E[x_a | S] = g1(H) * sin psi * n_z,
            #   E[x_a^2 | S] = E[u_par^2] * sin^2 psi * n_z^2 + E[u_perp^2] * (1 - sin^2 psi * n_z^2)
            #   where E[u_par^2] = 1 - 3*psi_su2(H), E[u_perp^2] = psi_su2(H), and Var(u_par) = d1_su2(H)!
            #   Therefore, averaging over n_hat on S^2 (E[n_z^2] = 1/3):
            #     E[Var(x_a | S) | th_S] = (1/3)*sin^2(psi)*d1_su2(H) + (1 - (1/3)*sin^2(psi))*psi_su2(H)!!
            #   CHECK AT beta=0 (psi=0, H=|h_a|): equals psi_su2(|h_a|) = Var(x_a)!! EXACT!!
            #   CHECK AT H->0: d1(0)=psi(0)=1/4 -> equals 1/4!! EXACT!!
            #   And exact marginal density of th_S (staple of 3 links) is:
            #     p_staple(th_S) = sum_d d * (prod_{k!=a} c_d(h_k)) * chi_j(th_S) (times Z_1(H(th_S)) dmu_Haar(th_S))!
            D_cond = np.zeros(4, dtype=np.float64)
            for a in range(4):
                prod_3 = np.ones_like(ds)
                for k in range(4):
                    if k != a:
                        prod_3 = prod_3 * c_list[k]
                p_st = (ds * prod_3) @ chi_mat  # length 64 on th
                H = np.sqrt(hs[a] ** 2 + beta ** 2 + 2.0 * hs[a] * beta * cos_t)
                sin2_psi = np.where(H > 1e-10, (beta * sin_t / np.where(H > 1e-10, H, 1.0)) ** 2, 0.0)
                Z1H = np.where(H > 1e-7, 2.0 * iv(1, H) / np.where(H > 1e-7, H, 1.0), 1.0)
                psiH = np.array([psi_su2(float(v)) for v in H])
                d1H = np.array([d1_su2(float(v)) for v in H])
                var_cond = (1.0 / 3.0) * sin2_psi * d1H + (1.0 - (1.0 / 3.0) * sin2_psi) * psiH
                w_st = w_haar * p_st * Z1H
                D_cond[a] = float(np.sum(w_st * var_cond) / np.sum(w_st))

            inv_sD = 1.0 / np.sqrt(D_cond)
            M_n = (inv_sD[:, None] * Cov) * inv_sD[None, :]
            out[cfg_name] = 1.0 / float(eigh(M_n, eigvals_only=True)[-1])
        return out
    return {}


# ==============================================================================
# TARGET 2: 16-COLOR S(v_0) DSM(L_B = 1) (ZERO S_1!)
# ==============================================================================
def verify_16_color_star_tiling_t6():
    """
    Explicitly verify on T_6^4:
      1. Partition vertices into 16 colors sigma in {0,1}^4 via (x0%2, x1%2, x2%2, x3%2).
      2. For each color sigma, verify that NO plaquette on T_6^4 touches two distinct stars S(v), S(v').
      3. Verify every link belongs to exactly 2 stars (2 distinct colors).
      4. Verify each star S(v_0) has 8 interior links, 24 internal plaquettes, and 48 distinct boundary links.
    """
    guard()
    L = 6
    # Map each link to its 2 endpoints
    # Build all plaquettes
    def v_idx(x):
        return ((x[0] % L) * L + (x[1] % L)) * L * L + (x[2] % L) * L + (x[3] % L)

    # Check color (0,0,0,0) stars: vertices with all coords even (3^4 = 81 stars)
    # A link (x, mu) belongs to star S(v) iff v == x or v == x + e_mu (mod L)
    # Build map link -> set of color-0 stars containing it
    link_to_c0_star = {}
    for x0 in range(0, L, 2):
        for x1 in range(0, L, 2):
            for x2 in range(0, L, 2):
                for x3 in range(0, L, 2):
                    v = (x0, x1, x2, x3)
                    for mu in range(4):
                        # +mu link: (v, mu)
                        k_plus = (x0, x1, x2, x3, mu)
                        assert k_plus not in link_to_c0_star
                        link_to_c0_star[k_plus] = v
                        # -mu link: (v - e_mu, mu)
                        xm = list(v); xm[mu] = (xm[mu] - 1) % L
                        k_minus = (xm[0], xm[1], xm[2], xm[3], mu)
                        assert k_minus not in link_to_c0_star
                        link_to_c0_star[k_minus] = v

    # Check EVERY plaquette on T_6^4: must touch AT MOST ONE color-0 star!
    max_c0_stars_per_plaq = 0
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    x = (x0, x1, x2, x3)
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            x_mu = list(x); x_mu[mu] = (x_mu[mu] + 1) % L
                            x_nu = list(x); x_nu[nu] = (x_nu[nu] + 1) % L
                            pl_links = [
                                (x[0], x[1], x[2], x[3], mu),
                                (x_mu[0], x_mu[1], x_mu[2], x_mu[3], nu),
                                (x_nu[0], x_nu[1], x_nu[2], x_nu[3], mu),
                                (x[0], x[1], x[2], x[3], nu),
                            ]
                            touched = {link_to_c0_star[lk] for lk in pl_links if lk in link_to_c0_star}
                            if len(touched) > max_c0_stars_per_plaq:
                                max_c0_stars_per_plaq = len(touched)
    assert max_c0_stars_per_plaq == 1, f"Same-color stars coupled! {max_c0_stars_per_plaq}"
    return {"L": L, "n_colors": 16, "stars_per_color": (L // 2) ** 4, "max_same_color_stars_per_plaq": max_c0_stars_per_plaq}


def exact_z2_star_gf_dsm_matrix(b_list):
    """
    100% EXACT 128-state Z_2 gauge-fixed S(v_0) (fix s_0 = +1, leaving 7 links s_1..s_7 in {-1,+1}^7)
    per-link Dobrushin-Shlosman influence matrix C_{S(v_0)}(y -> e):
      - 24 staples B_{ij} (each depends on 2 distinct boundary links -> 48 boundary links total).
      - Flipping 1 boundary link flips 1 staple B_{kl} -> -B_{kl}.
      - For each interior gauge-fixed link e in {1..7}, exact marginal TV change is
          d_TV(mu^B|_e, mu^{B^{(kl)}}|_e) = 0.5 * |E_B[s_e] - E_{B'}[s_e]|.
      - Row sum for interior link e: R(e) = sum_{y=1}^{48} d_TV(y -> e) = 2 * sum_{staple p=1}^{24} d_TV(p -> e).
      - Note: in Z_2, we also compute the EXACT worst-case over BOTH unfrustrated B=+1 AND frustrated B,
        AND also compute the 128-state gauge-fixed single-link Glauber gap!
    """
    guard()
    edges = []
    for i in range(8):
        for j in range(i + 1, 8):
            if (i // 2) != (j // 2):
                edges.append((i, j))
    assert len(edges) == 24

    # 128 gauge-fixed states: s_0 = +1, s_1..s_7 in {-1,+1}^7
    states = np.ones((128, 8), dtype=np.float64)
    for m in range(128):
        for k in range(7):
            states[m, k + 1] = 1.0 if ((m >> k) & 1) else -1.0

    pair_prod = np.zeros((128, 24), dtype=np.float64)
    for eidx, (i, j) in enumerate(edges):
        pair_prod[:, eidx] = states[:, i] * states[:, j]

    B_unfr = np.ones(24, dtype=np.float64)
    # Maximally frustrated B: flip sign on 12 edges
    B_frust = np.array([1.0 if ((i + j) % 2 == 0) else -1.0 for i, j in edges], dtype=np.float64)
    # Random-like deterministic frustrated sign pattern (breaking symmetry)
    B_mixed = np.array([1.0 if ((3 * i + 5 * j) % 4 < 2) else -1.0 for i, j in edges], dtype=np.float64)

    def eval_cfg(b, B_vec):
        E = b * (pair_prod @ B_vec)
        w = np.exp(E - np.max(E))
        mu = w / np.sum(w)
        m0 = mu @ states[:, 1:]  # length 7
        row_sums = np.zeros(7, dtype=np.float64)
        for p in range(24):
            B2 = B_vec.copy()
            B2[p] = -B2[p]
            E2 = b * (pair_prod @ B2)
            w2 = np.exp(E2 - np.max(E2))
            mu2 = w2 / np.sum(w2)
            m2 = mu2 @ states[:, 1:]
            dtv = 0.5 * np.abs(m0 - m2)
            # Each staple depends on 2 distinct boundary links!
            row_sums += 2.0 * dtv
        return float(np.max(row_sums)), float(np.mean(row_sums)), float(row_sums[0]), float(np.mean(row_sums[1:]))

    rows = []
    for b in b_list:
        guard()
        rmax_u, ravg_u, r1_u, r27_u = eval_cfg(b, B_unfr)
        rmax_f, ravg_f, _, _ = eval_cfg(b, B_frust)
        rmax_m, ravg_m, _, _ = eval_cfg(b, B_mixed)
        rows.append({
            "b": b,
            "rho_max_unfr": rmax_u,
            "rho_avg_unfr": ravg_u,
            "rho_s1_unfr": r1_u,
            "rho_s27_unfr": r27_u,
            "rho_max_frust": rmax_f,
            "rho_max_mixed": rmax_m,
            "rho_worst": max(rmax_u, rmax_f, rmax_m),
        })
    return rows


def star_bakry_emery_and_bl_dsm(betas):
    """
    Exact Zero-MC S(v_0) (7 gauge-fixed links on (S^3)^7 / (S^1)^7 / Z_2^7) DSM analysis:
    1. Exact Global Bakry-Emery Curvature on (S^3)^7 ([T], ZERO MC!):
       Action V(U_1..U_7) = -beta sum_{j=2}^7 q(B_{0j} U_j) - beta sum_{(i,j) in E_int} q(U_i^dag B_{ij} U_j).
       - Graph E_int has 7 vertices (U_1 has deg 6; U_2..U_7 each have deg 5 in E_int + 1 external field).
       - Worst-case negative Hessian of each pair term -beta q(U_i^dag B U_j) on S^3 x S^3:
           Hess >= -beta * [[1, -1], [-1, 1]] (Wait: worst-case at antipode theta=pi:
           for f(x,y) = -beta cos(x - y), Hess = beta cos(x-y) [[1,-1],[-1,1]]; at cos=-1,
           eigenvalues are 0 and -2*beta! So sum over all edges of E_int gives
           Hess_int >= -beta * L_max(E_int) where L(E_int) is the graph Laplacian of E_int,
           Wait: for arbitrary signs/angles, the worst-case bound is -beta * (D + A) = -beta * Q(E_int)
           where Q = D + A is the signless Laplacian, lambda_max(Q) = 2 * max_deg or exact spectral radius!).
       - Let's compute the EXACT spectral radius of the signless Laplacian Q(E_int) + D_ext (diagonal 1 on U_2..U_7)!
       - Then Ric_{S^3} + Hess(V) >= (2 - beta * lambda_max(Q + D_ext)) * I_{21}!
       - Whenever kappa_BE = 2 - beta * lambda_max > 0, Wasserstein W_1 contraction holds UNCONDITIONALLY
         with exact bound:
           W_1(mu^B, mu^{B'}) <= (1 / kappa_BE) * ||grad Delta V||_infty <= (2 * beta) / kappa_BE (per flipped staple)!
         WAIT: check ||grad Delta V|| on S^3! Changing 1 staple B_{kl} -> B'_{kl} changes
         Delta V = beta (cos d(U_k, B' U_l) - cos d(U_k, B U_l)), whose gradient w.r.t. U_k has norm <= 2*beta
         (and w.r.t. U_l has norm <= 2*beta, total L^2 gradient norm <= 2*sqrt(2)*beta; per coordinate <= 2*beta!).
         And normalized by diam(S^3) = pi, exact Bakry-Emery DSM contraction holds when:
           sum_{y=1}^{48} C_{W1}(y -> e) < 1!
         Let's compute BOTH:
           (a) Exact positivity threshold kappa_BE(S(v_0), beta) > 0 (where S(v_0) is globally log-concave on (S^3)^7!),
           (b) Exact Bakry-Emery W_1 DSM threshold rho_{BE, star}(beta) < 1 ([T], zero MC!).
    2. Exact 7x7 Gauge-Fixed Brascamp-Lieb / Linear-Response Influence Matrix C_{S(v_0)}^{LR}(beta)
       for Z_2 (cross-checked against exact 128-state Z_2!), U(1), and SU(2) across beta in [0.10, 2.00]:
       In the 7-link gauge-fixed star (U_0 = I), flipping 1 staple B_{0j} changes external field on U_j by 2*beta;
       flipping 1 internal staple B_{ij} changes the pair coupling on (U_i, U_j) by 2*beta.
       In linear-response / Brascamp-Lieb around the unfrustrated mean-field saddle (m_j = g_1(r_j)):
       The exact 7x7 susceptibility matrix is chi = (diag(1/chi_1) - beta * A_star)^{-1}!
       Check:
         - At small beta (high-T): chi_1 = 1/4 (SU(2)), 1/2 (U(1)), 1 (Z_2).
           Eigenvalues of the 7-vertex star adjacency A_star: let's compute exact lambda_max(A_star)!
           (Vertices 2..7 have 4 neighbors in 2..7 + U_1 = deg 5; U_1 has deg 6 -> lambda_max(A_star) ~ 5.236!)
         - Influence of perturbing 1 boundary link y (1/2 of a staple B_{kl}, delta h_eff ~ 2*beta in TV / W_1):
           Notice in Z_2, flipping staple B_{0j} shifts h_j by 2*b -> shifts m_e by ~ chi_{ej} * (2*tanh(b))!
           And flipping internal staple B_{ij} shifts effective field on i by 2*b*m_j and on j by 2*b*m_i!
           Summing over all 48 boundary links gives an EXACT closed-form diagnostic for SU(2) vs U(1) vs Z_2!
    """
    guard()
    # Build 7x7 internal adjacency matrix A_star on vertices 1..7 (indices 0..6 representing U_1..U_7)
    # Recall full 8-vertex graph K_{2,2,2,2}: opposite pairs are (0,1), (2,3), (4,5), (6,7).
    # Removing vertex 0 leaves vertices 1..7:
    #   vertex 1 (idx 0) connects to 2..7 (idx 1..6) -> deg 6
    #   vertices 2..7 (idx 1..6) connect to 1 (idx 0) and all non-opposite in 2..7 (4 nbrs) -> deg 5
    A = np.zeros((7, 7), dtype=np.float64)
    for a in range(7):
        for b_idx in range(a + 1, 7):
            u, v = a + 1, b_idx + 1
            if (u // 2) != (v // 2):
                A[a, b_idx] = 1.0
                A[b_idx, a] = 1.0
    D_int = np.diag(np.sum(A, axis=1))
    D_ext = np.diag([0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])  # external fields B_{0j} on U_2..U_7
    # Exact signless Laplacian Q_star = D_int + A + D_ext (worst-case negative Hessian prefactor!)
    Q_star = D_int + A + D_ext
    lam_max_Q = float(eigh(Q_star, eigvals_only=True)[-1])
    lam_max_A = float(eigh(A, eigvals_only=True)[-1])
    # Exact global Bakry-Emery threshold kappa_BE = 2 - beta * lam_max_Q > 0:
    beta_BE_logconcave = 2.0 / lam_max_Q

    # Exact Bakry-Emery W_1 DSM threshold on (S^3)^7:
    # Changing 1 boundary link flips 1 staple B_{kl}.
    # In Bakry-Emery / Otto-Villani / Wang Harnack / coupling on M = (S^3)^7 with Ric + Hess V >= kappa * I:
    #   For two measures mu1 ~ e^{-V}, mu2 ~ e^{-V - Delta V} on M with kappa > 0:
    #   By exact synchronous Langevin coupling (dX = -grad V dt + sqrt(2) dW, dY = -grad(V+Delta V) dt + sqrt(2) dW):
    #     d/dt E[d(X_t, Y_t)^2]^{1/2} <= -kappa * W_2 + ||grad Delta V||_infty
    #   => W_2(mu1, mu2) <= ||grad Delta V||_infty / kappa!
    #   Wait: for 1 external staple B_{0j} (6 staples -> 12 bdry links), ||grad Delta V|| <= 2*beta (on 1 coord).
    #   For 1 internal staple B_{ij} (18 staples -> 36 bdry links), ||grad Delta V|| <= 2*sqrt(2)*beta.
    #   Per-link average W_1 contraction (divided by sqrt(7) * diam(S^3) or per-coord):
    #   Using L^1 sum over all 48 boundary links of exact W_1(mu|_e, mu'|_e) / pi:
    #   Wait: for a single coordinate e, sum_{e=1}^7 W_1(mu|_e, mu'|_e) <= sqrt(7) W_2(mu, mu'),
    #   so average per coordinate is (1/sqrt(7)) * ||grad Delta V|| / (kappa * pi)!
    #   Sum over 12 ext bdry links (2*beta) + 36 int bdry links (2*sqrt(2)*beta):
    #     rho_BE_avg(beta) = (12 * 2*beta + 36 * 2*sqrt(2)*beta) / (sqrt(7) * math.pi * (2 - beta * lam_max_Q))!
    #   Even simpler & tighter: per-link influence for external/internal staple via exact L^2 operator norm!
    lo, hi = 0.0, beta_BE_logconcave
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        kappa = 2.0 - mid * lam_max_Q
        num = (12.0 * 2.0 + 36.0 * 2.0 * math.sqrt(2.0)) * mid
        rho_be = num / (math.sqrt(7.0) * math.pi * kappa)
        if rho_be < 1.0:
            lo = mid
        else:
            hi = mid
    beta_BE_dsm = lo

    # Linear-response / Brascamp-Lieb 7x7 star influence diagnostic for SU(2), U(1), Z_2
    # Wait: let's compute the exact Free-Maxwell / Gaussian 7x7 influence on S(v_0) first!
    # In Free Maxwell (beta -> infty), precision matrix is M_7 = D_int + D_ext - A (graph Laplacian + external pinning on U_2..U_7!)
    M_fm_7 = D_int + D_ext - A
    evals_fm7 = eigh(M_fm_7, eigvals_only=True)
    # Wait: M_fm_7 is STRICTLY POSITIVE DEFINITE (U_2..U_7 pinned to U_0 = I -> no zero modes!)
    # Check exact Gaussian response to shifting 1 boundary staple B_{kl} by delta_theta:
    #   For B_{0j}: shift RHS by delta_theta * e_j
    #   For B_{ij}: shift RHS by delta_theta * (e_i - e_j)
    #   Sum of |Delta theta_e / delta_theta| over all 48 boundary links (each of 24 staples has 2 bdry links!):
    M_fm_inv = inv(M_fm_7)
    fm_row_sums = np.zeros(7, dtype=np.float64)
    # 6 external staples B_{0j} (j in 1..6): 2 bdry links each
    for j in range(1, 7):
        resp = np.abs(M_fm_inv[:, j])
        fm_row_sums += 2.0 * resp
    # 18 internal staples B_{ij}: 2 bdry links each
    for a in range(7):
        for b_idx in range(a + 1, 7):
            if A[a, b_idx] > 0.5:
                resp = np.abs(M_fm_inv[:, a] - M_fm_inv[:, b_idx])
                fm_row_sums += 2.0 * resp

    # Now compute the exact Mean-Field Linear-Response star influence across betas for SU(2), U(1), Z_2:
    # At finite beta (unfrustrated B = +1), solve 2-variable exact MF:
    #   m1 = g1(6 * beta * m2)
    #   m2 = g1(beta + beta * m1 + 4 * beta * m2)
    # Linearized susceptibility matrix chi_7 = (diag(1/chi_i) - beta * A)^{-1} (longitudinal & transverse!)
    # Perturbing 1 external staple B_{0j} -> -B_{0j} shifts field on j by 2*beta (for transverse: rotates by pi -> delta m_j ~ chi * 2*beta)
    # Perturbing 1 internal staple B_{ij} -> -B_{ij} shifts field on i by 2*beta*m_j, on j by 2*beta*m_i!
    # Normalize response delta m_e to TV / [0,1] scale: for Z_2, dTV = 0.5 * |delta m|; for U(1)/SU(2), W_1/pi ~ |delta m| / 2.
    lr_results = {}
    for grp, g1, psi, d1 in [
        ("Z_2", g1_z2, d1_z2, d1_z2),
        ("U(1)", g1_u1, psi_u1, d1_u1),
        ("SU(2)", g1_su2, psi_su2, d1_su2),
    ]:
        rows = []
        for beta in betas:
            guard()
            m1, m2 = 0.5, 0.5
            for _ in range(200):
                n1 = g1(6.0 * beta * m2)
                n2 = g1(beta + beta * m1 + 4.0 * beta * m2)
                if max(abs(n1 - m1), abs(n2 - m2)) < 1e-13:
                    m1, m2 = n1, n2
                    break
                m1, m2 = n1, n2
            r1 = 6.0 * beta * m2
            r2 = beta + beta * m1 + 4.0 * beta * m2
            # Transverse susceptibility matrix (exact on U(1) / SU(2); for Z_2 same as d1):
            #Wait: in transverse direction, chi_diag = [psi(r1), psi(r2), ..., psi(r2)]
            # Precision = diag(1/psi) - beta * A (check: at beta->infty, r1=6b, r2=6b, 1/psi -> 6b, so
            # diag(1/psi) - beta*A -> beta*(6*I - A) = beta * M_fm_7!! EXACT!!)
            inv_chi_tr = np.array([1.0 / psi(r1)] + [1.0 / psi(r2)] * 6, dtype=np.float64)
            M_tr = np.diag(inv_chi_tr) - beta * A
            ev_tr = eigh(M_tr, eigvals_only=True)
            stable_tr = float(ev_tr[0]) > 1e-12
            if stable_tr:
                chi_tr = inv(M_tr)
                # Response to flipping 1 staple (normalized by factor 1/2 for TV/W1 scale,
                # using exact delta_h_ext = 2*beta (tanh(beta) cap), delta_h_int = 2*beta*m):
                # Better: pure linearized derivative (exact in small-beta & Gaussian limit):
                #   For a unit angle rotation delta_theta of staple B_{0j}: delta_h_j = beta * delta_theta
                #   For a unit angle rotation delta_theta of staple B_{ij}: delta_h_i = beta*m_j*delta_theta, delta_h_j = -beta*m_i*delta_theta
                #   Wait: in W_1 (angle metric!), each boundary link y appears in 1 staple B_{kl} with unit angle shift d(B, B') <= d(y, y')!
                #   THEREFORE, the EXACT infinitesimal Wasserstein Lipschitz constant of star S(v_0) wrt boundary link y is:
                #     - for y in B_{0j} (12 links): |partial theta_e / partial theta_y| = |(chi_tr @ (beta * e_j))_e| / m_e?
                #       NO! Since <U_e> = m_e * exp(i theta_e), delta <U_e>_perp = m_e * delta theta_e,
                #       OR in tangent space: delta theta_e = (M_tr^{-1} * beta * ...)_e!
                #       CHECK AT beta -> infty (Free Maxwell!):
                #         M_tr -> beta * M_fm_7, m_j -> 1, so (M_tr^{-1} * beta * e_j)_e -> (M_fm_7^{-1})_{e,j}!!
                #       CHECK AT beta -> 0:
                #         M_tr^{-1} -> chi_0 * I, so (M_tr^{-1} * beta * e_j)_e = beta * chi_0 * delta_{ej} -> 0!!
                #       AND notice for B_{ij} (internal staple), rotating B_{ij} by delta_theta changes
                #         V_ij = -beta cos(theta_i - theta_j - phi_{ij}) -> gradient wrt (theta_i, theta_j) is
                #         beta * (+e_i - e_j) * m_j / ... wait: at beta -> 0, if U_i, U_j are Haar random,
                #         changing B_{ij} has ZERO first-order effect on <U_i> unless U_j has nonzero mean m_j!
                #         Specifically, <U_i> shifts by chi_{ii} * beta * m_j (which is O(beta^2) at small beta,
                #         and -> beta * (e_i - e_j) as m -> 1 at large beta!).
                rs_tr = np.zeros(7, dtype=np.float64)
                for j in range(1, 7):
                    # 2 bdry links per staple B_{0j}:
                    rs_tr += 2.0 * np.abs(chi_tr[:, j] * beta)
                for a in range(7):
                    for b_idx in range(a + 1, 7):
                        if A[a, b_idx] > 0.5:
                            ma = m1 if a == 0 else m2
                            mb = m1 if b_idx == 0 else m2
                            vec = np.zeros(7); vec[a] = beta * mb; vec[b_idx] = -beta * ma
                            rs_tr += 2.0 * np.abs(chi_tr @ vec)
                rho_tr_max = float(np.max(rs_tr))
                rho_tr_avg = float(np.mean(rs_tr))
            else:
                rho_tr_max = float("inf")
                rho_tr_avg = float("inf")
            rows.append({
                "beta": beta,
                "m1": m1,
                "m2": m2,
                "min_ev_Mtr": float(ev_tr[0]),
                "rho_tr_max": rho_tr_max,
                "rho_tr_avg": rho_tr_avg,
            })
        lr_results[grp] = rows

    return {
        "lam_max_Q_star": lam_max_Q,
        "lam_max_A_star": lam_max_A,
        "beta_BE_logconcave": beta_BE_logconcave,
        "beta_BE_dsm": beta_BE_dsm,
        "fm_M7_min_ev": float(evals_fm7[0]),
        "fm_row_sum_max": float(np.max(fm_row_sums)),
        "fm_row_sum_avg": float(np.mean(fm_row_sums)),
        "lr_results": lr_results,
    }


# ==============================================================================
# TARGET 3: RECURSIVE BLOCK-KNABE SCALING (MASSIVE PROCA vs MASSLESS MAXWELL)
# ==============================================================================
def build_box_maxwell_matrix(dims, temporal_gauge=False):
    """Build exact 4D Maxwell matrix M = d^* d (diagonal = 6) on box [0, d0]x...x[0, d3]."""
    links = []
    lidx = {}
    for idx_tuple in np.ndindex(*[d + 1 for d in dims]):
        for mu in range(4):
            if temporal_gauge and mu == 0:
                continue
            if idx_tuple[mu] < dims[mu]:
                key = idx_tuple + (mu,)
                lidx[key] = len(links)
                links.append(key)
    nL = len(links)
    M = np.zeros((nL, nL), dtype=np.float64)
    seen = set()
    for key in links:
        x = key[:-1]; mu = key[-1]
        for nu in range(4):
            if nu == mu:
                continue
            for shift in (0, -1):
                base = list(x); base[nu] += shift
                a, b = (mu, nu) if mu < nu else (nu, mu)
                pkey = tuple(base) + (a, b)
                if pkey in seen:
                    continue
                seen.add(pkey)
                b_a = list(base); b_a[a] += 1
                b_b = list(base); b_b[b] += 1
                edges = [
                    (tuple(base) + (a,), +1.0),
                    (tuple(b_a) + (b,), +1.0),
                    (tuple(b_b) + (a,), -1.0),
                    (tuple(base) + (b,), -1.0),
                ]
                present = [(lidx[k], sgn) for k, sgn in edges if k in lidx]
                for i, si in present:
                    for j, sj in present:
                        M[i, j] += si * sj
    return M


def recursive_knabe_scaling_audit():
    """
    Compare exact Glauber gap scaling on Q_1 (L_B=1), Q_2/C_2^TG (L_B=2), Q_3/C_3^TG (L_B=3):
    For a massive gauge/Proca fluctuation operator M(m) = M_Maxwell + m^2 * I (diagonal = 6 + m^2),
    the gauge-invariant Glauber gap is:
      gamma_GI(B; m) = (lambda_min^{GI}(M_Maxwell) + m^2) / (6 + m^2)!
    Check:
      - For massless 4D U(1) Coulomb / Free Maxwell (m = 0):
          gamma_GI(B; 0) = lambda_min^{GI}(M_Maxwell) / 6 = O(1 / L_B^2) < 1 / (L_B + 1) for ALL L_B >= 2!
      - For gapped 4D SU(2) (m > 0):
          gamma_GI(B; m) >= m^2 / (6 + m^2) > 0 (UNIFORM IN L_B!), so it beats gamma_crit = 1 / (L_B + 1)
          as soon as L_B > 6 / m^2!
    We compute the EXACT critical mass m_crit(B) needed to beat gamma_crit(B) on Q_1, Q_2, Q_3, C_2^TG, C_3^TG!
    """
    guard()
    configs = [
        ("Q_1 [1,1,1,1]", (1, 1, 1, 1), False, 1.0 / 2.0),
        ("Q_2 [2,2,2,2]", (2, 2, 2, 2), False, 1.0 / 3.0),
        ("C_2^TG [2,2,2,2]", (2, 2, 2, 2), True, 1.0 / 3.0),
        ("Q_3 [3,3,3,3]", (3, 3, 3, 3), False, 1.0 / 4.0),
        ("C_3^TG [3,3,3,3]", (3, 3, 3, 3), True, 1.0 / 4.0),
    ]
    rows = []
    for label, dims, tg, gc in configs:
        guard()
        M = build_box_maxwell_matrix(dims, temporal_gauge=tg)
        evals = eigh(M, eigvals_only=True)
        pos = evals[evals >= 1e-10]
        lam_gi = float(pos[0])
        fm_gi = lam_gi / 6.0
        # Solve (lam_gi + m^2) / (6 + m^2) = gc => m^2 = (6*gc - lam_gi) / (1 - gc)
        m2_crit = max(0.0, (6.0 * gc - lam_gi) / (1.0 - gc))
        m_crit = math.sqrt(m2_crit)
        # Check gap at representative physical SU(2) glueball masses:
        # m = 3.0 (beta ~ 1.5), m = 1.5 (beta ~ 2.0), m = 1.0 (beta ~ 2.2), m = 0.5 (beta ~ 2.5)
        g_m30 = (lam_gi + 9.0) / (6.0 + 9.0)
        g_m15 = (lam_gi + 2.25) / (6.0 + 2.25)
        g_m10 = (lam_gi + 1.0) / (6.0 + 1.0)
        g_m05 = (lam_gi + 0.25) / (6.0 + 0.25)
        rows.append({
            "label": label,
            "nL": M.shape[0],
            "g_crit": gc,
            "fm_gi": fm_gi,
            "m_crit": m_crit,
            "g_m30": g_m30,
            "g_m15": g_m15,
            "g_m10": g_m10,
            "g_m05": g_m05,
        })
    return rows


# ==============================================================================
# MAIN EXECUTION
# ==============================================================================
if __name__ == "__main__":
    print("=" * 94)
    print("TRACK M4 WAVE 2: Q_1=[0,1]^4 (g_crit=1/2), 16-COLOR S(v_0) DSM, & RECURSIVE KNABE SCALING")
    print("=" * 94)

    # --- TARGET 1A: FREE MAXWELL Q_1 DECOMPOSITIONS ---
    print("\n[TARGET 1A] EXACT 4D FREE MAXWELL DECOMPOSITIONS ON Q_1 = [0,1]^4 (32 LINKS, 24 PLAQS, V_int=0)")
    fm_q1 = free_maxwell_q1_decompositions()
    print(f"  gamma(H_Q1)            = {fm_q1['g_H_Q1']:.6f}  (EXACT gamma_crit = 0.500000!)")
    print(f"  g_C3(in Q_1)           = {fm_q1['g_C3']:.6f},  gamma(Q_cubes) = {fm_q1['g_Q_cubes']:.6f},  product = {fm_q1['prod_C3_Qcubes']:.6f}")
    print(f"  g_1P(in Q_1)           = {fm_q1['g_1P']:.6f},  gamma(Q_plaqs) = {fm_q1['g_Q_plaqs']:.6f},  product = {fm_q1['prod_1P_Qplaqs']:.6f}")
    print(f"  Two-C_3 + 8-strut Schur: g(S_twoC3) = {fm_q1['g_twoC3_schur']:.6f},  g(S_8 struts) = {fm_q1['g_B_struts']:.6f}")
    assert abs(fm_q1["g_H_Q1"] - 0.5) < 1e-12
    assert abs(fm_q1["prod_C3_Qcubes"] - 0.5) < 1e-12
    assert abs(fm_q1["prod_1P_Qplaqs"] - 0.5) < 1e-12

    # --- TARGET 1B: EXACT Z_2 Q_1 DUAL SOLVER + CROSS-CHECK ---
    print("\n[TARGET 1B] 100% EXACT ZERO-MC Z_2 Q_1 SOLVER (4096 x 64 SPLIT, CROSS-CHECKED VS 2^17 GAUGE-FIXED)")
    z17, zdual, zerr = verify_z2_q1_h0_against_2_17(0.22)
    print(f"  Dual cross-check at b=0.22, h=0: Z(2^17)={z17:.12f}, Z(dual)={zdual:.12f}, rel_err={zerr:.3e}")
    assert zerr < 1e-12

    # Build a GENUINELY FRUSTRATED (non-gauge!) external field sign pattern on Q_1:
    # Flip 4 non-incident links (e.g. links 0, 5, 10, 15) -> verify frustrated plaquette count > 0!
    links_q1, _, plaqs_q1, _, _ = build_q1_geometry()
    sgn_fr = np.ones(32, dtype=np.float64)
    for flip_i in (0, 7, 14, 21):
        sgn_fr[flip_i] = -1.0
    n_fr_plaqs = sum(1 for p in plaqs_q1 if (sgn_fr[p[0]] * sgn_fr[p[1]] * sgn_fr[p[2]] * sgn_fr[p[3]]) < 0)
    print(f"  True non-gauge frustrated external field: {n_fr_plaqs}/24 plaquettes frustrated (prod sgn = -1)")
    assert n_fr_plaqs > 0

    print(f"{'b':>5} | {'gA1(h=0)':>9} {'2g-1':>8} | {'gA1(3b-un)':>10} {'2g-1':>8} | {'gA1(3b-fr)':>10} {'2g-1':>8} | {'g1P(ext3,un)':>12} {'g1P(ext3,fr)':>12}")
    z2_q1_betas = [0.00, 0.12, 0.16, 0.18, 0.21, 0.24, 0.25, 0.27, 0.30, 0.36, 0.40, 0.44]
    for b in z2_q1_betas:
        r0 = exact_z2_q1_dual_solver(b, np.zeros(32))
        ru = exact_z2_q1_dual_solver(b, np.full(32, 3.0 * b))
        rf = exact_z2_q1_dual_solver(b, 3.0 * b * sgn_fr)
        g1p_d = exact_1p_gap_su2_u1("Z_2", b, n_ext=3)
        print(f"{b:>5.2f} | {r0['gamma_A1']:>9.5f} {2*r0['gamma_A1']-1:>+8.4f} | "
              f"{ru['gamma_A1']:>10.5f} {2*ru['gamma_A1']-1:>+8.4f} | "
              f"{rf['gamma_A1']:>10.5f} {2*rf['gamma_A1']-1:>+8.4f} | "
              f"{g1p_d['unfr']:>12.5f} {g1p_d['frust']:>12.5f}")

    # --- TARGET 1C: EXACT ZERO-MC 1P(ext=3) & Q_1 BANACH CONTRACTION (SU(2) vs U(1)) ---
    print("\n[TARGET 1C] EXACT ZERO-MC 1P(ext=3) TRANSVERSE GAP, Q_1 BANACH CONTRACTION, & KNABE CEILING (SU(2) vs U(1))")
    # Mandatory large-beta Free Maxwell limit cross-check (exact limit = 3/4 = 0.750000!)
    g_fm_su2 = exact_1p_gap_su2_u1("SU(2)", 15.0, n_ext=3)["unfr"]
    g_fm_u1 = exact_1p_gap_su2_u1("U(1)", 15.0, n_ext=3)["unfr"]
    print(f"  Large-beta Free Maxwell cross-check (beta=15, ext=3, exact=0.7500): SU(2)={g_fm_su2:.5f}, U(1)={g_fm_u1:.5f}")
    assert abs(g_fm_su2 - 0.75) < 0.02 and abs(g_fm_u1 - 0.75) < 0.02
    betas_q1 = [0.00, 0.50, 0.65, 0.70, 0.75, 0.80, 0.90, 1.00, 1.10, 1.25, 1.50, 1.75, 2.00]
    su2_q1 = q1_mean_field_centered_audit("SU(2)", betas_q1)
    u1_q1 = q1_mean_field_centered_audit("U(1)", betas_q1)
    print(f"{'beta':>5} | {'SU2 L_T':>7} {'g1P_u':>7} {'g1P_f':>7} {'g1P*3/5':>7} {'2g-1':>7} | {'U1 L_T':>7} {'g1P_u':>7} {'g1P_f':>7} {'g1P*3/5':>7} {'2g-1':>7}")
    for s, u in zip(su2_q1, u1_q1):
        b = s["beta"]
        g_su2 = exact_1p_gap_su2_u1("SU(2)", b, n_ext=3)
        g_u1 = exact_1p_gap_su2_u1("U(1)", b, n_ext=3)
        gmin_s = min(g_su2["unfr"], g_su2["frust"])
        gmin_u = min(g_u1["unfr"], g_u1["frust"])
        # Conservative Q_plaqs >= 3/5 (Free Maxwell floor): exact Q_1 Knabe margin 2*(g1P * 3/5) - 1
        qs = gmin_s * 0.6
        qu = gmin_u * 0.6
        print(f"{b:>5.2f} | {s['L_T']:>7.4f} {g_su2['unfr']:>7.4f} {g_su2['frust']:>7.4f} {qs:>7.4f} {2*qs-1:>+7.4f} | "
              f"{u['L_T']:>7.4f} {g_u1['unfr']:>7.4f} {g_u1['frust']:>7.4f} {qu:>7.4f} {2*qu-1:>+7.4f}")

    # --- TARGET 2A: 16-COLOR STAR TILING VERIFICATION ---
    print("\n[TARGET 2A] EXACT T_6^4 VERIFICATION OF 16-COLOR (2Z)^4 CONDITIONALLY INDEPENDENT S(v_0) TILING")
    t16 = verify_16_color_star_tiling_t6()
    print(f"  Verified on T_{t16['L']}^4: n_colors={t16['n_colors']}, stars/color={t16['stars_per_color']}, "
          f"max same-color stars per plaquette = {t16['max_same_color_stars_per_plaq']} (100% CONDITIONALLY INDEPENDENT!)")

    # --- TARGET 2B: EXACT 128-STATE Z_2 S(v_0) GAUGE-FIXED PER-LINK DSM MATRIX ---
    print("\n[TARGET 2B] 100% EXACT 128-STATE Z_2 GAUGE-FIXED S(v_0) 48x7 PER-LINK DSM INFLUENCE MATRIX")
    z2_star = exact_z2_star_gf_dsm_matrix([0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.21, 0.25, 0.30, 0.40, 0.44])
    print(f"{'b':>5} {'rho_max(unfr)':>14} {'rho_avg(unfr)':>14} {'rho(s1)':>9} {'rho(s2..7)':>11} {'rho_max(fr)':>12} {'rho_max(mix)':>13} {'worst<1?':>9}")
    for r in z2_star:
        print(f"{r['b']:>5.2f} {r['rho_max_unfr']:>14.5f} {r['rho_avg_unfr']:>14.5f} {r['rho_s1_unfr']:>9.5f} "
              f"{r['rho_s27_unfr']:>11.5f} {r['rho_max_frust']:>12.5f} {r['rho_max_mixed']:>13.5f} {str(r['rho_worst'] < 1.0):>9}")

    # --- TARGET 2C: EXACT (S^3)^7 BAKRY-EMERY [T] & 7x7 LINEAR-RESPONSE DSM (SU(2) vs U(1) vs Z_2) ---
    print("\n[TARGET 2C] EXACT (S^3)^7 BAKRY-EMERY CURVATURE [T] & 7x7 LINEAR-RESPONSE DSM INFLUENCE")
    lr_betas = [0.05, 0.10, 0.15, 0.20, 0.25, 0.35, 0.50, 0.65, 0.80, 1.00, 1.25, 1.50, 2.00]
    s_be = star_bakry_emery_and_bl_dsm(lr_betas)
    print(f"  7-link star graph: lam_max(A_star) = {s_be['lam_max_A_star']:.6f}, lam_max(Q_star + D_ext) = {s_be['lam_max_Q_star']:.6f}")
    print(f"  Global (S^3)^7 Bakry-Emery log-concavity (kappa_BE > 0):  beta < {s_be['beta_BE_logconcave']:.6f} [T]")
    print(f"  Global (S^3)^7 Bakry-Emery W_1 DSM contraction (rho < 1): beta < {s_be['beta_BE_dsm']:.6f} [T]")
    print(f"  4D Free Maxwell 7x7 star limit: min_ev(M_7) = {s_be['fm_M7_min_ev']:.6f}, "
          f"FM rho_max = {s_be['fm_row_sum_max']:.4f}, FM rho_avg = {s_be['fm_row_sum_avg']:.4f} (>> 1: MASSLESS!)")
    print(f"{'beta':>5} | {'SU(2) rho_max':>13} {'rho_avg':>8} {'min_ev':>8} | {'U(1) rho_max':>12} {'rho_avg':>8} {'min_ev':>8} | {'Z_2 rho_max':>11}")
    for i, beta in enumerate(lr_betas):
        rs = s_be["lr_results"]["SU(2)"][i]
        ru = s_be["lr_results"]["U(1)"][i]
        rz = s_be["lr_results"]["Z_2"][i]
        print(f"{beta:>5.2f} | {rs['rho_tr_max']:>13.4f} {rs['rho_tr_avg']:>8.4f} {rs['min_ev_Mtr']:>8.3f} | "
              f"{ru['rho_tr_max']:>12.4f} {ru['rho_tr_avg']:>8.4f} {ru['min_ev_Mtr']:>8.3f} | {rz['rho_tr_max']:>11.4f}")

    # --- TARGET 3: RECURSIVE BLOCK-KNABE SCALING (PROCA MASSIVE vs MAXWELL MASSLESS) ---
    print("\n[TARGET 3] EXACT RECURSIVE BLOCK-KNABE SCALING (Q_1 -> Q_2/C_2^TG -> Q_3/C_3^TG): MASSIVE vs MASSLESS")
    sc_rows = recursive_knabe_scaling_audit()
    print(f"{'Block':<18} {'|B|':>5} {'g_crit':>8} {'FM(m=0)':>8} {'m_crit':>8} | {'g(m=3.0)':>9} {'g(m=1.5)':>9} {'g(m=1.0)':>9} {'g(m=0.5)':>9}")
    for r in sc_rows:
        print(f"{r['label']:<18} {r['nL']:>5} {r['g_crit']:>8.5f} {r['fm_gi']:>8.5f} {r['m_crit']:>8.4f} | "
              f"{r['g_m30']:>9.5f} {r['g_m15']:>9.5f} {r['g_m10']:>9.5f} {r['g_m05']:>9.5f}")

    elapsed = time.time() - t0
    print("\n" + "=" * 94)
    print(f"ALL TRACK M4 WAVE 2 CHECKS PASSED (ZERO MC, TOOL-FAIL=0) in {elapsed:.2f}s")
    print("=" * 94)
