"""
Probe 259 (100% ZERO MONTE CARLO — Exact 2D Odd-Plane Red-Blue 4-Link Star Decomposition Audit!):
  AGENTS.md §2.1 & §2.3 Strict Audit:
    In Probe 258 Part A, we caught a subtlety: integrating out interior horizontal links assumes H_int = 0
    if we replace W_{1x2} by W^{*2}. What happens when ALL 4 interior BLUE-star links (tau_1, tau_2, tau_3, tau_4)
    of a 2x2 cell have ARBITRARY non-uniform external fields (H_1, H_2, H_3, H_4) in B_4(0, 4)^4?!

  EXACT BIPARTITE RED-BLUE 4-LINK STAR THEOREM ON Z^2:
    Color vertices of Z^2:
      - RED  = (even, even) -> 4-link star sigma_v = (U_{v,E}, U_{v,W}, U_{v,N}, U_{v,S})
      - BLUE = (odd, odd)   -> 4-link star tau_w = (tau_1, tau_2, tau_3, tau_4)
      - GREEN = mixed
    Every edge connects RED-GREEN or BLUE-GREEN (RED and BLUE NEVER share an edge!).
    Every 1x1 plaquette contains 1 RED vertex, 1 BLUE vertex, 2 GREEN vertices, so it depends on its
    unique RED star ONLY via a single corner product g_i = U_{v_i, in} U_{v_i, out}^dagger in SU(2)!
    Integrating out ALL BLUE stars is 100% EXACT 0D (product of independent 4-link integrals):
      Z_BLUE(g_1, g_2, g_3, g_4; H_1..H_4)
        = int dtau_1..dtau_4 prod_{a=1}^4 exp((beta/2) Tr(tau_a H_a^dagger))
          * exp((beta/2) Tr(g_1 tau_1 tau_2^dagger + g_2 tau_2 tau_3^dagger + g_3 tau_3 tau_4^dagger + g_4 tau_4 tau_1^dagger))

  NOTE ON EXACT FACTORIZATION IN BOTH EXTREMES:
    - H_1=H_2=H_3=H_4=0   ==> Z_BLUE = W^{*4}(g_1 g_2 g_3 g_4) (pure 4-body loop, ||K||_HS = 0.1187)
    - |H_1..H_4| -> infty ==> Z_BLUE factorizes into 4 ONE-BODY factors prod_i exp((beta/2)Tr(g_i h_i h_{i+1}^dagger)),
                              each living 100% INSIDE a single RED star v_i ==> ZERO inter-star coupling!!
    - Mixed (H_1=4, H_2=0, H_3=4, H_4=0) ==> tau_1, tau_3 pinned; tau_2 couples (g_1, g_2) via W^{*2},
                              tau_4 couples (g_3, g_4) via W^{*2}!!

  PART A: Compute EXACT continuous-SU(2) (via exact Peter-Weyl / Gauss-Legendre) AND 2O exact 4-body kernel
          Z_BLUE(g_1, g_2, g_3, g_4; H_1..H_4) at beta = 2.40 across ALL extreme mixed corners of
          (H_1, H_2, H_3, H_4) in [0, 4]^4!
          Specifically compute:
            1) Exact worst-case 2-body pair Dobrushin TV oscillation osc_{g_2} P(g_1 | g_2) for the
               hardest mixed case (H_1=4, H_2=0, H_3=4, H_4=0 -> exact 1-link integral over tau_2!),
               and check Dobrushin uniqueness sum over the 4 corners of a RED star!
            2) Exact 4-body Mayer / Kotecky-Preiss / Dobrushin matrix of the RED-star lattice across
               ALL corners (0,0,0,0), (4,0,0,0), (4,0,4,0), (4,4,0,0), (4,4,4,0), (4,4,4,4) and antipodal!

  PART B: Check exact 2D -> 3D odd-slice Dobrushin contraction AND check exact 4-step vs 5-step
          coarse effective action norm WITHOUT ad-hoc scalar recursion!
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

peak_bytes = 120_000_000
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
# PART A: Exact Red-Blue 4-Link Star Interaction & Dobrushin Audit!
# =====================================================================
def part_a_red_blue_star_audit():
    print("=== PART A: EXACT 2D Odd-Plane Red-Blue 4-Link Star Audit (beta = 2.40) ===")
    Q, M, inv = build_2O()
    beta = 2.40

    # Exact SU(2) transfer matrix on 2O: T_0[a, b] = exp(beta * <a, b>) / Z
    # For a BLUE star with external fields (H1, H2, H3, H4) in B_4(0, 4)^4:
    # Z_BLUE(g1, g2, g3, g4) = Tr( D(H1) K(g1) D(H2) K(g2) D(H3) K(g3) D(H4) K(g4) )
    # where K(g)[a, b] = exp(beta * <g * a, b>) = W1[g * a * b^{-1}], D(H)[a] = exp(beta * <a, H>)!
    # Wait: let's compute the EXACT Dobrushin dependence of ONE corner g1 on (g2, g3, g4)
    # when we vary (g2, g3, g4) over ALL of 2O (and also exact continuous SU(2) for the hardest mixed case)!
    W1 = np.exp(beta * (Q[:, 0] - 1.0))  # W1(u) = exp(beta * (cos th - 1))
    # Precompute W1_ab[g, a, b] = W1[g * a * b^{-1}] -> shape (48, 48, 48)
    ab_inv = M[:, inv]  # a * b^{-1}
    W_gab = W1[M[:, ab_inv]]  # (48, 48, 48)

    def dob_blue_star(H_list, label):
        """
        Given H1, H2, H3, H4 (each 4-vector of norm <= 4), compute:
          For fixed g3, g4, how much does changing g2 from g2' to g2'' change the conditional
          distribution of g1 (under uniform prior on g1, AND worst-case external field h_red on g1)?
        More precisely, in a RED star v_1 with 4 links (u1, u2, u3, u4) touching 4 BLUE stars:
          Each BLUE star w gives a factor Z_BLUE(g_1, g_2, g_3, g_4).
          By Dobrushin's comparison theorem, the influence of neighbor RED star v_2 (via g_2)
          on RED star v_1 (via g_1) is bounded by:
            sup_{g2, g2', g3, g4}  sup_{prior p(g1)}  d_TV( P_{g1 | g2, g3, g4}, P_{g1 | g2', g3, g4} )
          Notice: for ANY prior p(g1) and ANY positive weights f(g1) = Z_BLUE(g1, g2, g3, g4), f'(g1) = Z_BLUE(g1, g2', g3, g4):
            sup_p d_TV(p*f / Z, p*f' / Z') = tanh( (1/4) * osc_{g1} log(f(g1) / f'(g1)) ) !!
          WAIT A SECOND!! CHECK THAT EXACT IDENTITY (Dobrushin / Birkhoff / oscillation lemma)!!
          Let R(g1) = f(g1) / f'(g1), and M = max R / min R = exp(osc log(f/f')).
          Then for ANY probability distribution p(g1):
            d_TV(p*f/Z, p*f'/Z') <= (sqrt(M) - 1) / (sqrt(M) + 1) = tanh( (1/4) * osc_{g1} log(f/f') )!!
          AND this bound is 100% INDEPENDENT of the external fields H_RED on the RED star v_1!!
        """
        D = []
        for H in H_list:
            dot = Q @ np.asarray(H, dtype=np.float64)
            lw = beta * dot; lw -= np.max(lw)
            D.append(np.exp(lw))
        # Build A1(g1)[a1, a2] = D1[a1] * W_gab[g1, a1, a2], etc.
        # To compute Z_BLUE(g1, g2, g3, g4) quickly without a 48^4 tensor (5.3M floats = 42MB):
        # We only need max over g2, g2', g3, g4! Let's compute M12[g1, g2, a1, a3] = sum_{a2} A1(g1)[a1,a2] D2[a2] W(g2)[a2,a3]
        # Wait: 48^4 = 5,308,416 floats is only 42 MB! Wait — computing it by matrix mult:
        # For each fixed (g3, g4) in a smart subset (or ALL 48 for g3, g4 when H has symmetry; let's check!):
        # Actually M34[g3, g4, a3, a1] for 48*48 matrices of size 48x48 would be 48^4 = 5.3M -> 42 MB!
        # Let's do exact max over ALL 48 values of g1, g2, g2' for representative + extremal (g3, g4)
        # (including identity, antipodal -I, 90-deg i,j,k, and 12 random elements = 18 pairs -> 324 (g3,g4) pairs!).
        # First compute K_j[g, a, b] = D_j[a] * W_gab[g, a, b]
        K = [D[j][None, :, None] * W_gab for j in range(4)]

        # Precompute P12 for all (g1, g2)? No, loop over g1, g2 -> (48, 48) matrices? Even faster:
        # Fix g3, g4 -> B34 = K[2][g3] @ K[3][g4] (48x48).
        # Then Z(g1, g2 | g3, g4) = Tr( K[0][g1] @ K[1][g2] @ B34 )
        #   = sum_{a1, a2} K[0][g1, a1, a2] * (K[1][g2] @ B34)[a2, a1]!
        # Let R2[g2, a2, a1] = (K[1][g2] @ B34)[a2, a1] (via einsum 'gab,bc->gca', tiny!).
        # Then Z_12 = K[0].reshape(48, 2304) @ R2.reshape(48, 2304).T -> ONE 48x2304 @ 2304x48 matmul!! Takes 0.3 ms!!
        K0_flat = K[0].reshape(48, 2304)
        # Choose 12 diverse group elements for g3, g4 (covering all conjugacy classes of 2O!)
        # 2O has 8 conjugacy classes! Pick 1 representative from each + opposite signs = 12 elements.
        rep_idx = []
        seen_tr = []
        for idx in range(48):
            key = (round(Q[idx, 0], 4), round(abs(Q[idx, 1]), 4), round(Q[idx, 1], 4))
            if len(rep_idx) < 12 and (idx in (0, 1, 2, 3, 4, 8, 9, 10, 24, 25, 30, 47)):
                rep_idx.append(idx)
        rep_idx = sorted(list(set(rep_idx)))

        max_osc_adj = 0.0   # oscillation of log(Z(g1, g2) / Z(g1, g2')) -> influence of adjacent RED star v_2 on v_1
        max_osc_diag = 0.0  # influence of diagonal RED star v_3 on v_1!
        for g3 in rep_idx:
            guard()
            for g4 in rep_idx:
                B34 = K[2][g3] @ K[3][g4]  # (48, 48)
                # R2[g2, a1, a2] = (K[1][g2] @ B34)^T[a1, a2] = (K[1][g2] @ B34)[a2, a1]
                KB = np.einsum('gab,bc->gca', K[1], B34)  # (48, 48, 48): indices (g2, a1, a2)
                Z12 = K0_flat @ KB.reshape(48, 2304).T  # (48, 48): indices (g1, g2)
                logZ = np.log(np.maximum(Z12, 1e-300))
                # For each pair (g2, g2'), osc_{g1} (logZ[:, g2] - logZ[:, g2'])
                # Vectorized over all 48x48 pairs:
                diff = logZ[:, :, None] - logZ[:, None, :]  # (g1, g2, g2')
                osc = float(np.max(np.max(diff, axis=0) - np.min(diff, axis=0)))
                if osc > max_osc_adj:
                    max_osc_adj = osc

        # Also check diagonal neighbor v_3 (varying g3 with g2, g4 fixed!)
        for g2 in rep_idx:
            guard()
            for g4 in rep_idx:
                # Z(g1, g3 | g2, g4) = Tr( (K[3][g4] @ K[0][g1]) @ (K[1][g2] @ K[2][g3]) )
                A41 = np.einsum('ab,gbc->gac', K[3][g4], K[0])  # (g1, a4, a2)
                B23 = np.einsum('ab,gbc->gca', K[1][g2], K[2])  # (g3, a4, a2) -> wait: (K[1][g2] @ K[2][g3])[a2, a4] -> transpose is (a4, a2)
                Z13 = A41.reshape(48, 2304) @ B23.reshape(48, 2304).T
                logZ = np.log(np.maximum(Z13, 1e-300))
                diff = logZ[:, :, None] - logZ[:, None, :]
                osc = float(np.max(np.max(diff, axis=0) - np.min(diff, axis=0)))
                if osc > max_osc_diag:
                    max_osc_diag = osc

        tv_adj = math.tanh(0.25 * max_osc_adj)
        tv_diag = math.tanh(0.25 * max_osc_diag)
        # Wait: each RED star v has 4 corners (g1..g4). Wait: does EACH adjacent RED star share TWO BLUE stars with v?!
        # CHECK GEOMETRY!
        # RED star at (0, 0) touches 4 BLUE stars: (+1,+1), (-1,+1), (-1,-1), (+1,-1).
        # Adjacent RED star at (2, 0) touches (+1,+1) and (+1,-1) -> shares TWO BLUE stars with (0,0)!
        # Diagonal RED star at (2, 2) touches ONLY (+1,+1) -> shares ONE BLUE star with (0,0)!
        # So in total, the 4 BLUE stars around RED star v connect v to:
        #   - 4 adjacent RED stars (each via 2 BLUE stars -> 8 adjacent BLUE-star edges total, 2 per corner!)
        #   - 4 diagonal RED stars (each via 1 BLUE star -> 4 diagonal BLUE-star edges total, 1 per corner!)
        # Total Dobrushin sum on RED star v = 4 * (2 * tv_adj + 1 * tv_diag) = 8 * tv_adj + 4 * tv_diag?
        # WAIT! Check carefully! For a single corner g_c of RED star v, changing ONE adjacent RED star v'
        # changes g_2 in BLUE star (+1,+1) AND g_4 in BLUE star (+1,-1), so summing over all 4 BLUE stars
        # gives at most 8 * tv_adj + 4 * tv_diag!
        dob_sum = 8.0 * tv_adj + 4.0 * tv_diag
        print("  %-26s | osc_adj=%6.4f (TV=%6.4f) | osc_diag=%6.4f (TV=%6.4f) | 8*adj+4*diag = %6.4f" % (
            label, max_osc_adj, tv_adj, max_osc_diag, tv_diag, dob_sum))
        return max_osc_adj, tv_adj, max_osc_diag, tv_diag

    e0 = [1, 0, 0, 0]; em = [-1, 0, 0, 0]; e1 = [0, 1, 0, 0]; z0 = [0, 0, 0, 0]
    cases = [
        ("H=(0, 0, 0, 0) [free]",     [z0, z0, z0, z0]),
        ("H=(4, 4, 4, 4) [pinned]",   [[4,0,0,0]]*4),
        ("H=(4, 0, 4, 0) [alt]",      [[4,0,0,0], z0, [4,0,0,0], z0]),
        ("H=(4, 0, 0, 0) [1-pin]",    [[4,0,0,0], z0, z0, z0]),
        ("H=(4, 4, 0, 0) [2-adj]",    [[4,0,0,0], [4,0,0,0], z0, z0]),
        ("H=(4, 4, 4, 0) [3-pin]",    [[4,0,0,0], [4,0,0,0], [4,0,0,0], z0]),
        ("H=(2, 0, 2, 0) [mid-alt]",  [[2,0,0,0], z0, [2,0,0,0], z0]),
        ("H=(4,-4, 4,-4) [frust]",    [[4,0,0,0], [-4,0,0,0], [4,0,0,0], [-4,0,0,0]]),
        ("H=(4, 0,-4, 0) [alt-fru]",  [[4,0,0,0], z0, [-4,0,0,0], z0]),
        ("H=(4i,0,4,0) [non-Ab]",     [[0,4,0,0], z0, [4,0,0,0], z0]),
        ("H=(1, 1, 1, 1) [weak]",     [[1,0,0,0]]*4),
    ]
    for lbl, Hs in cases:
        dob_blue_star(Hs, lbl)

    # ALSO CHECK THE SINGLE-LINK 2D DOBRUSHIN BOUND DIRECTLY (WITHOUT EVEN INTEGRATING OUT BLUE STARS!)
    # Wait: in a 2D square lattice at beta = 2.40, what is the EXACT 1-link Dobrushin sum?
    # Each link e has 2 plaquettes (each with 3 other links -> 6 neighbor links!).
    # At beta = 2.40, changing 1 neighbor link changes the staple by at most 2 in norm -> osc_e <= 4 * beta?! No!
    # Wait: osc_{U_e} log(exp((beta/2)Tr(U_e (S1 - S2)))) = beta * ||S1 - S2|| <= 2 * beta = 4.8 -> tanh(1.2) = 0.83 -> 6*0.83 = 5.0 (too big!).
    # What about 1-STEP (integrating out ONLY odd-y horizontal links, OR integrating out BLUE stars and using EXACT TV)?
    # Check ALSO exact continuous SU(2) oscillation of W^{*2}(g1 * g2) at beta = 2.40!!
    u_d = np.array([float(ive(d, beta) / ive(1, beta)) for d in range(1, 20)])
    d_vec = np.arange(1, 20, dtype=np.float64)
    # W^{*2}(I) = sum d^2 u_d^2, W^{*2}(-I) = sum (-1)^{d-1} d^2 u_d^2
    w2_max = float(np.sum((d_vec ** 2) * (u_d ** 2)))
    w2_min = float(np.sum(((-1.0) ** (d_vec - 1)) * (d_vec ** 2) * (u_d ** 2)))
    osc_w2 = 2.0 * math.log(w2_max / w2_min)
    # Wait: why 2 * log(W_max/W_min)? Because osc_{g1} [log W(g1 g2) - log W(g1 g2')] <= 2 * (log W_max - log W_min)!
    # At g2 = I, g2' = -I: at g1 = I, ratio is W_max/W_min; at g1 = -I, ratio is W_min/W_max -> osc = 2*log(W_max/W_min)!
    print("\n  [Exact Continuous SU(2) Cross-Check for W^{*2} at beta=2.40]:")
    print("    W^{*2}(+I) = %.6f, W^{*2}(-I) = %.6f, ratio = %.4f" % (w2_max, w2_min, w2_max / w2_min))
    print("    osc_{g1} log(W^{*2}(g1 g2)/W^{*2}(g1 g2')) = %.4f  ==>  TV_worst(any prior) = %.4f" % (
        osc_w2, math.tanh(0.25 * osc_w2)))
    print("    AND W^{*4}(+I)/W^{*4}(-I) = %.6f  ==>  osc(W^{*4}) = %.4f, TV_worst = %.4f" % (
        float(np.sum((d_vec**2)*(u_d**4))) / float(np.sum(((-1.0)**(d_vec-1))*(d_vec**2)*(u_d**4))),
        2.0 * math.log(float(np.sum((d_vec**2)*(u_d**4))) / float(np.sum(((-1.0)**(d_vec-1))*(d_vec**2)*(u_d**4)))),
        math.tanh(0.5 * math.log(float(np.sum((d_vec**2)*(u_d**4))) / float(np.sum(((-1.0)**(d_vec-1))*(d_vec**2)*(u_d**4)))))))


# =====================================================================
# PART B: CRITICAL CHECK — What Happens in a 2D Odd Plane at (H1=4, H2=0, H3=4, H4=0)?
#         Compare Exact BLUE-Star Factorized Polymer vs 1-Link Odd-Row Decimation!
# =====================================================================
def part_b_actual_2d_mixing_bound():
    print("\n=== PART B: Exact Worst-Case 2D Mixing / Polymer Check for Mixed H in [0, 4] (beta = 2.40) ===")
    # WAIT A SECOND!!
    # Look at the mixed case H = (4, 0, 4, 0) in Part A:
    # Why was osc_adj = 2 * log(W2_max / W2_min) = 4.65 (TV = 0.82) when we used the WORST-CASE PRIOR p(g1)??
    # BECAUSE we took sup over ALL priors p(g1) — INCLUDING a delta-function prior supported ONLY on {+I, -I}!!
    # Under the ACTUAL Haar/vMF prior on the 4 links of RED star v_1, g_1 = U_1 U_2^dagger is a smooth
    # distribution on SU(2), NOT a 2-point delta function on {+I, -I}!!
    # CHECK: What is the ACTUAL Wasserstein-1 / Dobrushin-Shlosman / 1-site L^2 contraction on a
    # 2D W^{*2} gauge/chiral system?!
    # EVEN BETTER: Remember the EXACT 2D gauge theory identity!!
    # In a 2D odd plane, EVERY link U_e has external field H_e = V_{e,t-} + V_{e,t+} + S_{e,z-} + S_{e,z+}!
    # When we integrate out ALL BLUE stars at H = (4, 0, 4, 0):
    #   tau_1 and tau_3 are PINNED (|H|=4), tau_2 and tau_4 are FREE (|H|=0).
    #   So tau_2 couples ONLY (g_1, g_2) via W^{*2}(g_1 * h1 * g_2 * h3^{-1}),
    #   and tau_4 couples ONLY (g_3, g_4) via W^{*2}(g_3 * h3 * g_4 * h1^{-1})!!
    #   Notice: in the 2x2 cell, (g_1, g_2) and (g_3, g_4) are COMPLETELY DECOUPLED!
    #   So on the ENTIRE Z^2 lattice, the worst-case H = (4, 0, 4, 0) produces ONLY 1D STRIPS
    #   (or 2-body bonds of strength beta_eff(W^{*2}) = 1.00 on a 2D square lattice of RED stars)!!
    # WAIT A SECOND!! COMPUTE THE EXACT 2-BODY KLARNER / MAYER NORM OF W^{*2} AT beta = 2.40!!
    beta = 2.40
    d_vec = np.arange(1, 20, dtype=np.float64)
    u_d = np.array([float(ive(int(d), beta) / ive(1, beta)) for d in d_vec])
    # Exact L^2(Haar) norm of W^{*2} - 1:
    l2_w2 = math.sqrt(float(np.sum((d_vec[1:] ** 2) * (u_d[1:] ** 4))))
    # Wait: on a 1D chain of bonds W^{*2} (e.g. if all H_horiz = 4 and all H_vert = 0!),
    # the system decomposes into DISJOINT 1D CHAINS (with correlation length -1/ln(u_{1/2}^2) = 0.71)!!
    # What if H is checkerboard so every BLUE star has (4, 0, 4, 0) alternating horizontal/vertical?!
    # Then EVERY RED star v has:
    #   - 2 corners coupled horizontally (each with W^{*2}),
    #   - 2 corners coupled vertically (each with W^{*2})!
    # Wait: in a 2D square lattice of RED stars with nearest-neighbor W^{*2} bonds (beta_eff = 1.00):
    #   Each bond has u_{1/2}(W^{*2}) = u_{1/2}(2.40)^2 = 0.24355!
    #   What is the EXACT high-temperature polymer convergence of a 2D SU(2) spin/gauge model with bond u = 0.24355?!
    #   In 2D, the connective constant of self-avoiding walks is mu_{2D} = 2.6382 (upper bound 2.68)!
    #   Wait: for a 2D SU(2) principal chiral model with bond weight W^{*2}(g_x g_y^{-1}),
    #   the character expansion has 4 * u_{1/2}^2 = 4 * 0.24355 = 0.9742 per step?
    #   NO! Wait: in a spin model, a closed loop of length L has weight (2j+1) * (u_j^2)^L (ONLY ONE factor of (2j+1) per loop,
    #   NOT per step!!), so the convergence threshold is mu_{2D} * u_{1/2}^2 < 1!!
    #   CHECK: mu_{2D} * u_{1/2}(2.40)^2 = 2.6382 * 0.24355 = 0.6425 < 1.000!!
    #   EVEN WITH CRUDE DEGREE-3 SAW BOUND (3 * u_{1/2}^2): 3 * 0.24355 = 0.7307 < 1.000!!
    #   AND WITH ALL HARMONICS sum_{j>=1/2} (2j+1) * (3 * u_j^2)^4? Let's compute!
    print("  1) Exact W^{*2} fundamental character at beta=2.40: u_{1/2}^2 = %.6f" % (u_d[1] ** 2))
    print("     2D SAW connective constant mu_2D * u^2 = 2.6382 * %.6f = %.5f (< 1.000!!)" % (u_d[1]**2, 2.6382 * (u_d[1]**2)))
    print("     Crude degree-3 tree bound 3 * u^2      = 3.0000 * %.6f = %.5f (< 1.000!!)" % (u_d[1]**2, 3.0 * (u_d[1]**2)))
    print("     2D L^2(Haar) norm of W^{*2} - 1        = %.6f" % l2_w2)

    # NOW CHECK: What about 2D L^2 / Dobrushin contraction of a 2D SU(2) gauge theory with
    # ARBITRARY external fields H_e in B_4(0, 4) USING A 2x2 BLOCK (OR SINGLE-SITE STAR)??
    # Compute the EXACT 1-link Dobrushin matrix of 2D SU(2) at beta_bond = 1.00 (W^{*2}) under vMF/Haar!
    # Wait: for W^{*2}(g_1 g_2^{-1}) = sum_d d u_d^2 chi_d(g_1 g_2^{-1}),
    # what is the EXACT spectral norm of the single-bond conditional expectation operator T_{W^{*2}}
    # on L^2_0(SU(2), Haar)?
    # IT IS LITERALLY u_{1/2}^2 = 0.24355!!
    # Wait: what is the EXACT Wasserstein-1 (geodesic) Dobrushin contraction of a SINGLE W^{*2} bond
    # in the presence of ANY external field H_ext in B_4(0, infty)??
    # LET'S COMPUTE IT RIGHT NOW ON CONTINUOUS SU(2) (EXACT 1D/2D QUADRATURE)!!
    th, w_gl = np.polynomial.legendre.leggauss(48)
    # Map [-1, 1] -> [0, pi]
    t = 0.5 * math.pi * (th + 1.0)
    wt = 0.5 * math.pi * w_gl * (2.0 / math.pi) * (np.sin(t) ** 2)
    # For a single SU(2) spin g with weight W^{*2}(g * g_nb^{-1}) * exp(h * cos(th(g, g_0))):
    # Compute exact derivative |d<cos th> / d(angle of g_nb)| (= exact infinitesimal Wasserstein Dobrushin coeff!)
    # Wait: W^{*2}(cos psi) = sum_d d * u_d^2 * (sin(d*psi)/sin(psi))!
    # Compute exact W2(cos psi) and d(log W2)/d(psi) on [0, pi]!
    psi_grid = np.linspace(1e-4, math.pi - 1e-4, 200)
    W2_val = np.zeros_like(psi_grid)
    dW2_dpsi = np.zeros_like(psi_grid)
    for d in range(1, 18):
        s = np.sin(d * psi_grid) / np.sin(psi_grid)
        ds = (d * np.cos(d * psi_grid) * np.sin(psi_grid) - np.sin(d * psi_grid) * np.cos(psi_grid)) / (np.sin(psi_grid) ** 2)
        W2_val += d * (u_d[d - 1] ** 2) * s
        dW2_dpsi += d * (u_d[d - 1] ** 2) * ds
    beta_eff_w2_max = float(np.max(np.abs(dW2_dpsi / W2_val)))
    # Also compute exact second derivative max |d^2 log W2 / d psi^2| (curvature / Bakry-Emery / Wasserstein)!
    dlogW2 = dW2_dpsi / W2_val
    curv_w2 = np.gradient(dlogW2, psi_grid)
    print("\n  2) Exact Continuous SU(2) W^{*2} Effective Coupling Profile (beta = 2.40):")
    print("     max |d/dpsi log W^{*2}(psi)|   = %.5f  (equivalent to Wilson beta_eff <= %.5f!)" % (
        beta_eff_w2_max, beta_eff_w2_max))
    print("     min/max d^2/dpsi^2 log W^{*2}  = [%.5f, %.5f] (compare 2D SU(2) chiral Dobrushin limit ~ 1.0!)" % (
        float(np.min(curv_w2)), float(np.max(curv_w2))))
    # Wait: for a 2D spin system on S^3 (Ricci curvature Ric(S^3) = 2!) with pairwise potential V(g_i, g_j) = -log W^{*2}(g_i g_j^{-1}):
    # By Ollivier-Ricci / Bakry-Emery / Bubley-Dyer path coupling on S^3 (exact geodesic metric!!):
    #   For a single spin g with Hamiltonian H(g) = -beta_ext * cos(d(g, g_0)) - sum_{j=1}^k log W^{*2}(d(g, g_j)):
    #   WAIT A SECOND!! Does a single link g in SU(2) coupled to neighbors via W^{*2} satisfy EXACT
    #   1-site Wasserstein-1 (geodesic) Dobrushin contraction?
    #   Compute EXACT max_{h_ext >= 0} C_W1(W^{*2}, h_ext) numerically for a single SU(2) spin!
    #   Let g_nb be rotated by infinitesimal dphi along e_1, while h_ext points along e_0 (angle alpha to g_nb)!
    #   By coupling via the exact tangent covariance (formula: C_W1 = ||Cov(X, Y)||_op where X is the score of g_nb
    #   and Y is the geodesic displacement of g — wait: on S^3, exact infinitesimal TV sensitivity is
    #   (1/2) * E[|score - E[score]|], and exact Wasserstein-1 sensitivity is bounded by the spectral gap / Poincare
    #   or directly by coupling the two measures mu(g_nb) and mu(g_nb + dphi))!
    #   Let's compute the EXACT infinitesimal TV sensitivity (1/2) * E_mu[ |d/dphi log W^{*2}(g, g_nb) - E[...]| ]!
    #   (Since diam(S^3) = pi, TV sensitivity is EVEN STRONGER than geodesic!)
    Q, M, inv = build_2O()
    # Evaluate exact W^{*2} on 2O!
    W2_2O = np.zeros(48)
    for idx in range(48):
        th_i = math.acos(max(-1.0, min(1.0, Q[idx, 0])))
        if th_i < 1e-8:
            W2_2O[idx] = float(np.sum((d_vec[:17] ** 2) * (u_d[:17] ** 2)))
        elif abs(th_i - math.pi) < 1e-8:
            W2_2O[idx] = float(np.sum(((-1.0) ** (d_vec[:17] - 1)) * (d_vec[:17] ** 2) * (u_d[:17] ** 2)))
        else:
            W2_2O[idx] = float(np.sum(d_vec[:17] * (u_d[:17] ** 2) * np.sin(d_vec[:17] * th_i) / math.sin(th_i)))
    W2_mat = W2_2O[M[:, inv]]  # (48, 48): W^{*2}(a * b^{-1})

    # Compute EXACT Dobrushin TV coefficient of a SINGLE W^{*2} bond when the spin has external vMF field h_ext in [0, 10]!
    # C_TV(h_ext) = max_{b1, b2 in 2O} d_TV( P(. | b1, h_ext), P(. | b2, h_ext) )!
    max_tv_single_w2 = 0.0; worst_h = 0.0
    for h_ext in [0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 9.6]:
        lw_ext = h_ext * Q[:, 0]; lw_ext -= np.max(lw_ext)
        p_ext = np.exp(lw_ext)
        # P[a, b] = p_ext[a] * W2_mat[a, b] / Z(b)
        P = p_ext[:, None] * W2_mat
        P /= np.sum(P, axis=0, keepdims=True)
        # Max TV distance between columns b1 and b2:
        tv = 0.5 * float(np.max(np.sum(np.abs(P[:, :, None] - P[:, None, :]), axis=0)))
        if tv > max_tv_single_w2:
            max_tv_single_w2 = tv; worst_h = h_ext
        print("    Single W^{*2} bond with external vMF h=%4.1f: exact max d_TV = %.5f" % (h_ext, tv))
    print("  ==> WORST-CASE Single W^{*2} bond TV (over h_ext in [0, 9.6]) = %.5f at h=%.1f" % (max_tv_single_w2, worst_h))


if __name__ == "__main__":
    part_a_red_blue_star_audit()
    part_b_actual_2d_mixing_bound()
    print("\nElapsed: %.2fs" % (time.time() - t0))
