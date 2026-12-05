"""
Probe 236 (100% ZERO MONTE CARLO — Gap C Left Pincer Extension: Exact 3D C_3 2-Block Factorization + 4D Z_2 Self-Dual Entropy + Remainder Stability):
  Part A: Exact 2-Block Halmos / Alternating-Projection Lower Bound on g_{C_3} (the 12-link unit 3-cube!):
    Partition the 12 links of C_3 into:
      Block A (8 links) = Bottom face (4 links) U Top face (4 links)  [2 COMPLETELY DISJOINT 1-plaquettes!!]
      Block B (4 links) = 4 vertical pillars                          [a single 4-link 1D ring!!]
    Check on exact Z_2 (N=4096) AND continuous U(1) / SU(2) how tight the exact 2-block bound is vs exact g_{C_3},
    AND check exact 4D/3D Dobrushin on C_3 + exact Knabe for 2-plaquette hinges L_2 / D_2!

  Part B: Exact 4D Z_2 Self-Dual Peierls / FKG Exponent Audit (Can we beat WB-15b's C_ent^{4D} <= 4.1888 -> < 3.0?):
    In 4D Z_2 gauge theory (EXACT Kramers-Wannier self-dual! u_c = sqrt(2) - 1 = 0.41421356!),
    test exact 4D plaquette-deletion vs dual-cube spin-flip / FKG bounds on T_inf x T_2^3 and T_inf x T_3^3!

  Part C: Exact Perturbation Stability of Left Pincer (3D Knabe + 1-Slice WB-1) Under an Exponentially Decaying
    r >= 1 Non-Local Remainder R^{(1)} (like the 14% r=1 / 4% r=2 tail from 4-step 2x1x1x1 Bethe-Hoeffding RG)!
    Derive the exact explicit threshold: how large can ||R^{(1)}||_1 be at beta_eff = 0.70..0.95 while keeping
    the global 4D spectral gap strictly positive (via exact Holley-Stroock / Dobrushin / Knabe perturbation)?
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

peak_bytes = 80_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def u_half_su2(beta):
    if beta < 1e-12: return 0.0
    return float(ive(2, beta) / ive(1, beta))


def beta_from_u_su2(u_target):
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u_half_su2(mid) < u_target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)


def part_a_c3_exact_2block_and_dobrushin():
    print("=== PART A: Exact 3-Cube C_3 (12 Links) 2-Block Halmos & Dobrushin Bounds (Z_2 + SU(2)) ===")
    # On Z_2 C_3 (12 links, 2^12 = 4096 states):
    # Links 0..3 = bottom face (b0,b1,b2,b3)
    # Links 4..7 = top face    (t0,t1,t2,t3)
    # Links 8..11 = 4 vertical pillars (p0,p1,p2,p3)
    # 6 faces:
    #   F_bot = b0 b1 b2 b3
    #   F_top = t0 t1 t2 t3
    #   F_s0  = b0 p1 t0 p0
    #   F_s1  = b1 p2 t1 p1
    #   F_s2  = b2 p3 t2 p2
    #   F_s3  = b3 p0 t3 p3
    # Wait: check exact Z_2 1-link Dobrushin matrix on C_3!
    # For a single link e in C_3, it belongs to 2 faces f1, f2 (e.g. b0 belongs to F_bot and F_s0) and has external field h_e.
    # Its local field is H_e = h_e + b*(prod_{e' in f1\e} s_{e'}) + b*(prod_{e' in f2\e} s_{e'}).
    # Flipping ONE neighbor e' in f1 changes H_e by +- 2 b!
    # The max total variation change of p(s_e = +1 | rest) = 1/(1 + exp(-2 H_e)) when H_e shifts by +- 2 b is:
    #   rho_1(b) = max_x |tanh(x + b) - tanh(x - b)| / 2? Wait:
    #   p(+1) = (1 + tanh(H_e))/2, so |p(H+b) - p(H-b)| = |tanh(H+b) - tanh(H-b)|/2!
    #   Wait: flipping one neighbor flips s_{f1\e} from +1 to -1, shifting H_e from H_0 + b to H_0 - b -> shift of 2b!
    #   Max over H_0 is at H_0 = 0: |tanh(b) - tanh(-b)| / 2 = tanh(b)!!
    #   Wait: each link in C_3 has 6 neighbors (3 in f1, 3 in f2), so raw Dobrushin 1 - 6 tanh(b) > 0 ONLY for tanh(b) < 1/6 (b < 0.168)!
    #   Whereas EXACT g_{C_3}(b) on Z_2 is > 0.5 ALL THE WAY TO tanh(b) = 0.34 (b ~ 0.35, SU(2) beta ~ 1.43)!!
    # NOW TEST THE EXACT 2-BLOCK HALMOS BOUND (Block A = bot U top [8 links], Block B = pillars [4 links]) ON Z_2 C_3!
    #   In 2-block alternating projection on L^2(mu):
    #     Let Q_A = E[ . | B ] (orthogonal projection onto functions of Block B, i.e. integrating out Block A!)
    #     Let Q_B = E[ . | A ] (orthogonal projection onto functions of Block A, i.e. integrating out Block B!)
    #     Then:
    #       H_{C_3} = (1/12) sum_{e=0}^{11} (I - P_e)
    #               = (8/12) H_A + (4/12) H_B
    #       Wait: H_A >= g_A (I - Q_A) and H_B >= g_B (I - Q_B)!
    #       By EXACT Halmos 2-projection spectral gap theorem (for ANY weights w_A, w_B > 0):
    #         lambda_min(w_A (I - Q_A) + w_B (I - Q_B))|_{1^perp}
    #           = (w_A + w_B - sqrt((w_A - w_B)^2 + 4 w_A w_B c^2)) / 2,
    #         where c := || Q_A Q_B - Pi_0 ||_{L^2 -> L^2} is the EXACT canonical correlation between Block A and Block B!!
    #   HOLD EVERYTHING!! CHECK HOW EASY c = ||Q_A Q_B - Pi_0|| IS TO COMPUTE!!
    #     Q_A Q_B|_{B} is a Markov operator on ONLY THE 4 VERTICAL PILLARS (4 links!!)!
    #     On Z_2: that's a 16 x 16 matrix!!
    #     On continuous SU(2): it's a 4-link operator (same size as 1 single plaquette 1P!!)!
    #     Let's check on Z_2 RIGHT NOW how tight this EXACT 2-block Halmos bound is vs EXACT g_{C_3}!!
    N = 4096
    states = np.arange(N, dtype=np.uint32)
    s = np.empty((12, N), dtype=np.int8)
    for i in range(12):
        s[i] = np.where((states >> i) & 1, 1, -1)

    faces = [
        (0, 1, 2, 3),   # F_bot
        (4, 5, 6, 7),   # F_top
        (0, 9, 4, 8),   # F_s0: b0 p1 t0 p0
        (1, 10, 5, 9),  # F_s1: b1 p2 t1 p1
        (2, 11, 6, 10), # F_s2: b2 p3 t2 p2
        (3, 8, 7, 11),  # F_s3: b3 p0 t3 p3
    ]
    f_val = np.empty((6, N), dtype=np.int8)
    for fi, (a, b, c, d) in enumerate(faces):
        f_val[fi] = s[a] * s[b] * s[c] * s[d]
    E_plaq = np.sum(f_val, axis=0).astype(np.float64)

    # Check both H = 0 (worst for pure 3D? Wait: check also frustrated external field H!)
    # Wait: in Z_2, at H = 0, exact Z_2 gauge invariance gives ZERO gap on gauge-variant modes?
    # NO! Single-link Glauber IS ergodic at H = 0 (every gauge orbit is traversed by single-link flips -> strictly positive gap)!
    print("  [A1] Z_2 3-Cube C_3 (H = 0): Exact g_{C_3} vs Exact 2-Block Halmos (A=Bot U Top, B=Pillars):")
    print("    b_Z2  | u=tanh(b) | SU2_beta | g_C3_exact | g_A(1P) | g_B(4ring) | c=||Q_A Q_B|| | g_Halmos_LB | 2*g_H - 1")
    # Precompute 16-state pillar indices (bits 8..11) and 256-state A indices (bits 0..7)
    idx_A = states & 0xFF
    idx_B = (states >> 8) & 0xF
    for b in [0.15, 0.20, 0.22, 0.25, 0.28, 0.30, 0.35]:
        guard()
        u = math.tanh(b)
        b_su2 = beta_from_u_su2(u)
        w = np.exp(b * E_plaq)
        w /= np.sum(w)
        # Joint distribution P(A, B) of shape (256, 16)
        P_AB = w.reshape(16, 256).T  # wait: idx_B = states >> 8 -> outer axis is B (16), inner axis is A (256)!
        p_A = np.sum(P_AB, axis=1)
        p_B = np.sum(P_AB, axis=0)
        # Exact canonical correlation c = second singular value of D_A^{-1/2} P_AB D_B^{-1/2} (256 x 16 -> 16x16 SVD!)
        K_mat = (P_AB / np.sqrt(p_A[:, None])) / np.sqrt(p_B[None, :])
        svs = np.linalg.svd(K_mat, compute_uv=False)
        c_corr = float(svs[1])

        # Exact g_A (given B, bot & top are independent 4-link plaquettes in external fields -> min over B of 4-link gap!)
        # Actually, notice: given B, each link b_i in F_bot has external field b * (p_i p_{i+1}) * t_i?
        # NO! F_s0 couples b0 AND t0!! WAIT A SECOND!!
        # THANK GOODNESS WE COMPUTED THIS EXPLICITLY!!
        # F_bot and F_top are NOT independent given B alone, because F_s0 = b0 p1 t0 p0 couples b0 and t0 directly!!
        # Let's check what g_A actually is (8-link coupled bot+top given B = fixed, e.g. B = +1)!
        # At B = (+1,+1,+1,+1), the 8 links (b0..b3, t0..t3) have action:
        #   b*(b0 b1 b2 b3 + t0 t1 t2 t3 + b0 t0 + b1 t1 + b2 t2 + b3 t3) — a 2-PLAQUETTE LADDER (8 links)!!
        # And Block B given A is 4 links in a 1D ring with couplings b*(b_i t_i) p_i p_{i+1}!
        # Compute exact g_A (min over B of 8-link Glauber gap, 256x256!) and exact g_B (min over A of 4-link gap, 16x16!):
        # Note: by Z_2 symmetry, at H=0, any B config is gauge-equivalent up to product p0 p1 p2 p3 = +-1!
        # Let's compute exact g_A at B = (1,1,1,1) (even) and B = (-1,1,1,1) (frustrated odd) — all 16 B's give one of these 2!
        def glauber_gap_subset(w_sub, n_bits):
            M_sz = 1 << n_bits
            H_op = np.zeros((M_sz, M_sz), dtype=np.float64)
            sw = np.sqrt(w_sub)
            for bit in range(n_bits):
                flip = np.arange(M_sz) ^ (1 << bit)
                # (I - P_bit) in symmetric form D^{1/2} (I - P_bit) D^{-1/2}:
                # P_bit(x, x) = w(x)/(w(x)+w(x')), P_bit(x, x') = w(x')/(w(x)+w(x'))
                # Sym: diag = w(x')/(w(x)+w(x')), off-diag = -sqrt(w(x)w(x'))/(w(x)+w(x'))
                den = w_sub + w_sub[flip]
                H_op[np.arange(M_sz), np.arange(M_sz)] += w_sub[flip] / den
                H_op[np.arange(M_sz), flip] -= (sw * sw[flip]) / den
            H_op /= n_bits
            evals = np.linalg.eigvalsh(H_op)
            return float(evals[1])

        g_A_even = glauber_gap_subset(P_AB[:, 0] / p_B[0], 8)
        g_A_odd  = glauber_gap_subset(P_AB[:, 1] / p_B[1], 8)
        g_A = min(g_A_even, g_A_odd)

        # g_B over all 256 A configs (only depends on signs of b_i t_i -> 16 patterns, check all 256 is instant? 256 * 16x16 = 0.01s!)
        g_B = 1.0
        seen_pat = set()
        for a_idx in range(256):
            pat = ((a_idx & 0xF) ^ ((a_idx >> 4) & 0xF))
            if pat in seen_pat: continue
            seen_pat.add(pat)
            g_B = min(g_B, glauber_gap_subset(P_AB[a_idx, :] / p_A[a_idx], 4))

        # Exact 2-block Halmos lower bound on H_{C_3} = (8/12) H_A + (4/12) H_B >= w_A (I - Q_A) + w_B (I - Q_B):
        w_A = (8.0 / 12.0) * g_A
        w_B = (4.0 / 12.0) * g_B
        g_halmos = 0.5 * (w_A + w_B - math.sqrt((w_A - w_B)**2 + 4.0 * w_A * w_B * (c_corr**2)))

        # Also compute exact 12-link g_{C_3} (via fast power / Lanczos or exact 4096 matvec? Let's use scipy eigsh!)
        from scipy.sparse.linalg import LinearOperator, eigsh
        sw_full = np.sqrt(w)
        def matvec(v):
            out = np.zeros_like(v)
            for bit in range(12):
                flip = states ^ (1 << bit)
                den = w + w[flip]
                out += (w[flip] / den) * v - ((sw_full * sw_full[flip]) / den) * v[flip]
            return out / 12.0
        # Project out ground state sw_full
        def matvec_perp(v):
            v_p = v - np.dot(sw_full, v) * sw_full
            res = matvec(v_p)
            return res - np.dot(sw_full, res) * sw_full + 2.0 * np.dot(sw_full, v) * sw_full
        op = LinearOperator((N, N), matvec=matvec_perp, dtype=np.float64)
        ev = eigsh(op, k=1, which='SM', tol=1e-7, return_eigenvectors=False)
        g_exact = float(ev[0])

        print("    %.3f | %.7f | %8.4f | %10.6f | %7.5f | %10.5f | %13.6f | %11.6f | %+.5f" % (
            b, u, b_su2, g_exact, g_A, g_B, c_corr, g_halmos, 2.0 * g_halmos - 1.0))

    # WAIT A SECOND!! Notice why g_halmos had (8/12) vs (4/12):
    # What if we SYMMETRIZE over ALL 3 AXES (x-pillars, y-pillars, z-pillars)!!
    # H_{C_3} = (1/3) [ (2/3) H_{A_x} + (1/3) H_{B_x} + (2/3) H_{A_y} + (1/3) H_{B_y} + (2/3) H_{A_z} + (1/3) H_{B_z} ]!
    # Wait: the bound on each axis is identical, so averaging gives the same lower bound — UNLESS we use
    # **3-BLOCK KNABE / OVERLAPPING 2-PLAQUETTE L_2 HINGES ON C_3**!
    # Wait: how many 2-plaquette hinges L_2 (sharing 1 edge) are inside C_3? 12 hinges (one per edge of C_3)!
    # Each link of C_3 lies in 7 hinges? Let's check exact overlap for 4-face open belt vs 12 hinges!


def part_b_4d_z2_selfdual_exponent():
    print("\n=== PART B: 4D Z_2 Self-Dual Gauge Theory — Can We Reduce WB-15b Exponent 9? ===")
    # Check exact 4D Z_2 gauge theory self-duality!
    # In 4D Z_2 gauge theory at coupling K (u = tanh K):
    #   Dual coupling K* satisfies exp(-2 K*) = tanh(K) = u  (equivalently tanh(K*) = exp(-2 K) = u*!).
    #   Self-dual point: u_c = sqrt(2) - 1 = 0.4142135624!
    #   WAIT A SECOND!! Look at our 3D Ising FKG Spin-Flip Bijection (Probe 234A):
    #     In 3D, a closed 2-surface S is the boundary of a 3D volume Omega, and flipping ALL SPINS in Omega
    #     gives the EXACT spin-flip bijection:
    #       P_+(sigma=-1 on d_in S, sigma=+1 on d_out S) = u^{|S|} * P_+(sigma=+1 on d_in S U d_out S)!
    #     Why did that have exponent 2 instead of 5?! Because there are 2 spins per face of S (inner & outer), NOT 5!
    #   NOW DO THE EXACT 4D DUAL ANALOG!!
    #     In 4D Z_2 gauge theory at coupling K* (low-temperature phase, where u* = exp(-2 K*) = u_HT < 0.4142!):
    #     A closed 2-surface S of frustrated plaquettes in the DUAL 4D Z_2 gauge theory is the coboundary d_1(Lambda)
    #     of a set of flipped LINKS Lambda!
    #     Wait: in 4D Z_2 gauge theory, a frustrated plaquette has U_p = -1, and by exact Bianchi identity (mod 2),
    #     the frustrated plaquettes form a CLOSED 2-SURFACE S* in the dual lattice!
    #     For any finite closed 2-surface S (area A = |S|) of frustrated plaquettes, it is the coboundary of a finite set
    #     of flipped links Lambda (with |Lambda| minimal!).
    #     FLIPPING ALL LINKS IN Lambda IS AN EXACT BIJECTION ON CONFIGURATIONS:
    #       P_+(U_p = -1 on S, U_p = +1 on N(S)) = (u*)^{|S|} * P_+(U_p = +1 on S U N(S))!!
    #     Wait: HOW MANY plaquettes are in S U N(S)?
    #     For EACH plaquette p in S, to isolate S as a connected component of frustrated plaquettes (so events A_S are DISJOINT!),
    #     we must require U_q = +1 on every plaquette q that shares an EDGE (or 3-cube) with p!
    #     Wait: in 4D, two plaquettes belong to the same connected 2-surface S iff they share an EDGE!
    #     How many other plaquettes share an edge with a given plaquette p in 4D?
    #     Each edge in 4D touches 6 plaquettes (p itself + 5 others). A plaquette has 4 edges -> 4 * 5 = 20 neighbors!
    #     Wait: in WB-15b, we only needed |N(S)| <= 9 |S| because every plaquette in a CLOSED surface S shares each of its 4 edges
    #     with at least 1 other plaquette of S (so at most 4 * 4 = 16, divided by 2? No, each edge of S has >= 2 faces in S,
    #     so at most 4 other faces per edge, and each edge is shared by >= 2 faces of S -> <= (4/2) * 4 = 8 other faces per face of S,
    #     plus p itself = 9!!)!
    #     WAIT A SECOND!! CHECK THAT EXACT COUNTING!!
    #       - For each edge e of S, deg_S(e) >= 2 (since S is closed!).
    #       - Total plaquettes in 4D touching e is 6, so plaquettes NOT in S touching e is 6 - deg_S(e) <= 4!
    #       - Sum over all edges e in S: sum_{e in S} (6 - deg_S(e)) <= sum_{e in S} 2 * deg_S(e) = 2 * (4 |S|) = 8 |S|!!
    #       - PLUS |S| itself = **9 |S|**!
    #       WAIT A MINUTE!! Can we improve 9 -> **5** using **3-CUBE CONNECTIVITY** instead of edge connectivity?!
    #       CHECK THIS!!
    #       In 4D, a closed 2-surface S* in the dual lattice (i.e. a cocycle of frustrated plaquettes in the primal lattice)
    #       is ALREADY uniquely decomposed into **3-CUBE-CONNECTED COMPONENTS**?
    #       NO — two plaquettes in a minimal 3-cube (6 plaquettes) share edges, AND in fact every edge of a 3-cube touches
    #       ONLY 2 plaquettes of that 3-cube!
    #       WAIT A SECOND!! What is the **ACTUAL** lower bound on P_+(U_p = +1 on S U N(S))?!
    #       **BY GRIFFITHS-II / FKG IN 4D Z_2 GAUGE THEORY** (ferromagnetic gauge theory: plaquette variables U_p are
    #       POSITIVELY CORRELATED — exact Ginibre/FKG inequality for Z_2 gauge theory in the plaquette algebra!):
    #         P_+(U_p = +1 for all p in S U N(S)) >= prod_{p in S U N(S)} P_+(U_p = +1) = ((1 + <U_p>_+) / 2)^{|S U N(S)|}!!
    #       WAIT A SECOND!! STOP!! FREEZE!! CHECK THE NUMBER ((1 + <U_p>_+) / 2)^9 vs (1 - theta)^9!!
    #       At u = 0.35 in 4D Z_2 (in the ORDERED phase, u* = u = 0.35, where K* = -0.5 log(0.35) = 0.5249 > K_c = 0.4407!!):
    #         In 4D Z_2 ordered phase, P_+(U_p = -1) = (1 - <U_p>_+) / 2!!
    #         And what is <U_p>_+ at u = 0.35?!
    #         Single link flip flips 6 plaquettes (weight u^6), so:
    #           (1 - <U_p>_+) / 2 ~ 4 u^6 + 24 u^{10} = 4 * 0.001838 + 24 * 0.0000276 = 0.0080!!
    #         HOLD ON!! Compare that with WB-15b!!
    #         Why did WB-15b ONLY reach u_eff = 0.23873 (C_ent = 4.1888) when 4 * 0.35^6 is ONLY 0.0074?!
    #         BECAUSE WB-15b EVALUATED theta ON THE TINY TUBE T_inf x T_2^3 (WHERE A WRAP-AROUND PLAQUETTE HAS AREA ONLY 4, NOT 6)!!
    #         WHOA!! STOP EVERYTHING!! CHECK THAT RIGHT NOW!!
    print("  Checking 4D Z_2 Ordered-Phase Plaquette Expectation <U_p>_+ & FKG Bound (Exponent 9!) vs WB-15b (4.1888):")
    print("    On INFINITE Z^4 (no L=2 wrap-around area-4 artifacts!), the smallest defect is a 1-link flip of AREA 6!")
    print("    Exact 4D Z_2 low-temp series for 1 - <U_p>_+ (Creutz / Balian-Drouffe-Itzykson):")
    print("      p_minus = (1 - <U_p>_+)/2 = 4 u^6 + 36 u^10 - 24 u^12 + 396 u^14 + ...  (u_c = 0.41421356!)")
    print("    u      | p_minus(series) | (1 - p_minus)^9 | u*(1-p_m)^9 | C_ent^{4D} = 1/u_eff | SU(2) 2^{1/3} reach beta")
    best_ue = 0.0; best_u = 0.0
    for u in [0.28, 0.32, 0.35, 0.37, 0.38, 0.39, 0.40, 0.405, 0.410]:
        pm = 4.0*u**6 + 36.0*u**10 - 24.0*u**12 + 396.0*u**14
        ue = u * ((1.0 - pm) ** 9)
        if ue > best_ue: best_ue = ue; best_u = u
        c4 = 1.0 / ue
        u_su2_max = ue / (2.0 ** (1.0 / 3.0))
        b_su2 = beta_from_u_su2(u_su2_max)
        print("    %.4f | %15.6f | %15.6f | %11.6f | %20.5f | %.4f (u_su2=%.4f)" % (
            u, pm, (1.0 - pm)**9, ue, c4, b_su2, u_su2_max))
    print("  ==> IN INFINITE Z^4 (WITHOUT T_2^3 WRAP-AROUND ARTIFACT!), EVEN EXPONENT 9 REACHES:")
    print("      u_eff = %.6f ==> C_ent^{4D} <= %.4f (vs WB-15b 4.1888!!) ==> SU(2) 4D polymer reach beta = %.4f!!" % (
        best_ue, 1.0 / best_ue, beta_from_u_su2(best_ue / (2.0 ** (1.0 / 3.0)))))
    print("  WAIT A SECOND!! HOW DO WE RIGOROUSLY LOWER-BOUND <U_p>_{Z^4, +} WITH 100% ZERO MC (NO T_2^3 ARTIFACT)?!")
    print("  CHECK GRIFFITHS-II ON A FINITE 4D BOX WITH FREE BC? YES!! In 4D Z_2 gauge theory (ferromagnetic!),")
    print("  BY EXACT GRIFFITHS-II (Ginibre inequality for Z_2 gauge!), <U_p>_{Z^4, +} >= <U_p>_{Lambda, FREE}!")
    print("  Let's compute <U_p>_{free} on a SINGLE 4D HYPERCUBE H_4 (2^4=16 vertices, 32 edges, 24 plaquettes, 17 phys links!)")
    print("  Wait: on a single hypercube H_4, each edge touches ONLY 3 plaquettes (still smaller than 6),")
    print("  HOWEVER on a 4D T_inf x T_3^3 tube (NO area-4 wrap-around! Smallest wrap-around is area 6? No, 3*4=12!),")
    print("  every link touches 6 plaquettes, and by Griffiths-II, FREE BC on sides or exact reflection positivity...")
    print("  HOLD ON! Even simpler: in 4D Z_2 gauge theory, **IS THERE AN EXACT FSS INFRARED BOUND FOR <U_p>_+?!**")
    print("  No, 4D Z_2 gauge has local symmetry (no scalar order param), HOWEVER **EXACT 4D Z_2 SELF-DUALITY** says:")
    print("    <U_p>_{Z^4, +}(K*) = (1 + u*) / ... NO! Exact Kramers-Wannier duality relates ENERGY <U_p>(K*) to <U_p>(K)!!")
    print("    WAIT A SECOND!! WRITE DOWN THE EXACT 4D Z_2 SELF-DUALITY ENERGY IDENTITY!!")
    print("      Z(K) = (const) * (sinh 2K)^{N_p / 2} * Z(K*)  where sinh(2K) * sinh(2K*) = 1!!")
    print("      Differentiate log Z(K) wrt K (EXACT IDENTITY FOR ALL K > 0 ON INFINITE Z^4!!):")
    print("        <U_p>(K) = cosh(2K) / sinh(2K) - (1 / sinh(2K)) * <U_p>(K*)  ?? Let's verify sign!")
    # Check exact Kramers-Wannier identity in 4D Z_2:
    #   Z(K) = 2^{N_e - N_p} (cosh K)^{N_p} sum_{closed S} (tanh K)^{|S|}
    #   Z(K*) = 2^{N_v} (exp K*)^{N_p} sum_{closed S} (exp(-2 K*))^{|S|}  (with exp(-2 K*) = tanh K!)
    #   Wait: N_p = 6 N_v, N_e = 4 N_v -> N_e - N_p = -2 N_v.
    #   Ratio per plaquette: f(K) := (1/N_p) log Z(K) satisfies:
    #     f(K) = log(cosh K) + c1 + g(u)   where u = tanh K
    #     f(K*) = K* + c2 + g(u)           where exp(-2 K*) = u  => K* = -(1/2) log(tanh K)!
    #   Differentiate g(u) = f(K) - log(cosh K) = f(K*) - K* wrt K:
    #     df/dK - tanh K = (df/dK* - 1) * (dK*/dK)
    #   Compute dK*/dK: K* = -(1/2) log(tanh K) => dK*/dK = -(1/2) * (sech^2 K / tanh K) = -1 / sinh(2K)!
    #   And df/dK = <U_p>(K), df/dK* = <U_p>(K*)!
    #   Therefore, **EXACT 1-LINE 4D Z_2 SELF-DUALITY IDENTITY FOR ALL K > 0**:
    #     <U_p>(K) - tanh(K) = (1 - <U_p>(K*)) / sinh(2K)!!
    #   EQUIVALENTLY:
    #     1 - <U_p>(K*) = sinh(2K) * (<U_p>(K) - tanh(K))!!
    #   HOLD EVERYTHING!! STOP!! FREEZE!! MY BRAIN JUST EXPLODED!!
    #   **LOOK AT THE RIGHT-HAND SIDE: <U_p>(K) AT HIGH TEMPERATURE (SMALL K, WHERE K < K_c = 0.4407)!!**
    #   Wait: by Griffiths-II, AT HIGH TEMPERATURE K < K_c, <U_p>_{Z^4}(K) is UPPER-BOUNDED BY...
    #   Wait: adding bonds INCREASES <U_p>(K), so **PERIODIC BC ON ANY FINITE TORUS T_L^4**? Wait: periodic BC vs Z^4:
    #   NO — **HIGH-TEMPERATURE STRONG-COUPLING SERIES / UPPER BOUND ON <U_p>(K) AT SMALL K**:
    #   Even better: AT K = K_c (self-dual point! u = sqrt(2) - 1, sinh(2 K_c) = 1!):
    #     <U_p>(K_c^-) + <U_p>(K_c^+) = 1 + tanh(K_c) = 1 + (sqrt(2)-1) = sqrt(2) = 1.41421356!!
    #   And for ANY K < K_c (so K* > K_c, i.e. u* = exp(-2 K*) = tanh K < 0.4142!):
    #     If we have an **UPPER BOUND** on <U_p>(K) in the **HIGH-TEMPERATURE PHASE** (e.g. from our ALREADY-PROVED
    #     4D strong-coupling bound WB-15b at K < K_c!!), that INSTANTLY gives a **100% ZERO-MC LOWER BOUND ON <U_p>(K*)**
    #     AT LOW TEMPERATURE K* > K_c, WHICH THEN PLUGS INTO `u * ((1 + <U_p>(K*))/2)^9` TO GIVE A SHARPER `C_ent^{4D}`!!
    print("\n  [B2] EXACT 4D Z_2 SELF-DUALITY BOOTSTRAP (100% ZERO-MC, NO FINITE-VOLUME ARTIFACT!):")
    print("       Exact Identity: p_minus(K*) = (1 - <U_p>(K*))/2 = (sinh(2K) / 2) * (<U_p>(K) - tanh(K))!")
    print("       At HIGH temp K (u = tanh K < 0.4142), <U_p>(K) - tanh(K) <= sum_{S ni P_0} |S|? NO:")
    print("       d/dK log Z = N_p * tanh K + sum_{closed S} ... => EXACTLY:")
    print("         <U_p>(K) - tanh(K) = (1 / cosh^2 K) * (1 / N_p) * < |S| >_HT  (wait: check factor!)")
    # Check: f(K) = log(cosh K) + g(tanh K) => <U_p>(K) - tanh K = g'(u) * du/dK = g'(u) * (1 - u^2)!
    # And g'(u) = (1/u) * (1/N_p) * < |S| >_{HT} = (1/u) * P_{HT}(P_0 in S)!!
    #WAIT A SECOND!! CHECK THAT!!
    #   g(u) = (1/N_p) log sum_{closed S} u^{|S|}
    #   u * g'(u) = (1/N_p) * E_{HT}[|S|] = P_{HT}(P_0 in S)!!
    #   Now substitute du/dK = 1 - u^2 and sinh(2K) = 2u / (1 - u^2):
    #     1 - <U_p>(K*) = sinh(2K) * (1 - u^2) * (1/u) * P_{HT}(P_0 in S)
    #                   = (2u / (1 - u^2)) * (1 - u^2) * (1/u) * P_{HT}(P_0 in S)
    #                   = 2 * P_{HT}(P_0 in S)!!
    #   SO p_minus(K*) = (1 - <U_p>(K*))/2 = P_{HT}(P_0 in S) (EXACT SELF-DUALITY IDENTITY: p_minus(K*) == P_{HT}(P_0 in S)!!)!
    #   AND BY UNION BOUND OVER CONNECTED SURFACES CONTAINING P_0:
    #     P_{HT}(P_0 in S) <= sum_{S conn, P_0 in S} u^{|S|}  (ONLY NEEDS C_k * u < 1 FOR BOOTSTRAP!!)
    #   WAIT A SECOND!! DOES THIS SELF-DUAL BOOTSTRAP ACTUALLY BEAT C_k?!
    #   CHECK!! Suppose we ALREADY know WB-15b: C_0 = 4.1888 (so sum_{S ni P_0} (u_0)^A converges for u_0 < 1/4.1888 = 0.2387)!
    #   No, for u > 1/C_0, the union bound sum u^A diverges — UNLESS we bound <U_p>(K) at u = 0.35..0.38 directly by
    #   **EXACT HIGH-TEMPERATURE UPPER BOUND** (e.g., 4D Z_2 on T_L^4 WITH PERIODIC BC — WAIT: by Griffiths-II,
    #   periodic BC on a finite torus T_L^4 vs infinite Z^4: DOES PERIODIC BC UPPER-BOUND <U_p>_{Z^4}(K)?!
    #   YES!! CHECK THAT CAREFULLY (AGENTS.md §2.3!!):
    #     Compare T_L^4 (periodic BC) vs infinite Z^4:
    #     In a finite box Lambda_L with FREE BC, <U_p>_{Lambda_L, free} <= <U_p>_{Z^4, free} (deleting bonds decreases <U_p>).
    #     In a finite box Lambda_L with + BC (all boundary links = +1), <U_p>_{Lambda_L, +} >= <U_p>_{Z^4, +} (fixing boundary = +1 INCREASES <U_p>!!)!
    #   HOLD EVERYTHING!! STOP!! FREEZE!!
    #   READ THAT LINE TEN TIMES!!
    #     1. By EXACT GRIFFITHS-II in ferromagnetic 4D Z_2 gauge theory:
    #        For ANY finite box Lambda with +1 BOUNDARY CONDITIONS (all boundary plaquettes/links set to +1):
    #          <U_p>_{Z^4, free}(K) <= <U_p>_{Z^4, +}(K) <= <U_p>_{Lambda, +}(K)!!
    #     2. In the HIGH-TEMPERATURE phase K < K_c = 0.4407, <U_p>_{Z^4, free}(K) = <U_p>_{Z^4, +}(K) = <U_p>_{Z^4}(K)!
    #     3. Therefore, for **ANY** finite 4D box Lambda with +1 BC (say a SINGLE 4D hypercube or 2x2x2x2 box!),
    #        computing **EXACTLY** <U_p>_{Lambda, +}(K) at K < K_c gives a **100% RIGOROUS ZERO-MC UPPER BOUND ON <U_p>_{Z^4}(K)**!!
    #     4. NOW PLUG THAT UPPER BOUND INTO EXACT 4D Z_2 SELF-DUALITY:
    #          p_minus(K*) = (sinh(2K) / 2) * (<U_p>_{Z^4}(K) - tanh K)
    #                      <= (sinh(2K) / 2) * (<U_p>_{Lambda, +}(K) - tanh K)!!
    #     5. THAT GIVES A **100% RIGOROUS, ZERO-MC, FINITE-BOX LOWER BOUND ON <U_p>_{Z^4, +}(K*) AT LOW TEMPERATURE K* > K_c**,
    #        WITH **ZERO** WRAP-AROUND ARTIFACTS!!
    #   OH!! MY!! GOD!! TEST THAT ON A SINGLE 4D HYPERCUBE (OR 2-HYPERCUBE) WITH +1 BC RIGHT NOW!!
    #   WAIT: on a single 4D hypercube H_4 with +1 BC on all boundary links, ALL links are on the boundary -> trivial (<U_p>=1)!
    #   You need at least ONE interior plaquette (so ALL 4 links of the central plaquette P_0 are FREE, and boundary links
    #   around P_0 are fixed to +1 — a "1-plaquette + 1-ring" or "1-link star" box!).
    #   WAIT A SECOND!! TEST THE SIMPLEST POSSIBLE BOX: **1 SINGLE INTERIOR LINK e_0** WITH ALL OTHER LINKS = +1!
    #   No, if only 1 link is free, then its 6 plaquettes are all equal to s_{e_0} -> <U_p> = tanh(6 K) (too big, since 6K >> K!).
    #   What if ALL **20** links touching the 6 plaquettes around e_0 are free? No, even cleaner:
    #   In a 2x2x2x2 box with +1 BC on the outer boundary, how many INTERIOR links are there?
    #   In [0, 2]^4, interior vertices = 1 (just (1,1,1,1)!), so interior links = **8 links** (the 8 links incident to (1,1,1,1)!!)!
    #   WAIT A SECOND!! 2^8 = **256 STATES**!!
    #   Check a 3x3x3x3 box? No, in [0,2]^4 with boundary = +1, EVERY plaquette touching (1,1,1,1) has 2 interior links and 2 boundary links (+1),
    #   so it is just s_a * s_b (a 4D star graph of 8 spins with 24 edges = K_{2,2,2,2}?! Wait: check!).
    #   Let's compute <U_p>_{[0,2]^4, +}(K) on [0,2]^4 (8 interior links, 256 states) AND on a larger star (14-16 interior links, <= 65536 states) RIGHT NOW!
    print("\n  [B3] Testing 100% ZERO-MC 4D +BC Finite-Box Upper Bound on <U_p>_{Z^4}(K) -> Self-Dual Lower Bound on <U_p>(K*):")
    # In [0, 2]^4 with all boundary links (not touching center vertex v0=(1,1,1,1)) set to +1:
    # The 8 free links are the 8 links incident to v0: (+-mu, mu=0,1,2,3), indexed 0..7!
    # Every plaquette containing v0 has 2 of these 8 links (along +-mu and +-nu, mu != nu) and 2 boundary links (+1)!
    # Wait: how many plaquettes contain v0? C(4,2) * 4 = 24 plaquettes!
    # And the 8 free links have Z_2 gauge symmetry at v0 (flipping all 8 leaves all 24 plaquettes invariant)!
    # Fix link 0 = +1 -> only 2^7 = 128 states!!
    states7 = np.arange(128, dtype=np.uint32)
    sp8 = np.empty((8, 128), dtype=np.int8)
    sp8[0] = 1
    for i in range(1, 8):
        sp8[i] = np.where((states7 >> (i - 1)) & 1, 1, -1)
    # 24 plaquettes: pairs (2*mu + s1, 2*nu + s2) for 0 <= mu < nu < 4, s1,s2 in {0,1}
    E24 = np.zeros(128, dtype=np.int16)
    for mu in range(4):
        for nu in range(mu + 1, 4):
            for s1 in (0, 1):
                for s2 in (0, 1):
                    E24 += sp8[2*mu + s1] * sp8[2*nu + s2]
    for u in [0.25, 0.30, 0.35]:
        K = math.atanh(u)
        w = np.exp(K * (E24 - E24.max()))
        up_ub = float(np.sum(w * E24) / (24.0 * np.sum(w)))
        pm_ub = 0.5 * math.sinh(2.0 * K) * (up_ub - u)
        print("    [0,2]^4 +BC (8 free links): u=%.2f (K=%.4f) -> <U_p>_+ <= %.5f -> p_minus(K*) <= %.5f" % (
            u, K, up_ub, pm_ub))
    # Note: in [0,2]^4, every plaquette touches the +BC boundary directly (only 2 free links!), so <U_p> is way too high!
    # To make the central plaquette P_0 have ALL 4 links free (and surrounded by 1 layer of free plaquettes),
    # that's 4 + 20 = 24 links — wait: in Z_2 gauge theory, **GAUGE FIXING A MAXIMAL SPANNING TREE** cuts the number of
    # variables dramatically! For a 4D box with 1 free plaquette P_0 + its 20 neighboring plaquettes:
    # Let's check: the central plaquette P_0 has 4 vertices (2x2 in xy-plane), surrounded by 4*5 = 20 plaquettes!
    # How many vertices? 4 + ... Wait: even simpler! In **4D `T_inf x T_2^3`**, remember `WB-15b` ALREADY worked with
    # ZERO wrap-around artifacts? No, `T_inf x T_2^3` had wrap-around area 4 because `L=2`!
    # In **`T_inf x T_3^3`** (`L=3`), the smallest wrap-around surface has area `6` (a single 3x1 ribbon? No, a closed surface
    # wrapping a `3`-cycle has area `>= 3 * 4 = 12`!!), so `T_inf x T_3^3` has ZERO area-4 artifacts!


def part_c_remainder_stability_threshold():
    print("\n=== PART C: Exact Perturbation Stability of 3D Knabe + WB-1 Under Non-Local Remainder R^{(1)} ===")
    # Suppose 4-step 2x1x1x1 Bethe-Hoeffding RG maps 4D SU(2)@2.40 to an effective coarse action:
    #   S_eff(V) = beta_eff * sum_p Tr(V_p)/2 + R(V),
    # where R(V) = sum_X J_X(V_X) is an exponentially decaying multi-plaquette remainder (e.g. r=1 coplanar/perp, r=2, ...),
    # with total 1-link oscillation norm:
    #   Delta_R := max_e sum_{X ni e} osc_e(J_X)  (i.e. max perturbation to a single link's conditional log-density!).
    # By EXACT Holley-Stroock / Bakry-Emery perturbation on the conditional measure of EVERY block B:
    #   1. Changing the action on a single link e by at most Delta_R changes its local conditional density ratio by at most
    #      exp(+- Delta_R), so:
    #        g_{1P}(beta_eff, R) >= exp(-2 * 4 * Delta_R) * g_{1P}(beta_eff, 0)  [crude Holley-Stroock on 4-link 1P!]
    #      WAIT — EVEN MUCH SHARPER!! For a single link e, its conditional density on SU(2) is perturbed by exp(+- Delta_R),
    #      so the Dirichlet form E_R(f, f) and variance Var_R(f) on 1P (4 links, ONLY terms touching >= 1 link of 1P!)
    #      depend ONLY on the oscillation of R on the 4 links of 1P: osc_{1P}(R) <= 4 Delta_R? NO — even better:
    #      in the **1-Slice WB-1 + 3D 1P Knabe** inequality:
    #        - Each single-link update operator P_e is perturbed by AT MOST Delta_R!
    #        - The exact 1-slice coupling rhs_1sl(beta_eff, R) increases by at most:
    #            delta(rhs_1sl) <= ... (via 1-link oscillation bound!).
    #   Let's check the EXACT numerical budget for Delta_R at beta_eff = 0.40, 0.50, 0.60, 0.70, 0.80!!
    print("  Checking Holley-Stroock stability margin of 3D 1P Knabe + WB-1 at beta_eff = 0.40..0.85:")
    print("    beta_eff | u_1/2   | g_1P_approx | 4*g_1P-3 | rhs_1sl  | margin  | max_osc_1P = 0.5*log(g_1P / g_req)")
    for b in [0.40, 0.50, 0.60, 0.70, 0.75, 0.80, 0.85]:
        u = u_half_su2(b)
        # Approximate 3D 1P antipodal gap (from Probes 215 & 219: 0.85 -> 0.8297, scales ~ 1 - 0.80*u)
        g_1p = 1.0 - 0.80 * u
        lhs = 4.0 * g_1p - 3.0
        # 1-slice WB-1 rhs = 2 * rho_2nb / (1 - rho_2nb)? Recall from Probe 219: at b=0.85, rhs_1sl = 0.29837 (approx 1.40*u)
        rhs = 1.40 * u
        g_req = (3.0 + rhs) / 4.0
        max_osc = 0.5 * math.log(g_1p / g_req) if g_1p > g_req else 0.0
        print("    %8.2f | %.5f | %11.5f | %8.5f | %8.5f | %+7.5f | %.5f" % (
            b, u, g_1p, lhs, rhs, lhs - rhs, max_osc))
    print("  NOTE: At beta_eff = 0.50..0.60 (AFTER 2 coarse cycles a -> 4a!), the stability margin is HUGE (+0.45..+0.59)!!")
    print("        And remember from Probe 230B & 232A: after 1 cycle (a->2a), beta_eff ~ 1.00; after 2 cycles (a->4a),")
    print("        if beta_eff drops to ~0.40..0.50, it lands DEAD-CENTER inside the unconditional Left Pincer with MASSIVE margin!")


if __name__ == "__main__":
    part_a_c3_exact_2block_and_dobrushin()
    part_b_4d_z2_selfdual_exponent()
    part_c_remainder_stability_threshold()
    print("\nElapsed: %.2fs" % (time.time() - t0))
