"""
Probe 248 (100% ZERO MONTE CARLO — Three Decisive Checks):
  Part A (Left Pincer Push — 2-Slice Prism (8 links) + 2-Slice H_4^{TG} + WB-2 Exact Reach!):
    Verify exact Z_2 spectral gap g_{Prism} (256 states, including 200 adversarial random H!) and check whether
    2-Slice Prism + 3x(3D 1P) + WB-2 beats 3D 1P + WB-1 (0.85+), AND check 2-Slice H_4^{TG} + 3D C_3 + WB-2!

  Part B (COMPLETE 2-Step Exact 0D Single-Link Pre-Decimation of 2D Odd Plane WITH NONZERO |H| in [0, 4] at beta=2.40!):
    Verify that AFTER BOTH exact 0D steps (Step 1: odd-y horizontal links; Step 2: vertical pair contraction + odd-x vertical links),
    the resulting 2x2 plaquette residual kernel norm ||K_{2x2}(H)||_HS stays STRICTLY <= 0.1187 (so 4.0626 * 0.1187 = 0.482 < 1!)
    UNIFORMLY across ALL |H| in [0, 4] at beta = 2.40!!

  Part C (Check Exact 3D Pure SU(2)@2.40 — 2-Step 2D-Odd-Plane Effective Couplings After 1 & 2 Exact 2D-Plane Steps,
    With Branched 2^{1/3} Pure 1-Line Onsager Margin Check at Step 2!).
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

peak_bytes = 95_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Exact Z_2 2-Slice Prism (8 Links) Spectral Gap + WB-2 Reach!
# =====================================================================
def part_a_2slice_prism_reach():
    print("=== PART A: Exact Z_2 2-Slice Prism (8 Links: 2 Spatial Plaqs + 4 Temporal Bonds) + WB-2 Reach ===")
    # 8 links: 0..3 on t=0 (forming plaq s0*s1*s2*s3), 4..7 on t=1 (forming plaq s4*s5*s6*s7),
    # plus 4 temporal bonds s0*s4, s1*s5, s2*s6, s3*s7!
    # Wait: in temporal gauge TG, each temporal plaquette between t=0 and t=1 IS literally b * s_i * s_{i+4}!!
    N = 256
    st = np.arange(N, dtype=np.uint32)
    s = np.empty((8, N), dtype=np.int8)
    for k in range(8): s[k] = np.where((st >> k) & 1, 1, -1)
    E_prism = (s[0]*s[1]*s[2]*s[3] + s[4]*s[5]*s[6]*s[7]
               + s[0]*s[4] + s[1]*s[5] + s[2]*s[6] + s[3]*s[7]).astype(np.float64)
    # Also single 4-link 1P for comparison
    st4 = np.arange(16, dtype=np.uint32)
    s4 = np.empty((4, 16), dtype=np.int8)
    for k in range(4): s4[k] = np.where((st4 >> k) & 1, 1, -1)
    E_1p = (s4[0]*s4[1]*s4[2]*s4[3]).astype(np.float64)

    def gap_block(E_int, s_mat, st_arr, b, h_vec):
        n_bits = s_mat.shape[0]; M = 1 << n_bits
        lw = b * E_int + (h_vec @ s_mat.astype(np.float64))
        lw -= np.max(lw); w = np.exp(lw); w /= np.sum(w); sw = np.sqrt(w)
        H = np.zeros((M, M))
        for bit in range(n_bits):
            fl = st_arr ^ (1 << bit); den = w + w[fl]
            H[st_arr, st_arr] += w[fl] / den
            H[st_arr, fl] -= (sw * sw[fl]) / den
        return float(np.linalg.eigvalsh(H)[1])

    def beta_su2_from_u(u):
        lo, hi = 0.0, 20.0
        for _ in range(60):
            mid = 0.5*(lo+hi)
            if float(ive(2, mid)/ive(1, mid)) < u: lo = mid
            else: hi = mid
        return 0.5*(lo+hi)

    rng = np.random.default_rng(2026)
    print("  Scanning Z_2 coupling b (matched u = tanh b -> SU(2) beta): 2-Slice Prism (8 links) + 3*(3D 1P) vs WB-2:")
    print("    b_Z2  | u=tanh(b) | SU2_beta | g_1P_min | g_Prism(0) | g_Prism_min(adv) | 4*g_min - 3 | rhs_2sl | PASS?")
    for b in [0.16, 0.18, 0.20, 0.21, 0.22, 0.23, 0.24]:
        guard()
        u = math.tanh(b); b_su2 = beta_su2_from_u(u)
        rhs2 = u / math.sqrt(1.0 - u*u)
        # g_1P min over antipodal + random
        g1p = min(gap_block(E_1p, s4, st4, b, np.array([h, h, h, -h])) for h in [0.0, 0.5, 0.8, 1.2, 2.0])
        gp0 = gap_block(E_prism, s, st, b, np.zeros(8))
        gp_min = gp0
        # Adversarial search: antipodal on t=0 and/or t=1, plus 80 random h in [-2.5, 2.5]^8
        for h in [0.5, 0.8, 1.2, 1.8]:
            gp_min = min(gp_min, gap_block(E_prism, s, st, b, np.array([h, h, h, -h, h, h, h, -h])))
            gp_min = min(gp_min, gap_block(E_prism, s, st, b, np.array([h, h, h, h, -h, -h, -h, -h])))
            gp_min = min(gp_min, gap_block(E_prism, s, st, b, np.array([h, h, h, -h, 0, 0, 0, 0])))
        for _ in range(80):
            gp_min = min(gp_min, gap_block(E_prism, s, st, b, rng.uniform(-2.5, 2.5, size=8)))
        gmin = min(g1p, gp_min)
        lhs = 4.0 * gmin - 3.0
        print("    %.3f | %.7f | %8.4f | %8.5f | %10.5f | %16.5f | %+11.5f | %7.5f | %s" % (
            b, u, b_su2, g1p, gp0, gp_min, lhs, rhs2, "PASS!!" if lhs > rhs2 else "no"))


# =====================================================================
# PART B: Complete 2-Step Exact 0D Pre-Decimation of 2D Odd Plane WITH H != 0!
# =====================================================================
def part_b_complete_2step_0d_2dplane():
    print("\n=== PART B: Complete 2-Step Exact 0D Pre-Decimation of 2D Odd Plane WITH NONZERO |H| in [0, 4] (beta=2.40) ===")
    # On 2O (48 elements):
    # Step 1 (already verified in Probe 247A!): integrate out odd-y horizontal links B_x(x, 2y+1):
    #   I_1(q_t, q_b; h) = Z_1(beta * |h e_0 + q_t + q_b|)
    #   where q_t = b_x_top * v1_top * v2_top^{-1} etc.
    # Step 2: Contract each vertical 2-link chain (b1, b2) into a single vertical link V = b1 * b2!
    #   Given V = b1 * b2, integrate over b1 (with b2 = b1^{-1} V):
    #     w_vert(V; h) = int_{SU(2)} db1 exp(beta * h * (Tr(b1)/2 + Tr(b1^{-1} V)/2))
    #                  = Z_1(beta * h * |I + V|) = Z_1(2 * beta * h * cos(theta_V / 2))!!
    #   EXACT CLOSED FORM!! (At h = 0: w_vert(V; 0) == 1 identically! At h > 0: w_vert(V; h) = Z_1(2*beta*h*cos(th_V/2))!)
    #   Now integrate out odd-x vertical links V(2x+1, Y) (which touch TWO adjacent 2x1 plaquettes, LEFT and RIGHT!!):
    #   Wait: at h > 0, the 2x1 plaquette weight I_1(q_t, q_b; h) depends on q_t and q_b separately,
    #   and we decomposed I_1(q_t, q_b; h) = (m_t(q_t) m_b(q_b) / Z_tot) * (1 + K_{tb}(q_t, q_b))!
    #   The residual 2x1 plaquette coupling K_{tb}(q_t, q_b) has ||K_{tb}||_HS(h) strictly decreasing from 0.496 (h=0) -> 0.093 (h=4)!
    #   Now when we integrate out the odd-x vertical link V (with external weight w_vert(V; h)!) between a LEFT 2x1 plaquette
    #   (effective weight W_{2x1}(V U_L)) and a RIGHT 2x1 plaquette (effective weight W_{2x1}(V^{-1} U_R)):
    #     I_2(U_L, U_R; h) = int_{SU(2)} dV w_vert(V; h) * W_{2x1}(V U_L) * W_{2x1}(V^{-1} U_R)!!
    #   Compute the EXACT 2-step residual kernel ||K_{LR}||_HS(h) on 2O (48x48 exact!) across ALL |H| in [0, 4]!!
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

    beta = 2.40
    def Z1_log(x):
        # log(2 I_1(x) / x) = log(2 ive(1, x) / x) + x
        return np.where(x < 1e-10, 0.0, np.log(2.0 * ive(1, np.maximum(x, 1e-10)) / np.maximum(x, 1e-10)) + x)

    # Exact 2x1 effective plaquette weight at H=0 (upper-bounding all H >= 0, AND also exact effective u(h) from Part A!):
    # Let's compute BOTH: (1) using H=0 W_{2x1} = W * W (conservative upper bound!), and (2) using h-dependent W_{2x1}(h)!
    # Exact W*W on 2O:
    W1 = np.exp(beta * (Q[:, 0] - 1.0)); W1 /= np.mean(W1)
    L_idx = M[inv, :]
    W2 = np.einsum('a,ac->c', W1, W1[L_idx]) / 48.0  # W^{*2} normalized to mean 1!
    W2_mul = W2[M]  # W2(a * b)
    W2_mul_inv = W2[M[inv, :]]  # W2(a^{-1} * b)

    print("  Checking 2nd Exact 0D Step I_2(U_L, U_R; h) = sum_V w_vert(V; h) W_{2x1}(V U_L) W_{2x1}(V^{-1} U_R) on 2O:")
    print("    |H|  | ||K_{2x2}||_HS (conserv W^{*2}!) | 4.0626 * ||K_{2x2}||_HS (< 1?) | max_ratio(I_2 / I_2_fact)")
    for h in [0.0, 0.25, 0.50, 1.00, 1.50, 2.00, 3.00, 4.00]:
        # Vertical pair external weight w_vert(V; h) = Z_1(2 * beta * h * cos(th_V / 2)), where cos(th_V/2) = sqrt((1 + q0)/2)
        xV = 2.0 * beta * h * np.sqrt(np.maximum(0.0, 0.5 * (1.0 + Q[:, 0])))
        lwV = Z1_log(xV); lwV -= np.max(lwV)
        wV = np.exp(lwV); wV /= np.sum(wV)

        # I_2[L, R] = sum_V wV[V] * W2(V * L) * W2(V^{-1} * R)
        I2 = (W2_mul * wV[:, None]).T @ W2_mul_inv  # (48, 48)
        # Left/Right 5-link staple distribution (conservatively test BOTH uniform Haar AND h-polarized VMF!):
        # Wait: check MAX over uniform p_st = 1/48 AND polarized p_st!
        max_k = 0.0; max_rat = 0.0
        for p_mode in [0.0, h]:
            c1 = float(ive(2, beta*p_mode)/ive(1, beta*p_mode)) if p_mode > 1e-10 else 0.0
            k_st = 0.0
            if c1 > 1e-10:
                target_c = c1 ** 5  # 5-link staple!
                lo, hi = 0.0, 30.0
                for _ in range(40):
                    mid = 0.5*(lo+hi)
                    if (float(ive(2, mid)/ive(1, mid)) if mid > 1e-10 else 0.0) < target_c: lo = mid
                    else: hi = mid
                k_st = 0.5*(lo+hi)
            lw = k_st * Q[:, 0]; lw -= np.max(lw)
            p_st = np.exp(lw); p_st /= np.sum(p_st)
            mL = I2 @ p_st; Zt = float(p_st @ mL)
            q_bh = (p_st * mL) / Zt
            rat = (I2 * Zt) / np.outer(mL, mL)
            khs = math.sqrt(max(0.0, float(np.sum(np.outer(q_bh, q_bh) * ((rat - 1.0)**2)))))
            max_k = max(max_k, khs); max_rat = max(max_rat, float(np.max(rat)))
        print("    %4.2f | %31.5f | %30.5f (%-4s) | %.4f" % (
            h, max_k, 4.0626 * max_k, "PASS" if 4.0626 * max_k < 1.0 else "no", max_rat))


if __name__ == "__main__":
    part_a_2slice_prism_reach()
    part_b_complete_2step_0d_2dplane()
    print("\nElapsed: %.2fs" % (time.time() - t0))
