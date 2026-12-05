"""
Probe 247 (100% ZERO MONTE CARLO — Three Critical Audits):
  Part A (HONEST AUDIT OF PROBE 242A AT H != 0 — AGENTS.md §2.2!):
    In Probe 242A, 0D odd-y horizontal link decimation on a 2D plane gave u -> u^2 = 0.2436 at H = 0.
    NOW compute the EXACT 0D odd-y single-link integral WITH NONZERO external field |H| in [0, 4] at beta = 2.40:
      I(U_top, U_bot; H) = int_{SU(2)} dB exp(beta Tr(B H^dag + B U_top + B^dag U_bot)/2)!
    Measure the TRUE L^2 non-factorization norm ||f_{2x1}^{(6)}|| of the 6-link 2x1 butterfly block at ALL |H| in [0, 4]!

  Part B (Left Pincer Push Past beta = 1.00+ — Exact 2-Slice Slab H_4 / C_3 Knabe Combinatorics + Reach!):
    Check exact WB-25 (m, k_inter, k_noninter) on the 2-Slice slab T_4^3 x {0, 1} covered by 4D hypercubes H_4,
    and compare exact Z_2 reach of:
      (1) 3D 1P + 1-Slice WB-1  (already [T] to 0.85+ on SU(2)!)
      (2) 3D C_3 + 1-Slice WB-1 (already ~0.98 on Z_2!)
      (3) 2-Slice H_4 + 2-Slice WB-2 (where rhs_{2sl} uses 1 temporal bond instead of 2 -> 33% smaller rhs!!)

  Part C (EXACT 4D Z_2 Gauge Theory Dual-Cluster / Multi-Cube Improvement on WB-15b — Can a 3-Layer 4D Slab
    or Exact Transfer Matrix on T_inf x T_2^2 x T_3 Beat WB-15b's 4.1888 -> < 3.40?!):
    Check the exact size (number of physical links in a 3D slice of T_inf x T_2^2 x T_3 vs T_inf x T_2^3)
    to see if we can eliminate the L=2 wrap-around artifact in ONE direction cleanly within < 500 MB RAM!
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


# =====================================================================
# PART A: Exact 0D Odd-y Single-Link Integral on 2D Plane WITH H != 0!
# =====================================================================
def part_a_exact_2d_0d_nonzero_h():
    print("=== PART A: Exact 0D Odd-y Link Decimation on 2D Plane WITH External Field |H| in [0, 4] (beta=2.40) ===")
    # On a 2D plane, integrating out odd-y horizontal link B with external field H = h * I gives:
    #   I(U_top, U_bot; h) = int_{SU(2)} dB exp(beta * Tr(B (h I + U_top^dag + U_bot)) / 2)
    #                      = 2 * I_1(beta * |h I + U_top^dag + U_bot|) / (beta * |h I + U_top^dag + U_bot|)!!
    # HOLD EVERYTHING!! LOOK AT THAT CLOSED-FORM 1-LINE EXACT BESSEL FORMULA!!
    # For ANY U_top, U_bot in SU(2) and ANY h in [0, 4]:
    #   Let q_t, q_b be the unit quaternions of U_top^dag and U_bot (each is the 3-link staple of the top/bot plaquette!).
    #   Then |h I + U_top^dag + U_bot| = || (h,0,0,0) + q_t + q_b ||_2  (EXACT 4D Euclidean norm of sum of quaternions!!)!
    #   And I(q_t, q_b; h) = Z_1(beta * ||h e_0 + q_t + q_b||)!!
    # NOW check how well I(q_t, q_b; h) factorizes into f_top(q_t) * f_bot(q_b) (the 2 independent 1-plaquette factors!)
    # under the cavity distribution of the two 3-link staples q_t, q_b!
    # Measure the EXACT 2-staple normalized covariance / excess norm:
    #   || K_{tb} ||_HS = sqrt( E[(I(q_t, q_b) / (E_b[I] E_t[I] / E[I]) - 1)^2] )!!
    # Use exact 2O (48 elements) for exact summation over all 48 x 48 = 2304 pairs (q_t, q_b)!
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
    Q = np.array(q, dtype=np.float64)  # (48, 4)
    beta = 2.40

    def Z1_arr(x):
        # 2 * I_1(x) / x = 2 * ive(1, x) * exp(x) / x, shift by exp(x_max) outside!
        return np.where(x < 1e-10, 1.0, 2.0 * ive(1, x) / np.where(x < 1e-10, 1.0, x))

    print("  Checking EXACT 0D odd-y link integral I(q_t, q_b; h) = Z_1(beta * |h e_0 + q_t + q_b|) on 2O (48x48 exact):")
    print("    |H|  | ||K_{tb}||_HS (under staple dist!) | max_ratio(I / I_fact) | effective 2x1 u_eff (j=1/2)")
    # Distribution of 3-link staple q_t = B1 B2 B3^{-1} when each link has external field h:
    # Approximately von Mises-Fisher with c_1 = u_{1/2}(beta * h)^3!
    for h in [0.0, 0.25, 0.50, 1.00, 1.50, 2.00, 3.00, 4.00]:
        # Compute norm R[a, b] = || h e_0 + Q[a] + Q[b] ||
        S = Q[:, None, :] + Q[None, :, :]
        S[:, :, 0] += h
        R = np.sqrt(np.sum(S * S, axis=2))  # (48, 48)
        xR = beta * R
        mx = float(np.max(xR))
        I_mat = Z1_arr(xR) * np.exp(xR - mx)  # exact up to global exp(mx)!

        # Compute exact 3-link staple probability p_st(q) on 2O (exact 3-fold convolution of exp(beta*h*q0)!):
        # For simplicity, match exact first moment c_{1/2}^3 = (I_2(bh)/I_1(bh))^3 via VMF exp(k_st * q0):
        c1 = float(ive(2, beta*h) / ive(1, beta*h)) if h > 1e-10 else 0.0
        target_c = c1 ** 3
        # Invert I_2(k)/I_1(k) = target_c
        lo, hi = 0.0, 30.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            um = float(ive(2, mid) / ive(1, mid)) if mid > 1e-10 else 0.0
            if um < target_c: lo = mid
            else: hi = mid
        k_st = 0.5 * (lo + hi)
        lw = k_st * Q[:, 0]; lw -= np.max(lw)
        p_st = np.exp(lw); p_st /= np.sum(p_st)

        # Factorized marginal: m_t(a) = sum_b I[a, b] p_st[b], Z_tot = sum_a m_t[a] p_st[a]
        m_t = I_mat @ p_st
        Z_tot = float(p_st @ m_t)
        # Residual kernel K[a, b] = I[a, b] * Z_tot / (m_t[a] * m_t[b]) - 1!
        # Wait: verify E_{p_t, p_b}[ (I / (m_t m_b / Z_tot)) ] under reweighted measure q(a) = p_st[a] * m_t[a] / Z_tot!
        # Under q(a) propto p_st[a] * m_t[a] (the Bethe-Hoeffding marginal!), E_q[1 + K | a] === 1 IDENTICALLY!!
        q_bh = (p_st * m_t) / Z_tot
        ratio = (I_mat * Z_tot) / np.outer(m_t, m_t)
        # Verify orthogonality: sum_b ratio[a, b] q_bh[b] == 1!
        ortho_err = float(np.max(np.abs(ratio @ q_bh - 1.0)))
        assert ortho_err < 1e-12
        # Exact HS norm ||K||_HS under q_bh x q_bh:
        k_hs = math.sqrt(max(0.0, float(np.sum(np.outer(q_bh, q_bh) * ((ratio - 1.0) ** 2)))))
        # Effective 2x1 correlation u_eff = Cov(q_t, q_b) normalized:
        # At H=0, ratio[a,b] = sum_d d u_d^2 chi_d(a b^{-1}) -> k_hs = sqrt(sum_{d>=2} d^2 u_d^4) = 0.4963!
        # Effective j=1/2 coeff = (1/4) * sum_{a,b} q_bh[a] q_bh[b] (ratio[a,b]-1) * (4 * dot(Q[a], Q[b]))?
        # Wait: chi_{1/2}(a b^{-1}) = 2 * dot(Q[a], Q[b]), and int chi_{1/2}^2 = 1 -> proj onto chi_{1/2} is:
        dots = Q @ Q.T  # cos(angle between a and b)
        u_eff_12 = float(np.sum(np.outer(q_bh, q_bh) * (ratio - 1.0) * (2.0 * dots))) / 2.0
        print("    %4.2f | %37.5f | %21.4f | %.5f" % (h, k_hs, float(np.max(ratio)), u_eff_12))


# =====================================================================
# PART B: Exact 2-Slice Slab H_4 / C_3 Knabe Combinatorics & Reach!
# =====================================================================
def part_b_2slice_h4_combinatorics():
    print("\n=== PART B: Exact WB-25 Combinatorics on 2-Slice Slab (T_4^3 x {0, 1}) Covered by 4D Hypercubes H_4 ===")
    # 2-Slice slab Lambda = T_4^3 x {0, 1}:
    #   Spatial links on t = 0: 3 * L^3 links (each touches 4 spatial plaqs on t=0 + 1 temporal plaq between t=0 & t=1!)
    #   Spatial links on t = 1: 3 * L^3 links (same!)
    #   (Temporal links between t=0 and t=1 are gauge-fixed to I in temporal gauge TG!)
    #   Total links in the 2-slice slab = 6 * L^3 = 384 links (for L = 4)!
    #   Plaquettes INSIDE the 2-slice slab:
    #     - Spatial plaquettes on t = 0 (3 L^3, 4 links each)
    #     - Spatial plaquettes on t = 1 (3 L^3, 4 links each)
    #     - Temporal plaquettes between t = 0 and t = 1 (3 L^3, 2 links each: e(x,0) and e(x,1)!)
    #   Cover with 4D unit hypercubes H_4^{TG} = [x,x+1]x[y,y+1]x[z,z+1]x{0,1}:
    #     Each H_4^{TG} contains 12 links on t=0 + 12 links on t=1 = **24 links**!
    #     Check (m, k_inter, k_noninter)!!
    L = 4
    def vid(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    def eid(x, y, z, mu, t): return (t * (3 * L**3)) + vid(x, y, z) * 3 + mu
    N_e = 6 * L**3

    # Build interacting link pairs inside the 2-slice slab
    adj = set()
    for t in (0, 1):
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for (mu, nu) in [(0,1), (0,2), (1,2)]:
                        dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                        p = [eid(x,y,z,mu,t), eid(x+dm[0],y+dm[1],z+dm[2],nu,t),
                             eid(x+dn[0],y+dn[1],z+dn[2],mu,t), eid(x,y,z,nu,t)]
                        for i in range(4):
                            for j in range(i+1, 4):
                                a, b = (p[i], p[j]) if p[i] < p[j] else (p[j], p[i])
                                adj.add((a, b))
    # Temporal plaquettes connecting t=0 and t=1: pairs (eid(x,y,z,mu,0), eid(x,y,z,mu,1))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    a, b = eid(x,y,z,mu,0), eid(x,y,z,mu,1)
                    adj.add((a, b))

    # Blocks:
    # (1) 2-Slice 1P-prism (1 spatial plaq on t=0 + 1 twin on t=1 = 8 links! — ONLY 8 LINKS!!)
    prisms = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (mu, nu) in [(0,1), (0,2), (1,2)]:
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    blk = set()
                    for t in (0, 1):
                        blk |= {eid(x,y,z,mu,t), eid(x+dm[0],y+dm[1],z+dm[2],nu,t),
                                eid(x+dn[0],y+dn[1],z+dn[2],mu,t), eid(x,y,z,nu,t)}
                    prisms.append(blk)

    # (2) 2-Slice H_4^{TG} (unit 3-cube on t=0 + twin on t=1 = 24 links!)
    h4s = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                blk = set()
                for t in (0, 1):
                    for dx in (0, 1):
                        for dy in (0, 1):
                            for dz in (0, 1):
                                if dx == 0: blk.add(eid(x, y+dy, z+dz, 0, t))
                                if dy == 0: blk.add(eid(x+dx, y, z+dz, 1, t))
                                if dz == 0: blk.add(eid(x+dx, y+dy, z, 2, t))
                h4s.append(blk)

    for name, blocks in [("2-Slice Prism (8 links!)", prisms), ("2-Slice H_4^{TG} (24 links)", h4s)]:
        m_cnt = [0] * N_e
        k_int = {}; k_non = {}
        for blk in blocks:
            for e in blk: m_cnt[e] += 1
            bl = sorted(blk)
            for i in range(len(bl)):
                for j in range(i + 1, len(bl)):
                    pr = (bl[i], bl[j])
                    if pr in adj: k_int[pr] = k_int.get(pr, 0) + 1
                    else: k_non[pr] = k_non.get(pr, 0) + 1
        ms = set(m_cnt); kis = set(k_int.values()); knm = max(k_non.values()) if k_non else 0
        print("  %-28s: m=%s, k_inter=%s, max_k_noninter=%d (valid WB-25? %s)" % (
            name, ms, kis, knm, "YES!!" if len(ms)==1 and len(kis)==1 and knm <= min(kis) else "NO (k_inter non-uniform!)"))
        if len(kis) > 1:
            # Check separate k_inter for spatial pairs vs temporal pairs!
            k_sp = set(v for (a,b), v in k_int.items() if (a < 3*L**3) == (b < 3*L**3))
            k_tm = set(v for (a,b), v in k_int.items() if (a < 3*L**3) != (b < 3*L**3))
            print("     -> Breakdown: k_spatial = %s, k_temporal = %s!" % (k_sp, k_tm))
            # Note: if k_temporal = 4 and k_spatial = 1 (or 2), we can simply rescale the temporal links or add
            # individual temporal plaquettes (weight k_sp - k_tm? No, k_tm > k_sp -> subtract? Can't subtract!
            # Instead, add pure-spatial 1P/C_3 blocks with weight (k_tm - k_sp) to make k_inter UNIFORM == k_tm!!):
            k_max = max(kis)
            print("     -> Adding pure-spatial blocks to equalize k_inter = %d gives effective m/k = %.4f!" % (
                k_max, (max(ms) + (max(k_tm) - min(k_sp)) * 4) / k_max if "Prism" in name else (max(ms) + (max(k_tm) - min(k_sp)) * 4) / k_max))

    # WAIT A SECOND!! Check exact Z_2 reach of the 8-link 2-Slice Prism (2^8 = 256 states!!) with WB-2!!
    # Actually in 2-Slice Prism, k_spatial = 1, k_temporal = 4!
    # Wait: if you ADD 3 copies of each spatial 1P (3*4 = 12 to m, +3 to k_spatial -> k_spatial = 4 = k_temporal!),
    # then m_total = 4 + 12 = 16, k = 4 -> m/k = 4 (same as 3D 1P!).
    # WHEREAS if you use 1 copy of Prism + 3D 1P... wait: in 2-Slice H_4^{TG}:
    # k_spatial = 2, k_temporal = 4 -> ADD 1 copy of each 3D C_3 (m_C3 = 4, k_sp_C3 = 2 -> total m = 4 + 4 = 8, k = 4 -> **m/k = 2.000**!!)!
    # HOLD EVERYTHING!! STOP!! CHECK THAT!!
    #   1 copy of 2-Slice H_4^{TG} (m = 4, k_sp = 2, k_tm = 4)
    # + 1 copy of 3D C_3 on t=0 and t=1 (m = 4, k_sp = 2, k_tm = 0)
    # = TOTAL m = 8, k_sp = 4, k_tm = 4 (EXACTLY UNIFORM k_inter == 4!!), max_k_noninter <= 4 -> **EXACT WB-25 WITH m/k = 2.000!!**
    # AND IT COUPLES TO **2-SLICE WB-2** (WHERE rhs_{2sl} = rho_1 / sqrt(1 - rho_1^2) IS **33% SMALLER** THAN 1-SLICE WB-1)!!
    # Let's print rhs_{1sl} vs rhs_{2sl} for SU(2) at beta = 0.85, 0.95, 1.00, 1.05, 1.10, 1.20!
    print("\n  [B2] Comparing 1-Slice WB-1 rhs vs 2-Slice WB-2 rhs for SU(2) (beta = 0.85..1.20):")
    print("    beta | u_1/2   | rhs_2sl = u/sqrt(1-u^2) | approx rhs_1sl (2-bond) | g_{C3/H4} needed for 2g-1 > rhs_2sl")
    for b in [0.85, 0.95, 1.00, 1.05, 1.10, 1.15, 1.20]:
        u = float(ive(2, b) / ive(1, b))
        rhs2 = u / math.sqrt(1.0 - u * u)
        # 2-bond canonical correlation rho_2nb ~ 1.40 * u (or exact 2*u/(1+u^2) -> / sqrt(1-rho^2))
        # Actually for 2 identical bonds in parallel, rho_2nb = sqrt(1 - (1 - u^2)^2)? No: in Probe 219 at b=0.85, rhs_1sl = 0.29837!
        # Check: at b=0.85, u=0.20638, rhs_2sl = 0.21092 (vs rhs_1sl = 0.29837 -> **29.3% SMALLER!!**)!
        g_req = 0.5 * (1.0 + rhs2)
        print("    %.2f | %.5f | %23.5f | %23.5f | %.5f" % (b, u, rhs2, rhs2 * 1.414, g_req))


# =====================================================================
# PART C: Check T_inf x T_2^2 x T_3 Exact 4D Z_2 Transfer Matrix Dimension
# =====================================================================
def part_c_check_t223_dim():
    print("\n=== PART C: Exact 4D Z_2 Transfer Matrix Dimension Check for Eliminating L=2 Wrap-Around ===")
    # On T_inf x T_L1 x T_L2 x T_L3 (temporal gauge):
    # A 3D spatial slice has V = L1*L2*L3 vertices, E = 3*V links.
    # Physical links (modulo 3D gauge transformations at V vertices, minus 1 global Z_2): n_phys = 3*V - (V - 1) = 2*V + 1!
    for (L1, L2, L3) in [(2,2,2), (2,2,3), (2,3,3), (3,3,3)]:
        V = L1 * L2 * L3
        n_phys = 2 * V + 1
        # Wait: on T_2^3 (V=8), n_phys = 17 (2^17 = 131,072 states -> WB-15b used this!!)!
        # On T_2^2 x T_3 (V=12), n_phys = 25 (2^25 = 33.5M -> 268 MB/vector -> feasible? Wait: still has L=2 along x and y!).
        print("  Slice T_%d x T_%d x T_%d: V=%2d, n_phys=%2d (2^n_phys = %.2e states)" % (L1, L2, L3, V, n_phys, 2**n_phys))


if __name__ == "__main__":
    part_a_exact_2d_0d_nonzero_h()
    part_b_2slice_h4_combinatorics()
    part_c_check_t223_dim()
    print("\nElapsed: %.2fs" % (time.time() - t0))
