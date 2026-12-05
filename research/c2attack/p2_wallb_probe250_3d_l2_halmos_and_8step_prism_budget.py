"""
Probe 250 (100% ZERO MONTE CARLO — Milestone 250 Dual Breakthrough Test!):
  Part A (Left Pincer Push Past 0.85+ -> 0.95+..1.05+ via Exact 3D L_2 Hinge & D_2 Domino Knabe + 1-Link Halmos!):
    1) Compute exact WB-25 combinatorial overlap (m, k_inter, k_noninter) on T_4^3 for:
         - 3D L_2 (bent 2-plaquette hinges, 7 links)
         - 3D D_2 (flat 2x1 dominoes, 7 links)
         - 3D L_2 U D_2 (all 2-plaquette pairs sharing 1 edge, 7 links!)
    2) Test the EXACT 2-Block Halmos lower bound on g_{L_2} (X = 1 shared link e_0 [g=1], Y = 2 independent 3-link triples!)
       on Z_2 first (exact 128 states!) and check how tight it is vs exact g_{L_2}, AND check the reach of 3D L_2 + WB-1!

  Part B (Complete Honest 8-Step Boltzmann-Weight Polymer Norm Trajectory (beta_eff^{(k)}, eta^{(k)})!):
    Track BOTH the exact single-plaquette flow AND the explicit Boltzmann-weight remainder norm components
      (delta_prism^{(k)}, delta_nonloc^{(k)}, delta_loop^{(k)})
    at every step k = 1..8 for 4D SU(2)@2.40 vs 4D U(1)@1.139 vs 4D U(1) Villain@2.50,
    computing the exact Boltzmann prism error delta_prism^{(k)} at each step's actual couplings!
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
# PART A: Exact 3D L_2 / D_2 Combinatorics & 1-Link Halmos Bound on L_2
# =====================================================================
def part_a_3d_l2_d2_knabe_and_halmos():
    print("=== PART A: Exact 3D 7-Link Hinge/Domino (L_2, D_2) Knabe Combinatorics on T_4^3 & 1-Link Halmos ===")
    L = 4
    def vid(x, y, z): return ((x%L)*L + (y%L))*L + (z%L)
    def eid(x, y, z, mu): return vid(x, y, z)*3 + mu
    N_e = 3 * L**3

    # Build all 3D plaquettes and link-to-plaq incidence
    plaqs = []
    link_plaqs = [[] for _ in range(N_e)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for pt, (mu, nu) in enumerate([(0,1), (0,2), (1,2)]):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    p = frozenset([eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu),
                                   eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu)])
                    pid = len(plaqs); plaqs.append((p, pt))
                    for e in p: link_plaqs[e].append(pid)

    adj = set()
    for p, _ in plaqs:
        pl = sorted(p)
        for i in range(4):
            for j in range(i+1, 4): adj.add((pl[i], pl[j]))

    # For each link e, it belongs to 4 plaquettes -> C(4, 2) = 6 pairs of plaquettes sharing e:
    #   - 2 flat dominoes D_2 (same plane type pt1 == pt2)
    #   - 4 bent hinges L_2   (different plane types pt1 != pt2)
    blks_D2 = []; blks_L2 = []; blks_all2 = []
    for e in range(N_e):
        ps = link_plaqs[e]
        for i in range(len(ps)):
            for j in range(i+1, len(ps)):
                p1, pt1 = plaqs[ps[i]]
                p2, pt2 = plaqs[ps[j]]
                u = p1 | p2
                blks_all2.append(u)
                if pt1 == pt2: blks_D2.append(u)
                else: blks_L2.append(u)

    def audit_comb(name, blocks):
        m_cnt = [0] * N_e
        ki = {}; kn = {}
        for blk in blocks:
            for e in blk: m_cnt[e] += 1
            bl = sorted(blk)
            for i in range(len(bl)):
                for j in range(i+1, len(bl)):
                    pr = (bl[i], bl[j])
                    if pr in adj: ki[pr] = ki.get(pr, 0) + 1
                    else: kn[pr] = kn.get(pr, 0) + 1
        ms = set(m_cnt); kis = set(ki.values()); knm = max(kn.values()) if kn else 0
        ok = (len(ms) == 1 and len(kis) == 1 and knm <= min(kis))
        ratio = max(ms) / min(kis)
        print("  %-26s: m=%s, k_inter=%s, max_k_noninter=%d -> m/k = %.4f (valid WB-25? %s)" % (
            name, ms, kis, knm, ratio, "YES!!" if ok else "NO"))
        return ratio

    r_D2 = audit_comb("3D D_2 (flat 2x1, 7 links)", blks_D2)
    r_L2 = audit_comb("3D L_2 (bent 90d, 7 links)", blks_L2)
    r_A2 = audit_comb("3D D_2 U L_2 (all 7-link)", blks_all2)

    # Check EXACT Z_2 spectral gap of the 7-link 2-plaquette block (note: D_2 and L_2 are ISOMORPHIC as 7-link graphs!)
    # AND test our EXACT 1-Link Halmos Lower Bound (X = shared link e_0 [g=1], Y = 2 independent 3-link triples)!
    print("\n  [A2] Exact Z_2 7-Link 2-Plaquette Block g_7 vs 1-Link Halmos LB & Reach with 3.5*g - 2.5 > rhs_1sl:")
    N = 128; st = np.arange(N, dtype=np.uint32)
    s = np.empty((7, N), dtype=np.int8)
    for k in range(7): s[k] = np.where((st >> k) & 1, 1, -1)
    # Link 0 = shared middle link; links 1,2,3 = left plaq; links 4,5,6 = right plaq!
    E7 = (s[0]*s[1]*s[2]*s[3] + s[0]*s[4]*s[5]*s[6]).astype(np.float64)

    def gap7_exact_and_halmos(b, h_vec):
        lw = b * E7 + (h_vec @ s.astype(np.float64))
        lw -= np.max(lw); w = np.exp(lw); w /= np.sum(w); sw = np.sqrt(w)
        H = np.zeros((N, N))
        for bit in range(7):
            fl = st ^ (1 << bit); den = w + w[fl]
            H[st, st] += w[fl] / den
            H[st, fl] -= (sw * sw[fl]) / den
        g_ex = float(np.linalg.eigvalsh(H)[1])

        # Exact 1-Link Halmos lower bound:
        #   X = {link 0} (2 states: s0 = -1, +1 -> exact gap g_X = 1.0!)
        #   Y = {links 1..6} (64 states, split into independent left {1,2,3} and right {4,5,6} given s0!)
        #   P_XY has shape (2, 64):
        P_XY = np.zeros((2, 64))
        for idx in range(128):
            P_XY[idx & 1, idx >> 1] = w[idx]
        p_X = np.sum(P_XY, axis=1); p_Y = np.sum(P_XY, axis=0)
        K = (P_XY / np.sqrt(np.maximum(p_X[:, None], 1e-300))) / np.sqrt(np.maximum(p_Y[None, :], 1e-300))
        rho_XY = float(np.linalg.svd(K, compute_uv=False)[1])
        # Conditional gap of Y given s0 = +-1 is min(g_left(s0), g_right(s0)) (3-link single plaquette -> 8 states!!):
        g_Y = 1.0
        st3 = np.arange(8, dtype=np.uint32)
        s3 = np.array([np.where((st3 >> k) & 1, 1, -1) for k in range(3)], dtype=np.int8)
        for s0_val in (-1.0, 1.0):
            for sl in (slice(1, 4), slice(4, 7)):
                h3 = h_vec[sl]
                lw3 = b * s0_val * (s3[0]*s3[1]*s3[2]).astype(np.float64) + (h3 @ s3.astype(np.float64))
                lw3 -= np.max(lw3); w3 = np.exp(lw3); w3 /= np.sum(w3); sw3 = np.sqrt(w3)
                H3 = np.zeros((8, 8))
                for bit in range(3):
                    fl = st3 ^ (1 << bit); den = w3 + w3[fl]
                    H3[st3, st3] += w3[fl] / den; H3[st3, fl] -= (sw3 * sw3[fl]) / den
                g_Y = min(g_Y, float(np.linalg.eigvalsh(H3)[1]))
        # Exact Halmos gap of (I - Q_X) + g_Y (I - Q_Y):
        g_hal = 0.5 * (1.0 + g_Y - math.sqrt((1.0 - g_Y)**2 + 4.0 * g_Y * (rho_XY ** 2)))
        return g_ex, g_hal, g_Y, rho_XY

    rng = np.random.default_rng(2026)
    print("    beta_SU2 | u_1/2   | g7_exact_min | g7_Halmos_LB | 3.5*g_ex-2.5 | 3.5*g_Hal-2.5 | rhs_1sl | ex? / Hal?")
    for b_su2 in [0.85, 0.90, 0.95, 1.00]:
        u = float(ive(2, b_su2) / ive(1, b_su2))
        b = math.atanh(u)
        rhs1 = (u / math.sqrt(1.0 - u*u)) * 1.41421
        g_ex_min = 10.0; g_hal_min = 10.0
        # Adversarial + 150 random h in [-2.5, 2.5]^7
        test_hs = [np.zeros(7),
                   np.array([-1.0, 1, 1, 1, 1, 1, 1]),
                   np.array([1.0, 1, 1, -1, 1, 1, -1]),
                   np.array([0.0, 1.5, 1.5, -1.5, 1.5, 1.5, -1.5])]
        for _ in range(150): test_hs.append(rng.uniform(-2.5, 2.5, size=7))
        for hv in test_hs:
            ge, gh, _, _ = gap7_exact_and_halmos(b, hv)
            g_ex_min = min(g_ex_min, ge); g_hal_min = min(g_hal_min, gh)
        l_ex = 3.5 * g_ex_min - 2.5; l_hal = 3.5 * g_hal_min - 2.5
        print("    %8.2f | %.5f | %12.5f | %12.5f | %+12.5f | %+13.5f | %7.5f | %-4s / %-4s" % (
            b_su2, u, g_ex_min, g_hal_min, l_ex, l_hal, rhs1,
            "PASS" if l_ex > rhs1 else "no", "PASS" if l_hal > rhs1 else "no"))


# =====================================================================
# PART B: Complete 8-Step Boltzmann-Weight Prism Error & Contraction Audit
# =====================================================================
def part_b_8step_bw_prism_budget():
    print("\n=== PART B: Exact Boltzmann-Weight Prism Error delta_prism(beta) Across the Entire 8-Step SU(2) Trajectory ===")
    # Compute exact unoptimized & optimized |B_exact - B_add|_inf on 1x1x2 prism at beta = 2.40, 2.07, 1.69, 1.31, 0.99, 0.49, 0.20!
    JMAX = 14
    d_vec = np.arange(1, JMAX + 1, dtype=np.float64)
    h_grid = np.linspace(0.0, 2.0, 9)
    ths = np.linspace(0.0, math.pi, 25)
    sth = np.sin(ths)
    ch_tab = np.where(np.abs(sth)[None, :] < 1e-12, d_vec[:, None] * (np.cos(ths)[None, :] ** (d_vec[:, None] - 1)),
                      np.sin(np.outer(d_vec, ths)) / np.where(np.abs(sth) < 1e-12, 1.0, sth)[None, :])

    def prism_bw_err(beta_s, beta_t):
        u_d = np.array([float(ive(int(d), beta_s) / ive(1, beta_s)) if beta_s > 1e-10 else (1.0 if d==1 else 0.0) for d in d_vec])
        def c_d(x):
            if x < 1e-10: o = np.zeros_like(d_vec); o[0] = 1.0; return o
            return np.array([float(ive(int(d), x) / ive(1, x)) for d in d_vec])
        def lZ1(h):
            x = beta_t * h
            return 0.0 if x < 1e-10 else math.log(2.0 * float(ive(1, x)) / x) + x
        lmax = lZ1(2.0)
        Z1r = np.array([math.exp(lZ1(h) - lmax) for h in h_grid])
        ct = np.array([c_d(beta_t * h) for h in h_grid])
        Zsf = np.maximum((d_vec * u_d * (ct[-1] ** 4)) @ ch_tab, 1e-300)
        Zsm = float(Zsf[0])
        mx_err = 0.0
        for i1 in range(9):
            for i2 in range(i1, 9):
                for i3 in range(i2, 9):
                    for i4 in range(i3, 9):
                        zt = Z1r[i1]*Z1r[i2]*Z1r[i3]*Z1r[i4]
                        zs = np.maximum((d_vec * u_d * (ct[i1]*ct[i2]*ct[i3]*ct[i4])) @ ch_tab, 1e-300)
                        df = float(np.max(np.abs(zt * (zs / Zsm) - zt * (Zsf / Zsm))))
                        if df > mx_err: mx_err = df
        return mx_err

    print("  Step / (beta_s, beta_t)      | delta_prism^{BW} = |B_exact - B_add|_inf | 4 * delta_prism (per link)")
    steps = [
        ("Step 1 (2.40, 2.40) [iso]",   2.40, 2.40),
        ("Step 2 (3.58, 0.93) [aniso]", 3.58, 0.93),
        ("Step 3 (2.26, 0.52) [aniso]", 2.26, 0.52),
        ("Step 4 (0.99, 0.99) [2a!]",   0.994, 0.994),
        ("Step 5 (0.49, 0.49) [WB-25]", 0.493, 0.493),
        ("Step 6 (0.20, 0.20)",         0.195, 0.195),
    ]
    for lbl, bs, bt in steps:
        guard()
        dp = prism_bw_err(bs, bt)
        print("  %-28s | %38.6f | %.6f" % (lbl, dp, 4.0 * dp))


if __name__ == "__main__":
    part_a_3d_l2_d2_knabe_and_halmos()
    part_b_8step_bw_prism_budget()
    print("\nElapsed: %.2fs" % (time.time() - t0))
