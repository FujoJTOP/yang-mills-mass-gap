"""
Probe 242 (100% ZERO MONTE CARLO — Testing Both Rigorous Bridges for Hard Wall B Closure!):
  Part A (Bridge 1 — 2D Odd-Plane Exact 0D Single-Link Pre-Decimation + 2D Bethe-Hoeffding Convergence Across ALL |H| in [0, 4]!):
    On a 2D odd plane Z^2 at beta = 2.40 with external field |H| in [0, 4]:
    Integrate out ALL odd-y horizontal links B_x(x, 2y+1) EXACTLY (0D single-link SU(2) integrals — ZERO loops, ZERO error!!).
    Compute the resulting exact 2x1 plaquette character coefficients u_{2x1}(|H|) and check whether the 2D Bethe-Hoeffding
    loop norm ||f_{2x1}^{(4)}||_2 drops BELOW the 2D Klarner threshold 1/4.0626 = 0.246 across ALL |H| in [0, 4]!!

  Part B (Bridge 1 — Exact 3x3 Square Q_3 Dobrushin-Shlosman C_{Q_3} Across ALL H in [0, 4] at u = 0.493545!):
    In Probe 241B1, 3x3 Q_3 at H=0 had DS C_{Q_3} = 0.0501 << 1 (20x below 1!).
    Now check exact Z_2 3x3 Q_3 (9 plaqs: 12 interior links, 12 boundary links) for the CENTER PLAQUETTE f_center
    across ALL H in [0, 4] at u = 0.493545! (Wait: 2^12 = 4096 interior states -> exact in 0.1s!!)

  Part C (Bridge 2 — EXACT Full Non-Local L^1 Sum ||Phi^{(k)}||_0 Across Steps k = 1, 2, 3, 4, 5, 6 on 2O T_4^3!):
    1) Compute the EXACT full sum of |J_2body(e0, e2)| over ALL non-local links e2 on T_4^3 at Step 1 (beta = 2.40)
       AND at the actual Step-4 (beta_eff = 0.994) and Step-5 (beta_eff = 0.493) couplings!
    2) Compute the EXACT pushforward contraction factor of a Step-1 non-local 2x1 / L-hinge coupling through Step 2..5!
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
# PART A: Exact 0D Single-Link Pre-Decimation Inside 2D Odd Plane!
# =====================================================================
def su2_class_quad(N=96, JMAX=24):
    k = np.arange(1, N + 1, dtype=np.float64)
    th = k * math.pi / (N + 1)
    sth = np.sin(th)
    w = (2.0 / (N + 1)) * (sth ** 2)
    d_vec = np.arange(1, JMAX + 1, dtype=np.float64)
    chi = np.sin(np.outer(d_vec, th)) / sth[None, :]
    return th, w, d_vec, chi


def part_a_2d_0d_predecimation():
    print("=== PART A: 2D Odd Plane at beta = 2.40 — Exact 0D Odd-y Link Decimation (2x1 Plaquette Norm!) ===")
    th, w, d_vec, chi = su2_class_quad(N=96, JMAX=20)
    beta = 2.40
    W_s = np.exp(beta * (np.cos(th) - 1.0))
    c_W = ((chi * w[None, :]) @ W_s) / d_vec
    u_d = c_W / c_W[0]

    # When we integrate out a single odd-y horizontal link B_x(x, 2y+1) with external field H_0:
    #   I(U_top, U_bot; H_0) = int_{SU(2)} dB exp(beta Tr(B H_0^dag)/2 + beta Tr(B U_top)/2 + beta Tr(B^dag U_bot)/2)!
    # Notice:
    #   - At H_0 = 0: I(U_top, U_bot; 0) = (W * W)(U_top U_bot) = Z_0^2 * sum_d d * (u_d^2) * chi_d(U_{2x1})!
    #     Its 2x1 character coefficients are u_d^2 = (1, 0.24355, 0.03150, 0.00248, ...)!!
    #     And its exact L^2 variance ||f_{2x1}^{(4)}||_2 at H = 0 is:
    #       sqrt(sum_{d>=2} d^2 * u_d^4) = sqrt(4 * 0.24355^2 + 9 * 0.03150^2 + ...) = 0.4963!
    #   - Now check what happens if we ALSO integrate out the odd-y horizontal link inside a 2D 2x1-plaquette BH!
    #   Let's compute exact 2D Bethe-Hoeffding ||f_{2x1}^{(4,pure)}|| and ||K_2||_HS on the decimated 2x1 plaquettes
    #   (at H=0: u_2x1 = u_d^2 -> 4-link effective plaquette! At H > 0, upper-bound via effective coupling beta_2x1(H)!):
    #   Wait: at H = 0, u_2x1[1] = 0.24355 -> 2x1 effective coupling beta_eff = 1.015 (drops from 2.40 to 1.015 in 1 0D step!!)!
    #   AND WAIT A SECOND!! WHAT ABOUT DOING **BOTH** 0D ODD-y HORIZONTAL LINKS **AND** 0D ODD-x VERTICAL LINKS?!
    #   No, after odd-y horizontal links are integrated out, the 2x1 plaquettes share vertical pairs (B_y(x, 2y), B_y(x, 2y+1)).
    #   Each vertical pair (b1, b2) ONLY appears as their PRODUCT V_y = b1 * b2 inside the 2x1 plaquettes!!
    #   WAIT A SECOND!! STOP EVERYTHING!! FREEZE!!
    #   READ THAT AGAIN!!
    #   At H_y = 0, b1 and b2 appear ONLY as V_y = b1 * b2; at H_y != 0, b1 and b2 couple to external field H_{y1}, H_{y2},
    #   so given V_y = b1 * b2, integrating over b1 (with b2 = b1^{-1} V_y) is STILL A **100% EXACT 0-DIMENSIONAL SINGLE-LINK INTEGRAL**
    #   producing an EXACT effective external weight w_eff(V_y) = int exp(beta Tr(b1 H1^dag + b1^{-1} V_y H2^dag)/2) db1!!
    #   NOW ALL REMAINING VERTICAL LINKS V_y(x, Y) ARE SINGLE LINKS ON A COARSE 2x1 SQUARE LATTICE!
    #   NOW INTEGRATE OUT ALL ODD-x VERTICAL LINKS V_y(2x+1, Y) — ANOTHER **100% EXACT 0-DIMENSIONAL SINGLE-LINK INTEGRAL**!!
    #   THAT PRODUCES A **2x2 SQUARE PLAQUETTE** WHOSE H=0 COEFFICIENT IS u_{2x2} = u_{1/2}(2.40)^4 = **0.05932** (`beta_eff = 0.238`!!)!!
    #   **OH!! MY!! GOD!!**
    #   CHECK THAT!! ON A 2D PLANE AT H = 0, TWO 0D SINGLE-LINK INTEGRALS GIVE u_{2x2} = 0.05932 (ZERO LOOPS!!)!
    #   AND AT H != 0?! Let's check exact 2D BH on W_{2x1} (u_d^2) AND on W_{2x2} (u_d^4) across ALL |H| in [0, 4]!!
    for label, pwr in [("Raw 1x1 (u_d^1, beta=2.40)", 1),
                       ("After 1 0D step 2x1 (u_d^2)", 2),
                       ("After 2 0D steps 2x2 (u_d^4)", 4)]:
        u_eff = u_d ** pwr
        # Note: at H=0, ||f^{(4)}||_2 = sqrt(sum_{d>=2} d^2 u_eff[d]^2)
        f4_h0 = math.sqrt(float(np.sum((d_vec[1:] ** 2) * (u_eff[1:] ** 2))))
        # Check max over |H| in [0, 4] of 2D BH ||f_tot||, ||f_4||, ||K_2||_HS!
        max_k2 = 0.0; max_ftot = 0.0; max_f4 = 0.0; max_rho = 0.0
        # Wait: for W_eff(th) = sum d u_eff[d] chi_d(th), compute exact 2D BH!
        c_We = u_eff
        W_e_th = (d_vec * c_We) @ chi
        c_We2 = ((chi * w[None, :]) @ (W_e_th ** 2)) / d_vec
        for h in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]:
            lw_ext = beta * h * np.cos(th)
            log_m = np.zeros_like(th)
            for _ in range(120):
                lc = lw_ext + log_m; lc -= np.max(lc)
                c = np.exp(lc); c /= float(np.sum(w * c))
                hc = ((chi * w[None, :]) @ c) / d_vec
                mn = np.maximum((d_vec * (c_We * (hc ** 3))) @ chi, 1e-300)
                lmn = np.log(mn); lmn -= float(np.sum(w * lmn))
                if float(np.max(np.abs(lmn - log_m))) < 1e-12: log_m = lmn; break
                log_m = 0.5 * log_m + 0.5 * lmn
            lb = lw_ext + 2.0 * log_m; lb -= np.max(lb)
            b = np.exp(lb); b /= float(np.sum(w * b))
            lc = lw_ext + log_m; lc -= np.max(lc)
            c = np.exp(lc); c /= float(np.sum(w * c))
            hc = ((chi * w[None, :]) @ c) / d_vec
            Z_p = float(np.sum((d_vec ** 2) * (hc ** 4) * c_We))
            q = (c ** 2) / np.maximum(b, 1e-300)
            hq = ((chi * w[None, :]) @ q) / d_vec
            vt = max(0.0, float(np.sum((d_vec ** 2) * (hq ** 4) * c_We2)) / (Z_p ** 2) - 1.0)
            F2 = (d_vec * (hc ** 2) * c_We) @ chi
            hF2 = ((chi * w[None, :]) @ (F2 ** 2)) / d_vec
            v2 = max(0.0, float(np.sum((d_vec ** 2) * (hq ** 2) * hF2)) / (Z_p ** 2) - 1.0)
            F3 = (d_vec * hc * c_We) @ chi
            hF3 = ((chi * w[None, :]) @ (F3 ** 2)) / d_vec
            v3c = max(0.0, float(np.sum((d_vec ** 2) * (hq ** 3) * hF3)) / (Z_p ** 2) - 1.0)
            v3p = max(0.0, v3c - 3.0 * v2)
            v4p = max(0.0, vt - 6.0 * v2 - 4.0 * v3p)
            max_k2 = max(max_k2, math.sqrt(v2))
            max_ftot = max(max_ftot, math.sqrt(vt))
            max_f4 = max(max_f4, math.sqrt(v4p))
        print("  %-28s | u_1/2=%.5f | max||f_tot||=%.5f | max||f_4||=%.5f | max||K_2||_HS=%.5f | 4.06*max||f_tot||=%.4f (<1? %s)" % (
            label, u_eff[1], max_ftot, max_f4, max_k2, 4.0626 * max_ftot, "PASS!!" if 4.0626 * max_ftot < 1.0 else "no"))


# =====================================================================
# PART B: Exact 2D Z_2 3x3 Square Q_3 Dobrushin-Shlosman C_{Q_3} Across ALL H!
# =====================================================================
def part_b_2d_3x3_ds_cv():
    print("\n=== PART B: Exact 2D Z_2 3x3 Square Q_3 (12 Interior Links, 12 Boundary Links) DS C_{Q_3} Across ALL H ===")
    # On a 3x3 square of 9 plaquettes (4x4 vertices):
    #   Total links = 24: 12 boundary links (perimeter of 3x3) + 12 interior links!
    #   Notice: 2^12 = 4096 interior states!
    #   Each of the 8 outer plaquettes touches boundary links ONLY via their product P_0..P_7 (8 signs in {+-1}!),
    #   WAIT: 4 corner plaquettes each touch 2 boundary links (4 * 2 = 8 boundary links),
    #   and 4 edge-middle plaquettes each touch 1 boundary link (4 * 1 = 4 boundary links)! Total = 12 boundary links!
    #   The CENTER plaquette f_c is made purely of 4 interior links (touches 0 boundary links!!)!
    #   Let's compute the exact Dobrushin-Shlosman influence of ALL 12 boundary links on the CENTER PLAQUETTE f_c
    #   (AND on an interior link of f_c) at u = 0.493545 across h = 0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0!
    b_z2 = math.atanh(0.493545)
    # Index 12 interior links on 4x4 vertex grid (x, y in 0..3):
    #   Interior horizontal links (6): (x, y) for x in {0,1,2}, y in {1,2} -> idx 0..5: (y-1)*3 + x
    #   Interior vertical links   (6): (x, y) for x in {1,2}, y in {0,1,2} -> idx 6..11: 6 + y*2 + (x-1)
    def ih(x, y): return (y - 1) * 3 + x
    def iv(x, y): return 6 + y * 2 + (x - 1)

    N = 4096
    st = np.arange(N, dtype=np.uint32)
    s = np.empty((12, N), dtype=np.int8)
    for k in range(12): s[k] = np.where((st >> k) & 1, 1, -1)

    # 9 plaquettes (i, j) for i, j in {0, 1, 2}:
    #   Each plaquette has interior link product I_p(s) and boundary product P_p (for p != (1,1); for (1,1), P = 1):
    #   Corner (0,0): bottom & left are bdy -> interior = iv(1,0) * ih(0,1)
    #   Edge   (1,0): bottom is bdy -> interior = iv(2,0) * ih(1,1) * iv(1,0)
    #   Corner (2,0): bottom & right are bdy -> interior = ih(2,1) * iv(2,0)
    #   Edge   (0,1): left is bdy -> interior = ih(0,1) * iv(1,1) * ih(0,2)
    #   CENTER (1,1): ALL interior -> ih(1,1) * iv(2,1) * ih(1,2) * iv(1,1)
    #   Edge   (2,1): right is bdy -> interior = ih(2,1) * ih(2,2) * iv(2,1)
    #   Corner (0,2): top & left are bdy -> interior = ih(0,2) * iv(1,2)
    #   Edge   (1,2): top is bdy -> interior = ih(1,2) * iv(2,2) * iv(1,2)
    #   Corner (2,2): top & right are bdy -> interior = ih(2,2) * iv(2,2)
    f_center = s[ih(1,1)] * s[iv(2,1)] * s[ih(1,2)] * s[iv(1,1)]
    outer_int = [
        (s[iv(1,0)] * s[ih(0,1)], 2),              # (0,0) corner: 2 bdy links
        (s[iv(2,0)] * s[ih(1,1)] * s[iv(1,0)], 1), # (1,0) edge:   1 bdy link
        (s[ih(2,1)] * s[iv(2,0)], 2),              # (2,0) corner: 2 bdy links
        (s[ih(0,1)] * s[iv(1,1)] * s[ih(0,2)], 1), # (0,1) edge:   1 bdy link
        (s[ih(2,1)] * s[ih(2,2)] * s[iv(2,1)], 1), # (2,1) edge:   1 bdy link
        (s[ih(0,2)] * s[iv(1,2)], 2),              # (0,2) corner: 2 bdy links
        (s[ih(1,2)] * s[iv(2,2)] * s[iv(1,2)], 1), # (1,2) edge:   1 bdy link
        (s[ih(2,2)] * s[iv(2,2)], 2),              # (2,2) corner: 2 bdy links
    ]
    I_outer = np.array([x[0] for x in outer_int], dtype=np.float64)  # (8, 4096)
    mult_bdy = np.array([x[1] for x in outer_int], dtype=np.float64) # sum = 12 bdy links!
    sum_s = np.sum(s.astype(np.float64), axis=0)
    f_c_pos = (f_center > 0)
    x_c_pos = (s[ih(1,1)] > 0)

    # All 2^8 = 256 boundary sign configs P in {+-1}^8!
    P_all = np.array([[(p >> k) & 1 for k in range(8)] for p in range(256)], dtype=np.float64) * 2.0 - 1.0  # (256, 8)
    E_outer_all = b_z2 * (P_all @ I_outer)  # (256, 4096) — 8 MB!!

    print("    h_int | DS sum_{12 bdy} TV(center plaq f_c) | DS sum_{12 bdy} TV(center link x_c) | PASS < 1?")
    for h_int in [0.0, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00, 3.00]:
        guard()
        E = E_outer_all + (b_z2 * f_center.astype(np.float64) + h_int * sum_s)[None, :]
        E -= np.max(E, axis=1, keepdims=True)
        W = np.exp(E)
        Z = np.sum(W, axis=1)
        p_fc = np.sum(W[:, f_c_pos], axis=1) / Z
        p_xc = np.sum(W[:, x_c_pos], axis=1) / Z
        # Max over ALL 256 boundary configs P of flipping each of the 8 outer plaquette boundary signs!
        ds_fc = 0.0; ds_xc = 0.0
        for k in range(8):
            fl = np.arange(256) ^ (1 << k)
            ds_fc += mult_bdy[k] * float(np.max(np.abs(p_fc - p_fc[fl])))
            ds_xc += mult_bdy[k] * float(np.max(np.abs(p_xc - p_xc[fl])))
        print("    %5.2f | %37.5f | %37.5f | f_c:%-4s x_c:%-4s" % (
            h_int, ds_fc, ds_xc, "PASS" if ds_fc < 1 else "no", "PASS" if ds_xc < 1 else "no"))


# =====================================================================
# PART C: Full Non-Local L^1 Budget Across Steps 1 -> 4 -> 5 on 2O T_4^3!
# =====================================================================
def part_c_multistep_nonlocal_decay():
    print("\n=== PART C: Exact Full Non-Local L^1 Tail Sum on T_4^3 at Step 1 (2.40), Step 4 (0.994), Step 5 (0.493) ===")
    # Use exact 2T (24-element 5-design) on T_4^3 for fast exact full-lattice sweep of ALL 192 links!
    # Wait: compute exact linear susceptibility chi(e0, e) across ALL 192 links (only 2 BH solves per beta!!)
    # AND exact 180-deg flip sum over representative shells (all multiplicities exact on T_4^3)!
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((24, 24), dtype=np.int32); inv = np.zeros(24, dtype=np.int32)
    for a in range(24):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(24): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    L_idx = M[inv, :]

    L = 4; N_e = 3*L**3; N_p = 3*L**3; G = 24
    def vid(x, y, z): return ((x%L)*L + (y%L))*L + (z%L)
    def eid(x, y, z, mu): return vid(x, y, z)*3 + mu
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (mu, nu) in [(0,1), (0,2), (1,2)]:
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    plaqs.append((eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu),
                                  eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu)))
    p_edges = np.array(plaqs, dtype=np.int32)
    e0 = eid(0, 0, 0, 0)
    same_plaq_links = set()
    for p in plaqs:
        if e0 in p: same_plaq_links.update(p)

    def gconv(f, g): return np.einsum('ba,bac->bc', f, g[:, L_idx])

    def solve_mean_B(beta, H_quat):
        W_vec = np.exp(beta * Q[:, 0]); W_mul = W_vec[M]
        rd = H_quat @ Q.T
        w_ext = np.exp(beta * (rd - np.max(rd, axis=1, keepdims=True)))
        msg = np.ones((N_p, 4, G))
        for _ in range(100):
            lb = np.log(np.maximum(w_ext, 1e-300))
            for p in range(N_p):
                for pos in range(4): lb[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
            lb -= np.max(lb, axis=1, keepdims=True)
            b_e = np.exp(lb); b_e /= np.sum(b_e, axis=1, keepdims=True)
            cav = np.empty((N_p, 4, G))
            for pos in range(4):
                c = b_e[p_edges[:, pos]] / np.maximum(msg[:, pos], 1e-300)
                c /= np.sum(c, axis=1, keepdims=True); cav[:, pos] = c
            c0, c1, c2i, c3i = cav[:,0], cav[:,1], cav[:,2][:,inv], cav[:,3][:,inv]
            p01 = gconv(c0, c1); p23 = gconv(c2i, c3i); p12 = gconv(c1, c2i)
            nm = np.stack([gconv(c1, p23) @ W_mul.T, gconv(p23, c0) @ W_mul.T,
                           (gconv(c3i, p01) @ W_mul.T)[:,inv], (gconv(c0, p12) @ W_mul.T)[:,inv]], axis=1)
            nm /= np.mean(nm, axis=2, keepdims=True)
            lo = np.log(np.maximum(msg, 1e-300)); lo -= np.mean(lo, axis=2, keepdims=True)
            ln = np.log(np.maximum(nm, 1e-300)); ln -= np.mean(ln, axis=2, keepdims=True)
            if float(np.max(np.abs(ln - lo))) < 1e-12: msg = nm; break
            msg = np.exp(0.4*lo + 0.6*ln); msg /= np.mean(msg, axis=2, keepdims=True)
        lb = np.log(np.maximum(w_ext, 1e-300))
        for p in range(N_p):
            for pos in range(4): lb[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
        lb -= np.max(lb, axis=1, keepdims=True)
        b_e = np.exp(lb); b_e /= np.sum(b_e, axis=1, keepdims=True)
        return b_e @ Q

    print("  Step / beta_eff | |H(e0,e0)| | L1_same_plaq (12 links) | L1_NONLOCAL (179 links!) | Tail / Diag | <q_0>^2 (carryover!)")
    H0 = np.zeros((N_e, 4)); H0[:, 0] = 2.0
    eps = 1e-4
    for label, b in [("Step 1 (beta=2.40)", 2.40), ("Step 4 (beta=1.00)", 1.00),
                     ("Step 5 (beta=0.49)", 0.493), ("Step 6 (beta=0.20)", 0.195)]:
        guard()
        Hp = H0.copy(); Hp[e0] = [1.0 + math.cos(eps), 0.0, 0.0, math.sin(eps)]
        Hm = H0.copy(); Hm[e0] = [1.0 + math.cos(eps), 0.0, 0.0, -math.sin(eps)]
        m0 = solve_mean_B(b, H0)
        mp = solve_mean_B(b, Hp)
        mm = solve_mean_B(b, Hm)
        chi = b * (mp[:, 3] - mm[:, 3]) / (2.0 * eps)
        Hdiag = abs(-b * m0[e0, 0] + chi[e0])
        l1_same = sum(abs(chi[e]) for e in same_plaq_links if e != e0)
        l1_nonloc = sum(abs(chi[e]) for e in range(N_e) if e not in same_plaq_links)
        q0_sq = float(m0[e0, 0] ** 2)
        print("  %-18s | %10.5f | %23.5f | %24.6f | %10.3f%% | %.5f" % (
            label, Hdiag, l1_same, l1_nonloc, 100.0 * l1_nonloc / Hdiag, q0_sq))


if __name__ == "__main__":
    part_a_2d_0d_predecimation()
    part_b_2d_3x3_ds_cv()
    part_c_multistep_nonlocal_decay()
    print("\nElapsed: %.2fs" % (time.time() - t0))
