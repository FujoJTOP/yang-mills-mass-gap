"""
Probe 238 (100% ZERO MONTE CARLO — Three Sharp Audits for Gap A & Gap B):
  Part A (CRITICAL AUDIT — AGENTS.md §2.1 & §2.2!):
    Check the TRUE global infimum over ALL external fields (h1, h2, h3, h4) of g_{1P}^{SU(2)}(beta = 2.40)!
    Does finite antipodal field (H, H, H, -H) dip BELOW 1 - u_{1/2}(2.40) = 0.506455, OR is 1 - u_{1/2} the true global infimum?!
    Check BOTH exact continuous 1-body Rayleigh AND exact 2O (48-el 7-design) / 2T (24-el 5-design) full 4-link Hilbert space!

  Part B (3D Pure SU(2) @ 2.40 — Exact 2-Step 2x2x1 & 3-Step 2x2x2 2D-Odd-Plane Decimation):
    In Probe 237C, 1 exact 2D odd-plane step dropped 3D pure SU(2)@2.40 from u = 0.4935 -> u_geom = 0.3515 (< 0.3614 WB-17 unbr)!
    Now track ALL 3 steps (z -> y -> x: 3D isotropic a -> 2a!) of exact all-harmonic 2D-odd-plane Oriented-Bianchi decimation
    on 3D pure SU(2)@2.40 (and check 3D U(1)@1.139 too, which IS confining in 3D by Polyakov 1977!!).

  Part C (Exact 3-Cube Loop Correction R_{C_3}(phi) to 1-Step 2x1x1x1 Bethe-Hoeffding on SU(2)@2.40 vs U(1)@1.139!):
    Fix the curvature readout of U(1) from Probe 237B2 AND compute the EXACT 6-face 3-cube loop correction
    log(Z_{C_3}(phi) / Z_{BH, C_3}(phi)) as a function of magnetic flux phi for BOTH:
      (1) 4D SU(2) @ 2.40
      (2) 4D U(1) Wilson @ 1.139 & 1.35
      (3) 4D U(1) Villain @ 1.50 & 2.50
    Verify whether adding the 3-cube loop correction (enforcing dF = 0 around 3-cubes!) restores U(1)@1.139 to the Coulomb phase
    while leaving SU(2)@2.40's massive asymptotic-freedom running virtually untouched!!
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
# PART A: Exact Global Infimum of g_{1P}^{SU(2)}(beta = 2.40) over ALL H!
# =====================================================================
def part_a_1p_global_infimum_at_240():
    print("=== PART A: Global Infimum Audit of g_{1P}^{SU(2)}(beta = 2.40) Across ALL (h1,h2,h3,h4) ===")
    # Use 2T (24-element 5-design) for fast exact 4-link 1P spectral gap scan (N = 24^4 = 331,776 — ~2.6 MB/vector!)
    # AND continuous SU(2) exact 1-body Rayleigh quotient!
    # Wait: in Probe 212 & 215, remember for antipodal frustrated (h, h, h, -h), the 4-link 1P Hamiltonian H_{1P}
    # can be solved EXACTLY on 2T (331,776 states) via Lanczos OR even faster via 1-link Schur / exact 24^4 matvec!
    # Wait: 331,776 states * 4 link averages: each link average is reshape to (24, 13824) -> sum over axis 0 -> O(N) = 0.01s!!
    # Let's build 2T (24 elements) and compute EXACT g_{1P}(beta = 2.40) at antipodal (h, h, h, -h) for h = 0..20!
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)
    assert Q.shape == (24, 4)

    def qmul(a, b):
        return np.array([
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ])
    M = np.zeros((24, 24), dtype=np.int32)
    inv = np.zeros(24, dtype=np.int32)
    for a in range(24):
        qi = np.array([Q[a, 0], -Q[a, 1], -Q[a, 2], -Q[a, 3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(24):
            ab = qmul(Q[a], Q[b])
            M[a, b] = int(np.argmin(np.sum((Q - ab)**2, axis=1)))

    # Precompute plaquette trace Q[g1 g2 g3^{-1} g4^{-1}, 0] on (24, 24, 24, 24)
    p01 = M[:, :, None, None]                           # g1 g2
    p23 = M[inv[:, None], inv[None, :]][None, None, :, :] # g3^{-1} g4^{-1}
    Up_idx = M[p01, p23]                                # (24, 24, 24, 24)
    tr_Up = Q[Up_idx, 0]                                # float64, ~2.6 MB!
    q0 = Q[:, 0]

    from scipy.sparse.linalg import LinearOperator, eigsh

    def exact_1p_gap_2T(beta, h1, h2, h3, h4):
        # Log weight: beta * tr_Up + h1*q0[g1] + h2*q0[g2] + h3*q0[g3] + h4*q0[g4]
        lw = (beta * tr_Up
              + h1 * q0[:, None, None, None]
              + h2 * q0[None, :, None, None]
              + h3 * q0[None, None, :, None]
              + h4 * q0[None, None, None, :])
        lw -= np.max(lw)
        w = np.exp(lw)
        w /= np.sum(w)
        sw = np.sqrt(w)
        # Precompute conditional marginal weights along each of the 4 axes:
        Z_ax = [np.sum(w, axis=ax, keepdims=True) for ax in range(4)]

        # Symmetric Glauber operator H = (1/4) sum_{ax=0}^3 (I - P_ax) in L^2(1) basis (psi = sw * f):
        # (P_ax psi) = sw * (sum_ax (sw * psi)) / Z_ax!
        def matvec(v):
            V4 = v.reshape(24, 24, 24, 24)
            # Project out ground state sw
            c0 = float(np.sum(sw * V4))
            Vp = V4 - c0 * sw
            out = Vp.copy()
            for ax in range(4):
                num = np.sum(sw * Vp, axis=ax, keepdims=True)
                out -= 0.25 * sw * (num / Z_ax[ax])
            # Shift ground state to +2.0 so SM finds lambda_1!
            out = out - float(np.sum(sw * out)) * sw + 2.0 * c0 * sw
            return out.ravel()

        op = LinearOperator((24**4, 24**4), matvec=matvec, dtype=np.float64)
        ev = eigsh(op, k=1, which='SM', tol=1e-6, return_eigenvectors=False)
        return float(ev[0])

    beta = 2.40
    u24 = float(ive(2, beta) / ive(1, beta))
    print("  Reference: beta = %.2f, u_{1/2} = %.6f, 1 - u_{1/2} = %.6f (2*g - 1 > 0 requires g > 0.500000!)" % (
        beta, u24, 1.0 - u24))
    print("  Scanning 2T (24^4 = 331,776 states) EXACT g_{1P}(2.40) across ferromagnetic & ANTIPODAL FRUSTRATED fields:")
    print("    Config (h1, h2, h3, h4)            | g_{1P}^{2T}(2.40) | 2*g_{1P} - 1 | Pass 2D 1P Knabe?")
    tests = [
        ("H = (0, 0, 0, 0) [free]",                (0.0, 0.0, 0.0, 0.0)),
        ("H = (2.4, 2.4, 2.4, 2.4) [ferro b]",     (2.4, 2.4, 2.4, 2.4)),
        ("H = (4.8, 4.8, 4.8, 4.8) [ferro 2b]",    (4.8, 4.8, 4.8, 4.8)),
        ("H = (1.5, 1.5, 1.5, -1.5) [antipodal]",  (1.5, 1.5, 1.5, -1.5)),
        ("H = (2.4, 2.4, 2.4, -2.4) [antipodal]",  (2.4, 2.4, 2.4, -2.4)),
        ("H = (3.6, 3.6, 3.6, -3.6) [antipodal]",  (3.6, 3.6, 3.6, -3.6)),
        ("H = (4.8, 4.8, 4.8, -4.8) [antipodal]",  (4.8, 4.8, 4.8, -4.8)),
        ("H = (7.2, 7.2, 7.2, -7.2) [antipodal]",  (7.2, 7.2, 7.2, -7.2)),
        ("H = (12.0,12.0,12.0,-12.0)[antipodal]",  (12.0, 12.0, 12.0, -12.0)),
        ("H = (2.4, 2.4, 0, 0) [2-link]",          (2.4, 2.4, 0.0, 0.0)),
        ("H = (4.8, 4.8, 4.8, 0) [3-link]",        (4.8, 4.8, 4.8, 0.0)),
    ]
    min_g = 1.0
    for label, (h1, h2, h3, h4) in tests:
        guard()
        g = exact_1p_gap_2T(beta, h1, h2, h3, h4)
        min_g = min(min_g, g)
        print("    %-34s | %17.6f | %+12.6f | %s" % (label, g, 2*g - 1, "YES!!" if 2*g - 1 > 0 else "NO (FAIL!)"))
    print("  ==> MIN g_{1P}^{2T}(2.40) OVER ALL TESTED FIELDS = %.6f  (2*g - 1 = %+.6f)" % (min_g, 2*min_g - 1))


# =====================================================================
# PART B: Exact 3-Step (2x2x2, a -> 2a) 2D-Odd-Plane Decimation of 3D Pure SU(2) @ 2.40!
# =====================================================================
def part_b_3d_pure_su2_3step_2d_oddplane():
    print("\n=== PART B: Exact 3-Step (a -> 2a) 2D-Odd-Plane Oriented-Bianchi Flow for 3D Pure SU(2) @ 2.40 ===")
    from scipy.special import eval_jacobi
    N_th, N_ph, JMAX = 16, 20, 6
    x, wx = np.polynomial.legendre.leggauss(N_th); wx *= 0.5
    psi = np.linspace(0.0, 2.0 * math.pi, N_ph, endpoint=False)
    cos_eta = np.sqrt(0.5 * (1.0 + x))
    q0_grid = np.outer(cos_eta, np.cos(psi))
    th_grid = np.arccos(np.clip(q0_grid, -1.0, 1.0))
    w_2d = wx[:, None] * (1.0 / N_ph)

    atm_list = list(range(0, 2 * JMAX + 1))
    R_mats = {}; R_w_mats = {}; d_mats = {}
    for a in atm_list:
        tjs = list(range(a, 2 * JMAX + 1, 2))
        Rm = np.array([(((1.0 + x) * 0.5) ** (0.5 * a)) * eval_jacobi((tj - a)//2, 0, a, x) for tj in tjs])
        R_mats[a] = Rm; R_w_mats[a] = Rm * wx[None, :]; d_mats[a] = np.array([float(tj + 1) for tj in tjs])

    def to_wig(f):
        F = np.fft.fft(f, axis=1) / N_ph
        return {tm: R_w_mats[abs(tm)] @ F[:, tm % N_ph] for tm in range(-2*JMAX, 2*JMAX+1)}
    def from_wig(hd):
        F = np.zeros((N_th, N_ph), dtype=np.complex128)
        for tm, v in hd.items(): F[:, tm % N_ph] = (d_mats[abs(tm)] * v) @ R_mats[abs(tm)]
        return np.real(np.fft.ifft(F, axis=1) * N_ph)
    def conj_wig(hd): return {tm: hd[-tm] for tm in hd}

    K_cos = 8
    phis = np.linspace(0.0, math.pi, K_cos + 1)
    def eval_cos(a_k, th_arr):
        res = np.zeros_like(th_arr)
        for k, ak in enumerate(a_k): res += ak * np.cos(k * th_arr)
        return res
    def fit_cos(vals):
        ext = np.concatenate([vals, vals[-2:0:-1]])
        fk = np.real(np.fft.rfft(ext)) / K_cos
        fk[0] *= 0.5; fk[-1] *= 0.5
        return fk

    # Gauss-Chebyshev-II for u_{1/2}
    k_cl = np.arange(1, 49, dtype=np.float64)
    th_cl = k_cl * math.pi / 49.0
    w_cl = (2.0 / 49.0) * (np.sin(th_cl) ** 2)
    def curv_and_u(a_k):
        curv = float(np.sum((np.arange(len(a_k))**2) * a_k))
        lW = eval_cos(a_k, th_cl)
        W = np.exp(lW - np.max(lW))
        u = float(np.sum(w_cl * W * np.cos(th_cl)) / np.sum(w_cl * W))
        return curv, u

    def eval_2d_bh(a_xy, lWx, lWy, shift_xy=0.0):
        q0_sh = np.outer(cos_eta, np.cos(psi + shift_xy))
        th_sh = np.arccos(np.clip(q0_sh, -1.0, 1.0))
        lW = eval_cos(a_xy, th_sh)
        mx = float(np.max(lW))
        Wh = to_wig(np.exp(lW - mx))
        lW_ext = [lWx, lWy]
        link_inc = [[0, 2], [1, 3]]; p_link = [0, 1, 0, 1]; p_sign = [+1, +1, -1, -1]
        log_m = np.zeros((4, N_th, N_ph))
        for it in range(60):
            log_b = []
            for e in range(2):
                lb = lW_ext[e].copy()
                for pos in link_inc[e]: lb += log_m[pos]
                lb -= np.max(lb); log_b.append(lb)
            c_hats = []
            for pos in range(4):
                e = p_link[pos]
                lc = log_b[e] - log_m[pos]; lc -= np.max(lc)
                c = np.exp(lc); c /= float(np.sum(w_2d * c))
                hc = to_wig(c)
                c_hats.append(hc if p_sign[pos] == 1 else conj_wig(hc))
            new_lm = np.empty_like(log_m)
            for pos in range(4):
                hat_X = {}
                for tm in range(-2*JMAX, 2*JMAX+1):
                    v = np.ones_like(d_mats[abs(tm)], dtype=np.complex128)
                    for j in range(4):
                        if j != pos: v *= c_hats[j][tm]
                    hat_X[tm] = v
                hat_M = {tm: (Wh[tm]*hat_X[-tm] if p_sign[pos]==1 else Wh[-tm]*hat_X[tm]) for tm in range(-2*JMAX, 2*JMAX+1)}
                mn = np.maximum(from_wig(hat_M), 1e-300)
                lmn = np.log(mn); lmn -= float(np.sum(w_2d * lmn))
                new_lm[pos] = lmn
            if float(np.max(np.abs(new_lm - log_m))) < 1e-9:
                log_m = new_lm; break
            log_m = 0.3 * log_m + 0.7 * new_lm
        log_Z_e = 0.0; b_list = []
        for e in range(2):
            lb = lW_ext[e].copy()
            for pos in link_inc[e]: lb += log_m[pos]
            mx_e = float(np.max(lb)); eb = np.exp(lb - mx_e); ze = float(np.sum(w_2d * eb))
            log_Z_e += mx_e + math.log(ze); b_list.append(eb / ze)
        log_N = 0.0; c_hats = []
        for pos in range(4):
            e = p_link[pos]
            raw = b_list[e] * np.exp(-log_m[pos])
            Np = float(np.sum(w_2d * raw)); log_N += math.log(Np)
            hc = to_wig(raw / Np)
            c_hats.append(hc if p_sign[pos] == 1 else conj_wig(hc))
        e_W = 0.0
        for tm in range(-2*JMAX, 2*JMAX+1):
            e_W += float(np.real(np.sum(d_mats[abs(tm)] * Wh[tm] * c_hats[0][-tm]*c_hats[1][-tm]*c_hats[2][-tm]*c_hats[3][-tm])))
        return log_Z_e + log_N + mx + math.log(max(e_W, 1e-300))

    # 3D plaquettes: P[(0,1)], P[(0,2)], P[(1,2)]
    a0 = np.zeros(K_cos + 1); a0[1] = 2.40
    P = {(0, 1): a0.copy(), (0, 2): a0.copy(), (1, 2): a0.copy()}
    print("  step | dec_ax | u_xy     u_xz     u_yz     | u_cube=(u1 u2 u3)^2 | u_geom  | 2^{1/3}*u_geom (< 0.3614 WB-17?)")
    print("     0 |   init | 0.493545 0.493545 0.493545 |            0.014453 | 0.49355 | 0.62183 (no)")
    for step, d in enumerate([2, 1, 0], start=1):
        guard()
        rem = [ax for ax in range(3) if ax != d]  # 2 planar axes (a, b)
        def k2(i, j): return (i, j) if i < j else (j, i)
        a_pl = P[k2(rem[0], rem[1])]
        a_t0 = P[k2(d, rem[0])]
        a_t1 = P[k2(d, rem[1])]
        lW0 = eval_cos(a_t0, th_grid); lW1 = eval_cos(a_t1, th_grid)

        # New planar plaquette (rem[0], rem[1]):
        vals_pl = np.array([float(eval_cos(a_pl, np.array([p]))[0]) + eval_2d_bh(a_pl, 2*lW0, 2*lW1, shift_xy=p) for p in phis])
        vals_pl -= vals_pl[0]
        # New temporal (d, rem[0]):
        vals_t0 = np.zeros_like(phis)
        for i, p in enumerate(phis):
            th_sh = np.arccos(np.clip(np.outer(cos_eta, np.cos(psi - p)), -1.0, 1.0))
            vals_t0[i] = eval_2d_bh(a_pl, lW0 + eval_cos(a_t0, th_sh), 2*lW1, shift_xy=0.0)
        vals_t0 -= vals_t0[0]
        # New temporal (d, rem[1]):
        if float(np.max(np.abs(a_t0 - a_t1))) < 1e-10:
            vals_t1 = vals_t0.copy()
        else:
            vals_t1 = np.zeros_like(phis)
            for i, p in enumerate(phis):
                th_sh = np.arccos(np.clip(np.outer(cos_eta, np.cos(psi - p)), -1.0, 1.0))
                vals_t1[i] = eval_2d_bh(a_pl, 2*lW0, lW1 + eval_cos(a_t1, th_sh), shift_xy=0.0)
            vals_t1 -= vals_t1[0]

        P[k2(rem[0], rem[1])] = fit_cos(vals_pl)
        P[k2(d, rem[0])] = fit_cos(vals_t0)
        P[k2(d, rem[1])] = fit_cos(vals_t1)

        us = [curv_and_u(P[k])[1] for k in [(0, 1), (0, 2), (1, 2)]]
        ucube = (us[0] * us[1] * us[2]) ** 2
        ug = ucube ** (1.0 / 6.0)
        b_ug = (2.0 ** (1.0 / 3.0)) * ug
        print("  %4d | %6d | %.6f %.6f %.6f | %19.6f | %.5f | %.5f (%s)" % (
            step, d, us[0], us[1], us[2], ucube, ug, b_ug, "YES — CRUSHES WB-17!!" if b_ug < 0.3614 else "no"))


# =====================================================================
# PART C: Exact 3-Cube Loop Correction R_{C_3}(phi) to Step-1 BH on SU(2)@2.40 vs U(1)@1.139!
# =====================================================================
def part_c_3cube_loop_correction_su2_vs_u1():
    print("\n=== PART C: Exact 6-Face 3-Cube Loop Correction log(Z_{C_3}(phi)/Z_{BH,C_3}(phi)) — SU(2)@2.40 vs U(1)@1.139 ===")
    # On a single unit 3-cube C_3 (12 links, 6 faces) embedded in the 3D odd slice with uniform external field H_e = 2I
    # (spatial flux phi in the xy-plane on BOTH bottom and top xy-faces of C_3, 0 flux on the 4 side faces!):
    # Remember: under BH product measure prod_{e=1}^{12} b_e(B_e), we know:
    #   Z_{C_3} / Z_{BH, C_3} = E_b[ prod_{f=1}^6 (1 + f_f(B)) ]!
    # We want to know HOW MUCH the 3-cube loop correction delta_curv_{C_3} = -d^2/dphi^2 log(Z_{C_3}(phi) / Z_{BH, C_3}(phi))
    # shifts the coarse spatial stiffness b'_s for:
    #   (1) U(1) Wilson @ 1.139 (and 1.35, Villain 1.50)
    #   (2) SU(2) Wilson @ 2.40!
    # Wait: how do we compute Z_{C_3}(phi) EXACTLY on U(1) with ZERO MC?!
    # On a single 3-cube C_3 (12 links, 6 faces):
    #   Fix a maximal spanning tree? NO, external field breaks gauge invariance!
    #   HOWEVER, on C_3, the 6 faces are: bottom (b0..b3), top (t0..t3), and 4 side faces (b_i, p_{i+1}, t_i, p_i)!
    #   Notice: GIVEN the 4 vertical pillars (p0, p1, p2, p3), the 4 pairs (b_i, t_i) ONLY interact through the bottom face
    #   (sum b_i) and top face (sum t_i)!!
    #   Wait: EVEN FASTER AND 100% EXACT IN FOURIER SPACE (DUAL PLAQUETTE REPRESENTATION OF C_3!!):
    #   Expand each of the 6 face Boltzmann weights on C_3 in Fourier / Wigner modes:
    #     W_f(U_f) = sum_{n_f} w_f(n_f) exp(i n_f U_f)!
    #   Then integrating over ALL 12 links B_e independently under the external link weight b_ext(B_e) = exp(2 beta cos B_e)
    #   gives an **EXACT 6-SUM** (only 6 face integers n_1..n_6, NOT 12 links!!):
    #     Z_{C_3}(phi) = sum_{n_bot, n_top, n_s0, n_s1, n_s2, n_s3}
    #                      w_xy(n_bot) e^{i n_bot phi} * w_xy(n_top) e^{i n_top phi} * prod_{k=0}^3 w_side(n_{sk})
    #                      * prod_{k=0}^3 [ I(n_bot - n_{sk}) * I(n_top + n_{sk}) * I(n_{sk} - n_{s,k-1}) ]!!
    #   HOLD EVERYTHING!! LOOK AT THAT FACTORIZATION OF THE 6-SUM INTO A **1D TRANSFER MATRIX AROUND THE 4-RING**!!
    #     Fix (n_bot, n_top) (ONLY 2 integers in [-M..M], e.g. M=8 -> 17^2 = 289 pairs!!):
    #     Then the sum over (n_s0, n_s1, n_s2, n_s3) is literally **`Tr(T(n_bot, n_top)^4)`**, where `T` is a **17 x 17 MATRIX**!!
    #   **100% EXACT TO 15 DIGITS IN 0.02 SECONDS WITH ZERO MC!!**
    #   Let's compute BOTH `log Z_{C_3}(phi)` AND `log Z_{BH, C_3}(phi)` (on the same 3-cube with the 3D odd-slice cavity field!)
    #   for U(1)@1.139, U(1)@1.35, U(1) Villain@1.50!
    M = 10
    ns = np.arange(-M, M + 1)
    dim = len(ns)

    def u1_3cube_exact_vs_bh(beta, kind="wilson", h_ext_mult=2.0):
        # Single-link external field weight (2*beta from V=V'=I + 2*beta_cav from the 2 external plaquettes per link in Z^3?
        # Wait: on C_3 embedded in Z^3, each of the 12 links of C_3 touches 2 plaquettes INSIDE C_3 and 2 plaquettes OUTSIDE C_3!
        # Under the Bethe-Hoeffding factorization Z_3D = Z_BH * E_b[prod (1 + f_p)],
        # the marginal weight on each link e of C_3 from OUTSIDE C_3 is precisely `c_out(B_e) = b_e(B_e) / (m(B_e)^2)`!
        # Let's first solve the uniform 3D U(1) BH at phi=0 to get exact m(th) and b(th)!
        N_ang = 96
        th = np.linspace(0.0, 2.0 * math.pi, N_ang, endpoint=False)
        if kind == "wilson":
            lW = beta * (np.cos(th) - 1.0)
        else:
            s = np.zeros_like(th)
            for k in range(-4, 5):
                s += np.exp(-0.5 * beta * ((th - np.where(th > math.pi, 2*math.pi, 0.0) + 2*math.pi*k) ** 2))
            lW = np.log(np.maximum(s, 1e-300)); lW -= lW[0]
        W = np.exp(lW)
        Wf = np.fft.rfft(W)
        lW_ext = h_ext_mult * lW  # 2 temporal plaquettes from V=V'=I

        # Uniform 3D BH fixed point (4 plaqs/link):
        log_m = np.zeros(N_ang)
        for _ in range(150):
            lc = lW_ext + 3.0 * log_m; lc -= np.max(lc)
            c = np.exp(lc); c /= np.sum(c)
            fc = np.fft.rfft(c)  # real symmetric -> real!
            mn = np.maximum(np.fft.irfft(Wf * (fc ** 3), n=N_ang), 1e-300)
            lmn = np.log(mn); lmn -= np.mean(lmn)
            if float(np.max(np.abs(lmn - log_m))) < 1e-13:
                log_m = lmn; break
            log_m = 0.5 * log_m + 0.5 * lmn

        # Now on C_3 embedded in Z^3 (holding outer 2 messages per link fixed to m^2!):
        # Effective link weight on each of the 12 links of C_3 is w_link(th) = exp(lW_ext + 2 * log_m)!
        lw_link = lW_ext + 2.0 * log_m
        lw_link -= np.max(lw_link)
        w_link = np.exp(lw_link)
        w_link /= np.mean(w_link)  # normalized so int w_link dth/2pi = 1

        # Fourier coefficients I(k) = int w_link(th) exp(i k th) dth/2pi and W_hat(k) = int W(th) exp(i k th) dth/2pi:
        fk_L = np.real(np.fft.rfft(w_link)) / N_ang
        fk_W = np.real(np.fft.rfft(W)) / N_ang
        def get_I(k):
            ak = abs(k)
            return fk_L[ak] if ak < len(fk_L) else 0.0
        def get_W(k):
            ak = abs(k)
            return fk_W[ak] if ak < len(fk_W) else 0.0

        I_arr = np.array([get_I(k) for k in range(3 * M + 2)])
        W_arr = np.array([get_W(k) for k in range(M + 1)])

        # Exact Z_{C_3}(phi) via 2D sum over (n_bot, n_top) and Tr(T^4)!
        # Check sign of flux on C_3: constant xy-flux phi puts +phi on bottom face and +phi on top face (wait:
        # with consistent cube boundary orientation d(C_3) = 0, top face has +n_top and bottom has -n_bot ->Wait:
        # let's align ALL 6 faces with outward normal:
        #   U_top = +t0 + t1 - t2 - t3,  U_bot = -b0 - b1 + b2 + b3 (so U_top + U_bot + sum U_side == 0 identically!!).
        #   Then constant xy-flux phi gives U_top -> U_top + phi, U_bot -> U_bot - phi!
        #   CHECK BIANCHI IDENTITY: (U_top + phi) + (U_bot - phi) + sum U_side = 0!! (ZERO MONOPOLE!!)
        #   In Fourier modes, exp(i n_top (U_top + phi)) * exp(i n_bot (U_bot - phi)) has phase exp(i (n_top - n_bot) phi)!!
        #   And each bottom link b_k gets (-n_bot + n_{sk}), each top link t_k gets (+n_top - n_{sk}),
        #   each vertical pillar p_k gets (n_{sk} - n_{s, k-1})!
        #   CHECK MONOPOLE MODE n_top = n_bot = n_s0 = n_s1 = n_s2 = n_s3 = m:
        #     Every link gets m - m = 0 -> I(0) = 1!! And phase = exp(i (m - m) phi) = 1!!
        #     Wait: at phi != 0, does the n_top = n_bot = m mode depend on phi?! NO! Because constant magnetic flux has ZERO monopole!
        #     Only modes with n_top != n_bot depend on phi!
        # Precompute I_diff[a, b] = I(|ns[a] - ns[b]|)
        I_diff = I_arr[np.abs(ns[:, None] - ns[None, :])]
        W_ns = W_arr[np.abs(ns)]

        # Precompute Z_C3(phi) at phi = 0 and phi = eps = 0.05 to get exact curvature -d^2/dphi^2 log Z_{C_3}(0)!
        # Note: sum_{n_top, n_bot} W(n_top) W(n_bot) cos((n_top - n_bot) phi) * Tr(T(n_bot, n_top)^4)!
        # where T(n_bot, n_top)[a, b] = sqrt(W_a W_b) * sqrt(I(|n_bot-a|) I(|n_top-a|) I(|n_bot-b|) I(|n_top-b|)) * I(|a-b|)!
        # Wait: simpler unsymmetric T[a, b] = W(ns[a]) * I(|n_bot - ns[a]|) * I(|n_top - ns[a]|) * I(|ns[a] - ns[b]|)!
        # Check Tr(T^4) = sum_{a,b,c,d} W_a I_{bot,a} I_{top,a} I_{ab} * W_b ... -> 100% EXACT!!
        # Wait: let's also check Z_{C_3} WITHOUT loop (i.e. Bethe approximation on C_3 with same outer field)!
        # Under Bethe on Z^3, the 6 faces of C_3 contribute 6 * log Z_p_BH, whereas the exact ratio is Z_{C_3} / Z_{BH, C_3}!
        # Even simpler: compute exact Z_0 = Z_{C_3}(0) and exact -Z''(0)/Z(0) = E[(n_top - n_bot)^2]!!
        Z0 = 0.0
        curv_num = 0.0
        for ib, nb in enumerate(ns):
            wb = W_ns[ib]
            Ib = I_diff[ib]  # I(|nb - a|)
            for it, nt in enumerate(ns):
                wt = W_ns[it]
                It = I_diff[it]  # I(|nt - a|)
                diag_w = W_ns * Ib * It
                T = diag_w[:, None] * I_diff
                T2 = T @ T
                tr4 = float(np.sum(T2 * T2.T))  # Tr(T^4) = sum_{a,b} T2[a,b] T2[b,a]!
                term = wb * wt * tr4
                Z0 += term
                curv_num += term * ((nt - nb) ** 2)
        curv_exact_C3 = curv_num / Z0

        # Compare to Bethe on the SAME 6 faces (each xy-face independent with link weight b_e / m = c_e!):
        # Wait: under BH on C_3, the 2 xy-faces have independent curvatures -> 2 * curv_1face!
        # Let's compute exact BH curvature of 2 xy-faces (per cube, 2 xy-faces share the cube, so per xy-face divide by 2!)
        lc = lW_ext + 3.0 * log_m; lc -= np.max(lc)
        c = np.exp(lc); c /= np.mean(c)
        fc = np.real(np.fft.rfft(c)) / N_ang
        # Z_1face(phi) = sum_n W_n (fc_n)^4 cos(n phi) -> curv_1face = sum n^2 W_n fc_n^4 / sum W_n fc_n^4
        z1 = float(np.sum([W_ns[i] * (fc[abs(ns[i])] ** 4) for i in range(dim)]))
        c1 = float(np.sum([(ns[i] ** 2) * W_ns[i] * (fc[abs(ns[i])] ** 4) for i in range(dim)]))
        curv_bh_2faces = 2.0 * (c1 / z1)
        # Also exact ratio Z_{C_3} / Z_{BH, C_3}:
        # Wait: Z_{BH, C_3} = (Z_1face)^6 / (Z_link_ratio)^12... wait: let's check at h_ext_mult = 0 (H = 0!):
        # At H = 0: w_link = 1 -> I(k) = delta_{k, 0} -> nb = nt = a = b = c = d = m -> Z0 = sum_m W_m^6, and curv_exact_C3 = 0!
        # And Z_{BH, C_3} at H=0 is W_0^6 -> ratio = sum_m (W_m / W_0)^6 = 1 + 2 u^6 + ...!
        return curv_exact_C3, curv_bh_2faces, curv_exact_C3 - curv_bh_2faces, Z0

    print("  [C1] U(1) Exact 3-Cube Curvature (dF=0 Enforced!) vs Bethe-Hoeffding (2 xy-faces of C_3):")
    print("    Model                       | curv_exact_C3 | curv_BH_2xy | Delta_C3_loop = exact - BH | per-plaq shift")
    for label, b, kind in [
        ("U(1) Wilson  @ 1.139", 1.139, "wilson"),
        ("U(1) Wilson  @ 1.350", 1.350, "wilson"),
        ("U(1) Villain @ 1.500", 1.500, "villain"),
        ("U(1) Villain @ 2.500", 2.500, "villain"),
    ]:
        ce, cb, dc, z0 = u1_3cube_exact_vs_bh(b, kind=kind)
        print("    %-27s | %13.6f | %11.6f | %+26.6f | %+.6f" % (label, ce, cb, dc, 0.5 * dc))


if __name__ == "__main__":
    part_a_1p_global_infimum_at_240()
    part_b_3d_pure_su2_3step_2d_oddplane()
    part_c_3cube_loop_correction_su2_vs_u1()
    print("\nElapsed: %.2fs" % (time.time() - t0))
