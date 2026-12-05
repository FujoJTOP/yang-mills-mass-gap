import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 21:")
print("  21A: EXACT integrated-out marginal W_X(X_e | U_ext = I) on 1P & 4-plaq flower -> TRUE SU(2) vs U(1) rho_1!")
print("  21B: EXACT 4D Free Maxwell & Proca BLOCK-GLAUBER KNABE (C_3-blocks & Q_1-blocks inside Q_2 & 3D 2x2x2!)")
print("  21C: EXACT 1-step real-axis 2x2 plaquette decimation & 2x2x2 cube effective coupling: SU(2) vs U(1)!")
print("=" * 114)

# ==============================================================================
# PART 21A: EXACT INTEGRATED-OUT MARGINAL W_X(X_e | U_ext = I) ON A 4-PLAQUETTE FLOWER (3D SLICE!)
#   In a 3D slice T_L^3 with pinned temporal neighbors Y_{t-1} = Y_{t+1} = I:
#   Consider a single link X_e touching 4 spatial plaquettes p_1..p_4 AND 1 outer temporal bond (exp(beta Re tr X_e)).
#   If we freeze the OUTER boundary of the 4-plaquette flower (all links not touching X_e) to I,
#   each spatial plaquette p_i has 3 other links u_1, u_2, u_3, each feeling external field h_ext
#   (say h_ext = 4*beta or 5*beta from its other plaquettes & temporal bonds!).
#   Wait: integrating out (u_1, u_2, u_3) around ONE plaquette p_i with link X_e gives EXACTLY (by Peter-Weyl!):
#     Z_p(X_e) = sum_j d_j * u_j(beta) * [c_j(h_ext)]^3 * chi_j(X_e)    (for SU(2)!)
#     Z_p(X_e) = sum_q     u_q(beta) * [c_q(h_ext)]^3 * cos(q theta)   (for U(1)!)
#   where c_j(h) = <chi_j(U)/d_j>_{exp(h chi_{1/2})} = I_{2j+1}(h) / ((2j+1) I_1(h)) for SU(2)
#   and   c_q(h) = I_q(h) / I_0(h) for U(1)!
#   WAIT A SECOND!! That's an EXACT closed-form formula for the integrated-out marginal W_X(X_e)
#   with ZERO approximation!!
#   Let's compute the EXACT 1-bond rho_1(X_e, Y_e) using this TRUE integrated-out W_X(X_e)
#   (both for h_ext = 5*beta [flat] AND h_ext = 2*beta [typical] AND h_ext = 0 [free]) for SU(2) vs U(1)!!
# ==============================================================================
def su2_flower_W(beta, h_ext, n_plaq, h_temp, th, jmax=12):
    # Z_p(th) = sum_{j=0}^{jmax} (2j+1) * u_j(beta) * (u_j(h_ext))^3 * chi_j(th)
    # Wait: chi_j(th) = sin((2j+1) th) / sin(th), and (chi_j / d_j) expectation under exp(h cos th) is
    # <chi_j / d_j>_h = I_{2j+1}(h) / ((2j+1) I_1(h))? CHECK!
    # For SU(2), exp(h cos th) = sum_j (2j+1) c_j(h) chi_j(th), where c_j(h) = (2/h) I_{2j+1}(h).
    # Orthogonality: <chi_j>_h = (2j+1) c_j(h) / c_0(h) = (2j+1) I_{2j+1}(h) / I_1(h) = d_j * u_j(h)!
    # Wait: check j=0: 1 * I_1 / I_1 = 1. Check j=1/2: 2 * I_2 / I_1 = 2 u_{1/2}(h).
    # So <chi_j / d_j>_h = u_j(h) = I_{2j+1}(h) / I_1(h)!!
    # Now convolve 1 plaquette (beta) with 3 links (each with weight exp(h_ext cos th)):
    # The character coefficient of chi_j in Z_p(X_e) is:
    #   (2j+1) * u_j(beta) * (u_j(h_ext))^3  (Wait: check! Integral dU1 dU2 dU3 chi_j(X U1 U2 U3) * prod (d_j u_j(h) chi_j(U_k))
    #   uses integral dU chi_j(A U) chi_j(U^dag) = chi_j(A) / d_j!
    #   Doing 3 integrals gives (1/d_j)^3 * (d_j u_j(h))^3 = u_j(h)^3!
    #   Multiplying by d_j u_j(beta) gives: d_j * u_j(beta) * u_j(h)^3 * chi_j(X_e)!)
    # Check h_ext -> infinity: u_j(h_ext) -> 1, so Z_p(X_e) -> sum d_j u_j(beta) chi_j(X_e) = exp(beta cos th) / c_0! EXACT!
    # Check h_ext = 0: u_j(0) = delta_{j,0}, so Z_p(X_e) = 1! EXACT!
    Zp = np.ones_like(th)  # j=0 term: 1 * 1 * 1 * 1
    s_th = np.sin(th)
    for two_j in range(1, 2 * jmax + 1):
        d = two_j + 1
        ub = float(ive(d, beta) / ive(1, beta))
        uh = float(ive(d, h_ext) / ive(1, h_ext)) if h_ext > 1e-12 else 0.0
        chi = np.sin(d * th) / s_th
        Zp += d * ub * (uh ** 3) * chi
    Zp = np.maximum(Zp, 1e-300)
    logW = n_plaq * np.log(Zp) + h_temp * np.cos(th)
    logW -= np.max(logW)
    return np.exp(logW)

def u1_flower_W(beta, h_ext, n_plaq, h_temp, th, qmax=20):
    # exp(beta cos th) = I_0(beta) * (1 + 2 sum_{q>=1} u_q(beta) cos(q th))
    # Convolving with 3 links exp(h_ext cos th): u_q -> u_q(beta) * u_q(h_ext)^3!
    Zp = np.ones_like(th)
    for q in range(1, qmax + 1):
        ub = float(ive(q, beta) / ive(0, beta))
        uh = float(ive(q, h_ext) / ive(0, h_ext)) if h_ext > 1e-12 else 0.0
        Zp += 2.0 * ub * (uh ** 3) * np.cos(q * th)
    Zp = np.maximum(Zp, 1e-300)
    logW = n_plaq * np.log(Zp) + h_temp * np.cos(th)
    logW -= np.max(logW)
    return np.exp(logW)

def rho_su2_from_W(beta, wx_arr, wy_arr, th, haar):
    wx = wx_arr * haar; wy = wy_arr * haar
    c = np.cos(th); s = np.sin(th)
    ga, gwa = np.polynomial.legendre.leggauss(24)
    arg = beta * (c[:, None, None] * c[None, :, None] + s[:, None, None] * s[None, :, None] * ga[None, None, :])
    arg -= np.max(arg)
    E = np.exp(arg)
    K0 = np.sum(E * (0.5 * gwa)[None, None, :], axis=2)
    J0 = (wx[:, None] * K0) * wy[None, :]
    Z = float(np.sum(J0)); J0 /= Z
    sx = np.sqrt(np.maximum(np.sum(J0, axis=1), 1e-300))
    sy = np.sqrt(np.maximum(np.sum(J0, axis=0), 1e-300))
    sv0 = np.linalg.svd(J0 / np.outer(sx, sy), compute_uv=False)
    K1 = np.sum(E * (0.5 * gwa * ga)[None, None, :], axis=2)
    rL1 = float(np.linalg.svd((((wx[:, None] * K1) * wy[None, :]) / Z) / np.outer(sx, sy), compute_uv=False)[0])
    return max(float(sv0[1]), rL1)

def rho_u1_from_W(beta, wx_arr, wy_arr, th, w_th):
    wx = wx_arr * w_th; wy = wy_arr * w_th
    arg = beta * (np.cos(th[:, None] - th[None, :]) - 1.0)
    J = (wx[:, None] * np.exp(arg)) * wy[None, :]
    J /= np.sum(J)
    sx = np.sqrt(np.maximum(np.sum(J, axis=1), 1e-300))
    sy = np.sqrt(np.maximum(np.sum(J, axis=0), 1e-300))
    sv = np.linalg.svd(J / np.outer(sx, sy), compute_uv=False)
    return float(sv[1])

gx, gw = np.polynomial.legendre.leggauss(48)
th_s = 0.5 * math.pi * (gx + 1.0)
haar_s = (2.0 / math.pi) * (np.sin(th_s) ** 2) * (0.5 * math.pi * gw)
gx_u, gw_u = np.polynomial.legendre.leggauss(64)
th_u = math.pi * gx_u; w_u = 0.5 * gw_u

print("\n[PART 21A] EXACT INTEGRATED-OUT 4-PLAQUETTE FLOWER MARGINAL W_X -> TRUE 1-BOND rho_1 (SU(2) vs U(1)):")
print("  (X_e has 4 integrated spatial plaquettes + 1 outer temp bond h_t=b; Y_e has frozen h_Y=5*b)")
print("  Compare f(r) = r / sqrt(1 - r^2) against Free Maxwell 1/6 = 0.16667!")
print(f"  {'beta':5s} | {'SU2 r1(flw,5b)':14s} | {'SU2 r1/sq':10s} || {'U1 r1(flw,5b)':13s} | {'U1 r1/sq':10s} || {'SU2 r1(flw,flw)':15s} | {'U1 r1(flw,flw)':14s}")
print("  " + "-" * 102)
for beta in (0.65, 1.00, 1.50, 2.00, 2.40, 4.00):
    guard(f"21a_{beta}")
    ws_flw = su2_flower_W(beta, 5*beta, 4, beta, th_s)
    ws_5b  = np.exp(5*beta * (np.cos(th_s) - 1.0))
    rs_f5 = rho_su2_from_W(beta, ws_flw, ws_5b, th_s, haar_s)
    rs_ff = rho_su2_from_W(beta, ws_flw, ws_flw, th_s, haar_s)

    wu_flw = u1_flower_W(beta, 5*beta, 4, beta, th_u)
    wu_5b  = np.exp(5*beta * (np.cos(th_u) - 1.0))
    ru_f5 = rho_u1_from_W(beta, wu_flw, wu_5b, th_u, w_u)
    ru_ff = rho_u1_from_W(beta, wu_flw, wu_flw, th_u, w_u)

    print(f"  {beta:5.2f} | {rs_f5:14.6f} | {rs_f5/math.sqrt(1-rs_f5**2):10.6f} || {ru_f5:13.6f} | {ru_f5/math.sqrt(1-ru_f5**2):10.6f} || {rs_ff:15.6f} | {ru_ff:14.6f}")

# ==============================================================================
# PART 21B: EXACT 4D & 3D BLOCK-GLAUBER KNABE (C_3-BLOCKS & Q_1-BLOCKS INSIDE Q_2!!)
#   Let's build EXACT 4D Gaussian Proca / Free Maxwell quadratic forms on:
#     (i)  3D 1-slice Q_2 (2x2x2 cubes = 8 C_3 cubes, 54 links) with C_3-block Glauber!
#     (ii) 4D Temporal Gauge Q_2 (2x2x2x2, or 2x2x2 spatial x 2 temporal = 8 H_4^{TG} blocks)
#          with H_4^{TG}-block Glauber AND C_3-block Glauber!
#   WAIT A SECOND!! Look at a 2x2x2 block of 8 C_3 cubes in 3D (a 3D Q_2 box!):
#   Wait: in 3D, a C_3 cube is a unit cube [0,1]^3.
#   If our elementary Glauber update is P_{C_3(z)} (updating all 12 links of unit cube C_3(z) at once!):
#     - On T_L^3, consider H_{C_3} = sum_z (I - P_{C_3(z)}).
#     - Wait: two C_3 cubes C_3(z) and C_3(z') do NOT commute iff they share >= 1 link OR
#       a plaquette connects a link of C_3(z) to a link of C_3(z')!
#       In Z^3, that's ALL z' with ||z - z'||_inf <= 1 (26 neighbors) + wait: two cubes at distance 2
#       in 1 coordinate? No, a plaquette has width 1, so two unit cubes [0,1]^3 and [2,3]x[0,1]^2
#       are separated by a link of length 1 (a plaquette in [1,2]x[0,1] connects x=1 and x=2 -> YES, they interact!).
#   INSTEAD: Consider **DISJOINT** C_3 cubes (8-color partition of Z^3 into 2x2x2 checkerboard? No, disjoint C_3
#   cubes don't even cover all links — Wait: links are partitioned into 3 orientations, or use 2x2x2 DISJOINT
#   vertex-centered stars, or 2-color checkerboard of 2-slice slabs!).
#   EVEN BETTER: Look at **OVERLAPPING** C_3-block Glauber inside a 3x3x3 patch (or 1P-block Glauber inside C_3/Q_2)!
#   Let's compute the EXACT Free Maxwell & Proca spectral gap of:
#     (1) 3D 1-slice (pinned t = +/-1) 1-link vs 1P-block vs C_3-block on 2x2x2 box (8 cubes)!
#     (2) 4D 2x2x2x2 (Q_2) with 1-link vs Q_1-block Glauber!
#   Remember: for ANY Gaussian precision matrix M on a finite box V, and ANY collection of blocks {B_a}:
#     I - P_{B_a} = M^{1/2} E_a M_{a,a}^{-1} E_a^T M^{1/2}, where E_a selects block B_a!
#   So H_blk = sum_a (I - P_{B_a}) is SIMILAR to  M^{1/2} (sum_a E_a M_{a,a}^{-1} E_a^T) M^{1/2},
#   which has the EXACT same non-zero eigenvalues as  A_blk @ M, where A_blk = sum_a E_a M_{a,a}^{-1} E_a^T!!
#   WHOA!! THAT'S A 3-LINE EXACT LINEAR ALGEBRA FORMULA FOR ANY BLOCK-GLAUBER LAPLACIAN!!
# ==============================================================================
def build_3d_box_links(L):
    # Box [0, L]^3 in 3D, all links inside [0, L]^3 (including boundary? Take ALL links of [0, L]^3!)
    # Each link has 4 spatial plaquettes in Z^3 (those outside box are pinned to 0) + 2 temporal bonds (pinned to 0 -> +2 on diag!)
    links = []
    lidx = {}
    for x in range(L + 1):
        for y in range(L + 1):
            for z in range(L + 1):
                for d in range(3):
                    c = [x, y, z]
                    if c[d] < L:
                        lidx[(x, y, z, d)] = len(links)
                        links.append((x, y, z, d))
    n = len(links)
    M0 = np.zeros((n, n))
    # Add 2 temporal bonds (pinned to 0) to every link:
    for i in range(n):
        M0[i, i] += 2.0
    # Add ALL spatial plaquettes in Z^3 that touch at least 1 link in `links`:
    # A plaquette is (x, y, z, d1, d2) with d1 < d2, containing 4 oriented links:
    # +(x,y,z,d1), +(x+e_d1, d2), -(x+e_d2, d1), -(x,y,z,d2)
    seen_p = set()
    for (x, y, z, d) in links:
        for d2 in range(3):
            if d2 == d: continue
            a, b = (d, d2) if d < d2 else (d2, d)
            for shift in (0, -1):
                base = [x, y, z]
                base[d2] += shift
                key = (base[0], base[1], base[2], a, b)
                if key in seen_p: continue
                seen_p.add(key)
                # Build incidence vector of this plaquette on `links`
                v = np.zeros(n)
                b0 = tuple(base)
                b1 = list(base); b1[a] += 1; b1 = tuple(b1)
                b2 = list(base); b2[b] += 1; b2 = tuple(b2)
                for lk, sgn in [((b0[0],b0[1],b0[2],a), +1.0),
                                ((b1[0],b1[1],b1[2],b), +1.0),
                                ((b2[0],b2[1],b2[2],a), -1.0),
                                ((b0[0],b0[1],b0[2],b), -1.0)]:
                    if lk in lidx:
                        v[lidx[lk]] += sgn
                M0 += np.outer(v, v)
    # Check diag == 6.0 everywhere!
    assert np.allclose(np.diag(M0), 6.0), f"diag mismatch: {set(np.diag(M0))}"
    return links, lidx, M0

def block_glauber_gap(M, blocks):
    n = M.shape[0]
    A = np.zeros((n, n))
    for B in blocks:
        B = list(B)
        Mbb = M[np.ix_(B, B)]
        inv_Mbb = np.linalg.inv(Mbb)
        A[np.ix_(B, B)] += inv_Mbb
    # Eigenvalues of A^{1/2} M A^{1/2} == eigenvalues of M^{1/2} A M^{1/2}
    wM, vM = np.linalg.eigh(M)
    M_half = vM @ np.diag(np.sqrt(np.maximum(wM, 0.0))) @ vM.T
    H = M_half @ A @ M_half
    ev = np.linalg.eigvalsh(H)
    return float(ev[0]), float(ev[-1])

print("\n[PART 21B] EXACT 3D 1-SLICE (PINNED t=+/-1) BLOCK-GLAUBER GAPS ON L=1 (C_3) & L=2 (3D Q_2):")
for L in (1, 2):
    links, lidx, M0 = build_3d_box_links(L)
    # Single-link blocks:
    b_1link = [[i] for i in range(len(links))]
    # C_3 cube blocks inside [0, L]^3:
    b_c3 = []
    for cx in range(L):
        for cy in range(L):
            for cz in range(L):
                cube = []
                for dx in (0, 1):
                    for dy in (0, 1):
                        for dz in (0, 1):
                            for d in range(3):
                                cc = [dx, dy, dz]
                                if cc[d] == 0:
                                    cube.append(lidx[(cx+dx, cy+dy, cz+dz, d)])
                b_c3.append(cube)
    print(f"\n  3D Box [0,{L}]^3 ({len(links)} links, {len(b_c3)} C_3 cubes):")
    print(f"    {'mass m':7s} | {'1-link gap':10s} | {'C_3-blk gap':11s} | {'C_3-blk max':11s}")
    for m in (0.00, 0.20, 0.37, 0.50, 0.95):
        M = M0 + (m * m) * np.eye(len(links))
        g1, _ = block_glauber_gap(M, b_1link)
        gc, mc = block_glauber_gap(M, b_c3)
        print(f"    {m:7.2f} | {g1:10.6f} | {gc:11.6f} | {mc:11.6f}")

# Now test 4D Temporal Gauge Q_1 (24 links) and Q_2 (spatial 2x2x2 x 2 time slices = 108 links) with H_4^{TG}-blocks!
def build_4d_tg_slab(Ls, Lt):
    # Box [0, Ls]^3 x {0, ..., Lt-1} in temporal gauge, outer boundary pinned to 0
    links = []; lidx = {}
    for t in range(Lt):
        for x in range(Ls + 1):
            for y in range(Ls + 1):
                for z in range(Ls + 1):
                    for d in range(3):
                        c = [x, y, z]
                        if c[d] < Ls:
                            lidx[(x, y, z, d, t)] = len(links)
                            links.append((x, y, z, d, t))
    n = len(links)
    M0 = np.zeros((n, n))
    # Spatial plaquettes in each time slice t:
    for t in range(Lt):
        seen_p = set()
        for (x, y, z, d, tt) in links:
            if tt != t: continue
            for d2 in range(3):
                if d2 == d: continue
                a, b = (d, d2) if d < d2 else (d2, d)
                for shift in (0, -1):
                    base = [x, y, z]; base[d2] += shift
                    key = (base[0], base[1], base[2], a, b)
                    if key in seen_p: continue
                    seen_p.add(key)
                    v = np.zeros(n)
                    b0 = tuple(base)
                    b1 = list(base); b1[a] += 1; b1 = tuple(b1)
                    b2 = list(base); b2[b] += 1; b2 = tuple(b2)
                    for lk, sgn in [((b0[0],b0[1],b0[2],a,t), +1.0),
                                    ((b1[0],b1[1],b1[2],b,t), +1.0),
                                    ((b2[0],b2[1],b2[2],a,t), -1.0),
                                    ((b0[0],b0[1],b0[2],b,t), -1.0)]:
                        if lk in lidx: v[lidx[lk]] += sgn
                    M0 += np.outer(v, v)
    # Temporal plaquettes (U_{e,t} - U_{e,t+1})^2:
    for (x, y, z, d, t) in links:
        i = lidx[(x, y, z, d, t)]
        # link to t+1:
        if t + 1 < Lt:
            j = lidx[(x, y, z, d, t + 1)]
            M0[i, i] += 1.0; M0[j, j] += 1.0; M0[i, j] -= 1.0; M0[j, i] -= 1.0
        else:
            M0[i, i] += 1.0  # pinned at t = Lt
        if t == 0:
            M0[i, i] += 1.0  # pinned at t = -1
    assert np.allclose(np.diag(M0), 6.0), f"diag mismatch: {set(np.diag(M0))}"
    return links, lidx, M0

print("\n  4D Temporal-Gauge 2-Slice Slab [0,2]^3 x {0,1} (108 links, 8 H_4^{TG} blocks):")
links4, lidx4, M04 = build_4d_tg_slab(2, 2)
b4_1link = [[i] for i in range(len(links4))]
b4_h4 = []
for cx in range(2):
    for cy in range(2):
        for cz in range(2):
            blk = []
            for t in (0, 1):
                for dx in (0, 1):
                    for dy in (0, 1):
                        for dz in (0, 1):
                            for d in range(3):
                                cc = [dx, dy, dz]
                                if cc[d] == 0:
                                    blk.append(lidx4[(cx+dx, cy+dy, cz+dz, d, t)])
            b4_h4.append(blk)
print(f"    {'mass m':7s} | {'1-link gap':10s} | {'H4-blk gap':10s} | {'H4-blk max':10s}")
for m in (0.00, 0.20, 0.37, 0.50, 0.95):
    guard(f"4d_tg_{m}")
    M = M04 + (m * m) * np.eye(len(links4))
    g1, _ = block_glauber_gap(M, b4_1link)
    gh, mh = block_glauber_gap(M, b4_h4)
    print(f"    {m:7.2f} | {g1:10.6f} | {gh:10.6f} | {mh:10.6f}")

# ==============================================================================
# PART 21C: EXACT 1-STEP REAL-AXIS 2x2 PLAQUETTE DECIMATION (2D & 3D CHARACTER RATIO): SU(2) vs U(1)
#   Compute the exact 2x2 plaquette expectation <chi_{1/2}(W_{2x2})/2> in 2D and on a 2x2x1 cell
#   Wait: even better, compute the EXACT 2-plaquette, 4-plaquette (2x2), and 6-plaquette (C_3)
#   character-contraction ratios u_j(beta)^4 and exact 1P-to-1P transfer matrix gap!
# ==============================================================================
print("\n[PART 21C] EXACT RATIO OF (4D SU(2) at beta) vs (4D U(1) at MATCHED u_1 = u_{1/2}(beta)):")
# For each beta_SU2 in [0.65, 2.40], find exact beta_U1 such that u_1^{U(1)}(beta_U1) == u_{1/2}^{SU(2)}(beta_SU2)!
# Then compare: (a) beta_U1 vs beta_c^{U(1)} = 1.011, (b) u_2/u_1^2 (2nd harmonic!), (c) C_3 weight w_cube!
print(f"  {'beta_SU2':8s} | {'u_1/2':7s} | {'beta_U1(eq)':11s} | {'U1<bc?':7s} | {'SU2 u_1':8s} | {'U1 u_2':8s} | {'SU2 w6_3D':9s} | {'U1 w6_3D':9s}")
print("  " + "-" * 86)
for bs in (0.65, 1.00, 1.50, 2.00, 2.10, 2.20, 2.30, 2.40):
    us = float(ive(2, bs) / ive(1, bs))
    # Binary search beta_U1 in [0, 5] with I_1(b)/I_0(b) == us:
    lo, hi = 0.0, 5.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if float(ive(1, mid) / ive(0, mid)) < us: lo = mid
        else: hi = mid
    bu = 0.5 * (lo + hi)
    u1_s = float(ive(3, bs) / ive(1, bs))
    u2_u = float(ive(2, bu) / ive(0, bu))
    w6_s = sum(((2*j+1)**2) * (float(ive(2*j+1, bs)/ive(1, bs))**6) for j in (0.5, 1.0, 1.5, 2.0))
    w6_u = 2.0 * sum((float(ive(q, bu)/ive(0, bu))**6) for q in (1, 2, 3, 4))
    print(f"  {bs:8.2f} | {us:7.5f} | {bu:11.5f} | {str(bu < 1.011):7s} | {u1_s:8.5f} | {u2_u:8.5f} | {w6_s:9.5f} | {w6_u:9.5f}")

print(f"\nPROBE 21 DONE in {time.time()-t0:.2f}s")
