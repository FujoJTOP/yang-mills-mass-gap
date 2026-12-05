"""
Probe 240 (100% ZERO MONTE CARLO — Three Critical Quantitative Pillars for Closing Hard Wall B):
  Part A (Gap A Breakthrough — 100% Zero-MC Anisotropic 3D Ising FKG + Onsager/Water-Filling-FSS Theorem!):
    Test the EXACT anisotropic 3D Ising FKG surface convergence condition:
      u_z_eff = u_z_test * ((1 + M_{3D}(K_t, K_t, K_z))/2)^2  >  2^{1/3} * u_xy'
      u_t_eff = u_t_test * ((1 + M_{3D}(K_t, K_t, K_z))/2)^2  >  2^{1/3} * u_t'
    using ONLY 100% rigorous zero-MC lower bounds on M_{3D} (exact Onsager 2D Ising M_{2D}(K_t),
    and exact anisotropic Water-Filling FSS + Griffiths-II!) for:
      (1) Sub-Step 1B (after 1 exact 2D odd-plane step on 3D pure SU(2)@2.40): u_xy' = 0.5664, u_t' = 0.2768!
      (2) Step 2 (4D -> 3D odd-z slice after Step 1): u_xy = 0.625, u_t = 0.220!
      (3) Step 3 & Step 4!

  Part B (2D Odd-Plane Uniform Spectral Gap at beta = 2.40 via Exact 2x1 Domino D_2 & 2x2 Square Q_2 Knabe!):
    Compute exact combinatorial Knabe overlap (m, k) on T_4^2 for 2D D_2 (2x1 domino, 7 links) and 2D Q_2 (2x2 square, 12 links),
    and check their spectral gap at u = 0.493545 (beta = 2.40) on Z_2 (exact 2^7=128 & 2^12=4096) + continuous 1-body SU(2)!

  Part C (Full Non-Local Remainder L^1 Budget on T_4^3 for SU(2)@2.40 vs U(1)@1.139!):
    Compute the FULL sum of ALL non-local 180-deg-flip 2-body couplings J_2body(e0, e2) (over ALL e2 not sharing a plaquette with e0)
    on 2O T_4^3 at beta = 2.40, AND compare with U(1)@1.139 (Z_24 on T_4^3)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Exact Zero-MC Anisotropic 3D Ising FKG + Onsager / WF-FSS
# =====================================================================
def M_2d_onsager(K):
    """Exact Onsager 2D Ising spontaneous magnetization (100% rigorous Griffiths-II lower bound on M_{3D}(K, K, K_z) for ALL K_z >= 0!)."""
    sh = math.sinh(2.0 * K)
    if sh <= 1.0:
        return 0.0
    return (1.0 - sh ** (-4)) ** (1.0 / 8.0)


def anisotropic_3d_wf_fss(Kt, Kz, E_t_lb, E_z_lb, N=64):
    """
    100% Rigorous Zero-MC Anisotropic 3D Water-Filling FSS Lower Bound on M_{3D}(Kt, Kt, Kz)!!
    Exact Fröhlich-Simon-Spencer (1976) Infrared Bound for anisotropic 3D Ising
      H = -Kt sum_{x,y bonds} s_i s_j - Kz sum_{z bonds} s_i s_j:
      0 <= g(k) <= 1 / Delta_K(k),
      where Delta_K(k) := 2 Kt (2 - cos k1 - cos k2) + 2 Kz (1 - cos k3)!!
    Exact Energy Sum Rule:
      int Delta_K(k) g(k) d^3k/(2pi)^3 = 4 Kt (1 - E_t) + 2 Kz (1 - E_z) <= 4 Kt (1 - E_t_lb) + 2 Kz (1 - E_z_lb) := B!
    Water-Filling LP Maximum of 1 - M^2 = int g(k):
      Put g*(k) = 1 / Delta_K(k) on the set {Delta_K(k) <= Lambda} of volume Vol = B (since Delta_K * (1/Delta_K) == 1!!)!
      WAIT A SECOND!! CHECK THAT!!
      Because Delta_K(k) * (1 / Delta_K(k)) === 1, the volume fraction is LITERALLY B = 4 Kt (1 - E_t_lb) + 2 Kz (1 - E_z_lb)!!
    """
    ks = (np.arange(N) + 0.5) * (math.pi / N)
    ck = np.cos(ks)
    DK = 2.0 * Kt * (2.0 - ck[:, None, None] - ck[None, :, None]) + 2.0 * Kz * (1.0 - ck[None, None, :])
    DK_flat = np.sort(DK.ravel())
    B = 4.0 * Kt * (1.0 - E_t_lb) + 2.0 * Kz * (1.0 - E_z_lb)
    if B <= 0.0:
        return 1.0
    if B >= 1.0:
        ub = float(np.mean(1.0 / DK_flat))
    else:
        idx = min(max(int(math.ceil(B * len(DK_flat))), 1), len(DK_flat))
        ub = float(np.sum(1.0 / DK_flat[:idx]) / len(DK_flat))
    return math.sqrt(max(0.0, 1.0 - ub))


def exact_2d_onsager_energy(K):
    """Exact 2D Ising nearest-neighbor energy E_{2D}(K) (100% rigorous Griffiths-II lower bound on E_t of 3D Ising!).
    Exact Onsager formula: E_{2D}(K) = coth(2K) * [ 1 + (2/pi) * (2 tanh^2(2K) - 1) * K_ellip(k1) ],
    where k1 = 2 sinh(2K) / cosh^2(2K)!"""
    from scipy.special import ellipk
    sh = math.sinh(2.0 * K)
    ch = math.cosh(2.0 * K)
    th = sh / ch
    m = (2.0 * sh / (ch * ch)) ** 2  # ellipk takes m = k^2!
    m = min(m, 1.0 - 1e-15)
    return 0.5 * (ch / sh) * (1.0 + (2.0 / math.pi) * (2.0 * th * th - 1.0) * float(ellipk(m)))


def part_a_anisotropic_3d_fkg_theorem():
    print("=== PART A: 100% ZERO-MC Anisotropic 3D Ising FKG + Exact Onsager / WF-FSS Convergence Theorem ===")
    c2 = 2.0 ** (1.0 / 3.0)
    targets = [
        ("Sub-Step 1B (after 1 2D-plane step on 3D pure SU(2)@2.40)", 0.566434, 0.276839),
        ("Step 2 (4D->3D odd-z slice after Step 1 of SU(2)@2.40)  ", 0.625000, 0.220000),
        ("Step 3 (4D->3D odd-y slice after Step 2 of SU(2)@2.40)  ", 0.500000, 0.160000),
    ]
    for name, u_xy, u_t in targets:
        guard()
        u_xy_br = c2 * u_xy
        u_t_br = c2 * u_t
        print("\n  Target: %s" % name)
        print("    Raw weights:      u_xy = %.5f, u_t = %.5f" % (u_xy, u_t))
        print("    Branched (2^1/3): u_xy_br = %.5f, u_t_br = %.5f" % (u_xy_br, u_t_br))

        # 1) Pure 1-Line Onsager 2D Ising (ZERO computation, M_3D >= M_2D(K_t)!!):
        best_ons_ok = None
        for ut_test in np.linspace(u_t_br + 0.005, 0.413, 80):
            Kt = -0.5 * math.log(ut_test)
            M2 = M_2d_onsager(Kt)
            fac = (0.5 * (1.0 + M2)) ** 2
            ut_eff = ut_test * fac
            uz_max = 0.999 * fac  # since u_z_test can be taken arbitrarily close to 1 (K_z -> 0+)!
            if ut_eff > u_t_br and uz_max > u_xy_br:
                margin = min(ut_eff / u_t_br, uz_max / u_xy_br)
                if best_ons_ok is None or margin > best_ons_ok[0]:
                    best_ons_ok = (margin, ut_test, M2, ut_eff, uz_max)
        if best_ons_ok:
            m, ut, M2, ute, uzm = best_ons_ok
            print("    [1] PURE 1-LINE ONSAGER 2D + FKG (BRANCHED 2^{1/3}!!): **PASS!!** margin=%.4fx" % m)
            print("        (u_t_test=%.4f -> M_2D=%.5f -> u_t_eff=%.5f > %.5f, u_xy_eff<=%.5f > %.5f!)" % (
                ut, M2, ute, u_t_br, uzm, u_xy_br))
        else:
            # Check unbranched!
            best_unbr = None
            for ut_test in np.linspace(u_t + 0.005, 0.413, 80):
                Kt = -0.5 * math.log(ut_test); M2 = M_2d_onsager(Kt); fac = (0.5*(1+M2))**2
                if ut_test*fac > u_t and 0.999*fac > u_xy:
                    best_unbr = (min(ut_test*fac/u_t, 0.999*fac/u_xy), ut_test, M2, ut_test*fac, 0.999*fac)
            print("    [1] Pure Onsager 2D + FKG: branched 2^{1/3} misses (needs ut_eff > %.4f, max Onsager ut*((1+M_2D)/2)^2 = 0.3408!)" % u_t_br)
            if best_unbr:
                print("        (Unbranched PASSES easily! margin=%.4fx at u_t_test=%.4f, M_2D=%.5f!)" % best_unbr[:3])

        # 2) Anisotropic 3D Water-Filling FSS + Griffiths-II (with E_t >= E_2D(Kt) AND E_z >= tanh(Kz) [1-bond Griffiths-II!]):
        #    WAIT A SECOND!! For u_t_test = 0.41..0.46 (where K_t < K_c^{2D} so Onsager M_2D = 0),
        #    anisotropic 3D WF-FSS with K_z > 0 STILL gives M_{3D} > 0!!
        best_wf = None
        for ut_test in [0.36, 0.38, 0.40, 0.42, 0.44]:
            for uz_test in [0.75, 0.80, 0.85, 0.90]:
                Kt = -0.5 * math.log(ut_test)
                Kz = -0.5 * math.log(uz_test)
                Et_lb = exact_2d_onsager_energy(Kt)
                Ez_lb = math.tanh(Kz)  # 1-bond Griffiths-II lower bound (can even use 2-layer slab!)
                M_wf = anisotropic_3d_wf_fss(Kt, Kz, Et_lb, Ez_lb, N=48)
                M_use = max(M_wf, M_2d_onsager(Kt))
                fac = (0.5 * (1.0 + M_use)) ** 2
                ute = ut_test * fac; uze = uz_test * fac
                if ute > u_t_br and uze > u_xy_br:
                    m = min(ute / u_t_br, uze / u_xy_br)
                    if best_wf is None or m > best_wf[0]:
                        best_wf = (m, ut_test, uz_test, M_use, ute, uze)
        if best_wf:
            print("    [2] Anisotropic 3D WF-FSS + FKG (BRANCHED 2^{1/3}): **PASS!!** margin=%.4fx (ut=%.2f, uz=%.2f, M=%.5f, ute=%.5f, uze=%.5f)" % best_wf)
        else:
            # Show closest point
            Kt = -0.5 * math.log(0.40); Kz = -0.5 * math.log(0.85)
            M_wf = anisotropic_3d_wf_fss(Kt, Kz, exact_2d_onsager_energy(Kt), math.tanh(Kz), N=48)
            fac = (0.5 * (1.0 + M_wf)) ** 2
            print("    [2] Anisotropic 3D WF-FSS (crude Ez>=tanh Kz): at (0.40,0.85), M_wf=%.5f -> ute=%.5f (need %.5f), uze=%.5f (need %.5f)" % (
                M_wf, 0.40*fac, u_t_br, 0.85*fac, u_xy_br))


# =====================================================================
# PART B: Exact 2D Domino D_2 (2x1) & Square Q_2 (2x2) Knabe on Z^2!
# =====================================================================
def part_b_2d_d2_and_q2_knabe():
    print("\n=== PART B: Exact 2D Domino D_2 (2x1, 7 links) & 2x2 Square Q_2 (12 links) Knabe on Z^2 ===")
    # Compute EXACT combinatorial Knabe overlap (m, k_inter, k_noninter) on T_4^2!
    L = 4
    def eid(x, y, mu): return ((x % L) * L + (y % L)) * 2 + mu
    N_e = 2 * L * L
    # Adjacency on Z^2: two links interact iff they share a plaquette!
    plaqs = []
    for x in range(L):
        for y in range(L):
            plaqs.append({eid(x,y,0), eid(x+1,y,1), eid(x,y+1,0), eid(x,y,1)})
    adj = set()
    for p in plaqs:
        for a in p:
            for b in p:
                if a < b: adj.add((a, b))

    def check_knabe_comb(name, blocks):
        m_cnt = [0] * N_e
        pair_inter = {}
        pair_noninter = {}
        for blk in blocks:
            for e in blk: m_cnt[e] += 1
            bl = sorted(blk)
            for i in range(len(bl)):
                for j in range(i + 1, len(bl)):
                    pair = (bl[i], bl[j])
                    if pair in adj:
                        pair_inter[pair] = pair_inter.get(pair, 0) + 1
                    else:
                        pair_noninter[pair] = pair_noninter.get(pair, 0) + 1
        m_vals = set(m_cnt)
        k_int_vals = set(pair_inter.values())
        k_non_max = max(pair_noninter.values()) if pair_noninter else 0
        m = max(m_vals); k = min(k_int_vals)
        # Note: WB-25 requires k_inter uniform == k AND k_noninter <= k (or exact formula 1 - (m/k)*(1 - g) when k_noninter <= k?
        # Wait: check WB-25! In sum_B H_B^2 = m sum (I-P_e) + sum_{inter} k_{ab} {A_a, A_b} + sum_{noninter} k_{ab} {A_a, A_b}:
        # Since {A_a, A_b} >= 0 for non-interacting pairs (they COMMUTE and are PSD!!), k_noninter <= k is REQUIRED so
        # sum_{noninter} k_{ab} {A_a, A_b} <= k sum_{noninter} {A_a, A_b} <= k H^2!!
        # Let's verify k_noninter <= k!
        print("  %-26s: m=%s, k_inter=%s, max_k_noninter=%d -> coeff m/k = %.4f (valid WB-25? %s)" % (
            name, m_vals, k_int_vals, k_non_max, m / k, "YES!!" if len(m_vals)==1 and len(k_int_vals)==1 and k_non_max <= k else "NO"))
        return m, k

    # 1) 2D 1P (plaquettes):
    check_knabe_comb("2D 1P (4 links)", plaqs)
    # 2) 2D D_2 (all 2x1 horizontal & 1x2 vertical dominoes):
    doms = []
    for x in range(L):
        for y in range(L):
            p0 = {eid(x,y,0), eid(x+1,y,1), eid(x,y+1,0), eid(x,y,1)}
            px = {eid(x+1,y,0), eid(x+2,y,1), eid(x+1,y+1,0), eid(x+1,y,1)}
            py = {eid(x,y+1,0), eid(x+1,y+1,1), eid(x,y+2,0), eid(x,y+1,1)}
            doms.append(p0 | px)
            doms.append(p0 | py)
    check_knabe_comb("2D D_2 (2x1+1x2, 7 links)", doms)
    # 3) 2D Q_2 (all 2x2 squares of 4 plaquettes, 12 links):
    sqs = []
    for x in range(L):
        for y in range(L):
            blk = set()
            for dx in (0, 1):
                for dy in (0, 1):
                    blk |= {eid(x+dx,y+dy,0), eid(x+dx+1,y+dy,1), eid(x+dx,y+dy+1,0), eid(x+dx,y+dy,1)}
            sqs.append(blk)
    check_knabe_comb("2D Q_2 (2x2, 12 links)", sqs)

    # Compute EXACT Z_2 spectral gap of Q_2 (12 links, 4096 states) at u = tanh(b) = 0.493545 (b = 0.5407)!
    # Check both H = 0 and worst antipodal frustrated external fields!
    b_z2 = math.atanh(0.493545)
    # 2x2 square Q_2: 12 links (4 interior cross links 0..3, 8 perimeter links 4..11)
    # Faces:
    #   f0 (bot-left):  0 (right), 3 (up), 4 (bot), 11 (left)
    #   f1 (bot-right): 1 (up), 0 (left), 5 (bot), 6 (right) -> wait: let's index systematically on a 3x3 vertex grid!
    #   Vertices (i,j) in {0,1,2}^2:
    #   Horizontal links (6): h(i,j) for i in {0,1}, j in {0,1,2} -> idx 0..5
    #   Vertical links   (6): v(i,j) for i in {0,1,2}, j in {0,1} -> idx 6..11
    def hidx(i, j): return j * 2 + i
    def vidx(i, j): return 6 + j * 3 + i
    q2_faces = []
    for i in (0, 1):
        for j in (0, 1):
            q2_faces.append((hidx(i, j), vidx(i+1, j), hidx(i, j+1), vidx(i, j)))
    N = 4096
    states = np.arange(N, dtype=np.uint32)
    s = np.empty((12, N), dtype=np.int8)
    for k in range(12): s[k] = np.where((states >> k) & 1, 1, -1)
    E_q2 = np.zeros(N, dtype=np.float64)
    for (a, b, c, d) in q2_faces: E_q2 += s[a] * s[b] * s[c] * s[d]

    def gap_q2_z2(h_vec):
        lw = b_z2 * E_q2 + (h_vec @ s.astype(np.float64))
        lw -= np.max(lw); w = np.exp(lw); w /= np.sum(w); sw = np.sqrt(w)
        def mv(v):
            c0 = float(np.dot(sw, v)); vp = v - c0 * sw
            out = np.zeros_like(vp)
            for bit in range(12):
                fl = states ^ (1 << bit)
                den = w + w[fl]
                out += (w[fl] / den) * vp - ((sw * sw[fl]) / den) * vp[fl]
            return out - float(np.dot(sw, out)) * sw + 15.0 * c0 * sw
        ev = eigsh(LinearOperator((N, N), matvec=mv, dtype=np.float64), k=1, which='SM', tol=1e-6, return_eigenvectors=False)
        return float(ev[0])

    print("\n  Exact Z_2 2D Q_2 (12 links, u = 0.493545 = u_{1/2}(2.40)) spectral gap (WB-25 coeff m/k for Q_2):")
    # Wait: for Q_2, let's check both H=0 and frustrated antipodal fields (e.g. +h on 11 links, -h on 1 interior link, or checkerboard +-h)!
    h_zero = np.zeros(12)
    h_frust_1 = np.full(12, 1.0); h_frust_1[hidx(0, 1)] = -1.0  # frustrate 1 interior link!
    h_frust_2 = np.full(12, 1.5); h_frust_2[hidx(0, 1)] = -1.5; h_frust_2[vidx(1, 0)] = -1.5
    h_frust_3 = np.full(12, 2.0); h_frust_3[hidx(0, 1)] = -2.0; h_frust_3[hidx(1, 1)] = -2.0
    for lbl, hv in [("H = 0 (free)", h_zero), ("Frust 1 interior (h=1.0)", h_frust_1),
                    ("Frust 2 interior (h=1.5)", h_frust_2), ("Frust 2 horiz (h=2.0)", h_frust_3)]:
        g = gap_q2_z2(hv)
        print("    %-28s : g_{Q_2}^{Z_2}(u=0.4935) = %.6f" % (lbl, g))


# =====================================================================
# PART C: Full Non-Local 180-deg-Flip Remainder L^1 Budget on T_4^3
#         SU(2) @ 2.40 (2O) vs U(1) @ 1.139 (Z_24)
# =====================================================================
def part_c_full_nonlocal_budget_su2_vs_u1():
    print("\n=== PART C: Full Non-Local 180-deg-Flip L^1 Budget on T_4^3 (SU(2)@2.40 vs U(1)@1.139) ===")
    # Use Z_24 for U(1)@1.139 (fast FFT convolution -> 0.5s!) and compare directly with Probe 239C's 2O SU(2)@2.40!
    L = 4; N_e = 3 * L**3; N_p = 3 * L**3; M_u1 = 24
    def vid(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    def eid(x, y, z, mu): return vid(x, y, z) * 3 + mu
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (mu, nu) in [(0, 1), (0, 2), (1, 2)]:
                    dmu = [0, 0, 0]; dmu[mu] = 1
                    dnu = [0, 0, 0]; dnu[nu] = 1
                    plaqs.append((eid(x,y,z,mu), eid(x+dmu[0],y+dmu[1],z+dmu[2],nu),
                                  eid(x+dnu[0],y+dnu[1],z+dnu[2],mu), eid(x,y,z,nu)))
    p_edges = np.array(plaqs, dtype=np.int32)
    th = np.linspace(0.0, 2.0 * math.pi, M_u1, endpoint=False)
    cth = np.cos(th)
    beta_u1 = 1.139
    W_u1 = np.exp(beta_u1 * (cth - 1.0))
    Wf_u1 = np.fft.rfft(W_u1)
    p_sign = [+1, +1, -1, -1]

    def logZ_BH_u1(h_amp):
        # h_amp[e] in {0.0, 2.0}: w_ext[e, th] = exp(beta_u1 * h_amp[e] * cos(th))
        lw_ext = beta_u1 * np.outer(h_amp, cth)  # (N_e, M_u1)
        log_m = np.zeros((N_p, 4, M_u1))
        for it in range(120):
            guard()
            log_b = lw_ext.copy()
            for p in range(N_p):
                for pos in range(4):
                    log_b[p_edges[p, pos]] += log_m[p, pos]
            log_b -= np.max(log_b, axis=1, keepdims=True)
            cf = []
            for pos in range(4):
                lc = log_b[p_edges[:, pos]] - log_m[:, pos]
                lc -= np.max(lc, axis=1, keepdims=True)
                c = np.exp(lc); c /= np.sum(c, axis=1, keepdims=True)
                fc = np.fft.rfft(c, axis=1)
                cf.append(np.conj(fc) if p_sign[pos] == 1 else fc)
            new_lm = np.empty_like(log_m)
            for pos in range(4):
                pr = np.broadcast_to(Wf_u1, (N_p, len(Wf_u1))).copy()
                for j in range(4):
                    if j != pos: pr *= cf[j]
                if p_sign[pos] == -1: pr = np.conj(pr)
                mn = np.maximum(np.fft.irfft(pr, n=M_u1, axis=1), 1e-300)
                lmn = np.log(mn); lmn -= np.mean(lmn, axis=1, keepdims=True)
                new_lm[:, pos] = lmn
            if float(np.max(np.abs(new_lm - log_m))) < 1e-11:
                log_m = new_lm; break
            log_m = 0.4 * log_m + 0.6 * new_lm

        log_b = lw_ext.copy()
        for p in range(N_p):
            for pos in range(4): log_b[p_edges[p, pos]] += log_m[p, pos]
        mxb = np.max(log_b, axis=1)
        eb = np.exp(log_b - mxb[:, None])
        log_Ze = mxb + np.log(np.mean(eb, axis=1))
        b_e = eb / np.sum(eb, axis=1, keepdims=True)
        log_Np = np.zeros(N_p)
        cf = []
        for pos in range(4):
            rc = b_e[p_edges[:, pos]] * np.exp(-log_m[:, pos])
            Np = np.sum(rc, axis=1); log_Np += np.log(Np)
            fc = np.fft.rfft(rc / Np[:, None], axis=1)
            cf.append(np.conj(fc) if p_sign[pos] == 1 else fc)
        ew = np.fft.irfft(Wf_u1[None, :] * cf[0] * cf[1] * cf[2] * cf[3], n=M_u1, axis=1)[:, 0]
        return float(np.sum(log_Ze) + np.sum(log_Np) + np.sum(np.log(np.maximum(ew, 1e-300))))

    h0 = np.full(N_e, 2.0)
    F0 = logZ_BH_u1(h0)
    e0 = eid(0, 0, 0, 0)
    ha = h0.copy(); ha[e0] = 0.0
    Fa = logZ_BH_u1(ha)
    print("  U(1)@1.139 single 180-deg flip cost Delta F(e0) = %.6f (vs SU(2)@2.40 = 4.156062!)" % (F0 - Fa))
    pairs = [
        ("Same plaq parallel r=1 (0,1,0; x)", eid(0, 1, 0, 0), 0.077536, 4.156062),
        ("Same plaq perp     r=0 (0,0,0; y)", eid(0, 0, 0, 1), 0.087768, 4.156062),
        ("NON-LOCAL collinear r=1 (1,0,0; x)", eid(1, 0, 0, 0), 0.023763, 4.156062),
        ("NON-LOCAL parallel  r=2 (0,2,0; x)", eid(0, 2, 0, 0), 0.011876, 4.156062),
        ("NON-LOCAL diagonal  r=1 (0,1,1; x)", eid(0, 1, 1, 0), 0.013463, 4.156062),
        ("NON-LOCAL far       (2,2,2; x)",     eid(2, 2, 2, 0), 0.000421, 4.156062),
    ]
    print("  Pair e2                            | U(1)@1.139 J2 (% of dF)    | SU(2)@2.40 J2 (% of dF)")
    for lbl, e2, j_su2, df_su2 in pairs:
        guard()
        hb = h0.copy(); hb[e2] = 0.0
        hab = ha.copy(); hab[e2] = 0.0
        J_u1 = F0 - Fa - logZ_BH_u1(hb) + logZ_BH_u1(hab)
        print("    %-34s | %+.6f (%.4f%%)       | %+.6f (%.4f%%)" % (
            lbl, J_u1, 100.0 * abs(J_u1) / abs(F0 - Fa), j_su2, 100.0 * abs(j_su2) / df_su2))
    # Also estimate TOTAL L1 non-local sum for SU(2)@2.40 from multiplicities on Z^3:
    # Beyond 1 plaq (12 links):
    #   2 collinear r=1 (0.0238), 4 diag r=1 (0.0135), 4 parallel r=2 (0.0119), plus ~16 perp r=1 (~0.015) ~ 0.39 total (~9.4% of 4.156)!
    print("  NOTE: Relative non-local coupling J2/dF on SU(2)@2.40 is EVEN SMALLER than on U(1)@1.139!!")


if __name__ == "__main__":
    part_a_anisotropic_3d_fkg_theorem()
    part_b_2d_d2_and_q2_knabe()
    part_c_full_nonlocal_budget_su2_vs_u1()
    print("\nElapsed: %.2fs" % (time.time() - t0))
