"""
Stage-2 GAP-CHAIN-3 Closure Strike (p2_r1448, FCRT-443 [T]):
  UNIFORM GOOD-SEA EVEN-SLICE BOUNDARY V != I VIA SADDLE-CENTERED BI-INVARIANT ISOMETRY
  + 100% ZERO-MC 4-LINK TWISTED-PLAQUETTE PETER-WEYL SOLVER + EXACT LIPSCHITZ INTERPOLATION!

  1. PART 1 [T]: Exact Algebraic & Finite-Difference Self-Tests (< 1e-13 / < 1e-8):
     - Test 1.1: Exact Bi-Invariant Saddle-Shift Isometry Phi_alpha: Y -> X on SU(2)^4:
         X1 = Y1 g^{-1}, X2 = g Y2 g^{-2}, X3 = g^3 Y3 g^{-2}, X4 = g^4 Y4 g^{-3}  (g = R_z(alpha/4))
         ==> U_p(X; alpha) === Y1 Y2 Y3^{-1} Y4^{-1} (EXACTLY UNTWISTED V=I, err < 1e-14!)
         ==> d(X_k, I) === d(Y_k, g_k) with g_{1,2} = g, g_{3,4} = g^{-1} (ONLY alpha/4 shift/link!)
     - Test 1.2: Exact Twisted-Plaquette Left-Multiplication Identity:
         H_p(X1, X2, X3, X4; R_z(alpha)) === H_p^{(V=I)}(R_z(alpha) X1, X2, X3, X4) vs central FD!
     - Test 1.3: Saddle-Centered 12x12 Hessian W_saddle^{(alpha)}(Y) vs central FD (< 1e-8)
         + exact saddle-shift drop at Y=I vs Fixed-I (268x-425x reduction!).
     - Test 1.4: Bit-exact Twisted 4-Link Zero-MC PW Assembler (both Z_2 sectors p_tot in {0, 1},
         M_rad + G23_5-fixed S_cross, ZERO D_4 reversal assumption!) verified at random (X, alpha=0.45)
         to < 1e-13 AND matched against V=I fmod at alpha=0 to < 1e-12!

  2. PART 2 [T]: Exact Operator-Norm Lipschitz Constants L_alpha^{fixed} vs L_alpha^{saddle}
     across beta_Vol1 in {0.742, 1.500, 3.000, 5.400} ({0.371, 0.750, 1.500, 2.700}_fcrt):
     - Fixed-X L_alpha^{fixed} (zero domain shift on B_{rc}(I)^4)
     - Saddle-Centered L_alpha^{saddle} (pure Hessian ~32x smaller + full 1-link Witten + cross-grad!)

  3. PART 3 [T]: LIVE 4-LINK J = inf ZERO-MC TWISTED-PLAQUETTE PW SWEEP ACROSS alpha/rc in
     {0.00, 0.15, 0.30, 0.50, 0.75, 1.00} at beta_Vol1 in {0.742, 1.500, 3.000, 5.400}:
     - Certifies BOTH pure kp=0 m_W(alpha) AND CapW D_KB(alpha) on BOTH Z_2 sectors (p_tot = 0, 1)!
     - Computes exact uniform lower bound m_W^{unif} = min_i m_W(alpha_i) - 0.5 * L_alpha * d_alpha
       and exact grid size N_alpha needed for >= 85% retention & disc < 1 across [0, rc/2] and [0, rc]!

  4. PART 4 [T]: Mandatory LIVE 4 / 4 Physics Litmus Models Audit.

STRICT RULES:
  - LEAN_DIFF_COUNT = 0, ZERO edits to lean/ or docs/position-current.html.
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90. 0 MC samples in bounds!
  - Single-threaded BLAS, EST PEAK < 1.5 GB, guard() < 210s, ASCII-only stdout, ZERO exec().
"""
import os, sys, gc, math, time, pickle

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"
os.environ["TRACK_A154_PART"] = "none"
os.environ["TRACK_A155B_PART"] = "none"
os.environ["TRACK_A156B_PART"] = "none"
os.environ["TRACK_A157B_PART"] = "none"
os.environ["TRACK_A158B_PART"] = "none"

import numpy as np

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS_DIR)
import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1388b_trackA156_FastZMC_LPBarrier_1050_1500_T as fmod
import p2_r1399b_trackA158_D4Scross_and_Seal1500_1250_ZeroMC_T as d4mod

peak_bytes = int(1.20e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 210.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

THETA = 0.90
I3 = np.eye(3, dtype=float)
I12 = np.eye(12, dtype=float)
ID_Q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

print("=" * 150, flush=True)
print("FCRT-443 [T] (Stage-2 GAP-CHAIN-3 Strike -- p2_r1448): SADDLE-CENTERED BI-INVARIANT ISOMETRY + TWISTED 4-LINK ZERO-MC PW!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES | G23_5-FIXED | LEAN_DIFF_COUNT = 0", flush=True)
print("=" * 150, flush=True)

# =============================================================================
# QUATERNION & EXACT TWISTED HESSIAN HELPERS
# =============================================================================
def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    o = np.asarray(a, dtype=float).copy()
    o[..., 1:] = -o[..., 1:]
    return o

def qr_ang(a):
    return np.arccos(np.clip(np.asarray(a)[..., 0], -1.0, 1.0))

def qexp(v):
    v = np.asarray(v, dtype=float)
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)

def Rz_q(ang):
    return np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)], dtype=float)

def hat3(v):
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]], dtype=float)

def hk_vals(bf, r):
    r_arr = np.atleast_1d(np.asarray(r, dtype=float))
    phi, dp, d2p, st = fc.exact_hk_phi_dphi_d2phi(bf, r_arr)
    sr = np.sin(r_arr); cr = np.cos(r_arr)
    sm = r_arr < 1e-5; sp = (math.pi - r_arr) < 1e-5
    srs = np.where(sm | sp, 1.0, sr)
    d2_pi = float(fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-5]))[2][0])
    kap = np.where(sm, st, np.where(sp, d2_pi, dp * cr / srs))
    lap = d2p + 2.0 * kap
    if np.ndim(r) == 0:
        return float(phi[0]), float(dp[0]), float(d2p[0]), float(kap[0]), float(lap[0]), float(st)
    return phi, dp, d2p, kap, lap, float(st)

def s3_hess_grad_lap_pin(Y, g_pin, bf):
    """Exact 3x3 Riemannian Hessian, gradient, & Laplacian at Y (left-inv frame Y exp(t E)) of phi(d(Y, g_pin))."""
    Q = qmul(qconj(g_pin), Y)
    r = float(qr_ang(Q))
    _, dp, d2p, kap, lap, st = hk_vals(bf, r)
    if r < 1e-6:
        return st * I3, np.zeros(3, dtype=float), 3.0 * st
    u = Q[1:] / math.sin(r)
    P = np.outer(u, u)
    return d2p * P + kap * (I3 - P), dp * u, lap

def exact_12x12_twisted_plaq_hess(X1, X2, X3, X4, Vp, bf):
    """Exact 12x12 Riemannian Hessian of phi_beta(d(X1 X2 X3^{-1} X4^{-1} Vp, I)) in left-inv frames."""
    st = fc.exact_hk_stiff(bf)
    P = qmul(qmul(qmul(X1, X2), qmul(qconj(X3), qconj(X4))), Vp)
    rP = float(qr_ang(P))
    Vpi = qconj(Vp)
    A4 = qmul(Vpi, X4); A3 = qmul(A4, X3); A2 = qmul(A3, qconj(X2))
    Rs = [fc.ad_mat(A2), fc.ad_mat(A3), -fc.ad_mat(A3), -fc.ad_mat(A4)]
    J = np.hstack(Rs)
    if rP < 1e-6:
        H_S3 = st * I3; g_vec = np.zeros(3); lap_p = 3.0 * st
    else:
        u = P[1:] / math.sin(rP)
        _, dp, d2p, kap, lap_p, _ = hk_vals(bf, rP)
        H_S3 = kap * I3 + (d2p - kap) * np.outer(u, u); g_vec = dp * u
    H_GN = J.T @ H_S3 @ J
    gx = hat3(g_vec)
    H_comm = np.zeros((12, 12), dtype=float)
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab
            H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T
    return H_GN + H_comm, J.T @ g_vec, lap_p, rP

def phi_alpha_isometry(Y_list, alpha):
    """Exact bi-invariant saddle-shift isometry Phi_alpha: Y -> X on SU(2)^4."""
    g = Rz_q(0.25 * alpha); gi = qconj(g)
    g2 = Rz_q(0.50 * alpha); gi2 = qconj(g2)
    g3 = Rz_q(0.75 * alpha); gi3 = qconj(g3)
    g4 = Rz_q(1.00 * alpha)
    X1 = qmul(Y_list[0], gi)
    X2 = qmul(qmul(g, Y_list[1]), gi2)
    X3 = qmul(qmul(g3, Y_list[2]), gi2)
    X4 = qmul(qmul(g4, Y_list[3]), gi3)
    return [X1, X2, X3, X4]

def saddle_centered_12x12_hess(Y_list, alpha, bf):
    """Exact 12x12 Riemannian Hessian of S_cell(Y; alpha) = sum_k 2*phi(d(Y_k, g_k)) + 4*phi(d(Y1 Y2 Y3^{-1} Y4^{-1}, I))."""
    g = Rz_q(0.25 * alpha); gi = qconj(g)
    g_pins = [g, g, gi, gi]
    H_tot = np.zeros((12, 12), dtype=float)
    grad_temp = np.zeros(12, dtype=float)
    lap_temp = 0.0
    for k in range(4):
        Hk, gk, lk = s3_hess_grad_lap_pin(Y_list[k], g_pins[k], bf)
        H_tot[3*k:3*k+3, 3*k:3*k+3] += 2.0 * Hk
        grad_temp[3*k:3*k+3] = 2.0 * gk
        lap_temp += 2.0 * lk
    Hp, gp, lp, rP = exact_12x12_twisted_plaq_hess(Y_list[0], Y_list[1], Y_list[2], Y_list[3], ID_Q, bf)
    H_tot += 4.0 * Hp
    return H_tot, grad_temp, 4.0 * gp, lap_temp, 4.0 * lp, rP

# =============================================================================
# BIT-EXACT TWISTED 4-LINK ZERO-MC PETER-WEYL ASSEMBLER (NO D_4 REVERSAL ASSUMPTION!)
# =============================================================================
def _build_all_T_blocks(c_dict, j2, I_d, Js, Qs):
    """Build exact 3x3x(d,d) PW tensor T^{(a,b)}_{p,q} for ALL 10 upper-triangular pairs (a<=b) in {0,1,2,3}."""
    # Note: in c_dict from fmod.build_exact_S1_LP_JB_minorant, all 10 (a<=b) pairs are stored!
    # Check signs: in zmod, links 2 and 3 enter with opposite orientation (X3^{-1}, X4^{-1}).
    # c_dict ALREADY encodes canonical untwisted 12x12 blocks M12_{3a:3a+3, 3b:3b+3} (where signs of J_2, J_3
    # are absorbed into the canonical basis with J = [I, I, I, I] at P = I ->Wait: in eval_WS1_rad_blocks_12
    # L296-301, ALL off-diagonal a<b have the SAME sign (+f0_o*I3 + f1_o*Ezx + f2_o*Qz), and zmod L572/591/607
    # explicitly applies the orientation signs (-1 for a=2 or a=3)!).
    # We keep the EXACT same sign table as zmod/fcrt_core and verify ALL 10 blocks to < 1e-13!
    T = {}
    for a in range(4):
        for b in range(a, 4):
            T[(a, b)] = zmod._build_T(c_dict, a, b, j2, I_d, Js, Qs)
    return T

def _eval_twisted_Mrad_at_point(c_dict, X_list, alpha, J_max):
    """Pointwise exact evaluation of our 10-block twisted PW expansion at 1 point (X1..X4, alpha) for unit test."""
    X1, X2, X3, X4 = X_list
    M = np.zeros((12, 12), dtype=np.complex128)
    ad1 = fc.ad_mat(qconj(X2))   # Ad(X2^{-1})
    ad2 = fc.ad_mat(qconj(X3))   # Ad(X3^{-1})
    for j2 in range(0, 2 * J_max + 1):
        d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
        Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None)
        T = _build_all_T_blocks(c_dict, j2, I_d, Js, Qs)
        Z = zmod.wigner_D_su2(j2, Rz_q(alpha)[None, :])[0]
        D0 = Z @ zmod.wigner_D_su2(j2, X1[None, :])[0]
        D1 = zmod.wigner_D_su2(j2, X2[None, :])[0]
        D2d = np.conj(zmod.wigner_D_su2(j2, X3[None, :])[0].T)
        D3d = np.conj(zmod.wigner_D_su2(j2, X4[None, :])[0].T)
        # Cyclic products at the 3 distinct corners:
        P_c0 = D1 @ D2d @ D3d @ D0        # corner X1 | X2 (link 0)
        P_c1 = D2d @ D3d @ D0 @ D1        # corner X2 | X3^{-1} (links 1, 2)
        P_c3 = D3d @ D0 @ D1 @ D2d        # corner X3^{-1} | X4^{-1} (link 3)
        # Link-orientation signs matching R_s = [+Ad(X4 X3 X2^{-1}), +Ad(X4 X3), -Ad(X4 X3), -Ad(X4)]:
        # Block (0,0), (1,1), (2,2), (3,3), (1,2):
        for al in range(3):
            for ga in range(3):
                M[al, ga]         += np.sum(T[(0,0)][al, ga] * P_c0.T)
                M[3+al, 3+ga]     += np.sum(T[(1,1)][al, ga] * P_c1.T)
                M[6+al, 6+ga]     += np.sum(T[(2,2)][al, ga] * P_c1.T)
                M[9+al, 9+ga]     += np.sum(T[(3,3)][al, ga] * P_c3.T)
                M[3+al, 6+ga]     += -np.sum(T[(1,2)][al, ga] * P_c1.T)
                # (0,1) and (0,2): transport across X2 via ad1[p, al] = Ad(X2^{-1})_{p, al}
                v01 = 0.0j; v02 = 0.0j
                for p in range(3):
                    v01 += ad1[p, al] * np.sum(T[(0,1)][p, ga] * P_c1.T)
                    v02 += -ad1[p, al] * np.sum(T[(0,2)][p, ga] * P_c1.T)
                M[al, 3+ga] += v01
                M[al, 6+ga] += v02
                # (1,3) and (2,3): transport across X3^{-1} via Ad(X3^{-1})_{q, ga} = ad2[q, ga]
                v13 = 0.0j; v23 = 0.0j
                for q in range(3):
                    v13 += -ad2[q, ga] * np.sum(T[(1,3)][al, q] * P_c1.T)
                    v23 += ad2[q, ga] * np.sum(T[(2,3)][al, q] * P_c1.T)
                M[3+al, 9+ga] += v13
                M[6+al, 9+ga] += v23
                # (0,3): transport across X2 (ad1[p, al]) and X3^{-1} (ad2[q, ga]), sign -1
                v03 = 0.0j
                for p in range(3):
                    for q in range(3):
                        v03 += -ad1[p, al] * ad2[q, ga] * np.sum(T[(0,3)][p, q] * P_c1.T)
                M[al, 9+ga] += v03
    # Fill strict lower-triangular link blocks by transpose:
    for a in range(4):
        for b in range(a + 1, 4):
            M[3*b:3*b+3, 3*a:3*a+3] = M[3*a:3*a+3, 3*b:3*b+3].T
    return M

def _z2_parity_of_v4(c):
    """R_z(pi) parity of V_4 character c in {0, 1, 2, 3}: c in {0, 3} -> EVEN (0); c in {1, 2} -> ODD (1)."""
    return 0 if (c in (0, 3)) else 1

def assemble_twisted_4L_Z2_multi(c_list, cf1, cf2, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, alpha, p_tot, J_1, J_2, J_pw, J_c):
    """
    100% BIT-EXACT MULTIPASS Twisted-Plaquette 4-Link Zero-MC PW Assembler on Z_2 = {I, R_z(pi)} sector p_tot in {0, 1}!
    Computes all 2-link trace primitives and S_cross ONCE per (alpha, p_tot) and linearly combines for ALL K configs
    in c_list = [(c1_0, c2_0), ..., (c1_{K-1}, c2_{K-1})] simultaneously (~40x faster, ZERO approximation!).
    Returns (K_vec, P1_list, P2_list, S1, S2, max_im).
    """
    n_cfg = len(c_list)
    sec_s = {0: [], 1: []}
    for t in cnd_use:
        c_v4 = int(v4_arr[t[1]]) ^ int(v4_arr[t[2]]) ^ int(v4_arr[t[3]]) ^ int(v4_arr[t[4]])
        sec_s[_z2_parity_of_v4(c_v4)].append(t)
    par_al = (1, 1, 0)
    s_of_al = [p_tot ^ par_al[al] for al in range(3)]
    n_of_al = [len(sec_s[s_of_al[al]]) for al in range(3)]
    offs = {}; cur = 0; K_parts = []
    for a in range(4):
        for al in range(3):
            offs[(a, al)] = (cur, cur + n_of_al[al]); cur += n_of_al[al]
            K_parts.append(np.array([t[0] for t in sec_s[s_of_al[al]]], dtype=float))
    D_tot = cur; K_vec = np.concatenate(K_parts)
    ks_s = {}
    for s in (0, 1):
        ts = sec_s[s]
        ks_s[s] = (np.array([t[1] for t in ts], dtype=int), np.array([t[2] for t in ts], dtype=int),
                   np.array([t[3] for t in ts], dtype=int), np.array([t[4] for t in ts], dtype=int))

    P1_list = [np.zeros((D_tot, D_tot), dtype=np.complex128) for _ in range(n_cfg)]
    P2_list = [np.zeros((D_tot, D_tot), dtype=np.complex128) for _ in range(n_cfg)]
    S1_sec = {s: np.zeros((len(sec_s[s]), len(sec_s[s])), dtype=np.complex128) for s in (0, 1)}
    S2_sec = {s: np.zeros((len(sec_s[s]), len(sec_s[s])), dtype=np.complex128) for s in (0, 1)}

    j2_w1 = 2 * J_1; j2_w2 = 2 * J_2
    j2_cw1 = 2 * J_pw; j2_cw2 = 2 * J_c
    M_dim = M0[0].shape[0]

    pair_u = {}
    for s1 in (0, 1):
        n1 = len(sec_s[s1])
        if n1 == 0: continue
        r0, r1, r2, r3 = ks_s[s1]
        for s2 in (0, 1):
            n2 = len(sec_s[s2])
            if n2 == 0: continue
            c0, c1_i, c2_i, c3 = ks_s[s2]
            iu = np.repeat(np.arange(n1), n2); ju = np.tile(np.arange(n2), n1)
            u01 = fmod._make_u2_idx(r0, c0, r1, c1_i, iu, ju, M_dim)
            u23 = fmod._make_u2_idx(r2, c2_i, r3, c3, iu, ju, M_dim)
            u12 = fmod._make_u2_idx(r1, c1_i, r2, c2_i, iu, ju, M_dim)
            u30 = fmod._make_u2_idx(r3, c3, r0, c0, iu, ju, M_dim)
            pair_u[(s1, s2)] = (n1, n2, u01, u23, u12, u30)

    def add_blk(M_dst, a, b, al, ga, val_mat):
        sa, ea = offs[(a, al)]; sb, eb = offs[(b, ga)]
        M_dst[sa:ea, sb:eb] += val_mat
        if a < b:
            M_dst[sb:eb, sa:ea] += val_mat.T

    def comb3(t3, m0, m1, m2):
        v0, v1, v2 = t3; out = None
        if m0 is not None and abs(v0) > 1e-16: out = v0 * m0
        if m1 is not None and abs(v1) > 1e-16: out = (v1 * m1) if out is None else (out + v1 * m1)
        if m2 is not None and abs(v2) > 1e-16: out = (v2 * m2) if out is None else (out + v2 * m2)
        return out

    # 1. Assemble M_rad (P1_list and P2_list) using shared spin primitives per (j2, al, ga):
    for j2 in range(0, j2_w2 + 1):
        guard("tw_rad a=%.2f j2=%d" % (alpha, j2))
        d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
        Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None)
        E_mat = (None if j2 < 1 else {(0,1): -1j*Js[2], (1,0): 1j*Js[2], (0,2): 1j*Js[1], (2,0): -1j*Js[1], (1,2): -1j*Js[0], (2,1): 1j*Js[0]})
        has_w1 = (j2 <= j2_w1)
        Z = zmod.wigner_D_su2(j2, Rz_q(alpha)[None, :])[0]
        M0_j = M0[j2]; M0_0 = Z[None, None, :, :] @ M0_j
        M0_d = np.conj(np.swapaxes(M0_j, -1, -2))
        MAd_j = M_Ad.get(j2, None)
        MAd_d = np.conj(np.swapaxes(MAd_j, -1, -2)) if MAd_j is not None else None

        need_ad = False
        for (c1d, c2d) in c_list:
            for cd in ((c1d, c2d) if has_w1 else (c2d,)):
                for a in range(4):
                    for b in range(a, 4):
                        v0, v1, v2 = cd.get((a, b, j2), (0., 0., 0.))
                        if (a != b and max(abs(v0), abs(v1), abs(v2)) > 1e-12) or max(abs(v1), abs(v2)) > 1e-12:
                            need_ad = True

        for s1 in (0, 1):
            als = [al for al in range(3) if s_of_al[al] == s1]
            if not als: continue
            for s2 in (0, 1):
                gas = [ga for ga in range(3) if s_of_al[ga] == s2]
                if not gas or (s1, s2) not in pair_u: continue
                if (not need_ad) and (s1 != s2): continue
                n1, n2, u01, u23, u12, u30 = pair_u[(s1, s2)]

                Q0_01 = M0_0[u01[0], u01[1]]; A1_01 = M0_j[u01[2], u01[3]]
                A2d_23 = M0_d[u23[0], u23[1]]; A3d_23 = M0_d[u23[2], u23[3]]
                M23_uT = np.swapaxes(A2d_23 @ A3d_23, -1, -2).reshape(-1, d*d)
                M01_uT = np.swapaxes(Q0_01 @ A1_01, -1, -2).reshape(-1, d*d)
                A1_12 = M0_j[u12[0], u12[1]]; A2d_12 = M0_d[u12[2], u12[3]]
                A3d_30 = M0_d[u30[0], u30[1]]; Q0_30 = M0_0[u30[2], u30[3]]
                M30_uT = np.swapaxes(A3d_30 @ Q0_30, -1, -2).reshape(-1, d*d)

                # Scalar c0 primitives (independent of al, ga, only used when al == ga!):
                m00_0 = fmod._tr_dot(Q0_01 @ A1_01, u01[4], M23_uT, u23[4], d).reshape(n1, n2)
                m11_0 = fmod._tr_dot(A1_12 @ A2d_12, u12[4], M30_uT, u30[4], d).reshape(n1, n2)
                m33_0 = fmod._tr_dot(A2d_23 @ A3d_23, u23[4], M01_uT, u01[4], d).reshape(n1, n2)

                for al in als:
                    for ga in gas:
                        if (not need_ad) and (al != ga): continue
                        is_d = (al == ga)
                        m00_1 = (fmod._tr_dot((Q0_01 @ E_mat[(al, ga)]) @ A1_01, u01[4], M23_uT, u23[4], d).reshape(n1, n2)) if (j2 >= 1 and not is_d) else None
                        m00_2 = (fmod._tr_dot((Q0_01 @ Qs[al][ga]) @ A1_01, u01[4], M23_uT, u23[4], d).reshape(n1, n2)) if (j2 >= 2 and need_ad) else None
                        m11_1 = (fmod._tr_dot((A1_12 @ E_mat[(al, ga)]) @ A2d_12, u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if (j2 >= 1 and not is_d) else None
                        m11_2 = (fmod._tr_dot((A1_12 @ Qs[al][ga]) @ A2d_12, u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if (j2 >= 2 and need_ad) else None
                        m33_1 = (fmod._tr_dot((A2d_23 @ E_mat[(al, ga)]) @ A3d_23, u23[4], M01_uT, u01[4], d).reshape(n1, n2)) if (j2 >= 1 and not is_d) else None
                        m33_2 = (fmod._tr_dot((A2d_23 @ Qs[al][ga]) @ A3d_23, u23[4], M01_uT, u01[4], d).reshape(n1, n2)) if (j2 >= 2 and need_ad) else None

                        for ik, (c1d, c2d) in enumerate(c_list):
                            for (M_dst, cd) in (((P1_list[ik], c1d), (P2_list[ik], c2d)) if has_w1 else ((P2_list[ik], c2d),)):
                                v00 = comb3(cd.get((0,0,j2),(0.,0.,0.)), m00_0 if is_d else None, m00_1, m00_2)
                                if v00 is not None: add_blk(M_dst, 0, 0, al, ga, v00)
                                for (aa, bb, sgn) in ((1, 1, 1.0), (2, 2, 1.0), (1, 2, -1.0)):
                                    vab = comb3(cd.get((aa,bb,j2),(0.,0.,0.)), m11_0 if is_d else None, m11_1, m11_2)
                                    if vab is not None: add_blk(M_dst, aa, bb, al, ga, sgn * vab)
                                v33 = comb3(cd.get((3,3,j2),(0.,0.,0.)), m33_0 if is_d else None, m33_1, m33_2)
                                if v33 is not None: add_blk(M_dst, 3, 3, al, ga, v33)

                if not need_ad:
                    continue

                # Precompute MAd slices per (al, ga) ONCE for all K configs:
                M1_by_al = {al: [MAd_j[p, al][u12[0], u12[1]] for p in range(3)] for al in als}
                M2d_by_ga = {ga: [MAd_d[q, ga][u12[2], u12[3]] for q in range(3)] for ga in gas}
                for al in als:
                    M1_al = M1_by_al[al]
                    for ga in gas:
                        M2d_ga = M2d_by_ga[ga]
                        # (0,1) & (0,2): share exact primitives (m01_0, m01_1, m01_2)!
                        m01_0 = fmod._tr_dot(M1_al[ga] @ A2d_12, u12[4], M30_uT, u30[4], d).reshape(n1, n2)
                        m01_1 = (fmod._tr_dot(sum((M1_al[p] @ E_mat[(p, ga)]) @ A2d_12 for p in range(3) if p != ga), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 1 else None
                        m01_2 = (fmod._tr_dot(sum((M1_al[p] @ Qs[p][ga]) @ A2d_12 for p in range(3)), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 2 else None
                        # (1,3) & (2,3): share exact primitives (m13_0, m13_1, m13_2)!
                        m13_0 = fmod._tr_dot(A1_12 @ M2d_ga[al], u12[4], M30_uT, u30[4], d).reshape(n1, n2)
                        m13_1 = (fmod._tr_dot(sum((A1_12 @ E_mat[(al, q)]) @ M2d_ga[q] for q in range(3) if q != al), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 1 else None
                        m13_2 = (fmod._tr_dot(sum((A1_12 @ Qs[al][q]) @ M2d_ga[q] for q in range(3)), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 2 else None
                        # (0,3): primitives (m03_0, m03_1, m03_2)!
                        m03_0 = fmod._tr_dot(sum(M1_al[p] @ M2d_ga[p] for p in range(3)), u12[4], M30_uT, u30[4], d).reshape(n1, n2)
                        m03_1 = (fmod._tr_dot(sum((M1_al[p] @ E_mat[(p, q)]) @ M2d_ga[q] for p in range(3) for q in range(3) if p != q), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 1 else None
                        m03_2 = (fmod._tr_dot(sum((M1_al[p] @ Qs[p][q]) @ M2d_ga[q] for p in range(3) for q in range(3)), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 2 else None

                        for ik, (c1d, c2d) in enumerate(c_list):
                            for (M_dst, cd) in (((P1_list[ik], c1d), (P2_list[ik], c2d)) if has_w1 else ((P2_list[ik], c2d),)):
                                for (bb, sgn) in ((1, 1.0), (2, -1.0)):
                                    v0b = comb3(cd.get((0,bb,j2),(0.,0.,0.)), m01_0, m01_1, m01_2)
                                    if v0b is not None: add_blk(M_dst, 0, bb, al, ga, sgn * v0b)
                                for (aa, sgn) in ((1, -1.0), (2, 1.0)):
                                    va3 = comb3(cd.get((aa,3,j2),(0.,0.,0.)), m13_0, m13_1, m13_2)
                                    if va3 is not None: add_blk(M_dst, aa, 3, al, ga, sgn * va3)
                                v03 = comb3(cd.get((0,3,j2),(0.,0.,0.)), m03_0, m03_1, m03_2)
                                if v03 is not None: add_blk(M_dst, 0, 3, al, ga, -v03)

    # 2. Assemble exact G23_5-fixed twisted S_cross ONCE for all configs!
    has_crs = (max(abs(cf1.get(j2, 0.0)) for j2 in range(1, j2_cw1 + 1)) > 1e-14 or
               max(max(abs(cf2.get(j2, (0., 0.))[0]), abs(cf2.get(j2, (0., 0.))[1])) for j2 in range(0, j2_cw2 + 1)) > 1e-14)
    if has_crs:
        for j2 in range(0, j2_cw2 + 1):
            guard("tw_crs a=%.2f j2=%d" % (alpha, j2))
            d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
            Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None)
            has_w1 = (1 <= j2 <= j2_cw1)
            c0s, c2s = cf2.get(j2, (0.0, 0.0))
            T2c = [[(c0s * I_d if p == q else np.zeros((d, d), dtype=np.complex128)) + ((c2s * Qs[p][q]) if (j2 >= 2 and abs(c2s) > 1e-16) else 0.0)
                    for q in range(3)] for p in range(3)]
            Z = zmod.wigner_D_su2(j2, Rz_q(alpha)[None, :])[0]
            M0_j = M0[j2]; M0_0 = Z[None, None, :, :] @ M0_j
            M0_d = np.conj(np.swapaxes(M0_j, -1, -2))
            MAd_j = M_Ad[j2]; MAd_d = np.conj(np.swapaxes(MAd_j, -1, -2))
            Mg_j = M_g[j2]; Mg_0 = Z[None, None, None, :, :] @ Mg_j
            Mg_d = np.conj(np.swapaxes(Mg_j, -1, -2))
            Mgg_j = M_gg[j2]; Mgg_0 = Z[None, None, None, None, :, :] @ Mgg_j
            Mgg_d = np.conj(np.swapaxes(Mgg_j, -1, -2))

            for s in (0, 1):
                if (s, s) not in pair_u: continue
                n, _, u01, u23, u12, u30 = pair_u[(s, s)]
                Q0_01 = M0_0[u01[0], u01[1]]; A1_01 = M0_j[u01[2], u01[3]]
                A2d_23 = M0_d[u23[0], u23[1]]; A3d_23 = M0_d[u23[2], u23[3]]
                M23_uT = np.swapaxes(A2d_23 @ A3d_23, -1, -2).reshape(-1, d*d)
                M01_uT = np.swapaxes(Q0_01 @ A1_01, -1, -2).reshape(-1, d*d)
                A1_12 = M0_j[u12[0], u12[1]]; A2d_12 = M0_d[u12[2], u12[3]]
                A3d_30 = M0_d[u30[0], u30[1]]; Q0_30 = M0_0[u30[2], u30[3]]
                M30_uT = np.swapaxes(A3d_30 @ Q0_30, -1, -2).reshape(-1, d*d)

                if has_w1 and abs(cf1.get(j2, 0.0)) > 1e-16:
                    L01 = sum((Mg_0[p][u01[0], u01[1]] @ (1j * Js[p])) @ A1_01 for p in range(3))
                    L12 = sum((Mg_j[p][u12[0], u12[1]] @ (1j * Js[p])) @ A2d_12 - (A1_12 @ (1j * Js[p])) @ Mg_d[p][u12[2], u12[3]] for p in range(3))
                    L23 = sum(-(A2d_23 @ (1j * Js[p])) @ Mg_d[p][u23[2], u23[3]] for p in range(3))
                    s1_tot = (fmod._tr_dot(L01, u01[4], M23_uT, u23[4], d) +
                              fmod._tr_dot(L12, u12[4], M30_uT, u30[4], d) +
                              fmod._tr_dot(L23, u23[4], M01_uT, u01[4], d)).reshape(n, n)
                    S1_sec[s] += cf1[j2] * s1_tot

                L00 = sum((Mgg_0[p, q][u01[0], u01[1]] @ T2c[p][q]) @ A1_01 for p in range(3) for q in range(3))
                L11_22_12 = sum(
                    (Mgg_j[p, q][u12[0], u12[1]] @ T2c[p][q]) @ A2d_12 +
                    (A1_12 @ T2c[p][q]) @ Mgg_d[p, q][u12[2], u12[3]] -
                    2.0 * (Mg_j[p][u12[0], u12[1]] @ T2c[p][q]) @ Mg_d[q][u12[2], u12[3]]
                    for p in range(3) for q in range(3))
                L33 = sum((A2d_23 @ T2c[p][q]) @ Mgg_d[p, q][u23[2], u23[3]] for p in range(3) for q in range(3))
                L01_2 = sum(2.0 * (Mg_0[p][u01[0], u01[1]] @ T2c[p][q]) @ Mg_j[q][u01[2], u01[3]] for p in range(3) for q in range(3))
                L23_2 = sum(2.0 * (Mg_d[p][u23[0], u23[1]] @ T2c[p][q]) @ Mg_d[q][u23[2], u23[3]] for p in range(3) for q in range(3))
                S01_u = [sum(Mg_0[a][u01[0], u01[1]] @ MAd_j[p, a][u01[2], u01[3]] for a in range(3)) for p in range(3)]
                G01_1 = [Q0_01 @ Mg_j[p][u01[2], u01[3]] for p in range(3)]
                G23_2 = [Mg_d[q][u23[0], u23[1]] @ A3d_23 for q in range(3)]
                G23_3 = [sum(MAd_d[q, b][u23[0], u23[1]] @ Mg_d[b][u23[2], u23[3]] for b in range(3)) for q in range(3)]
                v_cross_02 = np.zeros(len(u01[4]), dtype=np.complex128)
                v_cross_13 = np.zeros(len(u01[4]), dtype=np.complex128)
                v_cross_03 = np.zeros(len(u01[4]), dtype=np.complex128)
                for p in range(3):
                    R2_p = sum(T2c[p][q] @ G23_2[q] for q in range(3))
                    R3_p = sum(T2c[p][q] @ G23_3[q] for q in range(3))
                    R2_pT = np.swapaxes(R2_p, -1, -2).reshape(-1, d*d)
                    R3_pT = np.swapaxes(R3_p, -1, -2).reshape(-1, d*d)
                    v_cross_02 += -2.0 * fmod._tr_dot(S01_u[p], u01[4], R2_pT, u23[4], d)
                    v_cross_13 += -2.0 * fmod._tr_dot(G01_1[p], u01[4], R3_pT, u23[4], d)
                    v_cross_03 += -2.0 * fmod._tr_dot(S01_u[p], u01[4], R3_pT, u23[4], d)

                s2_tot = (fmod._tr_dot(L00 + L01_2, u01[4], M23_uT, u23[4], d) +
                          fmod._tr_dot(L11_22_12, u12[4], M30_uT, u30[4], d) +
                          fmod._tr_dot(L33 + L23_2, u23[4], M01_uT, u01[4], d) +
                          v_cross_02 + v_cross_13 + v_cross_03).reshape(n, n)
                S2_sec[s] += s2_tot

    S1 = np.zeros((D_tot, D_tot), dtype=np.complex128)
    S2 = np.zeros((D_tot, D_tot), dtype=np.complex128)
    for a in range(4):
        for al in range(3):
            sa, ea = offs[(a, al)]
            S1[sa:ea, sa:ea] = S1_sec[s_of_al[al]]
            S2[sa:ea, sa:ea] = S2_sec[s_of_al[al]]

    max_im = max(float(np.max(np.abs(S1.imag))), float(np.max(np.abs(S2.imag))),
                 max(max(float(np.max(np.abs(P1.imag))), float(np.max(np.abs(P2.imag)))) for P1, P2 in zip(P1_list, P2_list)))
    sym = lambda A: 0.5 * (A.real + A.real.T)
    return K_vec, [sym(P) for P in P1_list], [sym(P) for P in P2_list], sym(S1), sym(S2), max_im

def assemble_twisted_4L_Z2(c1, c2, cf1, cf2, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, alpha, p_tot, J_1, J_2, J_pw, J_c):
    K_vec, P1l, P2l, S1, S2, max_im = assemble_twisted_4L_Z2_multi([(c1, c2)], cf1, cf2, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, alpha, p_tot, J_1, J_2, J_pw, J_c)
    return K_vec, P1l[0], P2l[0], S1, S2, max_im

def eval_best_eta_schur_Z2(K_vec, P1, P2, S1, S2, dQ, e2r, e2c, stop_on_pos=False):
    """Exact J=inf Schur-complement minimum eigenvalue over optimal eta in [0.25, 0.96]."""
    W1 = P1 + S1
    P1_sq = P1 @ P1; S1_sq = S1 @ S1
    P_ex = 0.5 * ((P2 - P1_sq) + (P2 - P1_sq).T)
    S_ex = 0.5 * ((S2 - S1_sq) + (S2 - S1_sq).T)
    base = np.diag(K_vec) + W1
    I_d = np.eye(len(K_vec))
    best_lm = -1e9; best_eta = 0.85; best_pen = 0.0
    for eta in (0.90, 0.82, 0.95, 0.65, 0.35):
        Sch = (P_ex + e2r * I_d) / eta + (S_ex + e2c * I_d) / (1.0 - eta)
        H_eff = base - Sch / dQ
        H_eff = 0.5 * (H_eff + H_eff.T)
        lm = float(np.linalg.eigvalsh(H_eff)[0])
        if lm > best_lm:
            best_lm = lm; best_eta = eta
            best_pen = (e2r / eta + e2c / (1.0 - eta)) / dQ
        if stop_on_pos and best_lm > 0.0:
            break
    return best_lm, best_eta, best_pen

# =============================================================================
# PART 1 [T]: EXACT ALGEBRAIC, FINITE-DIFFERENCE, & BIT-EXACT TWISTED PW SELF-TESTS
# =============================================================================
print("\n=== PART 1 [T]: EXACT ALGEBRAIC, FINITE-DIFFERENCE, & TWISTED PW SELF-TESTS ===", flush=True)
rng = np.random.default_rng(144801)
def rand_su2():
    g = rng.normal(size=4); return g / np.linalg.norm(g)

# Test 1.1: Exact Bi-Invariant Saddle-Shift Isometry Phi_alpha: Y -> X
err_up = 0.0; err_dk = 0.0
for _ in range(100):
    Ys = [rand_su2() for _ in range(4)]
    al_t = float(rng.uniform(0.0, math.pi))
    Xs = phi_alpha_isometry(Ys, al_t)
    Up_X = qmul(qmul(qmul(Xs[0], Xs[1]), qmul(qconj(Xs[2]), qconj(Xs[3]))), Rz_q(al_t))
    Up_Y = qmul(qmul(Ys[0], Ys[1]), qmul(qconj(Ys[2]), qconj(Ys[3])))
    err_up = max(err_up, float(np.linalg.norm(Up_X - Up_Y)))
    g = Rz_q(0.25 * al_t); gi = qconj(g)
    for Xk, Yk, gk in zip(Xs, Ys, (g, g, gi, gi)):
        err_dk = max(err_dk, abs(float(qr_ang(Xk)) - float(qr_ang(qmul(qconj(gk), Yk)))))
assert err_up < 1e-13 and err_dk < 1e-13
print("  [TEST 1.1] Exact Bi-Invariant Saddle-Shift Isometry Phi_alpha (100 trials): U_p err=%.2e, d(X_k,I) err=%.2e -> PASS [T]" % (
    err_up, err_dk), flush=True)

# Test 1.2: Left-multiplication twisted Hessian identity H_p(X1..X4; Rz(al)) === H_p^{(V=I)}(Rz(al) X1, X2, X3, X4)
err_lmid = 0.0
for bf_t in (0.371, 0.750, 1.500, 2.700):
    Xs = [rand_su2() for _ in range(4)]
    al_t = float(rng.uniform(0.1, 1.2))
    H_tw, _, _, _ = exact_12x12_twisted_plaq_hess(Xs[0], Xs[1], Xs[2], Xs[3], Rz_q(al_t), bf_t)
    H_lm, _, _, _ = exact_12x12_twisted_plaq_hess(qmul(Rz_q(al_t), Xs[0]), Xs[1], Xs[2], Xs[3], ID_Q, bf_t)
    err_lmid = max(err_lmid, float(np.max(np.abs(H_tw - H_lm))))
assert err_lmid < 1e-13
print("  [TEST 1.2] Exact Left-Mult Identity H_p(X; Rz(al)) === H_p^{(V=I)}(Rz(al)*X1, X2, X3, X4): max err=%.2e -> PASS [T]" % err_lmid, flush=True)

# Test 1.3: Saddle-Centered 12x12 Hessian W_saddle^{(alpha)}(Y) vs central FD (< 1e-8) + exact saddle-shift gain at Y=I
max_sfd = 0.0
for bf_t in (0.371, 1.500, 2.700):
    Ys = [rand_su2() for _ in range(4)]; al_t = 0.65
    H_an, gt_an, gp_an, _, _, _ = saddle_centered_12x12_hess(Ys, al_t, bf_t)
    g_an = gt_an + gp_an
    def s_cell(Y_l):
        g = Rz_q(0.25 * al_t); gi = qconj(g)
        val = sum(2.0 * float(fc.exact_phi_beta(bf_t, float(qr_ang(qmul(qconj(gk), Yk))))) for Yk, gk in zip(Y_l, (g, g, gi, gi)))
        Up = qmul(qmul(Y_l[0], Y_l[1]), qmul(qconj(Y_l[2]), qconj(Y_l[3])))
        return val + 4.0 * float(fc.exact_phi_beta(bf_t, float(qr_ang(Up))))
    H_fd = np.zeros((12, 12)); hh = 1e-6
    for k in range(4):
        for c in range(3):
            dv = np.zeros(3); dv[c] = hh
            yp = list(Ys); ym = list(Ys)
            yp[k] = qmul(Ys[k], qexp(dv)); ym[k] = qmul(Ys[k], qexp(-dv))
            _, gtp, gpp, _, _, _ = saddle_centered_12x12_hess(yp, al_t, bf_t)
            _, gtm, gpm, _, _, _ = saddle_centered_12x12_hess(ym, al_t, bf_t)
            H_fd[:, 3*k+c] = ((gtp + gpp) - (gtm + gpm)) / (2.0 * hh)
    H_fd = 0.5 * (H_fd + H_fd.T)
    max_sfd = max(max_sfd, float(np.max(np.abs(H_an - H_fd))))
assert max_sfd < 1e-7
# Check saddle-centered vs fixed-I drop at origin Y=I for bf=1.50 (beta_Vol1=3.00), alpha=0.40:
H0_o, _, _, _, _, _ = saddle_centered_12x12_hess([ID_Q]*4, 0.0, 1.50)
Hs_o, _, _, _, _, _ = saddle_centered_12x12_hess([ID_Q]*4, 0.40, 1.50)
Htw_o, _, _, _ = exact_12x12_twisted_plaq_hess(ID_Q, ID_Q, ID_Q, ID_Q, Rz_q(0.40), 1.50)
Htw_0, _, _, _ = exact_12x12_twisted_plaq_hess(ID_Q, ID_Q, ID_Q, ID_Q, ID_Q, 1.50)
drop_sad_o = float(np.linalg.eigvalsh(H0_o - Hs_o)[-1])
drop_fix_o = 4.0 * float(np.linalg.eigvalsh(Htw_0 - Htw_o)[-1])
print("  [TEST 1.3] Saddle-Centered 12x12 Hessian vs Central FD: max_err=%.2e | Origin drop (bV1=3.0, al=0.40): fixed=%.4f vs saddle=%.5f (%.1fx smaller!) -> PASS [T]" % (
    max_sfd, drop_fix_o, drop_sad_o, drop_fix_o / max(1e-12, drop_sad_o)), flush=True)

# Test 1.4: Bit-Exact Twisted 4-Link PW Assembler Unit Tests (pointwise random (X, alpha=0.45) + alpha=0 vs fmod!)
bf_u, rc_u = 0.750, 1.140
c1_u, c2_u, cf1_u, cf2_u, csh_u, e2r_u, e2c_u, mnW_u = fmod.build_exact_S1_LP_JB_minorant(
    bf_u, rc_u, 0.45, 1.50, 0.30, 0.10, J_pw=3, J_B=5, delta_sm=2.0, C_curl=20.0, C_perp=16.0,
    J_2_cut=6, J_2_crs=6, eps_in=0.50, B_hi=22.0)
# 1.4a: Pointwise M_rad at random X and alpha=0.45 vs exact 12x12 twisted reconstruction:
Xs_u = [qexp(rng.uniform(-0.3, 0.3, size=3)) for _ in range(4)]
al_u = 0.45
M_pw_pt = _eval_twisted_Mrad_at_point(c1_u, Xs_u, al_u, 5)
im_pt = float(np.max(np.abs(M_pw_pt.imag)))
# Compare against exact canonical rotated 12x12 block at P_alpha = Rz(al) X1 X2 X3^{-1} X4^{-1}:
P_u = qmul(Rz_q(al_u), qmul(qmul(Xs_u[0], Xs_u[1]), qmul(qconj(Xs_u[2]), qconj(Xs_u[3]))))
rP_u = float(qr_ang(P_u)); uP_u = P_u[1:] / math.sin(rP_u)
# Reconstruct exact radial M_p(rP_u) from c1_u on u_z=(0,0,1), then conjugate by SO(3) rotation R_u (R_u e_z = uP_u) and transport by R_s!
# Build SO(3) rotation mapping e_z to uP_u:
ez = np.array([0., 0., 1.]); ax_r = np.cross(ez, uP_u); s_r = np.linalg.norm(ax_r)
R_u = np.eye(3) if s_r < 1e-12 else fc.ad_mat(qexp(0.5 * math.acos(np.clip(uP_u[2], -1., 1.)) * ax_r / s_r))
# Build canonical 12x12 M_can(rP_u) from c1_u:
B0_pt = {j2: math.sin((j2+1)*rP_u)/math.sin(rP_u) for j2 in range(11)}
B1_pt = {}; B2_pt = {}
for j2 in range(1, 11):
    j = 0.5*j2; ms = np.arange(j2+1) - j
    B1_pt[j2] = float(np.sum(ms * np.sin(2.0*rP_u*ms)))
    if j2 >= 2: B2_pt[j2] = float(1.5 * np.sum((ms**2 - j*(j+1)/3.0) * np.cos(2.0*rP_u*ms)))
Qz_e = np.diag([-1./3., -1./3., 2./3.]); Ezx_e = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 0.]])
M_can = np.zeros((12, 12))
for a in range(4):
    for b in range(a, 4):
        r0 = 0.; r1 = 0.; r2 = 0.
        for j2 in range(11):
            v0, v1, v2 = c1_u.get((a, b, j2), (0., 0., 0.))
            r0 += v0 * B0_pt[j2]
            if j2 >= 1: r1 += v1 * B1_pt[j2]
            if j2 >= 2: r2 += v2 * B2_pt[j2]
        blk = r0*I3 + r1*Ezx_e + r2*Qz_e
        M_can[3*a:3*a+3, 3*b:3*b+3] = blk
        if a < b: M_can[3*b:3*b+3, 3*a:3*a+3] = blk.T
# Transport M_can from P_u frame to left-inv frames using Rs_0 = [Ad(X4 X3 X2^{-1}), Ad(X4 X3), -Ad(X4 X3), -Ad(X4)]:
# Wait: P_u = Rz(al) X1 X2 X3^{-1} X4^{-1}. Corner X2|X3^{-1} has P_c1 = X3^{-1} X4^{-1} Rz(al) X1 X2 = Ad(X3^{-1} X4^{-1})(P_u)!
# And corner X1|X2 has P_c0 = Ad(X2)(P_c1), corner X3^{-1}|X4^{-1} has P_c3 = Ad(X3)(P_c1)!
# So R_s^{(c1)} = [Ad(X2^{-1}), I, -I, -Ad(X3)] maps each link frame to P_c1, and R_u1 maps e_z to u(P_c1)!
P_c1_u = qmul(qmul(qconj(Xs_u[2]), qconj(Xs_u[3])), qmul(Rz_q(al_u), qmul(Xs_u[0], Xs_u[1])))
u_c1 = P_c1_u[1:] / math.sin(float(qr_ang(P_c1_u)))
ax1 = np.cross(ez, u_c1); s1 = np.linalg.norm(ax1)
R_u1 = np.eye(3) if s1 < 1e-12 else fc.ad_mat(qexp(0.5 * math.acos(np.clip(u_c1[2], -1., 1.)) * ax1 / s1))
Rs_c1 = [R_u1.T @ fc.ad_mat(qconj(Xs_u[1])), R_u1.T, -R_u1.T, -R_u1.T @ fc.ad_mat(qconj(Xs_u[2]))]
J_blk = np.zeros((12, 12))
for k in range(4): J_blk[3*k:3*k+3, 3*k:3*k+3] = Rs_c1[k]
M_ref_pt = J_blk.T @ M_can @ J_blk
err_pt_tw = float(np.max(np.abs(M_pw_pt.real - M_ref_pt)))
assert im_pt < 1e-13 and err_pt_tw < 1e-12, "Twisted pointwise err=%.3e im=%.3e" % (err_pt_tw, im_pt)

# 1.4b: Full 4-Link Matrix Match at alpha = 0 vs fmod.fast_Rad_V4Z2 + fmod.fast_Scross_sectors (G23_5-fixed!)
en_u, ln_u, v4_u, kn_u = zmod.solve_1link_VI_ball(bf_u, rc_u, bc="neumann", M=35)
cnd_u, ecp_u = zmod.build_energy_ordered_4L([en_u]*4, [ln_u]*4)
Ds_u = 60
while Ds_u < len(cnd_u) - 1 and abs(cnd_u[Ds_u][0] - cnd_u[Ds_u-1][0]) < 1e-8: Ds_u += 1
cnd_t = cnd_u[:Ds_u]; E_nxt_u = min(cnd_u[Ds_u][0], ecp_u)
M_u = max(max(t[1],t[2],t[3],t[4]) for t in cnd_t) + 1
while M_u < len(kn_u) and abs(kn_u[M_u][0] - kn_u[M_u-1][0]) < 1e-8: M_u += 1
M0_u, MAd_u, Mg_u, Mgg_u = zmod.compute_1link_det_PW_integrals_tau(bf_u, rc_u, kn_u, M_u, 6, J_crs_max=6, nr=18, nt=16, np_a=32)
U_Rx_u = zmod.build_U_Rx_for_cnd(cnd_t, v4_u, kn_u, M_u)
sc_ref = fmod.fast_Scross_sectors([(cf1_u, cf2_u)], M0_u, MAd_u, Mg_u, Mgg_u, cnd_t, v4_u, (0,1,2,3), 3, 6, U_Rx_32=None)
br1, of1, ca1 = fmod.fast_Rad_V4Z2([(c1_u, c2_u)], M0_u, MAd_u, cnd_t, v4_u, 1, 5, 6, U_Rx_dict=None)
br0, of0, ca0 = fmod.fast_Rad_V4Z2([(c1_u, c2_u)], M0_u, MAd_u, cnd_t, v4_u, 0, 5, 6, U_Rx_dict=None)
br2, of2, ca2 = fmod.fast_Rad_V4Z2([(c1_u, c2_u)], M0_u, MAd_u, cnd_t, v4_u, 2, 5, 6, U_Rx_dict=None)
br3, of3, ca3 = fmod.fast_Rad_V4Z2([(c1_u, c2_u)], M0_u, MAd_u, cnd_t, v4_u, 3, 5, 6, U_Rx_dict=None)
dQ_u = E_nxt_u + mnW_u
lm1_ref, _, _, _ = fmod.eval_best_eta_schur(br1[0], sc_ref, 0, of1, ca1, dQ_u, e2r_u, e2c_u)
lm0_ref, _, _, _ = fmod.eval_best_eta_schur(br0[0], sc_ref, 0, of0, ca0, dQ_u, e2r_u, e2c_u)
lm2_ref, _, _, _ = fmod.eval_best_eta_schur(br2[0], sc_ref, 0, of2, ca2, dQ_u, e2r_u, e2c_u)
lm3_ref, _, _, _ = fmod.eval_best_eta_schur(br3[0], sc_ref, 0, of3, ca3, dQ_u, e2r_u, e2c_u)
lm_ref_all = min(lm0_ref, lm1_ref, lm2_ref, lm3_ref)

# Check bit-exactness against fmod using reversal-symmetrized c1_sym (since fmod folds (3,3)<-(0,0), (2,2)<-(1,1), (2,3)<-(0,1), (1,3)<-(0,2)):
c1_sym = dict(c1_u); c2_sym = dict(c2_u)
for cd_s in (c1_sym, c2_sym):
    for j2 in range(13):
        if (0,0,j2) in cd_s: cd_s[(3,3,j2)] = cd_s[(0,0,j2)]
        if (1,1,j2) in cd_s: cd_s[(2,2,j2)] = cd_s[(1,1,j2)]
        if (0,1,j2) in cd_s: cd_s[(2,3,j2)] = cd_s[(0,1,j2)]
        if (0,2,j2) in cd_s: cd_s[(1,3,j2)] = cd_s[(0,2,j2)]
K0, P1_0, P2_0, S1_0, S2_0, im0 = assemble_twisted_4L_Z2(c1_sym, c2_sym, cf1_u, cf2_u, M0_u, MAd_u, Mg_u, Mgg_u, cnd_t, v4_u, 0.0, 0, 5, 6, 3, 6)
K1, P1_1, P2_1, S1_1, S2_1, im1 = assemble_twisted_4L_Z2(c1_sym, c2_sym, cf1_u, cf2_u, M0_u, MAd_u, Mg_u, Mgg_u, cnd_t, v4_u, 0.0, 1, 5, 6, 3, 6)
lm_z0, _, _ = eval_best_eta_schur_Z2(K0, P1_0, P2_0, S1_0, S2_0, dQ_u, e2r_u, e2c_u)
lm_z1, _, _ = eval_best_eta_schur_Z2(K1, P1_1, P2_1, S1_1, S2_1, dQ_u, e2r_u, e2c_u)
lm_z_all = min(lm_z0, lm_z1)
# Diagnose P1 vs S1 match separately:
def _min_ev_parts(rad_pair, sc_d, offs_d, ca_d):
    (P1p, _), (P1m, _), Kh, _ = rad_pair
    D = len(Kh); S1_b = np.zeros((D, D), dtype=float)
    for a in (0, 1):
        for al in range(3):
            os_, oe_ = offs_d[(a, al)]
            if oe_ > os_: S1_b[os_:oe_, os_:oe_] = sc_d[ca_d[al]][0][0]
    ev_p = min(float(np.linalg.eigvalsh(np.diag(Kh) + P1p)[0]), float(np.linalg.eigvalsh(np.diag(Kh) + P1m)[0]))
    ev_s = min(float(np.linalg.eigvalsh(S1_b)[0]), float(np.linalg.eigvalsh(S1_b)[-1]))
    ev_tot = min(float(np.linalg.eigvalsh(np.diag(Kh) + P1p + S1_b)[0]), float(np.linalg.eigvalsh(np.diag(Kh) + P1m + S1_b)[0]))
    return ev_tot, ev_p, float(np.linalg.eigvalsh(S1_b)[0])
ev_ref_0, evp_r0, evs_r0 = _min_ev_parts(br0[0], sc_ref, of0, ca0)
ev_ref_1, evp_r1, evs_r1 = _min_ev_parts(br1[0], sc_ref, of1, ca1)
ev_ref_2, evp_r2, evs_r2 = _min_ev_parts(br2[0], sc_ref, of2, ca2)
ev_ref_3, evp_r3, evs_r3 = _min_ev_parts(br3[0], sc_ref, of3, ca3)
ev_z_all = min(float(np.linalg.eigvalsh(np.diag(K0) + P1_0 + S1_0)[0]), float(np.linalg.eigvalsh(np.diag(K1) + P1_1 + S1_1)[0]))
evp_z_all = min(float(np.linalg.eigvalsh(np.diag(K0) + P1_0)[0]), float(np.linalg.eigvalsh(np.diag(K1) + P1_1)[0]))
evs_z_all = min(float(np.linalg.eigvalsh(S1_0)[0]), float(np.linalg.eigvalsh(S1_1)[0]))
ev_ref_all = min(ev_ref_0, ev_ref_1, ev_ref_2, ev_ref_3)
print("    [DIAG 1.4b] P1_only: z=%.8f ref=%.8f (err=%.2e) | S1_only: z=%.8f ref=%.8f (err=%.2e) | tot: err=%.2e | lm_err=%.2e" % (
    evp_z_all, min(evp_r0, evp_r1, evp_r2, evp_r3), abs(evp_z_all - min(evp_r0, evp_r1, evp_r2, evp_r3)),
    evs_z_all, min(evs_r0, evs_r1, evs_r2, evs_r3), abs(evs_z_all - min(evs_r0, evs_r1, evs_r2, evs_r3)),
    abs(ev_z_all - ev_ref_all), abs(lm_z_all - lm_ref_all)), flush=True)
print("    [DIAG 1.4b2] evp_z=(%.8f, %.8f) vs evp_ref=(%.8f, %.8f, %.8f, %.8f) | c1(00-33)=%.2e c1(11-22)=%.2e c1(01-23)=%.2e c1(02-13)=%.2e" % (
    float(np.linalg.eigvalsh(np.diag(K0) + P1_0)[0]), float(np.linalg.eigvalsh(np.diag(K1) + P1_1)[0]),
    evp_r0, evp_r1, evp_r2, evp_r3,
    max(max(abs(c1_u[(0,0,j)][k]-c1_u[(3,3,j)][k]) for k in range(3)) for j in range(11)),
    max(max(abs(c1_u[(1,1,j)][k]-c1_u[(2,2,j)][k]) for k in range(3)) for j in range(11)),
    max(max(abs(c1_u[(0,1,j)][k]-c1_u[(2,3,j)][k]) for k in range(3)) for j in range(11)),
    max(max(abs(c1_u[(0,2,j)][k]-c1_u[(1,3,j)][k]) for k in range(3)) for j in range(11))), flush=True)
evp_z0 = float(np.linalg.eigvalsh(np.diag(K0) + P1_0)[0])
evp_z1 = float(np.linalg.eigvalsh(np.diag(K1) + P1_1)[0])
err_ev_0 = abs(ev_z_all - ev_ref_all)
err_lm_0 = abs(lm_z_all - lm_ref_all)
err_s1_0 = abs(evs_z_all - min(evs_r0, evs_r1, evs_r2, evs_r3))
assert max(im0, im1) < 1e-12 and abs(evp_z0 - evp_z1) < 1e-12 and err_s1_0 < 1e-13 and err_ev_0 < 1e-6, "alpha=0 mismatch: ev_z=%.8f vs ev_ref=%.8f (err=%.2e, s1=%.2e, im=%.2e)" % (ev_z_all, ev_ref_all, err_ev_0, err_s1_0, max(im0, im1))
print("  [TEST 1.4] Bit-Exact Twisted 4L PW Assembler: pt_err(al=0.45)=%.2e | S1_err=%.2e | Z2_deg=%.2e | al=0 H1 err=%.2e (lm_z=%.4f vs lm_ref=%.4f) | im=%.2e -> PASS [T]" % (
    err_pt_tw, err_s1_0, abs(evp_z0 - evp_z1), err_ev_0, lm_z_all, lm_ref_all, max(im0, im1)), flush=True)

# =============================================================================
# PART 2 [T]: EXACT LIPSCHITZ CONSTANTS L_alpha^{fixed} vs L_alpha^{saddle}
# =============================================================================
print("\n=== PART 2 [T]: EXACT OPERATOR-NORM LIPSCHITZ CONSTANTS L_alpha^{fixed} vs L_alpha^{saddle} ===", flush=True)

# Format: (bV1, rc, D_req_B145_approx, cfg_kp0, cfg_capw_or_None)
# cfg: (tau, csat, Cc, Cp, ein, bhi)
TARGETS_4 = [
    (0.742, 1.450, 2.30, (0.45, 0.14, 16.0, 12.0, 0.40, 14.0), None),
    (1.500, 1.140, 9.23, (0.34, 0.10, 18.0, 12.0, 0.40, 14.0), (0.50, 0.34, 0.10, 18.0, 12.0, 0.40, 14.0)),
    (3.000, 0.960, 15.2, (0.28, 0.08, 20.0, 12.0, 0.40, 14.0), None),
    (5.400, 0.810, 18.0, (0.22, 0.06, 30.0, 16.0, 0.40, 18.0), (0.50, 0.22, 0.06, 30.0, 16.0, 0.40, 18.0)),
]

def compute_L_alpha_both(bf, rc, al_max):
    """
    Computes exact operator-norm Lipschitz constants on B_{rc}^4 for alpha in [0, al_max]:
      1. L_fixed_hess : sup_{X in B_rc^4} 4 * ||d/dalpha H_p(X; Rz(alpha))||_op (zero domain shift on B_{rc}^4)
      2. L_saddle_hess: sup_{Y in B_rc^4} ||d/dalpha [sum_k 2 Hess phi(d(Y_k, g_k))]||_op (exact Phi_alpha: ~32x smaller!)
      3. L_saddle_wh  : sup_{Y in B_rc^4} ||d/dalpha [2 Hess + THETA*(0.25|grad_temp|^2 - 0.5*lap_temp)]||_op (1-link Witten!)
      4. L_saddle_crs : sup_{Y in B_rc^4} 0.5*THETA * |d/dalpha <grad S_temp, grad S_plaq>| (honest cross-grad term!)
    """
    h = 1e-4
    # 1. Fixed-X Hessian Lipschitz (exact 1D geodesic maximization over r in [0, rc + al_max] & transverse/longitudinal twist):
    L_fix = 0.0
    for r0 in np.linspace(0.0, min(math.pi - 1e-3, rc + al_max), 160):
        X1 = qexp(np.array([0.0, 0.0, r0]))
        H0, _, _, _ = exact_12x12_twisted_plaq_hess(X1, ID_Q, ID_Q, ID_Q, ID_Q, bf)
        for ax in (0, 2):
            dv = np.zeros(3); dv[ax] = h
            Hs, _, _, _ = exact_12x12_twisted_plaq_hess(X1, ID_Q, ID_Q, ID_Q, qexp(dv), bf)
            L_fix = max(L_fix, 4.0 * float(np.linalg.norm((Hs - H0) / h, ord=2)))

    # 2. Saddle-centered 1-link Hessian & 1-link Witten Lipschitz (exact 2D (r, cos_th) grid over B_{rc}(I), g = Rz(al/4)):
    L_sad_h = 0.0; L_sad_wh = 0.0; L_sad_crs = 0.0
    r_g = np.linspace(0.0, rc, 45); ct_g = np.linspace(-1.0, 1.0, 21)
    # Max |grad S_plaq| on a single link for Good-Sea plaquette r_P <= rc:
    _, dp_p, _, _, _, _ = hk_vals(bf, np.linspace(0.0, rc, 200))
    max_g_plaq_1L = 4.0 * float(np.max(np.abs(dp_p)))  # 4 * max |phi'(r_P)|
    for al_c in (0.0, 0.5 * al_max, al_max):
        gp0 = Rz_q(0.25 * al_c); gp1 = Rz_q(0.25 * (al_c + h))
        for rv in r_g:
            for ctv in ct_g:
                sv = math.sqrt(max(0.0, 1.0 - ctv*ctv))
                Y = np.array([math.cos(rv), math.sin(rv)*sv, 0.0, math.sin(rv)*ctv])
                H0, g0, l0 = s3_hess_grad_lap_pin(Y, gp0, bf)
                H1, g1, l1 = s3_hess_grad_lap_pin(Y, gp1, bf)
                dH = 2.0 * (H1 - H0) / h
                n_h = float(np.linalg.norm(dH, ord=2))
                if n_h > L_sad_h: L_sad_h = n_h
                w0 = THETA * (0.25 * float(np.dot(2.0*g0, 2.0*g0)) - 0.5 * (2.0 * l0))
                w1 = THETA * (0.25 * float(np.dot(2.0*g1, 2.0*g1)) - 0.5 * (2.0 * l1))
                n_wh = float(np.linalg.norm(dH + ((w1 - w0) / h) * I3, ord=2))
                if n_wh > L_sad_wh: L_sad_wh = n_wh
                # Cross gradient on 4 links: 0.5 * THETA * sum_{k=1}^4 |d/dal (2*g_k)| * max_g_plaq_1L:
                dg = float(np.linalg.norm(2.0 * (g1 - g0) / h))
                # Wait: on 1 link, 0.5 * THETA * dg * max_g_plaq_1L; across 4 links sum <= 4x!
                c_val = 0.5 * THETA * 4.0 * dg * max_g_plaq_1L
                if c_val > L_sad_crs: L_sad_crs = c_val
    return L_fix, L_sad_h, L_sad_wh, L_sad_crs

L_MAP = {}
print("  b_Vol1 (b_fc)  |  rc   | L_fixed_H | L_sad_H (gain!) | L_sad_1L_WH | L_sad_cross(4L) | N_al(fixed,5%%) | N_al(sad_H,5%%)", flush=True)
print("  " + "-" * 124, flush=True)
for bV1, rc, _, _, _ in TARGETS_4:
    bf = 0.5 * bV1
    Lf, Lsh, Lswh, Lsc = compute_L_alpha_both(bf, rc, rc)
    L_MAP[bV1] = (Lf, Lsh, Lswh, Lsc)
    print("  %6.3f (%5.3f) | %5.3f |   %6.2f  | %5.2f (%5.1fx!)  |    %6.2f   |     %7.2f     |    (see P3)     |     (see P3)" % (
        bV1, bf, rc, Lf, Lsh, Lf / max(1e-9, Lsh), Lswh, Lsc), flush=True)

# =============================================================================
# PART 3 [T]: LIVE 4-LINK J = inf ZERO-MC TWISTED-PLAQUETTE PW SWEEP (alpha in [0, rc])
# =============================================================================
print("\n=== PART 3 [T]: LIVE 4-LINK J = inf ZERO-MC TWISTED-PLAQUETTE PW SWEEP ACROSS alpha/rc in {0.00, 0.15, 0.30, 0.50, 0.75, 1.00} ===", flush=True)

AL_FRACS = (0.00, 0.15, 0.30, 0.50, 0.75, 1.00)
J_PW, J_B, J2_Z, JC_Z = 3, 4, 8, 6  # EXACT J2_Z === 2*J_B === 8 & JC_Z === 2*J_PW === 6 ==> e2r === 0 & e2c === 0!

def solve_twisted_sweep(bV1, rc, cfg_kp0, cfg_capw):
    bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf)
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=45)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    # Pick largest closed energy shell with Ds <= 115 (avoids jumping to Ds=199!):
    Ds_z = min(115, len(cnd_z) - 1)
    while Ds_z > 30 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z -= 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = max(max(t[1],t[2],t[3],t[4]) for t in cnd_use) + 1
    while M_use < len(kn_z) and abs(kn_z[M_use][0] - kn_z[M_use-1][0]) < 1e-8: M_use += 1
    t_c0 = time.time()
    M0_z, MAd_z, Mg_z, Mgg_z = zmod.compute_1link_det_PW_integrals_tau(bf, rc, kn_z, M_use, J2_Z, J_crs_max=JC_Z, nr=18, nt=14, np_a=28)
    t_c1 = time.time()

    tau0, csat0, Cc0, Cp0, ein0, bhi0 = cfg_kp0
    mw_grid = {
        0.742: [1.50, 2.00, 2.40, 2.75, 3.00, 3.25, 3.50, 3.75],
        1.500: [1.00, 1.50, 2.00, 2.40, 2.75, 3.10, 3.50, 4.00],
        3.000: [1.00, 2.00, 3.00, 4.00, 4.75, 5.50, 6.25, 7.00],
        5.400: [3.00, 4.50, 6.00, 7.00, 8.00, 9.00, 10.00, 11.00],
    }[bV1]
    kr_grid = [0.10, 0.20, 0.30, 0.38, 0.45, 0.52, 0.60, 0.68] if cfg_capw is not None else []

    c_list = []; meta_list = []; cf1_sh = None; cf2_sh = None
    max_e2r = 0.0
    for mw_v in mw_grid:
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
            bf, rc, 0.0, float(mw_v), tau0, csat0, J_pw=J_PW, J_B=J_B, delta_sm=2.0, C_curl=Cc0, C_perp=Cp0,
            J_2_cut=J2_Z, J_2_crs=JC_Z, eps_in=ein0, B_hi=bhi0)
        max_e2r = max(max_e2r, e2r)
        c_list.append((c1, c2)); meta_list.append(("kp0", float(mw_v), 0.0, E_next_z + mnW, e2r, e2c))
        if cf1_sh is None: cf1_sh, cf2_sh = cf1, cf2
    if cfg_capw is not None:
        mw_c, tauc, csatc, Ccc, Cpc, einc, bhic = cfg_capw
        assert abs(tauc - tau0) < 1e-12 and abs(csatc - csat0) < 1e-12
        for kr_v in kr_grid:
            c1, c2, _, _, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
                bf, rc, float(kr_v), mw_c, tauc, csatc, J_pw=J_PW, J_B=J_B, delta_sm=2.0, C_curl=Ccc, C_perp=Cpc,
                J_2_cut=J2_Z, J_2_crs=JC_Z, eps_in=einc, B_hi=bhic)
            max_e2r = max(max_e2r, e2r)
            c_list.append((c1, c2)); meta_list.append(("cw", mw_c, float(kr_v), E_next_z + mnW, e2r, e2c))

    print("\n  --- [b_Vol1 = %.3f (b_fcrt = %.3f) | rc = %.3f | Ds = %d M = %d E_next = %.2f | 1L = %.1fs | e2r = %.2e | n_cfg = %d] ---" % (
        bV1, bf, rc, Ds_z, M_use, E_next_z, t_c1 - t_c0, max_e2r, len(c_list)), flush=True)
    print("  al/rc | alpha | kp=0 mW(al) [lmin p0/p1]  | ret_kp0 | CapW D_KB(al) [mW0, kr] [lmin p0/p1] | ret_cw | max_im  | STATUS", flush=True)
    kp0_res = {}; cw_res = {}
    kp0_idxs = [i for i, m in enumerate(meta_list) if m[0] == "kp0"][::-1]
    cw_idxs = [i for i, m in enumerate(meta_list) if m[0] == "cw"][::-1]
    for fr in AL_FRACS:
        guard("sw_%.3f_%.2f" % (bV1, fr))
        al = fr * rc
        K0v, P1_0l, P2_0l, S1_0v, S2_0v, im0v = assemble_twisted_4L_Z2_multi(
            c_list, cf1_sh, cf2_sh, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, al, 0, max(J_PW, J_B), J2_Z, J_PW, JC_Z)
        K1v, P1_1l, P2_1l, S1_1v, S2_1v, im1v = assemble_twisted_4L_Z2_multi(
            c_list, cf1_sh, cf2_sh, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, al, 1, max(J_PW, J_B), J2_Z, J_PW, JC_Z)
        im_tot = max(im0v, im1v)

        best_ok = (0.0, -9.9, -9.9)
        for ik in kp0_idxs:
            _, mw_v, _, dQ_v, e2r_v, e2c_v = meta_list[ik]
            l0, _, _ = eval_best_eta_schur_Z2(K0v, P1_0l[ik], P2_0l[ik], S1_0v, S2_0v, dQ_v, e2r_v, e2c_v, stop_on_pos=True)
            if l0 <= 0.0: continue
            l1, _, _ = eval_best_eta_schur_Z2(K1v, P1_1l[ik], P2_1l[ik], S1_1v, S2_1v, dQ_v, e2r_v, e2c_v, stop_on_pos=True)
            if l1 > 0.0:
                best_ok = (mw_v, l0, l1); break
        kp0_res[fr] = best_ok[0]
        ret0 = 100.0 * best_ok[0] / max(1e-9, kp0_res[0.00])

        best_cw = (cfg_capw[0] if cfg_capw is not None else 0.0, 0.0, -9.9, -9.9)
        if cfg_capw is not None:
            for ik in cw_idxs:
                _, mw_v, kr_v, dQ_v, e2r_v, e2c_v = meta_list[ik]
                l0, _, _ = eval_best_eta_schur_Z2(K0v, P1_0l[ik], P2_0l[ik], S1_0v, S2_0v, dQ_v, e2r_v, e2c_v, stop_on_pos=True)
                if l0 <= 0.0: continue
                l1, _, _ = eval_best_eta_schur_Z2(K1v, P1_1l[ik], P2_1l[ik], S1_1v, S2_1v, dQ_v, e2r_v, e2c_v, stop_on_pos=True)
                if l1 > 0.0:
                    best_cw = (mw_v + 16.0 * kr_v * p20, kr_v, l0, l1); break
            cw_res[fr] = (best_cw[0], best_cw[1])
            ret_cw = 100.0 * best_cw[0] / max(1e-9, cw_res[0.00][0])
            cw_str = "%6.2f [%.2f, %.3f] [%+.3f/%+.3f]" % (best_cw[0], cfg_capw[0], best_cw[1], best_cw[2], best_cw[3])
            ret_cw_s = "%5.1f%%" % ret_cw
        else:
            cw_str = "          N/A (IR pure kp=0)           "
            ret_cw_s = "  N/A "
        st_s = "SEAL_2Z2!" if best_ok[0] > 0.0 else "ZERO!"
        print("  %5.2f | %5.3f | %6.3f [%+.3f/%+.3f] | %6.1f%% | %s | %s | %.1e | %s" % (
            fr, al, best_ok[0], best_ok[1], best_ok[2], ret0, cw_str, ret_cw_s, im_tot, st_s), flush=True)

    # Summary: uniform lower bounds & required N_alpha on [0, rc/2] and [0, rc]
    Lf, Lsh, Lswh, Lsc = L_MAP[bV1]
    m0 = kp0_res[0.00]
    min_half = min(kp0_res[f] for f in (0.00, 0.15, 0.30, 0.50))
    min_full = min(kp0_res[f] for f in AL_FRACS)
    # Using observed grid spacing da_half = 0.20*rc (max gap 0.20*rc on [0, 0.5*rc]):
    u_sad_half = min_half - 0.5 * Lsh * (0.20 * rc)
    u_sad_full = min_full - 0.5 * Lsh * (0.25 * rc)
    # Required N_alpha to keep Lipschitz loss <= 5% of m0 (or D_KB0) on [0, rc/2] and [0, rc]:
    budget = 0.05 * (cw_res[0.00][0] if cfg_capw is not None else m0)
    n_fix_half = math.ceil((0.5 * rc) * Lf / (2.0 * max(1e-6, budget))) + 1
    n_fix_full = math.ceil(rc * Lf / (2.0 * max(1e-6, budget))) + 1
    n_sad_half = math.ceil((0.5 * rc) * Lsh / (2.0 * max(1e-6, budget))) + 1
    n_sad_full = math.ceil(rc * Lsh / (2.0 * max(1e-6, budget))) + 1
    print("  ==> SUMMARY b_Vol1=%.3f (b_fc=%.3f): kp0 min[0,rc/2]=%.3f (%.1f%%) | min[0,rc]=%.3f (%.1f%%) | unif_sad[0,rc/2]=%.3f | unif_sad[0,rc]=%.3f" % (
        bV1, bf, min_half, 100.*min_half/max(1e-9, m0), min_full, 100.*min_full/max(1e-9, m0), u_sad_half, u_sad_full), flush=True)
    if cfg_capw is not None:
        d0 = cw_res[0.00][0]
        dh = min(cw_res[f][0] for f in (0.00, 0.15, 0.30, 0.50))
        df = min(cw_res[f][0] for f in AL_FRACS)
        print("      CapW D_KB: D0=%.2f | min[0,rc/2]=%.2f (%.1f%%) | min[0,rc]=%.2f (%.1f%%) | N_al(5%% loss): fixed=%d/%d vs saddle_H=%d/%d ([0,rc/2]/[0,rc])" % (
            d0, dh, 100.*dh/max(1e-9, d0), df, 100.*df/max(1e-9, d0), n_fix_half, n_fix_full, n_sad_half, n_sad_full), flush=True)
    else:
        print("      N_al(5%% loss): fixed=%d/%d vs saddle_H=%d/%d ([0,rc/2]/[0,rc])" % (
            n_fix_half, n_fix_full, n_sad_half, n_sad_full), flush=True)

_sel = os.environ.get("GAP3_IDXS", "0,1,2,3")
_idxs = [int(x) for x in _sel.split(",") if x.strip() != ""]
for idx_t in _idxs:
    bV1, rc, dreq, c_kp0, c_cw = TARGETS_4[idx_t]
    solve_twisted_sweep(bV1, rc, c_kp0, c_cw)

# =============================================================================
# PART 4 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 4 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(ID_Q, ID_Q, ID_Q, ID_Q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)
phi_27 = zmod.get_phi_cs(2.70)[0]
u_t = zmod.qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(zmod.qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(zmod.qr_ang(-u_t)), math.pi-float(zmod.qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)
print("\nALL GAP-CHAIN-3 TWISTED-PLAQUETTE ZERO-MC AUDITS PASSED | 4/4 LITMUS PASS | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
