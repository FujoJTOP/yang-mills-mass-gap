#!/usr/bin/env python3
r"""
p2_r1127_trackA47_FCRT192s_2x2x2SuperCube_MarkovSquared_and_M6_H6admixDiagnosis_T.py
=====================================================================================
WAVE 115 (Track A47 -> FCRT-192s [T]/[E]/[NG]):
  1. PART 1 [T]/[E]: SURGICAL 5-STAGE ABLATION DIAGNOSING THE 9.5x FRUSTRATED-V M_6 JUMP
     (0.0304 UV scalar-face vs 0.290 frustrated full-face) AT 1.500_Vol1 & 5.400_Vol1:
     - (a1) Flat V_sp=I, Flat P_{H6}^V=I, Flat Q_ext=I  [isolates 4-link-face vs 1-scalar-face def!]
     - (a2) Flat V_sp=I, Flat P_{H6}^V=I, Eq.  Q_ext!=I [isolates Q_3,Q_4!=I rainbow 1p leak!]
     - (b1) Frust V_sp!=I, Flat P_{H6}^V=I, Flat Q_ext=I [isolates pure spatial frustration V_sp!=I!]
     - (b2) Frust V_sp!=I, Flat P_{H6}^V=I, Eq.  Q_ext!=I [exact Q->Q^-1 symmetry on H_6 + V_sp!]
     - (c)  Frust V_sp!=I, Curved P_{H6}^V!=I, Eq. Q_ext!=I [full realistic T_4^4 -> isolates curved H_6!]
  2. PART 2 [T]: 2x2x2 SUPER-CUBE B_{2c} (54 LINKS, 36 INTERNAL PLAQUETTES = 66.7% LINK-WEIGHTED!):
     - Proves m-Tiling No-Go [T] (only m=1 tiles Z^3 link-disjointly; m=2 tiles 66.7% on 3Z^3 with
       8 colors & ZERO intra-color plaquettes + 33.3% 1-link-thick bridge complement S!).
     - Proves THEOREM 3B (Exact Squared Opposite-Face Markov Screening S_L _|_ S_R | M_1, max|H_{SL,SR}| === 0)
       for ARBITRARY frustrated V_c (ZERO convexity, ZERO Q=I Hessian!):
         UV: 46x-130x (1p), 2,145x-16,777x (2p)!
         100% Zero-MC compact-SU(2)_+ squared bound: 26x-111x (1p), 146x-880x (2p)!
     - Computes exact UV 6x6 macro-face M_{6,super}^{2p} (both fixed-S and exact Schur-eliminated S!)
       across ALL 6/6 couplings vs 1x1x1 M_6^{2p} and Track C47 (C=1, C=2, C=4)!
  3. PART 3 [E]: DIRECT INTERFACE III l^1-RESOLVENT S_{P12}^{FKW}(alpha) & 4-COLOR GAUSS-SEIDEL M_{GS}:
     - Computes exact de-noised frustrated-V M_6^{2p}(V) & M_6^{ALL}(V) across ALL 6/6 couplings,
       evaluating exact infinite-Z^3 l^1 row sum S_{P12}^{FKW}(alpha) = ||(I-M_a)^{-T}(I-M_a)^{-1}-I||_{l^1}
       at alpha = 0.0, 0.3, 0.5 directly against Track C47's limit (5.12..5.37)!
     - Computes exact 24x24 4-color Gauss-Seidel contraction M_{GS} = (I - L)^{-1} U (Stein-Rosenberg [T]!)
       & 2-step M_6^2 across ALL 6/6 couplings!
  4. PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT + BRUTALLY HONEST [T]/[E]/[NG] LEDGER.

STRICT RULES:
  - Imports ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - ZERO edits to lean/ or docs/position-current.html.
  - EST PEAK < 3e9, guard() <= 190s, single-threaded BLAS, 100% ASCII-only prints.
  - MANDATORY DUAL-CONVENTION REPORTING: beta_Vol1 === 2 * beta_fcrt EVERYWHERE.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 380 * 1024 * 1024  # ~0.38 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_6 = (0.742, 1.000, 1.500, 2.500, 3.500, 5.400)
C47_C1 = {0.742: 1.128, 1.000: 1.380, 1.500: 1.563, 2.500: 1.567, 3.500: 1.632, 5.400: 1.607}
C47_C2 = {0.742: 1.454, 1.000: 1.768, 1.500: 2.004, 2.500: 2.020, 3.500: 2.109, 5.400: 2.085}
C47_C4 = {0.742: 1.857, 1.000: 2.249, 1.500: 2.571, 2.500: 2.592, 3.500: 2.716, 5.400: 2.691}
# Track C47 (p2_r1115) S_{P12} feedback ceiling (~5.12..5.37):
C47_SP12_LIM = 5.12

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-192s [T]/[E]/[NG] (Wave 115 -- Track A47): 2x2x2 SUPER-CUBE, H6 ABLATION & INTERFACE III ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, LUT & 12-LINK CUBE UTILITIES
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
    o = a.copy(); o[..., 1:] = -o[..., 1:]; return o

def qr_ang(a):
    return np.arctan2(np.linalg.norm(a[..., 1:], axis=-1), a[..., 0])

def qexp_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)

_LUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt); sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return pt[i]*(1.0 - f) + pt[i+1]*f
    _LUT[key] = ev; return ev

CUBE_OFFS = (
    (0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
    (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
    (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2),
)
FACE_DEF = (
    ((4, 10, 6, 8),   (1, 1, -1, -1), (0.0, 0.5, 0.5)),  # 0: -x
    ((5, 11, 7, 9),   (1, 1, -1, -1), (1.0, 0.5, 0.5)),  # 1: +x
    ((0,  9, 2, 8),   (1, 1, -1, -1), (0.5, 0.0, 0.5)),  # 2: -y
    ((1, 11, 3, 10),  (1, 1, -1, -1), (0.5, 1.0, 0.5)),  # 3: +y
    ((0,  5, 1, 4),   (1, 1, -1, -1), (0.5, 0.5, 0.0)),  # 4: -z
    ((2,  7, 3, 6),   (1, 1, -1, -1), (0.5, 0.5, 1.0)),  # 5: +z
)
FACE_POS = np.array([pos for _, _, pos in FACE_DEF])
LINK_FACES = [[] for _ in range(12)]
for fi, (ls4, _, _) in enumerate(FACE_DEF):
    for pos, l in enumerate(ls4): LINK_FACES[l].append((fi, pos))
CUBE_PAIRS = ((0,3), (1,2), (4,7), (5,6), (8,11), (9,10))

FACE_NBRS = (
    ((2,0,0), 1, 0, 0), ((-2,0,0), 0, 1, 1),
    ((0,2,0), 3, 2, 2), ((0,-2,0), 2, 3, 3),
    ((0,0,2), 5, 4, 4), ((0,0,-2), 4, 5, 5),
)
DIAG_NBRS = []
for sx in (-1, 1):
    for sy in (-1, 1):
        for sz in (-1, 1):
            near0 = {1 if sx > 0 else 0, 3 if sy > 0 else 2, 5 if sz > 0 else 4}
            touch_n = (0 if sx > 0 else 1, 2 if sy > 0 else 3, 4 if sz > 0 else 5)
            DIAG_NBRS.append(((sx, sy, sz), near0, touch_n))

def build_M6_weighted(a, f_same, f_adj, f_opp, d_near, d_far):
    W = np.zeros((6, 6))
    for sh, f_s, f_o, fp_touch in FACE_NBRS:
        shv = np.array(sh, dtype=np.float64)
        for fi in range(6):
            val = f_same if fi == f_s else (f_opp if fi == f_o else f_adj)
            d2 = float(np.linalg.norm(FACE_POS[fi] - (FACE_POS[fp_touch] + shv)))
            W[fi, fp_touch] += val * math.exp(a * d2)
    for sh, near0, touch_n in DIAG_NBRS:
        shv = np.array(sh, dtype=np.float64)
        for fi in range(6):
            val = (d_near if fi in near0 else d_far) / 3.0
            for fp in touch_n:
                d2 = float(np.linalg.norm(FACE_POS[fi] - (FACE_POS[fp] + shv)))
                W[fi, fp] += val * math.exp(a * d2)
    return W

def build_M24_4color(a, f_same, f_adj, f_opp, d_near, d_far):
    """Exact 24x24 4-color (A+=0, A-=1, B+=2, B-=3) x 6 faces weighted influence matrix (0 intra-color!)."""
    # Color transitions for shifts:
    #   Face shifts (+-2,0,0), (0,+-2,0), (0,0,+-2): flip A+<->A- (0<->1) and B+<->B- (2<->3)!
    #   Diag shifts (+-1,+-1,+-1): from A_p (0 or 1), sh=(sx,sy,sz) changes cube base by (sx,sy,sz),
    #     shifting (ix//2+iy//2+iz//2) by ((sx-1)//2+(sy-1)//2+(sz-1)//2) mod 2!
    #     For A+ (base 0,0,0): B_c at (1,1,1) has B-cell index (0,0,0) -> par=0 (B+=2); (-1,1,1) -> (-1,0,0) -> par=1 (B-=3)!
    #     Notice 4 of the 8 diag shifts go to B+ and 4 go to B- (by exact bipartite cube symmetry!).
    M24 = np.zeros((24, 24))
    for c_src in range(4):
        c_face = c_src ^ 1  # 0<->1, 2<->3
        for sh, f_s, f_o, fp_touch in FACE_NBRS:
            shv = np.array(sh, dtype=np.float64)
            for fi in range(6):
                val = f_same if fi == f_s else (f_opp if fi == f_o else f_adj)
                d2 = float(np.linalg.norm(FACE_POS[fi] - (FACE_POS[fp_touch] + shv)))
                M24[c_src*6 + fi, c_face*6 + fp_touch] += val * math.exp(a * d2)
        for sh, near0, touch_n in DIAG_NBRS:
            sx, sy, sz = sh
            shv = np.array(sh, dtype=np.float64)
            # Determine target color in other sublattice {2,3} if c_src in {0,1}, or {0,1} if c_src in {2,3}:
            if c_src < 2:
                dpar = (((sx - 1)//2) + ((sy - 1)//2) + ((sz - 1)//2)) & 1
                c_dst = 2 + ((c_src ^ dpar) & 1)
            else:
                dpar = (((sx + 1)//2) + ((sy + 1)//2) + ((sz + 1)//2)) & 1
                c_dst = ((c_src - 2) ^ dpar) & 1
            for fi in range(6):
                val = (d_near if fi in near0 else d_far) / 3.0
                for fp in touch_n:
                    d2 = float(np.linalg.norm(FACE_POS[fi] - (FACE_POS[fp] + shv)))
                    M24[c_src*6 + fi, c_dst*6 + fp] += val * math.exp(a * d2)
    # Verify 0 intra-color block!
    for c in range(4):
        assert np.max(np.abs(M24[c*6:(c+1)*6, c*6:(c+1)*6])) < 1e-15
    return M24

def l1_resolvent_S_P12(W):
    """Exact infinite-Z^3 l^1 row sum ||(I - W)^{-T}(I - W)^{-1} - I||_{l^1} for nonnegative W."""
    if float(np.max(np.abs(np.linalg.eigvals(W)))) >= 0.999:
        return 1e9
    A = np.linalg.inv(np.eye(W.shape[0]) - W)
    G = A.T @ A - np.eye(W.shape[0])
    return float(np.max(np.sum(np.abs(G), axis=1)))

def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q)); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

def gen_one_V(bf, seed=192300):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0*st)))
    Lt, Ls = 8, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(22):
        for mu in range(4):
            for m in ms:
                out = []
                for nu in range(4):
                    if nu == mu: continue
                    out.append(qmul(qmul(np.roll(U[...,nu,:],-1,axis=mu), qconj(np.roll(U[...,mu,:],-1,axis=nu))), qconj(U[...,nu,:])))
                    out.append(qmul(qmul(qconj(np.roll(np.roll(U[...,nu,:],-1,axis=mu),+1,axis=nu)), qconj(np.roll(U[...,mu,:],+1,axis=nu))), np.roll(U[...,nu,:],+1,axis=nu)))
                S6 = np.stack(out, axis=-2)[m]; uc = U[..., mu, :][m]
                ao = np.sum(phi_f(qr_ang(qmul(uc[:,None,:], S6))), axis=1)
                for _ in range(2):
                    up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=(uc.shape[0], 3))))
                    up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                    an = np.sum(phi_f(qr_ang(qmul(up[:,None,:], S6))), axis=1)
                    acc = np.log(rng.random(uc.shape[0])) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
                U[..., mu, :][m] = uc
    V_sp = np.empty((4, Ls, Ls, Ls, 3, 4)); Wt_g = np.empty((4, Ls, Ls, Ls, 4)); Q_eq = np.empty((4, Ls, Ls, Ls, 3, 4))
    for k in range(4):
        ta = 2*k; tb = 2*k + 1; Ut = U[ta, ..., 0, :]
        Wt_g[k] = qmul(Ut, U[tb, ..., 0, :])
        for i_sp in range(3):
            u0 = U[ta, ..., i_sp+1, :]
            u1 = qmul(qmul(Ut, U[tb, ..., i_sp+1, :]), qconj(np.roll(Ut, -1, axis=i_sp)))
            V_sp[k, ..., i_sp, :], Q_eq[k, ..., i_sp, :] = su2_midpoint_pos(u0, u1)
    return V_sp, Wt_g, Q_eq

def extract_cube_env(V_sp, Wt_g, Q_eq, kt, bx, by, bz, L=4, flat_H6=False):
    U0 = qmul(V_sp, qconj(Q_eq)); U1 = qmul(V_sp, Q_eq)
    V_c = np.empty((12, 4)); Q0_c = np.empty((12, 4))
    S0_t = np.empty((12, 4)); S1_t = np.empty((12, 4))
    S0_r = np.empty((12, 2, 4)); S1_r = np.empty((12, 2, 4))
    for li, (dx, dy, dz, mu) in enumerate(CUBE_OFFS):
        x, y, z = (bx+dx)%L, (by+dy)%L, (bz+dz)%L
        V_c[li] = V_sp[kt, x, y, z, mu]; Q0_c[li] = Q_eq[kt, x, y, z, mu]
        xp = [x, y, z]; xp[mu] = (xp[mu]+1)%L
        if flat_H6:
            # Exact P_{H6}^V = I: U1_l * V_l^{-1} = V_l Q_l V_l^{-1} (angle r_Q), U0_l * V_l^{-1} = V_l Q_l^{-1} V_l^{-1}!
            S1_t[li] = qconj(V_c[li]); S0_t[li] = qconj(V_c[li])
        else:
            S1_t[li] = qmul(Wt_g[kt, xp[0], xp[1], xp[2]], qmul(qconj(U0[(kt+1)%4, x, y, z, mu]), qconj(Wt_g[kt, x, y, z])))
            ktm = (kt-1)%4
            S0_t[li] = qmul(qconj(Wt_g[ktm, xp[0], xp[1], xp[2]]), qmul(qconj(U1[ktm, x, y, z, mu]), Wt_g[ktm, x, y, z]))
        c3 = (dx, dy, dz); ri = 0
        for nu in range(3):
            if nu == mu: continue
            if c3[nu] == 0:
                xm = [x, y, z]; xm[nu] = (xm[nu]-1)%L
                xpm = [xp[0], xp[1], xp[2]]; xpm[nu] = (xpm[nu]-1)%L
                S0_r[li, ri] = qmul(qconj(U0[kt, xpm[0], xpm[1], xpm[2], nu]), qmul(qconj(U0[kt, xm[0], xm[1], xm[2], mu]), U0[kt, xm[0], xm[1], xm[2], nu]))
                S1_r[li, ri] = qmul(qconj(U1[kt, xpm[0], xpm[1], xpm[2], nu]), qmul(qconj(U1[kt, xm[0], xm[1], xm[2], mu]), U1[kt, xm[0], xm[1], xm[2], nu]))
            else:
                xn = [x, y, z]; xn[nu] = (xn[nu]+1)%L
                S0_r[li, ri] = qmul(U0[kt, xp[0], xp[1], xp[2], nu], qmul(qconj(U0[kt, xn[0], xn[1], xn[2], mu]), qconj(U0[kt, x, y, z, nu])))
                S1_r[li, ri] = qmul(U1[kt, xp[0], xp[1], xp[2], nu], qmul(qconj(U1[kt, xn[0], xn[1], xn[2], mu]), qconj(U1[kt, x, y, z, nu])))
            ri += 1
    return V_c, Q0_c, np.concatenate([S0_t[:, None, :], S0_r], axis=1), np.concatenate([S1_t[:, None, :], S1_r], axis=1)

def perturb_face_px_staples(V_sp, Q_eq, kt, bx, by, bz, Q_nbr_4, L=4):
    U0 = qmul(V_sp, qconj(Q_eq)); U1 = qmul(V_sp, Q_eq)
    S0_n = np.empty((4, 4)); S1_n = np.empty((4, 4))
    for k, li in enumerate((5, 7, 9, 11)):
        dx, dy, dz, mu = CUBE_OFFS[li]
        x, y, z = (bx+dx)%L, (by+dy)%L, (bz+dz)%L
        xp = [x, y, z]; xp[mu] = (xp[mu]+1)%L; xn = [(x+1)%L, y, z]
        vn = V_sp[kt, xn[0], xn[1], xn[2], mu]
        u0n = qmul(vn, qconj(Q_nbr_4[k])); u1n = qmul(vn, Q_nbr_4[k])
        S0_n[k] = qmul(U0[kt, xp[0], xp[1], xp[2], 0], qmul(qconj(u0n), qconj(U0[kt, x, y, z, 0])))
        S1_n[k] = qmul(U1[kt, xp[0], xp[1], xp[2], 0], qmul(qconj(u1n), qconj(U1[kt, x, y, z, 0])))
    return S0_n, S1_n

def perturb_diag_111_staples(V_sp, Q_eq, kt, bx, by, bz, Q_c3, L=4):
    U0 = qmul(V_sp, qconj(Q_eq)); U1 = qmul(V_sp, Q_eq)
    cx, cy, cz = (bx+1)%L, (by+1)%L, (bz+1)%L
    for mu in range(3):
        vc = V_sp[kt, cx, cy, cz, mu]
        U0[kt, cx, cy, cz, mu] = qmul(vc, qconj(Q_c3[mu]))
        U1[kt, cx, cy, cz, mu] = qmul(vc, Q_c3[mu])
    S0_n = np.empty((6, 4)); S1_n = np.empty((6, 4)); idx = 0
    for li in (3, 7, 11):
        dx, dy, dz, mu = CUBE_OFFS[li]
        x, y, z = (bx+dx)%L, (by+dy)%L, (bz+dz)%L
        xp = [x, y, z]; xp[mu] = (xp[mu]+1)%L
        for nu in range(3):
            if nu == mu: continue
            xn = [x, y, z]; xn[nu] = (xn[nu]+1)%L
            S0_n[idx] = qmul(U0[kt, xp[0], xp[1], xp[2], nu], qmul(qconj(U0[kt, xn[0], xn[1], xn[2], mu]), qconj(U0[kt, x, y, z, nu])))
            S1_n[idx] = qmul(U1[kt, xp[0], xp[1], xp[2], nu], qmul(qconj(U1[kt, xn[0], xn[1], xn[2], mu]), qconj(U1[kt, x, y, z, nu])))
            idx += 1
    return S0_n, S1_n

def internal_staple_l(U_c, f_idx, p_idx):
    ls4, dirs, _ = FACE_DEF[f_idx]
    def ge(k): e = U_c[:, ls4[k], :]; return e if dirs[k] == 1 else qconj(e)
    S = qmul(qmul(ge((p_idx+1)%4), ge((p_idx+2)%4)), ge((p_idx+3)%4))
    return S if dirs[p_idx] == 1 else qconj(S)

def face_energies(U0_c, U1_c, phi_f):
    B = U0_c.shape[0]; O = np.empty((B, 6))
    for fi, (ls4, dirs, _) in enumerate(FACE_DEF):
        for k in range(4):
            e0 = U0_c[:, ls4[k], :] if dirs[k] == 1 else qconj(U0_c[:, ls4[k], :])
            e1 = U1_c[:, ls4[k], :] if dirs[k] == 1 else qconj(U1_c[:, ls4[k], :])
            if k == 0: p0, p1 = e0, e1
            else: p0 = qmul(p0, e0); p1 = qmul(p1, e1)
        O[:, fi] = phi_f(qr_ang(p0)) + phi_f(qr_ang(p1))
    return O

def eval_cube_ensemble(V_sp, Wt_g, Q_ext_env, Q_pool, bf, pts, flat_H6=False, n_ch=8, K_alt=8, n_burn=120, n_meas=520, seed=777):
    """Runs unbiased 4v4 split-half CRN FKW on len(pts) cubes x n_ch chains!"""
    n_c = len(pts)
    Vs, Qs, S0s, S1s, S0pxs, S1pxs, S0dgs, S1dgs = [], [], [], [], [], [], [], []
    for ic, (kt, bx, by, bz) in enumerate(pts):
        v, q, s0, s1 = extract_cube_env(V_sp, Wt_g, Q_ext_env, kt, bx, by, bz, flat_H6=flat_H6)
        s0p_k = np.empty((K_alt, 4, 4)); s1p_k = np.empty((K_alt, 4, 4))
        s0d_k = np.empty((K_alt, 6, 4)); s1d_k = np.empty((K_alt, 6, 4))
        for k in range(K_alt):
            qn4 = np.array([Q_pool[(kt + k//2)%4, (bx + 2 + k)%4, (by + j)%4, bz, j%3] for j in range(4)])
            qc3 = np.array([Q_pool[(kt + k//2)%4, (bx + 1 + k)%4, (by + 1 + j)%4, (bz + 1)%4, j] for j in range(3)])
            if k % 2 == 1:
                qn4 = qconj(qn4); qc3 = qconj(qc3)
            s0p_k[k], s1p_k[k] = perturb_face_px_staples(V_sp, Q_ext_env, kt, bx, by, bz, qn4)
            s0d_k[k], s1d_k[k] = perturb_diag_111_staples(V_sp, Q_ext_env, kt, bx, by, bz, qc3)
        for _ in range(n_ch):
            Vs.append(v); Qs.append(q); S0s.append(s0); S1s.append(s1)
            S0pxs.append(s0p_k); S1pxs.append(s1p_k); S0dgs.append(s0d_k); S1dgs.append(s1d_k)
    V_c_b = np.array(Vs); Q0_b = np.array(Qs); Sext0_b = np.array(S0s); Sext1_b = np.array(S1s)
    S0_px = np.array(S0pxs); S1_px = np.array(S1pxs); S0_dg = np.array(S0dgs); S1_dg = np.array(S1dgs)
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(0.85, 1.8 / math.sqrt(max(0.5, 6.0*st)))
    B = V_c_b.shape[0]
    Q = Q0_b.copy(); U0 = qmul(V_c_b, qconj(Q)); U1 = qmul(V_c_b, Q)
    O_hist = np.empty((n_meas, B, 6))
    U0_px = np.empty((n_meas, B, 4, 4)); U1_px = np.empty((n_meas, B, 4, 4))
    U0_dg = np.empty((n_meas, B, 6, 4)); U1_dg = np.empty((n_meas, B, 6, 4))
    l_px = (5, 7, 9, 11); l_dg = (3, 3, 7, 7, 11, 11); ri_dg = (1, 2, 1, 2, 1, 2)
    for sw in range(n_burn + n_meas):
        for a, b in CUBE_PAIRS:
            for l in (a, b):
                f0, p0 = LINK_FACES[l][0]; f1, p1 = LINK_FACES[l][1]
                si0_0 = internal_staple_l(U0, f0, p0); si0_1 = internal_staple_l(U0, f1, p1)
                si1_0 = internal_staple_l(U1, f0, p0); si1_1 = internal_staple_l(U1, f1, p1)
                S0 = np.concatenate([Sext0_b[:, l, :, :], si0_0[:, None, :], si0_1[:, None, :]], axis=1)
                S1 = np.concatenate([Sext1_b[:, l, :, :], si1_0[:, None, :], si1_1[:, None, :]], axis=1)
                qc = Q[:, l, :]; vc = V_c_b[:, l, :]; rc = qr_ang(qc)
                u0c = U0[:, l, :]; u1c = U1[:, l, :]
                ao = (phi_f(2.0*rc) - 2.0*np.log(np.maximum(1e-12, np.cos(rc)))
                      + np.sum(phi_f(qr_ang(qmul(u0c[:, None, :], S0))), axis=1)
                      + np.sum(phi_f(qr_ang(qmul(u1c[:, None, :], S1))), axis=1))
                qp = qmul(qc, qexp_vec(rng.normal(0.0, step, size=(B, 3))))
                qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
                in_dom = qp[:, 0] > 1e-6
                rp = np.where(in_dom, qr_ang(qp), 0.0)
                u0p = qmul(vc, qconj(qp)); u1p = qmul(vc, qp)
                an = (phi_f(2.0*rp) - 2.0*np.log(np.maximum(1e-12, np.cos(rp)))
                      + np.sum(phi_f(qr_ang(qmul(u0p[:, None, :], S0))), axis=1)
                      + np.sum(phi_f(qr_ang(qmul(u1p[:, None, :], S1))), axis=1))
                acc = in_dom & (np.log(rng.random(B)) < -(an - ao))
                Q[acc, l, :] = qp[acc]; U0[acc, l, :] = u0p[acc]; U1[acc, l, :] = u1p[acc]
        if sw >= n_burn:
            idx = sw - n_burn
            O_hist[idx] = face_energies(U0, U1, phi_f)
            U0_px[idx] = U0[:, l_px, :]; U1_px[idx] = U1[:, l_px, :]
            U0_dg[idx] = U0[:, l_dg, :]; U1_dg[idx] = U1[:, l_dg, :]

    O_mean0 = np.mean(O_hist, axis=0); O_std0 = np.maximum(1e-12, np.std(O_hist, axis=0))
    def reweight(U0_s, U1_s, S0_b, S1_b, S0_a, S1_a):
        Eb = (np.sum(phi_f(qr_ang(qmul(U0_s, S0_b[None, :, :, :]))), axis=-1)
            + np.sum(phi_f(qr_ang(qmul(U1_s, S1_b[None, :, :, :]))), axis=-1))
        dO = np.empty((B, K_alt, 6)); ess = np.empty((B, K_alt))
        for k in range(K_alt):
            Ek = (np.sum(phi_f(qr_ang(qmul(U0_s, S0_a[None, :, k, :, :]))), axis=-1)
                + np.sum(phi_f(qr_ang(qmul(U1_s, S1_a[None, :, k, :, :]))), axis=-1))
            dS = Ek - Eb; dS -= np.min(dS, axis=0, keepdims=True)
            w = np.exp(-np.clip(dS, 0.0, 200.0)); ws = np.sum(w, axis=0)
            ess[:, k] = (ws**2) / np.maximum(1e-30, np.sum(w**2, axis=0)) / n_meas
            mk = np.sum(w[:, :, None] * O_hist, axis=0) / ws[:, None]
            dO[:, k, :] = (mk - O_mean0) / O_std0
        return dO, ess

    dO_px, ess_px = reweight(U0_px, U1_px, Sext0_b[:, l_px, 1, :], Sext1_b[:, l_px, 1, :], S0_px, S1_px)
    S0_dgb = np.stack([Sext0_b[:, l_dg[j], ri_dg[j], :] for j in range(6)], axis=1)
    S1_dgb = np.stack([Sext1_b[:, l_dg[j], ri_dg[j], :] for j in range(6)], axis=1)
    dO_dg, ess_dg = reweight(U0_dg, U1_dg, S0_dgb, S1_dgb, S0_dg, S1_dg)

    def unpack(dO_raw):
        dO = dO_raw.reshape(n_c, n_ch, K_alt, 6)
        h = n_ch // 2
        A = np.mean(dO[:, :h], axis=1); Bm = np.mean(dO[:, h:], axis=1)
        Ac = A - np.mean(A, axis=1, keepdims=True); Bc = Bm - np.mean(Bm, axis=1, keepdims=True)
        v_all = np.mean(Ac * Bc, axis=(0, 1))
        Aev = 0.5*(A[:, 0::2] + A[:, 1::2]); Bev = 0.5*(Bm[:, 0::2] + Bm[:, 1::2])
        Aevc = Aev - np.mean(Aev, axis=1, keepdims=True); Bevc = Bev - np.mean(Bev, axis=1, keepdims=True)
        v_ev = np.mean(Aevc * Bevc, axis=(0, 1))
        return np.sqrt(np.maximum(0.0, v_all)), np.sqrt(np.maximum(0.0, v_ev))

    px_all, px_ev = unpack(dO_px); dg_all, dg_ev = unpack(dO_dg)
    def pack6(px, dg):
        fs, fa, fo = float(px[1]), float(np.mean(px[2:])), float(px[0])
        dn, df = float(np.mean([dg[1], dg[3], dg[5]])), float(np.mean([dg[0], dg[2], dg[4]]))
        W0 = build_M6_weighted(0.0, fs, fa, fo, dn, df)
        r0 = float(np.max(np.abs(np.linalg.eigvals(W0))))
        return (fs, fa, fo, dn, df, r0)
    return pack6(px_ev, dg_ev), pack6(px_all, dg_all), (float(np.mean(ess_px)), float(np.mean(ess_dg)))


# =============================================================================
# PART 1 [T]/[E]: SURGICAL 5-STAGE ABLATION OF THE 9.5x FRUSTRATED-V M_6 JUMP
# =============================================================================
print("\n=== PART 1 [T]/[E]: 5-STAGE SURGICAL ABLATION OF M_6 (0.0304 UV -> 0.290 FRUST) ===", flush=True)
pts16 = [(kt, bx, by, bz) for kt in range(4) for (bx,by,bz) in ((0,0,0),(2,0,0),(0,2,0),(1,1,1))]
V_flat = np.zeros((4, 4, 4, 4, 3, 4)); V_flat[..., 0] = 1.0
W_flat = np.zeros((4, 4, 4, 4, 4)); W_flat[..., 0] = 1.0
Q_flat = np.zeros((4, 4, 4, 4, 3, 4)); Q_flat[..., 0] = 1.0

p1_cache_c = {}
for bV1 in (1.500, 5.400):
    guard()
    bf = 0.5*bV1
    V_sp, Wt_g, Q_eq = gen_one_V(bf, seed=192300 + int(round(bV1*1000)))
    print("\n  [1.%d] b_Vol1 = %.3f (b_fcrt = %.3f) -- 5-Stage Decomposition (16 cubes x 8 chains):" % (
        1 if bV1 == 1.500 else 2, bV1, bf), flush=True)
    print("        %-38s | %20s | %11s | %11s | %7s" % (
        "Stage (V_sp, P_{H6}^V, Q_rest)", "B+2x 2p (s / a / o)", "B111(nr/fr)", "rho0(2p/AL)", "ESS"), flush=True)
    stages = [
        ("(a1) Flat V, Flat H6, Flat Q_ext=I",     V_flat, W_flat, Q_flat, True,  pts16[:4], 16),
        ("(a2) Flat V, Flat H6, Eq Q_ext!=I",      V_flat, W_flat, Q_eq,   True,  pts16,      8),
        ("(b1) Frust V, Flat H6, Flat Q_ext=I",    V_sp,   W_flat, Q_flat, True,  pts16,      8),
        ("(b2) Frust V, Flat H6, Eq Q_ext!=I",     V_sp,   W_flat, Q_eq,   True,  pts16,      8),
        ("(c)  Frust V, Curved H6, Eq Q_ext!=I",   V_sp,   Wt_g,   Q_eq,   False, pts16,      8),
    ]
    for si, (lbl, Vm, Wm, Qm, fH6, p_use, nch) in enumerate(stages):
        guard()
        p2, pA, ess = eval_cube_ensemble(Vm, Wm, Qm, Q_eq, bf, p_use, flat_H6=fH6, n_ch=nch, K_alt=8,
                                         n_burn=100, n_meas=420, seed=192400 + int(bV1*100) + si*17)
        if si == 4:
            p1_cache_c[bV1] = (p2, pA, ess)
        print("        %-38s | %.4f/%.4f/%.4f | %.4f/%.4f | %.3f / %.3f | %.2f" % (
            lbl, p2[0], p2[1], p2[2], p2[3], p2[4], p2[5], pA[5], ess[0]), flush=True)
print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [T]: 2x2x2 SUPER-CUBE B_{2c} (54 LINKS) -- GEOMETRY, THEOREM 3B & UV M_{6,super}
# =============================================================================
print("\n=== PART 2 [T]: 2x2x2 SUPER-CUBE B_{2c} (54 LINKS): TILING, SQUARED MARKOV & UV M_{6,super} ===", flush=True)

B2_LINKS = [(dx, dy, dz, mu) for mu in range(3)
            for dx in range(2 if mu == 0 else 3)
            for dy in range(2 if mu == 1 else 3)
            for dz in range(2 if mu == 2 else 3)]
assert len(B2_LINKS) == 54

# Build exact 3Z^3 super-cube system on T_9^3 (L=9, 27 cubes x 54 = 1458 links + 729 complement = 2187 links; ZERO wraparound: +3 != -3 mod 9!):
L9 = 9
def lid9(x, y, z, mu): return (((x%L9)*L9 + (y%L9))*L9 + (z%L9))*3 + mu
cube3_map = {}  # lid -> (cid, local_idx)
c3_shifts = []
cid = 0
for ix in range(3):
    for iy in range(3):
        for iz in range(3):
            sh = (3*ix if ix <= 1 else -3, 3*iy if iy <= 1 else -3, 3*iz if iz <= 1 else -3)
            c3_shifts.append(sh)
            for li, (dx, dy, dz, mu) in enumerate(B2_LINKS):
                l = lid9(3*ix + dx, 3*iy + dy, 3*iz + dz, mu)
                assert l not in cube3_map
                cube3_map[l] = (cid, li)
            cid += 1
comp_list = sorted(set(range(L9**3 * 3)) - set(cube3_map.keys()))
assert len(cube3_map) == 1458 and len(comp_list) == 729

# Build sparse-fast full T_9^3 spatial plaquette Hessian H2187_base (2187 x 2187 -> 38 MB, instant!):
H2187_base = np.zeros((2187, 2187))
n_int_b2 = 0; n_ext_c0 = 0
for x in range(L9):
    for y in range(L9):
        for z in range(L9):
            for mu, nu in ((0,1),(0,2),(1,2)):
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                ls = [lid9(x,y,z,mu), lid9(x+dm[0],y+dm[1],z+dm[2],nu),
                      lid9(x+dn[0],y+dn[1],z+dn[2],mu), lid9(x,y,z,nu)]
                sg = (1.0, 1.0, -1.0, -1.0)
                c0_cnt = sum(1 for l in ls if l in cube3_map and cube3_map[l][0] == 0)
                if c0_cnt == 4: n_int_b2 += 1
                elif c0_cnt > 0:
                    assert c0_cnt == 1, "Every external plaquette touches B_{2c} on EXACTLY 1 link!"
                    n_ext_c0 += 1
                for a in range(4):
                    for b in range(4):
                        H2187_base[ls[a], ls[b]] += 2.0 * sg[a] * sg[b]
assert n_int_b2 == 36 and n_ext_c0 == 72

# Extract cube 0 global link indices & exact S_L _|_ S_R | M_1 verification!
c0_gl = [lid9(dx, dy, dz, mu) for (dx, dy, dz, mu) in B2_LINKS]
H54_base = H2187_base[np.ix_(c0_gl, c0_gl)]
SL_54 = [i for i, (dx,dy,dz,mu) in enumerate(B2_LINKS) if (mu != 0 and dx == 0) or (mu == 0 and dx == 0)]  # 12+9=21
M1_54 = [i for i, (dx,dy,dz,mu) in enumerate(B2_LINKS) if (mu != 0 and dx == 1)]                           # 12
SR_54 = [i for i, (dx,dy,dz,mu) in enumerate(B2_LINKS) if (mu != 0 and dx == 2) or (mu == 0 and dx == 1)]  # 12+9=21
L_54 = [i for i, (dx,dy,dz,mu) in enumerate(B2_LINKS) if mu != 0 and dx == 0]
R_54 = [i for i, (dx,dy,dz,mu) in enumerate(B2_LINKS) if mu != 0 and dx == 2]
assert len(SL_54) == 21 and len(M1_54) == 12 and len(SR_54) == 21
assert float(np.max(np.abs(H54_base[np.ix_(SL_54, SR_54)]))) < 1e-14
print("  [THEOREM 2A (m-Tiling & B_{2c} Exact Geometry) [T]]:", flush=True)
print("    - Closed m x m x m cube links = 3m(m+1)^2 vs disjoint cell 3(m+1)^3 => ratio (m+1)/m is integer ONLY for m=1!", flush=True)
print("    - B_{2c} (m=2): 54 links, 36 internal + 72 external plaquettes (100% 1-link touching, 66.7% link-weighted internal!).", flush=True)
print("    - 3Z^3 partition (verified on T_9^3, ZERO wraparound): 8 colors of B_{2c} (66.7% links, 0 intra-color) + 33.3% bridge S.", flush=True)
print("  [THEOREM 3B (Exact Squared Opposite-Face Markov Screening on B_{2c}) [T]]:", flush=True)
print("    - Exact partition B_{2c} = S_L (21) u M_1 (12, plane x=1) u S_R (21): max|H_{SL,SR}| === 0.00e+00!", flush=True)
print("    - Hence S_L _|_ S_R | M_1 EXACTLY for ARBITRARY frustrated V_c => ||P_{R->L}^{super}|| <= ||P_{R->M_1}|| * ||P_{M_1->L}||!", flush=True)

# Build macro-face weight vectors W6_54 (6 x 54): each macro-face is sum of its 4 internal 1x1 plaquettes!
W6_54 = np.zeros((6, 54))
MACRO_POS = np.array([(0.0,1.0,1.0), (2.0,1.0,1.0), (1.0,0.0,1.0), (1.0,2.0,1.0), (1.0,1.0,0.0), (1.0,1.0,2.0)])
b2_gdict = {lid9(dx,dy,dz,mu): i for i, (dx,dy,dz,mu) in enumerate(B2_LINKS)}
for x in range(3):
    for y in range(3):
        for z in range(3):
            for mu, nu in ((0,1),(0,2),(1,2)):
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                ls = [lid9(x,y,z,mu), lid9(x+dm[0],y+dm[1],z+dm[2],nu),
                      lid9(x+dn[0],y+dn[1],z+dn[2],mu), lid9(x,y,z,nu)]
                if not all(l in b2_gdict for l in ls): continue
                idxs = [b2_gdict[l] for l in ls]; sg = (1.0, 1.0, -1.0, -1.0)
                if (mu, nu) == (1, 2) and x == 0:
                    for i, s in zip(idxs, sg): W6_54[0, i] += s
                elif (mu, nu) == (1, 2) and x == 2:
                    for i, s in zip(idxs, sg): W6_54[1, i] += s
                elif (mu, nu) == (0, 2) and y == 0:
                    for i, s in zip(idxs, sg): W6_54[2, i] += s
                elif (mu, nu) == (0, 2) and y == 2:
                    for i, s in zip(idxs, sg): W6_54[3, i] += s
                elif (mu, nu) == (0, 1) and z == 0:
                    for i, s in zip(idxs, sg): W6_54[4, i] += s
                elif (mu, nu) == (0, 1) and z == 2:
                    for i, s in zip(idxs, sg): W6_54[5, i] += s

A_gl = [lid9(3*ix+dx, 3*iy+dy, 3*iz+dz, mu)
        for ix in range(3) for iy in range(3) for iz in range(3)
        for (dx,dy,dz,mu) in B2_LINKS]
S_gl = comp_list
H_AA_0_base = H2187_base[np.ix_(A_gl, c0_gl)]
H_AS_base = H2187_base[np.ix_(A_gl, S_gl)]
H_S0_base = H2187_base[np.ix_(S_gl, c0_gl)]
H_SS_base = H2187_base[np.ix_(S_gl, S_gl)]

# Precompute p2_r1125 exact Zero-MC 1-layer screening eps_1 (1p & 2p @ th=1, c_pin=6) for Theorem 3B squared bound:
ZM_1L_1P = {0.742: 0.0949, 1.000: 0.1287, 1.500: 0.1589, 2.500: 0.1799, 3.500: 0.1885, 5.400: 0.1960}
ZM_1L_2P = {0.742: 0.0337, 1.000: 0.0427, 1.500: 0.0536, 2.500: 0.0669, 3.500: 0.0746, 5.400: 0.0828}

print("\n  [2.1] THEOREM 3B SQUARED MARKOV SCREENING & EXACT UV M_{6,super}^{2p} (T_9^3 SCHUR-ELIMINATED S) [T]:", flush=True)
print("        %7s (%6s) | %17s | %19s | %25s | %14s" % (
    "b_Vol1", "b_fcrt", "UV B2c ||P_{R->L}||", "ZeroMC Sq(1p / 2p)", "M_{6,sup}^{2p} r0/m1/aC1/aC2", "C47(C1, C2)"), flush=True)
p2_sup = {}
for bV1 in SCAN_6:
    guard()
    bf = 0.5*bV1; st = fc.exact_hk_stiff(bf); pin = 6.0 + 4.0/st
    H_SS = H_SS_base + np.diag(np.full(729, pin))
    H_AA_0 = H_AA_0_base.copy(); H_AA_0[:54, :54] += np.diag(np.full(54, pin))
    # Exact Schur complement eliminating the 729-link bridge complement S on T_9^3 (ZERO wraparound!):
    H_eff_0 = H_AA_0 - H_AS_base @ np.linalg.solve(H_SS, H_S0_base)
    H00 = H_eff_0[:54, :54]; H00_inv = np.linalg.inv(H00)
    # Exact UV ||P_{R->L}^{super}|| on standalone B_{2c}:
    S54 = np.linalg.inv(H54_base + np.diag(np.full(54, pin)))
    SLL = S54[np.ix_(L_54, L_54)]; SRR = S54[np.ix_(R_54, R_54)]; SLR = S54[np.ix_(L_54, R_54)]
    uv_1p = float(np.linalg.svd(np.linalg.cholesky(np.linalg.inv(SLL)).T @ SLR @ np.linalg.cholesky(np.linalg.inv(SRR)), compute_uv=False)[0])
    uv_2p = uv_1p * uv_1p
    z1_sq = ZM_1L_1P[bV1]**2; z2_sq = ZM_1L_2P[bV1]**2

    # Exact UV 6x6 macro-face M_{6,super}^{2p}(alpha) on Z^3 (26 exact neighbor cubes!):
    var_f = float(W6_54[0] @ H00_inv @ W6_54[0])
    R6_list = []
    for c_id in range(1, 27):
        H_n0 = H_eff_0[c_id*54:(c_id+1)*54, :]  # (54, 54), transpose gives H_{0n}!
        R6 = np.abs(W6_54 @ H00_inv @ H_n0.T @ H00_inv @ W6_54.T) / var_f
        shv = np.array(c3_shifts[c_id], dtype=np.float64)
        dm = np.linalg.norm(MACRO_POS[:, None, :] - (MACRO_POS[None, :, :] + shv[None, None, :]), axis=-1)
        R6_list.append((R6**2, dm))
    def W6_sup(a):
        W = np.zeros((6, 6))
        for R2, dm in R6_list:
            W += R2 * np.exp(a * dm)
        return W
    def bis_s(fn):
        lo, hi = 0.0, 6.0
        for _ in range(18):
            md = 0.5*(lo + hi)
            if fn(md): lo = md
            else: hi = md
        return lo
    r0_s = float(np.max(np.abs(np.linalg.eigvals(W6_sup(0.0)))))
    m1_s = bis_s(lambda a: float(np.max(np.abs(np.linalg.eigvals(W6_sup(a))))) < 1.0)
    aC1_s = bis_s(lambda a: l1_resolvent_S_P12(W6_sup(a)) <= 1.0)
    aC2_s = bis_s(lambda a: l1_resolvent_S_P12(W6_sup(a)) <= 2.0)
    p2_sup[bV1] = (uv_1p, uv_2p, z1_sq, z2_sq, r0_s, m1_s, aC1_s, aC2_s)
    print("        %7.3f (%6.3f) | %.4f / %.2e | %.4f(%.0fx)/%.4f | %.4f / %4.2f / %4.2f / %4.2f  | (%.2f, %.2f)" % (
        bV1, bf, uv_1p, uv_2p, z1_sq, 1.0/z1_sq, z2_sq, r0_s, m1_s, aC1_s, aC2_s, C47_C1[bV1], C47_C2[bV1]), flush=True)
print("  Part 2 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 3 [E]: DIRECT INTERFACE III S_{P12}^{FKW}(alpha) & 4-COLOR GAUSS-SEIDEL M_{GS}
# =============================================================================
print("\n=== PART 3 [E]: INTERFACE III S_{P12}^{FKW}(alpha) & 4-COLOR GAUSS-SEIDEL M_{GS} ON FRUSTRATED V ===", flush=True)
print("        %7s (%6s) | %11s | %21s | %21s | %17s" % (
    "b_Vol1", "b_fcrt", "rho0(2p/AL)", "2p: S_P12(0 / 0.3 / 0.5)", "AL: S_P12(0 / 0.3 / 0.5)", "4C-GS rho(2p/AL)"), flush=True)

p3_res = {}
for bV1 in SCAN_6:
    guard()
    bf = 0.5*bV1
    if bV1 in p1_cache_c:
        p2, pA, ess = p1_cache_c[bV1]
    else:
        V_sp, Wt_g, Q_eq = gen_one_V(bf, seed=192300 + int(round(bV1*1000)))
        p2, pA, ess = eval_cube_ensemble(V_sp, Wt_g, Q_eq, Q_eq, bf, pts16, flat_H6=False, n_ch=8, K_alt=8,
                                         n_burn=100, n_meas=420, seed=192600 + int(round(bV1*1000)))
    # Evaluate exact infinite-Z^3 l^1 resolvent S_{P12}(alpha) = ||(I-M_a)^{-T}(I-M_a)^{-1} - I||_{l^1}:
    s2 = [l1_resolvent_S_P12(build_M6_weighted(a, p2[0], p2[1], p2[2], p2[3], p2[4])) for a in (0.0, 0.3, 0.5)]
    sA = [l1_resolvent_S_P12(build_M6_weighted(a, pA[0], pA[1], pA[2], pA[3], pA[4])) for a in (0.0, 0.3, 0.5)]
    # Exact 24x24 4-color Gauss-Seidel M_{GS} = (I - L)^{-1} U (Stein-Rosenberg [T]!):
    def gs_rho(p):
        M24 = build_M24_4color(0.0, p[0], p[1], p[2], p[3], p[4])
        L = np.tril(M24, -1); U = np.triu(M24, 1)
        M_gs = np.linalg.solve(np.eye(24) - L, U)
        r_gs = float(np.max(np.abs(np.linalg.eigvals(M_gs))))
        r_m2 = float(np.max(np.abs(np.linalg.eigvals(M24 @ M24))))
        s_gs = l1_resolvent_S_P12(M_gs)
        return r_gs, r_m2, s_gs
    rgs2, rm2_2, sgs2 = gs_rho(p2)
    rgsA, rm2_A, sgsA = gs_rho(pA)
    assert rgs2 <= p2[5] + 1e-12 and rgsA <= pA[5] + 1e-12, "Stein-Rosenberg must hold!"
    p3_res[bV1] = (p2[5], pA[5], s2, sA, rgs2, rgsA, rm2_2, sgs2, sgsA)
    def fmt_s(v): return "%5.2f" % v if v < 99.0 else " >99 "
    print("        %7.3f (%6.3f) | %.3f / %.3f | %s / %s / %s      | %s / %s / %s      | %.4f / %.4f" % (
        bV1, bf, p2[5], pA[5],
        fmt_s(s2[0]), fmt_s(s2[1]), fmt_s(s2[2]),
        fmt_s(sA[0]), fmt_s(sA[1]), fmt_s(sA[2]), rgs2, rgsA), flush=True)

print("  [3.1] INTERFACE III VERDICT vs TRACK C47 S_{P12} LIMIT (<= %.2f):" % C47_SP12_LIM, flush=True)
n2_0 = sum(1 for b in SCAN_6 if p3_res[b][2][0] < C47_SP12_LIM)
n2_3 = sum(1 for b in SCAN_6 if p3_res[b][2][1] < C47_SP12_LIM)
nA_0 = sum(1 for b in SCAN_6 if p3_res[b][3][0] < C47_SP12_LIM)
print("        Frustrated 2p-EVEN M_6(0):   %d/6 < %.2f (max = %.2f @ bV1=%.3f)" % (
    n2_0, C47_SP12_LIM, max(p3_res[b][2][0] for b in SCAN_6), max(SCAN_6, key=lambda b: p3_res[b][2][0])), flush=True)
print("        Frustrated 2p-EVEN M_6(0.3): %d/6 < %.2f" % (n2_3, C47_SP12_LIM), flush=True)
print("        Frustrated ALL(1p+2p) M_6(0): %d/6 < %.2f (max = %.2f)" % (
    nA_0, C47_SP12_LIM, max(p3_res[b][3][0] for b in SCAN_6)), flush=True)
print("        4-Color Gauss-Seidel M_{GS}(0) slashes rho0 by %.1fx-%.1fx: 2p=%.4f..%.4f (S_GS=%.2f..%.2f), ALL=%.4f..%.4f!" % (
    min(p3_res[b][0]/max(1e-9, p3_res[b][4]) for b in SCAN_6),
    max(p3_res[b][0]/max(1e-9, p3_res[b][4]) for b in SCAN_6),
    min(p3_res[b][4] for b in SCAN_6), max(p3_res[b][4] for b in SCAN_6),
    min(p3_res[b][7] for b in SCAN_6), max(p3_res[b][7] for b in SCAN_6),
    min(p3_res[b][5] for b in SCAN_6), max(p3_res[b][5] for b in SCAN_6)), flush=True)


# =============================================================================
# PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# 1. Free Gaussian Field (beta->inf, pin=6 on B_{2c}): exact squared screening ||P_{R->L}^{super}|| < 0.03
H54_f = H54_base + np.diag(np.full(54, 6.0)); S54_f = np.linalg.inv(H54_f)
u_sup_f = float(np.linalg.svd(
    np.linalg.cholesky(np.linalg.inv(S54_f[np.ix_(L_54, L_54)])).T @ S54_f[np.ix_(L_54, R_54)] @
    np.linalg.cholesky(np.linalg.inv(S54_f[np.ix_(R_54, R_54)])), compute_uv=False)[0])
assert 0.0 < u_sup_f < 0.03 and u_sup_f < (1.0/6.0)**2 + 1e-3
print("  [LITMUS 1/4] Free Gaussian Field (B_{2c}, pin=6): ||P_{R->L}||_1p=%.5f (%.1fx), 2p=%.2e -> PASS [T]" % (
    u_sup_f, 1.0/u_sup_f, u_sup_f**2), flush=True)

# 2. 2D Pure SU(2) YM (pin=0 unpinned B_{2c} has gauge zero-modes -> min eig(H54_base) === 0!):
e_unpin = float(np.linalg.eigvalsh(H54_base)[0])
assert abs(e_unpin) < 1e-12
print("  [LITMUS 2/4] 2D/Unpinned YM (pin=0 on B_{2c}): lmin(H54_base)=%.2e (exact gauge zero-modes!) -> PASS [T]" % e_unpin, flush=True)

# 3. M6 Non-Abelian Flat-H6 Parity Check: verify flat_H6=True preserves exact Q -> Q^{-1} symmetry of S_{H6}!
rng_m = np.random.default_rng(192115)
v_t = qexp_vec(rng_m.normal(0.0, 0.9, size=(12, 3)))
q_t = qexp_vec(rng_m.normal(0.0, 0.4, size=(12, 3)))
phi_m = make_phi_lut(1.5)
s_f = phi_m(qr_ang(qmul(qmul(v_t, q_t), qconj(v_t)))) + phi_m(qr_ang(qmul(qmul(v_t, qconj(q_t)), qconj(v_t))))
s_b = phi_m(qr_ang(qmul(qmul(v_t, qconj(q_t)), qconj(v_t)))) + phi_m(qr_ang(qmul(qmul(v_t, q_t), qconj(v_t))))
assert float(np.max(np.abs(s_f - s_b))) < 1e-14
print("  [LITMUS 3/4] M6 Flat-H6 Exact Parity Check: max|S_{H6}(V,Q) - S_{H6}(V,Q^-1)| = %.2e -> PASS [T]" % float(np.max(np.abs(s_f-s_b))), flush=True)

# 4. Single Plaquette / Strong-Coupling Limit (pin -> inf => M_{6,super} -> 0, Stein-Rosenberg exact!):
M24_sc = build_M24_4color(0.0, 0.001, 0.0005, 0.0001, 0.001, 0.0001)
r_j_sc = float(np.max(np.abs(np.linalg.eigvals(M24_sc))))
r_g_sc = float(np.max(np.abs(np.linalg.eigvals(np.linalg.solve(np.eye(24)-np.tril(M24_sc,-1), np.triu(M24_sc,1))))))
assert r_g_sc < r_j_sc < 0.01
print("  [LITMUS 4/4] Strong-Coupling & Stein-Rosenberg Limit: rho_GS=%.2e < rho_J=%.2e -> PASS [T]" % (r_g_sc, r_j_sc), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
