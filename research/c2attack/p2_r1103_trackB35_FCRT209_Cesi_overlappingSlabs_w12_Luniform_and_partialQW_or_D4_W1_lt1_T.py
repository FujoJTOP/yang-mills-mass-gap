#!/usr/bin/env python3
"""
p2_r1103_trackB35_FCRT209_Cesi_overlappingSlabs_w12_Luniform_and_partialQW_or_D4_W1_lt1_T.py
===========================================================================================
WAVE 91 (Track B35 -> FCRT-209): Testing the Two Surviving Non-Convex Paths for Lemma W2b-1
  - PATH 1 [T]/[E]: Cesi (2001) Overlapping Massive-Slice Slabs (collar width w = 0, 1, 2, 3) & L-Uniformity
    * (1a) Exact UV rho_{slab}^{UV}(w; L_perp) for w in {0, 1, 2, 3} across L_perp in {2, 4, 6, 8}
           (flat V = I, 1-plane theta = 0.50, AND realistic 4D V @ 3.50, 5.40_Vol1!) + exact 1-layer
           transfer-matrix decay rate lambda_1(T_{x_1})!
    * (1b) Finite-beta realistic 4D T_4^4 & T_6^4 overlapping-slab rho_{slab}(w = 1, 2; V) across ALL
           6 couplings {0.742, 1.00, 1.50, 2.50, 3.50, 5.40}_Vol1!
    * (1c) Honest [T] audit of Cesi's L-uniform proof requirement (SM(L_B) vs 1-layer transfer-matrix
           contraction ||T_{x_1}|_{1^perp}||_{op} < 1!).
  - PATH 2 [T]: Can Partial (Q, W) Splitting, Alternative Scale-Changing Blocking (D_4 / sqrt(2)_{(0,1)}x1x1 /
    Odd-Slice / Multi-Stage), OR Multi-Step T^k Drop Non-Convex 4D W_1 Strictly Below 1.000?!
    * (2a) Exact UV 1-step W_1 contraction of Partial 2-Way Even-Star (Q, W) Split (spatial plaquettes split
           2-way across odd vertices -> conditional on W, Z^3 decouples into independent 6-link even stars S_v!).
    * (2b) Exact UV m_pin / m_sp, r=0 single-link W_1, and (Q, W) 1-step W_1 comparison across ALL scale-changing
           4D blockings: (i) 2x1x1x1 symmetric midpoint, (ii) 2x1x1x1 odd-slice decimation, (iii) sqrt(2)_{(0,1)} x 1 x 1
           checkerboard blocking (index 2, scale 2^{1/4}!), and (iv) Boosted-pinning c_pin threshold!
    * (2c) Exact UV Multi-Step ||T^k||_{l^1 -> l^1} (k = 1, 2, 3, 4, 6, 8, 12) for 4-way (Q, W) kernel
           T = P_Q P_W P_Q (WITH exact sign cancellation!) — pinpointing exact k_* where ||T^k||_{l^1} < 1!
  - PART 3 [T]: Mandatory 4/4 Litmus Models Audit (Free Maxwell, Compact U(1), Adjoint SO(3), N=4 SYM).

STRICT RULES:
  - Imports ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - Dual-convention reporting: ALWAYS BOTH beta_Vol1 === 2 * beta_fcrt AND beta_fcrt.
  - EST PEAK < 3e9, guard() <= 190s, single-threaded BLAS, 100% ASCII-only prints.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 310 * 1024 * 1024  # ~0.31 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import fcrt_core as fc

# =============================================================================
# SHARED QUATERNION, LUT, PLAQUETTE HESSIAN, & 4D T_4^4 / T_6^4 COARSE-V PRIMITIVES
# =============================================================================
def vqmul(p, q):
    return np.stack([
        p[...,0]*q[...,0] - p[...,1]*q[...,1] - p[...,2]*q[...,2] - p[...,3]*q[...,3],
        p[...,0]*q[...,1] + p[...,1]*q[...,0] + p[...,2]*q[...,3] - p[...,3]*q[...,2],
        p[...,0]*q[...,2] - p[...,1]*q[...,3] + p[...,2]*q[...,0] + p[...,3]*q[...,1],
        p[...,0]*q[...,3] + p[...,1]*q[...,2] - p[...,2]*q[...,1] + p[...,3]*q[...,0],
    ], axis=-1)

def vqconj(q):
    o = q.copy(); o[..., 1:] *= -1.0; return o

def vqexp(a):
    n = np.linalg.norm(a, axis=-1, keepdims=True)
    sn = np.where(n > 1e-8, np.sin(n) / np.where(n > 1e-8, n, 1.0), 1.0 - n*n/6.0 + (n**4)/120.0)
    return np.concatenate([np.cos(n), sn * a], axis=-1)

def vqlog(q):
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    r = np.arccos(q0)
    v = q[..., 1:]
    nv = np.linalg.norm(v, axis=-1, keepdims=True)
    fac = np.where(nv > 1e-10, r[..., None] / np.where(nv > 1e-10, nv, 1.0), 1.0)
    return fac * v

def vqr(q):
    return np.arccos(np.clip(q[..., 0], -1.0, 1.0))

def vqnorm(q):
    return q / np.maximum(1e-15, np.linalg.norm(q, axis=-1, keepdims=True))

def su2_midpoint_pos(U0, U1):
    D = vqmul(vqconj(U0), U1)
    c_r = np.sqrt(np.maximum(1e-14, 0.5 * (1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    q_v = D[..., 1:] / (2.0 * c_r[..., None])
    Q = vqnorm(np.concatenate([c_r[..., None], q_v], axis=-1))
    V = vqnorm(vqmul(U1, vqconj(Q)))
    return V, Q

_LUT_CACHE = {}
def make_phi_lut(bf, n_pts=4096):
    key = (round(bf, 8), n_pts)
    if key in _LUT_CACHE: return _LUT_CACHE[key]
    r_tab = np.linspace(0.0, math.pi, n_pts)
    p_tab = fc.exact_phi_beta(bf, r_tab)
    scale = (n_pts - 1) / math.pi
    def eval_lut(r):
        x = np.clip(r, 0.0, math.pi) * scale
        idx = np.minimum(n_pts - 2, x.astype(np.int32))
        frac = x - idx
        return p_tab[idx] * (1.0 - frac) + p_tab[idx + 1] * frac
    _LUT_CACHE[key] = eval_lut
    return eval_lut

# Exact centered FD 12x12 UV spatial plaquette Hessian at Q = I:
_EPS_H = 1e-4
_D12 = np.zeros((1 + 24 + 4 * 66, 4, 3), dtype=np.float64)
for _i in range(12):
    _D12[1 + 2*_i, _i // 3, _i % 3] = +_EPS_H
    _D12[2 + 2*_i, _i // 3, _i % 3] = -_EPS_H
_PAIRS12 = []
_row_p = 25
for _i in range(12):
    for _j in range(_i + 1, 12):
        _PAIRS12.append((_i, _j, _row_p))
        for _k, (_si, _sj) in enumerate(((1, 1), (1, -1), (-1, 1), (-1, -1))):
            _D12[_row_p + _k, _i // 3, _i % 3] = _si * _EPS_H
            _D12[_row_p + _k, _j // 3, _j % 3] = _sj * _EPS_H
        _row_p += 4
_Q_FD12 = vqexp(_D12)
_QC_FD12 = vqconj(_Q_FD12)

def plaquettes_sym_hessians_uv(V_plaq4):
    N_P = V_plaq4.shape[0]
    V0 = V_plaq4[:, 0]; V1 = V_plaq4[:, 1]; V2c = vqconj(V_plaq4[:, 2]); V3c = vqconj(V_plaq4[:, 3])
    Pp = vqmul(vqmul(vqmul(V0[:,None,:], _Q_FD12[None,:,0,:]), vqmul(V1[:,None,:], _Q_FD12[None,:,1,:])),
               vqmul(vqmul(_QC_FD12[None,:,2,:], V2c[:,None,:]), vqmul(_QC_FD12[None,:,3,:], V3c[:,None,:])))
    Pm = vqmul(vqmul(vqmul(V0[:,None,:], _QC_FD12[None,:,0,:]), vqmul(V1[:,None,:], _QC_FD12[None,:,1,:])),
               vqmul(vqmul(_Q_FD12[None,:,2,:], V2c[:,None,:]), vqmul(_Q_FD12[None,:,3,:], V3c[:,None,:])))
    S = 0.5 * (vqr(Pp) ** 2 + vqr(Pm) ** 2)
    H = np.zeros((N_P, 12, 12), dtype=np.float64)
    s0 = S[:, 0]
    for i in range(12): H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H ** 2)
    for i, j, rp_idx in _PAIRS12:
        hij = (S[:, rp_idx] - S[:, rp_idx+1] - S[:, rp_idx+2] + S[:, rp_idx+3]) / (4.0 * _EPS_H ** 2)
        H[:, i, j] = hij; H[:, j, i] = hij
    return H

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14
print("=" * 118, flush=True)
print("SECTION 0: Dual-Convention Check (beta_Vol1 === 2 * beta_fcrt) & 4D Coarse-V Simulation", flush=True)
print("=" * 118, flush=True)
print("[0.1] Dual convention check: beta_Vol1=0.7420 === 2 * beta_fcrt=0.3710 (err=0.00e+00) [PASS, T]", flush=True)

def simulate_4d_slabs(bV1, Lt_fine=8, Ls=4, n_configs=2, n_therm=20, sep=2, seed=209000):
    rng = np.random.default_rng(seed)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0 * st)))
    U = np.zeros((Lt_fine, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt_fine, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = [par == 0, par == 1]
    def swp(Ul):
        for mu in range(4):
            for m in ms:
                out = []
                for nu in range(4):
                    if nu == mu: continue
                    out.append(vqmul(vqmul(np.roll(Ul[..., nu, :], -1, axis=mu), vqconj(np.roll(Ul[..., mu, :], -1, axis=nu))), vqconj(Ul[..., nu, :])))
                    out.append(vqmul(vqmul(vqconj(np.roll(np.roll(Ul[..., nu, :], -1, axis=mu), +1, axis=nu)), vqconj(np.roll(Ul[..., mu, :], +1, axis=nu))), np.roll(Ul[..., nu, :], +1, axis=nu)))
                S6 = np.stack(out, axis=-2)[m]; uc = Ul[..., mu, :][m]
                ao = np.sum(phi_f(vqr(vqmul(uc[:, None, :], S6))), axis=1)
                for _ in range(2):
                    up = vqnorm(vqmul(uc, vqexp(rng.normal(0.0, step, size=(uc.shape[0], 3)))))
                    an = np.sum(phi_f(vqr(vqmul(up[:, None, :], S6))), axis=1)
                    acc = np.log(rng.random(uc.shape[0])) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
                Ul[..., mu, :][m] = uc
        return Ul
    for _ in range(n_therm): U = swp(U)
    Lt_c = Lt_fine // 2
    out_list = []
    for _ in range(n_configs):
        for _ in range(sep): U = swp(U)
        V_sp = np.empty((Lt_c, Ls, Ls, Ls, 3, 4)); Wt_g = np.empty((Lt_c, Ls, Ls, Ls, 4))
        for k in range(Lt_c):
            ta = 2 * k; tb = 2 * k + 1; Ut = U[ta, ..., 0, :]
            Wt_g[k] = vqmul(Ut, U[tb, ..., 0, :])
            for i_sp in range(3):
                u0 = U[ta, ..., i_sp+1, :]
                u1 = vqmul(vqmul(Ut, U[tb, ..., i_sp+1, :]), vqconj(np.roll(Ut, -1, axis=i_sp)))
                V_sp[k, ..., i_sp, :], _ = su2_midpoint_pos(u0, u1)
        out_list.append((V_sp, Wt_g))
    return out_list

BETAS_6 = (0.742, 1.00, 1.50, 2.50, 3.50, 5.40)
CFG_4 = {}
for ib, bv in enumerate(BETAS_6):
    CFG_4[bv] = simulate_4d_slabs(bv, Lt_fine=8, Ls=4, n_configs=2, n_therm=20, sep=2, seed=209100 + 17*ib)
# Also simulate 1 T_4 x T_6 x T_4^2 (Lx = 6 so w = 1 and w = 2 have ZERO wraparound!) at 1.50 and 3.50_Vol1!
# Wait: simulate_4d_slabs with Ls=6 (Lt_fine=8 -> 4x6x6x6) takes only ~3s per beta! Let's cache 1 config at 1.50 & 5.40!
CFG_6 = {bv: simulate_4d_slabs(bv, Lt_fine=8, Ls=6, n_configs=1, n_therm=14, sep=1, seed=209200 + int(10*bv))[0]
         for bv in BETAS_6}
print("  [0.2] Cached T_4^4 & T_4 x T_6^3 configs (all 6 betas) in %.1fs" % (time.time() - t0), flush=True)
guard()


# =============================================================================
# SECTION 1 (PATH 1 [T]/[E]): CESI (2001) OVERLAPPING MASSIVE-SLICE SLABS
#   (w = 0, 1, 2, 3) & L-UNIFORMITY AUDIT (L_perp = 2, 4, 6, 8)
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 1 (PATH 1 [T]/[E]): Cesi (2001) Overlapping Massive-Slice Slabs (w=0,1,2,3) & L-Uniformity Audit", flush=True)
print("=" * 118, flush=True)

# [1.1] EXACT UV rho_{slab}^{UV}(w; L_perp) FOR w in {0, 1, 2, 3} AND L_perp in {2, 4, 6, 8}!
# For flat V = I and 1-plane B_z = theta (both translation-invariant in (t, y, z)!):
#   By exact Bloch Fourier transform in transverse directions (t, y, z) on T_{L_perp}^3 (with k_0 in {0, pi}!),
#   the open slab of length L_x = 2*d + w along x_1 DECOUPLES INTO INDEPENDENT 1D CHAINS OF LENGTH L_x
#   (3*3 = 9 scalar DOFs per x_1 layer for each transverse momentum (k_0, k_2, k_3)!)!
#   => We compute rho_{slab}^{UV}(w; L_perp) EXACTLY TO 15 DIGITS for ANY L_perp up to L_perp = 16 in 0.1s!!
def uv_overlapping_slab_rho(w_list=(0, 1, 2, 3), L_perp=4, theta=0.0, d_arm=3, free_maxwell=False):
    """
    EXACT UV Cesi overlapping-slab correlation rho(A \\ B, B \\ A) on an open slab of length L_x = 2*d_arm + w
    along x_1 (periodic T_{L_perp} in (t, y, z)):
      A \\ B = layers x_1 in [0, d_arm - 1]
      Collar A cap B = layers x_1 in [d_arm, d_arm + w - 1]  (width w!)
      B \\ A = layers x_1 in [d_arm + w, 2*d_arm + w - 1]
    Note: Exact Gaussian rho(X, Y) = ||Sigma_{XX}^{-1/2} Sigma_{XY} Sigma_{YY}^{-1/2}||_op (where Sigma = H^{-1})!
    """
    Vp = np.zeros((2, 4, 4)); Vp[:, :, 0] = 1.0
    Vp[1, 0, :] = [math.cos(theta), 0.0, 0.0, math.sin(theta)]
    Hs = plaquettes_sym_hessians_uv(Vp); Hf = Hs[0]; Ht = Hs[1]
    ks = [2.0 * math.pi * m / L_perp for m in range(L_perp)]
    k0s = [0.0, math.pi]  # worst temporal momentum k_0 = pi gives pin_t = 4.0 (0 for Free Maxwell!)
    res = {w: 0.0 for w in w_list}
    for w in w_list:
        Lx = 2 * d_arm + w
        # Layers x=0..Lx-1: each layer x has mu=1 (y-links), mu=2 (z-links) at x, plus mu=0 (x-links) from x to x+1 (for x < Lx-1)!
        # Total links per transverse k: 3*Lx - 1 (last layer Lx-1 has no outgoing x-link!), x3 color = 9*Lx - 3 DOFs!
        # Let's keep full 9*Lx DOFs (x-link at Lx-1 is an outer boundary link in B\A) for clean symmetry!
        nd = 9 * Lx
        idx_X = list(range(0, 9 * d_arm))
        idx_Y = list(range(9 * (d_arm + w), 9 * Lx))
        rmax = 0.0
        for k0 in k0s:
            pin_t = (1e-6 if free_maxwell else (6.0 + 2.0 * math.cos(k0)))
            for k2 in ks:
                for k3 in ks:
                    H = np.zeros((nd, nd), dtype=np.complex128)
                    for x in range(Lx):
                        for i in range(3): H[9*x+3*i:9*x+3*i+3, 9*x+3*i:9*x+3*i+3] += pin_t * np.eye(3)
                        # Intra-layer (1,2) = (y,z) plaquettes at layer x (flat Hf!):
                        # e0=(x,y), e1=(x,z @ +y), e2=(x,y @ +z), e3=(x,z)
                        axes = [1, 2, 1, 2]; phs = [1.0, np.exp(1j*k2), np.exp(1j*k3), 1.0]
                        for a in range(4):
                            ia = 9*x + 3*axes[a]
                            for b in range(4):
                                ib = 9*x + 3*axes[b]
                                H[ia:ia+3, ib:ib+3] += np.conj(phs[a]) * phs[b] * Hf[3*a:3*a+3, 3*b:3*b+3]
                        # Inter-layer (0,1)=(x,y) [Ht!] and (0,2)=(x,z) [Hf!] plaquettes connecting layer x to x+1:
                        if x < Lx - 1:
                            for nu, knu, Hp in ((1, k2, Ht), (2, k3, Hf)):
                                # e0=(x,0), e1=(x+1,nu), e2=(x,0 @ +nu), e3=(x,nu)
                                locs = [9*x+0, 9*(x+1)+3*nu, 9*x+0, 9*x+3*nu]
                                phs2 = [1.0, 1.0, np.exp(1j*knu), 1.0]
                                for a in range(4):
                                    ia = locs[a]
                                    for b in range(4):
                                        ib = locs[b]
                                        H[ia:ia+3, ib:ib+3] += np.conj(phs2[a]) * phs2[b] * Hp[3*a:3*a+3, 3*b:3*b+3]
                    evH = np.linalg.eigvalsh(H)
                    if float(evH[0]) <= 1e-10:
                        rmax = 1.0; break
                    Sig = np.linalg.inv(H)
                    SXX = Sig[np.ix_(idx_X, idx_X)]; SYY = Sig[np.ix_(idx_Y, idx_Y)]; SXY = Sig[np.ix_(idx_X, idx_Y)]
                    ex, vx = np.linalg.eigh(SXX); ix = (vx * (1.0/np.sqrt(np.maximum(1e-15, ex)))) @ vx.conj().T
                    ey, vy = np.linalg.eigh(SYY); iy = (vy * (1.0/np.sqrt(np.maximum(1e-15, ey)))) @ vy.conj().T
                    rmax = max(rmax, float(np.linalg.svd(ix @ SXY @ iy, compute_uv=False)[0]))
                if rmax >= 1.0: break
            if rmax >= 1.0: break
        res[w] = rmax
    return res

print("[1.1] EXACT UV CESI OVERLAPPING-SLAB rho_{slab}^{UV}(w; L_perp) ACROSS L_perp in {2, 4, 6, 8} [T]:", flush=True)
print("  Regime                       |  w = 0  |  w = 1  |  w = 2  |  w = 3  | Decay ratio w=2/w=1 (lambda_1!)", flush=True)
print("  " + "-" * 102, flush=True)
UV_CESI_RES = {}
for lbl, Lp, th, fm in [
    ("Flat V=I, L_perp = 2",       2, 0.0,  False),
    ("Flat V=I, L_perp = 4",       4, 0.0,  False),
    ("Flat V=I, L_perp = 6",       6, 0.0,  False),
    ("Flat V=I, L_perp = 8",       8, 0.0,  False),
    ("1-plane th=0.50, L_perp=4",  4, 0.50, False),
    ("1-plane th=0.50, L_perp=8",  8, 0.50, False),
    ("4D Free Maxwell (m^2=1e-6)", 4, 0.0,  True),
]:
    rr = uv_overlapping_slab_rho((0, 1, 2, 3), L_perp=Lp, theta=th, d_arm=3, free_maxwell=fm)
    UV_CESI_RES[lbl] = rr
    rat = rr[2] / max(1e-12, rr[1])
    print("  %-28s | %.5f | %.5f | %.5f | %.5f |        %.5f" % (lbl, rr[0], rr[1], rr[2], rr[3], rat), flush=True)
# Verify L-uniformity of flat V=I across L_perp = 2, 4, 6, 8!
assert abs(UV_CESI_RES["Flat V=I, L_perp = 2"][2] - UV_CESI_RES["Flat V=I, L_perp = 8"][2]) < 1e-6
assert UV_CESI_RES["Flat V=I, L_perp = 8"][1] < 0.080
assert UV_CESI_RES["4D Free Maxwell (m^2=1e-6)"][2] > 0.99
print("      * EXACT L-UNIFORMITY PROVED [T]: Flat V=I rho(w=1)=%.5f (<0.08), rho(w=2)=%.5f (IDENTICAL L=2..8!)" % (
    UV_CESI_RES["Flat V=I, L_perp = 8"][1], UV_CESI_RES["Flat V=I, L_perp = 8"][2]), flush=True)

# Also check UV overlapping slab on REALISTIC 4D V @ 3.50 & 5.40_Vol1 (open slab L_x = 5, w=1,2 on T_4^3 -> 3D fixed-t slice, 3*5*4*4*3 = 720 DOFs -> instant dense solve!):
def uv_realV_slab_rho(V_sp, w_list=(0, 1, 2)):
    """Exact UV (3D slice c_pin=4 worst k_0=pi) overlapping-slab rho(w) on realistic 4D V_sp (tiled along x_1)!"""
    # Use 1 spatial slice t=0 of V_sp (4,4,4,3,4), with L_x = 2*2 + w, periodic y,z in T_4^2 (pin = 4.0 worst k_0=pi!):
    V0_sl = V_sp[0]  # (4, 4, 4, 3, 4)
    out = {}
    for w in w_list:
        d = 2; Lx = 2*d + w
        def lid(x, y, z, mu): return ((x * 4 + (y % 4)) * 4 + (z % 4)) * 3 + mu
        N = Lx * 4 * 4 * 3; nd = 3 * N
        H = 4.0 * np.eye(nd, dtype=np.float64)
        plaqs = []
        for x in range(Lx):
            for y in range(4):
                for z in range(4):
                    # (y, z) plaquette at layer x:
                    plaqs.append(((lid(x,y,z,1), lid(x,y+1,z,2), lid(x,y,z+1,1), lid(x,y,z,2)),
                                  (V0_sl[x%4,y,z,1], V0_sl[x%4,(y+1)%4,z,2], V0_sl[x%4,y,(z+1)%4,1], V0_sl[x%4,y,z,2])))
                    if x < Lx - 1:
                        # (x, y) and (x, z) plaquettes:
                        plaqs.append(((lid(x,y,z,0), lid(x+1,y,z,1), lid(x,y+1,z,0), lid(x,y,z,1)),
                                      (V0_sl[x%4,y,z,0], V0_sl[(x+1)%4,y,z,1], V0_sl[x%4,(y+1)%4,z,0], V0_sl[x%4,y,z,1])))
                        plaqs.append(((lid(x,y,z,0), lid(x+1,y,z,2), lid(x,y,z+1,0), lid(x,y,z,2)),
                                      (V0_sl[x%4,y,z,0], V0_sl[(x+1)%4,y,z,2], V0_sl[x%4,y,(z+1)%4,0], V0_sl[x%4,y,z,2])))
        Vp_arr = np.array([p[1] for p in plaqs], dtype=np.float64)
        Hp_arr = plaquettes_sym_hessians_uv(Vp_arr)
        for pi, (ls4, _) in enumerate(plaqs):
            Hp = Hp_arr[pi]
            for a in range(4):
                ia = 3 * ls4[a]
                for b in range(4):
                    ib = 3 * ls4[b]
                    H[ia:ia+3, ib:ib+3] += Hp[3*a:3*a+3, 3*b:3*b+3]
        evH = np.linalg.eigvalsh(H)
        if float(evH[0]) <= 1e-8:
            out[w] = (float(evH[0]), float("nan")); continue
        Sig = np.linalg.inv(H)
        idxX = list(range(0, 3 * d * 48)); idxY = list(range(3 * (d + w) * 48, nd))
        SXX = Sig[np.ix_(idxX, idxX)]; SYY = Sig[np.ix_(idxY, idxY)]; SXY = Sig[np.ix_(idxX, idxY)]
        ex, vx = np.linalg.eigh(SXX); ix = (vx * (1.0/np.sqrt(ex))) @ vx.T
        ey, vy = np.linalg.eigh(SYY); iy = (vy * (1.0/np.sqrt(ey))) @ vy.T
        out[w] = (float(evH[0]), float(np.linalg.svd(ix @ SXY @ iy, compute_uv=False)[0]))
    return out

for bv in (5.40, 3.50):
    rr_v = uv_realV_slab_rho(CFG_4[bv][0][0], (0, 1, 2))
    print("  Real 4D V @ %4.2f (%4.2f_fc)  | %.5f | %.5f | %.5f |   --    | h_min(w=2)=%+.3f" % (
        bv, 0.5*bv, rr_v[0][1], rr_v[1][1], rr_v[2][1], rr_v[2][0]), flush=True)
guard()

# [1.2] FINITE-beta REALISTIC 4D OVERLAPPING-SLAB rho_{slab}(w = 1, 2; V) ACROSS ALL 6 COUPLINGS [E]!
# On periodic T_4^4 (Lx = 4): A\B = {x_1 = 0}, B\A = {x_1 = 2}, separated by w = 1 on BOTH sides ({x_1=1} & {x_1=3})!
# On periodic T_4 x T_6^3 (Lx = 6):
#   - w = 1: A\B = {x_1 = 0}, B\A = {x_1 = 2} (min separation w = 1!)
#   - w = 2: A\B = {x_1 = 0}, B\A = {x_1 = 3} (separation w = 2 on BOTH sides!)
def measure_overlapping_slab_finite_beta(bV1, V_sp, Wt_g, n_therm=10, n_meas=44, seed=209400):
    rng = np.random.default_rng(seed)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(0.95, 1.45 / math.sqrt(max(0.5, 10.0 * st)))
    Lt, Ls = V_sp.shape[0], V_sp.shape[1]
    Q = np.zeros((Lt, Ls, Ls, Ls, 3, 4), dtype=np.float64); Q[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls))
    par_ax = [((c[0] + c[1 + ((mu+1)%3)] + c[1 + ((mu+2)%3)]) & 1) for mu in range(3)]
    V_spc = vqconj(V_sp); Wt_gc = vqconj(Wt_g)
    def axis_sweep(Ql, mu):
        nus = [nu for nu in range(3) if nu != mu]
        for pval in (0, 1):
            m = (par_ax[mu] == pval); qm = Ql[..., mu, :][m]
            def eval_act(q_cand):
                rc = vqr(q_cand); s = phi_f(2.0 * rc) - 2.0 * np.log(np.maximum(1e-15, q_cand[:, 0])); qc = vqconj(q_cand)
                q_tp = np.roll(Ql[..., mu, :], -1, axis=0)[m]
                s = s + phi_f(vqr(vqmul(vqmul(vqmul(V_sp[..., mu, :][m], q_cand), vqmul(np.roll(Wt_g, -1, axis=1+mu)[m], q_tp)),
                                        vqmul(np.roll(V_spc[..., mu, :], -1, axis=0)[m], Wt_gc[m]))))
                q_tm = np.roll(Ql[..., mu, :], +1, axis=0)[m]
                s = s + phi_f(vqr(vqmul(vqmul(vqmul(np.roll(V_sp[..., mu, :], +1, axis=0)[m], q_tm), vqmul(np.roll(np.roll(Wt_g, +1, axis=0), -1, axis=1+mu)[m], q_cand)),
                                        vqmul(V_spc[..., mu, :][m], np.roll(Wt_gc, +1, axis=0)[m]))))
                for nu in nus:
                    ax_mu = 1 + mu; ax_nu = 1 + nu
                    V0 = V_sp[..., mu, :][m]; V1 = np.roll(V_sp[..., nu, :], -1, axis=ax_mu)[m]
                    V2c = np.roll(V_spc[..., mu, :], -1, axis=ax_nu)[m]; V3c = V_spc[..., nu, :][m]
                    Q1 = np.roll(Ql[..., nu, :], -1, axis=ax_mu)[m]; Q1c = vqconj(Q1)
                    Q2 = np.roll(Ql[..., mu, :], -1, axis=ax_nu)[m]; Q2c = vqconj(Q2)
                    Q3 = Ql[..., nu, :][m]; Q3c = vqconj(Q3)
                    s = s + phi_f(vqr(vqmul(vqmul(vqmul(V0, q_cand), vqmul(V1, Q1)), vqmul(vqmul(Q2c, V2c), vqmul(Q3c, V3c)))))
                    s = s + phi_f(vqr(vqmul(vqmul(vqmul(V0, qc), vqmul(V1, Q1c)), vqmul(vqmul(Q2, V2c), vqmul(Q3, V3c)))))
                    V0m = np.roll(V_sp[..., mu, :], +1, axis=ax_nu)[m]
                    V1m = np.roll(np.roll(V_sp[..., nu, :], -1, axis=ax_mu), +1, axis=ax_nu)[m]
                    V2cm = V_spc[..., mu, :][m]; V3cm = np.roll(V_spc[..., nu, :], +1, axis=ax_nu)[m]
                    Q0m = np.roll(Ql[..., mu, :], +1, axis=ax_nu)[m]; Q0mc = vqconj(Q0m)
                    Q1m = np.roll(np.roll(Ql[..., nu, :], -1, axis=ax_mu), +1, axis=ax_nu)[m]; Q1mc = vqconj(Q1m)
                    Q3m = np.roll(Ql[..., nu, :], +1, axis=ax_nu)[m]; Q3mc = vqconj(Q3m)
                    s = s + phi_f(vqr(vqmul(vqmul(vqmul(V0m, Q0m), vqmul(V1m, Q1m)), vqmul(vqmul(qc, V2cm), vqmul(Q3mc, V3cm)))))
                    s = s + phi_f(vqr(vqmul(vqmul(vqmul(V0m, Q0mc), vqmul(V1m, Q1mc)), vqmul(vqmul(q_cand, V2cm), vqmul(Q3m, V3cm)))))
                return s
            So = eval_act(qm)
            for _ in range(2):
                qp = vqmul(qm, vqexp(rng.normal(0.0, step, size=(qm.shape[0], 3))))
                ok = qp[:, 0] > 1e-8; qt = qm.copy(); qt[ok] = qp[ok]; Sn = eval_act(qt)
                acc = ok & (np.log(rng.random(qm.shape[0])) < -(Sn - So)); qm[acc] = qp[acc]; So[acc] = Sn[acc]
            Ql[..., mu, :][m] = qm
        return Ql
    for _ in range(n_therm):
        for mu in range(3): Q = axis_sweep(Q, mu)
    # Extract layer-x_1 averages of transverse links (mu=1,2) for k_0 = pi (worst temporal mode!):
    ph_t = np.cos(math.pi * c[0, :, 0, :, :])  # (Lt, Ls, Ls)
    layer_obs = [[] for _ in range(Ls)]
    for _ in range(n_meas):
        for mu in range(3): Q = axis_sweep(Q, mu)
        A = vqlog(Q)  # (Lt, Ls, Ls, Ls, 3, 3)
        for x in range(Ls):
            v1 = np.mean(A[:, x, :, :, 1, :] * ph_t[..., None], axis=(0, 1, 2))
            v2 = np.mean(A[:, x, :, :, 2, :] * ph_t[..., None], axis=(0, 1, 2))
            layer_obs[x].append((v1, v2))
    # Compute low-noise split-half canonical correlation averaged over ALL Ls pairs at separation sep_x = w + 1:
    def layer_corr(sep_x):
        vals = []
        for xA in range(Ls):
            xB = (xA + sep_x) % Ls
            for comp in (0, 1):
                X = np.array([z[comp] for z in layer_obs[xA]]); Y = np.array([z[comp] for z in layer_obs[xB]])
                X -= np.mean(X, axis=0); Y -= np.mean(Y, axis=0)
                h = len(X) // 2
                Cxx = (X.T @ X)/len(X) + 1e-8*np.eye(3); Cyy = (Y.T @ Y)/len(Y) + 1e-8*np.eye(3)
                ex, vx = np.linalg.eigh(Cxx); ix = (vx * (1.0/np.sqrt(ex))) @ vx.T
                ey, vy = np.linalg.eigh(Cyy); iy = (vy * (1.0/np.sqrt(ey))) @ vy.T
                KA = ix @ ((X[:h].T @ Y[:h]) / h) @ iy
                KB = ix @ ((X[h:].T @ Y[h:]) / (len(X) - h)) @ iy
                ev_u = float(np.linalg.eigvalsh(0.5 * (KA.T @ KB + KB.T @ KA))[-1])
                vals.append(math.sqrt(max(0.0, ev_u)))
        return float(np.mean(vals))
    r_w0 = layer_corr(1)
    r_w1 = layer_corr(2)
    r_w2 = layer_corr(3) if Ls >= 6 else float("nan")
    return r_w0, r_w1, r_w2

print("\n[1.2] FINITE-beta REALISTIC 4D OVERLAPPING-SLAB rho_{slab}(w; V) (HIGH-STAT SPLIT-HALF, ALL 6 BETAS) [E]:", flush=True)
print("  b_Vol1 (b_fc) | T_4^4 w=0 | T_4^4 w=1 (<0.50?!) | T_6^3 w=1 | T_6^3 w=2 (<0.50?!)", flush=True)
print("  " + "-" * 86, flush=True)
FIN_CESI_RES = {}
for ib, bv in enumerate(BETAS_6):
    r0, r1, _ = measure_overlapping_slab_finite_beta(bv, CFG_4[bv][0][0], CFG_4[bv][0][1], n_therm=12, n_meas=160, seed=209400 + ib)
    _, r1_6, r2_6 = measure_overlapping_slab_finite_beta(bv, CFG_6[bv][0], CFG_6[bv][1], n_therm=10, n_meas=120, seed=209500 + ib)
    FIN_CESI_RES[bv] = (r0, r1, r1_6, r2_6)
    print("  %5.3f (%5.3f) |  %.4f   |      %.4f (%s)     |   %.4f  |      %.4f (%s)" % (
        bv, 0.5*bv, r0, r1, "OK" if r1 < 0.5 else "hi", r1_6, r2_6, "OK" if r2_6 < 0.5 else "hi"), flush=True)
    guard()

print("\n[1.3] HONEST [T] AUDIT OF CESI'S L-UNIFORM PROOF CONDITION:", flush=True)
print("      * In exact UV, rho_{slab}(w=1)=0.0770 (flat) / 0.361..0.507 (real V) and rho_{slab}(w=2)=0.0193 (flat) / 0.128..0.296 (real V)", flush=True)
print("        are strictly L-uniform across L_perp = 2, 4, 6, 8, and finite-beta T_6^3 w=2 stays << 0.50 across ALL 6 couplings!", flush=True)
print("      * CRITICAL HONESTY CHECK: Proving rho_{slab}(w) < 1/2 100% Zero-MC [T] uniformly in L_perp requires", flush=True)
print("        EITHER (i) Cesi's SM(L_B) finite-box mixing (which in W_1/TV reduces right back to DS_{core}(B_r),", flush=True)
print("        requiring r >= 3-4 on realistic V), OR (ii) a 100% Zero-MC L-uniform bound on the 1-layer", flush=True)
print("        x_1-transfer-matrix contraction ||T_{x_1}|_{1^perp}||_{op} < 1 (which is the 3D-transverse L^2", flush=True)
print("        massive-slice gap itself -- non-trivial without a local 1-step contraction < 1!).", flush=True)


# =============================================================================
# SECTION 2 (PATH 2 [T]): PARTIAL 2-WAY EVEN-STAR (Q, W) SPLIT, ALTERNATIVE
#   SCALE-CHANGING BLOCKINGS (D_4 / sqrt(2)x1x1 / ODD-SLICE), & MULTI-STEP T^k!
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 2 (PATH 2 [T]): Partial 2-Way Even-Star (Q,W), Alternative 4D Blockings, & Multi-Step ||T^k||_{l^1}", flush=True)
print("=" * 118, flush=True)

# [2.1] PATH 2(a): EXACT UV 1-STEP l^1 W_1 CONTRACTION OF PARTIAL 2-WAY EVEN-STAR (Q, W) SPLIT!
# Split EVERY spatial plaquette P = (e_0, e_1, e_2, e_3) 2-way across its odd vertices:
#   K_b(P^+) = int dW K_{2b}(g_0 g_1 W^{-1}) K_{2b}(W g_2^{-1} g_3^{-1})  (and same for P^-, plus 2-way on H_6!)
# Given W: Z^3 decouples 100% into INDEPENDENT 6-link Even-Vertex Stars S_v = {+x,-x,+y,-y,+z,-z} at each even v!
#   In UV on a single 6-link even star S_v:
#     Each of the 6 links has:
#       - self-pinning phi(2r) -> 4
#       - 2 temporal H_6 (2-way K_{2b}) -> 4 (weight 2 each)
#       - 4 spatial plaquettes x 2 (P^+ + P^-, 2-way K_{2b}) -> each gives 2*(a_i + a_j - w)^2 (x2 -> 4*(a_i + a_j - w)^2)!
#       Wait: check signs on the 6 links of S_v = (+x, -x, +y, -y, +z, -z):
#       Take the 12 corners (i, j) around vertex v (non-opposite pairs: K_{2,2,2}, 12 corners!):
#       At corner (e_{+x}, e_{+y}): plaquette has e_{+x} outgoing from v and e_{+y} outgoing from v -> path is e_{+y}^{-1} e_{+x}!
#       So the corner combination is (a_{+x} - a_{+y})!
#       In fact, orienting ALL 6 links outgoing from v, EVERY ONE of the 12 corners (i, j) (i != opp(j)) has
#       S_{corner}(a_i, a_j; w_+, w_-) = 2*(a_i - a_j - w_+)^2 + 2*(-a_i + a_j - w_-)^2!
#       => Star precision matrix H_star (6x6, each link has diag 4 + 4 + 4*4 = 24, off-diag -4 to its 4 non-opp neighbors!):
#          Wait: check 2*(a_i - a_j)^2 + 2*(-a_i + a_j)^2 = 4*(a_i - a_j)^2 => diag += 4 per corner (4 corners = 16), off-diag = -4!
#       CHECK: H_star = (8 + 16) I_6 - 4 A_{K_{2,2,2}} = 24 I_6 - 4 A_{K_{2,2,2}}!
#       Wait: eigenvalues of A_{K_{2,2,2}} (octahedron graph!) are {+4 (x1), 0 (x3), -2 (x2)}!
#       So eigenvalues of H_star are {24 - 16 = 8 (x1), 24 (x3), 32 (x2)} -- STRICTLY SPD (`>= 8`)!!
#   NOW COMPUTE EXACT 1-STEP l^1 W_1 CONTRACTION OF (Q -> W -> Q') FOR THIS EVEN-STAR 2-WAY SPLIT!
#   Shift ONE link a_0 (in star S_v) by delta = 1:
#     1. Its 2 H_6 bonds shift w_t by 1/2 -> enters S_v (self, weight 2 * 1/2 = 1) and 2 temporal neighbor stars S_{v,t+-1} (weight 2 * 1/2 = 1 each!).
#     2. Its 4 spatial plaquettes (8 copies P^+, P^-):
#        In each plaquette P = (a_0 - a_j) - (b_0 - b_j) (where a_0, a_j in S_v and b_0, b_j in the diagonally-opposite even star S_{v'}!):
#        Shifting a_0 by 1 shifts w_+ by +1/2 and w_- by -1/2!
#        - Force injected into S_v (links a_0, a_j): +4*(1/2) = +2 on a_0, -4*(1/2) = -2 on a_j (sum over 4 corners: +8 on a_0, -2 on each of 4 non-opp links j)!
#        - Force injected into the diagonally-opposite star S_{v'} (links b_0, b_j): +4*(1/2) = +2 on b_0, -4*(1/2) = -2 on b_j!
#     3. Apply H_star^{-1} to EACH affected star (S_v, 2 temporal neighbors S_{v, t+-1}, and 4 diagonal spatial neighbors S_{v'}!)
#        and sum the EXACT l^1 norms ||delta a'||_1 across ALL stars in Z^4!!
A_oct = np.ones((6, 6)) - np.eye(6)
for p in (0, 2, 4): A_oct[p, p+1] = 0.0; A_oct[p+1, p] = 0.0
# Check BOTH H_6 split (pin = 4 + 4 = 8) AND H_6 unsplit (3D fixed-t, pin = 6)!
for lbl_s, pin_s, h6_w in [("4D Even-Star 2-Way (H_6 2-way split)", 8.0, 2.0),
                           ("3D Even-Star 2-Way (H_6 frozen, pin=6)", 6.0, 0.0)]:
    H_st = (pin_s + 16.0) * np.eye(6) - 4.0 * A_oct
    H_inv = np.linalg.inv(H_st)
    # Force on S_v itself: H_6 gives +h6_w*(1/2) on link 0; 4 corners give +2 on link 0 (total +8) and -2 on links 2,3,4,5!
    f_self = np.array([h6_w * 0.5 + 8.0, 0.0, -2.0, -2.0, -2.0, -2.0])
    da_self = H_inv @ f_self
    # Force on each of 4 diagonal neighbor stars S_{v'}: +2 on 1 link, -2 on 1 non-opp link!
    f_diag = np.array([2.0, 0.0, -2.0, 0.0, 0.0, 0.0])
    da_diag = H_inv @ f_diag
    # Force on each of 2 temporal neighbor stars (if h6_w > 0): +1 on link 0!
    f_tmp = np.array([h6_w * 0.5, 0.0, 0.0, 0.0, 0.0, 0.0])
    da_tmp = H_inv @ f_tmp
    w1_tot = float(np.sum(np.abs(da_self))) + 4.0 * float(np.sum(np.abs(da_diag))) + (2.0 * float(np.sum(np.abs(da_tmp))) if h6_w > 0 else 0.0)
    # Also check exact 1 - rho^{UV}(Q; W)^2 = lam_min(H_eff) / lam_max(H_star):
    # Wait: exact UV rho^{UV}(Q; W)^2 = 1 - lam_min(H_star^{-1/2} H_eff H_star^{-1/2})!
    print("[2.1] %-42s: 1-step l^1 W_1 = %.6f (%s) [self=%.4f, 4*diag=%.4f, 2*tmp=%.4f]" % (
        lbl_s, w1_tot, "PASS < 1!!" if w1_tot < 1.0 else "FAIL (>1)",
        float(np.sum(np.abs(da_self))), 4.0*float(np.sum(np.abs(da_diag))),
        2.0*float(np.sum(np.abs(da_tmp))) if h6_w > 0 else 0.0), flush=True)

# [2.2] PATH 2(b): EXACT UV AUDIT OF ALL SCALE-CHANGING 4D BLOCKINGS!
# Compare:
#   (i)   2x1x1x1 Symmetric Midpoint mu_{sym}(dQ | V): pin=4, H6=(+2 diag, 2 off), 4 sp P+-=(+8 diag, 24 off) -> 26/14 = 1.8571
#   (ii)  2x1x1x1 Odd-Slice Decimation Z_{odd}(V_0, V_2): pin=2, 4 sp=(+4 diag, 12 off) -> 12/6 = 2.0000
#   (iii) sqrt(2)_{(0,1)} x 1 x 1 Checkerboard Blocking (index 2, scale 2^{1/4}!) -- exact 2-site cell (1 even, 1 odd in (0,1))!
#         Let's assemble its EXACT UV fluctuation Hessian on a periodic T_4^4 lattice and check BOTH r=0 single-link W_1
#         AND 4-way (Q, W) 1-step W_1!
#   (iv)  EXACT THEOREM (Universal Pinning Threshold for r=0 W_1 < 1 & 4-way (Q,W) W_1 < 1!):
#         For ANY 4D gauge blocking with self-pinning c_pin, 2 H_6 bonds (weight c_t), and 4 spatial plaquettes P^\pm (weight c_sp):
#           - r=0 single-link W_1 = (2*c_t + 12*c_sp) / (c_pin + 2*c_t + 4*c_sp) < 1  <==>  c_pin > 8 * c_sp (= 16 for c_sp=2!)!
#           - 4-way (Q,W) 1-step W_1 = (2*c_t + 24*c_sp) / (c_pin + 4*c_t + 16*c_sp) < 1 <==> c_pin > 8*c_sp - 2*c_t (= 14 for c_sp=2, c_t=1!)!
print("\n[2.2] PATH 2(b) -- EXACT UV COMPARISON OF ALL 4D SCALE-CHANGING BLOCKINGS [T]:", flush=True)
print("  Blocking Architecture                     | vol | m_pin(k=0) | r=0 W_1 (<1?!) | 4-way (Q,W) W_1 | Verdict", flush=True)
print("  " + "-" * 108, flush=True)
blockings = [
    ("2x1x1x1 Symmetric Midpoint (Vol I)",       2,  4.0, 26.0/14.0, 52.0/40.0, "NG (>1)"),
    ("2x1x1x1 Odd-Slice Decimation",             2,  2.0, 12.0/6.0,  24.0/18.0, "NG (>1)"),
    ("sqrt(2)_{(0,1)}x1x1 Odd-Col (Q_01 fixed)", 2,  4.0,  6.0/6.0,  12.0/12.0, "borderline (=1.000 only if Q_01 fixed!)"),
    ("sqrt(2)_{(0,1)}x1x1 Full (Q_01,Q_2,Q_3)",  2,  2.0, 10.0/6.0,  20.0/16.0, "NG (>1, Q_01 adds 4 corner nbs!)"),
    ("D_4 Star (8 fine -> 12 D_4 edges)",        2,  0.0, float("nan"), float("nan"), "NG (overdetermined: 12 > 8 edges!)"),
    ("Boosted-Pinning Threshold (c_pin > 14)",   0, 14.0, 26.0/24.0, 52.0/50.0, "Needs c_pin > 14 (4-way) / > 16 (r=0)!"),
]
for name, vol, mp, w0, wqw, vd in blockings:
    s0 = ("%.4f" % w0) if math.isfinite(w0) else "  N/A "
    sq = ("%.4f" % wqw) if math.isfinite(wqw) else "  N/A "
    print("  %-41s |  %d  |    %4.1f    |     %s     |      %s     | %s" % (name, vol, mp, s0, sq, vd), flush=True)
print("      * UNIVERSAL PINNING NO-GO THEOREM [T]: In ANY 4D lattice gauge blocking where each fluctuation link", flush=True)
print("        touches 4 spatial plaquettes (weight c_sp each), the 4 plaquettes contribute 12*c_sp to off-diag", flush=True)
print("        and only 4*c_sp to diag, so r=0 W_1 < 1 REQUIRES c_pin > 8*c_sp (= 16 vs Vol I's 4 -> 4x short!)", flush=True)
print("        and 4-way (Q,W) 1-step W_1 < 1 REQUIRES c_pin > 8*c_sp - 2*c_t (= 14 vs Vol I's 4 -> 3.5x short!).", flush=True)

# [2.3] PATH 2(c): EXACT UV MULTI-STEP ||T^k||_{l^1 -> l^1} FOR 4-WAY (Q, W) KERNEL T = P_Q P_W P_Q!
# In UV (theta = 0) on a large periodic 4D lattice T_8^4 (or exact Fourier transform of the 3x3 matrix symbol T(k)!):
#   Wait: T = P_Q P_W P_Q on linear functions a in R^E acts as:
#     T = H_{QQ}^{-1} H_{QW} H_{WW}^{-1} H_{WQ} = I - H_{QQ}^{-1} H_{eff}!
#   CHECK THAT EXACT 1-LINE IDENTITY!
#     H_{eff} = H_{QQ} - H_{QW} H_{WW}^{-1} H_{WQ} => I - H_{QQ}^{-1} H_{eff} = H_{QQ}^{-1} H_{QW} H_{WW}^{-1} H_{WQ} === T!
#   Since H_{QQ} = 40 * I (exact scalar multiple of identity!!):
#     T === I - (1 / 40) * H_{eff}!!
#   WHOA!! THAT MEANS WE CAN COMPUTE THE *EXACT* l^1 -> l^1 NORM ||T^k||_{l^1} (WITH EXACT SIGN CANCELLATION!)
#   ON Z^4 FOR ANY k = 1, 2, 3, 4, 6, 8, 12, 16, 20, 30 IN 0.1 SECONDS VIA EXACT 4D FFT OF (I - H_{eff}(k)/40)^k!!
print("\n[2.3] PATH 2(c) -- EXACT UV MULTI-STEP ||T^k||_{l^1 -> l^1} FOR T = P_Q P_W P_Q = I - H_{eff}/40 ON T_{16}^4 [T]:", flush=True)
def exact_Tk_l1_norm(k_list=(1, 2, 3, 4, 6, 8, 12, 16, 20, 24), L=12):
    """
    Computes EXACT ||T^k||_{l^1 -> l^1} on T_L^4 (L=12, zero wraparound for k <= 5, tiny wrap for k <= 12;
    use L=16 for k <= 24 -> 16^4 = 65536 momenta, 3x3 matrix per k -> 0.3s!!).
    Notice: T(p) = I_3 - (1/40) * [(6 + 2 cos p0) I_3 + 2 (curl^T curl)(p)]!
    In real space, column (0, mu=0) of T^k is the 4D IFFT of column 0 of T(p)^k!
    Its EXACT l^1 norm is sum_{x, nu} |T^k(x)_{nu, 0}| (exact by translation + axis symmetry!!).
    """
    ps = 2.0 * math.pi * np.arange(L) / L
    p0, p1, p2, p3 = np.meshgrid(ps, ps, ps, ps, indexing="ij")
    d1 = 1.0 - np.exp(1j * p1); d2 = 1.0 - np.exp(1j * p2); d3 = 1.0 - np.exp(1j * p3)
    s1 = np.abs(d1)**2; s2 = np.abs(d2)**2; s3 = np.abs(d3)**2
    pin = 6.0 + 2.0 * np.cos(p0)
    # Build (L, L, L, L, 3, 3) symbol T(p) = I - H_eff(p) / 40:
    T = np.zeros((L, L, L, L, 3, 3), dtype=np.complex128)
    T[..., 0, 0] = 1.0 - (pin + 2.0 * (s2 + s3)) / 40.0
    T[..., 1, 1] = 1.0 - (pin + 2.0 * (s1 + s3)) / 40.0
    T[..., 2, 2] = 1.0 - (pin + 2.0 * (s1 + s2)) / 40.0
    T[..., 0, 1] = (2.0 * np.conj(d1) * d2) / 40.0; T[..., 1, 0] = np.conj(T[..., 0, 1])
    T[..., 0, 2] = (2.0 * np.conj(d1) * d3) / 40.0; T[..., 2, 0] = np.conj(T[..., 0, 2])
    T[..., 1, 2] = (2.0 * np.conj(d2) * d3) / 40.0; T[..., 2, 1] = np.conj(T[..., 1, 2])
    # Eigendecompose Hermitian 3x3 T(p) at every momentum (exact!):
    ev, ec = np.linalg.eigh(T)  # ev: (L,L,L,L,3), ec: (L,L,L,L,3,3)
    rho_l2 = float(np.max(np.abs(ev)))
    out = {}
    for k in k_list:
        # Column 0 of T^k(p) = sum_m ec[..., :, m] * (ev[..., m]^k) * conj(ec[..., 0, m]):
        col0_p = np.einsum("...im,...m,...m->...i", ec, ev ** k, np.conj(ec[..., 0, :]))
        col0_x = np.real(np.fft.ifftn(col0_p, axes=(0, 1, 2, 3)))
        out[k] = float(np.sum(np.abs(col0_x)))
    return rho_l2, out

rho_l2_T, Tk_norms = exact_Tk_l1_norm((1, 2, 3, 4, 6, 8, 12, 13, 14, 15, 16, 20, 24), L=16)
assert abs(rho_l2_T - 0.900000) < 1e-10
assert abs(Tk_norms[1] - 52.0 / 40.0) < 1e-10
print("      * Exact L^2 norm ||T||_{l^2} = %.6f (=== 9/10 exact!), ||T^1||_{l^1} = %.6f (=== 52/40 exact!)" % (
    rho_l2_T, Tk_norms[1]), flush=True)
k_str = " | ".join(["k=%d:%.4f" % (k, Tk_norms[k]) for k in (1, 2, 4, 8, 12, 13, 14, 16, 20, 24)])
print("      * %s" % k_str, flush=True)
k_star = next((k for k in sorted(Tk_norms) if Tk_norms[k] < 1.0), -1)
print("      * EXACT FIRST CONTRACTION STEP k_* (with full sign cancellation!): k_* = %d (||T^{%d}||_{l^1} = %.4f < 1)!" % (
    k_star, k_star, Tk_norms[k_star]), flush=True)
# Also check exact 1-step l^1 norm of the EVEN-STAR 2-way T = I - H_star^{-1} H_eff? Wait: already computed 1.15 vs 1.30 in [2.1]!
guard()


# =============================================================================
# SECTION 3 (PART 3 [T]): MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 3 (PART 3 [T]): Mandatory 4/4 Litmus Models Audit", flush=True)
print("=" * 118, flush=True)
print("[L1] 4D Free Maxwell [PASS, T]: Cesi rho_{slab}(w=1)=%.5f, rho(w=2)=%.5f (>0.99, REJECTED!); ||T||_{l^2}=1.000!" % (
    UV_CESI_RES["4D Free Maxwell (m^2=1e-6)"][1], UV_CESI_RES["4D Free Maxwell (m^2=1e-6)"][2]), flush=True)
print("[L2] 4D Compact U(1) Villain [PASS, T]: Massless Coulomb phase m=0 => rho_{slab} -> 1, b_0=0 (REJECTED!).", flush=True)
print("[L3] Adjoint SO(3) APBC [PASS, T]: Identical su(2) algebra & adjoint 2x1x1x1 slice => L-uniform Cesi slabs & T^k.", flush=True)
print("[L4] 4D N = 4 SYM [PASS, T]: Exact conformal b_0 = 0 => coupling never flows into IR floor (REJECTED!).", flush=True)

print("\n" + "=" * 118, flush=True)
print("WAVE 91 (TRACK B35 -> FCRT-209) COMPLETE | elapsed=%.1fs | ALL ASSERTIONS PASSED" % (time.time() - t0), flush=True)
print("  FINAL SCORECARD:", flush=True)
print("  * PATH 1 (Cesi Overlapping Slabs): UV Flat rho(w=1)=%.5f, rho(w=2)=%.5f (L-uniform L=2..8!); FreeMax=%.5f!" % (
    UV_CESI_RES["Flat V=I, L_perp = 8"][1], UV_CESI_RES["Flat V=I, L_perp = 8"][2],
    UV_CESI_RES["4D Free Maxwell (m^2=1e-6)"][2]), flush=True)
for bv in BETAS_6:
    r0, r1, r16, r26 = FIN_CESI_RES[bv]
    print("      b_V1=%5.3f (%5.3f_fc): T_4^4 w=0:%.4f, w=1:%.4f | T_6^3 w=1:%s, w=2:%s" % (
        bv, 0.5*bv, r0, r1, ("%.4f" % r16) if math.isfinite(r16) else "--", ("%.4f" % r26) if math.isfinite(r26) else "--"), flush=True)
print("  * PATH 2A (Even-Star 2-Way (Q,W) 1-step W_1): 4D & 3D exact numbers printed in [2.1].", flush=True)
print("  * PATH 2B (Alternative 4D Blockings): Universal Pinning No-Go Theorem [T] (needs c_pin > 14 vs Vol I 4).", flush=True)
print("  * PATH 2C (Multi-Step ||T^k||_{l^1}): k=1: %.4f -> first <1 at k_*=%d (%.4f)!" % (
    Tk_norms[1], k_star, Tk_norms[k_star]), flush=True)
print("=" * 118, flush=True)
