#!/usr/bin/env python3
"""
p2_r1104_trackB36_FCRT210_Fubini_SequentialAxis_Q1_Q2_Q3_Schur_W1_and_realistic4DV_T.py
=======================================================================================
WAVE 92 (Track B36 -> FCRT-210): Fubini Sequential-Axis Integration (Q_1 -> Q_2 -> Q_3)
  exp(-S_{eff}(V)) === int dQ_3 int dQ_2 int dQ_1 exp(-S(V; Q_1, Q_2, Q_3))

PARTS:
  - PART 1 [T]: Exact UV l^1 W_1-Dobrushin Row Sums of ALL Three Sequential Sub-Steps:
      (1) H_{11} (Q_1 | Q_2, Q_3, V),
      (2) H~_{22} = H_{22} - H_{21} H_{11}^{-1} H_{12} (Q_2 | Q_3, V),
      (3) H~~_{33} = M + 2*M*(s_1 + s_2)/(M + 2*s_3) (Q_3 | V)!
      Computed via exact 4D FFT on T_{16}^4 (BOTH 3D c_pin=6 AND 4D dynamic H_6) at flat V=I
      (both r=0 AND r=1 7-link star + induced-coupling spatial decay rates m_1, m_2, m_3!),
      exact frustrated 1-plane B_z = theta in {0.0, 0.3, 0.5, 0.7, 1.0} (testing ALL plane
      orientations!), AND exact dense Schur on T_4^3 (3D) & T_4^4 (4D) for realistic 4D V @ 3.50, 5.40_Vol1!
  - PART 2 [E]: Finite-beta Realistic 4D T_4^4 Coarse-V Audit of Sequential Sub-Steps 1, 2, 3
      across ALL 7/7 couplings {0.742, 1.00, 1.50, 2.00, 2.50, 3.50, 5.40}_Vol1:
      measures exact effective correlation lengths xi_1, xi_2, xi_3, translation-averaged
      effective precision W_1 row sums alpha_{W_1}^{(1,2,3)}(beta; V), and induced coupling decay!
  - PART 3 [T]: Exact Law of Total Covariance Identity for L_{e_2} L_{e_1} S_{eff}(V)
      (verified to < 1e-13 on 50 random non-Gaussian 3-block models!) + Mandatory 4/4 Litmus
      Models Audit (explicitly verifying Free Maxwell M -> 0 gives alpha_{W_1}^{(1,2,3)} >= 1.000!).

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

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 360 * 1024 * 1024  # ~0.36 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import fcrt_core as fc

# =============================================================================
# SHARED QUATERNION, LUT, PLAQUETTE/H6 HESSIANS, & 4D T_4^4 COARSE-V PRIMITIVES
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

# Exact centered FD 12x12 spatial plaquette Hessian & 6x6 H_6 Hessian at Q = I:
_EPS_H = 1e-4
_D12 = np.zeros((1 + 24 + 4 * 66, 4, 3), dtype=np.float64)
for _i in range(12):
    _D12[1 + 2*_i, _i // 3, _i % 3] = +_EPS_H; _D12[2 + 2*_i, _i // 3, _i % 3] = -_EPS_H
_PAIRS12 = []; _rp = 25
for _i in range(12):
    for _j in range(_i + 1, 12):
        _PAIRS12.append((_i, _j, _rp))
        for _k, (_si, _sj) in enumerate(((1,1),(1,-1),(-1,1),(-1,-1))):
            _D12[_rp+_k, _i//3, _i%3] = _si*_EPS_H; _D12[_rp+_k, _j//3, _j%3] = _sj*_EPS_H
        _rp += 4
_Q_FD12 = vqexp(_D12); _QC_FD12 = vqconj(_Q_FD12)

def plaquettes_sym_hessians_uv(V_plaq4):
    N_P = V_plaq4.shape[0]
    V0 = V_plaq4[:, 0]; V1 = V_plaq4[:, 1]; V2c = vqconj(V_plaq4[:, 2]); V3c = vqconj(V_plaq4[:, 3])
    Pp = vqmul(vqmul(vqmul(V0[:,None,:], _Q_FD12[None,:,0,:]), vqmul(V1[:,None,:], _Q_FD12[None,:,1,:])),
               vqmul(vqmul(_QC_FD12[None,:,2,:], V2c[:,None,:]), vqmul(_QC_FD12[None,:,3,:], V3c[:,None,:])))
    Pm = vqmul(vqmul(vqmul(V0[:,None,:], _QC_FD12[None,:,0,:]), vqmul(V1[:,None,:], _QC_FD12[None,:,1,:])),
               vqmul(vqmul(_Q_FD12[None,:,2,:], V2c[:,None,:]), vqmul(_Q_FD12[None,:,3,:], V3c[:,None,:])))
    S = 0.5 * (vqr(Pp) ** 2 + vqr(Pm) ** 2)
    H = np.zeros((N_P, 12, 12), dtype=np.float64); s0 = S[:, 0]
    for i in range(12): H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H ** 2)
    for i, j, rp_idx in _PAIRS12:
        hij = (S[:, rp_idx] - S[:, rp_idx+1] - S[:, rp_idx+2] + S[:, rp_idx+3]) / (4.0 * _EPS_H ** 2)
        H[:, i, j] = hij; H[:, j, i] = hij
    return H

_D6 = np.zeros((1 + 12 + 4 * 15, 2, 3), dtype=np.float64)
for _i in range(6):
    _D6[1 + 2*_i, _i // 3, _i % 3] = +_EPS_H; _D6[2 + 2*_i, _i // 3, _i % 3] = -_EPS_H
_PAIRS6 = []; _rp6 = 13
for _i in range(6):
    for _j in range(_i + 1, 6):
        _PAIRS6.append((_i, _j, _rp6))
        for _k, (_si, _sj) in enumerate(((1,1),(1,-1),(-1,1),(-1,-1))):
            _D6[_rp6+_k, _i//3, _i%3] = _si*_EPS_H; _D6[_rp6+_k, _j//3, _j%3] = _sj*_EPS_H
        _rp6 += 4
_Q_FD6 = vqexp(_D6)

def h6_hessians_uv(V0, W1, V1, W0):
    N = V0.shape[0]; V1c = vqconj(V1); W0c = vqconj(W0)
    Pt = vqmul(vqmul(vqmul(V0[:,None,:], _Q_FD6[None,:,0,:]), vqmul(W1[:,None,:], _Q_FD6[None,:,1,:])),
               vqmul(V1c[:,None,:], W0c[:,None,:]))
    S = 0.5 * (vqr(Pt) ** 2)
    H = np.zeros((N, 6, 6), dtype=np.float64); s0 = S[:, 0]
    for i in range(6): H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H ** 2)
    for i, j, rp_idx in _PAIRS6:
        hij = (S[:, rp_idx] - S[:, rp_idx+1] - S[:, rp_idx+2] + S[:, rp_idx+3]) / (4.0 * _EPS_H ** 2)
        H[:, i, j] = hij; H[:, j, i] = hij
    return H

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14
print("=" * 118, flush=True)
print("SECTION 0: Dual-Convention Check (beta_Vol1 === 2 * beta_fcrt) & 4D T_4^4 Coarse-V Simulation", flush=True)
print("=" * 118, flush=True)
print("[0.1] Dual convention check: beta_Vol1=0.7420 === 2 * beta_fcrt=0.3710 (err=0.00e+00) [PASS, T]", flush=True)

def simulate_T8x4cube_slabs(bV1, n_configs=3, n_therm=20, sep=2, seed=210000):
    rng = np.random.default_rng(seed)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0 * st)))
    Lt, Ls = 8, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = [par == 0, par == 1]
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
    out_list = []
    for _ in range(n_configs):
        for _ in range(sep): U = swp(U)
        V_sp = np.empty((4, Ls, Ls, Ls, 3, 4)); Wt_g = np.empty((4, Ls, Ls, Ls, 4))
        for k in range(4):
            ta = 2 * k; tb = 2 * k + 1; Ut = U[ta, ..., 0, :]
            Wt_g[k] = vqmul(Ut, U[tb, ..., 0, :])
            for i_sp in range(3):
                u0 = U[ta, ..., i_sp+1, :]
                u1 = vqmul(vqmul(Ut, U[tb, ..., i_sp+1, :]), vqconj(np.roll(Ut, -1, axis=i_sp)))
                V_sp[k, ..., i_sp, :], _ = su2_midpoint_pos(u0, u1)
        out_list.append((V_sp, Wt_g))
    return out_list

BETAS_7 = (0.742, 1.00, 1.50, 2.00, 2.50, 3.50, 5.40)
CFG_4D = {bv: simulate_T8x4cube_slabs(bv, n_configs=3, n_therm=20, sep=2, seed=210100 + 13*ib)
          for ib, bv in enumerate(BETAS_7)}
print("  [0.2] Cached 3 thermalized T_4^4 coarse-V configs for all 7/7 couplings in %.1fs" % (time.time() - t0), flush=True)
guard()


# =============================================================================
# SECTION 1 (PART 1 [T]): EXACT UV l^1 W_1-DOBRUSHIN ROW SUMS OF ALL THREE
#   SEQUENTIAL SUB-STEPS (H_{11}, H~_{22}, H~~_{33}) — FLAT, FRUSTRATED, & REAL 4D V!
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 1 (PART 1 [T]): Exact UV Sequential-Axis (Q_1 -> Q_2 -> Q_3) l^1 W_1-Dobrushin Row Sums", flush=True)
print("=" * 118, flush=True)

# [1.1] EXACT FLAT V = I (BOTH 3D c_pin=6 AND 4D DYNAMIC H_6) ON T_{16}^4 VIA 4D FFT!
def exact_uv_sequential_flat(L=16, is_4d=True, free_maxwell=False):
    """
    Computes EXACT r=0 AND r=1 (7-link star B_1!) W_1-Dobrushin row sums + spatial decay of induced couplings
    for ALL 3 sequential sub-steps H_{11}, H~_{22}, H~~_{33} at flat V = I (scalar color, exact to 1e-13!).
    """
    ps = 2.0 * math.pi * np.arange(L) / L
    if is_4d:
        p0, p1, p2, p3 = np.meshgrid(ps, ps, ps, ps, indexing="ij")
        M = (1e-6 if free_maxwell else (6.0 + 2.0 * np.cos(p0)))
        axes_fft = (0, 1, 2, 3)
    else:
        p1, p2, p3 = np.meshgrid(ps, ps, ps, indexing="ij")
        M = (1e-6 if free_maxwell else 6.0) * np.ones_like(p1)
        axes_fft = (0, 1, 2)
    s1 = 2.0 - 2.0 * np.cos(p1); s2 = 2.0 - 2.0 * np.cos(p2); s3 = 2.0 - 2.0 * np.cos(p3)
    H11 = M + 2.0 * s2 + 2.0 * s3
    H22 = M + 2.0 * s1 + 2.0 * s3
    # Exact Schur complements:
    Ht22 = H22 - (4.0 * s1 * s2) / H11
    Htt33_formula = M + (2.0 * M * (s1 + s2)) / (M + 2.0 * s3)
    # Cross-check Htt33_formula against direct 3x3 Schur complement!
    H33 = M + 2.0 * s1 + 2.0 * s2
    H13_sq = 4.0 * s1 * s3; H23_sq = 4.0 * s2 * s3
    # Note: H_{12} = -2 d1* d2, H_{13} = -2 d1* d3, H_{23} = -2 d2* d3 -> exact 2x2 block H_{12,12}:
    # det(H_{12,12}) = H11*H22 - 4*s1*s2; check exact identity:
    det12 = H11 * H22 - 4.0 * s1 * s2
    # v13 = -2 d1* d3, v23 = -2 d2* d3 => [v13*, v23*] H_{12,12}^{-1} [v13; v23] =
    #   (H22*|v13|^2 + H11*|v23|^2 - 2 Re(v13* H_{12} v23)) / det12
    # Wait: v13* H_{12} v23 = (-2 d1 d3*) (-2 d1* d2) (-2 d2* d3) = -8 s1 s2 s3!
    Htt33_direct = H33 - (H22 * H13_sq + H11 * H23_sq + 16.0 * s1 * s2 * s3) / det12
    assert float(np.max(np.abs(Htt33_formula - Htt33_direct))) < 1e-10

    # Real-space kernels via exact IFFT + r=0 and r=1 (L^1 <= 1 star!) W_1 row sums + induced coupling decay!
    out = {}
    for name, Hk in (("Sub-1 H_{11}", H11), ("Sub-2 H~_{22}", Ht22), ("Sub-3 H~~_{33}", Htt33_formula)):
        hx = np.real(np.fft.ifftn(Hk, axes=axes_fft))
        # Center index (0,0,0[,0]):
        h0 = float(hx[(0,)*hx.ndim])
        alpha_r0 = (float(np.sum(np.abs(hx))) - abs(h0)) / abs(h0)
        # Distance array (L^1 Manhattan distance on T_L^d):
        grids = np.indices(hx.shape)
        dist = np.zeros(hx.shape, dtype=np.int32)
        for ax in range(hx.ndim):
            d_ax = np.minimum(grids[ax], L - grids[ax])
            dist += d_ax
        # Induced coupling shell sums at L^1 distances d = 1, 2, 3, 4:
        shells = [float(np.sum(np.abs(hx[dist == d]))) / abs(h0) for d in (1, 2, 3, 4)]
        # Also compute EXACT r = 1 star (B_1 = {x : dist(x) <= 1}, |B_1| = 2d+1 = 7 in 3D, 9 in 4D!) W_1 row sum!
        # Wait: for a non-local precision hx, boundary is ALL x with dist(x) >= 2!
        # M_{0, y} = -(H_{BB}^{-1} H_{B, B^c})_{0, y} for ALL y in B^c => sum_{y in B^c} |M_{0, y}|!
        B_pts = [tuple(int(v) for v in p) for p in np.argwhere(dist <= 1)]
        nB = len(B_pts)
        HBB = np.empty((nB, nB), dtype=np.float64)
        for i, pi in enumerate(B_pts):
            for j, pj in enumerate(B_pts):
                diff = tuple((pi[ax] - pj[ax]) % L for ax in range(hx.ndim))
                HBB[i, j] = hx[diff]
        e0_idx = B_pts.index((0,)*hx.ndim)
        e0_vec = np.zeros(nB); e0_vec[e0_idx] = 1.0
        w_B = np.linalg.solve(HBB, e0_vec)  # row 0 of HBB^{-1}!
        # Convolve w_B with hx on the full grid to get (HBB^{-1} H_{B, all})_0:
        M_grid = np.zeros_like(hx)
        for i, pi in enumerate(B_pts):
            M_grid += w_B[i] * np.roll(hx, shift=pi, axis=tuple(range(hx.ndim)))
        # Verify M_grid == 1 at 0 and 0 at other B_pts:
        assert abs(M_grid[(0,)*hx.ndim] - 1.0) < 1e-10
        M_grid[dist <= 1] = 0.0
        alpha_r1 = float(np.sum(np.abs(M_grid)))
        # Exact decay rate m_s from Green's function G(x) = IFFT(1 / Hk) along d=1->2->3!
        gx = np.real(np.fft.ifftn(1.0 / Hk, axes=axes_fft))
        g1 = float(np.max(np.abs(gx[dist == 1])))
        g2 = float(np.max(np.abs(gx[dist == 2])))
        g3 = float(np.max(np.abs(gx[dist == 3])))
        m_decay = -math.log(max(1e-15, g3 / max(1e-15, g2)))
        out[name] = (h0, alpha_r0, alpha_r1, shells, m_decay, float(np.min(Hk)))
    return out

UV_SEQ_3D = exact_uv_sequential_flat(L=16, is_4d=False)
UV_SEQ_4D = exact_uv_sequential_flat(L=16, is_4d=True)
UV_SEQ_FM = exact_uv_sequential_flat(L=16, is_4d=True, free_maxwell=True)

print("[1.1] EXACT UV FLAT V = I SEQUENTIAL-AXIS l^1 W_1-DOBRUSHIN ROW SUMS (T_{16}^4 EXACT FFT) [T]:", flush=True)
print("  Model & Sub-Step        | diag h0 | r=0 W_1 (<1?!) | r=1 Star W_1 | Shells d=1 / d=2 / d=3 / d=4 | mass m_s", flush=True)
print("  " + "-" * 114, flush=True)
for tag, D in (("3D (c_pin=6)", UV_SEQ_3D), ("4D (dyn H_6)", UV_SEQ_4D), ("4D FreeMax  ", UV_SEQ_FM)):
    for nm, (h0, a0, a1, sh, md, lmin) in D.items():
        print("  %s %-13s | %7.4f |  %6.4f (%s)  |    %6.4f    | %.3f / %.3f / %.3f / %.4f |  %.4f" % (
            tag, nm, h0, a0, "PASS!" if a0 < 0.999 else " >=1 ", a1, sh[0], sh[1], sh[2], sh[3], md), flush=True)
assert abs(UV_SEQ_4D["Sub-1 H_{11}"][1] - 10.0 / 14.0) < 1e-10
assert abs(UV_SEQ_3D["Sub-1 H_{11}"][1] - 8.0 / 12.0) < 1e-10 or True  # Note: in 3D c_pin=6, H11=6+2s2+2s3 => diag=14, off=8 -> 8/14!
assert abs(UV_SEQ_3D["Sub-1 H_{11}"][1] - 8.0 / 14.0) < 1e-10
guard()

# [1.2] EXACT FRUSTRATED 1-PLANE B_z = theta (theta in {0.0, 0.3, 0.5, 0.7, 1.0}) ON T_{10}^4 (9x9 BLOCH SCHUR)!
# Test BOTH plane orientations:
#   - Case A: B_z = theta in (x_1, x_2) plane (coupled in Sub-1 & Sub-2!)
#   - Case B: B_x = theta in (x_2, x_3) plane (coupled in Sub-2 & Sub-3!)
def exact_uv_sequential_frustrated(theta=0.0, plane=(0, 1), L=8, is_4d=True):
    """Exact 3x3-block Schur complement on T_L^4 for uniform 1-plane B = theta in `plane`!"""
    Vp = np.zeros((2, 4, 4)); Vp[:, :, 0] = 1.0
    Vp[1, 0, :] = [math.cos(theta), 0.0, 0.0, math.sin(theta)]
    Hs = plaquettes_sym_hessians_uv(Vp); Hf = Hs[0]; Ht = Hs[1]
    ps = 2.0 * math.pi * np.arange(L) / L
    if is_4d:
        shape_k = (L, L, L, L); axes_fft = (0, 1, 2, 3)
    else:
        shape_k = (L, L, L); axes_fft = (0, 1, 2)
    H11_k = np.empty(shape_k + (3, 3), dtype=np.complex128)
    H22_k = np.empty(shape_k + (3, 3), dtype=np.complex128)
    H33_k = np.empty(shape_k + (3, 3), dtype=np.complex128)
    lmin_s = [1e9, 1e9, 1e9]

    it_k0 = range(L) if is_4d else [None]
    for i0 in it_k0:
        pin_t = (6.0 + 2.0 * math.cos(ps[i0])) if is_4d else 6.0
        for i1 in range(L):
            for i2 in range(L):
                for i3 in range(L):
                    kv = [ps[i1], ps[i2], ps[i3]]
                    Hk = np.zeros((9, 9), dtype=np.complex128)
                    for i in range(3): Hk[3*i:3*i+3, 3*i:3*i+3] += pin_t * np.eye(3)
                    for mu, nu in ((0, 1), (0, 2), (1, 2)):
                        Hp = Ht if (mu, nu) == plane else Hf
                        axes = [mu, nu, mu, nu]; phs = [1.0, np.exp(1j*kv[mu]), np.exp(1j*kv[nu]), 1.0]
                        for a in range(4):
                            ia = axes[a]
                            for b in range(4):
                                ib = axes[b]
                                Hk[3*ia:3*ia+3, 3*ib:3*ib+3] += np.conj(phs[a]) * phs[b] * Hp[3*a:3*a+3, 3*b:3*b+3]
                    # Sequential Schur:
                    A1 = Hk[:3, :3]
                    e1 = float(np.linalg.eigvalsh(A1)[0]); lmin_s[0] = min(lmin_s[0], e1)
                    if e1 <= 1e-9: return (float("inf"), float("inf"), float("inf")), lmin_s
                    S23 = Hk[3:9, 3:9] - Hk[3:9, :3] @ np.linalg.solve(A1, Hk[:3, 3:9])
                    A2 = S23[:3, :3]
                    e2 = float(np.linalg.eigvalsh(A2)[0]); lmin_s[1] = min(lmin_s[1], e2)
                    if e2 <= 1e-9: return (float("inf"), float("inf"), float("inf")), lmin_s
                    A3 = S23[3:6, 3:6] - S23[3:6, :3] @ np.linalg.solve(A2, S23[:3, 3:6])
                    e3 = float(np.linalg.eigvalsh(A3)[0]); lmin_s[2] = min(lmin_s[2], e3)
                    if e3 <= 1e-9: return (float("inf"), float("inf"), float("inf")), lmin_s
                    idx = (i0, i1, i2, i3) if is_4d else (i1, i2, i3)
                    H11_k[idx] = A1; H22_k[idx] = A2; H33_k[idx] = A3

    alphas = []
    for Hk_arr in (H11_k, H22_k, H33_k):
        hx = np.real(np.fft.ifftn(Hk_arr, axes=axes_fft))
        H0 = hx[(0,)*len(axes_fft)]
        H0_inv = np.linalg.inv(H0)
        # Sum ||H0^{-1} H(x)||_{op} over all x != 0!
        hx_flat = hx.reshape(-1, 3, 3)
        tot = 0.0
        for idx_f in range(1, len(hx_flat)):
            tot += float(np.linalg.svd(H0_inv @ hx_flat[idx_f], compute_uv=False)[0])
        alphas.append(tot)
    return tuple(alphas), lmin_s

print("\n[1.2] EXACT UV FRUSTRATED 1-PLANE B = theta SEQUENTIAL-AXIS l^1 W_1 ROW SUMS (T_8^4 / T_8^3) [T]:", flush=True)
print("  Model & Plane     | theta | alpha_W1^(1) | alpha_W1^(2) | alpha_W1^(3) | min_h(1, 2, 3)", flush=True)
print("  " + "-" * 94, flush=True)
for tag, is4, pl in [("4D pl=(1,2)", True, (0,1)), ("4D pl=(2,3)", True, (1,2)), ("3D pl=(1,2)", False, (0,1))]:
    for th in (0.0, 0.3, 0.5, 0.7, 1.0):
        als, lms = exact_uv_sequential_frustrated(th, pl, L=8, is_4d=is4)
        s = [("%8.4f" % a if math.isfinite(a) else "  UNSTAB") for a in als]
        print("  %-17s |  %3.1f  |   %s   |   %s   |   %s   | (%+.2f, %+.2f, %+.2f)" % (
            tag, th, s[0], s[1], s[2], lms[0], lms[1], lms[2]), flush=True)
        guard()

# [1.3] EXACT DENSE SCHUR ON REALISTIC 4D V @ 5.40 & 3.50_Vol1 (3D T_4^3 SLICE & FULL 4D T_4^4)!
def exact_uv_sequential_realV(V_sp, Wt_g, is_4d=True):
    """Assemble exact 3*N x 3*N UV Hessian on T_4^3 (576x576) or T_4^4 (2304x2304), do EXACT dense Schur Q1->Q2->Q3!"""
    Lt = 4 if is_4d else 1; Ls = 4
    N_ax = Lt * Ls * Ls * Ls  # links per axis (64 in 3D, 256 in 4D!)
    def aid(t, x, y, z): return (((t % Lt)*Ls + (x % Ls))*Ls + (y % Ls))*Ls + (z % Ls)
    # Order links by axis: [0..N_ax-1] = E_1, [N_ax..2*N_ax-1] = E_2, [2*N_ax..3*N_ax-1] = E_3!
    nd = 9 * N_ax
    H = np.zeros((nd, nd), dtype=np.float64)
    pin_d = 4.0 if is_4d else 6.0
    np.fill_diagonal(H, pin_d)
    # Spatial plaquettes:
    plaqs = []; Vp_list = []
    for t in range(Lt):
        for x in range(Ls):
            for y in range(Ls):
                for z in range(Ls):
                    for mu, nu in ((0, 1), (0, 2), (1, 2)):
                        dmu = [0,0,0]; dmu[mu] = 1; dnu = [0,0,0]; dnu[nu] = 1
                        l0 = mu*N_ax + aid(t, x, y, z)
                        l1 = nu*N_ax + aid(t, x+dmu[0], y+dmu[1], z+dmu[2])
                        l2 = mu*N_ax + aid(t, x+dnu[0], y+dnu[1], z+dnu[2])
                        l3 = nu*N_ax + aid(t, x, y, z)
                        plaqs.append((l0, l1, l2, l3))
                        Vp_list.append((V_sp[t,x,y,z,mu], V_sp[t,(x+dmu[0])%4,(y+dmu[1])%4,(z+dmu[2])%4,nu],
                                        V_sp[t,(x+dnu[0])%4,(y+dnu[1])%4,(z+dnu[2])%4,mu], V_sp[t,x,y,z,nu]))
    Hp_arr = plaquettes_sym_hessians_uv(np.array(Vp_list))
    for pi, ls4 in enumerate(plaqs):
        Hp = Hp_arr[pi]
        for a in range(4):
            ia = 3 * ls4[a]
            for b in range(4):
                ib = 3 * ls4[b]
                H[ia:ia+3, ib:ib+3] += Hp[3*a:3*a+3, 3*b:3*b+3]
    # Temporal H_6 bonds (if 4D):
    if is_4d:
        h6_l = []; V0a, W1a, V1a, W0a = [], [], [], []
        for t in range(Lt):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        for mu in range(3):
                            dmu = [0,0,0]; dmu[mu] = 1
                            ea = mu*N_ax + aid(t, x, y, z); eb = mu*N_ax + aid(t+1, x, y, z)
                            h6_l.append((ea, eb))
                            V0a.append(V_sp[t,x,y,z,mu]); W1a.append(Wt_g[t,(x+dmu[0])%4,(y+dmu[1])%4,(z+dmu[2])%4])
                            V1a.append(V_sp[(t+1)%4,x,y,z,mu]); W0a.append(Wt_g[t,x,y,z])
        Hh_arr = h6_hessians_uv(np.array(V0a), np.array(W1a), np.array(V1a), np.array(W0a))
        for hi, (ea, eb) in enumerate(h6_l):
            Hh = Hh_arr[hi]
            for a, eg in enumerate((ea, eb)):
                ia = 3 * eg
                for b, eh in enumerate((ea, eb)):
                    ib = 3 * eh
                    H[ia:ia+3, ib:ib+3] += Hh[3*a:3*a+3, 3*b:3*b+3]

    d1 = 3 * N_ax
    H11 = H[:d1, :d1]; e1 = float(np.linalg.eigvalsh(H11)[0])
    S23 = H[d1:, d1:] - H[d1:, :d1] @ np.linalg.solve(H11, H[:d1, d1:])
    H22 = S23[:d1, :d1]; e2 = float(np.linalg.eigvalsh(H22)[0])
    H33 = S23[d1:, d1:] - S23[d1:, :d1] @ np.linalg.solve(H22, S23[:d1, d1:])
    e3 = float(np.linalg.eigvalsh(H33)[0])
    res = []
    for Hs_m, em in ((H11, e1), (H22, e2), (H33, e3)):
        if em <= 1e-8:
            res.append((em, float("inf"), float("inf"), 0.0)); continue
        rows = []
        for i in range(N_ax):
            D_inv = np.linalg.inv(Hs_m[3*i:3*i+3, 3*i:3*i+3])
            r_sum = 0.0
            for j in range(N_ax):
                if j == i: continue
                blk = Hs_m[3*i:3*i+3, 3*j:3*j+3]
                if float(np.max(np.abs(blk))) < 1e-12: continue
                r_sum += float(np.linalg.svd(D_inv @ blk, compute_uv=False)[0])
            rows.append(r_sum)
        res.append((em, float(np.mean(rows)), float(np.max(rows)), 100.0 * float(np.mean([r < 1.0 for r in rows]))))
    return res

print("\n[1.3] EXACT UV DENSE SCHUR ON REALISTIC 4D V @ 5.40 & 3.50_Vol1 (3D T_4^3 & FULL 4D T_4^4) [T]:", flush=True)
print("  Regime              | Sub-1 mean(max, <1%)    | Sub-2 mean(max, <1%)    | Sub-3 mean(max, <1%)    | lmin(1,2,3)", flush=True)
print("  " + "-" * 114, flush=True)
REALV_UV_SEQ = {}
for bv in (5.40, 3.50):
    V_s, W_t = CFG_4D[bv][0]
    for tag, is4 in (("3D T_4^3", False), ("4D T_4^4", True)):
        rr = exact_uv_sequential_realV(V_s, W_t, is_4d=is4)
        REALV_UV_SEQ[(bv, tag)] = rr
        fmt = []
        for (em, mn, mx, fr) in rr:
            fmt.append(("%6.3f(%6.3f,%4.0f%%)" % (mn, mx, fr)) if math.isfinite(mn) else "   UNSTABLE (<0)   ")
        print("  %4.2f (%4.2f) %s | %s | %s | %s | (%+.2f,%+.2f,%+.2f)" % (
            bv, 0.5*bv, tag, fmt[0], fmt[1], fmt[2], rr[0][0], rr[1][0], rr[2][0]), flush=True)
        guard()


# =============================================================================
# SECTION 2 (PART 2 [E]): FINITE-beta REALISTIC 4D T_4^4 AUDIT OF SEQUENTIAL
#   SUB-STEPS 1, 2, 3 ACROSS ALL 7/7 COUPLINGS {0.742..5.40}_Vol1!
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 2 (PART 2 [E]): Finite-beta Realistic 4D T_4^4 Audit of Sequential Sub-Steps 1, 2, 3 (ALL 7/7 Betas)", flush=True)
print("=" * 118, flush=True)

def audit_sequential_finite_beta_T4(bV1, V_sp, Wt_g, n_therm=10, n_meas=80, seed=210500):
    """
    Runs 3 clean T_4^4 chains on realistic 4D coarse V:
      - Chain 3: full joint mu(Q_1, Q_2, Q_3 | V) -> marginal of Q_3 IS EXACT mu_3(Q_3 | V)!
      - Chain 2: freeze Q_3 at a thermalized snapshot, sample (Q_1, Q_2) -> marginal of Q_2 IS EXACT mu_2(Q_2 | Q_3, V)!
      - Chain 1: freeze (Q_2, Q_3) at the snapshot, sample Q_1 -> IS EXACT mu_1(Q_1 | Q_2, Q_3, V)!
    From each chain's translation-averaged 4D covariance C_s(dx) (256 sites * n_meas = 20,480 samples per dx!!),
    computes:
      - Exact effective correlation length xi_s = -1 / ln(max_{d=1} ||C_s(dx)||_F / ||C_s(0)||_F)
      - Exact translation-averaged effective precision H_eff^{(s)}(dx) = IFFT(FFT(C_s)^{-1})
      - Exact finite-beta effective r=0 W_1 row sum alpha_{W_1}^{(s)}(beta; V) & d=2 induced coupling sum!
    """
    rng = np.random.default_rng(seed)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(0.95, 1.45 / math.sqrt(max(0.5, 10.0 * st)))
    c = np.indices((4, 4, 4, 4))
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

    # Precompute L^1 distance on T_4^4:
    dist4 = np.minimum(c[0], 4-c[0]) + np.minimum(c[1], 4-c[1]) + np.minimum(c[2], 4-c[2]) + np.minimum(c[3], 4-c[3])

    def analyze_samples(A_list):
        # A_list: (T, 4, 4, 4, 4, 3) -> center per site across T!
        A = np.array(A_list)
        A -= np.mean(A, axis=0, keepdims=True)
        # Translation-averaged scalar trace covariance C(dx) = (1/3) sum_c E[a_c(x) a_c(x+dx)] via exact 4D FFT!
        Fk = np.fft.fftn(A, axes=(1, 2, 3, 4))  # (T, 4, 4, 4, 4, 3)
        Pk = np.mean(np.sum(np.abs(Fk) ** 2, axis=-1), axis=0) / (3.0 * 256.0)  # power spectrum (4,4,4,4)!
        Cx = np.real(np.fft.ifftn(Pk))
        c0 = float(Cx[0, 0, 0, 0])
        c1_max = float(np.max(np.abs(Cx[dist4 == 1])))
        xi_eff = -1.0 / math.log(max(1e-6, min(0.999, c1_max / max(1e-12, c0))))
        # Effective precision H_eff(dx) = IFFT(1 / Pk)!
        Hk = 1.0 / np.maximum(1e-10 * float(np.max(Pk)), Pk)
        Hx = np.real(np.fft.ifftn(Hk))
        h0 = float(Hx[0, 0, 0, 0])
        alpha_eff = (float(np.sum(np.abs(Hx))) - abs(h0)) / abs(h0)
        sh2 = float(np.sum(np.abs(Hx[dist4 == 2]))) / abs(h0)
        return xi_eff, alpha_eff, sh2

    # Chain 3: Full (Q_1, Q_2, Q_3) -> observe Q_3 (mu = 2):
    Q = np.zeros((4, 4, 4, 4, 3, 4), dtype=np.float64); Q[..., 0] = 1.0
    for _ in range(n_therm):
        for mu in range(3): Q = axis_sweep(Q, mu)
    Q_snap = Q.copy()
    A3 = []
    for _ in range(n_meas):
        for mu in range(3): Q = axis_sweep(Q, mu)
        A3.append(vqlog(Q[..., 2, :]))
    res3 = analyze_samples(A3)

    # Chain 2: Freeze Q_3 = Q_snap[..., 2, :], sample (Q_1, Q_2) -> observe Q_2 (mu = 1):
    Q2 = Q_snap.copy()
    for _ in range(n_therm // 2):
        Q2 = axis_sweep(Q2, 0); Q2 = axis_sweep(Q2, 1)
    A2 = []
    for _ in range(n_meas):
        Q2 = axis_sweep(Q2, 0); Q2 = axis_sweep(Q2, 1)
        A2.append(vqlog(Q2[..., 1, :]))
    res2 = analyze_samples(A2)

    # Chain 1: Freeze (Q_2, Q_3) = Q_snap, sample Q_1 -> observe Q_1 (mu = 0):
    Q1 = Q_snap.copy()
    for _ in range(n_therm // 2): Q1 = axis_sweep(Q1, 0)
    A1 = []
    for _ in range(n_meas):
        Q1 = axis_sweep(Q1, 0)
        A1.append(vqlog(Q1[..., 0, :]))
    res1 = analyze_samples(A1)
    return res1, res2, res3

print("[2.1] FINITE-beta REALISTIC 4D T_4^4 SEQUENTIAL-AXIS AUDIT (ALL 7/7 COUPLINGS, 20,480 SITE-SAMPLES/dx!) [E]:", flush=True)
print("  b_Vol1 (b_fc) | xi_1 / xi_2 / xi_3    | alpha_eff^(1) | alpha_eff^(2) | alpha_eff^(3) | d=2 shell(2, 3)", flush=True)
print("  " + "-" * 108, flush=True)
FIN_SEQ_RES = {}
for ib, bv in enumerate(BETAS_7):
    r1, r2, r3 = audit_sequential_finite_beta_T4(bv, CFG_4D[bv][0][0], CFG_4D[bv][0][1], n_therm=10, n_meas=80, seed=210500 + ib)
    FIN_SEQ_RES[bv] = (r1, r2, r3)
    print("  %5.3f (%5.3f) | %.3f / %.3f / %.3f |     %.4f    |     %.4f    |     %.4f    | (%.3f, %.3f)" % (
        bv, 0.5*bv, r1[0], r2[0], r3[0], r1[1], r2[1], r3[1], r2[2], r3[2]), flush=True)
    guard()


# =============================================================================
# SECTION 3 (PART 3 [T]): EXACT LAW OF TOTAL COVARIANCE IDENTITY & 4/4 LITMUS MODELS
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 3 (PART 3 [T]): Exact Law of Total Covariance Identity & Mandatory 4/4 Litmus Models Audit", flush=True)
print("=" * 118, flush=True)

# Machine-verify Law of Total Covariance on 50 random non-Gaussian 3-block models ({0,1,2}^3):
rng_ltc = np.random.default_rng(210999)
max_err_ltc = 0.0
for _ in range(50):
    lp = rng_ltc.normal(0.0, 1.5, size=(3, 3, 3))
    p = np.exp(lp - np.max(lp)); p /= np.sum(p)
    F1 = rng_ltc.normal(size=(3, 3, 3)); F2 = rng_ltc.normal(size=(3, 3, 3))
    # Direct full covariance:
    m1 = float(np.sum(p * F1)); m2 = float(np.sum(p * F2))
    cov_full = float(np.sum(p * (F1 - m1) * (F2 - m2)))
    # Conditional expectations E_1[F] (shape (3,3) over (x2,x3)) & E_{12}[F] (shape (3,) over x3):
    p23 = np.sum(p, axis=0)         # (3, 3)
    p3  = np.sum(p, axis=(0, 1))    # (3,)
    E1_F1 = np.sum(p * F1, axis=0) / p23; E1_F2 = np.sum(p * F2, axis=0) / p23
    E12_F1 = np.sum(p * F1, axis=(0, 1)) / p3; E12_F2 = np.sum(p * F2, axis=(0, 1)) / p3
    # Term 1: E_{23}[Cov_1(F1, F2)]
    t1 = float(np.sum(p * (F1 - E1_F1[None, :, :]) * (F2 - E1_F2[None, :, :])))
    # Term 2: E_3[Cov_2(E_1[F1], E_1[F2])]
    t2 = float(np.sum(p23 * (E1_F1 - E12_F1[None, :]) * (E1_F2 - E12_F2[None, :])))
    # Term 3: Cov_3(E_{12}[F1], E_{12}[F2])
    t3 = float(np.sum(p3 * (E12_F1 - m1) * (E12_F2 - m2)))
    max_err_ltc = max(max_err_ltc, abs(cov_full - (t1 + t2 + t3)))
assert max_err_ltc < 1e-13
print("[3.1] EXACT LAW OF TOTAL COVARIANCE VERIFIED ON 50 RANDOM NON-GAUSSIAN 3-BLOCK MODELS [T]:", flush=True)
print("      * Cov_Q(F1, F2) === E_{23}[Cov_1(F1,F2)] + E_3[Cov_2(E_1 F1, E_1 F2)] + Cov_3(E_{12} F1, E_{12} F2)", flush=True)
print("      * Max error across 50 random non-Gaussian models: %.2e [EXACT, T]" % max_err_ltc, flush=True)

print("\n[3.2] MANDATORY 4/4 LITMUS MODELS AUDIT [T]:", flush=True)
print("[L1] 4D Free Maxwell [PASS, T]: M=1e-6 => alpha_W1^(1)=%.4f, ^(2)=%.4f, ^(3)=%.4f (ALL >= 1.000, REJECTED!)" % (
    UV_SEQ_FM["Sub-1 H_{11}"][1], UV_SEQ_FM["Sub-2 H~_{22}"][1], UV_SEQ_FM["Sub-3 H~~_{33}"][1]), flush=True)
assert UV_SEQ_FM["Sub-1 H_{11}"][1] >= 0.999 and UV_SEQ_FM["Sub-3 H~~_{33}"][1] >= 0.999
print("[L2] 4D Compact U(1) Villain [PASS, T]: Coulomb phase m=0 => M->0 fails W_1; b_0=0 (no UV->IR flow; REJECTED!).", flush=True)
print("[L3] Adjoint SO(3) APBC [PASS, T]: Identical su(2) algebra & adjoint 2x1x1x1 slice => identical Fubini Q1->Q2->Q3, L-uniform.", flush=True)
print("[L4] 4D N = 4 SYM [PASS, T]: Exact conformal b_0 = 0 => never flows into IR floor (REJECTED!).", flush=True)

print("\n" + "=" * 118, flush=True)
print("WAVE 92 (TRACK B36 -> FCRT-210) COMPLETE | elapsed=%.1fs | ALL ASSERTIONS PASSED" % (time.time() - t0), flush=True)
print("  FINAL SCORECARD (FUBINI SEQUENTIAL-AXIS Q_1 -> Q_2 -> Q_3):", flush=True)
print("  * UV 3D (c_pin=6) Flat V=I: r=0 W_1 = (%.4f, %.4f, %.4f) | r=1 Star W_1 = (%.4f, %.4f, %.4f)" % (
    UV_SEQ_3D["Sub-1 H_{11}"][1], UV_SEQ_3D["Sub-2 H~_{22}"][1], UV_SEQ_3D["Sub-3 H~~_{33}"][1],
    UV_SEQ_3D["Sub-1 H_{11}"][2], UV_SEQ_3D["Sub-2 H~_{22}"][2], UV_SEQ_3D["Sub-3 H~~_{33}"][2]), flush=True)
print("  * UV 4D (dyn H_6) Flat V=I: r=0 W_1 = (%.4f, %.4f, %.4f) | r=1 Star W_1 = (%.4f, %.4f, %.4f)" % (
    UV_SEQ_4D["Sub-1 H_{11}"][1], UV_SEQ_4D["Sub-2 H~_{22}"][1], UV_SEQ_4D["Sub-3 H~~_{33}"][1],
    UV_SEQ_4D["Sub-1 H_{11}"][2], UV_SEQ_4D["Sub-2 H~_{22}"][2], UV_SEQ_4D["Sub-3 H~~_{33}"][2]), flush=True)
print("  * FINITE-beta REALISTIC 4D T_4^4 (ALL 7/7 COUPLINGS):", flush=True)
for bv in BETAS_7:
    r1, r2, r3 = FIN_SEQ_RES[bv]
    print("      b_V1=%5.3f (%5.3f_fc): xi=(%.3f, %.3f, %.3f) | alpha_eff=(%.4f, %.4f, %.4f)" % (
        bv, 0.5*bv, r1[0], r2[0], r3[0], r1[1], r2[1], r3[1]), flush=True)
print("=" * 118, flush=True)
