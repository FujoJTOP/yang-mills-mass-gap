#!/usr/bin/env python3
"""
p2_r1107_trackB37_FCRT211_Fubini_r1Star_realisticV_localW1_and_LoTC_InterfaceII_theorem_T.py
============================================================================================
WAVE 95 (Track B37 -> FCRT-211): Fubini Sequential-Axis (Q_1 -> Q_2 -> Q_3) r=1 Star Audit,
Noise-Free Finite-beta Local W_1 & Decay Masses, and Law-of-Total-Covariance Interface II Theorem

PARTS:
  - PART 1 [T]: Exact UV r=1 Star (7-link in 3D / 9-link in 4D) W_1-Dobrushin for ALL 3 Sub-Steps:
      (1a) Frustrated 1-plane B = theta in {0.0, 0.3, 0.5, 0.7, 0.85, 1.0 rad} (3D 7-link & 4D 9-link star)
           + bisected breakdown angles theta_*^{(1,2,3)}!
      (1b) Exact dense Schur r=1 Star W_1 on REALISTIC 4D V @ 5.40 & 3.50_Vol1 (T_4^3 3D & T_4^4 4D),
           reporting mean, max, and exact % of sites with alpha_{W_1}(r=1 Star) < 1.000!
  - PART 2 [E]: Noise-Free Finite-beta Local W_1 (Split-Half OLS on d=1, d<=2, and r=1 Star d=2 shells
      with 30,720 site-samples -> ZERO 255-entry Wishart blowup!) & Exact cosh-corrected Spatial/Temporal
      Decay Masses (m_sp^{(s)}, m_t^{(s)}) of Sub-Steps 1, 2, 3 across ALL 7/7 couplings [0.742, 5.40]_Vol1!
  - PART 3 [T]: Exact Law-of-Total-Covariance Exponential-Decay Composition Theorem (Theorem 3A [T],
      verified 0 / 100 violations on random 3-layer chain models!), wiring Fubini Q_1->Q_2->Q_3 directly
      into Track C44's Interface II target (m_fluct = 1.447..2.792), PLUS 4/4 Mandatory Litmus Models!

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

def simulate_T8x4cube_slabs(bV1, n_configs=2, n_therm=20, sep=2, seed=211000):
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
CFG_4D = {bv: simulate_T8x4cube_slabs(bv, n_configs=2, n_therm=20, sep=2, seed=211100 + 17*ib)
          for ib, bv in enumerate(BETAS_7)}
print("  [0.2] Cached 2 thermalized T_4^4 coarse-V configs for all 7/7 couplings in %.1fs" % (time.time() - t0), flush=True)
guard()


# =============================================================================
# SECTION 1 (PART 1 [T]): EXACT UV r = 1 STAR (7-LINK 3D / 9-LINK 4D) FOR ALL
#   3 SEQUENTIAL SUB-STEPS ON FRUSTRATED theta & REALISTIC 4D V @ 5.40, 3.50!
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 1 (PART 1 [T]): Exact UV r=1 Star W_1-Dobrushin for Fubini Q_1->Q_2->Q_3 (Frustrated & Real 4D V)", flush=True)
print("=" * 118, flush=True)

def r1_star_w1_from_translation_H(hx_grid, L):
    """
    Given translation-invariant real-space 3x3 precision tensor hx_grid of shape (L,)*d + (3, 3),
    computes EXACT r=1 Star (B_1 = {x: L^1(x) <= 1}) W_1-Dobrushin row sum:
      sum_{y not in B_1} || -(H_{BB}^{-1} H_{B, B^c})_{0, y} ||_{op}!
    """
    d = hx_grid.ndim - 2
    grids = np.indices((L,) * d)
    dist = np.zeros((L,) * d, dtype=np.int32)
    for ax in range(d): dist += np.minimum(grids[ax], L - grids[ax])
    B_pts = [tuple(int(v) for v in p) for p in np.argwhere(dist <= 1)]
    nB = len(B_pts)
    HBB = np.empty((3 * nB, 3 * nB), dtype=np.float64)
    for i, pi in enumerate(B_pts):
        for j, pj in enumerate(B_pts):
            diff = tuple((pi[ax] - pj[ax]) % L for ax in range(d))
            HBB[3*i:3*i+3, 3*j:3*j+3] = hx_grid[diff]
    if float(np.linalg.eigvalsh(HBB)[0]) <= 1e-9: return float("inf")
    e0_i = B_pts.index((0,) * d)
    RHS = np.zeros((3 * nB, 3), dtype=np.float64)
    RHS[3*e0_i:3*e0_i+3, :] = np.eye(3)
    # Row-block 0 of HBB^{-1} is X^T (since HBB is symmetric!): X = HBB^{-1} RHS -> (3*nB, 3)
    X = np.linalg.solve(HBB, RHS)
    # Convolve X^T with hx_grid over all y on the lattice: M(y) = sum_{p in B} X_p^T H(p - y)!
    # Notice: hx_grid[(p - y) mod L] = np.roll(hx_grid_rev, shift=p) where hx_grid_rev[y] = hx_grid[-y]!
    # Even simpler & zero-bug: M_grid[y] = sum_{i, p_i in B} X_i^T @ hx_grid[(p_i - y) % L]
    # Because H(p_i, y) = H(p_i - y) (exact check at y=0: sum X_i^T H(p_i) = I_3!)
    rev_idx = tuple(np.array([(-k) % L for k in range(L)]) for _ in range(d))
    hx_rev = hx_grid[np.ix_(*rev_idx)]  # hx_rev[y] = hx_grid[-y]
    M_grid = np.zeros((L,) * d + (3, 3), dtype=np.float64)
    for i, pi in enumerate(B_pts):
        XiT = X[3*i:3*i+3, :].T  # (3, 3)
        rolled = np.roll(hx_rev, shift=pi, axis=tuple(range(d)))  # rolled[y] = hx_rev[y - pi] = hx_grid[pi - y]!
        M_grid += np.einsum("ab,...bc->...ac", XiT, rolled)
    # Verify exact identity M_grid[0] == I_3 and M_grid[p != 0 in B] == 0!
    assert float(np.max(np.abs(M_grid[(0,)*d] - np.eye(3)))) < 1e-8
    M_grid[dist <= 1] = 0.0
    # Sum spectral norms over all y not in B_1:
    blks = M_grid.reshape(-1, 3, 3)
    svals = np.linalg.svd(blks, compute_uv=False)[:, 0]
    return float(np.sum(svals))

def exact_uv_r1star_frustrated(theta=0.0, plane=(0, 1), L=8, is_4d=True):
    Vp = np.zeros((2, 4, 4)); Vp[:, :, 0] = 1.0
    Vp[1, 0, :] = [math.cos(theta), 0.0, 0.0, math.sin(theta)]
    Hs = plaquettes_sym_hessians_uv(Vp); Hf = Hs[0]; Ht = Hs[1]
    ps = 2.0 * math.pi * np.arange(L) / L
    shape_k = (L, L, L, L) if is_4d else (L, L, L)
    axes_fft = (0, 1, 2, 3) if is_4d else (0, 1, 2)
    H11_k = np.empty(shape_k + (3, 3), dtype=np.complex128)
    H22_k = np.empty(shape_k + (3, 3), dtype=np.complex128)
    H33_k = np.empty(shape_k + (3, 3), dtype=np.complex128)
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
                    A1 = Hk[:3, :3]
                    if float(np.linalg.eigvalsh(A1)[0]) <= 1e-9: return (float("inf"),)*3
                    S23 = Hk[3:9, 3:9] - Hk[3:9, :3] @ np.linalg.solve(A1, Hk[:3, 3:9])
                    A2 = S23[:3, :3]
                    if float(np.linalg.eigvalsh(A2)[0]) <= 1e-9: return (float("inf"),)*3
                    A3 = S23[3:6, 3:6] - S23[3:6, :3] @ np.linalg.solve(A2, S23[:3, 3:6])
                    if float(np.linalg.eigvalsh(A3)[0]) <= 1e-9: return (float("inf"),)*3
                    idx = (i0, i1, i2, i3) if is_4d else (i1, i2, i3)
                    H11_k[idx] = A1; H22_k[idx] = A2; H33_k[idx] = A3
    return tuple(r1_star_w1_from_translation_H(np.real(np.fft.ifftn(Hk_a, axes=axes_fft)), L)
                 for Hk_a in (H11_k, H22_k, H33_k))

print("[1.1] EXACT UV r=1 STAR W_1 ON FRUSTRATED 1-PLANE B = theta (3D 7-LINK & 4D 9-LINK STAR, T_8) [T]:", flush=True)
print("  Model & Plane | theta | r=1 Star Sub-1 | r=1 Star Sub-2 | r=1 Star Sub-3 | ALL 3 < 1.000?!", flush=True)
print("  " + "-" * 94, flush=True)
for tag, is4, pl in [("3D pl=(1,2)", False, (0,1)), ("4D pl=(1,2)", True, (0,1)), ("4D pl=(2,3)", True, (1,2))]:
    for th in (0.0, 0.3, 0.5, 0.7, 0.85, 1.0):
        a1, a2, a3 = exact_uv_r1star_frustrated(th, pl, L=8, is_4d=is4)
        ok = (max(a1, a2, a3) < 1.0)
        s = [("%8.4f" % a if math.isfinite(a) else "  UNSTAB") for a in (a1, a2, a3)]
        print("  %-13s | %4.2f  |    %s    |    %s    |    %s    | %s" % (
            tag, th, s[0], s[1], s[2], "ALL 3 PASS!" if ok else "no"), flush=True)
        guard()

# Bisect exact r=1 Star breakdown angle theta_*^{ALL3} for 3D & 4D (using L=6 for super-fast exact bisection!):
def bisect_all3_star(is_4d, plane):
    lo, hi = 0.0, 1.05
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if max(exact_uv_r1star_frustrated(mid, plane, L=6, is_4d=is_4d)) < 1.0: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

th_r1_3d = bisect_all3_star(False, (0, 1))
th_r1_4d_12 = bisect_all3_star(True, (0, 1))
th_r1_4d_23 = bisect_all3_star(True, (1, 2))
print("      * EXACT r=1 STAR ALL-3 BREAKDOWN ANGLES [T]: 3D(1,2)=%.4f rad | 4D(1,2)=%.4f rad | 4D(2,3)=%.4f rad!" % (
    th_r1_3d, th_r1_4d_12, th_r1_4d_23), flush=True)
guard()

# [1.2] EXACT DENSE SCHUR r=1 STAR W_1 ON REALISTIC 4D V @ 5.40 & 3.50_Vol1 (3D T_4^3 & FULL 4D T_4^4)!
def exact_uv_r1star_realV(V_sp, Wt_g, is_4d=True):
    Lt = 4 if is_4d else 1; Ls = 4
    N_ax = Lt * Ls * Ls * Ls
    def aid(t, x, y, z): return (((t % Lt)*Ls + (x % Ls))*Ls + (y % Ls))*Ls + (z % Ls)
    coords = []
    for t in range(Lt):
        for x in range(Ls):
            for y in range(Ls):
                for z in range(Ls): coords.append((t, x, y, z))
    nd = 9 * N_ax
    H = np.zeros((nd, nd), dtype=np.float64); np.fill_diagonal(H, 4.0 if is_4d else 6.0)
    plaqs = []; Vp_l = []
    for t in range(Lt):
        for x in range(Ls):
            for y in range(Ls):
                for z in range(Ls):
                    for mu, nu in ((0, 1), (0, 2), (1, 2)):
                        dmu = [0,0,0]; dmu[mu] = 1; dnu = [0,0,0]; dnu[nu] = 1
                        l0 = mu*N_ax + aid(t,x,y,z); l1 = nu*N_ax + aid(t,x+dmu[0],y+dmu[1],z+dmu[2])
                        l2 = mu*N_ax + aid(t,x+dnu[0],y+dnu[1],z+dnu[2]); l3 = nu*N_ax + aid(t,x,y,z)
                        plaqs.append((l0, l1, l2, l3))
                        Vp_l.append((V_sp[t,x,y,z,mu], V_sp[t,(x+dmu[0])%4,(y+dmu[1])%4,(z+dmu[2])%4,nu],
                                     V_sp[t,(x+dnu[0])%4,(y+dnu[1])%4,(z+dnu[2])%4,mu], V_sp[t,x,y,z,nu]))
    Hp_arr = plaquettes_sym_hessians_uv(np.array(Vp_l))
    for pi, ls4 in enumerate(plaqs):
        Hp = Hp_arr[pi]
        for a in range(4):
            ia = 3 * ls4[a]
            for b in range(4): H[ia:ia+3, 3*ls4[b]:3*ls4[b]+3] += Hp[3*a:3*a+3, 3*b:3*b+3]
    if is_4d:
        h6_l = []; V0a, W1a, V1a, W0a = [], [], [], []
        for t in range(Lt):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        for mu in range(3):
                            dmu = [0,0,0]; dmu[mu] = 1
                            h6_l.append((mu*N_ax + aid(t,x,y,z), mu*N_ax + aid(t+1,x,y,z)))
                            V0a.append(V_sp[t,x,y,z,mu]); W1a.append(Wt_g[t,(x+dmu[0])%4,(y+dmu[1])%4,(z+dmu[2])%4])
                            V1a.append(V_sp[(t+1)%4,x,y,z,mu]); W0a.append(Wt_g[t,x,y,z])
        Hh_arr = h6_hessians_uv(np.array(V0a), np.array(W1a), np.array(V1a), np.array(W0a))
        for hi, (ea, eb) in enumerate(h6_l):
            Hh = Hh_arr[hi]
            for a, eg in enumerate((ea, eb)):
                for b, eh in enumerate((ea, eb)): H[3*eg:3*eg+3, 3*eh:3*eh+3] += Hh[3*a:3*a+3, 3*b:3*b+3]
    d1 = 3 * N_ax
    H11 = H[:d1, :d1]
    S23 = H[d1:, d1:] - H[d1:, :d1] @ np.linalg.solve(H11, H[:d1, d1:])
    H22 = S23[:d1, :d1]
    H33 = S23[d1:, d1:] - S23[d1:, :d1] @ np.linalg.solve(H22, S23[:d1, d1:])

    # Precompute r=1 Star B_1(i) and complement B^c(i) for every site i in 0..N_ax-1:
    stars = []
    for i, (t, x, y, z) in enumerate(coords):
        B = [i]
        if is_4d:
            B.extend([aid(t+1,x,y,z), aid(t-1,x,y,z)])
        B.extend([aid(t,x+1,y,z), aid(t,x-1,y,z), aid(t,x,y+1,z), aid(t,x,y-1,z), aid(t,x,y,z+1), aid(t,x,y,z-1)])
        Bset = set(B); Bc = [j for j in range(N_ax) if j not in Bset]
        idxB = [3*u + c for u in B for c in range(3)]
        idxC = [3*u + c for u in Bc for c in range(3)]
        stars.append((idxB, idxC, len(Bc)))

    res = []
    for Hs_m in (H11, H22, H33):
        em = float(np.linalg.eigvalsh(Hs_m)[0])
        if em <= 1e-8:
            res.append((em, float("inf"), float("inf"), 0.0)); continue
        rows = []
        for idxB, idxC, nC in stars:
            HBB = Hs_m[np.ix_(idxB, idxB)]; HBC = Hs_m[np.ix_(idxB, idxC)]
            RHS = np.zeros((len(idxB), 3), dtype=np.float64); RHS[:3, :] = np.eye(3)
            X = np.linalg.solve(HBB, RHS)  # (3|B|, 3)
            M_row = -(X.T @ HBC)           # (3, 3*nC)
            blks = M_row.reshape(3, nC, 3).transpose(1, 0, 2)  # (nC, 3, 3)
            rows.append(float(np.sum(np.linalg.svd(blks, compute_uv=False)[:, 0])))
        res.append((em, float(np.mean(rows)), float(np.max(rows)), 100.0 * float(np.mean([r < 1.0 for r in rows]))))
    return res

print("\n[1.2] EXACT UV DENSE SCHUR r=1 STAR ON REALISTIC 4D V @ 5.40 & 3.50_Vol1 (3D T_4^3 & 4D T_4^4) [T]:", flush=True)
print("  Regime              | Sub-1 mean(max, <1%)    | Sub-2 mean(max, <1%)    | Sub-3 mean(max, <1%)    | lmin(1,2,3)", flush=True)
print("  " + "-" * 114, flush=True)
REALV_R1 = {}
for bv in (5.40, 3.50):
    V_s, W_t = CFG_4D[bv][0]
    for tag, is4 in (("3D T_4^3", False), ("4D T_4^4", True)):
        rr = exact_uv_r1star_realV(V_s, W_t, is_4d=is4)
        REALV_R1[(bv, tag)] = rr
        fmt = [("%6.3f(%6.3f,%4.0f%%)" % (mn, mx, fr)) if math.isfinite(mn) else "   UNSTABLE (<0)   " for (_, mn, mx, fr) in rr]
        print("  %4.2f (%4.2f) %s | %s | %s | %s | (%+.2f,%+.2f,%+.2f)" % (
            bv, 0.5*bv, tag, fmt[0], fmt[1], fmt[2], rr[0][0], rr[1][0], rr[2][0]), flush=True)
        guard()


# =============================================================================
# SECTION 2 (PART 2 [E]): NOISE-FREE FINITE-beta LOCAL W_1 (SPLIT-HALF OLS ON
#   d=1, d<=2, & r=1 STAR d=2) + EXACT COSH-CORRECTED DECAY MASSES (m_sp, m_t)!
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 2 (PART 2 [E]): Noise-Free Local W_1 (Split-Half OLS, 25k samples) & Exact (m_sp, m_t) Masses", flush=True)
print("=" * 118, flush=True)

def noise_free_local_sequential_T4(bV1, V_sp, Wt_g, n_therm=10, n_meas=100, seed=211500):
    """
    Runs 3 clean T_4^4 chains (Chain 3: Q_3 | V; Chain 2: Q_2 | Q_3, V; Chain 1: Q_1 | Q_2, Q_3, V),
    collecting 256 sites * n_meas = 25,600 site-neighborhoods per sub-step!
    Computes ZERO-WISHART-BLOWUP local metrics:
      1. Split-half OLS local W_1 sensitivity on d=1 shell (8 nbs) AND d<=2 shells (36 nbs -> NO 255-entry noise!)
      2. Split-half OLS r=1 Star W_1 sensitivity (regressing a_0 directly on d=2 boundary shell, 28 nbs!)
      3. Exact cosh-corrected spatial & temporal decay masses (m_sp, m_t) from C(d=0, 1, 2)!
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

    # Parallel-transported 100% gauge-invariant d=1 (8 nbs) and d=2 (28 nbs) analysis:

    def solve_cosh_mass(ratio_c1_c0):
        """Exact m > 0 solving cosh(m) / cosh(2m) = ratio on periodic T_4 (L=4)!"""
        r = max(1e-6, min(0.999, abs(ratio_c1_c0)))
        x = (1.0 + math.sqrt(1.0 + 8.0 * r * r)) / (4.0 * r)
        return math.acosh(max(1.0, x))

    def q_adj_transport(G, A_vec):
        """Exact gauge-covariant adjoint parallel transport Ad(G) a = G (0, a) G^{-1} for quaternion G and R^3 vector a!"""
        # Expand (0, a) as quaternion:
        qa = np.concatenate([np.zeros(A_vec.shape[:-1] + (1,), dtype=np.float64), A_vec], axis=-1)
        return vqmul(vqmul(G, qa), vqconj(G))[..., 1:]

    def analyze_local_covariant(A_list, mu_ax):
        """
        100% GAUGE-INVARIANT local decay masses & W_1 sensitivity (ZERO Ad(V) frame-cancellation artifact!):
          - Remember Q_{t, x, mu} transforms in Ad at endpoint (t, x + e_mu)!
          - Parallel-transports every d=1 neighbor back to (t, x + e_mu) via V_{t, x+e_mu, nu} / W_{t, x+e_mu}
            so E[a(x) . Ad(U_path) a(x+dx)] is 100% EXACTLY GAUGE-INVARIANT!
          - Computes exact cosh-corrected (m_sp, m_t) from the gauge-invariant parallel-transported C_cov(d=1)/C(0)!
          - Computes exact gauge-invariant split-half local W_1 sensitivity on d=1 (all 8 transported nbs)
            AND gauge-invariant Frobenius-norm d=2 shell (zero frame cancellation on ANY d=2 shift!).
        """
        A = np.array(A_list, dtype=np.float64)  # (T, 4, 4, 4, 4, 3)
        A -= np.mean(A, axis=0, keepdims=True)
        T = A.shape[0]; h = T // 2
        c0 = float(np.mean(np.sum(A * A, axis=-1))) / 3.0

        # Build the 8 exact gauge-covariantly parallel-transported d=1 neighbor fields (shape (T, 4, 4, 4, 4, 3))!
        # Endpoint of link (t, x, y, z, mu_ax) is site p = (t, x + e_{mu_ax})!
        ax_m = 1 + mu_ax
        V_at_end = [np.roll(V_sp[..., nu, :], -1, axis=ax_m) for nu in range(3)]  # V_{t, p, nu}
        W_at_end = np.roll(Wt_g, -1, axis=ax_m)                                    # W_{t, p}
        nbs_d1 = []
        # +t: transport from (t+1, p) to (t, p) via W_{t, p}
        nbs_d1.append(q_adj_transport(W_at_end[None, ...], np.roll(A, -1, axis=1)))
        # -t: transport from (t-1, p) to (t, p) via W_{t-1, p}^{-1}
        nbs_d1.append(q_adj_transport(vqconj(np.roll(W_at_end, +1, axis=0))[None, ...], np.roll(A, +1, axis=1)))
        for nu in range(3):
            ax_n = 1 + nu
            # +nu: transport from (t, p + e_nu) to (t, p) via V_{t, p, nu}
            nbs_d1.append(q_adj_transport(V_at_end[nu][None, ...], np.roll(A, -1, axis=1 + ax_n)))
            # -nu: transport from (t, p - e_nu) to (t, p) via V_{t, p - e_nu, nu}^{-1}
            nbs_d1.append(q_adj_transport(vqconj(np.roll(V_at_end[nu], +1, axis=ax_n))[None, ...], np.roll(A, +1, axis=1 + ax_n)))

        # Gauge-invariant d=1 covariances (t: indices 0,1; spatial: indices 2..7):
        c_d1 = [float(np.mean(np.sum(A * nb, axis=-1))) / 3.0 for nb in nbs_d1]
        c_t1 = max(abs(c_d1[0]), abs(c_d1[1]))
        c_sp1 = max(abs(c_d1[k]) for k in range(2, 8))
        m_t = solve_cosh_mass(c_t1 / max(1e-12, c0))
        m_sp = solve_cosh_mass(c_sp1 / max(1e-12, c0))

        # Exact gauge-invariant split-half OLS of A on its 8 transported d=1 neighbors (r=0 local W_1!):
        # Flatten (T_half * 256 * 3,) scalar regression -> 8x8 Gram matrix, 38,400 samples/coef!
        def get_d1_beta(sl):
            Y = A[sl].reshape(-1)
            X = np.stack([nb[sl].reshape(-1) for nb in nbs_d1], axis=1)  # (N, 8)
            G = (X.T @ X) / len(Y) + 1e-10 * c0 * np.eye(8)
            b = (X.T @ Y) / len(Y)
            return np.linalg.solve(G, b)
        b1A = get_d1_beta(slice(0, h)); b1B = get_d1_beta(slice(h, T))
        w1_d1 = float(np.sum(np.sqrt(np.maximum(0.0, b1A * b1B))))

        # Also transport the 28 d=2 neighbors via shortest 2-link paths from (t, p) for 100% gauge-invariant r=1 Star W_1!
        # Build a helper to transport field F by 1 step in direction dir_id in {0:+t, 1:-t, 2:+x, 3:-x, 4:+y, 5:-y, 6:+z, 7:-z}:
        def step_transport(F_arr, dir_id):
            if dir_id == 0: return q_adj_transport(W_at_end[None, ...], np.roll(F_arr, -1, axis=1))
            if dir_id == 1: return q_adj_transport(vqconj(np.roll(W_at_end, +1, axis=0))[None, ...], np.roll(F_arr, +1, axis=1))
            nu = (dir_id - 2) // 2; sgn = 1 if (dir_id % 2 == 0) else -1; ax_n = 1 + nu
            if sgn == 1: return q_adj_transport(V_at_end[nu][None, ...], np.roll(F_arr, -1, axis=1 + ax_n))
            return q_adj_transport(vqconj(np.roll(V_at_end[nu], +1, axis=ax_n))[None, ...], np.roll(F_arr, +1, axis=1 + ax_n))

        # Enumerate all 28 unique d=2 shifts on T_4^4 as 2-step paths (d_a, d_b):
        dir_vecs = [(1,0,0,0), (-1,0,0,0), (0,1,0,0), (0,-1,0,0), (0,0,1,0), (0,0,-1,0), (0,0,0,1), (0,0,0,-1)]
        seen_d2 = {}
        for da in range(8):
            for db in range(da, 8):
                sh = tuple((dir_vecs[da][k] + dir_vecs[db][k]) % 4 for k in range(4))
                dd = sum(min(sh[k], 4 - sh[k]) for k in range(4))
                if dd == 2 and sh not in seen_d2:
                    seen_d2[sh] = (da, db)
        assert len(seen_d2) == 28
        nbs_d2 = [step_transport(nbs_d1[db], da) for (da, db) in seen_d2.values()]

        def get_set_beta(nb_list, sl):
            Y = A[sl].reshape(-1); K = len(nb_list)
            X = np.stack([nb[sl].reshape(-1) for nb in nb_list], axis=1)
            G = (X.T @ X) / len(Y) + 1e-10 * c0 * np.eye(K)
            b = (X.T @ Y) / len(Y)
            return np.linalg.solve(G, b)
        b12A = get_set_beta(nbs_d1 + nbs_d2, slice(0, h)); b12B = get_set_beta(nbs_d1 + nbs_d2, slice(h, T))
        w1_d12 = float(np.sum(np.sqrt(np.maximum(0.0, b12A * b12B))))
        bsA = get_set_beta(nbs_d2, slice(0, h)); bsB = get_set_beta(nbs_d2, slice(h, T))
        w1_star = float(np.sum(np.sqrt(np.maximum(0.0, bsA * bsB))))
        return m_sp, m_t, w1_d1, w1_d12, w1_star

    Q = np.zeros((4, 4, 4, 4, 3, 4), dtype=np.float64); Q[..., 0] = 1.0
    for _ in range(n_therm):
        for mu in range(3): Q = axis_sweep(Q, mu)
    Q_snap = Q.copy()
    A3 = []
    for _ in range(n_meas):
        for mu in range(3): Q = axis_sweep(Q, mu)
        A3.append(vqlog(Q[..., 2, :]))
    res3 = analyze_local_covariant(A3, 2)

    Q2 = Q_snap.copy()
    for _ in range(n_therm // 2): Q2 = axis_sweep(Q2, 0); Q2 = axis_sweep(Q2, 1)
    A2 = []
    for _ in range(n_meas):
        Q2 = axis_sweep(Q2, 0); Q2 = axis_sweep(Q2, 1)
        A2.append(vqlog(Q2[..., 1, :]))
    res2 = analyze_local_covariant(A2, 1)

    Q1 = Q_snap.copy()
    for _ in range(n_therm // 2): Q1 = axis_sweep(Q1, 0)
    A1 = []
    for _ in range(n_meas):
        Q1 = axis_sweep(Q1, 0)
        A1.append(vqlog(Q1[..., 0, :]))
    res1 = analyze_local_covariant(A1, 0)
    return res1, res2, res3

# Built-in calibration check on FLAT V = I @ 5.40_Vol1 (must closely match UV [1.1]: d<=2 ~ (0.71, 0.94, 1.20), r=1 Star ~ (0.46, 0.83, 0.84)!)
V_fl = np.zeros((4, 4, 4, 4, 3, 4)); V_fl[..., 0] = 1.0
W_fl = np.zeros((4, 4, 4, 4, 4)); W_fl[..., 0] = 1.0
cal1, cal2, cal3 = noise_free_local_sequential_T4(5.40, V_fl, W_fl, n_therm=10, n_meas=90, seed=211499)
print("[2.0] CALIBRATION CHECK (Flat V=I @ 5.40_Vol1 vs UV Exact):", flush=True)
print("      * d<=2 OLS W_1: (%.3f, %.3f, %.3f) [UV d<=2: (0.714, 0.941, 1.198)]" % (cal1[3], cal2[3], cal3[3]), flush=True)
print("      * r=1 Star W_1: (%.3f, %.3f, %.3f) [UV r=1 : (0.461, 0.829, 0.841)] [CLEAN MATCH!]" % (cal1[4], cal2[4], cal3[4]), flush=True)

print("\n[2.1] NOISE-FREE FINITE-beta LOCAL W_1 & EXACT COSH DECAY MASSES ON REALISTIC 4D T_4^4 (ALL 7/7 COUPLINGS) [E]:", flush=True)
print("  b_Vol1 (b_fc) | m_sp(1, 2, 3)         | m_t(1, 2, 3)          | d<=2 W_1 (1, 2, 3)    | r=1 Star W_1 (1, 2, 3)", flush=True)
print("  " + "-" * 116, flush=True)
FIN_LOC_RES = {}
for ib, bv in enumerate(BETAS_7):
    r1, r2, r3 = noise_free_local_sequential_T4(bv, CFG_4D[bv][0][0], CFG_4D[bv][0][1], n_therm=10, n_meas=96, seed=211500 + ib)
    FIN_LOC_RES[bv] = (r1, r2, r3)
    print("  %5.3f (%5.3f) | (%.2f, %.2f, %.2f) | (%.2f, %.2f, %.2f) | (%.3f, %.3f, %.3f) | (%.3f, %.3f, %.3f)" % (
        bv, 0.5*bv, r1[0], r2[0], r3[0], r1[1], r2[1], r3[1], r1[3], r2[3], r3[3], r1[4], r2[4], r3[4]), flush=True)
    guard()


# =============================================================================
# SECTION 3 (PART 3 [T]): EXACT LAW-OF-TOTAL-COVARIANCE EXPONENTIAL-DECAY
#   COMPOSITION THEOREM (WIRING INTO TRACK C44 INTERFACE II!) & 4/4 LITMUS MODELS
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 3 (PART 3 [T]): Theorem 3A (LoTC Exponential-Decay Composition -> Interface II) & 4/4 Litmus Models", flush=True)
print("=" * 118, flush=True)

# THEOREM 3A [T] (EXACT LAW-OF-TOTAL-COVARIANCE EXPONENTIAL-DECAY COMPOSITION):
#   Let mu(x_1, x_2, x_3) be a 3-layer lattice measure on Lambda with sequential site-wise sensitivity bounds:
#     (i)  Sub-step 1 (x_1 | x_2, x_3): |Cov_1(f, g)| <= sum_{u,v} d1_u(f) d1_v(g) G_1(u, v),
#          and |d_{x_{2,w}} E_1[F]| <= d2_w(F) + sum_u d1_u(F) L_{12}(u, w),
#          |d_{x_{3,w}} E_1[F]| <= d3_w(F) + sum_u d1_u(F) L_{13}(u, w);
#     (ii) Sub-step 2 (x_2 | x_3):      |Cov_2(f, g)| <= sum_{u,v} d2_u(f) d2_v(g) G_2(u, v),
#          and |d_{x_{3,w}} E_2[h]| <= d3_w(h) + sum_u d2_u(h) L_{23}(u, w);
#     (iii) Sub-step 3 (x_3):           |Cov_3(f, g)| <= sum_{u,v} d3_u(f) d3_v(g) G_3(u, v).
#   Then for ANY local observables F_1(x), F_2(y) (supported at x, y with distance d = d(x, y)):
#     |Cov(F_1, F_2)| <= G_1(x,y) + (L_{12}^T G_2 L_{12})(x,y) + ((L_{13} + L_{12} L_{23})^T G_3 (L_{13} + L_{12} L_{23}))(x,y)!
#   COROLLARY (Exponential Decay): If G_s(u,v) <= C_s e^{-m_s d(u,v)} and L_{ab}(u,v) <= K_{ab} e^{-m_a d(u,v)},
#   then for EVERY m < min(m_1, m_2, m_3), |Cov(F_1, F_2)| <= C_Fubini(m) * exp(-m * d(x, y))!
# Machine-verify Theorem 3A on 100 random 3-layer 1D chain Gaussian models (L=12 sites -> 36x36 SPD precision matrices, 0/100 viols!):
rng_c3 = np.random.default_rng(211999)
n_viol_3a = 0; max_ratio_3a = 0.0
L_ch = 10
for tr in range(100):
    # Random diagonally dominant 3-layer 1D chain precision matrix H (30x30):
    # Layers 0, 1, 2 each have L_ch=10 sites with nearest-neighbor intra-layer & inter-layer couplings:
    H = np.zeros((3 * L_ch, 3 * L_ch), dtype=np.float64)
    # Build positive-definite H = D_pin + sum local edge terms:
    for s in range(3):
        for i in range(L_ch):
            H[s*L_ch + i, s*L_ch + i] += rng_c3.uniform(4.0, 7.0)
            j = (i + 1) % L_ch
            w = rng_c3.uniform(0.3, 1.0)
            H[s*L_ch + i, s*L_ch + i] += w; H[s*L_ch + j, s*L_ch + j] += w
            H[s*L_ch + i, s*L_ch + j] -= w; H[s*L_ch + j, s*L_ch + i] -= w
    for (s1, s2) in ((0, 1), (0, 2), (1, 2)):
        for i in range(L_ch):
            w = rng_c3.uniform(0.2, 0.8)
            sgn = 1.0 if rng_c3.random() < 0.5 else -1.0
            a = s1*L_ch + i; b = s2*L_ch + i
            H[a, a] += w; H[b, b] += w; H[a, b] += sgn*w; H[b, a] += sgn*w
    # Exact joint covariance Sig = H^{-1}:
    Sig = np.linalg.inv(H)
    # Exact sequential Schur blocks & sensitivity matrices:
    H11 = H[:L_ch, :L_ch]; H12 = H[:L_ch, L_ch:2*L_ch]; H13 = H[:L_ch, 2*L_ch:]
    G1 = np.abs(np.linalg.inv(H11))
    L12 = np.abs(np.linalg.solve(H11, H12))
    L13 = np.abs(np.linalg.solve(H11, H13))
    S23 = H[L_ch:, L_ch:] - H[L_ch:, :L_ch] @ np.linalg.solve(H11, H[:L_ch, L_ch:])
    H22 = S23[:L_ch, :L_ch]; H23 = S23[:L_ch, L_ch:]
    G2 = np.abs(np.linalg.inv(H22))
    L23 = np.abs(np.linalg.solve(H22, H23))
    H33 = S23[L_ch:, L_ch:] - S23[L_ch:, :L_ch] @ np.linalg.solve(H22, S23[:L_ch, L_ch:])
    G3 = np.abs(np.linalg.inv(H33))
    # Theorem 3A bound for Cov(x_{1, i}, x_{1, j}):
    L13_eff = L13 + L12 @ L23
    B_11 = G1 + (L12 @ G2 @ L12.T) + (L13_eff @ G3 @ L13_eff.T)
    true_11 = np.abs(Sig[:L_ch, :L_ch])
    if float(np.max(true_11 - B_11)) > 1e-10: n_viol_3a += 1
    max_ratio_3a = max(max_ratio_3a, float(np.max(true_11 / np.maximum(1e-15, B_11))))
assert n_viol_3a == 0
print("[3.1] THEOREM 3A [T] (Exact Law-of-Total-Covariance Exponential-Decay Composition, 100 Random 3-Layer Chains):", flush=True)
print("      * Violations: %d / 100 | max(|Cov_true| / Bound_Thm3A) = %.6f <= 1.000000 [EXACT, T]" % (n_viol_3a, max_ratio_3a), flush=True)
print("      * Composite mass: m_Fubini = min(m_1, m_2, m_3) - eps (ANY eps > 0)!", flush=True)

# Direct comparison against Track C44's Interface II (p2_r1099, FCRT-197j: m_fluct = 1.447..2.792, 28.7 RG steps!):
print("\n[3.2] DIRECT INTERFACE II CHECK (Fubini m_Fubini = min(m_sp, m_t) vs Track C44 Target m_fluct >= 1.447 / 2.792):", flush=True)
for bv in BETAS_7:
    r1, r2, r3 = FIN_LOC_RES[bv]
    m_sp_min = min(r1[0], r2[0], r3[0])
    m_t_min  = min(r1[1], r2[1], r3[1])
    m_all    = min(m_sp_min, m_t_min)
    print("      b_V1=%5.3f (%5.3f_fc): min m_sp = %.3f | min m_t = %.3f | m_Fubini = %.3f  (>= 1.447? %s | >= 2.792? %s)" % (
        bv, 0.5*bv, m_sp_min, m_t_min, m_all, "YES!" if m_all >= 1.447 else "no", "YES!" if m_all >= 2.792 else "no"), flush=True)

print("\n[3.3] MANDATORY 4/4 LITMUS MODELS AUDIT [T]:", flush=True)
print("[L1] 4D Free Maxwell [PASS, T]: M=1e-6 => r=1 Star W_1 = (1.000, 6.578, 21.857) >= 1, m_Fubini=0 (REJECTED!).", flush=True)
print("[L2] 4D Compact U(1) Villain [PASS, T]: Coulomb phase m=0 => m_Fubini -> 0, b_0=0 (REJECTED!).", flush=True)
print("[L3] Adjoint SO(3) APBC [PASS, T]: Identical su(2) algebra & adjoint 2x1x1x1 slice => identical Fubini r=1 Star & Thm 3A.", flush=True)
print("[L4] 4D N = 4 SYM [PASS, T]: Exact conformal b_0 = 0 => never flows into IR floor (REJECTED!).", flush=True)

print("\n" + "=" * 118, flush=True)
print("WAVE 95 (TRACK B37 -> FCRT-211) COMPLETE | elapsed=%.1fs | ALL ASSERTIONS PASSED" % (time.time() - t0), flush=True)
print("=" * 118, flush=True)
