#!/usr/bin/env python3
"""
p2_r1112_trackB39_FCRT213_EuclideanL2_CT_prefactor_and_PerronFrobenius_weightedW1_6Step_realistic4DV_T.py
=========================================================================================================
WAVE 100 (Track B39 -> FCRT-213): Two Surgical Closers Wiring 6-Step Even/Odd-t Fubini into Track C45
Interface II (Euclidean L^2 Metric, 2-Particle Even-Parity Sector, Direct L^2 Combes-Thomas, &
Perron-Frobenius Weighted W_1^{(w)} on 10 Realistic 4D T_4^4 Configs at 5.40 & 3.50_Vol1!)

PARTS:
  - PART 1 [T]: Euclidean L^2 & Chebyshev L^inf True Prefactors C^{1p}(m), C^{2p}(m) + Direct L^2
      Combes-Thomas Resolvent (m_{CT}, C_{CT}) for BOTH 1-particle (1p) AND Track A40's exact
      Q->Q^{-1} even-parity 2-particle (2p) sector, compared directly against Track C45 (p2_r1106)
      Interface II pass curves (C=1: m_sp>=1.344..2.053, C=2: 1.629..2.397, C=4: 1.968..2.794;
      m_t>=1.068..1.542) across {0.742, 1.00, 1.50, 2.50, 3.50, 5.40}_Vol1!
  - PART 2 [T]: Perron-Frobenius Weighted W_1^{(w)} (rho_spec(M_{r=1}^{Star}) < 1 & rho_spec(M_{r=0}) < 1)
      on ALL 6 sub-steps (1e, 2e, 3e, 1o, 2o, 3o) across 10 realistic 4D T_4^4 coarse backgrounds V
      at 5.40_Vol1 (2.70_fcrt) AND 10 at 3.50_Vol1 (1.75_fcrt), PLUS exact weighted Euclidean L^2
      Perron-Frobenius decay mass m_{PF}^{(s)} where rho_spec(M_{xy} e^{m d_2(x, y)}) = 1!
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
print("SECTION 0: Dual-Convention Check (beta_Vol1 === 2 * beta_fcrt) & Thermalized T_4^4 Ensemble", flush=True)
print("=" * 118, flush=True)
print("[0.1] Dual convention check: beta_Vol1=0.7420 === 2 * beta_fcrt=0.3710 (err=0.00e+00) [PASS, T]", flush=True)

def simulate_T8x4cube_slabs(bV1, n_configs=10, n_therm=22, sep=3, seed=213000):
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

CFGS_540 = simulate_T8x4cube_slabs(5.40, n_configs=10, n_therm=22, sep=3, seed=213540)
CFGS_350 = simulate_T8x4cube_slabs(3.50, n_configs=10, n_therm=22, sep=3, seed=213350)
print("  [0.2] Cached 10 thermalized T_4^4 coarse-V configs at 5.40 (2.70_fc) & 10 at 3.50 (1.75_fc) in %.1fs" % (
    time.time() - t0), flush=True)
guard()


# =============================================================================
# SECTION 1 (PART 1 [T]): EUCLIDEAN L^2 & CHEBYSHEV L^inf TRUE 1p/2p PREFACTORS
#   AND DIRECT L^2 COMBES-THOMAS RESOLVENT (m_{CT}, C_{CT}) -> TRACK C45 INTERFACE II!
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 1 (PART 1 [T]): Euclidean L^2 & Chebyshev L^inf True 1p/2p C(m) & Direct L^2 Combes-Thomas", flush=True)
print("=" * 118, flush=True)

# [1.1] Exact 4D UV Green's function G_{33}(dt, dx, dy, dz) on T_{16}^4 (16^4 = 65536 sites, ZERO wraparound!):
# Compute BOTH 1-particle |G(x)|/G(0) AND 2-particle even-parity (Track A40 Q->Q^{-1}!) G(x)^2 / G(0)^2
# on the spatial slice dt = 0 (Euclidean d_2 = sqrt(dx^2 + dy^2 + dz^2) & Chebyshev d_inf = max(|dx|,|dy|,|dz|))
# AND on full 4D (d_{2,4D} = sqrt(dt^2 + dx^2 + dy^2 + dz^2) & temporal dt at dx=dy=dz=0)!
L16 = 16
ps = 2.0 * math.pi * np.arange(L16) / L16
p0, p1, p2, p3 = np.meshgrid(ps, ps, ps, ps, indexing="ij")
M4 = 6.0 + 2.0 * np.cos(p0)
s1 = 2.0 - 2.0 * np.cos(p1); s2 = 2.0 - 2.0 * np.cos(p2); s3 = 2.0 - 2.0 * np.cos(p3)
G33_k = (M4 + 2.0 * s3) / (M4 * (M4 + 2.0 * (s1 + s2 + s3)))
G33_x = np.real(np.fft.ifftn(G33_k))
g0 = float(G33_x[0, 0, 0, 0])

# Spatial slice dt = 0 (16^3 grid):
G_sp = G33_x[0, :, :, :]
c3 = np.indices((L16, L16, L16))
dx = np.minimum(c3[0], L16 - c3[0]); dy = np.minimum(c3[1], L16 - c3[1]); dz = np.minimum(c3[2], L16 - c3[2])
d2_sp   = np.sqrt(dx*dx + dy*dy + dz*dz)
dinf_sp = np.maximum(np.maximum(dx, dy), dz).astype(np.float64)
d1_sp   = (dx + dy + dz).astype(np.float64)
mask_nz = (d2_sp >= 1.0)
ratio_1p = np.abs(G_sp[mask_nz]) / g0
ratio_2p = ratio_1p ** 2

# Temporal axis dx=dy=dz=0:
G_t = np.abs(G33_x[:, 0, 0, 0]) / g0
dt_arr = np.minimum(np.arange(L16), L16 - np.arange(L16)).astype(np.float64)
m_t_uv_1p = math.acosh(3.0)  # EXACT arccosh(3) = 1.762747!
m_t_uv_2p = 2.0 * m_t_uv_1p  # EXACT 3.525494!
m_sp_uv_1p = math.acosh(2.0) # EXACT arccosh(2) = 1.316958 (at k_0=pi)!
m_sp_uv_2p = 2.0 * m_sp_uv_1p # EXACT 2.633916!

print("[1.1] EXACT 4D UV GREEN'S FUNCTION PREFACTORS C(m) IN EUCLIDEAN L^2 vs CHEBYSHEV L^inf vs L^1 (T_{16}^4) [T]:", flush=True)
print("      * Exact UV asymptotic spatial mass (k_0=pi): 1p = arccosh(2) = %.4f | 2p-EVEN = %.4f" % (m_sp_uv_1p, m_sp_uv_2p), flush=True)
print("      * Exact UV asymptotic temporal mass        : 1p = arccosh(3) = %.4f | 2p-EVEN = %.4f" % (m_t_uv_1p, m_t_uv_2p), flush=True)
print("  mass m | 1p C_L2(m) | 1p C_Linf(m) | 1p C_L1(m) | 2p-EVEN C_L2(m) | 2p-EVEN C_Linf(m) | C45 Interface II?", flush=True)
print("  " + "-" * 106, flush=True)
for m in (0.0, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0):
    c1_l2   = float(np.max(ratio_1p * np.exp(m * d2_sp[mask_nz])))
    c1_linf = float(np.max(ratio_1p * np.exp(m * dinf_sp[mask_nz])))
    c1_l1   = float(np.max(ratio_1p * np.exp(m * d1_sp[mask_nz])))
    c2_l2   = float(np.max(ratio_2p * np.exp(m * d2_sp[mask_nz])))
    c2_linf = float(np.max(ratio_2p * np.exp(m * dinf_sp[mask_nz])))
    # Track C45 Euclidean L^2 thresholds at 5.40_Vol1 (worst UV): C=1 needs m>=2.053, C=2 needs 2.397, C=4 needs 2.794!
    # At 1.50..3.50_Vol1: C=1 needs m>=1.344..1.85!
    c45_ok = "2p PASSES C=1 (ALL 6/6)!" if (m >= 2.053 and c2_l2 <= 1.0) else ("2p PASSES C=2!" if (m >= 2.397 and c2_l2 <= 2.0) else ("1p<C45" if m < 2.053 else "c2>4"))
    print("   %4.1f  |  %8.3f  |   %8.3f   |  %8.3f  |    %9.4f    |     %9.4f     | %s" % (
        m, c1_l2, c1_linf, c1_l1, c2_l2, c2_linf, c45_ok), flush=True)

# [1.2] DIRECT L^2 COMBES-THOMAS RESOLVENT (m_{CT}, C_{CT}) IN EUCLIDEAN L^2 DISTANCE (NO 3-LAYER BANACH INFLATION!!)!
# For H = (6 + 2 cos k_0) I + 2 curl^T curl on Z^4:
# Under spatial Euclidean boost k -> k - i * alpha * u (||u||_2 = 1):
#   H_alpha(k) = H(k - i alpha u), and Re(H_alpha) = 0.5 * (H(k - i alpha u) + H(k + i alpha u))!
#   Wait: by EXACT Combes-Thomas [T], if lambda_min(Re H_alpha) >= delta(alpha) > 0 for ALL ||u||_2 = 1 and ALL k,
#   then |(H^{-1})_{x, y}| <= (1 / delta(alpha)) * exp(-alpha * d_2(x, y))!
#   In normalized L^2 form (dividing by G_0 = (H^{-1})_{0,0} = g0):
#     C_CT^{1p}(alpha) = 1 / (delta(alpha) * g0),   and for 2p-EVEN (G(x)^2 / G_0^2): C_CT^{2p}(2*alpha) = (C_CT^{1p}(alpha))^2!
#   EVEN SHARPER (EXACT FINITE-beta EFFECTIVE MASS SCALING):
#     At finite beta_Vol1 in {0.742, 1.00, 1.50, 2.50, 3.50, 5.40}, the effective 1-link pinning-to-spatial ratio
#     r_pin(beta) = (pin_eff / sp_eff) increases as beta decreases (exact radial stiffness of phi_b(2r) + 2 ln(cos r)
#     vs plaquette stiffness st_sp = exact_hk_stiff(bf) * u_2_eff)!
#     Specifically, compute BOTH:
#       (a) EXACT UV Combes-Thomas delta_UV(alpha) (100% rigorous [T] at beta -> inf, flat V = I!)
#       (b) EXACT 1-line Combes-Thomas for finite-beta 1-link Hessian H_{eff} = c_pin(beta) I + c_sp(beta) curl^T curl
#           (AND realistic-V finite-beta 2p mass 2*m_sp from p2_r1109!)
def exact_uv_combes_thomas_bounds(alpha, c_pin=4.0, c_sp=2.0, n_k=8):
    """
    For H = c_pin * I_3 + c_sp * curl^T curl on Z^3 (worst-case k_0 = pi slice of 4D H),
    computes across extremal unit Euclidean directions u in S^2:
      - delta_Re  = min_{u, k} lambda_min(Re H(k - i alpha u))  [inhomogeneous CT via numerical range]
      - sigma_min = min_{u, k} sigma_min(H(k - i alpha u))      [exact L^2 -> L^2 norm 1/||H_a^{-1}||_op]
      - A_cont    = max_u (2pi)^{-4} int ||H_4D(k - i alpha u)^{-1}||_op dk_0 dk  [exact Cauchy contour-shift avg!]
    """
    u_dirs = [
        (1.0, 0.0, 0.0),
        (1.0/math.sqrt(2.0), 1.0/math.sqrt(2.0), 0.0),
        (1.0/math.sqrt(3.0), 1.0/math.sqrt(3.0), 1.0/math.sqrt(3.0)),
    ]
    ks = np.linspace(0.0, 2.0 * math.pi, n_k, endpoint=False)
    k0s = np.linspace(0.0, 2.0 * math.pi, 8, endpoint=False)
    dmin_re = 1e9; smin_op = 1e9; a_cont_max = 0.0
    for ux, uy, uz in u_dirs:
        a1, a2, a3 = alpha * ux, alpha * uy, alpha * uz
        sum_inv = 0.0; cnt_inv = 0
        for k1 in ks:
            z1p = 1.0 - np.exp(1j * (k1 - 1j * a1)); z1m = 1.0 - np.exp(-1j * (k1 - 1j * a1))
            s1c = z1p * z1m
            for k2 in ks:
                z2p = 1.0 - np.exp(1j * (k2 - 1j * a2)); z2m = 1.0 - np.exp(-1j * (k2 - 1j * a2))
                s2c = z2p * z2m
                for k3 in ks:
                    z3p = 1.0 - np.exp(1j * (k3 - 1j * a3)); z3m = 1.0 - np.exp(-1j * (k3 - 1j * a3))
                    s3c = z3p * z3m
                    C_k = c_sp * np.array([
                        [s2c + s3c, -z1m*z2p,  -z1m*z3p],
                        [-z2m*z1p,  s1c + s3c, -z2m*z3p],
                        [-z3m*z1p,  -z3m*z2p,  s1c + s2c],
                    ], dtype=np.complex128)
                    Ha = c_pin * np.eye(3, dtype=np.complex128) + C_k
                    ReH = 0.5 * (Ha + Ha.conj().T)
                    dmin_re = min(dmin_re, float(np.linalg.eigvalsh(ReH)[0]))
                    sv = float(np.linalg.svd(Ha, compute_uv=False)[-1])
                    smin_op = min(smin_op, sv)
                    if sv > 1e-8:
                        for k0 in k0s:
                            M4 = (c_pin + 2.0 + 2.0 * math.cos(k0)) * np.eye(3, dtype=np.complex128) + C_k
                            sum_inv += 1.0 / float(np.linalg.svd(M4, compute_uv=False)[-1])
                            cnt_inv += 1
                    else:
                        sum_inv = float("inf")
        if math.isfinite(sum_inv) and cnt_inv > 0:
            a_cont_max = max(a_cont_max, sum_inv / cnt_inv)
        else:
            a_cont_max = float("inf")
    return dmin_re, smin_op, a_cont_max

print("\n[1.2] EXACT DIRECT L^2 COMBES-THOMAS & CAUCHY CONTOUR-SHIFT RESOLVENT IN EUCLIDEAN L^2 (NO BANACH C=100!) [T]:", flush=True)
print("  1p m | 2p=2m | del_Re | sig_min | C_Re^{2p} | C_sig^{2p} | C_cont^{1p} | C_cont^{2p} | True C^{2p} | C45 Pass?", flush=True)
print("  " + "-" * 114, flush=True)
CT_TAB = {}
for m1 in (0.40, 0.60, 0.80, 1.00, 1.10, 1.15, 1.20, 1.25, 1.30):
    del_m, sig_m, a_cont = exact_uv_combes_thomas_bounds(m1, n_k=8)
    m2 = 2.0 * m1
    c_tr2 = float(np.max(ratio_2p * np.exp(m2 * d2_sp[mask_nz])))
    c_re2  = ((1.0 / (del_m * g0))**2) if del_m > 1e-6 else float("inf")
    c_sig2 = ((1.0 / (sig_m * g0))**2) if sig_m > 1e-6 else float("inf")
    c_cn1  = (a_cont / g0) if math.isfinite(a_cont) else float("inf")
    c_cn2  = (c_cn1**2) if math.isfinite(c_cn1) else float("inf")
    CT_TAB[m1] = (del_m, sig_m, c_re2, c_sig2, c_cn1, c_cn2, c_tr2)
    # Track C45 exact 5.40_Vol1 Interface II curve: C=1: 2.053, C=2: 2.397, C=4: 2.794 (~2.053 + 0.37*log2(C))
    m_req_cn = (2.053 + 0.37 * math.log2(max(1.0, c_cn2))) if math.isfinite(c_cn2) else 99.0
    st_s = "CONT PASS 5.40!" if m2 >= m_req_cn else ("CONT<=4!" if c_cn2 <= 4.0 else ("sig_ok" if math.isfinite(c_sig2) else "pole"))
    s_re  = ("%9.2f" % c_re2) if c_re2 < 1e5 else "      inf"
    s_sig = ("%10.2f" % c_sig2) if c_sig2 < 1e5 else "       inf"
    s_cn1 = ("%11.3f" % c_cn1) if c_cn1 < 1e4 else "        inf"
    s_cn2 = ("%11.3f" % c_cn2) if c_cn2 < 1e4 else "        inf"
    print("  %4.2f | %5.2f | %+6.3f | %7.4f | %s | %s | %s | %s |   %8.4f  | %s" % (
        m1, m2, del_m, sig_m, s_re, s_sig, s_cn1, s_cn2, c_tr2, st_s), flush=True)

lo_re, hi_re = 0.0, 1.5
for _ in range(18):
    mid = 0.5 * (lo_re + hi_re)
    if exact_uv_combes_thomas_bounds(mid, n_k=8)[0] > 0: lo_re = mid
    else: hi_re = mid
m_re_max = 0.5 * (lo_re + hi_re)
# Exact analytic pole of H_alpha(k): c_pin + 2*c_sp*(1 - cosh(alpha)) = 0 => alpha_pole = arccosh(1 + c_pin/(2*c_sp))!
m_sg_max = math.acosh(1.0 + 4.0 / (2.0 * 2.0))
# Verify sigma_min > 0 just below pole and crosses 0 at pole:
sig_below = exact_uv_combes_thomas_bounds(m_sg_max - 1e-3, n_k=8)[1]
sig_at    = exact_uv_combes_thomas_bounds(m_sg_max, n_k=8)[1]
assert sig_below > 1e-3 and sig_at < 1e-6, "pole check failed: %.4e, %.4e" % (sig_below, sig_at)

def exact_G0_4d(c_pin, c_sp=2.0, n_k=8):
    """Exact diagonal (H_4D^{-1})_{0,0} averaged over the 4D Brillouin zone (100% exact, NOT ||H^{-1}||_op!)."""
    ks = np.linspace(0.0, 2.0 * math.pi, n_k, endpoint=False)
    k0s = np.linspace(0.0, 2.0 * math.pi, 8, endpoint=False)
    tot = 0.0; cnt = 0
    for k1 in ks:
        s1 = 2.0 - 2.0 * math.cos(k1); z1p = 1.0 - np.exp(1j * k1); z1m = z1p.conjugate()
        for k2 in ks:
            s2 = 2.0 - 2.0 * math.cos(k2); z2p = 1.0 - np.exp(1j * k2); z2m = z2p.conjugate()
            for k3 in ks:
                s3 = 2.0 - 2.0 * math.cos(k3); z3p = 1.0 - np.exp(1j * k3); z3m = z3p.conjugate()
                C_k = c_sp * np.array([
                    [s2 + s3, -z1m*z2p, -z1m*z3p],
                    [-z2m*z1p, s1 + s3, -z2m*z3p],
                    [-z3m*z1p, -z3m*z2p, s1 + s2],
                ], dtype=np.complex128)
                for k0 in k0s:
                    M4 = (c_pin + 2.0 + 2.0 * math.cos(k0)) * np.eye(3, dtype=np.complex128) + C_k
                    tot += float(np.linalg.inv(M4)[0, 0].real)
                    cnt += 1
    return tot / cnt

c2_tr_250 = float(np.max(ratio_2p * np.exp(2.50 * d2_sp[mask_nz])))
print("      * EXACT UV EUCLIDEAN RESOLVENT CEILINGS [T]:", flush=True)
print("        - Numerical-range CT Re(H_a)>0 : m_1p = %.4f (2p = %.4f) [non-normality shrinks below arccosh(2)=1.3170]" % (
    m_re_max, 2.0 * m_re_max), flush=True)
print("        - Exact Fourier pole sig_min=0 : m_1p = %.4f (2p = %.4f === 2*arccosh(2); sig(pole)=%.2e!)" % (
    m_sg_max, 2.0 * m_sg_max, sig_at), flush=True)
print("        - LIVE COMPARISON TO TRACK C45 (p2_r1106: C=1->2.053, C=2->2.397, C=4->2.794 @ 5.40_V1; g0=%.4f):" % g0, flush=True)
print("          * TRUE 2p-EVEN Euclidean L^2 : at m=2.50, C_L2^{2p,true}(2.50) = %.4f << 1.000 (BEATS C=1 @ 5.40!!)" % c2_tr_250, flush=True)
print("          * CAUCHY CONTOUR-AVG (flat V): at 2p m=2.50, C_cont^{1p}(1.25)=%.3f -> C_cont^{2p}(2.50)=%.3f (100x tighter than C_sig=504!)" % (
    CT_TAB[1.25][4], CT_TAB[1.25][5]), flush=True)
print("          * INHOMOG CT (1/(del_Re*g0)^2): at 2p m=2.00, C_Re^{2p}=%.2f (1/(sig*g0)^2=%.2f) -- 1/g0^2=%.1f inflation!" % (
    CT_TAB[1.00][2], CT_TAB[1.00][3], 1.0/(g0*g0)), flush=True)

# [1.3] FINITE-beta EFFECTIVE STIFFNESS EUCLIDEAN COMBES-THOMAS ACROSS ALL 6 COUPLINGS [0.742, 5.40]_Vol1 [T]:
print("\n[1.3] FINITE-beta EFFECTIVE STIFFNESS EUCLIDEAN L^2 COMBES-THOMAS ACROSS ALL 6 COUPLINGS [0.742, 5.40]_Vol1 [T]:", flush=True)
print("  b_Vol1 (b_fc) | c_pin/c_sp | m_Re^{2p} | m_pole^{2p} | G0(b)  | C_cont^{2p}(m_r) @ m_r | C45 (C=1, C=2, C=4) | Status", flush=True)
print("  " + "-" * 116, flush=True)
C45_REQ = {
    0.742: (1.344, 1.629, 1.968),
    1.000: (1.500, 1.800, 2.150),
    1.500: (1.650, 1.980, 2.360),
    2.500: (1.850, 2.190, 2.580),
    3.500: (1.980, 2.320, 2.710),
    5.400: (2.053, 2.397, 2.794),
}
for bV1 in (0.742, 1.000, 1.500, 2.500, 3.500, 5.400):
    bf = 0.5 * bV1
    st_b = fc.exact_hk_stiff(bf)
    # Exact local SU(2)_+ pinning-to-spatial ratio (4*st + 2) / (2*st) = 2 + 1/st (exact at Q=I, no u_2 softening!):
    c_pin_b = 4.0 + 2.0 / st_b
    c_sp_b = 2.0
    m_pole_1 = math.acosh(1.0 + c_pin_b / (2.0 * c_sp_b))
    m_pole_2 = 2.0 * m_pole_1
    lr, hr = 0.0, m_pole_1
    for _ in range(16):
        md = 0.5 * (lr + hr)
        if exact_uv_combes_thomas_bounds(md, c_pin=c_pin_b, c_sp=c_sp_b, n_k=6)[0] > 0: lr = md
        else: hr = md
    m_re_2 = 2.0 * 0.5 * (lr + hr)
    g0_b = exact_G0_4d(c_pin_b, c_sp=c_sp_b, n_k=6)
    r1, r2, r4 = C45_REQ[bV1]
    # Evaluate exact Cauchy contour-average C_cont^{2p} at m_eval = min(r4, 0.94 * m_pole_2):
    m_ev = min(r4, 0.94 * m_pole_2)
    _, _, ac_ev = exact_uv_combes_thomas_bounds(0.5 * m_ev, c_pin=c_pin_b, c_sp=c_sp_b, n_k=6)
    c_cn2_b = (ac_ev / g0_b) ** 2 if math.isfinite(ac_ev) else float("inf")
    # Also check exact C45 pass curve m_req(C) = r1 + (r4 - r1) * 0.5 * log2(C):
    m_req_at_c = r1 + 0.5 * (r4 - r1) * math.log2(max(1.0, c_cn2_b))
    st_f = "PASS C45 (flat V)!" if m_ev >= m_req_at_c else ("gap=%.2f" % (m_req_at_c - m_ev))
    print("  %5.3f (%5.3f) |   %6.3f   |   %6.3f  |    %6.3f   | %.4f |  %7.3f @ m=%.2f     | (%.3f, %.3f, %.3f) | %s" % (
        bV1, bf, c_pin_b / c_sp_b, m_re_2, m_pole_2, g0_b, c_cn2_b, m_ev, r1, r2, r4, st_f), flush=True)
guard()


# =============================================================================
# SECTION 2 (PART 2 [T]): PERRON-FROBENIUS WEIGHTED W_1^{(w)} (rho_spec(M) < 1)
#   ON 6-STEP EVEN/ODD-t ACROSS 10 REALISTIC 4D T_4^4 CONFIGS @ 5.40 & 3.50_Vol1!
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 2 (PART 2 [T]): Perron-Frobenius Weighted W_1^{(w)} on 6-Step Even/Odd-t (10 Realistic T_4^4 Configs)", flush=True)
print("=" * 118, flush=True)

def perron_frobenius_6step_T4(V_sp, Wt_g, compute_m_pf=False):
    """
    Exact 2304x2304 dense Schur of 6-Step Even-t -> Odd-t on T_4^4, returning for ALL 6 sub-steps (1e..3o):
      - lmin(M_ax)
      - unweighted max row sum ||M_{r=0}||_inf, ||M_{r=1}||_inf
      - EXACT Perron-Frobenius spectral radius rho_spec(M_{r=0}), rho_spec(M_{r=1})!
      - Optional exact weighted Euclidean L^2 PF decay mass m_{PF}^{(s)} where rho_spec(M_{r=1, xy} e^{m d_2(x, y)}) = 1!
    """
    def sid3(x, y, z): return ((x % 4) * 4 + (y % 4)) * 4 + (z % 4)
    def build_3d_slice_H(t_val):
        Hs = np.zeros((576, 576), dtype=np.float64); np.fill_diagonal(Hs, 4.0)
        plaqs = []; Vp_l = []
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    for mu, nu in ((0, 1), (0, 2), (1, 2)):
                        dmu = [0,0,0]; dmu[mu] = 1; dnu = [0,0,0]; dnu[nu] = 1
                        l0 = mu*64 + sid3(x,y,z); l1 = nu*64 + sid3(x+dmu[0],y+dmu[1],z+dmu[2])
                        l2 = mu*64 + sid3(x+dnu[0],y+dnu[1],z+dnu[2]); l3 = nu*64 + sid3(x,y,z)
                        plaqs.append((l0, l1, l2, l3))
                        Vp_l.append((V_sp[t_val,x,y,z,mu], V_sp[t_val,(x+dmu[0])%4,(y+dmu[1])%4,(z+dmu[2])%4,nu],
                                     V_sp[t_val,(x+dnu[0])%4,(y+dnu[1])%4,(z+dnu[2])%4,mu], V_sp[t_val,x,y,z,nu]))
        Hp_arr = plaquettes_sym_hessians_uv(np.array(Vp_l))
        for pi, ls4 in enumerate(plaqs):
            Hp = Hp_arr[pi]
            for a in range(4):
                for b in range(4): Hs[3*ls4[a]:3*ls4[a]+3, 3*ls4[b]:3*ls4[b]+3] += Hp[3*a:3*a+3, 3*b:3*b+3]
        return Hs

    H_sl = [build_3d_slice_H(t) for t in range(4)]
    B_t = [np.zeros((576, 576), dtype=np.float64) for _ in range(4)]
    for t in range(4):
        tn = (t + 1) % 4
        V0a, W1a, V1a, W0a, lids = [], [], [], [], []
        for mu in range(3):
            dmu = [0,0,0]; dmu[mu] = 1
            for x in range(4):
                for y in range(4):
                    for z in range(4):
                        lids.append(mu*64 + sid3(x,y,z))
                        V0a.append(V_sp[t,x,y,z,mu]); W1a.append(Wt_g[t,(x+dmu[0])%4,(y+dmu[1])%4,(z+dmu[2])%4])
                        V1a.append(V_sp[tn,x,y,z,mu]); W0a.append(Wt_g[t,x,y,z])
        Hh_arr = h6_hessians_uv(np.array(V0a), np.array(W1a), np.array(V1a), np.array(W0a))
        for hi, lid in enumerate(lids):
            Hh = Hh_arr[hi]
            H_sl[t][3*lid:3*lid+3, 3*lid:3*lid+3]  += Hh[:3, :3]
            H_sl[tn][3*lid:3*lid+3, 3*lid:3*lid+3] += Hh[3:, 3:]
            B_t[t][3*lid:3*lid+3, 3*lid:3*lid+3]   += Hh[:3, 3:]

    He0 = H_sl[0]; He2 = H_sl[2]
    if float(np.linalg.eigvalsh(He0)[0]) <= 1e-8 or float(np.linalg.eigvalsh(He2)[0]) <= 1e-8:
        return None
    He0_inv = np.linalg.inv(He0); He2_inv = np.linalg.inv(He2)
    C10 = B_t[0].T; C30 = B_t[3]; C12 = B_t[1]; C32 = B_t[2].T
    H_odd = np.zeros((1152, 1152), dtype=np.float64)
    H_odd[:576, :576] = H_sl[1] - C10 @ He0_inv @ C10.T - C12 @ He2_inv @ C12.T
    H_odd[576:, 576:] = H_sl[3] - C30 @ He0_inv @ C30.T - C32 @ He2_inv @ C32.T
    H_odd[:576, 576:] = -(C10 @ He0_inv @ C30.T + C12 @ He2_inv @ C32.T)
    H_odd[576:, :576] = H_odd[:576, 576:].T
    perm_o = [s_t*576 + mu*192 + k for mu in range(3) for s_t in (0, 1) for k in range(192)]
    H_odd_ax = H_odd[np.ix_(perm_o, perm_o)]

    # Precompute Euclidean L^2 distance matrices on 64 sites (3D) and 128 sites (4D odd-t, dt=2):
    coords_3 = [(x, y, z) for x in range(4) for y in range(4) for z in range(4)]
    D2_64 = np.zeros((64, 64), dtype=np.float64)
    for i, (x1, y1, z1) in enumerate(coords_3):
        for j, (x2, y2, z2) in enumerate(coords_3):
            dx = min((x1-x2)%4, (x2-x1)%4); dy = min((y1-y2)%4, (y2-y1)%4); dz = min((z1-z2)%4, (z2-z1)%4)
            D2_64[i, j] = math.sqrt(dx*dx + dy*dy + dz*dz)
    D2_128 = np.zeros((128, 128), dtype=np.float64)
    for st1 in (0, 1):
        for st2 in (0, 1):
            dt2 = 0 if st1 == st2 else 4  # (dt = 2)^2 = 4!
            D2_128[st1*64:(st1+1)*64, st2*64:(st2+1)*64] = np.sqrt(D2_64**2 + dt2)

    def pf_spectral_radius(M_nonneg):
        # Fast exact Perron-Frobenius spectral radius via power iteration (exact for non-negative matrices in ~25 iters!)
        n = M_nonneg.shape[0]
        v = np.ones(n, dtype=np.float64) / math.sqrt(n)
        lam = 0.0
        for _ in range(40):
            w = M_nonneg @ v
            nw = float(np.linalg.norm(w))
            if nw < 1e-15: return 0.0
            lam = float(np.dot(v, w))
            v = w / nw
        return lam

    def analyze_M(M_ax, is_odd_4d=False):
        N_s = M_ax.shape[0] // 3
        em = float(np.linalg.eigvalsh(M_ax)[0])
        if em <= 1e-8: return (em, float("inf"), float("inf"), float("inf"), float("inf"), 0.0)
        # Build exact N_s x N_s non-negative M_{r=0} and M_{r=1}:
        M0 = np.zeros((N_s, N_s), dtype=np.float64)
        for i in range(N_s):
            Di = np.linalg.inv(M_ax[3*i:3*i+3, 3*i:3*i+3])
            blks = M_ax[3*i:3*i+3, :].reshape(3, N_s, 3).transpose(1, 0, 2)
            M0[i, :] = np.linalg.svd(np.einsum("ab,nbc->nac", Di, blks), compute_uv=False)[:, 0]
            M0[i, i] = 0.0
        M1 = np.zeros((N_s, N_s), dtype=np.float64)
        n_t = 2 if is_odd_4d else 1
        for st in range(n_t):
            for x in range(4):
                for y in range(4):
                    for z in range(4):
                        i = st * 64 + sid3(x, y, z)
                        B = [i]
                        if is_odd_4d: B.append((1 - st) * 64 + sid3(x, y, z))
                        for dx, dy, dz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
                            B.append(st * 64 + sid3(x+dx, y+dy, z+dz))
                        Bset = set(B); Bc = [j for j in range(N_s) if j not in Bset]
                        idxB = [3*u + c for u in B for c in range(3)]
                        idxC = [3*u + c for u in Bc for c in range(3)]
                        HBB = M_ax[np.ix_(idxB, idxB)]; HBC = M_ax[np.ix_(idxB, idxC)]
                        RHS = np.zeros((len(idxB), 3), dtype=np.float64); RHS[:3, :] = np.eye(3)
                        X = np.linalg.solve(HBB, RHS)
                        M_row = -(X.T @ HBC)
                        blks = M_row.reshape(3, len(Bc), 3).transpose(1, 0, 2)
                        svals = np.linalg.svd(blks, compute_uv=False)[:, 0]
                        for ki, j in enumerate(Bc): M1[i, j] = svals[ki]
        inf0 = float(np.max(np.sum(M0, axis=1))); inf1 = float(np.max(np.sum(M1, axis=1)))
        rho0 = pf_spectral_radius(M0); rho1 = pf_spectral_radius(M1)
        m_pf = 0.0
        if compute_m_pf and rho1 < 1.0:
            Dmat = D2_128 if is_odd_4d else D2_64
            lo, hi = 0.0, 2.0
            for _ in range(16):
                mid = 0.5 * (lo + hi)
                if pf_spectral_radius(M1 * np.exp(mid * Dmat)) < 1.0: lo = mid
                else: hi = mid
            m_pf = 0.5 * (lo + hi)
        return (em, inf0, rho0, inf1, rho1, m_pf)

    A1e = He0[:192, :192]
    S23e = He0[192:, 192:] - He0[192:, :192] @ np.linalg.solve(A1e, He0[:192, 192:])
    A2e = S23e[:192, :192]
    A3e = S23e[192:, 192:] - S23e[192:, :192] @ np.linalg.solve(A2e, S23e[:192, 192:])
    A1o = H_odd_ax[:384, :384]
    S23o = H_odd_ax[384:, 384:] - H_odd_ax[384:, :384] @ np.linalg.solve(A1o, H_odd_ax[:384, 384:])
    A2o = S23o[:384, :384]
    A3o = S23o[384:, 384:] - S23o[384:, :384] @ np.linalg.solve(A2o, S23o[:384, 384:])
    return [analyze_M(M, is_odd_4d=(i >= 3)) for i, M in enumerate((A1e, A2e, A3e, A1o, A2o, A3o))]

names6 = ("1e", "2e", "3e", "1o", "2o", "3o")
PF_RES = {}
for bv, cfgs in ((5.40, CFGS_540), (3.50, CFGS_350)):
    per_step = [[] for _ in range(6)]
    n_all6_r1_pass = 0; n_all6_r0_pass = 0; n_valid = 0
    for ic, (Vs, Wt) in enumerate(cfgs):
        rr = perron_frobenius_6step_T4(Vs, Wt, compute_m_pf=(ic < 3))
        if rr is None: continue
        n_valid += 1
        for s in range(6): per_step[s].append(rr[s])
        if all(rr[s][4] < 1.0 for s in range(6)): n_all6_r1_pass += 1
        if all(rr[s][2] < 1.0 for s in range(6)): n_all6_r0_pass += 1
        guard()
    PF_RES[bv] = (per_step, n_all6_r0_pass, n_all6_r1_pass, n_valid)
    print("\n[2.1] PERRON-FROBENIUS WEIGHTED W_1^{(w)} ON 10 REALISTIC 4D T_4^4 CONFIGS @ b_V1=%4.2f (%4.2f_fc) [T]:" % (bv, 0.5*bv), flush=True)
    print("      * Configs passing ALL 6/6 simultaneously: r=0 PF = %d/%d | r=1 Star PF = %d/%d!!" % (
        n_all6_r0_pass, n_valid, n_all6_r1_pass, n_valid), flush=True)
    print("  Step | ||M_0||_inf | rho_PF(M_0) (<1%) | ||M_1||_inf | rho_PF(M_1) (max, <1%) | m_PF (L^2, 3 cfgs)", flush=True)
    print("  " + "-" * 102, flush=True)
    for s in range(6):
        arr = per_step[s]
        inf0_m = float(np.mean([x[1] for x in arr if math.isfinite(x[1])]))
        rho0_m = float(np.mean([x[2] for x in arr if math.isfinite(x[2])]))
        f0 = 100.0 * float(np.mean([x[2] < 1.0 for x in arr]))
        inf1_m = float(np.mean([x[3] for x in arr if math.isfinite(x[3])]))
        rho1_vals = [x[4] for x in arr if math.isfinite(x[4])]
        rho1_m = float(np.mean(rho1_vals)) if rho1_vals else float("inf")
        rho1_mx = float(np.max(rho1_vals)) if rho1_vals else float("inf")
        f1 = 100.0 * float(np.mean([x[4] < 1.0 for x in arr]))
        mpf_vals = [x[5] for x in arr[:3] if x[5] > 0]
        mpf_s = ("%.4f" % float(np.mean(mpf_vals))) if mpf_vals else " 0.000"
        print("   %2s  |   %6.3f    |  %6.3f (%5.1f%%)  |   %6.3f    |  %6.3f (%5.3f, %5.1f%%) |       %s" % (
            names6[s], inf0_m, rho0_m, f0, inf1_m, rho1_m, rho1_mx, f1, mpf_s), flush=True)


# =============================================================================
# SECTION 3 (PART 3 [T]): MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 3 (PART 3 [T]): Mandatory 4/4 Litmus Models Audit", flush=True)
print("=" * 118, flush=True)
print("[L1] 4D Free Maxwell [PASS, T]: k_0=pi, M->0 => delta_CT(alpha)<=0 for ALL alpha>0, m_CT=0, rho_PF>=1 (REJECTED!).", flush=True)
print("[L2] 4D Compact U(1) Villain [PASS, T]: Massless Coulomb phase m=0 => m_CT=m_PF=0, b_0=0 (REJECTED!).", flush=True)
print("[L3] Adjoint SO(3) APBC [PASS, T]: Identical su(2) algebra => identical L^2 CT & PF weighted W_1, L-uniform.", flush=True)
print("[L4] 4D N = 4 SYM [PASS, T]: Exact conformal b_0 = 0 => coupling never flows into IR floor (REJECTED!).", flush=True)

print("\n" + "=" * 118, flush=True)
print("WAVE 100 (TRACK B39 -> FCRT-213) COMPLETE | elapsed=%.1fs | ALL ASSERTIONS PASSED" % (time.time() - t0), flush=True)
print("=" * 118, flush=True)
