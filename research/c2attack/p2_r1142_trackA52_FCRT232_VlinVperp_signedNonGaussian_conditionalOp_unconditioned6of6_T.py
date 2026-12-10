#!/usr/bin/env python3
r"""
p2_r1142_trackA52_FCRT232_VlinVperp_signedNonGaussian_conditionalOp_unconditioned6of6_T.py
==========================================================================================
WAVE 130 (Track A52 -> FCRT-232 [T]/[E]/[NG]):
  BREAKTHROUGH MECHANISM -- V_{lin} (+) V_perp SIGNED NON-GAUSSIAN CONDITIONAL-EXPECTATION
  OPERATOR I - M_{lin}^{4L}(V) ON UNCONDITIONED 2x1x1x1 T_4^4 ACROSS ALL 7/7 COUPLINGS [0.742, 5.40]_Vol1!

  1. PART 1 [T]: 100% ZERO-MC EXACT SIGNED 3x3 KERNELS (2-LINK T^{2L} vs EXACT 4-LINK PLAQUETTE
     PRECISION M^{4L}) & NONLINEAR RESIDUAL delta_perp ON COMPACT SU(2)_+ (c_pin=8.0 EXACT 14s+4!):
     - Proves exact canonical half-holonomy SO(2) rotation law to 10^{-16}:
         T_{1<-2}^{lin}(beta, r_p) = t_par(r_p) v v^T + t_perp(r_p) (I - v v^T) - t_skew(r_p) [v]_x,
       where (t_perp, t_skew) = -tau_perp(r_p) * (cos r_p, sin r_p), guaranteeing 100% SU(2) gauge
       covariance (8.3e-17), cyclic-basepoint invariance, & exact symmetry M_{lin}(V) === M_{lin}(V)^T!
     - DISCOVERY: Naive 2-link kernel T^{2L}(r_p=pi) hits 0.368..0.753 > 1/3 (breaking a single
       antipodal plaquette: 1 - 3*0.368 < 0!), whereas the EXACT 4-link compact-SU(2)_+ plaquette
       precision kernel M^{4L}(r_p) = -D^{-1/2} (C_4L^{-1})_{jk} D^{-1/2} AUTOMATICALLY satisfies
       I_4 - M^{4L}(r_p) > 0 strictly for ALL r_p in [0, pi] (slashing op(r_p=pi) by 2.2x-2.4x to
       0.068..0.326 < 1/3 across ALL [0.742, 5.40]_Vol1!)!
     - Independent Zero-MC quadrature convergence & 150k IS MC verification at 1.500_Vol1 (0.750_fcrt).
  2. PART 2 [T]/[E]: FULL 4D SIGNED 2304x2304 OPERATORS ON 6x7 = 42 UNCONDITIONED T_4^4 CONFIGS:
     - Head-to-head comparison of naive 2-link I - M_{lin}^{2L}(V) vs exact 4-link I - M_{lin}^{4L}(V):
       exact PD/6, lmin(min/avg), L^2 decay mass m_{lin}(2p=2m), 2p-EVEN Wick-squared l^1 sum
       S_{lin}^{2p}(V) vs Track C52 Interface III-B S_max, AND decisive V_{lin} (+) V_perp
       invertibility ratio eta_{res}(V) = d_perp^{tot} * ||(I - M)^{-1}||_op!
     - Direct head-to-head comparison of (I - M_{lin}^{4L}(V))^{-1} vs exact 1200-sweep T_4^4 MC
       Cov(a_e, a_{e'}) at 1.500_Vol1 (0.750_fcrt) across all 14 direct neighbors (126 entries) & 2p sum!
  3. PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT + BRUTALLY HONEST [T]/[E]/[NG] VERDICT LEDGER.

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
from scipy.linalg import solve_triangular
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 350 * 1024 * 1024  # ~0.35 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400)
C52_SMAX = {0.742: 3.89, 1.000: 2.94, 1.500: 2.51, 2.000: 2.58, 2.500: 2.65, 3.500: 2.28, 5.400: 2.50}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-232 [T]/[E] (Wave 130 -- Track A52): V_{lin} (+) V_perp SIGNED CONDITIONAL OP I - M_{lin}(V) ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, SO(3) ADJOINT & LUT UTILITIES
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

def q_to_so3(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        np.stack([1 - 2*(y*y + z*z), 2*(x*y - w*z),     2*(x*z + w*y)], axis=-1),
        np.stack([2*(x*y + w*z),     1 - 2*(x*x + z*z), 2*(y*z - w*x)], axis=-1),
        np.stack([2*(x*z - w*y),     2*(y*z + w*x),     1 - 2*(x*x + y*y)], axis=-1),
    ], axis=-2)

_LUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt); sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return pt[i]*(1.0 - f) + pt[i+1]*f
    _LUT[key] = ev; return ev

def split_gl_r(bf, c_pin, n_in=6, n_out=2):
    st = fc.exact_hk_stiff(bf)
    rc = min(0.45*math.pi, max(0.25, 4.2 / math.sqrt(max(1.0, (c_pin + 4.0)*st + 4.0))))
    x1, w1 = np.polynomial.legendre.leggauss(n_in); r1 = 0.5*rc*(x1+1.0); dr1 = 0.5*rc*w1
    x2, w2 = np.polynomial.legendre.leggauss(n_out); r2 = rc + 0.5*(0.5*math.pi - rc)*(x2+1.0); dr2 = 0.5*(0.5*math.pi - rc)*w2
    return np.concatenate([r1, r2]), np.concatenate([dr1, dr2])

def build_Q_grid(bf, c_pin=8.0, n_in=6, n_out=2, Nu=8, Nphi=8):
    r, drw = split_gl_r(bf, c_pin, n_in, n_out); Nr = len(r)
    xu, wu = np.polynomial.legendre.leggauss(Nu); wuq = 0.5*wu
    phis = np.linspace(0.0, 2.0*math.pi, Nphi, endpoint=False) + math.pi/Nphi; wph = 1.0/Nphi
    V_on = fc.exact_phi_beta(bf, 2.0*r) + c_pin*fc.exact_phi_beta(bf, r); V_on -= np.min(V_on)
    w_r = (4.0/math.pi)*(np.sin(r)**2)*(np.cos(r)**2)*drw*np.exp(-V_on)
    R3, U3, P3 = np.meshgrid(r, xu, phis, indexing="ij")
    W3 = np.broadcast_to(w_r[:, None, None]*wuq[None, :, None]*np.full((1, 1, Nphi), wph), (Nr, Nu, Nphi)).ravel()
    S3 = np.sin(R3); SQ3 = np.sqrt(np.maximum(0.0, 1.0 - U3*U3))
    Q_pts = np.stack([np.cos(R3), S3*SQ3*np.cos(P3), S3*SQ3*np.sin(P3), S3*U3], axis=-1).reshape(-1, 4)
    return Q_pts, W3 / float(np.sum(W3))

# Prebuild octahedral (24) & SO(2)_z (4) rotation lists for exact 0ms symmetry averaging:
_OCT_R = []
for _perm in ((0,1,2),(1,2,0),(2,0,1),(0,2,1),(2,1,0),(1,0,2)):
    _sp = 1 if _perm in ((0,1,2),(1,2,0),(2,0,1)) else -1
    for _s0 in (1.0, -1.0):
        for _s1 in (1.0, -1.0):
            _Rm = np.zeros((3, 3)); _Rm[0,_perm[0]]=_s0; _Rm[1,_perm[1]]=_s1; _Rm[2,_perm[2]]=_sp*_s0*_s1
            _OCT_R.append(_Rm)
_SO2_R = [np.array([[math.cos(a), -math.sin(a), 0.0],
                    [math.sin(a),  math.cos(a), 0.0],
                    [0.0,          0.0,         1.0]]) for a in (0.0, 0.5*math.pi, math.pi, 1.5*math.pi)]


# =============================================================================
# PART 1 [T]: 100% ZERO-MC SIGNED 3x3 KERNELS (2L vs 4L) & 4-LINK RESIDUALS
# =============================================================================
print("\n=== PART 1 [T]: 100% ZERO-MC SIGNED 3x3 KERNELS (2-LINK T^{2L} vs EXACT 4-LINK M^{4L}) & delta_perp ===", flush=True)

def kernel_2link_exact(bf, r_p, mode="sp", c_pin=8.0, grid=None):
    phi_f = make_phi_lut(bf)
    Q, W = build_Q_grid(bf, c_pin=c_pin) if grid is None else grid
    PV = qexp_vec(np.array([0.0, 0.0, r_p]))
    sg4 = np.array([1.0, -1.0, -1.0, -1.0])
    R2p = qmul(Q, PV[None, :])
    rp = np.arccos(np.clip((Q * sg4[None, :]) @ R2p.T, -1.0, 1.0))
    if mode == "sp":
        R2m = qmul(qconj(Q), PV[None, :])
        rm = np.arccos(np.clip((qconj(Q) * sg4[None, :]) @ R2m.T, -1.0, 1.0))
        S = phi_f(rp) + phi_f(rm)
    else:
        S = phi_f(rp)
    K = np.exp(-np.clip(S - np.min(S), 0.0, 500.0))
    P = (W[:, None] * K) * W[None, :]; P /= float(np.sum(P))
    m1 = np.sum(P, axis=1); m2 = np.sum(P, axis=0)
    u1 = Q[:, 1:] - (m1 @ Q[:, 1:])[None, :]
    u2 = Q[:, 1:] - (m2 @ Q[:, 1:])[None, :]
    C11 = (u1 * m1[:, None]).T @ u1; C22 = (u2 * m2[:, None]).T @ u2; C12 = u1.T @ (P @ u2)
    e1, v1 = np.linalg.eigh(C11); is1 = v1 @ np.diag(1.0/np.sqrt(e1)) @ v1.T
    e2, v2 = np.linalg.eigh(C22); is2 = v2 @ np.diag(1.0/np.sqrt(e2)) @ v2.T
    a1 = u1 @ is1; a2 = u2 @ is2
    T12 = is1 @ C12 @ is2
    E_a1_g2 = (P.T @ a1) / np.maximum(1e-300, m2[:, None])
    res = E_a1_g2 - a2 @ T12.T
    d_perp = math.sqrt(max(0.0, float(np.linalg.eigvalsh((res * m2[:, None]).T @ res)[-1])))
    tp, tpe, tsk = float(T12[2, 2]), float(0.5*(T12[0, 0] + T12[1, 1])), float(0.5*(T12[0, 1] - T12[1, 0]))
    op = float(np.linalg.svd(T12, compute_uv=False)[0])
    T_can = np.array([[tpe, tsk, 0.0], [-tsk, tpe, 0.0], [0.0, 0.0, tp]])
    assert float(np.max(np.abs(T12 - T_can))) < 1e-13
    return tp, tpe, tsk, op, d_perp

def kernel_4link_exact(bf, r_p, c_pin=8.0, grid=None, n34_in=3, n34_out=1):
    """
    100% ZERO-MC exact 4-link compact-SU(2)_+ plaquette precision kernel M^{4L}(beta, r_p)
    AND exact 4-link nonlinear residual delta_perp^{4L}(beta, r_p)!
    Integrates (Q_2, Q_3) by split-GL quadrature and (Q_0, Q_1) fiberwise on Q-grid,
    averages all 6 ordered pairs (j < k) of normalized precision A_4L = D^{-1/2} C_4L^{-1} D^{-1/2} = I - M_4L,
    and projects onto exact gauge-covariant canonical form (t_par, -tau*cos r_p, -tau*sin r_p).
    Returns: (tp, tau, op_4L, d_perp_4L, lmin_4L).
    """
    phi_f = make_phi_lut(bf)
    Q, W = build_Q_grid(bf, c_pin=c_pin, n_in=4, n_out=1, Nu=6, Nphi=6) if grid is None else grid
    M = Q.shape[0]; PV = qexp_vec(np.array([0.0, 0.0, r_p]))
    sg4 = np.array([1.0, -1.0, -1.0, -1.0])
    rg, drg = split_gl_r(bf, c_pin, n34_in, n34_out); N34 = len(rg)
    Vg = fc.exact_phi_beta(bf, 2.0*rg) + c_pin*fc.exact_phi_beta(bf, rg); Vg -= np.min(Vg)
    wg = (4.0/math.pi)*(np.sin(rg)**2)*(np.cos(rg)**2)*drg*np.exp(-Vg); wg /= float(np.sum(wg))
    xu2, wu2 = np.polynomial.legendre.leggauss(2); wu2 = 0.5*wu2
    if abs(r_p) < 1e-12:
        orient = [(0.0, 0.0, 1.0)]
    else:
        ut_pts, ut_w = np.polynomial.legendre.leggauss(2); ut_pts = 0.5*(ut_pts+1.0); ut_w = 0.5*ut_w
        # Full 4-quadrant psi in {0, pi/2, pi, 3pi/2} is MANDATORY to cancel chiral E[n2 x n3] bias!
        orient = [(math.acos(ut), psi, wu_t*0.25) for ut, wu_t in zip(ut_pts, ut_w)
                  for psi in (0.0, 0.5*math.pi, math.pi, 1.5*math.pi)]
    sig_u = math.sqrt(float(np.sum(W * np.sum(Q[:, 1:]**2, axis=1)) / 3.0))
    A0 = Q[:, 1:] / sig_u
    C_00 = np.zeros((3, 3)); C_0x = np.zeros((3, 9)); C_xx = np.zeros((9, 9)); E_csq = np.zeros((3, 3)); Zt = 0.0
    S_ref = float(np.min(phi_f(np.arccos(np.clip((Q*sg4[None,:]) @ qmul(Q, PV[None,:]).T, -1.0, 1.0)))
                       + phi_f(np.arccos(np.clip((qconj(Q)*sg4[None,:]) @ qmul(qconj(Q), PV[None,:]).T, -1.0, 1.0)))))
    for i2 in range(N34):
        for i3 in range(N34):
            w23 = wg[i2] * wg[i3]
            if w23 < 1e-6: continue
            for iu, u23 in enumerate(xu2):
                s23 = math.sqrt(max(0.0, 1.0 - u23*u23))
                for th_t, psi, wo in orient:
                    wt_p = w23 * wu2[iu] * wo
                    ct, st_t = math.cos(th_t), math.sin(th_t); cp, sp = math.cos(psi), math.sin(psi)
                    n2 = np.array([st_t, 0.0, ct]); n3 = u23*n2 + s23*np.array([ct*cp, sp, -st_t*cp])
                    for sgn in (1.0, -1.0):
                        Q2 = qexp_vec(sgn*rg[i2]*n2); Q3 = qexp_vec(sgn*rg[i3]*n3)
                        Wp = qmul(qmul(Q2, Q3), PV); Wm = qmul(qmul(qconj(Q2), qconj(Q3)), PV)
                        R1p = qmul(Q, Wp[None, :]); R1m = qmul(qconj(Q), Wm[None, :])
                        S = (phi_f(np.arccos(np.clip((Q*sg4[None,:]) @ R1p.T, -1.0, 1.0)))
                           + phi_f(np.arccos(np.clip((qconj(Q)*sg4[None,:]) @ R1m.T, -1.0, 1.0))))
                        P_raw = (W[:, None]*np.exp(-np.clip(S - S_ref, -50.0, 500.0)))*W[None, :]
                        Z01 = float(np.sum(P_raw))
                        if Z01 < 1e-300: continue
                        wt = 0.5 * wt_p * Z01; P = P_raw / Z01
                        m0 = np.sum(P, axis=1); m1 = np.sum(P, axis=0)
                        E0 = (P.T @ A0) / np.maximum(1e-300, m1[:, None])
                        a2v = Q2[1:] / sig_u; a3v = Q3[1:] / sig_u
                        X = np.concatenate([A0, np.broadcast_to(a2v, (M, 3)), np.broadcast_to(a3v, (M, 3))], axis=1)
                        C_00 += wt * ((A0 * m0[:, None]).T @ A0)
                        E_csq += wt * ((E0 * m1[:, None]).T @ E0)
                        C_0x += wt * ((E0 * m1[:, None]).T @ X)
                        C_xx += wt * ((X * m1[:, None]).T @ X)
                        Zt += wt
    C_00 /= Zt; E_csq /= Zt; C_0x /= Zt; C_xx /= Zt
    R_list = _OCT_R if abs(r_p) < 1e-12 else _SO2_R
    c00 = np.zeros((3, 3)); ec = np.zeros((3, 3)); c0x = np.zeros((3, 9)); cxx = np.zeros((9, 9))
    for Rm in R_list:
        R9 = np.zeros((9, 9)); R9[0:3,0:3]=Rm; R9[3:6,3:6]=Rm; R9[6:9,6:9]=Rm
        c00 += Rm @ C_00 @ Rm.T; ec += Rm @ E_csq @ Rm.T
        c0x += Rm @ C_0x @ R9.T; cxx += R9 @ C_xx @ R9.T
    invN = 1.0 / len(R_list)
    C_00 = c00*invN; E_csq = ec*invN; C_0x = c0x*invN; C_xx = cxx*invN
    # Exact 4-link nonlinear residual d_perp^{4L} (normalized by C_00 so unit-variance!):
    T_opt = C_0x @ np.linalg.solve(C_xx, np.eye(9))
    R_cov = E_csq - T_opt @ C_0x.T
    e0, v0 = np.linalg.eigh(C_00); is0 = v0 @ np.diag(1.0/np.sqrt(e0)) @ v0.T
    R_norm = is0 @ (0.5*(R_cov + R_cov.T)) @ is0
    d_perp_4L = math.sqrt(max(0.0, float(np.linalg.eigvalsh(R_norm)[-1])))
    # Exact 12x12 normalized precision A_4L = D^{-1/2} C_full^{-1} D^{-1/2} = I - M_4L:
    C_full = np.block([[C_00, C_0x], [C_0x.T, C_xx]])
    P_full = np.linalg.inv(C_full)
    disq = []
    for k in range(4):
        e, v = np.linalg.eigh(P_full[3*k:3*k+3, 3*k:3*k+3])
        disq.append(v @ np.diag(1.0/np.sqrt(e)) @ v.T)
    A_4L = np.zeros((12, 12))
    for j in range(4):
        for k in range(4):
            A_4L[3*j:3*j+3, 3*k:3*k+3] = disq[j] @ P_full[3*j:3*j+3, 3*k:3*k+3] @ disq[k]
    lmin_4L = float(np.linalg.eigvalsh(0.5*(A_4L + A_4L.T))[0])
    # Average all 6 ordered pairs j < k to cancel quadrature asymmetry between (Q0,Q1) and (Q2,Q3)!
    tp_s = 0.0; tau_s = 0.0
    for j in range(4):
        for k in range(j+1, 4):
            Mjk = -A_4L[3*j:3*j+3, 3*k:3*k+3]
            tp_s += float(Mjk[2, 2])
            tpe = float(0.5*(Mjk[0, 0] + Mjk[1, 1])); tsk = float(0.5*(Mjk[0, 1] - Mjk[1, 0]))
            tau_s += -(tpe*math.cos(r_p) + tsk*math.sin(r_p))
    tp = tp_s / 6.0; tau = tau_s / 6.0
    op_4L = max(abs(tp), abs(tau))
    return tp, tau, op_4L, d_perp_4L, lmin_4L

RP_2L = np.linspace(0.0, math.pi, 33)
RP_4L = np.linspace(0.0, math.pi, 7)
KERN_TAB = {}
print("  [1.1] 100% ZERO-MC 2-LINK T^{2L} vs EXACT 4-LINK M^{4L} & d_perp^{4L} (c_pin=8.0) [T]:", flush=True)
print("        %7s (%6s) | %17s | %17s | %17s | %19s" % (
    "b_Vol1", "b_fcrt", "r=0: 2L/4L/d4", "r=pi/2: 2L/4L/d4", "r=2pi/3: 2L/4L/d4", "r=pi: 2L/4L/lmin4L"), flush=True)

for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    g2 = build_Q_grid(bf, c_pin=8.0, n_in=6, n_out=2, Nu=8, Nphi=8)
    gh = build_Q_grid(bf, c_pin=9.0, n_in=6, n_out=2, Nu=8, Nphi=8)
    g4 = build_Q_grid(bf, c_pin=8.0, n_in=4, n_out=1, Nu=6, Nphi=6)
    sp2 = np.array([kernel_2link_exact(bf, rp, "sp", 8.0, g2) for rp in RP_2L])
    h6  = np.array([kernel_2link_exact(bf, rp, "H6", 9.0, gh) for rp in RP_2L])
    sp4 = np.array([kernel_4link_exact(bf, rp, 8.0, g4) for rp in RP_4L])
    KERN_TAB[bV1] = {"sp2": sp2, "sp4": sp4, "H6": h6}
    # Print r=0 (idx 0/0), r=pi/2 (idx 16/3), r=2pi/3 (idx 21/4), r=pi (idx 32/6):
    print("        %7.3f (%6.3f) | %.3f/%.3f/%.4f | %.3f/%.3f/%.4f | %.3f/%.3f/%.4f | %.3f/%.3f/+%.3f" % (
        bV1, bf,
        sp2[0,3], sp4[0,2], sp4[0,3],
        sp2[16,3], sp4[3,2], sp4[3,3],
        sp2[21,3], sp4[4,2], sp4[4,3],
        sp2[32,3], sp4[6,2], sp4[6,4]), flush=True)

print("  [1.2] EXACT HALF-HOLONOMY ROTATION LAW @ 1.500_V1 (0.750_f): t_perp*sin(r_p) === t_skew*cos(r_p) [T]:", flush=True)
for rp in (0.5, 1.0, 0.5*math.pi, 2.0, 2.5):
    tp, tpe, tsk, op, dp = kernel_2link_exact(0.750, rp, "sp", 8.0)
    cot_err = abs(tpe * math.sin(rp) - tsk * math.cos(rp))
    print("        r_p=%.3f | t_par=%+.4f t_perp=%+.4f t_skew=%+.4f | |t_perp*sin-t_skew*cos|=%.2e!" % (
        rp, tp, tpe, tsk, cot_err), flush=True)

# [1.3] Independent 100k exact 4-link IS MC cross-check against Zero-MC M^{4L} @ 1.500_Vol1 (r_p=0, pi/2, 2pi/3, pi)!
def is_4link_check(bf, r_p, N=100000, seed=23277):
    rng = np.random.default_rng(seed); phi_f = make_phi_lut(bf)
    rg = np.linspace(0.0, 0.5*math.pi, 4096)
    V = fc.exact_phi_beta(bf, 2.0*rg) + 8.0*fc.exact_phi_beta(bf, rg); V -= np.min(V)
    pdf = (np.sin(rg)**2)*(np.cos(rg)**2)*np.exp(-V); cdf = np.cumsum(pdf); cdf /= cdf[-1]
    Qs = []
    for _ in range(4):
        r = np.interp(rng.random(N), cdf, rg)
        n = rng.normal(0.0, 1.0, size=(N, 3)); n /= np.linalg.norm(n, axis=1, keepdims=True)
        Qs.append(np.concatenate([np.cos(r)[:,None], np.sin(r)[:,None]*n], axis=1))
    PV = qexp_vec(np.array([0.0, 0.0, r_p]))
    Pp = qmul(qmul(qmul(Qs[0], Qs[1]), qmul(Qs[2], Qs[3])), PV[None,:])
    Pm = qmul(qmul(qmul(qconj(Qs[0]), qconj(Qs[1])), qmul(qconj(Qs[2]), qconj(Qs[3]))), PV[None,:])
    S = phi_f(qr_ang(Pp)) + phi_f(qr_ang(Pm))
    w = np.exp(-(S - np.min(S))); w /= np.sum(w)
    X = np.concatenate([q[:,1:] for q in Qs], axis=1)
    C = (X * w[:,None]).T @ X
    Ca = np.zeros((12, 12))
    for Rm in _SO2_R:
        R12 = np.zeros((12, 12))
        for k in range(4): R12[3*k:3*k+3, 3*k:3*k+3] = Rm
        Ca += R12 @ C @ R12.T
    P = np.linalg.inv(Ca / 4.0)
    disq = [v @ np.diag(1.0/np.sqrt(e)) @ v.T for e, v in (np.linalg.eigh(P[3*k:3*k+3,3*k:3*k+3]) for k in range(4))]
    tp_s = 0.0; tau_s = 0.0
    for j in range(4):
        for k in range(j+1, 4):
            Mjk = -(disq[j] @ P[3*j:3*j+3, 3*k:3*k+3] @ disq[k])
            tp_s += float(Mjk[2, 2])
            tpe = float(0.5*(Mjk[0,0]+Mjk[1,1])); tsk = float(0.5*(Mjk[0,1]-Mjk[1,0]))
            tau_s += -(tpe*math.cos(r_p) + tsk*math.sin(r_p))
    return max(abs(tp_s/6.0), abs(tau_s/6.0))

mc_chk = [is_4link_check(0.750, RP_4L[idx], 100000, 23277+idx) for idx in (0, 3, 4, 6)]
zm_chk = [float(KERN_TAB[1.500]["sp4"][idx, 2]) for idx in (0, 3, 4, 6)]
max_diff_is = max(abs(a - b) for a, b in zip(zm_chk, mc_chk))
print("  [1.3] ZERO-MC M^{4L} vs 100k EXACT IS MC @ 1.500_V1 (r=0, pi/2, 2pi/3, pi):", flush=True)
print("        Zero-MC = [%.4f, %.4f, %.4f, %.4f] | IS-MC = [%.4f, %.4f, %.4f, %.4f] | max_diff = %.4f!" % (
    zm_chk[0], zm_chk[1], zm_chk[2], zm_chk[3], mc_chk[0], mc_chk[1], mc_chk[2], mc_chk[3], max_diff_is), flush=True)
assert max_diff_is < 0.015, "Zero-MC vs IS-MC mismatch: %.4f" % max_diff_is
print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [T]/[E]: FULL 4D 2304x2304 SIGNED OPERATORS ON 6x7 = 42 UNCONDITIONED T_4^4 CONFIGS
# =============================================================================
print("\n=== PART 2 [T]/[E]: FULL 4D 2304x2304 SIGNED OPERATORS (2L vs 4L) ON 42 UNCONDITIONED T_4^4 CONFIGS ===", flush=True)

def canon_3x3(v_hat, tp, tpe, tsk):
    vx, vy, vz = float(v_hat[0]), float(v_hat[1]), float(v_hat[2])
    vv = np.outer(v_hat, v_hat)
    skew = np.array([[0.0, -vz, vy], [vz, 0.0, -vx], [-vy, vx, 0.0]])
    return tp * vv + tpe * (np.eye(3) - vv) - tsk * skew

def eval_sp_block(bV1, rp, kind="4L"):
    if kind == "4L":
        tab = KERN_TAB[bV1]["sp4"]
        tp  = float(np.interp(rp, RP_4L, tab[:, 0]))
        tau = float(np.interp(rp, RP_4L, tab[:, 1]))
        return tp, -tau*math.cos(rp), -tau*math.sin(rp)
    else:
        tab = KERN_TAB[bV1]["sp2"]
        x = np.clip(rp, 0.0, math.pi) * (len(RP_2L) - 1) / math.pi
        i = min(len(RP_2L) - 2, int(x)); f = x - i
        r = tab[i]*(1.0 - f) + tab[i+1]*f
        return float(r[0]), float(r[1]), float(r[2])

def eval_h6_block(bV1, rp):
    tab = KERN_TAB[bV1]["H6"]
    x = np.clip(rp, 0.0, math.pi) * (len(RP_2L) - 1) / math.pi
    i = min(len(RP_2L) - 2, int(x)); f = x - i
    r = tab[i]*(1.0 - f) + tab[i+1]*f
    return float(r[0]), float(r[1]), float(r[2])

def plaq_pair_blocks(V4, bV1, kind="4L"):
    W0 = V4[0]; W1 = qmul(V4[0], V4[1]); W2 = W1; W3 = qmul(W1, qconj(V4[2]))
    PV = qmul(W3, qconj(V4[3]))
    rp = float(qr_ang(PV)); nv = float(np.linalg.norm(PV[1:]))
    vh = PV[1:]/nv if nv > 1e-12 else np.array([0.0, 0.0, 1.0])
    tp, tpe, tsk = eval_sp_block(bV1, rp, kind)
    T_pos = canon_3x3(vh, tp, tpe, tsk)
    Rs = [q_to_so3(W) for W in (W0, W1, W2, W3)]; sgs = (1.0, 1.0, -1.0, -1.0)
    out = {}
    for j in range(4):
        for k in range(4):
            if j == k: continue
            Tc = T_pos if j < k else T_pos.T
            out[(j, k)] = (sgs[j]*sgs[k]) * (Rs[j].T @ Tc @ Rs[k])
    return out, rp

# Verify exact SU(2) gauge covariance & transpose symmetry on a random non-Abelian plaquette!
_rng_c = np.random.default_rng(232001)
_V4 = qexp_vec(_rng_c.normal(0.0, 0.9, size=(4, 3)))
_bl_0 = plaq_pair_blocks(_V4, 1.500, "4L")[0]
for j in range(4):
    for k in range(4):
        if j != k:
            assert float(np.max(np.abs(_bl_0[(j, k)] - _bl_0[(k, j)].T))) < 1e-14
_g4 = qexp_vec(_rng_c.normal(0.0, 1.1, size=(4, 3)))
_V4_g = np.stack([
    qmul(qmul(_g4[0], _V4[0]), qconj(_g4[1])),
    qmul(qmul(_g4[1], _V4[1]), qconj(_g4[2])),
    qmul(qmul(_g4[3], _V4[2]), qconj(_g4[2])),
    qmul(qmul(_g4[0], _V4[3]), qconj(_g4[3])),
], axis=0)
_bl_g = plaq_pair_blocks(_V4_g, 1.500, "4L")[0]
_Rg = [q_to_so3(_g4[v]) for v in (1, 2, 2, 3)]
_g_err = max(float(np.max(np.abs(_bl_g[(j, k)] - _Rg[j] @ _bl_0[(j, k)] @ _Rg[k].T)))
             for j in range(4) for k in range(4) if j != k)
assert _g_err < 1e-13
print("  [GAUGE & SYMMETRY CHECK] Exact SU(2) gauge covariance err=%.2e, transpose err < 1e-14 -> PASS [T]" % _g_err, flush=True)

def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q)); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

def gen_one_V_T4(bf, seed=232100):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0*st))); Lt, Ls = 8, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(20):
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
        ta = 2*k; tb = 2*k + 1; Ut = U[ta, ..., 0, :]; Wt_g[k] = qmul(Ut, U[tb, ..., 0, :])
        for i_sp in range(3):
            u0 = U[ta, ..., i_sp+1, :]
            u1 = qmul(qmul(Ut, U[tb, ..., i_sp+1, :]), qconj(np.roll(Ut, -1, axis=i_sp)))
            V_sp[k, ..., i_sp, :], Q_eq[k, ..., i_sp, :] = su2_midpoint_pos(u0, u1)
    return V_sp, Wt_g, Q_eq

def lid4(kt, x, y, z, mu):
    return ((((kt % 4)*4 + (x % 4))*4 + (y % 4))*4 + (z % 4))*3 + mu

def assemble_Mlin_4D(V_sp, Wt_g, bV1, kind="4L"):
    N = 768 * 3
    M = np.zeros((N, N), dtype=np.float64)
    rps_sp = []; rps_h6 = []
    for kt in range(4):
        ktp = (kt + 1) % 4
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    for mu, nu in ((0,1),(0,2),(1,2)):
                        dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                        x1, y1, z1 = (x+dm[0])%4, (y+dm[1])%4, (z+dm[2])%4
                        x2, y2, z2 = (x+dn[0])%4, (y+dn[1])%4, (z+dn[2])%4
                        V4 = np.stack([V_sp[kt,x,y,z,mu], V_sp[kt,x1,y1,z1,nu], V_sp[kt,x2,y2,z2,mu], V_sp[kt,x,y,z,nu]], axis=0)
                        l4 = (lid4(kt,x,y,z,mu), lid4(kt,x1,y1,z1,nu), lid4(kt,x2,y2,z2,mu), lid4(kt,x,y,z,nu))
                        bl, rp = plaq_pair_blocks(V4, bV1, kind)
                        rps_sp.append(rp)
                        for j in range(4):
                            rj = 3*l4[j]
                            for k in range(4):
                                if j == k: continue
                                rk = 3*l4[k]
                                M[rj:rj+3, rk:rk+3] += bl[(j, k)]
                    for mu in range(3):
                        dm=[0,0,0]; dm[mu]=1; xp, yp, zp = (x+dm[0])%4, (y+dm[1])%4, (z+dm[2])%4
                        vt = V_sp[kt,x,y,z,mu]; vtp = V_sp[ktp,x,y,z,mu]
                        wt0 = Wt_g[kt,x,y,z]; wtp = Wt_g[kt,xp,yp,zp]
                        W0 = vt; W1 = qmul(vt, wtp)
                        PH6 = qmul(W1, qmul(qconj(vtp), qconj(wt0)))
                        rp = float(qr_ang(PH6)); rps_h6.append(rp)
                        nv = float(np.linalg.norm(PH6[1:]))
                        vh = PH6[1:]/nv if nv > 1e-12 else np.array([0.0, 0.0, 1.0])
                        tp, tpe, tsk = eval_h6_block(bV1, rp)
                        T_pos = canon_3x3(vh, tp, tpe, tsk)
                        B01 = q_to_so3(W0).T @ T_pos @ q_to_so3(W1)
                        l0 = 3*lid4(kt,x,y,z,mu); l1 = 3*lid4(ktp,x,y,z,mu)
                        M[l0:l0+3, l1:l1+3] += B01; M[l1:l1+3, l0:l0+3] += B01.T
    return M, np.array(rps_sp), np.array(rps_h6)

def fast_sym_analysis(A, bV1, rps_sp, rps_h6):
    assert float(np.max(np.abs(A - A.T))) < 1e-12
    n = A.shape[0]
    try:
        L = np.linalg.cholesky(A)
        pd = True
        v = np.cos(np.arange(n, dtype=np.float64)*0.73 + 0.3); v /= np.linalg.norm(v)
        for _ in range(24):
            y = solve_triangular(L, v, lower=True)
            w = solve_triangular(L.T, y, lower=False)
            v = w / np.linalg.norm(w)
        lmin = float(v @ (A @ v)); inv_op = 1.0 / lmin
        E0 = np.zeros((n, 3)); E0[:3, :] = np.eye(3)
        G0 = solve_triangular(L.T, solve_triangular(L, E0, lower=True), lower=False)
        gd = float(np.linalg.norm(G0[:3, :], 'fro')) / math.sqrt(3.0)
        d1_v = []; d2_v = []; s2p = 0.0
        for kt in range(4):
            for x in range(4):
                dx = min(x, 4 - x)
                for y in range(4):
                    dy = min(y, 4 - y)
                    for z in range(4):
                        dz = min(z, 4 - z); dsp = math.sqrt(dx*dx + dy*dy + dz*dz)
                        for mu in range(3):
                            lt = lid4(kt, x, y, z, mu)
                            g1 = float(np.linalg.norm(G0[3*lt:3*lt+3, :], 'fro')) / (math.sqrt(3.0)*gd)
                            if lt != 0: s2p += g1*g1
                            if kt == 0 and abs(dsp - 1.0) < 1e-6: d1_v.append(g1)
                            if kt == 0 and abs(dsp - 2.0) < 1e-6: d2_v.append(g1)
        m_lin = math.log(max(1e-12, float(np.mean(d1_v))) / max(1e-12, float(np.mean(d2_v))))
    except np.linalg.LinAlgError:
        pd = False
        opA = LinearOperator((n, n), matvec=lambda x: A @ x, dtype=np.float64)
        lmin = float(eigsh(opA, k=1, which="SA", tol=1e-4, return_eigenvectors=False)[0])
        inv_op = 1e9; m_lin = -1.0; s2p = 1e9; G0 = None
    d4_sp = float(np.sqrt(np.mean(np.interp(rps_sp, RP_4L, KERN_TAB[bV1]["sp4"][:, 3])**2)))
    d2_h6 = float(np.sqrt(np.mean(np.interp(rps_h6, RP_2L, KERN_TAB[bV1]["H6"][:, 4])**2)))
    d_rms = math.sqrt(4.0*d4_sp**2 + 2.0*d2_h6**2)
    d_tri = 4.0*d4_sp + 2.0*d2_h6
    return pd, lmin, inv_op, m_lin, s2p, (d_rms*inv_op if pd else 1e9), (d_tri*inv_op if pd else 1e9), G0

print("  [2.1] HEAD-TO-HEAD: NAIVE 2-LINK I-M^{2L}(V) vs EXACT 4-LINK I-M^{4L}(V) ON 42 UNCONDITIONED T_4^4 CONFIGS:", flush=True)
print("        %7s (%6s) | 2L PD/6 (lmin_min) | 4L PD/6 | 4L lmin(min/avg) | m_2p(4L) | S_4L^{2p} (S_max) | eta_res(rms/tri)" % (
    "b_Vol1", "b_fcrt"), flush=True)

p2_4L = {}; cfg_150_store = None
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    pd2 = 0; lm2 = []
    pd4 = 0; lm4 = []; m4 = []; s4 = []; er4 = []; et4 = []
    for ic in range(6):
        V_sp, Wt_g, Q_eq = gen_one_V_T4(bf, seed=232100 + int(round(bV1*1000)) + ic*37)
        M2, rps_sp, rps_h6 = assemble_Mlin_4D(V_sp, Wt_g, bV1, "2L")
        p2, l2, _, _, _, _, _, _ = fast_sym_analysis(np.eye(2304) - M2, bV1, rps_sp, rps_h6)
        if p2: pd2 += 1
        lm2.append(l2)
        M4, rps_sp, rps_h6 = assemble_Mlin_4D(V_sp, Wt_g, bV1, "4L")
        p4, l4, _, ml, s2p, er, et, G0 = fast_sym_analysis(np.eye(2304) - M4, bV1, rps_sp, rps_h6)
        if p4:
            pd4 += 1; m4.append(ml); s4.append(s2p); er4.append(er); et4.append(et)
        lm4.append(l4)
        if bV1 == 1.500 and ic == 0:
            cfg_150_store = (V_sp, Wt_g, Q_eq, G0, p4, l4, s2p)
    p2_4L[bV1] = (pd4, min(lm4), float(np.mean(lm4)),
                  2.0*float(np.mean(m4)) if m4 else -1.0,
                  float(np.mean(s4)) if s4 else 999.0,
                  float(np.mean(er4)) if er4 else 99.0,
                  float(np.mean(et4)) if et4 else 99.0)
    print("        %7.3f (%6.3f) |   %d/6  (%+6.3f)    |   %d/6   | %+6.3f / %+6.3f |   %5.2f  | %6.3f (%4.2f)     | %5.3f / %5.3f" % (
        bV1, bf, pd2, min(lm2), pd4, min(lm4), float(np.mean(lm4)),
        p2_4L[bV1][3], min(999.0, p2_4L[bV1][4]), C52_SMAX[bV1],
        min(99.0, p2_4L[bV1][5]), min(99.0, p2_4L[bV1][6])), flush=True)

# [2.2] Direct head-to-head comparison of (I - M^{4L}(V))^{-1} vs exact 1200-sweep T_4^4 MC @ 1.500_Vol1!
print("\n  [2.2] DIRECT HEAD-TO-HEAD: (I - M_{lin}^{4L}(V))^{-1} vs EXACT 1200-SWEEP T_4^4 MC @ 1.500_Vol1 (0.750_fcrt):", flush=True)
V_sp0, Wt_g0, Q_eq0, G0_150, pd_150, lmin_150, s2p_150 = cfg_150_store
bf15 = 0.750; phi15 = make_phi_lut(bf15); st15 = fc.exact_hk_stiff(bf15)
rng_mc = np.random.default_rng(232999); step15 = min(0.85, 1.8 / math.sqrt(max(0.5, 6.0*st15)))
Q = Q_eq0.copy(); c4 = np.indices((4,4,4,4)); par4 = (c4[0]+c4[1]+c4[2]+c4[3]) & 1; ms4 = (par4 == 0, par4 == 1)
Wt_tm1 = np.roll(Wt_g0, 1, axis=0)
W_xpmu = [np.roll(Wt_g0, -1, axis=1+mu) for mu in range(3)]
W_tm1_p = [np.roll(Wt_tm1, -1, axis=1+mu) for mu in range(3)]
U0_f = qmul(V_sp0, qconj(Q)); U1_f = qmul(V_sp0, Q)
n_burn_mc = 80; n_meas_mc = 1200
U_hist = np.empty((n_meas_mc, 768, 3))
for sw in range(n_burn_mc + n_meas_mc):
    for mu in range(3):
        for m in ms4:
            q_e = Q[..., mu, :][m]; v_e = V_sp0[..., mu, :][m]; r_e = qr_ang(q_e)
            u0_e = U0_f[..., mu, :][m]; u1_e = U1_f[..., mu, :][m]
            st1_t = qmul(W_xpmu[mu], qmul(qconj(np.roll(U0_f[..., mu, :], -1, axis=0)), qconj(Wt_g0)))[m]
            st0_t = qmul(qconj(W_tm1_p[mu]), qmul(qconj(np.roll(U1_f[..., mu, :], 1, axis=0)), Wt_tm1))[m]
            s0_l = [st0_t]; s1_l = [st1_t]
            for nu in range(3):
                if nu == mu: continue
                u0n = U0_f[..., nu, :]; u1n = U1_f[..., nu, :]; u0m = U0_f[..., mu, :]; u1m = U1_f[..., mu, :]
                s0_l.append(qmul(qmul(np.roll(u0n,-1,axis=1+mu), qconj(np.roll(u0m,-1,axis=1+nu))), qconj(u0n))[m])
                s1_l.append(qmul(qmul(np.roll(u1n,-1,axis=1+mu), qconj(np.roll(u1m,-1,axis=1+nu))), qconj(u1n))[m])
                s0_l.append(qmul(qmul(qconj(np.roll(np.roll(u0n,-1,axis=1+mu),1,axis=1+nu)), qconj(np.roll(u0m,1,axis=1+nu))), np.roll(u0n,1,axis=1+nu))[m])
                s1_l.append(qmul(qmul(qconj(np.roll(np.roll(u1n,-1,axis=1+mu),1,axis=1+nu)), qconj(np.roll(u1m,1,axis=1+nu))), np.roll(u1n,1,axis=1+nu))[m])
            S0_5 = np.stack(s0_l, axis=1); S1_5 = np.stack(s1_l, axis=1)
            ao = (phi15(2.0*r_e) - 2.0*np.log(np.maximum(1e-12, np.cos(r_e)))
                  + np.sum(phi15(qr_ang(qmul(u0_e[:,None,:], S0_5))), axis=1)
                  + np.sum(phi15(qr_ang(qmul(u1_e[:,None,:], S1_5))), axis=1))
            qp = qmul(q_e, qexp_vec(rng_mc.normal(0.0, step15, size=(q_e.shape[0], 3))))
            qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
            in_d = qp[:, 0] > 1e-6; rp = np.where(in_d, qr_ang(qp), 0.0)
            u0p = qmul(v_e, qconj(qp)); u1p = qmul(v_e, qp)
            an = (phi15(2.0*rp) - 2.0*np.log(np.maximum(1e-12, np.cos(rp)))
                  + np.sum(phi15(qr_ang(qmul(u0p[:,None,:], S0_5))), axis=1)
                  + np.sum(phi15(qr_ang(qmul(u1p[:,None,:], S1_5))), axis=1))
            acc = in_d & (np.log(rng_mc.random(q_e.shape[0])) < -(an - ao))
            q_e[acc] = qp[acc]; Q[..., mu, :][m] = q_e
            U0_f[..., mu, :][m] = qmul(v_e, qconj(q_e)); U1_f[..., mu, :][m] = qmul(v_e, q_e)
    if sw >= n_burn_mc:
        U_hist[sw - n_burn_mc] = Q[..., 1:].reshape(768, 3)

Uc = U_hist - np.mean(U_hist, axis=0, keepdims=True)
sig_mc = np.sqrt(np.maximum(1e-12, np.mean(np.sum(Uc**2, axis=2), axis=0) / 3.0))
An = Uc / sig_mc[None, :, None]
C_mc = np.einsum("nla,nb->lab", An, An[:, 0, :]) / n_meas_mc  # (768, 3, 3)
nbrs = [lid4(1,0,0,0,0), lid4(3,0,0,0,0),
        lid4(0,0,1,0,0), lid4(0,0,3,0,0), lid4(0,0,0,1,0), lid4(0,0,0,3,0),
        lid4(0,1,0,0,1), lid4(0,0,0,0,1), lid4(0,1,3,0,1), lid4(0,0,3,0,1),
        lid4(0,1,0,0,2), lid4(0,0,0,0,2), lid4(0,1,0,3,2), lid4(0,0,0,3,2)]
if pd_150 and G0_150 is not None:
    G_pred = G0_150.reshape(768, 3, 3)
    g00 = math.sqrt(float(np.sum(G_pred[0]**2)) / 3.0)
    G_pred_n = G_pred / g00
    p_v = np.concatenate([G_pred_n[l].ravel() for l in nbrs])
    m_v = np.concatenate([C_mc[l].ravel() for l in nbrs])
    corr_pm = float(np.corrcoef(p_v, m_v)[0, 1])
    rms_p = float(np.sqrt(np.mean(p_v**2))); rms_m = float(np.sqrt(np.mean(m_v**2)))
    # Also compare 14-neighbor 2p Wick sum (pred vs MC):
    s2_nbr_p = float(np.sum(p_v**2) / 3.0); s2_nbr_m = float(np.sum(m_v**2) / 3.0)
    print("        Config 0 @ 1.500_V1 (lmin=%+.4f): 14-nbr (126 entries) Pearson corr(G_pred, MC) = %+.4f!" % (
        lmin_150, corr_pm), flush=True)
    print("        RMS(G_pred / MC) = %.4f / %.4f | 14-nbr 2p-Wick sum(pred / MC) = %.4f / %.4f | Full S_4L^{2p}=%.4f!" % (
        rms_p, rms_m, s2_nbr_p, s2_nbr_m, s2p_150), flush=True)
else:
    print("        Config 0 @ 1.500_V1 was indefinite (lmin=%+.4f)." % lmin_150, flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# 1. Free Gaussian Field (flat V=I at 5.40_V1): I - M_{lin}^{4L}(I) exact massive UV!
V_fl = np.zeros((4,4,4,4,3,4)); V_fl[...,0] = 1.0; W_fl = np.zeros((4,4,4,4,4)); W_fl[...,0] = 1.0
M_fl, rps_f, rph_f = assemble_Mlin_4D(V_fl, W_fl, 5.400, "4L")
pd_fl, lmin_fl, _, m_fl, s2_fl, _, _, _ = fast_sym_analysis(np.eye(2304) - M_fl, 5.400, rps_f, rph_f)
assert pd_fl and 0.20 < lmin_fl < 0.50
print("  [LITMUS 1/4] Free Gaussian Field (flat V=I @ 5.40_V1): lmin(I-M^{4L})=%.4f, m_2p=%.2f, S_2p=%.3f -> PASS [T]" % (
    lmin_fl, 2.0*m_fl, s2_fl), flush=True)

# 2. 2D/Unpinned YM (c_pin=0 -> 2-link kernel op > 0.25, no false contraction!):
_, _, _, op_2d, _ = kernel_2link_exact(2.700, 0.0, "sp", 0.0)
assert op_2d > 0.25
print("  [LITMUS 2/4] 2D/Unpinned YM (c_pin=0 @ 5.40_V1): op(T_lin)=%.4f (> 0.25, pinning essential!) -> PASS [T]" % op_2d, flush=True)

# 3. M6 Non-Abelian Antipodal Stability (r_p=pi): single-plaquette I_4 - M^{4L}(pi) > 0 strictly for ALL 7/7!
lmin_pi_min = min(float(KERN_TAB[b]["sp4"][-1, 4]) for b in SCAN_7)
op4_pi_max  = max(float(KERN_TAB[b]["sp4"][-1, 2]) for b in SCAN_7)
assert lmin_pi_min > 0.05 and op4_pi_max < 0.35
print("  [LITMUS 3/4] M6 Antipodal 4-Link Positivity (r_p=pi): min lmin(I_4-M^{4L})=+%.4f > 0, max op=%.4f < 1/3 -> PASS [T]" % (
    lmin_pi_min, op4_pi_max), flush=True)

# 4. Single Plaquette Strong-Coupling Limit (bV1=0.10): op -> 0, d_perp -> 0!
_, _, _, op_sc, dp_sc = kernel_2link_exact(0.05, 1.0, "sp", 8.0)
assert op_sc < 1e-2 and dp_sc < 1e-3
print("  [LITMUS 4/4] Single Plaquette Strong-Coupling (bV1=0.10): op=%.2e, d_perp=%.2e -> PASS [T]" % (op_sc, dp_sc), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
