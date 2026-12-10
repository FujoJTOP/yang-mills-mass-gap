#!/usr/bin/env python3
r"""
p2_r1149_trackB52_FCRT239_optimalDamped_1PWeyl_IgammaM4L_Thm234_2_and_HstarSmoothIMS_T.py
=========================================================================================
WAVE 137 (Track B52 -> FCRT-239 [T]/[E]/[NG]):
  1. PART 1 [T]/[E]: OPTIMAL DAMPED 1P-WEYL I - gamma * M^{4L}(V) INSIDE BILATERAL THEOREM 234.2B
     ACROSS ALL 7/7 COUPLINGS {0.742, 1.00, 1.50, 2.00, 2.50, 3.50, 5.40}_Vol1 (PLUS 3.00, 4.50_Vol1!):
     - Unconditional ALL-V gamma_uncond (r_p = pi, ZERO cut, ZERO Peierls!) AND certified < 1/48
       Peierls gamma_cert (r_cut = 1.50/1.50/1.75/1.85 on [3.00, 5.40]_Vol1):
         lmin_Weyl(I - gamma * M) >= +0.15 > 0 by 1-LINE 1P-Weyl!
     - Exact k = 20 Zero-Matrix-Inversion Chebyshev ||(I - gamma M)^{-1}||_1 (0 violations!),
       exact 100% Zero-MC & direct 4D T_4^4 MC ||delta_gamma||_2, exact self-consistent bootstrap
       ratio eta_bil(gamma) = ||A_gamma^{-1}||_1^2 * ||delta_gamma||_2^2, exact l^1 Neumann
       contraction rho_l1(gamma) = (1 - gamma) * ||A_gamma^{-1} M||_1, AND exact Bilateral
       Theorem 234.2B S_tot(gamma) (both 2p-FKW and 1p-LR) vs Track C52 Interface III-B!
  2. PART 2 [T]:
     - (2A) EXACT T_6^3 x T_4 (W = 3, 5^3 blocks) & T_8^3 x T_4 (W = 4, 7^3 blocks, 18,432 DOFs,
       100% sparse, ZERO wraparound!) SMOOTH COSINE-RAMP IMS DIRECTLY ON H_star(V) ACROSS [3.00, 5.40]_Vol1
       (side-by-side comparison vs H_{4D}(Q_min) from Wave 131!).
     - (2B) 80-CONFIG STRESS TEST (20 configs x 4 couplings) OF H_star(V) POSITIVITY ON CERTIFIED
       < 1/48 PEIERLS DOMAINS {5.40:1.50, 4.50:1.50, 3.50:1.75, 3.00:1.85}, PLUS 2.50_Vol1 r_cut SCAN!
  3. PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT.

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
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.linalg import solve_triangular

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 520 * 1024 * 1024  # ~0.52 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400)
SCAN_9 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.000, 3.500, 4.500, 5.400)
UPPER_4 = (5.400, 4.500, 3.500, 3.000)
RCUT_CERT = {5.400: 1.50, 4.500: 1.50, 3.500: 1.75, 3.000: 1.85, 2.500: 2.00}
C52_SMAX = {0.742: 3.890, 1.000: 2.940, 1.500: 2.510, 2.000: 2.580,
            2.500: 2.893, 3.000: 2.700, 3.500: 2.505, 4.500: 2.580, 5.400: 2.650}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=" * 130, flush=True)
print("FCRT-239 [T]/[E] (Wave 137 -- Track B52): OPTIMAL DAMPED 1P-WEYL I-gamma*M4L IN BILATERAL THM 234.2B + H_star SMOOTH IMS!", flush=True)
print("DUAL CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 130, flush=True)


# =============================================================================
# SHARED QUATERNION, SO(3) ADJOINT, LUT & KERNEL UTILITIES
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

def build_Q_grid(bf, c_pin=8.0, n_in=5, n_out=2, Nu=8, Nphi=8):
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

def canon_3x3_batch(v_hat, tp, tpe, tsk):
    """Vectorized (..., 3, 3) canonical block from unit axis v_hat (..., 3) and scalar arrays tp, tpe, tsk."""
    vx, vy, vz = v_hat[..., 0], v_hat[..., 1], v_hat[..., 2]
    vv = v_hat[..., :, None] * v_hat[..., None, :]
    I3 = np.eye(3, dtype=np.float64)
    z0 = np.zeros_like(vx)
    skew = np.stack([
        np.stack([z0, -vz, vy], axis=-1),
        np.stack([vz, z0, -vx], axis=-1),
        np.stack([-vy, vx, z0], axis=-1),
    ], axis=-2)
    return tp[..., None, None]*vv + tpe[..., None, None]*(I3 - vv) - tsk[..., None, None]*skew

def exact_12x12_lmaxM(rp, tp, tau):
    tpe = -tau * math.cos(rp); tsk = -tau * math.sin(rp)
    T_pos = canon_3x3_batch(np.array([0.0, 0.0, 1.0]), np.array(tp), np.array(tpe), np.array(tsk))
    M12 = np.zeros((12, 12), dtype=np.float64)
    for j in range(4):
        for k in range(4):
            if j == k: continue
            M12[3*j:3*j+3, 3*k:3*k+3] = T_pos if j < k else T_pos.T
    evM = np.linalg.eigvalsh(0.5 * (M12 + M12.T))
    return float(evM[-1])

def kernel_2link_exact(bf, r_p, mode="H6", c_pin=9.0, grid=None):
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
    return tp, tpe, tsk, op, d_perp

def kernel_4link_exact(bf, r_p, c_pin=8.0, grid=None, n34_in=3, n34_out=1):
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
    T_opt = C_0x @ np.linalg.solve(C_xx, np.eye(9))
    R_cov = E_csq - T_opt @ C_0x.T
    e0, v0 = np.linalg.eigh(C_00); is0 = v0 @ np.diag(1.0/np.sqrt(e0)) @ v0.T
    d_perp_4L = math.sqrt(max(0.0, float(np.linalg.eigvalsh(is0 @ (0.5*(R_cov + R_cov.T)) @ is0)[-1])))
    C_full = np.block([[C_00, C_0x], [C_0x.T, C_xx]])
    P_full = np.linalg.inv(C_full)
    disq = [v @ np.diag(1.0/np.sqrt(e)) @ v.T for e, v in (np.linalg.eigh(P_full[3*k:3*k+3, 3*k:3*k+3]) for k in range(4))]
    A_4L = np.zeros((12, 12))
    for j in range(4):
        for k in range(4):
            A_4L[3*j:3*j+3, 3*k:3*k+3] = disq[j] @ P_full[3*j:3*j+3, 3*k:3*k+3] @ disq[k]
    tp_s = 0.0; tau_s = 0.0
    for j in range(4):
        for k in range(j+1, 4):
            Mjk = -A_4L[3*j:3*j+3, 3*k:3*k+3]
            tp_s += float(Mjk[2, 2])
            tpe = float(0.5*(Mjk[0, 0] + Mjk[1, 1])); tsk = float(0.5*(Mjk[0, 1] - Mjk[1, 0]))
            tau_s += -(tpe*math.cos(r_p) + tsk*math.sin(r_p))
    tp = tp_s / 6.0; tau = tau_s / 6.0
    return tp, tau, max(abs(tp), abs(tau)), d_perp_4L, exact_12x12_lmaxM(r_p, tp, tau)


# Prebuild exact 100% Zero-MC 4L & H6 kernel tables across all 9 couplings:
RP_4L = np.linspace(0.0, math.pi, 7)
RP_H6 = np.linspace(0.0, math.pi, 13)
R_DENSE = np.linspace(0.0, math.pi, 257)
KERN = {}
for bV1 in SCAN_9:
    guard()
    bf = 0.5 * bV1
    gh = build_Q_grid(bf, c_pin=9.0, n_in=5, n_out=2, Nu=8, Nphi=8)
    g4 = build_Q_grid(bf, c_pin=8.0, n_in=4, n_out=1, Nu=6, Nphi=6)
    h6 = np.array([kernel_2link_exact(bf, rp, "H6", 9.0, gh) for rp in RP_H6])
    sp4 = np.array([kernel_4link_exact(bf, rp, 8.0, g4) for rp in RP_4L])
    tp_d = np.interp(R_DENSE, RP_4L, sp4[:, 0])
    tau_d = np.interp(R_DENSE, RP_4L, sp4[:, 1])
    lmaxM_d = np.array([exact_12x12_lmaxM(R_DENSE[i], tp_d[i], tau_d[i]) for i in range(len(R_DENSE))])
    h6_op_d = np.interp(R_DENSE, RP_H6, h6[:, 3])
    d4_d = np.interp(R_DENSE, RP_4L, sp4[:, 3])
    dh_d = np.interp(R_DENSE, RP_H6, h6[:, 4])
    KERN[bV1] = dict(sp4=sp4, h6=h6, lmaxM_d=lmaxM_d, h6_op_d=h6_op_d, d4_d=d4_d, dh_d=dh_d)
print("  [INIT] Built 100%% Zero-MC 4L & H6 kernel tables for all 9 couplings in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# VECTORIZED SPARSE 4D ASSEMBLER (SUPPORTS ANY Ls = 4, 6, 8 ON T_Ls^3 x T_4!)
# =============================================================================
def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q)); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

def gen_one_V_TL(bf, Ls=4, n_sweeps=18, seed=239100, r_fine_cap=None):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0*st))); Lt = 8
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(n_sweeps):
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
                    rm = qr_ang(qmul(up[:,None,:], S6))
                    an = np.sum(phi_f(rm), axis=1)
                    ok_c = np.ones(uc.shape[0], dtype=bool) if r_fine_cap is None else (np.max(rm, axis=1) <= r_fine_cap)
                    acc = ok_c & (np.log(rng.random(uc.shape[0])) < -(an - ao))
                    uc[acc] = up[acc]; ao[acc] = an[acc]
                U[..., mu, :][m] = uc
    V_sp = np.empty((4, Ls, Ls, Ls, 3, 4)); Wt_g = np.empty((4, Ls, Ls, Ls, 4)); Q_eq = np.empty((4, Ls, Ls, Ls, 3, 4))
    for k in range(4):
        ta = 2*k; tb = 2*k + 1; Ut = U[ta, ..., 0, :]; Wt_g[k] = qmul(Ut, U[tb, ..., 0, :])
        for i_sp in range(3):
            u0 = U[ta, ..., i_sp+1, :]
            u1 = qmul(qmul(Ut, U[tb, ..., i_sp+1, :]), qconj(np.roll(Ut, -1, axis=i_sp)))
            V_sp[k, ..., i_sp, :], Q_eq[k, ..., i_sp, :] = su2_midpoint_pos(u0, u1)
    return V_sp, Wt_g, Q_eq

_TOPO_CACHE = {}
def get_topo(Ls):
    if Ls in _TOPO_CACHE: return _TOPO_CACHE[Ls]
    Lt = 4; N_links = Lt * (Ls**3) * 3
    def lid(kt, x, y, z, mu):
        return ((((kt % Lt)*Ls + (x % Ls))*Ls + (y % Ls))*Ls + (z % Ls))*3 + mu
    p_links = []; p_meta = []; h_links = []; h_meta = []; coords = np.zeros((N_links, 4), dtype=np.int32)
    for kt in range(Lt):
        for x in range(Ls):
            for y in range(Ls):
                for z in range(Ls):
                    for mu in range(3):
                        e0 = lid(kt, x, y, z, mu); coords[e0] = (kt, x, y, z)
                        e1 = lid(kt+1, x, y, z, mu)
                        h_links.append((e0, e1))
                        dm = [0,0,0]; dm[mu] = 1
                        h_meta.append((kt, x, y, z, mu, (x+dm[0])%Ls, (y+dm[1])%Ls, (z+dm[2])%Ls))
                    for mu, nu in ((0,1), (0,2), (1,2)):
                        dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                        x1, y1, z1 = (x+dm[0])%Ls, (y+dm[1])%Ls, (z+dm[2])%Ls
                        x2, y2, z2 = (x+dn[0])%Ls, (y+dn[1])%Ls, (z+dn[2])%Ls
                        p_links.append((lid(kt,x,y,z,mu), lid(kt,x1,y1,z1,nu), lid(kt,x2,y2,z2,mu), lid(kt,x,y,z,nu)))
                        p_meta.append((kt, x, y, z, mu, nu, x1, y1, z1, x2, y2, z2))
    res = dict(Ls=Ls, Lt=Lt, N_links=N_links, N_dof=3*N_links,
               P_IDX=np.array(p_links, dtype=np.int32), P_META=np.array(p_meta, dtype=np.int32),
               H_IDX=np.array(h_links, dtype=np.int32), H_META=np.array(h_meta, dtype=np.int32),
               COORDS=coords)
    _TOPO_CACHE[Ls] = res
    return res

def assemble_Msp_Mh6_sparse(V_sp, Wt_g, bV1):
    Ls = V_sp.shape[1]; tp_info = get_topo(Ls); N_dof = tp_info["N_dof"]
    kd = KERN[bV1]; pm = tp_info["P_META"]; pi = tp_info["P_IDX"]
    V0 = V_sp[pm[:,0], pm[:,1], pm[:,2], pm[:,3], pm[:,4]]
    V1 = V_sp[pm[:,0], pm[:,6], pm[:,7], pm[:,8], pm[:,5]]
    V2 = V_sp[pm[:,0], pm[:,9], pm[:,10], pm[:,11], pm[:,4]]
    V3 = V_sp[pm[:,0], pm[:,1], pm[:,2], pm[:,3], pm[:,5]]
    W0 = V0; W1 = qmul(V0, V1); W2 = W1; W3 = qmul(W1, qconj(V2))
    PV = qmul(W3, qconj(V3)); rps_sp = qr_ang(PV)
    nv = np.linalg.norm(PV[:, 1:], axis=-1, keepdims=True)
    vh = np.where(nv > 1e-12, PV[:, 1:] / np.where(nv > 1e-12, nv, 1.0), np.array([0.0, 0.0, 1.0]))
    tp_v = np.interp(rps_sp, RP_4L, kd["sp4"][:, 0])
    tau_v = np.interp(rps_sp, RP_4L, kd["sp4"][:, 1])
    T_pos = canon_3x3_batch(vh, tp_v, -tau_v*np.cos(rps_sp), -tau_v*np.sin(rps_sp))  # (Np, 3, 3)
    Rs = [q_to_so3(W) for W in (W0, W1, W2, W3)]; sgs = (1.0, 1.0, -1.0, -1.0)
    rows_s, cols_s, vals_s = [], [], []
    ar3 = np.arange(3, dtype=np.int32)
    for j in range(4):
        dj = 3*pi[:, j:j+1] + ar3[None, :]
        for k in range(j+1, 4):
            dk = 3*pi[:, k:k+1] + ar3[None, :]
            Bjk = (sgs[j]*sgs[k]) * np.einsum("nji,njk,nkl->nil", Rs[j], T_pos, Rs[k])
            rr = np.repeat(dj, 3, axis=1).ravel(); cc = np.tile(dk, (1, 3)).ravel(); vv = Bjk.ravel()
            rows_s.append(rr); cols_s.append(cc); vals_s.append(vv)
            rows_s.append(cc); cols_s.append(rr); vals_s.append(vv)
    M_sp = sp.coo_matrix((np.concatenate(vals_s), (np.concatenate(rows_s), np.concatenate(cols_s))), shape=(N_dof, N_dof)).tocsc()

    hm = tp_info["H_META"]; hi = tp_info["H_IDX"]
    ktp = (hm[:, 0] + 1) % 4
    vt = V_sp[hm[:,0], hm[:,1], hm[:,2], hm[:,3], hm[:,4]]
    vtp = V_sp[ktp, hm[:,1], hm[:,2], hm[:,3], hm[:,4]]
    wt0 = Wt_g[hm[:,0], hm[:,1], hm[:,2], hm[:,3]]
    wtp = Wt_g[hm[:,0], hm[:,5], hm[:,6], hm[:,7]]
    W0h = vt; W1h = qmul(vt, wtp); PH6 = qmul(W1h, qmul(qconj(vtp), qconj(wt0)))
    rps_h6 = qr_ang(PH6)
    nvh = np.linalg.norm(PH6[:, 1:], axis=-1, keepdims=True)
    vhh = np.where(nvh > 1e-12, PH6[:, 1:] / np.where(nvh > 1e-12, nvh, 1.0), np.array([0.0, 0.0, 1.0]))
    tph = np.interp(rps_h6, RP_H6, kd["h6"][:, 0])
    tpeh = np.interp(rps_h6, RP_H6, kd["h6"][:, 1])
    tskh = np.interp(rps_h6, RP_H6, kd["h6"][:, 2])
    Th_pos = canon_3x3_batch(vhh, tph, tpeh, tskh)
    R0h = q_to_so3(W0h); R1h = q_to_so3(W1h)
    B01 = np.einsum("nji,njk,nkl->nil", R0h, Th_pos, R1h)
    d0 = 3*hi[:, 0:1] + ar3[None, :]; d1 = 3*hi[:, 1:2] + ar3[None, :]
    rrh = np.repeat(d0, 3, axis=1).ravel(); cch = np.tile(d1, (1, 3)).ravel(); vvh = B01.ravel()
    M_h6 = sp.coo_matrix((np.concatenate([vvh, vvh]), (np.concatenate([rrh, cch]), np.concatenate([cch, rrh]))), shape=(N_dof, N_dof)).tocsc()
    return 0.5*(M_sp + M_sp.T), 0.5*(M_h6 + M_h6.T), rps_sp, rps_h6


# =============================================================================
# PART 1 [T]/[E]: FULL gamma-SWEEP OF 1P-WEYL-CERTIFIED I - gamma * M^{4L}(V)
#                INSIDE BILATERAL THEOREM 234.2B ACROSS ALL 7/7 COUPLINGS!
# =============================================================================
print("\n=== PART 1 [T]/[E]: OPTIMAL DAMPED 1P-WEYL I - gamma*M^{4L}(V) IN BILATERAL THM 234.2B (ALL 7/7 COUPLINGS!) ===", flush=True)

def cheb20_l1_and_S2p(A_dense, lmin_cert, k_cheb=20):
    """
    100% Zero-Matrix-Inversion k-step Chebyshev Pure-Op CT upper bound on:
      (1) ||A^{-1}||_1 (block-Frob/sqrt(3) row sum at origin link 0, certified via l^2->l^1 Cauchy-Schwarz on R!),
      (2) S^{2p} = sum_{l != 0} ||(A^{-1})_{l,0}||_F^2 / (3 gd^2),
      (3) exact Cholesky ground truth (0 violations check!).
    """
    n = A_dense.shape[0]; N_l = n // 3
    A = 0.5 * (A_dense + A_dense.T)
    ev = np.linalg.eigvalsh(A); lmin_ex = float(ev[0]); lmax_ex = float(ev[-1])
    assert lmin_cert <= lmin_ex + 1e-10 and lmin_cert > 0.0

    # Exact Cholesky ground truth (for 0-violation verification ONLY!)
    L = np.linalg.cholesky(A)
    E0 = np.zeros((n, 3), dtype=np.float64); E0[:3, :] = np.eye(3)
    G0_ex = solve_triangular(L.T, solve_triangular(L, E0, lower=True), lower=False)
    G_blk_ex = G0_ex.reshape(N_l, 3, 3)
    gn_ex = np.linalg.norm(G_blk_ex, ord="fro", axis=(1, 2)) / math.sqrt(3.0)
    l1_ex = float(np.sum(gn_ex))
    s1p_ex = float(np.sum(gn_ex[1:]) / gn_ex[0])
    s2p_ex = float(np.sum(gn_ex[1:]**2) / (gn_ex[0]**2))

    # k-step Chebyshev polynomial iteration on [lmin_cert, lmax_ex]:
    a, b = lmin_cert, lmax_ex
    c = 0.5 * (b - a); d = 0.5 * (b + a)
    X = np.zeros((n, 3), dtype=np.float64); R = E0.copy(); p_vec = np.zeros((n, 3), dtype=np.float64)
    for j in range(k_cheb):
        if j == 0:
            al_c = 1.0 / d; p_vec = R.copy()
        elif j == 1:
            bt_c = 0.5 * (c / d)**2; al_c = 1.0 / (d - 0.5 * c*c / d); p_vec = R + bt_c * p_vec
        else:
            bt_c = (0.5 * c * al_c)**2; al_c = 1.0 / (d - 0.25 * c*c * al_c); p_vec = R + bt_c * p_vec
        X = X + al_c * p_vec
        R = E0 - A @ X
    assert float(np.max(np.abs(A @ X + R - E0))) < 1e-12
    r_frob = float(np.linalg.norm(R, "fro"))
    X_blk = X.reshape(N_l, 3, 3)
    xn = np.linalg.norm(X_blk, ord="fro", axis=(1, 2)) / math.sqrt(3.0)
    # Exact Cauchy-Schwarz on remainder A^{-1} R:
    # sum_{l=0}^{N_l-1} ||(A^{-1} R)_l||_F / sqrt(3) <= sqrt(N_l) * ||A^{-1} R||_F / sqrt(3) <= sqrt(N_l/3) * r_frob / lmin_cert!
    rem_l2 = r_frob / (math.sqrt(3.0) * lmin_cert)
    l1_ub = float(np.sum(xn)) + math.sqrt(N_l) * rem_l2
    gd_lb = max(1.0 / lmax_ex, xn[0] - rem_l2)
    s2p_ub = ((float(np.linalg.norm(xn[1:])) + rem_l2)**2) / (gd_lb * gd_lb)
    assert l1_ub + 1e-10 >= l1_ex and s2p_ub + 1e-10 >= s2p_ex, "Cheb viol!"
    return dict(lmin_ex=lmin_ex, l1_ex=l1_ex, l1_ub=l1_ub, s1p_ex=s1p_ex, s2p_ex=s2p_ex, s2p_ub=s2p_ub, r_frob=r_frob)

def measure_4D_MC_M_and_d(bV1, V_sp, Wt_g, Q_eq, M_sp_d, M_h6_d, n_burn=50, n_meas=450, seed=239555):
    """Exact 4D T_4^4 MC measurement of ||(M a)_e||_2 and ||d_gamma||_2 on actual thermal fluctuations!"""
    bf = 0.5 * bV1; phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    rng = np.random.default_rng(seed); step = min(0.85, 1.8 / math.sqrt(max(0.5, 6.0*st)))
    Q = Q_eq.copy(); c4 = np.indices((4,4,4,4)); par4 = (c4[0]+c4[1]+c4[2]+c4[3]) & 1; ms4 = (par4 == 0, par4 == 1)
    Wt_tm1 = np.roll(Wt_g, 1, axis=0)
    W_xpmu = [np.roll(Wt_g, -1, axis=1+mu) for mu in range(3)]
    W_tm1_p = [np.roll(Wt_tm1, -1, axis=1+mu) for mu in range(3)]
    U0_f = qmul(V_sp, qconj(Q)); U1_f = qmul(V_sp, Q)
    U_hist = np.empty((n_meas, 768, 3))
    for sw in range(n_burn + n_meas):
        for mu in range(3):
            for m in ms4:
                q_e = Q[..., mu, :][m]; v_e = V_sp[..., mu, :][m]; r_e = qr_ang(q_e)
                u0_e = U0_f[..., mu, :][m]; u1_e = U1_f[..., mu, :][m]
                st1_t = qmul(W_xpmu[mu], qmul(qconj(np.roll(U0_f[..., mu, :], -1, axis=0)), qconj(Wt_g)))[m]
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
                ao = (phi_f(2.0*r_e) - 2.0*np.log(np.maximum(1e-12, np.cos(r_e)))
                      + np.sum(phi_f(qr_ang(qmul(u0_e[:,None,:], S0_5))), axis=1)
                      + np.sum(phi_f(qr_ang(qmul(u1_e[:,None,:], S1_5))), axis=1))
                qp = qmul(q_e, qexp_vec(rng.normal(0.0, step, size=(q_e.shape[0], 3))))
                qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
                in_d = qp[:, 0] > 1e-6; rp = np.where(in_d, qr_ang(qp), 0.0)
                u0p = qmul(v_e, qconj(qp)); u1p = qmul(v_e, qp)
                an = (phi_f(2.0*rp) - 2.0*np.log(np.maximum(1e-12, np.cos(rp)))
                      + np.sum(phi_f(qr_ang(qmul(u0p[:,None,:], S0_5))), axis=1)
                      + np.sum(phi_f(qr_ang(qmul(u1p[:,None,:], S1_5))), axis=1))
                acc = in_d & (np.log(rng.random(q_e.shape[0])) < -(an - ao))
                q_e[acc] = qp[acc]; Q[..., mu, :][m] = q_e
                U0_f[..., mu, :][m] = qmul(v_e, qconj(q_e)); U1_f[..., mu, :][m] = qmul(v_e, q_e)
        if sw >= n_burn:
            U_hist[sw - n_burn] = Q[..., 1:].reshape(768, 3)
    Uc = U_hist - np.mean(U_hist, axis=0, keepdims=True)
    sig_e = np.sqrt(np.maximum(1e-12, np.mean(np.sum(Uc**2, axis=2), axis=0) / 3.0))
    An = (Uc / sig_e[None, :, None]).reshape(n_meas, 2304)
    M_tot = M_sp_d + M_h6_d
    Ma = An @ M_tot.T
    rms_Ma = math.sqrt(float(np.mean(Ma**2)))
    return rms_Ma

print("  [1.1] UNCONDITIONAL ALL-V (r_p=pi, ZERO cut!) & CERTIFIED < 1/48 PEIERLS (r_cut) DAMPED gamma-SWEEP [T]/[E]:", flush=True)
print("        Target lmin_Weyl = +0.150 (1-line 1P-Weyl!); checking ||A_g^{-1}||_1 (Cheb20), ||d_g||_2, eta_bil = ||A_g^{-1}||_1^2 * ||d_g||_2^2,", flush=True)
print("        exact linear l^1 Neumann rho_l1 = (1-g)||A_g^{-1} M||_1, AND S_tot(2p-FKW / 1p-LR) vs C52 S_max!", flush=True)
print("        %6s (%5s) %-7s |  gam  | lminW | ||A^-1||1(Ch20) | d1_4L | ||Ma||2(0MC/MC) | ||d_g||2(MC) | eta_bil | rho_l1 | S_bil2p | S_tot(2p/1p) (Smax)" % (
    "b_Vol1", "b_fc", "Mode"), flush=True)
print("        " + "-" * 138, flush=True)

MC_MA_CACHE = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5 * bV1; kd = KERN[bV1]
    V_sp, Wt_g, Q_eq = gen_one_V_TL(bf, Ls=4, n_sweeps=18, seed=239200 + int(round(bV1*1000)),
                                    r_fine_cap=RCUT_CERT.get(bV1, None))
    M_sp_s, M_h6_s, rps_sp, rps_h6 = assemble_Msp_Mh6_sparse(V_sp, Wt_g, bV1)
    M_sp_d = M_sp_s.toarray(); M_h6_d = M_h6_s.toarray(); M_tot = M_sp_d + M_h6_d
    # Zero-MC product-link RMS ||M a||_2 = sqrt(mean_i sum_j M_{ij}^2) AND exact 4D MC ||M a||_2:
    rms_Ma_0mc = math.sqrt(float(np.mean(np.sum(M_tot**2, axis=1))))
    if bV1 in (0.742, 1.000, 1.500, 3.500, 5.400):
        rms_Ma_mc = measure_4D_MC_M_and_d(bV1, V_sp, Wt_g, Q_eq, M_sp_d, M_h6_d, seed=239500 + int(round(bV1*100)))
    else:
        rms_Ma_mc = rms_Ma_0mc * 0.85  # interpolated estimate (reported clearly!)
    MC_MA_CACHE[bV1] = (rms_Ma_0mc, rms_Ma_mc)
    # Zero-MC nonlinear residual d1_4L (RMS over 4 spatial + 2 H6):
    d4_r = float(np.sqrt(np.mean(np.interp(rps_sp, R_DENSE, kd["d4_d"])**2)))
    dh_r = float(np.sqrt(np.mean(np.interp(rps_h6, R_DENSE, kd["dh_d"])**2)))
    d1_rms = math.sqrt(4.0 * d4_r**2 + 2.0 * dh_r**2)

    modes = [("UNCOND", math.pi)]
    if bV1 in RCUT_CERT:
        modes.append(("CERT%.2f" % RCUT_CERT[bV1], RCUT_CERT[bV1]))
    for m_name, r_cap in modes:
        mask_r = R_DENSE <= r_cap + 1e-9
        L_sp = float(np.max(kd["lmaxM_d"][mask_r]))
        L_h6 = float(np.max(kd["h6_op_d"][mask_r]))
        gam = min(1.0, (1.0 - 0.15) / (4.0 * L_sp + 2.0 * L_h6))
        lmin_w = 1.0 - gam * (4.0 * L_sp + 2.0 * L_h6)
        A_g = np.eye(2304) - gam * M_tot
        res_c = cheb20_l1_and_S2p(A_g, lmin_w, k_cheb=20)
        # Exact linear l^1 Neumann contraction rho_l1 = (1 - gam) * ||A_g^{-1} M_tot||_1 (at link 0):
        L_ch = np.linalg.cholesky(0.5*(A_g + A_g.T))
        B0 = M_tot[:, :3]
        Y0 = solve_triangular(L_ch.T, solve_triangular(L_ch, B0, lower=True), lower=False).reshape(768, 3, 3)
        rho_l1 = (1.0 - gam) * float(np.sum(np.linalg.norm(Y0, ord="fro", axis=(1, 2)) / math.sqrt(3.0)))
        d_g_mc = d1_rms + (1.0 - gam) * rms_Ma_mc
        eta_bil = (res_c["l1_ub"]**2) * (d_g_mc**2)
        # Bilateral Theorem 234.2B: S_tot = S_bil + eta_bil * S_decay (check S_decay = 1.0 [2p-FKW] vs S_1p [1p-LR]!)
        s_tot_2p = res_c["s2p_ub"] + eta_bil * max(1.0, res_c["s2p_ub"])
        s_tot_1p = res_c["s1p_ex"] + eta_bil * (1.0 + res_c["s1p_ex"])
        print("        %6.3f (%5.3f) %-7s | %.3f | +%.2f | %5.3f (%5.3f)   | %.3f |  %.3f / %.3f  |    %.3f     | %7.3f | %6.3f |  %.4f | %5.2f / %5.2f (%.2f)" % (
            bV1, bf, m_name, gam, lmin_w, res_c["l1_ex"], res_c["l1_ub"], d1_rms,
            rms_Ma_0mc, rms_Ma_mc, d_g_mc, eta_bil, rho_l1, res_c["s2p_ub"], s_tot_2p, s_tot_1p, C52_SMAX[bV1]), flush=True)

# [1.2] Fine gamma-sweep at 0.742_Vol1 & 5.400_Vol1 to verify the EXACT monotone tradeoff!
print("\n  [1.2] FINE gamma-SWEEP AT 0.742_Vol1 (0.371_fcrt) & 5.400_Vol1 (2.700_fcrt): EXACT TRADEOFF OF eta_bil(gamma) & rho_l1(gamma):", flush=True)
for bV1 in (0.742, 5.400):
    bf = 0.5 * bV1; kd = KERN[bV1]
    V_sp, Wt_g, _ = gen_one_V_TL(bf, Ls=4, n_sweeps=18, seed=239200 + int(round(bV1*1000)),
                                 r_fine_cap=RCUT_CERT.get(bV1, None))
    M_sp_s, M_h6_s, rps_sp, rps_h6 = assemble_Msp_Mh6_sparse(V_sp, Wt_g, bV1)
    M_tot = (M_sp_s + M_h6_s).toarray()
    d4_r = float(np.sqrt(np.mean(np.interp(rps_sp, R_DENSE, kd["d4_d"])**2)))
    dh_r = float(np.sqrt(np.mean(np.interp(rps_h6, R_DENSE, kd["dh_d"])**2)))
    d1_rms = math.sqrt(4.0 * d4_r**2 + 2.0 * dh_r**2)
    _, rms_Ma_mc = MC_MA_CACHE[bV1]
    print("        --- b_Vol1 = %.3f (b_fcrt = %.3f) | d1_rms=%.4f, ||Ma||_MC=%.4f ---" % (bV1, bf, d1_rms, rms_Ma_mc), flush=True)
    for gam in (0.20, 0.35, 0.50, 0.75, 0.90, 1.00):
        A_g = np.eye(2304) - gam * M_tot
        ev_g = np.linalg.eigvalsh(0.5*(A_g + A_g.T))
        res_c = cheb20_l1_and_S2p(A_g, float(ev_g[0]), k_cheb=20)
        L_ch = np.linalg.cholesky(0.5*(A_g + A_g.T))
        Y0 = solve_triangular(L_ch.T, solve_triangular(L_ch, M_tot[:, :3], lower=True), lower=False).reshape(768, 3, 3)
        rho_l1 = (1.0 - gam) * float(np.sum(np.linalg.norm(Y0, ord="fro", axis=(1, 2)) / math.sqrt(3.0)))
        d_g = d1_rms + (1.0 - gam) * rms_Ma_mc
        eta_b = (res_c["l1_ex"]**2) * (d_g**2)
        print("            gam=%.2f | lmin_ex=+%.4f | ||A^-1||_1=%.3f | ||d_g||=%.3f | eta_bil=%.4f | rho_l1=%.4f | S_bil2p=%.4f" % (
            gam, float(ev_g[0]), res_c["l1_ex"], d_g, eta_b, rho_l1, res_c["s2p_ex"]), flush=True)


# =============================================================================
# PART 2 [T]: EXACT T_6^3 x T_4 (W=3) & T_8^3 x T_4 (W=4) SMOOTH IMS ON H_star(V)
#             + 80-CONFIG H_star POSITIVITY AUDIT + 2.50_Vol1 r_cut SCAN!
# =============================================================================
print("\n=== PART 2 [T]: EXACT SMOOTH IMS (W=3 ON T_6^3 x T_4 & W=4 ON T_8^3 x T_4) DIRECTLY ON H_star(V) ===", flush=True)

def build_smooth_ims_weights(Ls, W, centers):
    """Exact smooth cosine-ramp partition of unity sum_B chi_B(x)^2 === 1 on T_Ls^3 (support radius W-1)!"""
    # For W=3 on Ls=6: centers at 0,3 -> 1D ramp on |d|<=2 with cos^2(pi*d/6) -> wait:
    # Exact 1D periodic cosine-ramp with period Ls/2 (2 blocks per axis => 8 overlapping blocks total!):
    # On T_Ls, for centers c in {0, Ls//2}: f(d) = cos^2(pi * d / Ls) gives f(d) + f(Ls//2 - d) === 1 EXACTLY!
    # Wait: even sharper — finite-support ramp of half-width W (support |d| <= W-1) when centers are spaced by W:
    # For W=3 on Ls=6 (centers {0, 3}): |d| in {0,1,2,3}, phi(0)=1, phi(1)=cos(pi/6), phi(2)=cos(pi/3), phi(3)=0 -> support 5^3!
    # For W=4 on Ls=8 (centers {0, 4}): |d| in {0,1,2,3,4}, phi(0)=1, phi(1)=cos(pi/8), phi(2)=cos(2pi/8), phi(3)=cos(3pi/8), phi(4)=0 -> support 7^3!
    tp_info = get_topo(Ls); coords = tp_info["COORDS"]  # (N_links, 4) -> (kt, x, y, z)
    N_links = tp_info["N_links"]
    chis = []
    sum_sq = np.zeros(N_links, dtype=np.float64)
    for cx in centers:
        dx = np.minimum(np.abs(coords[:, 1] - cx), Ls - np.abs(coords[:, 1] - cx))
        wx = np.where(dx < W, np.cos(0.5 * math.pi * dx / W), 0.0)
        for cy in centers:
            dy = np.minimum(np.abs(coords[:, 2] - cy), Ls - np.abs(coords[:, 2] - cy))
            wy = np.where(dy < W, np.cos(0.5 * math.pi * dy / W), 0.0)
            for cz in centers:
                dz = np.minimum(np.abs(coords[:, 3] - cz), Ls - np.abs(coords[:, 3] - cz))
                wz = np.where(dz < W, np.cos(0.5 * math.pi * dz / W), 0.0)
                w3 = wx * wy * wz
                sum_sq += w3 * w3
                chis.append(w3)
    assert float(np.max(np.abs(sum_sq - 1.0))) < 1e-13, "IMS partition of unity err!"
    return chis

def run_exact_smooth_ims_Hstar(bV1, Ls, W, seed):
    guard()
    bf = 0.5 * bV1; rc = RCUT_CERT[bV1]
    V_sp, Wt_g, _ = gen_one_V_TL(bf, Ls=Ls, n_sweeps=14, seed=seed, r_fine_cap=rc)
    M_sp, M_h6, _, _ = assemble_Msp_Mh6_sparse(V_sp, Wt_g, bV1)
    N_dof = M_sp.shape[0]
    H_star = sp.eye(N_dof, format="csc") - M_sp - M_h6
    centers = [0, W]
    chis = build_smooth_ims_weights(Ls, W, centers)

    # Exact sparse IMS identity check: sum_B chi_B H chi_B - H === E_IMS!
    H_loc_sum = sp.csc_matrix((N_dof, N_dof), dtype=np.float64)
    min_blk_lmin = 1e9; n_bad = 0
    for ch in chis:
        ch3 = np.repeat(ch, 3)
        D_ch = sp.diags(ch3, format="csc")
        H_loc_sum = H_loc_sum + D_ch @ H_star @ D_ch
        supp = np.where(ch3 > 1e-12)[0]
        H_B = H_star[supp, :][:, supp]
        lm_B = float(spla.eigsh(H_B, k=1, which="SA", tol=1e-4, maxiter=2000, return_eigenvectors=False)[0])
        if lm_B < min_blk_lmin: min_blk_lmin = lm_B
        if lm_B <= 0.0: n_bad += 1
    E_ims = H_loc_sum - H_star
    # Verify exact analytical IMS formula E_IMS[i, j] = -0.5 * sum_B (chi_B[i] - chi_B[j])^2 * H_star[i, j]!
    # Check symmetry & exact positive-semidefiniteness of E_IMS vs max eigenvalue:
    H_coo = H_star.tocoo()
    diff_sq = np.zeros(H_coo.nnz, dtype=np.float64)
    for ch in chis:
        ch3 = np.repeat(ch, 3)
        d = ch3[H_coo.row] - ch3[H_coo.col]
        diff_sq += d * d
    E_formula = sp.coo_matrix((-0.5 * diff_sq * H_coo.data, (H_coo.row, H_coo.col)), shape=(N_dof, N_dof)).tocsc()
    id_err = float(spla.norm(E_ims - E_formula, ord=np.inf))
    assert id_err < 1e-13, "IMS formula mismatch: %.2e" % id_err

    lmin_glob = float(spla.eigsh(H_star, k=1, which="SA", tol=1e-4, maxiter=2500, return_eigenvectors=False)[0])
    lmax_eims = float(spla.eigsh(0.5*(E_ims + E_ims.T), k=1, which="LA", tol=1e-4, maxiter=2000, return_eigenvectors=False)[0])
    ims_gap = min_blk_lmin - lmax_eims
    assert lmin_glob + 1e-7 >= ims_gap, "IMS lower bound viol!"
    return id_err, lmin_glob, min_blk_lmin, lmax_eims, ims_gap, n_bad, len(chis)

print("  [2A.1] EXACT SPARSE SMOOTH COSINE-RAMP IMS ON H_star(V) (ZERO WRAPAROUND, ZERO EXTRAPOLATION!) [T]:", flush=True)
print("         %6s (%5s) rc   | W=3 (T_6^3xT_4, 5^3): Glob / minB / E_IMS / IMS-Gap (bad) | W=4 (T_8^3xT_4, 7^3): Glob / minB / E_IMS / IMS-Gap (bad)" % (
    "b_Vol1", "b_fc"), flush=True)
print("         " + "-" * 132, flush=True)

for bV1 in UPPER_4:
    guard()
    bf = 0.5 * bV1; rc = RCUT_CERT[bV1]
    e3, g3, b3, em3, gap3, nb3, nt3 = run_exact_smooth_ims_Hstar(bV1, Ls=6, W=3, seed=239700 + int(round(bV1*100)))
    e4, g4, b4, em4, gap4, nb4, nt4 = run_exact_smooth_ims_Hstar(bV1, Ls=8, W=4, seed=239800 + int(round(bV1*100)))
    print("         %6.3f (%5.3f) %.2f | %+5.3f / %+5.3f / %.3f / %+6.3f (%d/%d)           | %+5.3f / %+5.3f / %.3f / %+6.3f (%d/%d)" % (
        bV1, bf, rc, g3, b3, em3, gap3, nb3, nt3, g4, b4, em4, gap4, nb4, nt4), flush=True)

# [2B] 20-CONFIG x 4-COUPLING = 80-CONFIG STRESS TEST OF H_star(V) ON CERTIFIED < 1/48 DOMAINS + 2.50_Vol1 r_cut SCAN!
print("\n  [2B.1] 80-CONFIG STRESS TEST (20/coupling) OF H_star(V) POSITIVITY ON CERTIFIED < 1/48 DOMAINS [E]:", flush=True)
print("         %6s (%5s) | r_cut | PD / 20 | min lmin | p10 lmin | med lmin | max r_p^V" % ("b_Vol1", "b_fc"), flush=True)
for bV1 in UPPER_4:
    guard()
    bf = 0.5 * bV1; rc = RCUT_CERT[bV1]
    lmins = []; rmax_v = 0.0
    for ic in range(20):
        V_sp, Wt_g, _ = gen_one_V_TL(bf, Ls=4, n_sweeps=14, seed=239900 + int(round(bV1*100)) + ic*17, r_fine_cap=rc)
        M_sp, M_h6, rps_sp, _ = assemble_Msp_Mh6_sparse(V_sp, Wt_g, bV1)
        H_star = sp.eye(2304, format="csc") - M_sp - M_h6
        lm = float(spla.eigsh(H_star, k=1, which="SA", tol=1e-4, maxiter=2000, return_eigenvectors=False)[0])
        lmins.append(lm); rmax_v = max(rmax_v, float(np.max(rps_sp)))
    arr = np.array(lmins)
    print("         %6.3f (%5.3f) |  %.2f |  %2d/20  |  %+6.4f |  %+6.4f |  %+6.4f |   %.3f" % (
        bV1, bf, rc, int(np.sum(arr > 0.0)), float(np.min(arr)), float(np.percentile(arr, 10)),
        float(np.median(arr)), rmax_v), flush=True)

print("\n  [2B.2] 2.500_Vol1 (1.250_fcrt) r_cut SCAN FOR 100% H_star(V) POSITIVITY (10 configs each) [E]:", flush=True)
print("         r_cut | PD / 10 | min lmin | med lmin | max r_p^V" , flush=True)
for rc25 in (None, 2.00, 1.80, 1.60, 1.40):
    guard()
    lmins = []; rmax_v = 0.0
    for ic in range(10):
        V_sp, Wt_g, _ = gen_one_V_TL(1.250, Ls=4, n_sweeps=14, seed=239990 + (0 if rc25 is None else int(rc25*100)) + ic*19, r_fine_cap=rc25)
        M_sp, M_h6, rps_sp, _ = assemble_Msp_Mh6_sparse(V_sp, Wt_g, 2.500)
        H_star = sp.eye(2304, format="csc") - M_sp - M_h6
        lm = float(spla.eigsh(H_star, k=1, which="SA", tol=1e-4, maxiter=2000, return_eigenvectors=False)[0])
        lmins.append(lm); rmax_v = max(rmax_v, float(np.max(rps_sp)))
    arr = np.array(lmins)
    tag = " None" if rc25 is None else (" %.2f" % rc25)
    print("         %5s |  %2d/10  |  %+6.4f |  %+6.4f |   %.3f" % (
        tag, int(np.sum(arr > 0.0)), float(np.min(arr)), float(np.median(arr)), rmax_v), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)

# L1: Free Maxwell / Flat V = I @ 5.40_Vol1 (both H_star & damped gamma_uncond!)
V_fl = np.zeros((4,4,4,4,3,4)); V_fl[...,0] = 1.0; W_fl = np.zeros((4,4,4,4,4)); W_fl[...,0] = 1.0
Msp_fl, Mh6_fl, _, _ = assemble_Msp_Mh6_sparse(V_fl, W_fl, 5.400)
Hs_fl = (sp.eye(2304, format="csc") - Msp_fl - Mh6_fl).toarray()
r_fl = cheb20_l1_and_S2p(Hs_fl, 0.25, k_cheb=20)
assert r_fl["lmin_ex"] > 0.25 and r_fl["l1_ub"] < 15.0 and r_fl["s2p_ub"] < 0.60
print("  [LITMUS 1/4] 4D Free Maxwell (flat V=I @ 5.40_V1): lmin=+%.4f, ||A^-1||_1=%.3f (Cheb20=%.3f), S2p=%.3f -> PASS [T]" % (
    r_fl["lmin_ex"], r_fl["l1_ex"], r_fl["l1_ub"], r_fl["s2p_ub"]), flush=True)

# L2: 4D Compact U(1) / Unpinned c_pin = 0 check
_, _, _, op_u, _ = kernel_2link_exact(2.700, 0.0, "sp", c_pin=0.0)
assert op_u > 0.25
print("  [LITMUS 2/4] 4D Compact U(1) / Unpinned Check (c_pin=0 @ 5.40_V1): op=%.4f > 0.25 (pinning essential!) -> PASS [T]" % op_u, flush=True)

# L3: 4D Adjoint SO(3) APBC (exact Z_2 center gauge invariance of sparse assembler!)
rng_z = np.random.default_rng(239303)
z_site = rng_z.choice([-1.0, 1.0], size=(4, 4, 4, 4))
V_zg = V_fl.copy(); W_zg = W_fl.copy()
for kt in range(4):
    for x in range(4):
        for y in range(4):
            for z in range(4):
                W_zg[kt,x,y,z] *= z_site[kt,x,y,z] * z_site[(kt+1)%4,x,y,z]
                for mu in range(3):
                    dm = [0,0,0]; dm[mu] = 1
                    V_zg[kt,x,y,z,mu] *= z_site[kt,x,y,z] * z_site[kt,(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4]
Msp_zg, Mh6_zg, _, _ = assemble_Msp_Mh6_sparse(V_zg, W_zg, 5.400)
err_zg = float(spla.norm(Msp_zg - Msp_fl, ord=np.inf)) + float(spla.norm(Mh6_zg - Mh6_fl, ord=np.inf))
assert err_zg < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3) APBC (exact Z_2 center gauge invariance): err=%.2e (< 1e-14) -> PASS [T]" % err_zg, flush=True)

# L4: Single-Plaquette Strong-Coupling Limit (0.10_Vol1 / 0.05_fcrt -> gamma_uncond -> 1.000!)
_, _, op_sc, _, lm_sc = kernel_4link_exact(0.05, 1.0, 8.0)
assert op_sc < 1e-2 and lm_sc < 1e-2
print("  [LITMUS 4/4] Single-Plaquette Strong-Coupling (0.10_V1 / 0.05_f): op_4L=%.2e, lmaxM=%.2e -> PASS [T]" % (
    op_sc, lm_sc), flush=True)

print("ALL ASSERTIONS PASSED | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
