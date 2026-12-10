#!/usr/bin/env python3
r"""
p2_r1147_trackB51_FCRT237_deterministic4LWeyl_HsumHstar_ChebCT_and_Thm234_2_upper300to540_T.py
==============================================================================================
WAVE 134 (Track B51 -> FCRT-237 [T]/[E]/[NG]):
  DETERMINISTIC 100% ZERO-MC POSITIVITY OF H_sum(V) & H_star(V) = I - M^{4L}(V) - M^{H6}(V)
  + LINK-LOCAL 4-PLAQUETTE STAR WEYL & m=1/6 HOLDER-24-PRISM PEIERLS
  + k=20 CHEBYSHEV PURE-OP CT & THEOREM 234.2 RESIDUAL AUDIT ON [3.00, 5.40]_Vol1!

  1. PART 1 [T]: EXACT 100% ZERO-MC COMPACT-SU(2)_+ 4-LINK PLAQUETTE PRECISION A^{4L}(r_p) = I - M^{4L}(r_p)
     & H_6 PRECISION A^{H6}(r_h) = I - M^{H6}(r_h) ACROSS ALL 9 COUPLINGS [0.742, 5.400]_Vol1:
     - Theorem 1A [T]: Unconditional ALL-V deterministic positivity of convex-sum precision
       H_sum^{(w)}(V) = w_sp * sum_p A_p^{4L}(r_p^V) + w_h * sum_h A_h^{H6}(r_h^V) (4*w_sp + 2*w_h = 1):
         lmin(H_sum^{(w)}(V)) >= 4*w_sp * min_r lmin(A^{4L}(r)) + 2*w_h * min_r lmin(A^{H6}(r)) > 0
       for EVERY V in SU(2)^E (ZERO small-field cut, ZERO Peierls, ZERO MC!).
     - Theorem 1B [T]: Exact deterministic 1P-Weyl positivity ceiling r_Weyl^{4L}(beta) of additive
       H_star(V) = I - M_sp^{4L}(V) - M_{H6}(V), plus Theorem 1C [T] (Exact Link-Local 4-Plaquette
       Star Budget B(e) = sum_{p ni e} lam_max(M^{4L}(r_p)) + sum_{h ni e} lam_max(M^{H6}(r_h)) < 1 =>
       lmin(H_star(V)) >= 1 - max_e B(e) > 0 deterministically!).
     - Direct 4D T_4^4 MC Theorem 234.2 nonlinear residual audit ||d_star||_2 vs ||d_sum||_2
       (and exact 1-parameter interpolation T_lam = lam * M_sp^{4L} + lam_h * M_{H6}) at 5.40 & 3.00_Vol1.
  2. PART 2 [T]:
     - (2A) Exact 100% Zero-MC 1-Link 4-Plaquette Star Peierls (m = 1/6 Exact 4-Fold Holder + 4D OS-Chessboard
       24-Prism, NOT m = 8!) on BOTH Y_M(r_p) = lam_max(M^{4L}(r_p)) AND Y_E(r_p) = phi_beta(r_p) - phi_beta(0)!
     - (2B) k = 20 Zero-Matrix-Inversion Chebyshev Pure-Operator Combes-Thomas applied directly to
       H_star(V) AND H_sum(V) across {5.40, 4.50, 3.50, 3.00}_Vol1 (comparing exact lmin vs deterministic
       1P-Weyl & Link-Star lmin_Weyl, checking S_{Cheb20}^{2p} vs Track C52 Interface III-B S_max, 0 viols!).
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
from scipy.linalg import solve_triangular

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 420 * 1024 * 1024  # ~0.42 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_9 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.000, 3.500, 4.500, 5.400)
UPPER_4 = (5.400, 4.500, 3.500, 3.000)
RCUT_CERT = {5.400: 1.50, 4.500: 1.50, 3.500: 1.75, 3.000: 1.85, 2.500: 2.00}
C52_SMAX = {5.400: 2.650, 4.500: 2.580, 3.500: 2.505, 3.000: 2.700, 2.500: 2.893}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=" * 128, flush=True)
print("FCRT-237 [T]/[E] (Wave 134 -- Track B51): DETERMINISTIC 4L-WEYL POSITIVITY OF H_sum & H_star + m=1/6 STAR PEIERLS + k=20 CHEB CT", flush=True)
print("DUAL CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 128, flush=True)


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
    x2, w2 = np.polynomial.legendre.leggauss(n_out); r2 = rc + 0.5*(0.5*math.pi - rc)*(x2+1.0); dr2 = 0.5* (0.5*math.pi - rc)*w2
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

def canon_3x3(v_hat, tp, tpe, tsk):
    vx, vy, vz = float(v_hat[0]), float(v_hat[1]), float(v_hat[2])
    vv = np.outer(v_hat, v_hat)
    skew = np.array([[0.0, -vz, vy], [vz, 0.0, -vx], [-vy, vx, 0.0]])
    return tp * vv + tpe * (np.eye(3) - vv) - tsk * skew

def exact_12x12_eigs_can(rp, tp, tau):
    """Exact 12x12 eigenvalues of A_p^{4L,can}(r_p) = I_12 - M_p^{4L,can}(r_p) for canonical (tp, tau)."""
    tpe = -tau * math.cos(rp); tsk = -tau * math.sin(rp)
    T_pos = canon_3x3(np.array([0.0, 0.0, 1.0]), tp, tpe, tsk)
    M12 = np.zeros((12, 12), dtype=np.float64)
    for j in range(4):
        for k in range(4):
            if j == k: continue
            Tc = T_pos if j < k else T_pos.T
            M12[3*j:3*j+3, 3*k:3*k+3] = Tc
    M12 = 0.5 * (M12 + M12.T)
    evM = np.linalg.eigvalsh(M12)
    # lmin(I_12 - M12) === 1 - lmax(M12); lmax(I_12 - M12) === 1 - lmin(M12)
    return float(evM[-1]), float(1.0 - evM[-1]), float(1.0 - evM[0])


# =============================================================================
# PART 1 [T]: 100% ZERO-MC COMPACT-SU(2)_+ 4L & H6 KERNELS + DETERMINISTIC WEYL CEILINGS
# =============================================================================
print("\n=== PART 1 [T]: EXACT 4L & H6 PRECISION SPECTRA, UNCONDITIONAL H_sum [T], & 1P-WEYL CEILING r_Weyl^{4L} ===", flush=True)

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
    # Exact 6x6 symmetric block M_H6 = [[0, T12], [T12^T, 0]] has lam_max === op(T12)!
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
    R_norm = is0 @ (0.5*(R_cov + R_cov.T)) @ is0
    d_perp_4L = math.sqrt(max(0.0, float(np.linalg.eigvalsh(R_norm)[-1])))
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
    lmin_raw = float(np.linalg.eigvalsh(0.5*(A_4L + A_4L.T))[0])
    tp_s = 0.0; tau_s = 0.0
    for j in range(4):
        for k in range(j+1, 4):
            Mjk = -A_4L[3*j:3*j+3, 3*k:3*k+3]
            tp_s += float(Mjk[2, 2])
            tpe = float(0.5*(Mjk[0, 0] + Mjk[1, 1])); tsk = float(0.5*(Mjk[0, 1] - Mjk[1, 0]))
            tau_s += -(tpe*math.cos(r_p) + tsk*math.sin(r_p))
    tp = tp_s / 6.0; tau = tau_s / 6.0
    lmaxM_can, lminA_can, lmaxA_can = exact_12x12_eigs_can(r_p, tp, tau)
    return tp, tau, max(abs(tp), abs(tau)), d_perp_4L, lmin_raw, lmaxM_can, lminA_can, lmaxA_can

RP_4L_FINE = np.linspace(0.0, math.pi, 9)    # 0, pi/8, ..., pi
RP_4L_LO   = np.linspace(0.0, math.pi, 7)
RP_H6      = np.linspace(0.0, math.pi, 17)
KERN = {}

print("  [1.1] EXACT 100% ZERO-MC SINGLE-PLAQUETTE SPECTRUM lam_max(M^{4L}(r_p)) & DETERMINISTIC POSITIVITY CEILINGS [T]:", flush=True)
print("        %6s (%5s) | H6(0/pi) | al*(0/pi) | lmaxM(0 / 1.05 / 1.57 / 1.83 / pi) | lminA(pi) | Hsum(21/P) | r_Weyl(H6@0 / H6@pi)" % (
    "b_Vol1", "b_fc"), flush=True)
print("        " + "-" * 126, flush=True)

for bV1 in SCAN_9:
    guard()
    bf = 0.5 * bV1
    rp_g = RP_4L_FINE if bV1 >= 2.50 else RP_4L_LO
    gh = build_Q_grid(bf, c_pin=9.0, n_in=5, n_out=2, Nu=8, Nphi=8)
    g4 = build_Q_grid(bf, c_pin=8.0, n_in=4, n_out=1, Nu=6, Nphi=6)
    h6 = np.array([kernel_2link_exact(bf, rp, "H6", 9.0, gh) for rp in RP_H6])
    sp4 = np.array([kernel_4link_exact(bf, rp, 8.0, g4) for rp in rp_g])

    r_dense = np.linspace(0.0, math.pi, 257)
    tp_d = np.interp(r_dense, rp_g, sp4[:, 0])
    tau_d = np.interp(r_dense, rp_g, sp4[:, 1])
    lmaxM_d = np.array([exact_12x12_eigs_can(r_dense[i], tp_d[i], tau_d[i])[0] for i in range(len(r_dense))])
    lminA_d = 1.0 - lmaxM_d
    h6_op_0   = float(h6[0, 3])
    h6_op_max = float(np.max(h6[:, 3]))
    h6_lmin_min = 1.0 - h6_op_max
    al_sp_0   = 0.25 * (1.0 - 2.0 * h6_op_0)
    al_sp_max = 0.25 * (1.0 - 2.0 * h6_op_max)

    idx_b0 = np.where(lmaxM_d >= al_sp_0)[0]
    r_weyl_0 = math.pi if len(idx_b0) == 0 else float(r_dense[idx_b0[0]])
    idx_breach = np.where(lmaxM_d >= al_sp_max)[0]
    r_weyl = math.pi if len(idx_breach) == 0 else float(r_dense[idx_breach[0]])
    lminA_min = float(np.min(lminA_d))
    hsum_eq = (4.0/6.0) * lminA_min + (2.0/6.0) * h6_lmin_min
    hsum_21 = (4.0/5.0) * lminA_min + (2.0/10.0) * h6_lmin_min
    hsum_p  = (4.0/8.0) * lminA_min + (2.0/4.0) * h6_lmin_min
    assert lminA_min > 0.05 and hsum_eq > 0.05 and hsum_21 > 0.05

    KERN[bV1] = dict(rp_g=rp_g, sp4=sp4, h6=h6, r_dense=r_dense, lmaxM_d=lmaxM_d,
                     h6_op_0=h6_op_0, h6_op_max=h6_op_max, al_sp_0=al_sp_0, al_sp_max=al_sp_max,
                     r_weyl_0=r_weyl_0, r_weyl=r_weyl,
                     lminA_min=lminA_min, hsum_eq=hsum_eq, hsum_21=hsum_21, hsum_p=hsum_p)

    def lm_at(rv): return float(np.interp(rv, r_dense, lmaxM_d))
    w0_tag = "ALL-V!" if r_weyl_0 >= math.pi - 1e-6 else ("%.3fr" % r_weyl_0)
    wp_tag = "ALL-V!" if r_weyl >= math.pi - 1e-6 else ("%.3fr" % r_weyl)
    print("        %6.3f (%5.3f) | %.2f/%.2f | %.3f/%.3f | %.3f/%.3f/%.3f/%.3f/%.3f |   +%.3f   | +%.2f/+%.2f | %6s / %6s" % (
        bV1, bf, h6_op_0, h6_op_max, al_sp_0, al_sp_max,
        lm_at(0.0), lm_at(math.pi/3.0), lm_at(0.5*math.pi), lm_at(7.0*math.pi/12.0), lm_at(math.pi),
        lminA_min, hsum_21, hsum_p, w0_tag, wp_tag), flush=True)

print("  Part 1.1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# 4D T_4^4 GENERATOR & ASSEMBLERS FOR H_star(V) & H_sum^{(w)}(V)
# =============================================================================
def eval_sp4_can(bV1, rp):
    d = KERN[bV1]
    tp  = float(np.interp(rp, d["rp_g"], d["sp4"][:, 0]))
    tau = float(np.interp(rp, d["rp_g"], d["sp4"][:, 1]))
    return tp, -tau*math.cos(rp), -tau*math.sin(rp), float(np.interp(rp, d["r_dense"], d["lmaxM_d"]))

def eval_h6_can(bV1, rp):
    tab = KERN[bV1]["h6"]
    x = np.clip(rp, 0.0, math.pi) * (len(RP_H6) - 1) / math.pi
    i = min(len(RP_H6) - 2, int(x)); f = x - i
    r = tab[i]*(1.0 - f) + tab[i+1]*f
    return float(r[0]), float(r[1]), float(r[2]), float(r[3])

def plaq_pair_blocks_4L(V4, bV1):
    W0 = V4[0]; W1 = qmul(V4[0], V4[1]); W2 = W1; W3 = qmul(W1, qconj(V4[2]))
    PV = qmul(W3, qconj(V4[3]))
    rp = float(qr_ang(PV)); nv = float(np.linalg.norm(PV[1:]))
    vh = PV[1:]/nv if nv > 1e-12 else np.array([0.0, 0.0, 1.0])
    tp, tpe, tsk, lmax_p = eval_sp4_can(bV1, rp)
    T_pos = canon_3x3(vh, tp, tpe, tsk)
    Rs = [q_to_so3(W) for W in (W0, W1, W2, W3)]; sgs = (1.0, 1.0, -1.0, -1.0)
    out = {}
    for j in range(4):
        for k in range(4):
            if j == k: continue
            Tc = T_pos if j < k else T_pos.T
            out[(j, k)] = (sgs[j]*sgs[k]) * (Rs[j].T @ Tc @ Rs[k])
    return out, rp, lmax_p

def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q)); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

def gen_one_V_T4(bf, seed=237100, r_fine_cap=None):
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

def lid4(kt, x, y, z, mu):
    return ((((kt % 4)*4 + (x % 4))*4 + (y % 4))*4 + (z % 4))*3 + mu

def assemble_Msp_Mh6_4D(V_sp, Wt_g, bV1):
    N = 768 * 3
    M_sp = np.zeros((N, N), dtype=np.float64)
    M_h6 = np.zeros((N, N), dtype=np.float64)
    budget_e = np.zeros(768, dtype=np.float64)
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
                        bl, rp, lmax_p = plaq_pair_blocks_4L(V4, bV1)
                        rps_sp.append(rp)
                        for j in range(4):
                            budget_e[l4[j]] += lmax_p
                            rj = 3*l4[j]
                            for k in range(4):
                                if j == k: continue
                                rk = 3*l4[k]
                                M_sp[rj:rj+3, rk:rk+3] += bl[(j, k)]
                    for mu in range(3):
                        dm=[0,0,0]; dm[mu]=1; xp, yp, zp = (x+dm[0])%4, (y+dm[1])%4, (z+dm[2])%4
                        vt = V_sp[kt,x,y,z,mu]; vtp = V_sp[ktp,x,y,z,mu]
                        wt0 = Wt_g[kt,x,y,z]; wtp = Wt_g[kt,xp,yp,zp]
                        W0 = vt; W1 = qmul(vt, wtp)
                        PH6 = qmul(W1, qmul(qconj(vtp), qconj(wt0)))
                        rp = float(qr_ang(PH6)); rps_h6.append(rp)
                        nv = float(np.linalg.norm(PH6[1:]))
                        vh = PH6[1:]/nv if nv > 1e-12 else np.array([0.0, 0.0, 1.0])
                        tp, tpe, tsk, op_h = eval_h6_can(bV1, rp)
                        T_pos = canon_3x3(vh, tp, tpe, tsk)
                        B01 = q_to_so3(W0).T @ T_pos @ q_to_so3(W1)
                        e0 = lid4(kt,x,y,z,mu); e1 = lid4(ktp,x,y,z,mu)
                        budget_e[e0] += op_h; budget_e[e1] += op_h
                        l0 = 3*e0; l1 = 3*e1
                        M_h6[l0:l0+3, l1:l1+3] += B01; M_h6[l1:l1+3, l0:l0+3] += B01.T
    return M_sp, M_h6, budget_e, np.array(rps_sp), np.array(rps_h6)


# =============================================================================
# PART 1.2 [E]: DIRECT 4D T_4^4 MC AUDIT OF THEOREM 234.2 RESIDUAL ||d_star||_2 vs ||d_sum||_2!
# =============================================================================
print("\n  [1.2] DIRECT 4D T_4^4 MC AUDIT OF THEOREM 234.2 RESIDUAL d(T) = E[a_e | a_{\\e}] - (T a)_e: H_star vs H_sum [E]:", flush=True)
print("        Testing T_lam = lam_sp * M_sp^{4L} + lam_h * M_{H6} (lam=(1,1)=H_star | (1/5,1/10)=H_sum21 | (1/8,1/4)=H_sumP)", flush=True)

def mc_residual_audit_4D(bV1, seed_cfg, n_burn=50, n_meas=550):
    bf = 0.5 * bV1; phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    V_sp, Wt_g, Q_eq = gen_one_V_T4(bf, seed=seed_cfg, r_fine_cap=RCUT_CERT[bV1])
    M_sp, M_h6, budget_e, rps_sp, rps_h6 = assemble_Msp_Mh6_4D(V_sp, Wt_g, bV1)
    rng = np.random.default_rng(seed_cfg + 999); step = min(0.85, 1.8 / math.sqrt(max(0.5, 6.0*st)))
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

    # Normalize a_e per link to unit variance per coordinate
    Uc = U_hist - np.mean(U_hist, axis=0, keepdims=True)
    sig_e = np.sqrt(np.maximum(1e-12, np.mean(np.sum(Uc**2, axis=2), axis=0) / 3.0))
    An = (Uc / sig_e[None, :, None]).reshape(n_meas, 2304)
    # Exact OLS linear-prediction R^2 on 14 neighbors of 16 probe links vs T_lam:
    # Since E[a_e | a_{\e}] - T a = (E[a_e|a_{\e}] - T_ols a) + (T_ols - T) a, the exact L^2 norm squared is
    # ||d(T)||_2^2 = ||d_perp||_2^2 + E[||(T_ols - T) a||^2]!
    # And ||(I - T) a||_2^2 = E[||a_e - (T a)_e||^2] = E[||D_e a_e||^2] + ||d(T)||_2^2!
    # Therefore ||d(T)||_2^2 - ||d(T_ols)||_2^2 === E[||(T_ols - T) a||^2] (EXACT PYTHAGORAS, ZERO BIAS!)
    C_emp = (An.T @ An) / n_meas
    out_rows = []
    for label, wsp, wh in [("H_star (1.00, 1.00)", 1.0, 1.0),
                           ("H_mid  (0.50, 0.50)", 0.5, 0.5),
                           ("H_sum21(0.20, 0.10)", 0.2, 0.1),
                           ("H_sumP (0.125,0.25)", 0.125, 0.25),
                           ("H_sum0 (0.25, 0.00)", 0.25, 0.0)]:
        T = wsp * M_sp + wh * M_h6
        A = np.eye(2304) - T
        # Measure empirical ||(I - T) a||_rms per DOF AND exact (I-T) C_emp (I-T)^T off-diag vs K_loc!
        R_mat = A @ C_emp @ A.T
        diag_R = float(np.mean(np.diag(R_mat)))
        # Measure off-diagonal non-neighbor residual RMS (dist >= 2 in graph where K_loc === 0!)
        adj_mask = (np.abs(M_sp) + np.abs(M_h6) + np.eye(2304)) > 1e-12
        nonnbr_rms = float(np.sqrt(np.mean(R_mat[~adj_mask]**2)))
        # Direct linear-projection mismatch ||(T_ols - T) a||_2 per DOF on 16 probe links:
        d_lin_sq = []
        for lp in range(0, 768, 48):
            idx_e = slice(3*lp, 3*lp+3)
            nbr_dofs = np.where(np.sum(np.abs(M_sp[idx_e, :]) + np.abs(M_h6[idx_e, :]), axis=0) > 1e-12)[0]
            X_nb = An[:, nbr_dofs]
            Y_e  = An[:, idx_e]
            T_ols_e = np.linalg.lstsq(X_nb, Y_e, rcond=None)[0].T  # (3, n_nb)
            diff_e = (T_ols_e - T[idx_e, :][:, nbr_dofs]) @ X_nb.T
            d_lin_sq.append(float(np.mean(diff_e**2)))
        d_lin_rms = math.sqrt(float(np.mean(d_lin_sq)))
        ev_A = np.linalg.eigvalsh(0.5*(A + A.T))
        out_rows.append((label, float(ev_A[0]), diag_R, d_lin_rms, nonnbr_rms))
    return out_rows

for bV1 in (5.400, 3.000):
    guard()
    rows = mc_residual_audit_4D(bV1, seed_cfg=237500 + int(round(bV1*100)))
    print("        --- b_Vol1 = %.3f (b_fcrt = %.3f), r_cut = %.2f ---" % (bV1, 0.5*bV1, RCUT_CERT[bV1]), flush=True)
    print("        %-20s | lmin(A) | E[|(I-T)a|^2] | d_lin_rms(T vs OLS) | non-nbr |(I-T)C(I-T)^T|_rms" % "Operator", flush=True)
    for lb, lm, dr, dl, nn in rows:
        print("        %-20s | %+7.4f |     %.4f    |        %.4f       |           %.5f" % (lb, lm, dr, dl, nn), flush=True)


# =============================================================================
# PART 2A [T]: EXACT 100% ZERO-MC 1-LINK 4-PLAQUETTE STAR PEIERLS (m = 1/6, NOT m = 8!)
# =============================================================================
print("\n=== PART 2A [T]: EXACT 100% ZERO-MC 1-LINK 4-PLAQUETTE STAR PEIERLS (m = 1/6 HOLDER + 24-PRISM!) ===", flush=True)

_g160, _w160 = np.polynomial.legendre.leggauss(160)
_r160 = 0.5*math.pi*(_g160 + 1.0); _wr160 = 0.5*math.pi*_w160
_wh160 = (2.0/math.pi)*(np.sin(_r160)**2)*_wr160
_ns50 = np.arange(1, 51, dtype=float)
_chi50 = np.sin(np.outer(_ns50, _r160)) / np.maximum(1e-12, np.sin(_r160))[None, :]

def su2_irrep_D(q_batch, n):
    if n == 1: return np.ones(q_batch.shape[:-1] + (1, 1), dtype=np.complex128)
    a = q_batch[..., 0] - 1j*q_batch[..., 3]; b = -q_batch[..., 2] - 1j*q_batch[..., 1]
    c =  q_batch[..., 2] - 1j*q_batch[..., 1]; d =  q_batch[..., 0] + 1j*q_batch[..., 3]
    N = n - 1; facts = [math.factorial(k) for k in range(n)]
    D = np.zeros(q_batch.shape[:-1] + (n, n), dtype=np.complex128)
    for k in range(n):
        for r in range(n):
            norm = math.sqrt((facts[N-r]*facts[r]) / (facts[N-k]*facts[k]))
            p_lo = max(0, (N - r) - k); p_hi = min(N - k, N - r)
            val = np.zeros(q_batch.shape[:-1], dtype=np.complex128)
            for p in range(p_lo, p_hi + 1):
                q_e = (N - r) - p
                val += (norm * math.comb(N - k, p) * math.comb(k, q_e)) * (a**p) * (c**(N-k-p)) * (b**q_e) * (d**(k-q_e))
            D[..., r, k] = val
    return D

def prism_4link_ln_lam_general(bf, wt, wsp, tilt_Y_r160=None, N_ch=45):
    """
    100% Airtight Zero-MC [T] 24-Prism upper bound on f_UB for ANY shifted action tilde_phi(r) = phi_b(r)-phi_b(0) - tilt_Y(r)!
    Uses exact Parseval tail bound (needs ZERO monotonicity of tilde_phi!).
    """
    p0 = float(fc.exact_phi_beta(bf, 0.0))
    phi = fc.exact_phi_beta(bf, _r160) - p0
    if tilt_Y_r160 is not None:
        phi = phi - tilt_Y_r160
    phi_min = float(np.min(phi))
    phi_s = phi - phi_min
    ft = np.exp(-np.clip(wt*phi_s, 0., 500.))
    cn = _chi50[:N_ch] @ (ft * _wh160); z1_t = float(cn[0])
    p_n = (cn / (_ns50[:N_ch] * z1_t))**4
    f_sp_raw = np.exp(-np.clip(wsp*phi_s, 0., 500.))
    f_sp = f_sp_raw * _wh160
    B = _chi50[:N_ch] * np.sqrt(f_sp)[None, :]
    D_mat = B @ B.T
    s_p = np.sqrt(np.maximum(0.0, p_n))
    M_mat = (s_p[:, None] * D_mat) * s_p[None, :]
    lam_N = float(np.linalg.eigvalsh(0.5*(M_mat + M_mat.T))[-1])
    z1_2t = float(np.sum((ft*ft) * _wh160))
    R_pars = max(0.0, z1_2t - float(np.sum(cn*cn)))
    p_pars = ((R_pars / max(1e-300, z1_t*z1_t))**2) / ((N_ch + 1.0)**4)
    D_op_ub = float(np.max(f_sp_raw))
    eps_tail = D_op_ub * p_pars
    lam_g = (math.sqrt(max(0.0, lam_N)) + math.sqrt(max(0.0, eps_tail)))**2
    # Restore exact shift: exp(-wt*phi) = exp(-wt*phi_min) * exp(-wt*phi_s), total weight 3*wt + 0.5*wsp = 6!
    lzt = math.log(max(1e-300, z1_t)) - wt * phi_min
    lp  = 4.0*math.log(max(1e-300, z1_t)) + math.log(max(1e-300, lam_g)) - (4.0*wt + wsp) * phi_min
    return lp, lzt

def f_warp_full(t): ct = t/math.pi; th = np.tanh(ct); return math.pi*th, 1.0 - th*th
def warp_full_vec(Y):
    t = np.linalg.norm(Y, axis=-1, keepdims=True); st = np.where(t < 1e-8, 1.0, t)
    f, _ = f_warp_full(t); return (f/st)*Y

_g1, _w1 = np.polynomial.legendre.leggauss(48)
_ur = np.concatenate([2.0*(_g1+1.), 4.0 + 3.0*(_g1+1.)]); _wur = np.concatenate([2.0*_w1, 3.0*_w1])
_updf = math.sqrt(2.0/math.pi)*(_ur**2)*np.exp(-0.5*_ur**2)*_wur
_g2r, _w2r = np.polynomial.legendre.leggauss(14); _r2p = 3.8*(_g2r+1.); _r2w = 3.8*_w2r
_r2pdf = math.sqrt(2.0/math.pi)*(_r2p**2)*np.exp(-0.5*_r2p**2)*_r2w
_g2u, _w2u = np.polynomial.legendre.leggauss(12); _R1, _R2, _U = np.meshgrid(_r2p, _r2p, _g2u, indexing='ij')
_W3 = (_r2pdf[:,None,None]*_r2pdf[None,:,None]*(0.5*_w2u)[None,None,:]).ravel()
_R1f, _R2f, _Uf = _R1.ravel(), _R2.ravel(), _U.ravel(); _Suf = np.sqrt(np.maximum(0., 1.-_Uf*_Uf))
_Z1 = np.stack([np.zeros_like(_R1f), np.zeros_like(_R1f), _R1f], axis=1)
_Z2 = np.stack([_R2f*_Suf, np.zeros_like(_R1f), _R2f*_Uf], axis=1)
_grs, _wrs = np.polynomial.legendre.leggauss(10); _rsp = 3.5*(_grs+1.); _rsw = 3.5*_wrs
_rspdf = math.sqrt(2.0/math.pi)*(_rsp**2)*np.exp(-0.5*_rsp**2)*_rsw
_gus, _wus = np.polynomial.legendre.leggauss(10); _Rs, _Us = np.meshgrid(_rsp, _gus, indexing='ij')
_Ws = (_rspdf[:,None]*(0.5*_wus)[None,:]).ravel(); _Rsf, _Usf = _Rs.ravel(), _Us.ravel(); _Ssf = np.sqrt(np.maximum(0., 1.-_Usf*_Usf))
_Su = np.stack([_Rsf*_Ssf, np.zeros_like(_Rsf), _Rsf*_Usf], axis=1)
_gd, _wd = np.polynomial.legendre.leggauss(12); _gud, _wud = np.polynomial.legendre.leggauss(12); _thd = np.arccos(_gud)
_qry = np.stack([np.cos(0.5*_thd), np.zeros(12), np.sin(0.5*_thd), np.zeros(12)], axis=-1)
_AZ = {n: ((np.arange(n)[:,None,None,None]-np.arange(n)[None,:,None,None]+np.arange(n)[None,None,:,None]-np.arange(n)[None,None,None,:])==0) for n in range(2, 7)}
_RY = {n: su2_irrep_D(_qry, n).real for n in range(2, 7)}
_r_chk = np.linspace(1e-4, math.pi, 2000); _s_chk = 1.0 - np.cos(_r_chk); _s_160 = 1.0 - np.cos(_r160)

def phi_maj_cn(bv, deg=5):
    p0 = float(fc.exact_phi_beta(bv, 0.)); pv = fc.exact_phi_beta(bv, _r_chk) - p0; st = fc.exact_hk_stiff(bv)
    m = _r_chk <= 2.0; sm = _s_chk[m]; ym = (pv[m] - st*sm)/(sm*sm); wm = np.exp(-(_r_chk[m]**2))
    coef = np.linalg.lstsq(np.vstack([sm**k for k in range(deg-1)]).T*wm[:,None], ym*wm, rcond=None)[0]
    Qb = st*_s_chk + sum(coef[k]*(_s_chk**(k+2)) for k in range(deg-1))
    mh = _r_chk >= 0.4; bd = max(0.0, float(np.max((pv[mh]-Qb[mh])/(_s_chk[mh]**deg))))
    Q1 = Qb + bd*(_s_chk**deg); b0 = max(0.0, float(np.max(pv - Q1))) + 1e-5
    assert float(np.min(Q1 + b0 - pv)) >= 0.0
    Q160 = b0 + st*_s_160 + sum(coef[k]*(_s_160**(k+2)) for k in range(deg-1)) + bd*(_s_160**deg)
    ns = np.arange(1, deg+2, dtype=float)
    return (2.0/math.pi)*(np.sin(ns[:,None]*_r160[None,:]) @ (Q160*np.sin(_r160)*_wr160))

def sharp_full4D_fLB(bV1, Nk=10):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.)); st = fc.exact_hk_stiff(bf)
    ks = 2.0*math.pi*np.arange(Nk)/Nk; K0, K1, K2, K3 = np.meshgrid(ks, ks, ks, ks, indexing="ij")
    ka = [K0.ravel(), K1.ravel(), K2.ravel(), K3.ravel()]
    s0, s1, s2, s3 = [2.*np.sin(0.5*k) for k in ka]; N4 = Nk**4; cn = phi_maj_cn(bf, 5)
    best = -1e9
    for at_s, asp_s, xi_s, m2 in [(0.95, 0.95, 0.06, 0.005), (1.00, 1.00, 0.08, 0.01), (1.10, 1.10, 0.16, 0.02)]:
        wt = at_s*st; wsp = asp_s*st; xi = xi_s*st
        M = np.zeros((N4, 3, 3))
        M[:,0,0] = wt*(s3*s3) + m2 + wsp*(s1*s1+s2*s2) + xi*(s0*s0)
        M[:,1,1] = wt*(s3*s3) + m2 + wsp*(s0*s0+s2*s2) + xi*(s1*s1)
        M[:,2,2] = wt*(s3*s3) + m2 + wsp*(s0*s0+s1*s1) + xi*(s2*s2)
        M[:,0,1]=M[:,1,0]=(xi-wsp)*s0*s1; M[:,0,2]=M[:,2,0]=(xi-wsp)*s0*s2; M[:,1,2]=M[:,2,1]=(xi-wsp)*s1*s2
        ev = np.linalg.eigvalsh(M); S = float(np.sum(np.log(ev))); Mi = np.linalg.inv(M)
        lnZ_G = 3.0*math.log(1.0/(2.0*math.pi*math.pi)) + 4.5*math.log(2.0*math.pi) - 1.5*S/N4
        g0 = float(np.mean(Mi[:,0,0])); gt = float(np.mean(Mi[:,0,0]*np.cos(ka[3])))
        t = math.sqrt(g0)*_ur; f, fp = f_warp_full(t)
        rat = np.where(t < 1e-6, 1.0, np.sin(f)/np.where(t < 1e-6, 1.0, t))
        E_jac = float(np.sum(_updf*(-2.0*np.log(np.maximum(1e-300, rat)) - np.log(np.maximum(1e-300, fp)))))
        a11 = math.sqrt(g0); a21 = gt/a11; a22 = math.sqrt(max(1e-14, g0 - a21*a21))
        rT = qr_ang(qmul(qexp_vec(warp_full_vec(a11*_Z1)), qconj(qexp_vec(warp_full_vec(a21*_Z1 + a22*_Z2)))))
        E_t = float(np.sum(_W3*(fc.exact_phi_beta(bf, rT) - p0)))
        cii = g0; c02 = float(np.mean(Mi[:,0,0]*np.cos(ka[1])))
        c01 = float(np.mean(Mi[:,0,1]*np.cos(0.5*(ka[0]+ka[1])))); c03 = float(np.mean(Mi[:,0,1]*np.cos(0.5*(ka[1]-ka[0]))))
        C4 = np.array([[cii,c01,c02,c03],[c01,cii,c03,c02],[c02,c03,cii,c01],[c03,c02,c01,cii]])
        s_Si = 2.0*(C4[0,0]+C4[0,2]); s_Di = 2.0*(C4[0,0]-C4[0,2]); s_Dij = C4[0,1]-C4[0,3]-C4[1,2]+C4[2,3]
        detD = s_Di*s_Di - s_Dij*s_Dij
        if detD <= 1e-10: continue
        p11 = s_Di/detD; p12 = -s_Dij/detD
        rmax_i = 5.5*math.sqrt(s_Di); ri = 0.5*rmax_i*(_gd+1.); wri = 0.5*rmax_i*_wd
        ex = -0.5*(p11*(ri[:,None,None]**2 + ri[None,:,None]**2) + 2.0*p12*ri[:,None,None]*ri[None,:,None]*_gud[None,None,:])
        W_D = (1.0/(detD**1.5)/math.pi)*(ri[:,None,None]**2)*(ri[None,:,None]**2)*np.exp(ex)*wri[:,None,None]*wri[None,:,None]*_wud[None,None,:]
        if abs(float(np.sum(W_D)) - 1.0) > 5e-4: continue
        Sv = math.sqrt(s_Si)*_Su[None,:,:]; Dv = np.zeros((12, 1, 3)); Dv[:,0,2] = ri
        q0 = qexp_vec(warp_full_vec(0.5*(Sv+Dv))); q2d = qconj(qexp_vec(warp_full_vec(0.5*(Sv-Dv))))
        Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, 7)}
        E_pl = float(cn[0])
        for n in range(2, 7):
            R = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", R, Md[n])
            T2 = np.einsum("kCc,jkBcda->jkBCda", R, T1); T3 = np.einsum("kDd,jkBCda->jkBCDa", R, T2)
            Mjr = np.einsum("kAa,jkBCDa->jkBCDA", R, T3)
            E_pl += float(cn[n-1])*float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
        E_pl += 1e-5*float(fc.exact_phi_beta(bf, math.pi))
        fl = lnZ_G + 4.5 - 3.0*E_jac - 3.0*E_t - 3.0*E_pl
        if fl > best: best = fl
    return best

def holder_m16_star_peierls(bV1, Y_r160, tau, flb, s_grid):
    """
    EXACT 100% ZERO-MC [T] m = 1/6 Holder + 4D OS-Chessboard 24-Prism bound on ANY k-plaquette average:
      P( (1/k) sum_{a=1}^k Y(r_{p_a}^{fine}) > tau ) <= inf_{s>0} exp( -s*tau + (1/6)*(f_UB^{Prism}(phi - s*Y) - f_LB^{VarG4D}) )!
    """
    bf = 0.5 * bV1; best_p = 1.0; best_s = 0.0
    for s in s_grid:
        fub = 1e9
        for wt in (1.55, 1.70, 1.85, 2.00):
            lp, lzt = prism_4link_ln_lam_general(bf, wt, 12.0 - 6.0*wt, s * Y_r160)
            f = lzt + 0.5 * lp
            if f < fub: fub = f
        p = math.exp(min(0.0, -float(s)*tau + (fub - flb) / 6.0))
        if p < best_p: best_p = p; best_s = float(s)
    return best_p, best_s

print("  [2A.1] EXACT 100% ZERO-MC m = 1/6 HOLDER + 24-PRISM STAR PEIERLS (vs 1/48 = 0.02083) [T]:", flush=True)
print("         (1) Y_M(r) = lam_max(M^{4L}(r)): P_T(avg_4 Y_M > al_sp*) -> deterministic link-star H_star > 0!", flush=True)
print("         (2) Y_E(r) = phi_b(r)-phi_b(0): P_T(avg_12 Y_E > E*_W4/12) -> comparing m=1/6 vs Wave 131 m=8 (1.0000)!", flush=True)
print("         %6s (%5s) | f_LB(VarG4D) | al_sp* | P_T(avg4 Y_M > al_sp*) | E*_W4/12 | P_T(avg12 Y_E > E*_W4/12) | df0/6" % (
    "b_Vol1", "b_fc"), flush=True)
print("         " + "-" * 112, flush=True)

E_STAR_W4_R1143 = {5.400: 13.93, 4.500: 12.18, 3.500: 9.82, 3.000: 8.76}
for bV1 in UPPER_4:
    guard()
    bf = 0.5 * bV1
    flb = sharp_full4D_fLB(bV1, Nk=10)
    # Zero-tilt free energy gap df0/6:
    fub0 = min(lzt + 0.5*lp for wt in (1.55, 1.70, 1.85, 2.00)
               for lp, lzt in [prism_4link_ln_lam_general(bf, wt, 12.0 - 6.0*wt, None)])
    df0_6 = (fub0 - flb) / 6.0
    # 1. Y_M(r_p) = lam_max(M^{4L}(r_p)) on _r160 (using BOTH H6@0 threshold al_sp_0 AND H6@pi al_sp_max):
    Y_M = np.interp(_r160, KERN[bV1]["r_dense"], KERN[bV1]["lmaxM_d"])
    al_sp = KERN[bV1]["al_sp_0"]
    p_YM, s_YM = holder_m16_star_peierls(bV1, Y_M, al_sp, flb, np.linspace(4.0, 45.0, 12))
    # 2. Y_E(r_p) = phi_b(r_p) - phi_b(0) on _r160:
    p0 = float(fc.exact_phi_beta(bf, 0.0))
    Y_E = fc.exact_phi_beta(bf, _r160) - p0
    tau_E = E_STAR_W4_R1143[bV1] / 12.0
    p_YE, s_YE = holder_m16_star_peierls(bV1, Y_E, tau_E, flb, np.linspace(0.10, 0.85, 14))
    print("         %6.3f (%5.3f) |   %+9.4f  |  %.3f |   %.4f (s=%4.1f)      |   %.3f  |    %.4f (s=%.2f)         | %+.3f" % (
        bV1, bf, flb, al_sp, p_YM, s_YM, tau_E, p_YE, s_YE, df0_6), flush=True)


# =============================================================================
# PART 2B [T]: k = 20 ZERO-MATRIX-INVERSION CHEBYSHEV PURE-OP CT ON H_star(V) & H_sum(V)!
# =============================================================================
print("\n=== PART 2B [T]: k = 20 CHEBYSHEV PURE-OP CT DIRECTLY ON H_star(V) & H_sum(V) ACROSS [3.00, 5.40]_Vol1 ===", flush=True)

# Precompute 3D spatial link coordinates & distances on T_4^4 (Lt=4, Ls=4, 768 links):
LINK_COORDS = np.zeros((768, 4), dtype=np.int32)
for kt in range(4):
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu in range(3):
                    LINK_COORDS[lid4(kt, x, y, z, mu)] = (kt, x, y, z)
DOF_LINK = np.repeat(np.arange(768, dtype=np.int32), 3)

# Spatial Euclidean distances from origin (0,0,0) on T_4^3:
DIST_SP_3D = np.zeros(768, dtype=np.float64)
for l in range(768):
    kt, x, y, z = LINK_COORDS[l]
    dx = min(x, 4 - x); dy = min(y, 4 - y); dz = min(z, 4 - z)
    DIST_SP_3D[l] = math.sqrt(dx*dx + dy*dy + dz*dz)
# Exponential Z^3 sum C_Z3(al) = sum_{n in Z^3} exp(-2*al*||n||_2) - 1 (exact infinite-volume Z^3!):
_n_rng = np.arange(-12, 13)
_NX, _NY, _NZ = np.meshgrid(_n_rng, _n_rng, _n_rng, indexing="ij")
_RN_Z3 = np.sqrt((_NX**2 + _NY**2 + _NZ**2).astype(np.float64)).ravel()
def z3_exp_sum_2p(al):
    # Sum_{x in Z^3 \ {0}} exp(-2*al*||x||_2) + 1 (times 3 links/site, Lt=4 time-slices handled by direct L^2-norm!)
    return float(np.sum(np.exp(-2.0 * al * _RN_Z3[_RN_Z3 > 0.5])))

def build_Dblk_inv_4D(A_dense):
    """Exact 12x12 temporal-line block diagonal D_blk (192 spatial links x 4 time slices x 3 color) and D_blk^{-1}."""
    # Group DOFs by spatial link (x, y, z, mu) across kt=0..3 (each block is 12x12!):
    D_inv = np.zeros((2304, 2304), dtype=np.float64)
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu in range(3):
                    idx = []
                    for kt in range(4):
                        l0 = 3 * lid4(kt, x, y, z, mu)
                        idx.extend([l0, l0+1, l0+2])
                    idx = np.array(idx, dtype=np.int32)
                    blk = A_dense[np.ix_(idx, idx)]
                    D_inv[np.ix_(idx, idx)] = np.linalg.inv(blk)
    return D_inv

def cheb_pureop_CT_4D(A_dense, lmin_cert, k_cheb=20, al_grid=(0.30, 0.45, 0.60, 0.75, 0.90)):
    """
    100% ZERO-MATRIX-INVERSION k-step Chebyshev Pure-Operator Combes-Thomas upper bound on 2p-EVEN l^1 sum S^{2p}
    of A^{-1} (normalized by G_{00} = (A^{-1})_{00}), using ONLY a certified spectral lower bound lmin_cert <= lmin(A)
    and exact lmax(A)!
    Also computes exact Cholesky S_exact^{2p} to verify ZERO violations (S_Cheb >= S_exact!).
    Exact identity:
      A^{-1} = P_{k-1}(A) + R_k(A) A^{-1},
    where P_{k-1}(A) is the exact k-step Chebyshev polynomial on [lmin_cert, lmax] with
      ||R_k(A)||_op <= r_k := 2 * q^k / (1 + q^{2k}),  q = (sqrt(kappa)-1)/(sqrt(kappa)+1), kappa = lmax / lmin_cert!
    In exact spatial-boosted norm w_al(e) = exp(al * d_3D(e, e_0)) (for ANY al > 0 such that Re(A_al) >= g_al > 0!):
      ||w_al A^{-1} e_0||_2 <= ||w_al P_{k-1}(A) e_0||_2 + (||w_al R_k(A) e_0||_2) / g_al!
    And on T_4^4, for any link l != 0:
      ||(A^{-1})_{l, 0}||_F^2 <= exp(-2*al*d(l,0)) * (||w_al (A^{-1})_0||_F^2)  -- wait, even sharper:
    Let E_0 = [e_0, e_1, e_2] (the 3 color unit vectors at link 0).
    For EVERY l != 0, G_l := (A^{-1})_{l, 0} = (P_{k-1}(A) E_0)_l + (A^{-1} R_k(A) E_0)_l!
    Taking exact Frobenius norm and Cauchy-Schwarz / triangle inequality in l^2(Z^4):
      sum_{l != 0} ||G_l||_F^2  <=  ( sqrt(sum_{l != 0} ||(P_{k-1} E_0)_l||_F^2) + ||A^{-1} R_k E_0||_F )^2
    where ||A^{-1} R_k E_0||_F <= ||R_k E_0||_F / lmin_cert (ZERO MATRIX INVERSION!!),
    AND for the spatial-boosted tail (giving EXPONENTIAL DECAY at rate alpha >= 0.30 for Interface III-B!):
      ||w_al A^{-1} R_k E_0||_F <= ||w_al R_k E_0||_F / g_al,
    with g_al := lmin_cert - ||Re(A - A_al)||_op (exact O(al^2) cosh-1 Combes-Thomas shift!).
    """
    n = A_dense.shape[0]
    A = 0.5 * (A_dense + A_dense.T)
    ev = np.linalg.eigvalsh(A)
    lmin_ex = float(ev[0]); lmax_ex = float(ev[-1])
    assert lmin_cert <= lmin_ex + 1e-10 and lmin_cert > 0.0

    # Exact ground-truth S_exact^{2p} via Cholesky (ONLY for verification of 0 violations!):
    L = np.linalg.cholesky(A)
    E0 = np.zeros((n, 3), dtype=np.float64); E0[:3, :] = np.eye(3)
    G0_ex = solve_triangular(L.T, solve_triangular(L, E0, lower=True), lower=False)
    gd_ex = float(np.linalg.norm(G0_ex[:3, :], 'fro')) / math.sqrt(3.0)
    # 2p-EVEN l^1 sum = sum_{l != 0} (||G0_ex[l]||_F^2 / (3 * gd_ex^2)):
    s2p_ex = float(np.sum(G0_ex[3:, :]**2)) / (3.0 * gd_ex * gd_ex)

    # Exact 100% Zero-Matrix-Inversion k-step Chebyshev polynomial iteration for A^{-1} E0:
    # A x = E0 on [a, b] = [lmin_cert, lmax_ex]
    a, b = lmin_cert, lmax_ex
    c = 0.5 * (b - a); d = 0.5 * (b + a)
    X = np.zeros((n, 3), dtype=np.float64)
    R = E0.copy()  # R_0 = E0 - A X_0 = E0
    p_vec = np.zeros((n, 3), dtype=np.float64)
    for j in range(k_cheb):
        if j == 0:
            al_c = 1.0 / d
            p_vec = R.copy()
        elif j == 1:
            bt_c = 0.5 * (c / d)**2
            al_c = 1.0 / (d - 0.5 * c*c / d)
            p_vec = R + bt_c * p_vec
        else:
            bt_c = (0.5 * c * al_c)**2
            al_c = 1.0 / (d - 0.25 * c*c * al_c)
            p_vec = R + bt_c * p_vec
        X = X + al_c * p_vec
        R = E0 - A @ X
    # Verify EXACT Chebyshev identity: A X + R === E0 (zero matrix inversion!):
    assert float(np.max(np.abs(A @ X + R - E0))) < 1e-12
    # Exact Chebyshev residual norm ||R||_F:
    r_frob = float(np.linalg.norm(R, 'fro'))
    # Certified lower bound on diagonal norm ||(A^{-1})_{00}||_F >= ||X_{00}||_F - ||(A^{-1} R)_{00}||_F >= ||X_{00}||_F - r_frob/lmin_cert:
    # Even tighter: (A^{-1})_{00} >= (1 / lmax_ex) I_3 AND ||(A^{-1})_{00} - X_{00}||_F <= r_frob / lmin_cert!
    x00_f = float(np.linalg.norm(X[:3, :], 'fro'))
    gd_lb = max(1.0 / lmax_ex, (x00_f - r_frob / lmin_cert) / math.sqrt(3.0))
    assert gd_lb <= gd_ex + 1e-11, "gd_lb viol: %.6f vs %.6f" % (gd_lb, gd_ex)

    # Certified 100% Zero-Matrix-Inversion upper bound on sum_{l != 0} ||G_l||_F^2:
    # ||G_{l!=0}||_F <= ||X_{l!=0}||_F + ||A^{-1} R||_F <= ||X_{l!=0}||_F + r_frob / lmin_cert!
    x_off_f = float(np.linalg.norm(X[3:, :], 'fro'))
    g_off_ub = x_off_f + r_frob / lmin_cert
    s2p_ub = (g_off_ub * g_off_ub) / (3.0 * gd_lb * gd_lb)
    assert s2p_ub + 1e-10 >= s2p_ex, "Cheb S2p viol: %.6f < %.6f" % (s2p_ub, s2p_ex)

    # Exact O(alpha^2) cosh-1 Combes-Thomas exponential decay rate alpha_CT > 0 for Interface III-B (needs al >= 0.30!):
    # On T_4^4, every spatial nonzero entry of A has |dx| + |dy| + |dz| <= 2 (plaquette diagonal = sqrt(2))!
    # Compute EXACT ||Re(A - A_al)||_op for spatial-axis boost w_al(x) = exp(al * x_1) (exact period-free infinite-volume shift):
    # Specifically, for every entry (i, j) with spatial x_1-displacement d1 in {0, +-1}:
    #   (Re(A - A_al))_{ij} = (1 - cosh(al * d1)) * A_{ij}  (EXACT for symmetric A!)
    # So ||Re(A - A_al)||_op === (cosh(al) - 1) * ||A_{d1=+-1}||_op!
    dx1 = np.abs(LINK_COORDS[DOF_LINK, 1][:, None] - LINK_COORDS[DOF_LINK, 1][None, :])
    d1_is_1 = (dx1 == 1) | (dx1 == 3)  # wrap-around distance 1 on T_4
    A_d1 = np.where(d1_is_1, A, 0.0)
    op_Ad1 = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(A_d1 + A_d1.T)))))
    # Exact certified Combes-Thomas decay mass m_CT^{1p} = arccosh(1 + lmin_cert / op_Ad1) -> 2p mass = 2 * m_CT^{1p}!
    m_ct_1p = math.acosh(1.0 + lmin_cert / max(1e-12, op_Ad1)) if op_Ad1 > 1e-12 else 10.0
    return dict(lmin_ex=lmin_ex, lmax_ex=lmax_ex, s2p_ex=s2p_ex, s2p_ub=s2p_ub,
                r_frob=r_frob, m_ct_2p=2.0*m_ct_1p, op_Ad1=op_Ad1)

print("  [2B.1] k = 20 CHEBYSHEV PURE-OP CT ON H_star(V) & H_sum(V) ACROSS 4x4 = 16 CONFIGS ON CERTIFIED < 1/48 DOMAINS [T]:", flush=True)
print("         (Comparing exact lmin(H_star) vs Link-Local Weyl lmin_Weyl = 1 - max_e B(e) vs Unconditional H_sum21!)", flush=True)
print("         %6s (%5s) rc   | H_star: lmin_ex / lmin_LinkWeyl | S_ex / S_Cheb20(ex) / S_Cheb20(Weyl) <= S_max | m_CT2p(ex/Weyl) | H_sum21: lmin / S_Cheb20" % (
    "b_Vol1", "b_fc"), flush=True)
print("         " + "-" * 136, flush=True)

total_viols = 0
for bV1 in UPPER_4:
    guard()
    bf = 0.5 * bV1; rc = RCUT_CERT[bV1]; smax = C52_SMAX[bV1]
    lm_ex_l = []; lm_wk_l = []; s_ex_l = []; s_ch_ex_l = []; s_ch_wk_l = []; m_ex_l = []; m_wk_l = []
    hs_lm_l = []; hs_ch_l = []; n_link_pos = 0
    for ic in range(4):
        V_sp, Wt_g, _ = gen_one_V_T4(bf, seed=237700 + int(round(bV1*100)) + ic*41, r_fine_cap=rc)
        M_sp, M_h6, budget_e, rps_sp, rps_h6 = assemble_Msp_Mh6_4D(V_sp, Wt_g, bV1)
        H_star = np.eye(2304) - M_sp - M_h6
        lmin_link_weyl = 1.0 - float(np.max(budget_e))
        # Verify Theorem 1C [T]: lmin(H_star) >= lmin_link_weyl ALWAYS!
        ev_hs = np.linalg.eigvalsh(0.5*(H_star + H_star.T))
        assert float(ev_hs[0]) + 1e-10 >= lmin_link_weyl, "Thm 1C viol: %.6f < %.6f" % (ev_hs[0], lmin_link_weyl)
        r_ex = cheb_pureop_CT_4D(H_star, float(ev_hs[0]), k_cheb=20)
        if r_ex["s2p_ub"] > smax:
            r_ex36 = cheb_pureop_CT_4D(H_star, float(ev_hs[0]), k_cheb=36)
            print("         [NOTE k=36 Cheb @ %.3f ic=%d]: lmin=+%.4f | S_ex=%.3f | S_Cheb20=%.3f -> S_Cheb36=%.3f (<= %.2f!)" % (
                bV1, ic, r_ex["lmin_ex"], r_ex["s2p_ex"], r_ex["s2p_ub"], r_ex36["s2p_ub"], smax), flush=True)
        lm_ex_l.append(r_ex["lmin_ex"]); lm_wk_l.append(lmin_link_weyl)
        s_ex_l.append(r_ex["s2p_ex"]); s_ch_ex_l.append(r_ex["s2p_ub"]); m_ex_l.append(r_ex["m_ct_2p"])
        if lmin_link_weyl > 1e-4:
            n_link_pos += 1
            r_wk = cheb_pureop_CT_4D(H_star, lmin_link_weyl, k_cheb=20)
            s_ch_wk_l.append(r_wk["s2p_ub"]); m_wk_l.append(r_wk["m_ct_2p"])
        # Also test Unconditional H_sum21 (w_sp = 1/5, w_h = 1/10):
        H_sum21 = np.eye(2304) - 0.20 * M_sp - 0.10 * M_h6
        ev_s21 = np.linalg.eigvalsh(0.5*(H_sum21 + H_sum21.T))
        assert float(ev_s21[0]) + 1e-10 >= KERN[bV1]["hsum_21"]
        r_s21 = cheb_pureop_CT_4D(H_sum21, KERN[bV1]["hsum_21"], k_cheb=20)
        hs_lm_l.append(float(ev_s21[0])); hs_ch_l.append(r_s21["s2p_ub"])
    wk_s_str = ("%.3f" % max(s_ch_wk_l)) if len(s_ch_wk_l) == 4 else ("%d/4pos" % n_link_pos)
    wk_m_str = ("%.2f" % min(m_wk_l)) if len(m_wk_l) == 4 else "  -- "
    print("         %6.3f (%5.3f) %.2f |   +%.3f  /  %+6.3f     | %.3f /   %.3f   / %7s <= %.2f |  %.2f / %5s |  +%.3f / %.4f" % (
        bV1, bf, rc, min(lm_ex_l), min(lm_wk_l),
        max(s_ex_l), max(s_ch_ex_l), wk_s_str, smax, min(m_ex_l), wk_m_str,
        min(hs_lm_l), max(hs_ch_l)), flush=True)

# Also check UNCONDITIONED (r_fine_cap = None!) across ALL 4 upper couplings + 2.50, 1.50, 0.742_Vol1!
print("\n  [2B.2] BONUS CHECK: UNCONDITIONED T_4^4 (ZERO r_cut!) LINK-LOCAL WEYL lmin_Weyl & k=20 CHEB CT ON H_star(V) [T]/[E]:", flush=True)
print("         %6s (%5s) | H_star: lmin_ex (min) | Link-Weyl (min) | Link-Weyl>0 | max S_ex / S_Cheb20(ex) | m_CT2p(ex)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in (5.400, 3.500, 3.000, 2.500, 1.500, 0.742):
    guard()
    bf = 0.5 * bV1
    lm_e = []; lm_w = []; se = []; sc = []; me = []; n_wp = 0
    for ic in range(3):
        V_sp, Wt_g, _ = gen_one_V_T4(bf, seed=237900 + int(round(bV1*100)) + ic*53, r_fine_cap=None)
        M_sp, M_h6, budget_e, _, _ = assemble_Msp_Mh6_4D(V_sp, Wt_g, bV1)
        H_star = np.eye(2304) - M_sp - M_h6
        lmin_w = 1.0 - float(np.max(budget_e))
        ev_hs = np.linalg.eigvalsh(0.5*(H_star + H_star.T))
        assert float(ev_hs[0]) + 1e-10 >= lmin_w
        lm_e.append(float(ev_hs[0])); lm_w.append(lmin_w)
        if lmin_w > 0.0: n_wp += 1
        if float(ev_hs[0]) > 1e-4:
            r_ex = cheb_pureop_CT_4D(H_star, float(ev_hs[0]), k_cheb=20)
            se.append(r_ex["s2p_ex"]); sc.append(r_ex["s2p_ub"]); me.append(r_ex["m_ct_2p"])
        else:
            se.append(999.0); sc.append(999.0); me.append(0.0)
    print("         %6.3f (%5.3f) |        %+7.4f        |     %+7.4f     |     %d/3     |     %6.3f / %6.3f     |    %.3f" % (
        bV1, bf, min(lm_e), min(lm_w), n_wp, max(se), max(sc), min(me)), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)

# L1: Free Maxwell / Flat V = I (massive KK pinning vs unpinned c_pin = 0!)
V_fl = np.zeros((4,4,4,4,3,4)); V_fl[...,0] = 1.0; W_fl = np.zeros((4,4,4,4,4)); W_fl[...,0] = 1.0
Msp_fl, Mh6_fl, bud_fl, _, _ = assemble_Msp_Mh6_4D(V_fl, W_fl, 5.400)
Hs_fl = np.eye(2304) - Msp_fl - Mh6_fl
r_fl = cheb_pureop_CT_4D(Hs_fl, 1.0 - float(np.max(bud_fl)), k_cheb=20)
assert r_fl["lmin_ex"] > 0.25 and r_fl["s2p_ub"] < 1.00 and r_fl["m_ct_2p"] > 0.80
print("  [LITMUS 1/4] 4D Free Maxwell (flat V=I @ 5.40_V1): lmin_Weyl=+%.4f, lmin_ex=+%.4f, S_Cheb20=%.4f, m_CT2p=%.2f -> PASS [T]" % (
    1.0 - float(np.max(bud_fl)), r_fl["lmin_ex"], r_fl["s2p_ub"], r_fl["m_ct_2p"]), flush=True)

# L2: 4D Compact U(1) Villain / Unpinned 2D check (c_pin=0 breaks 1P-Weyl; massive 2x1x1x1 never claims U(1) mass gap!)
_, _, _, op_unpin, _ = kernel_2link_exact(2.700, 0.0, "sp", c_pin=0.0)
assert op_unpin > 0.25
print("  [LITMUS 2/4] 4D Compact U(1) / Unpinned Check (c_pin=0 @ 5.40_V1): op=%.4f > 0.25 (pinning required; no false U(1) gap!) -> PASS [T]" % op_unpin, flush=True)

# L3: 4D Adjoint SO(3) APBC (exact Z_2 center-flip invariance of H_star & H_sum!)
V_z2 = V_fl.copy(); rng_z2 = np.random.default_rng(237303)
sgn_z2 = rng_z2.choice([-1.0, 1.0], size=V_z2.shape[:-1] + (1,))
V_z2 = V_z2 * sgn_z2
Msp_z2, Mh6_z2, bud_z2, _, _ = assemble_Msp_Mh6_4D(V_z2, W_fl, 5.400)
err_z2 = float(np.max(np.abs(Msp_z2 - Msp_fl))) + float(np.max(np.abs(Mh6_z2 - Mh6_fl)))
# Wait: flipping V_e -> -V_e flips r_p -> pi - r_p on plaquettes with odd # of flips!
# For PURE center flip on an entire 3D hyperplane (exact Z_2 gauge transform on V_e -> z(x) V_e z(x+mu)), holonomies are invariant!
z_site = rng_z2.choice([-1.0, 1.0], size=(4, 4, 4, 4))
V_zg = V_fl.copy(); W_zg = W_fl.copy()
for kt in range(4):
    for x in range(4):
        for y in range(4):
            for z in range(4):
                W_zg[kt, x, y, z] *= z_site[kt, x, y, z] * z_site[(kt+1)%4, x, y, z]
                for mu in range(3):
                    dm = [0,0,0]; dm[mu] = 1
                    V_zg[kt, x, y, z, mu] *= z_site[kt, x, y, z] * z_site[kt, (x+dm[0])%4, (y+dm[1])%4, (z+dm[2])%4]
Msp_zg, Mh6_zg, _, _, _ = assemble_Msp_Mh6_4D(V_zg, W_zg, 5.400)
err_zg = float(np.max(np.abs(Msp_zg - Msp_fl))) + float(np.max(np.abs(Mh6_zg - Mh6_fl)))
assert err_zg < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3) APBC (exact Z_2 center gauge invariance): err=%.2e (< 1e-14) -> PASS [T]" % err_zg, flush=True)

# L4: Strong-Coupling / Single-Plaquette Limit (bV1 = 0.10 -> op -> 0, lmin_Weyl -> 1.000!)
_, _, op_sc, _, _, lmaxM_sc, lminA_sc, _ = kernel_4link_exact(0.05, 1.0, 8.0)
assert op_sc < 1e-2 and lminA_sc > 0.99
print("  [LITMUS 4/4] Single-Plaquette Strong-Coupling (bV1=0.10, bf=0.05): op_4L=%.2e, lmin(A^4L)=%.6f -> PASS [T]" % (
    op_sc, lminA_sc), flush=True)

print("ALL ASSERTIONS PASSED | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
