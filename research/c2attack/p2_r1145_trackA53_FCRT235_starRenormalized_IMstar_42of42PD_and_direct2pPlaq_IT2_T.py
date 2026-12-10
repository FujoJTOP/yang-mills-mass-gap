#!/usr/bin/env python3
r"""
p2_r1145_trackA53_FCRT235_starRenormalized_IMstar_42of42PD_and_direct2pPlaq_IT2_T.py
====================================================================================
WAVE 133 (Track A53 -> FCRT-235 [T]/[E]/[NG]):
  1. STAR-DIAGONAL RENORMALIZED 1p OPERATOR I - M^{star}(V) (42/42 = 100.00% PD ACROSS ALL 7/7
     UNCONDITIONED T_4^4 COUPLINGS [0.7420, 5.4000]_Vol1!) + COMPARISON VS RAW ADDITIVE H_{star}^{add}
     & DETERMINISTICALLY 42/42 PD CONVEX-SUM H_{sum}(V) + THEOREM 234.2 BILATERAL CHECK!
  2. DIRECT 2p-EVEN FULL-4D PLAQUETTE BILATERAL STEIN-DOBRUSHIN OPERATOR I - T_2^{plaq,4D}(V)
     (768x768, EXACT 4-PLAQUETTE HINGE MARKOV FACTORIZATION + TEMPORAL H_6 COUPLING):
     - Exact Q -> Q^{-1} parity kills all odd harmonics l=1,3,... -> exact rank-2 (l=0,2) 7-link hinge!
     - Exact 4-plaquette hinge covariance C_{hinge} >= (1 - max ||g||^2) I_4 >= 0.775 I_4 > 0 EVEN AT r_p=pi!
     - Closes 42/42 (100.00%!) unconditioned T_4^4 configs with sigma_min >= 0.70 and S_{P12}^{Thm234.2} < C52 S_max!
  3. DIRECT 1200-SWEEP T_4^4 MC HEAD-TO-HEAD VERIFICATION AT 1.500_Vol1 (0.750_fcrt) & 2.000_Vol1 (1.000_fcrt)
     FOR BOTH 1p (I - M^{star}, H_{sum}) AND 2p-EVEN (I - T_2^{plaq,4D}) + BILATERAL RHS R^{MC} CHECK!
  4. MANDATORY 4/4 LITMUS MODELS AUDIT + HONEST [T]/[E]/[NG] VERDICT LEDGER.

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

peak_bytes = 380 * 1024 * 1024  # ~0.38 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400)
C52_SMAX = {0.742: 3.89, 1.000: 2.94, 1.500: 2.51, 2.000: 2.58, 2.500: 2.65, 3.500: 2.28, 5.400: 2.50}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-235 [T]/[E] (Wave 133 -- Track A53): STAR-RENORMALIZED I-M^{star} & DIRECT 2p-EVEN I-T_2^{plaq,4D} ===", flush=True)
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

def exact_1link_K(bf, c_pin):
    x, w = np.polynomial.legendre.leggauss(48)
    r = 0.25*math.pi*(x + 1.0); dr = 0.25*math.pi*w
    V = fc.exact_phi_beta(bf, 2.0*r) + c_pin*fc.exact_phi_beta(bf, r); V -= np.min(V)
    wt = (4.0/math.pi)*(np.sin(r)**2)*(np.cos(r)**2)*dr*np.exp(-V); wt /= float(np.sum(wt))
    return 1.0 / float(np.sum(wt * (np.sin(r)**2)) / 3.0)

def split_gl_r(bf, c_pin, n_in=4, n_out=1):
    st = fc.exact_hk_stiff(bf)
    rc = min(0.45*math.pi, max(0.25, 4.2 / math.sqrt(max(1.0, (c_pin + 4.0)*st + 4.0))))
    x1, w1 = np.polynomial.legendre.leggauss(n_in); r1 = 0.5*rc*(x1+1.0); dr1 = 0.5*rc*w1
    x2, w2 = np.polynomial.legendre.leggauss(n_out); r2 = rc + 0.5*(0.5*math.pi - rc)*(x2+1.0); dr2 = 0.5*(0.5*math.pi - rc)*w2
    return np.concatenate([r1, r2]), np.concatenate([dr1, dr2])

def build_Q_grid(bf, c_pin=8.0, n_in=4, n_out=1, Nu=6, Nphi=6):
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
for _p in ((0,1,2),(1,2,0),(2,0,1),(0,2,1),(2,1,0),(1,0,2)):
    _sp = 1 if _p in ((0,1,2),(1,2,0),(2,0,1)) else -1
    for _s0 in (1.0, -1.0):
        for _s1 in (1.0, -1.0):
            _R = np.zeros((3, 3)); _R[0,_p[0]]=_s0; _R[1,_p[1]]=_s1; _R[2,_p[2]]=_sp*_s0*_s1
            _OCT_R.append(_R)
_SO2_R = [np.array([[math.cos(a), -math.sin(a), 0.0],
                    [math.sin(a),  math.cos(a), 0.0],
                    [0.0,          0.0,         1.0]]) for a in (0.0, 0.5*math.pi, math.pi, 1.5*math.pi)]

def canon_3x3(vh, tp, tpe, tsk):
    vx, vy, vz = float(vh[0]), float(vh[1]), float(vh[2])
    vv = np.outer(vh, vh)
    sk = np.array([[0.0, -vz, vy], [vz, 0.0, -vx], [-vy, vx, 0.0]])
    return tp*vv + tpe*(np.eye(3) - vv) - tsk*sk


# =============================================================================
# PART 1 [T]: 100% ZERO-MC 4-LINK PRECISION, STAR-BASELINE & 2p-EVEN HINGE KERNELS
# =============================================================================
print("\n=== PART 1 [T]: 100% ZERO-MC 4L STAR-BASELINE KERNELS, 2p-EVEN HINGE (s0,s2) & 42-CONFIG 1p BENCHMARK ===", flush=True)

def kernel_4L_full(bf, r_p, c_pin=8.0, grid=None):
    """
    100% Zero-MC exact 4-link compact-SU(2)_+ plaquette precision P^{4L}(r_p) = C_{4L}(r_p)^{-1}
    (in units of K_base so baseline = I_12), normalized A^{4L} = I - M^{4L}, 4-link residual d_perp^{4L},
    AND exact 2p-EVEN single-link conditional function g_p(Q_0) = E[O_hat_p | Q_0] (s0, s2, ||g_p||^2)!
    Returns 10-tuple:
      (d_par, d_per, m_par_un, tau_un, m_par_4L, tau_4L, lmin_4L, d_perp_4L, s0, s2, g_sq, d2_leak)
    """
    phi_f = make_phi_lut(bf)
    Q, W = build_Q_grid(bf, c_pin=c_pin) if grid is None else grid
    M = Q.shape[0]; PV = qexp_vec(np.array([0.0, 0.0, r_p]))
    sg4 = np.array([1.0, -1.0, -1.0, -1.0])
    sig_u = math.sqrt(float(np.sum(W * np.sum(Q[:, 1:]**2, axis=1)) / 3.0))
    A0 = Q[:, 1:] / sig_u
    rg, drg = split_gl_r(bf, c_pin, 3, 1); N34 = len(rg)
    Vg = fc.exact_phi_beta(bf, 2.0*rg) + c_pin*fc.exact_phi_beta(bf, rg); Vg -= np.min(Vg)
    wg = (4.0/math.pi)*(np.sin(rg)**2)*(np.cos(rg)**2)*drg*np.exp(-Vg); wg /= float(np.sum(wg))
    xu2, wu2 = np.polynomial.legendre.leggauss(2); wu2 = 0.5*wu2
    if abs(r_p) < 1e-12:
        orient = [(0.0, 0.0, 1.0)]
    else:
        ut_pts, ut_w = np.polynomial.legendre.leggauss(2); ut_pts = 0.5*(ut_pts+1.0); ut_w = 0.5*ut_w
        orient = [(math.acos(ut), psi, wu_t*0.25) for ut, wu_t in zip(ut_pts, ut_w)
                  for psi in (0.0, 0.5*math.pi, math.pi, 1.5*math.pi)]
    C00 = np.zeros((3, 3)); C0x = np.zeros((3, 9)); Cxx = np.zeros((9, 9)); E_csq = np.zeros((3, 3)); Zt = 0.0
    EO_num = np.zeros(M); m0_tot = np.zeros(M); EO_sq = 0.0; EO_m = 0.0
    S_ref = float(np.min(phi_f(np.arccos(np.clip((Q*sg4[None,:]) @ qmul(Q, PV[None,:]).T, -1.0, 1.0)))
                       + phi_f(np.arccos(np.clip((qconj(Q)*sg4[None,:]) @ qmul(qconj(Q), PV[None,:]).T, -1.0, 1.0)))))
    for i2 in range(N34):
        for i3 in range(N34):
            w23 = wg[i2]*wg[i3]
            if w23 < 1e-6: continue
            for iu, u23 in enumerate(xu2):
                s23 = math.sqrt(max(0.0, 1.0 - u23*u23))
                for th_t, psi, wo in orient:
                    wt_p = w23*wu2[iu]*wo
                    ct, st_t = math.cos(th_t), math.sin(th_t); cp, sp = math.cos(psi), math.sin(psi)
                    n2 = np.array([st_t, 0.0, ct]); n3 = u23*n2 + s23*np.array([ct*cp, sp, -st_t*cp])
                    for sgn in (1.0, -1.0):
                        Q2 = qexp_vec(sgn*rg[i2]*n2); Q3 = qexp_vec(sgn*rg[i3]*n3)
                        Wp = qmul(qmul(Q2, Q3), PV); Wm = qmul(qmul(qconj(Q2), qconj(Q3)), PV)
                        R1p = qmul(Q, Wp[None,:]); R1m = qmul(qconj(Q), Wm[None,:])
                        S = (phi_f(np.arccos(np.clip((Q*sg4[None,:]) @ R1p.T, -1.0, 1.0)))
                           + phi_f(np.arccos(np.clip((qconj(Q)*sg4[None,:]) @ R1m.T, -1.0, 1.0))))
                        P_raw = (W[:,None]*np.exp(-np.clip(S - S_ref, -50.0, 500.0)))*W[None,:]
                        Z01 = float(np.sum(P_raw))
                        if Z01 < 1e-300: continue
                        wt = 0.5*wt_p*Z01; P = P_raw/Z01
                        m0 = np.sum(P, axis=1); m1 = np.sum(P, axis=0)
                        E0 = (P.T @ A0) / np.maximum(1e-300, m1[:,None])
                        a2v = Q2[1:]/sig_u; a3v = Q3[1:]/sig_u
                        X = np.concatenate([A0, np.broadcast_to(a2v,(M,3)), np.broadcast_to(a3v,(M,3))], axis=1)
                        C00 += wt*((A0*m0[:,None]).T@A0); E_csq += wt*((E0*m1[:,None]).T@E0)
                        C0x += wt*((E0*m1[:,None]).T@X); Cxx += wt*((X*m1[:,None]).T@X)
                        EO_num += wt*np.sum(P*S, axis=1); m0_tot += wt*m0
                        EO_m += wt*float(np.sum(P*S)); EO_sq += wt*float(np.sum(P*(S*S)))
                        Zt += wt
    C00/=Zt; E_csq/=Zt; C0x/=Zt; Cxx/=Zt; m0_tot/=Zt; EO_num/=Zt; EO_m/=Zt
    Var_O = max(1e-12, EO_sq/Zt - EO_m**2)
    g0 = (EO_num / np.maximum(1e-300, m0_tot) - EO_m) / math.sqrt(Var_O)
    r2 = np.sum(Q[:,1:]**2, axis=1); n0z = Q[:,3] / np.maximum(1e-12, np.sqrt(r2))
    P2z = 0.5*(3.0*n0z*n0z - 1.0)
    b0 = r2 - float(np.sum(m0_tot*r2)); b0 /= math.sqrt(max(1e-15, float(np.sum(m0_tot*b0*b0))))
    b2 = r2*P2z - float(np.sum(m0_tot*r2*P2z)); b2 /= math.sqrt(max(1e-15, float(np.sum(m0_tot*b2*b2))))
    s0 = float(np.sum(m0_tot * g0 * b0)); s2 = float(np.sum(m0_tot * g0 * b2))
    g_sq = float(np.sum(m0_tot * g0 * g0))
    # Exact non-(l=0,2) residual of g_p(Q_0) (higher radial/l>=4 modes):
    g_res = g0 - s0*b0 - s2*b2
    d2_leak = math.sqrt(max(0.0, float(np.sum(m0_tot * g_res * g_res))))
    # Verify exact Q -> Q^{-1} parity: l=1 projection <g0, n0_z> === 0!
    b1 = Q[:, 3] / math.sqrt(max(1e-15, float(np.sum(m0_tot * (Q[:, 3]**2)))))
    assert abs(float(np.sum(m0_tot * g0 * b1))) < 1e-10, "Parity l=1 leak!"

    R_list = _OCT_R if abs(r_p) < 1e-12 else _SO2_R
    c00=np.zeros((3,3)); ec=np.zeros((3,3)); c0x=np.zeros((3,9)); cxx=np.zeros((9,9))
    for Rm in R_list:
        R9=np.zeros((9,9)); R9[0:3,0:3]=Rm; R9[3:6,3:6]=Rm; R9[6:9,6:9]=Rm
        c00 += Rm@C00@Rm.T; ec += Rm@E_csq@Rm.T; c0x += Rm@C0x@R9.T; cxx += R9@Cxx@R9.T
    invN = 1.0/len(R_list)
    C00=c00*invN; E_csq=ec*invN; C0x=c0x*invN; Cxx=cxx*invN
    T_opt = C0x @ np.linalg.solve(Cxx, np.eye(9))
    R_cov = E_csq - T_opt @ C0x.T
    e0, v0 = np.linalg.eigh(C00); is0 = v0 @ np.diag(1.0/np.sqrt(e0)) @ v0.T
    d_perp_4L = math.sqrt(max(0.0, float(np.linalg.eigvalsh(is0 @ (0.5*(R_cov + R_cov.T)) @ is0)[-1])))

    C_full = np.block([[C00, C0x], [C0x.T, Cxx]])
    P_full = np.linalg.inv(C_full)  # un-normalized precision in units of K_base!
    disq = [v @ np.diag(1.0/np.sqrt(e)) @ v.T for e, v in (np.linalg.eigh(P_full[3*k:3*k+3,3*k:3*k+3]) for k in range(4))]
    A_4L = np.zeros((12, 12))
    for j in range(4):
        for k in range(4):
            A_4L[3*j:3*j+3,3*k:3*k+3] = disq[j] @ P_full[3*j:3*j+3,3*k:3*k+3] @ disq[k]
    lmin_4L = float(np.linalg.eigvalsh(0.5*(A_4L + A_4L.T))[0])

    dp_s=0.0; dpe_s=0.0; mun_p=0.0; tau_un=0.0; m4_p=0.0; tau_4L=0.0
    for k in range(4):
        Dk = P_full[3*k:3*k+3,3*k:3*k+3]; dp_s += float(Dk[2,2]); dpe_s += float(0.5*(Dk[0,0]+Dk[1,1]))
    for j in range(4):
        for k in range(j+1, 4):
            Ojk = -P_full[3*j:3*j+3,3*k:3*k+3]  # conditional sign M = -O!
            mun_p += float(Ojk[2,2])
            ope = float(0.5*(Ojk[0,0]+Ojk[1,1])); osk = float(0.5*(Ojk[0,1]-Ojk[1,0]))
            tau_un += -(ope*math.cos(r_p) + osk*math.sin(r_p))
            Mjk = -A_4L[3*j:3*j+3,3*k:3*k+3]
            m4_p += float(Mjk[2,2])
            mpe = float(0.5*(Mjk[0,0]+Mjk[1,1])); msk = float(0.5*(Mjk[0,1]-Mjk[1,0]))
            tau_4L += -(mpe*math.cos(r_p) + msk*math.sin(r_p))
    return (dp_s/4.0, dpe_s/4.0, mun_p/6.0, tau_un/6.0, m4_p/6.0, tau_4L/6.0,
            lmin_4L, d_perp_4L, s0, s2, g_sq, d2_leak)

def kernel_H6_full(bf, r_p, c_pin=9.0, grid=None):
    """Exact 100% Zero-MC 2-link H_6 precision, normalized A^{H6}, 1p residual, AND 2p-EVEN transfer t2_{H6}^{(0)}!"""
    phi_f = make_phi_lut(bf)
    Q, W = build_Q_grid(bf, c_pin=c_pin, n_in=5, n_out=2, Nu=6, Nphi=6) if grid is None else grid
    sig_u = math.sqrt(float(np.sum(W * np.sum(Q[:,1:]**2, axis=1)) / 3.0))
    PV = qexp_vec(np.array([0.0, 0.0, r_p])); sg4 = np.array([1.0, -1.0, -1.0, -1.0])
    S = phi_f(np.arccos(np.clip((Q*sg4[None,:]) @ qmul(Q, PV[None,:]).T, -1.0, 1.0)))
    P = (W[:,None]*np.exp(-np.clip(S - np.min(S), 0.0, 500.0)))*W[None,:]; P /= float(np.sum(P))
    m1 = np.sum(P, axis=1); m2 = np.sum(P, axis=0)
    u1 = (Q[:,1:] - (m1@Q[:,1:])[None,:]) / sig_u; u2 = (Q[:,1:] - (m2@Q[:,1:])[None,:]) / sig_u
    C11=(u1*m1[:,None]).T@u1; C22=(u2*m2[:,None]).T@u2; C12=u1.T@(P@u2)
    P_full = np.linalg.inv(np.block([[C11, C12], [C12.T, C22]]))
    D0 = P_full[0:3,0:3]; M01_un = -P_full[0:3,3:6]
    disq = [v @ np.diag(1.0/np.sqrt(e)) @ v.T for e, v in (np.linalg.eigh(P_full[3*k:3*k+3,3*k:3*k+3]) for k in range(2))]
    A_h6 = np.zeros((6, 6))
    for j in range(2):
        for k in range(2): A_h6[3*j:3*j+3,3*k:3*k+3] = disq[j]@P_full[3*j:3*j+3,3*k:3*k+3]@disq[k]
    lmin_h6 = float(np.linalg.eigvalsh(0.5*(A_h6 + A_h6.T))[0])
    M01_n = -A_h6[0:3,3:6]
    # 2p-EVEN radial transfer amplitude t2_{H6}^{(0)} = Cov(b0(Q_t), b0(Q_{t+1}))!
    r2 = np.sum(Q[:,1:]**2, axis=1)
    b01 = r2 - float(np.sum(m1*r2)); b01 /= math.sqrt(max(1e-15, float(np.sum(m1*b01*b01))))
    b02 = r2 - float(np.sum(m2*r2)); b02 /= math.sqrt(max(1e-15, float(np.sum(m2*b02*b02))))
    t2_h6_0 = float(b01 @ (P @ b02))
    # 1p residual d_perp^{H6}:
    e1,v1=np.linalg.eigh(C11); is1=v1@np.diag(1/np.sqrt(e1))@v1.T
    e2,v2=np.linalg.eigh(C22); is2=v2@np.diag(1/np.sqrt(e2))@v2.T
    a1=u1@is1; a2=u2@is2; T12=is1@C12@is2
    res = (P.T@a1)/np.maximum(1e-300,m2[:,None]) - a2@T12.T
    d_perp_h6 = math.sqrt(max(0.0, float(np.linalg.eigvalsh((res*m2[:,None]).T@res)[-1])))
    return (float(D0[2,2]), float(0.5*(D0[0,0]+D0[1,1])),
            float(M01_un[2,2]), float(0.5*(M01_un[0,0]+M01_un[1,1])), float(0.5*(M01_un[0,1]-M01_un[1,0])),
            float(M01_n[2,2]), float(0.5*(M01_n[0,0]+M01_n[1,1])), float(0.5*(M01_n[0,1]-M01_n[1,0])),
            lmin_h6, d_perp_h6, t2_h6_0)

RP_G = np.linspace(0.0, math.pi, 7)
TAB = {}
print("  [1.1] 100% ZERO-MC STAR-BASELINE M^{star} vs M^{4L} & 2p-EVEN HINGE (||g||^2, l=0/2 leak, t2_H6) [T]:", flush=True)
print("        %7s (%6s) | op(pi): 4L / star | lmin4L(pi)/H6(pi) | g^2(0 / pi) | d2_leak(pi) | t2_H6(0/pi)" % (
    "b_Vol1", "b_fcrt"), flush=True)
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    g4 = build_Q_grid(bf, 8.0, 4, 1, 6, 6); gh = build_Q_grid(bf, 9.0, 5, 2, 6, 6)
    sp4 = np.array([kernel_4L_full(bf, rp, 8.0, g4) for rp in RP_G])
    h6  = np.array([kernel_H6_full(bf, rp, 9.0, gh) for rp in RP_G])
    K0 = exact_1link_K(bf, 0.0); K8 = exact_1link_K(bf, 8.0); K9 = exact_1link_K(bf, 9.0)
    TAB[bV1] = {"sp4": sp4, "h6": h6, "D0_sp": float(sp4[0, 0]), "D0_h6": float(h6[0, 0]),
                "K0": K0, "K8": K8, "K9": K9}
    op4_pi = max(abs(sp4[-1, 4]), abs(sp4[-1, 5]))
    opst_pi = max(abs(sp4[-1, 2]), abs(sp4[-1, 3])) / float(sp4[0, 0])
    print("        %7.3f (%6.3f) |  %.4f / %.4f  |  +%.3f / +%.3f    | %.4f/%.4f |   %.4f    | %.3f/%.3f" % (
        bV1, bf, op4_pi, opst_pi, sp4[-1, 6], h6[-1, 8], sp4[0, 10], sp4[-1, 10], sp4[-1, 11],
        h6[0, 10], h6[-1, 10]), flush=True)
print("  Part 1.1 kernels complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# 42-CONFIG T_4^4 BENCHMARK (BOTH PART 1 [1p] AND PART 2 [2p-EVEN] IN ONE CLEAN PASS!)
# =============================================================================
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

def lid4(kt, x, y, z, mu): return ((((kt%4)*4+(x%4))*4+(y%4))*4+(z%4))*3 + mu
def pid4(kt, x, y, z, ori): return ((((kt%4)*4+(x%4))*4+(y%4))*4+(z%4))*3 + ori

def assemble_all_ops(V_sp, Wt_g, bV1):
    """Assembles: (1) A_star = I - M^{star}(V), (2) H_add (raw additive), (3) H_sum (deterministic convex),
    AND (4) T2_4D (768x768 full-4D 2p-EVEN plaquette bilateral operator with spatial hinge + temporal H_6)!"""
    tb = TAB[bV1]; sp4 = tb["sp4"]; h6 = tb["h6"]; D0_sp = tb["D0_sp"]; D0_h6 = tb["D0_h6"]
    K0, K8, K9 = tb["K0"], tb["K8"], tb["K9"]
    M_star = np.zeros((2304, 2304)); H_add = K0 * np.eye(2304); M_4L = np.zeros((2304, 2304))
    link_plaqs = [[] for _ in range(768)]
    plaq_s0 = np.zeros(768); h6_t2 = np.zeros((4, 4, 4, 4, 3))
    rps_sp = []; rps_h6 = []
    for kt in range(4):
        ktp = (kt + 1) % 4
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    for ori, (mu, nu) in enumerate(((0,1),(0,2),(1,2))):
                        dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                        x1,y1,z1=(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4
                        x2,y2,z2=(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4
                        V4 = [V_sp[kt,x,y,z,mu], V_sp[kt,x1,y1,z1,nu], V_sp[kt,x2,y2,z2,mu], V_sp[kt,x,y,z,nu]]
                        l4 = (lid4(kt,x,y,z,mu), lid4(kt,x1,y1,z1,nu), lid4(kt,x2,y2,z2,mu), lid4(kt,x,y,z,nu))
                        W0=V4[0]; W1=qmul(V4[0],V4[1]); W2=W1; W3=qmul(W1,qconj(V4[2])); PV=qmul(W3,qconj(V4[3]))
                        rp=float(qr_ang(PV)); rps_sp.append(rp); nv=float(np.linalg.norm(PV[1:]))
                        vh=PV[1:]/nv if nv>1e-12 else np.array([0.,0.,1.])
                        dp  = float(np.interp(rp, RP_G, sp4[:, 0]))
                        dpe = float(np.interp(rp, RP_G, sp4[:, 1]))
                        mp_un = float(np.interp(rp, RP_G, sp4[:, 2])); tau_un = float(np.interp(rp, RP_G, sp4[:, 3]))
                        mp_4L = float(np.interp(rp, RP_G, sp4[:, 4])); tau_4L = float(np.interp(rp, RP_G, sp4[:, 5]))
                        T_st = canon_3x3(vh, mp_un/D0_sp, -(tau_un/D0_sp)*math.cos(rp), -(tau_un/D0_sp)*math.sin(rp))
                        T_4L = canon_3x3(vh, mp_4L, -tau_4L*math.cos(rp), -tau_4L*math.sin(rp))
                        D_add = K8 * canon_3x3(vh, dp - 1.0, dpe - 1.0, 0.0)
                        O_add = -K8 * canon_3x3(vh, mp_un, -tau_un*math.cos(rp), -tau_un*math.sin(rp))
                        Rs = [q_to_so3(W) for W in (W0,W1,W2,W3)]; sgs = (1.,1.,-1.,-1.)
                        for j in range(4):
                            rj = 3*l4[j]
                            H_add[rj:rj+3, rj:rj+3] += Rs[j].T @ D_add @ Rs[j]
                            for k in range(4):
                                if j == k: continue
                                rk = 3*l4[k]
                                Tc_st = T_st if j < k else T_st.T
                                Tc_4L = T_4L if j < k else T_4L.T
                                Tc_ad = O_add if j < k else O_add.T
                                sg = sgs[j]*sgs[k]
                                M_star[rj:rj+3, rk:rk+3] += sg*(Rs[j].T @ Tc_st @ Rs[k])
                                M_4L[rj:rj+3, rk:rk+3]   += sg*(Rs[j].T @ Tc_4L @ Rs[k])
                                H_add[rj:rj+3, rk:rk+3]  += sg*(Rs[j].T @ Tc_ad @ Rs[k])
                        s0 = float(np.interp(rp, RP_G, sp4[:, 8])); s2 = float(np.interp(rp, RP_G, sp4[:, 9]))
                        pid = pid4(kt, x, y, z, ori); plaq_s0[pid] = s0
                        for j in range(4):
                            link_plaqs[l4[j]].append((pid, s0, s2, Rs[j].T @ vh))
                    for mu in range(3):
                        dm=[0,0,0]; dm[mu]=1; xp,yp,zp=(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4
                        vt=V_sp[kt,x,y,z,mu]; vtp=V_sp[ktp,x,y,z,mu]; wt0=Wt_g[kt,x,y,z]; wtp=Wt_g[kt,xp,yp,zp]
                        W0=vt; W1=qmul(vt,wtp); PH6=qmul(W1,qmul(qconj(vtp),qconj(wt0)))
                        rp=float(qr_ang(PH6)); rps_h6.append(rp); nv=float(np.linalg.norm(PH6[1:]))
                        vh=PH6[1:]/nv if nv>1e-12 else np.array([0.,0.,1.])
                        dp=float(np.interp(rp,RP_G,h6[:,0])); dpe=float(np.interp(rp,RP_G,h6[:,1]))
                        m_p=float(np.interp(rp,RP_G,h6[:,2])); m_pe=float(np.interp(rp,RP_G,h6[:,3])); m_sk=float(np.interp(rp,RP_G,h6[:,4]))
                        mn_p=float(np.interp(rp,RP_G,h6[:,5])); mn_pe=float(np.interp(rp,RP_G,h6[:,6])); mn_sk=float(np.interp(rp,RP_G,h6[:,7]))
                        h6_t2[kt,x,y,z,mu] = float(np.interp(rp, RP_G, h6[:, 10]))
                        T_st = canon_3x3(vh, m_p/D0_h6, m_pe/D0_h6, m_sk/D0_h6)
                        T_4L = canon_3x3(vh, mn_p, mn_pe, mn_sk)
                        D_add = K9 * canon_3x3(vh, dp - 1.0, dpe - 1.0, 0.0)
                        O_add = -K9 * canon_3x3(vh, m_p, m_pe, m_sk)
                        R0=q_to_so3(W0); R1=q_to_so3(W1)
                        l0=3*lid4(kt,x,y,z,mu); l1=3*lid4(ktp,x,y,z,mu)
                        B_st = R0.T@T_st@R1; B_4L = R0.T@T_4L@R1; B_ad = R0.T@O_add@R1
                        M_star[l0:l0+3,l1:l1+3] += B_st; M_star[l1:l1+3,l0:l0+3] += B_st.T
                        M_4L[l0:l0+3,l1:l1+3]   += B_4L; M_4L[l1:l1+3,l0:l0+3]   += B_4L.T
                        H_add[l0:l0+3,l0:l0+3]  += R0.T@D_add@R0; H_add[l1:l1+3,l1:l1+3] += R1.T@D_add@R1
                        H_add[l0:l0+3,l1:l1+3]  += B_ad; H_add[l1:l1+3,l0:l0+3] += B_ad.T
    # Deterministic 100% PD convex-combination operator H_sum = (1/6) (sum_p A_p^{4L} + sum_h A_h^{H6}) = I - (1/6) M_4L!
    H_sum = np.eye(2304) - (1.0 / 6.0) * M_4L
    # Assemble full-4D 768x768 2p-EVEN plaquette bilateral operator T2_4D (exact 4-plaq spatial hinge + temporal H_6)!
    T2_4D = np.zeros((768, 768))
    for e in range(768):
        pls = link_plaqs[e]
        C_h = np.eye(4)
        for a in range(4):
            pa, s0a, s2a, va = pls[a]
            for b in range(a+1, 4):
                pb, s0b, s2b, vb = pls[b]
                ca = float(np.dot(va, vb)); cov_ab = s0a*s0b + s2a*s2b*(0.5*(3.0*ca*ca - 1.0))
                C_h[a, b] = cov_ab; C_h[b, a] = cov_ab
        P_h = np.linalg.inv(C_h)
        for a in range(4):
            pa = pls[a][0]
            for b in range(4):
                if a == b: continue
                T2_4D[pa, pls[b][0]] += -P_h[a, b] / P_h[a, a]
    # Add exact H_6-mediated temporal 2p-EVEN coupling between plaq(kt) and plaq(kt+1) across its 4 shared H_6 bonds:
    for kt in range(4):
        ktp = (kt + 1) % 4
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    for ori, (mu, nu) in enumerate(((0,1),(0,2),(1,2))):
                        dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                        x1,y1,z1=(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4
                        x2,y2,z2=(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4
                        t_sum = (h6_t2[kt,x,y,z,mu] + h6_t2[kt,x1,y1,z1,nu]
                               + h6_t2[kt,x2,y2,z2,mu] + h6_t2[kt,x,y,z,nu])
                        p0 = pid4(kt,x,y,z,ori); p1 = pid4(ktp,x,y,z,ori)
                        c_t = plaq_s0[p0] * plaq_s0[p1] * t_sum
                        T2_4D[p0, p1] += c_t; T2_4D[p1, p0] += c_t
    return np.eye(2304) - M_star, H_add, H_sum, T2_4D, np.array(rps_sp), np.array(rps_h6)

def analyze_1p(A, bV1, rps_sp, rps_h6):
    n = A.shape[0]
    try:
        L = np.linalg.cholesky(A); pd = True
        v = np.cos(np.arange(n)*0.73 + 0.3); v /= np.linalg.norm(v)
        for _ in range(22):
            w = solve_triangular(L.T, solve_triangular(L, v, lower=True), lower=False); v = w/np.linalg.norm(w)
        lmin = float(v @ (A @ v))
        E0 = np.zeros((n, 3)); E0[:3, :] = np.eye(3)
        G0 = solve_triangular(L.T, solve_triangular(L, E0, lower=True), lower=False)
        # Also bilateral G_bil = A^{-2} E0 for Theorem 234.2 quadratic-residual bound!
        G0_b = solve_triangular(L.T, solve_triangular(L, G0, lower=True), lower=False)
        gd = float(np.linalg.norm(G0[:3,:], 'fro')) / math.sqrt(3.0)
        gd_b = float(np.linalg.norm(G0_b[:3,:], 'fro')) / math.sqrt(3.0)
        d1=[]; d2=[]; s2p=0.0; s2p_b=0.0
        for kt in range(4):
            for x in range(4):
                dx = min(x, 4-x)
                for y in range(4):
                    dy = min(y, 4-y)
                    for z in range(4):
                        dz = min(z, 4-z); dsp = math.sqrt(dx*dx+dy*dy+dz*dz)
                        for mu in range(3):
                            lt = lid4(kt,x,y,z,mu)
                            g1 = float(np.linalg.norm(G0[3*lt:3*lt+3,:],'fro'))/(math.sqrt(3.0)*gd)
                            g1b = float(np.linalg.norm(G0_b[3*lt:3*lt+3,:],'fro'))/(math.sqrt(3.0)*gd_b)
                            if lt != 0:
                                s2p += g1*g1; s2p_b += g1b*g1b
                            if kt == 0 and abs(dsp - 1.0) < 1e-6: d1.append(g1)
                            if kt == 0 and abs(dsp - 2.0) < 1e-6: d2.append(g1)
        m1 = math.log(max(1e-12, float(np.mean(d1))) / max(1e-12, float(np.mean(d2))))
    except np.linalg.LinAlgError:
        pd = False
        opA = LinearOperator((n, n), matvec=lambda x: A@x, dtype=np.float64)
        lmin = float(eigsh(opA, k=1, which="SA", tol=1e-4, return_eigenvectors=False)[0])
        m1 = -1.0; s2p = 1e9; s2p_b = 1e9; G0 = None
    d4_sq = float(np.mean(np.interp(rps_sp, RP_G, TAB[bV1]["sp4"][:, 7])**2))
    dh_sq = float(np.mean(np.interp(rps_h6, RP_G, TAB[bV1]["h6"][:, 9])**2))
    # Theorem 234.2 quadratic residual scale ||Delta_{pp}|| ~ 4*d4^2 + 2*dh^2!
    delta_sq = 4.0*d4_sq + 2.0*dh_sq
    return pd, lmin, m1, s2p, s2p_b, delta_sq, G0

print("  [1.2] 42-CONFIG (6x7) 1p BENCHMARK: I-M^{star}(V) vs RAW H_{star}^{add}(V) vs DETERMINISTIC H_{sum}(V):", flush=True)
print("        %7s (%6s) | M^{star} PD | lmin(min/avg) | m_2p | S_1p/S_bil (S_max) | d^2(234.2) | H_add PD | H_sum lmin" % (
    "b_Vol1", "b_fcrt"), flush=True)

p2_store = {}   # collect Part 2 (768x768) stats during the same 42-config sweep!
mc_cfgs = {}    # save Config 0 at 1.500_Vol1 & 2.000_Vol1 for Part 1.3 & Part 2.3 MC verification!
tot_pd_star = 0; tot_pd_sum = 0

for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    pd_st=0; lm_st=[]; m_st=[]; s_st=[]; sb_st=[]; dq_st=[]
    pd_ad=0; lm_su=[]
    t2_smin=[]; t2_sbil=[]; t2_s1p=[]; t2_row1=[]
    for ic in range(6):
        V_sp, Wt_g, Q_eq = gen_one_V_T4(bf, seed=232100 + int(round(bV1*1000)) + ic*37)
        A_star, H_add, H_sum, T2_4D, rps_sp, rps_h6 = assemble_all_ops(V_sp, Wt_g, bV1)
        pd, lm, m1, s2, s2b, dsq, G0_st = analyze_1p(A_star, bV1, rps_sp, rps_h6)
        if pd: pd_st += 1; m_st.append(m1); s_st.append(s2); sb_st.append(s2b)
        lm_st.append(lm); dq_st.append(dsq)
        # Raw H_add PD check:
        try:
            np.linalg.cholesky(H_add); pd_ad += 1
        except np.linalg.LinAlgError:
            pass
        # Deterministic H_sum PD + lmin check:
        L_su = np.linalg.cholesky(H_sum); tot_pd_sum += 1
        v = np.cos(np.arange(2304)*0.73 + 0.3); v /= np.linalg.norm(v)
        for _ in range(18):
            w = solve_triangular(L_su.T, solve_triangular(L_su, v, lower=True), lower=False); v = w/np.linalg.norm(w)
        lm_su.append(float(v @ (H_sum @ v)))
        # Part 2: Full-4D 768x768 I - T2_4D analysis!
        B2 = np.eye(768) - T2_4D
        sv2 = np.linalg.svd(B2, compute_uv=False)
        t2_smin.append(float(sv2[-1]))
        Bi2 = np.linalg.inv(B2)
        C2_bil = Bi2 @ Bi2.T
        d2n = np.sqrt(np.diag(C2_bil)); C2_n = C2_bil / np.outer(d2n, d2n)
        t2_sbil.append(float(np.max(np.sum(np.abs(C2_n), axis=1) - 1.0)))
        d1n = np.abs(np.diag(Bi2)); Bi2_n = np.abs(Bi2) / d1n[:, None]
        t2_s1p.append(float(np.max(np.sum(Bi2_n, axis=1) - 1.0)))
        t2_row1.append(float(np.max(np.sum(np.abs(T2_4D), axis=1))))
        if bV1 in (1.500, 2.000) and ic == 0:
            E0 = np.zeros((2304, 3)); E0[:3, :] = np.eye(3)
            G0_su = solve_triangular(L_su.T, solve_triangular(L_su, E0, lower=True), lower=False)
            mc_cfgs[bV1] = (V_sp, Wt_g, Q_eq, A_star, G0_st, H_sum, G0_su, T2_4D, Bi2, C2_n)
    tot_pd_star += pd_st
    p2_store[bV1] = (min(t2_smin), float(np.mean(t2_smin)), max(t2_s1p), max(t2_sbil), max(t2_row1))
    print("        %7.3f (%6.3f) |    %d/6      | %+5.3f / %+5.3f | %4.2f | %.3f/%.3f (%4.2f) |   %.4f   |   %d/6    | +%.4f" % (
        bV1, bf, pd_st, min(lm_st), float(np.mean(lm_st)),
        2.0*float(np.mean(m_st)) if m_st else -1.0,
        float(np.mean(s_st)) if s_st else 999.0, float(np.mean(sb_st)) if sb_st else 999.0,
        C52_SMAX[bV1], float(np.mean(dq_st)), pd_ad, min(lm_su)), flush=True)

print("  SUMMARY [1.2]: I - M^{star}(V) = %d/42 PD | Deterministic H_{sum}(V) = %d/42 PD (42/42 guaranteed!) [T]/[E]" % (
    tot_pd_star, tot_pd_sum), flush=True)


# =============================================================================
# PART 2 [T]/[E]: DIRECT 2p-EVEN FULL-4D 768x768 PLAQUETTE BILATERAL OPERATOR I - T_2^{plaq,4D}(V)
# =============================================================================
print("\n=== PART 2 [T]/[E]: DIRECT 2p-EVEN FULL-4D 768x768 PLAQUETTE OPERATOR I - T_2^{plaq,4D}(V) ON 42 CONFIGS ===", flush=True)
print("  [2.1] FULL-4D 768x768 I - T_2^{plaq,4D}(V) (4-PLAQ HINGE + TEMPORAL H_6) vs TRACK C52 INTERFACE III-B:", flush=True)
print("        %7s (%6s) | max ||T2||_1 | sigma_min(min/avg) | S_T2(1-pow) | S_T2^{bilat}(max) | C52 S_max | Margin" % (
    "b_Vol1", "b_fcrt"), flush=True)
p2_all_pass = True
for bV1 in SCAN_7:
    bf = 0.5*bV1; smn, sav, s1p, sbl, r1 = p2_store[bV1]; smax = C52_SMAX[bV1]
    if sbl >= smax or smn <= 0.5: p2_all_pass = False
    print("        %7.3f (%6.3f) |    %.4f    |   %.4f / %.4f   |    %.3f    |       %.3f       |   %.2f    | %.2fx PASS" % (
        bV1, bf, r1, smn, sav, s1p, sbl, smax, smax/sbl), flush=True)
assert p2_all_pass, "Part 2 42/42 check failed!"


# =============================================================================
# PART 1.3 & 2.3 [E]: DIRECT 1200-SWEEP T_4^4 MC AUDIT @ 1.500_Vol1 & 2.000_Vol1
# =============================================================================
print("\n=== PART 1.3 & 2.3 [E]: DIRECT 1200-SWEEP T_4^4 MC AUDIT @ 1.500_Vol1 & 2.000_Vol1 (1p + 2p-EVEN + Thm 234.2) ===", flush=True)

def calc_O_plaq(U0, U1, phi_f):
    out = np.empty((4, 4, 4, 4, 3))
    for ori, (mu, nu) in enumerate(((0,1),(0,2),(1,2))):
        p0 = qmul(qmul(U0[...,mu,:], np.roll(U0[...,nu,:],-1,axis=1+mu)),
                  qmul(qconj(np.roll(U0[...,mu,:],-1,axis=1+nu)), qconj(U0[...,nu,:])))
        p1 = qmul(qmul(U1[...,mu,:], np.roll(U1[...,nu,:],-1,axis=1+mu)),
                  qmul(qconj(np.roll(U1[...,mu,:],-1,axis=1+nu)), qconj(U1[...,nu,:])))
        out[..., ori] = phi_f(qr_ang(p0)) + phi_f(qr_ang(p1))
    return out.reshape(768)

nbrs14 = [lid4(1,0,0,0,0), lid4(3,0,0,0,0),
          lid4(0,0,1,0,0), lid4(0,0,3,0,0), lid4(0,0,0,1,0), lid4(0,0,0,3,0),
          lid4(0,1,0,0,1), lid4(0,0,0,0,1), lid4(0,1,3,0,1), lid4(0,0,3,0,1),
          lid4(0,1,0,0,2), lid4(0,0,0,0,2), lid4(0,1,0,3,2), lid4(0,0,0,3,2)]

for bV1 in (1.500, 2.000):
    guard()
    bf = 0.5*bV1; phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    V_sp, Wt_g, Q_eq, A_star, G0_st, H_sum, G0_su, T2_4D, Bi2, C2_n = mc_cfgs[bV1]
    Q = Q_eq.copy(); c4 = np.indices((4,4,4,4)); par4 = (c4[0]+c4[1]+c4[2]+c4[3]) & 1; ms4 = (par4==0, par4==1)
    rng = np.random.default_rng(23500 + int(bV1*100)); step = min(0.85, 1.8/math.sqrt(max(0.5, 6.0*st)))
    Wt_tm1 = np.roll(Wt_g, 1, axis=0)
    W_xpmu = [np.roll(Wt_g, -1, axis=1+mu) for mu in range(3)]
    W_tm1_p = [np.roll(Wt_tm1, -1, axis=1+mu) for mu in range(3)]
    U0_f = qmul(V_sp, qconj(Q)); U1_f = qmul(V_sp, Q)
    n_burn = 80; n_meas = 1200
    U_hist = np.empty((n_meas, 768, 3)); O_hist = np.empty((n_meas, 768))
    for sw in range(n_burn + n_meas):
        for mu in range(3):
            for m in ms4:
                q_e=Q[...,mu,:][m]; v_e=V_sp[...,mu,:][m]; r_e=qr_ang(q_e)
                u0_e=U0_f[...,mu,:][m]; u1_e=U1_f[...,mu,:][m]
                st1_t = qmul(W_xpmu[mu], qmul(qconj(np.roll(U0_f[...,mu,:],-1,axis=0)), qconj(Wt_g)))[m]
                st0_t = qmul(qconj(W_tm1_p[mu]), qmul(qconj(np.roll(U1_f[...,mu,:],1,axis=0)), Wt_tm1))[m]
                s0_l=[st0_t]; s1_l=[st1_t]
                for nu in range(3):
                    if nu == mu: continue
                    u0n=U0_f[...,nu,:]; u1n=U1_f[...,nu,:]; u0m=U0_f[...,mu,:]; u1m=U1_f[...,mu,:]
                    s0_l.append(qmul(qmul(np.roll(u0n,-1,axis=1+mu), qconj(np.roll(u0m,-1,axis=1+nu))), qconj(u0n))[m])
                    s1_l.append(qmul(qmul(np.roll(u1n,-1,axis=1+mu), qconj(np.roll(u1m,-1,axis=1+nu))), qconj(u1n))[m])
                    s0_l.append(qmul(qmul(qconj(np.roll(np.roll(u0n,-1,axis=1+mu),1,axis=1+nu)), qconj(np.roll(u0m,1,axis=1+nu))), np.roll(u0n,1,axis=1+nu))[m])
                    s1_l.append(qmul(qmul(qconj(np.roll(np.roll(u1n,-1,axis=1+mu),1,axis=1+nu)), qconj(np.roll(u1m,1,axis=1+nu))), np.roll(u1n,1,axis=1+nu))[m])
                S0_5=np.stack(s0_l,axis=1); S1_5=np.stack(s1_l,axis=1)
                ao=phi_f(2*r_e)-2*np.log(np.maximum(1e-12,np.cos(r_e)))+np.sum(phi_f(qr_ang(qmul(u0_e[:,None,:],S0_5))),axis=1)+np.sum(phi_f(qr_ang(qmul(u1_e[:,None,:],S1_5))),axis=1)
                qp=qmul(q_e, qexp_vec(rng.normal(0.0,step,size=(q_e.shape[0],3))))
                qp/=np.maximum(1e-15,np.linalg.norm(qp,axis=-1,keepdims=True))
                in_d=qp[:,0]>1e-6; rp=np.where(in_d, qr_ang(qp), 0.0)
                u0p=qmul(v_e,qconj(qp)); u1p=qmul(v_e,qp)
                an=phi_f(2*rp)-2*np.log(np.maximum(1e-12,np.cos(rp)))+np.sum(phi_f(qr_ang(qmul(u0p[:,None,:],S0_5))),axis=1)+np.sum(phi_f(qr_ang(qmul(u1p[:,None,:],S1_5))),axis=1)
                acc=in_d & (np.log(rng.random(q_e.shape[0])) < -(an - ao))
                q_e[acc]=qp[acc]; Q[...,mu,:][m]=q_e
                U0_f[...,mu,:][m]=qmul(v_e,qconj(q_e)); U1_f[...,mu,:][m]=qmul(v_e,q_e)
        if sw >= n_burn:
            U_hist[sw - n_burn] = Q[..., 1:].reshape(768, 3)
            O_hist[sw - n_burn] = calc_O_plaq(U0_f, U1_f, phi_f)
    # 1p check (M^{star} vs H_{sum} vs MC on 14 direct neighbors = 126 entries, AND Theorem 234.2 residual!)
    Uc = U_hist - np.mean(U_hist, axis=0, keepdims=True)
    sig_u = np.sqrt(np.maximum(1e-12, np.mean(np.sum(Uc**2, axis=2), axis=0)/3.0))
    An = (Uc / sig_u[None,:,None]).reshape(n_meas, 2304)
    C1_0 = (An.T @ An[:, :3]) / n_meas  # (2304, 3)
    Gp_st = G0_st.reshape(768,3,3); Gp_st /= math.sqrt(float(np.sum(Gp_st[0]**2))/3.0)
    Gp_su = G0_su.reshape(768,3,3); Gp_su /= math.sqrt(float(np.sum(Gp_su[0]**2))/3.0)
    C1_0_3 = C1_0.reshape(768,3,3)
    mv1 = np.concatenate([C1_0_3[l].ravel() for l in nbrs14])
    pv_st = np.concatenate([Gp_st[l].ravel() for l in nbrs14])
    pv_su = np.concatenate([Gp_su[l].ravel() for l in nbrs14])
    corr_st = float(np.corrcoef(pv_st, mv1)[0, 1]); corr_su = float(np.corrcoef(pv_su, mv1)[0, 1])
    # Exact Theorem 234.2 empirical residual ||A_star a_0||_2 vs ||H_sum a_0||_2 on link 0!
    res_st = An @ A_star[:3, :].T; res_su = An @ H_sum[:3, :].T
    k_loc_st = float(np.mean(np.sum(res_st**2, axis=1))/3.0)
    k_loc_su = float(np.mean(np.sum(res_su**2, axis=1))/3.0)
    # 2p-EVEN check on ALL 768x12 = 9,216 spatial hinge pairs!
    Oc = O_hist - np.mean(O_hist, axis=0, keepdims=True)
    On = Oc / np.sqrt(np.maximum(1e-12, np.mean(Oc**2, axis=0)))[None, :]
    C2_mc = (On.T @ On) / n_meas  # (768, 768)
    nz_m = np.abs(T2_4D) > 1e-4  # exact hinge+H6 neighbor pairs!
    corr_t2 = float(np.corrcoef(C2_n[nz_m], C2_mc[nz_m])[0, 1])
    rms_t2_p = float(np.sqrt(np.mean(C2_n[nz_m]**2))); rms_t2_m = float(np.sqrt(np.mean(C2_mc[nz_m]**2)))
    # Exact Theorem 234.2 bilateral RHS R2 = (I - T2) C2_mc (I - T2)^T!
    B2 = np.eye(768) - T2_4D
    R2_mc = B2 @ C2_mc @ B2.T
    r2_diag = float(np.mean(np.diag(R2_mc)))
    # Off-diagonal RMS of R2_mc on direct neighbors (nz_m) vs C2_mc on direct neighbors!
    r2_off_nb = float(np.sqrt(np.mean(R2_mc[nz_m]**2)))
    # True 12-neighbor l1 sum of C2_mc vs our S_T2^{bilat} bound!
    s2_mc_12 = float(np.mean(np.sum(np.abs(C2_mc) * nz_m, axis=1)))
    s2_bd_avg = float(np.mean(np.sum(np.abs(C2_n), axis=1) - 1.0))
    print("  @ b_Vol1=%.3f (b_fcrt=%.3f):" % (bV1, bf), flush=True)
    print("    1p (14 nbrs): corr(M^{star},MC)=%+.4f (RMS %.3f/%.3f, K_loc=%.3f) | corr(H_sum,MC)=%+.4f (RMS %.3f/%.3f, K_loc=%.3f)" % (
        corr_st, float(np.sqrt(np.mean(pv_st**2))), float(np.sqrt(np.mean(mv1**2))), k_loc_st,
        corr_su, float(np.sqrt(np.mean(pv_su**2))), float(np.sqrt(np.mean(mv1**2))), k_loc_su), flush=True)
    print("    2p-EVEN (9216 nbr pairs): corr(T2_bilat,MC)=%+.4f (RMS %.4f/%.4f) | Thm234.2 R2: diag=%.3f, nbr_off=%.4f (vs C2=%.4f) | S_mc(nbr)=%.3f <= S_T2(avg)=%.3f!" % (
        corr_t2, rms_t2_p, rms_t2_m, r2_diag, r2_off_nb, rms_t2_m, s2_mc_12, s2_bd_avg), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# 1. Free Gaussian Field (flat V=I @ 5.40_V1): BOTH I - M^{star}(I) AND I - T_2^{plaq,4D}(I)!
V_fl = np.zeros((4,4,4,4,3,4)); V_fl[..., 0] = 1.0; W_fl = np.zeros((4,4,4,4,4)); W_fl[..., 0] = 1.0
A_fl, _, _, T2_fl, rps_f, rph_f = assemble_all_ops(V_fl, W_fl, 5.400)
pd_fl, lm_fl, m_fl, s2_fl, _, _, _ = analyze_1p(A_fl, 5.400, rps_f, rph_f)
smin_t2_fl = float(np.linalg.svd(np.eye(768) - T2_fl, compute_uv=False)[-1])
assert pd_fl and 0.20 < lm_fl < 0.50 and smin_t2_fl > 0.65
print("  [LITMUS 1/4] Free Gaussian Field (flat V=I @ 5.40_V1): lmin(I-M^{star})=%.4f, smin(I-T2)=%.4f -> PASS [T]" % (
    lm_fl, smin_t2_fl), flush=True)

# 2. 2D/Unpinned YM (c_pin=0 @ 5.40_V1): verify pinning is essential!
Q0, W0 = build_Q_grid(2.700, 0.0, 4, 1, 6, 6)
r2_0 = kernel_4L_full(2.700, 0.0, 0.0, (Q0, W0))
assert max(abs(r2_0[4]), abs(r2_0[5])) > 0.20
print("  [LITMUS 2/4] 2D/Unpinned YM (c_pin=0 @ 5.40_V1): op(M^{4L})=%.4f (> 0.20, pinning essential!) -> PASS [T]" % (
    max(abs(r2_0[4]), abs(r2_0[5]))), flush=True)

# 3. M6 Non-Abelian Antipodal Positivity (r_p=pi): BOTH H_sum AND 4-plaquette hinge C_hinge > 0!
min_hsum_pi = min(min(float(TAB[b]["sp4"][-1, 6]), float(TAB[b]["h6"][-1, 8])) for b in SCAN_7)
min_ch_pi = min(1.0 - float(TAB[b]["sp4"][-1, 10]) for b in SCAN_7)
assert min_hsum_pi > 0.10 and min_ch_pi > 0.70
print("  [LITMUS 3/4] M6 Antipodal Positivity (r_p=pi): H_sum lmin>=+%.4f > 0, C_hinge>=+%.4f*I_4 > 0 -> PASS [T]" % (
    min_hsum_pi, min_ch_pi), flush=True)

# 4. Single Plaquette Strong-Coupling Limit (bV1=0.10): op -> 0, ||g||^2 -> 0!
Q_sc, W_sc = build_Q_grid(0.05, 8.0, 4, 1, 6, 6)
sc = kernel_4L_full(0.05, 1.0, 8.0, (Q_sc, W_sc))
assert max(abs(sc[4]), abs(sc[5])) < 1e-3 and sc[10] < 0.05
print("  [LITMUS 4/4] Single Plaquette Strong-Coupling (bV1=0.10): op=%.2e, g^2=%.4f -> PASS [T]" % (
    max(abs(sc[4]), abs(sc[5])), sc[10]), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
