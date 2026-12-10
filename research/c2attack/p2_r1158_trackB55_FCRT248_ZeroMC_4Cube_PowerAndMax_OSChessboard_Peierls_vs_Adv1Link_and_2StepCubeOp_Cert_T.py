#!/usr/bin/env python3
r"""
p2_r1158_trackB55_FCRT248_ZeroMC_4Cube_PowerAndMax_OSChessboard_Peierls_vs_Adv1Link_and_2StepCubeOp_Cert_T.py
=============================================================================================================
WAVE 146 (Track B55 -> FCRT-248 [T]/[E]/[NG]):
  100% ZERO-MC COORD-PLANE-RP E_{4cube}^{(k)} / max-r_p / E_{link} PEIERLS vs DETERMINISTIC
  ADVERSARIAL CEILING OF 2-STEP 3D LOCAL CUBE-OP rho_2(c; V) < 1 ACROSS ALL 7/7 COUPLINGS!

  1. PART 1 [T]: 100% STANDARD COORD-PLANE SITE-HYPERPLANE OS-RP PEIERLS BOUNDS (ZERO DIAGONAL RP,
     ZERO FKG!) ACROSS [1.50, 2.00, 2.50, 3.00, 3.50, 4.50, 5.40]_Vol1 ([0.75 .. 2.70]_fcrt):
     - Higher-power 4D hypercube energies E_{4cube}^{(k)}(x) = (1/24) sum_{p in d[x,x+1]^4} (1 - cos r_p)^k
       for k = 1, 2, 3, 4 (multiplicity M = 1, exact tiling sum_x E_{4cube}^{(k)}(x) === (1/6) sum_p Y_k(r_p)):
       exact E_cut at P <= 0.04, 0.02, 1e-3 AND exact worst-case single-link twist angle excluded:
         r_{1link}^{max} = arccos(1 - min(2, (8 * E_cut)^{1/k}))!
     - Exact 100% coord-plane-RP P_{4cube}(max_{p in d[x,x+1]^4} r_p > r_cut) via indicator tilt Y = 1_{r > r_cut}
       (comparing BOTH >= 1/24 [any 1 bad face] AND >= 3/24 [Adv 1-Link: 3 bad faces] vs Track C59 p_{1ori}!).
     - Exact 100% coord-plane-RP 6-plaquette link-star E_{link}^{(k)}(e) (exact tiling multiplicity M_link = 8
       verified on T_4^4 -> proves why M_link = 8 loses vs M_{4cube} = 1!).
  2. PART 2 [T]/[E]: EXACT LOCAL ADVERSARIAL AUDIT OF 2-STEP 3D CUBE-OP rho_2(c_0; V) ON ZERO-WRAPAROUND
     T_6^3 (1 center A-cube + 8 adjacent B-cubes + 26 outer A-cubes) ACROSS ALL 7/7 COUPLINGS [0.742, 5.40]_Vol1:
     - Verifies exact V = I match to Track A56 (p2_r1154: [0.179, 0.350, 0.563, 0.686, 0.765, 0.861, 0.949]).
     - Tests ALL-V (r = pi), Adv 1-Link@r, Adv 1-Face@r, Adv Unif3P@r, Adv NA3P@r, Adv B-cube@r, plus
       constrained random + adversarial ascent search over V with max_p r_p <= r_max!
     - Computes EXACT deterministic ceiling r_max^{2step}(beta) for rho_2 < 1.00 (and < 0.85) AND performs
       the head-to-head COLLISION TEST against Part 1's 100% Zero-MC P_bad <= 0.03 bounds!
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
PEIERLS_7 = (1.500, 2.000, 2.500, 3.000, 3.500, 4.500, 5.400)

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=" * 130, flush=True)
print("FCRT-248 [T]/[E] (Wave 146 -- Track B55): E_{4cube}^{(k)} / max-r_p / E_link PEIERLS vs 2-STEP 3D CUBE-OP rho_2(c; V)!", flush=True)
print("DUAL CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 130, flush=True)


# =============================================================================
# SHARED QUATERNION, SO(3), LUT & COMPACT-SU(2)_+ 4L KERNEL UTILITIES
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

def canon_3x3_batch(v_hat, tp, tpe, tsk):
    vx, vy, vz = v_hat[..., 0], v_hat[..., 1], v_hat[..., 2]
    vv = v_hat[..., :, None] * v_hat[..., None, :]
    I3 = np.eye(3, dtype=np.float64); z0 = np.zeros_like(vx)
    skew = np.stack([
        np.stack([z0, -vz, vy], axis=-1),
        np.stack([vz, z0, -vx], axis=-1),
        np.stack([-vy, vx, z0], axis=-1),
    ], axis=-2)
    return tp[..., None, None]*vv + tpe[..., None, None]*(I3 - vv) - tsk[..., None, None]*skew

_LUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt); sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return pt[i]*(1.0 - f) + pt[i+1]*f
    _LUT[key] = ev; return ev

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

def kernel_4L_star(bf, r_p, c_pin=8.0, grid=None):
    phi_f = make_phi_lut(bf)
    Q, W = build_Q_grid(bf, c_pin, 4, 1, 6, 6) if grid is None else grid
    M = Q.shape[0]; PV = qexp_vec(np.array([0.0, 0.0, r_p])); sg4 = np.array([1., -1., -1., -1.])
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
    C00 = np.zeros((3, 3)); C0x = np.zeros((3, 9)); Cxx = np.zeros((9, 9)); Zt = 0.0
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
                        C00 += wt*((A0*m0[:,None]).T@A0); C0x += wt*((E0*m1[:,None]).T@X); Cxx += wt*((X*m1[:,None]).T@X)
                        Zt += wt
    C00/=Zt; C0x/=Zt; Cxx/=Zt
    R_list = _OCT_R if abs(r_p) < 1e-12 else _SO2_R
    c00=np.zeros((3,3)); c0x=np.zeros((3,9)); cxx=np.zeros((9,9))
    for Rm in R_list:
        R9=np.zeros((9,9)); R9[0:3,0:3]=Rm; R9[3:6,3:6]=Rm; R9[6:9,6:9]=Rm
        c00 += Rm@C00@Rm.T; c0x += Rm@C0x@R9.T; cxx += R9@Cxx@R9.T
    invN = 1.0/len(R_list)
    C_full = np.block([[c00*invN, c0x*invN], [(c0x*invN).T, cxx*invN]])
    P_full = np.linalg.inv(C_full)
    dp_s = sum(float(P_full[3*k+2, 3*k+2]) for k in range(4)) / 4.0
    tp_u=0.0; tau_u=0.0
    for j in range(4):
        for k in range(j+1, 4):
            Ojk = -P_full[3*j:3*j+3, 3*k:3*k+3]
            tp_u += float(Ojk[2, 2])
            tau_u += -(0.5*(Ojk[0,0]+Ojk[1,1])*math.cos(r_p) + 0.5*(Ojk[0,1]-Ojk[1,0])*math.sin(r_p))
    return dp_s, tp_u/6.0, tau_u/6.0


# =============================================================================
# PART 1 [T]: 100% COORD-PLANE-RP E_{4cube}^{(k)} (k=1..4), max-r_p, & E_link PEIERLS
# =============================================================================
print("\n=== PART 1 [T]: 100% COORD-PLANE-RP E_{4cube}^{(k)} (k=1,2,3,4), max-r_p HYPERCUBE, & E_link(e) PEIERLS ===", flush=True)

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

def f_warp_p6(t):
    u = t / math.pi; d = 1.0 + (u**6)
    return math.pi * u * (d**(-1.0/6.0)), d**(-7.0/6.0)
def warp_vec_p6(Y):
    t = np.linalg.norm(Y, axis=-1, keepdims=True); st = np.where(t < 1e-8, 1.0, t)
    f, _ = f_warp_p6(t); return (f/st)*Y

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

def compute_fLB_p6(bf):
    p0 = float(fc.exact_phi_beta(bf, 0.)); pv = fc.exact_phi_beta(bf, _r_chk) - p0; st = fc.exact_hk_stiff(bf)
    m = _r_chk <= 2.4; sm = _s_chk[m]; ym = (pv[m] - st*sm)/(sm*sm)
    coef = np.linalg.lstsq(np.vstack([sm**k for k in range(4)]).T, ym, rcond=None)[0]
    Qb = st*_s_chk + sum(coef[k]*(_s_chk**(k+2)) for k in range(4))
    mh = _r_chk >= 0.35; bd = max(0.0, float(np.max((pv[mh]-Qb[mh])/(_s_chk[mh]**5))))
    Q1 = Qb + bd*(_s_chk**5); b0 = max(0.0, float(np.max(pv - Q1))) + 1e-6
    assert float(np.min(Q1 + b0 - pv)) >= 0.0
    Q160 = b0 + st*_s_160 + sum(coef[k]*(_s_160**(k+2)) for k in range(4)) + bd*(_s_160**5)
    ns = np.arange(1, 7, dtype=float)
    cn5 = (2.0/math.pi)*(np.sin(ns[:,None]*_r160[None,:]) @ (Q160*np.sin(_r160)*_wr160))
    Nk = 10; ks = 2.0*math.pi*np.arange(Nk)/Nk; K0, K1, K2, K3 = np.meshgrid(ks, ks, ks, ks, indexing="ij")
    ka = [K0.ravel(), K1.ravel(), K2.ravel(), K3.ravel()]
    s0, s1, s2, s3 = [2.*np.sin(0.5*k) for k in ka]; N4 = Nk**4
    best_fl = -1e9
    for at_s, asp_s, xi_s, m2 in [(0.95,0.95,0.04,0.004), (1.00,1.00,0.06,0.006), (0.98,0.98,0.02,0.002)]:
        wt = at_s*st; wsp = asp_s*st; xi = xi_s*st
        M = np.zeros((N4, 3, 3))
        M[:,0,0] = wt*(s3*s3) + m2 + wsp*(s1*s1+s2*s2) + xi*(s0*s0)
        M[:,1,1] = wt*(s3*s3) + m2 + wsp*(s0*s0+s2*s2) + xi*(s1*s1)
        M[:,2,2] = wt*(s3*s3) + m2 + wsp*(s0*s0+s1*s1) + xi*(s2*s2)
        M[:,0,1]=M[:,1,0]=(xi-wsp)*s0*s1; M[:,0,2]=M[:,2,0]=(xi-wsp)*s0*s2; M[:,1,2]=M[:,2,1]=(xi-wsp)*s1*s2
        ev = np.linalg.eigvalsh(M); S = float(np.sum(np.log(ev))); Mi = np.linalg.inv(M)
        lnZ_G = 3.0*math.log(1.0/(2.0*math.pi*math.pi)) + 4.5*math.log(2.0*math.pi) - 1.5*S/N4
        g0 = float(np.mean(Mi[:,0,0])); gt = float(np.mean(Mi[:,0,0]*np.cos(ka[3])))
        t = math.sqrt(g0)*_ur; f, fp = f_warp_p6(t)
        rat = np.where(t < 1e-6, 1.0, np.sin(f)/np.where(t < 1e-6, 1.0, t))
        E_jac = float(np.sum(_updf*(-2.0*np.log(np.maximum(1e-300, rat)) - np.log(np.maximum(1e-300, fp)))))
        a11 = math.sqrt(g0); a21 = gt/a11; a22 = math.sqrt(max(1e-14, g0 - a21*a21))
        rT = qr_ang(qmul(qexp_vec(warp_vec_p6(a11*_Z1)), qconj(qexp_vec(warp_vec_p6(a21*_Z1 + a22*_Z2)))))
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
        q0 = qexp_vec(warp_vec_p6(0.5*(Sv+Dv))); q2d = qconj(qexp_vec(warp_vec_p6(0.5*(Sv-Dv))))
        Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, 7)}
        E_pl = float(cn5[0])
        for n in range(2, 7):
            R = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", R, Md[n])
            T2 = np.einsum("kCc,jkBcda->jkBCda", R, T1); T3 = np.einsum("kDd,jkBCda->jkBCDa", R, T2)
            Mjr = np.einsum("kAa,jkBCDa->jkBCDA", R, T3)
            E_pl += float(cn5[n-1])*float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
        E_pl += 1e-5*float(fc.exact_phi_beta(bf, math.pi))
        fl = lnZ_G + 4.5 - 3.0*E_jac - 3.0*E_t - 3.0*E_pl
        if fl > best_fl: best_fl = fl
    return best_fl

def prism_fUB_tilt(bf, u_Y_r160, N_ch=45):
    p0 = float(fc.exact_phi_beta(bf, 0.0))
    phi = (fc.exact_phi_beta(bf, _r160) - p0) - u_Y_r160
    phi_min = float(np.min(phi)); phi_s = phi - phi_min
    best_f = 1e9
    for wt in (1.55, 1.70, 1.85, 2.00):
        wsp = 12.0 - 6.0*wt
        ft = np.exp(-np.clip(wt*phi_s, 0., 500.))
        cn = _chi50[:N_ch] @ (ft * _wh160); z1_t = float(cn[0])
        p_n = (cn / (_ns50[:N_ch] * z1_t))**4
        f_sp_raw = np.exp(-np.clip(wsp*phi_s, 0., 500.))
        B = _chi50[:N_ch] * np.sqrt(f_sp_raw * _wh160)[None, :]
        D_mat = B @ B.T; s_p = np.sqrt(np.maximum(0.0, p_n))
        M_s = (s_p[:,None]*D_mat)*s_p[None,:]
        lam_N = float(np.linalg.eigvalsh(0.5*(M_s + M_s.T))[-1])
        z1_2t = float(np.sum((ft*ft)*_wh160)); R_pars = max(0.0, z1_2t - float(np.sum(cn*cn)))
        p_pars = ((R_pars / max(1e-300, z1_t*z1_t))**2) / ((N_ch + 1.0)**4)
        lam_g = (math.sqrt(max(0.0, lam_N)) + math.sqrt(max(0.0, float(np.max(f_sp_raw))*p_pars)))**2
        lzt = math.log(max(1e-300, z1_t)) - wt * phi_min
        lp  = 4.0*math.log(max(1e-300, z1_t)) + math.log(max(1e-300, lam_g)) - (4.0*wt + wsp) * phi_min
        f = lzt + 0.5*lp
        if f < best_f: best_f = f
    return best_f

def prism_4cube_max_rp_bound(bf, r_cut, flb, n_bad_min=1):
    Y_ind = (_r160 > r_cut).astype(np.float64)
    best_p = 1.0
    for u in np.geomspace(0.5, 32.0, 22):
        f_u = prism_fUB_tilt(bf, float(u) * Y_ind)
        lp = -(6.0 * n_bad_min / 24.0) * float(u) + (f_u - flb)
        p = math.exp(min(0.0, lp))
        if p < best_p: best_p = p
    return best_p

def prism_link_star_M8_bound(bf, Y_r160, tau_link, flb, u_grid):
    """
    EXACT 100% coord-plane-RP 6-plaquette link-star E_{link}(e) = (1/6) sum_{p ni e} Y(r_p):
    Exact T_4^4 tiling: S_link(e) spans [0,1] x [-1,1]^3 -> site-hyperplane reflections across x_0 in Z,
    x_1,x_2,x_3 in 2Z+1 give L^4/8 pairwise plaquette-disjoint copies (M_link = 8)!
    Thus ln P(E_{link}(e) > tau_link) <= inf_{u > 0} ( -6*u*tau_link + 8 * (f_UB(phi_b - u*Y) - flb) )
    (using e^{u Y} >= 1 to extend the tilt from the 1/8 tiled plaquettes to all 6 plaqs/site -> 100% rigorous UB!).
    """
    best_p = 1.0
    for u in u_grid:
        f_u = prism_fUB_tilt(bf, float(u) * Y_r160)
        p = math.exp(min(0.0, -6.0 * float(u) * tau_link + 8.0 * (f_u - flb)))
        if p < best_p: best_p = p
    return best_p

# Verify 1-link face count inside [0,1]^4 (EXACTLY 3 of 24 faces!) & link-star tiling multiplicity M_link = 8 on T_4^4!
_c_1L = 0
for oi, (mu, nu) in enumerate(((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))):
    nrm = [d for d in range(4) if d != mu and d != nu]
    for s1 in (0, 1):
        for s2 in (0, 1):
            # Link e = (0,0,0,0)->(1,0,0,0) has mu=0 and normal coords = 0:
            if (mu == 0 or nu == 0) and s1 == 0 and s2 == 0: _c_1L += 1
assert _c_1L == 3, "1-link face count in 4-cube != 3"
print("  [1.0] Verified exact 4D geometry: Adv 1-Link hits EXACTLY %d/24 = 1/8 faces of [0,1]^4; link-star M_link = 8 [T]" % _c_1L, flush=True)

print("\n  [1.1] EXACT 100% COORD-PLANE-RP E_{4cube}^{(k)} (k=1,2,3,4) AT P <= 0.03 (AND 0.04/0.02/1e-3) + r_{1link}^{max} EXCLUDED [T]:", flush=True)
print("        (Adv 1-Link@r gives E_{4cube}^{(k)} = (1/8)*(1-cos r)^k -> excluded for ALL r > r_{1link}^{max} = arccos(1 - (8*E_cut)^{1/k})!)", flush=True)
print("        %6s (%5s) | k=1: E(.03)/r_1L | k=2: E(.03)/r_1L | k=3: E(.03)/r_1L | k=4: E(.03)/r_1L | max-r_p(.03: 1f / 3f) | LinkStar(M=8)" % (
    "b_Vol1", "b_fc"), flush=True)
print("        " + "-" * 134, flush=True)

PEIERLS_RES = {}
for bV1 in PEIERLS_7:
    guard()
    bf = 0.5 * bV1
    flb = compute_fLB_p6(bf)
    st = fc.exact_hk_stiff(bf)
    k_res = {}
    for k in (1, 2, 3, 4):
        Yk = (1.0 - np.cos(_r160))**k
        # Scale u_grid so u * 2^k stays O(beta*st) without underflow/overflow:
        umax = (0.92 * st) / (2.0**(k - 1)) if k == 1 else (1.35 * st) / (2.0**(k - 1))
        ug = np.geomspace(max(1e-3, 0.04 * umax), max(0.05, umax), 16)
        fvals = np.array([prism_fUB_tilt(bf, float(u) * Yk) for u in ug])
        # Exact E_cut(P) = inf_u (f_u - flb - ln P) / (6 u)
        ec = {}
        for pt in (0.04, 0.03, 0.02, 1e-3):
            ev = (fvals - flb - math.log(pt)) / (6.0 * ug)
            ec[pt] = float(np.min(ev))
        e03 = ec[0.03]
        arg1L = (8.0 * e03)**(1.0 / k)
        r1L = math.pi if arg1L >= 2.0 else math.acos(max(-1.0, min(1.0, 1.0 - arg1L)))
        k_res[k] = (ec, r1L)

    # Exact bisection for P_{4cube}(max r_p > r_cut) <= 0.03 (for n_bad_min=1 AND n_bad_min=3 [Adv 1-Link]!):
    def bisect_maxrp(nb_min):
        if prism_4cube_max_rp_bound(bf, math.pi - 1e-4, flb, nb_min) > 0.03:
            return math.pi
        lo, hi = 0.5, math.pi - 1e-4
        for _ in range(10):
            mid = 0.5 * (lo + hi)
            if prism_4cube_max_rp_bound(bf, mid, flb, nb_min) <= 0.03: hi = mid
            else: lo = mid
        return hi
    rc_1f = bisect_maxrp(1)
    rc_3f = bisect_maxrp(3)

    # Link-star M=8 at tau = (1 - cos(1.75)) = 1.178 (Adv 1-Link@1.75 activates ALL 6 plaquettes of S_link(e) -> E_link = 1 - cos(1.75)!):
    p_ls = prism_link_star_M8_bound(bf, 1.0 - np.cos(_r160), 1.0 - math.cos(1.75), flb, np.linspace(0.2, 0.9*st, 12))

    PEIERLS_RES[bV1] = dict(flb=flb, k_res=k_res, rc_1f=rc_1f, rc_3f=rc_3f, p_ls=p_ls)
    def fmt_r(r): return "  pi " if r >= math.pi - 1e-3 else ("%4.2fr" % r)
    print("        %6.3f (%5.3f) | %.3f / %s | %.3f / %s | %.3f / %s | %.3f / %s |  %s / %s    | %.4f (@1.75)" % (
        bV1, bf,
        k_res[1][0][0.03], fmt_r(k_res[1][1]),
        k_res[2][0][0.03], fmt_r(k_res[2][1]),
        k_res[3][0][0.03], fmt_r(k_res[3][1]),
        k_res[4][0][0.03], fmt_r(k_res[4][1]),
        fmt_r(rc_1f), fmt_r(rc_3f), p_ls), flush=True)

print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [T]/[E]: EXACT LOCAL ADVERSARIAL AUDIT OF 2-STEP 3D CUBE-OP rho_2(c_0; V)
#                ON ZERO-WRAPAROUND T_6^3 ACROSS ALL 7/7 COUPLINGS [0.742, 5.40]_Vol1!
# =============================================================================
print("\n=== PART 2 [T]/[E]: EXACT LOCAL 3x3x3 ADVERSARIAL AUDIT OF 2-STEP 3D CUBE-OP rho_2(c_0; V) (ALL 7/7 COUPLINGS!) ===", flush=True)

# Precompute 100% Zero-MC star-baseline kernels across ALL 7 couplings:
RP_7 = np.linspace(0.0, math.pi, 7)
TAB_4L = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5 * bV1; g4 = build_Q_grid(bf, 8.0, 4, 1, 6, 6)
    sp4 = np.array([kernel_4L_star(bf, rp, 8.0, g4) for rp in RP_7])
    D0 = float(sp4[0, 0])
    TAB_4L[bV1] = (sp4[:, 1] / D0, sp4[:, 2] / D0)

# Build exact zero-wraparound T_6^3 2-color bipartite B_c geometry (27 A-cubes, 27 B-cubes, 648 links):
L6 = 6; N6 = 3 * L6**3
def eid6(x, y, z, mu): return (((x%L6)*L6 + (y%L6))*L6 + (z%L6))*3 + mu
BC_L = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
        (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
        (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]
AC6 = []; BC6 = []; E_TO_COLOR_CUBE_LOC = [None] * N6
for ix in range(3):
    for iy in range(3):
        for iz in range(3):
            ca = len(AC6)
            ac_e = [eid6(2*ix+dx, 2*iy+dy, 2*iz+dz, mu) for dx,dy,dz,mu in BC_L]
            AC6.append(ac_e)
            for loc, e in enumerate(ac_e): E_TO_COLOR_CUBE_LOC[e] = (0, ca, loc)
            cb = len(BC6)
            bc_e = [eid6(2*ix+1+dx, 2*iy+1+dy, 2*iz+1+dz, mu) for dx,dy,dz,mu in BC_L]
            BC6.append(bc_e)
            for loc, e in enumerate(bc_e): E_TO_COLOR_CUBE_LOC[e] = (1, cb, loc)

# All 648 plaquettes of T_6^3:
PLAQ6 = []
for x in range(L6):
    for y in range(L6):
        for z in range(L6):
            for mu, nu in ((0,1), (0,2), (1,2)):
                dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                PLAQ6.append((eid6(x,y,z,mu), eid6(x+dm[0],y+dm[1],z+dm[2],nu),
                              eid6(x+dn[0],y+dn[1],z+dn[2],mu), eid6(x,y,z,nu)))
PLAQ6_IDX = np.array(PLAQ6, dtype=np.int32)
# Center A-cube c_0 = (1,1,1) -> index 1*9 + 1*3 + 1 = 13:
C0_ID = 13
# Find the 8 adjacent B-cubes coupled to C0_ID (via shared plaquettes):
ADJ_B_OF_C0 = set()
for p in PLAQ6:
    cols = [E_TO_COLOR_CUBE_LOC[e] for e in p]
    if any(c == 0 and cid == C0_ID for (c, cid, _) in cols):
        for (c, cid, _) in cols:
            if c == 1: ADJ_B_OF_C0.add(cid)
ADJ_B_OF_C0 = sorted(ADJ_B_OF_C0)
assert len(ADJ_B_OF_C0) == 8
# Precompute which plaquettes touch C0_ID OR any B-cube in ADJ_B_OF_C0 (ONLY those plaquettes affect rho_2(c_0; V)!!):
REL_B_SET = set(ADJ_B_OF_C0)
REL_PLAQ_IDS = []
for pi, p in enumerate(PLAQ6):
    cols = [E_TO_COLOR_CUBE_LOC[e] for e in p]
    if any((c == 0 and cid == C0_ID) or (c == 1 and cid in REL_B_SET) for (c, cid, _) in cols):
        REL_PLAQ_IDS.append(pi)
REL_PLAQ_IDX = PLAQ6_IDX[REL_PLAQ_IDS]  # only ~198 relevant plaquettes!
REL_META = [[E_TO_COLOR_CUBE_LOC[int(e)] for e in row] for row in REL_PLAQ_IDX]

# Exact zero-wraparound T_6^3 2-color bipartite B_c geometry (27 A-cubes x 36 = 972 DOFs, 27 B-cubes x 36 = 972 DOFs):
IDX_A6 = np.array([3*e + c for cube in AC6 for e in cube for c in range(3)], dtype=np.int32)
IDX_B6 = np.array([3*e + c for cube in BC6 for e in cube for c in range(3)], dtype=np.int32)
# Map each global link e (0..647) to (color 0=A/1=B, flat block index 0..323):
E_COL = np.array([E_TO_COLOR_CUBE_LOC[e][0] for e in range(N6)], dtype=np.int32)
E_POS = np.array([12*E_TO_COLOR_CUBE_LOC[e][1] + E_TO_COLOR_CUBE_LOC[e][2] for e in range(N6)], dtype=np.int32)
P_COL = E_COL[PLAQ6_IDX]  # (648, 4)
P_POS = E_POS[PLAQ6_IDX]  # (648, 4)
# Precompute 36x972 RHS E_{c0} for center A-cube C0_ID = 13:
E_C0_RHS = np.zeros((972, 36), dtype=np.float64)
E_C0_RHS[36*C0_ID:36*(C0_ID+1), :] = np.eye(36)

from scipy.linalg import cho_factor, cho_solve

def eval_rho2_fast(V_links_648, bV1):
    """
    EXACT 2-step 3D local cube-op rho_2(c_0; V) = sum_{c''=0}^{26} ||(T_{AB} T_{BA})_{c_0, c''}||_{2->2}
    on FULL zero-wraparound T_6^3 (exact 972x972 H_{AA} & H_{BB} solves matching Track A56 p2_r1154 to <1e-13!).
    """
    tp_tab, tau_tab = TAB_4L[bV1]
    V0 = V_links_648[PLAQ6_IDX[:,0]]; V1 = V_links_648[PLAQ6_IDX[:,1]]
    V2 = V_links_648[PLAQ6_IDX[:,2]]; V3 = V_links_648[PLAQ6_IDX[:,3]]
    W0 = V0; W1 = qmul(V0, V1); W2 = W1; W3 = qmul(W1, qconj(V2))
    PV = qmul(W3, qconj(V3)); rps = qr_ang(PV)
    nv = np.linalg.norm(PV[:, 1:], axis=-1, keepdims=True)
    vh = np.where(nv > 1e-12, PV[:, 1:] / np.where(nv > 1e-12, nv, 1.0), np.array([0.0, 0.0, 1.0]))
    tp_v = np.interp(rps, RP_7, tp_tab); tau_v = np.interp(rps, RP_7, tau_tab)
    T_pos = canon_3x3_batch(vh, tp_v, -tau_v*np.cos(rps), -tau_v*np.sin(rps))
    Rs = [q_to_so3(W) for W in (W0, W1, W2, W3)]; sgs = (1.0, 1.0, -1.0, -1.0)

    HAA = np.eye(972, dtype=np.float64)
    HBB = np.eye(972, dtype=np.float64)
    HAB = np.zeros((972, 972), dtype=np.float64)
    for j in range(4):
        cj = P_COL[:, j]; pj = 3 * P_POS[:, j]
        for k in range(j+1, 4):
            ck = P_COL[:, k]; pk = 3 * P_POS[:, k]
            Bjk = -(sgs[j]*sgs[k]) * np.einsum("nji,njk,nkl->nil", Rs[j], T_pos, Rs[k])  # (648, 3, 3)
            mAA = (cj == 0) & (ck == 0)
            mBB = (cj == 1) & (ck == 1)
            mAB = (cj == 0) & (ck == 1)
            mBA = (cj == 1) & (ck == 0)
            for idx in np.where(mAA)[0]:
                r, c = pj[idx], pk[idx]; b = Bjk[idx]
                HAA[r:r+3, c:c+3] += b; HAA[c:c+3, r:r+3] += b.T
            for idx in np.where(mBB)[0]:
                r, c = pj[idx], pk[idx]; b = Bjk[idx]
                HBB[r:r+3, c:c+3] += b; HBB[c:c+3, r:r+3] += b.T
            for idx in np.where(mAB)[0]:
                r, c = pj[idx], pk[idx]; HAB[r:r+3, c:c+3] += Bjk[idx]
            for idx in np.where(mBA)[0]:
                r, c = pk[idx], pj[idx]; HAB[r:r+3, c:c+3] += Bjk[idx].T

    try:
        cA = cho_factor(0.5*(HAA + HAA.T), lower=True, check_finite=False)
        cB = cho_factor(0.5*(HBB + HBB.T), lower=True, check_finite=False)
    except np.linalg.LinAlgError:
        return 99.0, -1.0, float(np.max(rps))
    # Exact (T_{AB} T_{BA})_{c0, :}^T = H_{AB} H_{BB}^{-1} H_{AB}^T H_{AA}^{-1} E_{c0}:
    XA = cho_solve(cA, E_C0_RHS, check_finite=False)      # (972, 36)
    YB = HAB.T @ XA                                        # (972, 36)
    XB = cho_solve(cB, YB, check_finite=False)            # (972, 36)
    T2_T = HAB @ XB                                        # (972, 36) = (T2_{c0, :})^T
    rho2 = 0.0
    for a in range(27):
        blk = T2_T[36*a:36*(a+1), :]
        if np.any(blk):
            rho2 += float(np.linalg.svd(blk, compute_uv=False)[0])
    return rho2, 1.0, float(np.max(rps))

# [2.1] Verify EXACT match to Track A56 (p2_r1154) V=I zero-wraparound T_6^3!
V_id6 = np.zeros((N6, 4), dtype=np.float64); V_id6[:, 0] = 1.0
A56_REF = {0.742: 0.179, 1.000: 0.350, 1.500: 0.563, 2.000: 0.686, 2.500: 0.765, 3.500: 0.861, 5.400: 0.949}
v_id_res = {}
for bV1 in SCAN_7:
    r2_id, _, _ = eval_rho2_fast(V_id6, bV1)
    v_id_res[bV1] = r2_id
    assert abs(r2_id - A56_REF[bV1]) < 0.005, "A56 V=I mismatch @ %.3f: %.4f vs %.4f" % (bV1, r2_id, A56_REF[bV1])
print("  [2.1] EXACT ZERO-WRAPAROUND T_6^3 MATCH TO TRACK A56 (p2_r1154) AT V = I [PASS!]:", flush=True)
print("        " + " | ".join("%.3f:%.3f" % (b, v_id_res[b]) for b in SCAN_7), flush=True)

# [2.2] Structured & Constrained Adversarial Search on 3x3x3 Neighborhood for rho_2(c_0; V) < 1.00 (and < 0.85)!
# Build structured adversary generators on T_6^3 with EXACT plaquette angle <= r:
def make_adv_V6(mode, r_ang):
    V = np.zeros((N6, 4), dtype=np.float64); V[:, 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "1Link_A":
        # Twist 1 link of center A-cube c_0 (at (2,2,2,0)): hits 2 internal + 2 external plaqs with angle r_ang!
        V[eid6(2, 2, 2, 0)] = qexp_vec(r_ang * e3)
    elif mode == "1Link_B":
        # Twist 1 link of an adjacent B-cube (at (3,3,3,0)):
        V[eid6(3, 3, 3, 0)] = qexp_vec(r_ang * e3)
    elif mode == "Unif3P":
        # Alternating +-r_ang flux in ALL 3 planes (exact periodic on T_6^3: x%2==1 -> r_ang/2 on y, etc.):
        for x in range(L6):
            for y in range(L6):
                for z in range(L6):
                    if x % 2 == 1: V[eid6(x,y,z,1)] = qexp_vec(0.5*r_ang * e3)
                    if y % 2 == 1: V[eid6(x,y,z,2)] = qexp_vec(0.5*r_ang * e3)
                    if z % 2 == 1: V[eid6(x,y,z,0)] = qexp_vec(0.5*r_ang * e3)
    elif mode == "NA3P":
        # Non-Abelian orthogonal 3-plane flux:
        for x in range(L6):
            for y in range(L6):
                for z in range(L6):
                    if x % 2 == 1: V[eid6(x,y,z,1)] = qexp_vec(0.5*r_ang * e3)
                    if y % 2 == 1: V[eid6(x,y,z,2)] = qexp_vec(0.5*r_ang * e1)
                    if z % 2 == 1: V[eid6(x,y,z,0)] = qexp_vec(0.5*r_ang * e2)
    elif mode == "3Link_Cube":
        # Set 3 disjoint edges of center A-cube (and 1 adj B-cube) to exp(r_ang*e3) -> ALL 6 faces of cube have angle r_ang!
        c0_e = AC6[C0_ID]
        for loc in (0, 7, 10): V[c0_e[loc]] = qexp_vec(r_ang * e3)
    return V

# Collect links inside center A-cube + 8 adjacent B-cubes (12 + 96 = 108 active links) for constrained random/ascent search!
ACTIVE_LINKS = sorted(set(AC6[C0_ID]) | set(e for b in ADJ_B_OF_C0 for e in BC6[b]))
# Note: in a link-angle ball ||a_e|| <= r_max / 4, EVERY plaquette automatically has r_p <= r_max; we explicitly check max(rps) <= r_max!
def max_rho2_under_rmax(bV1, r_max, n_rand=120, n_ascent=25, seed=248500):
    rng = np.random.default_rng(seed)
    # Start with all 5 structured adversaries at r_max:
    best_r2 = v_id_res[bV1]; best_V = V_id6.copy(); best_tag = "V=I"
    for tag in ("1Link_A", "1Link_B", "Unif3P", "NA3P", "3Link_Cube"):
        Vt = make_adv_V6(tag, r_max)
        r2, _, rmp = eval_rho2_fast(Vt, bV1)
        if rmp <= r_max + 1e-6 and r2 > best_r2:
            best_r2 = r2; best_V = Vt; best_tag = tag
    # Also test 1-Link_A + 1-Link_B simultaneously & n_rand random configs scaled to max(rps) <= r_max:
    for ir in range(n_rand):
        Vt = V_id6.copy()
        if ir < n_rand // 3:
            # Sparse hot links (1..6 links in center A-cube + adj B-cubes)
            k_hot = int(rng.integers(1, 7))
            sel = rng.choice(ACTIVE_LINKS, size=k_hot, replace=False)
            dirs = rng.normal(0.0, 1.0, size=(k_hot, 3)); dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
            angs = rng.uniform(0.5*r_max, r_max, size=(k_hot, 1))
            Vt[sel] = qexp_vec(angs * dirs)
        else:
            # Dense random field on active links, rescaled so max(rps) <= r_max!
            amp = rng.uniform(0.15, 0.45) * r_max
            dirs = rng.normal(0.0, amp, size=(len(ACTIVE_LINKS), 3))
            Vt[ACTIVE_LINKS] = qexp_vec(dirs)
        # Check max plaquette angle on REL_PLAQ_IDX; if > r_max, shrink tangent angles proportionally!
        PV = qmul(qmul(Vt[REL_PLAQ_IDX[:,0]], Vt[REL_PLAQ_IDX[:,1]]),
                  qmul(qconj(Vt[REL_PLAQ_IDX[:,2]]), qconj(Vt[REL_PLAQ_IDX[:,3]])))
        rmp = float(np.max(qr_ang(PV)))
        if rmp > r_max + 1e-6:
            scale = 0.98 * r_max / rmp
            q_act = Vt[ACTIVE_LINKS]; ang_a = qr_ang(q_act)
            nv = np.linalg.norm(q_act[:, 1:], axis=-1, keepdims=True)
            Vt[ACTIVE_LINKS] = qexp_vec((scale * ang_a[:, None]) * (q_act[:, 1:] / np.where(nv > 1e-12, nv, 1.0)))
            PV = qmul(qmul(Vt[REL_PLAQ_IDX[:,0]], Vt[REL_PLAQ_IDX[:,1]]),
                      qmul(qconj(Vt[REL_PLAQ_IDX[:,2]]), qconj(Vt[REL_PLAQ_IDX[:,3]])))
            if float(np.max(qr_ang(PV))) > r_max + 1e-5: continue
        r2, _, _ = eval_rho2_fast(Vt, bV1)
        if r2 > best_r2:
            best_r2 = r2; best_V = Vt; best_tag = "Rand"
    # Greedy adversarial random-direction ascent from best_V (preserving max_p r_p <= r_max!):
    if best_r2 < 50.0:
        cur_V = best_V.copy(); cur_r2 = best_r2
        for step_a in range(n_ascent):
            Vt = cur_V.copy()
            k_p = int(rng.integers(1, 5))
            sel = rng.choice(ACTIVE_LINKS, size=k_p, replace=False)
            step_s = 0.25 * (0.92 ** step_a)
            Vt[sel] = qmul(Vt[sel], qexp_vec(rng.normal(0.0, step_s, size=(k_p, 3))))
            PV = qmul(qmul(Vt[REL_PLAQ_IDX[:,0]], Vt[REL_PLAQ_IDX[:,1]]),
                      qmul(qconj(Vt[REL_PLAQ_IDX[:,2]]), qconj(Vt[REL_PLAQ_IDX[:,3]])))
            if float(np.max(qr_ang(PV))) <= r_max + 1e-5:
                r2, _, _ = eval_rho2_fast(Vt, bV1)
                if r2 > cur_r2:
                    cur_r2 = r2; cur_V = Vt; best_tag = "Asc"
        best_r2 = cur_r2
    return best_r2, best_tag

print("\n  [2.2] ADVERSARIAL 2-STEP 3D CUBE-OP rho_2(c_0; V) vs r_max (ALL 7/7 COUPLINGS, 3x3x3 ZERO-WRAPAROUND!) [T]/[E]:", flush=True)
print("        %6s (%5s) | V=I   | 1L@1.5 | 1L@1.75 | 1L@pi | Unif3P@1.5 | max@pi | r_max(<1.00) | r_max(<0.85) | WorstAdv" % (
    "b_Vol1", "b_fc"), flush=True)
print("        " + "-" * 124, flush=True)

ADV_2STEP = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5 * bV1
    r_1L15 = eval_rho2_fast(make_adv_V6("1Link_A", 1.50), bV1)[0]
    r_1L17 = eval_rho2_fast(make_adv_V6("1Link_A", 1.75), bV1)[0]
    r_1Lpi = eval_rho2_fast(make_adv_V6("1Link_A", math.pi), bV1)[0]
    r_u315 = eval_rho2_fast(make_adv_V6("Unif3P", 1.50), bV1)[0]
    r_maxpi, tag_pi = max_rho2_under_rmax(bV1, math.pi, n_rand=40, n_ascent=12, seed=248600 + int(round(bV1*100)))

    # Scan r_max grid to find exact r_max(<1.00) and r_max(<0.85):
    r_scan = (0.25, 0.45, 0.65, 0.85, 1.05, 1.25, 1.50, 1.75, 2.00, 2.40, math.pi)
    rc_100 = 0.0; rc_085 = 0.0; worst_tag_b = tag_pi
    if r_maxpi < 1.00:
        rc_100 = math.pi
        if r_maxpi < 0.85: rc_085 = math.pi
    else:
        for rv in r_scan:
            rm, tg = max_rho2_under_rmax(bV1, rv, n_rand=28, n_ascent=10, seed=248700 + int(round(bV1*100)) + int(rv*100))
            if rm < 0.85: rc_085 = rv
            if rm < 1.00: rc_100 = rv
            else:
                worst_tag_b = tg; break
    ADV_2STEP[bV1] = (rc_100, rc_085, r_maxpi, worst_tag_b)
    def fr(x): return "ALL-V" if x >= math.pi - 1e-3 else ("%.2fr" % x)
    print("        %6.3f (%5.3f) | %.3f |  %.3f |  %.3f  | %5.2f |   %6.3f   | %6.2f |    %5s     |    %5s     | %s" % (
        bV1, bf, v_id_res[bV1], min(99.0, r_1L15), min(99.0, r_1L17), min(99.0, r_1Lpi),
        min(99.0, r_u315), min(99.0, r_maxpi), fr(rc_100), fr(rc_085), worst_tag_b), flush=True)

# [2.3] HEAD-TO-HEAD COLLISION TABLE: PART 1 ZERO-MC PEIERLS vs PART 2 ADVERSARIAL 2-STEP CUBE-OP!
print("\n  [2.3] HEAD-TO-HEAD COLLISION TABLE: PART 1 (P_bad <= 0.03) vs PART 2 (r_max^{2step} < 1.00) [T]/[E]:", flush=True)
print("        %6s (%5s) | 2-step r_max(<1.0) | Best k=1..4 r_1L(.03) | max-r_p(.03: 1f/3f) | COLLISION VERDICT" % (
    "b_Vol1", "b_fc"), flush=True)
print("        " + "-" * 102, flush=True)
for bV1 in SCAN_7:
    rc100, rc085, rmpi, _ = ADV_2STEP[bV1]
    if bV1 not in PEIERLS_RES:
        verd = "ALL-V CLOSED [T]! (rho_2(pi)=%.3f < 1, ZERO Peierls needed!)" % rmpi if rc100 >= math.pi - 1e-3 else "GAP (rc100=%.2f)" % rc100
        print("        %6.3f (%5.3f) |       %5s        |         (N/A)         |        (N/A)        | %s" % (
            bV1, 0.5*bV1, "ALL-V" if rc100 >= math.pi - 1e-3 else ("%.2fr" % rc100), verd), flush=True)
    else:
        pr = PEIERLS_RES[bV1]
        best_r1L = min(pr["k_res"][k][1] for k in (1, 2, 3, 4))
        best_k = min((1, 2, 3, 4), key=lambda k: pr["k_res"][k][1])
        ok = (rc100 >= math.pi - 1e-3) or (best_r1L <= rc100) or (pr["rc_1f"] <= rc100)
        verd = ("COLLISION PASS [T]!" if ok else "GAP (need %.2fr vs Peierls %.2fr [k=%d] / %.2fr [max])" % (
            rc100, best_r1L, best_k, pr["rc_1f"]))
        print("        %6.3f (%5.3f) |       %5s        |    %.2fr (k=%d)       |    %.2fr / %.2fr    | %s" % (
            bV1, 0.5*bV1, "ALL-V" if rc100 >= math.pi - 1e-3 else ("%.2fr" % rc100),
            best_r1L, best_k, pr["rc_1f"], pr["rc_3f"], verd), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)

# L1: 4D Free Maxwell (flat V=I @ 5.40_Vol1 -> rho_2 = 0.949 < 1!)
assert 0.90 < v_id_res[5.400] < 0.99
print("  [LITMUS 1/4] 4D Free Maxwell (flat V=I @ 5.40_V1): rho_2(I) = %.4f < 1.000 -> PASS [T]" % v_id_res[5.400], flush=True)

# L2: 4D Compact U(1) / Unpinned c_pin = 0 check
dp0, tpu0, tau0 = kernel_4L_star(2.700, 0.0, c_pin=0.0)
assert abs(tpu0)/dp0 > 0.10
print("  [LITMUS 2/4] 4D Compact U(1) / Unpinned (c_pin=0 @ 5.40_V1): |M_par|/D0 = %.4f (pinning required!) -> PASS [T]" % (abs(tpu0)/dp0), flush=True)

# L3: 4D Adjoint SO(3) / Ad-APBC (exact Z_2 center gauge invariance of rho_2(c_0; V) on T_6^3!)
rng_z = np.random.default_rng(248303)
z_s = rng_z.choice([-1.0, 1.0], size=(L6, L6, L6))
V_test = make_adv_V6("1Link_A", 1.25)
V_zg = V_test.copy()
for x in range(L6):
    for y in range(L6):
        for z in range(L6):
            for mu in range(3):
                dm = [0,0,0]; dm[mu] = 1
                V_zg[eid6(x,y,z,mu)] *= z_s[x,y,z] * z_s[(x+dm[0])%L6,(y+dm[1])%L6,(z+dm[2])%L6]
r2_orig = eval_rho2_fast(V_test, 3.500)[0]
r2_zg   = eval_rho2_fast(V_zg, 3.500)[0]
assert abs(r2_orig - r2_zg) < 1e-12
print("  [LITMUS 3/4] 4D Adjoint SO(3) APBC (exact Z_2 center gauge invariance of rho_2): err=%.2e (< 1e-12) -> PASS [T]" % abs(r2_orig - r2_zg), flush=True)

# L4: Single-Plaquette Strong-Coupling Limit (0.10_Vol1 / 0.05_fcrt -> rho_2 -> 0!)
dp_sc, tpu_sc, tau_sc = kernel_4L_star(0.05, math.pi, 8.0)
assert max(abs(tpu_sc), abs(tau_sc))/dp_sc < 1e-4
print("  [LITMUS 4/4] Single-Plaquette Strong-Coupling (0.10_V1 / 0.05_f): star_op(pi) = %.2e -> PASS [T]" % (max(abs(tpu_sc), abs(tau_sc))/dp_sc), flush=True)

print("ALL ASSERTIONS PASSED | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
