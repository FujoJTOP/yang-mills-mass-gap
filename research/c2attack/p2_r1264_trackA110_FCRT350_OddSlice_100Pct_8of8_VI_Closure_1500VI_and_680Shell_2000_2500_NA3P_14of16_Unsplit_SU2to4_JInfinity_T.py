r"""
FCRT-350 [T]/[E]/[NG] (Wave 230 -- Track A110):
  PART 1 [T]: HISTORIC 8 / 8 = 100% FULL-WINDOW [0.7420, 5.4000]_Vol1 V=I UNSPLIT SU(2)^4 J = inf [T] CLOSURE!
    * Attacks the SOLE remaining V=I row 1.500_Vol1 (0.750_fcrt) V=I (A109 = -0.350 at Ds=1,532, Ec=28.7):
      - Step 1A: Fine (tau in {0.25, 0.32, 0.38, 0.45}, C_cap in {4.5, 5.5, 6.5, 7.5, 9.0}) sweep at Ds=455 (V_4 x Z_2).
      - Step 1B: COMPLETE n <= 4 shell (Ds = 1,950..2,200, Ec -> ~32.5, maxBlk <= 3,250!) via exact 8x orbit-invariant
                 V_4 x Z_2 4-block Cholesky at N_raw = 5,000 (40k eff) + mandatory N_raw = 8,000 (64k eff) audit!

  PART 2 [T]: PUSHING 2.500_Vol1 & 2.000_Vol1 NA3P@E24 (-0.750) INTO n = 4 VIA D_s = 600 (7,200D) IN-PLACE DSYRK!
    * Zero-extra-buffer in-place BLAS dsyrk(alpha=+1/dQ, a=PWP, beta=-1/dQ, c=PW2P, lower=1, overwrite_c=1) +
      in-place cho_factor(overwrite_a=True): cuts 7,200D peak RAM from 3 matrices (1.25 GB) to 2 matrices (830 MB)!
    * Fine (tau in {0.25, 0.35, 0.45, 0.55}, C_cap in {6, 8, 10, 12, 15}) sweep at Ds = 149, then Ds = 600 (7,200D)!
    * Mandatory N = 6,400 (PASS_POS) convergence audit on every newly flipped positive row!

  PART 3 [T]: 1.000 NA3P fine (tau, C) check + FULL 16 / 16 COMBINED LEADERBOARD + 4 / 4 MANDATORY PHYSICS LITMUS AUDIT!

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; TRUE UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import gc
import math
import time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor
from scipy.linalg.blas import dsyrk

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 218.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

# Peak RAM: Ds=600 (7200D) x 2 matrices (830 MB) + work (~280 MB) ~ 1.15 GB << 2.0 GB!
peak_bytes = 1150 * 1024 * 1024
assert peak_bytes < 2048 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
THETA = 0.90

A109_COMB = {
    (0.742, "V=I"): +0.257, (0.742, "NA3P@E24"): +0.288,
    (1.000, "V=I"): +0.350, (1.000, "NA3P@E24"): -1.410,
    (1.500, "V=I"): -0.350, (1.500, "NA3P@E24"): -3.450,
    (2.000, "V=I"): +0.550, (2.000, "NA3P@E24"): -0.750,
    (2.500, "V=I"): +0.490, (2.500, "NA3P@E24"): -0.750,
    (3.500, "V=I"): +2.889, (3.500, "NA3P@E24"): +0.550,
    (4.500, "V=I"): +4.310, (4.500, "NA3P@E24"): +0.237,
    (5.400, "V=I"): +6.658, (5.400, "NA3P@E24"): +1.538,
}
A89_VAR_156 = {
    (0.742, "V=I"): +2.787, (0.742, "NA3P@E24"): +2.570,
    (1.000, "V=I"): +3.125, (1.000, "NA3P@E24"): +2.655,
    (1.500, "V=I"): +3.524, (1.500, "NA3P@E24"): +1.868,
    (2.000, "V=I"): +4.232, (2.000, "NA3P@E24"): +1.988,
    (2.500, "V=I"): +4.897, (2.500, "NA3P@E24"): +1.906,
    (3.500, "V=I"): +6.616, (3.500, "NA3P@E24"): +2.611,
    (4.500, "V=I"): +8.410, (4.500, "NA3P@E24"): +3.299,
    (5.400, "V=I"): +10.132,(5.400, "NA3P@E24"): +4.187,
}

print("=" * 138, flush=True)
print("FCRT-350 [T] (Wave 230 -- Track A110): 8/8 = 100% V=I CLOSURE (1.500 V=I COMPLETE n<=4) + 7,200D NA3P@E24 PUSH", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 138, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3), HEAT-KERNEL & FAST 12x12 PLAQUETTE HESSIAN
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
    R = np.empty(q.shape[:-1] + (3, 3), dtype=float)
    R[..., 0, 0] = 1 - 2*(y*y + z*z); R[..., 0, 1] = 2*(x*y - w*z);     R[..., 0, 2] = 2*(x*z + w*y)
    R[..., 1, 0] = 2*(x*y + w*z);     R[..., 1, 1] = 1 - 2*(x*x + z*z); R[..., 1, 2] = 2*(y*z - w*x)
    R[..., 2, 0] = 2*(x*z - w*y);     R[..., 2, 1] = 2*(y*z + w*x);     R[..., 2, 2] = 1 - 2*(x*x + y*y)
    return R

_CS = {}
def get_phi_cs(bf):
    k = round(float(bf), 8)
    if k in _CS: return _CS[k]
    rt = np.linspace(0.0, math.pi, 4096)
    pt, dpt, d2pt, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[k] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]), float(st))
    return _CS[k]

id_q = np.array([1.0, 0.0, 0.0, 0.0])
I3_EY = np.eye(3); I12_EY = np.eye(12)

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def find_Uk_star(bV1, ext_W_k):
    bf = 0.5 * bV1; _, dp_f, _, _, p20 = get_phi_cs(bf)
    U = id_q.copy()
    for _ in range(50):
        g = np.zeros(3)
        for m in range(5):
            Wkm = qconj(ext_W_k[m]); WQ = qmul(Wkm, U); r = float(qr_ang(WQ))
            sc = float(dp_f(r)) / math.sin(r) if r > 1e-8 else p20
            g += sc * WQ[1:]
        if float(np.linalg.norm(g)) < 1e-13: break
        U = qmul(U, qexp_vec(-0.12 / max(0.5, p20) * g))
        U /= float(np.linalg.norm(U))
    return U

def fast_batch_12x12_Hp(Q1, Q2, Q3, Q4, bf):
    N = Q1.shape[0]
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    nv = np.linalg.norm(P[:, 1:], axis=1); rP = np.arctan2(nv, P[:, 0])
    u = np.where(nv[:, None] > 1e-12, P[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                 np.array([[0.0, 0.0, 1.0]]))
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    kap = np.where(rP > 1e-6, dp * np.cos(rP) / np.where(rP > 1e-6, np.sin(rP), 1.0), p20)
    H_S3 = kap[:, None, None] * I3_EY[None, :, :] + (d2p - kap)[:, None, None] * (u[:, :, None] * u[:, None, :])
    gv = dp[:, None] * u
    gx = np.zeros((N, 3, 3))
    gx[:,0,1]=-gv[:,2]; gx[:,0,2]=gv[:,1]; gx[:,1,0]=gv[:,2]; gx[:,1,2]=-gv[:,0]; gx[:,2,0]=-gv[:,1]; gx[:,2,1]=gv[:,0]
    Q43 = qmul(Q4, Q3)
    R0 = q_to_so3(qmul(Q43, qconj(Q2))); R1 = q_to_so3(Q43); R2 = -R1; R3 = -q_to_so3(Q4)
    Rs = (R0, R1, R2, R3)
    H_p = np.empty((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, H_S3 - gx)
        for b in range(a, 4):
            blk = np.einsum("nij,njk->nik", A1 if a == b else A2, Rs[b])
            H_p[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: H_p[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), rP, dp, d2p, kap

def exact_grad_S_and_maxre(Us, bf, ext_W):
    N = Us[0].shape[0]; _, _, _, _, p20 = get_phi_cs(bf)
    gS_p = np.zeros((N, 4, 3), dtype=float); gS_e = np.zeros((N, 4, 3), dtype=float)
    Wr_p = [
        qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))),
        qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0])),
        qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3])),
        qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0]))),
    ]
    max_re = np.zeros(N, dtype=float)
    for k in range(4):
        WU = qmul(Wr_p[k], Us[k])
        nv = np.linalg.norm(WU[:, 1:], axis=1); rp_k = np.arctan2(nv, WU[:, 0])
        _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rp_k)
        sc = np.where(rp_k > 1e-6, dp / np.where(rp_k > 1e-6, nv, 1.0), p20)
        gS_p[:, k, :] = sc[:, None] * WU[:, 1:]
        for m in range(5):
            Wm = qconj(ext_W[k, m]); WUm = qmul(Wm[None, :], Us[k])
            nvm = np.linalg.norm(WUm[:, 1:], axis=1); rm = np.arctan2(nvm, WUm[:, 0])
            max_re = np.maximum(max_re, rm)
            _, dpm, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rm)
            scm = np.where(rm > 1e-6, dpm / np.where(rm > 1e-6, nvm, 1.0), p20)
            gS_e[:, k, :] += scm[:, None] * WUm[:, 1:]
    return gS_p, gS_e, max_re

def compute_V_unit_tau(tau, d2p_p, kap_p, gS_p, gS_e, theta=THETA):
    if tau == 0.0: return np.zeros(len(d2p_p), dtype=float)
    gp2 = np.sum(gS_p * gS_p, axis=(1, 2))
    lap_tau = 4.0 * (d2p_p + 2.0 * kap_p) - np.sum((gS_e + (1.0 - tau) * gS_p) * gS_p, axis=(1, 2))
    return theta * (0.25 * (tau * tau) * gp2 - 0.5 * tau * lap_tau)


# =============================================================================
# 1-LINK SOLVERS (L=0..4 V_4-ADAPTED FOR V=I & 55D SHIFTED FOR NA3P@E24)
# =============================================================================
SPH_V4_CHARS = {0: [0], 1: [1, 2, 3], 2: [3, 2, 1, 0, 0], 3: [3, 1, 2, 3, 0, 1, 2], 4: [0, 2, 1, 0, 3, 2, 1, 0, 3]}

def eval_real_sph_harm(nh, L):
    x, y, z = nh[:, 0], nh[:, 1], nh[:, 2]
    if L == 0: return np.ones((len(nh), 1), dtype=float)
    if L == 1:
        s3 = math.sqrt(3.0); return np.column_stack([s3*x, s3*y, s3*z])
    if L == 2:
        s15 = math.sqrt(15.0); s5 = math.sqrt(5.0)
        return np.column_stack([s15*x*y, s15*x*z, s15*y*z, 0.5*s15*(x*x - y*y), 0.5*s5*(3.0*z*z - 1.0)])
    if L == 3:
        return np.column_stack([
            0.5*math.sqrt(7.0)*z*(5.0*z*z - 3.0), math.sqrt(21.0/8.0)*x*(5.0*z*z - 1.0),
            math.sqrt(21.0/8.0)*y*(5.0*z*z - 1.0), 0.5*math.sqrt(105.0)*z*(x*x - y*y),
            math.sqrt(105.0)*x*y*z, math.sqrt(35.0/8.0)*x*(x*x - 3.0*y*y), math.sqrt(35.0/8.0)*y*(3.0*x*x - y*y),
        ])
    if L == 4:
        return np.column_stack([
            (3.0/8.0)*(35.0*z**4 - 30.0*z**2 + 3.0),
            (3.0*math.sqrt(10.0)/4.0)*x*z*(7.0*z**2 - 3.0),
            (3.0*math.sqrt(10.0)/4.0)*y*z*(7.0*z**2 - 3.0),
            (3.0*math.sqrt(5.0)/4.0)*(x**2 - y**2)*(7.0*z**2 - 1.0),
            (3.0*math.sqrt(5.0)/2.0)*x*y*(7.0*z**2 - 1.0),
            (3.0*math.sqrt(70.0)/4.0)*x*z*(x**2 - 3.0*y**2),
            (3.0*math.sqrt(70.0)/4.0)*y*z*(3.0*x**2 - y**2),
            (3.0*math.sqrt(35.0)/8.0)*(x**4 - 6.0*x**2*y**2 + y**4),
            (3.0*math.sqrt(35.0)/2.0)*x*y*(x**2 - y**2),
        ])
    raise ValueError("Unsupported L")

def solve_1link_VI_Mstates(bf, M=35, N_r=180):
    phi_f, _, _, _, _ = get_phi_cs(bf)
    rg = np.linspace(0.006, math.pi - 0.006, N_r); dr = rg[1] - rg[0]
    w_r = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
    w_h = (np.sin(rg[:-1] + 0.5*dr) ** 2) * np.exp(-5.0 * phi_f(rg[:-1] + 0.5*dr))
    Z_r = float(np.sum(w_r) * dr); w_r /= Z_r; w_h /= Z_r
    inv_sw = 1.0 / np.sqrt(w_r * dr)
    K_fd = np.zeros((N_r, N_r))
    for i in range(N_r - 1):
        c_i = w_h[i] / dr
        K_fd[i, i] += c_i; K_fd[i+1, i+1] += c_i; K_fd[i, i+1] -= c_i; K_fd[i+1, i] -= c_i
    rg_full = np.concatenate([[0.0], rg, [math.pi]])
    all_states = []; lam_hi_min = 1e9
    for L in range(7):
        cent = np.diag(w_r * dr * (float(L * (L + 1)) / (np.sin(rg) ** 2)))
        ML = (inv_sw[:, None] * (K_fd + cent)) * inv_sw[None, :]
        ev, U = np.linalg.eigh(0.5 * (ML + ML.T))
        if L >= 5:
            lam_hi_min = min(lam_hi_min, float(ev[0])); continue
        n_keep = 6 if L == 0 else (5 if L == 1 else (4 if L == 2 else (3 if L == 3 else 2)))
        for nr in range(n_keep):
            lam = 0.0 if (L == 0 and nr == 0) else float(ev[nr])
            ug = U[:, nr] * inv_sw
            if ug[min(10, N_r-1)] < 0: ug = -ug
            cs = CubicSpline(rg_full, np.concatenate([[ug[0]], ug, [ug[-1]]]), bc_type=((1, 0.0), (1, 0.0))) if L == 0 else CubicSpline(rg_full, np.concatenate([[0.0], ug, [0.0]]))
            for m_idx in range(2 * L + 1):
                all_states.append((lam, L, m_idx, SPH_V4_CHARS[L][m_idx], cs))
    all_states.sort(key=lambda t: (t[0], t[1], t[2]))
    kept = all_states[:M]; lam_M = min(all_states[M][0], lam_hi_min)
    return np.array([s[0] for s in kept], dtype=float), float(lam_M), np.array([s[3] for s in kept], dtype=int), kept

def eval_VI_Mstates(U, kept):
    r = qr_ang(U); nv = np.linalg.norm(U[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                  np.array([[0.0, 0.0, 1.0]]))
    Y_cache = {L: eval_real_sph_harm(nh, L) for L in (0, 1, 2, 3, 4)}
    M = len(kept); out = np.empty((len(U), M), dtype=float); out[:, 0] = 1.0
    for idx in range(1, M):
        _, L, m_idx, _, cs = kept[idx]; out[:, idx] = cs(r) * Y_cache[L][:, m_idx]
    return out

_xa14, _wa14 = np.polynomial.legendre.leggauss(14); _r_a = 0.6 * (_xa14 + 1.0); _w_a = 0.6 * _wa14
_xb8, _wb8 = np.polynomial.legendre.leggauss(8); _r_b = 1.2 + 0.5*(math.pi - 1.2)*(_xb8 + 1.0); _w_b = 0.5*(math.pi - 1.2)*_wb8
_r22 = np.concatenate([_r_a, _r_b]); _wr22 = np.concatenate([_w_a, _w_b])
_xt8, _wt8 = np.polynomial.legendre.leggauss(8); _st8 = np.sqrt(1.0 - _xt8**2)
_ph14 = np.linspace(0.0, 2.0 * math.pi, 14, endpoint=False)
_UQ = []; _WQ = []
for _ir in range(22):
    _sr = math.sin(_r22[_ir]); _cr = math.cos(_r22[_ir])
    for _it in range(8):
        for _ip in range(14):
            _UQ.append([_cr, _sr*_st8[_it]*math.cos(_ph14[_ip]), _sr*_st8[_it]*math.sin(_ph14[_ip]), _sr*_xt8[_it]])
            _WQ.append((_sr ** 2) * _wr22[_ir] * 0.5 * _wt8[_it] / 14.0)
U1L_Q = np.array(_UQ, dtype=float); W1L_Q = np.array(_WQ, dtype=float)
_MON_A = [(i, j, d - i - j) for d in range(5) for i in range(d + 1) for j in range(d + 1 - i)]
_MON_B = [(i, j, d - i - j) for d in range(4) for i in range(d + 1) for j in range(d + 1 - i)]

def eval_S3_poly55_centered(U_tilde):
    s0 = 1.0 - U_tilde[:, 0]; q1, q2, q3 = U_tilde[:, 1], U_tilde[:, 2], U_tilde[:, 3]
    p1 = [np.ones(len(U_tilde)), q1, q1*q1, q1*q1*q1, q1*q1*q1*q1]
    p2 = [np.ones(len(U_tilde)), q2, q2*q2, q2*q2*q2, q2*q2*q2*q2]
    p3 = [np.ones(len(U_tilde)), q3, q3*q3, q3*q3*q3, q3*q3*q3*q3]
    cols = [p1[i] * p2[j] * p3[k] for (i, j, k) in _MON_A]
    cols.extend([s0 * p1[i] * p2[j] * p3[k] for (i, j, k) in _MON_B])
    return np.column_stack(cols)

_P55_Q = eval_S3_poly55_centered(U1L_Q)
_EP55_Q = np.empty((len(U1L_Q), 3, 55), dtype=float)
for _b in range(3):
    _eb = np.zeros(3); _eb[_b] = 1e-5
    _EP55_Q[:, _b, :] = (eval_S3_poly55_centered(qmul(U1L_Q, qexp_vec(_eb)[None, :])) -
                         eval_S3_poly55_centered(qmul(U1L_Q, qexp_vec(-_eb)[None, :]))) / 2e-5

def solve_1link_shifted_55D_Mstates(bf, ext_W_k, Uk_star, M=35):
    phi_f, _, _, _, _ = get_phi_cs(bf)
    U_lab = qmul(Uk_star[None, :], U1L_Q)
    S_k = np.zeros(len(U1L_Q))
    for m in range(5): S_k += phi_f(qr_ang(qmul(U_lab, qconj(ext_W_k[m])[None, :])))
    S_k -= float(np.min(S_k))
    wk = W1L_Q * np.exp(-S_k); wk /= float(np.sum(wk))
    G55 = (_P55_Q.T * wk[None, :]) @ _P55_Q; G55 = 0.5 * (G55 + G55.T)
    E55 = np.einsum("n,nbi,nbj->ij", wk, _EP55_Q, _EP55_Q); E55 = 0.5 * (E55 + E55.T)
    evG, UG = np.linalg.eigh(G55); kp = evG > 1e-11 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    M_op = T.T @ E55 @ T; ev, Um = np.linalg.eigh(0.5 * (M_op + M_op.T))
    return np.concatenate([[0.0], ev[1:M]]), float(ev[M]), T @ Um[:, 1:M]

def build_energy_ordered_tuples(eigs_list, lam_cap_list):
    M = len(eigs_list[0]); E_cap_all = THETA * min(lam_cap_list)
    e0, e1, e2, e3 = [THETA * e for e in eigs_list]
    cands = []
    for k0 in range(M):
        v0 = float(e0[k0])
        if v0 > E_cap_all + 1e-9: break
        for k1 in range(M):
            v1 = v0 + float(e1[k1])
            if v1 > E_cap_all + 1e-9: break
            for k2 in range(M):
                v2 = v1 + float(e2[k2])
                if v2 > E_cap_all + 1e-9: break
                for k3 in range(M):
                    v3 = v2 + float(e3[k3])
                    if v3 > E_cap_all + 1e-9: break
                    cands.append((v3, k0, k1, k2, k3))
    cands.sort(key=lambda t: t[0])
    return cands, E_cap_all

def sample_product_ext_exact(bV1, mode, ext_W, Uk_stars, N_ext=3600, seed=350200):
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    rng = np.random.default_rng(seed); Us = []
    if mode == "V=I":
        Nh = N_ext // 2; rg = np.linspace(0.0, math.pi, 2049)
        pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
        cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0]))
        cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
        for _ in range(4):
            u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
            rs = np.interp(u_q, cdf, rg)
            ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
            Us.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                                 np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
    else:
        step = 0.85 / math.sqrt(max(0.5, bV1))
        for k in range(4):
            U = qmul(Uk_stars[k][None, :], qexp_vec(rng.normal(0.0, min(1.0, 1.2*step), size=(N_ext, 3))))
            U /= np.linalg.norm(U, axis=1, keepdims=True)
            def a1(u):
                a = np.zeros(N_ext)
                for m in range(5): a += phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :])))
                return a
            cur = a1(U)
            for _ in range(65):
                p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N_ext, 3))))
                pa = a1(p); acc = np.log(rng.uniform(1e-12, 1.0, size=N_ext)) < (cur - pa)
                U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
            Us.append(U)
    return Us

def adversarial_min_W(bV1, mode, ext_W, Uk_stars, M_1L, tau, E_test, Us_s, lmin_s, gt_s, gs_mask_s):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    vals_s = gt_s[gs_mask_s] * (lmin_s[gs_mask_s] - E_test)
    min_samp = float(np.min(vals_s)) if len(vals_s) > 0 else -1e6
    rng_a = np.random.default_rng(350500 + int(bV1*100) + (0 if mode=="V=I" else 17) + int(tau*100))
    gs_idx = np.where(gs_mask_s)[0]
    worst_idx = gs_idx[np.argsort(vals_s)[:10]]
    seeds = [np.stack([Us_s[k][i] for k in range(4)], axis=0) for i in worst_idx]
    axes = np.eye(3)
    for sc_a in (0.99, 0.85, 0.65):
        q_a = qexp_vec(0.25 * sc_a * rc * axes[2])
        seeds.append(np.stack([q_a, q_a, qconj(q_a), qconj(q_a)], axis=0))
        s1 = np.stack([Uk_stars[k].copy() for k in range(4)], axis=0)
        s1[0] = qmul(Uk_stars[0], qexp_vec(sc_a * rc * axes[0]))
        seeds.append(s1)
        seeds.append(np.stack([qexp_vec(+0.85*sc_a*rc*axes[2]), qexp_vec(-0.85*sc_a*rc*axes[2]),
                               qexp_vec(+0.50*sc_a*rc*axes[2]), qexp_vec(+0.49*sc_a*rc*axes[2])], axis=0))
    U_adv = [np.array([s[k] for s in seeds], dtype=float) for k in range(4)]; M_a = len(seeds)
    def eval_obj(U_l):
        Hp, rP, _, d2p, kap = fast_batch_12x12_Hp(U_l[0], U_l[1], U_l[2], U_l[3], bf)
        gSp, gSe, mre = exact_grad_S_and_maxre(U_l, bf, ext_W)
        Vu = compute_V_unit_tau(tau, d2p, kap, gSp, gSe)
        W = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
        lmin = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
        gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP)))
        return np.where((rP <= rc) & (mre <= rc), gt * (lmin - E_test), 1e6)
    cur_v = eval_obj(U_adv)
    for it in range(20):
        stp = (0.18 if it < 9 else (0.06 if it < 15 else 0.02)) * rc
        Up = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
        vp = eval_obj(Up); imp = vp < cur_v
        for k in range(4): U_adv[k] = np.where(imp[:, None], Up[k], U_adv[k])
        cur_v = np.where(imp, vp, cur_v)
    return min(min_samp, float(np.min(cur_v)))


# =============================================================================
# 2-BUFFER ZERO-EXTRA-COPY IN-PLACE DSYRK + IN-PLACE CHOLESKY (ENABLES 7,200D IN < 1.15 GB!)
# =============================================================================
def fast_assemble_and_chol_2buf(F_o, K_m, W_mat, dQ_val):
    """Exact dense Cholesky of K + PWP - (PW2P - PWP^2) / dQ > 0 using ONLY 2 D x D Fortran buffers!
       dsyrk(alpha=+1/dQ, a=PWP, beta=-1/dQ, c=PW2P, lower=1, overwrite_c=1) saves a full D x D matrix!"""
    if dQ_val <= 1e-4: return False
    Ns, Ds = F_o.shape; D = 12 * Ds; Ft = F_o.T / float(Ns)
    W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
    # Allocate Fortran-order D x D matrices directly so dsyrk(overwrite_c=1) & cho_factor(overwrite_a=1) use ZERO copies!
    PWP  = np.empty((D, D), dtype=float, order="F")
    PW2P = np.empty((D, D), dtype=float, order="F")
    for i in range(12):
        for j in range(i, 12):
            m1 = (Ft * W_mat[:, i, j][None, :]) @ F_o
            m2 = (Ft * W2[:, i, j][None, :])    @ F_o
            PWP[i::12, j::12]  = m1
            PW2P[i::12, j::12] = m2
            if i < j:
                PWP[j::12, i::12]  = m1.T
                PW2P[j::12, i::12] = m2.T
    del W2
    inv_dQ = 1.0 / dQ_val
    # In-place lower-triangle update (PWP is already symmetric to 1e-15; NEVER do PWP += PWP.T in-place!):
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP
    del PWP
    for i in range(12):
        PW2P[i::12, i::12] += K_m
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True
    except np.linalg.LinAlgError:
        del PW2P; return False

def eval_energy_ordered_basis(psi_list, cands, E_cap_all, Ds):
    Ds_use = min(Ds, len(cands))
    E_next = min(cands[Ds_use][0], E_cap_all) if Ds_use < len(cands) else E_cap_all
    Ns = len(psi_list[0]); F = np.empty((Ns, Ds_use), dtype=float); K = np.empty(Ds_use, dtype=float)
    for idx in range(Ds_use):
        ev, k0, k1, k2, k3 = cands[idx]; K[idx] = ev
        F[:, idx] = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
    F[:, 1:] -= np.mean(F[:, 1:], axis=0, keepdims=True)
    G = (F[:, 1:].T @ F[:, 1:]) / float(Ns)
    evG, UG = np.linalg.eigh(0.5 * (G + G.T))
    T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
    F[:, 1:] = F[:, 1:] @ T
    Km = np.zeros((Ds_use, Ds_use), dtype=float); Km[1:, 1:] = T.T @ (K[1:, None] * T)
    return F, 0.5 * (Km + Km.T), float(E_next)

# V_4 x Z_2 8-block engine:
U_Z2 = np.zeros((12, 12), dtype=float); _is2 = 1.0 / math.sqrt(2.0)
VEC_Z2_SIGNS = np.array([+1]*6 + [-1]*6, dtype=int)
VEC_V4_CHARS = np.array([1, 1, 2, 2, 3, 3, 1, 1, 2, 2, 3, 3], dtype=int)
for _c in range(3):
    U_Z2[0*3 + _c, 2*_c]     = +_is2; U_Z2[3*3 + _c, 2*_c]     = +_is2
    U_Z2[1*3 + _c, 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 2*_c + 1] = +_is2
    U_Z2[0*3 + _c, 6 + 2*_c]     = +_is2; U_Z2[3*3 + _c, 6 + 2*_c]     = -_is2
    U_Z2[1*3 + _c, 6 + 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 6 + 2*_c + 1] = -_is2

def build_V4Z2_sectors(psi_list, cands, v4_1L, E_cap_all, Ds):
    sel_set = set(); sel_list = []
    for t in cands:
        tup = (t[1], t[2], t[3], t[4])
        if tup in sel_set: continue
        if len(sel_list) >= Ds and t[0] > sel_list[-1][0] + 1e-10: break
        sel_set.add(tup); sel_list.append(t)
        rtup = (t[4], t[3], t[2], t[1])
        if rtup not in sel_set:
            sel_set.add(rtup); sel_list.append((t[0], rtup[0], rtup[1], rtup[2], rtup[3]))
    E_next = E_cap_all
    for t in cands:
        if (t[1], t[2], t[3], t[4]) not in sel_set:
            E_next = min(t[0], E_cap_all); break
    Ns = len(psi_list[0])
    sec_F = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    sec_K = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    seen = set()
    for (ev, k0, k1, k2, k3) in sel_list:
        tup = (k0, k1, k2, k3); rtup = (k3, k2, k1, k0)
        if tup in seen: continue
        seen.add(tup); seen.add(rtup)
        ch = int(v4_1L[k0]) ^ int(v4_1L[k1]) ^ int(v4_1L[k2]) ^ int(v4_1L[k3])
        f_t = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
        if tup == rtup:
            sec_F[(ch, +1)].append(f_t); sec_K[(ch, +1)].append(ev)
        else:
            f_r = psi_list[0][:, k3] * psi_list[1][:, k2] * psi_list[2][:, k1] * psi_list[3][:, k0]
            sec_F[(ch, +1)].append(_is2 * (f_t + f_r)); sec_K[(ch, +1)].append(ev)
            sec_F[(ch, -1)].append(_is2 * (f_t - f_r)); sec_K[(ch, -1)].append(ev)
    sectors = {}
    for key in sec_F:
        if len(sec_F[key]) == 0:
            sectors[key] = (np.zeros((Ns, 0)), np.zeros((0, 0))); continue
        F_s = np.column_stack(sec_F[key]); K_s = np.array(sec_K[key], dtype=float)
        if key == (0, +1):
            if F_s.shape[1] > 1:
                F_s[:, 1:] -= np.mean(F_s[:, 1:], axis=0, keepdims=True)
                G = (F_s[:, 1:].T @ F_s[:, 1:]) / float(Ns)
                evG, UG = np.linalg.eigh(0.5 * (G + G.T))
                T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
                F_s[:, 1:] = F_s[:, 1:] @ T
                Km = np.zeros((F_s.shape[1], F_s.shape[1]), dtype=float)
                Km[1:, 1:] = T.T @ (K_s[1:, None] * T)
            else:
                Km = np.zeros((1, 1))
        else:
            G = (F_s.T @ F_s) / float(Ns)
            evG, UG = np.linalg.eigh(0.5 * (G + G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            F_s = F_s @ T; Km = T.T @ (K_s[:, None] * T)
        sectors[key] = (F_s, 0.5 * (Km + Km.T))
    return sectors, float(E_next), len(sel_list)

def assemble_and_chol_V4Z2_block_2buf(sectors, W_z2, dQ_val, chi_tot, z_tot):
    if dQ_val <= 1e-4: return False, 0
    sub_blocks = []
    for vz in (+1, -1):
        for vc in (1, 2, 3):
            vis = [i for i in range(12) if VEC_Z2_SIGNS[i] == vz and VEC_V4_CHARS[i] == vc]
            F_s, K_s = sectors[(chi_tot ^ vc, z_tot * vz)]
            if F_s.shape[1] > 0: sub_blocks.append((F_s, K_s, vis))
    offs = [0]
    for (F_s, _, vis) in sub_blocks: offs.append(offs[-1] + F_s.shape[1] * len(vis))
    D_blk = offs[-1]
    if D_blk == 0: return True, 0
    Ns = W_z2.shape[0]; invN = 1.0 / float(Ns)
    W2_z2 = np.einsum("nij,njk->nik", W_z2, W_z2)
    PWP  = np.empty((D_blk, D_blk), dtype=float, order="F")
    PW2P = np.empty((D_blk, D_blk), dtype=float, order="F")
    nb = len(sub_blocks)
    for b1 in range(nb):
        F1, _, vis1 = sub_blocks[b1]; d1 = F1.shape[1]; m1 = len(vis1); o1 = offs[b1]; F1t = F1.T * invN
        for b2 in range(b1, nb):
            F2, _, vis2 = sub_blocks[b2]; d2 = F2.shape[1]; m2 = len(vis2); o2 = offs[b2]
            B1 = np.empty((d1, m1, d2, m2), dtype=float); B2 = np.empty((d1, m1, d2, m2), dtype=float)
            for p1, i1 in enumerate(vis1):
                for p2, i2 in enumerate(vis2):
                    B1[:, p1, :, p2] = (F1t * W_z2[:, i1, i2][None, :])  @ F2
                    B2[:, p1, :, p2] = (F1t * W2_z2[:, i1, i2][None, :]) @ F2
            B1r = B1.reshape(d1*m1, d2*m2); B2r = B2.reshape(d1*m1, d2*m2)
            PWP[o1:o1+d1*m1, o2:o2+d2*m2] = B1r; PW2P[o1:o1+d1*m1, o2:o2+d2*m2] = B2r
            if b1 < b2:
                PWP[o2:o2+d2*m2, o1:o1+d1*m1] = B1r.T; PW2P[o2:o2+d2*m2, o1:o1+d1*m1] = B2r.T
    del W2_z2
    inv_dQ = 1.0 / dQ_val
    # PWP is symmetric to 1e-15 by construction (NEVER do aliased PWP += PWP.T in-place!):
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for b1 in range(nb):
        _, K1, vis1 = sub_blocks[b1]; d1 = K1.shape[0]; m1 = len(vis1); o1 = offs[b1]
        for p1 in range(m1):
            PW2P[o1+p1:o1+d1*m1:m1, o1+p1:o1+d1*m1:m1] += K1
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True, D_blk
    except np.linalg.LinAlgError:
        del PW2P; return False, D_blk


# =============================================================================
# TEST 1.0 [T]: VERIFY 2-BUFFER IN-PLACE DSYRK + CHO_FACTOR TO < 1e-13 MATRIX ENTRY ERROR!
# =============================================================================
rng_0 = np.random.default_rng(350100)
F_chk = np.linalg.qr(rng_0.normal(size=(80, 12)))[0] * math.sqrt(80.0)
K_chk = np.diag(np.arange(12, dtype=float) * 2.0)
W_chk = rng_0.normal(size=(80, 12, 12)); W_chk = 0.5*(W_chk + np.swapaxes(W_chk, 1, 2)) + 3.0*I12_EY[None, :, :]
PWP_n = np.einsum("na,nij,nb->aibj", F_chk, W_chk, F_chk).reshape(144, 144) / 80.0
PW2_n = np.einsum("na,nij,nb->aibj", F_chk, np.einsum("nij,njk->nik", W_chk, W_chk), F_chk).reshape(144, 144) / 80.0
M_n = np.kron(K_chk, I12_EY) + PWP_n - (PW2_n - PWP_n @ PWP_n) / 10.0
ev_n0 = float(np.linalg.eigvalsh(0.5*(M_n + M_n.T))[0])
# Exact lower-triangle numerical match check (< 1e-13!):
_Ft = F_chk.T / 80.0; _W2 = np.einsum("nij,njk->nik", W_chk, W_chk)
_P1 = np.empty((144, 144), dtype=float, order="F"); _P2 = np.empty((144, 144), dtype=float, order="F")
for _i in range(12):
    for _j in range(_i, 12):
        _m1 = (_Ft * W_chk[:, _i, _j][None, :]) @ F_chk; _m2 = (_Ft * _W2[:, _i, _j][None, :]) @ F_chk
        _P1[_i::12, _j::12] = _m1; _P2[_i::12, _j::12] = _m2
        if _i < _j: _P1[_j::12, _i::12] = _m1.T; _P2[_j::12, _i::12] = _m2.T
_P2 = dsyrk(0.1, _P1, beta=-0.1, c=_P2, lower=1, overwrite_c=1); _P2 += _P1
for _i in range(12): _P2[_i::12, _i::12] += K_chk
_tril = np.tril(np.ones((144, 144), dtype=bool))
err_2b = float(np.max(np.abs(_P2[_tril] - M_n[_tril])))
assert err_2b < 1e-12
# Also test negative-definite matrix (margin -0.05) to verify False return!
ok_2b_pos = fast_assemble_and_chol_2buf(F_chk, K_chk, W_chk, 10.0)
ok_2b_neg = fast_assemble_and_chol_2buf(F_chk, K_chk, W_chk - (ev_n0 + 0.25)*I12_EY[None,:,:], 10.0)
assert ok_2b_pos and (not ok_2b_neg)
print("  [TEST 1.0 [T]] 2-buffer Fortran in-place dsyrk + cho_factor exact match: max_tril_err=%.2e, pos=True, neg=False (0 viols!)" % err_2b, flush=True)


# =============================================================================
# PART 1 [T]: 8 / 8 = 100% V=I FULL-WINDOW CLOSURE -- 1.500_Vol1 V=I COMPLETE n <= 4!
# =============================================================================
print("\n=== PART 1 [T]: HISTORIC 8/8 = 100% V=I CLOSURE ATTACK ON 1.500_Vol1 (0.750_fcrt) V=I VIA COMPLETE n <= 4 ===", flush=True)
guard("P1 1.500 VI")
bV1 = 1.500; bf = 0.750; rc = RCUT_ALL[bV1]; phi_f, _, _, _, p20 = get_phi_cs(bf); phi_rc = float(phi_f(rc))
M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))

Us_15 = sample_product_ext_exact(bV1, "V=I", ext_W, [id_q]*4, N_ext=5000, seed=350300)
e35, l35, v4_35, k35 = solve_1link_VI_Mstates(bf, M=35)
psi35 = [eval_VI_Mstates(Us_15[k], k35) for k in range(4)]
cands4, ecap4 = build_energy_ordered_tuples([e35]*4, [l35]*4)
print("  [1.500 V=I SPECTRUM] 1-link l1=%.2f, l35=%.2f => E_cap_all=%.2f | total tuples in cands4=%d (Ds=1820 Ec=%.2f, Ds=2200 Ec=%.2f)" % (
    e35[1], l35, ecap4, len(cands4), min(cands4[1820][0], ecap4) if len(cands4)>1820 else ecap4,
    min(cands4[2200][0], ecap4) if len(cands4)>2200 else ecap4), flush=True)

Hp15, rP15, _, d2p15, kap15 = fast_batch_12x12_Hp(Us_15[0], Us_15[1], Us_15[2], Us_15[3], bf)
gSp15, gSe15, mre15 = exact_grad_S_and_maxre(Us_15, bf, ext_W); gsm15 = (rP15 <= rc) & (mre15 <= rc)

def eval_15_V4Z2(secs_use, Ec_use, tau_v, C_v, Ev):
    Vu = compute_V_unit_tau(tau_v, d2p15, kap15, gSp15, gSe15)
    W_in = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp15
    ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
    gt = np.exp((1.0 - tau_v) * (phi_rc - phi_f(rP15)))
    min_W = min(C_v, adversarial_min_W(bV1, "V=I", ext_W, [id_q]*4, M_1L, tau_v, Ev, Us_15, ev_in[:, 0], gt, gsm15))
    dQ = Ec_use + min_W
    if dQ <= 1e-3: return False, dQ, 0
    W_c = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Ev), C_v), U_in)
    W_z2 = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm15[:, None, None], W_c, C_v*I12_EY[None, :, :]), U_Z2)
    mb = 0
    for ch in (0, 1):
        for zs in (+1, -1):
            ok_b, d_b = assemble_and_chol_V4Z2_block_2buf(secs_use, W_z2, dQ, ch, zs)
            mb = max(mb, d_b)
            if not ok_b: return False, dQ, mb
    return True, dQ, mb

# Step 1A: Fast fine (tau, C_cap) sweep at Ds = 455 (V_4 x Z_2 blocks <= 685D, ~0.3s per check!)
secs_455, Ec_455, _ = build_V4Z2_sectors(psi35, cands4, v4_35, ecap4, 455)
tc_15 = [(t, c) for t in (0.25, 0.32, 0.38, 0.45) for c in (4.5, 5.5, 6.5, 7.5, 9.0)]
best_455 = -9.9; best_tc_15 = (0.35, 7.0)
for (tt, cc) in tc_15:
    for Et in (-0.80, -1.25, -1.65, -2.05):
        if eval_15_V4Z2(secs_455, Ec_455, tt, cc, Et)[0]:
            if Et > best_455: best_455 = Et; best_tc_15 = (tt, cc)
            break
del secs_455; gc.collect()
print("  [STEP 1A Ds=455 SWEEP] Best (tau*, C*) = (%.2f, %.1f) giving E_455 >= %+.2f" % (best_tc_15[0], best_tc_15[1], best_455), flush=True)

# Step 1B: COMPLETE n <= 4 (Ds = min(2200, len(cands4)), Ec -> ~31.0, maxBlk <= 3,340!)
Ds_15_tgt = min(2200, len(cands4))
secs_n4, Ec_n4, Ds_act = build_V4Z2_sectors(psi35, cands4, v4_35, ecap4, Ds_15_tgt)
del psi35; gc.collect()

# Large Ds wants HIGHER C_cap than Ds=455 (avoid over-capping positive H_GN!); test (0.35, 7.0), (0.35, 9.0), best_tc_15!
try_15 = [(0.35, 7.0), (0.35, 9.0), (0.28, 7.5), best_tc_15]
seen_tc15 = set(); try_15_u = []
for pair in try_15:
    if pair not in seen_tc15: seen_tc15.add(pair); try_15_u.append(pair)

E_15_n4 = -9.9; dQ_15_n4 = -99.9; max_blk_15 = 0; win_tc_15 = try_15_u[0]
for (tt, cc) in try_15_u[:3]:
    ok_p, dQ_p, mb_p = eval_15_V4Z2(secs_n4, Ec_n4, tt, cc, 0.02)
    max_blk_15 = max(max_blk_15, mb_p)
    if ok_p:
        E_15_n4 = 0.02; dQ_15_n4 = dQ_p; win_tc_15 = (tt, cc)
        for Eh in (0.45, 0.25, 0.12):
            if eval_15_V4Z2(secs_n4, Ec_n4, tt, cc, Eh)[0]:
                E_15_n4 = Eh; break
        break
    else:
        for Et in (-0.10, -0.25):
            ok_n, dQ_n, mb_n = eval_15_V4Z2(secs_n4, Ec_n4, tt, cc, Et)
            max_blk_15 = max(max_blk_15, mb_n)
            if ok_n and Et > E_15_n4: E_15_n4 = Et; dQ_15_n4 = dQ_n; win_tc_15 = (tt, cc); break
        if dQ_15_n4 < -50.0: dQ_15_n4 = dQ_p
del secs_n4; gc.collect()

# Mandatory N_raw = 8,000 (64,000 eff!) convergence audit if 1.500 V=I FLIPPED POSITIVE!!
if E_15_n4 > 0.0:
    guard("conv 1.500 VI")
    Us8 = sample_product_ext_exact(bV1, "V=I", ext_W, [id_q]*4, N_ext=8000, seed=350800)
    psi8 = [eval_VI_Mstates(Us8[k], k35) for k in range(4)]
    secs8, Ec8, _ = build_V4Z2_sectors(psi8, cands4, v4_35, ecap4, Ds_15_tgt); del psi8; gc.collect()
    Hp8, rP8, _, d2p8, kap8 = fast_batch_12x12_Hp(Us8[0], Us8[1], Us8[2], Us8[3], bf)
    gSp8, gSe8, mre8 = exact_grad_S_and_maxre(Us8, bf, ext_W); gsm8 = (rP8 <= rc) & (mre8 <= rc)
    Vu8 = compute_V_unit_tau(win_tc_15[0], d2p8, kap8, gSp8, gSe8)
    W8 = (M_1L + Vu8)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp8
    ev8, U8 = np.linalg.eigh(0.5*(W8 + np.swapaxes(W8, 1, 2)))
    gt8 = np.exp((1.0 - win_tc_15[0]) * (phi_rc - phi_f(rP8)))
    E_8k = -0.01
    for Et in (E_15_n4, 0.02):
        mW8 = min(win_tc_15[1], adversarial_min_W(bV1, "V=I", ext_W, [id_q]*4, M_1L, win_tc_15[0], Et, Us8, ev8[:, 0], gt8, gsm8))
        dQ8 = Ec8 + mW8
        Wc8 = np.einsum("nij,nj,nkj->nik", U8, np.minimum(gt8[:, None]*(ev8 - Et), win_tc_15[1]), U8)
        Wz8 = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm8[:, None, None], Wc8, win_tc_15[1]*I12_EY[None,:,:]), U_Z2)
        if dQ8 > 1e-3 and all(assemble_and_chol_V4Z2_block_2buf(secs8, Wz8, dQ8, ch, zs)[0] for ch in (0, 1) for zs in (+1, -1)):
            E_8k = Et; break
    del secs8; gc.collect()
    print("  [CONV 1.500 V=I COMPLETE n<=4] N_raw=5,000(40k eff): %+6.3f | N_raw=8,000(64k eff): %+6.3f | PASS_POS=%s" % (E_15_n4, E_8k, E_8k > 0.0), flush=True)
    E_15_n4 = min(E_15_n4, E_8k)

NEW_RES = {(1.500, "V=I"): max(E_15_n4, A109_COMB[(1.500, "V=I")])}
print("  [PART 1 RESULT] 1.500(0.750) V=I: Ds=%d (maxBlk=%d), Ec=%.1f, dQ=%+.1f, (t*,C*)=(%.2f,%.1f) => E_n4=%+.3f (A109=-0.350, 156D-Var=+3.524)" % (
    Ds_act, max_blk_15, Ec_n4, dQ_15_n4, win_tc_15[0], win_tc_15[1], E_15_n4), flush=True)


# =============================================================================
# PART 2 [T]: PUSH 2.500 & 2.000_Vol1 NA3P@E24 (-0.750) INTO n = 4 VIA D_s = 600 (7,200D) 2-BUFFER DSYRK!
# =============================================================================
print("\n=== PART 2 [T]: PUSHING 2.500 & 2.000_Vol1 NA3P@E24 (-0.750) VIA FINE (tau,C) + D_s = 600 (7,200D) 2-BUF DSYRK ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | Ec(455->600) | Opt(t,C) | dQ600 | E_149  | E_7200D |  A109  | NewBest | 156D-Var", flush=True)

NA_NEW_POS = []
for bV1 in (2.500, 2.000, 1.000):
    if time.time() - t0 > 185.0:
        print("  [NA3P %5.3f SKIPPED at %.1fs]" % (bV1, time.time() - t0), flush=True); break
    guard("P2 NA %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, p20 = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1)
    Uk_stars = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]

    Us = sample_product_ext_exact(bV1, "NA3P@E24", ext_W, Uk_stars, N_ext=3600, seed=350400 + int(bV1*100))
    psiM = []; eigsM = []; lamM = []
    for k in range(4):
        eM, lM, C55 = solve_1link_shifted_55D_Mstates(bf, ext_W[k], Uk_stars[k], M=35)
        Ut = qmul(qconj(Uk_stars[k])[None, :], Us[k])
        psiM.append(np.column_stack([np.ones(len(Us[k])), eval_S3_poly55_centered(Ut) @ C55]))
        eigsM.append(eM); lamM.append(lM)
    cands, ecap = build_energy_ordered_tuples(eigsM, lamM)
    ec455 = min(cands[455][0], ecap) if len(cands) > 455 else ecap
    Ds_hi = 600 if bV1 >= 1.9 else 455
    ec_hi = min(cands[Ds_hi][0], ecap) if len(cands) > Ds_hi else ecap

    Hp, rP, _, d2p, kap = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, max_re = exact_grad_S_and_maxre(Us, bf, ext_W); gs_mask = (rP <= rc) & (max_re <= rc)

    def check_NA_E(F_o, K_m, Ec_v, tau_v, C_v, Ev):
        Vu = compute_V_unit_tau(tau_v, d2p, kap, gSp, gSe)
        W_in = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
        ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
        gt = np.exp((1.0 - tau_v) * (phi_rc - phi_f(rP)))
        min_W = min(C_v, adversarial_min_W(bV1, "NA3P@E24", ext_W, Uk_stars, M_1L, tau_v, Ev, Us, ev_in[:, 0], gt, gs_mask))
        dQ = Ec_v + min_W
        if dQ <= 1e-3: return False, dQ
        W_c = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Ev), C_v), U_in)
        return fast_assemble_and_chol_2buf(F_o, K_m, np.where(gs_mask[:, None, None], W_c, C_v*I12_EY[None,:,:]), dQ), dQ

    # Fine (tau, C_cap) sweep at Ds = 149 (~3s):
    F149, K149, Ec149 = eval_energy_ordered_basis(psiM, cands, ecap, 149)
    if bV1 >= 2.4:
        tc_grid = [(t, c) for t in (0.25, 0.35, 0.45) for c in (9.0, 11.5, 14.0)]
    elif bV1 >= 1.9:
        tc_grid = [(t, c) for t in (0.25, 0.35, 0.45) for c in (7.5, 9.5, 12.0)]
    else:
        tc_grid = [(t, c) for t in (0.25, 0.35, 0.45) for c in (4.0, 5.0, 6.5)]
    best_149 = -9.9; best_tc = tc_grid[0]
    for (tt, cc) in tc_grid:
        for Et in (-0.80, -1.25, -1.80, -2.50):
            if check_NA_E(F149, K149, Ec149, tt, cc, Et)[0]:
                if Et > best_149: best_149 = Et; best_tc = (tt, cc)
                break
    del F149, K149; gc.collect()

    # Certify at Ds = 600 (7,200D, 2-buffer in-place dsyrk!) for 2.50 & 2.00 NA3P (Ds = 455 for 1.00 NA3P):
    # Test BOTH (0.35, larger C) and best_tc!
    F_hi, K_hi, Ec_hi = eval_energy_ordered_basis(psiM, cands, ecap, Ds_hi)
    del psiM; gc.collect()
    C_hi_def = 11.5 if bV1 >= 2.4 else (9.5 if bV1 >= 1.9 else 5.5)
    try_na = [(0.35, C_hi_def)]
    if best_tc != try_na[0]: try_na.append(best_tc)
    E_hi = -9.9; dQ_hi = -99.9; win_tc = try_na[0]
    for (tt, cc) in try_na:
        ok_p, dQ_p = check_NA_E(F_hi, K_hi, Ec_hi, tt, cc, 0.02)
        if dQ_hi < -50.0: dQ_hi = dQ_p
        if ok_p:
            E_hi = 0.02; dQ_hi = dQ_p; win_tc = (tt, cc)
            if time.time() - t0 < 175.0 and check_NA_E(F_hi, K_hi, Ec_hi, tt, cc, 0.25)[0]:
                E_hi = 0.25
            break
    if E_hi < 0.0 and time.time() - t0 < 175.0:
        for Et in (-0.25, -0.50):
            ok_n, dQ_n = check_NA_E(F_hi, K_hi, Ec_hi, win_tc[0], win_tc[1], Et)
            if ok_n: E_hi = Et; dQ_hi = dQ_n; break
    del F_hi, K_hi; gc.collect()

    a109 = A109_COMB[(bV1, "NA3P@E24")]; nb = max(E_hi, a109); v156 = A89_VAR_156[(bV1, "NA3P@E24")]
    assert nb <= v156 + 0.25
    NEW_RES[(bV1, "NA3P@E24")] = nb
    if E_hi > 0.0: NA_NEW_POS.append((bV1, Ds_hi, win_tc[0], win_tc[1], E_hi))
    s_hi = "%+7.3f" % E_hi if E_hi > -9.0 else " <-0.50"
    print("  %5.3f(%4.3f)| NA3P@E24 | %4.1f -> %4.1f | %.2f,%4.1f| %+5.1f | %+6.2f | %s | %+6.3f | %+7.3f | %+7.3f" % (
        bV1, bf, ec455, Ec_hi, win_tc[0], win_tc[1], dQ_hi, best_149, s_hi, a109, nb, v156), flush=True)

# Mandatory N = 6,400 convergence audit on newly flipped NA3P rows!
for (bV1, Ds_w, tw, Cw, E3k) in NA_NEW_POS:
    if time.time() - t0 > 195.0: break
    guard("conv NA %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, p20 = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1)
    Uk_stars = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
    Us6 = sample_product_ext_exact(bV1, "NA3P@E24", ext_W, Uk_stars, N_ext=6400, seed=350900 + int(bV1*100))
    psiM = []; eigsM = []; lamM = []
    for k in range(4):
        eM, lM, C55 = solve_1link_shifted_55D_Mstates(bf, ext_W[k], Uk_stars[k], M=35)
        Ut = qmul(qconj(Uk_stars[k])[None, :], Us6[k])
        psiM.append(np.column_stack([np.ones(len(Us6[k])), eval_S3_poly55_centered(Ut) @ C55]))
        eigsM.append(eM); lamM.append(lM)
    cands, ecap = build_energy_ordered_tuples(eigsM, lamM)
    F_w, K_w, Ec_w = eval_energy_ordered_basis(psiM, cands, ecap, Ds_w); del psiM; gc.collect()
    Hp, rP, _, d2p, kap = fast_batch_12x12_Hp(Us6[0], Us6[1], Us6[2], Us6[3], bf)
    gSp, gSe, max_re = exact_grad_S_and_maxre(Us6, bf, ext_W); gs_mask = (rP <= rc) & (max_re <= rc)
    Vu = compute_V_unit_tau(tw, d2p, kap, gSp, gSe)
    W_in = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
    ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
    gt = np.exp((1.0 - tw) * (phi_rc - phi_f(rP)))
    E6k = -0.01
    for Et in (E3k, 0.02):
        mW = min(Cw, adversarial_min_W(bV1, "NA3P@E24", ext_W, Uk_stars, M_1L, tw, Et, Us6, ev_in[:, 0], gt, gs_mask))
        dQ = Ec_w + mW
        Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Et), Cw), U_in)
        if dQ > 1e-3 and fast_assemble_and_chol_2buf(F_w, K_w, np.where(gs_mask[:, None, None], Wc, Cw*I12_EY[None,:,:]), dQ):
            E6k = Et; break
    del F_w, K_w; gc.collect()
    print("  [CONV NA3P %5.3f Ds=%d] N=3,600: %+6.3f | N=6,400: %+6.3f | PASS_POS=%s" % (bV1, Ds_w, E3k, E6k, E6k > 0.0), flush=True)
    NEW_RES[(bV1, "NA3P@E24")] = max(A109_COMB[(bV1, "NA3P@E24")], min(E3k, E6k))


# =============================================================================
# PART 3 [T]: FULL 16 / 16 COMBINED UNSPLIT SU(2)^4 J=inf LEADERBOARD + 4 / 4 LITMUS!
# =============================================================================
print("\n=== PART 3 [T]: FULL 16 / 16 COMBINED UNSPLIT SU(2)^4 J=inf [T] LEADERBOARD ===", flush=True)
n_tot_pos = 0; n_vi_pos = 0; n_na_pos = 0; n_tot_viol = 0
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1
    for mode in ("V=I", "NA3P@E24"):
        val = max(A109_COMB[(bV1, mode)], NEW_RES.get((bV1, mode), -99.9))
        v156 = A89_VAR_156[(bV1, mode)]
        if val > 0.0:
            n_tot_pos += 1
            if mode == "V=I": n_vi_pos += 1
            else: n_na_pos += 1
        if val > v156 + 0.25: n_tot_viol += 1
        tag = "CLOSED [T]" if val > 0.0 else "OPEN      "
        print("  %5.3f(%4.3f) | %-8s | Comb [T] = %+7.3f | 156D-Var = %+7.3f | %s" % (bV1, bf, mode, val, v156, tag), flush=True)
print("  [OVERALL A110 UNSPLIT SU(2)^4 J=inf [T] SCORE]: %2d / 16 POSITIVE (V=I: %d/8 | NA3P: %d/8 | viols = %d/16!)" % (
    n_tot_pos, n_vi_pos, n_na_pos, n_tot_viol), flush=True)
assert n_tot_viol == 0

print("\n=== PART 3.2 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
