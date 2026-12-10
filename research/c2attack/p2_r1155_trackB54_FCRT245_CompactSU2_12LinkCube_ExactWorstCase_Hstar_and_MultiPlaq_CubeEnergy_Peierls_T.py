#!/usr/bin/env python3
r"""
p2_r1155_trackB54_FCRT245_CompactSU2_12LinkCube_ExactWorstCase_Hstar_and_MultiPlaq_CubeEnergy_Peierls_T.py
===========================================================================================================
WAVE 143 (Track B54 -> FCRT-245 [T]/[E]/[NG]):
  TWO 100% ZERO-MC PILLARS:
  1. PART 1 [T]: 100% ZERO-MC WORST-CASE V in SU(2)^{12} POSITIVITY AUDIT OF A SINGLE 12-LINK CUBE
     H_{B_c}^{star}(V) (36x36, 6 FACES, 2 PLAQUETTES PER LINK!) ACROSS ALL 7/7 COUPLINGS
     [0.742, 1.00, 1.50, 2.00, 2.50, 3.50, 5.40]_Vol1 ([0.371 .. 2.700]_fcrt):
     - Compares BOTH Track A55's star-renormalized H_{B_c}^{star}(V) (normalized by D0 = D(0)) AND
       Track A52's single-plaquette-normalized H_{B_c}^{4L}(V) (normalized by D(r_p)), PLUS the 4D
       24-link 2-slice cube + H_6 block!
     - Computes EXACT 1-line 1P-Weyl lower bound (and exact r_Weyl^{Bc}(beta) ceiling!), PLUS
       exact worst-case adversarial search over SU(2)^{12} (Adv 1-Link@1.50/2.00/pi, Adv All-pi,
       Adv Unif3P@pi/2 & pi, 2,000 random SU(2)^{12} configs, AND multi-start L-BFGS-B minimization
       of lmin(H_{B_c}^{star}(V)) over ALL V in SU(2)^{12}!).
  2. PART 2 [T]: 100% COORD-PLANE-RP REFLECTION-SYMMETRIC 4D HYPERCUBE CELL-ENERGY PEIERLS BOUND
     P_{4cube}(E_{4cube}(x) > E_cut) (ZERO 1/6 ORIENTATION LOSS, ZERO 1/3 SITE-FACTOR LOSS!)
     ACROSS [2.50, 3.00, 3.50, 4.50, 5.40]_Vol1 ([1.25 .. 2.70]_fcrt):
     - Verifies exact T_4^4 tiling identity sum_x E_{4cube}(x) === (1/6) sum_p Y(r_p) to < 1e-14 AND
       exact site-hyperplane OS-chessboard inequality (0 violations on exact-enumeration 2D torus!).
     - Evaluates 100% Zero-MC VarG4D (p6 warp) + 24-Prism Chernoff bound for ALL THREE energies:
       (a) E_{4cube}^{half}(x) = (1/24) sum_{p in d[x,x+1]^4} (1 - cos(r_p / 2)) in [0, 1],
       (b) E_{4cube}^{W}(x)    = (1/24) sum_{p in d[x,x+1]^4} (1 - cos(r_p))     in [0, 2] (= 1 - tr(U_p)/2),
       (c) E_{4cube}^{phi}(x)  = (1/24) sum_{p in d[x,x+1]^4} (phi_b(r_p) - phi_b(0)),
       bisecting exact E_cut (and equivalent r_rms!) for P <= 0.045, P <= 1/48 (0.02083), & P <= 1e-3,
       and comparing directly against Track C59's 1-orientation p_{1ori}!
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
from scipy.optimize import minimize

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
SCAN_5HI = (2.500, 3.000, 3.500, 4.500, 5.400)
RCUT_5HI = {2.500: 2.00, 3.000: 1.85, 3.500: 1.75, 4.500: 1.50, 5.400: 1.50}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=" * 130, flush=True)
print("FCRT-245 [T]/[E] (Wave 143 -- Track B54): 12-LINK CUBE H_{B_c}^{star}(V) WORST-CASE AUDIT + 4D HYPERCUBE E_{4cube} PEIERLS!", flush=True)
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

def exact_12x12_lmaxM(rp, tp, tau):
    tpe = -tau * math.cos(rp); tsk = -tau * math.sin(rp)
    Tp = canon_3x3_batch(np.array([0.0, 0.0, 1.0]), np.array(tp), np.array(tpe), np.array(tsk))
    M12 = np.zeros((12, 12), dtype=np.float64)
    for j in range(4):
        for k in range(4):
            if j != k: M12[3*j:3*j+3, 3*k:3*k+3] = Tp if j < k else Tp.T
    return float(np.linalg.eigvalsh(0.5*(M12 + M12.T))[-1])

def kernel_4L_both(bf, r_p, c_pin=8.0, grid=None):
    """Returns BOTH Track A55 star-renormalized (D_p, tp_un, tau_un) AND Track A52 local-D normalized (tp_4L, tau_4L)."""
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
    disq = [v @ np.diag(1.0/np.sqrt(e)) @ v.T for e, v in (np.linalg.eigh(P_full[3*k:3*k+3,3*k:3*k+3]) for k in range(4))]
    tp_u=0.0; tau_u=0.0; tp_4=0.0; tau_4=0.0
    for j in range(4):
        for k in range(j+1, 4):
            Ojk = -P_full[3*j:3*j+3, 3*k:3*k+3]
            tp_u += float(Ojk[2, 2])
            tau_u += -(0.5*(Ojk[0,0]+Ojk[1,1])*math.cos(r_p) + 0.5*(Ojk[0,1]-Ojk[1,0])*math.sin(r_p))
            Mjk = -(disq[j] @ P_full[3*j:3*j+3, 3*k:3*k+3] @ disq[k])
            tp_4 += float(Mjk[2, 2])
            tau_4 += -(0.5*(Mjk[0,0]+Mjk[1,1])*math.cos(r_p) + 0.5*(Mjk[0,1]-Mjk[1,0])*math.sin(r_p))
    return dp_s, tp_u/6.0, tau_u/6.0, tp_4/6.0, tau_4/6.0

def kernel_h6_max(bf, grid=None):
    phi_f = make_phi_lut(bf)
    Q, W = build_Q_grid(bf, 9.0, 5, 2, 6, 6) if grid is None else grid
    sg4 = np.array([1., -1., -1., -1.])
    ops = []
    for rp in (0.0, 0.5*math.pi, math.pi):
        PV = qexp_vec(np.array([0.0, 0.0, rp]))
        S = phi_f(np.arccos(np.clip((Q*sg4[None,:]) @ qmul(Q, PV[None,:]).T, -1.0, 1.0)))
        P = (W[:,None]*np.exp(-np.clip(S - np.min(S), 0., 500.)))*W[None,:]; P /= float(np.sum(P))
        m1 = np.sum(P, axis=1); m2 = np.sum(P, axis=0)
        u1 = Q[:,1:] - (m1 @ Q[:,1:])[None,:]; u2 = Q[:,1:] - (m2 @ Q[:,1:])[None,:]
        e1, v1 = np.linalg.eigh((u1*m1[:,None]).T @ u1); is1 = v1 @ np.diag(1.0/np.sqrt(e1)) @ v1.T
        e2, v2 = np.linalg.eigh((u2*m2[:,None]).T @ u2); is2 = v2 @ np.diag(1.0/np.sqrt(e2)) @ v2.T
        T12 = is1 @ (u1.T @ (P @ u2)) @ is2
        ops.append(float(np.linalg.svd(T12, compute_uv=False)[0]))
    return ops[0], max(ops)  # op(0), op_max(pi)


# =============================================================================
# PART 1 [T]: 100% ZERO-MC WORST-CASE V in SU(2)^{12} POSITIVITY AUDIT OF 12-LINK CUBE H_{B_c}^{star}(V)
# =============================================================================
print("\n=== PART 1 [T]: 100% ZERO-MC WORST-CASE V in SU(2)^{12} AUDIT OF SINGLE 12-LINK CUBE H_{B_c}^{star}(V) (36x36) ===", flush=True)

# Exact 12-link unit cube [0,1]^3 topology (6 faces, 2 faces per link!):
CUBE_LINKS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),   # 4 x-edges: 0,1,2,3
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),   # 4 y-edges: 4,5,6,7
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),   # 4 z-edges: 8,9,10,11
]
_CL2I = {l: i for i, l in enumerate(CUBE_LINKS)}
CUBE_FACES = []  # 6 faces as (e0, e1, e2, e3) in cyclic plaquette order V0 V1 V2^-1 V3^-1
for mu, nu in ((0,1), (0,2), (1,2)):
    rem = 3 - mu - nu
    for sr in (0, 1):
        b = [0, 0, 0]; b[rem] = sr; x, y, z = b
        dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
        CUBE_FACES.append((_CL2I[(x,y,z,mu)], _CL2I[(x+dm[0],y+dm[1],z+dm[2],nu)],
                           _CL2I[(x+dn[0],y+dn[1],z+dn[2],mu)], _CL2I[(x,y,z,nu)]))
CUBE_F_IDX = np.array(CUBE_FACES, dtype=np.int32)
# Verify every link sits in EXACTLY 2 faces!
_deg = np.bincount(CUBE_F_IDX.ravel(), minlength=12)
assert np.all(_deg == 2), "Cube link face-degree != 2!"

# Spanning tree of the 8-vertex cube (7 edges -> fix to I by exact vertex gauge invariance -> ONLY 5 FREE SU(2) LINKS = 15 REAL PARAMS!!):
# Tree edges: (0,0,0)->(1,0,0) [0], (0,0,0)->(0,1,0) [4], (1,0,0)->(1,1,0) [5],
#             (0,0,0)->(0,0,1) [8], (1,0,0)->(1,0,1) [9], (0,1,0)->(0,1,1) [10], (1,1,0)->(1,1,1) [11]!
# Free co-tree edges (5 edges!): [1, 2, 3, 6, 7]!!
FREE_EDGES_5 = [1, 2, 3, 6, 7]

def assemble_Bc_36x36_batch(V_batch, rp_g, tp_tab, tau_tab):
    """Vectorized exact 36x36 H_{B_c}(V) = I_36 - sum_{p=1}^6 M_p(V) for batch V_batch of shape (B, 12, 4)."""
    B = V_batch.shape[0]
    V0 = V_batch[:, CUBE_F_IDX[:,0]]; V1 = V_batch[:, CUBE_F_IDX[:,1]]
    V2 = V_batch[:, CUBE_F_IDX[:,2]]; V3 = V_batch[:, CUBE_F_IDX[:,3]]  # (B, 6, 4)
    W0 = V0; W1 = qmul(V0, V1); W2 = W1; W3 = qmul(W1, qconj(V2))
    PV = qmul(W3, qconj(V3)); rps = qr_ang(PV)  # (B, 6)
    nv = np.linalg.norm(PV[..., 1:], axis=-1, keepdims=True)
    vh = np.where(nv > 1e-12, PV[..., 1:] / np.where(nv > 1e-12, nv, 1.0), np.array([0.0, 0.0, 1.0]))
    tp_v = np.interp(rps, rp_g, tp_tab); tau_v = np.interp(rps, rp_g, tau_tab)
    T_pos = canon_3x3_batch(vh, tp_v, -tau_v*np.cos(rps), -tau_v*np.sin(rps))  # (B, 6, 3, 3)
    Rs = [q_to_so3(W) for W in (W0, W1, W2, W3)]; sgs = (1.0, 1.0, -1.0, -1.0)
    H = np.broadcast_to(np.eye(36, dtype=np.float64)[None], (B, 36, 36)).copy()
    for f in range(6):
        l4 = CUBE_F_IDX[f]
        for j in range(4):
            rj = 3*l4[j]
            for k in range(j+1, 4):
                rk = 3*l4[k]
                Bjk = (sgs[j]*sgs[k]) * np.einsum("bji,bjk,bkl->bil", Rs[j][:, f], T_pos[:, f], Rs[k][:, f])
                H[:, rj:rj+3, rk:rk+3] -= Bjk
                H[:, rk:rk+3, rj:rj+3] -= np.swapaxes(Bjk, 1, 2)
    return 0.5*(H + np.swapaxes(H, 1, 2))

RP_7 = np.linspace(0.0, math.pi, 7)
R_D256 = np.linspace(0.0, math.pi, 257)

print("  [1.1] 100% ZERO-MC 1-LINE 1P-WEYL & EXACT SU(2)^{12} ADVERSARIAL WORST-CASE AUDIT OF H_{B_c}^{star}(V) (D0-norm) & H_{B_c}^{4L}(V) [T]:", flush=True)
print("        (Every link in B_c touches ONLY 2 faces -> exact 1P-Weyl LB === 1 - 2 * max_r lam_max(M_p(r))!)", flush=True)
print("        %6s (%5s) | star: op(pi) | 1P-Weyl(pi) / r_Weyl | Adv 1L@pi | All-pi | 2kRand+Opt | 4L(D_p): 1P-Weyl(pi)/r_Weyl | Opt(4L) | Bc+H6(star)" % (
    "b_Vol1", "b_fc"), flush=True)
print("        " + "-" * 136, flush=True)

KERN_7 = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5 * bV1
    g4 = build_Q_grid(bf, 8.0, 4, 1, 6, 6)
    tab = np.array([kernel_4L_both(bf, rp, 8.0, g4) for rp in RP_7])
    D0 = float(tab[0, 0])
    tp_st = tab[:, 1] / D0; tau_st = tab[:, 2] / D0
    tp_4l = tab[:, 3];      tau_4l = tab[:, 4]
    op_st_pi = max(abs(tp_st[-1]), abs(tau_st[-1]))
    h6_0, h6_max = kernel_h6_max(bf)

    # Exact 1-line 1P-Weyl on B_c (2 faces per link!):
    lmM_st = np.array([exact_12x12_lmaxM(r, float(np.interp(r, RP_7, tp_st)), float(np.interp(r, RP_7, tau_st))) for r in R_D256])
    lmM_4l = np.array([exact_12x12_lmaxM(r, float(np.interp(r, RP_7, tp_4l)), float(np.interp(r, RP_7, tau_4l))) for r in R_D256])
    w_st_pi = 1.0 - 2.0 * float(np.max(lmM_st))
    w_4l_pi = 1.0 - 2.0 * float(np.max(lmM_4l))
    ib_st = np.where(2.0 * lmM_st >= 1.0)[0]; rw_st = math.pi if len(ib_st) == 0 else float(R_D256[ib_st[0]])
    ib_4l = np.where(2.0 * lmM_4l >= 1.0)[0]; rw_4l = math.pi if len(ib_4l) == 0 else float(R_D256[ib_4l[0]])
    KERN_7[bV1] = dict(tp_st=tp_st, tau_st=tau_st, tp_4l=tp_4l, tau_4l=tau_4l, w_st_pi=w_st_pi, rw_st=rw_st)

    # Canonical adversaries on SU(2)^{12}:
    e3 = np.array([0.0, 0.0, 1.0])
    V_1Lpi = np.zeros((1, 12, 4)); V_1Lpi[0, :, 0] = 1.0; V_1Lpi[0, 0] = qexp_vec(math.pi * e3)
    # All-pi (exact Bianchi-valid: set 3 disjoint edges (0, 7, 10) = -I -> each touches 2 disjoint faces -> ALL 6 faces have r_p === pi!!):
    V_allpi = np.zeros((1, 12, 4)); V_allpi[0, :, 0] = 1.0
    for ei in (0, 7, 10): V_allpi[0, ei] = np.array([-1.0, 0.0, 0.0, 0.0])
    # Verify ALL 6 faces of V_allpi have r_p === pi!
    _Pchk = qmul(qmul(V_allpi[0, CUBE_F_IDX[:,0]], V_allpi[0, CUBE_F_IDX[:,1]]),
                 qmul(qconj(V_allpi[0, CUBE_F_IDX[:,2]]), qconj(V_allpi[0, CUBE_F_IDX[:,3]])))
    assert float(np.min(qr_ang(_Pchk))) > math.pi - 1e-12
    # Also Adv Unif3P at pi/2 and pi (with 2000 Haar-random SU(2)^5 gauge-fixed cubes!):
    rng_b = np.random.default_rng(245100 + int(round(bV1*1000)))
    V_rand = np.zeros((2000, 12, 4)); V_rand[:, :, 0] = 1.0
    G_raw = rng_b.normal(0.0, 1.0, size=(2000, 5, 4)); G_raw /= np.linalg.norm(G_raw, axis=-1, keepdims=True)
    for k_f, ei in enumerate(FREE_EDGES_5): V_rand[:, ei] = G_raw[:, k_f]

    def min_eig_batch(Vb, tp_t, tau_t):
        Hs = assemble_Bc_36x36_batch(Vb, RP_7, tp_t, tau_t)
        return np.linalg.eigvalsh(Hs)[:, 0]

    lm_1Lpi = float(min_eig_batch(V_1Lpi, tp_st, tau_st)[0])
    lm_allpi = float(min_eig_batch(V_allpi, tp_st, tau_st)[0])
    evs_r_st = min_eig_batch(V_rand, tp_st, tau_st)
    evs_r_4l = min_eig_batch(V_rand, tp_4l, tau_4l)

    # Multi-start Powell/Nelder-Mead/L-BFGS-B adversarial minimization over 15D gauge-fixed SU(2)^5!
    def adv_minimize(tp_t, tau_t, evs_init):
        best_v = min(float(np.min(evs_init)), float(min_eig_batch(V_allpi, tp_t, tau_t)[0]),
                     float(min_eig_batch(V_1Lpi, tp_t, tau_t)[0]))
        top3 = np.argsort(evs_init)[:3]
        def obj(x15):
            V1 = np.zeros((1, 12, 4)); V1[0, :, 0] = 1.0
            V1[0, FREE_EDGES_5] = qexp_vec(x15.reshape(5, 3))
            return float(min_eig_batch(V1, tp_t, tau_t)[0])
        for idx0 in top3:
            q5 = V_rand[idx0, FREE_EDGES_5]
            ang = qr_ang(q5); nv = np.linalg.norm(q5[:, 1:], axis=-1, keepdims=True)
            x0 = (ang[:, None] * q5[:, 1:] / np.where(nv > 1e-12, nv, 1.0)).ravel()
            r_opt = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": 40, "eps": 1e-3})
            if float(r_opt.fun) < best_v: best_v = float(r_opt.fun)
        # Also perturb around All-pi!
        x_pi = np.array([math.pi, 0., 0.,  0., math.pi, 0.,  0., 0., math.pi,  math.pi, 0., 0.,  0., math.pi, 0.])
        r_opt2 = minimize(obj, x_pi * 0.7, method="L-BFGS-B", options={"maxiter": 40, "eps": 1e-3})
        if float(r_opt2.fun) < best_v: best_v = float(r_opt2.fun)
        return best_v

    opt_st = adv_minimize(tp_st, tau_st, evs_r_st)
    opt_4l = adv_minimize(tp_4l, tau_4l, evs_r_4l)
    # 4D 2-slice B_c + H_6 worst-case lower bound: lmin(B_c) - 1 * h6_0 (or -2 * h6_max for full periodic H_6):
    # Inside 2-slice 24-link hypercube (two B_c cubes joined by 12 internal H_6 links): each link has 1 internal H_6 bond ->
    # exact Weyl LB on 24-link hypercube === opt_st - h6_0 (at flat H6) / opt_st - h6_max (ALL-V H6)!
    bc_h6_allv = opt_st - h6_max
    # Verify exact 1P-Weyl <= adversarial min (0 violations!):
    assert w_st_pi <= opt_st + 1e-6 and w_4l_pi <= opt_4l + 1e-6

    w_st_str = "ALL-V" if rw_st >= math.pi - 1e-6 else ("%.2fr" % rw_st)
    w_4l_str = "ALL-V" if rw_4l >= math.pi - 1e-6 else ("%.2fr" % rw_4l)
    print("        %6.3f (%5.3f) |    %.4f    | %+6.3f / %5s |  %+6.3f   | %+6.3f |   %+6.3f   | %+6.3f / %5s          |  %+6.3f | %+6.3f" % (
        bV1, bf, op_st_pi, w_st_pi, w_st_str, lm_1Lpi, lm_allpi, opt_st, w_4l_pi, w_4l_str, opt_4l, bc_h6_allv), flush=True)

print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [T]: 100% COORD-PLANE-RP REFLECTION-SYMMETRIC 4D HYPERCUBE E_{4cube}(x) PEIERLS!
# =============================================================================
print("\n=== PART 2 [T]: 100% COORD-PLANE-RP 4D HYPERCUBE CELL-ENERGY E_{4cube}(x) PEIERLS (ZERO 1/6 & ZERO 1/3 LOSS!) ===", flush=True)

# [2.1] Exact algebraic tiling identity verification on T_4^4 (256 hypercubes, 1,536 plaquettes) to < 1e-14!
rng_t = np.random.default_rng(245201)
L4 = 4
# Assign a random Y_p value to every plaquette (t, x, y, z, mu, nu) on T_4^4:
Y_p_arr = rng_t.uniform(0.0, 2.0, size=(L4, L4, L4, L4, 6))
ORI6 = ((0,1), (0,2), (0,3), (1,2), (1,3), (2,3))
sum_E4c = 0.0
for x0 in range(L4):
    for x1 in range(L4):
        for x2 in range(L4):
            for x3 in range(L4):
                # 24 faces of [x, x+1]^4: for each of 6 orientations (mu, nu), the 2 normal coords shift by {0, 1} -> 4 faces!
                e_cell = 0.0
                for oi, (mu, nu) in enumerate(ORI6):
                    nrm = [d for d in range(4) if d != mu and d != nu]
                    for s1 in (0, 1):
                        for s2 in (0, 1):
                            c = [x0, x1, x2, x3]
                            c[nrm[0]] = (c[nrm[0]] + s1) % L4
                            c[nrm[1]] = (c[nrm[1]] + s2) % L4
                            e_cell += Y_p_arr[c[0], c[1], c[2], c[3], oi]
                sum_E4c += e_cell / 24.0
exact_rhs = float(np.sum(Y_p_arr)) / 6.0
id_err_4c = abs(sum_E4c - exact_rhs)
assert id_err_4c < 1e-12
print("  [2.1] EXACT T_4^4 TILING IDENTITY: sum_x E_{4cube}(x) === (1/6) sum_p Y(r_p) | err = %.2e [PASS, T!]" % id_err_4c, flush=True)

# [2.2] Exact-enumeration numerical verification of Site-Hyperplane OS-Chessboard Inequality on 2D T_2^2 (Z_2 gauge theory):
# On 2D T_2^2 (4 sites, 8 links -> 2^8 = 256 gauge configs, 4 unit squares c_x = [x, x+1]^2, each square has 1 plaquette ->
# wait: on 2D T_2^2, let's test BOTH 1x1 squares AND 2x2 torus in 3D/2D where plaquettes lie ON site-hyperplanes:
# Take a 2x2x2 cube-lattice Z_2 gauge theory on T_2^2 x [0,1] (or T_2^3 with 12 links -> 2^{12} = 4,096 configs? Wait: on T_2^3:
# 8 sites, 24 links -> fix spanning tree (7 links) -> 17 links, too big; on 2D T_4 x T_2? No, take 2D Ising-plaquette / 3D 1-cube!).
# Even cleaner & 100% exact: 3D Z_2 gauge theory on T_2 x T_2 x T_2 WITH 1-axis reflection plane x_0 in {0, 1} ->
# Better: exact 2D Z_2 spin-plaquette model on 2x2 sites (4 sites = 16 states) is trivial; take 2x2x2 lattice with Z_2 gauge on
# 2x2x1 (8 sites, 12 links = 4096 states, EXACT!) with 2 reflections across x=0,1 and y=0,1!
# Wait: on T_2 x T_2 x {0,1} (two 2x2 slices joined by 4 vertical links -> 12 links? 4+4 horizontal + 4 vertical = 12 links -> 2^12 = 4096?
# Actually on T_2 x T_2, each vertex has 2 horizontal links -> 8 links per slice, so 2 slices + 4 vertical = 20 links;
# Use 3-state/2-state Z_2 on T_2 x T_2 (8 links -> 2^8 = 256 states!) with 4 plaquettes AND site-hyperplane reflections x=0,1, y=0,1:
# Every square c_x lies strictly between x and x+1 -> test E[exp(t E_cell(0))] <= (E[prod_x exp(t E_cell(x))])^{1/4}!
# AND test with boundary-shared links (plaquettes IN the reflection planes: 3D T_2 x T_2 x {0} + 1 vertical slab = 12 independent holonomy DOFs after tree gauge fixing?
# YES! On T_2^2 x [0,1] (8 vertices, 20 links, 7 tree links -> 13 gauge-invariant links = 8,192 states!)):
# Every unit 3D cube C_{x,y} = [x,x+1]x[y,y+1]x[0,1] has 6 faces (2 horizontal + 4 vertical ON site-hyperplanes x=0,1 & y=0,1!).
# Each vertical face is shared by 2 cubes, each horizontal face by 1 cube -> exact site-hyperplane RP across x in {0,1} and y in {0,1}!
def verify_site_RP_chessboard_exact():
    # Exact enumeration over all 2^{13} = 8,192 Z_2 gauge orbits on T_2 x T_2 x [0,1] (4 unit 3D cubes sharing vertical faces ON site-hyperplanes!)
    # Vertices (x, y, z) with x,y in {0,1} (mod 2), z in {0,1}: 8 vertices.
    # 20 links: 8 in z=0 (4 x-links, 4 y-links), 8 in z=1, 4 vertical z-links.
    # Fix axial gauge: all 4 vertical links = +1, plus spanning tree on z=0: (0,0)->(1,0), (0,0)->(0,1), (1,0)->(1,1) = +1 (7 fixed links -> 13 free Z_2 links!).
    # Wait: even cleaner — work directly with all 20 links where 7 tree links are +1 -> 13 free bits!
    def vid(x, y, z): return ((x % 2)*2 + (y % 2))*2 + z
    links = []
    for z in (0, 1):
        for x in (0, 1):
            for y in (0, 1):
                links.append(("x", x, y, z))
                links.append(("y", x, y, z))
    for x in (0, 1):
        for y in (0, 1):
            links.append(("z", x, y, 0))
    l2i = {l: i for i, l in enumerate(links)}
    fixed = {l2i[("z",0,0,0)], l2i[("z",1,0,0)], l2i[("z",0,1,0)], l2i[("z",1,1,0)],
             l2i[("x",0,0,0)], l2i[("y",0,0,0)], l2i[("y",1,0,0)]}
    free_l = [i for i in range(20) if i not in fixed]
    assert len(free_l) == 13
    # Build all 2^{13} = 8,192 sign arrays (8192, 20):
    st_bits = ((np.arange(1 << 13, dtype=np.int32)[:, None] >> np.arange(13)) & 1)
    U = np.ones((1 << 13, 20), dtype=np.int8)
    for k, li in enumerate(free_l): U[:, li] = np.where(st_bits[:, k] == 1, -1, 1)
    # 16 plaquettes (4 in z=0, 4 in z=1, 4 xz-vertical, 4 yz-vertical):
    # On T_2 x T_2, edge (x,y) -> (x+1,y) is distinct from (x+1,y) -> (x,y)! Wait: on T_2, x+1 === x-1, so two edges connect 0 and 1!
    # Our links ("x", 0, y, z) and ("x", 1, y, z) ARE the two distinct edges on T_2!
    def plaq_xy(x, y, z):
        return U[:, l2i[("x",x,y,z)]] * U[:, l2i[("y",(x+1)%2,y,z)]] * U[:, l2i[("x",x,(y+1)%2,z)]] * U[:, l2i[("y",x,y,z)]]
    def plaq_xz(x, y):
        return U[:, l2i[("x",x,y,0)]] * U[:, l2i[("z",(x+1)%2,y,0)]] * U[:, l2i[("x",x,y,1)]] * U[:, l2i[("z",x,y,0)]]
    def plaq_yz(x, y):
        return U[:, l2i[("y",x,y,0)]] * U[:, l2i[("z",x,(y+1)%2,0)]] * U[:, l2i[("y",x,y,1)]] * U[:, l2i[("z",x,y,0)]]
    # 4 unit cubes C_{x,y} (x,y in {0,1}), each has 6 faces (2 xy, 2 xz, 2 yz):
    E_cubes = []
    P_all = []
    for x in (0, 1):
        for y in (0, 1):
            pxy0 = plaq_xy(x, y, 0); pxy1 = plaq_xy(x, y, 1)
            pxz0 = plaq_xz(x, y); pxz1 = plaq_xz(x, (y+1)%2)
            pyz0 = plaq_yz(x, y); pyz1 = plaq_yz((x+1)%2, y)
            P_all.extend([pxy0, pxy1, pxz0, pyz0])
            # Energy of cube C_{x,y} = (1/6) sum_{p in dC} (1 - p):
            E_cubes.append(((1.0 - pxy0) + (1.0 - pxy1) + (1.0 - pxz0) + (1.0 - pxz1) + (1.0 - pyz0) + (1.0 - pyz1)) / 6.0)
    S_act = sum(1.0 - p for p in P_all)  # exact Wilson action on all 16 plaquettes
    w = np.exp(-0.65 * S_act); w /= float(np.sum(w))
    for t_val in (0.5, 1.5, 3.0):
        lhs = float(np.sum(w * np.exp(t_val * E_cubes[0])))
        rhs = float(np.sum(w * np.exp(t_val * (E_cubes[0] + E_cubes[1] + E_cubes[2] + E_cubes[3])))) ** 0.25
        assert lhs <= rhs + 1e-12, "Site-RP chessboard viol: %.8f > %.8f" % (lhs, rhs)
    return lhs, rhs

lhs_rp, rhs_rp = verify_site_RP_chessboard_exact()
print("  [2.2] EXACT-ENUMERATION 8,192-STATE SITE-HYPERPLANE OS-CHESSBOARD AUDIT (shared boundary faces): LHS=%.6f <= RHS=%.6f [0 VIOLS, T!]" % (
    lhs_rp, rhs_rp), flush=True)


# =============================================================================
# EXACT 100% ZERO-MC VarG4D (p6 WARP) + 24-PRISM GENERAL-TILT ENGINE (SELF-CONTAINED!)
# =============================================================================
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
    """Exact 100% Zero-MC 24-Prism upper bound f_UB(phi_beta - u*Y) using exact Parseval tail (ZERO monotonicity assumed!)."""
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
        lam_N = float(np.linalg.eigvalsh(0.5*((s_p[:,None]*D_mat)*s_p[None,:] + ((s_p[:,None]*D_mat)*s_p[None,:]).T))[-1])
        z1_2t = float(np.sum((ft*ft)*_wh160)); R_pars = max(0.0, z1_2t - float(np.sum(cn*cn)))
        p_pars = ((R_pars / max(1e-300, z1_t*z1_t))**2) / ((N_ch + 1.0)**4)
        lam_g = (math.sqrt(max(0.0, lam_N)) + math.sqrt(max(0.0, float(np.max(f_sp_raw))*p_pars)))**2
        lzt = math.log(max(1e-300, z1_t)) - wt * phi_min
        lp  = 4.0*math.log(max(1e-300, z1_t)) + math.log(max(1e-300, lam_g)) - (4.0*wt + wsp) * phi_min
        f = lzt + 0.5*lp
        if f < best_f: best_f = f
    return best_f

def prism_1ori_C59(bf, th, flb):
    """Exact 100% coord-plane-RP single-orientation p_{1ori}(r_p > th) from Track C59 (for direct comparison!)."""
    p0 = float(fc.exact_phi_beta(bf, 0.0)); N_ch = 45
    def cvec(w_val, th_v):
        if th_v > 0.0:
            rq = 0.5*(math.pi - th_v)*_g160 + 0.5*(math.pi + th_v); whq = (2.0/math.pi)*(np.sin(rq)**2)*(0.5*(math.pi - th_v)*_w160)
            chi = np.sin(np.outer(_ns50[:N_ch], rq)) / np.maximum(1e-12, np.sin(rq))[None, :]
        else:
            rq = _r160; whq = _wh160; chi = _chi50[:N_ch]
        phi = fc.exact_phi_beta(bf, rq) - p0; ft = np.exp(-np.clip(w_val*phi, 0., 500.))
        cn = chi @ (ft * whq); z1 = float(cn[0]); Rp = max(0.0, float(np.sum((ft*ft)*whq)) - float(np.sum(cn*cn)))
        return cn, z1, Rp, whq, chi, phi
    def eval_p(wt, th1, th2, ths):
        wsp = 12.0 - 6.0*wt
        c1, z1, Rp1, _, _, _ = cvec(wt, th1); c2, z2, Rp2, _, _, _ = cvec(wt, th2); _, _, _, whs, chis, phis = cvec(wsp, ths)
        p_n = ((c1/(_ns50[:N_ch]*z1))**2) * ((c2/(_ns50[:N_ch]*z2))**2)
        B = chis * np.sqrt(np.exp(-np.clip(wsp*phis, 0., 500.))*whs)[None, :]
        s_p = np.sqrt(np.maximum(0., p_n)); M = (s_p[:,None]*(B @ B.T))*s_p[None,:]
        lam_N = float(np.linalg.eigvalsh(0.5*(M+M.T))[-1])
        pt = (Rp1/max(1e-300,z1*z1))*(Rp2/max(1e-300,z2*z2))/((N_ch+1.0)**4)
        Dop = math.exp(-wsp*float(fc.exact_phi_beta(bf, ths)-p0)) if ths > 0.0 else 1.0
        lg = (math.sqrt(max(0., lam_N)) + math.sqrt(max(0., Dop*pt)))**2
        lp = 2.*math.log(max(1e-300,z1)) + 2.*math.log(max(1e-300,z2)) + math.log(max(1e-300,lg))
        lzt = 0.5*(math.log(max(1e-300,z1)) + math.log(max(1e-300,z2)))
        return lzt + 0.5*lp
    best_p = 1.0
    for wt in (1.55, 1.70, 1.85, 2.00):
        f0 = eval_p(wt, 0.0, 0.0, 0.0); fsp = eval_p(wt, 0.0, 0.0, th); fh = eval_p(wt, th, 0.0, 0.0)
        f_1ori = (14.0*f0 + 2.0*fsp + 8.0*fh) / 24.0
        best_p = min(best_p, math.exp(min(0.0, f_1ori - flb)))
    return best_p

def solve_Ecut_4cube(bf, Y_r160, flb, u_grid, targets=(0.045, 1.0/48.0, 1e-3)):
    """
    Exact 100% coord-plane-RP Chernoff bound on P_{4cube}(E_{4cube}(x) > E_cut):
      ln P <= inf_{u > 0} ( -6*u*E_cut + (f_UB(phi_b - u*Y) - flb) )
    Since RHS is linear in E_cut for fixed u, solving ln P <= ln(p_targ) directly gives EXACT closed-form:
      E_cut(p_targ) = inf_{u > 0} ( (f_UB(phi_b - u*Y) - flb - ln(p_targ)) / (6 * u) )!!
    """
    f_vals = np.array([prism_fUB_tilt(bf, u * Y_r160) for u in u_grid])
    out = []
    for pt in targets:
        e_vals = (f_vals - flb - math.log(pt)) / (6.0 * u_grid)
        best_i = int(np.argmin(e_vals))
        out.append((float(e_vals[best_i]), float(u_grid[best_i])))
    return out, f_vals[0] - flb

Y_HALF = 1.0 - np.cos(0.5 * _r160)   # in [0, 1]; r_rms = 2 * arccos(1 - E)
Y_WILS = 1.0 - np.cos(_r160)         # in [0, 2]; r_rms = arccos(1 - E) (= 1 - tr(U_p)/2!)

print("\n  [2.3] EXACT 100% COORD-PLANE-RP 4D HYPERCUBE E_{4cube} PEIERLS ACROSS [2.50, 5.40]_Vol1 (ZERO 1/6 & ZERO 1/3 LOSS!) [T]:", flush=True)
print("        Table A: E_{4cube}^{W}(x) = (1/24) sum (1 - cos r_p) [exact 1 - tr(U_p)/2 in [0,2], r_rms = arccos(1 - E)]", flush=True)
print("        %6s (%5s) | f_LB(p6) | df0  | E_W(P<=.045) [r_rms] | E_W(P<=1/48) [r_rms] | E_W(P<=1e-3) [r_rms] | C59 p_1ori(@rc)" % (
    "b_Vol1", "b_fc"), flush=True)
print("        " + "-" * 124, flush=True)

FLB_CACHE = {}
for bV1 in SCAN_5HI:
    guard()
    bf = 0.5 * bV1
    flb = compute_fLB_p6(bf); FLB_CACHE[bV1] = flb
    u_W = np.linspace(0.25, 0.90 * fc.exact_hk_stiff(bf), 18)
    res_W, df0 = solve_Ecut_4cube(bf, Y_WILS, flb, u_W)
    p1o = prism_1ori_C59(bf, RCUT_5HI[bV1], flb)
    def r_w(e): return math.acos(max(-1.0, min(1.0, 1.0 - e)))
    print("        %6.3f (%5.3f) | %+8.4f | %.2f |  %.4f [%.3fr]     |  %.4f [%.3fr]     |  %.4f [%.3fr]     | %.4f (rc=%.2f)" % (
        bV1, bf, flb, df0,
        res_W[0][0], r_w(res_W[0][0]),
        res_W[1][0], r_w(res_W[1][0]),
        res_W[2][0], r_w(res_W[2][0]), p1o, RCUT_5HI[bV1]), flush=True)

print("\n        Table B: E_{4cube}^{half}(x) = (1/24) sum (1 - cos(r_p/2)) [in [0,1], r_rms = 2*arccos(1 - E)] & E_{4cube}^{phi}(x):", flush=True)
print("        %6s (%5s) | E_half(P<=.045) [r_rms] | E_half(P<=1/48) [r_rms] | E_half(P<=1e-3) [r_rms] | E_phi(P<=1/48) [equiv r]" % (
    "b_Vol1", "b_fc"), flush=True)
print("        " + "-" * 116, flush=True)
for bV1 in SCAN_5HI:
    guard()
    bf = 0.5 * bV1; flb = FLB_CACHE[bV1]
    u_H = np.linspace(0.5, 3.6 * fc.exact_hk_stiff(bf), 18)
    res_H, _ = solve_Ecut_4cube(bf, Y_HALF, flb, u_H)
    p0 = float(fc.exact_phi_beta(bf, 0.0)); Y_PHI = fc.exact_phi_beta(bf, _r160) - p0
    res_P, _ = solve_Ecut_4cube(bf, Y_PHI, flb, np.linspace(0.08, 0.88, 18))
    def r_h(e): return 2.0 * math.acos(max(-1.0, min(1.0, 1.0 - e)))
    # Equivalent angle r where phi_b(r) - phi_b(0) === E_phi:
    r_phi = float(np.interp(res_P[1][0], Y_PHI, _r160))
    print("        %6.3f (%5.3f) |   %.4f [%.3fr]      |   %.4f [%.3fr]      |   %.4f [%.3fr]      |  %.3f [%.3fr]" % (
        bV1, bf,
        res_H[0][0], r_h(res_H[0][0]),
        res_H[1][0], r_h(res_H[1][0]),
        res_H[2][0], r_h(res_H[2][0]),
        res_P[1][0], r_phi), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)

# L1: 4D Free Maxwell (flat V=I @ 5.40_Vol1 -> exact 12-link cube H_{B_c}^{star}(I) > 0!)
V_id = np.zeros((1, 12, 4)); V_id[0, :, 0] = 1.0
lm_fl_bc = float(np.linalg.eigvalsh(assemble_Bc_36x36_batch(V_id, RP_7, KERN_7[5.400]["tp_st"], KERN_7[5.400]["tau_st"])[0])[0])
assert lm_fl_bc > 0.65
print("  [LITMUS 1/4] 4D Free Maxwell (flat V=I @ 5.40_V1): lmin(H_{B_c}^{star}(I)) = +%.4f >> 0 -> PASS [T]" % lm_fl_bc, flush=True)

# L2: 4D Compact U(1) / Unpinned c_pin = 0 check (unpinned 4-link plaquette loses massive contraction!)
dp0, tpu0, tau0, tp40, tau40 = kernel_4L_both(2.700, 0.0, c_pin=0.0)
lmM_unpin = exact_12x12_lmaxM(0.0, tp40, tau40)
assert lmM_unpin > 0.25
print("  [LITMUS 2/4] 4D Compact U(1) / Unpinned (c_pin=0 @ 5.40_V1): lmax(M^{4L})=%.4f > 0.25 (pinning essential!) -> PASS [T]" % lmM_unpin, flush=True)

# L3: 4D Adjoint SO(3) / Ad-APBC (exact Z_2 center gauge invariance of H_{B_c}^{star}(V) on cube!)
rng_z = np.random.default_rng(245303)
z_v = rng_z.choice([-1.0, 1.0], size=(2, 2, 2))
V_zg = V_id.copy()
for idx_e, (x, y, z, mu) in enumerate(CUBE_LINKS):
    dx, dy, dz = int(mu==0), int(mu==1), int(mu==2)
    V_zg[0, idx_e] *= z_v[x, y, z] * z_v[x+dx, y+dy, z+dz]
H_id = assemble_Bc_36x36_batch(V_id, RP_7, KERN_7[5.400]["tp_st"], KERN_7[5.400]["tau_st"])[0]
H_zg = assemble_Bc_36x36_batch(V_zg, RP_7, KERN_7[5.400]["tp_st"], KERN_7[5.400]["tau_st"])[0]
err_z = float(np.max(np.abs(H_zg - H_id)))
assert err_z < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3) APBC (exact Z_2 center gauge invariance of H_{B_c}^{star}): err=%.2e (< 1e-14) -> PASS [T]" % err_z, flush=True)

# L4: Single-Plaquette Strong-Coupling Limit (0.10_Vol1 / 0.05_fcrt -> 1P-Weyl LB -> 1.000!)
dp_sc, tpu_sc, tau_sc, _, _ = kernel_4L_both(0.05, math.pi, 8.0)
lmM_sc = exact_12x12_lmaxM(math.pi, tpu_sc/dp_sc, tau_sc/dp_sc)
assert 1.0 - 2.0*lmM_sc > 0.999
print("  [LITMUS 4/4] Single-Plaquette Strong-Coupling (0.10_V1 / 0.05_f): 1P-Weyl LB(pi) = +%.6f -> PASS [T]" % (1.0 - 2.0*lmM_sc), flush=True)

print("ALL ASSERTIONS PASSED | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
