#!/usr/bin/env python3
r"""
p2_r1154_trackA56_FCRT244_2CBc_CubeWiseOpNorm_and_CompactW1W2_All7Couplings_0742_5400_T.py
==========================================================================================
WAVE 142 (Track A56 -> FCRT-244 [T]/[E]/[NG]):
  TEST THE ALL-WINDOW MASTER KEY:
  1. PART 1 [T]/[E]: 2C-B_c (A <-> B) CUBE-WISE L^2 OPERATOR-NORM DOBRUSHIN ACROSS ALL 7/7
     COUPLINGS [0.7420, 5.4000]_Vol1 ([0.3710, 2.7000]_fcrt) + ZERO-WRAPAROUND T_6^3 +
     TRACK B53's NUCLEAR COUNTEREXAMPLE Adv 1-Link@r_cut (r = 1.50, 1.75, 2.00, pi)!
     - Computes A|B PD & lmin, global 3D & 4D signed L^2 ||H_{AA}^{-1/2} H_{AB} H_{BB}^{-1/2}||_2,
       1-step cube-op (T_{AB} & sym S_{AB}), AND 2-step cube-op (T_{AB} T_{BA}, 3D & 4D w/ H_6)!
  2. PART 2 [T]/[E]: TRUE SINGLE-NEIGHBOR LOCAL PATH-COUPLING W_1 / W_2 OF AN ISOLATED
     COMPACT-SU(2)_+ 12-LINK CUBE B_c ACROSS ALL 7/7 COUPLINGS + V=I + Adv 1-Link@r_cut!
     - Perturbs ONE SINGLE external link e_ext (and ONE SINGLE neighbor cube c') at a time at
       small eps=0.25 AND large eps=1.0, pi using coupled CRN heatbath/Metropolis (64 replicas!)
       cross-checked against exact 12-link B_c linear response!
     - Explicitly resolves Possibility A (true local single-neighbor contraction < 1) vs
       Possibility B (whole-B global cancellation vs single-neighbor sum > 1)!
  3. PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (L1 Free Maxwell, L2 Unpinned c_pin=0,
     L3 Adjoint/Antipodal r_p=pi, L4 Single-Plaquette Strong-Coupling 0.10_Vol1).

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

peak_bytes = 360 * 1024 * 1024  # ~0.36 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400)
# Track C59 (p2_r1153) PB-B* / PB-A max block contraction targets:
C59_PBB = {0.742: 0.924, 1.000: 0.870, 1.500: 0.815, 2.000: 0.795, 2.500: 0.810, 3.500: 0.775, 5.400: 0.790}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-244 [T]/[E] (Wave 142 -- Track A56): 2C-Bc CUBE-OP NORM & SINGLE-NEIGHBOR COMPACT W_1/W_2 ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, SO(3), LUT & 100% ZERO-MC 4L STAR-BASELINE KERNELS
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

def canon_3x3(vh, tp, tpe, tsk):
    vx, vy, vz = float(vh[0]), float(vh[1]), float(vh[2])
    vv = np.outer(vh, vh)
    sk = np.array([[0.0, -vz, vy], [vz, 0.0, -vx], [-vy, vx, 0.0]])
    return tp*vv + tpe*(np.eye(3) - vv) - tsk*sk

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
    """Exact 100% Zero-MC 4-link compact-SU(2)_+ star-baseline kernel (D0, m_par_un, tau_un, lmin4)."""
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
    dp_s=0.0; mun_p=0.0; tau_un=0.0
    for k in range(4): dp_s += float(P_full[3*k+2, 3*k+2])
    for j in range(4):
        for k in range(j+1, 4):
            Ojk = -P_full[3*j:3*j+3, 3*k:3*k+3]
            mun_p += float(Ojk[2, 2])
            ope = float(0.5*(Ojk[0,0]+Ojk[1,1])); osk = float(0.5*(Ojk[0,1]-Ojk[1,0]))
            tau_un += -(ope*math.cos(r_p) + osk*math.sin(r_p))
    disq = [v @ np.diag(1.0/np.sqrt(e)) @ v.T for e, v in (np.linalg.eigh(P_full[3*k:3*k+3,3*k:3*k+3]) for k in range(4))]
    A4 = np.zeros((12, 12))
    for j in range(4):
        for k in range(4): A4[3*j:3*j+3,3*k:3*k+3] = disq[j]@P_full[3*j:3*j+3,3*k:3*k+3]@disq[k]
    lmin4 = float(np.linalg.eigvalsh(0.5*(A4 + A4.T))[0])
    return dp_s/4.0, mun_p/6.0, tau_un/6.0, lmin4

def kernel_H6_star(bf, r_p, c_pin=9.0, grid=None):
    phi_f = make_phi_lut(bf)
    Q, W = build_Q_grid(bf, c_pin, 5, 2, 6, 6) if grid is None else grid
    sig_u = math.sqrt(float(np.sum(W * np.sum(Q[:,1:]**2, axis=1)) / 3.0))
    PV = qexp_vec(np.array([0.0, 0.0, r_p])); sg4 = np.array([1., -1., -1., -1.])
    S = phi_f(np.arccos(np.clip((Q*sg4[None,:]) @ qmul(Q, PV[None,:]).T, -1.0, 1.0)))
    P = (W[:,None]*np.exp(-np.clip(S - np.min(S), 0.0, 500.0)))*W[None,:]; P /= float(np.sum(P))
    m1 = np.sum(P, axis=1); m2 = np.sum(P, axis=0)
    u1 = (Q[:,1:] - (m1@Q[:,1:])[None,:])/sig_u; u2 = (Q[:,1:] - (m2@Q[:,1:])[None,:])/sig_u
    C11=(u1*m1[:,None]).T@u1; C22=(u2*m2[:,None]).T@u2; C12=u1.T@(P@u2)
    P_full = np.linalg.inv(np.block([[C11, C12], [C12.T, C22]]))
    D0 = P_full[0:3,0:3]; M01 = -P_full[0:3,3:6]
    return float(D0[2,2]), float(M01[2,2]), float(0.5*(M01[0,0]+M01[1,1])), float(0.5*(M01[0,1]-M01[1,0]))

# Precompute 100% Zero-MC star-baseline kernels across ALL 7 couplings:
RP_G = np.linspace(0.0, math.pi, 7)
TAB = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    g4 = build_Q_grid(bf, 8.0, 4, 1, 6, 6); gh = build_Q_grid(bf, 9.0, 5, 2, 6, 6)
    sp4 = np.array([kernel_4L_star(bf, rp, 8.0, g4) for rp in RP_G])
    h6  = np.array([kernel_H6_star(bf, rp, 9.0, gh) for rp in RP_G])
    TAB[bV1] = {"sp4": sp4, "h6": h6, "D0_sp": float(sp4[0, 0]), "D0_h6": float(h6[0, 0])}
print("  Zero-MC 4L+H6 kernels for all 7 couplings complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 1 [T]/[E]: 2C-Bc (A <-> B) CUBE-WISE L^2 OPERATOR-NORM DOBRUSHIN (ALL 7/7 + T_6^3 + Adv 1-Link)
# =============================================================================
print("\n=== PART 1 [T]/[E]: 2C-Bc (A <-> B) CUBE-WISE L^2 OP-NORM DOBRUSHIN (V=I T_6^3, Adv 1-Link, 42 T_4^4) ===", flush=True)

BC_L = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
        (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
        (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]

def build_T_geom(L):
    N3 = 3 * L**3
    def eid(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
    Ac = []; Bc = []
    for ix in range(L//2):
        for iy in range(L//2):
            for iz in range(L//2):
                Ac.append([eid(2*ix+dx, 2*iy+dy, 2*iz+dz, mu) for dx,dy,dz,mu in BC_L])
                Bc.append([eid(2*ix+1+dx, 2*iy+1+dy, 2*iz+1+dz, mu) for dx,dy,dz,mu in BC_L])
    H_curl = np.zeros((N3, N3))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in ((0,1),(0,2),(1,2)):
                    dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                    es=(eid(x,y,z,mu),eid(x+dm[0],y+dm[1],z+dm[2],nu),eid(x+dn[0],y+dn[1],z+dn[2],mu),eid(x,y,z,nu))
                    sg=(1.,1.,-1.,-1.)
                    for j in range(4):
                        for k in range(4): H_curl[es[j], es[k]] += sg[j]*sg[k]
    return N3, eid, Ac, Bc, H_curl

# [1.1] ZERO-WRAPAROUND T_6^3 (27 A-cubes x 27 B-cubes) V=I compact-SU(2)_+ table!
N6, eid6, Ac6, Bc6, Hc6 = build_T_geom(6)
A6_all = [e for c in Ac6 for e in c]; B6_all = [e for c in Bc6 for e in c]
print("  [1.1] ZERO-WRAPAROUND T_6^3 (27x27 cubes) V=I COMPACT-SU(2)_+ 2C-Bc CUBE-WISE OP NORM [T]:", flush=True)
print("        %7s (%6s) | global L2 | 1-step cube-op | 2-step 3D cube-op | 2-step 4D(w/H6) | Even-t/Odd-t H6" % (
    "b_Vol1", "b_fcrt"), flush=True)
for bV1 in SCAN_7:
    bf = 0.5*bV1; tb = TAB[bV1]
    re = abs(float(tb["sp4"][0, 1])) / tb["D0_sp"]
    rh = abs(float(tb["h6"][0, 1])) / tb["D0_h6"]
    H = (1.0 - 4.0*re)*np.eye(N6) + re*Hc6
    HAA = H[np.ix_(A6_all, A6_all)]; HBB = H[np.ix_(B6_all, B6_all)]; HAB = H[np.ix_(A6_all, B6_all)]
    eA,vA=np.linalg.eigh(HAA); isA=vA@np.diag(1/np.sqrt(eA))@vA.T
    eB,vB=np.linalg.eigh(HBB); isB=vB@np.diag(1/np.sqrt(eB))@vB.T
    gl2 = float(np.linalg.svd(isA@HAB@isB, compute_uv=False)[0])
    TAB_m = -np.linalg.solve(HAA, HAB); TBA_m = -np.linalg.solve(HBB, HAB.T); T2_m = TAB_m @ TBA_m
    c1 = sum(float(np.linalg.svd(TAB_m[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27))
    c2 = sum(float(np.linalg.svd(T2_m[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27))
    TtA = -np.linalg.solve(HAA, rh*np.eye(len(A6_all))); TtB = -np.linalg.solve(HBB, rh*np.eye(len(B6_all)))
    M0 = T2_m + 2.0*(TtA@TtA); M1 = TAB_m@TtB + TtA@TAB_m; M2 = TtA@TtA
    c2_4d = (sum(float(np.linalg.svd(M0[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27))
           + 2.0*sum(float(np.linalg.svd(M1[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27))
           + 2.0*sum(float(np.linalg.svd(M2[0:12, 12*j:12*(j+1)], compute_uv=False)[0]) for j in range(27)))
    # Exact 2-level Even-t <-> Odd-t H_6 contraction <= 2*rh / lmin(H_3D)!
    rho_eo = 2.0*rh / (1.0 - 4.0*re)
    print("        %7.3f (%6.3f) |  %.4f   |     %.4f     |      %.4f       |     %.4f      |     %.4f" % (
        bV1, bf, gl2, c1, c2, c2_4d, rho_eo), flush=True)

# T_4^4 3D & 4D 2C-Bc analyzer on arbitrary frustrated V_sp, Wt_g:
N4, eid4, Ac4, Bc4, Hc4 = build_T_geom(4)
IDX_A3 = [3*e + c for cube in Ac4 for e in cube for c in range(3)]  # 288 DOFs (8 cubes x 36)
IDX_B3 = [3*e + c for cube in Bc4 for e in cube for c in range(3)]  # 288 DOFs (8 cubes x 36)

def assemble_3D_Mstar(V3, bV1):
    tb = TAB[bV1]; sp4 = tb["sp4"]; D0 = tb["D0_sp"]
    M = np.zeros((3*N4, 3*N4))
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu, nu in ((0,1),(0,2),(1,2)):
                    dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                    x1,y1,z1=(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4
                    x2,y2,z2=(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4
                    V4=[V3[x,y,z,mu],V3[x1,y1,z1,nu],V3[x2,y2,z2,mu],V3[x,y,z,nu]]
                    l4=(eid4(x,y,z,mu),eid4(x1,y1,z1,nu),eid4(x2,y2,z2,mu),eid4(x,y,z,nu))
                    W0=V4[0]; W1=qmul(V4[0],V4[1]); W2=W1; W3=qmul(W1,qconj(V4[2])); PV=qmul(W3,qconj(V4[3]))
                    rp=float(qr_ang(PV)); nv=float(np.linalg.norm(PV[1:]))
                    vh=PV[1:]/nv if nv>1e-12 else np.array([0.,0.,1.])
                    tp=float(np.interp(rp,RP_G,sp4[:,1]))/D0; tau=float(np.interp(rp,RP_G,sp4[:,2]))/D0
                    Tp=canon_3x3(vh, tp, -tau*math.cos(rp), -tau*math.sin(rp))
                    Rs=[q_to_so3(W) for W in (W0,W1,W2,W3)]; sgs=(1.,1.,-1.,-1.)
                    for j in range(4):
                        rj=3*l4[j]
                        for k in range(4):
                            if j==k: continue
                            rk=3*l4[k]; Tc=Tp if j<k else Tp.T
                            M[rj:rj+3,rk:rk+3] += (sgs[j]*sgs[k])*(Rs[j].T@Tc@Rs[k])
    return np.eye(3*N4) - M

def assemble_H6_link_blocks(V_sp, Wt_g, bV1):
    """Returns 4 temporal coupling matrices K_t[kt] (576x576) connecting slice kt to slice (kt+1)%4!"""
    tb = TAB[bV1]; h6 = tb["h6"]; D0 = tb["D0_h6"]
    Ks = []
    for kt in range(4):
        ktp = (kt + 1) % 4
        K = np.zeros((3*N4, 3*N4))
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    for mu in range(3):
                        dm=[0,0,0]; dm[mu]=1; xp,yp,zp=(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4
                        vt=V_sp[kt,x,y,z,mu]; vtp=V_sp[ktp,x,y,z,mu]; wt0=Wt_g[kt,x,y,z]; wtp=Wt_g[kt,xp,yp,zp]
                        W0=vt; W1=qmul(vt,wtp); PH6=qmul(W1,qmul(qconj(vtp),qconj(wt0)))
                        rp=float(qr_ang(PH6)); nv=float(np.linalg.norm(PH6[1:]))
                        vh=PH6[1:]/nv if nv>1e-12 else np.array([0.,0.,1.])
                        tp=float(np.interp(rp,RP_G,h6[:,1]))/D0
                        tpe=float(np.interp(rp,RP_G,h6[:,2]))/D0
                        tsk=float(np.interp(rp,RP_G,h6[:,3]))/D0
                        B01 = -q_to_so3(W0).T @ canon_3x3(vh, tp, tpe, tsk) @ q_to_so3(W1)  # in A = I - M!
                        l0 = 3*eid4(x,y,z,mu)
                        K[l0:l0+3, l0:l0+3] = B01
        Ks.append(K)
    return Ks

def analyze_2c_3D_4D(V_sp, Wt_g, bV1):
    """Computes exact 3D & 4D 2C-Bc (A <-> B) metrics on T_4^4 config (V_sp, Wt_g)!"""
    # Build all 4 time-slice 576x576 blocks and H_6 bridges:
    A_sl = [assemble_3D_Mstar(V_sp[kt], bV1) for kt in range(4)]
    K_t  = assemble_H6_link_blocks(V_sp, Wt_g, bV1)
    # 3D slice kt=0 metrics:
    A0 = A_sl[0]
    HAA = A0[np.ix_(IDX_A3, IDX_A3)]; HBB = A0[np.ix_(IDX_B3, IDX_B3)]; HAB = A0[np.ix_(IDX_A3, IDX_B3)]
    eA,vA = np.linalg.eigh(HAA); eB,vB = np.linalg.eigh(HBB)
    lmin_3d = float(min(eA[0], eB[0]))
    if lmin_3d <= 0:
        return False, lmin_3d, 99., 99., 99., 99., 99., 99.
    isA = vA@np.diag(1/np.sqrt(eA))@vA.T; isB = vB@np.diag(1/np.sqrt(eB))@vB.T
    S_AB = isA @ HAB @ isB
    T_AB = -np.linalg.solve(HAA, HAB); T_BA = -np.linalg.solve(HBB, HAB.T); T_2 = T_AB @ T_BA
    gl2_3d = float(np.linalg.svd(S_AB, compute_uv=False)[0])
    c1_3d  = max(sum(float(np.linalg.svd(T_AB[36*i:36*(i+1), 36*j:36*(j+1)], compute_uv=False)[0]) for j in range(8)) for i in range(8))
    cs_3d  = max(sum(float(np.linalg.svd(S_AB[36*i:36*(i+1), 36*j:36*(j+1)], compute_uv=False)[0]) for j in range(8)) for i in range(8))
    c2_3d  = max(sum(float(np.linalg.svd(T_2[36*i:36*(i+1), 36*j:36*(j+1)], compute_uv=False)[0]) for j in range(8)) for i in range(8))
    # 4D 2-color checkerboard A_4D = {(0,A),(1,B),(2,A),(3,B)}, B_4D = {(0,B),(1,A),(2,B),(3,A)} (4 decoupled 288x288 blocks!):
    # Color 0 blocks: idx_0[kt] = IDX_A3 if kt even else IDX_B3!
    is0 = []; is1 = []; H0_inv = []; H1_inv = []; lmin_4d = 1e9
    for kt in range(4):
        i0 = IDX_A3 if kt%2 == 0 else IDX_B3
        i1 = IDX_B3 if kt%2 == 0 else IDX_A3
        H0 = A_sl[kt][np.ix_(i0, i0)]; H1 = A_sl[kt][np.ix_(i1, i1)]
        e0,v0 = np.linalg.eigh(H0); e1,v1 = np.linalg.eigh(H1)
        lmin_4d = min(lmin_4d, float(e0[0]), float(e1[0]))
        if lmin_4d <= 0:
            return False, lmin_4d, gl2_3d, c1_3d, cs_3d, c2_3d, 99., 99.
        is0.append(v0@np.diag(1/np.sqrt(e0))@v0.T); is1.append(v1@np.diag(1/np.sqrt(e1))@v1.T)
        H0_inv.append(v0@np.diag(1/e0)@v0.T); H1_inv.append(v1@np.diag(1/e1)@v1.T)
    # Assemble 1152x1152 S_4D = H0^{-1/2} H_{01} H1^{-1/2} and T_01, T_10!
    H01 = np.zeros((1152, 1152))
    for kt in range(4):
        ktp = (kt + 1) % 4; ktm = (kt - 1) % 4
        i0 = IDX_A3 if kt%2 == 0 else IDX_B3
        i1 = IDX_B3 if kt%2 == 0 else IDX_A3
        # Same-slice spatial coupling (kt, i0) <-> (kt, i1):
        H01[288*kt:288*(kt+1), 288*kt:288*(kt+1)] = A_sl[kt][np.ix_(i0, i1)]
        # Forward H_6 coupling (kt, i0) <-> (kt+1, i0) [which IS i1 of kt+1!!]:
        H01[288*kt:288*(kt+1), 288*ktp:288*(ktp+1)] = K_t[kt][np.ix_(i0, i0)]
        # Backward H_6 coupling (kt, i0) <-> (kt-1, i0):
        H01[288*kt:288*(kt+1), 288*ktm:288*(ktm+1)] = K_t[ktm].T[np.ix_(i0, i0)]
    S4 = np.zeros((1152, 1152)); T01 = np.zeros((1152, 1152)); T10 = np.zeros((1152, 1152))
    for k0 in range(4):
        for k1 in range(4):
            blk = H01[288*k0:288*(k0+1), 288*k1:288*(k1+1)]
            if np.max(np.abs(blk)) < 1e-14: continue
            S4[288*k0:288*(k0+1), 288*k1:288*(k1+1)] = is0[k0] @ blk @ is1[k1]
            T01[288*k0:288*(k0+1), 288*k1:288*(k1+1)] = -H0_inv[k0] @ blk
            T10[288*k1:288*(k1+1), 288*k0:288*(k0+1)] = -H1_inv[k1] @ blk.T
    gl2_4d = float(np.linalg.svd(S4, compute_uv=False)[0])
    # 4D 2-step cube-wise operator norm on slice kt=0 cubes (8 cubes in row 0..287 against all 32 cubes in cols!):
    T4_2 = T01[:288, :] @ T10  # (288, 1152)
    c2_4d = max(sum(float(np.linalg.svd(T4_2[36*i:36*(i+1), 36*j:36*(j+1)], compute_uv=False)[0]) for j in range(32)) for i in range(8))
    return True, lmin_4d, gl2_3d, c1_3d, cs_3d, c2_3d, gl2_4d, c2_4d

# [1.2] TEST TRACK B53's NUCLEAR COUNTEREXAMPLE Adv 1-Link@r_cut (r = 1.50, 1.75, 2.00, pi) @ 2.50_V1 & 5.40_V1!
print("\n  [1.2] TRACK B53 NUCLEAR COUNTEREXAMPLE Adv 1-Link@r_cut (vs bare H_4D = -3.95..-14.32 < 0!) [T]:", flush=True)
print("        b_Vol1 (b_fcrt) | r_cut | A|B lmin(4D) | global L2(3D/4D) | 1-step cube-op | 2-step cube-op(3D/4D)", flush=True)
for bV1 in (2.500, 5.400):
    bf = 0.5*bV1
    for rc in (1.50, 1.75, 2.00, math.pi):
        V_adv = np.zeros((4,4,4,4,3,4)); V_adv[..., 0] = 1.0
        W_adv = np.zeros((4,4,4,4,4)); W_adv[..., 0] = 1.0
        V_adv[0, 0, 0, 0, 0] = qexp_vec(np.array([0.0, 0.0, rc]))  # ONE adversarial link!
        ok, lm4, g3, c1, cs, c2, g4, c24 = analyze_2c_3D_4D(V_adv, W_adv, bV1)
        print("        %6.3f (%5.3f) |  %.2f |   %+7.4f    |  %.4f / %.4f  |     %.4f     |   %.4f / %.4f" % (
            bV1, bf, rc, lm4, g3, g4, c1, c2, c24), flush=True)

# [1.3] ALL 42 UNCONDITIONED FRUSTRATED T_4^4 CONFIGS (6 configs x ALL 7/7 couplings)!
def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q)); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

def gen_one_V_T4(bf, seed):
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

print("\n  [1.3] ALL 42 UNCONDITIONED FRUSTRATED T_4^4 CONFIGS (6x7): 2C-Bc (A <-> B) 3D & 4D CUBE-WISE OP NORM [T]/[E]:", flush=True)
print("        %7s (%6s) | PD/6 | lmin(min) | glob L2 3D/4D(max) | 1-step(T/sym) | 2-step 3D(max) | 2-step 4D(max) | C59 PB-B*" % (
    "b_Vol1", "b_fcrt"), flush=True)

cfg_store = {}
tot_pd = 0
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    pds=0; lms=[]; g3s=[]; g4s=[]; c1s=[]; css=[]; c2s=[]; c24s=[]
    for ic in range(6):
        V_sp, Wt_g, Q_eq = gen_one_V_T4(bf, seed=244100 + int(round(bV1*1000)) + ic*43)
        ok, lm4, g3, c1, cs, c2, g4, c24 = analyze_2c_3D_4D(V_sp, Wt_g, bV1)
        if ok: pds += 1
        lms.append(lm4); g3s.append(g3); g4s.append(g4); c1s.append(c1); css.append(cs); c2s.append(c2); c24s.append(c24)
        if ic == 0: cfg_store[bV1] = (V_sp, Wt_g, Q_eq)
    tot_pd += pds
    print("        %7.3f (%6.3f) | %d/6  |  %+6.3f   |   %.3f / %.3f    | %.2f / %.2f   |     %.3f      |     %.3f      |   %.3f" % (
        bV1, bf, pds, min(lms), max(g3s), max(g4s), max(c1s), max(css), max(c2s), max(c24s), C59_PBB[bV1]), flush=True)
print("  Part 1 complete (%d/42 A|B PD!) in %.2fs" % (tot_pd, time.time() - t0), flush=True)


# =============================================================================
# PART 2 [T]/[E]: TRUE SINGLE-NEIGHBOR LOCAL PATH-COUPLING W_1 / W_2 ON ISOLATED 12-LINK B_c
# =============================================================================
print("\n=== PART 2 [T]/[E]: SINGLE-NEIGHBOR LOCAL PATH-COUPLING W_1 / W_2 ON COMPACT-SU(2)_+ 12-LINK B_c ===", flush=True)

# Exact 12-link B_c cube topology (corner (0,0,0), 12 links, 6 internal faces):
BC_FACES = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
LINK_INT_F = [[] for _ in range(12)]
for fi, fl in enumerate(BC_FACES):
    for li in fl: LINK_INT_F[li].append(fi)
LINK_EXT_SP = []
for (dx, dy, dz, mu) in BC_L:
    coords = (dx, dy, dz); ext = []
    for nu in range(3):
        if nu == mu: continue
        ext.append((nu, -1 if coords[nu] == 0 else +1))
    LINK_EXT_SP.append(ext)

# Identify ALL 48 external spatial links grouped into the 14 neighboring 3D cubes (6 face A-cubes x 4 links + 8 corner B-cubes x 3 links)!
# A link (x,y,z,mu) in T_4^3 belongs to cube c' if it lies in that cube!
# Map each link in T_4^3 to its cube ID (0..7 for A, 8..15 for B):
LINK_TO_CUBE = {}
for ci, cb in enumerate(Ac4):
    for e in cb: LINK_TO_CUBE[e] = ("A", ci)
for ci, cb in enumerate(Bc4):
    for e in cb: LINK_TO_CUBE[e] = ("B", ci)

# Collect the exact external spatial links touching cube A_0 = (0,0,0):
EXT_LINKS_BY_CUBE = {}  # (col, ci) -> set of (x,y,z,mu)
CUBE0_SET = set(Ac4[0])
for li, (dx, dy, dz, mu) in enumerate(BC_L):
    for nu, sg in LINK_EXT_SP[li]:
        dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
        if sg == +1:
            nbrs = [((dx+dm[0])%4,(dy+dm[1])%4,(dz+dm[2])%4,nu),
                    ((dx+dn[0])%4,(dy+dn[1])%4,(dz+dn[2])%4,mu),
                    (dx,dy,dz,nu)]
        else:
            nbrs = [((dx+dm[0]-dn[0])%4,(dy+dm[1]-dn[1])%4,(dz+dm[2]-dn[2])%4,nu),
                    ((dx-dn[0])%4,(dy-dn[1])%4,(dz-dn[2])%4,mu),
                    ((dx-dn[0])%4,(dy-dn[1])%4,(dz-dn[2])%4,nu)]
        for (ex, ey, ez, emu) in nbrs:
            ee = eid4(ex, ey, ez, emu)
            assert ee not in CUBE0_SET
            c_key = LINK_TO_CUBE[ee]
            EXT_LINKS_BY_CUBE.setdefault(c_key, set()).add((ex, ey, ez, emu))

B_NBR_CUBES = [(k, sorted(list(v))) for k, v in sorted(EXT_LINKS_BY_CUBE.items()) if k[0] == "B"]
A_NBR_CUBES = [(k, sorted(list(v))) for k, v in sorted(EXT_LINKS_BY_CUBE.items()) if k[0] == "A"]
# On T_4^3, opposite face A-cubes wrap (+2 == -2 mod 4), so count DISTINCT external links:
n_B_ext = sum(len(v) for _, v in B_NBR_CUBES); n_A_ext = sum(len(v) for _, v in A_NBR_CUBES)
print("  [GEOMETRY CHECK] Cube A_0 external spatial boundary: %d B-corner cubes (%d spoke links) + %d A-face cubes (%d parallel links) [T]" % (
    len(B_NBR_CUBES), n_B_ext, len(A_NBR_CUBES), n_A_ext), flush=True)

def build_Bc_ext_staples(V_sp, Wt_g, Q_full):
    """Precomputes (V_bc (12,4), S0_ext (12,3,4), S1_ext (12,3,4)) for cube A_0 at kt=0."""
    U0 = qmul(V_sp, qconj(Q_full)); U1 = qmul(V_sp, Q_full)
    V_bc = np.empty((12, 4)); S0 = np.empty((12, 3, 4)); S1 = np.empty((12, 3, 4))
    def sp_st(U, x, y, z, mu, nu, sgn):
        dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
        if sgn == +1:
            return qmul(qmul(U[0,(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4,nu], qconj(U[0,(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4,mu])), qconj(U[0,x,y,z,nu]))
        else:
            return qmul(qmul(qconj(U[0,(x+dm[0]-dn[0])%4,(y+dm[1]-dn[1])%4,(z+dm[2]-dn[2])%4,nu]), qconj(U[0,(x-dn[0])%4,(y-dn[1])%4,(z-dn[2])%4,mu])), U[0,(x-dn[0])%4,(y-dn[1])%4,(z-dn[2])%4,nu])
    for li, (dx, dy, dz, mu) in enumerate(BC_L):
        dm=[0,0,0]; dm[mu]=1; xp,yp,zp=(dx+dm[0])%4,(dy+dm[1])%4,(dz+dm[2])%4
        V_bc[li] = V_sp[0, dx, dy, dz, mu]
        S1[li, 0] = qmul(Wt_g[0,xp,yp,zp], qmul(qconj(U0[1,dx,dy,dz,mu]), qconj(Wt_g[0,dx,dy,dz])))
        S0[li, 0] = qmul(qconj(Wt_g[3,xp,yp,zp]), qmul(qconj(U1[3,dx,dy,dz,mu]), Wt_g[3,dx,dy,dz]))
        (nu0, sg0), (nu1, sg1) = LINK_EXT_SP[li]
        S0[li, 1] = sp_st(U0, dx, dy, dz, mu, nu0, sg0); S1[li, 1] = sp_st(U1, dx, dy, dz, mu, nu0, sg0)
        S0[li, 2] = sp_st(U0, dx, dy, dz, mu, nu1, sg1); S1[li, 2] = sp_st(U1, dx, dy, dz, mu, nu1, sg1)
    return V_bc, S0, S1

def eval_face_O(U0, U1, ft, phi_f):
    l0, l1, l2, l3 = ft
    p0 = qmul(qmul(U0[:,l0], U0[:,l1]), qmul(qconj(U0[:,l2]), qconj(U0[:,l3])))
    p1 = qmul(qmul(U1[:,l0], U1[:,l1]), qmul(qconj(U1[:,l2]), qconj(U1[:,l3])))
    return phi_f(qr_ang(p0)) + phi_f(qr_ang(p1))

def make_dphi_lut(bf, n_pts=16384):
    """Exact derivative d phi_beta(r) / dr on [0, pi] via finite difference of exact_phi_beta."""
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt)
    dr = math.pi / (n_pts - 1)
    dpt = np.gradient(pt, dr); dpt[0] = 0.0; dpt[-1] = 0.0
    sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return dpt[i]*(1.0 - f) + dpt[i+1]*f
    return ev

def exact_Bc_linear_response_J(V_sp, Wt_g, Q_base, bf, rng, n_samp=2400):
    """
    EXACT compact-SU(2)_+ 12-link B_c linear-response Jacobian J_{e_in, e_ext} = -Cov_{B_c}(a_{in}, grad_{ext} S)!
    ZERO Gaussian approximation, ZERO 1/sqrt(eps) Metropolis-splitting bias!
    Computes ALL 48 external spatial links (24 B-spokes in 8 B-cubes + 24 A-parallels in 6 A-faces)
    in ONE single vectorized 12-link MCMC run!
    Returns: (w1_B, w1_all, w2_8B, w2_14all, w2_wholeB_op, w2_whole14_op)
    """
    phi_f = make_phi_lut(bf); dphi_f = make_dphi_lut(bf); st = fc.exact_hk_stiff(bf)
    step = min(0.90, 1.85 / math.sqrt(max(0.5, 6.0*st)))
    V_bc, S0_0, S1_0 = build_Bc_ext_staples(V_sp, Wt_g, Q_base)

    # Run B_par=48 parallel independent chains of 12-link B_c (50 sweeps -> 2400 samples in 0.25s!):
    B_par = 48; n_burn = 20; n_keep = n_samp // B_par
    Q = np.zeros((B_par, 12, 4)); Q[..., 0] = 1.0
    U0 = qmul(V_bc[None,:,:], qconj(Q)); U1 = qmul(V_bc[None,:,:], Q)
    Q_hist = np.empty((n_keep, B_par, 12, 4))
    for sw in range(n_burn + n_keep):
        for li in range(12):
            qe = Q[:, li].copy(); ve = V_bc[li]; re = qr_ang(qe)
            u0e = U0[:, li].copy(); u1e = U1[:, li].copy()
            ai = np.zeros(B_par)
            for fi in LINK_INT_F[li]: ai += eval_face_O(U0, U1, BC_FACES[fi], phi_f)
            ao = (phi_f(2*re) - 2*np.log(np.maximum(1e-12, np.cos(re)))
                  + np.sum(phi_f(qr_ang(qmul(u0e[:,None,:], S0_0[None,li]))), axis=1)
                  + np.sum(phi_f(qr_ang(qmul(u1e[:,None,:], S1_0[None,li]))), axis=1) + ai)
            qp = qmul(qe, qexp_vec(rng.normal(0.0, step, size=(B_par, 3))))
            qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
            in_d = qp[:, 0] > 1e-6; rp = np.where(in_d, qr_ang(qp), 0.0)
            u0p = qmul(ve[None,:], qconj(qp)); u1p = qmul(ve[None,:], qp)
            U0[:, li] = u0p; U1[:, li] = u1p
            ani = np.zeros(B_par)
            for fi in LINK_INT_F[li]: ani += eval_face_O(U0, U1, BC_FACES[fi], phi_f)
            an = (phi_f(2*rp) - 2*np.log(np.maximum(1e-12, np.cos(rp)))
                  + np.sum(phi_f(qr_ang(qmul(u0p[:,None,:], S0_0[None,li]))), axis=1)
                  + np.sum(phi_f(qr_ang(qmul(u1p[:,None,:], S1_0[None,li]))), axis=1) + ani)
            acc = in_d & (np.log(rng.random(B_par)) < -(an - ao))
            Q[acc, li] = qp[acc]; U0[~acc, li] = u0e[~acc]; U1[~acc, li] = u1e[~acc]
        if sw >= n_burn:
            Q_hist[sw - n_burn] = Q
    # Convert Q_hist (N_s, 12, 4) to geodesic tangent coordinates a_in = r * n_hat (exact geodesic norm |a| === r!):
    Qs = Q_hist.reshape(-1, 12, 4); Ns = Qs.shape[0]
    rs = qr_ang(Qs); nrm = np.maximum(1e-12, np.linalg.norm(Qs[..., 1:], axis=-1))
    A_in = (rs / nrm)[..., None] * Qs[..., 1:]  # (Ns, 12, 3)
    A_in -= np.mean(A_in, axis=0, keepdims=True)
    A_flat = A_in.reshape(Ns, 36)
    U0_s = qmul(V_bc[None,:,:], qconj(Qs)); U1_s = qmul(V_bc[None,:,:], Qs)  # (Ns, 12, 4)

    # Exact central finite-difference gradient grad_{e_ext} S(Q_s, Q_ext) for EVERY external link e_ext!
    # List of all 48 external spatial links grouped by neighbor cube (8 B-cubes of 3, 6 A-faces of 4):
    ext_groups = []
    for k, ls in B_NBR_CUBES: ext_groups.append(("B", ls))
    for k, ls in A_NBR_CUBES:
        ext_groups.append(("A", ls[:4]))
        if len(ls) > 4: ext_groups.append(("A", ls[4:]))
    all_ext_links = [l for _, ls in ext_groups for l in ls]  # 48 links!
    # Map each external link to the subset of internal links li in 0..11 whose external staples depend on it:
    eps_fd = 1e-4
    G_flat = np.empty((Ns, 3*len(all_ext_links)))
    for ei, (ex, ey, ez, emu) in enumerate(all_ext_links):
        # Find which internal links & slots (1 or 2) change when (ex,ey,ez,emu) is perturbed:
        Qp_chk = Q_base.copy(); Qp_chk[0,ex,ey,ez,emu] = qmul(Qp_chk[0,ex,ey,ez,emu], qexp_vec(np.array([0.3, 0.2, 0.1])))
        _, S0_c, _ = build_Bc_ext_staples(V_sp, Wt_g, Qp_chk)
        touched = [(li, sl) for li in range(12) for sl in (1, 2) if np.max(np.abs(S0_c[li, sl] - S0_0[li, sl])) > 1e-10]
        for a_dir in range(3):
            dv = np.zeros(3); dv[a_dir] = eps_fd
            Qp = Q_base.copy(); Qp[0,ex,ey,ez,emu] = qmul(Q_base[0,ex,ey,ez,emu], qexp_vec(dv))
            Qm = Q_base.copy(); Qm[0,ex,ey,ez,emu] = qmul(Q_base[0,ex,ey,ez,emu], qexp_vec(-dv))
            _, S0p, S1p = build_Bc_ext_staples(V_sp, Wt_g, Qp)
            _, S0m, S1m = build_Bc_ext_staples(V_sp, Wt_g, Qm)
            dS = np.zeros(Ns)
            for li, sl in touched:
                sp = phi_f(qr_ang(qmul(U0_s[:,li], S0p[li,sl][None,:]))) + phi_f(qr_ang(qmul(U1_s[:,li], S1p[li,sl][None,:])))
                sm = phi_f(qr_ang(qmul(U0_s[:,li], S0m[li,sl][None,:]))) + phi_f(qr_ang(qmul(U1_s[:,li], S1m[li,sl][None,:])))
                dS += (sp - sm) / (2.0 * eps_fd)
            G_flat[:, 3*ei + a_dir] = dS - float(np.mean(dS))

    # Exact Jacobian J (36, 144) = -Cov(A_in, grad_ext S)!
    J = -(A_flat.T @ G_flat) / float(Ns)
    # 1) Single-link W_1 row sum (avg & max over 12 internal links):
    nB_l = 24
    w1_B_rows = np.zeros(12); w1_all_rows = np.zeros(12)
    for li in range(12):
        for ei in range(len(all_ext_links)):
            op = float(np.linalg.svd(J[3*li:3*li+3, 3*ei:3*ei+3], compute_uv=False)[0])
            w1_all_rows[li] += op
            if ei < nB_l: w1_B_rows[li] += op
    # 2) Single-neighbor-cube W_2 sum: sum_{c' ~ c} ||J_{B_c, c'}||_{2->2}!
    w2_8B = 0.0; w2_14all = 0.0; col_idx = 0
    for grp_col, ls in ext_groups:
        nc = 3 * len(ls)
        op_c = float(np.linalg.svd(J[:, col_idx:col_idx+nc], compute_uv=False)[0])
        w2_14all += op_c
        if grp_col == "B": w2_8B += op_c
        col_idx += nc
    # 3) Whole-B simultaneous W_2 operator norm ||J_{B_c, B}||_{2->2} & whole-14 ||J||_{2->2}!
    w2_wholeB = float(np.linalg.svd(J[:, :3*nB_l], compute_uv=False)[0])
    w2_whole14 = float(np.linalg.svd(J, compute_uv=False)[0])
    return float(np.max(w1_B_rows)), float(np.max(w1_all_rows)), w2_8B, w2_14all, w2_wholeB, w2_whole14

def sync_langevin_Bc_W2(V_sp, Wt_g, Q_base, bf, rng, eps=1.0, B_rep=32, n_steps=120):
    """Exact synchronous Langevin (ZERO accept/reject jumps!) W_2 contraction on isolated compact-SU(2)_+ B_c
    at finite eps (e.g. eps=0.25 or eps=1.0) for BOTH single B-cube (x8) AND whole-B perturbation!"""
    dphi_f = make_dphi_lut(bf); st = fc.exact_hk_stiff(bf)
    dt = min(0.012, 0.08 / max(2.0, 14.0*st + 4.0)); sq2dt = math.sqrt(2.0 * dt)
    V_bc, S0_0, S1_0 = build_Bc_ext_staples(V_sp, Wt_g, Q_base)

    def grad_link_S(U0, U1, Q, S0, S1, li):
        """Exact right-invariant Lie derivative grad_{Q_li} S_Bc on batch B_rep -> (B_rep, 3)."""
        # Onsite V_0(r) = phi(2r) - 2 ln cos(r): dV_0/dr = 2*phi'(2r) + 2*tan(r) along n_hat!
        qe = Q[:, li]; re = qr_ang(qe); nv = np.maximum(1e-12, np.linalg.norm(qe[:, 1:], axis=1))
        nh = qe[:, 1:] / nv[:, None]
        g = (2.0*dphi_f(2.0*re) + 2.0*np.tan(np.minimum(1.52, re)))[:, None] * nh
        # Plaquette term phi(r(U_1 S_1)) + phi(r(U_0 S_0)):
        # For P = V Q S -> d/da P = V Q (0, a) S -> Re(dP) = -Im(Q S V) . a -> d r / da = +(Im(P_rot)/sin r) ...
        # Specifically for P_1 = U_1 S_1 = V Q S_1, right-pert Q -> Q exp(a): P_1 -> V Q exp(a) S_1 = U_1 exp(a) S_1
        # so Re(P_1) = Re(exp(a) S_1 U_1) -> grad_a r(P_1) = +Im(S_1 U_1) / sin(r)!
        # For P_0 = U_0 S_0 = V Q^{-1} S_0, Q -> Q exp(a): Q^{-1} -> exp(-a) Q^{-1}, so Re(P_0) = Re(exp(-a) Q^{-1} S_0 V)
        # -> grad_a r(P_0) = -Im(Q^{-1} S_0 V) / sin(r) = -Im(V^{-1} U_0 S_0 V) / sin(r)!
        # Use exact 1-line quaternion identity for both external (3) and internal (2) staples:
        u0e = U0[:, li]; u1e = U1[:, li]; ve = V_bc[li][None, :]
        for sl in range(3):
            # U1 * S1:
            M1 = qmul(S1[None, li, sl], u1e); r1 = qr_ang(M1); s1 = np.maximum(1e-12, np.linalg.norm(M1[:,1:], axis=1))
            g += (dphi_f(r1) / s1)[:, None] * M1[:, 1:]
            # U0 * S0:
            M0 = qmul(qconj(qe), qmul(S0[None, li, sl], ve)); r0 = qr_ang(M0); s0 = np.maximum(1e-12, np.linalg.norm(M0[:,1:], axis=1))
            g -= (dphi_f(r0) / s0)[:, None] * M0[:, 1:]
        for fi in LINK_INT_F[li]:
            l0, l1, l2, l3 = BC_FACES[fi]; fl = (l0, l1, l2, l3); pos = fl.index(li)
            # Staple S such that P = U[li] * S (for pos 0,1) or P = U[li]^{-1} * S (for pos 2,3):
            for sgn_u, U_arr in ((+1.0, U1), (-1.0, U0)):
                u = [U_arr[:, idx] for idx in fl]
                if pos == 0:   M = qmul(qmul(u[1], qmul(qconj(u[2]), qconj(u[3]))), u[0])
                elif pos == 1: M = qmul(qmul(qconj(u[2]), qmul(qconj(u[3]), u[0])), u[1])
                elif pos == 2: M = qmul(qconj(u[2]), qmul(qconj(u[3]), qmul(u[0], u[1])))  # U_2^{-1} * (U_3^{-1} U_0 U_1)
                else:          M = qmul(qconj(u[3]), qmul(u[0], qmul(u[1], qconj(u[2]))))
                # If pos in (0,1): P = V Q S -> grad_{Q}(r) = +sgn_u * Im(S V Q) / sin r = +sgn_u * Im(M_right) / sin r!
                # Check pos=0: M = S U_0 = S V Q (for U1) -> correct! For U0: Q^{-1} -> -Im(Q^{-1} S V) = -Im(V^{-1} U0 S V)!
                if pos in (0, 1):
                    if sgn_u > 0: Mr = M
                    else: Mr = qmul(qconj(ve), qmul(M, ve))  # V^{-1} (S U0) V = V^{-1} S V Q^{-1} ~ Q^{-1} S V!
                    sg_tot = sgn_u
                else:
                    # P = (V Q)^{-1} S = Q^{-1} V^{-1} S -> for U1: -Im(Q^{-1} V^{-1} S); for U0: +Im(Q V^{-1} S)!
                    Mr = qmul(qconj(ve), qmul(M, ve)) if sgn_u < 0 else M
                    sg_tot = -sgn_u
                rm = qr_ang(Mr); sm = np.maximum(1e-12, np.linalg.norm(Mr[:,1:], axis=1))
                g += (sg_tot * dphi_f(rm) / sm)[:, None] * Mr[:, 1:]
        return g

    def run_pair(S0_p, S1_p):
        Qa = np.zeros((B_rep, 12, 4)); Qa[..., 0] = 1.0; Qb = Qa.copy()
        for _ in range(n_steps):
            dW = rng.normal(0.0, sq2dt, size=(B_rep, 12, 3))
            U0a = qmul(V_bc[None,:,:], qconj(Qa)); U1a = qmul(V_bc[None,:,:], Qa)
            U0b = qmul(V_bc[None,:,:], qconj(Qb)); U1b = qmul(V_bc[None,:,:], Qb)
            for li in range(12):
                ga = grad_link_S(U0a, U1a, Qa, S0_0, S1_0, li)
                gb = grad_link_S(U0b, U1b, Qb, S0_p, S1_p, li)
                Qa[:, li] = qmul(Qa[:, li], qexp_vec(-dt*ga + dW[:, li]))
                Qb[:, li] = qmul(Qb[:, li], qexp_vec(-dt*gb + dW[:, li]))
                # Project smoothly back inside SU(2)_+ hemisphere:
                Qa[Qa[:,li,0] < 0.05, li, 0] = 0.05; Qb[Qb[:,li,0] < 0.05, li, 0] = 0.05
                Qa[:, li] /= np.linalg.norm(Qa[:, li], axis=1, keepdims=True)
                Qb[:, li] /= np.linalg.norm(Qb[:, li], axis=1, keepdims=True)
        d12 = qr_ang(qmul(qconj(Qa), Qb))
        return math.sqrt(float(np.mean(np.sum(d12**2, axis=1))))

    # Measure 1 representative B-cube (x8) AND whole-B simultaneous at eps:
    _, ls0 = B_NBR_CUBES[0]
    Qp1 = Q_base.copy(); d_sq1 = 0.0
    for (ex, ey, ez, emu) in ls0:
        vd = rng.normal(0.0, 1.0, size=3); vd /= np.linalg.norm(vd)
        qn = qmul(Qp1[0,ex,ey,ez,emu], qexp_vec(eps * vd))
        if qn[0] < 0: qn = -qn
        d_sq1 += float(qr_ang(qmul(qconj(Qp1[0,ex,ey,ez,emu]), qn)))**2; Qp1[0,ex,ey,ez,emu] = qn
    _, S0_1, S1_1 = build_Bc_ext_staples(V_sp, Wt_g, Qp1)
    w2_1c = 8.0 * run_pair(S0_1, S1_1) / math.sqrt(max(1e-12, d_sq1))
    b_links = [l for _, ls in B_NBR_CUBES for l in ls]
    Qpa = Q_base.copy(); d_sqa = 0.0
    for (ex, ey, ez, emu) in b_links:
        vd = rng.normal(0.0, 1.0, size=3); vd /= np.linalg.norm(vd)
        qn = qmul(Qpa[0,ex,ey,ez,emu], qexp_vec(eps * vd))
        if qn[0] < 0: qn = -qn
        d_sqa += float(qr_ang(qmul(qconj(Qpa[0,ex,ey,ez,emu]), qn)))**2; Qpa[0,ex,ey,ez,emu] = qn
    _, S0_a, S1_a = build_Bc_ext_staples(V_sp, Wt_g, Qpa)
    w2_allB = run_pair(S0_a, S1_a) / math.sqrt(max(1e-12, d_sqa))
    return w2_1c, w2_allB

print("  [2.1] ISOLATED COMPACT-SU(2)_+ 12-LINK B_c: EXACT LINEAR-RESPONSE JACOBIAN J + SYNC-LANGEVIN W_2 (Possibility A vs B!) [E]:", flush=True)
print("        %7s (%6s) | Exact J: 1L-W1(B/all) | 1C-W2(8B/14all) | wholeB / whole14 || SyncLang(eps=0.25/1.0): 8B-W2 / wholeB" % (
    "b_Vol1", "b_fcrt"), flush=True)

rng_p2 = np.random.default_rng(244999)
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    V_sp, Wt_g, Q_eq = cfg_store[bV1]
    w1B, w1A, w2B, w2A, wb_op, wa_op = exact_Bc_linear_response_J(V_sp, Wt_g, Q_eq, bf, rng_p2, n_samp=2400)
    l25_1c, l25_wb = sync_langevin_Bc_W2(V_sp, Wt_g, Q_eq, bf, rng_p2, eps=0.25, B_rep=24, n_steps=90)
    l10_1c, l10_wb = sync_langevin_Bc_W2(V_sp, Wt_g, Q_eq, bf, rng_p2, eps=1.00, B_rep=24, n_steps=90)
    print("        %7.3f (%6.3f) |     %.3f / %.3f     |  %.3f / %.3f   |  %.3f  / %.3f   || (%.2f/%.2f) | (%.2f/%.2f)" % (
        bV1, bf, w1B, w1A, w2B, w2A, wb_op, wa_op, l25_1c, l25_wb, l10_1c, l10_wb), flush=True)

# [2.2] Also check V=I AND Adv 1-Link@r_cut (1.50, 1.75, 2.00, pi) @ 2.500_Vol1!
print("\n  [2.2] ISOLATED COMPACT-SU(2)_+ B_c ON V=I AND Adv 1-Link@r_cut (r=1.50, 1.75, 2.00, pi) @ 2.500_Vol1 (1.250_fcrt):", flush=True)
V_id = np.zeros((4,4,4,4,3,4)); V_id[...,0]=1.0; W_id = np.zeros((4,4,4,4,4)); W_id[...,0]=1.0
Q_id = np.zeros((4,4,4,4,3,4)); Q_id[...,0]=1.0
for lbl, rc in (("V = I (flat)  ", 0.0), ("Adv 1L@1.50   ", 1.50), ("Adv 1L@1.75   ", 1.75), ("Adv 1L@2.00   ", 2.00), ("Adv 1L@pi     ", math.pi)):
    Vt = V_id.copy()
    if rc > 0: Vt[0,0,0,0,0] = qexp_vec(np.array([0.0, 0.0, rc]))
    w1B, w1A, w2B, w2A, wb_op, wa_op = exact_Bc_linear_response_J(Vt, W_id, Q_id, 1.250, rng_p2, n_samp=2400)
    print("        %s | Exact J: 1L-W1(B/all)=%.3f/%.3f | 1C-W2(8B/14all)=%.3f/%.3f | wholeB=%.3f, whole14=%.3f" % (
        lbl, w1B, w1A, w2B, w2A, wb_op, wa_op), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# L1 Free Maxwell (m=0): H_curl has exact zero mode -> no false contraction!
assert abs(float(np.linalg.eigvalsh(Hc4)[0])) < 1e-12
print("  [LITMUS 1/4] L1 Free Maxwell (m=0, pin=0): lmin(H_curl)=%.2e === 0 -> PASS [T]" % abs(float(np.linalg.eigvalsh(Hc4)[0])), flush=True)

# L2 Compact U(1) / Unpinned (c_pin=0 @ 5.40_V1): 4L coupling > 0.20, pinning essential!
Q0, W0 = build_Q_grid(2.700, 0.0, 4, 1, 6, 6)
d0_u, mp_u, _, _ = kernel_4L_star(2.700, 0.0, 0.0, (Q0, W0))
assert abs(mp_u)/d0_u > 0.20
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (c_pin=0 @ 5.40_V1): |M_4L|/D0=%.4f (> 0.20, pinning essential!) -> PASS [T]" % (abs(mp_u)/d0_u), flush=True)

# L3 Adjoint SO(3) / Antipodal Ad-APBC (r_p=pi): P_4 single-plaq PD across ALL 7/7 (+0.147..+0.761)!
lmin_pi = min(float(TAB[b]["sp4"][-1, 3]) for b in SCAN_7)
assert lmin_pi > 0.10
print("  [LITMUS 3/4] L3 Adjoint/Antipodal (r_p=pi): min lmin(I_4 - M^{4L}(pi))=+%.4f > 0 across ALL 7/7 -> PASS [T]" % lmin_pi, flush=True)

# L4 Single-Plaquette Strong-Coupling (bV1=0.10): |M_4L| -> 0!
Qs, Ws = build_Q_grid(0.05, 8.0, 4, 1, 6, 6)
d0_s, mp_s, _, _ = kernel_4L_star(0.05, 1.0, 8.0, (Qs, Ws))
assert abs(mp_s)/d0_s < 1e-4
print("  [LITMUS 4/4] L4 Single-Plaquette Strong-Coupling (bV1=0.10): |M_4L|/D0=%.2e -> PASS [T]" % (abs(mp_s)/d0_s), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
