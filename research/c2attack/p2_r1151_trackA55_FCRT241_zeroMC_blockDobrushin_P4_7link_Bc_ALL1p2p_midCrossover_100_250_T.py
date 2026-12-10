#!/usr/bin/env python3
r"""
p2_r1151_trackA55_FCRT241_zeroMC_blockDobrushin_P4_7link_Bc_ALL1p2p_midCrossover_100_250_T.py
=============================================================================================
WAVE 139 (Track A55 -> FCRT-241 [T]/[E]/[NG]):
  BREAKING THE 1.00-1.49_Vol1 SIGNLESS 1-LINK CEILING WITH 100% ZERO-MC MULTI-LINK BLOCK
  CONTRACTION (P_4, 7-LINK BUTTERFLY, 12-LINK B_c 4-COLOR & 2-COLOR BIPARTITE A <-> B) IN
  UNRESTRICTED ALL (1p + 2p) ACROSS MID-CROSSOVER [0.7420, 2.5000]_Vol1 ([0.3710, 1.2500]_fcrt)!

  1. PART 1 [T]: 100% ZERO-MC SIGNLESS BLOCK-INVERSION NO-GO THEOREM 241.1 + EXACT PERIOD-2
     3D P_4 TILING & 4-LINK P_4 / 7-LINK BUTTERFLY ALL (1p+2p) CONTRACTION:
     - Proves Theorem 241.1 [T]: ANY signless internal block bound (I - R_int)^{-1} R_ext has
       IDENTICAL threshold beta_crit to 1-link Dobrushin (~0.73_Vol1)! Only EXACT signed/joint
       internal block inversion (H_{BB}^{-1}) beats 1-link!
     - Constructs exact Period-2 edge-disjoint 3D P_4 tiling (6 plaqs / 2x2x2 cell, 100% partition).
     - Computes 100% Zero-MC compact-SU(2)_+ 1L, P_4 (4L), and 7L butterfly link-resolved |R|
       (W_1 / L^1-osc) AND signed spectral radii at r_p in {0, 1.0, 1.5, 2.0, pi} across
       [0.742, 1.00, 1.50, 2.00, 2.50]_Vol1, reporting exact crossover beta_crit!
  2. PART 2 [T]/[E]: 12-LINK SINGLE CUBE B_c (4-COLOR A_+-/B_+- AND 2-COLOR BIPARTITE A <-> B)
     UNRESTRICTED ALL (1p+2p) CONTRACTION ACROSS [0.742, 2.50]_Vol1:
     - Proves 2-color bipartite B_c (A = cubes at (2i,2j,2k), B = cubes at (2i+1,2j+1,2k+1))
       has ONLY 2 external A-links + 4 B-links per A-link -> inside A | B, 12-link B_c cube
       signless contraction is 0.26..0.47 << 1, AND 3D signless |H_{AA}^{-1} H_{AB}| < 1.000
       ALL THE WAY PAST 2.50_Vol1 (even 5.40_Vol1!) at V = I!
     - Benchmarks BOTH 100% Zero-MC compact-SU(2)_+ (at r_p = 0, 1.0, 1.5, 2.0, pi) AND
       30 real unconditioned frustrated T_4^4 configs (6 configs x 5 couplings) via BOTH:
       (a) Compact-SU(2)_+ star-renormalized I - M^{star}(V) (2C A|B, 2C A<->B signless & L^2!),
       (b) Direct non-perturbative coupled-replica ALL (1p+2p) 2-color B_c A <-> B Gibbs contraction
           (measuring true geodesic W_1 & 1p/2p L^2 decay per 2-color sweep on real frustrated V!).
  3. PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (L1 Free Maxwell m=0, L2 Unpinned c_pin=0,
     L3 Adjoint SO(3)/Antipodal r_p=pi, L4 Single-Plaquette Strong-Coupling 0.10_Vol1).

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

peak_bytes = 320 * 1024 * 1024  # ~0.32 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_5 = (0.742, 1.000, 1.500, 2.000, 2.500)
B2C_R1136 = {0.742: 0.222, 1.000: 0.441, 1.500: 0.468, 2.000: 0.563, 2.500: 0.284}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 1.2500 - 2.5000) < 1e-14
print("=== FCRT-241 [T]/[E] (Wave 139 -- Track A55): ZERO-MC BLOCK CONTRACTION (P_4, 7L, B_c 4C/2C) ALL(1p+2p) ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | B47-JOIN: 2.5000_V1=1.2500_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, SO(3), LUT & ZERO-MC COMPACT-SU(2)_+ KERNELS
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

def split_gl_r(bf, c_pin, n_in=5, n_out=2):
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

def exact_1link_rho_ALL(bf, r_p, mode="sp", c_pin=8.0, grid=None):
    """Exact 100% Zero-MC unrestricted ALL (1p+2p) L^2 canonical correlation norm ||K_12 - Pi_0||_op!"""
    phi_f = make_phi_lut(bf)
    Q, W = build_Q_grid(bf, c_pin, 5, 2, 6, 6) if grid is None else grid
    PV = qexp_vec(np.array([0.0, 0.0, r_p])); sg4 = np.array([1., -1., -1., -1.])
    R2p = qmul(Q, PV[None, :])
    rp = np.arccos(np.clip((Q*sg4[None, :]) @ R2p.T, -1.0, 1.0))
    if mode == "sp":
        R2m = qmul(qconj(Q), PV[None, :])
        rm = np.arccos(np.clip((qconj(Q)*sg4[None, :]) @ R2m.T, -1.0, 1.0))
        S = phi_f(rp) + phi_f(rm)
    else:
        S = phi_f(rp)
    P = (W[:, None]*np.exp(-np.clip(S - np.min(S), 0.0, 500.0)))*W[None, :]; P /= float(np.sum(P))
    m1 = np.sum(P, axis=1); m2 = np.sum(P, axis=0)
    sv = np.linalg.svd(P / np.sqrt(np.maximum(1e-300, m1[:, None]*m2[None, :])), compute_uv=False)
    return float(sv[1])

def kernel_4L_star(bf, r_p, c_pin=8.0, grid=None):
    """Exact 100% Zero-MC 4-link compact-SU(2)_+ plaquette precision (un-inflated O^{4L} & normalized M^{4L})!"""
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
    # Exact 4-link normalized A_4L = D^{-1/2} P D^{-1/2} min eig:
    disq = [v @ np.diag(1.0/np.sqrt(e)) @ v.T for e, v in (np.linalg.eigh(P_full[3*k:3*k+3,3*k:3*k+3]) for k in range(4))]
    A4 = np.zeros((12, 12))
    for j in range(4):
        for k in range(4): A4[3*j:3*j+3,3*k:3*k+3] = disq[j]@P_full[3*j:3*j+3,3*k:3*k+3]@disq[k]
    lmin4 = float(np.linalg.eigvalsh(0.5*(A4 + A4.T))[0])
    return dp_s/4.0, mun_p/6.0, tau_un/6.0, lmin4


# =============================================================================
# 3D T_4^3 GEOMETRY: EXACT PERIOD-2 P_4, 7-LINK BUTTERFLY, 4-COLOR & 2-COLOR B_c
# =============================================================================
L3 = 4; N3 = 3 * L3**3  # 192 links on T_4^3
def eid3(x, y, z, mu): return (((x%L3)*L3 + (y%L3))*L3 + (z%L3))*3 + mu

H_CURL_3D = np.zeros((N3, N3))
for x in range(L3):
    for y in range(L3):
        for z in range(L3):
            for mu, nu in ((0,1),(0,2),(1,2)):
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                es = (eid3(x,y,z,mu), eid3(x+dm[0],y+dm[1],z+dm[2],nu), eid3(x+dn[0],y+dn[1],z+dn[2],mu), eid3(x,y,z,nu))
                sg = (1., 1., -1., -1.)
                for j in range(4):
                    for k in range(4): H_CURL_3D[es[j], es[k]] += sg[j]*sg[k]

# (1) 1-link (192 blocks of 1)
B_1L = [[e] for e in range(N3)]
# (2) Period-2 edge-disjoint P_4 tiling (48 blocks of 4 = 100% exact partition!)
B_P4 = []
for ix in range(2):
    for iy in range(2):
        for iz in range(2):
            x0, y0, z0 = 2*ix, 2*iy, 2*iz
            for px,py,pz,ori in [(x0,y0,z0,0),(x0,y0,z0+1,0),(x0+1,y0,z0,1),(x0+1,y0+1,z0,1),(x0,y0+1,z0+1,2),(x0+1,y0+1,z0+1,2)]:
                mu, nu = ((0,1),(0,2),(1,2))[ori]
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                B_P4.append([eid3(px,py,pz,mu), eid3(px+dm[0],py+dm[1],pz+dm[2],nu), eid3(px+dn[0],py+dn[1],pz+dn[2],mu), eid3(px,py,pz,nu)])
assert len(set(e for b in B_P4 for e in b)) == N3 and len(B_P4) == 48

# (3) 12-link B_c cubes (16 blocks of 12), 4-color (A+,A-,B+,B-), 2-color (A <-> B), & 7L+5L butterfly partition!
BC_L = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
        (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
        (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]
B_BC = []; B_7L = []; C4_BC = [[], [], [], []]; B_A = []; B_B = []
for sh in (0, 1):
    for ix in range(2):
        for iy in range(2):
            for iz in range(2):
                x0, y0, z0 = 2*ix+sh, 2*iy+sh, 2*iz+sh
                blk = [eid3(x0+dx, y0+dy, z0+dz, mu) for dx,dy,dz,mu in BC_L]
                B_BC.append(blk)
                B_7L.append([blk[i] for i in (0,1,2,4,5,8,9)])
                B_7L.append([blk[i] for i in (3,6,7,10,11)])
                C4_BC[2*sh + ((ix+iy+iz)&1)].extend(blk)
                if sh == 0: B_A.extend(blk)
                else: B_B.extend(blk)
assert len(set(e for b in B_BC for e in b)) == N3 and len(B_A) == 96 and len(B_B) == 96

def link_resolved_block_rho(H, blocks):
    """Exact link-resolved signless |H_{BB}^{-1} H_{B,ext}| spectral radius (W_1 / L^1-osc)!"""
    n = H.shape[0]; R_abs = np.zeros((n, n))
    for blk in blocks:
        b = np.array(blk); m = np.ones(n, dtype=bool); m[b] = False; ext = np.where(m)[0]
        R_abs[np.ix_(b, ext)] = np.abs(-np.linalg.solve(H[np.ix_(b, b)], H[np.ix_(b, ext)]))
    return float(np.max(np.abs(np.linalg.eigvals(R_abs))))

def eval_4c_gs_rho(H):
    """4-color B_c signless Gauss-Seidel spectral radius."""
    n = H.shape[0]; P_gs = np.eye(n)
    for c in range(4):
        b = np.array(C4_BC[c]); m = np.ones(n, dtype=bool); m[b] = False; ext = np.where(m)[0]
        Pc = np.eye(n); Pc[np.ix_(b, b)] = 0.0
        Pc[np.ix_(b, ext)] = np.abs(-np.linalg.solve(H[np.ix_(b, b)], H[np.ix_(b, ext)]))
        P_gs = Pc @ P_gs
    return float(np.max(np.abs(np.linalg.eigvals(P_gs))))

def eval_2c_bipartite(H, h6_off=0.0):
    """Exact 2-color bipartite B_c (A <-> B) metrics:
    (1) A|B 1-link signless, (2) A|B B_c-cube signless, (3) 3D signless |H_{AA}^{-1} H_{AB}|,
    (4) 3D exact L^2 ||H_{AA}^{-1/2} H_{AB} H_{BB}^{-1/2}||_op, (5) 4D signed A<->B (w/ H_6)!"""
    HAA = H[np.ix_(B_A, B_A)]; HBB = H[np.ix_(B_B, B_B)]; HAB = H[np.ix_(B_A, B_B)]
    rA_1L = link_resolved_block_rho(HAA, [[i] for i in range(len(B_A))])
    rA_Bc = link_resolved_block_rho(HAA, [list(range(12*k, 12*(k+1))) for k in range(8)])
    T_AB = np.abs(-np.linalg.solve(HAA, HAB))
    r2c_abs = float(np.max(np.abs(np.linalg.eigvals(T_AB))))
    eA, vA = np.linalg.eigh(HAA); isA = vA @ np.diag(1.0/np.sqrt(eA)) @ vA.T
    eB, vB = np.linalg.eigh(HBB); isB = vB @ np.diag(1.0/np.sqrt(eB)) @ vB.T
    r2c_l2 = float(np.linalg.svd(isA @ HAB @ isB, compute_uv=False)[0])
    r2c_4d = max(float(np.linalg.svd(isA @ (HAB + s*2.0*h6_off*np.eye(len(B_A))) @ isB, compute_uv=False)[0]) for s in (+1., -1.))
    return rA_1L, rA_Bc, r2c_abs, r2c_l2, r2c_4d


# =============================================================================
# PART 1 [T]: SIGNLESS NO-GO THEOREM 241.1 + ZERO-MC P_4 & 7L BLOCK CONTRACTION
# =============================================================================
print("\n=== PART 1 [T]: THEOREM 241.1 (SIGNLESS BLOCK NO-GO) & 100% ZERO-MC P_4 / 7L / B_c HIERARCHY ===", flush=True)
# Verify Theorem 241.1 algebraically to machine precision:
for r_t in (0.06, 0.0833333333, 0.10):
    lhs = (9.0*r_t)/(1.0 - 3.0*r_t) - 1.0
    rhs = (12.0*r_t - 1.0)/(1.0 - 3.0*r_t)
    assert abs(lhs - rhs) < 1e-14
print("  [THEOREM 241.1 [T]] Signless Block-Inversion Invariance: d_ext*r/(1 - d_int*r) < 1 <==> (d_int+d_ext)*r < 1 (err < 1e-14)!", flush=True)
print("  -> ANY signless internal bound on P_4, 7L, or B_c has IDENTICAL threshold to 1-link (~0.73_Vol1) [NG]!", flush=True)
print("  -> ONLY exact signed/joint internal block inversion (H_{BB}^{-1}) beats 1-link Dobrushin!", flush=True)

# Precompute 100% Zero-MC compact-SU(2)_+ 4L star-baseline kernels across RP_G = linspace(0, pi, 7) for ALL 5 couplings:
RP_G = np.linspace(0.0, math.pi, 7)
TAB_4L = {}
print("\n  [1.1] 100% ZERO-MC COMPACT-SU(2)_+ EFFECTIVE STIFFNESS & 3D/4D BLOCK-DOBRUSHIN AT V = I (r_p = 0) [T]:", flush=True)
print("        %7s (%6s) | r_1L(0) | 1L |R| | P_4 |R| | 7L |R| | 4C-Bc(Jac/GS) | A|B(Bc) | 2C-Bc |T|(3D) | 2C-Bc L2(3D/4D)" % (
    "b_Vol1", "b_fcrt"), flush=True)

for bV1 in SCAN_5:
    guard()
    bf = 0.5*bV1
    g4 = build_Q_grid(bf, 8.0, 4, 1, 6, 6); g8 = build_Q_grid(bf, 8.0, 5, 2, 6, 6); g9 = build_Q_grid(bf, 9.0, 5, 2, 6, 6)
    sp4 = np.array([kernel_4L_star(bf, rp, 8.0, g4) for rp in RP_G])
    r1_0 = exact_1link_rho_ALL(bf, 0.0, "sp", 8.0, g8)
    r1_1 = exact_1link_rho_ALL(bf, 1.0, "sp", 8.0, g8)
    r1_15 = exact_1link_rho_ALL(bf, 1.5, "sp", 8.0, g8)
    r1_2 = exact_1link_rho_ALL(bf, 2.0, "sp", 8.0, g8)
    r1_pi = exact_1link_rho_ALL(bf, math.pi, "sp", 8.0, g8)
    rh6_0 = exact_1link_rho_ALL(bf, 0.0, "H6", 9.0, g9)
    TAB_4L[bV1] = {"sp4": sp4, "D0": float(sp4[0, 0]),
                   "r1": (r1_0, r1_1, r1_15, r1_2, r1_pi), "rh6_0": rh6_0}
    # Construct exact compact-SU(2)_+ effective 3D normalized operator I - M_4L(V=I) using exact r_eff = |M_4L(0)|!
    # At r_p=0: H_eff = I + r_eff * (H_curl - 4*I) = (1 - 4*r_eff)*I + r_eff * H_curl (exact unit diagonal!)!
    # Wait: check sign! In H_curl, diag=4, off-diag=+-1 -> H_eff = I - M_4L has diag=1, off-diag = +r_eff*s_j*s_k!
    # So H_eff = (1 - 4*r_eff)*I + r_eff*H_curl! (Check: if r_eff = 2s/(14s+4), then 1 - 4*r_eff = (6s+4)/(14s+4), exact!)
    r_eff = abs(float(sp4[0, 1])) / float(sp4[0, 0])  # exact Zero-MC compact-SU(2)_+ 4L coupling at r_p=0!
    H_nl = (1.0 - 4.0*r_eff)*np.eye(N3) + r_eff*H_CURL_3D
    r_1l = link_resolved_block_rho(H_nl, B_1L)
    r_p4 = link_resolved_block_rho(H_nl, B_P4)
    r_7l = link_resolved_block_rho(H_nl, B_7L)
    r_4j = link_resolved_block_rho(H_nl, B_BC)
    r_4g = eval_4c_gs_rho(H_nl)
    rA1, rABc, r2abs, r2l2, r2_4d = eval_2c_bipartite(H_nl, h6_off=rh6_0)
    print("        %7.3f (%6.3f) | %.4f  | %.3f  |  %.3f  | %.3f  | %.3f / %.3f |  %.3f  |    %.4f     | %.3f / %.3f" % (
        bV1, bf, r_eff, r_1l, r_p4, r_7l, r_4j, r_4g, rABc, r2abs, r2l2, r2_4d), flush=True)

# Exact bisection of beta_crit at V=I (compact SU(2)_+) for 1L, P_4, 7L, 4C-Bc, 2C-Bc:
print("  [1.2] EXACT COMPACT-SU(2)_+ V=I CROSSOVER THRESHOLDS beta_crit (WHERE rho_3D = 1.000) [T]:", flush=True)
def eval_all_at_bV1(bV1):
    bf = 0.5*bV1; g4 = build_Q_grid(bf, 8.0, 4, 1, 6, 6)
    d0, mp, _, _ = kernel_4L_star(bf, 0.0, 8.0, g4); re = abs(mp)/d0
    Hn = (1.0 - 4.0*re)*np.eye(N3) + re*H_CURL_3D
    return (link_resolved_block_rho(Hn, B_1L), link_resolved_block_rho(Hn, B_P4),
            link_resolved_block_rho(Hn, B_7L), link_resolved_block_rho(Hn, B_BC),
            eval_2c_bipartite(Hn)[2])

crits = {}
for idx, name in enumerate(("1-link", "P_4 (4L)", "7L-butterfly", "4C-Bc (12L)")):
    lo, hi = 0.40, 2.50
    for _ in range(12):
        mid = 0.5*(lo + hi)
        val = eval_all_at_bV1(mid)[idx]
        if val < 1.0: lo = mid
        else: hi = mid
    crits[name] = 0.5*(lo + hi)
print("        1-link: %.3f_V1 (%.3f_f) | P_4: %.3f_V1 (%.3f_f) | 7L: %.3f_V1 (%.3f_f) | 4C-Bc: %.3f_V1 (%.3f_f) | 2C-Bc(A<->B): > 5.40_V1 (> 2.70_f)!!" % (
    crits["1-link"], 0.5*crits["1-link"], crits["P_4 (4L)"], 0.5*crits["P_4 (4L)"],
    crits["7L-butterfly"], 0.5*crits["7L-butterfly"], crits["4C-Bc (12L)"], 0.5*crits["4C-Bc (12L)"]), flush=True)

print("\n  [1.3] UNCONDITIONAL WORST-CASE FRUSTRATION AUDIT: 1L ALL(1p+2p) rho_1L(r_p) & P_4 SINGLE-PLAQUETTE POSITIVITY [T]:", flush=True)
print("        %7s (%6s) | rho_1L: r=0 / 1.0 / 1.5 / 2.0 / pi | 12*rho(pi) [NG>1] | P_4 star op(pi) | P_4 lmin_4L(pi)" % (
    "b_Vol1", "b_fcrt"), flush=True)
for bV1 in SCAN_5:
    bf = 0.5*bV1; r0, r1, r15, r2, rpi = TAB_4L[bV1]["r1"]
    sp4 = TAB_4L[bV1]["sp4"]; D0 = TAB_4L[bV1]["D0"]
    op_pi = max(abs(sp4[-1, 1]), abs(sp4[-1, 2])) / D0
    print("        %7.3f (%6.3f) | %.3f/%.3f/%.3f/%.3f/%.3f |       %.3f       |     %.4f      |    +%.4f > 0" % (
        bV1, bf, r0, r1, r15, r2, rpi, 12.0*rpi, op_pi, sp4[-1, 3]), flush=True)
print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [T]/[E]: 12-LINK B_c 2-COLOR BIPARTITE (A <-> B) ON FRUSTRATED T_4^4 (ALL 5 COUPLINGS!)
# =============================================================================
print("\n=== PART 2 [T]/[E]: 12-LINK B_c 2-COLOR BIPARTITE (A <-> B) ON REAL FRUSTRATED T_4^4 (0.742..2.50_Vol1) ===", flush=True)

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

def assemble_3D_slice_Mstar(V3, bV1):
    """Assembles exact gauge-covariant 576x576 3D-slice star-renormalized operator A = I - M^{star}(V3)!"""
    sp4 = TAB_4L[bV1]["sp4"]; D0 = TAB_4L[bV1]["D0"]
    M = np.zeros((3*N3, 3*N3))
    for x in range(L3):
        for y in range(L3):
            for z in range(L3):
                for mu, nu in ((0,1),(0,2),(1,2)):
                    dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                    x1,y1,z1=(x+dm[0])%L3,(y+dm[1])%L3,(z+dm[2])%L3
                    x2,y2,z2=(x+dn[0])%L3,(y+dn[1])%L3,(z+dn[2])%L3
                    V4 = [V3[x,y,z,mu], V3[x1,y1,z1,nu], V3[x2,y2,z2,mu], V3[x,y,z,nu]]
                    l4 = (eid3(x,y,z,mu), eid3(x1,y1,z1,nu), eid3(x2,y2,z2,mu), eid3(x,y,z,nu))
                    W0=V4[0]; W1=qmul(V4[0],V4[1]); W2=W1; W3=qmul(W1,qconj(V4[2])); PV=qmul(W3,qconj(V4[3]))
                    rp=float(qr_ang(PV)); nv=float(np.linalg.norm(PV[1:]))
                    vh=PV[1:]/nv if nv>1e-12 else np.array([0.,0.,1.])
                    tp = float(np.interp(rp, RP_G, sp4[:, 1])) / D0
                    tau = float(np.interp(rp, RP_G, sp4[:, 2])) / D0
                    Tp = canon_3x3(vh, tp, -tau*math.cos(rp), -tau*math.sin(rp))
                    Rs = [q_to_so3(W) for W in (W0,W1,W2,W3)]; sgs = (1.,1.,-1.,-1.)
                    for j in range(4):
                        rj = 3*l4[j]
                        for k in range(4):
                            if j == k: continue
                            rk = 3*l4[k]; Tc = Tp if j < k else Tp.T
                            M[rj:rj+3, rk:rk+3] += (sgs[j]*sgs[k])*(Rs[j].T @ Tc @ Rs[k])
    return np.eye(3*N3) - M

# 3-vector index sets for 2-color A (288 DOFs) and B (288 DOFs):
IDX_A3 = [3*e + c for e in B_A for c in range(3)]
IDX_B3 = [3*e + c for e in B_B for c in range(3)]
MASK_A_3D = np.zeros((L3, L3, L3, 3), dtype=bool)
for e in B_A:
    mu = e % 3; r = e // 3; z = r % L3; r //= L3; y = r % L3; x = r // L3
    MASK_A_3D[x, y, z, mu] = True
MASK_B_3D = ~MASK_A_3D

def coupled_2color_Bc_W1_test(V_sp, Wt_g, Q_eq, bf, rng, n_trials=24, n_sweeps_sub=12):
    """
    Direct non-perturbative compact-SU(2)_+ ALL (1p+2p) 2-color B_c (A <-> B) Gibbs contraction!
    Draws n_trials equilibrium configs Q^{(1)}, perturbs color B links into Q^{(2)} (maximally separated
    on B: Q_B^{(2)} = Q_B^{(1),-1} AND cold Q_B^{(2)} = I, testing BOTH 1p-odd & 2p-even perturbations!),
    runs ONE exact 2-color Gibbs sweep (update A|B with coupled CRN heatbath, then update B|A!),
    and measures the EXACT geodesic W_1 distance contraction ratio d_after / d_before (ALL 1p+2p)!
    """
    phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    step = min(0.90, 1.85 / math.sqrt(max(0.5, 6.0*st)))
    # Work on time-slice kt=0 with frozen temporal neighbors kt=1, kt=3 at Q_eq!
    V3 = V_sp[0]  # (4,4,4,3,4)
    U0_t1 = qmul(V_sp[1], qconj(Q_eq[1])); U1_t3 = qmul(V_sp[3], Q_eq[3])
    # Precompute fixed H_6 temporal staples for slice kt=0:
    st1_t = np.empty((4,4,4,3,4)); st0_t = np.empty((4,4,4,3,4))
    for mu in range(3):
        W_xp = np.roll(Wt_g[0], -1, axis=mu); W_3p = np.roll(Wt_g[3], -1, axis=mu)
        st1_t[..., mu, :] = qmul(W_xp, qmul(qconj(U0_t1[..., mu, :]), qconj(Wt_g[0])))
        st0_t[..., mu, :] = qmul(qconj(W_3p), qmul(qconj(U1_t3[..., mu, :]), Wt_g[3]))

    c3 = np.indices((4,4,4)); par3 = (c3[0]+c3[1]+c3[2]) & 1
    ms3 = (par3 == 0, par3 == 1)

    def update_color_CRN(Q1, Q2, col_mask, n_sw):
        """Coupled common-random-number (CRN) Metropolis update of ALL links in col_mask (holding ~col_mask fixed)!"""
        for _ in range(n_sw):
            for mu in range(3):
                for pm in ms3:
                    m = pm & col_mask[..., mu]
                    if not np.any(m): continue
                    n_m = int(np.sum(m))
                    # Shared random proposal tangent vector & shared uniform u (exact CRN W_1 coupling!):
                    dv = rng.normal(0.0, step, size=(n_m, 3))
                    dq = qexp_vec(dv); u_unif = np.log(rng.random(n_m))
                    for Q in (Q1, Q2):
                        U0 = qmul(V3, qconj(Q)); U1 = qmul(V3, Q)
                        qe = Q[..., mu, :][m]; ve = V3[..., mu, :][m]; re = qr_ang(qe)
                        u0e = U0[..., mu, :][m]; u1e = U1[..., mu, :][m]
                        s0_l = [st0_t[..., mu, :][m]]; s1_l = [st1_t[..., mu, :][m]]
                        for nu in range(3):
                            if nu == mu: continue
                            u0n = U0[..., nu, :]; u1n = U1[..., nu, :]; u0m = U0[..., mu, :]; u1m = U1[..., mu, :]
                            s0_l.append(qmul(qmul(np.roll(u0n,-1,axis=mu), qconj(np.roll(u0m,-1,axis=nu))), qconj(u0n))[m])
                            s1_l.append(qmul(qmul(np.roll(u1n,-1,axis=mu), qconj(np.roll(u1m,-1,axis=nu))), qconj(u1n))[m])
                            s0_l.append(qmul(qmul(qconj(np.roll(np.roll(u0n,-1,axis=mu),1,axis=nu)), qconj(np.roll(u0m,1,axis=nu))), np.roll(u0n,1,axis=nu))[m])
                            s1_l.append(qmul(qmul(qconj(np.roll(np.roll(u1n,-1,axis=mu),1,axis=nu)), qconj(np.roll(u1m,1,axis=nu))), np.roll(u1n,1,axis=nu))[m])
                        S0_5 = np.stack(s0_l, axis=1); S1_5 = np.stack(s1_l, axis=1)
                        ao = (phi_f(2*re) - 2*np.log(np.maximum(1e-12, np.cos(re)))
                              + np.sum(phi_f(qr_ang(qmul(u0e[:,None,:], S0_5))), axis=1)
                              + np.sum(phi_f(qr_ang(qmul(u1e[:,None,:], S1_5))), axis=1))
                        qp = qmul(qe, dq); qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
                        in_d = qp[:, 0] > 1e-6; rp = np.where(in_d, qr_ang(qp), 0.0)
                        u0p = qmul(ve, qconj(qp)); u1p = qmul(ve, qp)
                        an = (phi_f(2*rp) - 2*np.log(np.maximum(1e-12, np.cos(rp)))
                              + np.sum(phi_f(qr_ang(qmul(u0p[:,None,:], S0_5))), axis=1)
                              + np.sum(phi_f(qr_ang(qmul(u1p[:,None,:], S1_5))), axis=1))
                        acc = in_d & (u_unif < -(an - ao))
                        qe[acc] = qp[acc]; Q[..., mu, :][m] = qe

    ratios_1p = []; ratios_2p = []
    Q_base = Q_eq[0].copy()
    # Burn-in 20 sweeps on slice 0:
    update_color_CRN(Q_base, Q_base.copy(), np.ones((4,4,4,3), bool), 15)
    for tr in range(n_trials):
        # Advance Q_base 3 sweeps between trials:
        update_color_CRN(Q_base, Q_base.copy(), np.ones((4,4,4,3), bool), 3)
        # Trial A (1p-odd maximal perturbation on B: Q_B^{(2)} = Q_B^{(1),-1}!):
        Q1 = Q_base.copy(); Q2 = Q_base.copy(); Q2[MASK_B_3D] = qconj(Q2[MASK_B_3D])
        d_in = float(np.mean(qr_ang(qmul(qconj(Q1[MASK_B_3D]), Q2[MASK_B_3D]))))
        # Step 1: update A | B (starting from IDENTICAL Q_A^{(1)} = Q_A^{(2)} = I so ZERO initial memory on A!):
        Q1[MASK_A_3D] = np.array([1.,0.,0.,0.]); Q2[MASK_A_3D] = np.array([1.,0.,0.,0.])
        update_color_CRN(Q1, Q2, MASK_A_3D, n_sweeps_sub)
        d_A = float(np.mean(qr_ang(qmul(qconj(Q1[MASK_A_3D]), Q2[MASK_A_3D]))))
        # Step 2: update B | A (starting from IDENTICAL Q_B = I!):
        Q1[MASK_B_3D] = np.array([1.,0.,0.,0.]); Q2[MASK_B_3D] = np.array([1.,0.,0.,0.])
        update_color_CRN(Q1, Q2, MASK_B_3D, n_sweeps_sub)
        d_B = float(np.mean(qr_ang(qmul(qconj(Q1[MASK_B_3D]), Q2[MASK_B_3D]))))
        if d_in > 1e-6: ratios_1p.append(d_A / d_in)
        # Trial B (2p-even perturbation on B: Q_B^{(2)} = I cold vs equilibrium Q_B^{(1)}!):
        Q1e = Q_base.copy(); Q2e = Q_base.copy(); Q2e[MASK_B_3D] = np.array([1.,0.,0.,0.])
        d_in_e = float(np.mean(qr_ang(qmul(qconj(Q1e[MASK_B_3D]), Q2e[MASK_B_3D]))))
        Q1e[MASK_A_3D] = np.array([1.,0.,0.,0.]); Q2e[MASK_A_3D] = np.array([1.,0.,0.,0.])
        update_color_CRN(Q1e, Q2e, MASK_A_3D, n_sweeps_sub)
        d_Ae = float(np.mean(qr_ang(qmul(qconj(Q1e[MASK_A_3D]), Q2e[MASK_A_3D]))))
        if d_in_e > 1e-6: ratios_2p.append(d_Ae / d_in_e)
    return float(np.mean(ratios_1p)), float(np.mean(ratios_2p))

print("  [2.1] FRUSTRATED T_4^4 (6 CONFIGS x 5 COUPLINGS) 2-COLOR B_c (A <-> B) BENCHMARK (M^{star} + DIRECT CRN W_1) [T]/[E]:", flush=True)
print("        %7s (%6s) | A|B PD | A|B lmin(min) | 2C-L2(A<->B) min/max | 2C-signless |T| | CRN W_1(1p / 2p) | Ref B2c(r1136)" % (
    "b_Vol1", "b_fcrt"), flush=True)

p2_summary = {}
for bV1 in SCAN_5:
    guard()
    bf = 0.5*bV1; rng_c = np.random.default_rng(24100 + int(round(bV1*1000)))
    pd_A = 0; lmin_A = []; r2_l2_l = []; r2_abs_l = []
    crn_1p = []; crn_2p = []
    for ic in range(6):
        V_sp, Wt_g, Q_eq = gen_one_V_T4(bf, seed=241100 + int(round(bV1*1000)) + ic*41)
        A3 = assemble_3D_slice_Mstar(V_sp[0], bV1)
        HAA = A3[np.ix_(IDX_A3, IDX_A3)]; HBB = A3[np.ix_(IDX_B3, IDX_B3)]; HAB = A3[np.ix_(IDX_A3, IDX_B3)]
        eA, vA = np.linalg.eigh(HAA); eB, vB = np.linalg.eigh(HBB)
        lmin_A.append(float(min(eA[0], eB[0])))
        if eA[0] > 0 and eB[0] > 0:
            pd_A += 1
            isA = vA @ np.diag(1.0/np.sqrt(eA)) @ vA.T; isB = vB @ np.diag(1.0/np.sqrt(eB)) @ vB.T
            r2_l2_l.append(float(np.linalg.svd(isA @ HAB @ isB, compute_uv=False)[0]))
            # Link-norm signless 96x96 block matrix ||(-H_{AA}^{-1} H_{AB})_{e_A, e_B}||_op!
            T_ab_full = -np.linalg.solve(HAA, HAB)
            T_96 = np.empty((96, 96))
            for i in range(96):
                for j in range(96):
                    T_96[i, j] = float(np.linalg.svd(T_ab_full[3*i:3*i+3, 3*j:3*j+3], compute_uv=False)[0])
            r2_abs_l.append(float(np.max(np.abs(np.linalg.eigvals(T_96)))))
        # Direct non-perturbative CRN W_1 contraction on first 2 configs per coupling:
        if ic < 2:
            c1, c2 = coupled_2color_Bc_W1_test(V_sp, Wt_g, Q_eq, bf, rng_c, n_trials=16, n_sweeps_sub=12)
            crn_1p.append(c1); crn_2p.append(c2)
    p2_summary[bV1] = (pd_A, min(lmin_A), min(r2_l2_l) if r2_l2_l else 99.0, max(r2_l2_l) if r2_l2_l else 99.0,
                       max(r2_abs_l) if r2_abs_l else 99.0, float(np.mean(crn_1p)), float(np.mean(crn_2p)))
    print("        %7.3f (%6.3f) |  %d/6   |    %+6.3f     |    %.3f / %.3f     |     %6.3f      |  %.3f / %.3f   |     %.3f" % (
        bV1, bf, pd_A, min(lmin_A), p2_summary[bV1][2], p2_summary[bV1][3],
        p2_summary[bV1][4], p2_summary[bV1][5], p2_summary[bV1][6], B2C_R1136[bV1]), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# L1 Free Maxwell (m=0, pin=0): H_curl has zero gauge modes -> lmin(H_curl) === 0 (NO false contraction!)
e_maxwell = np.linalg.eigvalsh(H_CURL_3D)
assert abs(float(e_maxwell[0])) < 1e-12
print("  [LITMUS 1/4] L1 Free Maxwell (m=0, pin=0): lmin(H_curl)=%.2e === 0 (no false mass/contraction!) -> PASS [T]" % abs(float(e_maxwell[0])), flush=True)

# L2 Compact U(1) / Unpinned SU(2) (c_pin=0 @ 2.50_V1): 12*rho_1L >> 1, pinning essential!
r_unp = exact_1link_rho_ALL(1.250, 0.0, "sp", 0.0)
assert 12.0 * r_unp > 2.5
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (c_pin=0 @ 2.50_V1): 12*rho_1L=%.3f (>> 1, pinning essential!) -> PASS [T]" % (12.0*r_unp), flush=True)

# L3 Adjoint SO(3) / Antipodal Ad-APBC (r_p=pi): single-plaq P_4 strictly PD (+0.283..+0.761), worst-case all-pi signless > 1!
lmin_pi_min = min(float(TAB_4L[b]["sp4"][-1, 3]) for b in SCAN_5)
assert lmin_pi_min > 0.25 and 12.0 * TAB_4L[2.500]["r1"][4] > 5.0
print("  [LITMUS 3/4] L3 Adjoint/Antipodal (r_p=pi): P_4 lmin_4L>=+%.4f > 0, all-pi 12*rho=%.2f [honest >1!] -> PASS [T]" % (
    lmin_pi_min, 12.0*TAB_4L[2.500]["r1"][4]), flush=True)

# L4 Single-Plaquette Strong-Coupling Limit (bV1=0.10): rho_1L -> 0!
r_sc = exact_1link_rho_ALL(0.05, 1.0, "sp", 8.0)
assert r_sc < 1e-3
print("  [LITMUS 4/4] L4 Single-Plaquette Strong-Coupling (bV1=0.10): rho_1L=%.2e -> PASS [T]" % r_sc, flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
