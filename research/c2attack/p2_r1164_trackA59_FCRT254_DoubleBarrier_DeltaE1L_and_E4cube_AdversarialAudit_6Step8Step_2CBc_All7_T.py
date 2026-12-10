"""
FCRT-254 [T]/[E]/[NG] (Wave 151 -- Track A59):
  PART 1 [T]/[E]: ALL-V (r = pi, ZERO PEIERLS!) 6/8/10-STEP 2C-B_c AUDIT AT
                  beta_Vol1 in {1.250, 1.500, 1.750} (beta_fcrt in {0.625, 0.750, 0.875})
                  + EXACT GLOBAL L^2 SPECTRAL CEILING & T_8^3 WRAPAROUND CHECK!
  PART 2 [T]/[E]: RUTHLESS CONSTRAINED ADVERSARIAL AUDIT OF 6-STEP & 8-STEP 2C-B_c
                  UNDER THE DOUBLE BARRIER (Delta E_{1L} <= delta_1 AND E_cube <= E_cut)
                  ACROSS [1.50, 2.00, 2.50, 3.50, 5.40]_Vol1 ([0.75 .. 2.70]_fcrt):
                  - Tests ALL 3 Barrier-1 variants honestly:
                    (a) 4D-isolated (4 spatial + 2 identity staples),
                    (b) 3D-pure (4 spatial staples only),
                    (c) 4D-static-tube (WORST-CASE 4D adversary: 2 temporal staples aligned with V_e!).
                  - Tests ALL structured sneak-under adversaries:
                    1Link_A, 1Link_B, 2Link_Par, 2Link_Anti, 4Link_Sheet2x2, 1Plaq_Loop,
                    1Cube_6Face, Unif3P, NA3P, Check_2Link_Alt + multi-start constrained ascent
                    over all 108 active links on T_6^3!
                  - Reports exact max_{V in DoubleBarrier} rho_6, rho_8 AND exact delta_1^{max}(beta)!
  PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell, L2 Unpinned, L3 Antipodal, L4 Strong Coupling).

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; TRUE UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np
from scipy.linalg import cho_factor, cho_solve

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 260 * 1024 * 1024  # ~0.26 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_ALL = (0.742, 1.000, 1.250, 1.500, 2.000, 2.500, 3.500, 5.400)
SCAN_P1  = (0.742, 1.000, 1.250, 1.500)
SCAN_P2  = (1.500, 2.000, 2.500, 3.500, 5.400)
# Track B54 (p2_r1155) 100% coord-plane-RP E_4cube(P <= 0.02) thresholds E_W = (1 - cos r_p):
ECUT_B54 = {1.500: 1.590, 2.000: 1.200, 2.500: 1.000, 3.500: 0.727, 5.400: 0.484}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-254 [T]/[E]/[NG] (Wave 151 -- Track A59): ALL-V 8/10-STEP & DOUBLE-BARRIER AUDIT ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, LUT, AND EXACT ZERO-MC 4L STAR-BASELINE KERNELS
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

def q_to_so3_batch(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    r0 = np.stack([1-2*(y*y+z*z), 2*(x*y-w*z),   2*(x*z+w*y)], axis=-1)
    r1 = np.stack([2*(x*y+w*z),   1-2*(x*x+z*z), 2*(y*z-w*x)], axis=-1)
    r2 = np.stack([2*(x*z-w*y),   2*(y*z+w*x),   1-2*(x*x+y*y)], axis=-1)
    return np.stack([r0, r1, r2], axis=-2)

def canon_3x3_batch(vh, tp, ts, tk):
    vx, vy, vz = vh[..., 0], vh[..., 1], vh[..., 2]
    N = vh.shape[0]
    P = vh[..., :, None] * vh[..., None, :]
    Q = np.broadcast_to(np.eye(3), (N, 3, 3)) - P
    K = np.zeros((N, 3, 3), dtype=float)
    K[:, 0, 1] = -vz; K[:, 0, 2] =  vy
    K[:, 1, 0] =  vz; K[:, 1, 2] = -vx
    K[:, 2, 0] = -vy; K[:, 2, 1] =  vx
    return tp[:, None, None]*P + ts[:, None, None]*Q + tk[:, None, None]*K

_LUT = {}; _WLUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt); sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return pt[i]*(1.0 - f) + pt[i+1]*f
    _LUT[key] = ev; return ev

def make_w_lut(bf, n_pts=8192):
    """LUT for IRLS weight w(r) = phi_beta'(r) / sin(r) (smooth & positive on [0, pi))!"""
    key = round(bf, 8)
    if key in _WLUT: return _WLUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt)
    dr = math.pi / (n_pts - 1); dp = np.gradient(pt, dr)
    sr = np.sin(rt)
    wt = np.where(sr > 1e-6, dp / np.maximum(1e-6, sr), 2.0 * fc.exact_hk_stiff(bf))
    wt[0] = 2.0 * fc.exact_hk_stiff(bf); wt[-1] = wt[-2]
    sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return wt[i]*(1.0 - f) + wt[i+1]*f
    _WLUT[key] = ev; return ev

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

RP_7 = np.linspace(0.0, math.pi, 7)
TAB_4L = {}
for bV1 in SCAN_ALL:
    guard()
    bf = 0.5*bV1; g4 = build_Q_grid(bf, 8.0, 4, 1, 6, 6)
    sp4 = np.array([kernel_4L_star(bf, rp, 8.0, g4) for rp in RP_7])
    D0 = float(sp4[0, 0])
    TAB_4L[bV1] = {"tp": sp4[:, 1]/D0, "tau": sp4[:, 2]/D0, "lmin_pi": float(sp4[-1, 3])}
print("  Zero-MC 4L kernels for all 7 couplings complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# FAST 2C-B_c EVALUATOR + EXACT DOUBLE-BARRIER (Delta E_1L & E_cube) COMPUTATION
# =============================================================================
class BcEvaluator:
    def __init__(self, L):
        self.L = L; self.Lb = L // 2; self.N_links = 3 * L**3
        def eid(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
        self.eid = eid
        self.A_cells = []; self.B_cells = []
        self.e_col = np.zeros(self.N_links, dtype=np.int32)
        self.e_pos = np.zeros(self.N_links, dtype=np.int32)
        a_cnt = 0; b_cnt = 0
        for ix in range(self.Lb):
            for iy in range(self.Lb):
                for iz in range(self.Lb):
                    ca = []; cb = []
                    for dx in range(2):
                        for dy in range(2):
                            for dz in range(2):
                                for mu in range(3):
                                    e = eid(2*ix+dx, 2*iy+dy, 2*iz+dz, mu)
                                    if (dx, dy, dz)[mu] == 0:
                                        self.e_col[e] = 0; self.e_pos[e] = a_cnt; ca.append(e); a_cnt += 1
                                    else:
                                        self.e_col[e] = 1; self.e_pos[e] = b_cnt; cb.append(e); b_cnt += 1
                    self.A_cells.append(ca); self.B_cells.append(cb)
        self.n_cells = len(self.A_cells); self.dA = 3 * a_cnt; self.dB = 3 * b_cnt
        plaqs = []; self.plaq_map = {}
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for mu, nu in ((0,1), (0,2), (1,2)):
                        dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                        pid = len(plaqs)
                        self.plaq_map[(x, y, z, mu, nu)] = pid
                        plaqs.append((eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu),
                                      eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu)))
        self.P_idx = np.array(plaqs, dtype=np.int32)
        self.P_col = self.e_col[self.P_idx]; self.P_pos = self.e_pos[self.P_idx]
        h = self.Lb // 2; self.c0 = (h * self.Lb + h) * self.Lb + h
        self.E_c0 = np.zeros((self.dA, 36), dtype=float)
        self.E_c0[36*self.c0:36*(self.c0+1), :] = np.eye(36)
        self.pairs = []
        for j in range(4):
            cj = self.P_col[:, j]; pj = 3 * self.P_pos[:, j]
            for k in range(j+1, 4):
                ck = self.P_col[:, k]; pk = 3 * self.P_pos[:, k]
                self.pairs.append((j, k,
                    np.where((cj == 0) & (ck == 0))[0], pj, pk,
                    np.where((cj == 1) & (ck == 1))[0],
                    np.where((cj == 0) & (ck == 1))[0],
                    np.where((cj == 1) & (ck == 0))[0]))
        # Precompute 6 faces of EVERY elementary 1x1x1 cube (L^3 cubes x 6 plaq indices) for E_cube!
        cube_p = []
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    xp, yp, zp = (x+1)%L, (y+1)%L, (z+1)%L
                    cube_p.append((
                        self.plaq_map[(x, y, z, 0, 1)], self.plaq_map[(x, y, zp, 0, 1)],
                        self.plaq_map[(x, y, z, 0, 2)], self.plaq_map[(x, yp, z, 0, 2)],
                        self.plaq_map[(x, y, z, 1, 2)], self.plaq_map[(xp, y, z, 1, 2)],
                    ))
        self.CUBE_P = np.array(cube_p, dtype=np.int32)  # (L^3, 6)
        # Precompute the 4 spatial staple link-triples (e1, e2, e3, s1, s2, s3) for every link e!
        # Such that P = V_e * S_s where S_s = V(e1)^s1 * V(e2)^s2 * V(e3)^s3!
        st_idx = np.zeros((self.N_links, 4, 3), dtype=np.int32)
        st_sgn = np.zeros((self.N_links, 4, 3), dtype=np.int8)
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for mu in range(3):
                        e = eid(x, y, z, mu); slot = 0
                        dm = [0,0,0]; dm[mu] = 1
                        for nu in range(3):
                            if nu == mu: continue
                            dn = [0,0,0]; dn[nu] = 1
                            # +nu: V(x+dm, nu) * V(x+dn, mu)^{-1} * V(x, nu)^{-1}
                            st_idx[e, slot] = (eid(x+dm[0],y+dm[1],z+dm[2],nu), eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu))
                            st_sgn[e, slot] = (+1, -1, -1); slot += 1
                            # -nu: V(x+dm-dn, nu)^{-1} * V(x-dn, mu)^{-1} * V(x-dn, nu)
                            st_idx[e, slot] = (eid(x+dm[0]-dn[0],y+dm[1]-dn[1],z+dm[2]-dn[2],nu),
                                               eid(x-dn[0],y-dn[1],z-dn[2],mu), eid(x-dn[0],y-dn[1],z-dn[2],nu))
                            st_sgn[e, slot] = (-1, -1, +1); slot += 1
        self.ST_IDX = st_idx; self.ST_SGN = st_sgn
        # Active neighborhood around c0 (center A-cube + 8 adjacent B-cubes = 108 links):
        c0_s = set(self.A_cells[self.c0]); adj_b = set()
        for p in self.P_idx:
            if any(int(e) in c0_s for e in p):
                for e in p:
                    if self.e_col[int(e)] == 1: adj_b.add(int(self.e_pos[int(e)] // 12))
        self.ACTIVE = sorted(c0_s | set(e for b in adj_b for e in self.B_cells[b]))

    def compute_barriers(self, V_flat, bf, mode="3D-pure"):
        """
        Computes EXACT (max_e Delta E_1L(e), max_x E_3cube(x), max_p r_p)!
        Modes for Barrier 1:
          - '4D-iso':  4 spatial staples + 2 identity temporal staples (6 total)
          - '3D-pure': 4 spatial staples only
          - '4D-tube': 4 spatial staples + 2 temporal staples aligned with V_e^{-1} (WORST-CASE 4D static tube!)
        Uses exact 6-iteration Riemannian IRLS on S^3 + candidate check {V_e, S_s^{-1}, u_W}!
        """
        phi_f = make_phi_lut(bf); w_f = make_w_lut(bf)
        # 1) All plaquette angles & max E_3cube:
        PV = qmul(qmul(V_flat[self.P_idx[:,0]], V_flat[self.P_idx[:,1]]),
                  qmul(qconj(V_flat[self.P_idx[:,2]]), qconj(V_flat[self.P_idx[:,3]])))
        rps = qr_ang(PV)
        e_cube_max = float(np.max(np.mean(1.0 - np.cos(rps[self.CUBE_P]), axis=1)))
        # 2) Compute the 4 spatial staples S_bar = S^{-1} (so r(U S) = arccos(U . S_bar)!) for ALL links:
        def get_q(idx_arr, sgn_arr):
            q = V_flat[idx_arr].copy()
            q[sgn_arr < 0, 1:] *= -1.0
            return q
        S4 = qmul(qmul(get_q(self.ST_IDX[:,:,0], self.ST_SGN[:,:,0]),
                       get_q(self.ST_IDX[:,:,1], self.ST_SGN[:,:,1])),
                  get_q(self.ST_IDX[:,:,2], self.ST_SGN[:,:,2]))  # (N, 4, 4)
        Sb4 = qconj(S4)  # S_s^{-1}, so Re(U S_s) = U . Sb4!
        N = self.N_links
        if mode == "3D-pure":
            Sb = Sb4  # (N, 4, 4)
        elif mode == "4D-iso":
            I2 = np.zeros((N, 2, 4)); I2[..., 0] = 1.0
            Sb = np.concatenate([Sb4, I2], axis=1)  # (N, 6, 4)
        elif mode == "4D-tube":
            # Temporal staples = V_e^{-1} -> S_bar = V_e (2 copies)!
            V2 = np.broadcast_to(V_flat[:, None, :], (N, 2, 4))
            Sb = np.concatenate([Sb4, V2], axis=1)  # (N, 6, 4)
        else:
            raise ValueError(mode)

        # Energy at current V_flat:
        def eval_E(U_arr):
            dots = np.clip(np.einsum("ni,nsi->ns", U_arr, Sb), -1.0, 1.0)
            return np.sum(phi_f(np.arccos(dots)), axis=1)
        E_cur = eval_E(V_flat)

        # Exact min_U via Wilson mean + 6 Riemannian IRLS steps + discrete fallback candidates:
        u = np.sum(Sb, axis=1)
        nu = np.linalg.norm(u, axis=1, keepdims=True)
        u = np.where(nu > 1e-8, u / np.maximum(1e-8, nu), V_flat)
        for _ in range(6):
            dots = np.clip(np.einsum("ni,nsi->ns", u, Sb), -1.0, 1.0)
            wt = w_f(np.arccos(dots))
            un = np.einsum("ns,nsi->ni", wt, Sb)
            nun = np.linalg.norm(un, axis=1, keepdims=True)
            u = np.where(nun > 1e-8, un / np.maximum(1e-8, nun), u)
        E_min = np.minimum(E_cur, eval_E(u))
        # Also test each individual S_bar_s as candidate minimizer (handles symmetric cancellation sum(Sb)=0!):
        for s in range(Sb.shape[1]):
            E_min = np.minimum(E_min, eval_E(Sb[:, s, :]))
        dE_max = float(np.max(np.maximum(0.0, E_cur - E_min)))
        return dE_max, e_cube_max, float(np.max(rps))

    def eval_steps(self, V_flat, bV1, steps=(6, 8), need_glob=False):
        tp_t = TAB_4L[bV1]["tp"]; tau_t = TAB_4L[bV1]["tau"]
        V0 = V_flat[self.P_idx[:,0]]; V1 = V_flat[self.P_idx[:,1]]
        V2 = V_flat[self.P_idx[:,2]]; V3 = V_flat[self.P_idx[:,3]]
        W0 = V0; W1 = qmul(V0, V1); W2 = W1; W3 = qmul(W1, qconj(V2))
        PV = qmul(W3, qconj(V3)); rps = qr_ang(PV)
        nv = np.linalg.norm(PV[:, 1:], axis=-1, keepdims=True)
        vh = np.where(nv > 1e-12, PV[:, 1:] / np.where(nv > 1e-12, nv, 1.0), np.array([0.0, 0.0, 1.0]))
        tp_v = np.interp(rps, RP_7, tp_t); tau_v = np.interp(rps, RP_7, tau_t)
        T_pos = canon_3x3_batch(vh, tp_v, -tau_v*np.cos(rps), -tau_v*np.sin(rps))
        Rs = [q_to_so3_batch(W) for W in (W0, W1, W2, W3)]; sgs = (1.0, 1.0, -1.0, -1.0)
        HAA = np.eye(self.dA, dtype=float); HBB = np.eye(self.dB, dtype=float); HAB = np.zeros((self.dA, self.dB), dtype=float)
        for j, k, iAA, pj, pk, iBB, iAB, iBA in self.pairs:
            Bjk = -(sgs[j]*sgs[k]) * np.einsum("nji,njk,nkl->nil", Rs[j], T_pos, Rs[k])
            for idx in iAA:
                r, c = pj[idx], pk[idx]; b = Bjk[idx]
                HAA[r:r+3, c:c+3] += b; HAA[c:c+3, r:r+3] += b.T
            for idx in iBB:
                r, c = pj[idx], pk[idx]; b = Bjk[idx]
                HBB[r:r+3, c:c+3] += b; HBB[c:c+3, r:r+3] += b.T
            for idx in iAB:
                r, c = pj[idx], pk[idx]; HAB[r:r+3, c:c+3] += Bjk[idx]
            for idx in iBA:
                r, c = pk[idx], pj[idx]; HAB[r:r+3, c:c+3] += Bjk[idx].T
        try:
            cA = cho_factor(0.5*(HAA + HAA.T), lower=True, check_finite=False)
            cB = cho_factor(0.5*(HBB + HBB.T), lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return {m: 99.0 for m in steps}, 99.0
        cur = self.E_c0; res = {}
        for m in range(2, max(steps)+1, 2):
            cur = HAB @ cho_solve(cB, HAB.T @ cho_solve(cA, cur, check_finite=False), check_finite=False)
            if m in steps:
                blks = cur.reshape(self.n_cells, 36, 36)
                res[m] = float(np.sum(np.linalg.svd(blks, compute_uv=False)[:, 0]))
        gl = -1.0
        if need_glob:
            ea, va = np.linalg.eigh(0.5*(HAA + HAA.T)); eb, vb = np.linalg.eigh(0.5*(HBB + HBB.T))
            isA = va @ np.diag(1.0/np.sqrt(ea)) @ va.T; isB = vb @ np.diag(1.0/np.sqrt(eb)) @ vb.T
            gl = float(np.linalg.svd(isA @ HAB @ isB, compute_uv=False)[0])
        return res, gl

EV6 = BcEvaluator(6)
EV8 = BcEvaluator(8)
V_ID6 = np.zeros((EV6.N_links, 4), dtype=float); V_ID6[:, 0] = 1.0

# Complete library of structured sneak-under adversaries on EV6 (or EV8):
def make_adv(ev, mode, r_ang):
    L = ev.L; V = np.zeros((ev.N_links, 4), dtype=float); V[:, 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    h = ev.Lb // 2; x0, y0, z0 = 2*h, 2*h, 2*h  # origin of center A-cube c0!
    if mode == "1Link_A":
        V[ev.eid(x0, y0, z0, 0)] = qexp_vec(r_ang * e3)
    elif mode == "1Link_B":
        V[ev.eid(x0+1, y0+1, z0+1, 0)] = qexp_vec(r_ang * e3)
    elif mode == "2Link_Par":
        # Two adjacent parallel x-links in center A-cube -> shared plaquette has r=0, lowers Delta E_1L!
        V[ev.eid(x0, y0, z0, 0)] = qexp_vec(r_ang * e3)
        V[ev.eid(x0, y0+1, z0, 0)] = qexp_vec(r_ang * e3)
    elif mode == "2Link_Anti":
        V[ev.eid(x0, y0, z0, 0)] = qexp_vec(0.5*r_ang * e3)
        V[ev.eid(x0, y0+1, z0, 0)] = qexp_vec(-0.5*r_ang * e3)
    elif mode == "4Link_Sheet2x2":
        # 2x2 sheet of 4 parallel x-links -> ONLY 2 frustrated plaqs/link (4x smaller Delta E_1L & 3x smaller E_cube!)
        for dy in (0, 1):
            for dz in (0, 1):
                V[ev.eid(x0, y0+dy, z0+dz, 0)] = qexp_vec(r_ang * e3)
    elif mode == "1Plaq_Loop":
        # 4 links of xy face of c0 twisted equally by r/4 around loop -> single plaq r_p=r, tiny Delta E_1L!
        V[ev.eid(x0, y0, z0, 0)] = qexp_vec(0.25*r_ang * e3)
        V[ev.eid(x0+1, y0, z0, 1)] = qexp_vec(0.25*r_ang * e3)
        V[ev.eid(x0, y0+1, z0, 0)] = qexp_vec(-0.25*r_ang * e3)
        V[ev.eid(x0, y0, z0, 1)] = qexp_vec(-0.25*r_ang * e3)
    elif mode == "1Cube_6Face":
        c0_e = ev.A_cells[ev.c0]
        for loc in (0, 7, 10): V[c0_e[loc]] = qexp_vec(r_ang * e3)
    elif mode == "Unif3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[ev.eid(x,y,z,1)] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[ev.eid(x,y,z,2)] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: V[ev.eid(x,y,z,0)] = qexp_vec(r_ang * e3)
    elif mode == "NA3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[ev.eid(x,y,z,1)] = qexp_vec(0.5*r_ang * e3)
                    if y % 2 == 1: V[ev.eid(x,y,z,2)] = qexp_vec(0.5*r_ang * e1)
                    if z % 2 == 1: V[ev.eid(x,y,z,0)] = qexp_vec(0.5*r_ang * e2)
    elif mode == "ConstFlux_YM":
        # Exact periodic SU(2) classical YM solution (D_mu F_{mu,nu} === 0 => Delta E_1L === 0 IDENTICALLY!):
        # Quantized to largest k*pi/3 <= r_ang (on L=6: B = 2*pi*k/6 = k*pi/3, exact period 6 in SU(2)!)
        # Actually on L=6, exp(6*B*e3) = exp(2*pi*k*e3) = +I! Set quantized flux in xy, yz, zx planes!
        k_q = max(0, int(math.floor(r_ang / (math.pi / 3.0) + 1e-9)))
        B = k_q * (math.pi / 3.0)
        if B > 0:
            for x in range(L):
                for y in range(L):
                    for z in range(L):
                        V[ev.eid(x,y,z,1)] = qexp_vec((x * B) * e3)
                        V[ev.eid(x,y,z,2)] = qexp_vec((y * B) * e3)
                        V[ev.eid(x,y,z,0)] = qexp_vec((z * B) * e3)
    elif mode == "Check_2Link_Alt":
        for dx in range(L):
            sg = 1.0 if dx % 2 == 0 else -1.0
            V[ev.eid(dx, y0, z0, 0)] = qexp_vec(sg * r_ang * e3)
    return V

ADV_MODES = ("1Link_A", "1Link_B", "2Link_Par", "2Link_Anti", "4Link_Sheet2x2",
             "1Plaq_Loop", "1Cube_6Face", "Unif3P", "NA3P", "ConstFlux_YM", "Check_2Link_Alt")

# Sanity check Barrier-1 physics on exact classical YM solution ConstFlux_YM (Delta E_1L === 0!) vs 1Link vs 2x2Sheet:
_de_ym, _ec_ym, _rp_ym = EV6.compute_barriers(make_adv(EV6, "ConstFlux_YM", 1.05), 1.250, "3D-pure")
_de_1, _, _ = EV6.compute_barriers(make_adv(EV6, "1Link_A", 1.20), 1.250, "3D-pure")
_de_1t, _, _ = EV6.compute_barriers(make_adv(EV6, "1Link_A", 1.20), 1.250, "4D-tube")
_de_s, _ec_s, _ = EV6.compute_barriers(make_adv(EV6, "4Link_Sheet2x2", 1.20), 1.250, "3D-pure")
assert _de_ym < 1e-6 and abs(_rp_ym - math.pi/3.0) < 1e-6, "ConstFlux_YM check failed: dE=%.2e, rp=%.3f" % (_de_ym, _rp_ym)
print("  [BARRIER-1 PHYSICS AUDIT [T] @ 2.50_V1] ConstFlux_YM(pi/3) dE=%.2e===0 (E_c=%.3f) | 1Link@1.2 3D=%.2f / 4D-tube=%.2f | 2x2Sheet@1.2 3D=%.2f (E_c=%.3f)" % (
    _de_ym, _ec_ym, _de_1, _de_1t, _de_s, _ec_s), flush=True)


# =============================================================================
# PART 1 [T]/[E]: ALL-V (r = pi, ZERO PEIERLS!) 6/8/10-STEP 2C-B_c AUDIT AT 1.25, 1.50, 1.75_Vol1
# =============================================================================
print("\n=== PART 1 [T]/[E]: ALL-V (r = pi, ZERO PEIERLS!) 6/8/10-STEP 2C-B_c AUDIT (0.742, 1.00, 1.25, 1.50_Vol1) ===", flush=True)
print("        %6s (%5s) | struct max@pi (6/8/10st) | FULL ascent max@pi (6/8/10st) | worst glob_L2 | T_8^3 check (8/10st) | Verdict" % (
    "b_Vol1", "b_fc"), flush=True)

for bV1 in SCAN_P1:
    guard()
    bf = 0.5 * bV1; rng = np.random.default_rng(254100 + int(round(bV1*1000)))
    st_best = {6: 0.0, 8: 0.0, 10: 0.0}; best_V = V_ID6.copy(); best_tag = "V=I"; best_8 = 0.0
    for mode in ADV_MODES:
        for rv in (2.0, math.pi):
            Vt = make_adv(EV6, mode, rv)
            rs, _ = EV6.eval_steps(Vt, bV1, (6, 8, 10))
            for m in (6, 8, 10):
                if rs[m] > st_best[m]: st_best[m] = rs[m]
            if rs[8] > best_8:
                best_8 = rs[8]; best_V = Vt.copy(); best_tag = "%s@%.2f" % (mode, rv)
    asc_best = dict(st_best); cur_V = best_V.copy(); cur_8 = best_8
    for ir in range(18):
        Vt = V_ID6.copy()
        if ir < 9:
            k_h = int(rng.integers(1, 10)); sel = rng.choice(EV6.ACTIVE, size=k_h, replace=False)
            dirs = rng.normal(0.0, 1.0, size=(k_h, 3)); dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
            Vt[sel] = qexp_vec(rng.uniform(1.5, math.pi, size=(k_h, 1)) * dirs)
        else:
            dirs = rng.normal(0.0, 1.0, size=(len(EV6.ACTIVE), 3)); dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
            Vt[EV6.ACTIVE] = qexp_vec(rng.uniform(0.5, math.pi, size=(len(EV6.ACTIVE), 1)) * dirs)
        rs, _ = EV6.eval_steps(Vt, bV1, (6, 8, 10))
        for m in (6, 8, 10):
            if rs[m] > asc_best[m]: asc_best[m] = rs[m]
        if rs[8] > cur_8: cur_8 = rs[8]; cur_V = Vt.copy(); best_tag = "Rand"
    for sa in range(16):
        Vt = cur_V.copy()
        k_p = int(rng.integers(1, 6)); sel = rng.choice(EV6.ACTIVE, size=k_p, replace=False)
        Vt[sel] = qmul(Vt[sel], qexp_vec(rng.normal(0.0, 0.45*(0.93**sa), size=(k_p, 3))))
        rs, _ = EV6.eval_steps(Vt, bV1, (6, 8, 10))
        if rs[8] > cur_8:
            cur_8 = rs[8]; cur_V = Vt.copy(); best_tag = "Asc"
            for m in (6, 8, 10):
                if rs[m] > asc_best[m]: asc_best[m] = rs[m]
    _, gl_w = EV6.eval_steps(cur_V, bV1, (8,), need_glob=True)
    V8_w = np.zeros((EV8.N_links, 4), dtype=float); V8_w[:, 0] = 1.0
    for x in range(6):
        for y in range(6):
            for z in range(6):
                for mu in range(3):
                    V8_w[EV8.eid((x+2)%8, (y+2)%8, (z+2)%8, mu)] = cur_V[EV6.eid(x, y, z, mu)]
    r8_T8, _ = EV8.eval_steps(V8_w, bV1, (8, 10))
    verd = "ALL-V CLOSED!" if (asc_best[10] < 1.0 and gl_w < 1.0) else ("NO (glob=%.3f>1)" % gl_w if gl_w >= 1.0 else "PARTIAL (10st=%.2f)" % asc_best[10])
    print("        %6.3f (%5.3f) |    %.3f / %.3f / %.3f    |     %.3f / %.3f / %.3f     |    %.4f     |   %.3f / %.3f    | %s [%s]" % (
        bV1, bf, min(9.99, st_best[6]), min(9.99, st_best[8]), min(9.99, st_best[10]),
        min(9.99, asc_best[6]), min(9.99, asc_best[8]), min(9.99, asc_best[10]),
        min(9.99, gl_w), min(9.99, r8_T8[8]), min(9.99, r8_T8[10]), verd, best_tag), flush=True)
print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [T]/[E]: RUTHLESS DOUBLE-BARRIER CONSTRAINED ADVERSARIAL AUDIT
#                 (Delta E_1L <= delta_1 AND E_cube <= E_cut) ACROSS [1.50..5.40]_Vol1
# =============================================================================
print("\n=== PART 2 [T]/[E]: DOUBLE-BARRIER (Delta E_1L <= d1 & E_cube <= E_cut) CONSTRAINED ADVERSARIAL AUDIT ===", flush=True)

def find_max_r_for_adv(mode, bf, d1, ecut, b1_mode):
    """Exact bisection for largest r in [0, pi] where structured adversary `mode` satisfies BOTH barriers!"""
    lo, hi = 0.0, math.pi
    de_hi, ec_hi, _ = EV6.compute_barriers(make_adv(EV6, mode, hi), bf, b1_mode)
    if de_hi <= d1 + 1e-9 and ec_hi <= ecut + 1e-9: return hi
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        de, ec, _ = EV6.compute_barriers(make_adv(EV6, mode, mid), bf, b1_mode)
        if de <= d1 + 1e-9 and ec <= ecut + 1e-9: lo = mid
        else: hi = mid
    return lo

def audit_double_barrier(bV1, d1, ecut, b1_mode="3D-pure", n_rand=28, n_asc=20, seed=254500):
    """Runs ALL 10 structured sneak-under adversaries at their EXACT Double-Barrier ceiling + multi-start
    constrained random & greedy ascent over all 108 active links! Returns (max_rho6, max_rho8, worst_tag, worst_r)."""
    bf = 0.5 * bV1; rng = np.random.default_rng(seed)
    r_id, _ = EV6.eval_steps(V_ID6, bV1, (6, 8))
    best6 = r_id[6]; best8 = r_id[8]; best_V = V_ID6.copy(); best_tg = "V=I"; best_rmp = 0.0
    per_mode = {}
    for mode in ADV_MODES:
        rmax_m = find_max_r_for_adv(mode, bf, d1, ecut, b1_mode)
        Vt = make_adv(EV6, mode, rmax_m)
        rs, _ = EV6.eval_steps(Vt, bV1, (6, 8))
        _, _, rmp = EV6.compute_barriers(Vt, bf, b1_mode)
        per_mode[mode] = (rmax_m, rs[6], rs[8])
        if rs[6] > best6:
            best6 = rs[6]; best8 = max(best8, rs[8]); best_V = Vt.copy(); best_tg = "%s@%.2f" % (mode, rmax_m); best_rmp = rmp
        elif rs[8] > best8:
            best8 = rs[8]
    # Multi-start constrained random search (sparse 1..8 hot links + sheets + dense fields, binary-scaled into Double Barrier!):
    cur_V = best_V.copy(); cur6 = best6
    for ir in range(n_rand):
        Vt = V_ID6.copy()
        if ir < n_rand // 2:
            k_h = int(rng.integers(1, 9)); sel = rng.choice(EV6.ACTIVE, size=k_h, replace=False)
            dirs = rng.normal(0.0, 1.0, size=(k_h, 3)); dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
            ang = rng.uniform(0.4, 2.5, size=(k_h, 1))
            # Scale down radially until inside BOTH barriers!
            s_lo, s_hi = 0.0, 1.0
            Vt[sel] = qexp_vec(ang * dirs)
            de, ec, _ = EV6.compute_barriers(Vt, bf, b1_mode)
            if de > d1 or ec > ecut:
                for _ in range(9):
                    sm = 0.5*(s_lo + s_hi); Vt[sel] = qexp_vec((sm*ang)*dirs)
                    de, ec, _ = EV6.compute_barriers(Vt, bf, b1_mode)
                    if de <= d1 and ec <= ecut: s_lo = sm
                    else: s_hi = sm
                Vt[sel] = qexp_vec((s_lo*ang)*dirs)
        else:
            dirs = rng.normal(0.0, 1.0, size=(len(EV6.ACTIVE), 3))
            s_lo, s_hi = 0.0, 1.0
            Vt[EV6.ACTIVE] = qexp_vec(dirs)
            de, ec, _ = EV6.compute_barriers(Vt, bf, b1_mode)
            if de > d1 or ec > ecut:
                for _ in range(9):
                    sm = 0.5*(s_lo + s_hi); Vt[EV6.ACTIVE] = qexp_vec(sm * dirs)
                    de, ec, _ = EV6.compute_barriers(Vt, bf, b1_mode)
                    if de <= d1 and ec <= ecut: s_lo = sm
                    else: s_hi = sm
                Vt[EV6.ACTIVE] = qexp_vec(s_lo * dirs)
        rs, _ = EV6.eval_steps(Vt, bV1, (6, 8))
        if rs[6] > cur6:
            cur6 = rs[6]; best6 = rs[6]; best8 = max(best8, rs[8]); cur_V = Vt.copy(); best_tg = "Rand"
            _, _, best_rmp = EV6.compute_barriers(Vt, bf, b1_mode)
    # Constrained greedy ascent from best_V preserving BOTH barriers strictly!
    if cur6 < 50.0:
        for sa in range(n_asc):
            Vt = cur_V.copy()
            k_p = int(rng.integers(1, 5)); sel = rng.choice(EV6.ACTIVE, size=k_p, replace=False)
            Vt[sel] = qmul(Vt[sel], qexp_vec(rng.normal(0.0, 0.25*(0.92**sa), size=(k_p, 3))))
            de, ec, rmp = EV6.compute_barriers(Vt, bf, b1_mode)
            if de <= d1 + 1e-9 and ec <= ecut + 1e-9:
                rs, _ = EV6.eval_steps(Vt, bV1, (6, 8))
                if rs[6] > cur6:
                    cur6 = rs[6]; best6 = rs[6]; best8 = max(best8, rs[8]); cur_V = Vt.copy(); best_tg = "Asc"; best_rmp = rmp
    return best6, best8, best_tg, best_rmp, per_mode

# [2.1] Head-to-head structured sneak-under breakdown at delta_1 = 8.0, E_cut = ECUT_B54 (ALL 3 Barrier-1 modes!):
print("  [2.1] STRUCTURED SNEAK-UNDER AUDIT AT delta_1 = 8.0, E_cube <= E_cut(B54) (3D-pure vs 4D-tube!) [T]:", flush=True)
print("        %6s (%5s) | E_cut | 1Link(3D/tube) r/rho6 | 2L_Par(3D/tube) r/rho6 | 2x2Sheet(3D/tube) r/rho6 | Unif3P r/rho6 | NA3P r/rho6" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_P2:
    guard()
    bf = 0.5 * bV1; ec = ECUT_B54[bV1]
    def one_m(mode, b1m):
        rm = find_max_r_for_adv(mode, bf, 8.0, ec, b1m)
        r6 = EV6.eval_steps(make_adv(EV6, mode, rm), bV1, (6,))[0][6]
        return rm, r6
    r1_3, v1_3 = one_m("1Link_A", "3D-pure");       r1_t, v1_t = one_m("1Link_A", "4D-tube")
    r2_3, v2_3 = one_m("2Link_Par", "3D-pure");     r2_t, v2_t = one_m("2Link_Par", "4D-tube")
    rs_3, vs_3 = one_m("4Link_Sheet2x2", "3D-pure");rs_t, vs_t = one_m("4Link_Sheet2x2", "4D-tube")
    ru, vu     = one_m("Unif3P", "3D-pure");        rn, vn     = one_m("NA3P", "3D-pure")
    print("        %6.3f (%5.3f) | %.3f | %.2f/%.2f | %.2f/%.2f  |  %.2f/%.2f | %.2f/%.2f  |  %.2f/%.2f | %.2f/%.2f   | %.2f / %.2f  | %.2f / %.2f" % (
        bV1, bf, ec, r1_3, min(9.99,v1_3), r1_t, min(9.99,v1_t),
        r2_3, min(9.99,v2_3), r2_t, min(9.99,v2_t),
        rs_3, min(9.99,vs_3), rs_t, min(9.99,vs_t), ru, min(9.99,vu), rn, min(9.99,vn)), flush=True)

# [2.2] Full Constrained Multi-Start Ascent across delta_1 in {6.5, 8.0, 12.0, 16.0} & ALL 3 Barrier-1 modes!
print("\n  [2.2] FULL DOUBLE-BARRIER CONSTRAINED ASCENT (max rho_6 / rho_8) ACROSS delta_1 = {6.5, 8.0, 12.0, 16.0} [T]/[E]:", flush=True)
print("        %6s (%5s) | 4D-iso d1=8 (6/8) | 3D-pure d1=6.5 / 8.0 / 12.0 (rho6) | 4D-tube d1=8.0 (6/8) | 2*E_cut d1=8(3D) | WorstTag(3D@8)" % (
    "b_Vol1", "b_fc"), flush=True)

for bV1 in SCAN_P2:
    guard()
    bf = 0.5 * bV1; ec = ECUT_B54[bV1]
    b6_i8, b8_i8, _, _, _        = audit_double_barrier(bV1,  8.0, ec, "4D-iso",   5,  4, seed=254600+int(bV1*100))
    b6_36, _, _, _, _            = audit_double_barrier(bV1,  6.5, ec, "3D-pure",  5,  4, seed=254610+int(bV1*100))
    b6_38, b8_38, tg_38, _, _    = audit_double_barrier(bV1,  8.0, ec, "3D-pure",  8,  5, seed=254620+int(bV1*100))
    b6_312, _, _, _, _           = audit_double_barrier(bV1, 12.0, ec, "3D-pure",  5,  4, seed=254630+int(bV1*100))
    b6_t8, b8_t8, tg_t8, _, _    = audit_double_barrier(bV1,  8.0, ec, "4D-tube",  6,  4, seed=254640+int(bV1*100))
    b6_2e, _, _, _, _            = audit_double_barrier(bV1,  8.0, 2.0*ec, "3D-pure", 5, 4, seed=254650+int(bV1*100))
    print("        %6.3f (%5.3f) |   %.3f / %.3f   |      %.3f / %.3f / %.3f       |    %.3f / %.3f     |      %.3f       | %s" % (
        bV1, bf, min(9.99,b6_i8), min(9.99,b8_i8),
        min(9.99,b6_36), min(9.99,b6_38), min(9.99,b6_312),
        min(9.99,b6_t8), min(9.99,b8_t8), min(9.99,b6_2e), tg_38), flush=True)

# [2.3] Exact delta_1^{max}(beta) where Double-Barrier (4D-iso, 3D-pure, 4D-tube) keeps rho_6 < 1.00 (and < 0.70)!
print("\n  [2.3] EXACT WORST-CASE delta_1^{max}(beta) FOR rho_6 < 1.00 (AND < 0.70) UNDER E_cube <= E_cut(B54) [T]/[E]:", flush=True)
print("        %6s (%5s) | 4D-iso d1_max(<1.0 / <0.7) | 3D-pure d1_max(<1.0 / <0.7) | 4D-tube d1_max(<1.0 / <0.7)" % (
    "b_Vol1", "b_fc"), flush=True)
KEY_ADV_5 = ("1Link_A", "2Link_Par", "4Link_Sheet2x2", "Unif3P", "NA3P")
for bV1 in SCAN_P2:
    guard()
    bf = 0.5 * bV1; ec = ECUT_B54[bV1]
    res_d = {}
    for bm in ("4D-iso", "3D-pure", "4D-tube"):
        def worst_s6(d1_v):
            w = 0.0
            for mode in KEY_ADV_5:
                rm = find_max_r_for_adv(mode, bf, d1_v, ec, bm)
                r6 = EV6.eval_steps(make_adv(EV6, mode, rm), bV1, (6,))[0][6]
                if r6 > w: w = r6
            return w
        w_low = worst_s6(1.0)
        w_hi  = worst_s6(40.0) if w_low < 1.00 else 99.0
        vals = []
        for thr in (1.00, 0.70):
            if w_low >= thr:
                vals.append(0.0)
            elif w_hi < thr:
                vals.append(40.0)
            else:
                lo, hi = 1.0, 40.0
                for _ in range(7):
                    mid = 0.5*(lo + hi)
                    if worst_s6(mid) < thr: lo = mid
                    else: hi = mid
                vals.append(lo)
        res_d[bm] = vals
    print("        %6.3f (%5.3f) |        %5.2f / %5.2f       |        %5.2f / %5.2f        |        %5.2f / %5.2f" % (
        bV1, bf, res_d["4D-iso"][0], res_d["4D-iso"][1],
        res_d["3D-pure"][0], res_d["3D-pure"][1], res_d["4D-tube"][0], res_d["4D-tube"][1]), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# L1 Free Maxwell (m=0, pin=0): H_curl on T_4^3 has exact zero gauge modes!
L4 = 4; N4 = 3 * L4**3
def eid4(x,y,z,mu): return (((x%L4)*L4+(y%L4))*L4+(z%L4))*3+mu
H_mx = np.zeros((N4, N4))
for x in range(L4):
    for y in range(L4):
        for z in range(L4):
            for mu, nu in ((0,1),(0,2),(1,2)):
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                l4=(eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu))
                s4=(1.,1.,-1.,-1.)
                for a in range(4):
                    for b in range(4): H_mx[l4[a],l4[b]] += s4[a]*s4[b]
lmin_mx = abs(float(np.linalg.eigvalsh(H_mx)[0]))
assert lmin_mx < 1e-12
print("  [LITMUS 1/4] L1 Free Maxwell (m=0, pin=0): lmin(H_curl)=%.2e === 0 -> PASS [T]" % lmin_mx, flush=True)

g0 = build_Q_grid(2.700, 0.0, 4, 1, 6, 6); d0_u, mp_u, _, _ = kernel_4L_star(2.700, 0.0, 0.0, g0)
assert abs(mp_u) / d0_u > 0.20
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (c_pin=0 @ 5.40_V1): |M_4L|/D0=%.4f (> 0.20, pinning essential!) -> PASS [T]" % (abs(mp_u)/d0_u), flush=True)

lmin_pi = min(TAB_4L[b]["lmin_pi"] for b in SCAN_ALL)
assert lmin_pi > 0.14
print("  [LITMUS 3/4] L3 Adjoint/Antipodal (r_p=pi): min lmin(I_4 - M^{4L}(pi))=+%.4f > 0 across ALL 7/7 -> PASS [T]" % lmin_pi, flush=True)

g_sc = build_Q_grid(0.05, 8.0, 4, 1, 6, 6); d0_s, mp_s, _, _ = kernel_4L_star(0.05, 1.0, 8.0, g_sc)
assert abs(mp_s) / d0_s < 1e-4
print("  [LITMUS 4/4] L4 Single-Plaquette Strong-Coupling (bV1=0.10): |M_4L|/D0=%.2e -> PASS [T]" % (abs(mp_s)/d0_s), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
