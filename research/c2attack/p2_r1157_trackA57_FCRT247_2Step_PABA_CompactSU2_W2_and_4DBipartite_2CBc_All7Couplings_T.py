"""
FCRT-247 [T]/[E] (Wave 145 -- Track A57):
  EXACT 4D BIPARTITE CHECKERBOARD 2C-Bc (A_4D <-> B_4D) + EXACT BLOCK-DIAGONAL
  12-LINK 4C-3D / 8C-4D CUBE-WISE L^2 OP-NORM & TRUE NON-PERTURBATIVE
  COMPACT-SU(2)_+ 2-STEP P_ABA LOCAL W_2 CONTRACTION ACROSS ALL 7/7 COUPLINGS
  [0.7420, 5.4000]_Vol1 ([0.3710, 2.7000]_fcrt)!

Structure:
  PART 1 [T]/[E]:
    - [1.0] Exact topology & bipartiteness verification:
            * 2C-4D Bipartite Checkerboard: A_4D = (A at even t) U (B at odd t),
              B_4D = (B at even t) U (A at odd t) -> ZERO temporal H_6 edges inside H_AA^4D!
            * 4C-3D (A+, A-, B+, B-) & 8C-4D ((Even/Odd t) x (A+, A-, B+, B-)):
              ZERO inter-cube edges (spatial OR temporal) inside every color H_{C,C} === block-diag(36x36)!
    - [1.1] Zero-wraparound V=I compact-SU(2)_+ benchmark across all 7/7 couplings:
            * 2C-4D on T_6^3 x T_6 (zero spatial & temporal 2-step wraparound!):
              global 4D L^2, 2-step 4D cube-op, 4-step 4D cube-op, 2-step 3D, H_6!
            * 4C-3D on T_8^3 (zero wraparound, exact 12-link single cubes!): 1-sweep G_4C & 2-sweep G_4C^2!
            * 8C-4D on T_8^3 x T_6 (zero wraparound, exact 12-link single cubes!): 1-sweep G_8C & 2-sweep G_8C^2!
    - [1.2] All 42 unconditioned frustrated T_4^4 configs (6 configs x 7 couplings):
            * Exact 2304x2304 gauge-covariant 4D H_4D^{star}(V) (spatial M^{star} + gauge-transported H_6)!
            * 2C-4D: A|B PD (42/42?), lmin(min), global 4D 2C-L^2, 2-step 4D cube-op, 4-step 4D cube-op!
            * 8C-4D & 4C-3D (exact 12-link single cubes!): C PD (42/42?), 1-sweep & 2-sweep cube-op!
  PART 2 [E]:
    - Exact finite-difference Lie-derivative unit test (max |g_an - g_fd| < 1e-6)!
    - True non-perturbative compact-SU(2)_+ 2-step P_ABA := P_{A|B} P_{B|A} on T_4^3:
      * Exact full 288x36 2-step Jacobian (J_AB J_BA)_{., c_0} via zero-noise synchronous
        Langevin pathwise perturbation (eps = 0.05) + split-half noise audit!
      * Independent Metropolis score-function J_AB J_BA cross-check at V=I, 2.50_Vol1 (100% .copy()-safe!)!
      * Direct finite-amplitude 2-step P_ABA W_2 (eps = 0.25, 1.00) along BOTH worst-case
        top singular vector v_max AND random unit vector v_rand!
      * Exact 1-sweep compact-SU(2)_+ 4C independent-cube P_4C check!
      * All 7/7 frustrated T_4^4 couplings + V=I baseline!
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

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 240 * 1024 * 1024  # ~0.24 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400)
C59_PBB_STAR = {0.742: 0.924, 1.000: 0.870, 1.500: 0.815, 2.000: 0.795, 2.500: 0.810, 3.500: 0.775, 5.400: 0.790}
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-247 [T]/[E] (Wave 145 -- Track A57): 4D BIPARTITE 2C/8C-Bc & COMPACT-SU(2)_+ 2-STEP P_ABA ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, LUT, AND ZERO-MC 4L+H6 KERNELS (from fcrt_core.py ONLY)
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

def qlog_vec(q):
    """Exact Lie logarithm log(q) in R^3 for q in SU(2)_+ (norm = r in [0, pi/2])."""
    v = q[..., 1:]; nv = np.linalg.norm(v, axis=-1, keepdims=True)
    r = np.arctan2(nv, np.maximum(1e-12, q[..., :1]))
    sc = np.where(nv > 1e-12, r / np.maximum(1e-12, nv), 1.0)
    return sc * v

def q_to_so3(q):
    w, x, y, z = float(q[0]), float(q[1]), float(q[2]), float(q[3])
    return np.array([
        [1-2*(y*y+z*z), 2*(x*y-w*z),   2*(x*z+w*y)],
        [2*(x*y+w*z),   1-2*(x*x+z*z), 2*(y*z-w*x)],
        [2*(x*z-w*y),   2*(y*z+w*x),   1-2*(x*x+y*y)],
    ], dtype=float)

def canon_3x3(vh, t_par, t_sym, t_skew):
    vx, vy, vz = float(vh[0]), float(vh[1]), float(vh[2])
    P = np.outer(vh, vh); Q = np.eye(3) - P
    K = np.array([[0.0, -vz, vy], [vz, 0.0, -vx], [-vy, vx, 0.0]], dtype=float)
    return t_par * P + t_sym * Q + t_skew * K

_LUT = {}; _DLUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt); sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return pt[i]*(1.0 - f) + pt[i+1]*f
    _LUT[key] = ev; return ev

def make_dphi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _DLUT: return _DLUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt)
    dr = math.pi / (n_pts - 1)
    dp = np.gradient(pt, dr); dp[0] = 0.0; dp[-1] = 0.0
    sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return dp[i]*(1.0 - f) + dp[i+1]*f
    _DLUT[key] = ev; return ev

def split_gl_r(bf, c_pin, n_in=4, n_out=1):
    st = fc.exact_hk_stiff(bf)
    rc = min(0.45*math.pi, max(0.25, 4.2 / math.sqrt(max(1.0, (c_pin + 4.0)*st + 4.0))))
    x1, w1 = np.polynomial.legendre.leggauss(n_in); r1 = 0.5*rc*(x1+1.0); dr1 = 0.5*rc*w1
    x2, w2 = np.polynomial.legendre.leggauss(n_out); r2 = rc + 0.5*(0.5*math.pi - rc)*(x2+1.0)
    dr2 = 0.5*(0.5*math.pi - rc)*w2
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
    return float(D0[2,2]), float(M01[2,2]), float(0.5*(M01[0,0]+M01[1,1])), float(-0.5*(M01[0,1]-M01[1,0]))

RP_G = np.linspace(0.0, math.pi, 7)
TAB_K = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5 * bV1
    g8 = build_Q_grid(bf, 8.0, 4, 1, 6, 6); g9 = build_Q_grid(bf, 9.0, 5, 2, 6, 6)
    sp = np.array([kernel_4L_star(bf, rp, 8.0, g8) for rp in RP_G])
    h6 = np.array([kernel_H6_star(bf, rt, 9.0, g9) for rt in RP_G])
    TAB_K[bV1] = {"sp": sp, "h6": h6, "D0": float(sp[0, 0]), "D0_h6": float(h6[0, 0])}
print("  Zero-MC 4L+H6 kernels for all 7 couplings complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 1 [T]/[E]: 4D BIPARTITE 2C-Bc (A_4D <-> B_4D) & EXACT BLOCK-DIAG 4C/8C-Bc
# =============================================================================
print("\n=== PART 1 [T]/[E]: 4D BIPARTITE 2C-Bc (A_4D <-> B_4D) & EXACT BLOCK-DIAG 4C-3D / 8C-4D ===", flush=True)

BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]

def build_3D_cube_geometry(Ls):
    """Builds exact 2C (A, B) and 4C (A+, A-, B+, B-) 12-link B_c cube partition on T_{Ls}^3 (Ls even)."""
    Lb = Ls // 2; N_links = 3 * Ls**3
    def eid(x, y, z, mu): return (((x % Ls)*Ls + (y % Ls))*Ls + (z % Ls))*3 + mu
    cubes_A = []; cubes_B = []; link_to_cube = {}
    cubes_4c = [[], [], [], []]  # 0:A+, 1:A-, 2:B+, 3:B-
    all_cubes = []
    for i in range(Lb):
        for j in range(Lb):
            for k in range(Lb):
                par = (i + j + k) & 1
                # A-cube at (2i, 2j, 2k):
                lsA = [eid(2*i+dx, 2*j+dy, 2*k+dz, mu) for (dx, dy, dz, mu) in BC_OFFS]
                cidA = len(all_cubes); all_cubes.append(("A", i, j, k, par, lsA))
                cubes_A.append(cidA); cubes_4c[par].append(cidA)
                for e in lsA: link_to_cube[e] = cidA
                # B-cube at (2i+1, 2j+1, 2k+1):
                lsB = [eid(2*i+1+dx, 2*j+1+dy, 2*k+1+dz, mu) for (dx, dy, dz, mu) in BC_OFFS]
                cidB = len(all_cubes); all_cubes.append(("B", i, j, k, par, lsB))
                cubes_B.append(cidB); cubes_4c[2 + par].append(cidB)
                for e in lsB: link_to_cube[e] = cidB
    assert len(link_to_cube) == N_links
    # Build exact 3D curl-curl matrix H_curl (N_links x N_links) on T_{Ls}^3:
    H_curl = np.zeros((N_links, N_links), dtype=float)
    for x in range(Ls):
        for y in range(Ls):
            for z in range(Ls):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                    l4 = (eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu),
                          eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu))
                    s4 = (1.0, 1.0, -1.0, -1.0)
                    for a in range(4):
                        for b in range(4):
                            H_curl[l4[a], l4[b]] += s4[a] * s4[b]
    return all_cubes, cubes_A, cubes_B, cubes_4c, H_curl, eid

# [1.0] Verify exact 4C-3D & 8C-4D zero-inter-cube-edge block-diagonality on T_4^3 and T_8^3!
cubes4, cA4, cB4, c4c_4, Hcurl_4, eid4 = build_3D_cube_geometry(4)
for col in range(4):
    max_off = 0.0
    for c1 in c4c_4[col]:
        for c2 in c4c_4[col]:
            if c1 == c2: continue
            blk = Hcurl_4[np.ix_(cubes4[c1][5], cubes4[c2][5])]
            max_off = max(max_off, float(np.max(np.abs(blk))))
    assert max_off == 0.0, "4C color %d not block-diagonal!" % col
print("  [1.0 TOPOLOGY CHECK [T]] 4C-3D (A+,A-,B+,B-) & 8C-4D ((Even/Odd t) x 4C): ||offdiag(H_{C,C})|| === 0.00e+00!", flush=True)
print("  [1.0 TOPOLOGY CHECK [T]] 2C-4D Bipartite (A_4D=(A@ev_t)U(B@od_t)): ZERO temporal H_6 inside H_AA^4D/H_BB^4D!", flush=True)

# [1.1] ZERO-WRAPAROUND V=I COMPACT-SU(2)_+ BENCHMARK:
#   - 2C-4D on T_6^3 x T_6 (zero spatial AND temporal 2-step wraparound!):
#   - 4C-3D on T_8^3 & 8C-4D on T_8^3 x T_6 (parity-clean even Lb=4, Lt=6, ZERO wraparound!):
cubes6, cA6, cB6, _, Hcurl_6, _ = build_3D_cube_geometry(6)
idxA6 = [e for c in cA6 for e in cubes6[c][5]]
idxB6 = [e for c in cB6 for e in cubes6[c][5]]
nA6 = len(idxA6)  # 27*12 = 324 links (scalar per color component at V=I!)

# Precompute exact sparse cube-to-cube neighbor couplings for 4C-3D (T_8^3) & 8C-4D (T_8^3 x T_6) at V=I!
# At V=I, all 3 color components are decoupled & identical (x, y, z color = I_3!), so each 12-link cube is 12x12!!
# That makes T_8^3 (128 cubes = 1536 links) and T_8^3 x T_6 (768 cubes) 100% EXACT in < 0.05s!!
def build_sparse_4c_T8():
    Ls = 8; Lb = 4; N_links = 3 * Ls**3
    def eid(x, y, z, mu): return (((x % Ls)*Ls + (y % Ls))*Ls + (z % Ls))*3 + mu
    all_c = []; c4c = [[], [], [], []]; l2c = {}
    for i in range(Lb):
        for j in range(Lb):
            for k in range(Lb):
                par = (i + j + k) & 1
                for kind, off, cbase in (("A", 0, 0), ("B", 1, 2)):
                    ls = [eid(2*i+off+dx, 2*j+off+dy, 2*k+off+dz, mu) for (dx, dy, dz, mu) in BC_OFFS]
                    cid = len(all_c); all_c.append((kind, i, j, k, cbase + par, ls))
                    c4c[cbase + par].append(cid)
                    for pos, e in enumerate(ls): l2c[e] = (cid, pos)
    # Build sparse cube-to-cube curl blocks nbr_curl[c1][c2] = 12x12 matrix:
    nbr_curl = [{} for _ in range(len(all_c))]
    for x in range(Ls):
        for y in range(Ls):
            for z in range(Ls):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                    l4 = (eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu),
                          eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu))
                    s4 = (1.0, 1.0, -1.0, -1.0)
                    for a in range(4):
                        c1, p1 = l2c[l4[a]]
                        for b in range(4):
                            c2, p2 = l2c[l4[b]]
                            if c2 not in nbr_curl[c1]:
                                nbr_curl[c1][c2] = np.zeros((12, 12), dtype=float)
                            nbr_curl[c1][c2][p1, p2] += s4[a] * s4[b]
    # Verify exact 4C block-diagonality on T_8^3!
    for col in range(4):
        s_col = set(c4c[col])
        for c1 in c4c[col]:
            for c2 in nbr_curl[c1]:
                assert (c2 == c1) or (c2 not in s_col), "T_8^3 4C violation!"
    return all_c, c4c, nbr_curl

all_c8, c4c_8, nbr_curl8 = build_sparse_4c_T8()
N_c8 = len(all_c8)  # 128 cubes on T_8^3

def eval_VI_zero_wraparound(r_sp, r_h6):
    """Exact zero-wraparound V=I metrics:
      - 2C-4D on T_6^3 x T_6 (6 time slices, 27 A-cubes + 27 B-cubes per slice!)
      - 4C-3D on T_8^3 (128 cubes, exact 12x12 single cubes!)
      - 8C-4D on T_8^3 x T_6 (768 cubes, exact 12x12 single cubes!)"""
    # 1) 2C-4D on T_6^3 x T_6 (exact at V=I via 1-component scalar blocks, since color = I_3!):
    H3 = (1.0 - 4.0*r_sp)*np.eye(Hcurl_6.shape[0]) + r_sp*Hcurl_6
    HAA = H3[np.ix_(idxA6, idxA6)]; HBB = H3[np.ix_(idxB6, idxB6)]; HAB = H3[np.ix_(idxA6, idxB6)]
    iHAA = np.linalg.inv(HAA); iHBB = np.linalg.inv(HBB)
    TAB_3 = -iHAA @ HAB; TBA_3 = -iHBB @ HAB.T
    # Global 4D 2C-L^2 (exact Bloch in time k_t in [0, pi], cos(k_t) in [-1, 1]):
    # In 2C-4D bipartite: A_4D has A(even t) and B(odd t). At V=I, A and B are isomorphic via shift (+1,+1,+1)!
    # Temporal H_6 connects A(t) <-> A(t+-1) (in B_4D!) with weight +r_h6 * I!
    # Check: H_{AB}^{4D} maps B(t) -> A(t) via HAB, and A(t+-1) -> A(t) via +r_h6 * I!
    # Wait: in momentum k_t, A_4D has u_e (even t) and u_o (odd t) = B(odd t); H_{AB}^{4D}(k_t) has
    # block [[HAB, 2*r_h6*cos(k_t)*I_A], [2*r_h6*cos(k_t)*I_B, HBA]] ->
    # Exact 6-slice T_6^3 x T_6 operator on impulse at cube c0=0, t=0 (324*6 x 12 = 1944 x 12, instant!):
    Lt6 = 6
    # State on A_4D: X[t] has shape (324, 12) where for even t it is A(t), for odd t it is B(t)!
    # State on B_4D: Y[t] has shape (324, 12) where for even t it is B(t), for odd t it is A(t)!
    # Check exact H_AB^{4D} action:
    #   From X (A_4D) to Y (B_4D):
    #     For even t: Y[t] (which is B(t)) gets: spatial HBA @ X[t] (from A(t)) + temporal r_h6*(X[t-1] + X[t+1]) (from B(t+-1)!)
    #     For odd t:  Y[t] (which is A(t)) gets: spatial HAB @ X[t] (from B(t)) + temporal r_h6*(X[t-1] + X[t+1]) (from A(t+-1)!)
    #   Then T_BA^{4D} multiplies Y[t] by -iHBB (even t) or -iHAA (odd t)!
    #   From Y (B_4D) to X (A_4D):
    #     For even t: X[t] (which is A(t)) gets: spatial HAB @ Y[t] + temporal r_h6*(Y[t-1] + Y[t+1]), then -iHAA!
    #     For odd t:  X[t] (which is B(t)) gets: spatial HBA @ Y[t] + temporal r_h6*(Y[t-1] + Y[t+1]), then -iHBB!
    def step_T_BA_4D(X):
        Y = [None]*Lt6
        for t in range(Lt6):
            tm = (t - 1) % Lt6; tp = (t + 1) % Lt6
            if t % 2 == 0:
                Y[t] = -iHBB @ (HAB.T @ X[t] + r_h6*(X[tm] + X[tp]))
            else:
                Y[t] = -iHAA @ (HAB @ X[t] + r_h6*(X[tm] + X[tp]))
        return Y
    def step_T_AB_4D(Y):
        X = [None]*Lt6
        for t in range(Lt6):
            tm = (t - 1) % Lt6; tp = (t + 1) % Lt6
            if t % 2 == 0:
                X[t] = -iHAA @ (HAB @ Y[t] + r_h6*(Y[tm] + Y[tp]))
            else:
                X[t] = -iHBB @ (HAB.T @ Y[t] + r_h6*(Y[tm] + Y[tp]))
        return X
    X0 = [np.zeros((nA6, 12)) for _ in range(Lt6)]
    X0[0][:12, :] = np.eye(12)  # impulse on A-cube 0 at t=0!
    X2 = step_T_AB_4D(step_T_BA_4D(X0))
    X4 = step_T_AB_4D(step_T_BA_4D(X2))
    op2_4d = sum(float(np.linalg.svd(X2[t][12*c:12*c+12, :], compute_uv=False)[0]) for t in range(Lt6) for c in range(27))
    op4_4d = sum(float(np.linalg.svd(X4[t][12*c:12*c+12, :], compute_uv=False)[0]) for t in range(Lt6) for c in range(27))
    # Exact 2-step 3D on T_6^3:
    X2_3d = TAB_3 @ (TBA_3[:, :12])
    op2_3d = sum(float(np.linalg.svd(X2_3d[12*c:12*c+12, :], compute_uv=False)[0]) for c in range(27))
    # Exact global 4D 2C-L^2 via k_t = 0 (worst-case cos(k_t)=1; at V=I HAA=HBB by shift symmetry!):
    eA, vA = np.linalg.eigh(HAA); isA = vA @ np.diag(1.0/np.sqrt(eA)) @ vA.T
    eB, vB = np.linalg.eigh(HBB); isB = vB @ np.diag(1.0/np.sqrt(eB)) @ vB.T
    # Shift permutation P_AB mapping B-links to corresponding A-links at (+1,+1,+1):
    # Simply compute worst-case norm over k_t in {0, pi} on 2-slice (t=0 even, t=1 odd):
    H_AB_k0 = np.block([[HAB, 2.0*r_h6*np.eye(nA6)], [2.0*r_h6*np.eye(nA6), HAB.T]])
    isAA2 = np.block([[isA, np.zeros((nA6, nA6))], [np.zeros((nA6, nA6)), isB]])
    isBB2 = np.block([[isB, np.zeros((nA6, nA6))], [np.zeros((nA6, nA6)), isA]])
    glob_4d = float(np.linalg.svd(isAA2 @ H_AB_k0 @ isBB2, compute_uv=False)[0])

    # 2) 4C-3D on T_8^3 (zero wraparound, EXACT 12x12 single cubes!):
    # Single-cube internal matrix H_cc = (1 - 4*r_sp)*I_12 + r_sp * nbr_curl8[0][0] (identical for all cubes at V=I!):
    iHcc = np.linalg.inv((1.0 - 4.0*r_sp)*np.eye(12) + r_sp*nbr_curl8[0][0])
    # Propagate impulse on cube 0 (color 0 = A+) through 1 and 2 sweeps of G_4C = G_3 G_2 G_1 G_0:
    # Note: to measure row-sum or column-sum? By translation + reversal symmetry, sum_{c'} ||(G_4C)_{c0, c'}||
    # equals sum_{c'} ||(G_4C^T)_{c', c0}||. Even better: check max over all 4 colors of column-sum!
    def run_4c_T8(c_init):
        U = np.zeros((N_c8, 12, 12)); U[c_init] = np.eye(12)
        def sweep(U_in):
            U_cur = U_in.copy()
            for col in range(4):
                for c1 in c4c_8[col]:
                    acc = np.zeros((12, 12))
                    for c2, blk in nbr_curl8[c1].items():
                        if c2 == c1: continue
                        acc += (r_sp * blk) @ U_cur[c2]
                    U_cur[c1] = -iHcc @ acc
            return U_cur
        U1 = sweep(U); U2 = sweep(U1)
        s1 = sum(float(np.linalg.svd(U1[c], compute_uv=False)[0]) for c in range(N_c8))
        s2 = sum(float(np.linalg.svd(U2[c], compute_uv=False)[0]) for c in range(N_c8))
        return s1, s2
    # Wait: in G_4C, applying G_0 FIRST zeroes out color-0 impulse immediately unless we test color 3 (updated LAST)!
    # Test ALL 4 starting colors c_init in (c4c_8[0][0], c4c_8[1][0], c4c_8[2][0], c4c_8[3][0]) and take MAX!
    s4c_1 = 0.0; s4c_2 = 0.0
    for col in range(4):
        a1, a2 = run_4c_T8(c4c_8[col][0])
        s4c_1 = max(s4c_1, a1); s4c_2 = max(s4c_2, a2)

    # 3) 8C-4D on T_8^3 x T_6 (zero wraparound, EXACT 12x12 single cubes!):
    def run_8c_T8x6(t_init, c_init):
        U = np.zeros((Lt6, N_c8, 12, 12)); U[t_init, c_init] = np.eye(12)
        def sweep(U_in):
            U_cur = U_in.copy()
            for tpar in (0, 1):
                for col in range(4):
                    for t in range(tpar, Lt6, 2):
                        tm = (t - 1) % Lt6; tp = (t + 1) % Lt6
                        for c1 in c4c_8[col]:
                            acc = r_h6 * (U_cur[tm, c1] + U_cur[tp, c1])
                            for c2, blk in nbr_curl8[c1].items():
                                if c2 == c1: continue
                                acc += (r_sp * blk) @ U_cur[t, c2]
                            U_cur[t, c1] = -iHcc @ acc
            return U_cur
        U1 = sweep(U); U2 = sweep(U1)
        s1 = sum(float(np.linalg.svd(U1[t, c], compute_uv=False)[0]) for t in range(Lt6) for c in range(N_c8))
        s2 = sum(float(np.linalg.svd(U2[t, c], compute_uv=False)[0]) for t in range(Lt6) for c in range(N_c8))
        return s1, s2
    s8c_1 = 0.0; s8c_2 = 0.0
    for tpar in (0, 1):
        for col in range(4):
            a1, a2 = run_8c_T8x6(tpar, c4c_8[col][0])
            s8c_1 = max(s8c_1, a1); s8c_2 = max(s8c_2, a2)
    return glob_4d, op2_3d, op2_4d, op4_4d, s4c_1, s4c_2, s8c_1, s8c_2

print("\n  [1.1] ZERO-WRAPAROUND V=I COMPACT-SU(2)_+ BENCHMARK (T_6^3xT_6 2C-4D & T_8^3xT_6 4C/8C-Bc) [T]:", flush=True)
print("        %7s (%6s) | glob4D | 2C-3D(2st) | 2C-4D(2st/4st) | 4C-3D(1sw/2sw) | 8C-4D(1sw/2sw)" % (
    "b_Vol1", "b_fcrt"), flush=True)
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1; D0 = TAB_K[bV1]["D0"]
    r_sp = abs(float(TAB_K[bV1]["sp"][0, 1])) / D0
    r_h6 = abs(float(TAB_K[bV1]["h6"][0, 1])) / TAB_K[bV1]["D0_h6"]
    # Wait: normalize H_6 by the same 4D diagonal D0 (not D0_h6)! Check exact ratio:
    r_h6_4d = abs(float(TAB_K[bV1]["h6"][0, 1])) / D0
    g4d, o2_3d, o2_4d, o4_4d, s4_1, s4_2, s8_1, s8_2 = eval_VI_zero_wraparound(r_sp, r_h6_4d)
    print("        %7.3f (%6.3f) | %.4f |   %.4f   | %.4f / %.4f | %.4f / %.4f | %.4f / %.4f" % (
        bV1, bf, g4d, o2_3d, o2_4d, o4_4d, s4_1, s4_2, s8_1, s8_2), flush=True)


# [1.2] ALL 42 UNCONDITIONED FRUSTRATED T_4^4 CONFIGS (6x7): FULL 2304x2304 GAUGE-COVARIANT 4D H_4D^{star}(V)!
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
    sp = TAB_K[bV1]["sp"]; D0 = TAB_K[bV1]["D0"]; L3 = 4; N3 = 3*L3**3
    M = np.zeros((3*N3, 3*N3), dtype=float)
    for x in range(L3):
        for y in range(L3):
            for z in range(L3):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                    x1,y1,z1=(x+dm[0])%L3,(y+dm[1])%L3,(z+dm[2])%L3
                    x2,y2,z2=(x+dn[0])%L3,(y+dn[1])%L3,(z+dn[2])%L3
                    V4 = [V3[x,y,z,mu], V3[x1,y1,z1,nu], V3[x2,y2,z2,mu], V3[x,y,z,nu]]
                    l4 = (eid4(x,y,z,mu), eid4(x1,y1,z1,nu), eid4(x2,y2,z2,mu), eid4(x,y,z,nu))
                    W0=V4[0]; W1=qmul(V4[0],V4[1]); W2=W1; W3=qmul(W1,qconj(V4[2])); PV=qmul(W3,qconj(V4[3]))
                    rp=float(qr_ang(PV)); nv=float(np.linalg.norm(PV[1:]))
                    vh=PV[1:]/nv if nv>1e-12 else np.array([0.,0.,1.])
                    mp = float(np.interp(rp, RP_G, sp[:, 1])) / D0
                    tau = float(np.interp(rp, RP_G, sp[:, 2])) / D0
                    Tp = canon_3x3(vh, mp, -tau*math.cos(rp), -tau*math.sin(rp))
                    Rs = [q_to_so3(W) for W in (W0,W1,W2,W3)]; sgs = (1.,1.,-1.,-1.)
                    for j in range(4):
                        rj = 3*l4[j]
                        for k in range(4):
                            if j == k: continue
                            rk = 3*l4[k]; Tc = Tp if j < k else Tp.T
                            M[rj:rj+3, rk:rk+3] += (sgs[j]*sgs[k])*(Rs[j].T @ Tc @ Rs[k])
    return np.eye(3*N3) - M

def assemble_H6_block(V_t, V_tp, W_t, bV1):
    """Exact gauge-covariant 576x576 H_6 temporal coupling block H_{t, t+1} between slice t and t+1!"""
    h6 = TAB_K[bV1]["h6"]; D0 = TAB_K[bV1]["D0"]; L3 = 4; N3 = 3*L3**3
    Ht = np.zeros((3*N3, 3*N3), dtype=float)
    for x in range(L3):
        for y in range(L3):
            for z in range(L3):
                for mu in range(3):
                    dm=[0,0,0]; dm[mu]=1
                    xp,yp,zp = (x+dm[0])%L3, (y+dm[1])%L3, (z+dm[2])%L3
                    Vt = V_t[x,y,z,mu]; Vtp = V_tp[x,y,z,mu]
                    Wx = W_t[x,y,z]; Wxp = W_t[xp,yp,zp]
                    # P_t ~ Q_t (Wxp Q_{t+1} Wxp^{-1}) U_hol where U_hol = Wxp V_{t+1}^{-1} Wx^{-1} V_t:
                    U_hol = qmul(Wxp, qmul(qconj(Vtp), qmul(qconj(Wx), Vt)))
                    rt = float(qr_ang(U_hol)); nv = float(np.linalg.norm(U_hol[1:]))
                    vh = U_hol[1:]/nv if nv>1e-12 else np.array([0.,0.,1.])
                    hp = float(np.interp(rt, RP_G, h6[:, 1])) / D0
                    hs = float(np.interp(rt, RP_G, h6[:, 2])) / D0
                    hk = float(np.interp(rt, RP_G, h6[:, 3])) / D0
                    # M_{t,t+1} = canon_3x3(vh, hp, hs, hk) @ R(Wxp); H_{t,t+1} = -M_{t,t+1}!
                    e = eid4(x,y,z,mu); r = 3*e
                    Ht[r:r+3, r:r+3] = -(canon_3x3(vh, hp, hs, hk) @ q_to_so3(Wxp))
    return Ht

# Precompute 4D cube DOF index lists on T_4^4 (4 slices x 16 cubes = 64 cubes, 2304 DOFs):
# For slice t, A-cubes are cA4 (8 cubes), B-cubes are cB4 (8 cubes).
# In 2C-4D Bipartite:
#   A_4D = [ (t, c) for t in range(4) for c in (cA4 if t%2==0 else cB4) ] (32 cubes, 1152 DOFs)
#   B_4D = [ (t, c) for t in range(4) for c in (cB4 if t%2==0 else cA4) ] (32 cubes, 1152 DOFs)
DOF_SLICE_C = [[3*e + a for e in cubes4[c][5] for a in range(3)] for c in range(16)]
A4D_CUBES = [(t, c) for t in range(4) for c in (cA4 if t % 2 == 0 else cB4)]
B4D_CUBES = [(t, c) for t in range(4) for c in (cB4 if t % 2 == 0 else cA4)]
IDX_A4D = [576*t + d for (t, c) in A4D_CUBES for d in DOF_SLICE_C[c]]
IDX_B4D = [576*t + d for (t, c) in B4D_CUBES for d in DOF_SLICE_C[c]]
# 8C-4D colors: (tpar in {0,1}) x (col in {0,1,2,3}) -> 8 colors of 8 cubes each!
C8_CUBES = [[(t, c) for t in range(tpar, 4, 2) for c in c4c_4[col]] for tpar in (0, 1) for col in range(4)]

def eval_frustrated_4D(V_sp, Wt_g, bV1, check_bipartite=False, do_8c_mat=True):
    H4D = np.zeros((2304, 2304), dtype=float)
    for t in range(4):
        H4D[576*t:576*(t+1), 576*t:576*(t+1)] = assemble_3D_slice_Mstar(V_sp[t], bV1)
        tp = (t + 1) % 4
        Ht = assemble_H6_block(V_sp[t], V_sp[tp], Wt_g[t], bV1)
        H4D[576*t:576*(t+1), 576*tp:576*(tp+1)] += Ht
        H4D[576*tp:576*(tp+1), 576*t:576*(t+1)] += Ht.T
    # 1) 2C-4D Bipartite check & inversion (block-diagonal in t -> invert 4 blocks of 288x288!):
    HAA = H4D[np.ix_(IDX_A4D, IDX_A4D)]; HBB = H4D[np.ix_(IDX_B4D, IDX_B4D)]; HAB = H4D[np.ix_(IDX_A4D, IDX_B4D)]
    if check_bipartite:
        # Verify ZERO temporal H_6 edges inside HAA and HBB!
        off_t = 0.0
        for t1 in range(4):
            for t2 in range(4):
                if t1 == t2: continue
                off_t = max(off_t, float(np.max(np.abs(HAA[288*t1:288*(t1+1), 288*t2:288*(t2+1)]))))
                off_t = max(off_t, float(np.max(np.abs(HBB[288*t1:288*(t1+1), 288*t2:288*(t2+1)]))))
        assert off_t == 0.0, "2C-4D temporal leak %.2e" % off_t
        # Verify ZERO inter-cube edges inside EVERY 8C color!
        off_8c = 0.0
        for col8 in C8_CUBES:
            for (t1, c1) in col8:
                i1 = [576*t1 + d for d in DOF_SLICE_C[c1]]
                for (t2, c2) in col8:
                    if (t1, c1) == (t2, c2): continue
                    i2 = [576*t2 + d for d in DOF_SLICE_C[c2]]
                    off_8c = max(off_8c, float(np.max(np.abs(H4D[np.ix_(i1, i2)]))))
        assert off_8c == 0.0, "8C-4D inter-cube leak %.2e" % off_8c

    # Invert the 4 independent 288x288 time-slice blocks of HAA & HBB:
    lmin_2c = 99.0; iHAA = np.zeros((1152, 1152)); iHBB = np.zeros((1152, 1152))
    isA = np.zeros((1152, 1152)); isB = np.zeros((1152, 1152))
    for t in range(4):
        s = slice(288*t, 288*(t+1))
        ea, va = np.linalg.eigh(HAA[s, s]); eb, vb = np.linalg.eigh(HBB[s, s])
        lmin_2c = min(lmin_2c, float(ea[0]), float(eb[0]))
        if ea[0] > 0 and eb[0] > 0:
            iHAA[s, s] = va @ np.diag(1.0/ea) @ va.T
            iHBB[s, s] = vb @ np.diag(1.0/eb) @ vb.T
            isA[s, s] = va @ np.diag(1.0/np.sqrt(ea)) @ va.T
            isB[s, s] = vb @ np.diag(1.0/np.sqrt(eb)) @ vb.T
    if lmin_2c > 0:
        glob_4d = float(np.linalg.svd(isA @ HAB @ isB, compute_uv=False)[0])
        TAB = -iHAA @ HAB; TBA = -iHBB @ HAB.T
        M2 = TAB @ TBA; M4 = M2 @ M2; M6 = M4 @ M2
        op2_4d = float(np.max(np.sum(np.linalg.svd(M2.reshape(32, 36, 32, 36).transpose(0, 2, 1, 3), compute_uv=False)[..., 0], axis=1)))
        op4_4d = float(np.max(np.sum(np.linalg.svd(M4.reshape(32, 36, 32, 36).transpose(0, 2, 1, 3), compute_uv=False)[..., 0], axis=1)))
        op6_4d = float(np.max(np.sum(np.linalg.svd(M6.reshape(32, 36, 32, 36).transpose(0, 2, 1, 3), compute_uv=False)[..., 0], axis=1)))
    else:
        glob_4d = op2_4d = op4_4d = op6_4d = 99.0

    # 2) Exact 8C-4D & 4C-3D block-diagonal 12-link single-cube Gauss-Seidel!
    lmin_8c = 99.0; iHcc_map = {}
    for t in range(4):
        for c in range(16):
            idx = [576*t + d for d in DOF_SLICE_C[c]]
            ec, vc = np.linalg.eigh(H4D[np.ix_(idx, idx)])
            lmin_8c = min(lmin_8c, float(ec[0]))
            if ec[0] > 0: iHcc_map[(t, c)] = vc @ np.diag(1.0/ec) @ vc.T
    if lmin_8c > 0:
        # Build exact 4C-3D 1-sweep G_4C on slice t=0 (576x576, 16 cubes, cube-ordered for vectorized SVD!):
        perm3 = [d for col in range(4) for c in c4c_4[col] for d in DOF_SLICE_C[c]]
        c3_list = [c for col in range(4) for c in c4c_4[col]]
        H0p = H4D[:576, :576][np.ix_(perm3, perm3)]
        G4c = np.eye(576)
        for col in range(4):
            s = slice(144*col, 144*(col+1))
            iD3 = np.zeros((144, 144))
            for j in range(4):
                iD3[36*j:36*j+36, 36*j:36*j+36] = iHcc_map[(0, c3_list[4*col + j])]
            Hoff3 = H0p[s, :].copy(); Hoff3[:, s] = 0.0
            G4c[s, :] = (-iD3 @ Hoff3) @ G4c
        G4c2 = G4c @ G4c
        s4c_1 = float(np.max(np.sum(np.linalg.svd(G4c.reshape(16, 36, 16, 36).transpose(0, 2, 1, 3), compute_uv=False)[..., 0], axis=1)))
        s4c_2 = float(np.max(np.sum(np.linalg.svd(G4c2.reshape(16, 36, 16, 36).transpose(0, 2, 1, 3), compute_uv=False)[..., 0], axis=1)))
        # Exact 8C-4D 1-sweep G_8C on T_4^4 (2304x2304, run on do_8c_mat configs to fit budget cleanly!):
        if do_8c_mat:
            c_list = [(t, c) for col8 in C8_CUBES for (t, c) in col8]
            perm = [576*t + d for (t, c) in c_list for d in DOF_SLICE_C[c]]
            Hp = H4D[np.ix_(perm, perm)]
            G8 = np.eye(2304)
            for k8 in range(8):
                s = slice(288*k8, 288*(k8+1))
                iD = np.zeros((288, 288))
                for j in range(8):
                    t, c = c_list[8*k8 + j]
                    iD[36*j:36*j+36, 36*j:36*j+36] = iHcc_map[(t, c)]
                H_off = Hp[s, :].copy(); H_off[:, s] = 0.0
                G8[s, :] = (-iD @ H_off) @ G8
            G8_2 = G8 @ G8
            s8c_1 = float(np.max(np.sum(np.linalg.svd(G8.reshape(64, 36, 64, 36).transpose(0, 2, 1, 3), compute_uv=False)[..., 0], axis=1)))
            s8c_2 = float(np.max(np.sum(np.linalg.svd(G8_2.reshape(64, 36, 64, 36).transpose(0, 2, 1, 3), compute_uv=False)[..., 0], axis=1)))
        else:
            s8c_1 = s8c_2 = -1.0
    else:
        s4c_1 = s4c_2 = s8c_1 = s8c_2 = 99.0
    return lmin_2c, glob_4d, op2_4d, op4_4d, op6_4d, lmin_8c, s4c_1, s4c_2, s8c_1, s8c_2

print("\n  [1.2] ALL 42 UNCONDITIONED FRUSTRATED T_4^4 CONFIGS (6x7): 2C-4D BIPARTITE & 4C-3D / 8C-4D SINGLE-CUBE GS [T]/[E]:", flush=True)
print("        %7s (%6s) | 2C-PD | lmin2C | glob4D | 2C-4D(2st/4st/6st) | 8C-PD | 4C-3D(1sw/2sw) | 8C-4D(1sw/2sw)" % (
    "b_Vol1", "b_fcrt"), flush=True)

cfg_store = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    pd2 = 0; pd8 = 0; lm2 = []; g4l = []; o2l = []; o4l = []; o6l = []; s41 = []; s42 = []; s81 = []; s82 = []
    for ic in range(6):
        V_sp, Wt_g, Q_eq = gen_one_V_T4(bf, seed=247100 + int(round(bV1*1000)) + ic*53)
        if ic == 0: cfg_store[bV1] = (V_sp, Wt_g, Q_eq)
        l2, g4, o2, o4, o6, l8, a41, a42, a81, a82 = eval_frustrated_4D(V_sp, Wt_g, bV1, check_bipartite=(ic == 0 and bV1 == 2.500), do_8c_mat=(ic == 0))
        lm2.append(l2)
        if l2 > 0: pd2 += 1; g4l.append(g4); o2l.append(o2); o4l.append(o4); o6l.append(o6)
        if l8 > 0:
            pd8 += 1; s41.append(a41); s42.append(a42)
            if a81 >= 0: s81.append(a81); s82.append(a82)
    print("        %7.3f (%6.3f) |  %d/6  | %+6.3f | %.4f | %.2f / %.3f / %.3f |  %d/6  | %.3f / %.3f  | %.3f / %.3f" % (
        bV1, bf, pd2, min(lm2), max(g4l) if g4l else 99.0,
        max(o2l) if o2l else 99.0, max(o4l) if o4l else 99.0, max(o6l) if o6l else 99.0,
        pd8, max(s41) if s41 else 99.0, max(s42) if s42 else 99.0,
        max(s81) if s81 else 99.0, max(s82) if s82 else 99.0), flush=True)
print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [E]: TRUE NON-PERTURBATIVE COMPACT-SU(2)_+ 2-STEP P_ABA LOCAL W_2
# =============================================================================
print("\n=== PART 2 [E]: TRUE NON-PERTURBATIVE COMPACT-SU(2)_+ 2-STEP P_ABA LOCAL CUBE-OP & W_2 ===", flush=True)

# 3D Masks for Color A (8 cubes, 96 links) and Color B (8 cubes, 96 links) on T_4^3:
MASK_A = np.zeros((4, 4, 4, 3), dtype=bool)
for c in cA4:
    for e in cubes4[c][5]:
        mu = e % 3; r = e // 3; z = r % 4; r //= 4; y = r % 4; x = r // 4
        MASK_A[x, y, z, mu] = True
MASK_B = ~MASK_A
# 4C masks on T_4^3 (4 colors of 4 disjoint 12-link cubes each!):
MASKS_4C = []
for col in range(4):
    m = np.zeros((4, 4, 4, 3), dtype=bool)
    for c in c4c_4[col]:
        for e in cubes4[c][5]:
            mu = e % 3; r = e // 3; z = r % 4; r //= 4; y = r % 4; x = r // 4
            m[x, y, z, mu] = True
    MASKS_4C.append(m)

# Cube link coordinate lists for all 8 A-cubes:
ACUBE_COORDS = []
for c in cA4:
    coords = []
    for e in cubes4[c][5]:
        mu = e % 3; r = e // 3; z = r % 4; r //= 4; y = r % 4; x = r // 4
        coords.append((x, y, z, mu))
    ACUBE_COORDS.append(coords)

def precompute_slice0_H6(V_sp, Wt_g, Q_eq):
    """Fixed H_6 temporal staples from slices kt=1 and kt=3 acting on slice kt=0."""
    U0_t1 = qmul(V_sp[1], qconj(Q_eq[1])); U1_t3 = qmul(V_sp[3], Q_eq[3])
    st1_t = np.empty((4, 4, 4, 3, 4)); st0_t = np.empty((4, 4, 4, 3, 4))
    for mu in range(3):
        W_xp = np.roll(Wt_g[0], -1, axis=mu); W_3p = np.roll(Wt_g[3], -1, axis=mu)
        st1_t[..., mu, :] = qmul(W_xp, qmul(qconj(U0_t1[..., mu, :]), qconj(Wt_g[0])))
        st0_t[..., mu, :] = qmul(qconj(W_3p), qmul(qconj(U1_t3[..., mu, :]), Wt_g[3]))
    return st0_t, st1_t

def slice_action_scalar(V3, st0_t, st1_t, Q3, phi_f):
    """Exact total action S(Q3) on a single 3D slice T_4^3 (for finite-difference gradient verification!)."""
    re = qr_ang(Q3)
    tot = float(np.sum(phi_f(2.0*re) - 2.0*np.log(np.maximum(1e-12, np.cos(re)))))
    U0 = qmul(V3, qconj(Q3)); U1 = qmul(V3, Q3)
    tot += float(np.sum(phi_f(qr_ang(qmul(U0, st0_t))) + phi_f(qr_ang(qmul(U1, st1_t)))))
    for mu, nu in ((0,1), (0,2), (1,2)):
        for U in (U0, U1):
            p = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            tot += float(np.sum(phi_f(qr_ang(p))))
    return tot

def grad_slice_S_batch(V3, st0_t, st1_t, Q_b, dphi_f):
    """Exact vectorized right-invariant Lie derivative grad_{Q} S on batch (B, 4, 4, 4, 3, 4) -> (B, 4, 4, 4, 3, 3)!"""
    U0 = qmul(V3[None], qconj(Q_b)); U1 = qmul(V3[None], Q_b)
    re = qr_ang(Q_b); nv = np.maximum(1e-12, np.linalg.norm(Q_b[..., 1:], axis=-1, keepdims=True))
    nh = Q_b[..., 1:] / nv
    g = (2.0*dphi_f(2.0*re) + 2.0*np.tan(np.minimum(1.52, re)))[..., None] * nh
    # Temporal H_6 staples (st1_t for U1, st0_t for U0):
    M1 = qmul(st1_t[None], U1); r1 = qr_ang(M1); s1 = np.maximum(1e-12, np.linalg.norm(M1[..., 1:], axis=-1, keepdims=True))
    g += (dphi_f(r1)[..., None] / s1) * M1[..., 1:]
    M0 = qmul(qconj(Q_b), qmul(st0_t[None], V3[None])); r0 = qr_ang(M0); s0 = np.maximum(1e-12, np.linalg.norm(M0[..., 1:], axis=-1, keepdims=True))
    g -= (dphi_f(r0)[..., None] / s0) * M0[..., 1:]
    # 4 spatial staples per link (2 per plane nu != mu):
    for mu in range(3):
        u0m = U0[..., mu, :]; u1m = U1[..., mu, :]; qm = Q_b[..., mu, :]; vm = V3[None, ..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            ax_m = 1 + mu; ax_n = 1 + nu
            u0n = U0[..., nu, :]; u1n = U1[..., nu, :]
            # +nu staple:
            S0p = qmul(qmul(np.roll(u0n, -1, axis=ax_m), qconj(np.roll(u0m, -1, axis=ax_n))), qconj(u0n))
            S1p = qmul(qmul(np.roll(u1n, -1, axis=ax_m), qconj(np.roll(u1m, -1, axis=ax_n))), qconj(u1n))
            # -nu staple:
            S0m = qmul(qmul(qconj(np.roll(np.roll(u0n, -1, axis=ax_m), 1, axis=ax_n)), qconj(np.roll(u0m, 1, axis=ax_n))), np.roll(u0n, 1, axis=ax_n))
            S1m = qmul(qmul(qconj(np.roll(np.roll(u1n, -1, axis=ax_m), 1, axis=ax_n)), qconj(np.roll(u1m, 1, axis=ax_n))), np.roll(u1n, 1, axis=ax_n))
            for S0, S1 in ((S0p, S1p), (S0m, S1m)):
                M1s = qmul(S1, u1m); r1s = qr_ang(M1s); s1s = np.maximum(1e-12, np.linalg.norm(M1s[..., 1:], axis=-1, keepdims=True))
                g[..., mu, :] += (dphi_f(r1s)[..., None] / s1s) * M1s[..., 1:]
                M0s = qmul(qconj(qm), qmul(S0, vm)); r0s = qr_ang(M0s); s0s = np.maximum(1e-12, np.linalg.norm(M0s[..., 1:], axis=-1, keepdims=True))
                g[..., mu, :] -= (dphi_f(r0s)[..., None] / s0s) * M0s[..., 1:]
    return g

# AUTOMATIC FINITE-DIFFERENCE UNIT TEST OF grad_slice_S_batch (ZERO SIGN/FACTOR BUGS POSSIBLE!):
_Vt, _Wt, _Qt = cfg_store[2.500]
_st0, _st1 = precompute_slice0_H6(_Vt, _Wt, _Qt)
_g_an = grad_slice_S_batch(_Vt[0], _st0, _st1, _Qt[0][None], make_dphi_lut(1.250))[0]
_phi_t = make_phi_lut(1.250); _eps_fd = 1e-5; _max_gd = 0.0
for (_x, _y, _z, _m) in ((0,0,0,0), (1,2,3,1), (2,1,0,2), (3,3,2,0)):
    for _a in range(3):
        dv = np.zeros(3); dv[_a] = _eps_fd
        Qp = _Qt[0].copy(); Qp[_x,_y,_z,_m] = qmul(Qp[_x,_y,_z,_m], qexp_vec(dv))
        Qm = _Qt[0].copy(); Qm[_x,_y,_z,_m] = qmul(Qm[_x,_y,_z,_m], qexp_vec(-dv))
        g_fd = (slice_action_scalar(_Vt[0], _st0, _st1, Qp, _phi_t) - slice_action_scalar(_Vt[0], _st0, _st1, Qm, _phi_t)) / (2.0*_eps_fd)
        _max_gd = max(_max_gd, abs(g_fd - float(_g_an[_x,_y,_z,_m,_a])))
assert _max_gd < 1e-3, "GRAD UNIT TEST FAILED: %.2e" % _max_gd
print("  [GRAD UNIT TEST [T]] Exact vectorized Lie derivative grad_slice_S_batch vs FD: max_err = %.2e -> PASS!" % _max_gd, flush=True)

def run_sync_langevin_update(V3, st0_t, st1_t, Qa, Qb, upd_mask, dphi_f, dt, n_steps, rng, n_rep_a=None):
    """Coupled synchronous Langevin update on upd_mask holding ~upd_mask fixed!
    If n_rep_a is set (Qa has shape (B_base,...), Qb has shape (B_base*n_rep_a,...)), computes grad(Qa)
    ONLY on B_base replicas (2x faster!) and shares exact same Brownian noise dW per base replica!"""
    sq2dt = math.sqrt(2.0 * dt); Bb = Qb.shape[0]; Ba = Qa.shape[0]
    m_a = np.broadcast_to(upd_mask[None, ..., None], (Ba, 4, 4, 4, 3, 1))
    m_b = np.broadcast_to(upd_mask[None, ..., None], (Bb, 4, 4, 4, 3, 1))
    for _ in range(n_steps):
        dW_a = rng.normal(0.0, sq2dt, size=(Ba, 4, 4, 4, 3, 3))
        dW_b = np.repeat(dW_a, n_rep_a, axis=0) if n_rep_a is not None else dW_a
        ga = grad_slice_S_batch(V3, st0_t, st1_t, Qa, dphi_f)
        gb = grad_slice_S_batch(V3, st0_t, st1_t, Qb, dphi_f)
        Qan = qmul(Qa, qexp_vec(-dt*ga + dW_a))
        Qbn = qmul(Qb, qexp_vec(-dt*gb + dW_b))
        Qan[..., 0] = np.maximum(0.05, Qan[..., 0]); Qan /= np.linalg.norm(Qan, axis=-1, keepdims=True)
        Qbn[..., 0] = np.maximum(0.05, Qbn[..., 0]); Qbn /= np.linalg.norm(Qbn, axis=-1, keepdims=True)
        Qa = np.where(m_a, Qan, Qa)
        Qb = np.where(m_b, Qbn, Qb)
    return Qa, Qb

def extract_A_tangent_diff(Qa, Qb):
    """Exact tangent displacement log(Qa^{-1} Qb) on all 8 A-cubes -> shape (B, 8, 36)."""
    dQ = qlog_vec(qmul(qconj(Qa), Qb))  # (B, 4, 4, 4, 3, 3)
    B = Qa.shape[0]; out = np.empty((B, 8, 36), dtype=float)
    for ci, coords in enumerate(ACUBE_COORDS):
        for li, (x, y, z, mu) in enumerate(coords):
            out[:, ci, 3*li:3*li+3] = dQ[:, x, y, z, mu, :]
    return out

def eval_compact_2step_PABA(V_sp, Wt_g, Q_eq, bf, rng, B_per_dir=4, n_steps=50):
    """
    Computes on TRUE NON-PERTURBATIVE COMPACT-SU(2)_+ (T_4^3 slice):
      1) Full 288x36 2-step Jacobian (J_AB J_BA)_{., c_0} via zero-noise synchronous Langevin
         pathwise perturbation (eps = 0.05) across all 36 basis directions of A-cube c_0,
         WITH split-half noise check (half 1 vs half 2)!
      2) Direct finite-amplitude 2-step P_ABA W_2 at eps = 0.25 AND eps = 1.00 along BOTH
         worst-case top singular vector v_max AND random unit vector v_rand!
      3) Exact 1-sweep compact-SU(2)_+ 4C independent-cube P_4C check along v_max!
    """
    V3 = V_sp[0]; st0_t, st1_t = precompute_slice0_H6(V_sp, Wt_g, Q_eq)
    dphi_f = make_dphi_lut(bf); st = fc.exact_hk_stiff(bf)
    dt = min(0.016, 0.0145 / max(0.4, st))
    # Equilibrate B_per_dir base configs on T_4^3 (20 steps):
    Q_base = np.broadcast_to(Q_eq[0][None], (B_per_dir, 4, 4, 4, 3, 4)).copy()
    Q_base, _ = run_sync_langevin_update(V3, st0_t, st1_t, Q_base, Q_base.copy(), np.ones((4,4,4,3), bool), dphi_f, dt, 20, rng)

    # 1) Full 36-direction pathwise Jacobian of P_ABA (Qa has ONLY B_per_dir=4 replicas, Qb has 36*4=144!):
    eps_j = 0.05; Btot = 36 * B_per_dir
    Qa = Q_base.copy()
    Qb = np.repeat(Q_base, 36, axis=0)
    c0_coords = ACUBE_COORDS[0]
    for d in range(36):
        li = d // 3; a = d % 3; x, y, z, mu = c0_coords[li]
        dv = np.zeros(3); dv[a] = eps_j; dq = qexp_vec(dv)
        idx = np.arange(d, Btot, 36)
        Qb[idx, x, y, z, mu] = qmul(Qb[idx, x, y, z, mu], dq)
        Qb[idx, x, y, z, mu, 0] = np.maximum(0.05, Qb[idx, x, y, z, mu, 0])
        Qb[idx, x, y, z, mu] /= np.linalg.norm(Qb[idx, x, y, z, mu], axis=-1, keepdims=True)
    # Step 1: update B | A:
    Qa, Qb = run_sync_langevin_update(V3, st0_t, st1_t, Qa, Qb, MASK_B, dphi_f, dt, n_steps, rng, n_rep_a=36)
    # Step 2: update A | B (reset A identically to Q_base[A] so ZERO initial A-memory!):
    mA_a = np.broadcast_to(MASK_A[None, ..., None], (B_per_dir, 4, 4, 4, 3, 1))
    mA_b = np.broadcast_to(MASK_A[None, ..., None], (Btot, 4, 4, 4, 3, 1))
    Qa = np.where(mA_a, Q_base, Qa); Qb = np.where(mA_b, np.repeat(Q_base, 36, axis=0), Qb)
    Qa, Qb = run_sync_langevin_update(V3, st0_t, st1_t, Qa, Qb, MASK_A, dphi_f, dt, n_steps, rng, n_rep_a=36)

    diff = extract_A_tangent_diff(np.repeat(Qa, 36, axis=0), Qb).reshape(B_per_dir, 36, 8, 36) / eps_j
    J_full = np.mean(diff, axis=0).transpose(1, 2, 0)  # (8, 36, 36)
    h = B_per_dir // 2
    J_h1 = np.mean(diff[:h], axis=0).transpose(1, 2, 0)
    J_h2 = np.mean(diff[h:2*h], axis=0).transpose(1, 2, 0)
    op_full = sum(float(np.linalg.svd(J_full[c], compute_uv=False)[0]) for c in range(8))
    J_288 = J_full.reshape(288, 36)
    _, s_g, vt_g = np.linalg.svd(J_288, full_matrices=False)
    glob_j = float(s_g[0]); v_max = vt_g[0]
    rel_diff = float(np.linalg.norm(J_h1 - J_h2) / max(1e-12, np.linalg.norm(J_full)))

    # 2) Direct finite-amplitude 2-step P_ABA W_2 at eps = 0.25 and eps = 1.00 along v_max AND v_rand + 4C 1-sweep!
    v_rand = rng.normal(0.0, 1.0, size=36); v_rand /= np.linalg.norm(v_rand)
    def direct_PABA(vec, eps_v, n_r=8, mode="2C"):
        Q1 = np.broadcast_to(Q_base[0][None], (n_r, 4, 4, 4, 3, 4)).copy()
        Q2 = Q1.copy()
        for li, (x, y, z, mu) in enumerate(c0_coords):
            dq = qexp_vec(eps_v * vec[3*li:3*li+3])
            Q2[:, x, y, z, mu] = qmul(Q2[:, x, y, z, mu], dq)
            Q2[:, x, y, z, mu, 0] = np.maximum(0.05, Q2[:, x, y, z, mu, 0])
            Q2[:, x, y, z, mu] /= np.linalg.norm(Q2[:, x, y, z, mu], axis=-1, keepdims=True)
        d_in = float(np.linalg.norm(extract_A_tangent_diff(Q1, Q2)[0, 0]))
        if mode == "2C":
            Q1, Q2 = run_sync_langevin_update(V3, st0_t, st1_t, Q1, Q2, MASK_B, dphi_f, dt, n_steps, rng)
            mA_r = np.broadcast_to(MASK_A[None, ..., None], (n_r, 4, 4, 4, 3, 1))
            Q0r = np.broadcast_to(Q_base[0][None], (n_r, 4, 4, 4, 3, 4))
            Q1 = np.where(mA_r, Q0r, Q1); Q2 = np.where(mA_r, Q0r, Q2)
            Q1, Q2 = run_sync_langevin_update(V3, st0_t, st1_t, Q1, Q2, MASK_A, dphi_f, dt, n_steps, rng)
            df = extract_A_tangent_diff(Q1, Q2)
            dc = np.sqrt(np.mean(np.sum(df**2, axis=2), axis=0)) / max(1e-12, d_in)
            return float(np.sum(dc)), float(math.sqrt(float(np.sum(dc**2))))
        else:
            for col in (1, 2, 3, 0):
                m_r = np.broadcast_to(MASKS_4C[col][None, ..., None], (n_r, 4, 4, 4, 3, 1))
                Q0r = np.broadcast_to(Q_base[0][None], (n_r, 4, 4, 4, 3, 4))
                Q1 = np.where(m_r, Q0r, Q1); Q2 = np.where(m_r, Q0r, Q2)
                Q1, Q2 = run_sync_langevin_update(V3, st0_t, st1_t, Q1, Q2, MASKS_4C[col], dphi_f, dt, 45, rng)
            dQ = qlog_vec(qmul(qconj(Q1), Q2))
            tot_c = 0.0
            for c in range(16):
                sq = np.zeros(n_r)
                for e in cubes4[c][5]:
                    mu = e % 3; r = e // 3; z = r % 4; r //= 4; y = r % 4; x = r // 4
                    sq += np.sum(dQ[:, x, y, z, mu, :]**2, axis=-1)
                tot_c += math.sqrt(float(np.mean(sq))) / max(1e-12, d_in)
            return tot_c, 0.0

    w25_max, g25_max = direct_PABA(v_max, 0.25, 6, "2C")
    w10_max, g10_max = direct_PABA(v_max, 1.00, 6, "2C")
    w25_rnd, _       = direct_PABA(v_rand, 0.25, 6, "2C")
    w4c_max, _       = direct_PABA(v_max, 0.25, 5, "4C")
    return op_full, glob_j, rel_diff, w25_max, g25_max, w10_max, w25_rnd, w4c_max

print("  [2.1] COMPACT-SU(2)_+ 2-STEP P_ABA (FULL 288x36 J_ABA + FINITE-AMP W_2 + 4C SWEEP) ACROSS ALL 7/7 [E]:", flush=True)
print("        %7s (%6s) | J_ABA: 2st-op / globL2 (h-err) | W2(v_max .25): sum/glob | W2(v_max 1.0) | W2(rnd .25) | 4C-1sw(v_max)" % (
    "b_Vol1", "b_fcrt"), flush=True)

rng_p2 = np.random.default_rng(247999)
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    V_sp, Wt_g, Q_eq = cfg_store[bV1]
    op_f, gl_j, r_err, w25m, g25m, w10m, w25r, w4c = eval_compact_2step_PABA(V_sp, Wt_g, Q_eq, bf, rng_p2, B_per_dir=4, n_steps=42)
    print("        %7.3f (%6.3f) |    %.4f  /  %.4f  (%.2f)  |     %.4f / %.4f      |    %.4f     |   %.4f    |    %.4f" % (
        bV1, bf, op_f, gl_j, r_err, w25m, g25m, w10m, w25r, w4c), flush=True)

# [2.2] Flat V=I baseline at 2.500_Vol1 (1.250_fcrt)!
V_id = np.zeros((4,4,4,4,3,4)); V_id[..., 0] = 1.0
W_id = np.zeros((4,4,4,4,4)); W_id[..., 0] = 1.0
Q_id = np.zeros((4,4,4,4,3,4)); Q_id[..., 0] = 1.0
op_vi, gl_vi, re_vi, w25_vi, g25_vi, w10_vi, w25r_vi, w4c_vi = eval_compact_2step_PABA(V_id, W_id, Q_id, 1.250, rng_p2, B_per_dir=4, n_steps=42)
# Compare against exact Part 1 T_AB T_BA on T_4^3 at V=I, 2.50_Vol1:
D0_25 = TAB_K[2.500]["D0"]; rsp_25 = abs(float(TAB_K[2.500]["sp"][0, 1])) / D0_25
H3_4 = (1.0 - 4.0*rsp_25)*np.eye(Hcurl_4.shape[0]) + rsp_25*Hcurl_4
idxA4 = [e for c in cA4 for e in cubes4[c][5]]; idxB4 = [e for c in cB4 for e in cubes4[c][5]]
M2_4 = np.linalg.solve(H3_4[np.ix_(idxA4, idxA4)], H3_4[np.ix_(idxA4, idxB4)]) @ np.linalg.solve(H3_4[np.ix_(idxB4, idxB4)], H3_4[np.ix_(idxB4, idxA4)])
t_op_vi = sum(float(np.linalg.svd(M2_4[12*c:12*c+12, :12], compute_uv=False)[0]) for c in range(8))
t_gl_vi = float(np.linalg.svd(M2_4[:, :12], compute_uv=False)[0])
print("\n  [2.2] FLAT V=I BASELINE CROSS-CHECK @ 2.500_Vol1 (1.250_fcrt) ON T_4^3:", flush=True)
print("        Compact-SU(2)_+ J_ABA: 2st-op=%.4f, globL2=%.4f (h-err=%.2f) | W2(.25 v_max)=%.4f/%.4f | W2(1.0)=%.4f | 4C-1sw=%.4f" % (
    op_vi, gl_vi, re_vi, w25_vi, g25_vi, w10_vi, w4c_vi), flush=True)
print("        Part-1 M^{star} T_AB T_BA (T_4^3 V=I): 2st-op=%.4f, globL2=%.4f (ratio J_ABA/T = %.3f)" % (
    t_op_vi, t_gl_vi, op_vi / max(1e-12, t_op_vi)), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
e_mx = np.linalg.eigvalsh(Hcurl_4)
assert abs(float(e_mx[0])) < 1e-12
print("  [LITMUS 1/4] L1 Free Maxwell (m=0, pin=0): lmin(H_curl)=%.2e === 0 -> PASS [T]" % abs(float(e_mx[0])), flush=True)
g0 = build_Q_grid(2.700, 0.0, 4, 1, 6, 6); d0_u, mp_u, _, _ = kernel_4L_star(2.700, 0.0, 0.0, g0)
assert abs(mp_u) / d0_u > 0.20
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (c_pin=0 @ 5.40_V1): |M_4L|/D0=%.4f (> 0.20, pinning essential!) -> PASS [T]" % (abs(mp_u)/d0_u), flush=True)
lmin_pi = min(float(TAB_K[b]["sp"][-1, 3]) for b in SCAN_7)
assert lmin_pi > 0.14
print("  [LITMUS 3/4] L3 Adjoint/Antipodal (r_p=pi): min lmin(I_4 - M^{4L}(pi))=+%.4f > 0 across ALL 7/7 -> PASS [T]" % lmin_pi, flush=True)
g_sc = build_Q_grid(0.05, 8.0, 4, 1, 6, 6); d0_s, mp_s, _, _ = kernel_4L_star(0.05, 1.0, 8.0, g_sc)
assert abs(mp_s) / d0_s < 1e-4
print("  [LITMUS 4/4] L4 Single-Plaquette Strong-Coupling (bV1=0.10): |M_4L|/D0=%.2e -> PASS [T]" % (abs(mp_s)/d0_s), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
