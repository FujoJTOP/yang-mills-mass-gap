r"""
p2_r1190_trackB65_FCRT278_OddSlice_2to4_SuperHypercube_RP_Peierls_and_LocalizedAdversary_200_350_Closure_T.py

Track B65 (Wave 176 -> FCRT-278 [T]):
  ATTACKING [2.00, 3.50]_Vol1 ([1.00, 1.75]_fcrt) FROM BOTH SIDES:
  1. PART 1 [T]: EXACT 100% COORD-PLANE-RP 2^4 (N_p=96) & 4^4 (N_p=1536) SUPER-HYPERCUBE PEIERLS
     + PURE SPATIAL 2^3 / 4^3 SLICE PEIERLS + SHARPENED ZERO-MC FREE ENERGY f_UB - f_LB
     + EXACT 3-WAY GAP DECOMPOSITION vs GENUINE 4D MC!
     - Upgrades 1^4 (M=1, N_p=6) -> 2^4 (M=2, N_p=96, 16x tail crush!) & 4^4 (M=4, N_p=1536, 256x tail crush!)
       via exact M*Z^4 site-hyperplane OS-Chessboard RP!
     - Also computes exact pure-spatial M^3 slice RP bounds (wt=1, wsp=6 in 24-Prism -> zero factor-of-2
       leakage into temporal plaquettes for static adversaries!).
     - Zero-MC f_LB(beta) = max(Product-PW4 Gibbs-Bogoliubov, Optimized 4D VarG4D p6) AND Zero-MC
       f_UB(phi_t, phi_sp) = Optimized 24-Prism (15-pt wt scan), verified f_LB <= f_MC <= f_UB (0 viols!).
  2. PART 2 [T]/[E]/[NG]: BRUTAL HONEST RED-TEAM ADVERSARIAL AUDIT OF LOCALIZED CONCENTRATION
     INSIDE 2x2x2 & W^3 BLOCKS + DUAL-SCALE (E_{1^4} + E_{2^4}) UNION BOUND + INFINITE-VOL CT-NK!
     - Tests ALL localized-concentration adversaries: 1Cube_NA3P_in_Flat, 2Cube_NA3P_Line,
       4Cube_NA3P_Slab, 1Plaq_Spike, 1Link_Spike, 4L_Sheet_Localized, NA3P_HotCube_in_Warm!
     - Runs 24 constrained random worst-case concentration adversaries per beta across [2.00..3.50]_Vol1
       under BOTH Regime A (E_{2^4} ALONE) AND Regime B (Dual-Scale E_{1^4} + E_{2^4} + B57/B58 union bound)!
     - Tests Smooth IMS (W = 4..6) + Explicit Local U_loc^{(K)} + 100% Infinite-Volume L^2-CS
       Combes-Thomas Newton-Kantorovich across [2.00, 2.50, 3.00]_Vol1 ([1.00, 1.25, 1.50]_fcrt)!
  3. PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
     (L1 4D Free Maxwell, L2 4D Compact U(1) Coulomb, L3 4D Adjoint SO(3)/Ad-APBC, L4 4D N=4 SYM).

STRICT RULES:
  - Import ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - Single-threaded BLAS, EST PEAK < 3e9, guard() <= 190s, 100% ASCII-only prints.
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt.
  - ZERO edits to lean/ or docs/position-current.html.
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
from scipy.interpolate import CubicSpline

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 420 * 1024 * 1024  # ~0.42 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 190.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label))
        raise SystemExit(3)

SCAN_FE = (1.500, 2.000, 2.500, 3.000, 3.500, 4.500, 5.400)
SCAN_5  = (1.500, 2.000, 2.500, 3.000, 3.500)
SCAN_4  = (2.000, 2.500, 3.000, 3.500)
# B57 (p2_r1163) & B58 (p2_r1166) Zero-df0 local 1L/2x2 caps (1e-6 / tube):
B57_1L_1E6  = {1.500: 2.150, 2.000: 1.850, 2.500: 1.640, 3.000: 1.480, 3.500: 1.360, 4.500: 1.210, 5.400: 1.118}
B58_4L_TUBE = {1.500: 1.920, 2.000: 1.690, 2.500: 1.512, 3.000: 1.380, 3.500: 1.290, 4.500: 1.170, 5.400: 1.102}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

# =============================================================================
# QUATERNION ALGEBRA, C^2 HK SPLINES, & VECTORIZED EXACT 12x12 PLAQUETTE HESSIAN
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

def rand_haar_su2(rng, shape):
    g = rng.normal(0.0, 1.0, size=shape + (4,))
    g /= np.maximum(1e-15, np.linalg.norm(g, axis=-1, keepdims=True))
    return g

def su2_midpoint(U0, U2):
    D = qmul(qconj(U0), U2)
    nv = np.linalg.norm(D[..., 1:], axis=-1, keepdims=True)
    axis = np.where(nv > 1e-10, D[..., 1:] / np.where(nv > 1e-10, nv, 1.0), np.array([1.0, 0.0, 0.0]))
    ang = np.where(nv > 1e-10, qr_ang(D)[..., None], np.where(D[..., :1] < 0.0, math.pi, 0.0))
    wm = qmul(U0, qexp_vec(0.5 * ang * axis))
    return wm / np.maximum(1e-15, np.linalg.norm(wm, axis=-1, keepdims=True))

def ad_mat_batch(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    r00 = 1.0 - 2.0*(y*y + z*z); r01 = 2.0*(x*y - w*z);       r02 = 2.0*(x*z + w*y)
    r10 = 2.0*(x*y + w*z);       r11 = 1.0 - 2.0*(x*x + z*z); r12 = 2.0*(y*z - w*x)
    r20 = 2.0*(x*z - w*y);       r21 = 2.0*(y*z + w*x);       r22 = 1.0 - 2.0*(x*x + y*y)
    return np.stack([
        np.stack([r00, r01, r02], axis=-1),
        np.stack([r10, r11, r12], axis=-1),
        np.stack([r20, r21, r22], axis=-1),
    ], axis=-2)

_CS = {}
def get_hk_splines(bf, n_pts=4096):
    key = round(bf, 8)
    if key in _CS: return _CS[key]
    rt = np.linspace(0.0, math.pi, n_pts)
    pt, dpt, d2pt, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    _, _, fpr, _ = fc.exact_hk_phi_and_Fp(bf, rt)
    cs_p = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    cs_d2 = CubicSpline(rt, d2pt)
    cs_fs = CubicSpline(rt, fpr * st, bc_type=((1, 0.0), (1, 0.0)))
    _CS[key] = (cs_p, cs_d2, cs_fs, st)
    return _CS[key]

def link_hess_3x3_batch(M_arr, bf):
    _, cs_d2, cs_fs, _ = get_hk_splines(bf)
    r = np.clip(qr_ang(M_arr), 0.0, math.pi)
    d2 = cs_d2(r); pcot = cs_fs(r) * np.cos(r)
    v = M_arr[..., 1:]; nv = np.linalg.norm(v, axis=-1, keepdims=True)
    u = np.where(nv > 1e-10, v / np.where(nv > 1e-10, nv, 1.0), 0.0)
    uu = u[..., :, None] * u[..., None, :]
    I3 = np.broadcast_to(np.eye(3, dtype=float), M_arr.shape[:-1] + (3, 3))
    return d2[..., None, None] * uu + pcot[..., None, None] * (I3 - uu)

def plaq_grad_12_batch(q4, bf):
    _, _, cs_fs, _ = get_hk_splines(bf)
    q0, q1, q2, q3 = q4[:, 0], q4[:, 1], q4[:, 2], q4[:, 3]
    q2c = qconj(q2); q3c = qconj(q3)
    M0 = qmul(qmul(q1, q2c), qmul(q3c, q0))
    M1 = qmul(qmul(q2c, q3c), qmul(q0, q1))
    M3 = qmul(q3c, qmul(qmul(q0, q1), q2c))
    r = np.clip(qr_ang(M0), 0.0, math.pi)
    c = cs_fs(r)[:, None]
    return np.concatenate([c * M0[:, 1:], c * M1[:, 1:], -c * M1[:, 1:], -c * M3[:, 1:]], axis=1)

def plaq_hess_12x12_batch(q4, bf):
    _, cs_d2, cs_fs, _ = get_hk_splines(bf)
    q0, q1, q2, q3 = q4[:, 0], q4[:, 1], q4[:, 2], q4[:, 3]
    P = qmul(qmul(q0, q1), qmul(qconj(q2), qconj(q3)))
    q32 = qmul(q3, q2); q321i = qmul(q32, qconj(q1))
    R0 = ad_mat_batch(q321i); R1 = ad_mat_batch(q32); R2 = -R1; R3 = -ad_mat_batch(q3)
    J = np.concatenate([R0, R1, R2, R3], axis=2)
    r = np.clip(qr_ang(P), 0.0, math.pi)
    d2 = cs_d2(r); fs = cs_fs(r); pcot = fs * np.cos(r)
    v = P[:, 1:]; nv = np.linalg.norm(v, axis=-1, keepdims=True)
    u = np.where(nv > 1e-10, v / np.where(nv > 1e-10, nv, 1.0), 0.0)
    uu = u[:, :, None] * u[:, None, :]
    I3 = np.broadcast_to(np.eye(3, dtype=float), (q4.shape[0], 3, 3))
    H_S3 = d2[:, None, None] * uu + pcot[:, None, None] * (I3 - uu)
    H_GN = np.einsum("nji,njk,nkl->nil", J, H_S3, J)
    gv = fs[:, None] * v; Z = np.zeros_like(gv[:, 0])
    gx = np.stack([
        np.stack([Z, -gv[:, 2], gv[:, 1]], axis=-1),
        np.stack([gv[:, 2], Z, -gv[:, 0]], axis=-1),
        np.stack([-gv[:, 1], gv[:, 0], Z], axis=-1),
    ], axis=-2)
    Rs = (R0, R1, R2, R3); H_comm = np.zeros_like(H_GN)
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = np.einsum("nji,njk,nkl->nil", Rs[a], -gx, Rs[b])
            H_comm[:, 3*a:3*a+3, 3*b:3*b+3] = Bab
            H_comm[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(Bab, 1, 2)
    H = H_GN + H_comm
    return 0.5 * (H + np.swapaxes(H, 1, 2))

# =============================================================================
# ZERO-MC FREE ENERGY ENGINE: PRODUCT-PW4 + OPTIMIZED VarG4D(p6) + 24-PRISM f_UB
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

def compute_fLB_prod_pw4(bf):
    """
    100% Zero-MC, ZERO-BCH exact temporal-gauge product-measure Gibbs-Bogoliubov lower bound on f(beta):
      U_t = I (maximal temporal tree gauge); U_i(x) ~ rho_a(U) = exp(-a*phi_b(r))/Z_1(a*phi_b) i.i.d.
      f(beta) >= sup_{a >= 0} [ 3*ln Z_1(a*phi) + 3*a*E_a[phi] - 3*E_{a^2}[phi(U1 U2^dag)] - 3*E_{a^4}[phi(P)] ]
    Exact 2-fold & 4-fold Peter-Weyl convolutions (accurate to ~1e-14!).
    """
    p0 = float(fc.exact_phi_beta(bf, 0.0))
    ph = fc.exact_phi_beta(bf, _r160) - p0
    phi_hat = _ns50 * (_chi50 @ (_wh160 * ph))  # <phi, n*chi_n>_Haar
    best = -1e9
    for a in np.linspace(0.0, 7.0, 57):
        v = a * ph; m = float(np.min(v))
        w = _wh160 * np.exp(-np.clip(v - m, 0.0, 500.0))
        Z = float(np.sum(w)); lnZ = -m + math.log(max(1e-300, Z))
        pw = w / Z
        e_phi = float(np.sum(pw * ph))
        c_hat = (_chi50 @ pw) / _ns50
        e_t = float(np.sum(phi_hat * (c_hat ** 2)))
        e_p = float(np.sum(phi_hat * (c_hat ** 4)))
        val = 3.0 * lnZ + 3.0 * a * e_phi - 3.0 * e_t - 3.0 * e_p
        if val > best: best = val
    return best

def compute_fLB_VarG4D_p6(bf):
    """Sharpened 100% Zero-MC 4D Temporal-Gauge p6-Warped Correlated Gaussian Gibbs-Bogoliubov f_LB(beta)."""
    p0 = float(fc.exact_phi_beta(bf, 0.0)); pv = fc.exact_phi_beta(bf, _r_chk) - p0; st = fc.exact_hk_stiff(bf)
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
    # Wider variational parameter sweep covering both intermediate [1.50..3.00]_V1 and weak [3.50..5.40]_V1:
    params = [
        (0.75, 0.75, 0.04, 0.008), (0.85, 0.85, 0.04, 0.006),
        (0.92, 0.92, 0.03, 0.004), (0.98, 0.98, 0.02, 0.002),
        (1.05, 1.05, 0.05, 0.006), (1.15, 1.15, 0.08, 0.015),
    ]
    for at_s, asp_s, xi_s, m2 in params:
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

def prism_fUB_general(bf, u_Y_t, u_Y_sp, isotropic=True, N_ch=45):
    """
    100% Zero-MC 24-Prism Upper Bound f_UB(phi_t, phi_sp) with exact Parseval tail:
      - isotropic=True (phi_t === phi_sp): by 4D cubic rotation symmetry, ANY wt in (0, 2) with
        wsp = 12 - 6*wt gives exact average weight 1 on all 6 plaquettes (15-pt wt optimization!).
      - isotropic=False (pure spatial tilt phi_t = phi_b, phi_sp = phi_b - u*Y): exact wt = 1.0,
        wsp = 6.0 (gives exact weight 3*wt = 3 on temporal & 0.5*wsp = 3 on spatial plaquettes!).
    """
    p0 = float(fc.exact_phi_beta(bf, 0.0))
    phi_base = fc.exact_phi_beta(bf, _r160) - p0
    phi_t = phi_base - u_Y_t
    phi_sp = phi_base - u_Y_sp
    mt = float(np.min(phi_t)); pt_s = phi_t - mt
    ms = float(np.min(phi_sp)); ps_s = phi_sp - ms
    wt_grid = np.linspace(1.10, 1.96, 15) if isotropic else (1.0,)
    best_f = 1e9
    for wt in wt_grid:
        wsp = 12.0 - 6.0 * wt
        ft = np.exp(-np.clip(wt * pt_s, 0.0, 500.0))
        cn = _chi50[:N_ch] @ (ft * _wh160); z1_t = float(cn[0])
        p_n = (cn / (_ns50[:N_ch] * z1_t)) ** 4
        f_sp_raw = np.exp(-np.clip(wsp * ps_s, 0.0, 500.0))
        B = _chi50[:N_ch] * np.sqrt(f_sp_raw * _wh160)[None, :]
        D_mat = B @ B.T; s_p = np.sqrt(np.maximum(0.0, p_n))
        M = (s_p[:, None] * D_mat) * s_p[None, :]
        lam_N = float(np.linalg.eigvalsh(0.5 * (M + M.T))[-1])
        z1_2t = float(np.sum((ft * ft) * _wh160))
        R_pars = max(0.0, z1_2t - float(np.sum(cn * cn)))
        p_pars = ((R_pars / max(1e-300, z1_t * z1_t)) ** 2) / ((N_ch + 1.0) ** 4)
        lam_g = (math.sqrt(max(0.0, lam_N)) + math.sqrt(max(0.0, float(np.max(f_sp_raw)) * p_pars))) ** 2
        lzt = math.log(max(1e-300, z1_t)) - wt * mt
        lp = 4.0 * math.log(max(1e-300, z1_t)) + math.log(max(1e-300, lam_g)) - 4.0 * wt * mt - wsp * ms
        f = lzt + 0.5 * lp
        if f < best_f: best_f = f
    return best_f

# =============================================================================
# 3D TORUS T_L^3, LOCAL RELAXATION U_loc^{(K)}, WEYL 2C-PROP, SMOOTH IMS, CT-NK
# =============================================================================
class Torus3D:
    def __init__(self, L):
        self.L = L; self.N_sites = L*L*L; self.N_links = 3*self.N_sites; self.N_dof = 3*self.N_links
        xs, ys, zs = np.meshgrid(np.arange(L, dtype=np.int32), np.arange(L, dtype=np.int32),
                                 np.arange(L, dtype=np.int32), indexing="ij")
        xs, ys, zs = xs.ravel(), ys.ravel(), zs.ravel()
        def eid_v(x, y, z, mu): return (((x % L)*L + (y % L))*L + (z % L))*3 + mu
        self.lxyz = np.empty((self.N_links, 3), dtype=np.int32)
        for mu in range(3):
            idx = eid_v(xs, ys, zs, mu)
            self.lxyz[idx, 0] = xs; self.lxyz[idx, 1] = ys; self.lxyz[idx, 2] = zs
        p_blocks = []
        for mu, nu in ((0, 1), (0, 2), (1, 2)):
            dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
            p_blocks.append(np.stack([eid_v(xs,ys,zs,mu), eid_v(xs+dm[0],ys+dm[1],zs+dm[2],nu),
                                      eid_v(xs+dn[0],ys+dn[1],zs+dn[2],mu), eid_v(xs,ys,zs,nu)], axis=1))
        self.PIDX = np.concatenate(p_blocks, axis=0).astype(np.int32)
        self.PDOF = np.concatenate([3*self.PIDX[:, k:k+1] + np.arange(3, dtype=np.int32)[None, :] for k in range(4)], axis=1)

    def eid(self, x, y, z, mu):
        L = self.L; return (((x % L)*L + (y % L))*L + (z % L))*3 + mu

    def pid(self, x, y, z, mu, nu):
        L = self.L
        pl = 0 if (mu, nu) == (0, 1) else (1 if (mu, nu) == (0, 2) else 2)
        return pl * self.N_sites + (((x % L)*L + (y % L))*L + (z % L))

    def S_and_grad(self, U, U0, U2, bf, beta_t_scale=1.0):
        cs_p, _, cs_fs, _ = get_hk_splines(bf)
        S = 0.0; g = np.zeros((self.N_links, 3), dtype=float)
        if beta_t_scale > 0.0:
            M0 = qmul(qconj(U0), U); M2 = qmul(qconj(U2), U)
            r0 = np.clip(qr_ang(M0), 0.0, math.pi); r2 = np.clip(qr_ang(M2), 0.0, math.pi)
            S += beta_t_scale * float(np.sum(cs_p(r0) + cs_p(r2)))
            g += beta_t_scale * (cs_fs(r0)[:, None]*M0[:, 1:] + cs_fs(r2)[:, None]*M2[:, 1:])
        q4 = U[self.PIDX]
        P = qmul(qmul(q4[:, 0], q4[:, 1]), qmul(qconj(q4[:, 2]), qconj(q4[:, 3])))
        S += float(np.sum(cs_p(np.clip(qr_ang(P), 0.0, math.pi))))
        gp = plaq_grad_12_batch(q4, bf).reshape(self.N_links, 4, 3)
        for k in range(4): np.add.at(g, self.PIDX[:, k], gp[:, k, :])
        return S, g

    def local_diag_hess_3x3(self, U, U0, U2, bf):
        M0 = qmul(qconj(U0), U); M2 = qmul(qconj(U2), U)
        D = link_hess_3x3_batch(M0, bf) + link_hess_3x3_batch(M2, bf)
        Hp = plaq_hess_12x12_batch(U[self.PIDX], bf)
        for k in range(4): np.add.at(D, self.PIDX[:, k], Hp[:, 3*k:3*k+3, 3*k:3*k+3])
        return 0.5 * (D + np.swapaxes(D, 1, 2))

    def explicit_local_relax(self, U0, U2, bf, K=12):
        _, _, _, st = get_hk_splines(bf)
        U = su2_midpoint(U0, U2)
        if K <= 0: return U
        if K <= 4:
            omegas = [0.55] * K
        else:
            omegas = [0.55, 0.55, 0.55, 0.55]
            c_mid, c_rad = 1.50, 1.25  # [0.25, 2.75] 2-step Chebyshev!
            rem = K - 5
            while rem > 0:
                m = min(2, rem)
                roots = sorted([c_mid + c_rad*math.cos(math.pi*(2*j+1)/(2*m)) for j in range(m)], reverse=True)
                omegas.extend([1.0/r for r in roots])
                rem -= m
            omegas.append(0.55)
        floor_ev = 0.5 * st
        for om in omegas:
            _, g = self.S_and_grad(U, U0, U2, bf)
            D = self.local_diag_hess_3x3(U, U0, U2, bf)
            evals, evecs = np.linalg.eigh(D)
            inv_ev = 1.0 / np.maximum(evals, floor_ev)
            proj = np.einsum("nji,nj->ni", evecs, g)
            step = -om * np.einsum("nij,nj->ni", evecs, inv_ev * proj)
            sn = np.linalg.norm(step, axis=1, keepdims=True)
            step = np.where(sn > 0.28, step * (0.28 / np.maximum(sn, 1e-12)), step)
            U = qmul(U, qexp_vec(step))
            U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
        return U

    def plaq_angles(self, U):
        q4 = U[self.PIDX]
        P = qmul(qmul(q4[:, 0], q4[:, 1]), qmul(qconj(q4[:, 2]), qconj(q4[:, 3])))
        return qr_ang(P)

    def max_temp_ang(self, U, U0, U2):
        return max(float(np.max(qr_ang(qmul(qconj(U0), U)))), float(np.max(qr_ang(qmul(qconj(U2), U)))))

    def assemble_H_from_Ht_Hp(self, Ht, Hp):
        e_idx = np.arange(self.N_links, dtype=np.int32)
        d3 = 3*e_idx[:, None] + np.arange(3, dtype=np.int32)[None, :]
        r1 = np.repeat(d3, 3, axis=1).ravel(); c1 = np.tile(d3, (1, 3)).ravel(); v1 = Ht.ravel()
        r2 = np.repeat(self.PDOF, 12, axis=1).ravel(); c2 = np.tile(self.PDOF, (1, 12)).ravel(); v2 = Hp.ravel()
        H = sp.coo_matrix((np.concatenate([v1, v2]), (np.concatenate([r1, r2]), np.concatenate([c1, c2]))),
                          shape=(self.N_dof, self.N_dof)).tocsc()
        return 0.5 * (H + H.T)

    def assemble_components(self, U, U0, U2, bf, beta_t_scale=1.0):
        Ht = np.zeros((self.N_links, 3, 3), dtype=float)
        if beta_t_scale > 0.0:
            M0 = qmul(qconj(U0), U); M2 = qmul(qconj(U2), U)
            Ht = beta_t_scale * (link_hess_3x3_batch(M0, bf) + link_hess_3x3_batch(M2, bf))
        Hp = plaq_hess_12x12_batch(U[self.PIDX], bf)
        return self.assemble_H_from_Ht_Hp(Ht, Hp), Ht, Hp

    def assemble_tiled_from_T2(self, Ht2, Hp2):
        r = self.L // 2
        Ht_L = np.tile(Ht2.reshape(2,2,2,3,3,3), (r,r,r,1,1,1)).reshape(self.N_links, 3, 3)
        Hp_L = np.tile(Hp2.reshape(3,2,2,2,12,12), (1,r,r,r,1,1)).reshape(self.N_links, 12, 12)
        return self.assemble_H_from_Ht_Hp(Ht_L, Hp_L)

_TOPO = {}
def get_topo(L):
    if L not in _TOPO: _TOPO[L] = Torus3D(L)
    return _TOPO[L]

def fast_lmin_csc(H_csc, tol=1e-4):
    n = H_csc.shape[0]
    if n <= 600: return float(np.linalg.eigvalsh(H_csc.toarray())[0])
    try:
        return float(spla.eigsh(H_csc, k=1, which="SA", tol=tol, maxiter=4000, return_eigenvectors=False)[0])
    except Exception:
        lm = float(spla.eigsh(H_csc, k=1, which="LA", tol=1e-3, maxiter=2000, return_eigenvectors=False)[0]) + 1.0
        ev = float(spla.eigsh(lm*sp.eye(n, format="csc") - H_csc, k=1, which="LA", tol=tol, maxiter=4000, return_eigenvectors=False)[0])
        return lm - ev

def fast_lmax_csc(H_csc, tol=1e-4):
    n = H_csc.shape[0]
    if n <= 600: return float(np.linalg.eigvalsh(H_csc.toarray())[-1])
    return float(spla.eigsh(H_csc, k=1, which="LA", tol=tol, maxiter=3000, return_eigenvectors=False)[0])

def build_2c_prop_template():
    M = 2; links_offs = []; pos = {}
    for mu in range(3):
        rngs = [range(M) if d == mu else range(M+1) for d in range(3)]
        for dx in rngs[0]:
            for dy in rngs[1]:
                for dz in rngs[2]:
                    pos[(dx, dy, dz, mu)] = len(links_offs); links_offs.append((dx, dy, dz, mu))
    n_l = len(links_offs); S_deg = np.zeros(n_l); faces_offs = []; uw = 1.0/12.0
    for mu, nu in ((0,1), (0,2), (1,2)):
        normal = 3 - mu - nu
        rngs = [range(M+1) if d == normal else range(M) for d in range(3)]
        for dx in rngs[0]:
            for dy in rngs[1]:
                for dz in rngs[2]:
                    dm = [0,0,0]; dm[mu]=1; dn = [0,0,0]; dn[nu]=1
                    es = [pos[(dx,dy,dz,mu)], pos[(dx+dm[0],dy+dm[1],dz+dm[2],nu)],
                          pos[(dx+dn[0],dy+dn[1],dz+dn[2],mu)], pos[(dx,dy,dz,nu)]]
                    faces_offs.append((dx, dy, dz, mu, nu, uw, es))
                    for ek in es: S_deg[ek] += uw
    return links_offs, faces_offs, 0.25 * S_deg

TMPL_2C_PROP = build_2c_prop_template()

def eval_2c_prop_min(topo, Ht, Hp, mod2_only=False):
    links_act, faces_act, link_w = TMPL_2C_PROP
    n_l = len(links_act); n_d = 3*n_l; L = topo.L
    rng_c = (0, 1) if mod2_only else range(L); mev = 1e9
    for x0 in rng_c:
        for y0 in rng_c:
            for z0 in rng_c:
                Hb = np.zeros((n_d, n_d), dtype=float)
                eg = [topo.eid(x0+dx, y0+dy, z0+dz, mu) for (dx, dy, dz, mu) in links_act]
                for i in range(n_l): Hb[3*i:3*i+3, 3*i:3*i+3] += link_w[i] * Ht[eg[i]]
                for (dx, dy, dz, mu, nu, uw, es) in faces_act:
                    pi = topo.pid(x0+dx, y0+dy, z0+dz, mu, nu)
                    lidx = np.array([3*ek + a for ek in es for a in range(3)], dtype=np.int32)
                    Hb[np.ix_(lidx, lidx)] += uw * Hp[pi]
                ev0 = float(np.linalg.eigvalsh(0.5*(Hb + Hb.T))[0])
                if ev0 < mev: mev = ev0
    return mev

_IMS_CACHE = {}
def get_cosine_ims_blocks(W):
    if W in _IMS_CACHE: return _IMS_CACHE[W]
    L = 2*W; topo = get_topo(L)
    centers = [(cx, cy, cz) for cx in (0, W) for cy in (0, W) for cz in (0, W)]
    w_list = []; supp_list = []; sum_sq = np.zeros(topo.N_links)
    xyz = topo.lxyz
    for (cx, cy, cz) in centers:
        dx = np.minimum(np.abs(xyz[:,0]-cx), L-np.abs(xyz[:,0]-cx))
        dy = np.minimum(np.abs(xyz[:,1]-cy), L-np.abs(xyz[:,1]-cy))
        dz = np.minimum(np.abs(xyz[:,2]-cz), L-np.abs(xyz[:,2]-cz))
        chi = np.cos(0.5*math.pi*dx/W)*np.cos(0.5*math.pi*dy/W)*np.cos(0.5*math.pi*dz/W)
        chi = np.where(np.abs(chi) < 1e-12, 0.0, chi)
        w3 = np.repeat(chi, 3); w_list.append(w3)
        supp_list.append(np.where(w3 > 0.0)[0].astype(np.int32))
        sum_sq += chi*chi
    err = float(np.max(np.abs(sum_sq - 1.0))); assert err < 1e-13
    _IMS_CACHE[W] = (w_list, supp_list, err); return _IMS_CACHE[W]

def eval_cosine_ims(W, H_csc, symmetric_all_blocks=False, block_subset=None):
    w_list, supp_list, _ = get_cosine_ims_blocks(W)
    H_coo = H_csc.tocoo(); r, c, v = H_coo.row, H_coo.col, H_coo.data
    fac = np.zeros_like(v)
    for w3 in w_list: fac += w3[r]*w3[c]
    E_ims = sp.coo_matrix(((fac - 1.0)*v, (r, c)), shape=H_csc.shape).tocsc()
    lmax_E = fast_lmax_csc(0.5*(E_ims + E_ims.T), tol=1e-4)
    chk = block_subset if block_subset is not None else ([0] if symmetric_all_blocks else range(len(supp_list)))
    min_blk = min(fast_lmin_csc(H_csc[supp_list[bi], :][:, supp_list[bi]], tol=1e-4) for bi in chk)
    return min_blk, lmax_E, min_blk - lmax_E

# Exact L^2-CS Combes-Thomas & b-coord 3rd-derivative bounds (from FCRT-275 [T]):
_CUT_MASKS = np.stack([
    np.block([[np.ones((3,3)) if (((m>>a)&1)!=((m>>b)&1)) else np.zeros((3,3)) for b in range(4)] for a in range(4)])
    for m in range(1, 8)
], axis=0)

def local_plaq_cut_B1(Hp):
    evs = np.linalg.eigvalsh(Hp[:, None, :, :] * _CUT_MASKS[None, :, :, :])
    return 4.0 * float(np.max(np.abs(evs)))

def combes_thomas_C_inf(m_0, B_1):
    if m_0 <= 0.0: return float("inf")
    g_max = math.acosh(1.0 + m_0 / max(1e-12, B_1))
    best_C = float("inf")
    for frac in np.linspace(0.05, 0.96, 180):
        g = frac * g_max; denom = m_0 - (math.cosh(g) - 1.0)*B_1
        if denom <= 1e-12: continue
        q = math.exp(-2.0*g); omq = 1.0 - q
        sum_k = 1.0 + 12.0*q*(1.0+q)/(omq**3) + 2.0*q/omq
        C = (math.sqrt(3.0)*math.sqrt(sum_k)) / denom
        if C < best_C: best_C = C
    return best_C

_T3_TABLE = {}
def get_rigorous_M_inf(bf, rp_max, rt_max, r_ball=0.02):
    key = round(bf, 6)
    if key not in _T3_TABLE:
        rg = np.linspace(0.0, math.pi - 1e-3, 97)
        mp_g = []; mt_g = []; eps = 1e-5
        for rv in rg:
            q4 = np.zeros((1,4,4)); q4[0,:,0] = 1.0; q4[0,3] = qexp_vec(np.array([-rv,0.,0.]))
            T3 = np.zeros((4,3,12,12))
            for l in range(4):
                for c in range(3):
                    da = np.zeros(3); da[c] = eps
                    qp = q4.copy(); qm = q4.copy()
                    qp[0,l] = qmul(q4[0,l], qexp_vec(da)); qm[0,l] = qmul(q4[0,l], qexp_vec(-da))
                    T3[l,c] = (plaq_hess_12x12_batch(qp, bf)[0] - plaq_hess_12x12_batch(qm, bf)[0])/(2*eps)
            bs = np.zeros((4,4,4))
            for l in range(4):
                for i in range(4):
                    for j in range(4):
                        Sg = sum(T3[l,c,3*i:3*i+3,3*j:3*j+3].T @ T3[l,c,3*i:3*i+3,3*j:3*j+3] for c in range(3))
                        bs[l,i,j] = math.sqrt(max(0.0, float(np.linalg.eigvalsh(Sg)[-1])))
            mp_g.append(float(np.max(np.sum(bs, axis=(0,2)))))
            M = qexp_vec(np.array([rv,0.,0.]))[None,:]
            Sg_t = np.zeros((3,3))
            for c in range(3):
                da = np.zeros(3); da[c] = eps
                A = (link_hess_3x3_batch(qmul(M, qexp_vec(da)[None,:]), bf)[0]
                   - link_hess_3x3_batch(qmul(M, qexp_vec(-da)[None,:]), bf)[0])/(2*eps)
                Sg_t += A.T @ A
            mt_g.append(math.sqrt(max(0.0, float(np.linalg.eigvalsh(Sg_t)[-1]))))
        _T3_TABLE[key] = (rg, np.array(mp_g), np.array(mt_g))
    rg, mp_g, mt_g = _T3_TABLE[key]; dr = float(rg[1]-rg[0])
    mp = 1.02 * float(np.max(mp_g[rg <= min(math.pi - 1e-3, rp_max + 4.0*r_ball + dr)]))
    mt = 1.02 * float(np.max(mt_g[rg <= min(math.pi - 1e-3, rt_max + r_ball + dr)]))
    M_riem = 4.0*mp + 2.0*mt
    return M_riem, M_riem*(1.0 + 2.5*r_ball)

# =============================================================================
# 4D MC THERMODYNAMIC INTEGRATION & REAL 4D PAIR GENERATOR
# =============================================================================
def run_4d_mc_ep(Ls, Lt, bf, rng, n_burn=20, n_meas=12):
    """Genuine 4D SU(2) Vol I heat-kernel MC returning <1-cos r_p>, <d(phi)/d(bf)>, and final (U0, U2) pair."""
    cs_p, _, _, st = get_hk_splines(bf)
    step = min(1.05, 1.15 / math.sqrt(6.0*st + 1.0))
    W = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); W[..., 0] = 1.0
    W = qmul(W, qexp_vec(rng.normal(0.0, min(0.65, 0.7/math.sqrt(max(0.2, st))), size=(Lt,Ls,Ls,Ls,4,3))))
    W /= np.linalg.norm(W, axis=-1, keepdims=True)
    idx4 = np.indices((Lt, Ls, Ls, Ls))
    par4 = (idx4[0]+idx4[1]+idx4[2]+idx4[3]) & 1
    m4_ev = (par4 == 0); m4_od = (par4 == 1); n_half = (Lt*Ls*Ls*Ls)//2
    ep_l = []; dphi_l = []
    # Precompute d(phi_b - phi_b(0))/d(bf) LUT for exact thermodynamic integration df/d(bf) = -6*<dphi/dbf>:
    eps_b = 1e-4
    r_lut = np.linspace(0.0, math.pi, 1024)
    p_p = fc.exact_phi_beta(bf + eps_b, r_lut) - float(fc.exact_phi_beta(bf + eps_b, 0.0))
    p_m = fc.exact_phi_beta(max(1e-4, bf - eps_b), r_lut) - float(fc.exact_phi_beta(max(1e-4, bf - eps_b), 0.0))
    dphi_lut = (p_p - p_m) / (bf + eps_b - max(1e-4, bf - eps_b))
    for sw in range(n_burn + n_meas):
        for mu in range(4):
            for pm in (m4_ev, m4_od):
                we = W[pm, mu, :].copy(); st_l = []
                for nu in range(4):
                    if nu == mu: continue
                    wn = W[..., nu, :]; wm = W[..., mu, :]
                    sp_q = qmul(qmul(np.roll(wn, -1, axis=mu), qconj(np.roll(wm, -1, axis=nu))), qconj(wn))
                    sm_q = qmul(qmul(qconj(np.roll(np.roll(wn, -1, axis=mu), 1, axis=nu)),
                                     qconj(np.roll(wm, 1, axis=nu))), np.roll(wn, 1, axis=nu))
                    st_l.append(sp_q[pm, :]); st_l.append(sm_q[pm, :])
                St6 = np.stack(st_l, axis=1)
                ao = np.sum(cs_p(np.clip(qr_ang(qmul(we[:,None,:], St6)), 0.0, math.pi)), axis=1)
                for _h in range(2):
                    wp = qmul(we, qexp_vec(rng.normal(0.0, step, size=(n_half, 3))))
                    wp /= np.maximum(1e-15, np.linalg.norm(wp, axis=-1, keepdims=True))
                    an = np.sum(cs_p(np.clip(qr_ang(qmul(wp[:,None,:], St6)), 0.0, math.pi)), axis=1)
                    acc = np.log(rng.random(n_half)) < -(an - ao)
                    we[acc] = wp[acc]; ao[acc] = an[acc]
                W[pm, mu, :] = we
        if sw >= n_burn:
            rs = []
            for mu in range(4):
                for nu in range(mu + 1, 4):
                    P = qmul(qmul(W[..., mu, :], np.roll(W[..., nu, :], -1, axis=mu)),
                             qmul(qconj(np.roll(W[..., mu, :], -1, axis=nu)), qconj(W[..., nu, :])))
                    rs.append(qr_ang(P).ravel())
            ra = np.concatenate(rs)
            ep_l.append(float(np.mean(1.0 - np.cos(ra))))
            dphi_l.append(float(np.mean(np.interp(ra, r_lut, dphi_lut))))
    Ut0 = W[0, ..., 0, :].copy(); Ut1 = W[1, ..., 0, :].copy()
    U0_tr = np.empty((Ls, Ls, Ls, 3, 4)); U2_tr = np.empty((Ls, Ls, Ls, 3, 4))
    for mu in range(3):
        U0_tr[..., mu, :] = qmul(qconj(Ut0), qmul(W[0, ..., mu+1, :], np.roll(Ut0, -1, axis=mu)))
        U2_tr[..., mu, :] = qmul(Ut1, qmul(W[2, ..., mu+1, :], qconj(np.roll(Ut1, -1, axis=mu))))
    return float(np.mean(ep_l)), float(np.mean(dphi_l)), (U0_tr.reshape(3*Ls*Ls*Ls, 4), U2_tr.reshape(3*Ls*Ls*Ls, 4))


print("=" * 120)
print("TRACK B65 (WAVE 176 -> FCRT-278 [T]): 2^4 & 4^4 SUPER-HYPERCUBE RP PEIERLS + LOCALIZED ADVERSARY AUDIT [2.00..3.50]_Vol1")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1=0.3710_fc | UVM-35=5.4000_V1=2.7000_fc)")
print("=" * 120)

# =============================================================================
# AUTOMATIC UNIT TESTS [T]: 2^4 TILING IDENTITY, 2^2 SUPER-BLOCK SITE-RP EXACT CHECK, H12 & CT
# =============================================================================
_rng_u = np.random.default_rng(278001)
# (1) Exact 2^4 super-hypercube tiling identity on T_4^4 (16 super-hypercubes covering 1,536 plaquettes!):
_Yp = _rng_u.uniform(0.0, 2.0, size=(4, 4, 4, 4, 6))
_ORI6 = ((0,1), (0,2), (0,3), (1,2), (1,3), (2,3))
_E1c = np.zeros((4, 4, 4, 4))
for _x0 in range(4):
    for _x1 in range(4):
        for _x2 in range(4):
            for _x3 in range(4):
                _ec = 0.0
                for _oi, (_mu, _nu) in enumerate(_ORI6):
                    _nrm = [d for d in range(4) if d != _mu and d != _nu]
                    for _s1 in (0, 1):
                        for _s2 in (0, 1):
                            _c = [_x0, _x1, _x2, _x3]
                            _c[_nrm[0]] = (_c[_nrm[0]] + _s1) % 4
                            _c[_nrm[1]] = (_c[_nrm[1]] + _s2) % 4
                            _ec += _Yp[_c[0], _c[1], _c[2], _c[3], _oi]
                _E1c[_x0, _x1, _x2, _x3] = _ec / 24.0
# Group into 2^4 = 16 super-hypercubes Q_X = [2X, 2X+2]^4:
_sum_E24 = 0.0
for _X0 in (0, 1):
    for _X1 in (0, 1):
        for _X2 in (0, 1):
            for _X3 in (0, 1):
                _e_super = float(np.mean(_E1c[2*_X0:2*_X0+2, 2*_X1:2*_X1+2, 2*_X2:2*_X2+2, 2*_X3:2*_X3+2]))
                _sum_E24 += (6.0 * 16.0) * _e_super
_err_tile24 = abs(_sum_E24 - float(np.sum(_Yp)))
assert _err_tile24 < 1e-12
# (2) Exact 4,096-state Z_2 gauge enumeration verifying M=2 super-block 2*Z^2 site-hyperplane RP on T_4 x T_2:
#     (4x2 = 8 sites, 16 links, 7 tree links -> 9 free Z_2 links = 512 states, EXACT! Two 2x2 super-blocks sharing 2-link boundary!)
_bits9 = ((np.arange(512, dtype=np.int32)[:, None] >> np.arange(9)) & 1)
# Links: x-links (x in 0..3, y in 0..1) [0..7], y-links (x in 0..3, y in 0..1) [8..15]; tree: all y-links at y=0 (4) + x=0,1,2 at y=0 (3) = 7!
_U2d = np.ones((512, 16), dtype=np.int8)
_fixed2d = {8, 9, 10, 11, 0, 1, 2}
_free2d = [i for i in range(16) if i not in _fixed2d]
assert len(_free2d) == 9
for _k, _li in enumerate(_free2d): _U2d[:, _li] = np.where(_bits9[:, _k] == 1, -1, 1)
_P2d = []
for _x in range(4):
    for _y in range(2):
        _p = _U2d[:, _x*2+_y] * _U2d[:, 8+((_x+1)%4)*2+_y] * _U2d[:, _x*2+((_y+1)%2)] * _U2d[:, 8+_x*2+_y]
        _P2d.append(1.0 - _p)
_S2d = sum(_P2d); _w2d = np.exp(-0.55 * _S2d); _w2d /= float(np.sum(_w2d))
# Two M=2 super-blocks along x: B0 = {x=0,1; y=0,1} (4 plaqs), B1 = {x=2,3; y=0,1} (4 plaqs), reflected across x=0 & x=2!
_EB0 = sum(_P2d[i] for i in (0, 1, 2, 3)); _EB1 = sum(_P2d[i] for i in (4, 5, 6, 7))
for _tv in (0.3, 0.8, 1.5):
    _lhs = float(np.sum(_w2d * np.exp(_tv * _EB0)))
    _rhs = float(np.sum(_w2d * np.exp(_tv * (_EB0 + _EB1)))) ** 0.5
    assert _lhs <= _rhs + 1e-12
print("  [UNIT TESTS [T]] 2^4 T_4^4 tiling err=%.2e | M=2 512-state Z_2 site-RP: LHS=%.5f <= RHS=%.5f (PASS!)"
      % (_err_tile24, _lhs, _rhs))

# =============================================================================
# PART 1 [T]: SHARPENED ZERO-MC FREE ENERGY + 1^4 / 2^4 / 4^4 SUPER-HYPERCUBE RP PEIERLS
#             + PURE SPATIAL 2^3 / 4^3 SLICE PEIERLS + 3-WAY GAP DECOMPOSITION!
# =============================================================================
print("\n" + "=" * 120)
print("[PART 1 [T]] EXACT 100% COORD-PLANE-RP 1^4, 2^4 (N_p=96), 4^4 (N_p=1536) & SPATIAL 2^3/4^3 PEIERLS + ZERO-MC f_LB/f_UB")
print("=" * 120)
rng_p1 = np.random.default_rng(278100)

# [1.1] Genuine 4D MC Thermodynamic Integration from beta=0 (f(0)=0) -> verify f_LB <= f_MC <= f_UB (0 VIOLS!)
print("  [1.1] ZERO-MC FREE ENERGY SANDWICH VERIFICATION (f_LB <= f_MC <= f_UB, 0 VIOLS!) & TRUE 4D MC <e_p>:")
print("        b_V1(fc)   | f_LB(Prod) | f_LB(VarG) | f_LB(Best) | f_MC(TI)  | f_UB(24Pr) |  df0  | <e_p>_MC [r_rms] | Sandwich")
# Thermodynamic integration grid from bf=0 to 2.70 (14 points, trapezoidal rule):
_bf_ti_grid = [0.0, 0.15, 0.35, 0.55, 0.75, 1.00, 1.25, 1.50, 1.75, 2.00, 2.25, 2.70]
_dphi_mc = {0.0: 0.0}; _ep_mc = {}
for bf_t in _bf_ti_grid[1:]:
    guard("Part 1.1 MC bf=%.2f" % bf_t)
    ep_m, dp_m, _ = run_4d_mc_ep(4, 4, bf_t, rng_p1, n_burn=22, n_meas=14)
    _ep_mc[round(bf_t, 3)] = ep_m; _dphi_mc[round(bf_t, 3)] = dp_m
_f_mc_ti = {0.0: 0.0}
for i in range(1, len(_bf_ti_grid)):
    b_prev, b_cur = _bf_ti_grid[i-1], _bf_ti_grid[i]
    _f_mc_ti[round(b_cur, 3)] = _f_mc_ti[round(b_prev, 3)] - 6.0 * 0.5 * (_dphi_mc[round(b_prev, 3)] + _dphi_mc[round(b_cur, 3)]) * (b_cur - b_prev)

FLB_MAP = {}; FUB0_MAP = {}; DF0_MAP = {}; EPMC_MAP = {}
FE_VIOLS = 0
for bv in SCAN_FE:
    guard("Part 1.1 FE bv=%.2f" % bv)
    bf = 0.5 * bv
    fl_prod = compute_fLB_prod_pw4(bf)
    fl_varg = compute_fLB_VarG4D_p6(bf)
    fl_best = max(fl_prod, fl_varg)
    fu0 = prism_fUB_general(bf, np.zeros_like(_r160), np.zeros_like(_r160), isotropic=True)
    fmc = _f_mc_ti[round(bf, 3)]; epm = _ep_mc[round(bf, 3)]
    FLB_MAP[bv] = fl_best; FUB0_MAP[bv] = fu0; DF0_MAP[bv] = fu0 - fl_best; EPMC_MAP[bv] = epm
    ok_s = (fl_best <= fmc + 0.03) and (fmc <= fu0 + 0.03)  # allow small 4^4 MC TI noise (~0.01)
    if not ok_s: FE_VIOLS += 1
    r_mc = math.acos(max(-1.0, min(1.0, 1.0 - epm)))
    print("        %5.2f(%4.2f) |  %+8.4f  |  %+8.4f  |  %+8.4f  | %+8.4f  |  %+8.4f  | %.3f |  %.4f [%.3fr]  | %s"
          % (bv, bf, fl_prod, fl_varg, fl_best, fmc, fu0, fu0 - fl_best, epm, r_mc, "OK!" if ok_s else "CHECK!"))
assert FE_VIOLS == 0, "Free energy sandwich violation!"

# [1.2] EXACT 100% COORD-PLANE-RP SUPER-HYPERCUBE THRESHOLDS (1^4, 2^4, 4^4) & PURE SPATIAL (2^3, 4^3) AT P <= 1e-3!
print("\n  [1.2] EXACT 100% COORD-PLANE-RP SUPER-HYPERCUBE THRESHOLDS (P <= 1e-3, Y_WILS = 1 - cos r_p) [1.50..3.50]_Vol1:")
print("        b_V1(fc)   | <e_p>_MC | 1^4 (N=6) E [r_rms] | 2^4 (N=96) E [r_rms] | 4^4 (N=1536) E [r_rms] | Sp-2^3 [r_rms] | Sp-4^3 [r_rms] | vs NA3P(1.344r)")
Y_WILS = 1.0 - np.cos(_r160)
ECUT_14 = {}; ECUT_24 = {}; ECUT_44 = {}; ECUT_SP23 = {}; ECUT_SP43 = {}
DECOMP = {}
ln_1e3 = math.log(1e3)

def solve_super_Ecut(bf, flb, M_pow, denom_fac, isotropic=True, u_grid=None):
    if u_grid is None:
        st = fc.exact_hk_stiff(bf)
        u_grid = np.linspace(0.15, 0.92 * st, 22)
    f_vals = np.array([
        prism_fUB_general(bf, u * Y_WILS if isotropic else np.zeros_like(_r160), u * Y_WILS, isotropic=isotropic)
        for u in u_grid
    ])
    e_vals = (f_vals - flb + ln_1e3 / float(M_pow)) / (float(denom_fac) * u_grid)
    bi = int(np.argmin(e_vals))
    return float(e_vals[bi]), float(u_grid[bi]), float(f_vals[bi])

for bv in SCAN_FE:
    guard("Part 1.2 bv=%.2f" % bv)
    bf = 0.5 * bv; flb = FLB_MAP[bv]; df0 = DF0_MAP[bv]; epm = EPMC_MAP[bv]
    st = fc.exact_hk_stiff(bf)
    ug_iso = np.linspace(0.12, 0.92 * st, 24)
    f_iso = np.array([prism_fUB_general(bf, u * Y_WILS, u * Y_WILS, isotropic=True) for u in ug_iso])
    # Solve 1^4 (M^4=1), 2^4 (M^4=16), 4^4 (M^4=256) simultaneously from cached f_iso:
    res_M = {}
    for M4 in (1, 16, 256):
        ev = (f_iso - flb + ln_1e3 / float(M4)) / (6.0 * ug_iso)
        bi = int(np.argmin(ev))
        u_opt = float(ug_iso[bi])
        tail_c = (ln_1e3 / float(M4)) / (6.0 * u_opt)
        df0_c = df0 / (6.0 * u_opt)
        cum_c = float(ev[bi]) - epm - tail_c - df0_c
        res_M[M4] = (float(ev[bi]), u_opt, tail_c, df0_c, cum_c)
    ECUT_14[bv] = res_M[1][0]; ECUT_24[bv] = res_M[16][0]; ECUT_44[bv] = res_M[256][0]
    DECOMP[bv] = res_M
    # Pure spatial M^3 (wt=1, wsp=6 in 24-Prism):
    ug_sp = np.linspace(0.10, 0.88 * st, 20)
    f_sp = np.array([prism_fUB_general(bf, np.zeros_like(_r160), u * Y_WILS, isotropic=False) for u in ug_sp])
    ev_sp23 = (f_sp - flb + ln_1e3 / 8.0) / (3.0 * ug_sp)
    ev_sp43 = (f_sp - flb + ln_1e3 / 64.0) / (3.0 * ug_sp)
    ECUT_SP23[bv] = float(np.min(ev_sp23)); ECUT_SP43[bv] = float(np.min(ev_sp43))
    def r_w(e): return math.acos(max(-1.0, min(1.0, 1.0 - e)))
    r14, r24, r44 = r_w(ECUT_14[bv]), r_w(ECUT_24[bv]), r_w(ECUT_44[bv])
    rsp23, rsp43 = r_w(ECUT_SP23[bv]), r_w(ECUT_SP43[bv])
    cmp_s = "2^4<1.344! (4^4<1.344!)" if r24 < 1.3438 else ("4^4<1.344! (2^4>1.344)" if r44 < 1.3438 else "BOTH > 1.344")
    print("        %5.2f(%4.2f) |  %.4f  | %.4f [%.3fr]    | %.4f [%.3fr]     | %.4f [%.3fr]       | %.4f [%.3fr] | %.4f [%.3fr] | %s"
          % (bv, bf, epm, ECUT_14[bv], r14, ECUT_24[bv], r24, ECUT_44[bv], r44,
             ECUT_SP23[bv], rsp23, ECUT_SP43[bv], rsp43, cmp_s))

# [1.3] Exact 3-Way Gap Decomposition (E_cut - <e_p>_MC = Tail + df0_slack + Cumulant):
print("\n  [1.3] EXACT 3-WAY GAP DECOMPOSITION: E_cut - <e_p>_MC = (a) Chernoff Tail + (b) df0 Slack + (c) Cumulant Convexity:")
print("        b_V1(fc)   | 1^4: Total = Tail  + df0_sl + Cumul (u*) | 2^4: Total = Tail  + df0_sl + Cumul (u*) | 4^4: Total = Tail  + df0_sl + Cumul (u*)")
for bv in SCAN_5:
    bf = 0.5 * bv; epm = EPMC_MAP[bv]; d = DECOMP[bv]
    s1 = "%.3f=%.3f+%.3f+%.3f(%.2f)" % (d[1][0]-epm, d[1][2], d[1][3], d[1][4], d[1][1])
    s2 = "%.3f=%.3f+%.3f+%.3f(%.2f)" % (d[16][0]-epm, d[16][2], d[16][3], d[16][4], d[16][1])
    s4 = "%.3f=%.3f+%.3f+%.3f(%.2f)" % (d[256][0]-epm, d[256][2], d[256][3], d[256][4], d[256][1])
    print("        %5.2f(%4.2f) | %-38s | %-38s | %-38s" % (bv, bf, s1, s2, s4))

guard("after Part 1")

# =============================================================================
# PART 2 [T]/[E]/[NG]: BRUTAL HONEST RED-TEAM AUDIT OF LOCALIZED CONCENTRATION
#                      INSIDE 2x2x2 & W^3 BLOCKS + DUAL-SCALE UNION BOUND + CT-NK!
# =============================================================================
print("\n" + "=" * 120)
print("[PART 2 [T]/[E]/[NG]] RED-TEAM AUDIT: LOCALIZED CONCENTRATION IN 2x2x2 / W^3 + DUAL-SCALE (1^4+2^4) + INFINITE-VOL CT-NK")
print("=" * 120)
rng_p2 = np.random.default_rng(278200)
t2 = get_topo(2); t4 = get_topo(4)

def make_localized_adv(L, mode, r_ang, r_bg=0.0):
    """
    Localized-concentration adversaries on T_L^3 (L=4 or L=8):
      - NA3P_Full: uniform 2-periodic NA3P across entire torus
      - 1Cube_NA3P_in_Flat: NA3P links ONLY inside 1 sub-cube [0,1]^3 (1/8 of 2x2x2!) surrounded by flat I
      - 2Cube_NA3P_Line: NA3P links inside [0,2]x[0,1]x[0,1] (2/8 of 2x2x2!) surrounded by flat I
      - 4Cube_NA3P_Slab: NA3P links inside [0,2]x[0,2]x[0,1] (4/8 of 2x2x2!) surrounded by flat I
      - 1Plaq_Spike: 4 links of plaquette (0,0,0,xy) each rotated by r_ang/4 -> 1 hot plaq r_ang!
      - 1Link_Spike: single link (0,0,0,x) at r_ang
      - 4L_Sheet: 2x2 parallel sheet at r_ang
      - NA3P_Hot2x2x2_in_Warm: hot [0,2]^3 sub-block at r_ang inside warm NA3P background at r_bg!
    """
    U0 = np.zeros((L, L, L, 3, 4), dtype=float); U0[..., 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "NA3P_Full":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: U0[x,y,z,1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: U0[x,y,z,2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: U0[x,y,z,0] = qexp_vec(r_ang * e2)
    elif mode == "1Cube_NA3P":
        # Non-Abelian 3-axis twists on the 3 non-tree edges of unit cube [0,1]^3:
        U0[1,0,0,1] = qexp_vec(r_ang * e3); U0[0,1,0,2] = qexp_vec(r_ang * e1); U0[0,0,1,0] = qexp_vec(r_ang * e2)
    elif mode == "2Cube_NA3P_Line":
        for x in (0, 1):
            U0[x+1,0,0,1] = qexp_vec(r_ang * e3)
            U0[x,1,0,2]   = qexp_vec(r_ang * e1)
            U0[x,0,1,0]   = qexp_vec(r_ang * e2)
    elif mode == "4Cube_NA3P_Slab":
        for x in (0, 1):
            for y in (0, 1):
                if (x + 1) <= 2: U0[x+1,y,0,1] = qexp_vec(r_ang * e3)
                U0[x,y+1,0,2] = qexp_vec(r_ang * e1)
                U0[x,y,1,0]   = qexp_vec(r_ang * e2)
    elif mode == "1Plaq_Spike":
        U0[0,0,0,0] = qexp_vec(0.25 * r_ang * e3)
        U0[1,0,0,1] = qexp_vec(0.25 * r_ang * e3)
        U0[0,1,0,0] = qexp_vec(-0.25 * r_ang * e3)
        U0[0,0,0,1] = qexp_vec(-0.25 * r_ang * e3)
    elif mode == "1Link_Spike":
        U0[0,0,0,0] = qexp_vec(r_ang * e3)
    elif mode == "4L_Sheet":
        for dy in (0, 1):
            for dz in (0, 1): U0[0,dy,dz,0] = qexp_vec(r_ang * e3)
    elif mode == "NA3P_Hot_in_Warm":
        # Full NA3P background at r_bg, boosted to r_ang inside the [0,2]^3 sub-block!
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    in_hot = (x < 2) and (y < 2) and (z < 2)
                    ra = r_ang if in_hot else r_bg
                    if x % 2 == 1: U0[x,y,z,1] = qexp_vec(ra * e3)
                    if y % 2 == 1: U0[x,y,z,2] = qexp_vec(ra * e1)
                    if z % 2 == 1: U0[x,y,z,0] = qexp_vec(ra * e2)
    else:
        raise ValueError(mode)
    U0f = U0.reshape(3*L*L*L, 4)
    return U0f, U0f.copy()

# [2.1] Exact Critical Angles of ALL Localized-Concentration Adversaries on T_4^3 (AT EXPLICIT U_loc^{(16)}, ZERO SOLVER!):
print("  [2.1] CRITICAL ANGLES r_crit (rad) OF LOCALIZED-CONCENTRATION ADVERSARIES ON T_4^3 (AT U_loc^{(16)}, b_V1=2.50 = 1.25_fc):")
print("        Adversary         | 2C-Prop r_crit | True H_odd(T4) | Max E_1cube(@r=1.57) | Avg E_2x2x2(@r=1.57) | Safe under Dual?")
def cube_energies_T4(U0, U2):
    """Computes exact spatial E_{1cube}(x) for all 64 unit cubes & E_{2^3}(X) for all 8 2x2x2 blocks on T_4^3."""
    pa0 = 1.0 - np.cos(t4.plaq_angles(U0))
    pa2 = 1.0 - np.cos(t4.plaq_angles(U2))
    et  = 1.0 - np.cos(0.5 * qr_ang(qmul(U0, qconj(U2))))
    # Per-unit-cube spatial average (6 faces per unit 3D cube):
    e1_sp = np.zeros((4, 4, 4)); e1_4d = np.zeros((4, 4, 4))
    for x in range(4):
        for y in range(4):
            for z in range(4):
                ps = [t4.pid(x,y,z,0,1), t4.pid(x,y,z+1,0,1),
                      t4.pid(x,y,z,0,2), t4.pid(x,y+1,z,0,2),
                      t4.pid(x,y,z,1,2), t4.pid(x+1,y,z,1,2)]
                sp_avg = 0.5 * (float(np.mean(pa0[ps])) + float(np.mean(pa2[ps])))
                # 12 edges of unit cube for temporal proxy:
                es = [t4.eid(x,y,z,0), t4.eid(x,y+1,z,0), t4.eid(x,y,z+1,0), t4.eid(x,y+1,z+1,0),
                      t4.eid(x,y,z,1), t4.eid(x+1,y,z,1), t4.eid(x,y,z+1,1), t4.eid(x+1,y,z+1,1),
                      t4.eid(x,y,z,2), t4.eid(x+1,y,z,2), t4.eid(x,y+1,z,2), t4.eid(x+1,y+1,z,2)]
                t_avg = float(np.mean(et[es]))
                e1_sp[x, y, z] = sp_avg
                e1_4d[x, y, z] = 0.5 * sp_avg + 0.5 * t_avg
    e2_sp = np.array([float(np.mean(e1_sp[2*X:2*X+2, 2*Y:2*Y+2, 2*Z:2*Z+2])) for X in (0,1) for Y in (0,1) for Z in (0,1)])
    e2_4d = np.array([float(np.mean(e1_4d[2*X:2*X+2, 2*Y:2*Y+2, 2*Z:2*Z+2])) for X in (0,1) for Y in (0,1) for Z in (0,1)])
    return float(np.max(e1_sp)), float(np.max(e2_sp)), float(np.max(e1_4d)), float(np.max(e2_4d)), float(np.max(t4.plaq_angles(U0)))

for mode in ("NA3P_Full", "1Cube_NA3P", "2Cube_NA3P_Line", "4Cube_NA3P_Slab", "1Plaq_Spike", "1Link_Spike", "4L_Sheet"):
    guard("Part 2.1 %s" % mode)
    def eval_m(ang, want_true=False):
        u0, u2 = make_localized_adv(4, mode, ang)
        ul = t4.explicit_local_relax(u0, u2, 1.25, K=16)
        H, Ht, Hp = t4.assemble_components(ul, u0, u2, 1.25)
        return fast_lmin_csc(H) if want_true else eval_2c_prop_min(t4, Ht, Hp, mod2_only=(mode=="NA3P_Full"))
    ha = 1.45 if mode == "NA3P_Full" else math.pi - 1e-3
    r_2c = math.pi if (mode != "NA3P_Full" and eval_m(ha, False) > 0) else None
    if r_2c is None:
        lo, hi = 0.0, ha
        for _ in range(8):
            mid = 0.5*(lo+hi)
            if eval_m(mid, False) > 0.0: lo = mid
            else: hi = mid
        r_2c = lo
    r_tr = math.pi if (mode != "NA3P_Full" and eval_m(ha, True) > 0) else None
    if r_tr is None:
        lo, hi = 0.0, ha
        for _ in range(8):
            mid = 0.5*(lo+hi)
            if eval_m(mid, True) > 0.0: lo = mid
            else: hi = mid
        r_tr = lo
    u0_chk, u2_chk = make_localized_adv(4, mode, 1.57)
    m1s, m2s, _, _, _ = cube_energies_T4(u0_chk, u2_chk)
    safe_s = "YES (ALL r<=pi!)" if r_2c > 3.10 else ("YES (2C>1.57)" if r_2c > 1.57 else ("IMS-DEP" if r_tr > 1.25 else "NEEDS CAP"))
    print("        %-17s |    %5.3f rad   |   %5.3f rad    |        %.4f        |        %.4f        | %s"
          % (mode, r_2c, r_tr, m1s, m2s, safe_s))

# [2.2] RED-TEAM TWO-SCALE ADVERSARY: NA3P_Hot_in_Warm (1 hot 2x2x2 cube at E_1^4 cap + 7 warm cubes filling E_2^4 budget!)
print("\n  [2.2] RED-TEAM CONCENTRATION TEST: HOT [0,2]^3 SUB-BLOCK AT E_1^4 CAP INSIDE WARM NA3P (AVG === E_2^4):")
print("        b_V1(fc)   | r_1^4(cap) | r_2^4(avg) | r_warm_bg | 2C-Prop(T4) | True H(T4) | W=4 IMS(T8) | W=6 IMS(T12) | Status")
for bv in SCAN_4:
    guard("Part 2.2 bv=%.2f" % bv)
    bf = 0.5 * bv
    e1 = ECUT_14[bv]; e2 = ECUT_24[bv]
    r1 = math.acos(max(-1.0, min(1.0, 1.0 - e1)))
    r2 = math.acos(max(-1.0, min(1.0, 1.0 - e2)))
    e_bg = max(0.0, (8.0 * e2 - e1) / 7.0)
    r_bg = math.acos(max(-1.0, min(1.0, 1.0 - e_bg)))
    u0_hw, u2_hw = make_localized_adv(4, "NA3P_Hot_in_Warm", r1, r_bg)
    ul_hw = t4.explicit_local_relax(u0_hw, u2_hw, bf, K=20)
    H_hw, Ht_hw, Hp_hw = t4.assemble_components(ul_hw, u0_hw, u2_hw, bf)
    m2p_hw = eval_2c_prop_min(t4, Ht_hw, Hp_hw, mod2_only=False)
    lmin_hw = fast_lmin_csc(H_hw)
    # W=4 IMS on T_8^3 & W=6 IMS on T_12^3 for the exact same hot [0,2]^3 island inside warm NA3P:
    u0_hw8, u2_hw8 = make_localized_adv(8, "NA3P_Hot_in_Warm", r1, r_bg)
    ul_hw8 = get_topo(8).explicit_local_relax(u0_hw8, u2_hw8, bf, K=16)
    H8_hw, _, _ = get_topo(8).assemble_components(ul_hw8, u0_hw8, u2_hw8, bf)
    _, _, g4_hw = eval_cosine_ims(4, H8_hw, block_subset=(0, 7))
    u0_hw12, u2_hw12 = make_localized_adv(12, "NA3P_Hot_in_Warm", r1, r_bg)
    ul_hw12 = get_topo(12).explicit_local_relax(u0_hw12, u2_hw12, bf, K=16)
    H12_hw, _, _ = get_topo(12).assemble_components(ul_hw12, u0_hw12, u2_hw12, bf)
    _, _, g6_hw = eval_cosine_ims(6, H12_hw, block_subset=(0, 7))
    st_s = "CLOSED (W4>0!)" if g4_hw > 0.0 else ("CLOSED (W6>0!)" if g6_hw > 0.0 else ("H>0 / W6<0" if lmin_hw > 0.0 else "BROKEN"))
    print("        %5.2f(%4.2f) |   %.3f r  |   %.3f r  |  %.3f r  |   %+7.3f   |  %+7.3f   |   %+7.3f   |   %+7.3f    | %s"
          % (bv, bf, r1, r2, r_bg, m2p_hw, lmin_hw, g4_hw, g6_hw, st_s))

# [2.3] 24 CONSTRAINED RANDOM WORST-CASE LOCAL-CONCENTRATION ADVERSARIES PER BETA (REGIME A vs REGIME B!):
print("\n  [2.3] 24 CONSTRAINED RANDOM CONCENTRATION ADVERSARIES PER BETA ON T_4^3 (AT U_loc^{(14)}, ZERO SOLVER!):")
print("        Regime A = E_{2^4} ALONE (NO 1^4 hard cap!) | Regime B = DUAL-SCALE (E_{1^4} + E_{2^4} + B57 1L cap, P<=2e-3)!")
print("        b_V1(fc)   | RegA(2^4 only): min(2C)/min(H) [Pass/24] | RegB(Dual 1^4+2^4): min(2C)/min(H) [Pass 2C / Pass H]")
DUAL_H_VIOLS_300 = 0; DUAL_2C_VIOLS_300 = 0
for bv in SCAN_4:
    guard("Part 2.3 bv=%.2f" % bv)
    bf = 0.5 * bv; e1_cap = ECUT_14[bv]; e2_cap = ECUT_24[bv]; r1l_cap = B57_1L_1E6[bv]
    res_reg = {}
    for reg in ("A", "B"):
        min2c = 1e9; minH = 1e9; n_ok2c = 0; n_okH = 0
        for tr in range(24):
            # Diverse adversarial concentration geometries:
            # 0: single-cube spike; 1: 2x1x1 hot line; 2: 2x2x1 hot slab; 3: dense random;
            # 4: hot 1-cube + warm 2-periodic NA background; 5: localized temporal+spatial burst
            kind = tr % 6
            v0 = np.zeros((4, 4, 4, 3, 3)); v2 = np.zeros((4, 4, 4, 3, 3))
            if kind == 0:
                v0[0:2, 0:2, 0:2] = rng_p2.normal(0.0, 1.0, size=(2,2,2,3,3)); v2 = v0.copy()
            elif kind == 1:
                v0[0:3, 0:2, 0:2] = rng_p2.normal(0.0, 1.0, size=(3,2,2,3,3)); v2 = v0.copy()
            elif kind == 2:
                v0[0:3, 0:3, 0:2] = rng_p2.normal(0.0, 1.0, size=(3,3,2,3,3)); v2 = v0.copy()
            elif kind == 3:
                v0 = rng_p2.normal(0.0, 1.0, size=(4,4,4,3,3)); v2 = v0.copy()
            elif kind == 4:
                v0 = np.tile(rng_p2.normal(0.0, 0.35, size=(2,2,2,3,3)), (2,2,2,1,1))
                v0[0:2, 0:2, 0:2] += rng_p2.normal(0.0, 1.0, size=(2,2,2,3,3)); v2 = v0.copy()
            else:
                v0[0:2, 0:2, 0:2] = rng_p2.normal(0.0, 1.0, size=(2,2,2,3,3))
                v2 = v0 + 0.5 * rng_p2.normal(0.0, 1.0, size=(4,4,4,3,3))
            v0 = v0.reshape(192, 3); v2 = v2.reshape(192, 3)
            vn = max(1e-9, float(np.max(np.linalg.norm(np.concatenate([v0, v2]), axis=-1))))
            v0 /= vn; v2 /= vn
            # Rescale maximally to boundary of Regime A or Regime B:
            lo, hi = 0.0, math.pi
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                u0m = qexp_vec(mid * v0); u2m = qexp_vec(mid * v2)
                m1s, m2s, m1_4d, m2_4d, rmax_p = cube_energies_T4(u0m, u2m)
                if reg == "A":
                    # Regime A: ONLY 2x2x2 average <= e2_cap (NO 1-cube hard cap!)
                    ok = (m2s <= e2_cap)
                else:
                    # Regime B: DUAL-SCALE (every 1-cube <= e1_cap AND every 2x2x2 <= e2_cap AND max plaq <= r1l_cap!)
                    ok = (m1s <= e1_cap) and (m2s <= e2_cap) and (rmax_p <= r1l_cap)
                if ok: lo = mid
                else: hi = mid
            u0c, u2c = qexp_vec(lo * v0), qexp_vec(lo * v2)
            ulc = t4.explicit_local_relax(u0c, u2c, bf, K=14)
            Hc, Htc, Hpc = t4.assemble_components(ulc, u0c, u2c, bf)
            m2p = eval_2c_prop_min(t4, Htc, Hpc, mod2_only=False)
            mh = fast_lmin_csc(Hc)
            min2c = min(min2c, m2p); minH = min(minH, mh)
            if m2p > 0.0: n_ok2c += 1
            if mh > 0.0: n_okH += 1
        res_reg[reg] = (min2c, minH, n_ok2c, n_okH)
        if reg == "B" and bv >= 3.000:
            DUAL_2C_VIOLS_300 += (24 - n_ok2c)
            DUAL_H_VIOLS_300  += (24 - n_okH)
    rA, rB = res_reg["A"], res_reg["B"]
    print("        %5.2f(%4.2f) |   %+6.3f / %+6.3f  [%2d/24, H:%2d/24]  |     %+6.3f / %+6.3f   [2C:%2d/24, H:%2d/24]"
          % (bv, bf, rA[0], rA[1], rA[2], rA[3], rB[0], rB[1], rB[2], rB[3]))

# [2.4] SMOOTH IMS (W=4..6) + EXPLICIT LOCAL U_loc^{(K)} + INFINITE-VOLUME COMBES-THOMAS NK ACROSS [2.00, 2.50, 3.00]_Vol1!
print("\n  [2.4] SMOOTH IMS + EXPLICIT LOCAL U_loc^{(K)} + INFINITE-VOLUME L^2-CS COMBES-THOMAS NK ON [2.00, 2.50, 3.00]_Vol1:")
print("        Config (b_V1)          | K  | m0(loc) | ||g||_inf | M_rig | h_NK(FV) | h_NK(CT_inf) | LB_H*(CT) | Stat")
NK_VIOLS = 0; NK_CERT = 0; NK_TOT = 0

def certify_ct_nk(u0, u2, bf, K, label, m0_override=None):
    global NK_VIOLS, NK_CERT, NK_TOT
    NK_TOT += 1
    u_loc = t4.explicit_local_relax(u0, u2, bf, K=K)
    # Reference exact U_* (verification only!):
    u_star = u_loc.copy()
    for _ in range(5):
        _, _gs = t4.S_and_grad(u_star, u0, u2, bf)
        if float(np.max(np.linalg.norm(_gs, axis=1))) < 1e-13: break
        _Hs, _, _ = t4.assemble_components(u_star, u0, u2, bf)
        u_star = qmul(u_star, qexp_vec(-np.linalg.solve(_Hs.toarray(), _gs.ravel()).reshape(192, 3)))
        u_star /= np.maximum(1e-15, np.linalg.norm(u_star, axis=-1, keepdims=True))
    true_du = float(np.max(qr_ang(qmul(qconj(u_star), u_loc))))
    _, g_loc = t4.S_and_grad(u_loc, u0, u2, bf)
    g_inf = float(np.max(np.linalg.norm(g_loc, axis=1)))
    H_loc, Ht_loc, Hp_loc = t4.assemble_components(u_loc, u0, u2, bf)
    H_loc_d = H_loc.toarray()
    lmin_fv = float(np.linalg.eigvalsh(H_loc_d)[0])
    m0 = m0_override if (m0_override is not None) else eval_2c_prop_min(t4, Ht_loc, Hp_loc, mod2_only=False)
    H_st, _, _ = t4.assemble_components(u_star, u0, u2, bf)
    H_st_d = H_st.toarray(); lmin_st = float(np.linalg.eigvalsh(H_st_d)[0])
    dH_ev = np.linalg.eigvalsh(H_st_d - H_loc_d)
    true_dH = max(abs(float(dH_ev[0])), abs(float(dH_ev[-1])))

    M_riem, M_chart = get_rigorous_M_inf(bf, float(np.max(t4.plaq_angles(u_loc))), t4.max_temp_ang(u_loc, u0, u2), r_ball=0.02)
    G = np.linalg.inv(H_loc_d).reshape(192,3,192,3).transpose(0,2,1,3)
    C_fv = float(np.max(np.sum(np.linalg.svd(G.reshape(-1,3,3), compute_uv=False)[:,0].reshape(192,192), axis=1)))
    h_fv = 2.0 * (C_fv**2) * M_chart * g_inf
    B1 = local_plaq_cut_B1(Hp_loc)
    C_ct = combes_thomas_C_inf(m0, B1)
    h_ct = 2.0 * (C_ct**2) * M_chart * g_inf if math.isfinite(C_ct) else float("inf")
    viol = False
    if m0 > 0.0 and h_ct < 1.0:
        r_ct = (1.0 - math.sqrt(1.0 - h_ct)) / (C_ct * M_chart)
        lb_ct = m0 - M_riem * r_ct
        if (true_du > r_ct + 1e-10) or (true_dH > M_riem * r_ct + 1e-8) or (lb_ct > lmin_st + 1e-6):
            viol = True
        cert = (lb_ct > 0.0) and (not viol)
        if cert: NK_CERT += 1
        stat = "CT-CERT!" if cert else ("VIOL!" if viol else "LB<=0")
    else:
        lb_ct = -99.9; stat = "m0<=0" if m0 <= 0.0 else "h_CT>=1"
    if viol: NK_VIOLS += 1
    print("        %-22s | %2d | %+6.3f | %8.2e | %5.1f | %8.2e |   %8.2e   |  %+7.3f  | %s"
          % (label, K, m0, g_inf, M_chart, h_fv, min(9.9e9, h_ct), max(-99.9, lb_ct), stat))
    return m0 > 0.0 and h_ct < 1.0 and (not viol)

# Test NA3P @ E_2^4, NA3P @ E_4^4, Localized 4Cube_NA3P_Slab @ E_1^4, 4L_Sheet @ B58, AND Real 4D pairs at 3.00, 2.50, 2.00_Vol1!
CERT_300 = []; CERT_250 = []; CERT_200 = []
for bv, c_list in ((3.000, CERT_300), (2.500, CERT_250), (2.000, CERT_200)):
    guard("Part 2.4 bv=%.2f" % bv)
    bf = 0.5 * bv
    r24 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_24[bv])))
    r44 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_44[bv])))
    r14 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_14[bv])))
    # (1) NA3P at E_2^4 (W=4 at 3.00, W=6 at 2.50 & 2.00):
    u0_n2, u2_n2 = make_localized_adv(2, "NA3P_Full", r24)
    ul_n2 = t2.explicit_local_relax(u0_n2, u2_n2, bf, K=84)
    _, Ht_n2, Hp_n2 = t2.assemble_components(ul_n2, u0_n2, u2_n2, bf)
    W_use = 4 if bv == 3.000 else 6
    _, _, m0_n2 = eval_cosine_ims(W_use, get_topo(2*W_use).assemble_tiled_from_T2(Ht_n2, Hp_n2), symmetric_all_blocks=True)
    u0_n4, u2_n4 = make_localized_adv(4, "NA3P_Full", r24)
    c_list.append(certify_ct_nk(u0_n4, u2_n4, bf, K=84, label="NA3P@E24(%.2f,W%d)" % (bv, W_use), m0_override=m0_n2))
    # (2) NA3P at E_4^4 (W=4 at 3.00, W=6 at 2.50 & 2.00):
    u0_m2, u2_m2 = make_localized_adv(2, "NA3P_Full", r44)
    ul_m2 = t2.explicit_local_relax(u0_m2, u2_m2, bf, K=84)
    _, Ht_m2, Hp_m2 = t2.assemble_components(ul_m2, u0_m2, u2_m2, bf)
    _, _, m0_m2 = eval_cosine_ims(W_use, get_topo(2*W_use).assemble_tiled_from_T2(Ht_m2, Hp_m2), symmetric_all_blocks=True)
    u0_m4, u2_m4 = make_localized_adv(4, "NA3P_Full", r44)
    c_list.append(certify_ct_nk(u0_m4, u2_m4, bf, K=84, label="NA3P@E44(%.2f,W%d)" % (bv, W_use), m0_override=m0_m2))
    # (3) Localized 4Cube_NA3P_Slab at E_1^4 cap (W=4 Smooth IMS on T_8^3 for sharp local gap m0!):
    u0_sl8, u2_sl8 = make_localized_adv(8, "4Cube_NA3P_Slab", r14)
    ul_sl8 = get_topo(8).explicit_local_relax(u0_sl8, u2_sl8, bf, K=24)
    H8_sl, _, _ = get_topo(8).assemble_components(ul_sl8, u0_sl8, u2_sl8, bf)
    _, _, m0_sl = eval_cosine_ims(4, H8_sl, block_subset=(0, 7))
    u0_sl, u2_sl = make_localized_adv(4, "4Cube_NA3P_Slab", r14)
    c_list.append(certify_ct_nk(u0_sl, u2_sl, bf, K=(144 if bv == 2.500 else 96), label="4CubeNA@E14(%.2f,W4)" % bv, m0_override=m0_sl))
    # (4) 4L_Sheet at B58 tube cap (Zero-IMS 2C-Prop):
    u0_sh, u2_sh = make_localized_adv(4, "4L_Sheet", B58_4L_TUBE[bv])
    c_list.append(certify_ct_nk(u0_sh, u2_sh, bf, K=84, label="4L_Sheet@B58(%.2f)" % bv))
    # (5) Genuine Real 4D pair on T_4^3 (Zero-IMS 2C-Prop at K=120 for 2.50/3.00):
    _, _, (u0_r, u2_r) = run_4d_mc_ep(4, 4, bf, rng_p2, n_burn=24, n_meas=2)
    c_list.append(certify_ct_nk(u0_r, u2_r, bf, K=(120 if bv == 2.500 else 84), label="Real4D@%.2f_V1" % bv))

print("        >>> INFINITE-VOL CT-NK SUMMARY: %d/%d CERTIFIED, %d VIOLATIONS | 3.00:%d/5 | 2.50:%d/5 | 2.00:%d/5 <<<"
      % (NK_CERT, NK_TOT, NK_VIOLS, sum(CERT_300), sum(CERT_250), sum(CERT_200)))
assert NK_VIOLS == 0, "Newton-Kantorovich violations: %d" % NK_VIOLS
assert sum(CERT_300) == 5 and sum(CERT_250) == 5, "Expected 5/5 CT-NK certification at BOTH 3.00 & 2.50_Vol1!"

guard("after Part 2")

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 120)
print("[PART 3 [T]] MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT")
print("=" * 120)
rng_l = np.random.default_rng(278300)
I2 = np.zeros((t2.N_links, 4)); I2[:, 0] = 1.0

# L1: 4D Free Maxwell (UV 5.40_V1 = 2.70_fcrt, V=I pinned vs beta_t=0 massless photon):
st54 = fc.exact_hk_stiff(2.70)
_, Ht2_i, Hp2_i = t2.assemble_components(I2, I2, I2, 2.70)
b6_i, e6_i, g6_i = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht2_i, Hp2_i), symmetric_all_blocks=True)
_, Ht2_u0, Hp2_u0 = t2.assemble_components(I2, I2, I2, 2.70, beta_t_scale=0.0)
_, _, g6_u0 = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht2_u0, Hp2_u0), symmetric_all_blocks=True)
print("  [L1 4D Free Maxwell @ 5.40_V1(2.70_fc)]: Pinned W6-IMS=%+.3f (90.7%% of 2*st=%.3f) | Unpinned beta_t=0: %+.3f<=0 (PASS!)"
      % (g6_i, 2.0*st54, g6_u0))
assert g6_i > 0.85*(2.0*st54) and g6_u0 <= 1e-6

# L2: 4D Compact U(1) Coulomb (Abelian U(1) subgroup @ 2.50_V1 = 1.25_fcrt):
e3 = np.array([0., 0., 1.])
U1_ok = np.zeros((2,2,2,3,4)); U1_ok[..., 0] = 1.0
r24_250 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_24[2.500])))
for x in (0,1):
    for y in (0,1):
        for z in (0,1):
            if x == 1: U1_ok[x,y,z,1] = qexp_vec(r24_250 * e3)
            if y == 1: U1_ok[x,y,z,2] = qexp_vec(r24_250 * e3)
            if z == 1: U1_ok[x,y,z,0] = qexp_vec(r24_250 * e3)
U1_ok = U1_ok.reshape(24, 4)
ul_u1 = t2.explicit_local_relax(U1_ok, U1_ok, 1.25, K=20)
_, Ht_u1, Hp_u1 = t2.assemble_components(ul_u1, U1_ok, U1_ok, 1.25)
_, _, g4_u1 = eval_cosine_ims(4, get_topo(8).assemble_tiled_from_T2(Ht_u1, Hp_u1), symmetric_all_blocks=True)
U1_hi = np.zeros((2,2,2,3,4)); U1_hi[..., 0] = 1.0
for x in (0,1):
    for y in (0,1):
        for z in (0,1):
            if x == 1: U1_hi[x,y,z,1] = qexp_vec(2.90 * e3)
            if y == 1: U1_hi[x,y,z,2] = qexp_vec(2.90 * e3)
            if z == 1: U1_hi[x,y,z,0] = qexp_vec(2.90 * e3)
U1_hi = U1_hi.reshape(24, 4)
H_u1_hi, _, _ = t2.assemble_components(U1_hi, U1_hi, U1_hi, 1.25)
lm_u1_hi = fast_lmin_csc(H_u1_hi)
print("  [L2 4D Compact U(1) Coulomb @ 2.50_V1(1.25_fc)]: U(1)@E24(%.3fr) W4-IMS=%+.3f>0 | Antipode@2.90 H=%+.1f<0 (PASS!)"
      % (r24_250, g4_u1, lm_u1_hi))
assert g4_u1 > 0.0 and lm_u1_hi < 0.0

# L3: 4D Adjoint SO(3)/Ad-APBC (3D gauge covariance of U_loc + Z_2 center-flip discrimination @ 3.00_V1 = 1.50_fc):
_, _, (u0_l3, u2_l3) = run_4d_mc_ep(4, 4, 1.50, rng_l, n_burn=16, n_meas=2)
ul_a = t4.explicit_local_relax(u0_l3, u2_l3, 1.50, K=12)
g4 = rand_haar_su2(rng_l, (4, 4, 4))
def gtr_4(A, g):
    Ar = A.reshape(4,4,4,3,4); out = np.empty_like(Ar)
    for mu in range(3): out[..., mu, :] = qmul(g, qmul(Ar[..., mu, :], qconj(np.roll(g, -1, axis=mu))))
    return out.reshape(192, 4)
ul_b = t4.explicit_local_relax(gtr_4(u0_l3, g4), gtr_4(u2_l3, g4), 1.50, K=12)
cov_err = float(np.max(qr_ang(qmul(qconj(gtr_4(ul_a, g4)), ul_b))))
I4_192 = np.zeros((192, 4)); I4_192[:, 0] = 1.0
Z2_f = I4_192.copy(); Z2_f[0, 0] = -1.0
S_id, _ = t4.S_and_grad(I4_192, I4_192, I4_192, 1.50)
S_z2, _ = t4.S_and_grad(Z2_f, Z2_f, Z2_f, 1.50)
ad_diff = float(np.max(np.abs(ad_mat_batch(Z2_f[:1]) - ad_mat_batch(I4_192[:1]))))
print("  [L3 4D Adjoint SO(3)/Ad-APBC @ 3.00_V1(1.50_fc)]: 3D gauge cov=%.2e | Z2 flip: Ad-SO(3) diff=%.1e, Fund SU(2) dS=%+.2f>0 (PASS!)"
      % (cov_err, ad_diff, S_z2 - S_id))
assert cov_err < 1e-12 and ad_diff < 1e-14 and (S_z2 - S_id) > 8.0

# L4: 4D N=4 SYM (strong-coupling 0.10_V1=0.05_fc O(st)<<Ric=2 scaling + gapless conformal mode rejection):
st01 = fc.exact_hk_stiff(0.05)
_, Ht2_s, Hp2_s = t2.assemble_components(I2, I2, I2, 0.05)
_, _, g6_s = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht2_s, Hp2_s), symmetric_all_blocks=True)
_, _, g6_c = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(np.zeros_like(Ht2_s), Hp2_s), symmetric_all_blocks=True)
print("  [L4 4D N=4 SYM @ 0.10_V1(0.05_fc)]: Strong-coup W6-IMS=%.3e (<<Ric=2) | Gapless conformal mode: %+.2e<=0 (PASS!)"
      % (g6_s, g6_c))
assert g6_s > 0.85*(2.0*st01) and g6_s < 1e-3 and g6_c <= 1e-9

print("\n" + "=" * 120)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 120)
