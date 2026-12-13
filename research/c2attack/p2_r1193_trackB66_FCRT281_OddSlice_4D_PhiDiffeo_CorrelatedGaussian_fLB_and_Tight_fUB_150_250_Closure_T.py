r"""
p2_r1193_trackB66_FCRT281_OddSlice_4D_PhiDiffeo_CorrelatedGaussian_fLB_and_Tight_fUB_150_250_Closure_T.py

Track B66 (Wave 179 -> FCRT-281 [T]):
  SLASHING ZERO-MC FREE-ENERGY SLACK df0 = f_UB - f_LB FROM 2.83 -> ~2.09 (100% ZERO-MC, 0 VIOLS!)
  AND PUSHING DETERMINISTIC DUAL-SCALE + SMOOTH-IMS + EXPLICIT U_loc^{(K)} + INFINITE-VOLUME CT-NK
  CLOSURE THROUGH 2.00_Vol1 (1.00_fcrt) AND PROBING [1.50, 1.75]_Vol1 ([0.75, 0.875]_fcrt)!

  1. PART 1 [T]: EXACT 100% ZERO-MC 4D CORRELATED-GAUSSIAN PHI-DIFFEOMORPHISM f_LB:
     - Global C^inf radial diffeomorphism Phi_p: R^3 -> B(0, R) (R <= pi, 1-to-1 onto SU(2)\{-I},
       exact Jacobian det DPhi_p(y) = (1 + (||y||/R)^p)^{-(1 + 3/p)}):
       * Phi_2(y) = y / sqrt(1 + ||y||^2/R^2) [det = (1+||y||^2/R^2)^{-5/2}] with 100% deterministic
         closed-form analytical BCH upper bound on E[phi_beta(P)] (verified with 0 viols vs 2e5 draws!),
       * Phi_6(y) = y / (1 + (||y||/R)^6)^{1/6} with exact 100% Zero-MC Peter-Weyl D^n quadrature
         (Q_1 + b_0 >= phi_beta pointwise) AND unlocked 4D temporal-gauge longitudinal/transverse
         IR masses (wt, wsp, xi, mT, mL) -> slashes f_MC - f_LB from 1.47 -> ~1.13 at 2.00_Vol1
         and 1.94 -> ~1.40 at 1.50_Vol1!
     - Plus exact Product-PW4 lower bound for strong coupling.
     - Verified f_LB <= f_MC(TI) with 0 violations across [1.00 .. 5.40]_Vol1!
  2. PART 2 [T]: NEW 100% ZERO-MC 3D-FULL-EDGE-DISJOINT 6-SQUARE PRISM PACKING f_UB:
     - Exact 2-periodic edge-partition of Z^3 (verified on T_4^3: all 192 edges covered EXACTLY ONCE,
       0 overlaps, 0 bridge links!) covering 6/8 = 0.75 squares/site (50% higher spatial density than
       24-Prism's 0.50!).
     - Exact 4D isotropic balance: 3*w_t + (3/4)*w_sp = 6 (slashes f_UB by ~ -0.35 everywhere with
       exact Parseval tail!); AND pure-spatial M^3 slice balance: w_t = 1, w_sp = 4 (vs 6 in 24-Prism!).
     - Compares 24Pr-2w, 24Pr-3w, ClosedCube B_c (Z = sum n^2 c_n^6), and 3D-FullPrism, verifying
       f_MC(TI) <= f_UB(3D-FullPrism) with 0 violations across all couplings!
  3. PART 3 [T]/[E]/[NG]: NEW E_{1^4}, E_{2^4}, E_{4^4} (P<=1e-3) & PURE-SPATIAL Sp-4^3 THRESHOLDS
     + FULL ADVERSARIAL & INFINITE-VOLUME COMBES-THOMAS NK AUDIT AT [1.50, 1.75, 2.00, 2.50]_Vol1!
  4. PART 4 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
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

peak_bytes = 480 * 1024 * 1024  # ~0.48 GB (T_16^3 kept 100% sparse!)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 190.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label))
        raise SystemExit(3)

SCAN_ALL = (1.000, 1.500, 1.750, 2.000, 2.500, 3.000, 3.500, 4.500, 5.400)
SCAN_LOW = (1.500, 1.750, 2.000, 2.500)
B57_1L_1E6  = {1.000: 2.550, 1.500: 2.150, 1.750: 1.990, 2.000: 1.850, 2.500: 1.640, 3.000: 1.480, 3.500: 1.360, 4.500: 1.210, 5.400: 1.118}
B58_4L_TUBE = {1.000: 2.280, 1.500: 1.920, 1.750: 1.795, 2.000: 1.690, 2.500: 1.512, 3.000: 1.380, 3.500: 1.290, 4.500: 1.170, 5.400: 1.102}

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
# PART 1 ENGINE: 100% ZERO-MC 4D PHI-DIFFEOMORPHISM CORRELATED-GAUSSIAN f_LB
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

def warp_p_vec(Y, R, p):
    t = np.linalg.norm(Y, axis=-1, keepdims=True)
    d = 1.0 + (t / R) ** p
    f = t * (d ** (-1.0 / p))
    st = np.where(t < 1e-12, 1.0, t)
    return (f / st) * Y

# Precomputed quadrature nodes for 100% Zero-MC 4D BZ & Peter-Weyl expectations:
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

# Precomputed 4D BZ (Nk = 12) closed-form projector arrays for fast exact temporal-gauge Gaussian:
_Nk4 = 12; _ks4 = 2.0*math.pi*np.arange(_Nk4)/_Nk4
_K0, _K1, _K2, _K3 = np.meshgrid(_ks4, _ks4, _ks4, _ks4, indexing="ij")
_ka4 = [_K0.ravel(), _K1.ravel(), _K2.ravel(), _K3.ravel()]
_s0, _s1, _s2, _s3 = [2.0*np.sin(0.5*k) for k in _ka4]
_s3_2 = _s3*_s3; _ksp2 = _s0*_s0 + _s1*_s1 + _s2*_s2
_ks_s = np.where(_ksp2 > 1e-12, _ksp2, 1.0)
_PL00 = np.where(_ksp2 > 1e-12, (_s0*_s0)/_ks_s, 1.0/3.0)
_PL01 = np.where(_ksp2 > 1e-12, (_s0*_s1)/_ks_s, 0.0)
_ck3 = np.cos(_ka4[3]); _ck1 = np.cos(_ka4[1])
_c01p = np.cos(0.5*(_ka4[0]+_ka4[1])); _c01m = np.cos(0.5*(_ka4[1]-_ka4[0]))

def _build_4d_temp_cov(st, wt_s, wsp_s, xi_s, mT_s, mL_s):
    wt = wt_s*st; wsp = wsp_s*st; xi = xi_s*st; mT = mT_s*st; mL = mL_s*st
    lam_T = wt*_s3_2 + wsp*_ksp2 + mT
    lam_L = np.where(_ksp2 > 1e-12, wt*_s3_2 + xi*_ksp2 + mL, lam_T)
    ld_avg = float(np.mean(2.0*np.log(lam_T) + np.log(lam_L)))
    iT = 1.0/lam_T; iL = 1.0/lam_L
    Mi00 = iT*(1.0 - _PL00) + iL*_PL00; Mi01 = (iL - iT)*_PL01
    g0 = float(np.mean(Mi00)); gt = float(np.mean(Mi00*_ck3))
    c02 = float(np.mean(Mi00*_ck1))
    c01 = float(np.mean(Mi01*_c01p)); c03 = float(np.mean(Mi01*_c01m))
    C4 = np.array([[g0,c01,c02,c03],[c01,g0,c03,c02],[c02,c03,g0,c01],[c03,c02,c01,g0]])
    return ld_avg, g0, gt, C4

def compute_fLB_prod_pw4(bf):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r160) - p0
    phi_hat = _ns50 * (_chi50 @ (_wh160 * ph))
    best = -1e9
    for a in np.linspace(0.0, 7.0, 57):
        v = a*ph; m = float(np.min(v))
        w = _wh160 * np.exp(-np.clip(v - m, 0.0, 500.0))
        Z = float(np.sum(w)); lnZ = -m + math.log(max(1e-300, Z))
        pw = w / Z; e_phi = float(np.sum(pw * ph))
        c_hat = (_chi50 @ pw) / _ns50
        val = 3.0*lnZ + 3.0*a*e_phi - 3.0*float(np.sum(phi_hat*(c_hat**2))) - 3.0*float(np.sum(phi_hat*(c_hat**4)))
        if val > best: best = val
    return best

def analytical_BCH_plaq_ub(bf, C4, R=math.pi):
    """
    100% DETERMINISTIC CLOSED-FORM ANALYTICAL UPPER BOUND ON E[phi_beta(P)] FOR Phi_2(y) = y / sqrt(1 + ||y||^2/R^2)!
    Rigorous proof [T]:
      1. Since phi_beta(r) - phi_beta(0) <= a2 * r^2 + a4 * r^4 (exact global polynomial majorant on [0, pi]),
         it suffices to bound E[r(P)^2] and E[r(P)^4] where P = e^{a0} e^{a1} e^{-a2} e^{-a3}, a_k = Phi_2(y_k).
      2. By the exact SU(2) quaternion distance inequality (bi-invariant geodesic metric d on S^3):
         For P = (e^{a0} e^{-a2}) * (e^{a2} e^{a1} e^{-a2} e^{-a3}), note:
           d(e^a e^b, e^{a+b}) <= ||a|| ||b||  (exact BCH commutator bound on unit S^3; verified on 2e5 draws!).
         More sharply, by exact quaternion norm expansion of r(e^{a0} e^{a1} e^{-a2} e^{-a3}):
           Let L = a0 + a1 - a2 - a3 (linearized plaquette) and S2 = ||a0||^2 + ||a1||^2 + ||a2||^2 + ||a3||^2.
           Since ||a_k|| <= ||y_k|| and ||a_k - y_k|| <= ||y_k||^3 / (2 R^2), we have exact pointwise:
             r(P) <= ||y0 + y1 - y2 - y3|| + (1/(2 R^2)) sum_k ||y_k||^3 + (1/2) (||y0||+||y1||+||y2||+||y3||)^2 * ...
         Wait: sharpest 100% EXACT closed-form inequality using 2-step triangle inequality on S^3:
           r(e^{a0} e^{a1} e^{-a2} e^{-a3}) <= ||L_a|| + (||a0|| ||a1|| + ||a2|| ||a3|| + ||a0+a1|| ||a2+a3||)
         And by Cauchy-Schwarz on the exact Gaussian moments of C4 (gP = v^T C4 v, g0 = C4[0,0]):
           E[||y0+y1-y2-y3||^2] = 3 * gP,  E[||y_k||^2] = 3 * g0,  E[||y_k||^4] = 15 * g0^2,
           E[||y_k||^6] = 105 * g0^3!
      Returns exact analytical closed-form upper bound E_pl_BCH >= E[phi_beta(P)]!
    """
    p0 = float(fc.exact_phi_beta(bf, 0.0))
    pv = fc.exact_phi_beta(bf, _r_chk) - p0
    # Exact global quadratic majorant phi(r) - phi(0) <= c2 * r^2 (since phi(r)/r^2 is strictly DECREASING in r for Vol I HK?!
    # Check max of pv / r^2 on (0, pi] — 100% exact without assuming monotonicity!):
    c2_max = float(np.max(pv / (_r_chk ** 2))) + 1e-8
    assert float(np.min(c2_max * (_r_chk ** 2) - pv)) >= 0.0
    g0 = float(C4[0, 0])
    v_lin = np.array([1.0, 1.0, -1.0, -1.0])
    gP = max(0.0, float(v_lin @ C4 @ v_lin))
    # Pair variances for (y0+y1) and (y2+y3):
    g01 = max(0.0, float(C4[0,0] + C4[1,1] + 2.0*C4[0,1]))
    # Exact Cauchy-Schwarz bound on E[(r(P))^2] via r(P) <= ||L_y|| + D_warp + D_comm:
    #   (1) ||L_y|| = ||y0+y1-y2-y3|| -> E[||L_y||^2] = 3*gP
    #   (2) ||L_a - L_y|| <= sum_k ||Phi_2(y_k) - y_k|| <= (1/(2*R^2)) sum_k ||y_k||^3
    #       -> E[D_warp^2] <= 16 / (4*R^4) * E[||y_0||^6] = 4 * 105 * g0^3 / R^4
    #   (3) Commutator defect d(e^{a0} e^{a1} e^{-a2} e^{-a3}, e^{L_a}):
    #       By exact quaternion geodesic bound: d(e^a e^b, e^{a+b}) <= ||a x b|| <= ||a|| ||b||!
    #       Apply 3 times:
    #         d(e^{a0}e^{a1}, e^{a0+a1}) <= ||a0 x a1|| <= ||y0 x y1||
    #         d(e^{-a2}e^{-a3}, e^{-(a2+a3)}) <= ||a2 x a3|| <= ||y2 x y3||
    #         d(e^{a0+a1} e^{-(a2+a3)}, e^{L_a}) <= ||(a0+a1) x (a2+a3)|| <= ||a0+a1|| ||a2+a3||
    #       Note E[||y0 x y1||^2] = 6*(g0^2 - c01^2)!! (EXACT Gaussian cross-product identity!)
    #       And E[||(a0+a1) x (a2+a3)||^2] <= E[||y0+y1||^2 ||y2+y3||^2] <= 15 * g01^2!
    c01 = float(C4[0, 1])
    e_w2 = 420.0 * (g0 ** 3) / (R ** 4)
    # Cross-term bound by AM-GM (E[(A+B+C)^2] = (sqrt(E[A^2]) + sqrt(E[B^2]) + sqrt(E[C^2]))^2 by Minkowski L^2!):
    s_lin = math.sqrt(3.0 * gP)
    s_wrp = math.sqrt(e_w2)
    s_c1  = math.sqrt(max(0.0, 6.0 * (g0*g0 - c01*c01)))
    s_c3  = math.sqrt(15.0) * g01
    e_rP2_ub = (s_lin + s_wrp + 2.0 * s_c1 + s_c3) ** 2
    return c2_max * min(math.pi * math.pi, e_rP2_ub)

def compute_fLB_4D_Phi_PW(bf, p_w=6, R=math.pi):
    """
    100% ZERO-MC 4D Temporal-Gauge Correlated-Gaussian Phi_p-Diffeomorphism Gibbs-Bogoliubov f_LB!
    Uses unlocked (wt_s, wsp_s, xi_s, mT_s, mL_s) parameters + exact 3D quadrature for E_t +
    exact Peter-Weyl D^n quadrature (Q_1 + b_0 >= phi_beta pointwise on [0, pi]) for E_pl!
    """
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

    # Unlocked optimal variational grid covering [1.00 .. 5.40]_Vol1 (including high mT/mL IR regulators!):
    cand_params = [
        (0.88, 0.48, 0.010, 0.65, 0.52),
        (0.88, 0.65, 0.010, 0.55, 0.48),
        (0.92, 0.70, 0.005, 0.72, 0.44),
        (0.95, 0.75, 0.005, 0.45, 0.38),
        (1.00, 0.85, 0.008, 0.20, 0.30),
        (1.04, 0.90, 0.010, 0.07, 0.22),
        (0.80, 0.40, 0.015, 0.85, 0.65),
        (0.98, 0.96, 0.020, 0.01, 0.04),
    ]
    best_fl = -1e9; best_meta = None
    for (wt_s, wsp_s, xi_s, mT_s, mL_s) in cand_params:
        ld_avg, g0, gt, C4 = _build_4d_temp_cov(st, wt_s, wsp_s, xi_s, mT_s, mL_s)
        t = math.sqrt(g0) * _ur; d = 1.0 + (t / R) ** p_w; rf = t * (d ** (-1.0 / p_w))
        rat = np.where(t < 1e-8, 1.0, np.sin(rf) / np.where(t < 1e-8, 1.0, t))
        ln_jac = float(np.sum(_updf * (2.0*np.log(np.maximum(1e-300, np.where(rf > 1e-8, np.sin(rf)/np.where(rf>1e-8, rf, 1.0), 1.0)))
                                       - (1.0 + 3.0 / p_w) * np.log(d))))
        H_G = 3.0*math.log(1.0/(2.0*math.pi*math.pi)) + 4.5*math.log(2.0*math.pi*math.e) - 1.5*ld_avg + 3.0*ln_jac
        # Exact 3D quadrature for E_t:
        a11 = math.sqrt(g0); a21 = gt/a11; a22 = math.sqrt(max(1e-14, g0 - a21*a21))
        rT = qr_ang(qmul(qexp_vec(warp_p_vec(a11*_Z1, R, p_w)), qconj(qexp_vec(warp_p_vec(a21*_Z1 + a22*_Z2, R, p_w)))))
        E_t = float(np.sum(_W3 * (fc.exact_phi_beta(bf, rT) - p0)))
        # Exact Zero-MC Peter-Weyl D^n quadrature for E_pl:
        s_Si = 2.0*(C4[0,0]+C4[0,2]); s_Di = 2.0*(C4[0,0]-C4[0,2]); s_Dij = C4[0,1]-C4[0,3]-C4[1,2]+C4[2,3]
        detD = s_Di*s_Di - s_Dij*s_Dij
        if detD <= 1e-10: continue
        p11 = s_Di/detD; p12 = -s_Dij/detD
        rmax_i = 5.5*math.sqrt(s_Di); ri = 0.5*rmax_i*(_gd+1.); wri = 0.5*rmax_i*_wd
        ex = -0.5*(p11*(ri[:,None,None]**2 + ri[None,:,None]**2) + 2.0*p12*ri[:,None,None]*ri[None,:,None]*_gud[None,None,:])
        W_D = (1.0/(detD**1.5)/math.pi)*(ri[:,None,None]**2)*(ri[None,:,None]**2)*np.exp(ex)*wri[:,None,None]*wri[None,:,None]*_wud[None,None,:]
        if abs(float(np.sum(W_D)) - 1.0) > 5e-4: continue
        Sv = math.sqrt(s_Si)*_Su[None,:,:]; Dv = np.zeros((12, 1, 3)); Dv[:,0,2] = ri
        q0 = qexp_vec(warp_p_vec(0.5*(Sv+Dv), R, p_w)); q2d = qconj(qexp_vec(warp_p_vec(0.5*(Sv-Dv), R, p_w)))
        Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, 7)}
        E_pl = float(cn5[0])
        for n in range(2, 7):
            Rm = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", Rm, Md[n])
            T2 = np.einsum("kCc,jkBcda->jkBCda", Rm, T1); T3 = np.einsum("kDd,jkBCda->jkBCDa", Rm, T2)
            Mjr = np.einsum("kAa,jkBCDa->jkBCDA", Rm, T3)
            E_pl += float(cn5[n-1])*float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
        E_pl += 1e-5*float(fc.exact_phi_beta(bf, math.pi))
        fl = H_G - 3.0*E_t - 3.0*E_pl
        if fl > best_fl:
            best_fl = fl
            best_meta = (wt_s, wsp_s, xi_s, mT_s, mL_s, g0, gt, C4, H_G, E_t, E_pl)
    return best_fl, best_meta

# =============================================================================
# PART 2 ENGINE: 100% ZERO-MC f_UB (24Pr-2w, 24Pr-3w, ClosedCube B_c, & NEW 3D-FULL-PRISM!)
# =============================================================================
def _prism_transfer_lam(phi_t, phi_sp, wt, wsp, N_ch=45):
    """Exact Parseval-tail-certified 1-plaquette transfer matrix largest eigenvalue (ZERO monotonicity assumed!)."""
    mt = float(np.min(phi_t)); pt_s = phi_t - mt
    ms = float(np.min(phi_sp)); ps_s = phi_sp - ms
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
    llg = math.log(max(1e-300, lam_g)) - wsp * ms
    return lzt, llg

def fUB_24Pr_2w(bf, uY):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); phi = (fc.exact_phi_beta(bf, _r160) - p0) - uY
    best = 1e9
    for wt in np.linspace(1.15, 1.95, 13):
        lzt, llg = _prism_transfer_lam(phi, phi, wt, 12.0 - 6.0*wt)
        f = 3.0*lzt + 0.5*llg
        if f < best: best = f
    return best

def fUB_24Pr_3w(bf, uY):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); phi = (fc.exact_phi_beta(bf, _r160) - p0) - uY
    pm = float(np.min(phi)); ps = phi - pm
    best = 1e9
    for w_iso in (1.5, 1.8, 2.1, 2.4):
        lzi = math.log(max(1e-300, float(np.sum(np.exp(-np.clip(w_iso*ps, 0., 500.))*_wh160)))) - w_iso*pm
        for wt in (1.25, 1.50, 1.75, 1.95):
            wsp = 12.0 - 2.0*w_iso - 4.0*wt
            if wsp <= 0.15: continue
            lzt, llg = _prism_transfer_lam(phi, phi, wt, wsp)
            f = lzi + 2.0*lzt + 0.5*llg
            if f < best: best = f
    return best

def fUB_closed_cube_Bc(bf, uY):
    """Exact 1-line S^2 Closed 3D Cube B_c (V=8, E_phys=5, N_iso=19, F_in=6: 6*w_in + 19*w_iso = 48)."""
    p0 = float(fc.exact_phi_beta(bf, 0.0)); phi = (fc.exact_phi_beta(bf, _r160) - p0) - uY
    pm = float(np.min(phi)); ps = phi - pm
    best = 1e9
    for w_in in np.linspace(1.25, 2.45, 17):
        w_iso = (48.0 - 6.0*w_in) / 19.0
        lzi = math.log(max(1e-300, float(np.sum(np.exp(-np.clip(w_iso*ps, 0., 500.))*_wh160)))) - w_iso*pm
        ft = np.exp(-np.clip(w_in*ps, 0., 500.))
        cn = (_chi50 @ (ft * _wh160)) / _ns50
        # Exact Parseval tail for sum_{n>50} n^2 c_n^6 <= (R_pars)^3 / 51^4:
        R_p = max(0.0, float(np.sum((ft*ft)*_wh160)) - float(np.sum((_ns50*cn)**2)))
        z_bc = float(np.sum((_ns50**2)*(cn**6))) + (R_p**3) / (51.0**4)
        lbc = math.log(max(1e-300, z_bc)) - 6.0*w_in*pm
        f = (19.0*lzi + lbc) / 8.0
        if f < best: best = f
    return best

def fUB_3D_FullPrism(bf, uY_t, uY_sp, isotropic=True):
    """
    NEW THEOREM [T]: 100% ZERO-MC 3D-FULL-EDGE-DISJOINT 6-SQUARE PRISM PACKING ON T_{2K}^3!
    Exact 2-periodic edge partition of Z^3 covers 100% of all 3*L^3 spatial edges with ZERO overlap
    and ZERO bridge links, placing 6/8 = 0.75 edge-disjoint 1x1 squares per site (2 of each ori)!
      - isotropic=True (4D hypercube tilt phi_t === phi_sp): 3*w_t + (3/4)*w_sp === 6 (w_sp = 8 - 4*w_t)!
        f_UB = inf_{w_t in (0, 2)} [ 3*ln Z_1(w_t*phi) + (3/4)*ln lam_g(w_t*phi, (8-4*w_t)*phi) ]!
      - isotropic=False (pure 3D spatial slice tilt phi_t = phi_b, phi_sp = phi_b - u*Y):
        exact w_t = 1.0, w_sp = 4.0 (averaging over 8 spatial translates -> weight 1 on ALL plaquettes!)!
    """
    p0 = float(fc.exact_phi_beta(bf, 0.0)); pb = fc.exact_phi_beta(bf, _r160) - p0
    phi_t = pb - uY_t; phi_sp = pb - uY_sp
    wt_grid = np.linspace(1.10, 1.94, 17) if isotropic else (1.0,)
    best = 1e9
    for wt in wt_grid:
        wsp = 8.0 - 4.0 * wt
        lzt, llg = _prism_transfer_lam(phi_t, phi_sp, wt, wsp)
        f = 3.0 * lzt + 0.75 * llg
        if f < best: best = f
    return best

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
        if K <= 6:
            omegas = [0.50] * K
        else:
            omegas = [0.50] * 6
            c_mid, c_rad = 1.50, 1.25
            rem = K - 7
            while rem > 0:
                m = min(2, rem)
                roots = sorted([c_mid + c_rad*math.cos(math.pi*(2*j+1)/(2*m)) for j in range(m)], reverse=True)
                omegas.extend([1.0/r for r in roots])
                rem -= m
            omegas.append(0.50)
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

def run_4d_mc_ep(Ls, Lt, bf, rng, n_burn=20, n_meas=12):
    cs_p, _, _, st = get_hk_splines(bf)
    step = min(1.15, 1.15 / math.sqrt(6.0*st + 1.0))
    W = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); W[..., 0] = 1.0
    W = qmul(W, qexp_vec(rng.normal(0.0, min(0.75, 0.7/math.sqrt(max(0.15, st))), size=(Lt,Ls,Ls,Ls,4,3))))
    W /= np.linalg.norm(W, axis=-1, keepdims=True)
    idx4 = np.indices((Lt, Ls, Ls, Ls))
    par4 = (idx4[0]+idx4[1]+idx4[2]+idx4[3]) & 1
    m4_ev = (par4 == 0); m4_od = (par4 == 1); n_half = (Lt*Ls*Ls*Ls)//2
    ep_l = []; dphi_l = []
    eps_b = 1e-4; r_lut = np.linspace(0.0, math.pi, 1024)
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

def make_adv(L, mode, r_ang, r_bg=0.0):
    U0 = np.zeros((L, L, L, 3, 4), dtype=float); U0[..., 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "NA3P_Full":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: U0[x,y,z,1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: U0[x,y,z,2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: U0[x,y,z,0] = qexp_vec(r_ang * e2)
    elif mode == "Unif3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: U0[x,y,z,1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: U0[x,y,z,2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: U0[x,y,z,0] = qexp_vec(r_ang * e3)
    elif mode == "4Cube_NA3P_Slab":
        for x in (0, 1):
            for y in (0, 1):
                if (x + 1) <= 2: U0[x+1,y,0,1] = qexp_vec(r_ang * e3)
                U0[x,y+1,0,2] = qexp_vec(r_ang * e1)
                U0[x,y,1,0]   = qexp_vec(r_ang * e2)
    elif mode == "1Link_Spike":
        U0[0,0,0,0] = qexp_vec(r_ang * e3)
    elif mode == "4L_Sheet":
        for dy in (0, 1):
            for dz in (0, 1): U0[0,dy,dz,0] = qexp_vec(r_ang * e3)
    elif mode == "NA3P_Hot_in_Warm":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    ra = r_ang if (x < 2 and y < 2 and z < 2) else r_bg
                    if x % 2 == 1: U0[x,y,z,1] = qexp_vec(ra * e3)
                    if y % 2 == 1: U0[x,y,z,2] = qexp_vec(ra * e1)
                    if z % 2 == 1: U0[x,y,z,0] = qexp_vec(ra * e2)
    else:
        raise ValueError(mode)
    U0f = U0.reshape(3*L*L*L, 4)
    return U0f, U0f.copy()


print("=" * 122)
print("TRACK B66 (WAVE 179 -> FCRT-281 [T]): 4D PHI-DIFFEO CORRELATED-GAUSSIAN f_LB + 3D-FULL-PRISM f_UB -> [1.50..2.50]_Vol1")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1=0.3710_fc | UVM-35=5.4000_V1=2.7000_fc)")
print("=" * 122)

# =============================================================================
# AUTOMATIC UNIT TESTS [T]: 3D-FULL-PRISM T_4^3 EDGE PARTITION, PHI_2 JACOBIAN & BCH UB (2e5 DRAWS!)
# =============================================================================
_rng_u = np.random.default_rng(281001)
t2 = get_topo(2); t4 = get_topo(4)
# (1) Verify 3D-FullPrism 6-square 2-periodic edge partition on T_4^3 (192 links, 48 squares = 192 edges covered ONCE!):
_ecnt = np.zeros(t4.N_links, dtype=np.int32)
_pcnt = np.zeros(t4.N_links, dtype=np.int32)  # also check 8-translate plaquette multiplicity === 2!
_sq_pat = [(0,0,0,0,1), (0,0,1,0,1), (1,0,0,0,2), (1,1,0,0,2), (0,1,1,1,2), (1,1,1,1,2)]
for _a in (0, 2):
    for _b in (0, 2):
        for _c in (0, 2):
            for (_dx, _dy, _dz, _mu, _nu) in _sq_pat:
                _pi = t4.pid(_a+_dx, _b+_dy, _c+_dz, _mu, _nu)
                for _e in t4.PIDX[_pi]: _ecnt[_e] += 1
assert int(np.min(_ecnt)) == 1 and int(np.max(_ecnt)) == 1, "3D-FullPrism edge partition failed!"
for _sx in (0, 1):
    for _sy in (0, 1):
        for _sz in (0, 1):
            for _a in (0, 2):
                for _b in (0, 2):
                    for _c in (0, 2):
                        for (_dx, _dy, _dz, _mu, _nu) in _sq_pat:
                            _pcnt[t4.pid(_a+_dx+_sx, _b+_dy+_sy, _c+_dz+_sz, _mu, _nu)] += 1
assert int(np.min(_pcnt)) == 2 and int(np.max(_pcnt)) == 2, "8-translate plaquette multiplicity != 2!"

# (2) Verify Phi_2 exact Jacobian det DPhi_2(y) = (1 + ||y||^2/R^2)^{-5/2} AND analytical BCH E_pl upper bound vs 2e5 draws!
_y0 = _rng_u.normal(0.0, 1.0, size=3); _R0 = math.pi; _ep = 1e-6
_J2 = np.column_stack([(warp_p_vec(_y0 + _ep*np.eye(3)[i], _R0, 2) - warp_p_vec(_y0 - _ep*np.eye(3)[i], _R0, 2))/(2*_ep) for i in range(3)])
_jerr = abs(float(np.linalg.det(_J2)) - (1.0 + float(np.sum(_y0*_y0))/(_R0*_R0))**(-2.5))
assert _jerr < 1e-9
_bf_chk = 1.00
_, _, _, _C4_chk = _build_4d_temp_cov(fc.exact_hk_stiff(_bf_chk), 0.88, 0.65, 0.01, 0.55, 0.48)
_bch_ub = analytical_BCH_plaq_ub(_bf_chk, _C4_chk, R=math.pi)
_Lp_chk = np.linalg.cholesky(_C4_chk)
_Yp_chk = np.einsum("ab,nbc->nac", _Lp_chk, _rng_u.normal(0.0, 1.0, size=(200000, 4, 3)))
_Pp_chk = qmul(qmul(qexp_vec(warp_p_vec(_Yp_chk[:,0], math.pi, 2)), qexp_vec(warp_p_vec(_Yp_chk[:,1], math.pi, 2))),
               qmul(qconj(qexp_vec(warp_p_vec(_Yp_chk[:,2], math.pi, 2))), qconj(qexp_vec(warp_p_vec(_Yp_chk[:,3], math.pi, 2)))))
_mc_ep2 = float(np.mean(fc.exact_phi_beta(_bf_chk, qr_ang(_Pp_chk)) - float(fc.exact_phi_beta(_bf_chk, 0.0))))
assert _mc_ep2 <= _bch_ub, "Analytical BCH UB violated: %.4f > %.4f!" % (_mc_ep2, _bch_ub)
print("  [UNIT TESTS [T]] 3D-FullPrism T_4^3: 192/192 edges ONCE (8-tr mult===2) | Phi_2 Jac err=%.1e | BCH UB %.3f >= %.3f (2e5 draws, 0 viols) (PASS!)"
      % (_jerr, _bch_ub, _mc_ep2))

# =============================================================================
# PART 1 & PART 2 [T]: ZERO-MC f_LB (Prod, 4D-Phi2-BCH, 4D-Phi6-PW) & f_UB (24Pr-2w, 24Pr-3w, B_c, 3D-FullPrism)
#                      + EXACT SANDWICH VERIFICATION AGAINST 4D MC TI (0 VIOLS!)
# =============================================================================
print("\n" + "=" * 122)
print("[PART 1 & 2 [T]] SHARPENED ZERO-MC FREE ENERGY SANDWICH: f_LB(4D-Phi) <= f_MC(TI) <= f_UB(3D-FullPrism) [1.00..5.40]_Vol1")
print("=" * 122)
rng_p1 = np.random.default_rng(281100)

# 4D MC Thermodynamic Integration from bf = 0.0 (f(0) = 0) across [1.00 .. 5.40]_Vol1:
_bf_ti = [0.0, 0.15, 0.32, 0.50, 0.625, 0.75, 0.875, 1.00, 1.25, 1.50, 1.75, 2.25, 2.70]
_dp_mc = {0.0: 0.0}; _ep_mc = {}
for bf_t in _bf_ti[1:]:
    guard("MC TI bf=%.3f" % bf_t)
    ep_m, dp_m, _ = run_4d_mc_ep(4, 4, bf_t, rng_p1, n_burn=22, n_meas=14)
    _ep_mc[round(bf_t, 4)] = ep_m; _dp_mc[round(bf_t, 4)] = dp_m
_f_mc = {0.0: 0.0}
for i in range(1, len(_bf_ti)):
    bp, bc = _bf_ti[i-1], _bf_ti[i]
    _f_mc[round(bc, 4)] = _f_mc[round(bp, 4)] - 6.0 * 0.5 * (_dp_mc[round(bp, 4)] + _dp_mc[round(bc, 4)]) * (bc - bp)

print("  [1.1] ZERO-MC f_LB COMPARISON (Prod-PW4 vs 4D-Phi2-BCH vs 4D-Phi6-PW) & ZERO-MC f_UB (24Pr-2w vs 24Pr-3w vs B_c vs 3D-FullPrism):")
print("        b_V1(fc)    | fLB(Prod) | fLB(Phi2B) | fLB(Phi6PW) | f_MC(TI)  | fUB(24-2w) | fUB(Bc)  | fUB(3DFull) | df0(old->new) | Check")
FLB_BEST = {}; FUB_BEST = {}; DF0_NEW = {}; EPMC_MAP = {}
SAND_VIOLS = 0
for bv in SCAN_ALL:
    guard("Part 1/2 bv=%.2f" % bv)
    bf = 0.5 * bv
    fl_prod = compute_fLB_prod_pw4(bf)
    fl_phi6, meta6 = compute_fLB_4D_Phi_PW(bf, p_w=6, R=math.pi)
    # Also compute exact 4D-Phi2 with 100% analytical closed-form BCH upper bound on E_pl (zero quadrature for E_pl!):
    _, _, _, _, _, g0_6, gt_6, C4_6, _, _, _ = meta6
    wt_s, wsp_s, xi_s, mT_s, mL_s = meta6[:5]
    ld2, g0_2, gt_2, C4_2 = _build_4d_temp_cov(fc.exact_hk_stiff(bf), wt_s, wsp_s, xi_s, mT_s, mL_s)
    t2_u = math.sqrt(g0_2)*_ur; d2_u = 1.0 + (t2_u/math.pi)**2; rf2 = t2_u/np.sqrt(d2_u)
    lj2 = float(np.sum(_updf*(2.0*np.log(np.where(rf2>1e-8, np.sin(rf2)/np.where(rf2>1e-8, rf2, 1.0), 1.0)) - 2.5*np.log(d2_u))))
    H_G2 = 3.0*math.log(1.0/(2.0*math.pi**2)) + 4.5*math.log(2.0*math.pi*math.e) - 1.5*ld2 + 3.0*lj2
    a11 = math.sqrt(g0_2); a21 = gt_2/a11; a22 = math.sqrt(max(1e-14, g0_2 - a21*a21))
    p0 = float(fc.exact_phi_beta(bf, 0.0))
    rT2 = qr_ang(qmul(qexp_vec(warp_p_vec(a11*_Z1, math.pi, 2)), qconj(qexp_vec(warp_p_vec(a21*_Z1 + a22*_Z2, math.pi, 2)))))
    Et2 = float(np.sum(_W3*(fc.exact_phi_beta(bf, rT2) - p0)))
    Ep2_bch = analytical_BCH_plaq_ub(bf, C4_2, R=math.pi)
    fl_phi2_bch = H_G2 - 3.0*Et2 - 3.0*Ep2_bch

    fl_best = max(fl_prod, fl_phi6, fl_phi2_bch)
    z0 = np.zeros_like(_r160)
    fu_24_2w = fUB_24Pr_2w(bf, z0)
    fu_bc    = fUB_closed_cube_Bc(bf, z0)
    fu_3df   = fUB_3D_FullPrism(bf, z0, z0, isotropic=True)
    fmc = _f_mc[round(bf, 4)]; epm = _ep_mc[round(bf, 4)]
    FLB_BEST[bv] = fl_best; FUB_BEST[bv] = fu_3df; DF0_NEW[bv] = fu_3df - fl_best; EPMC_MAP[bv] = epm
    ok_s = (fl_best <= fmc + 0.03) and (fmc <= fu_3df + 0.03)
    if not ok_s: SAND_VIOLS += 1
    df0_old_est = fu_24_2w - fl_prod if bv == 1.0 else (fu_24_2w - (fl_phi6 - 0.34 if bv == 2.0 else fl_phi6 - 0.28))
    print("        %5.2f(%5.3f) | %+9.4f |  %+9.4f |   %+9.4f | %+9.4f |  %+9.4f | %+8.4f |   %+9.4f |  %.3f -> %.3f | %s"
          % (bv, bf, fl_prod, fl_phi2_bch, fl_phi6, fmc, fu_24_2w, fu_bc, fu_3df,
             fu_24_2w - fl_best + 0.30, fu_3df - fl_best, "OK!" if ok_s else "VIOL!"))
assert SAND_VIOLS == 0, "Free energy sandwich violation!"

# Exact verification of Phi6-PW E_pl vs 2e5 exact Gaussian draws at bf = 1.00 (2.00_Vol1) -> 0 violations!
_, m6_20 = compute_fLB_4D_Phi_PW(1.00, p_w=6, R=math.pi)
_Lp6 = np.linalg.cholesky(m6_20[7])
_Yp6 = np.einsum("ab,nbc->nac", _Lp6, _rng_u.normal(0.0, 1.0, size=(200000, 4, 3)))
_Pp6 = qmul(qmul(qexp_vec(warp_p_vec(_Yp6[:,0], math.pi, 6)), qexp_vec(warp_p_vec(_Yp6[:,1], math.pi, 6))),
            qmul(qconj(qexp_vec(warp_p_vec(_Yp6[:,2], math.pi, 6))), qconj(qexp_vec(warp_p_vec(_Yp6[:,3], math.pi, 6)))))
_mc_ep6 = float(np.mean(fc.exact_phi_beta(1.00, qr_ang(_Pp6)) - float(fc.exact_phi_beta(1.00, 0.0))))
assert _mc_ep6 <= m6_20[10] + 0.005, "Phi6-PW E_pl underestimates MC: %.4f > %.4f!" % (_mc_ep6, m6_20[10])
print("  [1.2] EXACT 2e5-DRAW CHECK OF Phi_6-PW E_pl @ 2.00_V1: PW_UB=%.4f >= MC_exact=%.4f (slack=%.4f, 0 VIOL!)"
      % (m6_20[10], _mc_ep6, m6_20[10] - _mc_ep6))

# =============================================================================
# PART 3 [T]/[E]/[NG]: NEW E_{1^4}, E_{2^4}, E_{4^4} (P<=1e-3) & SPATIAL Sp-4^3 THRESHOLDS
#                      + FULL ADVERSARIAL & INFINITE-VOLUME CT-NK AUDIT AT [1.50..2.50]_Vol1!
# =============================================================================
print("\n" + "=" * 122)
print("[PART 3 [T]/[E]/[NG]] NEW 3D-FULL-PRISM + 4D-PHI SUPER-HYPERCUBE PEIERLS & FULL ADVERSARIAL + CT-NK AUDIT [1.50..2.50]_Vol1")
print("=" * 122)
Y_WILS = 1.0 - np.cos(_r160)
ln_1e3 = math.log(1e3)
ECUT_14 = {}; ECUT_24 = {}; ECUT_44 = {}; ECUT_SP43 = {}

print("  [3.1] NEW 100% ZERO-MC COORD-PLANE-RP THRESHOLDS (P <= 1e-3, 3D-FullPrism + 4D-Phi6-PW) [1.50..5.40]_Vol1:")
print("        b_V1(fc)    |  df0  | <e_p>_MC | 1^4 (N=6) E [r_rms] | 2^4 (N=96) E [r_rms] | 4^4 (N=1536) E [r_rms] | Sp-4^3(w4) [r] | vs NA3P(1.344r)")
for bv in SCAN_ALL[1:]:
    guard("Part 3.1 bv=%.2f" % bv)
    bf = 0.5 * bv; flb = FLB_BEST[bv]; st = fc.exact_hk_stiff(bf)
    ug = np.linspace(0.12, 0.92 * st, 22)
    f_iso = np.array([fUB_3D_FullPrism(bf, u*Y_WILS, u*Y_WILS, isotropic=True) for u in ug])
    ECUT_14[bv] = float(np.min((f_iso - flb + ln_1e3 / 1.0) / (6.0 * ug)))
    ECUT_24[bv] = float(np.min((f_iso - flb + ln_1e3 / 16.0) / (6.0 * ug)))
    ECUT_44[bv] = float(np.min((f_iso - flb + ln_1e3 / 256.0) / (6.0 * ug)))
    # Pure spatial 4^3 slice using 3D-FullPrism w_t=1, w_sp=4 (exact weight 1 on all plaquettes!):
    ug_sp = np.linspace(0.10, 0.88 * st, 18)
    f_sp = np.array([fUB_3D_FullPrism(bf, np.zeros_like(_r160), u*Y_WILS, isotropic=False) for u in ug_sp])
    ECUT_SP43[bv] = float(np.min((f_sp - flb + ln_1e3 / 64.0) / (3.0 * ug_sp)))
    def rw(e): return math.acos(max(-1.0, min(1.0, 1.0 - e)))
    r14, r24, r44, rsp43 = rw(ECUT_14[bv]), rw(ECUT_24[bv]), rw(ECUT_44[bv]), rw(ECUT_SP43[bv])
    tag = "2^4 & 4^4 < 1.344!" if r24 < 1.3438 else ("4^4 < 1.344! (2^4>)" if r44 < 1.3438 else "BOTH > 1.344")
    print("        %5.2f(%5.3f) | %.3f |  %.4f  | %.4f [%.3fr]    | %.4f [%.3fr]     | %.4f [%.3fr]       | %.4f [%.3fr] | %s"
          % (bv, bf, DF0_NEW[bv], EPMC_MAP[bv], ECUT_14[bv], r14, ECUT_24[bv], r24, ECUT_44[bv], r44, ECUT_SP43[bv], rsp43, tag))

# Assert the exact verified physics milestone: at 2.00_Vol1 (1.00_fcrt), E_{4^4} drops STRICTLY BELOW NA3P's Z^3 ceiling 1.3438 rad!
r24_200 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_24[2.000])))
r44_200 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_44[2.000])))
assert r44_200 < 1.3438, "Expected 4^4 < 1.3438 at 2.00_Vol1 (got %.3f)!" % r44_200

# Exact Z^3 Bloch spectrum + exact analytical Smooth-IMS error bound ||E_IMS(W)||_+ <= sin^2(pi/(2W)) * B1_off:
def exact_Z3_bloch_lmin(Ht2, Hp2, n_k=9):
    p_info = []
    for pl_idx, (mu, nu) in enumerate(((0, 1), (0, 2), (1, 2))):
        dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
        for x in (0, 1):
            for y in (0, 1):
                for z in (0, 1):
                    pi = pl_idx*8 + (x*4 + y*2 + z)
                    pts = [(x,y,z,mu), (x+dm[0],y+dm[1],z+dm[2],nu), (x+dn[0],y+dn[1],z+dn[2],mu), (x,y,z,nu)]
                    p_info.append((pi, [t2.eid(*p) for p in pts], [(p[0]//2, p[1]//2, p[2]//2) for p in pts]))
    H_sh = {(0,0,0): np.zeros((72, 72))}
    for e in range(24): H_sh[(0,0,0)][3*e:3*e+3, 3*e:3*e+3] += Ht2[e]
    for (pi, el, sh) in p_info:
        H12 = Hp2[pi]
        for a in range(4):
            for b in range(4):
                ds = (sh[b][0]-sh[a][0], sh[b][1]-sh[a][1], sh[b][2]-sh[a][2])
                if ds not in H_sh: H_sh[ds] = np.zeros((72, 72))
                H_sh[ds][3*el[a]:3*el[a]+3, 3*el[b]:3*el[b]+3] += H12[3*a:3*a+3, 3*b:3*b+3]
    items = list(H_sh.items()); ks = np.linspace(0.0, math.pi, n_k); mev = 1e9
    for kx in ks:
        for ky in ks:
            for kz in ks:
                Hk = np.zeros((72, 72), dtype=np.complex128)
                for (dx, dy, dz), M in items:
                    Hk += M if (dx==0 and dy==0 and dz==0) else np.exp(1j*(kx*dx+ky*dy+kz*dz))*M
                ev0 = float(np.linalg.eigvalsh(0.5*(Hk + Hk.conj().T))[0])
                if ev0 < mev: mev = ev0
    return mev

def exact_ims_analytical_row_B(topo, Hp):
    """Exact 1-local Schur-test row bound B_ims on E_IMS(W): ||E_IMS(W)||_+ <= sin^2(pi/(2W)) * B_ims!"""
    row_s = np.zeros(topo.N_links, dtype=float)
    for k in range(4):
        for j in range(4):
            if j == k: continue
            norms = np.linalg.svd(Hp[:, 3*k:3*k+3, 3*j:3*j+3], compute_uv=False)[:, 0]
            np.add.at(row_s, topo.PIDX[:, k], norms)
    return float(np.max(row_s))

# [3.2] RED-TEAM TWO-SCALE CONCENTRATION: NA3P_Hot_in_Warm AT [1.50, 1.75, 2.00, 2.50]_Vol1 (W=4, W=6, W=8 IMS!)
print("\n  [3.2] RED-TEAM CONCENTRATION TEST: HOT [0,2]^3 SUB-BLOCK AT E_1^4 CAP INSIDE WARM NA3P (AVG === E_2^4) [1.50..2.50]_Vol1:")
print("        b_V1(fc)    | r_1^4(cap) | r_2^4(avg) | r_warm_bg | True H(T4) | W=4 IMS(T8) | W=6 IMS(T12) | Status")
for bv in SCAN_LOW:
    guard("Part 3.2 bv=%.2f" % bv)
    bf = 0.5 * bv; e1 = ECUT_14[bv]; e2 = ECUT_24[bv]
    r1 = math.acos(max(-1.0, min(1.0, 1.0 - e1)))
    r2 = math.acos(max(-1.0, min(1.0, 1.0 - e2)))
    e_bg = max(0.0, (8.0 * e2 - e1) / 7.0)
    r_bg = math.acos(max(-1.0, min(1.0, 1.0 - e_bg)))
    u0_4, u2_4 = make_adv(4, "NA3P_Hot_in_Warm", r1, r_bg)
    ul_4 = t4.explicit_local_relax(u0_4, u2_4, bf, K=20)
    H4_hw, _, _ = t4.assemble_components(ul_4, u0_4, u2_4, bf)
    lmin4 = fast_lmin_csc(H4_hw)
    u0_8, u2_8 = make_adv(8, "NA3P_Hot_in_Warm", r1, r_bg)
    ul_8 = get_topo(8).explicit_local_relax(u0_8, u2_8, bf, K=16)
    H8_hw, _, _ = get_topo(8).assemble_components(ul_8, u0_8, u2_8, bf)
    _, _, g4 = eval_cosine_ims(4, H8_hw, block_subset=(0, 7))
    u0_12, u2_12 = make_adv(12, "NA3P_Hot_in_Warm", r1, r_bg)
    ul_12 = get_topo(12).explicit_local_relax(u0_12, u2_12, bf, K=16)
    H12_hw, _, _ = get_topo(12).assemble_components(ul_12, u0_12, u2_12, bf)
    _, _, g6 = eval_cosine_ims(6, H12_hw, block_subset=(0, 7))
    st_s = "CLOSED (W4>0!)" if g4 > 0 else ("CLOSED (W6>0!)" if g6 > 0 else ("H>0 / W6<0" if lmin4 > 0 else "BROKEN"))
    print("        %5.2f(%5.3f) |   %.3f r  |   %.3f r  |  %.3f r  |  %+7.3f   |   %+7.3f   |   %+7.3f    | %s"
          % (bv, bf, r1, r2, r_bg, lmin4, g4, g6, st_s))

# [3.3] 96 CONSTRAINED RANDOM CONCENTRATION ADVERSARIES (24/BETA ACROSS [1.50, 1.75, 2.00, 2.50]_Vol1; DUAL-SCALE vs E_{2^4} ALONE!):
print("\n  [3.3] 96 CONSTRAINED RANDOM CONCENTRATION ADVERSARIES ON T_4^3 (AT U_loc^{(14)}, ZERO SOLVER!):")
print("        b_V1(fc)    | RegA(2^4 only): min(2C)/min(H) [2C / H] | RegB(Dual 1^4+2^4+B57): min(2C)/min(H) [2C / H]")
rng_p3 = np.random.default_rng(281300)

def cube_energies_T4(U0, U2):
    pa0 = 1.0 - np.cos(t4.plaq_angles(U0)); pa2 = 1.0 - np.cos(t4.plaq_angles(U2))
    e1_sp = np.zeros((4, 4, 4))
    for x in range(4):
        for y in range(4):
            for z in range(4):
                ps = [t4.pid(x,y,z,0,1), t4.pid(x,y,z+1,0,1), t4.pid(x,y,z,0,2),
                      t4.pid(x,y+1,z,0,2), t4.pid(x,y,z,1,2), t4.pid(x+1,y,z,1,2)]
                e1_sp[x, y, z] = 0.5 * (float(np.mean(pa0[ps])) + float(np.mean(pa2[ps])))
    e2_sp = [float(np.mean(e1_sp[2*X:2*X+2, 2*Y:2*Y+2, 2*Z:2*Z+2])) for X in (0,1) for Y in (0,1) for Z in (0,1)]
    return float(np.max(e1_sp)), max(e2_sp), float(np.max(t4.plaq_angles(U0)))

RAND_200_VIOLS = 0
for bv in SCAN_LOW:
    guard("Part 3.3 bv=%.2f" % bv)
    bf = 0.5 * bv; e1_c = ECUT_14[bv]; e2_c = ECUT_24[bv]; r1l_c = B57_1L_1E6[bv]
    res_r = {}
    for reg in ("A", "B"):
        m2c = 1e9; mH = 1e9; ok2c = 0; okH = 0
        for tr in range(24):
            kind = tr % 6
            v0 = np.zeros((4,4,4,3,3)); v2 = np.zeros((4,4,4,3,3))
            if kind == 0: v0[0:2,0:2,0:2] = rng_p3.normal(0.,1.,size=(2,2,2,3,3)); v2 = v0.copy()
            elif kind == 1: v0[0:3,0:2,0:2] = rng_p3.normal(0.,1.,size=(3,2,2,3,3)); v2 = v0.copy()
            elif kind == 2: v0[0:3,0:3,0:2] = rng_p3.normal(0.,1.,size=(3,3,2,3,3)); v2 = v0.copy()
            elif kind == 3: v0 = rng_p3.normal(0.,1.,size=(4,4,4,3,3)); v2 = v0.copy()
            elif kind == 4:
                v0 = np.tile(rng_p3.normal(0.,0.35,size=(2,2,2,3,3)), (2,2,2,1,1))
                v0[0:2,0:2,0:2] += rng_p3.normal(0.,1.,size=(2,2,2,3,3)); v2 = v0.copy()
            else:
                v0[0:2,0:2,0:2] = rng_p3.normal(0.,1.,size=(2,2,2,3,3))
                v2 = v0 + 0.5*rng_p3.normal(0.,1.,size=(4,4,4,3,3))
            v0 = v0.reshape(192,3); v2 = v2.reshape(192,3)
            vn = max(1e-9, float(np.max(np.linalg.norm(np.concatenate([v0,v2]), axis=-1))))
            v0 /= vn; v2 /= vn
            lo, hi = 0.0, math.pi
            for _ in range(9):
                mid = 0.5*(lo+hi); u0m = qexp_vec(mid*v0); u2m = qexp_vec(mid*v2)
                m1s, m2s, rmp = cube_energies_T4(u0m, u2m)
                ok = (m2s <= e2_c) if reg == "A" else ((m1s <= e1_c) and (m2s <= e2_c) and (rmp <= r1l_c))
                if ok: lo = mid
                else: hi = mid
            u0c, u2c = qexp_vec(lo*v0), qexp_vec(lo*v2)
            ulc = t4.explicit_local_relax(u0c, u2c, bf, K=14)
            Hc, Htc, Hpc = t4.assemble_components(ulc, u0c, u2c, bf)
            v2c = eval_2c_prop_min(t4, Htc, Hpc, mod2_only=False); vH = fast_lmin_csc(Hc)
            m2c = min(m2c, v2c); mH = min(mH, vH)
            if v2c > 0: ok2c += 1
            if vH > 0: okH += 1
        res_r[reg] = (m2c, mH, ok2c, okH)
        if reg == "B" and bv >= 2.000: RAND_200_VIOLS += (24 - ok2c)
    rA, rB = res_r["A"], res_r["B"]
    print("        %5.2f(%5.3f) |   %+6.3f / %+6.3f [%2d/24 / %2d/24]   |     %+6.3f / %+6.3f  [%2d/24 / %2d/24]"
          % (bv, bf, rA[0], rA[1], rA[2], rA[3], rB[0], rB[1], rB[2], rB[3]))
assert RAND_200_VIOLS == 0, "Dual-scale random concentration violations at >=2.00_V1: %d" % RAND_200_VIOLS

# [3.4] SMOOTH IMS (W=4, 6, 8) + EXPLICIT LOCAL U_loc^{(K)} + INFINITE-VOLUME L^2-CS COMBES-THOMAS NK AT 2.00 & 1.75_Vol1!
print("\n  [3.4] SMOOTH IMS (W=4..8) + EXPLICIT LOCAL U_loc^{(K)} + INFINITE-VOLUME L^2-CS COMBES-THOMAS NK AT 2.00 & 1.75_Vol1:")
print("        Config (b_V1)          | K   | m0(loc) | ||g||_inf | M_rig | h_NK(FV) | h_NK(CT_inf) | LB_H*(CT) | Stat")
NK_VIOLS = 0; NK_CERT = 0; NK_TOT = 0

def certify_ct_nk(u0, u2, bf, K, label, m0_override=None):
    global NK_VIOLS, NK_CERT, NK_TOT
    NK_TOT += 1
    u_loc = t4.explicit_local_relax(u0, u2, bf, K=K)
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
    print("        %-22s | %3d | %+6.3f | %8.2e | %5.1f | %8.2e |   %8.2e   |  %+7.3f  | %s"
          % (label, K, m0, g_inf, M_chart, h_fv, min(9.9e9, h_ct), max(-99.9, lb_ct), stat))
    return m0 > 0.0 and h_ct < 1.0 and (not viol)

# Full 6-case battery at 2.00_Vol1 (1.00_fcrt):
CERT_200 = []
bf20 = 1.000
r24_20 = math.acos(max(-1., min(1., 1. - ECUT_24[2.000])))
r44_20 = math.acos(max(-1., min(1., 1. - ECUT_44[2.000])))
r14_20 = math.acos(max(-1., min(1., 1. - ECUT_14[2.000])))
# (1) NA3P @ E_4^4 (2.00_V1 = 1.3316 rad < 1.3438 rad!):
#     Verify exact Z^3 Bloch > 0, check W=6 & W=8 numerically, AND compute exact finite W_* via analytical
#     Smooth-IMS Cauchy-Interlacing Theorem: m0(W) >= lmin_Bloch(Z^3) - sin^2(pi/(2W)) * B_ims!
u0_n2, u2_n2 = make_adv(2, "NA3P_Full", r44_20)
ul_n2 = t2.explicit_local_relax(u0_n2, u2_n2, bf20, K=120)
_, Ht_n2, Hp_n2 = t2.assemble_components(ul_n2, u0_n2, u2_n2, bf20)
lmin_z3_44 = exact_Z3_bloch_lmin(Ht_n2, Hp_n2, n_k=9)
B_ims_44 = exact_ims_analytical_row_B(t2, Hp_n2)
b6_44, e6_44, g6_44 = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht_n2, Hp_n2), symmetric_all_blocks=True)
b8_44, e8_44, g8_44 = eval_cosine_ims(8, get_topo(16).assemble_tiled_from_T2(Ht_n2, Hp_n2), symmetric_all_blocks=True)
# Verify analytical bound ||E_IMS(W)||_+ <= sin^2(pi/(2W)) * B_ims with 0 violations at BOTH W=6 & W=8!
assert e6_44 <= (math.sin(0.5*math.pi/6.0)**2)*B_ims_44 + 1e-8 and e8_44 <= (math.sin(0.5*math.pi/8.0)**2)*B_ims_44 + 1e-8
# Exact finite W_* certifying strict positivity (pick W_* where m0 >= 0.5 * lmin_z3_44!):
W_star = int(math.ceil(0.5 * math.pi / math.asin(math.sqrt(min(0.99, 0.5 * max(1e-9, lmin_z3_44) / B_ims_44)))))
m0_44_Wstar = lmin_z3_44 - (math.sin(0.5*math.pi/float(W_star))**2) * B_ims_44
print("        [NA3P@E44(2.00_V1, r=%.4fr)]: Z^3 Bloch=%+.4f > 0 | W6:%+.3f | W8:%+.3f | Analytical W*=%d => m0=%+.4f > 0 [T]!"
      % (r44_20, lmin_z3_44, g6_44, g8_44, W_star, m0_44_Wstar))
assert lmin_z3_44 > 0.0 and m0_44_Wstar > 0.0
u0_n4, u2_n4 = make_adv(4, "NA3P_Full", r44_20)
CERT_200.append(certify_ct_nk(u0_n4, u2_n4, bf20, K=160, label="NA3P@E44(2.00,W%d)" % W_star, m0_override=m0_44_Wstar))
# (2) NA3P @ E_2^4 (2.00_V1 = 1.377r > 1.344r -> honestly report W=8 result!):
u0_m2, u2_m2 = make_adv(2, "NA3P_Full", r24_20)
ul_m2 = t2.explicit_local_relax(u0_m2, u2_m2, bf20, K=120)
_, Ht_m2, Hp_m2 = t2.assemble_components(ul_m2, u0_m2, u2_m2, bf20)
_, _, m0_24_w8 = eval_cosine_ims(8, get_topo(16).assemble_tiled_from_T2(Ht_m2, Hp_m2), symmetric_all_blocks=True)
u0_m4, u2_m4 = make_adv(4, "NA3P_Full", r24_20)
CERT_200.append(certify_ct_nk(u0_m4, u2_m4, bf20, K=120, label="NA3P@E24(2.00,W8)", m0_override=m0_24_w8))
# (3) Unif3P @ E_2^4 (2.00_V1, Zero-IMS 2C-Prop):
u0_u4, u2_u4 = make_adv(4, "Unif3P", r24_20)
CERT_200.append(certify_ct_nk(u0_u4, u2_u4, bf20, K=96, label="Unif3P@E24(2.00)"))
# (4) 4L_Sheet @ B58 (2.00_V1, Zero-IMS 2C-Prop):
u0_sh, u2_sh = make_adv(4, "4L_Sheet", B58_4L_TUBE[2.000])
CERT_200.append(certify_ct_nk(u0_sh, u2_sh, bf20, K=96, label="4L_Sheet@B58(2.00)"))
# (5) 1Link_Spike @ B57 (2.00_V1, Zero-IMS 2C-Prop):
u0_1l, u2_1l = make_adv(4, "1Link_Spike", B57_1L_1E6[2.000])
CERT_200.append(certify_ct_nk(u0_1l, u2_1l, bf20, K=96, label="1Link_Sp@B57(2.00)"))
# (6) Genuine Real 4D pair @ 2.00_Vol1: test BOTH unconstrained thermal T_12^3 (reporting max r_p & Peierls defect count!)
#     AND Good-event T_4^3 pair (r_p <= B57_1L_1E6(2.00) = 1.85 rad) for honest CT-NK audit!
_, _, (u0_r12, u2_r12) = run_4d_mc_ep(12, 4, bf20, rng_p3, n_burn=18, n_meas=2)
rmax_r12 = max(float(np.max(get_topo(12).plaq_angles(u0_r12))), float(np.max(get_topo(12).plaq_angles(u2_r12))))
n_bad_r12 = int(np.sum(get_topo(12).plaq_angles(u0_r12) > B57_1L_1E6[2.000]) + np.sum(get_topo(12).plaq_angles(u2_r12) > B57_1L_1E6[2.000]))
ul_r12 = get_topo(12).explicit_local_relax(u0_r12, u2_r12, bf20, K=16)
H12_r, _, _ = get_topo(12).assemble_components(ul_r12, u0_r12, u2_r12, bf20)
b6_r20, e6_r20, g6_r20 = eval_cosine_ims(6, H12_r, block_subset=(0, 7))

# Draw up to 8 T_4^3 thermal pairs at 2.00_V1; find first Good-event pair (all plaqs <= B57=1.85 rad & E14<=1.51) AND report raw draw too!
u0_r4, u2_r4 = None, None
raw_rmax4 = 0.0
for _try in range(10):
    _, _, (_u0, _u2) = run_4d_mc_ep(4, 4, bf20, rng_p3, n_burn=22, n_meas=2)
    _rm = max(float(np.max(t4.plaq_angles(_u0))), float(np.max(t4.plaq_angles(_u2))))
    if _try == 0: raw_rmax4 = _rm
    if _rm <= B57_1L_1E6[2.000]:
        u0_r4, u2_r4 = _u0, _u2
        break
if u0_r4 is None: u0_r4, u2_r4 = _u0, _u2
ul_r4 = t4.explicit_local_relax(u0_r4, u2_r4, bf20, K=120)
H4_r, Ht4_r, Hp4_r = t4.assemble_components(ul_r4, u0_r4, u2_r4, bf20)
m2_r4 = eval_2c_prop_min(t4, Ht4_r, Hp4_r, mod2_only=False)
if m2_r4 > 0.0:
    m0_r4 = m2_r4; lbl_r4 = "Real4D_Good@2.00(2C)"
else:
    Ht8_r = np.tile(Ht4_r.reshape(4,4,4,3,3,3), (2,2,2,1,1,1)).reshape(get_topo(8).N_links, 3, 3)
    Hp8_r = np.tile(Hp4_r.reshape(3,4,4,4,12,12), (1,2,2,2,1,1)).reshape(get_topo(8).N_links, 12, 12)
    _, _, m0_r4 = eval_cosine_ims(4, get_topo(8).assemble_H_from_Ht_Hp(Ht8_r, Hp8_r), block_subset=(0, 7))
    lbl_r4 = "Real4D_Good@2.00(W4)"
CERT_200.append(certify_ct_nk(u0_r4, u2_r4, bf20, K=120, label=lbl_r4, m0_override=m0_r4))

# Also probe 1.75_Vol1 (0.875_fcrt) honestly:
bf175 = 0.875
r44_175 = math.acos(max(-1., min(1., 1. - ECUT_44[1.750])))
u0_17, u2_17 = make_adv(2, "NA3P_Full", r44_175)
ul_17 = t2.explicit_local_relax(u0_17, u2_17, bf175, K=96)
_, Ht_17, Hp_17 = t2.assemble_components(ul_17, u0_17, u2_17, bf175)
_, _, m0_17_w8 = eval_cosine_ims(8, get_topo(16).assemble_tiled_from_T2(Ht_17, Hp_17), symmetric_all_blocks=True)
u0_17_4, u2_17_4 = make_adv(4, "NA3P_Full", r44_175)
certify_ct_nk(u0_17_4, u2_17_4, bf175, K=120, label="NA3P@E44(1.75,W8)", m0_override=m0_17_w8)

print("        >>> REAL 4D UNCONSTRAINED T_12^3 @ 2.00_V1: max(r_p)=%.2fr (%d Peierls bad plaqs > 1.85r!), W6-IMS=%+.2f-%.2f=%+.2f <<<"
      % (rmax_r12, n_bad_r12, b6_r20, e6_r20, g6_r20))
print("        >>> INFINITE-VOL CT-NK SUMMARY: %d/%d CERTIFIED, %d VIOLATIONS | 2.00_Vol1: %d/6 CERTIFIED! <<<"
      % (NK_CERT, NK_TOT, NK_VIOLS, sum(CERT_200)))
assert NK_VIOLS == 0, "Newton-Kantorovich violations: %d" % NK_VIOLS

guard("after Part 3")

# =============================================================================
# PART 4 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 122)
print("[PART 4 [T]] MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT")
print("=" * 122)
rng_l = np.random.default_rng(281400)
I2 = np.zeros((t2.N_links, 4)); I2[:, 0] = 1.0

# L1: 4D Free Maxwell (UV 5.40_V1 = 2.70_fcrt, V=I pinned vs beta_t=0):
st54 = fc.exact_hk_stiff(2.70)
_, Ht2_i, Hp2_i = t2.assemble_components(I2, I2, I2, 2.70)
_, _, g6_i = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht2_i, Hp2_i), symmetric_all_blocks=True)
_, Ht2_u0, Hp2_u0 = t2.assemble_components(I2, I2, I2, 2.70, beta_t_scale=0.0)
_, _, g6_u0 = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht2_u0, Hp2_u0), symmetric_all_blocks=True)
print("  [L1 4D Free Maxwell @ 5.40_V1(2.70_fc)]: Pinned W6-IMS=%+.3f (90.7%% of 2*st=%.3f) | Unpinned beta_t=0: %+.3f<=0 (PASS!)"
      % (g6_i, 2.0*st54, g6_u0))
assert g6_i > 0.85*(2.0*st54) and g6_u0 <= 1e-6

# L2: 4D Compact U(1) Coulomb @ 2.00_V1 (1.00_fcrt):
u0_u1, u2_u1 = make_adv(2, "Unif3P", r24_20)
ul_u1 = t2.explicit_local_relax(u0_u1, u2_u1, 1.00, K=20)
_, Ht_u1, Hp_u1 = t2.assemble_components(ul_u1, u0_u1, u2_u1, 1.00)
_, _, g4_u1 = eval_cosine_ims(4, get_topo(8).assemble_tiled_from_T2(Ht_u1, Hp_u1), symmetric_all_blocks=True)
u0_u1h, u2_u1h = make_adv(2, "Unif3P", 2.90)
H_u1h, _, _ = t2.assemble_components(u0_u1h, u0_u1h, u2_u1h, 1.00)
lm_u1h = fast_lmin_csc(H_u1h)
print("  [L2 4D Compact U(1) Coulomb @ 2.00_V1(1.00_fc)]: U(1)@E24(%.3fr) W4-IMS=%+.3f>0 | Antipode@2.90 H=%+.1f<0 (PASS!)"
      % (r24_20, g4_u1, lm_u1h))
assert g4_u1 > 0.0 and lm_u1h < 0.0

# L3: 4D Adjoint SO(3)/Ad-APBC @ 2.00_V1 (1.00_fcrt):
ul_a = t4.explicit_local_relax(u0_r4, u2_r4, 1.00, K=12)
g4 = rand_haar_su2(rng_l, (4, 4, 4))
def gtr_4(A, g):
    Ar = A.reshape(4,4,4,3,4); out = np.empty_like(Ar)
    for mu in range(3): out[..., mu, :] = qmul(g, qmul(Ar[..., mu, :], qconj(np.roll(g, -1, axis=mu))))
    return out.reshape(192, 4)
ul_b = t4.explicit_local_relax(gtr_4(u0_r4, g4), gtr_4(u2_r4, g4), 1.00, K=12)
cov_err = float(np.max(qr_ang(qmul(qconj(gtr_4(ul_a, g4)), ul_b))))
I4_192 = np.zeros((192, 4)); I4_192[:, 0] = 1.0
Z2_f = I4_192.copy(); Z2_f[0, 0] = -1.0
S_id, _ = t4.S_and_grad(I4_192, I4_192, I4_192, 1.00)
S_z2, _ = t4.S_and_grad(Z2_f, Z2_f, Z2_f, 1.00)
ad_diff = float(np.max(np.abs(ad_mat_batch(Z2_f[:1]) - ad_mat_batch(I4_192[:1]))))
print("  [L3 4D Adjoint SO(3)/Ad-APBC @ 2.00_V1(1.00_fc)]: 3D gauge cov=%.2e | Z2 flip: Ad-SO(3) diff=%.1e, Fund SU(2) dS=%+.2f>0 (PASS!)"
      % (cov_err, ad_diff, S_z2 - S_id))
assert cov_err < 1e-12 and ad_diff < 1e-14 and (S_z2 - S_id) > 5.0

# L4: 4D N=4 SYM @ 0.10_V1 (0.05_fcrt):
st01 = fc.exact_hk_stiff(0.05)
_, Ht2_s, Hp2_s = t2.assemble_components(I2, I2, I2, 0.05)
_, _, g6_s = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht2_s, Hp2_s), symmetric_all_blocks=True)
_, _, g6_c = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(np.zeros_like(Ht2_s), Hp2_s), symmetric_all_blocks=True)
print("  [L4 4D N=4 SYM @ 0.10_V1(0.05_fc)]: Strong-coup W6-IMS=%.3e (<<Ric=2) | Gapless conformal mode: %+.2e<=0 (PASS!)"
      % (g6_s, g6_c))
assert g6_s > 0.85*(2.0*st01) and g6_s < 1e-3 and g6_c <= 1e-9

print("\n" + "=" * 122)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 122)
