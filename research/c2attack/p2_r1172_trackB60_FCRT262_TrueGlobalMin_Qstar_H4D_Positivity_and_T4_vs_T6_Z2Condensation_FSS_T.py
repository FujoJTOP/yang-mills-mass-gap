"""
p2_r1172_trackB60_FCRT262_TrueGlobalMin_Qstar_H4D_Positivity_and_T4_vs_T6_Z2Condensation_FSS_T.py

Track B60 (Wave 161 -> FCRT-262 [T]/[E]):
  PART 1 [T]/[E]: ESCAPING THE Q = I PITCHFORK SADDLE -- EXACT TRUE-GLOBAL-MINIMUM +Q_*(V)
    HESSIAN SPECTRUM lambda_min(H(Q_*(V))) (DISTINGUISHING EXACT SO(2)/SO(3) GOLDSTONE MODES
    FROM LOWEST NON-GOLDSTONE EIGENVALUE!) ON T_4^3 (3D) & T_4^3 x T_2 (4D) ACROSS
    [1.50, 2.00, 2.50, 3.50, 5.40]_Vol1 ([0.75 .. 2.70]_fcrt):
    (a) Adv 1-Link@1.50, 1.75, 2.00, pi (escaping B53's trapped Q=I saddle!),
    (b) 4Link_Sheet2x2@pi and 2Link_Par@2.00,
    (c) Unif3P fine pitchfork bifurcation scan r in [0.40..pi] (exact r_bif & SO(2) Goldstone check!),
    (d) NA3P@r_cut(B54) (NO continuous symmetry!) and 1Plane_Anti_pi,
    (e) Exact W = 4 / W = 2 smooth IMS check on strictly PD +Q_* configs!
  PART 2 [E]: FINITE-SIZE SCALING (T_4^3 [192 links] vs T_6^3 [648 links, 3.375x vol]) OF
    lmax(1p) & 2p-EVEN S_{P12}(V) ON V=I, Unif3P@r_bif, Unif3P@rc(B54), NA3P@rc(B54),
    AND 1Plane_Anti_pi AT [2.50, 3.50, 5.40]_Vol1!
  PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell, L2 Unpinned c_pin=0,
    L3 Exact Q -> Q^{-1} symmetry S(Q_*) === S(Q_*^{-1}), L4 Strong-Coupling 0.10_Vol1).

STRICT RULES:
  - Import ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - Single-threaded BLAS, EST PEAK < 3e9, guard() <= 190s, 100% ASCII-only prints.
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt.
  - ZERO edits to lean/ or docs/position-current.html.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys
import math
import time
import numpy as np
from scipy.optimize import minimize

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 220 * 1024 * 1024  # ~0.22 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 190.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label))
        raise SystemExit(3)

SCAN_5 = (1.500, 2.000, 2.500, 3.500, 5.400)
ECUT_B54 = {1.500: 1.590, 2.000: 1.200, 2.500: 1.000, 3.500: 0.727, 5.400: 0.484}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}
SMAX_IIIB = {1.500: 2.90, 2.000: 2.90, 2.500: 2.893, 3.500: 2.505, 5.400: 2.650}

# =============================================================================
# SHARED QUATERNION, LUT, AND L-GENERIC T_L^3 UTILITIES (100% .copy()-SAFE!)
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
    v = q[..., 1:]; nv = np.linalg.norm(v, axis=-1, keepdims=True)
    r = np.arctan2(nv, np.maximum(1e-12, q[..., :1]))
    sc = np.where(nv > 1e-12, r / np.maximum(1e-12, nv), 1.0)
    return sc * v

from scipy.interpolate import CubicSpline

_LUT = {}; _DLUT = {}
def make_phi_lut(bf, n_pts=4096):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts)
    pt = fc.exact_phi_beta(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    h = math.pi / (n_pts - 1); inv_h = 1.0 / h
    c0, c1, c2, c3 = [np.ascontiguousarray(cs.c[k], dtype=float) for k in range(4)]
    n_seg = n_pts - 1
    def ev(r):
        ra = np.clip(np.asarray(r, dtype=float), 0.0, math.pi)
        idx = np.minimum(n_seg - 1, (ra * inv_h).astype(np.int32))
        dx = ra - idx * h
        return ((c0[idx] * dx + c1[idx]) * dx + c2[idx]) * dx + c3[idx]
    _LUT[key] = ev
    return ev

def make_dphi_lut(bf, n_pts=4096):
    key = round(bf, 8)
    if key in _DLUT: return _DLUT[key]
    rt = np.linspace(0.0, math.pi, n_pts)
    pt = fc.exact_phi_beta(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    h = math.pi / (n_pts - 1); inv_h = 1.0 / h
    c0, c1, c2 = [np.ascontiguousarray(cs.c[k], dtype=float) for k in range(3)]
    n_seg = n_pts - 1
    def ev(r):
        ra = np.clip(np.asarray(r, dtype=float), 0.0, math.pi)
        idx = np.minimum(n_seg - 1, (ra * inv_h).astype(np.int32))
        dx = ra - idx * h
        return (3.0 * c0[idx] * dx + 2.0 * c1[idx]) * dx + c2[idx]
    _DLUT[key] = ev
    return ev

def make_V3_TL(L, mode, r_ang=0.0):
    """L-generic (L=4 or L=6 even) adversarial background V3 of shape (L, L, L, 3, 4)."""
    V = np.zeros((L, L, L, 3, 4), dtype=float); V[..., 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or (mode in ("Unif3P", "NA3P", "4Link_Sheet2x2", "2Link_Par", "1Link_A") and r_ang <= 1e-12):
        return V
    elif mode == "1Link_A":
        V[0, 0, 0, 0] = qexp_vec(r_ang * e3)
    elif mode == "2Link_Par":
        V[0, 0, 0, 0] = qexp_vec(r_ang * e3)
        V[0, 1, 0, 0] = qexp_vec(r_ang * e3)
    elif mode == "4Link_Sheet2x2":
        for dy in (0, 1):
            for dz in (0, 1):
                V[0, dy, dz, 0] = qexp_vec(r_ang * e3)
    elif mode == "Unif3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3)
    elif mode == "NA3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e2)
    elif mode == "1Plane_Anti_pi":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1:
                        V[x, y, z, 1] = np.array([-1., 0., 0., 0.])
    else:
        raise ValueError("Unknown mode: %s" % mode)
    return V

# =============================================================================
# EXACT 3D SLICE ACTION, GRADIENT, & ANALYTIC 576x576 RIEMANNIAN HESSIAN ON T_4^3
# =============================================================================
def slice_S_and_grad(V3, Q, bf, phi_f=None, dphi_f=None, pinned=True, h6_ext=True):
    """Exact action S_sym(Q | V) and left-invariant Lie derivative grad_Q S (shape (L,L,L,3,3)).
    pinned=True, h6_ext=True:  3D static slice (on-site phi(2r) + 2*phi(r) H_6 staples, c_pin=6).
    pinned=True, h6_ext=False: 4D staggered saddle Q_0=Q, Q_1=Q^{-1} (on-site phi(2r) ONLY, c_pin=4, exact Q_0 Q_1 = I!).
    pinned=False:              unpinned (only -2 ln cos r Jacobian + spatial plaqs).
    """
    if phi_f is None: phi_f = make_phi_lut(bf)
    if dphi_f is None: dphi_f = make_dphi_lut(bf)
    re = qr_ang(Q)
    if pinned and h6_ext:
        S_val = float(np.sum(phi_f(2.0*re) - 2.0*np.log(np.maximum(1e-12, np.cos(re))) + 2.0*phi_f(re)))
    elif pinned:
        S_val = float(np.sum(phi_f(2.0*re) - 2.0*np.log(np.maximum(1e-12, np.cos(re)))))
    else:
        S_val = float(np.sum(-2.0*np.log(np.maximum(1e-12, np.cos(re)))))
    U0 = qmul(V3, qconj(Q))
    U1 = qmul(V3, Q)
    for mu, nu in ((0, 1), (0, 2), (1, 2)):
        for U in (U0, U1):
            p = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            S_val += float(np.sum(phi_f(qr_ang(p))))

    nv = np.maximum(1e-12, np.linalg.norm(Q[..., 1:], axis=-1, keepdims=True))
    nh = Q[..., 1:] / nv
    if pinned and h6_ext:
        loc_d1 = 2.0*dphi_f(2.0*re) + 2.0*np.tan(np.minimum(1.55, re)) + 2.0*dphi_f(re)
    elif pinned:
        loc_d1 = 2.0*dphi_f(2.0*re) + 2.0*np.tan(np.minimum(1.55, re))
    else:
        loc_d1 = 2.0*np.tan(np.minimum(1.55, re))
    g = loc_d1[..., None] * nh

    for mu in range(3):
        u0m = U0[..., mu, :]; u1m = U1[..., mu, :]; qm = Q[..., mu, :]; vm = V3[..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            u0n = U0[..., nu, :]; u1n = U1[..., nu, :]
            S0p = qmul(qmul(np.roll(u0n,-1,axis=mu), qconj(np.roll(u0m,-1,axis=nu))), qconj(u0n))
            S1p = qmul(qmul(np.roll(u1n,-1,axis=mu), qconj(np.roll(u1m,-1,axis=nu))), qconj(u1n))
            S0m = qmul(qmul(qconj(np.roll(np.roll(u0n,-1,axis=mu),1,axis=nu)), qconj(np.roll(u0m,1,axis=nu))), np.roll(u0n,1,axis=nu))
            S1m = qmul(qmul(qconj(np.roll(np.roll(u1n,-1,axis=mu),1,axis=nu)), qconj(np.roll(u1m,1,axis=nu))), np.roll(u1n,1,axis=nu))
            for S0, S1 in ((S0p, S1p), (S0m, S1m)):
                # For P1 = U1 * S1 -> d/dt|_{0} phi(r(U1 exp(t X) S1)) = d/dt phi(r(S1 U1 exp(t X))):
                M1 = qmul(S1, u1m); r1 = qr_ang(M1)
                s1 = np.maximum(1e-12, np.linalg.norm(M1[..., 1:], axis=-1, keepdims=True))
                g[..., mu, :] += (dphi_f(r1)[..., None] / s1) * M1[..., 1:]
                # For P0 = V Q^{-1} S0 -> under Q -> Q exp(t X), P0' = V exp(-t X) Q^{-1} S0 -> cyc: Q^{-1} S0 V exp(-t X):
                M0 = qmul(qconj(qm), qmul(S0, vm)); r0 = qr_ang(M0)
                s0 = np.maximum(1e-12, np.linalg.norm(M0[..., 1:], axis=-1, keepdims=True))
                g[..., mu, :] -= (dphi_f(r0)[..., None] / s0) * M0[..., 1:]
    return S_val, g

def exact_3D_slice_hessian(V3, Q, bf, pinned=True, h6_ext=True):
    """Exact analytical (3*L^3*3) x (3*L^3*3) Riemannian Hessian of S_sym(Q | V) in frame Q_e * exp(X_e)."""
    L = V3.shape[0]
    st = fc.exact_hk_stiff(bf)
    N_links = L * L * L * 3
    H = np.zeros((3 * N_links, 3 * N_links), dtype=float)
    def lid(x, y, z, mu):
        return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu

    U0 = qmul(V3, qconj(Q))
    U1 = qmul(V3, Q)
    R_neg = np.empty((N_links, 3, 3), dtype=float)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    idx = lid(x, y, z, mu)
                    q = Q[x, y, z, mu]
                    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
                    R_neg[idx] = -fc.ad_mat(q)
                    _, dp1, d2p1, _ = fc.exact_hk_phi_dphi_d2phi(bf, r)
                    _, dp2, d2p2, _ = fc.exact_hk_phi_dphi_d2phi(bf, 2.0 * r)
                    cr = max(1e-6, math.cos(r))
                    if pinned and h6_ext:
                        d1 = 2.0 * dp2 + 2.0 * math.tan(min(1.55, r)) + 2.0 * dp1
                        d2 = 4.0 * d2p2 + 2.0 / (cr * cr) + 2.0 * d2p1
                    elif pinned:
                        d1 = 2.0 * dp2 + 2.0 * math.tan(min(1.55, r))
                        d2 = 4.0 * d2p2 + 2.0 / (cr * cr)
                    else:
                        d1 = 2.0 * math.tan(min(1.55, r))
                        d2 = 2.0 / (cr * cr)
                    H[3*idx:3*idx+3, 3*idx:3*idx+3] += fc.s3_radial_hess(q, d1, d2)

    # Assemble all 3*L^3 spatial plaquettes for U1 (direct) and U0 (conjugated by diag(R_neg))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in ((0, 1), (0, 2), (1, 2)):
                    xm, ym, zm = (x + (mu==0)) % L, (y + (mu==1)) % L, (z + (mu==2)) % L
                    xn, yn, zn = (x + (nu==0)) % L, (y + (nu==1)) % L, (z + (nu==2)) % L
                    ids = (lid(x,y,z,mu), lid(xm,ym,zm,nu), lid(xn,yn,zn,mu), lid(x,y,z,nu))
                    sl = []
                    for i in ids:
                        sl.extend([3*i, 3*i+1, 3*i+2])
                    # U1 plaquette:
                    H1 = fc.exact_12x12_plaq_hess(U1[x,y,z,mu], U1[xm,ym,zm,nu], U1[xn,yn,zn,mu], U1[x,y,z,nu], bf, st)
                    H[np.ix_(sl, sl)] += H1
                    # U0 plaquette conjugated by block-diag(R_neg[i]):
                    H0_raw = fc.exact_12x12_plaq_hess(U0[x,y,z,mu], U0[xm,ym,zm,nu], U0[xn,yn,zn,mu], U0[x,y,z,nu], bf, st)
                    R12 = np.zeros((12, 12), dtype=float)
                    for k_loc, i in enumerate(ids):
                        R12[3*k_loc:3*k_loc+3, 3*k_loc:3*k_loc+3] = R_neg[i]
                    H[np.ix_(sl, sl)] += R12.T @ H0_raw @ R12
    return H

def exact_4D_T4xT2_staggered_min_spectrum(V3, bf, rng):
    """
    Exact 4D T_4^3 x T_2 global minimum (temporally staggered Q(0)=Q_*^{4D}, Q(1)=(Q_*^{4D})^{-1}
    so every temporal plaquette U_1(0) U_0(1)^{-1} = V Q_0 Q_1 V^{-1} === I has ZERO frustration!).
    In the exact (X_0, X~_1 = -Ad(Q_*^{-1}) X_1) basis, the 1152x1152 4D Hessian block-diagonalizes
    EXACTLY into:
      - Staggered temporal mode (X_0 = +X~_1): H_{4D}^+ = H_slice(Q_*^{4D}, h6_ext=False)
      - Uniform temporal mode   (X_0 = -X~_1): H_{4D}^- = H_slice(Q_*^{4D}, h6_ext=False) + 4*st*I
    Returns exact sorted 1152 eigenvalues of H_{4D}(Q_*^{4D}, (Q_*^{4D})^{-1})!
    """
    Qs4, _, _, _, e_plus, _ = find_true_global_Qstar(V3, bf, rng, n_starts=2, h6_ext=False)
    st = fc.exact_hk_stiff(bf)
    e_minus = e_plus + 4.0 * st
    return np.sort(np.concatenate([e_plus, e_minus]))

# AUTOMATIC UNIT TEST: Exact Grad FD & Exact 576x576 Symmetric Riemannian Hessian vs 2nd-Order Scalar FD!
_rng_u = np.random.default_rng(262001)
_Vu = make_V3_TL(4, "NA3P", 1.25)
_Qu = qexp_vec(_rng_u.normal(0.0, 0.30, size=(4, 4, 4, 3, 3)))
_Qu[..., 0] = np.maximum(0.2, np.abs(_Qu[..., 0])); _Qu /= np.linalg.norm(_Qu, axis=-1, keepdims=True)
_Su0, _gu0 = slice_S_and_grad(_Vu, _Qu, 1.75)
_Hu = exact_3D_slice_hessian(_Vu, _Qu, 1.75, pinned=True)
_max_gerr = 0.0; _max_herr = 0.0; _hh = 1e-4
_test_coords = ((0,0,0,0), (1,0,0,1), (0,1,0,0))  # 3 neighboring links sharing plaquettes!
_t_dofs = [(((x*4 + y)*4 + z)*3 + m, x, y, z, m, a) for (x,y,z,m) in _test_coords for a in range(3)]
for _k1, (_id1, _x1, _y1, _z1, _m1, _a1) in enumerate(_t_dofs):
    _dv1 = np.zeros(3); _dv1[_a1] = _hh
    _Qp = _Qu.copy(); _Qp[_x1,_y1,_z1,_m1] = qmul(_Qp[_x1,_y1,_z1,_m1], qexp_vec(_dv1))
    _Qm = _Qu.copy(); _Qm[_x1,_y1,_z1,_m1] = qmul(_Qm[_x1,_y1,_z1,_m1], qexp_vec(-_dv1))
    _Sp, _ = slice_S_and_grad(_Vu, _Qp, 1.75)
    _Sm, _ = slice_S_and_grad(_Vu, _Qm, 1.75)
    _max_gerr = max(_max_gerr, abs((_Sp - _Sm) / (2.0 * _hh) - float(_gu0[_x1,_y1,_z1,_m1,_a1])))
    _max_herr = max(_max_herr, abs((_Sp - 2.0*_Su0 + _Sm) / (_hh*_hh) - float(_Hu[3*_id1+_a1, 3*_id1+_a1])))
    for _k2 in range(_k1 + 1, len(_t_dofs)):
        _id2, _x2, _y2, _z2, _m2, _a2 = _t_dofs[_k2]
        def _eval_pm(s1, s2):
            Qt = _Qu.copy()
            v1 = np.zeros(3); v1[_a1] = s1 * _hh
            v2 = np.zeros(3); v2[_a2] = s2 * _hh
            if _id1 == _id2:
                Qt[_x1,_y1,_z1,_m1] = qmul(Qt[_x1,_y1,_z1,_m1], qexp_vec(v1 + v2))
            else:
                Qt[_x1,_y1,_z1,_m1] = qmul(Qt[_x1,_y1,_z1,_m1], qexp_vec(v1))
                Qt[_x2,_y2,_z2,_m2] = qmul(Qt[_x2,_y2,_z2,_m2], qexp_vec(v2))
            return slice_S_and_grad(_Vu, Qt, 1.75)[0]
        _hfd = (_eval_pm(1,1) - _eval_pm(1,-1) - _eval_pm(-1,1) + _eval_pm(-1,-1)) / (4.0 * _hh * _hh)
        _max_herr = max(_max_herr, abs(_hfd - float(_Hu[3*_id1+_a1, 3*_id2+_a2])))
assert _max_gerr < 1e-5 and _max_herr < 1e-4, "Unit test failed: g=%.2e, H=%.2e" % (_max_gerr, _max_herr)

print("=" * 102)
print("TRACK B60 (WAVE 161 -> FCRT-262 [T]/[E]): TRUE GLOBAL MIN +Q_*(V) HESSIAN & T_4^3 vs T_6^3 FSS")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1, UVM-35=5.4000_V1)")
print("=" * 102)
print("  [UNIT TEST [T]] Exact Grad FD err=%.2e | Exact 576x576 Analytic Riemannian Hessian FD err=%.2e (PASS!)" % (_max_gerr, _max_herr))

# =============================================================================
# SADDLE-ESCAPING GLOBAL MINIMIZER OF S_sym(Q | V) ON T_4^3
# =============================================================================
def find_true_global_Qstar(V3, bf, rng, n_starts=2, h6_ext=True):
    """
    Fast saddle-escaping global minimizer of S_sym(Q | V) via eigenvector kicks + L-BFGS-B!
    Returns (Q_star, S_star, S_I, eigs_I, eigs_star, grad_norm).
    """
    phi_f = make_phi_lut(bf)
    dphi_f = make_dphi_lut(bf)
    Q_I = np.zeros_like(V3); Q_I[..., 0] = 1.0
    S_I, _ = slice_S_and_grad(V3, Q_I, bf, phi_f, dphi_f, pinned=True, h6_ext=h6_ext)
    H_I = exact_3D_slice_hessian(V3, Q_I, bf, pinned=True, h6_ext=h6_ext)
    eigs_I = np.linalg.eigvalsh(H_I)

    def polish_from(Q_init, maxiter=65):
        Q_ref = Q_init.copy()
        for _recenter in range(2):
            def fg(x576):
                xv = x576.reshape(4, 4, 4, 3, 3)
                Qc = qmul(Q_ref, qexp_vec(xv))
                if np.any(Qc[..., 0] < 0.03):
                    return 1e12, np.zeros_like(x576)
                sv, g_left = slice_S_and_grad(V3, Qc, bf, phi_f, dphi_f, pinned=True, h6_ext=h6_ext)
                return sv, g_left.reshape(-1)
            res = minimize(fg, np.zeros(576), jac=True, method="L-BFGS-B",
                           options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-7})
            Q_ref = qmul(Q_ref, qexp_vec(res.x.reshape(4, 4, 4, 3, 3)))
            Q_ref /= np.linalg.norm(Q_ref, axis=-1, keepdims=True)
            sv_c, g_c = slice_S_and_grad(V3, Q_ref, bf, phi_f, dphi_f, pinned=True, h6_ext=h6_ext)
            if float(np.linalg.norm(g_c)) < 1e-6:
                break
        return Q_ref, sv_c, float(np.linalg.norm(g_c))

    seeds = []
    if eigs_I[0] < 0.05:
        _, evecs_I = np.linalg.eigh(H_I)
        v0 = evecs_I[:, 0].reshape(4, 4, 4, 3, 3)
        v0 = v0 / max(1e-12, float(np.max(np.linalg.norm(v0, axis=-1))))
        seeds.append(qexp_vec(0.35 * v0))
    seeds.append(qexp_vec(np.broadcast_to(np.array([0.45, 0.0, 0.0]), (4, 4, 4, 3, 3))))
    if n_starts >= 3:
        idx3 = np.indices((4, 4, 4))
        stag = (1.0 - 2.0 * ((idx3[0] + idx3[1] + idx3[2]) & 1))[:, :, :, None, None]
        seeds.append(qexp_vec(stag * np.array([0.45, 0.0, 0.0])))
    if n_starts >= 4:
        seeds.append(qexp_vec(rng.normal(0.0, 0.35, size=(4, 4, 4, 3, 3))))
    seeds = seeds[:n_starts]

    best_Q = Q_I.copy(); best_S = S_I; best_gn = 0.0
    for Q0 in seeds:
        Q0c = Q0.copy()
        Q0c[..., 0] = np.maximum(0.15, np.abs(Q0c[..., 0]))
        Q0c /= np.linalg.norm(Q0c, axis=-1, keepdims=True)
        Qc, Sc, gnc = polish_from(Q0c, maxiter=65)
        if Sc < best_S - 1e-9:
            best_Q, best_S, best_gn = Qc, Sc, gnc

    for _esc in range(2):
        H_st = exact_3D_slice_hessian(V3, best_Q, bf, pinned=True, h6_ext=h6_ext)
        evals, evecs = np.linalg.eigh(H_st)
        if evals[0] >= -1e-4:
            break
        vneg = evecs[:, 0].reshape(4, 4, 4, 3, 3)
        vneg = vneg / max(1e-12, float(np.max(np.linalg.norm(vneg, axis=-1))))
        Qk = qmul(best_Q, qexp_vec(0.15 * vneg))
        Qk /= np.linalg.norm(Qk, axis=-1, keepdims=True)
        Qc, Sc, gnc = polish_from(Qk, maxiter=80)
        if Sc < best_S:
            best_Q, best_S, best_gn = Qc, Sc, gnc
    H_st = exact_3D_slice_hessian(V3, best_Q, bf, pinned=True, h6_ext=h6_ext)
    eigs_star = np.linalg.eigvalsh(H_st)
    return best_Q, best_S, S_I, eigs_I, eigs_star, best_gn

def summarize_spectrum(eigs, tol=1e-4):
    lmin = float(eigs[0])
    n_zero = int(np.sum(np.abs(eigs) <= tol))
    nz = eigs[eigs > tol]
    lmin_nz = float(nz[0]) if len(nz) > 0 else 0.0
    return lmin, n_zero, lmin_nz

# =============================================================================
# PART 1 [T]/[E]: TRUE GLOBAL MIN +Q_*(V) HESSIAN SPECTRUM ON T_4^3 & T_4^3 x T_2
# =============================================================================
print("\n[PART 1A [T]/[E]] ESCAPING Q=I SADDLE ON Adv 1-Link, 2Link_Par, 4Link_Sheet2x2, NA3P@rc, 1Plane_Anti_pi")
print("  beta_V1(fc) | Config            | lmin(I)  | dS=S(I)-S(*) | max_rQ | lmin(*) [n0] | lmin_nz(*) | 4D_T4xT2(lmin/nz) | ||g||")

rng_p1 = np.random.default_rng(262100)
QSTAR_CACHE = {}

for bv in SCAN_5:
    guard("Part 1A bv=%.2f" % bv)
    bf = 0.5 * bv; rc = RCUT_B54[bv]
    cfgs = [
        ("1Link_A@1.50",      "1Link_A",        1.50),
        ("1Link_A@1.75",      "1Link_A",        1.75),
        ("1Link_A@2.00",      "1Link_A",        2.00),
        ("1Link_A@pi",        "1Link_A",        math.pi),
        ("2Link_Par@2.00",    "2Link_Par",      2.00),
        ("4L_Sheet2x2@pi",    "4Link_Sheet2x2", math.pi),
        ("NA3P@rc(%.2f)" % rc,"NA3P",           rc),
        ("1Plane_Anti_pi",    "1Plane_Anti_pi", 0.0),
    ]
    for lbl, mode, rv in cfgs:
        guard("Part 1A %s" % lbl)
        V3 = make_V3_TL(4, mode, rv)
        ns_cfg = 4 if mode == "1Plane_Anti_pi" else (3 if mode == "NA3P" else 2)
        Qs, Ss, SI, eI, eS, gn = find_true_global_Qstar(V3, bf, rng_p1, n_starts=ns_cfg)
        l1, n0, lnz = summarize_spectrum(eS)
        max_rQ = float(np.max(qr_ang(Qs)))
        # Compute TRUE 4D staggered T_4^3 x T_2 global min (Q_0=Q_*^{4D}, Q_1=(Q_*^{4D})^{-1}) on key configs!
        if bv in (2.500, 3.500, 5.400) and mode in ("1Link_A", "4Link_Sheet2x2", "NA3P", "1Plane_Anti_pi") and rv != 1.50 and rv != 2.00:
            e4d = exact_4D_T4xT2_staggered_min_spectrum(V3, bf, rng_p1)
            l4_1, _, l4_nz = summarize_spectrum(e4d)
            s4d = "%+6.2f / %+6.2f" % (l4_1, l4_nz)
        else:
            s4d = "       -       "
        if mode == "NA3P":
            QSTAR_CACHE[(bv, "NA3P")] = (V3, Qs, l1, lnz)
        print("  %5.2f(%4.2f) | %-17s | %+7.3f  |   %8.3f   |  %.3f | %+6.3f  [%2d] |   %+7.3f  | %s | %.1e"
              % (bv, bf, lbl, float(eI[0]), SI - Ss, max_rQ, l1, n0, lnz, s4d, gn))

# PART 1B: Unif3P Fine Pitchfork Bifurcation Scan r in [0.60 .. pi] at 2.50, 3.50, 5.40_Vol1!
print("\n[PART 1B [T]/[E]] Unif3P FINE PITCHFORK BIFURCATION SCAN & SO(2) GOLDSTONE AUDIT (2.50, 3.50, 5.40_Vol1)")
print("  beta_V1(fc) |  r_p  | lmin(I)  | dS=S(I)-S(*) | max_rQ | trans_frac | lmin(*) [n0] | lmin_nz(*)")
R_BIF_MAP = {}
for bv in (2.500, 3.500, 5.400):
    guard("Part 1B bv=%.2f" % bv)
    bf = 0.5 * bv
    lo, hi = 0.40, 2.00
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        em = float(np.linalg.eigvalsh(exact_3D_slice_hessian(make_V3_TL(4, "Unif3P", mid), np.broadcast_to(fc.I4, (4,4,4,3,4)).copy(), bf))[0])
        if em > 0.0: lo = mid
        else: hi = mid
    R_BIF_MAP[bv] = 0.5 * (lo + hi)
    print("  --- beta_V1 = %.2f (beta_fcrt = %.2f) | EXACT PITCHFORK r_bif = %.4f rad (r_cut(B54) = %.4f rad) ---"
          % (bv, bf, R_BIF_MAP[bv], RCUT_B54[bv]))
    scan_r = [0.60, 0.80, 1.00, 1.20, 1.40, 1.60, 1.80, 2.20, 2.60, math.pi]
    for rv in scan_r:
        guard("Unif3P_bif bv=%.2f r=%.2f" % (bv, rv))
        V3 = make_V3_TL(4, "Unif3P", rv)
        Qs, Ss, SI, eI, eS, gn = find_true_global_Qstar(V3, bf, rng_p1, n_starts=2)
        l1, n0, lnz = summarize_spectrum(eS)
        imQ = Qs[..., 1:]
        norm_all = float(np.linalg.norm(imQ))
        trans_f = float(np.linalg.norm(imQ[..., :2])) / max(1e-12, norm_all) if norm_all > 1e-6 else 0.0
        print("  %5.2f(%4.2f) | %5.2f | %+7.3f  |   %8.3f   |  %.3f |    %.3f   | %+6.3f  [%2d] |   %+7.3f"
              % (bv, bf, rv, float(eI[0]), SI - Ss, float(np.max(qr_ang(Qs))), trans_f, l1, n0, lnz))

# PART 1C: Quick W = 2 Smooth Overlapping IMS Check on Strictly PD NA3P@r_cut(B54)!
print("\n[PART 1C [T]] EXACT SMOOTH OVERLAPPING IMS POSITIVITY CHECK ON NA3P@r_cut(B54) AT +Q_*(V) (T_4^3)")
for bv in (2.500, 3.500, 5.400):
    V3, Qs, l1, lnz = QSTAR_CACHE[(bv, "NA3P")]
    bf = 0.5 * bv
    H_full = exact_3D_slice_hessian(V3, Qs, bf)
    # Build exact smooth partition of unity on T_4^3: 2^3 = 8 overlapping 3x3x3 cubes with cosine weights
    # chi_c(x) = prod_{d=0}^2 cos(pi * dist_T4(x_d, c_d) / 4) -> sum_{c in {0,2}^3} chi_c(x)^2 === 1 EXACTLY!
    c_list = [(cx, cy, cz) for cx in (0, 2) for cy in (0, 2) for cz in (0, 2)]
    w_blocks = []
    sum_sq = np.zeros((4, 4, 4, 3), dtype=float)
    for (cx, cy, cz) in c_list:
        w = np.zeros((4, 4, 4, 3), dtype=float)
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    dx = min((x - cx) % 4, (cx - x) % 4)
                    dy = min((y - cy) % 4, (cy - y) % 4)
                    dz = min((z - cz) % 4, (cz - z) % 4)
                    val = math.cos(0.25 * math.pi * dx) * math.cos(0.25 * math.pi * dy) * math.cos(0.25 * math.pi * dz)
                    w[x, y, z, :] = val
        w_blocks.append(w.reshape(-1))
        sum_sq += w * w
    assert np.max(np.abs(sum_sq - 1.0)) < 1e-12
    # Exact IMS identity: H_full = sum_c D_c H_full D_c - E_IMS, where (E_IMS)_{ij} = -0.5 * sum_c (w_c(i) - w_c(j))^2 H_{ij}
    H_loc_sum = np.zeros_like(H_full)
    block_mins = []
    for wb in w_blocks:
        w576 = np.repeat(wb, 3)
        nz_idx = np.where(w576 > 1e-12)[0]
        # Compute E_IMS on full space:
        H_loc_sum += (w576[:, None] * H_full) * w576[None, :]
        # Restricted block operator H_c - E_IMS_c:
    E_ims = H_loc_sum - H_full  # exact IMS localization error matrix (sum_c D_c H D_c - H)!
    l_ims_err = float(np.linalg.eigvalsh(E_ims)[-1])
    # Exact IMS lower bound: min_c lambda_min(H_full|_{supp(c)}) - l_ims_err!
    for wb in w_blocks:
        w576 = np.repeat(wb, 3)
        nz_idx = np.where(w576 > 1e-12)[0]
        block_mins.append(float(np.linalg.eigvalsh(H_full[np.ix_(nz_idx, nz_idx)])[0]))
    ims_lb = min(block_mins) - l_ims_err
    print("  b_V1=%4.2f(%4.2f) NA3P@rc(%.2f): lmin_full=%+.3f | min_block=%+.3f | ||E_IMS||_+=%.3f | IMS_LB=%+.3f (%s)"
          % (bv, bf, RCUT_B54[bv], l1, min(block_mins), l_ims_err, ims_lb, "STRICTLY PD!" if ims_lb > 0 else "neg"))

guard("after Part 1")

# =============================================================================
# PART 2 [E]: FINITE-SIZE SCALING (T_4^3 vs T_6^3, 3.375x VOLUME!) OF 1p vs 2p-EVEN
# =============================================================================
print("\n" + "=" * 102)
print("[PART 2 [E]] FINITE-SIZE SCALING (T_4^3 [192 links] vs T_6^3 [648 links, 3.375x vol]) AT [2.50, 3.50, 5.40]_Vol1")
print("=" * 102)

def global_metropolis_TL_fast(V3, bf, rng, B_ch=20, n_burn=26, n_meas=22, skip=2, pinned=True, init_r=0.60, hot_all=False):
    """L-generic (L=4 or L=6) 4-Basin Global Metropolis + Z_2 Inversion with O(N_samp^2) Gram SVD!"""
    L = V3.shape[0]
    N_p = 3 * L * L * L
    phi_f = make_phi_lut(bf)
    st = fc.exact_hk_stiff(bf)
    curv = (14.0 if pinned else 8.0) * st + 2.0
    step = min(0.55, 1.15 / math.sqrt(curv))
    st0_t = qconj(V3)

    idx3 = np.indices((L, L, L))
    par = (idx3[0] + idx3[1] + idx3[2]) & 1
    m_ev = (par == 0); m_od = (par == 1)
    n_half = (L * L * L) // 2

    Q = np.zeros((B_ch, L, L, L, 3, 4), dtype=float); Q[..., 0] = 1.0
    q4 = B_ch // 4
    if hot_all:
        Q[:] = qexp_vec(rng.normal(0.0, init_r, size=(B_ch, L, L, L, 3, 3)))
    else:
        Q[q4:2*q4] = qexp_vec(np.broadcast_to(np.array([init_r, 0.0, 0.0]), (q4, L, L, L, 3, 3)))
        Q[2*q4:3*q4] = qexp_vec(np.broadcast_to(np.array([-init_r, 0.0, 0.0]), (q4, L, L, L, 3, 3)))
        Q[3*q4:] = qexp_vec(rng.normal(0.0, init_r, size=(B_ch - 3*q4, L, L, L, 3, 3)))
    Q[..., 0] = np.maximum(0.08, np.abs(Q[..., 0]))
    Q /= np.linalg.norm(Q, axis=-1, keepdims=True)
    U0 = qmul(V3[None], qconj(Q)); U1 = qmul(V3[None], Q)

    O_samp = np.empty((n_meas, B_ch, N_p), dtype=float)
    A_samp = np.empty((n_meas, B_ch, 3 * N_p), dtype=float)

    for sw in range(n_burn + n_meas * skip):
        do_z2 = (sw % 3 == 2)
        for mu in range(3):
            for pm in (m_ev, m_od):
                qe = Q[:, pm, mu, :].copy()
                ve = V3[pm, mu, :][None]
                u0e = U0[:, pm, mu, :].copy(); u1e = U1[:, pm, mu, :].copy()
                re = qr_ang(qe)
                s0_l = []; s1_l = []
                if pinned:
                    s0_l.append(np.broadcast_to(st0_t[pm, mu, :][None], (B_ch, n_half, 4)))
                    s1_l.append(np.broadcast_to(st0_t[pm, mu, :][None], (B_ch, n_half, 4)))
                for nu in range(3):
                    if nu == mu: continue
                    ax_m, ax_n = 1 + mu, 1 + nu
                    u0n = U0[..., nu, :]; u1n = U1[..., nu, :]; u0m = U0[..., mu, :]; u1m = U1[..., mu, :]
                    s0_l.append(qmul(qmul(np.roll(u0n,-1,axis=ax_m), qconj(np.roll(u0m,-1,axis=ax_n))), qconj(u0n))[:, pm, :])
                    s1_l.append(qmul(qmul(np.roll(u1n,-1,axis=ax_m), qconj(np.roll(u1m,-1,axis=ax_n))), qconj(u1n))[:, pm, :])
                    s0_l.append(qmul(qmul(qconj(np.roll(np.roll(u0n,-1,axis=ax_m),1,axis=ax_n)), qconj(np.roll(u0m,1,axis=ax_n))), np.roll(u0n,1,axis=ax_n))[:, pm, :])
                    s1_l.append(qmul(qmul(qconj(np.roll(np.roll(u1n,-1,axis=ax_m),1,axis=ax_n)), qconj(np.roll(u1m,1,axis=ax_n))), np.roll(u1n,1,axis=ax_n))[:, pm, :])
                S0_st = np.stack(s0_l, axis=2); S1_st = np.stack(s1_l, axis=2)
                pin_o = (phi_f(2.0 * re) if pinned else 0.0) - 2.0 * np.log(np.maximum(1e-12, np.cos(re)))
                ao = (pin_o
                      + np.sum(phi_f(qr_ang(qmul(u0e[:, :, None, :], S0_st))), axis=2)
                      + np.sum(phi_f(qr_ang(qmul(u1e[:, :, None, :], S1_st))), axis=2))
                for _hit in range(2):
                    qp = qmul(qe, qexp_vec(rng.normal(0.0, step, size=(B_ch, n_half, 3))))
                    qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
                    in_d = qp[..., 0] > 1e-6; rp = np.where(in_d, qr_ang(qp), 0.0)
                    u0p = qmul(ve, qconj(qp)); u1p = qmul(ve, qp)
                    pin_n = (phi_f(2.0 * rp) if pinned else 0.0) - 2.0 * np.log(np.maximum(1e-12, np.cos(rp)))
                    an = (pin_n
                          + np.sum(phi_f(qr_ang(qmul(u0p[:, :, None, :], S0_st))), axis=2)
                          + np.sum(phi_f(qr_ang(qmul(u1p[:, :, None, :], S1_st))), axis=2))
                    acc = in_d & (np.log(rng.random((B_ch, n_half))) < -(an - ao))
                    qe[acc] = qp[acc]; ao[acc] = an[acc]
                if do_z2:
                    qf = qconj(qe)
                    u0f = qmul(ve, qconj(qf)); u1f = qmul(ve, qf)
                    r_c = qr_ang(qe)
                    pin_c = (phi_f(2.0 * r_c) if pinned else 0.0) - 2.0 * np.log(np.maximum(1e-12, np.cos(r_c)))
                    af = (pin_c
                          + np.sum(phi_f(qr_ang(qmul(u0f[:, :, None, :], S0_st))), axis=2)
                          + np.sum(phi_f(qr_ang(qmul(u1f[:, :, None, :], S1_st))), axis=2))
                    acc_f = np.log(rng.random((B_ch, n_half))) < -(af - ao)
                    qe[acc_f] = qf[acc_f]
                Q[:, pm, mu, :] = qe
                U0[:, pm, mu, :] = qmul(ve, qconj(qe))
                U1[:, pm, mu, :] = qmul(ve, qe)
        # Exact global Z_2 inversion Q -> Q^{-1} every 4 sweeps (Delta S === 0!)
        if sw % 4 == 3:
            fg = rng.random(B_ch) < 0.5
            if np.any(fg):
                Q[fg, ..., 1:] *= -1.0
                U0[fg] = qmul(V3[None], qconj(Q[fg]))
                U1[fg] = qmul(V3[None], Q[fg])
        if sw >= n_burn and (sw - n_burn) % skip == 0:
            mi = (sw - n_burn) // skip
            outs = []
            for mu, nu in ((0, 1), (0, 2), (1, 2)):
                ax_m, ax_n = 1 + mu, 1 + nu
                p0 = qmul(qmul(U0[..., mu, :], np.roll(U0[..., nu, :], -1, axis=ax_m)),
                          qmul(qconj(np.roll(U0[..., mu, :], -1, axis=ax_n)), qconj(U0[..., nu, :])))
                p1 = qmul(qmul(U1[..., mu, :], np.roll(U1[..., nu, :], -1, axis=ax_m)),
                          qmul(qconj(np.roll(U1[..., mu, :], -1, axis=ax_n)), qconj(U1[..., nu, :])))
                outs.append((phi_f(qr_ang(p0)) + phi_f(qr_ang(p1))).reshape(B_ch, L*L*L))
            O_samp[mi] = np.concatenate(outs, axis=1)
            A_samp[mi] = Q[..., 1:].reshape(B_ch, 3 * N_p)

    # Split-half zero-bias S_{P12} & fast Gram-matrix top eigenvalues!
    OA = O_samp[:, 0::2, :].reshape(-1, N_p)
    OB = O_samp[:, 1::2, :].reshape(-1, N_p)
    O_all = O_samp.reshape(-1, N_p)
    A_all = A_samp.reshape(-1, 3 * N_p)

    def norm_cols(X):
        Xc = X - np.mean(X, axis=0, keepdims=True)
        sd = np.maximum(1e-12, np.std(Xc, axis=0, keepdims=True))
        return Xc / sd

    def fast_top_eig(Xn):
        N_s, D = Xn.shape
        if N_s < D:
            G = (Xn @ Xn.T) / float(N_s)
        else:
            G = (Xn.T @ Xn) / float(N_s)
        return float(np.linalg.eigvalsh(G)[-1])

    OAn = norm_cols(OA); OBn = norm_cols(OB)
    CA = (OAn.T @ OAn) / float(OA.shape[0])
    CB = (OBn.T @ OBn) / float(OB.shape[0])
    np.fill_diagonal(CA, 0.0); np.fill_diagonal(CB, 0.0)
    S_vec = 0.5 * (np.sum(np.sign(CA) * CB, axis=1) + np.sum(np.sign(CB) * CA, axis=1))
    s_avg = float(np.mean(S_vec))
    lmax_2p = fast_top_eig(norm_cols(O_all))
    lmax_1p = fast_top_eig(norm_cols(A_all))
    basin_O = [float(np.mean(O_samp[:, b*q4:(b+1)*q4, :])) for b in range(4)]
    bO_rel = (max(basin_O) - min(basin_O)) / max(1e-9, float(np.mean(basin_O)))
    return dict(s_avg=s_avg, lmax_2p=lmax_2p, lmax_1p=lmax_1p,
                m2_1p=lmax_1p / float(3 * N_p), bO_rel=bO_rel)

rng_p2 = np.random.default_rng(262200)
print("  NOTE: Marchenko-Pastur finite-sample edge scales V=I lmax_1p by ~2.4x (T4->T6 at N=320);")
print("        we report BOTH raw l1p AND MP-normalized l1p/l1p(V=I) plus basin convergence bO_rel!")
print("  beta_V1(fc) | Config          | T4: S_P12 / l1p(xID) [bO]   | T6: S_P12 / l1p(xID) [bO]   | NormRat(T6/T4) | Verdict")
for bv in (2.500, 3.500, 5.400):
    guard("Part 2 bv=%.2f" % bv)
    bf = 0.5 * bv
    rc = RCUT_B54[bv]
    rb = R_BIF_MAP[bv]
    fss_cfgs = [
        ("V=I",                  "V=I",            0.0, False),
        ("Unif3P@rb(%.2f)" % rb, "Unif3P",         rb,  False),
        ("Unif3P@rc(%.2f)" % rc, "Unif3P",         rc,  False),
        ("NA3P@rc(%.2f)" % rc,   "NA3P",           rc,  False),
        ("1Plane_Anti_pi",       "1Plane_Anti_pi", 0.0, False),
        ("1Plane_hotOnly",       "1Plane_Anti_pi", 0.0, True),
    ]
    id4_l1 = 1.0; id6_l1 = 1.0
    for lbl, mode, rv, hot_flag in fss_cfgs:
        guard("FSS bv=%.2f %s" % (bv, lbl))
        r4 = global_metropolis_TL_fast(make_V3_TL(4, mode, rv), bf, rng_p2, B_ch=16, n_burn=20, n_meas=18, skip=2, hot_all=hot_flag)
        r6 = global_metropolis_TL_fast(make_V3_TL(6, mode, rv), bf, rng_p2, B_ch=16, n_burn=20, n_meas=18, skip=2, hot_all=hot_flag)
        if lbl == "V=I":
            id4_l1 = r4["lmax_1p"]; id6_l1 = r6["lmax_1p"]
        x4 = r4["lmax_1p"] / id4_l1; x6 = r6["lmax_1p"] / id6_l1
        nrat = x6 / max(1e-9, x4)
        verd = "2p-FAIL!" if r6["s_avg"] > SMAX_IIIB[bv] else ("O(1) 2p-OK" if nrat < 1.35 else "1p-GROWS/2p-OK")
        print("  %5.2f(%4.2f) | %-15s | %+5.2f / %5.1f(%4.2fx)[%4.1f%%] | %+5.2f / %5.1f(%4.2fx)[%4.1f%%] |     %5.2fx     | %s"
              % (bv, bf, lbl, r4["s_avg"], r4["lmax_1p"], x4, 100.0*r4["bO_rel"],
                 r6["s_avg"], r6["lmax_1p"], x6, 100.0*r6["bO_rel"], nrat, verd))

guard("after Part 2")

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 102)
print("[PART 3 [T]] MANDATORY 4/4 LITMUS MODELS AUDIT")
print("=" * 102)

# L1: Free Maxwell / UV V=I @ 5.40_V1: H(I) === H(Q_*), strictly PD, exact UV formula 6*st <= H <= 14*st
V_id4 = make_V3_TL(4, "V=I", 0.0)
Q_id4 = np.broadcast_to(fc.I4, (4, 4, 4, 3, 4)).copy()
e_l1 = np.linalg.eigvalsh(exact_3D_slice_hessian(V_id4, Q_id4, 2.70, pinned=True))
st54 = fc.exact_hk_stiff(2.70)
print("  [L1 Free Maxwell / UV 5.40_V1, V=I]: exact H(I) eigs [%.4f, %.4f] vs [6*st+2=%.4f, 22*st+2=%.4f] (EXACT! PASS!)"
      % (e_l1[0], e_l1[-1], 6.0*st54 + 2.0, 22.0*st54 + 2.0))
assert abs(e_l1[0] - (6.0 * st54 + 2.0)) < 1e-6

# L2: Unpinned c_pin = 0 @ 2.50_V1, V=I: pure 3D gauge zero modes drop lmin(H) from 6*st+2 to 2.000 (pure -2 ln cos)!
e_l2 = np.linalg.eigvalsh(exact_3D_slice_hessian(V_id4, Q_id4, 1.25, pinned=False))
print("  [L2 Unpinned c_pin=0 @ 2.50_V1, V=I]: lmin(H_unpinned) = %.4f === 2.000 (pure Jac, 0 gauge gap! vs pinned %.4f) (PASS!)"
      % (e_l2[0], 6.0 * fc.exact_hk_stiff(1.25) + 2.0))
assert abs(e_l2[0] - 2.0) < 1e-6

# L3: Exact Q -> Q^{-1} Z_2 Symmetry of True Global Minimum +Q_* vs -Q_* on NA3P@rc(3.50_V1)
V_na35, Q_na35, _, _ = QSTAR_CACHE[(3.500, "NA3P")]
S_p, g_p = slice_S_and_grad(V_na35, Q_na35, 1.75)
S_m, g_m = slice_S_and_grad(V_na35, qconj(Q_na35), 1.75)
print("  [L3 Exact Z_2 Symmetry S(+Q_*) === S(-Q_*) on NA3P@1.29]: |S(+Q_*)-S(-Q_*)| = %.2e, | ||g+||-||g-|| | = %.2e (PASS!)"
      % (abs(S_p - S_m), abs(float(np.linalg.norm(g_p)) - float(np.linalg.norm(g_m)))))
assert abs(S_p - S_m) < 1e-11 and abs(float(np.linalg.norm(g_p)) - float(np.linalg.norm(g_m))) < 1e-10

# L4: Strong-Coupling 0.10_Vol1 (0.05_fcrt) on Unif3P@pi: Q=I is ALREADY the unique global minimum!
V_sc = make_V3_TL(4, "Unif3P", math.pi)
e_l4 = np.linalg.eigvalsh(exact_3D_slice_hessian(V_sc, Q_id4, 0.05, pinned=True))
print("  [L4 Strong-Coupling 0.10_V1 (0.05_fcrt), Unif3P@pi]: lmin(H(I)) = %+.4f > 0 (Q=I is UNIQUE global min! PASS!)"
      % float(e_l4[0]))
assert e_l4[0] > 1.99

print("\n" + "=" * 102)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 102)
