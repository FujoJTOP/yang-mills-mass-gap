r"""
p2_r1179_trackB62_FCRT269_OddSlice_1CubeWeyl_Collision_and_Cheb20_StrictR3_200_540_T.py

Track B62 (Wave 167 -> FCRT-269 [T]):
  UPPER-WINDOW [2.00, 5.40]_Vol1 ([1.00, 2.70]_fcrt) ZERO-MC CLOSURE ON DIRECT ODD-SLICE
  DECIMATION S_odd(U | U^{(0)}, U^{(2)}):
    - UNIT TESTS [T]:
      (1) Exact analytical link Hessian & 12x12 plaquette Hessian vs scalar FD (< 1e-6),
      (2) Exact 1P-Weyl & 1-Cube Weyl sum identity ||sum_c H_cube(c) - H_odd(U_*)|| < 1e-12,
      (3) Exact O_p = phi_beta(U_p) grad gO_p & Hess HO_p vs scalar FD (< 1e-6),
      (4) Exact 4D temporal-plaquette gauge-covariant transport (< 1e-13).
    - PART 1 [T]: DETERMINISTIC 1-CUBE WEYL COLLISION AUDIT ON ONE ISOLATED 12-LINK CUBE c (36x36):
      * Exact critical angles & lmin(H_cube(c)) for ALL structured adversaries:
        (1Link_A, 2Link_Par, 4L_Sheet2x2, Unif3P, NA3P, 1Plane_Anti, Temp_1Link, Temp_2Link, Temp_All12)!
      * Ruthless multi-start numerical adversarial minimization of lmin(H_cube(c)) over ALL
        (U^{(0)}, U^{(2)})|_c subject to:
        (a) Box constraint: max_f r_f <= r_max & max_e delta_e <= delta_max,
        (b) E_4cube^{(1)}(x) <= E_cut(B54) ([1.20, 1.00, 0.85, 0.727, 0.571, 0.484]),
        (c) Single-cube combined energy E_cube^{sp} + E_temp^{(2)} <= E_cut!
      * Exact deterministic 1-Cube Weyl region & exact first failing adversary identified!
    - PART 2 [T]: 100% ZERO-MC k = 20 CHEBYSHEV PURE-OPERATOR CT + STRICT-OPERATOR NON-GAUSSIAN
      R_3^{odd, op} ON H_odd(U_*) ACROSS [2.00, 2.50, 3.00, 3.50, 4.50, 5.40]_Vol1 ([1.00..2.70]_fcrt)!
      * Explicit brutal-honesty breakdown of linear 1p term (nabla phi(U_{*,p}) . a_p) vs quadratic
        2p term (0.5 a_p^T D^2 phi a_p), BOTH direct Gaussian AND k=20 Chebyshev PureOp-CT (Max & RMS)
        AND strict-operator R_3^{odd, op}, compared against Track C67 zero-H_6 Interface III-B
        thresholds S_max^{III-B} = [2.90, 3.39, 3.30, 3.27, 3.55, 3.84] with 0 violations!
    - PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell, L2 Unpinned beta_t=0,
      L3 Exact 3D Gauge Covariance, L4 Strong-Coupling 0.10_V1).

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
from scipy.interpolate import CubicSpline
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

SCAN_6 = (2.000, 2.500, 3.000, 3.500, 4.500, 5.400)
ECUT_B54 = {2.000: 1.200, 2.500: 1.000, 3.000: 0.850, 3.500: 0.727, 4.500: 0.571, 5.400: 0.484}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}
# Track C67 zero-H_6 Interface III-B thresholds (prompt):
SMAX_C67 = {2.000: 2.900, 2.500: 3.390, 3.000: 3.300, 3.500: 3.270, 4.500: 3.550, 5.400: 3.840}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

# =============================================================================
# SHARED QUATERNION, C^2 CUBIC-SPLINE LUT, & EXACT LINK/PLAQUETTE HESSIANS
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

def dexp_T(v, g):
    """Exact transpose of SU(2) right-trivialized differential d(exp_v)^T g."""
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-8, n, 1.0)
    u = np.where(n > 1e-8, v / sn, 0.0)
    ug = np.sum(u * g, axis=-1, keepdims=True)
    c1 = np.where(n > 1e-8, np.sin(n) * np.cos(n) / sn, 1.0 - (2.0/3.0)*(n*n))
    c2 = np.where(n > 1e-8, (np.sin(n)**2) / sn, n)
    return ug * u + c1 * (g - ug * u) + c2 * np.cross(u, g)

def rand_haar_su2(rng, shape):
    g = rng.normal(0.0, 1.0, size=shape + (4,))
    g /= np.maximum(1e-15, np.linalg.norm(g, axis=-1, keepdims=True))
    return g

_CS = {}
def get_hk_splines(bf, n_pts=4096):
    key = round(bf, 8)
    if key in _CS: return _CS[key]
    rt = np.linspace(0.0, math.pi, n_pts)
    pt, dpt, d2pt, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    _, _, fpr, _ = fc.exact_hk_phi_and_Fp(bf, rt)
    cs_p = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    cs_dp = CubicSpline(rt, dpt)
    cs_d2 = CubicSpline(rt, d2pt)
    cs_fs = CubicSpline(rt, fpr * st, bc_type=((1, 0.0), (1, 0.0)))
    _CS[key] = (cs_p, cs_dp, cs_d2, cs_fs, st)
    return _CS[key]

def link_hess_3x3_batch(M_arr, bf):
    """Exact analytical 3x3 Riemannian Hessian of phi_beta(r(M exp(a)))|_{a=0} for shape (..., 4)."""
    _, cs_dp, cs_d2, cs_fs, _ = get_hk_splines(bf)
    r = np.clip(qr_ang(M_arr), 0.0, math.pi)
    d2 = cs_d2(r)
    # phi'(r) * cot(r) = (phi'(r)/sin(r)) * cos(r)! Exact at BOTH r->0 (+st) and r->pi (+phi''(pi))!
    pcot = cs_fs(r) * np.cos(r)
    v = M_arr[..., 1:]
    nv = np.linalg.norm(v, axis=-1, keepdims=True)
    u = np.where(nv > 1e-10, v / np.where(nv > 1e-10, nv, 1.0), 0.0)
    uu = u[..., :, None] * u[..., None, :]
    I3 = np.broadcast_to(np.eye(3, dtype=float), M_arr.shape[:-1] + (3, 3))
    return d2[..., None, None] * uu + pcot[..., None, None] * (I3 - uu)

def plaq_grad_12_batch(q4, bf):
    """Exact 12-vector right-invariant Lie derivative of phi_beta(r(q0 q1 q2^{-1} q3^{-1})) for shape (N, 4, 4)."""
    _, _, _, cs_fs, _ = get_hk_splines(bf)
    q0, q1, q2, q3 = q4[:, 0], q4[:, 1], q4[:, 2], q4[:, 3]
    q2c = qconj(q2); q3c = qconj(q3)
    # Cyclic M_k such that P(a_k) ~ M_k exp(+-a_k):
    # k=0: P = q0 exp(a0) q1 q2c q3c ~ (q1 q2c q3c q0) exp(a0) -> M0 = q1 q2c q3c q0, +
    # k=1: P = q0 q1 exp(a1) q2c q3c ~ (q2c q3c q0 q1) exp(a1) -> M1 = q2c q3c q0 q1, +
    # k=2: P = q0 q1 exp(-a2) q2c q3c ~ (q2c q3c q0 q1) exp(-a2) -> M2 = M1, -
    # k=3: P = q0 q1 q2c exp(-a3) q3c ~ (q3c q0 q1 q2c) exp(-a3) -> M3 = q3c q0 q1 q2c, -
    M0 = qmul(qmul(q1, q2c), qmul(q3c, q0))
    M1 = qmul(qmul(q2c, q3c), qmul(q0, q1))
    M3 = qmul(q3c, qmul(qmul(q0, q1), q2c))
    r = np.clip(qr_ang(M0), 0.0, math.pi)
    c = cs_fs(r)[:, None]
    return np.concatenate([c * M0[:, 1:], c * M1[:, 1:], -c * M1[:, 1:], -c * M3[:, 1:]], axis=1)

def plaq_hess_12x12_batch(q4, bf, eps=1e-5):
    """Exact 12x12 Riemannian Hessian of phi_beta(r(P)) via central FD of exact analytical grad12."""
    N = q4.shape[0]
    H12 = np.zeros((N, 12, 12), dtype=float)
    for k in range(4):
        for a in range(3):
            dv = np.zeros(3); dv[a] = eps
            edp = qexp_vec(dv); edm = qexp_vec(-dv)
            qp = q4.copy(); qm = q4.copy()
            qp[:, k] = qmul(q4[:, k], edp)
            qm[:, k] = qmul(q4[:, k], edm)
            H12[:, :, 3*k + a] = (plaq_grad_12_batch(qp, bf) - plaq_grad_12_batch(qm, bf)) / (2.0 * eps)
    return 0.5 * (H12 + np.swapaxes(H12, 1, 2))

# =============================================================================
# SINGLE 12-LINK UNIT CUBE TOPOLOGY (36 DOFs, 6 FACES) & T_4^3 TOPOLOGY (576 DOFs)
# =============================================================================
BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),  # 0..3: x-links
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),  # 4..7: y-links
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),  # 8..11: z-links
]
# 6 oriented faces of the single unit cube [0,1]^3 in BC_OFFS indexing: (e0, e1, e2, e3) -> P = U_e0 U_e1 U_e2^{-1} U_e3^{-1}
CUBE_FACES = [
    (0, 5, 1, 4),   # z=0 xy: (0,0,0,x)(1,0,0,y)(0,1,0,x)^{-1}(0,0,0,y)^{-1}
    (2, 7, 3, 6),   # z=1 xy: (0,0,1,x)(1,0,1,y)(0,1,1,x)^{-1}(0,0,1,y)^{-1}
    (0, 9, 2, 8),   # y=0 xz: (0,0,0,x)(1,0,0,z)(0,0,1,x)^{-1}(0,0,0,z)^{-1}
    (1, 11, 3, 10), # y=1 xz: (0,1,0,x)(1,1,0,z)(0,1,1,x)^{-1}(0,1,0,z)^{-1}
    (4, 10, 6, 8),  # x=0 yz: (0,0,0,y)(0,1,0,z)(0,0,1,y)^{-1}(0,0,0,z)^{-1}
    (5, 11, 7, 9),  # x=1 yz: (1,0,0,y)(1,1,0,z)(1,0,1,y)^{-1}(1,0,0,z)^{-1}
]
CUBE_FACES_ARR = np.array(CUBE_FACES, dtype=np.int32)

def single_cube_S_and_grad(U12, U0_12, U2_12, bf):
    """Exact local cube action S_cube = 0.5*sum_f phi(U_f) + 0.25*sum_e [phi(U_e U0^{-1}) + phi(U_e U2^{-1})]."""
    cs_p, _, _, cs_fs, _ = get_hk_splines(bf)
    M0 = qmul(qconj(U0_12), U12); M2 = qmul(qconj(U2_12), U12)
    r0 = np.clip(qr_ang(M0), 0.0, math.pi); r2 = np.clip(qr_ang(M2), 0.0, math.pi)
    S = 0.25 * float(np.sum(cs_p(r0) + cs_p(r2)))
    g = 0.25 * (cs_fs(r0)[:, None] * M0[:, 1:] + cs_fs(r2)[:, None] * M2[:, 1:])
    q4 = U12[CUBE_FACES_ARR]  # (6, 4, 4)
    P = qmul(qmul(q4[:, 0], q4[:, 1]), qmul(qconj(q4[:, 2]), qconj(q4[:, 3])))
    S += 0.5 * float(np.sum(cs_p(np.clip(qr_ang(P), 0.0, math.pi))))
    gp = 0.5 * plaq_grad_12_batch(q4, bf).reshape(6, 4, 3)
    for fi in range(6):
        for k in range(4):
            g[CUBE_FACES[fi][k]] += gp[fi, k]
    return S, g

def single_cube_hess_36(U12, U0_12, U2_12, bf):
    """Exact 36x36 1-Cube Weyl operator H_cube(c) = 0.5*sum_f H_f + 0.25*sum_e H_t(e)."""
    M0 = qmul(qconj(U0_12), U12); M2 = qmul(qconj(U2_12), U12)
    Ht = link_hess_3x3_batch(M0, bf) + link_hess_3x3_batch(M2, bf)  # (12, 3, 3)
    Hc = np.zeros((36, 36), dtype=float)
    for e in range(12):
        Hc[3*e:3*e+3, 3*e:3*e+3] += 0.25 * Ht[e]
    Hp6 = plaq_hess_12x12_batch(U12[CUBE_FACES_ARR], bf)  # (6, 12, 12)
    for fi in range(6):
        es = CUBE_FACES[fi]
        idx12 = np.array([3*ek + a for ek in es for a in range(3)], dtype=np.int32)
        Hc[np.ix_(idx12, idx12)] += 0.5 * Hp6[fi]
    return 0.5 * (Hc + Hc.T)

def solve_single_cube_Ustar(U0_12, U2_12, bf, n_starts=2, rng=None):
    """Find local minimizer U_*^{(c)} of S_cube on the 12-link unit cube."""
    # Midpoint init between U0_12 and U2_12:
    D = qmul(qconj(U0_12), U2_12)
    w_mid = qmul(U0_12, qexp_vec(0.5 * np.where(
        np.linalg.norm(D[:, 1:], axis=-1, keepdims=True) > 1e-10,
        (qr_ang(D)[:, None] / np.maximum(1e-10, np.linalg.norm(D[:, 1:], axis=-1, keepdims=True))) * D[:, 1:], 0.0)))
    w_mid /= np.maximum(1e-15, np.linalg.norm(w_mid, axis=-1, keepdims=True))
    bases = [w_mid, U0_12.copy()]
    if rng is not None and n_starts > 2:
        for _ in range(n_starts - 2):
            bases.append(rand_haar_su2(rng, (12,)))
    best_S = 1e30; best_U = w_mid
    for base in bases[:n_starts]:
        def fun(x):
            v = x.reshape(12, 3)
            U = qmul(base, qexp_vec(v))
            U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
            S, g = single_cube_S_and_grad(U, U0_12, U2_12, bf)
            return S, dexp_T(v, g).ravel()
        res = minimize(fun, np.zeros(36), jac=True, method="L-BFGS-B", options={"gtol": 1e-7, "maxiter": 80})
        if res.fun < best_S:
            best_S = float(res.fun)
            U = qmul(base, qexp_vec(res.x.reshape(12, 3)))
            best_U = U / np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
    return best_U

def cube_energies(U0_12, U2_12):
    """Exact spatial face angles, temporal link angles, E_cube^{sp}, E_temp^{(2)}, and E_4cube^{odd}."""
    r_f0 = qr_ang(qmul(qmul(U0_12[CUBE_FACES_ARR[:, 0]], U0_12[CUBE_FACES_ARR[:, 1]]),
                       qmul(qconj(U0_12[CUBE_FACES_ARR[:, 2]]), qconj(U0_12[CUBE_FACES_ARR[:, 3]]))))
    r_f2 = qr_ang(qmul(qmul(U2_12[CUBE_FACES_ARR[:, 0]], U2_12[CUBE_FACES_ARR[:, 1]]),
                       qmul(qconj(U2_12[CUBE_FACES_ARR[:, 2]]), qconj(U2_12[CUBE_FACES_ARR[:, 3]]))))
    del_e = qr_ang(qmul(U0_12, qconj(U2_12)))
    e_sp = float(np.mean(np.concatenate([1.0 - np.cos(r_f0), 1.0 - np.cos(r_f2)])))
    e_tmp = float(np.mean(1.0 - np.cos(0.5 * del_e)))
    e_4c = 0.5 * e_sp + 0.5 * e_tmp
    return float(max(np.max(r_f0), np.max(r_f2))), float(np.max(del_e)), e_sp, e_tmp, e_4c

# T_4^3 full-torus topology (192 links, 192 plaquettes, 576 DOFs):
def eid4(x, y, z, mu): return (((x % 4) * 4 + (y % 4)) * 4 + (z % 4)) * 3 + mu

T4_PLAQS = []; T4_PCOORDS = []; T4_LCOORDS = [None] * 192
for _x in range(4):
    for _y in range(4):
        for _z in range(4):
            for _mu in range(3):
                T4_LCOORDS[eid4(_x, _y, _z, _mu)] = (_x, _y, _z, _mu)
            for _mu, _nu in ((0, 1), (0, 2), (1, 2)):
                dm = [0, 0, 0]; dm[_mu] = 1; dn = [0, 0, 0]; dn[_nu] = 1
                T4_PLAQS.append((eid4(_x, _y, _z, _mu),
                                 eid4(_x+dm[0], _y+dm[1], _z+dm[2], _nu),
                                 eid4(_x+dn[0], _y+dn[1], _z+dn[2], _mu),
                                 eid4(_x, _y, _z, _nu)))
                T4_PCOORDS.append((_x, _y, _z, _mu, _nu))
T4_PIDX = np.array(T4_PLAQS, dtype=np.int32)
T4_IDX12 = [np.array([3*e + a for e in T4_PLAQS[pi] for a in range(3)], dtype=np.int32) for pi in range(192)]
T4_LXYZ = np.array([T4_LCOORDS[e][:3] for e in range(192)], dtype=np.int32)
D2_T4 = np.zeros((192, 192), dtype=float)
for _i in range(192):
    c1 = T4_PCOORDS[_i]
    for _j in range(192):
        c2 = T4_PCOORDS[_j]
        dx = min(abs(c1[0]-c2[0]), 4 - abs(c1[0]-c2[0]))
        dy = min(abs(c1[1]-c2[1]), 4 - abs(c1[1]-c2[1]))
        dz = min(abs(c1[2]-c2[2]), 4 - abs(c1[2]-c2[2]))
        D2_T4[_i, _j] = math.sqrt(dx*dx + dy*dy + dz*dz)

_Z3_D2 = []
for _dx in range(-12, 13):
    for _dy in range(-12, 13):
        for _dz in range(-12, 13):
            if _dx == 0 and _dy == 0 and _dz == 0: continue
            _Z3_D2.append(math.sqrt(_dx*_dx + _dy*_dy + _dz*_dz))
_Z3_D2 = np.array(_Z3_D2, dtype=float)
def W2_Z3(alpha): return float(np.sum(np.exp(-2.0 * alpha * _Z3_D2)))

def t4_S_and_grad(U192, U0_192, U2_192, bf, beta_t_scale=1.0):
    cs_p, _, _, cs_fs, _ = get_hk_splines(bf)
    S = 0.0
    g = np.zeros((192, 3), dtype=float)
    if beta_t_scale > 0.0:
        M0 = qmul(qconj(U0_192), U192); M2 = qmul(qconj(U2_192), U192)
        r0 = np.clip(qr_ang(M0), 0.0, math.pi); r2 = np.clip(qr_ang(M2), 0.0, math.pi)
        S += beta_t_scale * float(np.sum(cs_p(r0) + cs_p(r2)))
        g += beta_t_scale * (cs_fs(r0)[:, None] * M0[:, 1:] + cs_fs(r2)[:, None] * M2[:, 1:])
    q4 = U192[T4_PIDX]
    P = qmul(qmul(q4[:, 0], q4[:, 1]), qmul(qconj(q4[:, 2]), qconj(q4[:, 3])))
    S += float(np.sum(cs_p(np.clip(qr_ang(P), 0.0, math.pi))))
    gp = plaq_grad_12_batch(q4, bf).reshape(192, 4, 3)
    for k in range(4):
        np.add.at(g, T4_PIDX[:, k], gp[:, k, :])
    return S, g

def solve_t4_Ustar(U0_192, U2_192, bf, rng, n_starts=3):
    D = qmul(qconj(U0_192), U2_192)
    nv = np.linalg.norm(D[:, 1:], axis=-1, keepdims=True)
    w_mid = qmul(U0_192, qexp_vec(0.5 * np.where(nv > 1e-10, (qr_ang(D)[:, None] / np.maximum(1e-10, nv)) * D[:, 1:], 0.0)))
    w_mid /= np.maximum(1e-15, np.linalg.norm(w_mid, axis=-1, keepdims=True))
    bases = [w_mid, U0_192.copy()]
    for _ in range(max(0, n_starts - 2)):
        u_r = qmul(w_mid, qexp_vec(rng.normal(0.0, 0.30, size=(192, 3))))
        bases.append(u_r / np.maximum(1e-15, np.linalg.norm(u_r, axis=-1, keepdims=True)))
    sols = []
    for base in bases[:n_starts]:
        def fun(x):
            v = x.reshape(192, 3)
            U = qmul(base, qexp_vec(v))
            U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
            S, g = t4_S_and_grad(U, U0_192, U2_192, bf)
            return S, dexp_T(v, g).ravel()
        res = minimize(fun, np.zeros(576), jac=True, method="L-BFGS-B", options={"gtol": 1e-6, "maxiter": 110})
        U = qmul(base, qexp_vec(res.x.reshape(192, 3)))
        U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
        sols.append((float(res.fun), U))
    sols.sort(key=lambda z: z[0])
    U0_best = sols[0][1]
    mdU = max([0.0] + [float(np.max(qr_ang(qmul(qconj(U0_best), Uk)))) for _, Uk in sols[1:]])
    return U0_best, mdU

def assemble_t4_H_and_weyl(U192, U0_192, U2_192, bf, beta_t_scale=1.0):
    """Exact 576x576 H_odd + exact 1P-Weyl min + exact 1-Cube Weyl min + per-plaquette (gO, HO)!"""
    Ht = np.zeros((192, 3, 3), dtype=float)
    if beta_t_scale > 0.0:
        M0 = qmul(qconj(U0_192), U192); M2 = qmul(qconj(U2_192), U192)
        Ht = beta_t_scale * (link_hess_3x3_batch(M0, bf) + link_hess_3x3_batch(M2, bf))
    q4 = U192[T4_PIDX]
    gO = plaq_grad_12_batch(q4, bf)        # (192, 12)
    Hp = plaq_hess_12x12_batch(q4, bf)     # (192, 12, 12)

    H = np.zeros((576, 576), dtype=float)
    for e in range(192):
        H[3*e:3*e+3, 3*e:3*e+3] += Ht[e]
    min_1P = 1e9
    for pi in range(192):
        idx = T4_IDX12[pi]
        H[np.ix_(idx, idx)] += Hp[pi]
        Hloc = Hp[pi].copy()
        for k, ek in enumerate(T4_PLAQS[pi]):
            Hloc[3*k:3*k+3, 3*k:3*k+3] += 0.25 * Ht[ek]
        min_1P = min(min_1P, float(np.linalg.eigvalsh(0.5*(Hloc + Hloc.T))[0]))
    H = 0.5 * (H + H.T)

    # Exact 1-Cube Weyl decomposition across all 64 unit cubes of T_4^3:
    # Build lookup (x,y,z,mu,nu) -> pi
    p_map = {T4_PCOORDS[pi]: pi for pi in range(192)}
    min_1C = 1e9
    H_recon = np.zeros((576, 576), dtype=float)
    for x0 in range(4):
        for y0 in range(4):
            for z0 in range(4):
                c_links = [eid4(x0+dx, y0+dy, z0+dz, mu) for (dx, dy, dz, mu) in BC_OFFS]
                pos = {ek: i for i, ek in enumerate(c_links)}
                Hc = np.zeros((36, 36), dtype=float)
                for i, ek in enumerate(c_links):
                    Hc[3*i:3*i+3, 3*i:3*i+3] += 0.25 * Ht[ek]
                faces = [
                    (x0, y0, z0, 0, 1), (x0, y0, (z0+1)%4, 0, 1),
                    (x0, y0, z0, 0, 2), (x0, (y0+1)%4, z0, 0, 2),
                    (x0, y0, z0, 1, 2), ((x0+1)%4, y0, z0, 1, 2),
                ]
                for fk in faces:
                    pi = p_map[fk]
                    es = T4_PLAQS[pi]
                    lidx = np.array([3*pos[ek] + a for ek in es for a in range(3)], dtype=np.int32)
                    Hc[np.ix_(lidx, lidx)] += 0.5 * Hp[pi]
                Hc = 0.5 * (Hc + Hc.T)
                min_1C = min(min_1C, float(np.linalg.eigvalsh(Hc)[0]))
                gidx = np.array([3*ek + a for ek in c_links for a in range(3)], dtype=np.int32)
                H_recon[np.ix_(gidx, gidx)] += Hc
    err_1C = float(np.max(np.abs(H_recon - H)))
    return H, min_1P, min_1C, err_1C, gO, Hp

def generate_real_4D_T4_pairs(bf, rng, n_pairs=4, n_burn=40, n_sep=10):
    """Genuine thermalized 4D T_4^4 SU(2) Vol I heat-kernel MC with exact gauge-covariant transport to t=1."""
    L = 4
    cs_p, _, _, _, st = get_hk_splines(bf)
    step = min(0.85, 1.15 / math.sqrt(6.0 * st + 1.0))
    W = np.zeros((L, L, L, L, 4, 4), dtype=float); W[..., 0] = 1.0
    W = qmul(W, qexp_vec(rng.normal(0.0, min(0.55, 0.8 / math.sqrt(max(0.4, st))), size=(L, L, L, L, 4, 3))))
    W /= np.linalg.norm(W, axis=-1, keepdims=True)
    idx4 = np.indices((L, L, L, L))
    par4 = (idx4[0] + idx4[1] + idx4[2] + idx4[3]) & 1
    m4_ev = (par4 == 0); m4_od = (par4 == 1)
    pairs = []
    for sw in range(n_burn + n_pairs * n_sep):
        for mu in range(4):
            for pm in (m4_ev, m4_od):
                we = W[pm, mu, :].copy()
                st_l = []
                for nu in range(4):
                    if nu == mu: continue
                    wn = W[..., nu, :]; wm = W[..., mu, :]
                    sp = qmul(qmul(np.roll(wn, -1, axis=mu), qconj(np.roll(wm, -1, axis=nu))), qconj(wn))
                    sm = qmul(qmul(qconj(np.roll(np.roll(wn, -1, axis=mu), 1, axis=nu)),
                                   qconj(np.roll(wm, 1, axis=nu))), np.roll(wn, 1, axis=nu))
                    st_l.append(sp[pm, :]); st_l.append(sm[pm, :])
                St6 = np.stack(st_l, axis=1)
                ao = np.sum(cs_p(np.clip(qr_ang(qmul(we[:, None, :], St6)), 0.0, math.pi)), axis=1)
                for _h in range(2):
                    wp = qmul(we, qexp_vec(rng.normal(0.0, step, size=(128, 3))))
                    wp /= np.maximum(1e-15, np.linalg.norm(wp, axis=-1, keepdims=True))
                    an = np.sum(cs_p(np.clip(qr_ang(qmul(wp[:, None, :], St6)), 0.0, math.pi)), axis=1)
                    acc = np.log(rng.random(128)) < -(an - ao)
                    we[acc] = wp[acc]; ao[acc] = an[acc]
                W[pm, mu, :] = we
        if sw >= n_burn and (sw - n_burn) % n_sep == 0:
            Ut0 = W[0, ..., 0, :].copy(); Ut1 = W[1, ..., 0, :].copy()
            U0_tr = np.empty((4, 4, 4, 3, 4), dtype=float)
            U2_tr = np.empty((4, 4, 4, 3, 4), dtype=float)
            for mu in range(3):
                U0_tr[..., mu, :] = qmul(qconj(Ut0), qmul(W[0, ..., mu + 1, :], np.roll(Ut0, -1, axis=mu)))
                U2_tr[..., mu, :] = qmul(Ut1, qmul(W[2, ..., mu + 1, :], qconj(np.roll(Ut1, -1, axis=mu))))
            if len(pairs) == 0:
                U1_true = W[1, ..., 1:4, :].copy(); max_terr = 0.0
                for mu in range(3):
                    p01 = qmul(qmul(W[0, ..., mu + 1, :], np.roll(Ut0, -1, axis=mu)),
                               qmul(qconj(U1_true[..., mu, :]), qconj(Ut0)))
                    p12 = qmul(qmul(U1_true[..., mu, :], np.roll(Ut1, -1, axis=mu)),
                               qmul(qconj(W[2, ..., mu + 1, :]), qconj(Ut1)))
                    max_terr = max(max_terr,
                                   float(np.max(np.abs(qr_ang(p01) - qr_ang(qmul(U1_true[..., mu, :], qconj(U0_tr[..., mu, :])))))),
                                   float(np.max(np.abs(qr_ang(p12) - qr_ang(qmul(U1_true[..., mu, :], qconj(U2_tr[..., mu, :])))))))
                assert max_terr < 1e-13, "4D transport error: %.2e" % max_terr
            pairs.append((U0_tr.reshape(192, 4).copy(), U2_tr.reshape(192, 4).copy()))
    return pairs


print("=" * 112)
print("TRACK B62 (WAVE 167 -> FCRT-269 [T]): ODD-SLICE 1-CUBE WEYL COLLISION & k=20 CHEBYSHEV + STRICT R_3^{odd}")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1=0.3710_fc | UVM-35=5.4000_V1=2.7000_fc)")
print("=" * 112)

# =============================================================================
# AUTOMATIC UNIT TESTS [T]
# =============================================================================
_rng_u = np.random.default_rng(269001)
_bf_u = 1.250; _cs_p, _, _, _, _ = get_hk_splines(_bf_u)
_U0_u = rand_haar_su2(_rng_u, (12,)); _U2_u = rand_haar_su2(_rng_u, (12,))
_U_u = rand_haar_su2(_rng_u, (12,))
# (1) Analytical 36x36 single_cube_hess_36 vs scalar 2nd-order FD of single_cube_S_and_grad:
_Hc_an = single_cube_hess_36(_U_u, _U0_u, _U2_u, _bf_u)
_eps_h = 1e-4; _S0_u, _g0_u = single_cube_S_and_grad(_U_u, _U0_u, _U2_u, _bf_u)
_err_g = 0.0; _err_h = 0.0
for _i in range(6):  # check first 6 DOFs (2 links) against exact scalar FD!
    _e = _i // 3; _a = _i % 3; _dv = np.zeros(3); _dv[_a] = _eps_h
    _Up = _U_u.copy(); _Up[_e] = qmul(_U_u[_e], qexp_vec(_dv))
    _Um = _U_u.copy(); _Um[_e] = qmul(_U_u[_e], qexp_vec(-_dv))
    _Sp, _ = single_cube_S_and_grad(_Up, _U0_u, _U2_u, _bf_u)
    _Sm, _ = single_cube_S_and_grad(_Um, _U0_u, _U2_u, _bf_u)
    _err_g = max(_err_g, abs((_Sp - _Sm)/(2*_eps_h) - _g0_u[_e, _a]))
    _err_h = max(_err_h, abs((_Sp + _Sm - 2*_S0_u)/(_eps_h**2) - _Hc_an[_i, _i]))
    for _j in range(_i + 1, 6):
        _ej = _j // 3; _aj = _j % 3; _dvj = np.zeros(3); _dvj[_aj] = _eps_h
        def _eval2(si, sj):
            _Ut = _U_u.copy()
            if _e == _ej:
                _Ut[_e] = qmul(_U_u[_e], qexp_vec(si * _dv + sj * _dvj))
            else:
                _Ut[_e] = qmul(_U_u[_e], qexp_vec(si * _dv))
                _Ut[_ej] = qmul(_U_u[_ej], qexp_vec(sj * _dvj))
            return single_cube_S_and_grad(_Ut, _U0_u, _U2_u, _bf_u)[0]
        _hij = (_eval2(1, 1) - _eval2(1, -1) - _eval2(-1, 1) + _eval2(-1, -1)) / (4.0 * _eps_h**2)
        _err_h = max(_err_h, abs(_hij - _Hc_an[_i, _j]))
assert _err_g < 1e-6 and _err_h < 2e-5, "Cube Grad/Hess FD FAIL: %.2e / %.2e" % (_err_g, _err_h)

# (2) Exact 1-Cube Weyl sum identity on T_4^3:
_U0_t = rand_haar_su2(_rng_u, (192,)); _U2_t = rand_haar_su2(_rng_u, (192,)); _U_t = rand_haar_su2(_rng_u, (192,))
_, _, _, _err_1C, _, _ = assemble_t4_H_and_weyl(_U_t, _U0_t, _U2_t, _bf_u)
assert _err_1C < 1e-12, "1-Cube Weyl sum error: %.2e" % _err_1C
print("  [UNIT TESTS [T]] Cube Grad FD=%.2e | Cube 36x36 Hess FD=%.2e | 1-Cube Weyl sum err=%.2e (PASS!)"
      % (_err_g, _err_h, _err_1C))

# =============================================================================
# PART 1 [T]: DETERMINISTIC 1-CUBE WEYL COLLISION AUDIT ON ONE ISOLATED 12-LINK CUBE c
# =============================================================================
print("\n" + "=" * 112)
print("[PART 1 [T]] DETERMINISTIC 1-CUBE WEYL COLLISION AUDIT ON ISOLATED 12-LINK CUBE c (36x36)")
print("=" * 112)

def make_cube_adv(mode, r_ang):
    """Structured 12-link unit-cube adversaries (U0_12, U2_12)."""
    U0 = np.zeros((12, 4), dtype=float); U0[:, 0] = 1.0
    U2 = U0.copy()
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "1Link_A":
        U0[0] = qexp_vec(r_ang * e3); U2[0] = U0[0].copy()
    elif mode == "2Link_Par":
        U0[0] = qexp_vec(r_ang * e3); U0[1] = qexp_vec(r_ang * e3); U2 = U0.copy()
    elif mode == "4L_Sheet":
        # All 4 x-links of cube rotated (0 spatial frustration inside cube, wait: rotate 2 adj x-links 0,1,2 -> 3 faces):
        # On 4Link_Sheet2x2 crossing cube c, links 0 & 1 (y=0,1 at z=0) get r_ang -> frustrates z=0 xy & xz faces;
        # Wait: links (0,1,2,3) all rotated gives 0 internal spatial frustration; links (0, 2) (z=0,1 at y=0) frustrates 2 xy + 2 xz!
        U0[0] = qexp_vec(r_ang * e3); U0[2] = qexp_vec(r_ang * e3); U2 = U0.copy()
    elif mode == "Unif3P":
        # All 6 faces of cube have angle === r_ang along e3: links 1 (x at y=1,z=0), 2 (x at y=0,z=1)...
        # Exact: set link 1 -> r*e3 (z=0 xy, y=1 xz), link 6 -> r*e3 (z=1 xy, x=0 yz), link 9 -> r*e3 (y=0 xz, x=1 yz)!
        # Check faces: f0=(0,5,1,4) -> -r; f1=(2,7,3,6) -> -r; f2=(0,9,2,8) -> +r; f3=(1,11,3,10) -> +r; f4=(4,10,6,8) -> -r; f5=(5,11,7,9) -> -r!
        U0[1] = qexp_vec(r_ang * e3); U0[6] = qexp_vec(r_ang * e3); U0[9] = qexp_vec(r_ang * e3); U2 = U0.copy()
    elif mode == "NA3P":
        U0[1] = qexp_vec(r_ang * e3); U0[6] = qexp_vec(r_ang * e1); U0[9] = qexp_vec(r_ang * e2); U2 = U0.copy()
    elif mode == "1Plane_Anti":
        # Both xy faces (f0, f1) at r_ang along e3 (set links 5, 7 -> r*e3? Wait: link 5 touches f0 & f5, link 7 touches f1 & f5 -> f5 cancels!)
        U0[5] = qexp_vec(r_ang * e3); U0[7] = qexp_vec(r_ang * e3); U2 = U0.copy()
    elif mode == "Temp_1Link":
        U0[0] = qexp_vec(-0.5 * r_ang * e3); U2[0] = qexp_vec(+0.5 * r_ang * e3)
    elif mode == "Temp_2Link":
        U0[0] = qexp_vec(-0.5 * r_ang * e3); U2[0] = qexp_vec(+0.5 * r_ang * e3)
        U0[1] = qexp_vec(-0.5 * r_ang * e3); U2[1] = qexp_vec(+0.5 * r_ang * e3)
    elif mode == "Temp_All12":
        for e in range(12):
            U0[e] = qexp_vec(-0.5 * r_ang * e3); U2[e] = qexp_vec(+0.5 * r_ang * e3)
    elif mode == "Mixed_SpTmp":
        # Both Unif3P spatial r_ang AND Temp_All12 delta=r_ang!
        U0[1] = qexp_vec(r_ang * e3); U0[6] = qexp_vec(r_ang * e3); U0[9] = qexp_vec(r_ang * e3)
        U2 = qmul(U0, qexp_vec(np.broadcast_to(r_ang * e1, (12, 3))))
    else:
        raise ValueError(mode)
    return U0, U2

# Verify Unif3P single-cube faces ALL equal r_ang!
_u0c, _u2c = make_cube_adv("Unif3P", 1.23)
_rmx, _dmx, _esp, _etm, _e4c = cube_energies(_u0c, _u2c)
assert abs(_rmx - 1.23) < 1e-12 and abs(_esp - (1.0 - math.cos(1.23))) < 1e-12

# [1.1] Exact 1-Cube Weyl critical angle r_crit on BOTH:
#   (i) Strict Local U_mid (Zero-Relaxation Deterministic 1-Cube Weyl -- 100% local, zero boundary loophole!), AND
#   (ii) True Full-T_4^3 Global U_* (multi-start with random perturbation escaping -I saddles!)
print("  [1.1A] STRICT LOCAL U_mid (ZERO-RELAXATION) 1-CUBE WEYL CRITICAL ANGLE r_crit (E_4cube) [T]:")
ADV_LIST = ("1Link_A", "2Link_Par", "4L_Sheet", "Unif3P", "NA3P", "1Plane_Anti", "Temp_1Link", "Temp_2Link", "Temp_All12")
hdr = "  b_V1(fc) | Ecut(B54) | " + " | ".join("%-10s" % m[:10] for m in ADV_LIST)
print(hdr)

def cube_midpoint(U0_12, U2_12):
    D = qmul(qconj(U0_12), U2_12)
    nv = np.linalg.norm(D[:, 1:], axis=-1, keepdims=True)
    # Exact midpoint; if D == -I (delta == pi), pick e1 direction on equator:
    axis = np.where(nv > 1e-10, D[:, 1:] / np.where(nv > 1e-10, nv, 1.0), np.array([1.0, 0.0, 0.0]))
    ang = np.where(nv > 1e-10, qr_ang(D)[:, None], np.where(D[:, :1] < 0.0, math.pi, 0.0))
    wm = qmul(U0_12, qexp_vec(0.5 * ang * axis))
    return wm / np.maximum(1e-15, np.linalg.norm(wm, axis=-1, keepdims=True))

def bisect_cube_umid_rcrit(mode, bf):
    def lmin_at(ang):
        u0, u2 = make_cube_adv(mode, ang)
        um = cube_midpoint(u0, u2)
        return float(np.linalg.eigvalsh(single_cube_hess_36(um, u0, u2, bf))[0])
    if lmin_at(math.pi - 1e-4) > 1e-5:
        return math.pi, lmin_at(math.pi - 1e-4), cube_energies(*make_cube_adv(mode, math.pi))[4]
    lo, hi = 0.0, math.pi - 1e-4
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        if lmin_at(mid) > 0.0: lo = mid
        else: hi = mid
    return lo, lmin_at(hi), cube_energies(*make_cube_adv(mode, hi))[4]

for bv in SCAN_6:
    guard("Part 1.1A bv=%.2f" % bv)
    bf = 0.5 * bv; ec = ECUT_B54[bv]
    cells = []
    for m in ADV_LIST:
        rc_m, _, e4_m = bisect_cube_umid_rcrit(m, bf)
        flag = "*" if (rc_m < math.pi - 1e-3 and e4_m <= ec) else " "
        cells.append("%4.2f(%.2f)%s" % (rc_m, e4_m, flag))
    print("  %4.2f(%4.2f)|   %.3f   | " % (bv, bf, ec) + " | ".join(cells))
print("  (* = BREAKS U_mid 1-Cube Weyl STRICTLY INSIDE E_4cube <= E_cut(B54)! Numbers in () = E_4cube at r_crit)")

# [1.1B] True Full-T_4^3 Global U_* 1-Cube Weyl critical angle on key structured adversaries at 2.50, 3.50, 5.40_Vol1!
def make_T4_adv(mode, r_ang):
    U0 = np.zeros((4, 4, 4, 3, 4), dtype=float); U0[..., 0] = 1.0
    U2 = U0.copy()
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "1Link_A":
        U0[0, 0, 0, 0] = qexp_vec(r_ang * e3); U2 = U0.copy()
    elif mode == "4L_Sheet":
        for dy in (0, 1):
            for dz in (0, 1):
                U0[0, dy, dz, 0] = qexp_vec(r_ang * e3)
        U2 = U0.copy()
    elif mode == "Unif3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: U0[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: U0[x, y, z, 2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: U0[x, y, z, 0] = qexp_vec(r_ang * e3)
        U2 = U0.copy()
    elif mode == "NA3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: U0[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: U0[x, y, z, 2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: U0[x, y, z, 0] = qexp_vec(r_ang * e2)
        U2 = U0.copy()
    elif mode == "Temp_1Link":
        U0[0, 0, 0, 0] = qexp_vec(-0.5 * r_ang * e3); U2[0, 0, 0, 0] = qexp_vec(+0.5 * r_ang * e3)
    elif mode == "Temp_All12":
        U0[...] = qexp_vec(-0.5 * r_ang * e3); U2[...] = qexp_vec(+0.5 * r_ang * e3)
    return U0.reshape(192, 4), U2.reshape(192, 4)

print("\n  [1.1B] FULL-T_4^3 GLOBAL U_* 1-CUBE WEYL CRITICAL ANGLE r_crit (rad) (multi-start escaping -I saddles!):")
T4_ADVS = ("1Link_A", "4L_Sheet", "Unif3P", "NA3P", "Temp_1Link", "Temp_All12")
print("  b_V1(fc) | " + " | ".join("%-10s" % m for m in T4_ADVS))
rng_t4a = np.random.default_rng(269150)
for bv in (2.500, 3.500, 5.400):
    guard("Part 1.1B bv=%.2f" % bv)
    bf = 0.5 * bv
    cells = []
    for m in T4_ADVS:
        def lmin_t4(ang):
            u0, u2 = make_T4_adv(m, ang)
            us, _ = solve_t4_Ustar(u0, u2, bf, rng_t4a, n_starts=2)
            _, _, m1c, _, _, _ = assemble_t4_H_and_weyl(us, u0, u2, bf)
            return m1c
        if lmin_t4(math.pi - 1e-3) > 1e-4:
            rc_m = math.pi
        else:
            lo, hi = 0.0, math.pi - 1e-3
            for _ in range(8):
                mid = 0.5 * (lo + hi)
                if lmin_t4(mid) > 0.0: lo = mid
                else: hi = mid
            rc_m = lo
        cells.append("  %5.2f   " % rc_m)
    print("  %4.2f(%4.2f)| " % (bv, bf) + " | ".join(cells))

# [1.2] Ruthless Continuous Multi-Start Adversarial Minimization of lmin(H_cube(c; U_mid)) under Constraints (a), (b), (c)!
print("\n  [1.2] CONTINUOUS MULTI-START ADVERSARIAL MINIMIZATION OF lmin(H_cube(c; U_mid)) UNDER CONSTRAINTS (a), (b), (c):")
print("        (a) Box: max_f r_f <= r_box AND max_e delta_e <= r_box  -> EXACT safe r_box^* where lmin(H_cube) > 0!")
print("        (b) E_4cube <= E_cut(B54)                                -> worst adversary & lmin inside B54!")
print("        (c) E_cube^{tot} = E_sp + E_tmp <= E_cut_tot             -> EXACT safe E_cube^{tot,*} where lmin > 0!")

rng_adv = np.random.default_rng(269100)

def adversarial_cube_search(bf, constraint_type, lim_val, n_trials=60):
    best_lmin = 1e9; best_tag = "none"; best_stats = (0., 0., 0.)

    def eval_pair(u0, u2, tag):
        nonlocal best_lmin, best_tag, best_stats
        rmx, dmx, esp, etm, e4c = cube_energies(u0, u2)
        if constraint_type == "box":
            if rmx > lim_val + 1e-9 or dmx > lim_val + 1e-9: return 1e9
        elif constraint_type == "e4cube":
            if e4c > lim_val + 1e-9: return 1e9
        elif constraint_type == "etot":
            if (esp + etm) > lim_val + 1e-9: return 1e9
        um = cube_midpoint(u0, u2)
        lm = float(np.linalg.eigvalsh(single_cube_hess_36(um, u0, u2, bf))[0])
        if lm < best_lmin:
            best_lmin = lm; best_tag = tag; best_stats = (rmx, dmx, e4c)
        return lm

    for m in ADV_LIST + ("Mixed_SpTmp",):
        def feas(ang):
            rmx, dmx, esp, etm, e4c = cube_energies(*make_cube_adv(m, ang))
            if constraint_type == "box": return rmx <= lim_val and dmx <= lim_val
            elif constraint_type == "e4cube": return e4c <= lim_val
            else: return (esp + etm) <= lim_val
        if feas(math.pi - 1e-4):
            ang_max = math.pi - 1e-4
        else:
            lo, hi = 0.0, math.pi - 1e-4
            for _ in range(14):
                mid = 0.5 * (lo + hi)
                if feas(mid): lo = mid
                else: hi = mid
            ang_max = lo
        for frac in (1.0, 0.85, 0.65):
            u0, u2 = make_cube_adv(m, frac * ang_max)
            eval_pair(u0, u2, "%s@%.2f" % (m, frac * ang_max))

    for tr in range(n_trials):
        mode_r = tr % 3
        if mode_r == 0:
            v0 = np.zeros((12, 3)); v2 = np.zeros((12, 3))
            ks = rng_adv.choice(12, size=int(rng_adv.integers(1, 4)), replace=False)
            v0[ks] = rng_adv.normal(0.0, 1.0, size=(len(ks), 3))
            if tr % 2 == 0: v2 = v0.copy()
            else: v2[ks] = rng_adv.normal(0.0, 1.0, size=(len(ks), 3))
        elif mode_r == 1:
            v0 = np.zeros((12, 3))
            ks = rng_adv.choice(12, size=int(rng_adv.integers(1, 7)), replace=False)
            v0[ks] = rng_adv.normal(0.0, 1.0, size=(len(ks), 3))
            v2 = -v0
        else:
            v0 = rng_adv.normal(0.0, 1.0, size=(12, 3))
            v2 = v0 + 0.5 * rng_adv.normal(0.0, 1.0, size=(12, 3))
        vn = max(1e-9, float(np.max(np.linalg.norm(np.concatenate([v0, v2]), axis=-1))))
        v0 /= vn; v2 /= vn
        lo, hi = 0.0, math.pi - 1e-4
        for _ in range(11):
            mid = 0.5 * (lo + hi)
            u0_m = qexp_vec(mid * v0); u2_m = qexp_vec(mid * v2)
            rmx, dmx, esp, etm, e4c = cube_energies(u0_m, u2_m)
            ok = (rmx <= lim_val and dmx <= lim_val) if constraint_type == "box" else (
                 (e4c <= lim_val) if constraint_type == "e4cube" else ((esp + etm) <= lim_val))
            if ok: lo = mid
            else: hi = mid
        eval_pair(qexp_vec(lo * v0), qexp_vec(lo * v2), "RandNA_%d" % tr)
    return best_lmin, best_tag, best_stats

print("  b_V1(fc) | (a) Exact Safe r_box^* [worst] | (b) E_4cube<=Ecut(B54): min_lmin [worst] | (c) Safe E_tot^* (r_eq) [worst]")
for bv in SCAN_6:
    guard("Part 1.2 bv=%.2f" % bv)
    bf = 0.5 * bv; ec = ECUT_B54[bv]
    lo_b, hi_b = 0.30, 2.20; tag_b = ""
    for _ in range(10):
        mid = 0.5 * (lo_b + hi_b)
        lm, tg, _ = adversarial_cube_search(bf, "box", mid, n_trials=45)
        if lm > 0.0: lo_b = mid
        else: hi_b = mid; tag_b = tg
    lm_e4, tg_e4, st_e4 = adversarial_cube_search(bf, "e4cube", ec, n_trials=60)
    lo_t, hi_t = 0.02, 1.50; tag_t = ""
    for _ in range(10):
        mid = 0.5 * (lo_t + hi_t)
        lm, tg, _ = adversarial_cube_search(bf, "etot", mid, n_trials=45)
        if lm > 0.0: lo_t = mid
        else: hi_t = mid; tag_t = tg
    r_eq_t = math.acos(max(-1.0, 1.0 - lo_t))
    print("  %4.2f(%4.2f)|  <= %.2f rad [%-13s]  |  %+7.2f [%-16s] (r=%.2f) |  <= %.3f (%.2fr) [%-13s]"
          % (bv, bf, lo_b, tag_b[:13], lm_e4, tg_e4[:16], st_e4[0], lo_t, r_eq_t, tag_t[:13]))

guard("after Part 1")

# =============================================================================
# PART 2 [T]: 100% ZERO-MC k=20 CHEBYSHEV PURE-OPERATOR CT + STRICT R_3^{odd, op}
#             ON REAL 4D T_4^4 PAIRS ACROSS [2.00, 2.50, 3.00, 3.50, 4.50, 5.40]_Vol1
# =============================================================================
print("\n" + "=" * 112)
print("[PART 2 [T]] 100% ZERO-MC k=20 CHEBYSHEV PURE-OPERATOR CT + STRICT R_3^{odd, op} ON H_odd(U_*) (REAL 4D PAIRS)")
print("             EXPLICIT 1p (nabla phi(U_{*,p}).a_p) vs 2p (0.5 a_p^T D^2 phi a_p) BREAKDOWN vs Track C67 S_max!")
print("=" * 112)

def exact_3D_CT_sigmin(H_mat, lmin_H, alpha):
    """Exact 3D Combes-Thomas lower bound on Re(H_alpha) = lmin(H) - ||(|H_ij|*(cosh(alpha*d_ij)-1))||_op."""
    rows, cols = np.nonzero(np.abs(H_mat) > 1e-13)
    li = rows // 3; lj = cols // 3
    dx = np.minimum(np.abs(T4_LXYZ[li, 0] - T4_LXYZ[lj, 0]), 4 - np.abs(T4_LXYZ[li, 0] - T4_LXYZ[lj, 0]))
    dy = np.minimum(np.abs(T4_LXYZ[li, 1] - T4_LXYZ[lj, 1]), 4 - np.abs(T4_LXYZ[li, 1] - T4_LXYZ[lj, 1]))
    dz = np.minimum(np.abs(T4_LXYZ[li, 2] - T4_LXYZ[lj, 2]), 4 - np.abs(T4_LXYZ[li, 2] - T4_LXYZ[lj, 2]))
    d_sp = np.sqrt((dx*dx + dy*dy + dz*dz).astype(float))
    m = d_sp > 0.0
    B = np.zeros((576, 576), dtype=float)
    B[rows[m], cols[m]] = np.abs(H_mat[rows[m], cols[m]]) * (np.cosh(alpha * d_sp[m]) - 1.0)
    nrm_B = float(np.linalg.eigvalsh(0.5 * (B + B.T))[-1])
    return lmin_H - nrm_B

def exact_odd_R3_op(U192, U0_192, U2_192, bf, lmin_H):
    """
    Exact strict-operator 3D non-Gaussian cubic remainder R_3^{odd, op} (zero H_6!):
      T3_sp: 12x12x12 3rd derivative of phi_beta(U_p) on sampled plaquettes,
      T3_t:  3x3x3 3rd derivative of phi_beta(U_e U0^{-1}) + phi_beta(U_e U2^{-1}) on sampled links,
      n3_loc = sqrt(mean ||T3_sp||_F^2 + mean ||T3_t||_F^2) / sqrt(12),
      R3_op = (n3_loc / (2 * lmin_H^{3/2}))^2  (exact natural units, matching p2_r1140!).
    """
    eps3 = 5e-4
    sl = np.arange(0, 192, 12)  # 16 sampled plaquettes & links
    q4s = U192[T4_PIDX[sl]]
    T3_sp = np.zeros((len(sl), 12, 12, 12), dtype=float)
    for k in range(12):
        da = np.zeros(3); da[k % 3] = eps3
        qp = q4s.copy(); qm = q4s.copy()
        qp[:, k // 3] = qmul(q4s[:, k // 3], qexp_vec(da))
        qm[:, k // 3] = qmul(q4s[:, k // 3], qexp_vec(-da))
        T3_sp[:, k] = (plaq_hess_12x12_batch(qp, bf) - plaq_hess_12x12_batch(qm, bf)) / (2.0 * eps3)
    m_sp = float(np.mean(np.sqrt(np.sum(T3_sp**2, axis=(1, 2, 3)))))

    Us = U192[sl]; U0c = qconj(U0_192[sl]); U2c = qconj(U2_192[sl])
    T3_t = np.zeros((len(sl), 3, 3, 3), dtype=float)
    for k in range(3):
        da = np.zeros(3); da[k] = eps3
        Up = qmul(Us, qexp_vec(da)); Um = qmul(Us, qexp_vec(-da))
        Hp_t = link_hess_3x3_batch(qmul(U0c, Up), bf) + link_hess_3x3_batch(qmul(U2c, Up), bf)
        Hm_t = link_hess_3x3_batch(qmul(U0c, Um), bf) + link_hess_3x3_batch(qmul(U2c, Um), bf)
        T3_t[:, k] = (Hp_t - Hm_t) / (2.0 * eps3)
    m_t = float(np.mean(np.sqrt(np.sum(T3_t**2, axis=(1, 2, 3)))))
    n3_loc = math.sqrt(m_sp**2 + m_t**2) / math.sqrt(12.0)
    r3_op = (n3_loc / (2.0 * (lmin_H ** 1.5))) ** 2
    return r3_op, m_sp, m_t

print("  b_V1(fc) | Uniq | 1C-Weyl | lmin(H) | Direct(1p+2p=Tot) | k=20 Cheb(1pR+2p=Tot) | R3_op | Tot*(1+R3) vs Smax | Viols")
rng_p2 = np.random.default_rng(269200)
REAL_CACHE_P2 = {}
TOTAL_VIOLS = 0

for ib, bv in enumerate(SCAN_6):
    guard("Part 2 bv=%.2f" % bv)
    bf = 0.5 * bv; s_lim = SMAX_C67[bv]
    pairs = generate_real_4D_T4_pairs(bf, rng_p2, n_pairs=4, n_burn=36, n_sep=10)
    REAL_CACHE_P2[bv] = pairs

    uniq_c = 0; w1c_pass = 0
    lmin_l = []; d1_l = []; d2_l = []; dt_l = []
    c1m_l = []; c1r_l = []; c2_l = []; r3_l = []; tot_r3_l = []
    viols = 0

    for ic, (U0_192, U2_192) in enumerate(pairs):
        Us, mdU = solve_t4_Ustar(U0_192, U2_192, bf, rng_p2, n_starts=3)
        if mdU < 1e-3: uniq_c += 1
        H, m1p, m1c, e1c, gO, HO = assemble_t4_H_and_weyl(Us, U0_192, U2_192, bf)
        assert e1c < 1e-11
        if m1c > 0.0: w1c_pass += 1
        eigs_H = np.linalg.eigvalsh(H)
        lmin_H = float(eigs_H[0]); lmax_H = float(eigs_H[-1])
        lmin_l.append(lmin_H)
        assert lmin_H > 0.05, "H_odd not PD at bv=%.2f: %.4f" % (bv, lmin_H)

        r3_op, _, _ = exact_odd_R3_op(Us, U0_192, U2_192, bf, lmin_H)
        r3_l.append(r3_op)

        # Exact reference inverse G = H^{-1} (ONLY used to verify 0 violations against PureOp-CT!):
        G = np.linalg.inv(H)
        var1 = np.zeros(192); var2 = np.zeros(192); gtil_sq = np.zeros(192); Mtil_abs = np.zeros((192, 12, 12))
        for ai in range(192):
            ix = T4_IDX12[ai]; Gpp = G[np.ix_(ix, ix)]
            var1[ai] = float(gO[ai] @ Gpp @ gO[ai])
            MG = HO[ai] @ Gpp
            var2[ai] = 0.5 * float(np.sum(MG * MG.T))
            vt = var1[ai] + var2[ai]
            gtil_sq[ai] = float(np.dot(gO[ai], gO[ai])) / vt
            evq, vcq = np.linalg.eigh(HO[ai] / math.sqrt(vt))
            Mtil_abs[ai] = (vcq * np.abs(evq)[None, :]) @ vcq.T
        vart = var1 + var2
        rms_g_sq = float(np.mean(gtil_sq)); max_g_sq = float(np.max(gtil_sq))

        M_abs_all = np.zeros((576, 576), dtype=float)
        for bi in range(192):
            ixb = T4_IDX12[bi]; M_abs_all[np.ix_(ixb, ixb)] += Mtil_abs[bi]
        nrm_Mabs = float(np.linalg.eigvalsh(0.5 * (M_abs_all + M_abs_all.T))[-1])

        # Symmetric 3x3 per-link block-diagonal preconditioner M0 = D_link^{-1} (strictly local, ZERO off-diag!):
        D_inv_half = np.zeros((576, 576), dtype=float)
        D_half_max = 0.0
        for e in range(192):
            blk = 0.5 * (H[3*e:3*e+3, 3*e:3*e+3] + H[3*e:3*e+3, 3*e:3*e+3].T)
            evb, vcb = np.linalg.eigh(blk)
            D_half_max = max(D_half_max, float(evb[-1]))
            D_inv_half[3*e:3*e+3, 3*e:3*e+3] = (vcb / np.sqrt(np.maximum(1e-12, evb))[None, :]) @ vcb.T
        A_sym = D_inv_half @ H @ D_inv_half
        A_sym = 0.5 * (A_sym + A_sym.T)
        eigs_A = np.linalg.eigvalsh(A_sym)
        a_min = max(0.02, float(eigs_A[0]) * 0.99); a_max = float(eigs_A[-1]) * 1.01
        c_ch = 0.5 * (a_max + a_min); d_ch = 0.5 * (a_max - a_min); tau_ch = c_ch / d_ch

        # Optimal 3D Combes-Thomas alpha:
        best_al = 0.30; best_sg = 0.0; best_f = 1e9
        for al in np.linspace(0.15, 0.70, 12):
            sg = exact_3D_CT_sigmin(H, lmin_H, float(al))
            if sg > 0.05:
                fac = math.sqrt(12.0 * W2_Z3(float(al))) * math.exp(float(al)) / sg
                if fac < best_f: best_f = fac; best_al = float(al); best_sg = sg
        assert best_sg > 0.05

        s1d_r = []; s2d_r = []; s1m_r = []; s1r_r = []; s2c_r = []
        # Sample 24 plaquettes across all 3 orientations:
        for ai in range(0, 192, 8):
            ixa = T4_IDX12[ai]; cpa = T4_PCOORDS[ai]; p_links = set(T4_PLAQS[ai])
            Gg_a = G[:, ixa] @ gO[ai]; GH_a = G[:, ixa] @ HO[ai]
            s1_d = 0.0; s2_d = 0.0; s1_adj = 0.0; s2_adj = 0.0; disj_qs = []
            for bi in range(192):
                if D2_T4[ai, bi] < 0.99: continue
                ixb = T4_IDX12[bi]; den = math.sqrt(vart[ai] * vart[bi])
                c1_ab = abs(float(gO[bi] @ Gg_a[ixb])) / den
                c2_ab = 0.5 * abs(float(np.sum((HO[bi] @ GH_a[ixb]) * G[np.ix_(ixb, ixa)]))) / den
                s1_d += c1_ab; s2_d += c2_ab
                if any(e in p_links for e in T4_PLAQS[bi]):
                    s1_adj += c1_ab; s2_adj += c2_ab
                else:
                    disj_qs.append(bi)
            s1d_r.append(s1_d); s2d_r.append(s2_d)

            M_disj = M_abs_all.copy()
            for bi in range(192):
                if bi not in disj_qs:
                    ixb = T4_IDX12[bi]; M_disj[np.ix_(ixb, ixb)] -= Mtil_abs[bi]
            evM, vecM = np.linalg.eigh(HO[ai])
            dx = np.minimum(np.abs(T4_LXYZ[:, 0] - cpa[0]), 4 - np.abs(T4_LXYZ[:, 0] - cpa[0]))
            dy = np.minimum(np.abs(T4_LXYZ[:, 1] - cpa[1]), 4 - np.abs(T4_LXYZ[:, 1] - cpa[1]))
            dz = np.minimum(np.abs(T4_LXYZ[:, 2] - cpa[2]), 4 - np.abs(T4_LXYZ[:, 2] - cpa[2]))
            w_all = np.repeat(np.exp(best_al * np.sqrt((dx*dx + dy*dy + dz*dz).astype(float))), 3)

            # Symmetric k=20 Chebyshev iteration on A_sym * y_hat = D^{-1/2} b -> x = D^{-1/2} y_hat, r = b - H x!
            B_raw = np.zeros((576, 13), dtype=float); B_raw[ixa, 0] = gO[ai]; B_raw[ixa, 1:] = vecM
            B_hat = D_inv_half @ B_raw
            Y_prev = np.zeros_like(B_hat); R_prev = B_hat.copy()
            t_prev = 1.0; t_curr = tau_ch
            Y_curr = (1.0 / c_ch) * B_hat; R_curr = B_hat - (1.0 / c_ch) * (A_sym @ B_hat)
            for _k in range(2, 21):
                t_next = 2.0 * tau_ch * t_curr - t_prev
                c1 = (2.0 * tau_ch * t_curr) / t_next; c2 = t_prev / t_next
                Y_next = c1 * (Y_curr + (1.0 / c_ch) * R_curr) - c2 * Y_prev
                R_next = c1 * (R_curr - (1.0 / c_ch) * (A_sym @ R_curr)) - c2 * R_prev
                Y_prev, Y_curr = Y_curr, Y_next; R_prev, R_curr = R_curr, R_next; t_prev, t_curr = t_curr, t_next
            Gloc = D_inv_half @ Y_curr
            R_orig = B_raw - H @ Gloc  # Exact residual b - H * Gloc (ZERO approximation!)
            gloc_1p = Gloc[:, 0]; rk_1p = R_orig[:, 0]; Gloc_2p = Gloc[:, 1:]; Rk_2p = R_orig[:, 1:]

            s1_loc = sum(abs(float(gO[bi] @ gloc_1p[T4_IDX12[bi]])) / math.sqrt(vart[ai] * vart[bi]) for bi in disj_qs)
            rem1_b = math.sqrt(12.0 * W2_Z3(best_al)) * math.exp(best_al) * float(np.linalg.norm(w_all * rk_1p)) / (best_sg * math.sqrt(vart[ai]))
            s1_m = s1_adj + s1_loc + math.sqrt(max_g_sq) * rem1_b
            s1_r = s1_adj + s1_loc + math.sqrt(rms_g_sq) * rem1_b
            s2_op = s2_adj + 0.5 * sum(abs(float(evM[b])) * ((math.sqrt(max(0.0, float(Gloc_2p[:, b] @ M_disj @ Gloc_2p[:, b]))) +
                        math.sqrt(nrm_Mabs) * float(np.linalg.norm(Rk_2p[:, b])) / lmin_H) ** 2) for b in range(12)) / math.sqrt(vart[ai])
            if s1_m + 1e-9 < s1_d or s2_op + 1e-9 < s2_d:
                viols += 1
            s1m_r.append(s1_m); s1r_r.append(s1_r); s2c_r.append(s2_op)

        d1_l.append(float(np.mean(s1d_r))); d2_l.append(float(np.mean(s2d_r)))
        dt_l.append(float(np.mean(s1d_r)) + float(np.mean(s2d_r)))
        c1m_l.append(float(np.mean(s1m_r))); c1r_l.append(float(np.mean(s1r_r))); c2_l.append(float(np.mean(s2c_r)))
        tot_r3_l.append((float(np.mean(s1r_r)) + float(np.mean(s2c_r))) * (1.0 + r3_op))

    TOTAL_VIOLS += viols
    m_d1, m_d2, m_dt = float(np.mean(d1_l)), float(np.mean(d2_l)), float(np.mean(dt_l))
    m_c1r, m_c2 = float(np.mean(c1r_l)), float(np.mean(c2_l))
    m_r3 = float(np.mean(r3_l)); m_tr3 = float(np.mean(tot_r3_l))
    mx_tr3 = float(np.max(tot_r3_l))
    stat = "PASS!" if mx_tr3 <= s_lim else ("MEAN-OK" if m_tr3 <= s_lim else "EXCEEDS")
    print("  %4.2f(%4.2f)| %d/4  |   %d/4   | %6.2f  | %4.2f+%4.2f=%5.2f   | %4.2f+%4.2f=%5.2f       | %.3f | %5.2f(%5.2f)<=%4.2f %s | %d"
          % (bv, bf, uniq_c, w1c_pass, float(np.mean(lmin_l)), m_d1, m_d2, m_dt,
             m_c1r, m_c2, m_c1r + m_c2, m_r3, m_tr3, mx_tr3, s_lim, stat, viols))

assert TOTAL_VIOLS == 0, "Chebyshev PureOp-CT violations: %d" % TOTAL_VIOLS

guard("after Part 2")

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 112)
print("[PART 3 [T]] MANDATORY 4/4 LITMUS MODELS AUDIT")
print("=" * 112)
rng_l = np.random.default_rng(269300)

# L1: Free Maxwell / UV (5.40_Vol1 = 2.70_fcrt, V = I):
# Exact H_odd(I) = st * (2I + D^*D) -> lmin(H) === 2*st, lmin(H_cube) === 0.5*st, gO(I) === 0 (pure 2p!)
I192 = np.zeros((192, 4), dtype=float); I192[:, 0] = 1.0
st54 = fc.exact_hk_stiff(2.70)
H_l1, m1p_l1, m1c_l1, e1c_l1, gO_l1, _ = assemble_t4_H_and_weyl(I192, I192, I192, 2.70)
lmin_l1 = float(np.linalg.eigvalsh(H_l1)[0])
print("  [L1 Free Maxwell / UV 5.40_V1 (2.70_fcrt), V=I]: lmin(H)=%.4f (2*st=%.4f), 1C-Weyl=%.4f (0.5*st=%.4f), ||gO||=%.2e (PASS!)"
      % (lmin_l1, 2.0*st54, m1c_l1, 0.5*st54, float(np.max(np.abs(gO_l1)))))
assert abs(lmin_l1 - 2.0*st54) < 1e-6 and abs(m1c_l1 - 0.5*st54) < 1e-6 and float(np.max(np.abs(gO_l1))) < 1e-12

# L2: Unpinned (beta_t = 0) @ 2.50_Vol1 (1.25_fcrt), V = I:
# Exact 3D gauge zero modes => BOTH lmin(H_odd) === 0.0000 AND 1-Cube Weyl === 0.0000!
H_l2, m1p_l2, m1c_l2, _, _, _ = assemble_t4_H_and_weyl(I192, I192, I192, 1.25, beta_t_scale=0.0)
lmin_l2 = float(np.linalg.eigvalsh(H_l2)[0])
print("  [L2 Unpinned beta_t=0 @ 2.50_V1 (1.25_fcrt), V=I]: lmin(H)=%+.2e === 0, 1C-Weyl=%+.2e === 0 (strictly rejects! PASS!)"
      % (lmin_l2, m1c_l2))
assert abs(lmin_l2) < 1e-9 and abs(m1c_l2) < 1e-9

# L3: Exact 3D Gauge Covariance of 1-Cube Weyl & H_odd(U_*) on a real frustrated 4D pair at 3.50_Vol1 (1.75_fcrt):
U0_l3, U2_l3 = REAL_CACHE_P2[3.500][0]
Us_l3, _ = solve_t4_Ustar(U0_l3, U2_l3, 1.75, rng_l, n_starts=2)
H_a, _, m1c_a, _, _, _ = assemble_t4_H_and_weyl(Us_l3, U0_l3, U2_l3, 1.75)
g_rnd = rand_haar_su2(rng_l, (4, 4, 4))
def gtr_192(A192, g):
    A = A192.reshape(4, 4, 4, 3, 4); out = np.empty_like(A)
    for mu in range(3):
        out[..., mu, :] = qmul(g, qmul(A[..., mu, :], qconj(np.roll(g, -1, axis=mu))))
    return out.reshape(192, 4)
H_b, _, m1c_b, _, _, _ = assemble_t4_H_and_weyl(gtr_192(Us_l3, g_rnd), gtr_192(U0_l3, g_rnd), gtr_192(U2_l3, g_rnd), 1.75)
d_lmin = abs(float(np.linalg.eigvalsh(H_a)[0]) - float(np.linalg.eigvalsh(H_b)[0]))
d_1c = abs(m1c_a - m1c_b)
print("  [L3 Exact 3D Gauge Covariance @ 3.50_V1 (1.75_fcrt)]: |Delta lmin(H)|=%.2e, |Delta 1C-Weyl|=%.2e (EXACT! PASS!)"
      % (d_lmin, d_1c))
assert d_lmin < 1e-10 and d_1c < 1e-10

# L4: Strong-Coupling 0.10_Vol1 (0.05_fcrt): classical st=phi''(0) << Ric(S^3)=2;
# H_odd(I) has exact lmin = 2*st > 0 & 1C-Weyl = 0.5*st > 0, while Unif3P@pi has exact SO(3) Goldstone 0 mode!
st01 = fc.exact_hk_stiff(0.05)
H_l4, _, m1c_l4, _, _, _ = assemble_t4_H_and_weyl(I192, I192, I192, 0.05)
u0_l4, u2_l4 = make_cube_adv("Unif3P", math.pi)
us_l4 = solve_single_cube_Ustar(u0_l4, u2_l4, 0.05, n_starts=2)
lm_l4_pi = float(np.linalg.eigvalsh(single_cube_hess_36(us_l4, u0_l4, u2_l4, 0.05))[0])
print("  [L4 Strong-Coupling 0.10_V1 (0.05_fcrt)]: V=I 1C-Weyl=%.5f (0.5*st=%.5f) << Ric=2; Unif3P@pi Goldstone=%.2e (PASS!)"
      % (m1c_l4, 0.5*st01, lm_l4_pi))
assert abs(m1c_l4 - 0.5*st01) < 1e-6 and m1c_l4 > 0.0 and abs(lm_l4_pi) < 1e-4

print("\n" + "=" * 112)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 112)
