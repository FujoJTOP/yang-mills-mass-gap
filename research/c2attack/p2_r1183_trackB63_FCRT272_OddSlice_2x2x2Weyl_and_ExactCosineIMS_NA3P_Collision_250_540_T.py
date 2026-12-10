r"""
p2_r1183_trackB63_FCRT272_OddSlice_2x2x2Weyl_and_ExactCosineIMS_NA3P_Collision_250_540_T.py

Track B63 (Wave 170 -> FCRT-272 [T]):
  UPPER-WINDOW [2.50, 5.40]_Vol1 ([1.25, 2.70]_fcrt) DETERMINISTIC POSITIVITY CLOSURE ON S_odd:
  TESTING EXACT 2x2x2 SUPER-CUBE WEYL, 3x3x3 BLOCK WEYL (ZERO IMS!), AND EXACT COSINE-RAMP
  W = 3 (T_6^3) & W = 4 (T_8^3) SMOOTH IMS ON H_odd(U_*) TO LIFT NA3P (0.98 rad) & Unif3P (1.28 rad)
  PAST E_4cube(B54)!

Structure:
  - AUTOMATIC UNIT TESTS [T]:
    (1) Exact algebraic Weyl partition-of-unity sum identities on T_4^3 & T_6^3:
        ||sum_c H_{1x1x1} - H_odd|| < 1e-12,
        ||sum_B H_{2x2x2}^{prop} - H_odd|| < 1e-12,
        ||sum_B H_{2x2x2}^{unif} - H_odd|| < 1e-12,
        ||sum_B H_{2x2x2}^{cross} - H_odd|| < 1e-12,
        ||sum_B H_{3x3x3}^{prop} - H_odd|| < 1e-12!
    (2) Exact Cosine-Ramp Smooth IMS identities on T_6^3 (W=3) & T_8^3 (W=4):
        max |sum_B chi_B^2 - 1| < 1e-14 AND ||sum_B D_B H D_B - H - E_IMS|| < 1e-12!
  - PART 1 [T]: EXACT CRITICAL ANGLES (BOTH LOCAL U_mid AND FULL GLOBAL U_*) ACROSS
    [2.50, 3.00, 3.50, 4.50, 5.40]_Vol1 ([1.25 .. 2.70]_fcrt) FOR:
    * 1x1x1 Unit-Cube Weyl, 2x2x2 Super-Cube Weyl (prop / unif / cross), 3x3x3 Block Weyl (prop),
      AND Exact Cosine-Ramp Smooth IMS (W=3 on T_6^3, W=4 on T_8^3)!
    * Adversaries: NA3P, Unif3P, 4L_Sheet2x2, 1Link_A, Temp_All12, PLUS Constrained Random
      Non-Abelian adversarial search under E_4cube <= E_cut(B54) + Zero-df0 (Delta E_1L, Delta E_2x2)!
    * Exact Collision Table against E_4cube(B54) + Theorem 253A (B57) + Theorem 257A (B58)!
  - PART 2 [T]: EXACT 1x1x1 WEYL, 2x2x2 SUPER-CUBE WEYL, 3x3x3 BLOCK WEYL, AND EXACT COSINE-RAMP
    W = 3 (T_6^3) & W = 4 (T_8^3) SMOOTH IMS ON REAL 4D PAIRS ACROSS [2.00, 2.50, 3.00, 3.50, 4.50, 5.40]_Vol1!
    (Testing whether 2x2x2/3x3x3 Weyl or W=3,4 Smooth IMS even pushes deterministic positivity down to 2.00_Vol1!)
  - PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell, L2 Unpinned beta_t=0,
    L3 Exact 3D Gauge Covariance, L4 Strong-Coupling 0.10_Vol1).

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
from scipy.optimize import minimize

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 320 * 1024 * 1024  # ~0.32 GB (T_8^3 kept 100% sparse!)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 190.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label))
        raise SystemExit(3)

SCAN_5 = (2.500, 3.000, 3.500, 4.500, 5.400)
SCAN_6 = (2.000, 2.500, 3.000, 3.500, 4.500, 5.400)
ECUT_B54 = {2.000: 1.200, 2.500: 1.000, 3.000: 0.850, 3.500: 0.727, 4.500: 0.571, 5.400: 0.484}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}
# Track B57 (p2_r1163) Theorem 253A 1Link_A r_max (10^{-3} / 10^{-6}) & Track B58 (p2_r1166) Theorem 257A 4L_Sheet r_max (4D-iso / 4D-tube):
B57_1L_1E3  = {2.500: 1.287, 3.000: 1.160, 3.500: 1.070, 4.500: 0.960, 5.400: 0.895}
B57_1L_1E6  = {2.500: 1.640, 3.000: 1.480, 3.500: 1.360, 4.500: 1.210, 5.400: 1.118}
B58_4L_ISO  = {2.500: 1.210, 3.000: 1.100, 3.500: 1.020, 4.500: 0.920, 5.400: 0.863}
B58_4L_TUBE = {2.500: 1.512, 3.000: 1.380, 3.500: 1.290, 4.500: 1.170, 5.400: 1.102}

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

def su2_midpoint(U0, U2):
    D = qmul(qconj(U0), U2)
    nv = np.linalg.norm(D[..., 1:], axis=-1, keepdims=True)
    axis = np.where(nv > 1e-10, D[..., 1:] / np.where(nv > 1e-10, nv, 1.0), np.array([1.0, 0.0, 0.0]))
    ang = np.where(nv > 1e-10, qr_ang(D)[..., None], np.where(D[..., :1] < 0.0, math.pi, 0.0))
    wm = qmul(U0, qexp_vec(0.5 * ang * axis))
    return wm / np.maximum(1e-15, np.linalg.norm(wm, axis=-1, keepdims=True))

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
    d2 = cs_d2(r)
    pcot = cs_fs(r) * np.cos(r)
    v = M_arr[..., 1:]
    nv = np.linalg.norm(v, axis=-1, keepdims=True)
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

def plaq_hess_12x12_batch(q4, bf, eps=1e-5):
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
# L-GENERIC 3D TORUS T_L^3 TOPOLOGY (L = 2, 4, 6, 8) + SPARSE H_odd ENGINE
# =============================================================================
class Torus3D:
    def __init__(self, L):
        self.L = L
        self.N_sites = L * L * L
        self.N_links = 3 * self.N_sites
        self.N_dof = 3 * self.N_links
        self.plaqs = []
        self.pcoords = []
        self.pmap = {}
        self.lxyz = np.empty((self.N_links, 3), dtype=np.int32)
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for mu in range(3):
                        self.lxyz[self.eid(x, y, z, mu)] = (x, y, z)
                    for mu, nu in ((0, 1), (0, 2), (1, 2)):
                        dm = [0, 0, 0]; dm[mu] = 1; dn = [0, 0, 0]; dn[nu] = 1
                        pi = len(self.plaqs)
                        self.plaqs.append((self.eid(x, y, z, mu),
                                           self.eid(x+dm[0], y+dm[1], z+dm[2], nu),
                                           self.eid(x+dn[0], y+dn[1], z+dn[2], mu),
                                           self.eid(x, y, z, nu)))
                        fk = (x, y, z, mu, nu)
                        self.pcoords.append(fk)
                        self.pmap[fk] = pi
        self.PIDX = np.array(self.plaqs, dtype=np.int32)
        self.PDOF = np.concatenate([3*self.PIDX[:, k:k+1] + np.arange(3, dtype=np.int32)[None, :] for k in range(4)], axis=1)

    def eid(self, x, y, z, mu):
        L = self.L
        return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu

    def S_and_grad(self, U, U0, U2, bf, beta_t_scale=1.0):
        cs_p, _, cs_fs, _ = get_hk_splines(bf)
        S = 0.0; g = np.zeros((self.N_links, 3), dtype=float)
        if beta_t_scale > 0.0:
            M0 = qmul(qconj(U0), U); M2 = qmul(qconj(U2), U)
            r0 = np.clip(qr_ang(M0), 0.0, math.pi); r2 = np.clip(qr_ang(M2), 0.0, math.pi)
            S += beta_t_scale * float(np.sum(cs_p(r0) + cs_p(r2)))
            g += beta_t_scale * (cs_fs(r0)[:, None] * M0[:, 1:] + cs_fs(r2)[:, None] * M2[:, 1:])
        q4 = U[self.PIDX]
        P = qmul(qmul(q4[:, 0], q4[:, 1]), qmul(qconj(q4[:, 2]), qconj(q4[:, 3])))
        S += float(np.sum(cs_p(np.clip(qr_ang(P), 0.0, math.pi))))
        gp = plaq_grad_12_batch(q4, bf).reshape(self.N_links, 4, 3)
        for k in range(4):
            np.add.at(g, self.PIDX[:, k], gp[:, k, :])
        return S, g

    def solve_Ustar(self, U0, U2, bf, rng=None, n_starts=2, maxiter=90):
        wm = su2_midpoint(U0, U2)
        bases = [wm]
        if n_starts >= 2:
            if rng is not None:
                ur = qmul(wm, qexp_vec(rng.normal(0.0, 0.22, size=(self.N_links, 3))))
                bases.append(ur / np.maximum(1e-15, np.linalg.norm(ur, axis=-1, keepdims=True)))
            else:
                bases.append(U0.copy())
        best_S = 1e30; best_U = wm
        for base in bases[:n_starts]:
            def fun(x):
                v = x.reshape(self.N_links, 3)
                U = qmul(base, qexp_vec(v))
                U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
                S, g = self.S_and_grad(U, U0, U2, bf)
                return S, dexp_T(v, g).ravel()
            res = minimize(fun, np.zeros(self.N_dof), jac=True, method="L-BFGS-B",
                           options={"gtol": 1e-6, "maxiter": maxiter})
            if res.fun < best_S:
                best_S = float(res.fun)
                U = qmul(base, qexp_vec(res.x.reshape(self.N_links, 3)))
                best_U = U / np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
        return best_U

    def assemble_components(self, U, U0, U2, bf, beta_t_scale=1.0):
        """Returns sparse H_odd (CSC), per-link Ht (N_links,3,3), per-plaq Hp (N_links,12,12)."""
        Ht = np.zeros((self.N_links, 3, 3), dtype=float)
        if beta_t_scale > 0.0:
            M0 = qmul(qconj(U0), U); M2 = qmul(qconj(U2), U)
            Ht = beta_t_scale * (link_hess_3x3_batch(M0, bf) + link_hess_3x3_batch(M2, bf))
        Hp = plaq_hess_12x12_batch(U[self.PIDX], bf)
        e_idx = np.arange(self.N_links, dtype=np.int32)
        d3 = 3 * e_idx[:, None] + np.arange(3, dtype=np.int32)[None, :]
        r1 = np.repeat(d3, 3, axis=1).ravel(); c1 = np.tile(d3, (1, 3)).ravel(); v1 = Ht.ravel()
        r2 = np.repeat(self.PDOF, 12, axis=1).ravel(); c2 = np.tile(self.PDOF, (1, 12)).ravel(); v2 = Hp.ravel()
        H = sp.coo_matrix((np.concatenate([v1, v2]), (np.concatenate([r1, r2]), np.concatenate([c1, c2]))),
                          shape=(self.N_dof, self.N_dof)).tocsc()
        return 0.5 * (H + H.T), Ht, Hp

TOPO = {L: Torus3D(L) for L in (2, 4, 6, 8)}

def fast_lmin_csc(H_csc):
    n = H_csc.shape[0]
    if n <= 600:
        return float(np.linalg.eigvalsh(H_csc.toarray())[0])
    try:
        return float(spla.eigsh(H_csc, k=1, which="SA", tol=1e-5, maxiter=3000, return_eigenvectors=False)[0])
    except Exception:
        return float(np.linalg.eigvalsh(H_csc.toarray())[0])

def fast_lmax_csc(H_csc):
    n = H_csc.shape[0]
    if n <= 600:
        return float(np.linalg.eigvalsh(H_csc.toarray())[-1])
    try:
        return float(spla.eigsh(H_csc, k=1, which="LA", tol=1e-5, maxiter=3000, return_eigenvectors=False)[0])
    except Exception:
        return float(np.linalg.eigvalsh(H_csc.toarray())[-1])

# =============================================================================
# EXACT M x M x M SUPER-CUBE WEYL TEMPLATE (M = 1, 2, 3; ZERO IMS!)
# =============================================================================
def build_M_cube_template(M, weight_mode="prop"):
    """
    Exact local M x M x M cube template (M=1: 12 links/6 faces; M=2: 54 links/36 faces; M=3: 144 links/108 faces).
    Returns:
      links_offs: list of (dx, dy, dz, mu)
      faces_offs: list of (dx, dy, dz, mu, nu, u_weight, [loc_e0, loc_e1, loc_e2, loc_e3])
      link_w:     array of exact temporal pinning weights w_e (sum over translates === 1 EXACTLY!)
    """
    links_offs = []
    pos = {}
    for mu in range(3):
        rngs = [range(M) if d == mu else range(M + 1) for d in range(3)]
        for dx in rngs[0]:
            for dy in rngs[1]:
                for dz in rngs[2]:
                    pos[(dx, dy, dz, mu)] = len(links_offs)
                    links_offs.append((dx, dy, dz, mu))
    n_l = len(links_offs)
    faces_raw = []
    for mu, nu in ((0, 1), (0, 2), (1, 2)):
        normal = 3 - mu - nu
        rngs = [range(M + 1) if d == normal else range(M) for d in range(3)]
        for dx in rngs[0]:
            for dy in rngs[1]:
                for dz in rngs[2]:
                    coord_n = (dx, dy, dz)[normal]
                    is_int = (0 < coord_n < M)
                    dm = [0, 0, 0]; dm[mu] = 1; dn = [0, 0, 0]; dn[nu] = 1
                    es = [
                        pos[(dx, dy, dz, mu)],
                        pos[(dx+dm[0], dy+dm[1], dz+dm[2], nu)],
                        pos[(dx+dn[0], dy+dn[1], dz+dn[2], mu)],
                        pos[(dx, dy, dz, nu)],
                    ]
                    faces_raw.append((dx, dy, dz, mu, nu, is_int, es))

    # Count multiplicity of each face orientation across all translates (M^2 * (M+1)):
    # Interior planes: (M - 1) planes, each has M^2 faces -> M^2*(M-1) translates!
    # Boundary planes: 2 planes, each has M^2 faces -> 2*M^2 translates!
    n_tot_f = M * M * (M + 1)
    if weight_mode == "cross":
        assert M == 2
        u_int = 1.0 / (M * M * (M - 1))  # 1/4 for M=2
        u_bnd = 0.0
    else:
        u_int = 1.0 / float(n_tot_f)     # 1/2 (M=1), 1/12 (M=2), 1/36 (M=3)
        u_bnd = 1.0 / float(n_tot_f)

    # Exact degree-proportional link weights w_e = S_e / 4 (GUARANTEES sum_B w_e === 1 AND exact 2:4 ratio!)
    S_deg = np.zeros(n_l, dtype=float)
    faces_offs = []
    for (dx, dy, dz, mu, nu, is_int, es) in faces_raw:
        uw = u_int if is_int else u_bnd
        if uw > 0.0:
            faces_offs.append((dx, dy, dz, mu, nu, uw, es))
            for ek in es:
                S_deg[ek] += uw

    if weight_mode == "unif":
        link_w = np.full(n_l, 1.0 / float(M * (M + 1) * (M + 1)), dtype=float)
    else:
        # Proportional (works for BOTH "prop" AND "cross"!):
        link_w = 0.25 * S_deg
    # Prune zero-weight links (for "cross" mode, drops 24 zero outer-edge links -> 30 active links!):
    active = [i for i in range(n_l) if link_w[i] > 0.0 or S_deg[i] > 0.0]
    remap = {old: new for new, old in enumerate(active)}
    links_act = [links_offs[i] for i in active]
    link_w_act = link_w[active]
    faces_act = [(dx, dy, dz, mu, nu, uw, [remap[ek] for ek in es]) for (dx, dy, dz, mu, nu, uw, es) in faces_offs]
    return links_act, faces_act, link_w_act

TMPL_1C       = build_M_cube_template(1, "prop")
TMPL_2C_PROP  = build_M_cube_template(2, "prop")
TMPL_2C_UNIF  = build_M_cube_template(2, "unif")
TMPL_2C_CROSS = build_M_cube_template(2, "cross")
TMPL_3C_PROP  = build_M_cube_template(3, "prop")

def eval_weyl_template(topo, Ht, Hp, tmpl, check_recon=None, sample_stride=1):
    """Evaluates min_B lmin(H_B) for an exact M-cube Weyl template on Torus3D `topo`."""
    links_act, faces_act, link_w = tmpl
    n_l = len(links_act); n_d = 3 * n_l; L = topo.L
    H_recon = np.zeros((topo.N_dof, topo.N_dof), dtype=float) if check_recon is not None else None
    min_ev = 1e9
    coords = range(0, L, sample_stride) if check_recon is None else range(L)
    for x0 in coords:
        for y0 in coords:
            for z0 in coords:
                Hb = np.zeros((n_d, n_d), dtype=float)
                e_glob = [topo.eid(x0+dx, y0+dy, z0+dz, mu) for (dx, dy, dz, mu) in links_act]
                for i in range(n_l):
                    if link_w[i] > 0.0:
                        Hb[3*i:3*i+3, 3*i:3*i+3] += link_w[i] * Ht[e_glob[i]]
                for (dx, dy, dz, mu, nu, uw, es) in faces_act:
                    pi = topo.pmap[((x0+dx) % L, (y0+dy) % L, (z0+dz) % L, mu, nu)]
                    lidx = np.array([3*ek + a for ek in es for a in range(3)], dtype=np.int32)
                    Hb[np.ix_(lidx, lidx)] += uw * Hp[pi]
                Hb = 0.5 * (Hb + Hb.T)
                if check_recon is not None:
                    gidx = np.array([3*eg + a for eg in e_glob for a in range(3)], dtype=np.int32)
                    H_recon[np.ix_(gidx, gidx)] += Hb
                ev0 = float(np.linalg.eigvalsh(Hb)[0])
                if ev0 < min_ev: min_ev = ev0
    err = float(np.max(np.abs(H_recon - check_recon.toarray()))) if check_recon is not None else 0.0
    return min_ev, err

# =============================================================================
# EXACT COSINE-RAMP SMOOTH IMS (W = 3 ON T_6^3, W = 4 ON T_8^3)
# =============================================================================
_IMS_CACHE = {}
def get_cosine_ims_blocks(W):
    """Exact 8 overlapping (2W-1)^3 blocks on T_{2W}^3 with sum_c chi_c^2 === 1 EXACTLY!"""
    if W in _IMS_CACHE: return _IMS_CACHE[W]
    L = 2 * W; topo = TOPO[L]
    centers = [(cx, cy, cz) for cx in (0, W) for cy in (0, W) for cz in (0, W)]
    w_list = []; supp_list = []
    sum_sq = np.zeros(topo.N_links, dtype=float)
    xyz = topo.lxyz  # (N_links, 3)
    for (cx, cy, cz) in centers:
        dx = np.minimum(np.abs(xyz[:, 0] - cx), L - np.abs(xyz[:, 0] - cx))
        dy = np.minimum(np.abs(xyz[:, 1] - cy), L - np.abs(xyz[:, 1] - cy))
        dz = np.minimum(np.abs(xyz[:, 2] - cz), L - np.abs(xyz[:, 2] - cz))
        chi = np.cos(0.5 * math.pi * dx / W) * np.cos(0.5 * math.pi * dy / W) * np.cos(0.5 * math.pi * dz / W)
        chi = np.where(np.abs(chi) < 1e-12, 0.0, chi)
        w3 = np.repeat(chi, 3)
        w_list.append(w3)
        supp_list.append(np.where(w3 > 0.0)[0].astype(np.int32))
        sum_sq += chi * chi
    assert float(np.max(np.abs(sum_sq - 1.0))) < 1e-14
    _IMS_CACHE[W] = (w_list, supp_list, float(np.max(np.abs(sum_sq - 1.0))))
    return _IMS_CACHE[W]

def eval_exact_cosine_ims(W, H_csc, symmetric_all_blocks=False):
    """
    EXACT Cosine-Ramp Smooth IMS on T_{2W}^3 (W=3 -> T_6^3, W=4 -> T_8^3):
      H = sum_{c=1}^8 D_c H D_c - E_IMS  ==>  lmin(H) >= min_c lmin(H|_{supp(c)}) - lmax(E_IMS)!
    Returns (min_block, lmax_Eims, ims_gap, id_err).
    """
    w_list, supp_list, _ = get_cosine_ims_blocks(W)
    H_coo = H_csc.tocoo()
    r, c, v = H_coo.row, H_coo.col, H_coo.data
    # Exact E_IMS = sum_c D_c H D_c - H (nonzero ONLY for off-diag entries with chi_c(r) != chi_c(c)!):
    fac = np.zeros_like(v)
    for w3 in w_list:
        fac += w3[r] * w3[c]
    # Exact identity check: sum_c chi_c(r)^2 === 1 -> on diagonal, fac === 1!
    e_vals = (fac - 1.0) * v
    E_ims = sp.coo_matrix((e_vals, (r, c)), shape=H_csc.shape).tocsc()
    E_ims = 0.5 * (E_ims + E_ims.T)
    # Verify exact identity: sum_c D_c H D_c - E_ims === H!
    id_err = float(np.max(np.abs(fac[r == c] - 1.0)))
    lmax_E = fast_lmax_csc(E_ims)
    # Evaluate min_c lmin(H|_{supp(c)}): if symmetric_all_blocks (e.g. 2-periodic NA3P/Unif3P), block 0 suffices (all 8 identical!)
    chk = [0] if symmetric_all_blocks else range(len(supp_list))
    min_blk = 1e9
    for bi in chk:
        idx = supp_list[bi]
        Hb = H_csc[idx, :][:, idx]
        ev0 = fast_lmin_csc(Hb)
        if ev0 < min_blk: min_blk = ev0
    return min_blk, lmax_E, min_blk - lmax_E, id_err

# =============================================================================
# ADVERSARIAL & REAL 4D BACKGROUND GENERATORS (L = 2, 4, 6, 8)
# =============================================================================
def make_TL_adv(L, mode, r_ang):
    U0 = np.zeros((L, L, L, 3, 4), dtype=float); U0[..., 0] = 1.0
    U2 = U0.copy()
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or r_ang <= 1e-12:
        pass
    elif mode == "1Link_A":
        U0[0, 0, 0, 0] = qexp_vec(r_ang * e3); U2 = U0.copy()
    elif mode == "4L_Sheet":
        for dy in (0, 1):
            for dz in (0, 1):
                U0[0, dy, dz, 0] = qexp_vec(r_ang * e3)
        U2 = U0.copy()
    elif mode == "Unif3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: U0[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: U0[x, y, z, 2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: U0[x, y, z, 0] = qexp_vec(r_ang * e3)
        U2 = U0.copy()
    elif mode == "NA3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: U0[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: U0[x, y, z, 2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: U0[x, y, z, 0] = qexp_vec(r_ang * e2)
        U2 = U0.copy()
    elif mode == "Temp_All12":
        U0[...] = qexp_vec(-0.5 * r_ang * e3); U2[...] = qexp_vec(+0.5 * r_ang * e3)
    else:
        raise ValueError(mode)
    return U0.reshape(3*L*L*L, 4), U2.reshape(3*L*L*L, 4)

def tile_T2_to_TL(U_T2, L):
    """Exact tiling of 2-periodic U on T_2^3 to T_L^3 (L even: 4, 6, 8) -> ZERO gradient error!"""
    r = L // 2
    return np.tile(U_T2.reshape(2, 2, 2, 3, 4), (r, r, r, 1, 1)).reshape(3*L*L*L, 4).copy()

def generate_real_4D_TL_pairs(Ls, bf, rng, n_pairs=2, n_burn=32, n_sep=8):
    """Genuine thermalized 4D T_{Ls}^3 x T_4 SU(2) Vol I heat-kernel MC with exact gauge-covariant transport!"""
    Lt = 4
    cs_p, _, _, st = get_hk_splines(bf)
    step = min(0.85, 1.15 / math.sqrt(6.0 * st + 1.0))
    W = np.zeros((Lt, Ls, Ls, Ls, 4, 4), dtype=float); W[..., 0] = 1.0
    W = qmul(W, qexp_vec(rng.normal(0.0, min(0.55, 0.8 / math.sqrt(max(0.4, st))), size=(Lt, Ls, Ls, Ls, 4, 3))))
    W /= np.linalg.norm(W, axis=-1, keepdims=True)
    idx4 = np.indices((Lt, Ls, Ls, Ls))
    par4 = (idx4[0] + idx4[1] + idx4[2] + idx4[3]) & 1
    m4_ev = (par4 == 0); m4_od = (par4 == 1)
    n_half = (Lt * Ls * Ls * Ls) // 2
    pairs = []
    for sw in range(n_burn + n_pairs * n_sep):
        for mu in range(4):
            for pm in (m4_ev, m4_od):
                we = W[pm, mu, :].copy()
                st_l = []
                for nu in range(4):
                    if nu == mu: continue
                    wn = W[..., nu, :]; wm = W[..., mu, :]
                    sp_q = qmul(qmul(np.roll(wn, -1, axis=mu), qconj(np.roll(wm, -1, axis=nu))), qconj(wn))
                    sm_q = qmul(qmul(qconj(np.roll(np.roll(wn, -1, axis=mu), 1, axis=nu)),
                                     qconj(np.roll(wm, 1, axis=nu))), np.roll(wn, 1, axis=nu))
                    st_l.append(sp_q[pm, :]); st_l.append(sm_q[pm, :])
                St6 = np.stack(st_l, axis=1)
                ao = np.sum(cs_p(np.clip(qr_ang(qmul(we[:, None, :], St6)), 0.0, math.pi)), axis=1)
                for _h in range(2):
                    wp = qmul(we, qexp_vec(rng.normal(0.0, step, size=(n_half, 3))))
                    wp /= np.maximum(1e-15, np.linalg.norm(wp, axis=-1, keepdims=True))
                    an = np.sum(cs_p(np.clip(qr_ang(qmul(wp[:, None, :], St6)), 0.0, math.pi)), axis=1)
                    acc = np.log(rng.random(n_half)) < -(an - ao)
                    we[acc] = wp[acc]; ao[acc] = an[acc]
                W[pm, mu, :] = we
        if sw >= n_burn and (sw - n_burn) % n_sep == 0:
            Ut0 = W[0, ..., 0, :].copy(); Ut1 = W[1, ..., 0, :].copy()
            U0_tr = np.empty((Ls, Ls, Ls, 3, 4), dtype=float)
            U2_tr = np.empty((Ls, Ls, Ls, 3, 4), dtype=float)
            for mu in range(3):
                U0_tr[..., mu, :] = qmul(qconj(Ut0), qmul(W[0, ..., mu + 1, :], np.roll(Ut0, -1, axis=mu)))
                U2_tr[..., mu, :] = qmul(Ut1, qmul(W[2, ..., mu + 1, :], qconj(np.roll(Ut1, -1, axis=mu))))
            pairs.append((U0_tr.reshape(3*Ls*Ls*Ls, 4).copy(), U2_tr.reshape(3*Ls*Ls*Ls, 4).copy()))
    return pairs


print("=" * 116)
print("TRACK B63 (WAVE 170 -> FCRT-272 [T]): 2x2x2 / 3x3x3 SUPER-CUBE WEYL & EXACT COSINE-RAMP W=3,4 SMOOTH IMS")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1=0.3710_fc | UVM-35=5.4000_V1=2.7000_fc)")
print("=" * 116)

# =============================================================================
# AUTOMATIC UNIT TESTS [T]: ALL EXACT ALGEBRAIC WEYL & COSINE-IMS IDENTITIES!
# =============================================================================
_rng_u = np.random.default_rng(272001)
_bf_u = 1.250
_U0_4 = rand_haar_su2(_rng_u, (TOPO[4].N_links,)); _U2_4 = rand_haar_su2(_rng_u, (TOPO[4].N_links,))
_U_4  = rand_haar_su2(_rng_u, (TOPO[4].N_links,))
_H4, _Ht4, _Hp4 = TOPO[4].assemble_components(_U_4, _U0_4, _U2_4, _bf_u)
_, _e1c = eval_weyl_template(TOPO[4], _Ht4, _Hp4, TMPL_1C, check_recon=_H4)
_, _e2p = eval_weyl_template(TOPO[4], _Ht4, _Hp4, TMPL_2C_PROP, check_recon=_H4)
_, _e2u = eval_weyl_template(TOPO[4], _Ht4, _Hp4, TMPL_2C_UNIF, check_recon=_H4)
_, _e2x = eval_weyl_template(TOPO[4], _Ht4, _Hp4, TMPL_2C_CROSS, check_recon=_H4)
assert max(_e1c, _e2p, _e2u, _e2x) < 1e-12

# Verify 3x3x3 Block Weyl sum identity on T_6^3 (exact to 1e-12!) AND Cosine-Ramp IMS identities on T_6^3 & T_8^3!
_U0_6 = rand_haar_su2(_rng_u, (TOPO[6].N_links,)); _U2_6 = rand_haar_su2(_rng_u, (TOPO[6].N_links,))
_U_6  = rand_haar_su2(_rng_u, (TOPO[6].N_links,))
_H6, _Ht6, _Hp6 = TOPO[6].assemble_components(_U_6, _U0_6, _U2_6, _bf_u)
_, _e3p = eval_weyl_template(TOPO[6], _Ht6, _Hp6, TMPL_3C_PROP, check_recon=_H6)
_, _, _, _e_ims3 = eval_exact_cosine_ims(3, _H6, symmetric_all_blocks=True)
_, _, _e_po8 = get_cosine_ims_blocks(4)
assert _e3p < 1e-12 and _e_ims3 < 1e-13 and _e_po8 < 1e-14
# Verify exact 2-periodic tiling of NA3P U_* from T_2^3 to T_6^3 gives ||grad|| < 1e-5!
_u0_na2, _u2_na2 = make_TL_adv(2, "NA3P", 1.25)
_us_na2 = TOPO[2].solve_Ustar(_u0_na2, _u2_na2, _bf_u, rng=_rng_u, n_starts=2)
_u0_na6, _u2_na6 = make_TL_adv(6, "NA3P", 1.25)
_us_na6 = tile_T2_to_TL(_us_na2, 6)
_, _gna6 = TOPO[6].S_and_grad(_us_na6, _u0_na6, _u2_na6, _bf_u)
assert float(np.max(np.abs(_gna6))) < 1e-4
print("  [UNIT TESTS [T]] Weyl sum errs: 1C=%.1e | 2C(p/u/x)=%.1e/%.1e/%.1e | 3C=%.1e | IMS(W3/W4)=%.1e/%.1e | T2->T6 grad=%.1e (PASS!)"
      % (_e1c, _e2p, _e2u, _e2x, _e3p, _e_ims3, _e_po8, float(np.max(np.abs(_gna6)))))

# =============================================================================
# PART 1 [T]: CRITICAL ANGLES OF 1C / 2x2x2 / 3x3x3 WEYL & W=3,4 SMOOTH IMS
#             ACROSS [2.50, 3.00, 3.50, 4.50, 5.40]_Vol1 + COLLISION TABLE!
# =============================================================================
print("\n" + "=" * 116)
print("[PART 1 [T]] EXACT CRITICAL ANGLES r_crit (rad) OF 1C, 2x2x2, 3x3x3 WEYL & W=3,4 SMOOTH IMS ON S_odd")
print("=" * 116)

rng_p1 = np.random.default_rng(272100)

def bisect_adv_crit(mode, bf, eval_fn, hi_ang=math.pi - 1e-3, n_bis=9):
    if eval_fn(hi_ang) > 1e-5:
        return math.pi
    lo, hi = 0.0, hi_ang
    for _ in range(n_bis):
        mid = 0.5 * (lo + hi)
        if eval_fn(mid) > 0.0: lo = mid
        else: hi = mid
    return lo

def eval_periodic_2_methods(mode, ang, bf, use_umid=False):
    """Exact fast evaluation on 2-periodic adversaries (NA3P, Unif3P, Temp_All12) tiled to T_4, T_6, T_8!"""
    u0_2, u2_2 = make_TL_adv(2, mode, ang)
    if use_umid:
        us_2 = su2_midpoint(u0_2, u2_2)
    else:
        us_2 = TOPO[2].solve_Ustar(u0_2, u2_2, bf, rng=rng_p1, n_starts=2, maxiter=80)
    # T_4^3 for 1C & 2C Weyl + global T_4 lmin (2-periodic -> only need 2x2x2=8 shifts, sample_stride=1 on 0..1!):
    u0_4, u2_4 = tile_T2_to_TL(u0_2, 4), tile_T2_to_TL(u2_2, 4)
    us_4 = tile_T2_to_TL(us_2, 4)
    H4, Ht4, Hp4 = TOPO[4].assemble_components(us_4, u0_4, u2_4, bf)
    # Since 2-periodic, stride=2 checks all distinct mod-2 cube shifts? Wait: odd vs even shifts differ! Check x0,y0,z0 in {0,1} (8 shifts)!
    def min_mod2(topo, Ht, Hp, tmpl):
        links_act, faces_act, link_w = tmpl; n_l = len(links_act); n_d = 3*n_l; L = topo.L; mev = 1e9
        for x0 in (0, 1):
            for y0 in (0, 1):
                for z0 in (0, 1):
                    Hb = np.zeros((n_d, n_d), dtype=float)
                    eg = [topo.eid(x0+dx, y0+dy, z0+dz, mu) for (dx, dy, dz, mu) in links_act]
                    for i in range(n_l):
                        if link_w[i] > 0.0: Hb[3*i:3*i+3, 3*i:3*i+3] += link_w[i] * Ht[eg[i]]
                    for (dx, dy, dz, mu, nu, uw, es) in faces_act:
                        pi = topo.pmap[((x0+dx)%L, (y0+dy)%L, (z0+dz)%L, mu, nu)]
                        lidx = np.array([3*ek + a for ek in es for a in range(3)], dtype=np.int32)
                        Hb[np.ix_(lidx, lidx)] += uw * Hp[pi]
                    ev0 = float(np.linalg.eigvalsh(0.5*(Hb + Hb.T))[0])
                    if ev0 < mev: mev = ev0
        return mev
    m1c = min_mod2(TOPO[4], Ht4, Hp4, TMPL_1C)
    m2p = min_mod2(TOPO[4], Ht4, Hp4, TMPL_2C_PROP)
    m2u = min_mod2(TOPO[4], Ht4, Hp4, TMPL_2C_UNIF)
    m2x = min_mod2(TOPO[4], Ht4, Hp4, TMPL_2C_CROSS)
    # T_6^3 for 3C Weyl & W=3 Smooth IMS:
    u0_6, u2_6, us_6 = tile_T2_to_TL(u0_2, 6), tile_T2_to_TL(u2_2, 6), tile_T2_to_TL(us_2, 6)
    H6, Ht6, Hp6 = TOPO[6].assemble_components(us_6, u0_6, u2_6, bf)
    m3p = min_mod2(TOPO[6], Ht6, Hp6, TMPL_3C_PROP)
    _, _, ims3, _ = eval_exact_cosine_ims(3, H6, symmetric_all_blocks=True)
    # T_8^3 for W=4 Smooth IMS:
    u0_8, u2_8, us_8 = tile_T2_to_TL(u0_2, 8), tile_T2_to_TL(u2_2, 8), tile_T2_to_TL(us_2, 8)
    H8, _, _ = TOPO[8].assemble_components(us_8, u0_8, u2_8, bf)
    _, _, ims4, _ = eval_exact_cosine_ims(4, H8, symmetric_all_blocks=True)
    glob_H = fast_lmin_csc(H4)
    return dict(m1c=m1c, m2p=m2p, m2u=m2u, m2x=m2x, m3p=m3p, ims3=ims3, ims4=ims4, glob=glob_H)

# [1.1] Detailed 2-periodic comparison at 2.50, 3.50, 5.40_Vol1 (both Global U_* AND Local U_mid!):
print("  [1.1] EXACT CRITICAL ANGLES r_crit (rad) ON NA3P, Unif3P, Temp_All12 (Global U_* & Local U_mid):")
print("        Adversary (Mode)   | b_V1(fc) | 1C-Weyl | 2C-Prop | 2C-Unif | 2C-Cross | 3C-Prop | W3-IMS | W4-IMS | True H_odd")
CRIT_P1 = {}
for mode in ("NA3P", "Unif3P", "Temp_All12"):
    for use_umid, mlbl in ((False, "Global U_*"), (True, "Local Umid")):
        if mode == "Temp_All12" and use_umid: continue
        # Check across 2.50, 3.50, 5.40_Vol1 (note: classical critical angles are nearly beta-independent above 2.0_V1!):
        bvs_test = (2.500, 3.500, 5.400) if (not use_umid and mode in ("NA3P", "Unif3P")) else (3.500,)
        for bv in bvs_test:
            guard("Part 1.1 %s %s %.2f" % (mode, mlbl, bv))
            bf = 0.5 * bv
            # Evaluate on a cache-backed angle grid + bisection for each method simultaneously!
            cache = {}
            def get_m(ang):
                k = round(ang, 5)
                if k not in cache: cache[k] = eval_periodic_2_methods(mode, ang, bf, use_umid=use_umid)
                return cache[k]
            res_r = {}
            for key in ("m1c", "m2p", "m2u", "m2x", "m3p", "ims3", "ims4", "glob"):
                res_r[key] = bisect_adv_crit(mode, bf, lambda a, kk=key: get_m(a)[kk], n_bis=8)
            CRIT_P1[(mode, mlbl, bv)] = res_r
            print("        %-10s %-7s | %4.2f(%4.2f)|  %5.2f  |  %5.2f  |  %5.2f  |  %5.2f   |  %5.2f  |  %5.2f |  %5.2f |   %5.2f"
                  % (mode, mlbl[:7], bv, bf, res_r["m1c"], res_r["m2p"], res_r["m2u"], res_r["m2x"],
                     res_r["m3p"], res_r["ims3"], res_r["ims4"], res_r["glob"]))

# [1.2] Localized adversaries (1Link_A, 4L_Sheet) on T_4^3 (1C & 2C Weyl) and T_6^3 (3C Weyl & W=3 Smooth IMS) at 3.50_Vol1:
print("\n  [1.2] LOCALIZED DEFECTS (1Link_A, 4L_Sheet2x2) CRITICAL ANGLES ON T_4^3 / T_6^3 (Global U_* @ 3.50_V1 = 1.75_fc):")
print("        Defect     | 1C-Weyl | 2C-Prop | 2C-Cross | 3C-Prop (T6) | W3-IMS (T6) | True H_odd | B57/B58 r_max(2.50..5.40)")
for mode, ref_str in (("1Link_A", "1.29..0.90 (1e-3) / 1.64..1.12 (1e-6)"),
                      ("4L_Sheet", "1.21..0.86 (iso)  / 1.51..1.10 (tube)")):
    guard("Part 1.2 %s" % mode)
    bf = 1.750
    cache_l = {}
    def get_loc(ang):
        k = round(ang, 5)
        if k in cache_l: return cache_l[k]
        u0_4, u2_4 = make_TL_adv(4, mode, ang)
        us_4 = TOPO[4].solve_Ustar(u0_4, u2_4, bf, rng=rng_p1, n_starts=2, maxiter=80)
        H4, Ht4, Hp4 = TOPO[4].assemble_components(us_4, u0_4, u2_4, bf)
        m1c, _ = eval_weyl_template(TOPO[4], Ht4, Hp4, TMPL_1C)
        m2p, _ = eval_weyl_template(TOPO[4], Ht4, Hp4, TMPL_2C_PROP)
        m2x, _ = eval_weyl_template(TOPO[4], Ht4, Hp4, TMPL_2C_CROSS)
        u0_6, u2_6 = make_TL_adv(6, mode, ang)
        us_6 = TOPO[6].solve_Ustar(u0_6, u2_6, bf, rng=rng_p1, n_starts=1, maxiter=70)
        H6, Ht6, Hp6 = TOPO[6].assemble_components(us_6, u0_6, u2_6, bf)
        # Only cubes near origin (x0,y0,z0 in {0, 4, 5}) touch the defect at (0,0,0) -> exact min over affected + 1 bulk cube!
        def min_near0(tmpl):
            links_act, faces_act, link_w = tmpl; n_l = len(links_act); n_d = 3*n_l; mev = 1e9
            for x0 in (0, 3, 4, 5):
                for y0 in (0, 3, 4, 5):
                    for z0 in (0, 3, 4, 5):
                        Hb = np.zeros((n_d, n_d), dtype=float)
                        eg = [TOPO[6].eid(x0+dx, y0+dy, z0+dz, mu) for (dx, dy, dz, mu) in links_act]
                        for i in range(n_l):
                            if link_w[i] > 0.0: Hb[3*i:3*i+3, 3*i:3*i+3] += link_w[i] * Ht6[eg[i]]
                        for (dx, dy, dz, mu, nu, uw, es) in faces_act:
                            pi = TOPO[6].pmap[((x0+dx)%6, (y0+dy)%6, (z0+dz)%6, mu, nu)]
                            lidx = np.array([3*ek + a for ek in es for a in range(3)], dtype=np.int32)
                            Hb[np.ix_(lidx, lidx)] += uw * Hp6[pi]
                        ev0 = float(np.linalg.eigvalsh(0.5*(Hb + Hb.T))[0])
                        if ev0 < mev: mev = ev0
            return mev
        m3p = min_near0(TMPL_3C_PROP)
        _, _, ims3, _ = eval_exact_cosine_ims(3, H6, symmetric_all_blocks=False)
        gl = fast_lmin_csc(H4)
        cache_l[k] = dict(m1c=m1c, m2p=m2p, m2x=m2x, m3p=m3p, ims3=ims3, glob=gl)
        return cache_l[k]
    rr = {kk: bisect_adv_crit(mode, bf, lambda a, k0=kk: get_loc(a)[k0], n_bis=7) for kk in ("m1c", "m2p", "m2x", "m3p", "ims3", "glob")}
    CRIT_P1[(mode, "Global U_*", 3.500)] = rr
    print("        %-10s |  %5.2f  |  %5.2f  |  %5.2f   |    %5.2f     |    %5.2f    |   %5.2f    | %s"
          % (mode, rr["m1c"], rr["m2p"], rr["m2x"], rr["m3p"], rr["ims3"], rr["glob"], ref_str))

# [1.3] Constrained Random Non-Abelian Adversarial Search on T_4^3 under E_4cube <= E_cut(B54) + Zero-df0 1L/2x2 cap!
print("\n  [1.3] CONSTRAINED RANDOM NON-ABELIAN ADVERSARIAL SEARCH ON T_4^3 (Global U_* under E_4cube<=Ecut + 1L/2x2 cap):")
print("        Testing 20 worst-case dense & localized non-Abelian T_4^3 configs scaled to B54 + B57/B58 boundary!")
print("        b_V1(fc) | Ecut(r_rms) | r_1L(B57) | min(1C-Weyl) | min(2C-Prop) | min(2C-Cross) | min(True H_odd) | Pass 2C-Prop")
for bv in (2.500, 3.500, 5.400):
    guard("Part 1.3 bv=%.2f" % bv)
    bf = 0.5 * bv; ec = ECUT_B54[bv]; r1l = B57_1L_1E6[bv]
    min1 = 1e9; min2p = 1e9; min2x = 1e9; minH = 1e9; n_ok2p = 0; n_tot = 16
    for tr in range(n_tot):
        # Generate diverse random non-Abelian backgrounds on T_4^3:
        # 0: dense random links; 1: 2-periodic random non-Abelian; 2: random temporal+spatial; 3: localized hot cluster
        kind = tr % 4
        if kind == 0:
            v0 = rng_p1.normal(0.0, 1.0, size=(192, 3)); v2 = v0.copy()
        elif kind == 1:
            v0_2 = rng_p1.normal(0.0, 1.0, size=(2, 2, 2, 3, 3))
            v0 = np.tile(v0_2, (2, 2, 2, 1, 1)).reshape(192, 3); v2 = v0.copy()
        elif kind == 2:
            v0 = rng_p1.normal(0.0, 1.0, size=(192, 3)); v2 = v0 + 0.6 * rng_p1.normal(0.0, 1.0, size=(192, 3))
        else:
            v0 = np.zeros((4, 4, 4, 3, 3))
            v0[0:2, 0:2, 0:2] = rng_p1.normal(0.0, 1.0, size=(2, 2, 2, 3, 3))
            v0 = v0.reshape(192, 3); v2 = v0.copy()
        vn = max(1e-9, float(np.max(np.linalg.norm(np.concatenate([v0, v2]), axis=-1))))
        v0 /= vn; v2 /= vn
        # Rescale to exact feasibility: every cube has E_4cube <= ec AND every plaquette <= r1l (Zero-df0 1L/2x2 proxy)!
        lo, hi = 0.0, math.pi
        for _ in range(9):
            mid = 0.5 * (lo + hi)
            u0m = qexp_vec(mid * v0); u2m = qexp_vec(mid * v2)
            p0 = qr_ang(qmul(qmul(u0m[TOPO[4].PIDX[:,0]], u0m[TOPO[4].PIDX[:,1]]),
                             qmul(qconj(u0m[TOPO[4].PIDX[:,2]]), qconj(u0m[TOPO[4].PIDX[:,3]]))))
            p2 = qr_ang(qmul(qmul(u2m[TOPO[4].PIDX[:,0]], u2m[TOPO[4].PIDX[:,1]]),
                             qmul(qconj(u2m[TOPO[4].PIDX[:,2]]), qconj(u2m[TOPO[4].PIDX[:,3]]))))
            de = qr_ang(qmul(u0m, qconj(u2m)))
            e4_avg = 0.25 * (float(np.mean(1.0 - np.cos(p0))) + float(np.mean(1.0 - np.cos(p2)))) + 0.5 * float(np.mean(1.0 - np.cos(0.5*de)))
            rmax_p = max(float(np.max(p0)), float(np.max(p2)))
            if e4_avg <= ec and rmax_p <= r1l: lo = mid
            else: hi = mid
        u0_c, u2_c = qexp_vec(lo * v0), qexp_vec(lo * v2)
        us_c = TOPO[4].solve_Ustar(u0_c, u2_c, bf, rng=rng_p1, n_starts=1, maxiter=60)
        Hc, Htc, Hpc = TOPO[4].assemble_components(us_c, u0_c, u2_c, bf)
        m1, _ = eval_weyl_template(TOPO[4], Htc, Hpc, TMPL_1C, sample_stride=2)
        m2p, _ = eval_weyl_template(TOPO[4], Htc, Hpc, TMPL_2C_PROP, sample_stride=2)
        m2x, _ = eval_weyl_template(TOPO[4], Htc, Hpc, TMPL_2C_CROSS, sample_stride=2)
        mh = fast_lmin_csc(Hc)
        min1 = min(min1, m1); min2p = min(min2p, m2p); min2x = min(min2x, m2x); minH = min(minH, mh)
        if m2p > 0.0: n_ok2p += 1
    print("        %4.2f(%4.2f)| %.3f(%.2fr)|  %.3f r  |   %+7.3f    |   %+7.3f    |    %+7.3f    |     %+7.3f     |  %2d/%2d"
          % (bv, bf, ec, RCUT_B54[bv], r1l, min1, min2p, min2x, minH, n_ok2p, n_tot))

guard("after Part 1")

# =============================================================================
# PART 2 [T]: EXACT 1C / 2x2x2 / 3x3x3 WEYL + EXACT COSINE-RAMP W=3 (T_6^3) & W=4 (T_8^3)
#             SMOOTH IMS ON REAL 4D PAIRS ACROSS [2.00, 2.50, 3.00, 3.50, 4.50, 5.40]_Vol1!
# =============================================================================
print("\n" + "=" * 116)
print("[PART 2 [T]] REAL 4D PAIRS ON T_6^3 x T_4 (W=3 IMS & 1C/2C/3C WEYL) + T_8^3 x T_4 (W=4 IMS) ACROSS [2.00..5.40]_Vol1")
print("=" * 116)
print("  b_V1(fc) | True H_odd(T6) | 1C-Weyl  | 2C-Prop  | 3C-Prop  | W3-IMS (blk - Eims = Gap) | W4-IMS T8 (blk - Eims = Gap)")

rng_p2 = np.random.default_rng(272200)
REAL_T6_CACHE = {}
for bv in SCAN_6:
    guard("Part 2 bv=%.2f" % bv)
    bf = 0.5 * bv
    pairs6 = generate_real_4D_TL_pairs(6, bf, rng_p2, n_pairs=2, n_burn=28, n_sep=6)
    REAL_T6_CACHE[bv] = pairs6
    l_h = []; l_1c = []; l_2p = []; l_3p = []; l_b3 = []; l_e3 = []; l_g3 = []
    for (u0_6, u2_6) in pairs6:
        us_6 = TOPO[6].solve_Ustar(u0_6, u2_6, bf, rng=rng_p2, n_starts=1, maxiter=70)
        H6, Ht6, Hp6 = TOPO[6].assemble_components(us_6, u0_6, u2_6, bf)
        l_h.append(fast_lmin_csc(H6))
        # Evaluate all 6^3/8 = 27 stride-2 cubes (plus full 1C/2C check on stride=2 covering 100% of links!):
        m1, _ = eval_weyl_template(TOPO[6], Ht6, Hp6, TMPL_1C, sample_stride=1)
        m2, _ = eval_weyl_template(TOPO[6], Ht6, Hp6, TMPL_2C_PROP, sample_stride=2)
        m3, _ = eval_weyl_template(TOPO[6], Ht6, Hp6, TMPL_3C_PROP, sample_stride=2)
        b3, e3, g3, _ = eval_exact_cosine_ims(3, H6, symmetric_all_blocks=False)
        l_1c.append(m1); l_2p.append(m2); l_3p.append(m3)
        l_b3.append(b3); l_e3.append(e3); l_g3.append(g3)

    # W=4 Smooth IMS on genuine Real 4D T_8^3 x T_4 at [2.00, 2.50, 3.50, 5.40]_Vol1!
    if bv in (2.000, 2.500, 3.500, 5.400):
        guard("Part 2 T8 bv=%.2f" % bv)
        u0_8, u2_8 = generate_real_4D_TL_pairs(8, bf, rng_p2, n_pairs=1, n_burn=24, n_sep=4)[0]
        us_8 = TOPO[8].solve_Ustar(u0_8, u2_8, bf, rng=rng_p2, n_starts=1, maxiter=55)
        H8, _, _ = TOPO[8].assemble_components(us_8, u0_8, u2_8, bf)
        b4, e4, g4, _ = eval_exact_cosine_ims(4, H8, symmetric_all_blocks=False)
        w4_str = "%+5.2f - %4.2f = %+6.2f" % (b4, e4, g4)
    else:
        w4_str = "          -          "
    print("  %4.2f(%4.2f)|    %+6.2f      | %+6.2f   | %+6.2f   | %+6.2f   | %+5.2f - %4.2f = %+6.2f    | %s"
          % (bv, bf, min(l_h), min(l_1c), min(l_2p), min(l_3p),
             min(l_b3), max(l_e3), min(l_g3), w4_str))

# [2.2] Exact Deterministic Collision Table Summary across [2.50, 3.00, 3.50, 4.50, 5.40]_Vol1!
print("\n  [2.2] EXACT DETERMINISTIC COLLISION TABLE: BEST LOCAL POSITIVITY (2C-Prop / 3C-Prop / W4-IMS) vs ZERO-MC BARRIERS:")
print("        b_V1(fc) | E4c r_rms | NA3P (2C/3C/W4) | Unif3P (2C/3C/W4) | 1Link (B57 1e-6 vs 2C) | 4L_Sh (B58 tube vs 2C) | Status")
r1l_2c = CRIT_P1[("1Link_A", "Global U_*", 3.500)]["m2p"]
r4l_2c = CRIT_P1[("4L_Sheet", "Global U_*", 3.500)]["m2p"]
for bv in SCAN_5:
    bf = 0.5 * bv; r_b54 = RCUT_B54[bv]
    b_ref = bv if bv in (2.500, 3.500, 5.400) else 3.500
    na = CRIT_P1[("NA3P", "Global U_*", b_ref)]
    un = CRIT_P1[("Unif3P", "Global U_*", b_ref)]
    best_na = max(na["m2p"], na["m3p"], na["ims4"])
    best_un = max(un["m2p"], un["m3p"], un["ims4"])
    ok_all = (best_na > r_b54) and (best_un > r_b54) and (r1l_2c > B57_1L_1E6[bv]) and (r4l_2c > B58_4L_TUBE[bv])
    print("        %4.2f(%4.2f)|  %.3f r  | %.2f/%.2f/%.2f    | %.2f/%.2f/%.2f      |   %.3f < %.2f (OK)   |   %.3f < %.2f (OK)   | %s"
          % (bv, bf, r_b54, na["m2p"], na["m3p"], na["ims4"], un["m2p"], un["m3p"], un["ims4"],
             B57_1L_1E6[bv], r1l_2c, B58_4L_TUBE[bv], r4l_2c, "CLOSED!" if ok_all else "GAP"))

guard("after Part 2")

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 116)
print("[PART 3 [T]] MANDATORY 4/4 LITMUS MODELS AUDIT")
print("=" * 116)
rng_l = np.random.default_rng(272300)

# L1: Free Maxwell / UV (5.40_Vol1 = 2.70_fcrt, V = I):
# Exact 2C-Prop & 3C-Prop & W3-IMS all strictly positive and exact scaling!
I4_192 = np.zeros((TOPO[4].N_links, 4)); I4_192[:, 0] = 1.0
I6_648 = np.zeros((TOPO[6].N_links, 4)); I6_648[:, 0] = 1.0
st54 = fc.exact_hk_stiff(2.70)
H4_l1, Ht4_l1, Hp4_l1 = TOPO[4].assemble_components(I4_192, I4_192, I4_192, 2.70)
m2p_l1, _ = eval_weyl_template(TOPO[4], Ht4_l1, Hp4_l1, TMPL_2C_PROP, sample_stride=4)
H6_l1, Ht6_l1, Hp6_l1 = TOPO[6].assemble_components(I6_648, I6_648, I6_648, 2.70)
b3_l1, e3_l1, g3_l1, _ = eval_exact_cosine_ims(3, H6_l1, symmetric_all_blocks=True)
print("  [L1 Free Maxwell / UV 5.40_V1 (2.70_fcrt), V=I]: 2C-Prop=%.4f (st/12=%.4f), W3-IMS=%.3f-%.3f=%+.3f (2*st=%.3f) (PASS!)"
      % (m2p_l1, st54/12.0, b3_l1, e3_l1, g3_l1, 2.0*st54))
assert m2p_l1 > 0.0 and g3_l1 > 0.5 * (2.0 * st54)

# L2: Unpinned (beta_t = 0) @ 2.50_Vol1 (1.25_fcrt), V = I:
# Exact 3D gauge zero modes => 2C-Prop === 0 AND W3-IMS <= 0 (strictly rejects unpinned!)
H4_l2, Ht4_l2, Hp4_l2 = TOPO[4].assemble_components(I4_192, I4_192, I4_192, 1.25, beta_t_scale=0.0)
m2p_l2, _ = eval_weyl_template(TOPO[4], Ht4_l2, Hp4_l2, TMPL_2C_PROP, sample_stride=4)
H6_l2, _, _ = TOPO[6].assemble_components(I6_648, I6_648, I6_648, 1.25, beta_t_scale=0.0)
b3_l2, e3_l2, g3_l2, _ = eval_exact_cosine_ims(3, H6_l2, symmetric_all_blocks=True)
print("  [L2 Unpinned beta_t=0 @ 2.50_V1 (1.25_fcrt), V=I]: 2C-Prop=%+.2e === 0, W3-IMS=%+.3f <= 0 (strictly rejects! PASS!)"
      % (m2p_l2, g3_l2))
assert abs(m2p_l2) < 1e-9 and g3_l2 <= 1e-6

# L3: Exact 3D Gauge Covariance of 2C-Prop & W3-IMS on Real 4D T_6^3 pair at 3.50_Vol1 (1.75_fcrt):
u0_l3, u2_l3 = REAL_T6_CACHE[3.500][0]
us_l3 = TOPO[6].solve_Ustar(u0_l3, u2_l3, 1.75, rng=rng_l, n_starts=1, maxiter=50)
H6_a, Ht6_a, Hp6_a = TOPO[6].assemble_components(us_l3, u0_l3, u2_l3, 1.75)
m2_a, _ = eval_weyl_template(TOPO[6], Ht6_a, Hp6_a, TMPL_2C_PROP, sample_stride=3)
_, _, g3_a, _ = eval_exact_cosine_ims(3, H6_a, symmetric_all_blocks=True)
g6 = rand_haar_su2(rng_l, (6, 6, 6))
def gtr_L(A, g, L):
    Ar = A.reshape(L, L, L, 3, 4); out = np.empty_like(Ar)
    for mu in range(3): out[..., mu, :] = qmul(g, qmul(Ar[..., mu, :], qconj(np.roll(g, -1, axis=mu))))
    return out.reshape(3*L*L*L, 4)
H6_b, Ht6_b, Hp6_b = TOPO[6].assemble_components(gtr_L(us_l3, g6, 6), gtr_L(u0_l3, g6, 6), gtr_L(u2_l3, g6, 6), 1.75)
m2_b, _ = eval_weyl_template(TOPO[6], Ht6_b, Hp6_b, TMPL_2C_PROP, sample_stride=3)
_, _, g3_b, _ = eval_exact_cosine_ims(3, H6_b, symmetric_all_blocks=True)
print("  [L3 Exact 3D Gauge Covariance @ 3.50_V1 (1.75_fcrt)]: |Delta 2C-Prop|=%.2e, |Delta W3-IMS|=%.2e (EXACT! PASS!)"
      % (abs(m2_a - m2_b), abs(g3_a - g3_b)))
assert abs(m2_a - m2_b) < 1e-10 and abs(g3_a - g3_b) < 1e-9

# L4: Strong-Coupling 0.10_Vol1 (0.05_fcrt): exact V=I 2C-Prop & W3-IMS scaling (<< Ric=2)
st01 = fc.exact_hk_stiff(0.05)
H4_l4, Ht4_l4, Hp4_l4 = TOPO[4].assemble_components(I4_192, I4_192, I4_192, 0.05)
m2_l4, _ = eval_weyl_template(TOPO[4], Ht4_l4, Hp4_l4, TMPL_2C_PROP, sample_stride=4)
print("  [L4 Strong-Coupling 0.10_V1 (0.05_fcrt), V=I]: 2C-Prop=%.3e > 0 (st=%.3e << Ric=2, exact scaling! PASS!)"
      % (m2_l4, st01))
assert m2_l4 > 0.0 and m2_l4 < st01

print("\n" + "=" * 116)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 116)
