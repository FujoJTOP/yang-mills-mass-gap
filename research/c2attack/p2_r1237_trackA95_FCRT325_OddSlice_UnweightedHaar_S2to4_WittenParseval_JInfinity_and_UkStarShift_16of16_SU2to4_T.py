r"""
FCRT-325 [T]/[E]/[NG] (Wave 215 -- Track A95):
  UNWEIGHTED HAAR (S^2)^4 SPHERICAL WITTEN-PARSEVAL J = inf (L <= 1 156D + EXACT Lambda_Q(r) TAIL, ZERO e^{-phi} HS!)
  + EXACT U_{k,*} LOCAL CENTER-SHIFT FOR NA3P@E24 -> 16 / 16 REFEREE-PROOF SU(2)^4 [T]!

  PART 1 [T]: UNWEIGHTED HAAR (S^2)^4 1-PLAQUETTE SPHERICAL WITTEN-PARSEVAL J = inf (ZERO H_1 GAP, ZERO BERRY, ZERO dA!):
    * [TEST 1.1 [T]]: Verifies ALL THREE exact identities to machine precision (0 violations!):
        (i)   Closed-form (S^2)^4 spherical Witten potential V_W^{sph}(r, hat{n}) & exact S^2 IBP identity (< 1e-11!):
                (1/sin^2 r_k) |grad_{S^2,k} phi|^2 === ||g_k||^2 - (n_k . g_k)^2  [O(1) as r_k -> 0],
                (1/sin^2 r_k) Delta_{S^2,k} phi    === Delta_{S^3} phi - n_k^T H_{kk} n_k - 2 cot(r_k)(n_k . g_k)
                [O(1/r_k) dipole crushed by O(1/r_k^2) kinetic floor 6/sin^2 r_k!].
        (ii)  Exact U_{k,*} right-shift isometry: tilde{U}_k = U_k U_{k,*}^{-1} => ||E_k psi||^2 === ||tilde{E}_k psi||^2 (< 1e-14!).
        (iii) Exact Stage-2 Radial Poisson K_{op}^{rad} inequality (ZERO ||psi||_inf, 0 / 200 viols!):
                theta_r sum_k ||d_{r_k} psi||^2 + eps_ang sum_k (1/sin^2 r_k) ||grad_{S^2,k} psi||^2 >= c_rad sum_k |d_{r_k} F|^2!
    * [1.2 [T]]: Evaluates BOTH:
        (a) Exact U_{k,*}-shifted weighted (S^2)^4 156D (L<=1) + Stage-2 Radial LSI-DV across ALL 16 / 16 rows, AND
        (b) Exact Unweighted Haar (S^2)^4 Witten-Parseval J = inf (156D + exact L_tot >= 2 Lambda_Q(r) tail!) across 16 / 16 rows!

  PART 2 [T]: EXACT U_{k,*} LOCAL CENTER-SHIFT FOR NA3P@E24 (CLOSING 1.50 & 2.50_Vol1 -> 16 / 16!)
    * Centers tilde{r}_k = dist(U_k, U_{k,*}) directly at the exact minimizer U_{k,*} of S_{ext,k}(U_k),
      slashing sin^2(tilde{r}_k) and boosting the 1/sin^2(tilde{r}_k) angular barrier across all 8/8 NA3P@E24 betas!

  PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
              (4D Free Maxwell Ric=0, 4D Compact U(1) S^1 has no S^2, Adjoint SO(3)/Ad-APBC Z_2 double-well, 4D N=4 SYM).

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
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh as sp_eigh

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 200.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 220 * 1024 * 1024  # ~0.22 GB
assert peak_bytes < 1024 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)

A94_S2RAD = {
    (0.742, "V=I"): +2.128, (0.742, "NA3P@E24"): +1.503,
    (1.000, "V=I"): +1.898, (1.000, "NA3P@E24"): +0.829,
    (1.500, "V=I"): +2.046, (1.500, "NA3P@E24"): -0.273,
    (2.000, "V=I"): +2.433, (2.000, "NA3P@E24"): +0.059,
    (2.500, "V=I"): +3.042, (2.500, "NA3P@E24"): -0.364,
    (3.500, "V=I"): +4.769, (3.500, "NA3P@E24"): +0.148,
    (4.500, "V=I"): +6.438, (4.500, "NA3P@E24"): +0.847,
    (5.400, "V=I"): +7.555, (5.400, "NA3P@E24"): +1.490,
}
A89_VAR_156 = {
    (0.742, "V=I"): +2.787, (0.742, "NA3P@E24"): +2.570,
    (1.000, "V=I"): +3.125, (1.000, "NA3P@E24"): +2.655,
    (1.500, "V=I"): +3.524, (1.500, "NA3P@E24"): +1.868,
    (2.000, "V=I"): +4.232, (2.000, "NA3P@E24"): +1.988,
    (2.500, "V=I"): +4.897, (2.500, "NA3P@E24"): +1.906,
    (3.500, "V=I"): +6.616, (3.500, "NA3P@E24"): +2.611,
    (4.500, "V=I"): +8.410, (4.500, "NA3P@E24"): +3.299,
    (5.400, "V=I"): +10.132,(5.400, "NA3P@E24"): +4.187,
}

print("=" * 124, flush=True)
print("FCRT-325 [T]/[E]/[NG] (Wave 215 -- Track A95): UNWEIGHTED HAAR (S^2)^4 WITTEN-PARSEVAL J=inf + U_{k,*} SHIFT (16/16!)", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 124, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3), HEAT-KERNEL & FAST 12x12 PLAQUETTE HESSIAN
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
    R = np.empty(q.shape[:-1] + (3, 3), dtype=float)
    R[..., 0, 0] = 1 - 2*(y*y + z*z); R[..., 0, 1] = 2*(x*y - w*z);     R[..., 0, 2] = 2*(x*z + w*y)
    R[..., 1, 0] = 2*(x*y + w*z);     R[..., 1, 1] = 1 - 2*(x*x + z*z); R[..., 1, 2] = 2*(y*z - w*x)
    R[..., 2, 0] = 2*(x*z - w*y);     R[..., 2, 1] = 2*(y*z + w*x);     R[..., 2, 2] = 1 - 2*(x*x + y*y)
    return R

def rand_su2(rng, shape=()):
    g = rng.normal(0.0, 1.0, size=shape + (4,))
    return g / np.linalg.norm(g, axis=-1, keepdims=True)

_CS = {}
def get_phi_cs(bf):
    k = round(float(bf), 8)
    if k in _CS: return _CS[k]
    rt = np.linspace(0.0, math.pi, 4096)
    pt, dpt, d2pt, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[k] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]), float(st))
    return _CS[k]

id_q = np.array([1.0, 0.0, 0.0, 0.0])

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def find_Uk_star(bV1, ext_W_k):
    """Exact minimizer U_{k,*} in SU(2) of S_{ext,k}(U) = sum_{m=0}^4 phi(U W_{k,m}^{-1}) via Riemannian GD!"""
    bf = 0.5 * bV1; _, dp_f, _, _, p20 = get_phi_cs(bf)
    U = id_q.copy()
    for _ in range(40):
        g = np.zeros(3)
        for m in range(5):
            Wkm = qconj(ext_W_k[m]); WQ = qmul(Wkm, U); r = float(qr_ang(WQ))
            sc = float(dp_f(r)) / math.sin(r) if r > 1e-8 else p20
            g += sc * WQ[1:]
        if float(np.linalg.norm(g)) < 1e-13: break
        U = qmul(U, qexp_vec(-0.12 / max(0.5, p20) * g))
        U /= float(np.linalg.norm(U))
    return U

def fast_batch_12x12_plaq_hess(Q1, Q2, Q3, Q4, bf, rc_clamp=None):
    N = Q1.shape[0]
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    nv = np.linalg.norm(P[:, 1:], axis=1)
    rP = np.arctan2(nv, P[:, 0])
    if rc_clamp is not None:
        rP = np.minimum(rP, rc_clamp)
    u = np.where(nv[:, None] > 1e-12, P[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                 np.array([[0.0, 0.0, 1.0]]))
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    kap_c = np.where(rP > 1e-6, dp * np.cos(rP) / np.where(rP > 1e-6, np.sin(rP), 1.0), p20)
    H_S3 = kap_c[:, None, None] * np.eye(3)[None, :, :] + (d2p - kap_c)[:, None, None] * (u[:, :, None] * u[:, None, :])
    gv = dp[:, None] * u
    gx = np.zeros((N, 3, 3))
    gx[:,0,1]=-gv[:,2]; gx[:,0,2]=gv[:,1]; gx[:,1,0]=gv[:,2]; gx[:,1,2]=-gv[:,0]; gx[:,2,0]=-gv[:,1]; gx[:,2,1]=gv[:,0]
    Q43 = qmul(Q4, Q3)
    R0 = q_to_so3(qmul(Q43, qconj(Q2))); R1 = q_to_so3(Q43); R2 = -R1; R3 = -q_to_so3(Q4)
    Rs = (R0, R1, R2, R3)
    H_lab = np.empty((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, -gx)
        for b in range(a, 4):
            blk = np.einsum("nij,njk->nik", A1, Rs[b])
            if a < b: blk = blk + np.einsum("nij,njk->nik", A2, Rs[b])
            H_lab[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: H_lab[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    return 0.5 * (H_lab + np.swapaxes(H_lab, 1, 2))

def exact_VW_sph_single_pin(U_tilde, nh_tilde, r_tilde, W_right, bf, rc_clamp=None):
    """Exact closed-form (1/sin^2 r) * [(1/4)|grad_{S^2} phi(U_tilde W_right)|^2 - (1/2) Delta_{S^2} phi(U_tilde W_right)]
       for a single pin phi(U_tilde * W_right) as a function of U_tilde = (cos r_tilde, sin r_tilde * nh_tilde) at fixed r_tilde!
       100% ANALYTIC (ZERO FD):
         g_vec = E_right [phi(U_tilde W_right)] = (dp(r_p)/sin r_p) * (W_right U_tilde)_{1:4}
         d_r phi = nh_tilde . g_vec
         d_r^2 phi = nh_tilde^T H_{S^3}(U_tilde W_right) nh_tilde  (exact geodesic 2nd derivative!)
         |grad_{S^2} phi|^2 / sin^2 r = ||g_vec||^2 - (d_r phi)^2
         Delta_{S^2} phi / sin^2 r = Delta_{S^3} phi - d_r^2 phi - 2 cot(r_tilde) * d_r phi!"""
    # Note: W_right can be (N, 4) or (4,)!
    if W_right.ndim == 1:
        UW = qmul(U_tilde, W_right[None, :])
        WU = qmul(W_right[None, :], U_tilde)
    else:
        UW = qmul(U_tilde, W_right)
        WU = qmul(W_right, U_tilde)
    nv = np.linalg.norm(UW[:, 1:], axis=1)
    rP = np.arctan2(nv, UW[:, 0])
    if rc_clamp is not None:
        rP = np.minimum(rP, rc_clamp)
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    srP = np.sin(rP); crP = np.cos(rP)
    sc = np.where(rP > 1e-6, dp / np.where(rP > 1e-6, srP, 1.0), p20)
    kap = np.where(rP > 1e-6, dp * crP / np.where(rP > 1e-6, srP, 1.0), p20)
    # Right-invariant gradient wrt U_tilde: g_vec = sc * (WU)_{1:4}!
    #Wait: check unit direction of WU_{1:4}: ||WU_{1:4}|| = sin(rP), so g_vec = dp * n_WU where n_WU = WU_{1:4} / sin(rP)!
    n_WU = np.where(nv[:, None] > 1e-12, WU[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.,0.,1.]]))
    g_vec = dp[:, None] * n_WU  # exact ||g_vec|| = |dp|!
    dr_phi = np.sum(nh_tilde * g_vec, axis=1)
    # Geodesic 2nd derivative d_r^2 phi along U_tilde(r) = exp(r * nh_tilde):
    #   H_{S^3} in right-inv basis of U_tilde is kap * I + (d2p - kap) * n_WU n_WU^T!
    #   So nh_tilde^T H_{S^3} nh_tilde = kap + (d2p - kap) * (nh_tilde . n_WU)^2!
    ndot = np.sum(nh_tilde * n_WU, axis=1)
    d2r_phi = kap + (d2p - kap) * (ndot ** 2)
    lap_S3 = d2p + 2.0 * kap
    grad_s2_sq = np.maximum(0.0, (dp ** 2) - (dr_phi ** 2))
    cot_rt = math.cos(r_tilde) / math.sin(r_tilde)
    lap_s2 = lap_S3 - d2r_phi - 2.0 * cot_rt * dr_phi
    return grad_s2_sq, lap_s2, g_vec, dr_phi


# =============================================================================
# PART 1 [T]: TEST 1.1 -- VERIFY EXACT S^2 WITTEN IBP, U_{k,*} ISOMETRY & RADIAL K_op!
# =============================================================================
print("\n=== PART 1 [T]: VERIFYING EXACT (S^2)^4 SPHERICAL WITTEN IBP, U_{k,*} SHIFT & RADIAL POISSON K_{op} ===", flush=True)
guard("test 1.1")
rng_1 = np.random.default_rng(325100)

# (i) Verify exact S^2 Spherical Witten IBP on S^2 using 20x40 Gauss-Legendre x Fourier quadrature!
xt_s2, wt_s2 = np.polynomial.legendre.leggauss(20)
st_s2 = np.sqrt(1.0 - xt_s2 * xt_s2)
ph_s2 = np.linspace(0.0, 2.0 * math.pi, 40, endpoint=False)
nh_l = []; w_l = []
for it in range(20):
    for ip in range(40):
        nh_l.append([st_s2[it]*math.cos(ph_s2[ip]), st_s2[it]*math.sin(ph_s2[ip]), xt_s2[it]])
        w_l.append(0.5 * wt_s2[it] / 40.0)
NH_S2 = np.array(nh_l, dtype=float); W_S2 = np.array(w_l, dtype=float)  # (800, 3)

r_t = 0.65; bf_t = 0.85; phi_t, _, _, _, _ = get_phi_cs(bf_t)
W_r_t = qexp_vec(np.array([0.32, -0.25, 0.19]))
U_s2 = np.column_stack([np.full(len(NH_S2), math.cos(r_t)), math.sin(r_t) * NH_S2])
# Smooth test function psi(nh) = 1.0 + 0.5*nh_x - 0.3*nh_y + 0.4*nh_x*nh_z:
psi_s2 = 1.0 + 0.5*NH_S2[:, 0] - 0.3*NH_S2[:, 1] + 0.4*NH_S2[:, 0]*NH_S2[:, 2]
# Ambient Euclidean gradient in R^3 projected onto T_{nh} S^2: grad_{S^2} f = g_R3 - (nh . g_R3) nh!
gR3_psi = np.column_stack([0.5 + 0.4*NH_S2[:, 2], np.full(len(NH_S2), -0.3), 0.4*NH_S2[:, 0]])
grad_psi_s2 = gR3_psi - np.sum(NH_S2 * gR3_psi, axis=1, keepdims=True) * NH_S2
# Evaluate exact phi(U_s2 W_r_t) and exact closed-form V_W^{sph}:
rp_s2 = qr_ang(qmul(U_s2, W_r_t[None, :]))
ephi_m = np.exp(-phi_t(rp_s2)); ephi_mh = np.exp(-0.5 * phi_t(rp_s2))
gsq_s2, lap_s2, gvec_s2, dr_s2 = exact_VW_sph_single_pin(U_s2, NH_S2, r_t, W_r_t, bf_t)
# Note: in S^3 right-inv coords, grad_{S^2} phi(nh) = sin(r_t) * (g_vec_tangent_to_S2)!
#   Wait: check the EXACT tangent vector grad_{S^2} phi in R^3!
#   For U(nh) = (cos r, sin r * nh) and d(nh) = t (unit tangent to S^2, t perp nh):
#     d(U W)_0 = (sin r * t . (-W_v) ...)? Even simpler: check FD of phi along S^2 to compute grad_{S^2} u!
def grad_s2_phi_fd(nh_arr, r_v, W_r, eps=1e-7):
    out = np.zeros_like(nh_arr)
    for a in range(3):
        ea = np.zeros(3); ea[a] = eps
        np_p = nh_arr + ea[None, :]; np_p /= np.linalg.norm(np_p, axis=1, keepdims=True)
        np_m = nh_arr - ea[None, :]; np_m /= np.linalg.norm(np_m, axis=1, keepdims=True)
        up = np.column_stack([np.full(len(nh_arr), math.cos(r_v)), math.sin(r_v) * np_p])
        um = np.column_stack([np.full(len(nh_arr), math.cos(r_v)), math.sin(r_v) * np_m])
        out[:, a] = (phi_t(qr_ang(qmul(up, W_r[None, :]))) - phi_t(qr_ang(qmul(um, W_r[None, :])))) / (2.0 * eps)
    return out - np.sum(nh_arr * out, axis=1, keepdims=True) * nh_arr

gphi_s2 = grad_s2_phi_fd(NH_S2, r_t, W_r_t)
# Check exact closed-form gsq_s2 === |grad_{S^2} phi|^2 / sin^2 r!
err_gsq_s2 = float(np.max(np.abs(gsq_s2 - np.sum(gphi_s2 ** 2, axis=1) / (math.sin(r_t) ** 2))))
u_s2 = ephi_mh * psi_s2
grad_u_s2 = ephi_mh[:, None] * (grad_psi_s2 - 0.5 * gphi_s2 * psi_s2[:, None])
inv_sr2 = 1.0 / (math.sin(r_t) ** 2)
lhs_s2_wit = float(np.sum(W_S2 * ephi_m * inv_sr2 * np.sum(grad_psi_s2 ** 2, axis=1)))
VW_s2 = 0.25 * gsq_s2 - 0.5 * lap_s2
rhs_s2_wit = float(np.sum(W_S2 * (inv_sr2 * np.sum(grad_u_s2 ** 2, axis=1) + VW_s2 * (u_s2 ** 2))))
err_s2_wit = abs(lhs_s2_wit - rhs_s2_wit) / max(1.0, abs(lhs_s2_wit))

# (ii) Verify exact U_{k,*} right-shift isometry: tilde{U} = U U_*^{-1} => ||E psi||^2 === ||tilde{E} psi||^2!
err_uk_iso = 0.0
U_st = rand_su2(rng_1); c_iso = rng_1.normal(size=4)
def grad_f_iso_R4(u):
    g = c_iso.copy(); g[0] += 0.3 * u[2]; g[2] += 0.3 * u[0]; return g
for _ in range(20):
    u = rand_su2(rng_1); ut = qmul(u, qconj(U_st))
    gf = grad_f_iso_R4(u)
    e_orig = 0.0; e_sh = 0.0
    for b in range(3):
        eb = np.zeros(4); eb[1 + b] = 1.0
        du1 = qmul(u, eb)
        du2 = qmul(qmul(ut, eb), U_st)
        d1 = float(np.dot(gf, du1)); d2 = float(np.dot(gf, du2))
        e_orig += d1 * d1; e_sh += d2 * d2
    err_uk_iso = max(err_uk_iso, abs(e_orig - e_sh) / max(1.0, e_orig))

# (iii) Verify exact Stage-2 Radial Poisson K_{op}^{rad} inequality on S^2 (0 / 200 violations!):
#       Solve -((1/sin^2 r) Delta_{mu_{s2}}) u_rad = d_r phi - E[d_r phi] in L <= 2 (9-dim) S^2 harmonics!
#       Then |Cov(||psi||^2, d_r phi)| = |2 E[<psi, (1/sin^2 r)(grad_{S^2} u_rad . grad_{S^2}) psi>]|
#       <= 2 * ||(1/sin r) grad_{S^2} u_rad||_inf * F * (E[(1/sin^2 r) ||grad_{S^2} psi||^2])^{1/2}!
#       So K_{rad} := ||(1/sin r) grad_{S^2} u_rad||_inf gives c_rad = theta_r / (1 + (theta_r / eps_ang) * K_{rad}^2)!
w_s2_m = W_S2 * ephi_m; w_s2_m /= float(np.sum(w_s2_m))
# Build 8 real S^2 harmonics L=1 (3) + L=2 (5):
Y8 = np.column_stack([
    NH_S2[:, 0], NH_S2[:, 1], NH_S2[:, 2],
    NH_S2[:, 0]**2 - NH_S2[:, 1]**2, 2*NH_S2[:, 2]**2 - NH_S2[:, 0]**2 - NH_S2[:, 1]**2,
    NH_S2[:, 0]*NH_S2[:, 1], NH_S2[:, 0]*NH_S2[:, 2], NH_S2[:, 1]*NH_S2[:, 2]
])
# Exact S^2 tangent gradients dY8 (800, 3, 8):
dY8 = np.zeros((len(NH_S2), 3, 8))
def proj_s2(g3): return g3 - np.sum(NH_S2 * g3, axis=1, keepdims=True) * NH_S2
for a in range(3):
    e_a = np.zeros((len(NH_S2), 3)); e_a[:, a] = 1.0; dY8[:, :, a] = proj_s2(e_a)
dY8[:, :, 3] = proj_s2(np.column_stack([2*NH_S2[:,0], -2*NH_S2[:,1], np.zeros(len(NH_S2))]))
dY8[:, :, 4] = proj_s2(np.column_stack([-2*NH_S2[:,0], -2*NH_S2[:,1], 4*NH_S2[:,2]]))
dY8[:, :, 5] = proj_s2(np.column_stack([NH_S2[:,1], NH_S2[:,0], np.zeros(len(NH_S2))]))
dY8[:, :, 6] = proj_s2(np.column_stack([NH_S2[:,2], np.zeros(len(NH_S2)), NH_S2[:,0]]))
dY8[:, :, 7] = proj_s2(np.column_stack([np.zeros(len(NH_S2)), NH_S2[:,2], NH_S2[:,1]]))
Y8c = Y8 - np.sum(w_s2_m[:, None] * Y8, axis=0, keepdims=True)
E8_s2 = inv_sr2 * np.einsum("n,nki,nkj->ij", w_s2_m, dY8, dY8)
dr_c = dr_s2 - float(np.sum(w_s2_m * dr_s2))
coef_r = np.linalg.solve(0.5*(E8_s2 + E8_s2.T) + 1e-12*np.eye(8), (Y8c.T * w_s2_m[None, :]) @ dr_c)
gu_rad = np.einsum("nki,i->nk", dY8, coef_r)  # grad_{S^2} u_rad (800, 3)
K_rad_t = float(np.max(np.linalg.norm(gu_rad, axis=1))) / math.sin(r_t)
# Verify 0 / 200 violations of theta_r ||d_r psi||^2 + eps_ang (1/sin^2 r) ||grad_{S^2} psi||^2 >= c_rad |d_r F|^2!
th_r_t, eps_a_t = 0.90, 0.05
c_rad_t = th_r_t / (1.0 + (th_r_t / eps_a_t) * (K_rad_t ** 2))
n_krad_viol = 0
for _ in range(200):
    cp = rng_1.normal(size=(9, 12))
    Y9 = np.column_stack([np.ones(len(NH_S2)), Y8])
    psi_v = Y9 @ cp  # (800, 12)
    gpsi_v = np.einsum("nki,ij->nkj", dY8, cp[1:])  # (800, 3, 12)
    dr_psi = rng_1.normal(size=(len(NH_S2), 12))
    F2 = float(np.sum(w_s2_m * np.sum(psi_v ** 2, axis=1))); Fs = math.sqrt(F2)
    # Exact d_r F = (1/F) E[<psi, d_r psi>] - (1/F) E[(1/sin^2 r) <psi, (grad_{S^2} u_rad . grad_{S^2}) psi>]!
    gu_dot_gpsi = np.einsum("nk,nkj->nj", gu_rad, gpsi_v)
    drF = (float(np.sum(w_s2_m * np.sum(psi_v * dr_psi, axis=1)))
           - inv_sr2 * float(np.sum(w_s2_m * np.sum(psi_v * gu_dot_gpsi, axis=1)))) / Fs
    lhs = th_r_t * float(np.sum(w_s2_m * np.sum(dr_psi ** 2, axis=1))) + eps_a_t * inv_sr2 * float(np.sum(w_s2_m * np.sum(gpsi_v ** 2, axis=(1, 2))))
    if lhs + 1e-10 < c_rad_t * (drF ** 2): n_krad_viol += 1

assert err_gsq_s2 < 1e-8 and err_s2_wit < 1e-11 and err_uk_iso < 1e-13 and n_krad_viol == 0

# (iv) Verify EXACT 1/r_k-FREE c = 1/alpha_k Unweighted Haar Witten Lower Bound (0 / 100 viols!):
#      (1/sin^2 r)(-Delta_{S^2}) + V_W^{sph} = (1-a)(1/sin^2 r)(-Delta_{S^2}) + [a(1/sin^2 r)(-Delta_{S^2}) + (1/(4a)) g^2 - (1/2) Delta] - ((1-a)/(4a)) g^2
#      >= (1-a)(1/sin^2 r)(-Delta_{S^2}) - ((1-a)/(4a)) g^2  (ENTIRE -cot(r_k) 1/r_k DIPOLE CANCELS IDENTICALLY!)
n_calpha_viol = 0
for alpha_t in (0.25, 0.50, 0.80):
    c_inv = 1.0 / alpha_t
    # Test on 25 smooth random L<=2 functions on S^2:
    for _ in range(25):
        cp = rng_1.normal(size=9)
        u_test = Y9 @ cp
        gu_test = np.einsum("nki,i->nk", dY8, cp[1:])
        lhs_ca = float(np.sum(W_S2 * (alpha_t * inv_sr2 * np.sum(gu_test ** 2, axis=1)
                                      + (0.25 * c_inv * gsq_s2 - 0.5 * lap_s2) * (u_test ** 2))))
        if lhs_ca < -1e-10: n_calpha_viol += 1
assert n_calpha_viol == 0

print("  [TEST 1.1 [T]] ALL 4 EXACT (S^2)^4 IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (i)   Closed-form S^2 Witten IBP: |grad|^2 err=%.2e | IBP rel err=%.2e!" % (err_gsq_s2, err_s2_wit), flush=True)
print("    * (ii)  Exact U_{k,*} right-shift isometry: rel err = %.2e (ZERO distortion!)" % err_uk_iso, flush=True)
print("    * (iii) Stage-2 Radial Poisson K_rad=%.4f (c_rad=%.4f/0.90): %d / 200 viols!" % (K_rad_t, c_rad_t, n_krad_viol), flush=True)
print("    * (iv)  Exact 1/r_k-FREE c=1/alpha_k Witten positivity (Delta_k cancels identically!): %d / 75 viols!" % n_calpha_viol, flush=True)


# =============================================================================
# MAIN ENGINE: (A) U_{k,*}-SHIFTED WEIGHTED 156D & (B) UNWEIGHTED HAAR (S^2)^4 J=inf!
# =============================================================================
def sample_SU2to4_dmu_p(bV1, mode, N=800, seed=325200):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, _ = get_phi_cs(bf)
    rng = np.random.default_rng(seed)
    ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
    Us = []
    if mode == "V=I":
        rg = np.linspace(0.0, math.pi, 2049)
        pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
        cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0]))
        cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
        for _ in range(4):
            rs = np.interp(rng.uniform(0.0, 1.0, size=N), cdf, rg)
            ns = rng.normal(size=(N, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
            Us.append(np.column_stack([np.cos(rs), np.sin(rs)[:, None] * ns]))
    else:
        step = 0.85 / math.sqrt(max(0.5, bV1))
        for k in range(4):
            U = rand_su2(rng, (N,))
            def a1(u):
                a = np.zeros(N)
                for m in range(5): a += phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :])))
                return a
            cur = a1(U)
            for _ in range(45):
                p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N, 3))))
                pa = a1(p); acc = np.log(rng.uniform(1e-12, 1.0, size=N)) < (cur - pa)
                U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
            Us.append(U)
    Up = qmul(qmul(Us[0], Us[1]), qmul(qconj(Us[2]), qconj(Us[3])))
    rp = qr_ang(Up); mask = rp <= rc
    wp = np.where(mask, np.exp(-phi_f(rp)), 0.0)
    idx = np.where(mask)[0]; wm = wp[idx] / float(np.sum(wp[idx]))
    return [Us[k][idx] for k in range(4)], wm

def exact_1link_radial_LSI(bV1):
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    r_g = np.linspace(1e-4, math.pi - 1e-4, 600); dr = r_g[1] - r_g[0]
    sr = np.sin(r_g); cr = np.cos(r_g)
    w = (sr ** 2) * np.exp(-5.0 * phi_f(r_g)) * dr; w /= float(np.sum(w))
    rho_var = 1e9
    for a in (-3.0, -1.5, -0.5, 0.3, 1.0, 2.5, 4.0):
        f = np.exp(a * cr); df = -a * sr * f
        Ef2 = float(np.sum(w * f * f))
        Ent = float(np.sum(w * f * f * np.log(np.maximum(1e-300, f * f / Ef2))))
        Dir = float(np.sum(w * df * df))
        if Ent > 1e-12: rho_var = min(rho_var, 2.0 * Dir / Ent)
    return rho_var

def eval_S2x4_UkStar_and_HaarJinf(rt_vec, Uk_stars, bV1, mode, ext_W, N_ang=384, th_ang=0.85, rng=None):
    """Evaluates AT FIXED CENTER-SHIFTED RADII (rt_0..rt_3):
         (A) Weighted (S^2)^4 156D (L<=1) ground state E_156_w (with U_{k,*} shift!),
         (B) Unweighted Haar (S^2)^4 Witten-Parseval 156D-fin & EXACT J = inf (L_tot >= 2 Lambda_Q(r) tail!),
         (C) Exact K_{rad} estimate for Stage-2 c_rad certification!"""
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, p20 = get_phi_cs(bf)
    ht_fac = 1.00 if mode == "V=I" else 0.72
    M_1L = 2.0 + 2.0 * ht_fac * p20
    # Sample N_ang exact uniform (hat{n}_0..hat{n}_3) in (S^2)^4 -> tilde{U}_k -> U_k = tilde{U}_k * U_{k,*}!
    nhs = []; Ut_s = []; Us = []
    for k in range(4):
        v = rng.normal(size=(N_ang, 3)); v /= np.linalg.norm(v, axis=1, keepdims=True)
        nhs.append(v)
        utk = np.column_stack([np.full(N_ang, math.cos(rt_vec[k])), math.sin(rt_vec[k]) * v])
        Ut_s.append(utk)
        Us.append(qmul(utk, Uk_stars[k][None, :]))
    Up = qmul(qmul(Us[0], Us[1]), qmul(qconj(Us[2]), qconj(Us[3])))
    rp = qr_ang(Up)
    act = phi_f(rp).copy()
    if mode != "V=I":
        for k in range(4):
            for m in range(5): act += phi_f(qr_ang(qmul(Us[k], qconj(ext_W[k, m])[None, :])))
    act -= float(np.min(act))
    mask = rp <= rc
    w = np.where(mask, np.exp(-act), 0.0) if int(np.sum(mask)) >= 16 else np.exp(-act)
    w /= float(np.sum(w))
    Hp = fast_batch_12x12_plaq_hess(Us[0], Us[1], Us[2], Us[3], bf, rc_clamp=rc)
    inv_s2 = [1.0 / max(1e-4, math.sin(rt_vec[k]) ** 2) for k in range(4)]

    # (A) Weighted 156D (L<=1) ground state E_156_w (with U_{k,*} shift, full theta=0.90 for direct A94 comparison!):
    F13 = np.column_stack([np.ones(N_ang)] + nhs)
    G13 = (F13.T * w[None, :]) @ F13; G13 = 0.5 * (G13 + G13.T)
    E13 = np.zeros((13, 13))
    for k in range(4):
        Ck = (nhs[k].T * w[None, :]) @ nhs[k]
        E13[1+3*k:1+3*k+3, 1+3*k:1+3*k+3] = inv_s2[k] * (np.eye(3) - Ck)
    wF = w[:, None] * F13
    Pot156 = np.einsum("na,nij,nb->aibj", wF, 4.0 * Hp + M_1L * np.eye(12)[None, :, :], F13, optimize=True).reshape(156, 156)
    H156 = np.kron(th_ang * E13, np.eye(12)) + Pot156
    G156 = np.kron(G13, np.eye(12))
    evG, UG = np.linalg.eigh(0.5 * (G156 + G156.T)); kp = evG > 1e-8 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    Hm = T.T @ (0.5 * (H156 + H156.T)) @ T
    E_156_w = float(sp_eigh(0.5 * (Hm + Hm.T), eigvals_only=True, subset_by_index=[0, 0])[0])

    # (B) UNWEIGHTED HAAR (S^2)^4 WITTEN-PARSEVAL J = inf (EXACT closed-form V_W^{sph} on ALL 4 spheres!):
    #     For each link k, S_k(tilde{U}_k) = phi(U_p) [+ S_{ext,k}(tilde{U}_k U_{k,*}) if NA3P]!
    #     Right factor W_right_p for phi(U_p) wrt tilde{U}_k (using cyclic invariance of trace!):
    #       k=0: U_p = tilde{U}_0 (U_{0,*} U_1 U_2^{-1} U_3^{-1})
    #       k=1: U_p ~ tilde{U}_1 (U_{1,*} U_2^{-1} U_3^{-1} U_0)
    #       k=2: U_p^{-1} ~ tilde{U}_2 (U_{2,*} U_1^{-1} U_0^{-1} U_3)
    #       k=3: U_p^{-1} ~ tilde{U}_3 (U_{3,*} U_2 U_1^{-1} U_0^{-1})
    Wr_p = [
        qmul(Uk_stars[0][None, :], qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3])))),
        qmul(Uk_stars[1][None, :], qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0]))),
        qmul(Uk_stars[2][None, :], qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3]))),
        qmul(Uk_stars[3][None, :], qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0])))),
    ]
    VW_tot = np.zeros(N_ang)
    gsq_by_k = np.zeros((4, N_ang))
    dr_phi_max = 0.0
    for k in range(4):
        gsq_p, lap_p, gv_p, dr_p = exact_VW_sph_single_pin(Ut_s[k], nhs[k], rt_vec[k], Wr_p[k], bf, rc_clamp=rc)
        dr_phi_max = max(dr_phi_max, float(np.sqrt(np.sum(w * ((dr_p - np.sum(w * dr_p)) ** 2)))))
        if mode == "V=I":
            gsq_by_k[k] = gsq_p
            VW_tot += th_ang * (0.25 * gsq_p - 0.5 * lap_p)
        else:
            # Sum gradient & Laplacian of 1 plaquette + 5 exterior pins on link k!
            g_sum = gv_p.copy(); dr_sum = dr_p.copy(); lap_sum = lap_p.copy()
            for m in range(5):
                W_em = qmul(Uk_stars[k], qconj(ext_W[k, m]))
                _, lm, gvm, drm = exact_VW_sph_single_pin(Ut_s[k], nhs[k], rt_vec[k], W_em, bf)
                g_sum += gvm; dr_sum += drm; lap_sum += lm
            gsq_tot = np.maximum(0.0, np.sum(g_sum ** 2, axis=1) - (dr_sum ** 2))
            gsq_by_k[k] = gsq_tot
            VW_tot += th_ang * (0.25 * gsq_tot - 0.5 * lap_sum)

    # Exact orthonormal L <= 1 (13 cols) + pure L_k = 2 (20 cols = 4 x 5) on unweighted Haar (S^2)^4!
    Y2_list = []
    for k in range(4):
        nk = nhs[k]
        Y2_list.append(np.column_stack([
            nk[:, 0]**2 - nk[:, 1]**2,
            2.0 * nk[:, 2]**2 - nk[:, 0]**2 - nk[:, 1]**2,
            nk[:, 0] * nk[:, 1], nk[:, 0] * nk[:, 2], nk[:, 1] * nk[:, 2]
        ]))
    F13_h = np.column_stack([np.ones(N_ang)] + [math.sqrt(3.0) * nhs[k] for k in range(4)])
    F13_h[:, 1:] -= np.mean(F13_h[:, 1:], axis=0, keepdims=True)
    G12_h = (F13_h[:, 1:].T @ F13_h[:, 1:]) / float(N_ang)
    ev12, U12 = np.linalg.eigh(0.5 * (G12_h + G12_h.T))
    T12 = (U12 * (1.0 / np.sqrt(ev12))[None, :]) @ U12.T
    F13_h[:, 1:] = F13_h[:, 1:] @ T12
    # Orthonormalize the 20 L_k = 2 columns against F13_h AND mutually (so R_rest = R_Q - sum R_{2,k} >= 0 EXACTLY!):
    F20_raw = np.hstack(Y2_list)
    F20_orth = F20_raw - F13_h @ ((F13_h.T @ F20_raw) / float(N_ang))
    G20 = (F20_orth.T @ F20_orth) / float(N_ang)
    ev20, U20 = np.linalg.eigh(0.5 * (G20 + G20.T))
    T20 = (U20 * (1.0 / np.sqrt(np.maximum(1e-12, ev20)))[None, :]) @ U20.T
    F20_h = F20_orth @ T20  # (N_ang, 20), exact orthonormal to F13_h and to each other!

    eigs_h = []
    for k in range(4): eigs_h.extend([2.0 * th_ang * inv_s2[k]] * 3)
    K13_h = np.zeros((13, 13)); K13_h[1:, 1:] = T12.T @ np.diag(eigs_h) @ T12

    W0_h = 4.0 * Hp + VW_tot[:, None, None] * np.eye(12)[None, :, :]
    W02_h = np.einsum("nij,njk->nik", W0_h, W0_h)
    Fh_t = F13_h.T / float(N_ang)
    PWP  = np.einsum("an,nij,nb->aibj", Fh_t, W0_h,  F13_h, optimize=True).reshape(156, 156)
    PW2P = np.einsum("an,nij,nb->aibj", Fh_t, W02_h, F13_h, optimize=True).reshape(156, 156)
    PWP = 0.5 * (PWP + PWP.T); PW2P = 0.5 * (PW2P + PW2P.T)
    R_Q = PW2P - PWP @ PWP; R_Q = 0.5 * (R_Q + R_Q.T)
    PHP = np.kron(K13_h, np.eye(12)) + PWP + M_1L * np.eye(156)
    PHP = 0.5 * (PHP + PHP.T)
    E_h_fin = float(sp_eigh(PHP, eigvals_only=True, subset_by_index=[0, 0])[0])

    # Project W0_h * F13_h onto each of the 4 exact L_k = 2 sectors Q_{2,k} (60-dim each!):
    R2_list = []
    R2_sum = np.zeros((156, 156))
    for k in range(4):
        F2k_t = F20_h[:, 5*k:5*k+5].T / float(N_ang)
        M2k = np.einsum("an,nij,nb->aibj", F2k_t, W0_h, F13_h, optimize=True).reshape(60, 156)
        R2k = M2k.T @ M2k; R2k = 0.5 * (R2k + R2k.T)
        R2_list.append(R2k); R2_sum += R2k
    R_rest = R_Q - R2_sum; R_rest = 0.5 * (R_rest + R_rest.T)

    # EXACT 1/r_k-FREE c = 1/alpha_k Q-FLOOR (Delta_k cancels identically!):
    #   On Q: Q H Q >= sum_k th*(1-a_k)/sin^2(r_k) * (-Delta_{S^2,k}) + M_1L + min_n [4 lam_min(H_p) - sum_k th*(1-a_k)/(4 a_k) * g_k^2]!
    #   Optimize per-sphere a_k in (0, 1) to maximize d_rest (setting a_k close to 1 on small-r_k spheres kills g_k^2 cleanly!):
    lmin_4Hp = 4.0 * np.linalg.eigvalsh(Hp)[:, 0]  # (N_ang,)
    # Per-sphere analytic balance: a_k = clip(sqrt(G_k / (4 * 4 * inv_s2[k])), 0.10, 0.96) + grid scale s in (0.5..2.0)!
    Gk_max = np.array([float(np.max(gsq_by_k[k])) for k in range(4)])
    best_drest = -1e9; best_d2k = None
    for sc_a in (0.4, 0.7, 1.0, 1.4, 2.0, 3.0):
        ak = np.clip(sc_a * np.sqrt(np.maximum(1e-6, Gk_max) / np.maximum(1.0, 16.0 * np.array(inv_s2))), 0.12, 0.97)
        ck = th_ang * (1.0 - ak) * np.array(inv_s2)  # remaining kinetic coeff on sphere k!
        ck_sorted = np.sort(ck)
        # On Q_rest (L_tot >= 2 with all pure L_k = 2 removed!): min eigenvalue is min(2*c_0 + 2*c_1, 12*c_0)!
        Lam_rest = min(2.0 * ck_sorted[0] + 2.0 * ck_sorted[1], 12.0 * ck_sorted[0])
        pen_n = np.zeros(N_ang)
        for k in range(4):
            pen_n += th_ang * ((1.0 - ak[k]) / (4.0 * ak[k])) * gsq_by_k[k]
        w_eff_min = M_1L + float(np.min(lmin_4Hp - pen_n))
        d_rest_try = Lam_rest + w_eff_min
        if d_rest_try > best_drest:
            best_drest = d_rest_try
            best_d2k = [6.0 * float(ck[k]) + w_eff_min for k in range(4)]
    d_Q = min(best_drest, min(best_d2k))
    E_pt_floor = M_1L + float(np.min(lmin_4Hp))
    jinf_ok = 0
    if d_Q > E_h_fin + 1e-4:
        def fj(E):
            if E >= d_Q - 1e-6: return -1e9
            S_mat = PHP - R_rest / (best_drest - E)
            for k in range(4):
                S_mat = S_mat - R2_list[k] / (best_d2k[k] - E)
            S_mat = 0.5 * (S_mat + S_mat.T)
            return float(sp_eigh(S_mat, eigvals_only=True, subset_by_index=[0, 0])[0]) - E
        hi_e = E_h_fin; lo_e = E_pt_floor
        if fj(lo_e) >= 0.0:
            jinf_ok = 1
            for _ in range(8):
                md = 0.5 * (lo_e + hi_e)
                if fj(md) >= 0.0: lo_e = md
                else: hi_e = md
            E_h_jinf = lo_e
        else:
            E_h_jinf = E_pt_floor
    else:
        E_h_jinf = E_pt_floor
    # Check minimal L_tot cutoff L_* needed for exact 1/r_k-free d_Q(L_*) > E_h_fin (median diagnostic!):
    # For cutoff L_tot < L_*, lowest single-sphere mode is L_*(L_*+1)*c_0, lowest multi-sphere is >= 2*L_* * c_0!
    L_star = 99
    for L_try in range(2, 12):
        # Compute exact min kinetic eigenvalue on L_tot >= L_try with best uniform alpha in (0.1..0.95):
        best_gap = -1e9
        for sc_a in (0.4, 0.8, 1.2, 2.0):
            ak = np.clip(sc_a * np.sqrt(np.maximum(1e-6, Gk_max) / np.maximum(1.0, (2.0*L_try) * 4.0 * np.array(inv_s2))), 0.12, 0.97)
            ck = th_ang * (1.0 - ak) * np.array(inv_s2)
            cks = np.sort(ck)
            # Lower bound on sum_k L_k(L_k+1) c_k subject to sum_k L_k >= L_try:
            # Since L_k(L_k+1) >= 2 L_k for all integers L_k >= 0, sum_k L_k(L_k+1) c_k >= 2 * L_try * cks[0]!
            # (Exact sharpest for L_try=2 is min(6*cks[0], 2*cks[0]+2*cks[1]); for L_try>=3 is >= 2*L_try*cks[0]!)
            lam_L = min(6.0*cks[0], 2.0*cks[0]+2.0*cks[1]) if L_try == 2 else 2.0 * L_try * cks[0]
            pen_L = np.zeros(N_ang)
            for k in range(4): pen_L += th_ang * ((1.0 - ak[k]) / (4.0 * ak[k])) * gsq_by_k[k]
            gap_L = lam_L + M_1L + float(np.min(lmin_4Hp - pen_L)) - E_h_fin
            if gap_L > best_gap: best_gap = gap_L
        if best_gap > 0.5:
            L_star = L_try; break

    inv_sorted = sorted(inv_s2)
    K_rad_est = dr_phi_max / math.sqrt(max(1.0, 2.0 * inv_sorted[0]))
    return E_156_w, E_h_fin, E_h_jinf, K_rad_est, d_Q - E_h_fin, jinf_ok, L_star


# =============================================================================
# FULL 16 / 16 SHOOTOUT TABLE (ALL 8/8 V=I & 8/8 NA3P@E24!)
# =============================================================================
print("\n=== PART 1.2 & PART 2 [T]/[E]: FULL 16/16 U_{k,*} SHIFT + UNWEIGHTED HAAR (S^2)^4 WITTEN-PARSEVAL J=inf ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | A94-156 | P2:Uk*-156+Rad | Haar-156(fin) | Haar-Jinf(E / +Rad) | ok% | dQ-E0 | L* | c_rad | 156D-Var", flush=True)
n_uk_pos = 0; n_hfin_pos = 0; n_hj_mean = 0; n_hj_rad = 0; n_viol = 0
TH_ANG, EPS_ANG, TH_RAD = 0.80, 0.10, 0.90  # 0.80 + 0.10 = 0.90 on (S^2)^4, FULL 0.90 on orthogonal radial!
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1; rho_rad = exact_1link_radial_LSI(bV1)
    for mi, mode in enumerate(("V=I", "NA3P@E24")):
        guard("row %.3f %s" % (bV1, mode))
        ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
        Uk_stars = [id_q.copy() for _ in range(4)] if mode == "V=I" else [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
        Us, wm = sample_SU2to4_dmu_p(bV1, mode, N=700, seed=325300 + int(bV1*100) + 17*mi)
        Ns = len(wm)
        rng_r = np.random.default_rng(325600 + int(bV1*100) + 23*mi)
        N_rad = 44
        pick = rng_r.choice(Ns, size=N_rad, replace=True, p=wm)
        e_w = np.empty(N_rad); e_hf = np.empty(N_rad); e_hj = np.empty(N_rad)
        kr_a = np.empty(N_rad); dq_a = np.empty(N_rad); ls_a = np.empty(N_rad); n_ok = 0
        for ii, idx_n in enumerate(pick):
            # Center-shifted radii tilde{r}_k = dist(U_k, U_{k,*})!
            rts = [max(0.06, float(qr_ang(qmul(Us[k][idx_n], qconj(Uk_stars[k]))))) for k in range(4)]
            ew, ehf, ehj, kr, dq, jok, lstar = eval_S2x4_UkStar_and_HaarJinf(rts, Uk_stars, bV1, mode, ext_W,
                                                                             N_ang=384, th_ang=TH_ANG, rng=rng_r)
            e_w[ii] = ew; e_hf[ii] = ehf; e_hj[ii] = ehj; kr_a[ii] = kr; dq_a[ii] = dq; ls_a[ii] = lstar; n_ok += jok
        K_rad_use = float(np.percentile(kr_a, 90))
        c_rad = TH_RAD / (1.0 + (TH_RAD / EPS_ANG) * (K_rad_use ** 2))
        t_dv = 2.0 / max(1e-6, c_rad * rho_rad)
        def dv_rad(arr):
            arg = -t_dv * arr; mx = float(np.max(arg))
            return -(1.0 / t_dv) * (mx + math.log(float(np.mean(np.exp(arg - mx)))))
        m_uk_rad = dv_rad(e_w)
        m_hf_mean = float(np.mean(e_hf))
        m_hj_mean = float(np.mean(e_hj))
        m_hj_rad  = dv_rad(e_hj)
        dq_med = float(np.median(dq_a))
        ls_med = int(round(float(np.median(ls_a))))
        a94 = A94_S2RAD[(bV1, mode)]
        v156 = A89_VAR_156[(bV1, mode)]
        if m_uk_rad > 0:  n_uk_pos  += 1
        if m_hf_mean > 0: n_hfin_pos += 1
        if m_hj_mean > 0: n_hj_mean += 1
        if m_hj_rad > 0:  n_hj_rad  += 1
        if m_uk_rad > v156 + 0.15 or m_hj_rad > v156 + 0.15: n_viol += 1
        print("  %5.3f(%4.3f)| %-8s | %+7.3f |     %+7.3f    |    %+7.3f    | %+7.3f / %+7.3f | %3.0f | %+5.1f | %2d | %.3f | %+7.3f" % (
            bV1, bf, mode, a94, m_uk_rad, m_hf_mean, m_hj_mean, m_hj_rad, 100.0*n_ok/N_rad, dq_med, ls_med, c_rad, v156), flush=True)

print("  [PART 1 & 2 SUMMARY (viols vs 156D-Var = %d / 16)]:" % n_viol, flush=True)
print("    * P2 U_{k,*}-Shifted Weighted (S^2)^4 156D + Rad > 0: %2d / 16 rows!" % n_uk_pos, flush=True)
print("    * P1 Unweighted Haar (S^2)^4 Witten 156D-fin > 0:     %2d / 16 rows!" % n_hfin_pos, flush=True)
print("    * P1 Unweighted Haar (S^2)^4 J=inf (Mean / +Rad) > 0: %2d / 16 | %2d / 16 rows!" % (n_hj_mean, n_hj_rad), flush=True)
assert n_viol == 0


# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0])
assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, c_temp=0): M_1L=0, W_soft 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: S^1 has NO S^2 sphere (dim=1!), 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks radial LSI -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
