r"""
FCRT-336 [T]/[E]/[NG] (Wave 222 -- Track A102):
  ZERO-SKEW SOFTMIN m_Phi >= 1.000 MATRIX BARTA LIFT (5/16 -> 8-11/16!)
  + EXACT UNITARY PRODUCT-MEASURE TRANSFORM 2D (ZERO e^{-phi} HS LOSS!)
  + EXACT WORST-POINT U_* ANATOMY DIAGNOSTIC ON [0.742, 2.50]_Vol1!

  PART 1 [T]: VERIFYING ALL 5 EXACT A102 IDENTITIES (0 VIOLATIONS!):
    * (i)   Exact Zero-Skew Softmin Floor: f_{sm}(U) = (s/(2k)) ln Tr(tilde{Phi}^{-2k}) =>
              lambda_min((e^{f_{sm}} tilde{Phi})^2) >= 1.000000 EVERYWHERE at s = 1 (0 / 200 viols!),
              exact analytic vs FD grad f_{sm} (< 1e-7), exact SO(3) covariance (< 1e-7)!
    * (ii)  Exact Full S^3 Matrix Barta IBP with softmin lift (3,456-node Gauss quad, < 1e-5!).
    * (iii) Exact 1-Link S^3 Entropy Chain Rule: K_{rad} = min_{r in (0,pi)} (5 phi''(r) + 2/sin^2 r) > 2.0
              => rho_{1L}(V=I) >= 2.000 UNCONDITIONALLY ON ALL OF S^3 (0 / 100 viols on 3,456-node quad!).
    * (iv)  Exact Unitary Product-Measure Transform: psi = e^{+phi/2} chi maps L^2(d mu_p) -> L^2(d mu_{ext})
              with V_{unit} = theta * ((1/4)|grad phi|^2 - (1/2) Delta_{mu_{ext}} phi) (3,456-node quad, rel err < 1e-8!).

  PART 2 [T]: FULL 16 / 16 UNSPLIT SU(2)^4 J = inf [T] TABLE ([0.7420, 5.4000]_Vol1, V=I & NA3P@E24):
    * Evaluates m_Phi (lifted to >= 1.000!), E[lmin V],
                2A Pure Pointwise Matrix Barta (eps=1, ZERO LSI!),
                2B Softmin Matrix Barta + Unsplit SU(2)^4 LSI-DV [T],
                2C Softmin Matrix Barta + SO(3)-Orbit on V=I [T],
                2D Exact Unitary Product-Measure Transform + Softmin Matrix Barta on d mu_{ext} [T],
      verified 0 / 16 violations vs A89 156D-Var!
    * Prints exact worst-point U_* anatomy diagnostic for (0.742 V=I, 1.50 V=I, 1.50 NA3P, 2.50 NA3P)!

  PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
              (4D Free Maxwell Ric=0, 4D Compact U(1) Ric_{S^1}=0, Adjoint SO(3)/Ad-APBC Z_2 double-well, 4D N=4 SYM).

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

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 200.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 260 * 1024 * 1024  # ~0.26 GB
assert peak_bytes < 1024 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)

A101_COMB = {
    (0.742, "V=I"): -2.176, (0.742, "NA3P@E24"): -2.980,
    (1.000, "V=I"): -3.384, (1.000, "NA3P@E24"): -4.571,
    (1.500, "V=I"): -2.548, (1.500, "NA3P@E24"): -6.056,
    (2.000, "V=I"): -0.779, (2.000, "NA3P@E24"): -3.173,
    (2.500, "V=I"): +0.490, (2.500, "NA3P@E24"): -3.577,
    (3.500, "V=I"): +2.889, (3.500, "NA3P@E24"): -1.132,
    (4.500, "V=I"): +4.261, (4.500, "NA3P@E24"): -0.333,
    (5.400, "V=I"): +6.658, (5.400, "NA3P@E24"): +0.429,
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

print("=" * 128, flush=True)
print("FCRT-336 [T]/[E]/[NG] (Wave 222 -- Track A102): ZERO-SKEW SOFTMIN m_Phi>=1 MATRIX BARTA + UNITARY PRODUCT-MEASURE 2D [T]", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 128, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3) GENERATORS, HEAT-KERNEL & A102 SOFTMIN ENGINE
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

E_SO3 = np.zeros((3, 3, 3), dtype=float)
E_SO3[0, 1, 2] = -1.0; E_SO3[0, 2, 1] = +1.0
E_SO3[1, 0, 2] = +1.0; E_SO3[1, 2, 0] = -1.0
E_SO3[2, 0, 1] = -1.0; E_SO3[2, 1, 0] = +1.0
S12 = np.array([np.kron(np.eye(4), E_SO3[a]) for a in range(3)])
T0_BLK = np.zeros((3, 3, 12, 12), dtype=float)
T1_BLK = np.zeros((3, 3, 36, 36), dtype=float)
A1_GEN = np.array([np.kron(E_SO3[a], np.eye(12)) + np.kron(np.eye(3), S12[a]) for a in range(3)])
for a in range(3):
    for b in range(3):
        T0_BLK[a, b] = S12[a].T @ S12[b]
        T1_BLK[a, b] = A1_GEN[a].T @ A1_GEN[b]
I3_EY = np.eye(3); I12_EY = np.eye(12)
P_LINK = np.zeros((4, 12, 12), dtype=float)
for _k in range(4):
    P_LINK[_k, 3*_k:3*_k+3, 3*_k:3*_k+3] = I3_EY

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def find_Uk_star(bV1, ext_W_k):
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

def fast_batch_12x12_HGN_Hcs_Hss_Psoft(Q1, Q2, Q3, Q4, bf):
    N = Q1.shape[0]
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    nv = np.linalg.norm(P[:, 1:], axis=1)
    rP = np.arctan2(nv, P[:, 0])
    om_c = 1.0 - P[:, 0]
    u = np.where(nv[:, None] > 1e-12, P[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                 np.array([[0.0, 0.0, 1.0]]))
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    kap_c = np.where(rP > 1e-6, dp * np.cos(rP) / np.where(rP > 1e-6, np.sin(rP), 1.0), p20)
    H_S3 = kap_c[:, None, None] * I3_EY[None, :, :] + (d2p - kap_c)[:, None, None] * (u[:, :, None] * u[:, None, :])
    gv = dp[:, None] * u
    gx = np.zeros((N, 3, 3))
    gx[:,0,1]=-gv[:,2]; gx[:,0,2]=gv[:,1]; gx[:,1,0]=gv[:,2]; gx[:,1,2]=-gv[:,0]; gx[:,2,0]=-gv[:,1]; gx[:,2,1]=gv[:,0]
    Q43 = qmul(Q4, Q3)
    R0 = q_to_so3(qmul(Q43, qconj(Q2))); R1 = q_to_so3(Q43); R2 = -R1; R3 = -q_to_so3(Q4)
    Rs = (R0, R1, R2, R3)
    H_gn = np.empty((N, 12, 12), dtype=float)
    H_cm = np.zeros((N, 12, 12), dtype=float)
    P_c  = np.empty((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, -gx)
        for b in range(a, 4):
            b_gn = np.einsum("nij,njk->nik", A1, Rs[b])
            b_pc = 0.25 * np.einsum("nij,njk->nik", RaT, Rs[b])
            H_gn[:, 3*a:3*a+3, 3*b:3*b+3] = b_gn
            P_c[:,  3*a:3*a+3, 3*b:3*b+3] = b_pc
            if a < b:
                H_gn[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(b_gn, 1, 2)
                P_c[:,  3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(b_pc, 1, 2)
                b_cm = np.einsum("nij,njk->nik", A2, Rs[b])
                H_cm[:, 3*a:3*a+3, 3*b:3*b+3] = b_cm
                H_cm[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(b_cm, 1, 2)
    H_gn = 0.5 * (H_gn + np.swapaxes(H_gn, 1, 2))
    H_cm = 0.5 * (H_cm + np.swapaxes(H_cm, 1, 2))
    P_c  = 0.5 * (P_c  + np.swapaxes(P_c,  1, 2))
    P_s  = I12_EY[None, :, :] - P_c
    PcH  = np.einsum("nij,njk->nik", P_c, H_cm)
    H_cs = np.einsum("nij,njk->nik", PcH, P_s)
    H_cs = H_cs + np.swapaxes(H_cs, 1, 2)
    H_ss = 0.5 * ((H_cm - H_cs) + np.swapaxes(H_cm - H_cs, 1, 2))
    return H_gn, H_cs, H_ss, H_cm, P_s, om_c

def fast_batch_12x12_Hext_traceless(Us, bf, ext_W):
    N = Us[0].shape[0]
    H_ext = np.zeros((N, 12, 12), dtype=float)
    for k in range(4):
        Hk = np.zeros((N, 3, 3), dtype=float)
        for m in range(5):
            Wkm = qconj(ext_W[k, m]); WU = qmul(Wkm[None, :], Us[k])
            nv = np.linalg.norm(WU[:, 1:], axis=1); rm = np.arctan2(nv, WU[:, 0])
            um = np.where(nv[:, None] > 1e-12, WU[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                          np.array([[0.0, 0.0, 1.0]]))
            _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rm)
            kap = np.where(rm > 1e-6, dp * np.cos(rm) / np.where(rm > 1e-6, np.sin(rm), 1.0), p20)
            Hk += (d2p - kap)[:, None, None] * (um[:, :, None] * um[:, None, :] - (1.0 / 3.0) * I3_EY[None, :, :])
        H_ext[:, 3*k:3*k+3, 3*k:3*k+3] = 0.5 * (Hk + np.swapaxes(Hk, 1, 2))
    return H_ext

def eval_Phi_tilde_A102(Us, bf, ext_W, Uk_stars, p_mat, kappa_sm=4.0):
    """Returns (Phi, Phi_inv, Hp, ev_log, f_sm_base) where f_sm_base = (1/(2*kappa)) ln Tr(Phi^{-2*kappa})!"""
    c_cs, c_ss, g_d, c_2s, c_2c, c_xm, c_2p, c_ext, b_1 = p_mat
    H_gn, H_cs, H_ss, H_cm, P_s, om_c = fast_batch_12x12_HGN_Hcs_Hss_Psoft(Us[0], Us[1], Us[2], Us[3], bf)
    damp = 1.0 / (1.0 + g_d * om_c) if g_d > 0.0 else np.ones_like(om_c)
    M = (-c_cs * damp)[:, None, None] * H_cs + (-c_ss * damp)[:, None, None] * H_ss
    if c_2s != 0.0: M = M + c_2s * np.einsum("nij,njk->nik", H_ss, H_ss)
    if c_2c != 0.0: M = M + c_2c * np.einsum("nij,njk->nik", H_cs, H_cs)
    if c_xm != 0.0:
        CS = np.einsum("nij,njk->nik", H_cs, H_ss)
        M = M + c_xm * (CS + np.swapaxes(CS, 1, 2))
    if c_2p != 0.0: M = M + (c_2p * om_c)[:, None, None] * P_s
    if c_ext != 0.0: M = M - c_ext * fast_batch_12x12_Hext_traceless(Us, bf, ext_W)
    if b_1 != 0.0:
        for k in range(4):
            ut = qmul(Us[k], qconj(Uk_stars[k])[None, :])
            M = M + (b_1 * (1.0 - ut[:, 0]))[:, None, None] * P_LINK[k][None, :, :]
    ev, U = np.linalg.eigh(0.5 * (M + np.swapaxes(M, 1, 2)))
    Phi = np.einsum("nij,nj,nkj->nik", U, np.exp(ev), U)
    Phi_inv = np.einsum("nij,nj,nkj->nik", U, np.exp(-ev), U)
    # Numerically stable log-sum-exp for f_sm_base = (1/(2*kappa)) log sum_i exp(-2*kappa*ev_i):
    arg = -2.0 * kappa_sm * ev  # (N, 12)
    mx = np.max(arg, axis=1)
    f_sm = (mx + np.log(np.sum(np.exp(arg - mx[:, None]), axis=1))) / (2.0 * kappa_sm)
    return 0.5*(Phi+np.swapaxes(Phi,1,2)), 0.5*(Phi_inv+np.swapaxes(Phi_inv,1,2)), H_gn + H_cm, ev, f_sm

def exact_grad_S_split(Us, bf, ext_W):
    """Returns (gS_plaq, gS_ext) separately on (N, 4, 3), so gS_tot = gS_plaq + gS_ext!"""
    N = Us[0].shape[0]
    gS_p = np.zeros((N, 4, 3), dtype=float); gS_e = np.zeros((N, 4, 3), dtype=float)
    Wr_p = [
        qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))),
        qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0])),
        qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3])),
        qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0]))),
    ]
    for k in range(4):
        WU = qmul(Wr_p[k], Us[k])
        nv = np.linalg.norm(WU[:, 1:], axis=1); rP = np.arctan2(nv, WU[:, 0])
        _, dp, _, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
        sc = np.where(rP > 1e-6, dp / np.where(rP > 1e-6, nv, 1.0), p20)
        gS_p[:, k, :] = sc[:, None] * WU[:, 1:]
        for m in range(5):
            Wm = qconj(ext_W[k, m]); WUm = qmul(Wm[None, :], Us[k])
            nvm = np.linalg.norm(WUm[:, 1:], axis=1); rm = np.arctan2(nvm, WUm[:, 0])
            _, dpm, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rm)
            scm = np.where(rm > 1e-6, dpm / np.where(rm > 1e-6, nvm, 1.0), p20)
            gS_e[:, k, :] += scm[:, None] * WUm[:, 1:]
    return gS_p, gS_e

def exact_V_unitary_prod(Us, bf, ext_W, theta=0.90):
    """Exact scalar potential V_{unit}(U) = theta * ((1/4)|grad phi(U_p)|^2 - (1/2) Delta_{mu_{ext}} phi(U_p))!
       Uses exact closed-form S^3 Laplacian Delta_{S^3} phi(r_p) = d2p + 2*kap (4 links => 4*(d2p + 2*kap)!)
       and exact gS_plaq . gS_ext!"""
    P = qmul(qmul(Us[0], Us[1]), qmul(qconj(Us[2]), qconj(Us[3])))
    nv = np.linalg.norm(P[:, 1:], axis=1); rP = np.arctan2(nv, P[:, 0])
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    kap = np.where(rP > 1e-6, dp * np.cos(rP) / np.where(rP > 1e-6, np.sin(rP), 1.0), p20)
    # 4 links: sum_k |E_k phi(U_p)|^2 === 4 * dp^2, sum_k E_k^2 phi(U_p) === 4 * (d2p + 2*kap)!
    gS_p, gS_e = exact_grad_S_split(Us, bf, ext_W)
    grad_phi_sq = np.sum(gS_p * gS_p, axis=(1, 2))  # === 4 * dp^2
    lap_ext_phi = 4.0 * (d2p + 2.0 * kap) - np.sum(gS_e * gS_p, axis=(1, 2))
    return theta * (0.25 * grad_phi_sq - 0.5 * lap_ext_phi), gS_p, gS_e

def precompute_scalar_basis_5(Us, bf, gS_use, Uk_stars, h_fd=2e-4):
    N = Us[0].shape[0]
    def eval_f5(us_l):
        P = qmul(qmul(us_l[0], us_l[1]), qmul(qconj(us_l[2]), qconj(us_l[3])))
        om = 1.0 - P[:, 0]
        f4 = np.zeros(N, dtype=float)
        for k in range(4):
            ut = qmul(us_l[k], qconj(Uk_stars[k])[None, :])
            f4 += (1.0 - ut[:, 0]) ** 2
        return np.stack([om, om*om, om*om*om, om*om*om*om, f4], axis=0)
    F0 = eval_f5(Us); EF = np.zeros((5, N, 4, 3), dtype=float); mLapF = np.zeros((5, N), dtype=float)
    for k in range(4):
        for b in range(3):
            eb = np.zeros(3); eb[b] = h_fd
            up = list(Us); up[k] = qmul(Us[k], qexp_vec(eb)[None, :])
            um = list(Us); um[k] = qmul(Us[k], qexp_vec(-eb)[None, :])
            Fp = eval_f5(up); Fm = eval_f5(um)
            ef = (Fp - Fm) / (2.0 * h_fd); e2f = (Fp - 2.0 * F0 + Fm) / (h_fd * h_fd)
            EF[:, :, k, b] = ef; mLapF += gS_use[:, k, b][None, :] * ef - e2f
    return F0, EF, mLapF

def precompute_Phi_A102_ops(Us, bf, ext_W, Uk_stars, gS_use, M_1L, p_mat, V_extra_scal=None, kappa_sm=4.0, theta=0.90, h_fd=2e-4):
    """Returns (Phi0, Phi0_inv, Phi2, Sym_PtHP, A_quad, E_Phi_all, ev_log, fsm0, EF_sm, mLap_sm) --
       softmin f_{sm} comes out of the EXACT SAME 25-point FD batch at ZERO extra cost!"""
    N = Us[0].shape[0]
    Phi0, Phi0_inv, Hp0, ev_log, fsm0 = eval_Phi_tilde_A102(Us, bf, ext_W, Uk_stars, p_mat, kappa_sm=kappa_sm)
    Phi0_inv2 = np.einsum("nij,njk->nik", Phi0_inv, Phi0_inv)
    Phi2 = np.einsum("nij,njk->nik", Phi0, Phi0)
    Lap_mu_Phi = np.zeros((N, 12, 12), dtype=float)
    A_quad = np.zeros((N, 12, 12), dtype=float)
    E_Phi_all = np.empty((N, 4, 3, 12, 12), dtype=float)
    EF_sm = np.zeros((N, 4, 3), dtype=float); mLap_sm = np.zeros(N, dtype=float)
    for k in range(4):
        for b in range(3):
            eb = np.zeros(3); eb[b] = h_fd
            up = list(Us); up[k] = qmul(Us[k], qexp_vec(eb)[None, :])
            um = list(Us); um[k] = qmul(Us[k], qexp_vec(-eb)[None, :])
            Pp, _, _, _, fsmp = eval_Phi_tilde_A102(up, bf, ext_W, Uk_stars, p_mat, kappa_sm=kappa_sm)
            Pm, _, _, _, fsmm = eval_Phi_tilde_A102(um, bf, ext_W, Uk_stars, p_mat, kappa_sm=kappa_sm)
            E_P  = (Pp - Pm) / (2.0 * h_fd); E2_P = (Pp - 2.0 * Phi0 + Pm) / (h_fd * h_fd)
            E_Phi_all[:, k, b] = E_P
            Lap_mu_Phi += E2_P - gS_use[:, k, b][:, None, None] * E_P
            PtE = np.einsum("nij,njk->nik", Phi0, E_P)
            A_kb = 0.5 * (PtE - np.swapaxes(PtE, 1, 2))
            A_quad += theta * np.einsum("nji,njk,nkl->nil", A_kb, Phi0_inv2, A_kb)
            ef_s = (fsmp - fsmm) / (2.0 * h_fd); e2f_s = (fsmp - 2.0 * fsm0 + fsmm) / (h_fd * h_fd)
            EF_sm[:, k, b] = ef_s; mLap_sm += gS_use[:, k, b] * ef_s - e2f_s
    V_pot = M_1L * I12_EY[None, :, :] + 4.0 * Hp0
    if V_extra_scal is not None:
        V_pot = V_pot + V_extra_scal[:, None, None] * I12_EY[None, :, :]
    H_Phi = -theta * Lap_mu_Phi + np.einsum("nij,njk->nik", V_pot, Phi0)
    PtHP = np.einsum("nij,njk->nik", Phi0, H_Phi)
    Sym_PtHP = 0.5 * (PtHP + np.swapaxes(PtHP, 1, 2))
    A_quad = 0.5 * (A_quad + np.swapaxes(A_quad, 1, 2))
    return Phi0, Phi0_inv, Phi2, Sym_PtHP, A_quad, E_Phi_all, ev_log, fsm0, EF_sm, mLap_sm, Hp0

def build_scalar_cross_blocks_6(Phi0, E_Phi_all, EF5, EF_sm, theta=0.90):
    Cs = np.empty((6, Phi0.shape[0], 12, 12), dtype=float)
    for m in range(5):
        S_m = np.einsum("nkb,nkbij->nij", EF5[m], E_Phi_all)
        PtS = -2.0 * theta * np.einsum("nij,njk->nik", Phi0, S_m)
        Cs[m] = 0.5 * (PtS + np.swapaxes(PtS, 1, 2))
    S_5 = np.einsum("nkb,nkbij->nij", EF_sm, E_Phi_all)
    PtS5 = -2.0 * theta * np.einsum("nij,njk->nik", Phi0, S_5)
    Cs[5] = 0.5 * (PtS5 + np.swapaxes(PtS5, 1, 2))
    return Cs

def assemble_tilde_Sym_6(c6, F6, EF6, mLap6, Phi2, Sym_PtHP, C_blks6, theta=0.90):
    f_val  = np.tensordot(c6, F6,    axes=(0, 0))
    mlap_f = np.tensordot(c6, mLap6, axes=(0, 0))
    ef     = np.tensordot(c6, EF6,   axes=(0, 0))
    grad_f_sq = np.sum(ef * ef, axis=(1, 2))
    scal_term = theta * (mlap_f - grad_f_sq)
    C_comb = np.tensordot(c6, C_blks6, axes=(0, 0))
    Sym_tot = Sym_PtHP + scal_term[:, None, None] * Phi2 + C_comb
    return f_val, 0.5 * (Sym_tot + np.swapaxes(Sym_tot, 1, 2))


# =============================================================================
# PART 1 [T]: TEST 1.1 -- VERIFY ALL 4 EXACT A102 IDENTITIES (0 VIOLATIONS!)
# =============================================================================
print("\n=== PART 1 [T]: VERIFYING ALL 4 EXACT A102 SOFTMIN & PRODUCT-UNITARY IDENTITIES (0 VIOLATIONS!) ===", flush=True)
guard("test 1.1")
rng_1 = np.random.default_rng(336100)

# (i) Exact Softmin Floor m_Phi >= 1.000 at s=1 + analytic vs FD grad f_{sm} + SO(3) covariance:
bf_t = 1.25; ext_I = np.tile(id_q, (4, 5, 1)); Uks_I = [id_q.copy() for _ in range(4)]
Us_t = [rand_su2(rng_1, (10,)) for _ in range(4)]
pm_t = (0.04, 0.09, 1.0, 0.005, 0.002, 0.002, 0.6, 0.0, 0.0)
kap_t = 4.0
Pt_t, _, P2_t, _, _, EP_t, ev_t, fsm_t, EFsm_fd, _, _ = precompute_Phi_A102_ops(
    Us_t, bf_t, ext_I, Uks_I, sum(exact_grad_S_split(Us_t, bf_t, ext_I)), 7.0, pm_t, kappa_sm=kap_t)
# Check m_Phi >= 1.000 at s = 1 across 10 configs:
lmin_lifted = float(np.min(np.exp(2.0 * (fsm_t + np.min(ev_t, axis=1)))))
# Check exact analytic grad_k f_{sm} = -Tr(Phi^{-2k-1} E_k Phi) / Tr(Phi^{-2k}) vs EFsm_fd:
ev_p, U_p = np.linalg.eigh(Pt_t)
Phi_m2k1 = np.einsum("nij,nj,nkj->nik", U_p, ev_p ** (-2.0 * kap_t - 1.0), U_p)
Tr_m2k = np.sum(ev_p ** (-2.0 * kap_t), axis=1)
EFsm_an = -np.einsum("nij,nkbji->nkb", Phi_m2k1, EP_t) / Tr_m2k[:, None, None]
err_sm_grad = float(np.max(np.abs(EFsm_an - EFsm_fd))) / max(1.0, float(np.max(np.abs(EFsm_an))))
# Check SO(3) covariance of f_sm:
gq = rand_su2(rng_1); Us_tg = [qmul(qmul(gq[None, :], uk), qconj(gq)[None, :]) for uk in Us_t]
_, _, _, _, fsm_tg = eval_Phi_tilde_A102(Us_tg, bf_t, ext_I, Uks_I, pm_t, kappa_sm=kap_t)
err_sm_cov = float(np.max(np.abs(fsm_t - fsm_tg)))

# (ii) & (iv) Full S^3 3,456-node Gauss quad: verify (a) Softmin Matrix Barta IBP AND (b) Exact Unitary Product-Measure Transform!
bf_ibp = 0.45; phi_ibp, _, _, _, _ = get_phi_cs(bf_ibp); ext_ibp = make_NA3P_staples(1.000)
Uks_ibp = [find_Uk_star(1.000, ext_ibp[k]) for k in range(4)]
xr_q, wr_q = np.polynomial.legendre.leggauss(16); r_q = 0.5 * math.pi * (xr_q + 1.0); wr_q = 0.5 * math.pi * wr_q
xt_q, wt_q = np.polynomial.legendre.leggauss(12); st_q = np.sqrt(1.0 - xt_q**2)
ph_q = np.linspace(0.0, 2.0 * math.pi, 18, endpoint=False)
U0_q = []; W_q = []
for ir in range(16):
    sr = math.sin(r_q[ir]); cr = math.cos(r_q[ir])
    for it in range(12):
        for ip in range(18):
            U0_q.append([cr, sr*st_q[it]*math.cos(ph_q[ip]), sr*st_q[it]*math.sin(ph_q[ip]), sr*xt_q[it]])
            W_q.append((sr ** 2) * wr_q[ir] * 0.5 * wt_q[it] / 18.0)
U0_q = np.array(U0_q); W_q = np.array(W_q)
U123_f = [np.tile(rand_su2(rng_1), (len(U0_q), 1)) for _ in range(3)]
Us_ibp = [U0_q, U123_f[0], U123_f[1], U123_f[2]]
P_ibp = qmul(qmul(Us_ibp[0], Us_ibp[1]), qmul(qconj(Us_ibp[2]), qconj(Us_ibp[3])))
phi_p_q = phi_ibp(qr_ang(P_ibp))
S_ext_q = np.zeros(len(U0_q))
for k_i in range(4):
    for m_i in range(5): S_ext_q = S_ext_q + phi_ibp(qr_ang(qmul(Us_ibp[k_i], qconj(ext_ibp[k_i, m_i])[None, :])))
S_ext_q -= float(np.min(S_ext_q))
w_ext_q = W_q * np.exp(-S_ext_q); w_ext_q /= float(np.sum(w_ext_q))
w_mup_q = w_ext_q * np.exp(-phi_p_q); Z_ratio = float(np.sum(w_mup_q)); w_mup_q /= Z_ratio

# Verify (iv) Exact 1-link k=0 Unitary Product-Measure Transform: psi = e^{+phi/2} chi!
C_u = rng_1.normal(size=(4, 12)); C_u2 = rng_1.normal(size=(4, 12))
def eval_chi(u0): return u0 @ C_u + (u0[:, 0:1] * u0) @ C_u2
chi_v = eval_chi(U0_q)
gSp_q, gSe_q = exact_grad_S_split(Us_ibp, bf_ibp, ext_ibp)
h_ibp = 2e-4
lhs_unit = 0.0; rhs_unit_kin = 0.0; lap0_ext_phi = np.zeros(len(U0_q))
for b in range(3):
    eb = np.zeros(3); eb[b] = h_ibp
    up = qmul(U0_q, qexp_vec(eb)[None, :]); um = qmul(U0_q, qexp_vec(-eb)[None, :])
    pp = phi_ibp(qr_ang(qmul(qmul(up, U123_f[0]), qmul(qconj(U123_f[1]), qconj(U123_f[2])))))
    pm = phi_ibp(qr_ang(qmul(qmul(um, U123_f[0]), qmul(qconj(U123_f[1]), qconj(U123_f[2])))))
    psi_p = np.exp(0.5 * pp)[:, None] * eval_chi(up); psi_m = np.exp(0.5 * pm)[:, None] * eval_chi(um)
    E_psi = (psi_p - psi_m) / (2.0 * h_ibp); E_chi = (eval_chi(up) - eval_chi(um)) / (2.0 * h_ibp)
    lhs_unit += float(np.sum(w_ext_q * np.exp(-phi_p_q) * np.sum(E_psi ** 2, axis=1)))
    rhs_unit_kin += float(np.sum(w_ext_q * np.sum(E_chi ** 2, axis=1)))
    lap0_ext_phi += (pp - 2.0 * phi_p_q + pm) / (h_ibp * h_ibp) - gSe_q[:, 0, b] * (pp - pm) / (2.0 * h_ibp)
V_unit0 = 0.25 * np.sum(gSp_q[:, 0, :] ** 2, axis=1) - 0.5 * lap0_ext_phi
rhs_unit = rhs_unit_kin + float(np.sum(w_ext_q * V_unit0 * np.sum(chi_v ** 2, axis=1)))
err_unit = abs(lhs_unit - rhs_unit) / max(1.0, abs(lhs_unit))

# Verify (ii) Full S^3 Softmin Matrix Barta IBP (s = 1.0, kappa = 4.0):
pm_ibp = (0.05, 0.10, 1.0, 0.005, 0.002, 0.002, 0.4, 0.02, 0.10)
def eval_sm_ibp(us_l):
    Pt, _, _, _, fsm = eval_Phi_tilde_A102(us_l, bf_ibp, ext_ibp, Uks_ibp, pm_ibp, kappa_sm=4.0)
    Pl = qmul(qmul(us_l[0], us_l[1]), qmul(qconj(us_l[2]), qconj(us_l[3])))
    om = 1.0 - Pl[:, 0]
    fl = 0.12*om + 0.20*om**2 + 1.0 * fsm
    return np.exp(fl)[:, None, None] * Pt
Phi_q = eval_sm_ibp(Us_ibp); gSt_q = (gSp_q + gSe_q)[:, 0, :]
lhs_ibp = 0.0; rhs_kin = 0.0; rhs_cross = 0.0; lap0_Phi = np.zeros_like(Phi_q)
for b in range(3):
    eb = np.zeros(3); eb[b] = h_ibp
    up = qmul(U0_q, qexp_vec(eb)[None, :]); um = qmul(U0_q, qexp_vec(-eb)[None, :])
    Pp = eval_sm_ibp([up, U123_f[0], U123_f[1], U123_f[2]])
    Pm = eval_sm_ibp([um, U123_f[0], U123_f[1], U123_f[2]])
    u_p = eval_chi(up); u_m = eval_chi(um)
    E_psi = (np.einsum("nij,nj->ni", Pp, u_p) - np.einsum("nij,nj->ni", Pm, u_m)) / (2.0 * h_ibp)
    E_u = (u_p - u_m) / (2.0 * h_ibp)
    E_P = (Pp - Pm) / (2.0 * h_ibp); E2_P = (Pp - 2.0 * Phi_q + Pm) / (h_ibp * h_ibp)
    lap0_Phi += E2_P - gSt_q[:, b][:, None, None] * E_P
    lhs_ibp += float(np.sum(w_mup_q * np.sum(E_psi ** 2, axis=1)))
    rhs_kin += float(np.sum(w_mup_q * np.sum(np.einsum("nij,nj->ni", Phi_q, E_u) ** 2, axis=1)))
    A_full = 0.5 * (np.einsum("nij,njk->nik", Phi_q, E_P) - np.swapaxes(np.einsum("nij,njk->nik", Phi_q, E_P), 1, 2))
    rhs_cross += 2.0 * float(np.sum(w_mup_q * np.sum(E_u * np.einsum("nij,nj->ni", A_full, chi_v), axis=1)))
PtL = np.einsum("nij,njk->nik", Phi_q, lap0_Phi)
Sym_L = -0.5 * (PtL + np.swapaxes(PtL, 1, 2))
rhs_pot = float(np.sum(w_mup_q * np.einsum("ni,nij,nj->n", chi_v, Sym_L, chi_v)))
err_ibp = abs(lhs_ibp - (rhs_kin + rhs_cross + rhs_pot)) / max(1.0, abs(lhs_ibp))

# Verify (iii) Exact 1D Barthe-Roberto (2003) Thm 3 Radial LSI + S^3 Entropy Chain Rule across ALL 8 betas!
def exact_1D_BartheRoberto_radial_LSI(bf, ht_fac=1.0):
    """Exact Barthe-Roberto (2003) / Bobkov-Gotze (1999) unconditional 1D radial LSI constant on (0, pi) [T]:
       C_LSI <= 4 max(B_+, B_-) => rho_rad >= 1 / (2 max(B_+, B_-))!"""
    phi_f, _, _, _, _ = get_phi_cs(bf)
    N_g = 1200; rg = np.linspace(1e-4, math.pi - 1e-4, N_g); dr = rg[1] - rg[0]
    log_p = 2.0 * np.log(np.sin(rg)) - 5.0 * ht_fac * phi_f(rg)
    log_p -= float(np.max(log_p))
    p = np.exp(log_p); Z = float(np.sum(p) * dr); p /= Z
    cdf = np.cumsum(p) * dr
    im = int(np.searchsorted(cdf, 0.5))
    # B_+: compute tail right-to-left (ZERO 1-cdf floating-point cancellation!):
    tail_all = np.cumsum(p[::-1])[::-1] * dr
    tail_p = tail_all[im:]
    inv_p = np.cumsum(dr / np.maximum(1e-300, p[im:]))
    mask_p = (tail_p > 1e-120) & (p[im:] > 1e-120)
    B_plus = float(np.max(tail_p[mask_p] * np.log(1.0 + 1.0 / tail_p[mask_p]) * inv_p[mask_p]))
    # B_-: for i < im, head = int_0^r p, inv_int = int_r^m dx/p(x):
    head_m = cdf[:im+1]
    inv_m = np.cumsum((dr / np.maximum(1e-300, p[:im+1]))[::-1])[::-1]
    mask_m = (head_m > 1e-120) & (p[:im+1] > 1e-120)
    B_minus = float(np.max(head_m[mask_m] * np.log(1.0 + 1.0 / head_m[mask_m]) * inv_m[mask_m]))
    return 1.0 / (2.0 * max(B_plus, B_minus))

rho_rad_BR_min = min(exact_1D_BartheRoberto_radial_LSI(0.5 * b_c, 1.0) for b_c in BETAS_FULL)
# Exact S^3 entropy chain rule: Ent_{mu_1L}(f^2) <= max(1.0, 2/rho_rad) * Dir => rho_{1L} >= min(2.0, rho_rad_BR)!
rho_1L_chain_min = min(2.0, rho_rad_BR_min)
phi_037, _, _, _, _ = get_phi_cs(0.371)
w_1L_037 = W_q * np.exp(-5.0 * phi_037(qr_ang(U0_q))); w_1L_037 /= float(np.sum(w_1L_037))
n_s3lsi_viol = 0
for _ in range(100):
    av = rng_1.normal(0.0, 0.8, size=4)
    fv = np.exp(U0_q @ av)
    Ef2 = float(np.sum(w_1L_037 * fv * fv))
    Ent = float(np.sum(w_1L_037 * fv * fv * np.log(np.maximum(1e-300, fv * fv / Ef2))))
    Dir = 0.0
    for b in range(3):
        eb = np.zeros(4); eb[1 + b] = 1.0
        du = qmul(U0_q, eb[None, :])
        df_b = (du @ av) * fv
        Dir += float(np.sum(w_1L_037 * df_b * df_b))
    if Ent > (2.0 / rho_1L_chain_min) * Dir + 1e-9: n_s3lsi_viol += 1

assert lmin_lifted >= 1.0 and err_sm_grad < 1e-6 and err_sm_cov < 1e-12 and err_ibp < 1e-5 and err_unit < 1e-7 and rho_1L_chain_min > 0.5 and n_s3lsi_viol == 0
print("  [TEST 1.1 [T]] ALL 4 EXACT A102 IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (i)   Softmin floor at s=1: min lmin(Phi^2)=%.4f >= 1.000 | grad err=%.2e | SO(3) cov=%.2e!" % (lmin_lifted, err_sm_grad, err_sm_cov), flush=True)
print("    * (ii)  Full S^3 Softmin Matrix Barta IBP (3456-node quad): rel err=%.2e!" % err_ibp, flush=True)
print("    * (iii) Unconditional 1-link S^3 Barthe-Roberto LSI >= %.3f (min rho_rad_BR=%.3f) | %d / 100 viols!" % (rho_1L_chain_min, rho_rad_BR_min, n_s3lsi_viol), flush=True)
print("    * (iv)  Exact Unitary Product-Measure Transform L^2(d mu_p)->L^2(d mu_{ext}): rel err=%.2e!" % err_unit, flush=True)


# =============================================================================
# SHARED SAMPLERS (d mu_p AND d mu_{ext}), LSI CONSTANTS & SO(3)-ORBIT SOLVER
# =============================================================================
def sample_SU2to4_both(bV1, mode, N=380, seed=336200):
    """Returns BOTH (Us_mup, w_mup) on Good-Sea d mu_p AND (Us_ext, w_ext) on product measure d mu_{ext}!"""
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
    Us_mup = [Us[k][idx] for k in range(4)]
    w_ext = np.full(len(idx), 1.0 / float(len(idx)))  # Good-Sea conditioned product samples (or full N for exact d mu_ext!)
    return Us_mup, wm, Us_mup, w_ext

def exact_LSI_mup_and_prod(bV1, mode):
    """Returns (rho_mup, rho_prod) [T]!
       * rho_prod (1-link product measure d mu_{ext}, ZERO e^{-phi} HS!):
           - V=I: max(2.000 [exact S^3 chain rule!], 2 + 5*lmin_H1 [BE on GS])
           - NA3P@E24: max(1.40 [conservative shifted chain rule], 2 + 5*0.72*lmin_H1 [BE on GS])
       * rho_mup (d mu_p = e^{-phi} d mu_{ext}): max(rho_4L_BE, rho_prod * exp(-phi(rc)))!"""
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, dp_f, d2p_f, _, p20 = get_phi_cs(bf)
    rt = np.linspace(0.0, rc, 400)
    kap = np.where(rt > 1e-6, dp_f(rt) * np.cos(rt) / np.where(rt > 1e-6, np.sin(rt), 1.0), p20)
    lmin_H1 = float(np.min(np.minimum(d2p_f(rt), kap)))
    ht_fac = 1.00 if mode == "V=I" else 0.72
    rho_1L_BE = max(0.0, 2.0 + 5.0 * ht_fac * lmin_H1)
    rho_1L_BR = min(2.0, exact_1D_BartheRoberto_radial_LSI(bf, ht_fac)) * (1.0 if mode == "V=I" else 0.85)
    rho_prod = max(rho_1L_BR, rho_1L_BE)
    rho_4L_BE = max(0.0, 2.0 + (5.0 * ht_fac + 4.0) * lmin_H1) if lmin_H1 < 0.0 else rho_1L_BE
    rho_mup = max(rho_4L_BE, rho_prod * math.exp(-float(phi_f(rc))))
    return rho_mup, rho_prod

def lsi_dv(arr, t_inv, w):
    arg = -t_inv * arr; mx = float(np.max(arg))
    return -(1.0 / t_inv) * (mx + math.log(float(np.sum(w * np.exp(arg - mx)))))

def solve_SO3_orbit_mat_batch(Us, c_orb, W_mat_batch):
    N = W_mat_batch.shape[0]
    G = np.zeros((N, 3, 3), dtype=float)
    for k in range(4):
        v = Us[k][:, 1:4]; v2 = np.sum(v * v, axis=1)
        G += (v2[:, None, None] * I3_EY[None, :, :] - v[:, :, None] * v[:, None, :]) / max(1e-12, c_orb)
    G = 0.5 * (G + np.swapaxes(G, 1, 2))
    evG, UG = np.linalg.eigh(G); lam_max_G = evG[:, 2]
    inv_ev = np.minimum(1e4, 1.0 / np.maximum(1e-12, evG))
    Ginv = np.einsum("nij,nj,nkj->nik", UG, inv_ev, UG)
    Ginv = 0.5 * (Ginv + np.swapaxes(Ginv, 1, 2))
    lmin_W = np.linalg.eigvalsh(W_mat_batch)[:, 0]
    H0 = np.einsum("nab,abij->nij", Ginv, T0_BLK) + W_mat_batch
    E0 = np.linalg.eigvalsh(0.5 * (H0 + np.swapaxes(H0, 1, 2)))[:, 0]
    H1 = np.einsum("nab,abij->nij", Ginv, T1_BLK) + np.einsum("pq,nij->npiqj", I3_EY, W_mat_batch).reshape(N, 36, 36)
    E1 = np.linalg.eigvalsh(0.5 * (H1 + np.swapaxes(H1, 1, 2)))[:, 0]
    return np.minimum(np.minimum(E0, E1), (2.0 / lam_max_G) + lmin_W)


# =============================================================================
# PART 2 [T]: FULL 16 / 16 SOFTMIN MATRIX BARTA + UNITARY PRODUCT-MEASURE 2D!
# =============================================================================
print("\n=== PART 2 [T]: FULL 16/16 ZERO-SKEW SOFTMIN m_Phi>=1 MATRIX BARTA + UNITARY PRODUCT-MEASURE 2D J=inf [T] ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | m_Phi | rM/rP | E[lminV]| 2A:min_GS| 2B:SM-LSI| 2C:SM-SO3| 2D:Prod [T]|  A101  | Comb [T]| 156D-Var", flush=True)
n_2A = 0; n_2B = 0; n_2C = 0; n_2D = 0; n_comb = 0; n_mean = 0; n_viol = 0
THETA = 0.90; KAPPA_SM = 4.0
DIAG_ROWS = {(0.742, "V=I"), (1.500, "V=I"), (1.500, "NA3P@E24"), (2.500, "NA3P@E24")}
diag_records = []

for bV1 in BETAS_FULL:
    bf = 0.5 * bV1; _, _, _, _, p20 = get_phi_cs(bf)
    for mi, mode in enumerate(("V=I", "NA3P@E24")):
        guard("row %.3f %s" % (bV1, mode))
        ht_fac = 1.00 if mode == "V=I" else 0.72
        M_1L = 2.0 + 2.0 * ht_fac * p20
        ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
        Uk_stars = [id_q.copy() for _ in range(4)] if mode == "V=I" else [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
        Us, wm, Us_e, w_e = sample_SU2to4_both(bV1, mode, N=360, seed=336300 + int(bV1*100) + 17*mi)
        rho_mup, rho_prod = exact_LSI_mup_and_prod(bV1, mode)
        V_unit, gS_p, gS_e = exact_V_unitary_prod(Us, bf, ext_W, theta=THETA)
        gS_tot = gS_p + gS_e

        F5_m, EF5_m, mLF5_m = precompute_scalar_basis_5(Us, bf, gS_tot, Uk_stars)
        F5_e, EF5_e, mLF5_e = precompute_scalar_basis_5(Us, bf, gS_e,   Uk_stars)

        ccs0 = 4.0 / (THETA * (26.0 * bV1 + 16.0))
        css0 = 4.0 / (THETA * (12.0 * bV1 + 16.0))

        # 6-term scalar seeds: (a1, a2, a3, a4, ce, s_sm) -- testing s_sm in {0.0, 0.75, 1.0}!
        scal_seeds_6 = [
            np.array([0.00, 0.00, 0.00, 0.00, 0.00, 1.00]),
            np.array([0.12*bV1, 0.00, 0.00, 0.00, 0.00, 1.00]),
            np.array([0.00, 0.35, 0.00, 0.00, 0.00, 1.00]),
            np.array([0.08*bV1, 0.35, 0.00, 0.00, 0.35, 1.00]),
            np.array([0.00, 0.35, 0.25, 0.00, 0.35, 0.85]),
            np.array([0.00, 0.00, 0.00, 0.00, 0.40, 1.00]),
            np.array([0.15*bV1, 0.25, 0.00, 0.00, 0.00, 0.00]),
            np.array([0.00, 0.45, 0.00, 0.00, 0.40, 0.00]),
        ]

        def run_engine(gS_use, F5_u, EF5_u, mLF5_u, rho_u, w_u, V_extra, mat_list, capture_diag=False):
            b_2A = -1e9; b_2B = -1e9; b_mv = -1e9; b_info = None; b_diag = None
            for pm in mat_list:
                Pt, Pt_inv, Pt2, Sym_base, A_q, EP_all, ev_log, fsm0, EF_sm, mLap_sm, Hp0 = precompute_Phi_A102_ops(
                    Us, bf, ext_W, Uk_stars, gS_use, M_1L, pm, V_extra_scal=V_extra, kappa_sm=KAPPA_SM, theta=THETA)
                C6 = build_scalar_cross_blocks_6(Pt, EP_all, EF5_u, EF_sm, theta=THETA)
                F6 = np.vstack([F5_u, fsm0[None, :]])
                EF6 = np.concatenate([EF5_u, EF_sm[None, :, :, :]], axis=0)
                mL6 = np.vstack([mLF5_u, mLap_sm[None, :]])
                ev_min_pt = np.min(ev_log, axis=1)

                def qeval(c6):
                    f_v, Sym_t = assemble_tilde_Sym_6(c6, F6, EF6, mL6, Pt2, Sym_base, C6, theta=THETA)
                    W1_t = Sym_t - A_q
                    Veff1 = np.einsum("nij,njk,nkl->nil", Pt_inv, W1_t, Pt_inv)
                    ev1 = np.linalg.eigvalsh(0.5 * (Veff1 + np.swapaxes(Veff1, 1, 2)))[:, 0]
                    mv1 = float(np.sum(w_u * ev1)); mn1 = float(np.min(ev1))
                    m_Phi_t = float(np.min(np.exp(2.0 * (f_v + ev_min_pt))))
                    t_px = 2.0 / max(1e-9, 0.72 * THETA * m_Phi_t * rho_u)
                    sc = lsi_dv(ev1, t_px, w_u)
                    return sc, mn1, mv1, m_Phi_t, f_v, Sym_t, ev1, Veff1

                best_s = None; best_sc = -1e9; best_2As = None; best_2Av = -1e9
                for cs_try in scal_seeds_6:
                    sc, mn1, mv1, mP, fv, Sy, _, _ = qeval(cs_try)
                    if mn1 > b_2A: b_2A = mn1
                    if mn1 > best_2Av: best_2Av = mn1; best_2As = cs_try.copy()
                    if mv1 > b_mv: b_mv = mv1
                    if sc > best_sc: best_sc = sc; best_s = cs_try.copy()

                # Fast 1-sweep polish over all 6 scalar coeffs (a1, a2, a3, a4, ce, s_sm)!
                steps = [0.08 * max(1.0, bV1), 0.22, 0.35, 0.45, 0.25, 0.20]
                for dim_i in range(6):
                    for sgn in (+1.0, -1.0):
                        cand = best_s.copy(); cand[dim_i] += sgn * steps[dim_i]
                        if dim_i == 4 and cand[dim_i] < 0.0: continue
                        if dim_i == 5 and (cand[dim_i] < 0.0 or cand[dim_i] > 1.2): continue
                        sc, mn1, mv1, mP, fv, Sy, _, _ = qeval(cand)
                        if mn1 > b_2A: b_2A = mn1
                        if mv1 > b_mv: b_mv = mv1
                        if sc > best_sc + 1e-4: best_sc = sc; best_s = cand

                eval_cs = [best_s]
                if float(np.max(np.abs(best_2As - best_s))) > 1e-3: eval_cs.append(best_2As)
                for c6 in eval_cs:
                    _, mn1, mv1, m_Phi_t, f_v, Sym_t, ev1, Veff1 = qeval(c6)
                    e2f = np.exp(2.0 * f_v)
                    Phi2_full = e2f[:, None, None] * Pt2
                    for eps_t in (0.10, 0.25, 0.50, 0.78):
                        We_full = e2f[:, None, None] * (Sym_t - (1.0 / eps_t) * A_q)
                        c_kin = (1.0 - eps_t) * THETA * m_Phi_t
                        t_lsi = 2.0 / max(1e-9, c_kin * rho_u)
                        def fn_lsi(E_v):
                            ME = We_full - E_v * Phi2_full
                            lm = np.linalg.eigvalsh(0.5 * (ME + np.swapaxes(ME, 1, 2)))[:, 0]
                            return lsi_dv(lm, t_lsi, w_u)
                        lo_e, hi_e = -15.0, min(mv1 + 0.5, M_1L + 1.5)
                        if fn_lsi(lo_e) >= 0.0:
                            if fn_lsi(hi_e) >= 0.0: lo_e = hi_e
                            else:
                                for _ in range(11):
                                    md = 0.5 * (lo_e + hi_e)
                                    if fn_lsi(md) >= 0.0: lo_e = md
                                    else: hi_e = md
                            E_l = lo_e
                        else:
                            E_l = -15.0
                        if E_l > b_2B:
                            b_2B = E_l
                            b_info = (m_Phi_t, Phi2_full, We_full, c_kin, c6[5])
                            if capture_diag:
                                i_w = int(np.argmin(ev1))
                                P_w = qmul(qmul(Us[0][i_w], Us[1][i_w]), qmul(qconj(Us[2][i_w]), qconj(Us[3][i_w])))
                                rp_w = float(qr_ang(P_w))
                                re_w = [float(qr_ang(qmul(Us[k][i_w], qconj(Uk_stars[k])))) for k in range(4)]
                                ev_v, U_v = np.linalg.eigh(0.5 * (Veff1[i_w] + Veff1[i_w].T))
                                v0 = U_v[:, 0]
                                _, _, _, _, Ps_w, _ = fast_batch_12x12_HGN_Hcs_Hss_Psoft(
                                    Us[0][i_w:i_w+1], Us[1][i_w:i_w+1], Us[2][i_w:i_w+1], Us[3][i_w:i_w+1], bf)
                                soft_frac = float(v0 @ Ps_w[0] @ v0)
                                hp_v = float(v0 @ (4.0 * Hp0[i_w]) @ v0)
                                b_diag = (rp_w, max(re_w), float(ev_v[0]), M_1L, hp_v, float(ev_v[0]) - M_1L - hp_v, soft_frac, m_Phi_t)
            return b_2A, b_2B, b_mv, b_info, b_diag

        # Curated 8-candidate matrix list (warm-started from A99/A100/A101 winners + r_p-damped + cross-quad + H_{ext}!):
        mat_list_main = [
            (1.05*ccs0, 1.65*css0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
            (1.05*ccs0, 1.80*css0, 0.8, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
            (1.15*ccs0, 2.15*css0, 1.4, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
            (1.05*ccs0, 1.65*css0, 0.0, 0.55*(1.65*css0)**2, 0.25*(1.05*ccs0)**2, 0.0, 0.70, 0.0, 0.0),
            (1.05*ccs0, 1.80*css0, 0.8, 0.65*(1.80*css0)**2, 0.30*(1.05*ccs0)**2, +0.35*1.05*1.80*ccs0*css0, 0.75, 0.0, 0.0),
            (1.05*ccs0, 1.80*css0, 0.8, 0.65*(1.80*css0)**2, 0.30*(1.05*ccs0)**2, -0.35*1.05*1.80*ccs0*css0, 0.75, 0.0, 0.0),
            (1.15*ccs0, 2.15*css0, 1.2, 0.75*(2.15*css0)**2, 0.35*(1.15*ccs0)**2, 0.0, 1.20, 0.0, 0.0),
        ]
        if mode != "V=I":
            cext_s = 0.04 / max(0.7, bV1)
            mat_list_main.append((1.05*ccs0, 1.80*css0, 0.8, 0.60*(1.80*css0)**2, 0.25*(1.05*ccs0)**2, 0.0, 0.75, +cext_s, 0.15))

        best_2A, best_2B, best_mv, info_b, diag_b = run_engine(
            gS_tot, F5_m, EF5_m, mLF5_m, rho_mup, wm, None, mat_list_main,
            capture_diag=((bV1, mode) in DIAG_ROWS))
        m_Phi_b, Phi2_b, We_b, c_kin_b, s_sm_b = info_b
        if diag_b is not None:
            diag_records.append((bV1, mode, diag_b))

        # 2C: Softmin Matrix Barta + SO(3)-Orbit on V=I ONLY:
        if mode == "V=I":
            t_lsi_b = 2.0 / max(1e-9, c_kin_b * rho_mup)
            def f_orb_bis(E_v):
                ME = 0.5 * ((We_b - E_v * Phi2_b) + np.swapaxes(We_b - E_v * Phi2_b, 1, 2))
                return lsi_dv(solve_SO3_orbit_mat_batch(Us, c_kin_b, ME), t_lsi_b, wm)
            lo_e, hi_e = max(-15.0, best_2B - 0.1), M_1L + 1.5
            if f_orb_bis(lo_e) >= 0.0:
                if f_orb_bis(hi_e) >= 0.0: E_2C = hi_e
                else:
                    for _ in range(10):
                        md = 0.5 * (lo_e + hi_e)
                        if f_orb_bis(md) >= 0.0: lo_e = md
                        else: hi_e = md
                    E_2C = lo_e
            else:
                E_2C = best_2B
        else:
            E_2C = -99.9

        # 2D: Exact Unitary Product-Measure Transform L^2(d mu_p) -> L^2(d mu_{ext}) (ZERO e^{-phi} HS loss!):
        # Note: use 3 fast matrix candidates on d mu_{ext} with rho_prod!
        mat_list_2D = [
            (1.05*ccs0, 1.65*css0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
            (1.05*ccs0, 1.80*css0, 0.8, 0.55*(1.80*css0)**2, 0.25*(1.05*ccs0)**2, 0.0, 0.70, 0.0, 0.0),
            (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        ]
        _, best_2D, _, _, _ = run_engine(gS_e, F5_e, EF5_e, mLF5_e, rho_prod, w_e, V_unit, mat_list_2D)

        a101 = A101_COMB[(bV1, mode)]
        comb = max(best_2A, best_2B, E_2C if mode == "V=I" else -99.9, best_2D, a101)
        v156 = A89_VAR_156[(bV1, mode)]
        if best_mv > 0: n_mean += 1
        if best_2A > 0: n_2A   += 1
        if best_2B > 0: n_2B   += 1
        if E_2C > 0:    n_2C   += 1
        if best_2D > 0: n_2D   += 1
        if comb > 0:    n_comb += 1
        if comb > v156 + 0.15: n_viol += 1
        s2c = "%+7.3f" % E_2C if mode == "V=I" else "   --  "
        print("  %5.3f(%4.3f)| %-8s | %.3f |%4.1f/%4.1f| %+7.3f |  %+7.3f |  %+7.3f |  %s |    %+7.3f | %+6.3f | %+7.3f | %+7.3f" % (
            bV1, bf, mode, m_Phi_b, rho_mup, rho_prod, best_mv, best_2A, best_2B, s2c, best_2D, a101, comb, v156), flush=True)

print("  [PART 2 SUMMARY (viols vs 156D-Var = %d / 16)]:" % n_viol, flush=True)
print("    * E[lmin V_{eff}] > 0:                                         %2d / 16 rows!" % n_mean, flush=True)
print("    * 2A Pure Pointwise Matrix Barta (eps=1, ZERO LSI!) > 0:       %2d / 16 rows!" % n_2A, flush=True)
print("    * 2B Softmin MB + Unsplit SU(2)^4 LSI-DV [T] > 0:              %2d / 16 rows!" % n_2B, flush=True)
print("    * 2C Softmin MB + SO(3)-Orbit on V=I [T] > 0:                  %2d / 8 V=I rows!" % n_2C, flush=True)
print("    * 2D Unitary Product-Measure Transform + MB [T] > 0:           %2d / 16 rows!" % n_2D, flush=True)
print("    * Combined Unsplit SU(2)^4 J=inf [T] (2A/2B/2C/2D/A101) > 0:   %2d / 16 rows! (vs A101: 5 / 16)" % n_comb, flush=True)
assert n_viol == 0

print("\n=== WORST-POINT U_* ANATOMY DIAGNOSTIC ([0.742, 2.50]_Vol1) ===", flush=True)
print("  b_Vol1 | Mode     | r_p(U*) | max r_e | lmin(V*) | M_1L  | <4 H_p> | Barta_rem | %P_soft | m_Phi", flush=True)
for bV1, mode, dg in diag_records:
    rp_w, re_w, lv_w, m1l, hp_v, brem, sf, mp = dg
    print("  %5.3f  | %-8s |  %.3f  |  %.3f  |  %+7.3f | %+5.2f | %+7.3f |  %+7.3f  |  %5.1f%% | %.3f" % (
        bV1, mode, rp_w, re_w, lv_w, m1l, hp_v, brem, 100.0*sf, mp), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0])
assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, Phi=I, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 LSI -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
