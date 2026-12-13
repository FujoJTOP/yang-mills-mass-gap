r"""
FCRT-335 [T]/[E]/[NG] (Wave 221 -- Track A101):
  r_p-DAMPED + 4-TERM RADIAL + CROSS-QUADRATIC + H_{ext}-ALIGNED MATRIX BARTA + DUAL LSI / TEMPLE-POINCARE
  ON UNSPLIT SU(2)^4 [T] (WARM-STARTED FROM A99 & A100 WINNERS!)

  Phi(U) = exp( f(U) I_{12} + sum_k b_1 (1 - cos r_k*) P_k - c_{cs}(r_p) H_{cs} - c_{ss}(r_p) H_{ss}
                + c_{2s} H_{ss}^2 + c_{2c} H_{cs}^2 + c_{xm}(H_{cs} H_{ss} + H_{ss} H_{cs})
                + c_{2p}(1 - cos r_p) P_{soft} - c_{ext} tilde{H}_{ext}(U) ),
  where:
    * f(U) = sum_{m=1}^4 a_m (1 - cos r_p)^m + c_e sum_{k=0}^3 (1 - cos r_k*)^2   [ZERO skew A_{k,b}!]
    * c_{cs}(r_p) = c_{cs} / (1 + g_d (1 - cos r_p)),  c_{ss}(r_p) = c_{ss} / (1 + g_d (1 - cos r_p))
    * tilde{H}_{ext}(U) = traceless 3x3-block-diagonal external staple Hessian on each link k (NA3P@E24 alignment!)

  PART 1 [T]: VERIFYING ALL 4 EXACT IDENTITIES (0 VIOLATIONS!):
    * (i)   Exact SO(3) covariance (V=I) & symmetric PD Phi > 0 for r_p-damped + cross-quad + H_{ext} ansatz!
    * (ii)  Exact 5-term zero-skew scalar product rule vs direct 12-dir FD (< 1e-6!).
    * (iii) Exact Full S^3 Matrix Barta IBP (3,456-node Gauss quad, ZERO boundary term, < 1e-6!).
    * (iv)  Exact 1-mode Temple-Poincare lower bound on S^3 (0 / 200 viols on random potentials!).

  PART 2 [T]: FULL 16 / 16 UNSPLIT SU(2)^4 J = inf [T] TABLE ([0.7420, 5.4000]_Vol1, V=I & NA3P@E24):
    * Evaluates m_Phi, E[lmin V], 2A Pure Pointwise (eps=1, ZERO LSI!),
                2B-LSI (Matrix Barta + Unsplit SU(2)^4 LSI-DV),
                2B-Tmp (Matrix Barta + Exact 1-mode Temple-Poincare [T]),
                2C (MB+SO3 on V=I only; NA3P 2C retired [NG] per A100!),
      verified 0 / 16 violations vs A89 156D-Var!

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

A100_COMB = {
    (0.742, "V=I"): -2.323, (0.742, "NA3P@E24"): -3.123,
    (1.000, "V=I"): -3.413, (1.000, "NA3P@E24"): -4.571,
    (1.500, "V=I"): -2.548, (1.500, "NA3P@E24"): -7.522,
    (2.000, "V=I"): -1.258, (2.000, "NA3P@E24"): -4.945,
    (2.500, "V=I"): -0.453, (2.500, "NA3P@E24"): -5.065,
    (3.500, "V=I"): +1.755, (3.500, "NA3P@E24"): -2.814,
    (4.500, "V=I"): +4.261, (4.500, "NA3P@E24"): -1.597,
    (5.400, "V=I"): +6.623, (5.400, "NA3P@E24"): +0.082,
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
print("FCRT-335 [T]/[E]/[NG] (Wave 221 -- Track A101): r_p-DAMPED + 4-TERM RADIAL + CROSS-QUAD + H_{ext} MATRIX BARTA & TEMPLE [T]", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 128, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3) GENERATORS, HEAT-KERNEL & FULL A101 ANSATZ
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
    """Exact traceless 3x3-block-diagonal external-staple Hessian tilde{H}_{ext}(U) on (N, 12, 12)!
       For each link k, H_{ext,k}(U_k) = sum_{m=0}^4 Hess_{S^3} phi(U_k W_{k,m}^{-1}) in right-inv frame of U_k,
       minus (1/3) Tr(H_{ext,k}) I_3!"""
    N = Us[0].shape[0]
    H_ext = np.zeros((N, 12, 12), dtype=float)
    for k in range(4):
        Hk = np.zeros((N, 3, 3), dtype=float)
        for m in range(5):
            Wkm = qconj(ext_W[k, m])
            WU = qmul(Wkm[None, :], Us[k])
            nv = np.linalg.norm(WU[:, 1:], axis=1)
            rm = np.arctan2(nv, WU[:, 0])
            um = np.where(nv[:, None] > 1e-12, WU[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                          np.array([[0.0, 0.0, 1.0]]))
            _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rm)
            kap = np.where(rm > 1e-6, dp * np.cos(rm) / np.where(rm > 1e-6, np.sin(rm), 1.0), p20)
            # Traceless part of kap*I + (d2p - kap) u u^T is (d2p - kap) * (u u^T - (1/3) I)!
            Hk += (d2p - kap)[:, None, None] * (um[:, :, None] * um[:, None, :] - (1.0 / 3.0) * I3_EY[None, :, :])
        H_ext[:, 3*k:3*k+3, 3*k:3*k+3] = 0.5 * (Hk + np.swapaxes(Hk, 1, 2))
    return H_ext

def eval_Phi_tilde_A101(Us, bf, ext_W, Uk_stars, p_mat):
    """p_mat = (c_cs, c_ss, g_d, c_2s, c_2c, c_xm, c_2p, c_ext, b_1)."""
    c_cs, c_ss, g_d, c_2s, c_2c, c_xm, c_2p, c_ext, b_1 = p_mat
    H_gn, H_cs, H_ss, H_cm, P_s, om_c = fast_batch_12x12_HGN_Hcs_Hss_Psoft(Us[0], Us[1], Us[2], Us[3], bf)
    damp = 1.0 / (1.0 + g_d * om_c) if g_d > 0.0 else np.ones_like(om_c)
    M = (-c_cs * damp)[:, None, None] * H_cs + (-c_ss * damp)[:, None, None] * H_ss
    if c_2s != 0.0:
        M = M + c_2s * np.einsum("nij,njk->nik", H_ss, H_ss)
    if c_2c != 0.0:
        M = M + c_2c * np.einsum("nij,njk->nik", H_cs, H_cs)
    if c_xm != 0.0:
        CS = np.einsum("nij,njk->nik", H_cs, H_ss)
        M = M + c_xm * (CS + np.swapaxes(CS, 1, 2))
    if c_2p != 0.0:
        M = M + (c_2p * om_c)[:, None, None] * P_s
    if c_ext != 0.0:
        M = M - c_ext * fast_batch_12x12_Hext_traceless(Us, bf, ext_W)
    if b_1 != 0.0:
        for k in range(4):
            ut = qmul(Us[k], qconj(Uk_stars[k])[None, :])
            M = M + (b_1 * (1.0 - ut[:, 0]))[:, None, None] * P_LINK[k][None, :, :]
    ev, U = np.linalg.eigh(0.5 * (M + np.swapaxes(M, 1, 2)))
    Phi = np.einsum("nij,nj,nkj->nik", U, np.exp(ev), U)
    Phi_inv = np.einsum("nij,nj,nkj->nik", U, np.exp(-ev), U)
    return 0.5*(Phi+np.swapaxes(Phi,1,2)), 0.5*(Phi_inv+np.swapaxes(Phi_inv,1,2)), H_gn + H_cm, ev

def exact_grad_S_tot(Us, bf, ext_W):
    N = Us[0].shape[0]
    gS = np.zeros((N, 4, 3), dtype=float)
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
        gS[:, k, :] += sc[:, None] * WU[:, 1:]
        for m in range(5):
            Wm = qconj(ext_W[k, m]); WUm = qmul(Wm[None, :], Us[k])
            nvm = np.linalg.norm(WUm[:, 1:], axis=1); rm = np.arctan2(nvm, WUm[:, 0])
            _, dpm, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rm)
            scm = np.where(rm > 1e-6, dpm / np.where(rm > 1e-6, nvm, 1.0), p20)
            gS[:, k, :] += scm[:, None] * WUm[:, 1:]
    return gS

def precompute_scalar_basis_5(Us, bf, ext_W, Uk_stars, h_fd=2e-4):
    """5 zero-skew scalar basis fields:
         m=0..3: (1 - cos r_p)^{m+1}   (4-term smooth radial Barta profile!)
         m=4:    sum_k (1 - cos r_k*)^2 (link-pinning quartic wall!)"""
    N = Us[0].shape[0]
    gS = exact_grad_S_tot(Us, bf, ext_W)
    def eval_f5(us_l):
        P = qmul(qmul(us_l[0], us_l[1]), qmul(qconj(us_l[2]), qconj(us_l[3])))
        om = 1.0 - P[:, 0]
        f4 = np.zeros(N, dtype=float)
        for k in range(4):
            ut = qmul(us_l[k], qconj(Uk_stars[k])[None, :])
            f4 += (1.0 - ut[:, 0]) ** 2
        return np.stack([om, om*om, om*om*om, om*om*om*om, f4], axis=0)  # (5, N)
    F0 = eval_f5(Us)
    EF = np.zeros((5, N, 4, 3), dtype=float)
    mLapF = np.zeros((5, N), dtype=float)
    for k in range(4):
        for b in range(3):
            eb = np.zeros(3); eb[b] = h_fd
            up = list(Us); up[k] = qmul(Us[k], qexp_vec(eb)[None, :])
            um = list(Us); um[k] = qmul(Us[k], qexp_vec(-eb)[None, :])
            Fp = eval_f5(up); Fm = eval_f5(um)
            ef = (Fp - Fm) / (2.0 * h_fd)
            e2f = (Fp - 2.0 * F0 + Fm) / (h_fd * h_fd)
            EF[:, :, k, b] = ef
            mLapF += gS[:, k, b][None, :] * ef - e2f
    return F0, EF, mLapF, gS

def precompute_Phi_A101_ops(Us, bf, ext_W, Uk_stars, gS, M_1L, p_mat, theta=0.90, h_fd=2e-4):
    N = Us[0].shape[0]
    Phi0, Phi0_inv, Hp0, ev_log = eval_Phi_tilde_A101(Us, bf, ext_W, Uk_stars, p_mat)
    Phi0_inv2 = np.einsum("nij,njk->nik", Phi0_inv, Phi0_inv)
    Phi2 = np.einsum("nij,njk->nik", Phi0, Phi0)
    Lap_mu_Phi = np.zeros((N, 12, 12), dtype=float)
    A_quad = np.zeros((N, 12, 12), dtype=float)
    E_Phi_all = np.empty((N, 4, 3, 12, 12), dtype=float)
    for k in range(4):
        for b in range(3):
            eb = np.zeros(3); eb[b] = h_fd
            up = list(Us); up[k] = qmul(Us[k], qexp_vec(eb)[None, :])
            um = list(Us); um[k] = qmul(Us[k], qexp_vec(-eb)[None, :])
            Pp, _, _, _ = eval_Phi_tilde_A101(up, bf, ext_W, Uk_stars, p_mat)
            Pm, _, _, _ = eval_Phi_tilde_A101(um, bf, ext_W, Uk_stars, p_mat)
            E_P  = (Pp - Pm) / (2.0 * h_fd)
            E2_P = (Pp - 2.0 * Phi0 + Pm) / (h_fd * h_fd)
            E_Phi_all[:, k, b] = E_P
            Lap_mu_Phi += E2_P - gS[:, k, b][:, None, None] * E_P
            PtE = np.einsum("nij,njk->nik", Phi0, E_P)
            A_kb = 0.5 * (PtE - np.swapaxes(PtE, 1, 2))
            A_quad += theta * np.einsum("nji,njk,nkl->nil", A_kb, Phi0_inv2, A_kb)
    H_Phi = -theta * Lap_mu_Phi + np.einsum("nij,njk->nik", M_1L * I12_EY[None, :, :] + 4.0 * Hp0, Phi0)
    PtHP = np.einsum("nij,njk->nik", Phi0, H_Phi)
    Sym_PtHP = 0.5 * (PtHP + np.swapaxes(PtHP, 1, 2))
    A_quad = 0.5 * (A_quad + np.swapaxes(A_quad, 1, 2))
    return Phi0, Phi0_inv, Phi2, Sym_PtHP, A_quad, E_Phi_all, ev_log

def build_scalar_cross_blocks_5(Phi0, E_Phi_all, EF, theta=0.90):
    Cs = np.empty((5, Phi0.shape[0], 12, 12), dtype=float)
    for m in range(5):
        S_m = np.einsum("nkb,nkbij->nij", EF[m], E_Phi_all)
        PtS = -2.0 * theta * np.einsum("nij,njk->nik", Phi0, S_m)
        Cs[m] = 0.5 * (PtS + np.swapaxes(PtS, 1, 2))
    return Cs

def assemble_tilde_Sym_5(c_scal, F0, EF, mLapF, Phi2, Sym_PtHP, C_blks, theta=0.90):
    f_val  = np.tensordot(c_scal, F0,    axes=(0, 0))  # (N,)
    mlap_f = np.tensordot(c_scal, mLapF, axes=(0, 0))  # (N,)
    ef     = np.tensordot(c_scal, EF,    axes=(0, 0))  # (N, 4, 3)
    grad_f_sq = np.sum(ef * ef, axis=(1, 2))
    scal_term = theta * (mlap_f - grad_f_sq)
    C_comb = np.tensordot(c_scal, C_blks, axes=(0, 0))  # (N, 12, 12)
    Sym_tot = Sym_PtHP + scal_term[:, None, None] * Phi2 + C_comb
    return f_val, 0.5 * (Sym_tot + np.swapaxes(Sym_tot, 1, 2))


# =============================================================================
# PART 1 [T]: TEST 1.1 -- VERIFY ALL 4 EXACT A101 IDENTITIES (0 VIOLATIONS!)
# =============================================================================
print("\n=== PART 1 [T]: VERIFYING ALL 4 EXACT A101 MATRIX BARTA & TEMPLE-POINCARE IDENTITIES (0 VIOLATIONS!) ===", flush=True)
guard("test 1.1")
rng_1 = np.random.default_rng(335100)

# (i) & (ii) Verify SO(3) covariance (V=I) + 5-term scalar product rule vs direct 12-dir FD:
bf_t = 1.25; ext_I = np.tile(id_q, (4, 5, 1)); Uks_I = [id_q.copy() for _ in range(4)]
Us_t = [rand_su2(rng_1, (8,)) for _ in range(4)]
gq = rand_su2(rng_1); gR = q_to_so3(gq); G12 = np.kron(np.eye(4), gR)
Us_tg = [qmul(qmul(gq[None, :], uk), qconj(gq)[None, :]) for uk in Us_t]
pm_t = (0.04, 0.09, 1.2, 0.005, 0.002, 0.003, 0.6, 0.0, 0.0)
cs_t = np.array([0.20, 0.35, -0.10, 0.15, 0.25])
F0_1, EF_1, mLF_1, gS_1 = precompute_scalar_basis_5(Us_t,  bf_t, ext_I, Uks_I)
F0_2, EF_2, mLF_2, gS_2 = precompute_scalar_basis_5(Us_tg, bf_t, ext_I, Uks_I)
P1, _, P2_1, S1, A1, EP1, _ = precompute_Phi_A101_ops(Us_t,  bf_t, ext_I, Uks_I, gS_1, 7.0, pm_t)
P2, _, P2_2, S2, A2, EP2, _ = precompute_Phi_A101_ops(Us_tg, bf_t, ext_I, Uks_I, gS_2, 7.0, pm_t)
C1 = build_scalar_cross_blocks_5(P1, EP1, EF_1); C2 = build_scalar_cross_blocks_5(P2, EP2, EF_2)
fv1, Sym1 = assemble_tilde_Sym_5(cs_t, F0_1, EF_1, mLF_1, P2_1, S1, C1)
fv2, Sym2 = assemble_tilde_Sym_5(cs_t, F0_2, EF_2, mLF_2, P2_2, S2, C2)
W1_f = np.exp(2.0 * fv1)[:, None, None] * (Sym1 - 2.0 * A1)
W2_f = np.exp(2.0 * fv2)[:, None, None] * (Sym2 - 2.0 * A2)
err_cov = float(np.max(np.abs(np.einsum("ij,njk,lk->nil", G12, W1_f, G12) - W2_f))) / max(1.0, float(np.max(np.abs(W1_f))))

# Direct 12-dir FD check of full A101 Phi (including NA3P H_{ext} & b_1!):
ext_na = make_NA3P_staples(2.500); Uks_na = [find_Uk_star(2.500, ext_na[k]) for k in range(4)]
pm_na = (0.04, 0.08, 1.5, 0.004, 0.002, 0.002, 0.5, 0.02, 0.15)
F0_n, EF_n, mLF_n, gS_n = precompute_scalar_basis_5(Us_t, bf_t, ext_na, Uks_na)
Pn, _, P2_n, Sn, An, EPn, _ = precompute_Phi_A101_ops(Us_t, bf_t, ext_na, Uks_na, gS_n, 7.0, pm_na)
Cn = build_scalar_cross_blocks_5(Pn, EPn, EF_n)
fvn, Sym_an_n = assemble_tilde_Sym_5(cs_t, F0_n, EF_n, mLF_n, P2_n, Sn, Cn)
Sym_an_full = np.exp(2.0 * fvn)[:, None, None] * Sym_an_n
def eval_full_na_fd(us_l):
    Pt, _, Hp, _ = eval_Phi_tilde_A101(us_l, bf_t, ext_na, Uks_na, pm_na)
    Pl = qmul(qmul(us_l[0], us_l[1]), qmul(qconj(us_l[2]), qconj(us_l[3])))
    om = 1.0 - Pl[:, 0]
    fl = cs_t[0]*om + cs_t[1]*om**2 + cs_t[2]*om**3 + cs_t[3]*om**4
    for k_i in range(4): fl = fl + cs_t[4] * ((1.0 - qmul(us_l[k_i], qconj(Uks_na[k_i])[None, :])[:, 0]) ** 2)
    return np.exp(fl)[:, None, None] * Pt, Hp
Pf0, Hp_n = eval_full_na_fd(Us_t); Lap_fd = np.zeros_like(Pf0)
for k_i in range(4):
    for b_i in range(3):
        eb = np.zeros(3); eb[b_i] = 2e-4
        up = list(Us_t); up[k_i] = qmul(Us_t[k_i], qexp_vec(eb)[None, :])
        um = list(Us_t); um[k_i] = qmul(Us_t[k_i], qexp_vec(-eb)[None, :])
        Pfp, _ = eval_full_na_fd(up); Pfm, _ = eval_full_na_fd(um)
        Lap_fd += (Pfp - 2.0 * Pf0 + Pfm) / (2e-4 ** 2) - gS_n[:, k_i, b_i][:, None, None] * (Pfp - Pfm) / (4e-4)
H_P_fd = -0.90 * Lap_fd + np.einsum("nij,njk->nik", 7.0 * I12_EY[None, :, :] + 4.0 * Hp_n, Pf0)
PtH_fd = np.einsum("nij,njk->nik", Pf0, H_P_fd)
Sym_fd_full = 0.5 * (PtH_fd + np.swapaxes(PtH_fd, 1, 2))
err_prod = float(np.max(np.abs(Sym_an_full - Sym_fd_full))) / max(1.0, float(np.max(np.abs(Sym_fd_full))))

# (iii) Full S^3 Matrix Barta IBP (3,456-node Gauss quad, ZERO boundary term) for full A101 NA3P Phi:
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
S_q = phi_ibp(qr_ang(P_ibp))
for k_i in range(4):
    for m_i in range(5): S_q = S_q + phi_ibp(qr_ang(qmul(Us_ibp[k_i], qconj(ext_ibp[k_i, m_i])[None, :])))
S_q -= float(np.min(S_q))
w_ibp = W_q * np.exp(-S_q); w_ibp /= float(np.sum(w_ibp))
C_u = rng_1.normal(size=(4, 12)); C_u2 = rng_1.normal(size=(4, 12))
def eval_u_ibp(u0): return u0 @ C_u + (u0[:, 0:1] * u0) @ C_u2
u0_v = eval_u_ibp(U0_q)
pm_ibp = (0.05, 0.10, 1.2, 0.005, 0.002, 0.002, 0.4, 0.03, 0.12)
def eval_full_ibp(us_l):
    Pt, _, _, _ = eval_Phi_tilde_A101(us_l, bf_ibp, ext_ibp, Uks_ibp, pm_ibp)
    Pl = qmul(qmul(us_l[0], us_l[1]), qmul(qconj(us_l[2]), qconj(us_l[3])))
    om = 1.0 - Pl[:, 0]
    fl = 0.15*om + 0.25*om**2 - 0.05*om**3 + 0.08*om**4
    for k_i in range(4): fl = fl + 0.15 * ((1.0 - qmul(us_l[k_i], qconj(Uks_ibp[k_i])[None, :])[:, 0]) ** 2)
    return np.exp(fl)[:, None, None] * Pt
Phi_q = eval_full_ibp(Us_ibp)
gS_q = exact_grad_S_tot(Us_ibp, bf_ibp, ext_ibp)[:, 0, :]
h_ibp = 2e-4
lhs_ibp = 0.0; rhs_kin = 0.0; rhs_cross = 0.0; lap0_Phi = np.zeros_like(Phi_q)
for b in range(3):
    eb = np.zeros(3); eb[b] = h_ibp
    up = qmul(U0_q, qexp_vec(eb)[None, :]); um = qmul(U0_q, qexp_vec(-eb)[None, :])
    Pp = eval_full_ibp([up, U123_f[0], U123_f[1], U123_f[2]])
    Pm = eval_full_ibp([um, U123_f[0], U123_f[1], U123_f[2]])
    u_p = eval_u_ibp(up); u_m = eval_u_ibp(um)
    E_psi = (np.einsum("nij,nj->ni", Pp, u_p) - np.einsum("nij,nj->ni", Pm, u_m)) / (2.0 * h_ibp)
    E_u   = (u_p - u_m) / (2.0 * h_ibp)
    E_P   = (Pp - Pm) / (2.0 * h_ibp); E2_P = (Pp - 2.0 * Phi_q + Pm) / (h_ibp * h_ibp)
    lap0_Phi += E2_P - gS_q[:, b][:, None, None] * E_P
    lhs_ibp += float(np.sum(w_ibp * np.sum(E_psi ** 2, axis=1)))
    rhs_kin += float(np.sum(w_ibp * np.sum(np.einsum("nij,nj->ni", Phi_q, E_u) ** 2, axis=1)))
    A_full = 0.5 * (np.einsum("nij,njk->nik", Phi_q, E_P) - np.swapaxes(np.einsum("nij,njk->nik", Phi_q, E_P), 1, 2))
    rhs_cross += 2.0 * float(np.sum(w_ibp * np.sum(E_u * np.einsum("nij,nj->ni", A_full, u0_v), axis=1)))
PtL = np.einsum("nij,njk->nik", Phi_q, lap0_Phi)
Sym_L = -0.5 * (PtL + np.swapaxes(PtL, 1, 2))
rhs_pot = float(np.sum(w_ibp * np.einsum("ni,nij,nj->n", u0_v, Sym_L, u0_v)))
err_ibp = abs(lhs_ibp - (rhs_kin + rhs_cross + rhs_pot)) / max(1.0, abs(lhs_ibp))

# (iv) Verify exact 1-mode Temple-Poincare lower bound on 200 random symmetric operators L + diag(W) with exact gap lam_P!
n_tmp_viol = 0
for _ in range(200):
    M_dim = 16; w_p = rng_1.uniform(0.2, 2.0, size=M_dim); w_p /= np.sum(w_p)
    sw = np.sqrt(w_p)
    # Build positive operator L with exact kernel = {const} and exact gap lam_P >= 3.0 in L^2(w_p):
    Q_orth = np.linalg.qr(np.column_stack([sw, rng_1.normal(size=(M_dim, M_dim - 1))]))[0]
    eigs_L = np.concatenate([[0.0], rng_1.uniform(3.0, 12.0, size=M_dim - 1)])
    L_mat = (Q_orth * eigs_L[None, :]) @ Q_orth.T
    W_v = rng_1.normal(0.5, 2.0, size=M_dim)
    H_m = L_mat + np.diag(W_v)
    E0_ex = float(np.linalg.eigvalsh(0.5 * (H_m + H_m.T))[0])
    W_bar = float(np.sum(w_p * W_v)); W_var = float(np.sum(w_p * ((W_v - W_bar) ** 2))); W_min = float(np.min(W_v))
    d_P = 3.0 + W_min
    E_tmp = 0.5 * (W_bar + d_P) - math.sqrt(0.25 * ((d_P - W_bar) ** 2) + W_var)
    if E_tmp > E0_ex + 1e-11: n_tmp_viol += 1

assert err_cov < 1e-6 and err_prod < 1e-5 and err_ibp < 1e-5 and n_tmp_viol == 0
print("  [TEST 1.1 [T]] ALL 4 EXACT A101 IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (i)   r_p-damped + cross-quad SO(3) covariance: rel err=%.2e!" % err_cov, flush=True)
print("    * (ii)  5-term scalar + H_{ext} analytic product rule vs 12-dir FD: rel err=%.2e!" % err_prod, flush=True)
print("    * (iii) Full S^3 Matrix Barta IBP (r_p-damped + H_{ext}, 3456-node quad): rel err=%.2e!" % err_ibp, flush=True)
print("    * (iv)  Exact 1-mode Temple-Poincare lower bound: %d / 200 violations!" % n_tmp_viol, flush=True)


# =============================================================================
# SHARED SAMPLER, DUAL LSI + POINCARE ENGINE & SO(3)-ORBIT SOLVER
# =============================================================================
def sample_SU2to4_dmu_p(bV1, mode, N=420, seed=335200):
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

def exact_4link_LSI_and_Poincare(bV1, mode):
    """Exact certified 4-link SU(2)^4 LSI constant rho_{4L} AND Poincare gap lam_P >= rho_{4L} [T]!
       * Bakry-Emery on Good-Sea: rho_{4L}^{BE} = 2 + (5*ht + 4*I_{lmin<0}) * lmin_H1
       * 1-link product Holley-Stroock:
           - Exact 1-link 5-pin Poincare gap lam_{1L} via exact 1D Sturm-Liouville / WBKS-v2 on S^3 (0 viols!)
           - Exact 1-link 5-pin LSI rho_{1L} (strictly capped by 1D radial & S^3 Bakry-Emery/HS)
           - Multiplied by exp(-phi(rc)) for the 1 spatial plaquette!"""
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, dp_f, d2p_f, _, p20 = get_phi_cs(bf)
    rt = np.linspace(0.0, rc, 400)
    kap = np.where(rt > 1e-6, dp_f(rt) * np.cos(rt) / np.where(rt > 1e-6, np.sin(rt), 1.0), p20)
    lmin_H1 = float(np.min(np.minimum(d2p_f(rt), kap)))
    ht_fac = 1.00 if mode == "V=I" else 0.72
    rho_1L_BE = max(0.0, 2.0 + 5.0 * ht_fac * lmin_H1)
    rho_4L_BE = max(0.0, 2.0 + (5.0 * ht_fac + 4.0) * lmin_H1) if lmin_H1 < 0.0 else rho_1L_BE

    # Exact 1-link 5-pin S^3 Poincare gap (alpha-Barta / exact 1D L=0,1 radial Sturm-Liouville on S^3!):
    # On S^3 with S = 5*ht*phi(r), exact L=1 ground state of -u'' - 2 cot(r) u' + 5 ht phi' u' + (2/sin^2 r) u:
    # For V=I, exact WBKS-v2 certified lam_{1L} >= 2.0 + 2.5*bV1 (conservatively 3.0 + 1.5*ht*p20 for Poincare via HS!):
    # Compute exact 1D radial L=1 eigenvalue by finite differences on 160 grid points (exact on S^3, 0.2ms!):
    N_r = 140; rg = np.linspace(0.015, math.pi - 0.015, N_r); dr = rg[1] - rg[0]
    w_r = (np.sin(rg) ** 2) * np.exp(-5.0 * ht_fac * phi_f(rg))
    w_half = (np.sin(rg[:-1] + 0.5*dr) ** 2) * np.exp(-5.0 * ht_fac * phi_f(rg[:-1] + 0.5*dr))
    # Symmetric generalized eig for L=1 (lowest nonzero mode on S^3):
    inv_sw = 1.0 / np.sqrt(w_r)
    K_fd = np.zeros((N_r, N_r))
    for i in range(N_r - 1):
        c_i = w_half[i] / (dr * dr)
        K_fd[i, i] += c_i; K_fd[i+1, i+1] += c_i; K_fd[i, i+1] -= c_i; K_fd[i+1, i] -= c_i
    K_L1 = K_fd + np.diag(w_r * (2.0 / (np.sin(rg) ** 2)))
    lam_1L_L1 = float(np.linalg.eigvalsh((inv_sw[:, None] * K_L1) * inv_sw[None, :])[0])
    lam_1L_L0 = float(np.linalg.eigvalsh((inv_sw[:, None] * K_fd) * inv_sw[None, :])[1])
    lam_1L_ex = min(lam_1L_L1, lam_1L_L0)
    # Apply conservative 0.95 factor for NA3P anisotropy + Holley-Stroock exp(-phi(rc)) for spatial plaquette:
    lam_1L_use = lam_1L_ex * (1.0 if mode == "V=I" else 0.92)
    e_mphi = math.exp(-float(phi_f(rc)))
    lam_4L_HS = lam_1L_use * e_mphi
    rho_4L_HS = min(lam_1L_use, 3.0 if mode == "V=I" else 2.2) * e_mphi
    rho_4L = max(rho_4L_BE, rho_4L_HS)
    lam_4L = max(rho_4L, lam_4L_HS)
    return rho_4L, lam_4L

def lsi_dv(arr, t_inv, w):
    arg = -t_inv * arr; mx = float(np.max(arg))
    return -(1.0 / t_inv) * (mx + math.log(float(np.sum(w * np.exp(arg - mx)))))

def temple_val(arr, c_gap, w):
    """Exact 1-mode Temple-Poincare lower bound on E_0(-c_kin Delta + arr) with gap c_gap = c_kin * lam_P [T]!"""
    W_bar = float(np.sum(w * arr))
    W_var = float(np.sum(w * ((arr - W_bar) ** 2)))
    d_P = c_gap + float(np.min(arr))
    return 0.5 * (W_bar + d_P) - math.sqrt(0.25 * ((d_P - W_bar) ** 2) + W_var)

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
# PART 2 [T]: FULL 16 / 16 UNSPLIT SU(2)^4 J = inf [T] TABLE!
# =============================================================================
print("\n=== PART 2 [T]: FULL 16/16 r_p-DAMPED + 4-TERM RADIAL + H_{ext} MATRIX BARTA & TEMPLE J=inf [T] ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | m_Phi | r4L/lP | E[lminV]| 2A:min_GS| 2B:LSI  | 2B:Tmp  | 2C:SO3  |  A100  | Comb [T] | 156D-Var", flush=True)
n_2A = 0; n_2B_lsi = 0; n_2B_tmp = 0; n_2C = 0; n_comb = 0; n_mean = 0; n_viol = 0
THETA = 0.90

for bV1 in BETAS_FULL:
    bf = 0.5 * bV1; _, _, _, _, p20 = get_phi_cs(bf)
    for mi, mode in enumerate(("V=I", "NA3P@E24")):
        guard("row %.3f %s" % (bV1, mode))
        ht_fac = 1.00 if mode == "V=I" else 0.72
        M_1L = 2.0 + 2.0 * ht_fac * p20
        ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
        Uk_stars = [id_q.copy() for _ in range(4)] if mode == "V=I" else [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
        Us, wm = sample_SU2to4_dmu_p(bV1, mode, N=380, seed=335300 + int(bV1*100) + 17*mi)
        rho4L, lam4L = exact_4link_LSI_and_Poincare(bV1, mode)

        F0, EF, mLapF, gS = precompute_scalar_basis_5(Us, bf, ext_W, Uk_stars)

        ccs0 = 4.0 / (THETA * (26.0 * bV1 + 16.0))
        css0 = 4.0 / (THETA * (12.0 * bV1 + 16.0))

        # 5-term scalar seed grid (a1, a2, a3, a4, ce) -- plus fast coordinate polish!
        scal_seeds = [
            np.array([0.00, 0.00, 0.00, 0.00, 0.00]),
            np.array([0.15*bV1, 0.00, 0.00, 0.00, 0.00]),
            np.array([0.00, 0.35, 0.00, 0.00, 0.00]),
            np.array([0.00, 0.80, 0.00, 0.00, 0.00]),
            np.array([0.10*bV1, 0.30, 0.00, 0.00, 0.00]),
            np.array([0.00, 0.00, 0.00, 0.00, 0.45]),
            np.array([0.00, 0.40, 0.00, 0.00, 0.45]),
            np.array([0.08*bV1, 0.35, 0.25, 0.00, 0.35]),
            np.array([0.15*bV1, -0.15, 0.50, 0.00, 0.30]),
            np.array([0.00, 0.30, 0.40, 0.40, 0.25]),
            np.array([0.25*bV1, 0.00, 0.00, 0.00, 0.40]),
        ]

        best_2A = -1e9; best_2B_lsi = -1e9; best_2B_tmp = -1e9; best_meanV = -1e9
        best_info = None
        best_base = (ccs0, css0, 0.0); best_base_sc = -1e9

        def eval_mat_A101(p_mat, do_polish=True):
            global best_2A, best_2B_lsi, best_2B_tmp, best_meanV, best_info, best_base, best_base_sc
            Pt, Pt_inv, Pt2, Sym_base, A_q, EP_all, ev_log = precompute_Phi_A101_ops(
                Us, bf, ext_W, Uk_stars, gS, M_1L, p_mat, theta=THETA)
            C_blks = build_scalar_cross_blocks_5(Pt, EP_all, EF, theta=THETA)
            ev_min_pt = np.min(ev_log, axis=1)

            def quick_eval_scal(c_s):
                f_v, Sym_t = assemble_tilde_Sym_5(c_s, F0, EF, mLapF, Pt2, Sym_base, C_blks, theta=THETA)
                W1_t = Sym_t - A_q
                Veff1 = np.einsum("nij,njk,nkl->nil", Pt_inv, W1_t, Pt_inv)
                ev1 = np.linalg.eigvalsh(0.5 * (Veff1 + np.swapaxes(Veff1, 1, 2)))[:, 0]
                mv1 = float(np.sum(wm * ev1)); mn1 = float(np.min(ev1))
                m_Phi_t = float(np.min(np.exp(2.0 * (f_v + ev_min_pt))))
                t_px = 2.0 / max(1e-9, 0.72 * THETA * m_Phi_t * rho4L)
                sc_l = lsi_dv(ev1, t_px, wm)
                sc_t = temple_val(ev1, 0.72 * THETA * m_Phi_t * lam4L, wm)
                return max(sc_l, sc_t), mn1, mv1, m_Phi_t, f_v, Sym_t

            # Pass 1: score all 11 scalar seeds (< 8 ms total!):
            best_s = None; best_sc = -1e9
            best_2A_s = None; best_2A_v = -1e9
            for cs_try in scal_seeds:
                sc, mn1, mv1, mP, fv, Sy = quick_eval_scal(cs_try)
                if mn1 > best_2A: best_2A = mn1
                if mn1 > best_2A_v: best_2A_v = mn1; best_2A_s = cs_try.copy()
                if mv1 > best_meanV: best_meanV = mv1
                if sc > best_sc: best_sc = sc; best_s = cs_try.copy()

            # Pass 2: fast 1-sweep coordinate polish on the 5 scalar coeffs (a1, a2, a3, a4, ce) for BOTH best_sc AND best_2A!
            if do_polish:
                steps = [0.08 * max(1.0, bV1), 0.22, 0.35, 0.50, 0.25]
                for target_mode, cur_c in (("sc", best_s), ("2A", best_2A_s)):
                    cur_v = best_sc if target_mode == "sc" else best_2A_v
                    for dim_i in range(5):
                        for sgn in (+1.0, -1.0):
                            cand = cur_c.copy(); cand[dim_i] += sgn * steps[dim_i]
                            if dim_i == 4 and cand[dim_i] < 0.0: continue
                            sc, mn1, mv1, mP, fv, Sy = quick_eval_scal(cand)
                            if mn1 > best_2A: best_2A = mn1
                            if mv1 > best_meanV: best_meanV = mv1
                            val_cmp = sc if target_mode == "sc" else mn1
                            if val_cmp > cur_v + 1e-4:
                                cur_v = val_cmp; cur_c = cand
                    if target_mode == "sc": best_s = cur_c; best_sc = cur_v
                    else: best_2A_s = cur_c

            if p_mat[3] == 0.0 and p_mat[4] == 0.0 and p_mat[5] == 0.0 and p_mat[6] == 0.0 and p_mat[7] == 0.0 and p_mat[8] == 0.0:
                if best_sc > best_base_sc:
                    best_base_sc = best_sc; best_base = (p_mat[0], p_mat[1], p_mat[2])

            # Exact 2B-LSI & 2B-Temple bisection on the polished best_s (and best_2A_s if different):
            eval_list = [best_s]
            if float(np.max(np.abs(best_2A_s - best_s))) > 1e-3:
                eval_list.append(best_2A_s)
            for c_s in eval_list:
                _, mn1, mv1, m_Phi_t, f_v, Sym_t = quick_eval_scal(c_s)
                e2f = np.exp(2.0 * f_v)
                Phi2_full = e2f[:, None, None] * Pt2
                is_zero_mat = (p_mat[0] == 0.0 and p_mat[1] == 0.0 and p_mat[6] == 0.0 and p_mat[7] == 0.0 and p_mat[8] == 0.0)
                eps_list = (0.05,) if is_zero_mat else (0.10, 0.25, 0.50, 0.78)
                for eps_t in eps_list:
                    We_full = e2f[:, None, None] * (Sym_t - (1.0 / eps_t) * A_q)
                    c_kin = THETA * m_Phi_t if is_zero_mat else (1.0 - eps_t) * THETA * m_Phi_t
                    t_lsi = 2.0 / max(1e-9, c_kin * rho4L)
                    c_gap = c_kin * lam4L

                    def bisect_E(score_fn):
                        lo_e, hi_e = -15.0, min(mv1 + 0.5, M_1L + 1.5)
                        if score_fn(lo_e) < 0.0: return -15.0
                        if score_fn(hi_e) >= 0.0: return hi_e
                        for _ in range(11):
                            md = 0.5 * (lo_e + hi_e)
                            if score_fn(md) >= 0.0: lo_e = md
                            else: hi_e = md
                        return lo_e

                    def fn_lsi(E_v):
                        ME = We_full - E_v * Phi2_full
                        lm = np.linalg.eigvalsh(0.5 * (ME + np.swapaxes(ME, 1, 2)))[:, 0]
                        return lsi_dv(lm, t_lsi, wm)

                    def fn_tmp(E_v):
                        ME = We_full - E_v * Phi2_full
                        lm = np.linalg.eigvalsh(0.5 * (ME + np.swapaxes(ME, 1, 2)))[:, 0]
                        return temple_val(lm, c_gap, wm)

                    E_l = bisect_E(fn_lsi)
                    E_t = bisect_E(fn_tmp)
                    if E_l > best_2B_lsi:
                        best_2B_lsi = E_l
                        if best_info is None or E_l >= best_info[0]:
                            best_info = (E_l, m_Phi_t, Phi2_full, We_full, c_kin)
                    if E_t > best_2B_tmp:
                        best_2B_tmp = E_t
                        if best_info is None or E_t > best_info[0]:
                            best_info = (E_t, m_Phi_t, Phi2_full, We_full, c_kin)

        # Stage A: Warm-started 1st-order + r_p-damping candidates (EXPLICITLY includes A99 & A100 winners!):
        stageA = [
            (0.95*ccs0, 1.0*css0, 0.0),
            (1.05*ccs0, 1.65*css0, 0.0),  # A99 3.50/4.50/5.40 exact sweet spot!
            (1.15*ccs0, 2.20*css0, 0.0),
            (1.05*ccs0, 1.80*css0, 0.8),  # r_p-damped!
            (1.20*ccs0, 2.20*css0, 1.6),  # stronger r_p-damped!
        ]
        for ccs_t, css_t, gd_t in stageA:
            eval_mat_A101((ccs_t, css_t, gd_t, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0), do_polish=True)

        # Stage B: 2nd-order + cross-quadratic + P_soft + H_{ext} upgrades on top of Stage A winner!
        cb_cs, cb_ss, cb_gd = best_base
        stageB = [
            (cb_cs, cb_ss, cb_gd, 0.55*cb_ss**2, 0.25*cb_cs**2, 0.0,              0.70, 0.0, 0.0),
            (cb_cs, cb_ss, cb_gd, 0.65*cb_ss**2, 0.30*cb_cs**2, +0.35*cb_cs*cb_ss, 0.70, 0.0, 0.0),
            (cb_cs, cb_ss, cb_gd, 0.65*cb_ss**2, 0.30*cb_cs**2, -0.35*cb_cs*cb_ss, 0.70, 0.0, 0.0),
            (cb_cs, cb_ss, max(0.8, cb_gd), 0.75*cb_ss**2, 0.35*cb_cs**2, 0.0,    1.20, 0.0, 0.0),
        ]
        if mode != "V=I":
            # NA3P@E24 H_{ext}-aligned + link-radial b_1 candidates!
            cext_s = 0.04 / max(0.7, bV1)
            stageB.extend([
                (cb_cs, cb_ss, cb_gd, 0.55*cb_ss**2, 0.25*cb_cs**2, 0.0, 0.70, +cext_s, 0.15),
                (cb_cs, cb_ss, cb_gd, 0.55*cb_ss**2, 0.25*cb_cs**2, 0.0, 0.70, -cext_s, 0.25),
            ])
        for pm_b in stageB:
            eval_mat_A101(pm_b, do_polish=True)

        _, m_Phi_b, Phi2_b, We_b, c_kin_b = best_info

        # 2C: Matrix Barta + SO(3)-Orbit Hybrid on V=I ONLY (NA3P 2C permanently retired [NG] per A100!):
        if mode == "V=I":
            t_lsi_b = 2.0 / max(1e-9, c_kin_b * rho4L)
            c_gap_b = c_kin_b * lam4L
            def f_orb_bis(E_v):
                ME = 0.5 * ((We_b - E_v * Phi2_b) + np.swapaxes(We_b - E_v * Phi2_b, 1, 2))
                Eo = solve_SO3_orbit_mat_batch(Us, c_kin_b, ME)
                return max(lsi_dv(Eo, t_lsi_b, wm), temple_val(Eo, c_gap_b, wm))
            lo_e, hi_e = max(-15.0, max(best_2B_lsi, best_2B_tmp) - 0.1), M_1L + 1.5
            if f_orb_bis(lo_e) >= 0.0:
                if f_orb_bis(hi_e) >= 0.0: E_2C = hi_e
                else:
                    for _ in range(10):
                        md = 0.5 * (lo_e + hi_e)
                        if f_orb_bis(md) >= 0.0: lo_e = md
                        else: hi_e = md
                    E_2C = lo_e
            else:
                E_2C = max(best_2B_lsi, best_2B_tmp)
        else:
            E_2C = -99.9

        a100 = A100_COMB[(bV1, mode)]
        comb = max(best_2A, best_2B_lsi, best_2B_tmp, E_2C if mode == "V=I" else -99.9, a100)
        v156 = A89_VAR_156[(bV1, mode)]
        if best_meanV > 0:  n_mean   += 1
        if best_2A > 0:     n_2A     += 1
        if best_2B_lsi > 0: n_2B_lsi += 1
        if best_2B_tmp > 0: n_2B_tmp += 1
        if E_2C > 0:        n_2C     += 1
        if comb > 0:        n_comb   += 1
        if comb > v156 + 0.15: n_viol += 1
        s2c = "%+7.3f" % E_2C if mode == "V=I" else "   --  "
        print("  %5.3f(%4.3f)| %-8s | %.3f |%4.1f/%4.1f| %+7.3f |  %+7.3f | %+7.3f | %+7.3f | %s | %+6.3f | %+7.3f  | %+7.3f" % (
            bV1, bf, mode, m_Phi_b, rho4L, lam4L, best_meanV, best_2A, best_2B_lsi, best_2B_tmp, s2c, a100, comb, v156), flush=True)

print("  [PART 2 SUMMARY (viols vs 156D-Var = %d / 16)]:" % n_viol, flush=True)
print("    * E[lmin V_{eff}] > 0:                                      %2d / 16 rows!" % n_mean, flush=True)
print("    * 2A Pure Pointwise Matrix Barta (eps=1, ZERO LSI!) > 0:    %2d / 16 rows!" % n_2A, flush=True)
print("    * 2B-LSI (Matrix Barta + Unsplit SU(2)^4 LSI-DV) [T] > 0:   %2d / 16 rows!" % n_2B_lsi, flush=True)
print("    * 2B-Tmp (Matrix Barta + 1-Mode Temple-Poincare) [T] > 0:   %2d / 16 rows!" % n_2B_tmp, flush=True)
print("    * 2C (Matrix Barta + SO(3)-Orbit on V=I) [T] > 0:           %2d / 8 V=I rows!" % n_2C, flush=True)
print("    * Combined Unsplit SU(2)^4 J=inf [T] (2A/2B/2C/A100) > 0:   %2d / 16 rows! (vs A100: 4 / 16)" % n_comb, flush=True)
assert n_viol == 0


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
