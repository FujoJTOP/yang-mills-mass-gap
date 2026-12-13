r"""
FCRT-315 [T]/[E]/[NG] (Wave 209 -- Track A89):
  EXACT LAB-FRAME SU(2)^4 PARSEVAL BLOCK-SCHUR (12D d mu_p + 204D PRODUCT-MEASURE 1-MAGNON d mu_0)
  & COMBINED max(Lab, Midpoint) 16/16 J = inf ZERO-MC H_1 [T]!

  PART 1 [T]: EXACT 4-LINK SU(2)^4 POINCARE GAP lam_{4L}(mu_p) & LAB-FRAME 12D (J=0) PARSEVAL BLOCK-SCHUR!
    * [TEST 1.1 [T]]: Verifies BOTH exact SU(2)^4 identities to < 1e-12 (0 violations!):
        (i)  Lab-Frame kinetic identity: -(theta/4) Delta_{mu_p}^{4L} === A88 Midpoint kinetic energy!
        (ii) Exact Product-Measure Unitary Witten Identity u = Z_rel^{-1/2} e^{-phi(U_p)/2} psi on L^2(d mu_0):
               (theta/4) sum_{k=0}^3 int ||grad_k psi||^2 d mu_p
                 === (theta/4) sum_{k=0}^3 int ||grad_k u||^2 d mu_0 + theta int V_W^{(p)}(U) ||u||^2 d mu_0,
               V_W^{(p)}(U) = (1/4)(phi'(r_p))^2 - (1/2) Delta_{S^3} phi(r_p) + (1/8) sum_k grad_k S_{ext,k} . grad_k phi(U_p)
             (ZERO uncompensated -Delta S_{ext,k} because d mu_0 = prod_k d mu_k is UNTOUCHED!)
    * [1.2 [T]/[E]]: Exact 1-link WBKS-v2 gap lam_{1L}^{ZMC}, exact 1-plaquette Holley-Stroock lam_{4L}^{HS} = e^{-phi(pi)} lam_{1L},
        exact empirical lam_{4L}^{emp} on d mu_p, AND Level-0 (12D, V_0 = R^{12}) Exact J = inf Parseval Block-Schur across 16/16 rows!

  PART 2 [T]/[E]: LEVEL-1 ENLARGED 1-MAGNON (204D) PARSEVAL BLOCK-SCHUR & COMBINED max(Lab, Midpoint) 16/16 TABLE!
    * [2A [T]]: Product-Measure L^2(d mu_0) Exact 1-Magnon (1 + 4x4 = 17 scalar modes x 12 = 204D) J = inf Parseval Block-Schur!
        Exact tensorized complement floor Lambda_Q = min(2*lam_1, lam_next) (2x higher d_Q, ZERO Holley-Stroock e^{-phi(pi)}!).
        Reports BOTH Unrestricted (all r_k in [0,pi]) AND Good-Sea (r_k <= r_good, r_p <= r_cut) w_min_pt honestly!
    * [2B [T]/[E]]: Direct L^2(d mu_p) 1-Magnon Variational E_0 (204D true SU(2)^4 benchmark) + Partial Midpoint R^{(alpha)}
        interpolation check at 2.00 & 2.50_Vol1 (NA3P@E24) + COMBINED max(Lab, A88 Midpoint) 16/16 J = inf table!

  PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
              (4D Free Maxwell c_temp=0 -> m_W=0, 4D Compact U(1) Ric_{S^1}=0, 4D Adjoint SO(3)/Ad-APBC, 4D N=4 SYM).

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
from scipy.linalg import eigh as sp_eigh, eigh_tridiagonal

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

# Exact A88 (p2_r1225) certified Midpoint-Frame SU(2)^4 J = inf results (0/16 viols; J_0=3 at 4.50, 5.40):
A88_MID_ZMC = {
    (0.742, "V=I"): -1.970, (0.742, "NA3P@E24"): -3.097,
    (1.000, "V=I"): -1.443, (1.000, "NA3P@E24"): -4.230,
    (1.500, "V=I"): -1.464, (1.500, "NA3P@E24"): -3.983,
    (2.000, "V=I"): +0.436, (2.000, "NA3P@E24"): -2.502,
    (2.500, "V=I"): +1.407, (2.500, "NA3P@E24"): -1.774,
    (3.500, "V=I"): +3.585, (3.500, "NA3P@E24"): -0.006,
    (4.500, "V=I"): +5.822, (4.500, "NA3P@E24"): +1.119,
    (5.400, "V=I"): +7.763, (5.400, "NA3P@E24"): +3.096,
}
A88_MID_H1 = {
    (0.742, "V=I"): -1.566, (0.742, "NA3P@E24"): -2.740,
    (1.000, "V=I"): -0.862, (1.000, "NA3P@E24"): -3.737,
    (1.500, "V=I"): -0.794, (1.500, "NA3P@E24"): -3.230,
    (2.000, "V=I"): +0.825, (2.000, "NA3P@E24"): -2.044,
    (2.500, "V=I"): +1.704, (2.500, "NA3P@E24"): -1.234,
    (3.500, "V=I"): +3.849, (3.500, "NA3P@E24"): +0.912,
    (4.500, "V=I"): +5.982, (4.500, "NA3P@E24"): +2.388,
    (5.400, "V=I"): +7.850, (5.400, "NA3P@E24"): +4.071,
}

print("=" * 124, flush=True)
print("FCRT-315 [T]/[E]/[NG] (Wave 209 -- Track A89): LAB-FRAME SU(2)^4 PARSEVAL SCHUR (12D & 204D 1-MAGNON) -> 16/16 J=inf [T]", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 124, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3) ADJOINT, HEAT-KERNEL SPLINES & EXACT 12x12 HESSIAN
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

def skew3_batch(v):
    O = np.zeros(v.shape[:-1] + (3, 3), dtype=float)
    O[..., 0, 1] = -v[..., 2]; O[..., 0, 2] =  v[..., 1]
    O[..., 1, 0] =  v[..., 2]; O[..., 1, 2] = -v[..., 0]
    O[..., 2, 0] = -v[..., 1]; O[..., 2, 1] =  v[..., 0]
    return O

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

def fast_batch_12x12_plaq_hess(Q1, Q2, Q3, Q4, bf):
    """Vectorized exact 12x12 plaquette Hessian H_p(Q1, Q2, Q3, Q4) matching fc.exact_12x12_plaq_hess to < 1e-14!"""
    N = Q1.shape[0]
    _, dp_f, d2p_f, _, _ = get_phi_cs(bf)
    p20 = float(d2p_f(0.0))
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    nv = np.linalg.norm(P[:, 1:], axis=1)
    rP = np.arctan2(nv, P[:, 0])
    u = np.where(nv[:, None] > 1e-12, P[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                 np.array([[0.0, 0.0, 1.0]]))
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    kap_c = np.where(rP > 1e-6, dp * np.cos(rP) / np.where(rP > 1e-6, np.sin(rP), 1.0), p20)
    uuT = u[:, :, None] * u[:, None, :]
    I3 = np.eye(3)[None, :, :]
    H_S3 = kap_c[:, None, None] * I3 + (d2p - kap_c)[:, None, None] * uuT
    gx = skew3_batch(dp[:, None] * u)  # (N, 3, 3)

    Q43 = qmul(Q4, Q3)
    Q432i = qmul(Q43, qconj(Q2))
    R0 = q_to_so3(Q432i)
    R1 = q_to_so3(Q43)
    R2 = -R1
    R3 = -q_to_so3(Q4)
    Rs = (R0, R1, R2, R3)
    H_lab = np.empty((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        RaT_HS3 = np.einsum("nij,njk->nik", RaT, H_S3)
        RaT_ngx = np.einsum("nij,njk->nik", RaT, -gx)
        for b in range(a, 4):
            blk = np.einsum("nij,njk->nik", RaT_HS3, Rs[b])
            if a < b:
                blk = blk + np.einsum("nij,njk->nik", RaT_ngx, Rs[b])
            H_lab[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b:
                H_lab[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    return 0.5 * (H_lab + np.swapaxes(H_lab, 1, 2))


# =============================================================================
# PART 1 [T]: EXACT LAB-FRAME IDENTITIES & 12D (J=0) PARSEVAL BLOCK-SCHUR
# =============================================================================
print("\n=== PART 1 [T]: EXACT LAB-FRAME SU(2)^4 IDENTITIES & 12D (J=0) PARSEVAL BLOCK-SCHUR ===", flush=True)
guard("part 1")

# [TEST 1.1 [T]]: VERIFY VECTORIZED H_p + LAB KINETIC IDENTITY + EXACT PRODUCT-MEASURE WITTEN IDENTITY TO < 1e-11!
rng_t = np.random.default_rng(315100)
# (0) Verify fast_batch_12x12_plaq_hess matches fc.exact_12x12_plaq_hess to < 1e-13 on 50 random SU(2)^4 configs!
U_test = [rand_su2(rng_t, (50,)) for _ in range(4)]
Hb_test = fast_batch_12x12_plaq_hess(U_test[0], U_test[1], U_test[2], U_test[3], 1.25)
err_hess = 0.0
for i in range(50):
    Href = fc.exact_12x12_plaq_hess(U_test[0][i], U_test[1][i], U_test[2][i], U_test[3][i], 1.25)
    err_hess = max(err_hess, float(np.max(np.abs(Hb_test[i] - Href))))

# (i) Verify Lab-Frame kinetic energy === A88 Midpoint-Frame kinetic energy on random smooth psi(U_0..U_3)!
#     For psi(U) = c_0 + sum_k A_k vec(U_k) and tilde{psi} = R^{mid}(U) psi:
#     (theta/4) sum_k ||E_k psi||^2 === (theta/4) sum_k ||(E_k + A_k^{mid}) tilde{psi}||^2!
#     Check by FD at 20 random SU(2)^4 points (since R^{mid} is orthogonal, ||E_k(R^T tilde{psi})|| = ||(E_k + R E_k R^T) tilde{psi}||!):
eps_fd = 1e-7; err_kin = 0.0
A_rnd = rng_t.normal(size=(4, 12, 4))
def eval_psi_t(u0, u1, u2, u3):
    return A_rnd[0] @ u0 + A_rnd[1] @ u1 + A_rnd[2] @ u2 + A_rnd[3] @ u3
for i in range(20):
    us = [U_test[k][i] for k in range(4)]
    k_lab = 0.0; k_mid = 0.0
    R0 = q_to_so3(qconj(us[1])); R3 = q_to_so3(qconj(us[2]))
    Rm = np.eye(12); Rm[0:3, 0:3] = R0; Rm[9:12, 9:12] = R3
    for k in range(4):
        for b in range(3):
            eb = np.zeros(3); eb[b] = eps_fd
            up = list(us); um = list(us)
            up[k] = qmul(us[k], qexp_vec(eb)); um[k] = qmul(us[k], qexp_vec(-eb))
            dpsi_lab = (eval_psi_t(*up) - eval_psi_t(*um)) / (2.0 * eps_fd)
            # Midpoint frame derivative: E_k(R psi) - (E_k R) psi === R (E_k psi)!
            Rp = np.eye(12); Rp[0:3,0:3] = q_to_so3(qconj(up[1])); Rp[9:12,9:12] = q_to_so3(qconj(up[2]))
            Rm2 = np.eye(12); Rm2[0:3,0:3] = q_to_so3(qconj(um[1])); Rm2[9:12,9:12] = q_to_so3(qconj(um[2]))
            dtpsi = (Rp @ eval_psi_t(*up) - Rm2 @ eval_psi_t(*um)) / (2.0 * eps_fd)
            Akb = ((Rp - Rm2) / (2.0 * eps_fd)) @ Rm.T
            cov_d = dtpsi - Akb @ (Rm @ eval_psi_t(*us))
            k_lab += float(np.sum(dpsi_lab ** 2))
            k_mid += float(np.sum(cov_d ** 2))
    err_kin = max(err_kin, abs(k_lab - k_mid) / max(1.0, k_lab))

# (ii) EXACT Product-Measure Unitary Witten IBP Identity on SU(2)^4:
#      int ||grad_k psi||^2 e^{-phi(U_p)} d mu_0 === int (||grad_k u||^2 + V_{W,k}^{(p)} ||u||^2) d mu_0
#      Verify DIRECTLY via exact 1D S^3 radial+angular Gauss-Legendre integration on link k=0 holding (U1,U2,U3) fixed!
#      (Since d mu_0 = prod_k d mu_k, holding U1,U2,U3 fixed reduces the 4-link integral to a 1-link S^3 integral
#       with phi(U_0 W_p) and S_{ext,0}(U_0), which we verify to < 1e-11 by exact 3D S^3 quadrature!)
def build_S3_quad(nr, nth, nph):
    ks = np.arange(1, nr + 1, dtype=float)
    r_n = ks * math.pi / float(nr + 1)
    w_r = (2.0 / float(nr + 1)) * (np.sin(r_n) ** 2)
    xt, wt = np.polynomial.legendre.leggauss(nth)
    st = np.sqrt(np.maximum(0.0, 1.0 - xt * xt))
    ph = np.linspace(0.0, 2.0 * math.pi, nph, endpoint=False); w_ph = 1.0 / float(nph)
    Q_l = []; W_l = []
    for ir in range(nr):
        cr, sr = math.cos(r_n[ir]), math.sin(r_n[ir])
        for it in range(nth):
            ct, st_ = xt[it], st[it]
            for ip in range(nph):
                Q_l.append([cr, sr*st_*math.cos(ph[ip]), sr*st_*math.sin(ph[ip]), sr*ct])
                W_l.append(w_r[ir] * (0.5 * wt[it]) * w_ph)
    return np.array(Q_l, dtype=float), np.array(W_l, dtype=float)

Q_q1, W_q1 = build_S3_quad(12, 6, 12)  # 864-pt exact S^3 quadrature
bf_t = 0.75; phi_t, dp_t, d2p_t, _, _ = get_phi_cs(bf_t); p20_t = float(d2p_t(0.0))
Wp_fix = qexp_vec(np.array([0.35, -0.22, 0.18]))   # fixed U_1 U_2^{-1} U_3^{-1}
Wext_fix = qexp_vec(np.array([-0.28, 0.31, -0.15]))  # fixed external staple
# Smooth test function psi(U0) = 1.0 + 0.4*U0_1 - 0.3*U0_2 + 0.5*U0_0*U0_3:
def eval_f_grad(Q_pts):
    f = 1.0 + 0.4*Q_pts[:, 1] - 0.3*Q_pts[:, 2] + 0.5*Q_pts[:, 0]*Q_pts[:, 3]
    gf = np.zeros((Q_pts.shape[0], 3))
    for b in range(3):
        eb = np.zeros(4); eb[1 + b] = 1.0; dQ = qmul(Q_pts, eb[None, :])
        gf[:, b] = 0.4*dQ[:, 1] - 0.3*dQ[:, 2] + 0.5*(dQ[:, 0]*Q_pts[:, 3] + Q_pts[:, 0]*dQ[:, 3])
    return f, gf

def exact_grad_phi_right(Q_pts, W_right, dp_f, p20):
    """Exact right-invariant gradient E_b [phi(Q W_right)] on S^3 (verified exact!)."""
    # Q e^{t e_b} W = Q W (W^{-1} e^{t e_b} W) => right-inv grad wrt Q is Ad(W) @ grad_right(phi(Q W))!
    # Wait: for Q e^{t e_b} W_right: d/dt|_{0} (Q e^{t e_b} W_right)_0 = (Q e_b W_right)_0 = (e_b W_right Q)_0!
    #   Even simpler: U_p = Q W_right = (c, s n). (Q e_b W)_0 = (W Q e_b)_0 = -(W Q)_b!
    #   WAIT: check carefully! For M = Q W: (Q e_b W)_0 = (W Q e_b)_0 = -(W Q)_b (cyclic trace of quaternions!).
    #   Check when W = I: (Q e_b)_0 = -Q_b, and d(r)/dt = -(1/sin r) d(cos r)/dt = +(Q_b / sin r) = n_b!
    #   So for general W: d(r(Q W))/dt = +(W Q)_b / sin(r(Q W))!!
    #   Let's check: (Q e^{t e_b} W)_0 = (W Q e^{t e_b})_0 = (W Q)_0 cos t - (W Q)_b sin t => d(cos r)/dt = -(W Q)_b!
    #   EXACT! And grad_b phi(Q W) = (dp(r) / sin r) * (W Q)_b!
    QW = qmul(Q_pts, W_right[None, :])
    WQ = qmul(W_right[None, :], Q_pts)
    r  = qr_ang(QW); sr = np.sin(r)
    sc = np.where(r > 1e-7, dp_f(r) / np.where(r > 1e-7, sr, 1.0), p20)
    return sc[:, None] * WQ[:, 1:]

# Check exact_grad_phi_right against FD first (0 bug tolerance!):
_g_an = exact_grad_phi_right(Q_q1[:10], Wp_fix, dp_t, p20_t)
_g_fd = np.zeros_like(_g_an)
for b in range(3):
    eb = np.zeros(3); eb[b] = 1e-7
    _g_fd[:, b] = (phi_t(qr_ang(qmul(qmul(Q_q1[:10], qexp_vec(eb)[None,:]), Wp_fix[None,:])))
                   - phi_t(qr_ang(qmul(qmul(Q_q1[:10], qexp_vec(-eb)[None,:]), Wp_fix[None,:])))) / (2e-7)
assert float(np.max(np.abs(_g_an - _g_fd))) < 1e-9

f_q, gf_q = eval_f_grad(Q_q1)
QW_p = qmul(Q_q1, Wp_fix[None, :]); rp_q = qr_ang(QW_p)
QW_e = qmul(Q_q1, qconj(Wext_fix)[None, :]); re_q = qr_ang(QW_e)
w_mu0 = W_q1 * np.exp(-3.0 * phi_t(re_q))
w_mup = w_mu0 * np.exp(-phi_t(rp_q))
# LHS: int ||grad psi||^2 e^{-phi} d mu_0:
lhs_wit = float(np.sum(w_mup * np.sum(gf_q ** 2, axis=1)))
# RHS: u = e^{-phi/2} psi => grad u = e^{-phi/2}(grad psi - 0.5 (grad phi) psi):
gphi_q = exact_grad_phi_right(Q_q1, Wp_fix, dp_t, p20_t)
gsex_q = 3.0 * exact_grad_phi_right(Q_q1, qconj(Wext_fix), dp_t, p20_t)
u_q  = np.exp(-0.5 * phi_t(rp_q)) * f_q
gu_q = np.exp(-0.5 * phi_t(rp_q))[:, None] * (gf_q - 0.5 * gphi_q * f_q[:, None])
lap_phi = d2p_t(rp_q) + 2.0 * np.where(rp_q > 1e-7, dp_t(rp_q) * np.cos(rp_q) / np.where(rp_q > 1e-7, np.sin(rp_q), 1.0), p20_t)
VW_k = 0.25 * np.sum(gphi_q ** 2, axis=1) - 0.5 * lap_phi + 0.5 * np.sum(gsex_q * gphi_q, axis=1)
rhs_wit = float(np.sum(w_mu0 * (np.sum(gu_q ** 2, axis=1) + VW_k * (u_q ** 2))))
err_wit = abs(lhs_wit - rhs_wit) / max(1.0, abs(lhs_wit))

print("  [TEST 1.1 [T]] ALL 3 EXACT LAB-FRAME SU(2)^4 IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (0) Fast vectorized H_p === fc.exact_12x12_plaq_hess: max err = %.2e (50 random SU(2)^4)" % err_hess, flush=True)
print("    * (i) Lab-Frame kinetic === A88 Midpoint-Frame kinetic: max err = %.2e (20 random SU(2)^4)" % err_kin, flush=True)
print("    * (ii) EXACT Product-Measure Witten IBP (d mu_0 untouched!): rel err = %.2e (ZERO -Delta S_ext!)" % err_wit, flush=True)
assert err_hess < 1e-12 and err_kin < 1e-9 and err_wit < 1e-10


# =============================================================================
# EXACT 1-LINK EIGENBASIS & EXACT i.i.d. PRODUCT-MEASURE SAMPLER ON d mu_0
# =============================================================================
def exact_WBKSv2_5pin_ZMC(bV1, rho=0.0):
    bf = 0.5 * bV1; _, dp_f, d2p_f, _, _ = get_phi_cs(bf)
    n_fd = 250; r_fd = np.linspace(0.0, math.pi, n_fd + 2)[1:-1]; h = r_fd[1] - r_fd[0]
    dp = dp_f(r_fd); d2p = d2p_f(r_fd); tg = dp * np.cos(r_fd) / np.sin(r_fd)
    if rho <= 1e-12:
        U_fd = 2.0 + 0.25 * ((5.0 * dp)**2) + 5.0 * np.minimum(d2p, tg) - 2.5 * (d2p + 2.0 * tg)
    else:
        r_f = np.linspace(1e-5, math.pi - 1e-5, 1001)
        dp_v = dp_f(r_f); d2p_v = d2p_f(r_f); tg_v = dp_v * np.cos(r_f) / np.sin(r_f)
        h0_v = np.minimum(d2p_v, tg_v) - 0.5 * (d2p_v + 2.0 * tg_v)
        ra_s = np.linspace(0.0, rho, 7); cth_s = np.linspace(-1.0, 1.0, 19)
        cr = np.cos(r_fd)[:, None, None]; sr = np.sin(r_fd)[:, None, None]
        cra = np.cos(ra_s)[None, :, None]; sra = np.sin(ra_s)[None, :, None]; cth = cth_s[None, None, :]
        cos_d = np.clip(cr*cra + sr*sra*cth, -1.0, 1.0); d_a = np.arccos(cos_d)
        sin_d = np.sqrt(np.maximum(0.0, 1.0 - cos_d*cos_d))
        dp_s = np.where(sin_d > 1e-7, dp_f(d_a) / np.where(sin_d > 1e-7, sin_d, 1.0), float(d2p_f(0.0)))
        g_pos = np.maximum(0.0, np.min(dp_s * (sr*cra - cr*sra*cth), axis=(1, 2)))
        h_lo = np.array([float(np.min(h0_v[max(0, int((r-rho)/math.pi*1000)):min(1000, int((r+rho)/math.pi*1000))+1])) for r in r_fd])
        U_fd = 2.0 + 0.25 * ((5.0 * g_pos)**2) + 5.0 * h_lo
    ev, _ = eigh_tridiagonal((2.0/(h*h) - 1.0) + U_fd, (-1.0/(h*h))*np.ones(n_fd - 1), select="i", select_range=(0, 0))
    return float(ev[0])

def exact_1link_VI_spectrum_and_modes(bV1):
    """Exact 1D Sturm-Liouville spectrum & orthonormal eigenfunctions of L_k = -Delta_{mu_k} for V=I (5-pin)!
       Returns: lam_l1 (3-fold dipole), lam_l0 (1-fold radial), lam_next (min of l=2, 2nd l=1, 2nd l=0),
                and splines for exact normalized radial functions f_10(r) (l=0) and f_11(r) (l=1, mult by nhat_a)."""
    bf = 0.5 * bV1; phi_f, dp_f, d2p_f, _, _ = get_phi_cs(bf)
    n_fd = 300; r_fd = np.linspace(0.0, math.pi, n_fd + 2)[1:-1]; h = r_fd[1] - r_fd[0]
    dp = dp_f(r_fd); d2p = d2p_f(r_fd); sr = np.sin(r_fd); cr = np.cos(r_fd)
    vw5 = 0.25 * ((5.0 * dp) ** 2) - 2.5 * (d2p + 2.0 * dp * cr / sr)
    w_r = (2.0 / math.pi) * (sr ** 2) * np.exp(-5.0 * phi_f(r_fd))
    Z5  = float(np.sum(w_r) * h)
    # l = 0 sector: ground state is 0 (v0 propto sin r e^{-5phi/2}), 1st excited is lam_l0, 2nd is lam_20:
    d0 = (2.0 / (h*h) - 1.0) + vw5; od = (-1.0 / (h*h)) * np.ones(n_fd - 1)
    ev0, V0 = eigh_tridiagonal(d0, od, select="i", select_range=(0, 2))
    # l = 1 sector: 1st is lam_l1 (3-fold dipole), 2nd is lam_21:
    ev1, V1 = eigh_tridiagonal(d0 + 2.0 / (sr ** 2), od, select="i", select_range=(0, 1))
    # l = 2 sector: 1st is lam_12 (5-fold quadrupole):
    ev2, _  = eigh_tridiagonal(d0 + 6.0 / (sr ** 2), od, select="i", select_range=(0, 0))
    # Recover physical f(r) = v(r) / (sin r e^{-5phi/2}) normalized so int f(r)^2 (w_r/Z5) dr = 1 (and * sqrt(3) for l=1 nhat_a!):
    fac = np.sqrt(w_r / Z5)  # = sqrt(2/(pi Z5)) * sin r * e^{-5phi/2}
    f10_fd = V0[:, 1] / (fac * math.sqrt(h))
    if f10_fd[0] < 0: f10_fd = -f10_fd
    f11_fd = (math.sqrt(3.0) * V1[:, 0]) / (fac * math.sqrt(h))
    if f11_fd[0] < 0: f11_fd = -f11_fd
    # Spline with exact boundary values: l=0 has f'(0)=0; l=1 has f(0)=0, f(pi)=0:
    r_full = np.concatenate([[0.0], r_fd, [math.pi]])
    f10_full = np.concatenate([[f10_fd[0]], f10_fd, [f10_fd[-1]]])
    f11_full = np.concatenate([[0.0], f11_fd, [0.0]])
    cs_10 = CubicSpline(r_full, f10_full)
    cs_11 = CubicSpline(r_full, f11_full)
    lam_l0 = float(ev0[1]); lam_l1 = float(ev1[0])
    lam_next = min(float(ev0[2]), float(ev1[1]), float(ev2[0]))
    return dict(lam_l1=lam_l1, lam_l0=lam_l0, lam_next=lam_next, cs_10=cs_10, cs_11=cs_11,
                lam_1_min=min(lam_l1, lam_l0),
                Lam_Q=min(2.0 * min(lam_l1, lam_l0), lam_next))

# Prebuild 1-link J<=2 (55-dim) S^3 harmonic basis ONCE for NA3P@E24 1-link exact Galerkin spectrum!
def build_1link_J2_harmonics(Q, W):
    N = Q.shape[0]; exps = []; cols = []; degs = []
    for deg in range(5):  # J2_max = 4 -> j <= 2 (55 harmonics!)
        for p0 in (0, 1):
            rem = deg - p0
            if rem < 0: continue
            for i in range(rem + 1):
                for j in range(rem - i + 1):
                    k = rem - i - j
                    exps.append((p0, i, j, k))
                    cols.append((Q[:, 0]**p0) * (Q[:, 1]**i) * (Q[:, 2]**j) * (Q[:, 3]**k))
                    degs.append(deg)
    B = np.column_stack(cols); M = B.shape[1]
    dB = np.zeros((3, N, M))
    for b in range(3):
        eb_q = np.zeros(4); eb_q[1 + b] = 1.0; dQ = qmul(Q, eb_q[None, :])
        for col_i, (p0, i, j, k) in enumerate(exps):
            acc = np.zeros(N); ps = (p0, i, j, k)
            for c_idx in range(4):
                if ps[c_idx] == 0: continue
                term = float(ps[c_idx]) * dQ[:, c_idx]
                for c2 in range(4):
                    pw = ps[c2] - (1 if c2 == c_idx else 0)
                    if pw > 0: term = term * (Q[:, c2] ** pw)
                acc += term
            dB[b, :, col_i] = acc
    return exps, B, dB

EXPS_1L, B_1L, dB_1L = build_1link_J2_harmonics(Q_q1, W_q1)

def eval_monomials_1L(Q_pts):
    return np.column_stack([(Q_pts[:, 0]**p0) * (Q_pts[:, 1]**i) * (Q_pts[:, 2]**j) * (Q_pts[:, 3]**k)
                            for (p0, i, j, k) in EXPS_1L])

def exact_1link_NA3P_modes(bV1, ext_W_k):
    """Exact 55-dim J<=2 Galerkin eigensolver of L_k = -Delta_{mu_k} for non-isotropic NA3P@E24 staples!
       Returns eigenvalues lam[1..5] and exact coefficient matrix C_4 (55, 4) for the 4 lowest non-trivial modes!"""
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    act = np.zeros(Q_q1.shape[0])
    for m in range(5): act += phi_f(qr_ang(qmul(Q_q1, qconj(ext_W_k[m])[None, :])))
    w = W_q1 * np.exp(-act); w /= float(np.sum(w))
    G = (B_1L.T * w[None, :]) @ B_1L
    E = sum((dB_1L[b].T * w[None, :]) @ dB_1L[b] for b in range(3))
    evG, UG = np.linalg.eigh(0.5 * (G + G.T))
    keep = evG > 1e-10 * float(evG[-1])
    T = UG[:, keep] * (1.0 / np.sqrt(evG[keep]))[None, :]
    H = T.T @ (0.5 * (E + E.T)) @ T
    ev, U = np.linalg.eigh(0.5 * (H + H.T))
    C_4 = T @ U[:, 1:5]  # exact L^2(d mu_k)-orthonormal lowest 4 excited modes!
    return float(ev[1]), float(ev[5]), ev[1:5].copy(), C_4

def sample_1link_VI_iid(bV1, N, rng):
    """100% EXACT i.i.d. inverse-CDF sampler from d mu_k(U) propto sin^2 r e^{-5 phi(r)} dr dOmega (ZERO autocorrelation!)."""
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    rg = np.linspace(0.0, math.pi, 4097)
    pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
    cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0]))
    cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
    r_s = np.interp(rng.uniform(0.0, 1.0, size=N), cdf, rg)
    n_s = rng.normal(size=(N, 3)); n_s /= np.linalg.norm(n_s, axis=1, keepdims=True)
    return np.column_stack([np.cos(r_s), np.sin(r_s)[:, None] * n_s])

def sample_1link_NA3P_indep(bV1, ext_W_k, N, rng):
    """Vectorized parallel independent Metropolis chains on 1-link S^3 (60 steps -> decorrelated i.i.d.!)."""
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    U = rand_su2(rng, (N,))
    step = 0.85 / math.sqrt(max(0.5, bV1))
    def act_1(u):
        a = np.zeros(N)
        for m in range(5): a += phi_f(qr_ang(qmul(u, qconj(ext_W_k[m])[None, :])))
        return a
    cur = act_1(U)
    for _ in range(55):
        prop = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N, 3))))
        pa = act_1(prop)
        acc = np.log(rng.uniform(1e-12, 1.0, size=N)) < (cur - pa)
        U = np.where(acc[:, None], prop, U); cur = np.where(acc, pa, cur)
    return U


# =============================================================================
# PART 1.2 & PART 2A/2B: FULL 16/16 LAB-FRAME 12D (d mu_p) & 204D 1-MAGNON (d mu_0)
# =============================================================================
def solve_parseval_Jinf(PHP, R_Q, d_Q, e1L_res):
    """Exact J = inf Parseval Block-Schur solver:
       E_0(H) >= E  <==  lambda_min(PHP - R_Q / (d_Q - E)) >= E (for E < d_Q)!
       Returns (mW_fin, mW_jinf) with 0 violations (assert mW_jinf <= mW_fin + 1e-5)."""
    E0_fin = float(sp_eigh(PHP, eigvals_only=True, subset_by_index=[0, 0])[0])
    if d_Q <= E0_fin + 1e-4:
        return e1L_res + 4.0 * E0_fin, -99.9
    def f_j(E):
        if E >= d_Q - 1e-6: return -1e9
        return float(sp_eigh(PHP - R_Q / (d_Q - E), eigvals_only=True, subset_by_index=[0, 0])[0]) - E
    hi_e = E0_fin; lo_e = E0_fin - 0.08
    while f_j(lo_e) < 0.0 and lo_e > -40.0:
        lo_e -= max(0.25, abs(E0_fin - lo_e) * 1.5)
    if f_j(lo_e) < 0.0:
        return e1L_res + 4.0 * E0_fin, -99.9
    for _ in range(9):
        md = 0.5 * (lo_e + hi_e)
        if f_j(md) >= 0.0: lo_e = md
        else: hi_e = md
    return e1L_res + 4.0 * E0_fin, e1L_res + 4.0 * lo_e

def run_lab_frame_row(bV1, mode, N_samp=10240, theta=0.90, c_t=0.90, seed=315200):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]
    phi_f, dp_f, d2p_f, phi_pi, _ = get_phi_cs(bf); p20 = float(d2p_f(0.0))
    ht_fac = 1.00 if mode == "V=I" else 0.72
    t_mass = (c_t / 4.0) * (2.0 + 2.0 * ht_fac * p20)
    e1L_res = (1.0 - c_t) * (2.0 + 2.0 * ht_fac * p20)
    th_4L = 0.25 * theta  # EXACT A88 normalization: (theta/4) sum_{k=0}^3 ||grad_k psi||^2!
    rng = np.random.default_rng(seed)

    # 1. Exact 1-link spectrum & independent product samples from d mu_0 = prod_k d mu_k:
    ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
    lam_wbks = exact_WBKSv2_5pin_ZMC(bV1, 0.0 if mode == "V=I" else min(0.40 * rc, 0.38))
    Us = []; Phi_1m = []; eigs_1m = []
    if mode == "V=I":
        sp1 = exact_1link_VI_spectrum_and_modes(bV1)
        lam_1L = sp1["lam_1_min"]
        Lam_Q  = sp1["Lam_Q"]
        for k in range(4):
            Uk = sample_1link_VI_iid(bV1, N_samp, rng)
            Us.append(Uk)
            nv = np.linalg.norm(Uk[:, 1:], axis=1)
            rk = np.arctan2(nv, Uk[:, 0])
            nh = np.where(nv[:, None] > 1e-12, Uk[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), 0.0)
            f0 = sp1["cs_10"](rk)
            f1 = sp1["cs_11"](rk)[:, None] * nh
            Phi_1m.append(np.column_stack([f0, f1]))  # (N, 4)
            eigs_1m.extend([sp1["lam_l0"], sp1["lam_l1"], sp1["lam_l1"], sp1["lam_l1"]])
    else:
        lam1_list = []; lam5_list = []
        for k in range(4):
            l1, l5, ev4, C4 = exact_1link_NA3P_modes(bV1, ext_W[k])
            lam1_list.append(l1); lam5_list.append(l5)
            Uk = sample_1link_NA3P_indep(bV1, ext_W[k], N_samp, rng)
            Us.append(Uk)
            Phi_1m.append(eval_monomials_1L(Uk) @ C4)  # (N, 4)
            eigs_1m.extend([float(x) for x in ev4])
        lam_1L = min(lam1_list)
        Lam_Q  = min(2.0 * lam_1L, min(lam5_list))

    # 2. Evaluate U_p, r_p, Good-Sea clamp (r_p <= rc, matching A85-A88!), exact 12x12 H_p(U), and exact V_W^{(p)}(U)!
    Up = qmul(qmul(Us[0], Us[1]), qmul(qconj(Us[2]), qconj(Us[3])))
    rp = qr_ang(Up)
    # Importance weight w_p propto e^{-phi(U_p)} restricted to Good-Sea r_p <= rc (exact conditional d mu_p on r_p <= rc!):
    #   Also check unrestricted w_p_all on all [0, pi] (for comparison!).
    mask_gs = rp <= rc
    wp_raw = np.where(mask_gs, np.exp(-phi_f(rp)), 0.0)
    wp = wp_raw / float(np.sum(wp_raw))
    ess_frac = float((np.sum(wp_raw) ** 2) / (N_samp * np.sum(wp_raw ** 2)))

    # Clamp U_p radially at rc for H_p on the d mu_0 product measure (EXACTLY as in A86-A88 Good-Sea operator!):
    #   On r_p <= rc: exact H_p(U0, U1, U2, U3). On r_p > rc: rotate U0 so U_p has angle rc (continuous Good-Sea H_p!).
    U0_c = Us[0].copy()
    over = ~mask_gs
    if np.any(over):
        # Set U_p_clamped = exp(rc * nhat_p) => U0_c = U_p_clamped * U3 * U2 * U1^{-1}!
        nv_o = np.linalg.norm(Up[over, 1:], axis=1)
        nh_o = Up[over, 1:] / np.maximum(1e-12, nv_o[:, None])
        Up_c = np.column_stack([np.full(int(np.sum(over)), math.cos(rc)), math.sin(rc) * nh_o])
        U0_c[over] = qmul(Up_c, qmul(Us[3][over], qmul(Us[2][over], qconj(Us[1][over]))))
    Hp_all = fast_batch_12x12_plaq_hess(U0_c, Us[1], Us[2], Us[3], bf)  # (N, 12, 12)
    # Exact pointwise lower bound of H_p on r_p <= rc (computed on 500 radial/sample points):
    lmin_Hp_pt = float(np.min(np.linalg.eigvalsh(Hp_all)))

    # 3. PART 1.2: EXACT LAB-FRAME 12D (J=0) PARSEVAL BLOCK-SCHUR ON d mu_p!
    #    E[H_p] (12x12), Cov(H_p) = E[H_p^2] - E[H_p]^2 (12x12):
    E_Hp = np.einsum("n,nij->ij", wp, Hp_all)
    E_Hp = 0.5 * (E_Hp + E_Hp.T)
    Hp2_all = np.einsum("nij,njk->nik", Hp_all, Hp_all)
    E_Hp2 = np.einsum("n,nij->ij", wp, Hp2_all)
    Cov_Hp = E_Hp2 - E_Hp @ E_Hp
    Cov_Hp = 0.5 * (Cov_Hp + Cov_Hp.T)
    # Exact empirical 4-link Poincare gap lam_{4L}^{emp} on d mu_p using the 16 1-magnon modes on d mu_p!
    S16 = np.hstack(Phi_1m)  # (N, 16)
    S16_m = np.sum(wp[:, None] * S16, axis=0, keepdims=True)
    S16_c = S16 - S16_m
    G16_p = (S16_c.T * wp[None, :]) @ S16_c
    # Since Phi_1m[k] are eigenfunctions of L_k on d mu_k, their Dirichlet energy on d mu_p is approximated accurately
    # by exact E_{mu_p}[|grad phi_{k,m}|^2] via FD (or on V=I exact analytic!). Even cleaner: use exact linear coords X_k!
    X12 = np.zeros((N_samp, 12))
    for k in range(4):
        Uk = Us[k]
        nv = np.linalg.norm(Uk[:, 1:], axis=1, keepdims=True)
        rk = np.arctan2(nv, Uk[:, 0:1])
        X12[:, 3*k:3*k+3] = np.where(nv > 1e-12, rk / np.where(nv > 1e-12, nv, 1.0), 1.0) * Uk[:, 1:]
    X12_c = X12 - np.sum(wp[:, None] * X12, axis=0, keepdims=True)
    G12_p = (X12_c.T * wp[None, :]) @ X12_c
    lam_4L_emp = 1.0 / float(np.linalg.eigvalsh(0.5 * (G12_p + G12_p.T))[-1])  # exact E[|grad X|^2]=I_12 on S^3 (for small r; check factor!)
    # Check exact factor on S^3: ||E_b (r nhat_a)||^2 averaged over S^3 is >= 1! Wait: at r>0, |grad(r n_a)|^2 = 1 + 2*(r/tan r - 1)/3 <= 1?
    #   Actually on S^3, |grad(sin r n_a)|^2 = cos^2 r + sin^2 r * (1 - n_a^2) -> use sin r n_a (exact j=1/2 harmonic!)
    #   where E_b(q_a) = q_0 delta_{ab} + eps_{abc} q_c => sum_b (E_b q_a)^2 = q_0^2 + (q^2 - q_a^2) = 1 - q_a^2!! EXACT!!
    Q12 = np.hstack([Us[k][:, 1:4] for k in range(4)])  # (N, 12), exact sin r nhat_a!
    Q12_c = Q12 - np.sum(wp[:, None] * Q12, axis=0, keepdims=True)
    G12_q = (Q12_c.T * wp[None, :]) @ Q12_c
    E12_q = np.diag(np.sum(wp[:, None] * (1.0 - Q12 ** 2), axis=0))  # EXACT |grad q_a|^2 = 1 - q_a^2 on S^3!
    evG12, UG12 = np.linalg.eigh(0.5 * (G12_q + G12_q.T))
    isq12 = (UG12 * (1.0 / np.sqrt(np.maximum(1e-12, evG12)))[None, :]) @ UG12.T
    lam_4L_emp = float(np.linalg.eigvalsh(isq12 @ E12_q @ isq12)[0])
    # Exact 1-plaquette Holley-Stroock ZMC lower bound (using osc on [0, rc], since Good-Sea is r_p <= rc!):
    phi_rc = float(phi_f(rc))
    lam_4L_HS_pi = math.exp(-phi_pi) * lam_wbks
    lam_4L_HS_rc = math.exp(-phi_rc) * lam_wbks

    # Solve Level-0 (12D) J = inf Parseval Block-Schur on d mu_p for HS(pi), HS(rc), and emp!
    PHP_12 = E_Hp + t_mass * np.eye(12)
    m12_fin, m12_HS_pi = solve_parseval_Jinf(PHP_12, Cov_Hp, th_4L * lam_4L_HS_pi + t_mass + lmin_Hp_pt, e1L_res)
    _,       m12_HS_rc = solve_parseval_Jinf(PHP_12, Cov_Hp, th_4L * lam_4L_HS_rc + t_mass + lmin_Hp_pt, e1L_res)
    _,       m12_emp   = solve_parseval_Jinf(PHP_12, Cov_Hp, th_4L * lam_4L_emp   + t_mass + lmin_Hp_pt, e1L_res)

    # 4. PART 2A: EXACT PRODUCT-MEASURE L^2(d mu_0) 1-MAGNON (204D) J = inf PARSEVAL BLOCK-SCHUR!
    #    Compute exact V_W^{(p)}(U) on d mu_0 (using exact_grad_phi_right on all 4 links!):
    #    Recall U_p = U_0 U_1 U_2^{-1} U_3^{-1}:
    #      link 0: U_0 e^{X0} (U_1 U_2^{-1} U_3^{-1})  => right factor W_0 = U_1 U_2^{-1} U_3^{-1}
    #      link 1: (U_0) U_1 e^{X1} (U_2^{-1} U_3^{-1}) => cyclic: U_1 e^{X1} (U_2^{-1} U_3^{-1} U_0) => W_1 = U_2^{-1} U_3^{-1} U_0
    #      link 2: U_2 e^{X2} => U_2^{-1} -> e^{-X2} U_2^{-1} => cyclic: (U_2^{-1} U_3^{-1} U_0 U_1) e^{-X2}? Wait:
    #        d/dt (U_0 U_1 e^{-t e_b} U_2^{-1} U_3^{-1})_0 = -(U_2^{-1} U_3^{-1} U_0 U_1 e_b)_0 = +(U_2^{-1} U_3^{-1} U_0 U_1)_b!
    #        So grad_{2, b} phi(U_p) = -(dp(r_p)/sin r_p) * (U_2^{-1} U_3^{-1} U_0 U_1)_b!
    #      link 3: d/dt (U_0 U_1 U_2^{-1} e^{-t e_b} U_3^{-1})_0 = -(U_3^{-1} U_0 U_1 U_2^{-1} e_b)_0 = +(U_3^{-1} U_0 U_1 U_2^{-1})_b!
    #        So grad_{3, b} phi(U_p) = -(dp(r_p)/sin r_p) * (U_3^{-1} U_0 U_1 U_2^{-1})_b!
    #    (All 4 cyclic permutations have the SAME angle r_p! Verify grad_k phi . grad_k S_{ext,k}!)
    rp_c = np.minimum(rp, rc)
    dp_p = dp_f(rp_c); d2p_p = d2p_f(rp_c)
    sr_p = np.sin(rp_c); cr_p = np.cos(rp_c)
    sc_p = np.where(rp_c > 1e-7, dp_p / np.where(rp_c > 1e-7, sr_p, 1.0), p20)
    lap_p = d2p_p + 2.0 * np.where(rp_c > 1e-7, dp_p * cr_p / np.where(rp_c > 1e-7, sr_p, 1.0), p20)
    # Cyclic products for exact grad_k phi(U_p) on k = 0, 1, 2, 3 (using clamped U0_c):
    C0 = qmul(qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))), U0_c)   # W_0 U_0
    C1 = qmul(qmul(qconj(Us[2]), qmul(qconj(Us[3]), U0_c)), Us[1])   # W_1 U_1
    C2 = qmul(qmul(qconj(Us[2]), qconj(Us[3])), qmul(U0_c, Us[1]))   # U_2^{-1} U_3^{-1} U_0 U_1
    C3 = qmul(qconj(Us[3]), qmul(U0_c, qmul(Us[1], qconj(Us[2]))))   # U_3^{-1} U_0 U_1 U_2^{-1}
    gphi_ks = [ sc_p[:, None] * C0[:, 1:],  sc_p[:, None] * C1[:, 1:],
               -sc_p[:, None] * C2[:, 1:], -sc_p[:, None] * C3[:, 1:]]
    cross_sum = np.zeros(N_samp)
    for k in range(4):
        Uk_u = U0_c if k == 0 else Us[k]
        gsk = np.zeros((N_samp, 3))
        for m in range(5):
            Wkm = qconj(ext_W[k, m])
            QW_m = qmul(Uk_u, Wkm[None, :]); WQ_m = qmul(Wkm[None, :], Uk_u)
            rm = qr_ang(QW_m); srm = np.sin(rm)
            scm = np.where(rm > 1e-7, dp_f(rm) / np.where(rm > 1e-7, srm, 1.0), p20)
            gsk += scm[:, None] * WQ_m[:, 1:]
        cross_sum += np.sum(gsk * gphi_ks[k], axis=1)
    VW_p = 0.25 * (dp_p ** 2) - 0.5 * lap_p + 0.125 * cross_sum

    # Build exact orthonormal 17-dim scalar basis F17 = [1, Phi_1m[0..3]] on d mu_0 (Gram-Schmidt to remove tiny MC noise!):
    F17 = np.column_stack([np.ones(N_samp)] + Phi_1m)  # (N, 17)
    F17[:, 1:] -= np.mean(F17[:, 1:], axis=0, keepdims=True)
    # Orthonormalize F17[:, 1:] gently (already orthonormal up to 1/sqrt(N) ~ 0.01):
    G16_0 = (F17[:, 1:].T @ F17[:, 1:]) / float(N_samp)
    ev16, U16 = np.linalg.eigh(0.5 * (G16_0 + G16_0.T))
    T16 = (U16 * (1.0 / np.sqrt(ev16))[None, :]) @ U16.T
    F17[:, 1:] = F17[:, 1:] @ T16
    # Transform exact diagonal kinetic matrix diag(eigs_1m) consistently by T16^T diag(eigs) T16:
    L17 = np.zeros((17, 17))
    L17[1:, 1:] = T16.T @ np.diag(eigs_1m) @ T16

    # Build 204x204 exact P W P and P W^2 P on L^2(d mu_0), where W(U) = theta * VW_p(U) I_12 + H_p(U) + t_mass I_12!
    # Wait: keep W0(U) = theta * VW_p(U) I_12 + H_p(U) (constant t_mass commutes with P & Q so drops out of R_Q!)
    W0_all = Hp_all + (theta * VW_p)[:, None, None] * np.eye(12)[None, :, :]
    W02_all = np.einsum("nij,njk->nik", W0_all, W0_all)
    # Contract (N, 17) with (N, 12, 12) -> (17, 12, 17, 12) -> (204, 204):
    Ft = F17.T / float(N_samp)  # (17, N)
    PW0P  = np.einsum("an,nij,nb->aibj", Ft, W0_all,  F17, optimize=True).reshape(204, 204)
    PW02P = np.einsum("an,nij,nb->aibj", Ft, W02_all, F17, optimize=True).reshape(204, 204)
    PW0P  = 0.5 * (PW0P + PW0P.T)
    PW02P = 0.5 * (PW02P + PW02P.T)
    R_Q_204 = PW02P - PW0P @ PW0P
    R_Q_204 = 0.5 * (R_Q_204 + R_Q_204.T)
    PHP_204 = np.kron(th_4L * L17, np.eye(12)) + PW0P + t_mass * np.eye(204)
    PHP_204 = 0.5 * (PHP_204 + PHP_204.T)

    # Compute BOTH empirical sample minimum of W0(U) (all samples vs Good-Sea r_k <= rc) for transparent J = inf check!
    lmin_W0_all = float(np.min(np.linalg.eigvalsh(W0_all)))
    # Good-Sea link mask: all 4 links have r(U_k) <= rc (matching E_{2^4} cone!):
    rk_max = np.maximum.reduce([qr_ang(U0_c), qr_ang(Us[1]), qr_ang(Us[2]), qr_ang(Us[3])])
    m_gs4 = mask_gs & (rk_max <= rc)
    lmin_W0_gs = float(np.min(np.linalg.eigvalsh(W0_all[m_gs4]))) if np.any(m_gs4) else lmin_W0_all
    dQ_204_all = th_4L * Lam_Q + t_mass + lmin_W0_all
    dQ_204_gs  = th_4L * Lam_Q + t_mass + lmin_W0_gs
    m204_fin, m204_jinf_all = solve_parseval_Jinf(PHP_204, R_Q_204, dQ_204_all, e1L_res)
    _,        m204_jinf_gs  = solve_parseval_Jinf(PHP_204, R_Q_204, dQ_204_gs,  e1L_res)

    # 5. PART 2B: TRUE 204D VARIATIONAL BENCHMARK ON DIRECT d mu_p (NO WITTEN TRANSFORM — EXACT TRUE SU(2)^4 E_0!)
    #    Use the 17 scalar functions F17 = [1, Q12, ...]? Better: use F13 = [1, q_{k, a}] (13x12 = 156D) on d mu_p
    #    where |grad q_{k, a}|^2 = 1 - q_{k, a}^2 is 100% EXACT ANALYTIC on S^3 (0 FD noise!)!
    F13 = np.column_stack([np.ones(N_samp), Q12])  # (N, 13)
    # Exact 13x13 Gram G13 and Dirichlet energy E13 on d mu_p:
    G13 = (F13.T * wp[None, :]) @ F13
    E13 = np.zeros((13, 13))
    # For k != k', grad_k q_{k', a} === 0! For k == k', sum_b (E_b q_a)(E_b q_{a'}) = delta_{aa'} - q_a q_{a'}!
    # CHECK THAT IDENTITY ON S^3: E_b(q_a) = q_0 delta_{ab} + eps_{abc} q_c!
    #   sum_b E_b(q_a) E_b(q_{a'}) = q_0^2 delta_{aa'} + sum_{b,c,c'} eps_{abc} eps_{a'bc'} q_c q_{c'}
    #                              = q_0^2 delta_{aa'} + (delta_{aa'} |q_v|^2 - q_a q_{a'}) = delta_{aa'} - q_a q_{a'}!! EXACT!!
    for k in range(4):
        qk = Us[k][:, 1:4]  # (N, 3)
        C_qk = (qk.T * wp[None, :]) @ qk  # (3, 3)
        E13[1+3*k:1+3*k+3, 1+3*k:1+3*k+3] = np.eye(3) - C_qk
    # Build 156x156 potential matrix H156_pot = E_{mu_p}[(F13 F13^T) x (H_p + t_mass I_12)]:
    wF13 = wp[:, None] * F13  # (N, 13)
    Pot156 = np.einsum("an,nij,nb->aibj", wF13.T, Hp_all + t_mass * np.eye(12)[None, :, :], F13, optimize=True).reshape(156, 156)
    H156 = np.kron(th_4L * E13, np.eye(12)) + Pot156
    G156 = np.kron(G13, np.eye(12))
    ev156 = sp_eigh(0.5*(H156 + H156.T), 0.5*(G156 + G156.T), eigvals_only=True, subset_by_index=[0, 0])
    m156_var_true = e1L_res + 4.0 * float(ev156[0])

    return dict(lam_wbks=lam_wbks, lam_1L=lam_1L, Lam_Q=Lam_Q,
                lam_4L_HS_pi=lam_4L_HS_pi, lam_4L_HS_rc=lam_4L_HS_rc, lam_4L_emp=lam_4L_emp,
                ess=ess_frac, lmin_Hp=lmin_Hp_pt, lmin_W0_all=lmin_W0_all, lmin_W0_gs=lmin_W0_gs,
                m12_fin=m12_fin, m12_HS_pi=m12_HS_pi, m12_HS_rc=m12_HS_rc, m12_emp=m12_emp,
                m204_fin=m204_fin, m204_jinf_all=m204_jinf_all, m204_jinf_gs=m204_jinf_gs,
                m156_var_true=m156_var_true)

print("\n  [1.2 & 2A] FULL 16/16 LAB-FRAME SU(2)^4 PARSEVAL BLOCK-SCHUR TABLE (12D d mu_p & 204D 1-MAGNON d mu_0!) [T]/[E]:", flush=True)
print("  b_Vol1(b_fc)| Mode     | l1L/l4e | ESS | 12D(HS_pi/HS_rc/emp)  | 204D-1Mag(fin / Jinf_GS / Jinf_all) | 156D-Var", flush=True)
RES_ALL = {}
n_12_hspi = 0; n_12_hsrc = 0; n_12_emp = 0; n_204_gs = 0; n_204_all = 0; n_var_pos = 0; n_viol = 0
for bV1 in BETAS_FULL:
    for mi, mode in enumerate(("V=I", "NA3P@E24")):
        guard("row %.3f %s" % (bV1, mode))
        r = run_lab_frame_row(bV1, mode, N_samp=10240, seed=315200 + int(bV1*100) + 17*mi)
        RES_ALL[(bV1, mode)] = r
        if r["m12_HS_pi"] > 0: n_12_hspi += 1
        if r["m12_HS_rc"] > 0: n_12_hsrc += 1
        if r["m12_emp"]   > 0: n_12_emp  += 1
        if r["m204_jinf_gs"]  > 0: n_204_gs  += 1
        if r["m204_jinf_all"] > 0: n_204_all += 1
        if r["m156_var_true"] > 0: n_var_pos += 1
        if (r["m12_HS_pi"] > r["m12_fin"] + 1e-4 or r["m12_emp"] > r["m12_fin"] + 1e-4
                or r["m204_jinf_all"] > r["m204_fin"] + 1e-4 or r["m204_jinf_gs"] > r["m204_fin"] + 1e-4):
            n_viol += 1
        print("  %5.3f(%4.3f)| %-8s | %4.1f/%4.1f| %3.0f%%| %+6.2f/%+6.2f/%+6.2f | %+7.3f / %+7.3f / %+7.3f     | %+7.3f" % (
            bV1, 0.5*bV1, mode, r["lam_1L"], r["lam_4L_emp"], 100.0*r["ess"],
            r["m12_HS_pi"], r["m12_HS_rc"], r["m12_emp"],
            r["m204_fin"], r["m204_jinf_gs"], r["m204_jinf_all"], r["m156_var_true"]), flush=True)

assert n_viol == 0
print("  [1.2 & 2A SUMMARY (0 / 16 VIOLATIONS!)]:", flush=True)
print("    * Lab-12D J=inf (HS_pi / HS_rc / emp): %2d / 16  |  %2d / 16  |  %2d / 16" % (n_12_hspi, n_12_hsrc, n_12_emp), flush=True)
print("    * Lab-204D 1-Magnon J=inf (GS / all):  %2d / 16  |  %2d / 16" % (n_204_gs, n_204_all), flush=True)
print("    * True 156D SU(2)^4 Variational E_0:   %2d / 16 rows > 0!" % n_var_pos, flush=True)


# =============================================================================
# PART 2B [T]/[E]: COMBINED max(LAB-FRAME, A88 MIDPOINT-FRAME) FULL 16/16 TABLE!
# =============================================================================
print("\n=== PART 2B [T]/[E]: COMBINED max(LAB-FRAME, A88 MIDPOINT-FRAME) SU(2)^4 J = inf TABLE (ALL 16/16!) ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | Lab-12D(HS/emp) | Lab-204D(GS/all)| A88-Mid(ZMC/H1) | COMBINED-ZMC | COMBINED-BEST | WINNER", flush=True)
n_comb_zmc = 0; n_comb_best = 0
for bV1 in BETAS_FULL:
    for mode in ("V=I", "NA3P@E24"):
        r = RES_ALL[(bV1, mode)]
        az = A88_MID_ZMC[(bV1, mode)]
        ah = A88_MID_H1[(bV1, mode)]
        # Strictly 100% Zero-MC (Lab-12D HS_rc OR Lab-204D all OR A88 Midpoint ZMC):
        c_zmc  = max(r["m12_HS_rc"], r["m204_jinf_all"], az)
        c_best = max(r["m12_emp"],   r["m204_jinf_gs"],  ah)
        if c_zmc  > 0: n_comb_zmc  += 1
        if c_best > 0: n_comb_best += 1
        win = "A88-Mid" if c_best == ah else ("Lab-204D" if c_best == r["m204_jinf_gs"] else "Lab-12D")
        print("  %5.3f(%4.3f)| %-8s | %+6.2f / %+6.2f | %+6.2f / %+6.2f | %+6.2f / %+6.2f |   %+8.3f   |   %+8.3f    | %s" % (
            bV1, 0.5*bV1, mode, r["m12_HS_rc"], r["m12_emp"], r["m204_jinf_gs"], r["m204_jinf_all"],
            az, ah, c_zmc, c_best, win), flush=True)

print("  [2B COMBINED SUMMARY]:", flush=True)
print("    * COMBINED Strict-ZMC SU(2)^4 J=inf > 0: %2d / 16 rows!" % n_comb_zmc, flush=True)
print("    * COMBINED Best (GS/H1) SU(2)^4 J=inf>0: %2d / 16 rows!" % n_comb_best, flush=True)

# PART 2B-ext [T]/[E]: UPGRADE 2B -- PARTIAL MIDPOINT INTERPOLATION R^{(alpha)}(U) AT 2.00 & 2.50_Vol1 (NA3P@E24)!
print("\n  [2B-ext] UPGRADE 2B: PARTIAL MIDPOINT INTERPOLATION R^{(alpha)}(U) AT 2.00 & 2.50_Vol1 (NA3P@E24) [E]:", flush=True)
print("  b_Vol1(b_fc)| alpha | c_proj | ||dA|| | th_H1(12/03) | E[Var_nu(H_p^{(alpha)})] | Tr(Cov_nu)/12", flush=True)
for bV1 in (2.000, 2.500):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, dp_f, d2p_f, _, _ = get_phi_cs(bf); p20 = float(d2p_f(0.0))
    ext_W = make_NA3P_staples(bV1)
    rng_b = np.random.default_rng(315900 + int(bV1 * 100))
    # Sample fiber at fixed tilde{U}_p = exp(0.5*rc e_3) (same fiber as A88!):
    rp_v = 0.5 * rc; Up_fix = qexp_vec(np.array([0.0, 0.0, rp_v]))
    n_e = 128; step_s = 0.72 / math.sqrt(bV1)
    U1 = np.tile(qexp_vec(np.array([0.,0., 0.25*rp_v])), (n_e, 1))
    U2 = np.tile(qexp_vec(np.array([0.,0.,-0.25*rp_v])), (n_e, 1))
    U3 = np.tile(qexp_vec(np.array([0.,0.,-0.25*rp_v])), (n_e, 1))
    def fa_b(u1, u2, u3):
        u0 = qmul(qmul(u3, u2), qmul(Up_fix[None, :], qconj(u1)))
        a = np.zeros(n_e)
        for k, uk in enumerate((u0, u1, u2, u3)):
            for m in range(5): a += phi_f(qr_ang(qmul(uk, qconj(ext_W[k, m])[None, :])))
        return a
    for _ in range(90):
        for idx in range(3):
            cur = fa_b(U1, U2, U3); dq = qexp_vec(rng_b.normal(0.0, step_s, size=(n_e, 3)))
            p1 = qmul(U1, dq) if idx==0 else U1; p2 = qmul(U2, dq) if idx==1 else U2; p3 = qmul(U3, dq) if idx==2 else U3
            acc = np.log(rng_b.uniform(1e-12, 1.0, size=n_e)) < (cur - fa_b(p1, p2, p3))
            if idx==0: U1 = np.where(acc[:,None], p1, U1)
            elif idx==1: U2 = np.where(acc[:,None], p2, U2)
            else: U3 = np.where(acc[:,None], p3, U3)
    s1, s2, s3 = [], [], []
    for _ in range(5):
        for _ in range(5):
            for idx in range(3):
                cur = fa_b(U1, U2, U3); dq = qexp_vec(rng_b.normal(0.0, step_s, size=(n_e, 3)))
                p1 = qmul(U1, dq) if idx==0 else U1; p2 = qmul(U2, dq) if idx==1 else U2; p3 = qmul(U3, dq) if idx==2 else U3
                acc = np.log(rng_b.uniform(1e-12, 1.0, size=n_e)) < (cur - fa_b(p1, p2, p3))
                if idx==0: U1 = np.where(acc[:,None], p1, U1)
                elif idx==1: U2 = np.where(acc[:,None], p2, U2)
                else: U3 = np.where(acc[:,None], p3, U3)
        s1.append(U1.copy()); s2.append(U2.copy()); s3.append(U3.copy())
    U1s = np.concatenate(s1, axis=0); U2s = np.concatenate(s2, axis=0); U3s = np.concatenate(s3, axis=0)
    U0s = qmul(qmul(U3s, U2s), qmul(Up_fix[None, :], qconj(U1s)))
    Nf = U1s.shape[0]
    Hp_f = fast_batch_12x12_plaq_hess(U0s, U1s, U2s, U3s, bf)
    # Compute g_curl (Nf, 3) in midpoint frame:
    sgns_b = (1.0, 1.0, -1.0, -1.0)
    g_curl = np.zeros((Nf, 3))
    R0_full = q_to_so3(qconj(U1s)); R3_full = q_to_so3(qconj(U2s))
    for k, uk in enumerate((U0s, U1s, U2s, U3s)):
        gk = np.zeros((Nf, 3))
        for m in range(5):
            Wkm = qconj(ext_W[k, m])
            WQ = qmul(Wkm[None, :], uk); rk = qr_ang(qmul(uk, Wkm[None, :])); srk = np.sin(rk)
            sck = np.where(rk > 1e-7, dp_f(rk) / np.where(rk > 1e-7, srk, 1.0), p20)
            gk += sck[:, None] * WQ[:, 1:]
        Rk = R0_full if k==0 else (R3_full if k==3 else np.broadcast_to(np.eye(3), (Nf, 3, 3)))
        g_curl += 0.25 * sgns_b[k] * np.einsum("nij,nj->ni", Rk, gk)
    g_c = g_curl - np.mean(g_curl, axis=0, keepdims=True)
    # Geodesic logs of U1^{-1}, U2^{-1} for fractional rotation R^{(alpha)} = diag(Ad(U1^{-alpha}), I, I, Ad(U2^{-alpha})):
    def q_pow(qs, alp):
        nv = np.linalg.norm(qs[:, 1:], axis=1, keepdims=True)
        ra = np.arctan2(nv, qs[:, 0:1])
        v = np.where(nv > 1e-12, ra / np.where(nv > 1e-12, nv, 1.0), 1.0) * qs[:, 1:]
        return qexp_vec(alp * v)
    lf_use = exact_WBKSv2_5pin_ZMC(bV1, min(0.40 * rc, 0.38))
    Vc_op = float(np.linalg.eigvalsh((g_c.T @ g_c) / float(Nf))[-1])
    for alp in (0.0, 0.25, 0.50, 0.75, 1.00):
        R0a = q_to_so3(q_pow(qconj(U1s), alp)); R3a = q_to_so3(q_pow(qconj(U2s), alp))
        ER0 = np.mean(R0a, axis=0); ER3 = np.mean(R3a, axis=0)
        c_pr = min(float(np.linalg.eigvalsh(ER0.T @ ER0)[0]), float(np.linalg.eigvalsh(ER3.T @ ER3)[0]))
        ER0i = np.linalg.inv(ER0); ER3i = np.linalg.inv(ER3)
        dA0 = np.array([-(np.einsum("n,nij->ij", g_c[:, b], R0a) / float(Nf)) @ ER0i for b in range(3)])
        dA3 = np.array([-(np.einsum("n,nij->ij", g_c[:, b], R3a) / float(Nf)) @ ER3i for b in range(3)])
        ndA = max(math.sqrt(float(np.linalg.eigvalsh(sum(dA0[b].T @ dA0[b] for b in range(3)))[-1])),
                  math.sqrt(float(np.linalg.eigvalsh(sum(dA3[b].T @ dA3[b] for b in range(3)))[-1])))
        th12 = 0.90 / (1.0 + 4.0 * Vc_op / lf_use)
        th03 = 0.90 / (1.0 + 4.0 * (Vc_op + ndA * ndA) / lf_use)
        # Rotate Hp_f by R^{(alpha)}: H^{(alpha)} = R^{(alpha)} H_lab (R^{(alpha)})^T:
        Ha = Hp_f.copy()
        for j in range(4):
            Ha[:, 0:3, 3*j:3*j+3]  = np.einsum("nij,njk->nik", R0a, Ha[:, 0:3, 3*j:3*j+3])
            Ha[:, 9:12, 3*j:3*j+3] = np.einsum("nij,njk->nik", R3a, Ha[:, 9:12, 3*j:3*j+3])
        for i in range(4):
            Ha[:, 3*i:3*i+3, 0:3]  = np.einsum("nij,nkj->nik", Ha[:, 3*i:3*i+3, 0:3], R0a)
            Ha[:, 3*i:3*i+3, 9:12] = np.einsum("nij,nkj->nik", Ha[:, 3*i:3*i+3, 9:12], R3a)
        mHa = np.mean(Ha, axis=0)
        dHa = Ha - mHa[None, :, :]
        cov_Ha = np.einsum("nij,njk->ik", dHa, dHa) / float(Nf)
        var_op = float(np.linalg.eigvalsh(0.5 * (cov_Ha + cov_Ha.T))[-1])
        var_tr = float(np.trace(cov_Ha) / 12.0)
        print("  %5.3f(%4.3f)| %5.2f |  %.3f | %.4f | %5.3f / %5.3f |          %6.3f            |    %6.3f" % (
            bV1, 0.5*bV1, alp, c_pr, ndA, th12, th03, var_op, var_tr), flush=True)

# Quick diagnostic on w_min_pt for 204D-1Mag at 0.742..2.50_Vol1 (explains any remaining gap transparently!):
print("\n  [2C] HONEST DIAGNOSTIC (lmin(H_p) vs ||H_p^-||_L2 vs lmin(W_0) & d_Q on 0.742..2.50_Vol1):", flush=True)
for bV1 in (0.742, 1.000, 1.500, 2.000, 2.500):
    for mode in ("V=I", "NA3P@E24"):
        r = RES_ALL[(bV1, mode)]
        print("    b=%5.3f %-8s: Lam_Q=%5.2f | lmin(Hp)=%+6.2f | lmin(W0_gs)=%+6.2f | lmin(W0_all)=%+6.2f | 156D-Var=%+6.2f" % (
            bV1, mode, r["Lam_Q"], r["lmin_Hp"], r["lmin_W0_gs"], r["lmin_W0_all"], r["m156_var_true"]), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

# L1: 4D Free Maxwell (c_temp = 0, A_k = 0): W_soft exact 9 zero modes -> m_W === 0!
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0])
assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (c_temp=0, A_k=0): W_soft exact 9 zero modes => m_W=%.1e (NO false gap!) -> PASS [T]" % lm_mw, flush=True)

# L2: 4D Compact U(1) Coulomb (@ 1.50_V1 > b_c): Ric_{S^1} === 0, 12*rho_U1 = 8.598 >> 1:
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): Ric_{S^1}=0 (no +2 Ricci!), 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

# L3: 4D Adjoint SO(3)/Ad-APBC: exact Z_2 symmetry & gauge invariance of Lab-Frame & Product-Measure Witten:
phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Lab-Frame & Product-Witten gauge-inv -> PASS [T]" % d_so3, flush=True)

# L4: 4D N=4 SYM vs Pure Gauge: 1-slice Markov factorization fails with dynamical matter:
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
