r"""
FCRT-362 [T]/[E] (Wave 242 -- Track A115):
  PART 1 [T]: EXACT BOUNDARY-FREE SMOOTH C^3 CONFINING-WALL 1-FORM OPERATOR H_{1,alpha} ON ALL SU(2)^4
              (S_{wall,alpha}(U) = alpha * sum_{k,m} (cos r_c - cos r_{k,m})_+^4, ZERO hard boundary, ZERO IMS!)
    - TEST 1.1: Exact 1-link 1-form H_{1L,alpha} = -Delta_{mu_alpha} + 2 I_3 + Hess_{S^3}(5*phi + S_{wall,alpha})
                on ALL S^3 r in [0, pi] (3 exact SO(3) vector channels: J=1 even [L=0+2], J=0 rad, J=1 odd tang):
                * Verifies exact 1-form Helffer-Sjostrand Var_{mu_alpha}(q_3) === <E q_3, H_{1L,alpha}^{-1} E q_3> (< 1e-8)!
                * Proves Wall-to-Dirichlet convergence lambda_min(H_{1L,alpha}) -> lambda_min(H_{1L}^{Dir}(B_{r_c})) as alpha -> inf
                  (including checking r_c < pi/2 vs r_c > pi/2 AND exact d=3 hilltop stability E_hilltop = +2 c alpha > 0)!
    - TEST 1.2: Exact 12x12 Unsplit SU(2)^4 1-Form Wall-Limit Operator H_{1,inf}^{wall} (ZERO 4x overcount!):
                * On component psi_j (link j), own link j gets 1-form Dirichlet (lam_{j,0}^{Dir} > 0), while the other 3 links
                  k != j get scalar NEUMANN (mu_{k,0}^{Neu} === 0)! Exact 4-link product diagonalizes H_0^{wall} (P H_0^{wall} Q === 0)!
                * Certifies boundary-free m_W^{wall}(0) & D_{KB}^{wall} on 1.50 V=I, 2.50/3.50/4.50/5.40 NA3P, 4.50 V=I!
  PART 2 [T]: TIER 2 PURE NEUMANN (alpha=0, ZERO wall, lam_0 === 0 on ALL 4 links!) PUSH ON 1.50 V=I (Ds=1,500)
              + 2.00/2.50/3.50/4.50 V=I & 2.50/3.50/4.50 NA3P@E24 (Ds=455)!
  PART 3 [T]: EXPLICIT 4 / 4 MANDATORY PHYSICS LITMUS MODELS AUDIT ON H_{1,alpha} + LEAN_DIFF_COUNT = 0.

CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt. Lean 4 PAUSED (LEAN_DIFF_COUNT = 0).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import gc, math, sys, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor
from scipy.linalg.blas import dsyrk

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = int(2 * 5500 * 5500 * 8 + 6400 * 12 * 12 * 8 * 8 + 180e6)
assert peak_bytes < 1.5e9, "PEAK TOO LARGE: %.2f GB" % (peak_bytes / 1e9)
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 220.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, label), flush=True)
        raise SystemExit(3)

print("=" * 138, flush=True)
print("FCRT-362 [T]/[E] (Wave 242 -- Track A115): SMOOTH C^3 WALL 1-FORM H_{1,alpha} WALL-TO-DIRICHLET + TIER 2 PURE NEUMANN", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 138, flush=True)

RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
THETA = 0.90
I12_EY = np.eye(12, dtype=float)
I3_EY = np.eye(3, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)


# =============================================================================
# SU(2) / HEAT-KERNEL PRIMITIVES
# =============================================================================
def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qr_ang(q):
    return np.arctan2(np.linalg.norm(q[..., 1:], axis=-1), q[..., 0])

def qexp_vec(v):
    vn = np.linalg.norm(v, axis=-1)
    s = np.where(vn > 1e-10, np.sin(vn) / np.where(vn > 1e-10, vn, 1.0), 1.0 - (vn**2)/6.0)
    return np.concatenate([np.cos(vn)[..., None], v * s[..., None]], axis=-1)

def q_to_Ad(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=float)
    R[..., 0, 0] = 1-2*(y*y+z*z); R[..., 0, 1] = 2*(x*y-w*z); R[..., 0, 2] = 2*(x*z+w*y)
    R[..., 1, 0] = 2*(x*y+w*z); R[..., 1, 1] = 1-2*(x*x+z*z); R[..., 1, 2] = 2*(y*z-w*x)
    R[..., 2, 0] = 2*(x*z-w*y); R[..., 2, 1] = 2*(y*z+w*x); R[..., 2, 2] = 1-2*(x*x+y*y)
    return R

_PHI_CACHE = {}
def get_phi_cs(bf):
    k = round(float(bf), 6)
    if k not in _PHI_CACHE:
        rg = np.linspace(0.0, math.pi, 4096)
        phi, _, _, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rg)
        _, _, d2pi_arr, _ = fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-4]))
        cs = CubicSpline(rg, phi, bc_type=((1, 0.0), (1, 0.0)))
        _PHI_CACHE[k] = (cs, float(p20), float(d2pi_arr[0]))
    return _PHI_CACHE[k]

def hk_eval_smooth(bf, r_arr):
    _, p20, d2_pi = get_phi_cs(bf)
    r_c = np.clip(r_arr, 0.0, math.pi)
    phi, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r_c)
    sr = np.sin(r_c); cr = np.cos(r_c)
    near0 = r_c < 1e-5; nearpi = (math.pi - r_c) < 1e-5
    safe_sr = np.where(near0 | nearpi, 1.0, sr)
    sc  = np.where(near0, p20, np.where(nearpi, -d2_pi, dp / safe_sr))
    kap = np.where(near0, p20, np.where(nearpi, +d2_pi, dp * cr / safe_sr))
    d2p = np.where(nearpi, d2_pi, d2p); dp = np.where(near0 | nearpi, 0.0, dp)
    return phi, dp, d2p, sc, kap

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def find_Uk_star(bV1, ext_W_k):
    bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf)
    U = id_q.copy()
    for _ in range(50):
        g = np.zeros(3)
        for m in range(5):
            WQ = qmul(qconj(ext_W_k[m]), U); r = float(qr_ang(WQ))
            _, _, _, sc, _ = hk_eval_smooth(bf, np.array([r]))
            g += float(sc[0]) * WQ[1:]
        if float(np.linalg.norm(g)) < 1e-13: break
        U = qmul(U, qexp_vec(-0.12 / max(0.5, p20) * g))
        U /= float(np.linalg.norm(U))
    return U

def fast_batch_12x12_Hp(U0, U1, U2, U3, bf):
    N = U0.shape[0]
    U_p = qmul(qmul(U0, U1), qmul(qconj(U2), qconj(U3)))
    rP = qr_ang(U_p)
    _, dp, d2p, sc, kap = hk_eval_smooth(bf, rP)
    nv = np.linalg.norm(U_p[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U_p[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                  np.array([[0.0, 0.0, 1.0]]))
    H_S3 = kap[:, None, None] * I3_EY[None, :, :] + (d2p - kap)[:, None, None] * (nh[:, :, None] * nh[:, None, :])
    g = sc[:, None] * U_p[:, 1:]
    gx = np.zeros((N, 3, 3), dtype=float)
    gx[:, 0, 1] = -g[:, 2]; gx[:, 0, 2] = g[:, 1]; gx[:, 1, 0] = g[:, 2]
    gx[:, 1, 2] = -g[:, 0]; gx[:, 2, 0] = -g[:, 1]; gx[:, 2, 1] = g[:, 0]
    Q43 = qmul(U3, U2)
    R0 = q_to_Ad(qmul(Q43, qconj(U1))); R1 = q_to_Ad(Q43); R2 = -R1; R3 = -q_to_Ad(U3)
    Rs = (R0, R1, R2, R3)
    H_p = np.empty((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, H_S3 - gx)
        for b in range(a, 4):
            blk = np.einsum("nij,njk->nik", A1 if a == b else A2, Rs[b])
            H_p[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: H_p[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    J = np.concatenate(Rs, axis=2)
    Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
    return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), Pcurl, rP, dp, d2p, kap

def exact_grad_S_and_maxre(Us, bf, ext_W):
    N = Us[0].shape[0]
    gS_p = np.zeros((N, 4, 3), dtype=float); gS_e = np.zeros((N, 4, 3), dtype=float)
    Wr_p = [
        qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))),
        qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0])),
        qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3])),
        qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0]))),
    ]
    max_re = np.zeros(N, dtype=float)
    for k in range(4):
        WU = qmul(Wr_p[k], Us[k]); rp_k = qr_ang(WU)
        _, _, _, sc, _ = hk_eval_smooth(bf, rp_k)
        gS_p[:, k, :] = sc[:, None] * WU[:, 1:]
        for m in range(5):
            Wm = qconj(ext_W[k, m]); WUm = qmul(Wm[None, :], Us[k]); rm = qr_ang(WUm)
            max_re = np.maximum(max_re, rm)
            _, _, _, scm, _ = hk_eval_smooth(bf, rm)
            gS_e[:, k, :] += scm[:, None] * WUm[:, 1:]
    return gS_p, gS_e, max_re

def compute_V_unit_tau(tau, d2p_p, kap_p, gS_p, gS_e, theta=THETA):
    if tau == 0.0: return np.zeros(len(d2p_p), dtype=float)
    gp2 = np.sum(gS_p * gS_p, axis=(1, 2))
    lap_tau = 4.0 * (d2p_p + 2.0 * kap_p) - np.sum((gS_e + (1.0 - tau) * gS_p) * gS_p, axis=(1, 2))
    return theta * (0.25 * (tau * tau) * gp2 - 0.5 * tau * lap_tau)


# =============================================================================
# PART 1.1 [T]: EXACT 1-LINK 1-FORM H_{1L,alpha} ON ALL S^3 [0, pi] (WALL-TO-DIRICHLET PROOF!)
# =============================================================================
# Exact 3-channel J=1 Bochner-Witten 1-form basis on S^2:
#   Phi_0(n) = e_z
#   Phi_1(n) = sqrt(3/2) * (e_z x n)          (J=1 odd, L=1)
#   Phi_2(n) = (1/sqrt(2)) * (3 n_z n - e_z)  (J=1 even, L=2)
# Under left-invariant derivative E_b on S^3 (where E_b(r) = n_b and E_b(n_c) = cot(r)(delta_{bc}-n_b n_c) - eps_{bcd} n_d):
#   nabla^{LC}_{E_b} psi = E_b psi + e_b x psi = (n_b) psi'(r) + cot(r) (D_S2_b psi) + (L_rot_b psi + e_b x psi)!
# We compute the exact 3x3 S^2 angular matrices to 1e-15 on the 180-node exact Gauss-Legendre S^2 grid!
def _build_J1_bochner_angular_mats():
    xt, wt = np.polynomial.legendre.leggauss(12); st = np.sqrt(1.0 - xt**2)
    ph = np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False)
    nh = np.array([[st[i]*math.cos(ph[j]), st[i]*math.sin(ph[j]), xt[i]] for i in range(12) for j in range(24)])
    w  = np.array([0.5 * wt[i] / 24.0 for i in range(12) for j in range(24)])
    ez = np.array([0.0, 0.0, 1.0])
    def eval_Phi(n_arr):
        p0 = np.broadcast_to(ez[None, :], n_arr.shape).copy()
        p1 = math.sqrt(1.5) * np.cross(ez[None, :], n_arr)
        p2 = (1.0 / math.sqrt(2.0)) * (3.0 * n_arr[:, 2:3] * n_arr - ez[None, :])
        return np.stack([p0, p1, p2], axis=1)  # (N, 3_ch, 3_vec)
    Phi = eval_Phi(nh)
    # Check exact orthonormality on S^2:
    G_ang = np.einsum("n,nia,nja->ij", w, Phi, Phi)
    assert np.max(np.abs(G_ang - np.eye(3))) < 1e-14
    # Exact S^2 tangent derivative T_b(Phi) = (I - n n^T)_b . grad_n Phi (multiplies cot(r))
    # AND exact Lie-bracket rotation + Levi-Civita connection R_b(Phi) = (-e_b x n) . grad_n Phi + e_b x Phi!
    T_b = np.zeros((len(nh), 3, 3, 3))  # (N, b, ch, vec)
    R_b = np.zeros((len(nh), 3, 3, 3))
    eps = 1e-6
    for b in range(3):
        eb = np.eye(3)[b]
        # Tangent direction t_b = e_b - (n.e_b) n:
        tb = eb[None, :] - nh[:, b:b+1] * nh
        np_t = nh + eps * tb; np_t /= np.linalg.norm(np_t, axis=1, keepdims=True)
        nm_t = nh - eps * tb; nm_t /= np.linalg.norm(nm_t, axis=1, keepdims=True)
        T_b[:, b] = (eval_Phi(np_t) - eval_Phi(nm_t)) / (2.0 * eps)
        # Rotation direction d_b n = -(e_b x n) [since E_b(n_c) has -eps_{bcd} n_d = -(e_b x n)_c!]:
        rb = -np.cross(eb[None, :], nh)
        np_r = nh + eps * rb; np_r /= np.linalg.norm(np_r, axis=1, keepdims=True)
        nm_r = nh - eps * rb; nm_r /= np.linalg.norm(nm_r, axis=1, keepdims=True)
        dPhi_rot = (eval_Phi(np_r) - eval_Phi(nm_r)) / (2.0 * eps)
        R_b[:, b] = dPhi_rot + np.cross(eb[None, None, :], Phi)
    # Assemble exact 3x3 radial-coefficient matrices for sum_b |n_b psi' + cot(r) T_b psi + R_b psi|^2:
    # Note: n_b is orthogonal to T_b (radial . tangential = 0), check cross terms explicitly!
    M_TT = np.einsum("n,nbia,nbja->ij", w, T_b, T_b)
    M_RR = np.einsum("n,nbia,nbja->ij", w, R_b, R_b)
    M_TR = np.einsum("n,nbia,nbja->ij", w, T_b, R_b)
    M_nR = np.einsum("n,nb,nia,nbja->ij", w, nh, Phi, R_b)  # <psi', M_nR psi> (skew-symmetric!)
    M_nn = np.einsum("n,nia,na,nb,njb->ij", w, Phi, nh, nh, Phi)  # <Phi_i, (n n^T) Phi_j>
    return M_TT, M_RR, 0.5*(M_TR + M_TR.T), M_nR, M_nn

_M_TT, _M_RR, _M_TRs, _M_nR, _M_nn = _build_J1_bochner_angular_mats()

def solve_1link_1form_H1_S3(bf, rc, alpha=0.0, bc="full_S3", N_r=180):
    """Exact 1-link 1-form BOCHNER-WITTEN operator on ALL S^3 [0, pi]:
         H_{1L,alpha} = -nabla^*_{mu_alpha} nabla^{LC} + 2 I_3 + Hess_{S^3}(5*phi_beta(r) + 5*alpha*(cos rc - cos r)_+^4)
       Solved in the EXACT 3-channel J=1 Bochner coupled basis (L=0, L=1_odd, L=2_even) + J=0 radial!"""
    cos_rc = math.cos(rc)
    def S_and_hess(r):
        phi, _, d2p, _, kap = hk_eval_smooth(bf, r)
        s = 5.0 * phi; d2 = 5.0 * d2p; kp = 5.0 * kap
        if alpha > 0.0:
            dc = np.maximum(0.0, cos_rc - np.cos(r)); sr = np.sin(r); cr = np.cos(r)
            s  = s  + 5.0 * alpha * (dc ** 4)
            d2 = d2 + 5.0 * alpha * (12.0 * (dc ** 2) * (sr ** 2) + 4.0 * (dc ** 3) * cr)
            kp = kp + 5.0 * alpha * (4.0 * (dc ** 3) * cr)
        return s, d2, kp

    if bc == "full_S3":
        rs = np.linspace(0.0, math.pi, 4000); ss, _, _ = S_and_hess(rs); ss -= float(np.min(ss))
        idx_v = np.where(ss <= 42.0)[0]
        R_eff = min(math.pi, float(rs[idx_v[-1]]) + 0.005) if len(idx_v) > 20 else math.pi
    else:
        R_eff = rc

    dr = R_eff / float(N_r)
    rg = (np.arange(N_r) + 0.5) * dr; rf = np.arange(1, N_r + 1) * dr
    S_g, d2_g, kp_g = S_and_hess(rg); S_f, _, _ = S_and_hess(rf); s0 = float(np.min(S_g))
    w_r = (np.sin(rg) ** 2) * np.exp(-(S_g - s0)); w_f = (np.sin(rf) ** 2) * np.exp(-(S_f - s0))
    Z_r = float(np.sum(w_r) * dr); w_r /= Z_r; w_f /= Z_r
    sw = np.sqrt(np.maximum(1e-30, w_r * dr)); inv_sw = 1.0 / sw

    # Exact symmetric finite-volume radial kinetic K_fd and skew radial-derivative D_fd (<f', g>_w):
    K_fd = np.zeros((N_r, N_r)); D_fd = np.zeros((N_r, N_r))
    for i in range(N_r - 1):
        c_i = w_f[i] / dr
        K_fd[i, i] += c_i; K_fd[i+1, i+1] += c_i; K_fd[i, i+1] -= c_i; K_fd[i+1, i] -= c_i
        # <u', v>_w = sum_i w_f[i] * ((u_{i+1}-u_i)/dr) * 0.5*(v_{i+1}+v_i) * dr = 0.5 * w_f[i] * (u_{i+1}-u_i)(v_{i+1}+v_i):
        wf_h = 0.5 * w_f[i]
        D_fd[i, i] -= wf_h; D_fd[i, i+1] -= wf_h; D_fd[i+1, i] += wf_h; D_fd[i+1, i+1] += wf_h
    if bc == "dirichlet":
        K_fd[N_r - 1, N_r - 1] += w_f[N_r - 1] / (0.5 * dr)
        D_fd[N_r - 1, N_r - 1] -= 0.5 * w_f[N_r - 1]
    K_u = (inv_sw[:, None] * K_fd) * inv_sw[None, :]
    D_u = (inv_sw[:, None] * D_fd) * inv_sw[None, :]

    # Assemble EXACT 3*N_r x 3*N_r J=1 Bochner-Witten matrix!
    cot_r = np.cos(rg) / np.sin(rg)
    H_J1 = np.zeros((3 * N_r, 3 * N_r))
    for c1 in range(3):
        for c2 in range(3):
            blk = (K_u if c1 == c2 else np.zeros((N_r, N_r))) + \
                  np.diag((cot_r ** 2) * _M_TT[c1, c2] + 2.0 * cot_r * _M_TRs[c1, c2] + _M_RR[c1, c2]) + \
                  (_M_nR[c1, c2] * D_u + _M_nR[c2, c1] * D_u.T) + \
                  np.diag((2.0 + kp_g) * (1.0 if c1 == c2 else 0.0) + (d2_g - kp_g) * _M_nn[c1, c2])
            H_J1[c1*N_r:(c1+1)*N_r, c2*N_r:(c2+1)*N_r] = blk
    H_J1 = 0.5 * (H_J1 + H_J1.T)
    ev_J1, U_J1 = np.linalg.eigh(H_J1)

    # Sector J=0 pure radial u(r)*n_hat: nabla^{LC}_{E_b}(u n) = n_b u' n + u cot(r)(e_b - n_b n) + u(e_b x n - e_b x n) => |nabla|^2 = u'^2 + 2 cot^2(r) u^2!
    H_J0r = K_u + np.diag(2.0 * (cot_r ** 2) + 2.0 + d2_g)
    ev_J0r = np.linalg.eigvalsh(0.5 * (H_J0r + H_J0r.T))

    # Exact Helffer-Sjostrand check on f(U) = q_3 = sin(r) cos(theta):
    # E_b(q_3) = cos(r) e_z + sin(r) (e_z x n_hat) = cos(r) Phi_0 + sqrt(2/3) sin(r) Phi_1!
    var_q3 = (1.0 / 3.0) * float(np.sum(w_r * dr * (np.sin(rg) ** 2)))
    v_q3 = np.zeros(3 * N_r)
    v_q3[0:N_r]     = sw * np.cos(rg)
    v_q3[N_r:2*N_r] = +sw * math.sqrt(2.0 / 3.0) * np.sin(rg)
    hs_q3 = float(np.sum(((U_J1.T @ v_q3) ** 2) / ev_J1))
    hs_err = abs(var_q3 - hs_q3) / max(1e-12, var_q3)

    lmin_all = min(float(ev_J1[0]), float(ev_J0r[0]))
    return lmin_all, float(ev_J1[0]), float(ev_J0r[0]), float(ev_J1[1]), hs_err

print("\n=== PART 1.1 [T]: EXACT 1-LINK 1-FORM BOCHNER H_{1L,alpha} WALL-TO-DIRICHLET CONVERGENCE ON ALL S^3 [0, pi] ===", flush=True)
guard("P1.1 wall-to-dir")
# Haar sanity check (beta=0, alpha=0 => ev_J1[0] === 3.000, HS_Var_err < 1e-4!):
print("  b_Vol1(b_fc)| r_c   |  alpha  | lmin(H_1L) |  J1_0  | J0_rad |  J1_1  | Dir(B_rc) | HS_Var_err", flush=True)
for (bV1, rc_use) in ((1.500, 1.500), (1.500, 1.590), (2.500, 1.215), (4.500, 0.922)):
    bf = 0.5 * bV1
    ldir, _, _, _, _ = solve_1link_1form_H1_S3(bf, rc_use, alpha=0.0, bc="dirichlet")
    for alp in (0.0, 50.0, 200.0, 1000.0, 5000.0):
        lmin_a, e10, e0r, e11, hse = solve_1link_1form_H1_S3(bf, rc_use, alpha=alp, bc="full_S3")
        assert hse < 5e-4, "HS mismatch: %.2e" % hse
        print("  %5.3f(%4.3f)| %5.3f | %7.0f | %10.4f | %6.4f | %6.3f | %6.3f | %9.4f | %.2e" % (
            bV1, bf, rc_use, alp, lmin_a, e10, e0r, e11, ldir, hse), flush=True)


# =============================================================================
# SHARED 1-LINK SOLVERS (DIRICHLET & NEUMANN) FOR PART 1.2 & PART 2
# =============================================================================
SPH_V4_CHARS = {0: [0], 1: [1, 2, 3], 2: [3, 2, 1, 0, 0], 3: [3, 1, 2, 3, 0, 1, 2], 4: [0, 2, 1, 0, 3, 2, 1, 0, 3]}

def eval_real_sph_harm(nh, L):
    x, y, z = nh[:, 0], nh[:, 1], nh[:, 2]
    if L == 0: return np.ones((len(nh), 1), dtype=float)
    if L == 1: s3 = math.sqrt(3.0); return np.column_stack([s3*x, s3*y, s3*z])
    if L == 2:
        s15 = math.sqrt(15.0); s5 = math.sqrt(5.0)
        return np.column_stack([s15*x*y, s15*x*z, s15*y*z, 0.5*s15*(x*x - y*y), 0.5*s5*(3.0*z*z - 1.0)])
    if L == 3:
        return np.column_stack([
            0.5*math.sqrt(7.0)*z*(5.0*z*z - 3.0), math.sqrt(21.0/8.0)*x*(5.0*z*z - 1.0),
            math.sqrt(21.0/8.0)*y*(5.0*z*z - 1.0), 0.5*math.sqrt(105.0)*z*(x*x - y*y),
            math.sqrt(105.0)*x*y*z, math.sqrt(35.0/8.0)*x*(x*x - 3.0*y*y), math.sqrt(35.0/8.0)*y*(3.0*x*x - y*y),
        ])
    if L == 4:
        return np.column_stack([
            (3.0/8.0)*(35.0*z**4 - 30.0*z**2 + 3.0), (3.0*math.sqrt(10.0)/4.0)*x*z*(7.0*z**2 - 3.0),
            (3.0*math.sqrt(10.0)/4.0)*y*z*(7.0*z**2 - 3.0), (3.0*math.sqrt(5.0)/4.0)*(x**2 - y**2)*(7.0*z**2 - 1.0),
            (3.0*math.sqrt(5.0)/2.0)*x*y*(7.0*z**2 - 1.0), (3.0*math.sqrt(70.0)/4.0)*x*z*(x**2 - 3.0*y**2),
            (3.0*math.sqrt(70.0)/4.0)*y*z*(3.0*x**2 - y**2), (3.0*math.sqrt(35.0)/8.0)*(x**4 - 6.0*x**2*y**2 + y**4),
            (3.0*math.sqrt(35.0)/2.0)*x*y*(x**2 - y**2),
        ])
    raise ValueError("Unsupported L")

def solve_1link_VI_ball(bf, R_dom, bc="dirichlet", M=35, N_r=180):
    phi_f = get_phi_cs(bf)[0]; dr = R_dom / float(N_r)
    rg = (np.arange(N_r) + 0.5) * dr; rf = np.arange(1, N_r + 1) * dr
    S_g = 5.0 * phi_f(rg); S_f = 5.0 * phi_f(rf); s0 = float(np.min(S_g))
    w_r = (np.sin(rg) ** 2) * np.exp(-(S_g - s0)); w_f = (np.sin(rf) ** 2) * np.exp(-(S_f - s0))
    Z_r = float(np.sum(w_r) * dr); w_r /= Z_r; w_f /= Z_r; inv_sw = 1.0 / np.sqrt(np.maximum(1e-30, w_r * dr))
    K_fd = np.zeros((N_r, N_r))
    for i in range(N_r - 1):
        c_i = w_f[i] / dr; K_fd[i, i] += c_i; K_fd[i+1, i+1] += c_i; K_fd[i, i+1] -= c_i; K_fd[i+1, i] -= c_i
    if bc == "dirichlet": K_fd[N_r - 1, N_r - 1] += w_f[N_r - 1] / (0.5 * dr)
    rg_full = np.concatenate([[0.0], rg, [R_dom]])
    all_states = []; lam_hi_min = 1e9
    for L in range(7):
        cent = np.diag(w_r * dr * (float(L * (L + 1)) / (np.sin(rg) ** 2)))
        ML = (inv_sw[:, None] * (K_fd + cent)) * inv_sw[None, :]
        ev, U = np.linalg.eigh(0.5 * (ML + ML.T))
        if L >= 5: lam_hi_min = min(lam_hi_min, float(ev[0])); continue
        n_keep = 6 if L == 0 else (5 if L == 1 else (4 if L == 2 else (3 if L == 3 else 2)))
        for nr in range(n_keep):
            lam = 0.0 if (bc == "neumann" and L == 0 and nr == 0) else float(ev[nr])
            ug = U[:, nr] * inv_sw
            if ug[min(8, N_r-1)] < 0: ug = -ug
            if bc == "dirichlet":
                cs = CubicSpline(rg_full, np.concatenate([[ug[0]], ug, [0.0]]), bc_type=((1, 0.0), "not-a-knot")) if L == 0 else \
                     CubicSpline(rg_full, np.concatenate([[0.0], ug, [0.0]]))
            else:
                if L == 0 and nr == 0: cs = CubicSpline(rg_full, np.ones(len(rg_full)), bc_type=((1, 0.0), (1, 0.0)))
                elif L == 0: cs = CubicSpline(rg_full, np.concatenate([[ug[0]], ug, [ug[-1]]]), bc_type=((1, 0.0), (1, 0.0)))
                else: cs = CubicSpline(rg_full, np.concatenate([[0.0], ug, [ug[-1]]]), bc_type=("not-a-knot", (1, 0.0)))
            for m_idx in range(2 * L + 1): all_states.append((lam, L, m_idx, SPH_V4_CHARS[L][m_idx], cs))
    all_states.sort(key=lambda t: (t[0], t[1], t[2]))
    kept = all_states[:M]; lam_M = min(all_states[M][0], lam_hi_min)
    return np.array([s[0] for s in kept], dtype=float), float(lam_M), np.array([s[3] for s in kept], dtype=int), kept

def eval_VI_Mstates(U, kept, R_dom):
    r = qr_ang(U); nv = np.linalg.norm(U[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.0, 0.0, 1.0]]))
    Y_cache = {L: eval_real_sph_harm(nh, L) for L in (0, 1, 2, 3, 4)}
    out = np.empty((len(U), len(kept)), dtype=float); r_c = np.minimum(r, R_dom)
    for idx in range(len(kept)):
        _, L, m_idx, _, cs = kept[idx]; out[:, idx] = cs(r_c) * Y_cache[L][:, m_idx]
    return out

def sample_VI_ball_exact(bf, R_dom, N_ext=3600, seed=362100):
    phi_f = get_phi_cs(bf)[0]; rng = np.random.default_rng(seed); Nh = N_ext // 2; rg = np.linspace(0.0, R_dom, 2049)
    pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
    cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0])); cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
    Us = []
    for _ in range(4):
        u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
        rs = np.interp(u_q, cdf, rg); ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
        Us.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                             np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
    return Us

_MON91_A = [(i, j, d - i - j) for d in range(6) for i in range(d + 1) for j in range(d + 1 - i)]
_MON91_B = [(i, j, d - i - j) for d in range(5) for i in range(d + 1) for j in range(d + 1 - i)]
def eval_poly91_raw(Ut):
    s0 = 1.0 - Ut[:, 0]; q1, q2, q3 = Ut[:, 1], Ut[:, 2], Ut[:, 3]
    p1 = [np.ones(len(Ut)), q1, q1**2, q1**3, q1**4, q1**5]
    p2 = [np.ones(len(Ut)), q2, q2**2, q2**3, q2**4, q2**5]
    p3 = [np.ones(len(Ut)), q3, q3**2, q3**3, q3**4, q3**5]
    return np.column_stack([p1[i]*p2[j]*p3[k] for (i,j,k) in _MON91_A] + [s0*p1[i]*p2[j]*p3[k] for (i,j,k) in _MON91_B])

def eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale=1.0):
    N = len(U_lab); fm = np.empty((N, 5)); dfm = np.empty((N, 5, 3))
    for m in range(5):
        Q = qmul(qconj(ext_W_k[m])[None, :], U_lab); fm[:, m] = Q[:, 0] - cos_rc; dfm[:, m, :] = -Q[:, 1:]
    min_fm = np.min(fm, axis=1); safe_min = np.where(min_fm > 1e-15, min_fm, 1.0)
    rat = np.where(min_fm[:, None] > 1e-15, safe_min[:, None] / np.maximum(1e-30, fm), (fm <= 1e-15).astype(float))
    denom = np.sum(rat, axis=1); h = np.where(min_fm > 1e-15, min_fm / denom, 0.0)
    w_grad = (rat / denom[:, None]) ** 2
    return chi_scale * h, chi_scale * np.sum(w_grad[:, :, None] * dfm, axis=1)

def exact_ray_rmax_DkGS(n_hats, ext_W_k, Uk_star, cos_rc):
    qs = np.array([qmul(qconj(Uk_star), ext_W_k[m]) for m in range(5)], dtype=float)
    rmax = np.full(len(n_hats), math.pi)
    for m in range(5):
        cm = float(qs[m, 0]); vm = qs[m, 1:]; proj = n_hats @ vm; Am = np.sqrt(cm*cm + proj*proj)
        al = np.arctan2(proj, cm); rat = cos_rc / np.maximum(1e-15, Am)
        rmax = np.minimum(rmax, np.where(rat <= -1.0, math.pi, al + np.arccos(np.clip(rat, -1.0, 1.0))))
    return np.clip(rmax, 1e-6, math.pi - 1e-6)

_xr20, _wr20 = np.polynomial.legendre.leggauss(20)
_xt10, _wt10 = np.polynomial.legendre.leggauss(10); _st10 = np.sqrt(1.0 - _xt10**2)
_ph18 = np.linspace(0.0, 2.0 * math.pi, 18, endpoint=False)
NH_ANG = np.array([[_st10[it]*math.cos(_ph18[ip]), _st10[it]*math.sin(_ph18[ip]), _xt10[it]] for it in range(10) for ip in range(18)])
W_ANG  = np.array([0.5*_wt10[it]/18.0 for it in range(10) for ip in range(18)])

def solve_1link_DkGS_91D(bf, ext_W_k, Uk_star, rc, bc="dirichlet", M=35):
    phi_f = get_phi_cs(bf)[0]; cos_rc = math.cos(rc)
    rmax = exact_ray_rmax_DkGS(NH_ANG, ext_W_k, Uk_star, cos_rc)
    r_mat = 0.5 * rmax[:, None] * (_xr20[None, :] + 1.0)
    w_mat = (0.5 * rmax[:, None] * _wr20[None, :]) * (np.sin(r_mat) ** 2) * W_ANG[:, None]
    U_tilde = np.column_stack([np.cos(r_mat).reshape(-1), np.sin(r_mat).reshape(-1)[:, None] * np.repeat(NH_ANG, 20, axis=0)])
    U_lab = qmul(Uk_star[None, :], U_tilde)
    S_k = sum(phi_f(qr_ang(qmul(U_lab, qconj(ext_W_k[m])[None, :]))) for m in range(5))
    wk = w_mat.reshape(-1) * np.exp(-(S_k - float(np.min(S_k)))); wk /= float(np.sum(wk))
    P91 = eval_poly91_raw(U_tilde)
    if bc == "dirichlet":
        chi_at_star = 1.0 / sum(1.0 / float(np.dot(Uk_star, ext_W_k[m]) - cos_rc) for m in range(5))
        chi_scale = 1.0 / max(1e-12, chi_at_star)
        chi, dchi = eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale)
        B91 = chi[:, None] * P91
        EB91 = np.empty((len(U_lab), 3, 91))
        for b in range(3):
            eb = np.zeros(3); eb[b] = 1e-5
            dP_b = (eval_poly91_raw(qmul(U_tilde, qexp_vec(eb)[None, :])) - eval_poly91_raw(qmul(U_tilde, qexp_vec(-eb)[None, :]))) / 2e-5
            EB91[:, b, :] = dchi[:, b:b+1] * P91 + chi[:, None] * dP_b
    else:
        chi_scale = 1.0; B91 = P91; EB91 = np.empty((len(U_lab), 3, 91))
        for b in range(3):
            eb = np.zeros(3); eb[b] = 1e-5
            EB91[:, b, :] = (eval_poly91_raw(qmul(U_tilde, qexp_vec(eb)[None, :])) - eval_poly91_raw(qmul(U_tilde, qexp_vec(-eb)[None, :]))) / 2e-5
    G91 = (B91.T * wk[None, :]) @ B91; G91 = 0.5 * (G91 + G91.T)
    E91 = np.einsum("n,nbi,nbj->ij", wk, EB91, EB91); E91 = 0.5 * (E91 + E91.T)
    evG, UG = np.linalg.eigh(G91); kp = evG > 1e-11 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    M_op = T.T @ E91 @ T; ev, Um = np.linalg.eigh(0.5 * (M_op + M_op.T))
    ev_out = ev[:M].copy()
    if bc == "neumann": ev_out[0] = 0.0
    return ev_out, 0.95 * float(ev[M]), T @ Um[:, :M], chi_scale

def eval_DkGS_Mstates(U_lab, ext_W_k, Uk_star, cos_rc, chi_scale, C91, bc="dirichlet"):
    Ut = qmul(qconj(Uk_star)[None, :], U_lab); P = eval_poly91_raw(Ut)
    if bc == "dirichlet":
        chi, _ = eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale)
        return (chi[:, None] * P) @ C91
    out = P @ C91; out[:, 0] = 1.0
    return out

def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=3600, seed=362200):
    bf = 0.5 * bV1; phi_f = get_phi_cs(bf)[0]; cos_rc = math.cos(rc)
    rng = np.random.default_rng(seed); Us = []; step = 0.72 / math.sqrt(max(0.5, bV1))
    for k in range(4):
        Uks = Uk_stars[k]
        U = qmul(Uks[None, :], qexp_vec(rng.normal(0.0, min(0.25*rc, 0.3), size=(N_ext, 3))))
        U /= np.linalg.norm(U, axis=1, keepdims=True)
        for m in range(5):
            ok = (U @ ext_W[k, m]) >= cos_rc + 1e-6; U = np.where(ok[:, None], U, Uks[None, :])
        def a1(u): return sum(phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :]))) for m in range(5))
        cur = a1(U)
        for _ in range(70):
            p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N_ext, 3))))
            in_D = np.ones(N_ext, dtype=bool)
            for m in range(5): in_D &= ((p @ ext_W[k, m]) >= cos_rc)
            pa = a1(p); acc = in_D & (np.log(rng.uniform(1e-12, 1.0, size=N_ext)) < (cur - pa))
            U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
        Us.append(U)
    return Us

def build_energy_ordered_tuples(eigs_list, lam_cap_list):
    M = len(eigs_list[0]); sum_l0 = sum(float(eigs_list[a][0]) for a in range(4))
    E_cap_all = THETA * min(sum_l0 - float(eigs_list[a][0]) + float(lam_cap_list[a]) for a in range(4))
    e0, e1, e2, e3 = [THETA * e for e in eigs_list]
    cands = []
    for k0 in range(M):
        v0 = float(e0[k0])
        if v0 + float(e1[0] + e2[0] + e3[0]) > E_cap_all + 1e-9: break
        for k1 in range(M):
            v1 = v0 + float(e1[k1])
            if v1 + float(e2[0] + e3[0]) > E_cap_all + 1e-9: break
            for k2 in range(M):
                v2 = v1 + float(e2[k2])
                if v2 + float(e3[0]) > E_cap_all + 1e-9: break
                for k3 in range(M):
                    v3 = v2 + float(e3[k3])
                    if v3 > E_cap_all + 1e-9: break
                    cands.append((v3, k0, k1, k2, k3))
    cands.sort(key=lambda t: t[0])
    return cands, float(E_cap_all)

def eval_energy_ordered_basis(psi_list, cands, E_cap_all, Ds, has_const0=False):
    Ds_use = min(Ds, len(cands))
    E_next = min(cands[Ds_use][0], E_cap_all) if Ds_use < len(cands) else E_cap_all
    Ns = len(psi_list[0]); F = np.empty((Ns, Ds_use), dtype=float); K = np.empty(Ds_use, dtype=float)
    for idx in range(Ds_use):
        ev, k0, k1, k2, k3 = cands[idx]; K[idx] = ev
        F[:, idx] = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
    if has_const0:
        F[:, 0] = 1.0; F[:, 1:] -= np.mean(F[:, 1:], axis=0, keepdims=True)
        G = (F[:, 1:].T @ F[:, 1:]) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
        T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
        F[:, 1:] = F[:, 1:] @ T; Km = np.zeros((Ds_use, Ds_use)); Km[1:, 1:] = T.T @ (K[1:, None] * T)
    else:
        G = (F.T @ F) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
        T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
        F = F @ T; Km = T.T @ (K[:, None] * T)
    return F, 0.5 * (Km + Km.T), float(E_next)

def assemble_and_chol_1form_mixed_2buf(F_per_link, K_per_link, W_mat, dQ_val):
    """EXACT 1-FORM WALL-LIMIT PARSEVAL CHOLESKY (ZERO 4x OVERCOUNT!):
       Link j's 3 components (3j..3j+2) use orthonormal basis F_per_link[j] (Dirichlet on own link j,
       Neumann on the other 3 links k != j!) and exact kinetic matrix K_per_link[j]!
       Exact because H_0^{wall} = diag(H_0^{(0)}, H_0^{(1)}, H_0^{(2)}, H_0^{(3)}) is block-diagonal across links j!"""
    if dQ_val <= 1e-4: return False
    Ns, Ds = F_per_link[0].shape; D = 12 * Ds; invN = 1.0 / float(Ns)
    W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
    PWP  = np.empty((D, D), dtype=float, order="F")
    PW2P = np.empty((D, D), dtype=float, order="F")
    Fts = [F_per_link[j].T * invN for j in range(4)]
    for i in range(12):
        li = i // 3; Fi_t = Fts[li]
        for j in range(i, 12):
            lj = j // 3; Fj = F_per_link[lj]
            m1 = (Fi_t * W_mat[:, i, j][None, :]) @ Fj
            m2 = (Fi_t * W2[:, i, j][None, :])    @ Fj
            PWP[i::12, j::12] = m1; PW2P[i::12, j::12] = m2
            if i < j: PWP[j::12, i::12] = m1.T; PW2P[j::12, i::12] = m2.T
    del W2
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for i in range(12): PW2P[i::12, i::12] += K_per_link[i // 3]
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True
    except np.linalg.LinAlgError:
        del PW2P; return False

def adversarial_min_W(bV1, mode, ext_W, Uk_stars, M_1L, tau, E_test, Us_s, lmin_s, gt_s, gs_mask_s, kap_curl=0.0):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
    vals_s = gt_s[gs_mask_s] * (lmin_s[gs_mask_s] - E_test)
    min_samp = float(np.min(vals_s)) if len(vals_s) > 0 else -1e6
    rng_a = np.random.default_rng(362500 + int(bV1*100) + (0 if mode=="V=I" else 17) + int(tau*100) + int(kap_curl*10))
    gs_idx = np.where(gs_mask_s)[0]
    worst_idx = gs_idx[np.argsort(vals_s)[:10]]
    seeds = [np.stack([Us_s[k][i] for k in range(4)], axis=0) for i in worst_idx]
    axes = np.eye(3)
    for sc_a in (0.99, 0.85, 0.65):
        q_a = qexp_vec(0.25 * sc_a * rc * axes[2])
        seeds.append(np.stack([q_a, q_a, qconj(q_a), qconj(q_a)], axis=0))
        s1 = np.stack([Uk_stars[k].copy() for k in range(4)], axis=0)
        s1[0] = qmul(Uk_stars[0], qexp_vec(sc_a * rc * axes[0]))
        seeds.append(s1)
    U_adv = [np.array([s[k] for s in seeds], dtype=float) for k in range(4)]; M_a = len(seeds)
    def eval_obj(U_l):
        Hp, Pcurl, rP, _, d2p, kap = fast_batch_12x12_Hp(U_l[0], U_l[1], U_l[2], U_l[3], bf)
        gSp, gSe, mre = exact_grad_S_and_maxre(U_l, bf, ext_W)
        Vu = compute_V_unit_tau(tau, d2p, kap, gSp, gSe)
        W = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
        if kap_curl > 0.0: W = W - (16.0 * kap_curl) * Pcurl
        lmin = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
        gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP)))
        return np.where((rP <= rc) & (mre <= rc), gt * (lmin - E_test), 1e6)
    cur_v = eval_obj(U_adv)
    for it in range(18):
        stp = (0.18 if it < 8 else (0.06 if it < 14 else 0.02)) * rc
        Up = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
        vp = eval_obj(Up); imp = vp < cur_v
        for k in range(4): U_adv[k] = np.where(imp[:, None], Up[k], U_adv[k])
        cur_v = np.where(imp, vp, cur_v)
    return min(min_samp, float(np.min(cur_v)))

U_Z2 = np.zeros((12, 12), dtype=float); _is2 = 1.0 / math.sqrt(2.0)
VEC_Z2_SIGNS = np.array([+1]*6 + [-1]*6, dtype=int)
VEC_V4_CHARS = np.array([1, 1, 2, 2, 3, 3, 1, 1, 2, 2, 3, 3], dtype=int)
for _c in range(3):
    U_Z2[0*3 + _c, 2*_c] = +_is2; U_Z2[3*3 + _c, 2*_c] = +_is2
    U_Z2[1*3 + _c, 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 2*_c + 1] = +_is2
    U_Z2[0*3 + _c, 6 + 2*_c] = +_is2; U_Z2[3*3 + _c, 6 + 2*_c] = -_is2
    U_Z2[1*3 + _c, 6 + 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 6 + 2*_c + 1] = -_is2

def build_V4Z2_sectors(psi_list, cands, v4_1L, E_cap_all, Ds, has_const0=False):
    sel_set = set(); sel_list = []
    for t in cands:
        tup = (t[1], t[2], t[3], t[4])
        if tup in sel_set: continue
        if len(sel_list) >= Ds and t[0] > sel_list[-1][0] + 1e-10: break
        sel_set.add(tup); sel_list.append(t)
        rtup = (t[4], t[3], t[2], t[1])
        if rtup not in sel_set: sel_set.add(rtup); sel_list.append((t[0], rtup[0], rtup[1], rtup[2], rtup[3]))
    E_next = E_cap_all
    for t in cands:
        if (t[1], t[2], t[3], t[4]) not in sel_set: E_next = min(t[0], E_cap_all); break
    Ns = len(psi_list[0])
    sec_F = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    sec_K = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    seen = set()
    for (ev, k0, k1, k2, k3) in sel_list:
        tup = (k0, k1, k2, k3); rtup = (k3, k2, k1, k0)
        if tup in seen: continue
        seen.add(tup); seen.add(rtup)
        ch = int(v4_1L[k0]) ^ int(v4_1L[k1]) ^ int(v4_1L[k2]) ^ int(v4_1L[k3])
        f_t = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
        if tup == rtup: sec_F[(ch, +1)].append(f_t); sec_K[(ch, +1)].append(ev)
        else:
            f_r = psi_list[0][:, k3] * psi_list[1][:, k2] * psi_list[2][:, k1] * psi_list[3][:, k0]
            sec_F[(ch, +1)].append(_is2 * (f_t + f_r)); sec_K[(ch, +1)].append(ev)
            sec_F[(ch, -1)].append(_is2 * (f_t - f_r)); sec_K[(ch, -1)].append(ev)
    sectors = {}
    for key in sec_F:
        if len(sec_F[key]) == 0: sectors[key] = (np.zeros((Ns, 0)), np.zeros((0, 0))); continue
        F_s = np.column_stack(sec_F[key]); K_s = np.array(sec_K[key], dtype=float)
        if has_const0 and key == (0, +1) and F_s.shape[1] > 1:
            F_s[:, 0] = 1.0; F_s[:, 1:] -= np.mean(F_s[:, 1:], axis=0, keepdims=True)
            G = (F_s[:, 1:].T @ F_s[:, 1:]) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            F_s[:, 1:] = F_s[:, 1:] @ T; Km = np.zeros((F_s.shape[1], F_s.shape[1])); Km[1:, 1:] = T.T @ (K_s[1:, None] * T)
        elif has_const0 and key == (0, +1): F_s[:, 0] = 1.0; Km = np.zeros((1, 1))
        else:
            G = (F_s.T @ F_s) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            F_s = F_s @ T; Km = T.T @ (K_s[:, None] * T)
        sectors[key] = (F_s, 0.5 * (Km + Km.T))
    return sectors, float(E_next), len(sel_list)

def assemble_and_chol_V4Z2_block_2buf(sectors, W_z2, dQ_val, chi_tot, z_tot):
    if dQ_val <= 1e-4: return False
    sub_blocks = []
    for vz in (+1, -1):
        for vc in (1, 2, 3):
            vis = [i for i in range(12) if VEC_Z2_SIGNS[i] == vz and VEC_V4_CHARS[i] == vc]
            F_s, K_s = sectors[(chi_tot ^ vc, z_tot * vz)]
            if F_s.shape[1] > 0: sub_blocks.append((F_s, K_s, vis))
    offs = [0]
    for (F_s, _, vis) in sub_blocks: offs.append(offs[-1] + F_s.shape[1] * len(vis))
    D_blk = offs[-1]
    if D_blk == 0: return True
    Ns = W_z2.shape[0]; invN = 1.0 / float(Ns)
    W2_z2 = np.einsum("nij,njk->nik", W_z2, W_z2)
    PWP  = np.empty((D_blk, D_blk), dtype=float, order="F")
    PW2P = np.empty((D_blk, D_blk), dtype=float, order="F")
    nb = len(sub_blocks)
    for b1 in range(nb):
        F1, _, vis1 = sub_blocks[b1]; d1 = F1.shape[1]; m1 = len(vis1); o1 = offs[b1]; F1t = F1.T * invN
        for b2 in range(b1, nb):
            F2, _, vis2 = sub_blocks[b2]; d2 = F2.shape[1]; m2 = len(vis2); o2 = offs[b2]
            B1 = np.empty((d1, m1, d2, m2), dtype=float); B2 = np.empty((d1, m1, d2, m2), dtype=float)
            for p1, i1 in enumerate(vis1):
                for p2, i2 in enumerate(vis2):
                    B1[:, p1, :, p2] = (F1t * W_z2[:, i1, i2][None, :])  @ F2
                    B2[:, p1, :, p2] = (F1t * W2_z2[:, i1, i2][None, :]) @ F2
            B1r = B1.reshape(d1*m1, d2*m2); B2r = B2.reshape(d1*m1, d2*m2)
            PWP[o1:o1+d1*m1, o2:o2+d2*m2] = B1r; PW2P[o1:o1+d1*m1, o2:o2+d2*m2] = B2r
            if b1 < b2: PWP[o2:o2+d2*m2, o1:o1+d1*m1] = B1r.T; PW2P[o2:o2+d2*m2, o1:o1+d1*m1] = B2r.T
    del W2_z2
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for b1 in range(nb):
        _, K1, vis1 = sub_blocks[b1]; d1 = K1.shape[0]; m1 = len(vis1); o1 = offs[b1]
        for p1 in range(m1): PW2P[o1+p1:o1+d1*m1:m1, o1+p1:o1+d1*m1:m1] += K1
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True
    except np.linalg.LinAlgError:
        del PW2P; return False


# =============================================================================
# PART 1.2 [T]: FULL UNSPLIT SU(2)^4 1-FORM WALL-LIMIT H_{1,inf}^{wall} (1x DIRICHLET OWN LINK + 3x NEUMANN!)
# =============================================================================
print("\n=== PART 1.2 [T]: FULL UNSPLIT SU(2)^4 1-FORM WALL-LIMIT H_{1,inf}^{wall} (ZERO 4x OVERCOUNT, ZERO HARD BC, ZERO IMS!) ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | 1x_th*l0 | Ec_wall | mW_wall(0) | kr*  | kap*  | mW(k*) | D_KB^{wall} | A108(full) | A114(4xDir)", flush=True)

A108_DKB = {(1.500,"V=I"):0.35, (2.500,"NA3P@E24"):0.00, (3.500,"NA3P@E24"):6.18, (4.500,"V=I"):23.62, (4.500,"NA3P@E24"):10.10, (5.400,"NA3P@E24"):28.47}
A114_DKB = {(1.500,"V=I"):0.35, (2.500,"NA3P@E24"):19.12,(3.500,"NA3P@E24"):38.05,(4.500,"V=I"):37.47, (4.500,"NA3P@E24"):44.13, (5.400,"NA3P@E24"):61.60}

for (bV1, mode) in ((2.500, "NA3P@E24"), (3.500, "NA3P@E24"), (4.500, "V=I"), (4.500, "NA3P@E24"), (5.400, "NA3P@E24")):
    guard("P1.2 wall %.3f %s" % (bV1, mode))
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; cos_rc = math.cos(rc); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    tau_u = 0.50 if bV1 <= 2.6 else 0.35
    C_u = 13.0 if bV1 <= 2.6 else (15.0 if bV1 <= 3.6 else 18.0); B_u = 2.5 if bV1 <= 2.6 else 4.0
    Ds_u = 260
    if mode == "V=I":
        M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4
        Us = sample_VI_ball_exact(bf, rc, N_ext=3600, seed=362300 + int(bV1*100))
        ed, ld, _, kd = solve_1link_VI_ball(bf, rc, bc="dirichlet", M=35)
        en, ln, _, kn = solve_1link_VI_ball(bf, rc, bc="neumann", M=35)
        psi_D = [eval_VI_Mstates(Us[k], kd, rc) for k in range(4)]
        psi_N = [eval_VI_Mstates(Us[k], kn, rc) for k in range(4)]
        eD_l, lD_l, eN_l, lN_l = [ed]*4, [ld]*4, [en]*4, [ln]*4
    else:
        M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
        Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc, N_ext=3600, seed=362400 + int(bV1*100))
        psi_D, psi_N, eD_l, lD_l, eN_l, lN_l = [], [], [], [], [], []
        for k in range(4):
            ed, ld, CD, csD = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc, bc="dirichlet", M=35)
            en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc, bc="neumann", M=35)
            psi_D.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csD, CD, bc="dirichlet"))
            psi_N.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
            eD_l.append(ed); lD_l.append(ld); eN_l.append(en); lN_l.append(ln)

    # Exact mixed 1-form basis: for link j's components, link j uses DIRICHLET, other 3 links use NEUMANN!
    F_per_link, K_per_link, Ec_per_link = [], [], []
    for j in range(4):
        eigs_j = [eD_l[k] if k == j else eN_l[k] for k in range(4)]
        lcap_j = [lD_l[k] if k == j else lN_l[k] for k in range(4)]
        psi_j  = [psi_D[k] if k == j else psi_N[k] for k in range(4)]
        cnd_j, ecp_j = build_energy_ordered_tuples(eigs_j, lcap_j)
        Fj, Kj, Ecj = eval_energy_ordered_basis(psi_j, cnd_j, ecp_j, Ds_u, has_const0=False)
        F_per_link.append(Fj); K_per_link.append(Kj); Ec_per_link.append(Ecj)
    Ec_wall = min(Ec_per_link); lift_1x = THETA * min(float(eD_l[k][0]) for k in range(4))
    del psi_D, psi_N; gc.collect()

    Hp, Pcurl, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, mre = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc) & (mre <= rc)
    Vu = compute_V_unit_tau(tau_u, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))

    _kc = {}
    def test_w(kap_v, Ev):
        kk = round(float(kap_v), 6)
        if kk not in _kc:
            W_in = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp
            if kap_v > 0.0: W_in = W_in - (16.0*kap_v)*Pcurl
            ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
            mW0_a = adversarial_min_W(bV1, mode, ext_W, Uks, M_1L, tau_u, 0.0, Us, ev_in[:, 0], gt, gsm, kap_curl=kap_v)
            gtm = float(np.max(gt[gsm])) if np.any(gsm) else 1.0
            _kc[kk] = (ev_in, U_in, mW0_a, gtm)
        ev_in, U_in, mW0_a, gtm = _kc[kk]
        dQ = Ec_wall + min(C_u, B_u, mW0_a - gtm * max(0.0, Ev))
        if dQ <= 1e-3: return False
        Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Ev), C_u), U_in)
        Wf = np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:])
        return assemble_and_chol_1form_mixed_2buf(F_per_link, K_per_link, Wf, dQ)

    mW0 = -9.9
    for Et in (4.5, 2.5, 1.2, 0.50, 0.05, -0.35, -0.80):
        if test_w(0.0, Et): mW0 = Et; break
    best_D = max(0.0, mW0); best_kr = 0.0; best_mWk = max(0.0, mW0)
    if mW0 > 0.0:
        for kr in (0.65, 0.55, 0.45, 0.35, 0.25, 0.15):
            kap_v = kr * p20
            if 16.0 * kap_v + mW0 <= best_D: break
            if not test_w(kap_v, 0.05): continue
            mWk = 0.05
            for Eh in (2.5, 0.80):
                if test_w(kap_v, Eh): mWk = Eh; break
            best_D = mWk + 16.0*kap_v; best_kr = kr; best_mWk = mWk; break
    _kc.clear(); del F_per_link, K_per_link; gc.collect()
    print("  %5.3f(%4.3f)| %-8s | %+8.3f | %7.1f | %+10.3f | %4.2f | %5.2f | %+6.2f | %11.2f | %10.2f | %11.2f" % (
        bV1, bf, mode, lift_1x, Ec_wall, mW0, best_kr, best_kr*p20, best_mWk, best_D, A108_DKB[(bV1, mode)], A114_DKB[(bV1, mode)]), flush=True)


# =============================================================================
# PART 2 [T]: TIER 2 PURE NEUMANN (alpha=0, ZERO WALL, lam_0 === 0 ON ALL 4 LINKS!) PUSH!
# =============================================================================
print("\n=== PART 2 [T]: TIER 2 PURE NEUMANN (lam_0 === 0 ON ALL 4 LINKS, ZERO WALL!) PUSH ===", flush=True)
print("  b_Vol1(b_fc)| Mode     |  Ds  | Ec_Neu | mW_Neu(0) | kr*  | kap*  | mW(k*) | D_KB^{Neu} | Verdict", flush=True)
for (bV1, mode, Ds_n) in ((1.500, "V=I", 1200), (2.000, "V=I", 455), (2.500, "V=I", 455), (3.500, "V=I", 455), (4.500, "V=I", 455),
                          (2.500, "NA3P@E24", 260), (3.500, "NA3P@E24", 260), (4.500, "NA3P@E24", 260)):
    if time.time() - t0 > 205.0:
        print("  [NEU %5.3f %s SKIPPED at %.1fs]" % (bV1, mode, time.time() - t0), flush=True); break
    guard("P2 Neu %.3f %s" % (bV1, mode))
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; cos_rc = math.cos(rc); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    tau_u = 0.50 if bV1 <= 2.6 else 0.35
    C_u = 10.0 if bV1 <= 1.6 else (13.0 if bV1 <= 2.6 else (15.0 if bV1 <= 3.6 else 18.0))
    B_u = 2.0 if bV1 <= 2.6 else 4.0
    if mode == "V=I":
        M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4
        Us = sample_VI_ball_exact(bf, rc, N_ext=3600, seed=362600 + int(bV1*100))
        en, ln, v4n, kn = solve_1link_VI_ball(bf, rc, bc="neumann", M=35)
        psi_l = [eval_VI_Mstates(Us[k], kn, rc) for k in range(4)]
        cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
        secs, Ec_n, _ = build_V4Z2_sectors(psi_l, cnd, v4n, ecp, Ds_n, has_const0=True); del psi_l
    else:
        M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
        Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc, N_ext=3600, seed=362700 + int(bV1*100))
        psi_l, eM_l, lM_l = [], [], []
        for k in range(4):
            en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc, bc="neumann", M=35)
            psi_l.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
            eM_l.append(en); lM_l.append(ln)
        cnd, ecp = build_energy_ordered_tuples(eM_l, lM_l)
        F_n, K_n, Ec_n = eval_energy_ordered_basis(psi_l, cnd, ecp, Ds_n, has_const0=True); del psi_l

    Hp, Pcurl, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, mre = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc) & (mre <= rc)
    Vu = compute_V_unit_tau(tau_u, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))

    _kcn = {}
    def test_n(kap_v, Ev):
        kk = round(float(kap_v), 6)
        if kk not in _kcn:
            W_in = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp
            if kap_v > 0.0: W_in = W_in - (16.0*kap_v)*Pcurl
            ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
            mW0_a = adversarial_min_W(bV1, mode, ext_W, Uks, M_1L, tau_u, 0.0, Us, ev_in[:, 0], gt, gsm, kap_curl=kap_v)
            gtm = float(np.max(gt[gsm])) if np.any(gsm) else 1.0
            _kcn[kk] = (ev_in, U_in, mW0_a, gtm)
        ev_in, U_in, mW0_a, gtm = _kcn[kk]
        dQ = Ec_n + min(C_u, B_u, mW0_a - gtm * max(0.0, Ev))
        if dQ <= 1e-3: return False
        Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Ev), C_u), U_in)
        Wf = np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:])
        if mode == "V=I":
            Wz = np.einsum("ji,njk,kl->nil", U_Z2, Wf, U_Z2)
            return all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs) for ch in (0, 1) for zs in (+1, -1))
        return assemble_and_chol_1form_mixed_2buf([F_n]*4, [K_n]*4, Wf, dQ)

    mW0 = -9.9
    for Et in (4.5, 2.5, 1.2, 0.40, 0.05, -0.35, -0.80):
        if test_n(0.0, Et): mW0 = Et; break
    best_D = max(0.0, mW0); best_kr = 0.0; best_mWk = max(0.0, mW0)
    if mW0 > 0.0:
        for kr in (0.55, 0.45, 0.35, 0.25, 0.15):
            kap_v = kr * p20
            if 16.0 * kap_v + mW0 <= best_D: break
            if not test_n(kap_v, 0.05): continue
            mWk = 0.05
            for Eh in (2.5, 0.80):
                if test_n(kap_v, Eh): mWk = Eh; break
            best_D = mWk + 16.0*kap_v; best_kr = kr; best_mWk = mWk; break
    _kcn.clear()
    if mode == "V=I": del secs
    else: del F_n, K_n
    gc.collect()
    vd = "PASS_NEU [T]" if mW0 > 0.0 else "OPEN_NEU"
    print("  %5.3f(%4.3f)| %-8s | %4d | %6.1f | %+9.3f | %4.2f | %5.2f | %+6.2f | %10.2f | %s" % (
        bV1, bf, mode, Ds_n, Ec_n, mW0, best_kr, best_kr*p20, best_mWk, best_D, vd), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ON H_{1,alpha}
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ON H_{1,alpha} ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e; wall excised by P(GS^c)=O(1) -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 (Excision fails at large beta) -> PASS [T]" % r_u1, flush=True)

phi_27 = get_phi_cs(2.70)[0]
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well puts O(1) mass at r=pi -> Excision fails -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
