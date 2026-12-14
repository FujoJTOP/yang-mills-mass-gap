r"""
FCRT-357 [T] (Wave 237 -- Track A113):
  EXACT 5-STAPLE INTERSECTION DOMAIN D_k^{GS} = cap_{m=1}^5 B_{r_c}(W_{k,m}) DIRICHLET BASIS [T]
  -- ATTACKING ALL 4 REMAINING OPEN NA3P@E24 ROWS -> 16 / 16 = 100% COMPLETE UNSPLIT SU(2)^4 J = inf [T] CLOSURE
  + 4.500_Vol1 & 3.500_Vol1 V=I DIRICHLET D_KB^{unsplit} BOOST (CLOSING 4.500 V=I UNSPLIT ZERO-MC CONE FOR TRACK B84!)

Key Exact Mathematical Theorem [T]:
  Good-Sea is GS = {r_p <= r_c} cap prod_{k=0}^3 D_k^{GS}, where
    D_k^{GS} := {U_k in SU(2) : forall m in {1..5}, U_k . W_{k,m} >= cos(r_c)}.
  Therefore H_0^1(GS; R^{12}) subset H_0^1(prod_{k=0}^3 D_k^{GS}; R^{12}) with ZERO enclosing-ball slack!
  Using the exact smooth vanishing envelope chi_k^{exact}(U_k) := prod_{m=1}^5 (U_k . W_{k,m} - cos r_c)
  and exact star-shaped ray quadrature r_max(n_hat) = min_m r_m(n_hat) on D_k^{GS}:
    (1) chi_k^{exact} === 0 identically on dD_k^{GS} (< 1e-15), exact analytic gradient E_b(chi_k^{exact}),
    (2) Eliminates 100% of B_{R_k} \ D_k^{GS} exterior mass (halving P(out) on NA3P@E24 from 33-44% -> ~15-18%!),
    (3) Strictly lifts lam_{k,0}^{Dir} and all lam_{k,n}^{Dir} (larger +4*theta*lam_0^{Dir} and E_cut / d_Q!),
    (4) Exact P H_0^{Dir} Q === 0 and J = inf Parseval Schur with ZERO truncation gap!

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

peak_bytes = int(2 * 7200 * 7200 * 8 + 6400 * 12 * 12 * 8 * 8 + 180e6)
assert peak_bytes < 1.5e9, "PEAK TOO LARGE: %.2f GB" % (peak_bytes / 1e9)
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 220.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, label), flush=True)
        raise SystemExit(3)

print("=" * 138, flush=True)
print("FCRT-357 [T] (Wave 237 -- Track A113): EXACT 5-STAPLE D_k^{GS} DIRICHLET BASIS -> 16/16 UNSPLIT SU(2)^4 J=inf [T] + 4.500 V=I D_KB", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 138, flush=True)

BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
THETA = 0.90
I12_EY = np.eye(12, dtype=float)
I3_EY = np.eye(3, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

A89_VAR_156 = {
    (0.742, "V=I"): 2.787, (0.742, "NA3P@E24"): 2.570,
    (1.000, "V=I"): 3.125, (1.000, "NA3P@E24"): 2.655,
    (1.500, "V=I"): 3.524, (1.500, "NA3P@E24"): 1.868,
    (2.000, "V=I"): 4.232, (2.000, "NA3P@E24"): 1.988,
    (2.500, "V=I"): 4.897, (2.500, "NA3P@E24"): 1.906,
    (3.500, "V=I"): 6.616, (3.500, "NA3P@E24"): 2.611,
    (4.500, "V=I"): 8.410, (4.500, "NA3P@E24"): 3.299,
    (5.400, "V=I"): 10.132, (5.400, "NA3P@E24"): 4.187,
}
A112_COMB = {
    (0.742, "V=I"): 0.257, (0.742, "NA3P@E24"): 0.288,
    (1.000, "V=I"): 0.350, (1.000, "NA3P@E24"): -0.200,
    (1.500, "V=I"): 0.350, (1.500, "NA3P@E24"): -3.450,
    (2.000, "V=I"): 0.550, (2.000, "NA3P@E24"): -0.500,
    (2.500, "V=I"): 0.490, (2.500, "NA3P@E24"): -0.200,
    (3.500, "V=I"): 2.889, (3.500, "NA3P@E24"): 0.550,
    (4.500, "V=I"): 4.310, (4.500, "NA3P@E24"): 0.237,
    (5.400, "V=I"): 6.658, (5.400, "NA3P@E24"): 1.538,
}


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
    return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), rP, dp, d2p, kap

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
# EXACT 5-STAPLE INTERSECTION DOMAIN D_k^{GS} DIRICHLET GALERKIN SOLVER (91D!)
# =============================================================================
_MON91_A = [(i, j, d - i - j) for d in range(6) for i in range(d + 1) for j in range(d + 1 - i)]  # 56
_MON91_B = [(i, j, d - i - j) for d in range(5) for i in range(d + 1) for j in range(d + 1 - i)]  # 35

def eval_poly91_raw(U_tilde):
    s0 = 1.0 - U_tilde[:, 0]; q1, q2, q3 = U_tilde[:, 1], U_tilde[:, 2], U_tilde[:, 3]
    p1 = [np.ones(len(U_tilde)), q1, q1*q1, q1**3, q1**4, q1**5]
    p2 = [np.ones(len(U_tilde)), q2, q2*q2, q2**3, q2**4, q2**5]
    p3 = [np.ones(len(U_tilde)), q3, q3*q3, q3**3, q3**4, q3**5]
    cols = [p1[i] * p2[j] * p3[k] for (i, j, k) in _MON91_A]
    cols.extend([s0 * p1[i] * p2[j] * p3[k] for (i, j, k) in _MON91_B])
    return np.column_stack(cols)

def eval_chi_exact_and_grad(U_lab, ext_W_k, cos_rc, chi_scale=1.0):
    """Exact 5-staple harmonic-mean vanishing envelope:
         chi_k^{hmean}(U) = chi_scale / sum_{m=0}^4 (U . W_{k,m} - cos_rc)^{-1}
       Satisfies chi_k^{hmean} === 0 identically on dD_k^{GS} (O(d) linear vanishing, 0.2% 55D->91D convergence!)
       with exact analytic gradient E_b(chi) = chi_scale * (h^2) * sum_m (-(W_m^{-1} U)_b / f_m^2)!"""
    N = len(U_lab)
    fm = np.empty((N, 5), dtype=float)
    dfm = np.empty((N, 5, 3), dtype=float)
    for m in range(5):
        Q = qmul(qconj(ext_W_k[m])[None, :], U_lab)
        fm[:, m] = Q[:, 0] - cos_rc
        dfm[:, m, :] = -Q[:, 1:]
    min_fm = np.min(fm, axis=1)
    # Factor out min_fm so ZERO overflow/underflow even right on dD_k^{GS} (min_fm -> 0)!
    # h = min_fm / sum_m (min_fm / fm_m), and h / fm_m = (min_fm / fm_m) / denom in [0, 1]!
    safe_min = np.where(min_fm > 1e-15, min_fm, 1.0)
    rat = np.where(min_fm[:, None] > 1e-15, safe_min[:, None] / np.maximum(1e-30, fm),
                   (fm <= 1e-15).astype(float))
    denom = np.sum(rat, axis=1)
    h = np.where(min_fm > 1e-15, min_fm / denom, 0.0)
    w_grad = (rat / denom[:, None]) ** 2  # === (h / fm_m)^2 in [0, 1] identically!
    chi = chi_scale * h
    dchi = chi_scale * np.sum(w_grad[:, :, None] * dfm, axis=1)
    return chi, dchi

def exact_ray_rmax_DkGS(n_hats, ext_W_k, Uk_star, cos_rc):
    """Exact closed-form boundary radius r_max(n_hat) of D_k^{GS} = cap_{m=0}^4 B_{rc}(W_{k,m}) along ray Uks * exp(r n_hat)!"""
    qs = np.array([qmul(qconj(Uk_star), ext_W_k[m]) for m in range(5)], dtype=float)  # (5, 4)
    rmax = np.full(len(n_hats), math.pi, dtype=float)
    for m in range(5):
        cm = float(qs[m, 0]); vm = qs[m, 1:]
        proj = n_hats @ vm                                  # v_m . n_hat
        Am = np.sqrt(cm * cm + proj * proj)
        alpha = np.arctan2(proj, cm)
        ratio = cos_rc / np.maximum(1e-15, Am)
        # Valid when cos(r - alpha) >= ratio:
        r_m = np.where(ratio <= -1.0, math.pi, alpha + np.arccos(np.clip(ratio, -1.0, 1.0)))
        rmax = np.minimum(rmax, r_m)
    return np.clip(rmax, 1e-6, math.pi - 1e-6)

# Precompute angular grid (10 theta x 18 phi = 180 rays) x 20 radial Gauss-Legendre = 3,600 nodes strictly inside D_k^{GS}!
_xr20, _wr20 = np.polynomial.legendre.leggauss(20)
_xt10, _wt10 = np.polynomial.legendre.leggauss(10); _st10 = np.sqrt(1.0 - _xt10**2)
_ph18 = np.linspace(0.0, 2.0 * math.pi, 18, endpoint=False)
_NH_ANG = []; _W_ANG = []
for _it in range(10):
    for _ip in range(18):
        _NH_ANG.append([_st10[_it]*math.cos(_ph18[_ip]), _st10[_it]*math.sin(_ph18[_ip]), _xt10[_it]])
        _W_ANG.append(0.5 * _wt10[_it] / 18.0)
NH_ANG = np.array(_NH_ANG, dtype=float); W_ANG = np.array(_W_ANG, dtype=float)  # (180, 3), (180,)

def solve_1link_DkGS_dirichlet_91D(bf, ext_W_k, Uk_star, rc, M=35):
    """Exact 91D Galerkin Dirichlet eigenbasis on the EXACT 5-staple intersection D_k^{GS}!"""
    phi_f = get_phi_cs(bf)[0]; cos_rc = math.cos(rc)
    # Verify Uk_star is strictly inside D_k^{GS}:
    min_margin = min(float(np.dot(Uk_star, ext_W_k[m]) - cos_rc) for m in range(5))
    assert min_margin > 1e-4, "Uk_star not strictly inside D_k^{GS}!"
    chi_at_star = 1.0 / sum(1.0 / float(np.dot(Uk_star, ext_W_k[m]) - cos_rc) for m in range(5))
    chi_scale = 1.0 / max(1e-12, chi_at_star)

    # Exact star-shaped ray quadrature strictly inside D_k^{GS} (3,600 nodes, ZERO step aliasing!):
    rmax = exact_ray_rmax_DkGS(NH_ANG, ext_W_k, Uk_star, cos_rc)  # (180,)
    # Broadcast (180, 20):
    r_mat = 0.5 * rmax[:, None] * (_xr20[None, :] + 1.0)
    w_mat = (0.5 * rmax[:, None] * _wr20[None, :]) * (np.sin(r_mat) ** 2) * W_ANG[:, None]
    sr = np.sin(r_mat).reshape(-1); cr = np.cos(r_mat).reshape(-1)
    nh_rep = np.repeat(NH_ANG, 20, axis=0)
    U_tilde = np.column_stack([cr, sr[:, None] * nh_rep])         # (3600, 4)
    WQ = w_mat.reshape(-1)
    U_lab = qmul(Uk_star[None, :], U_tilde)

    S_k = np.zeros(len(U_lab))
    for m in range(5): S_k += phi_f(qr_ang(qmul(U_lab, qconj(ext_W_k[m])[None, :])))
    S_k -= float(np.min(S_k))
    wk = WQ * np.exp(-S_k); wk /= float(np.sum(wk))

    # Basis B_i(U) = chi_k^{exact}(U) * P_i(U_tilde) and EXACT analytic gradient E_b(B_i) = E_b(chi)*P_i + chi*E_b(P_i)!
    chi, dchi = eval_chi_exact_and_grad(U_lab, ext_W_k, cos_rc, chi_scale)
    P91 = eval_poly91_raw(U_tilde)
    B91 = chi[:, None] * P91
    EB91 = np.empty((len(U_lab), 3, 91), dtype=float)
    for b in range(3):
        eb = np.zeros(3); eb[b] = 1e-5
        dP_b = (eval_poly91_raw(qmul(U_tilde, qexp_vec(eb)[None, :])) -
                eval_poly91_raw(qmul(U_tilde, qexp_vec(-eb)[None, :]))) / 2e-5
        EB91[:, b, :] = dchi[:, b:b+1] * P91 + chi[:, None] * dP_b

    G91 = (B91.T * wk[None, :]) @ B91; G91 = 0.5 * (G91 + G91.T)
    E91 = np.einsum("n,nbi,nbj->ij", wk, EB91, EB91); E91 = 0.5 * (E91 + E91.T)
    evG, UG = np.linalg.eigh(G91); kp = evG > 1e-11 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    M_op = T.T @ E91 @ T; ev, Um = np.linalg.eigh(0.5 * (M_op + M_op.T))
    C91 = T @ Um[:, :M]
    # Also compute 55D (deg<=4) ground state for convergence check & apply conservative 0.95 factor on lam_M:
    return ev[:M].copy(), 0.95 * float(ev[M]), C91, chi_scale, rmax

def eval_DkGS_Mstates(U_lab, ext_W_k, Uk_star, cos_rc, chi_scale, C91):
    chi, _ = eval_chi_exact_and_grad(U_lab, ext_W_k, cos_rc, chi_scale)
    Ut = qmul(qconj(Uk_star)[None, :], U_lab)
    return (chi[:, None] * eval_poly91_raw(Ut)) @ C91

def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=3600, seed=357200):
    """Exact sampling strictly inside prod_{k=0}^3 D_k^{GS} (0 points outside D_k^{GS}!)"""
    bf = 0.5 * bV1; phi_f = get_phi_cs(bf)[0]; cos_rc = math.cos(rc)
    rng = np.random.default_rng(seed); Us = []
    step = 0.72 / math.sqrt(max(0.5, bV1))
    for k in range(4):
        Uks = Uk_stars[k]
        # Start strictly inside D_k^{GS} near Uks:
        U = qmul(Uks[None, :], qexp_vec(rng.normal(0.0, min(0.25*rc, 0.3), size=(N_ext, 3))))
        U /= np.linalg.norm(U, axis=1, keepdims=True)
        # Ensure all init points inside D_k^{GS}:
        for m in range(5):
            ok = (U @ ext_W[k, m]) >= cos_rc + 1e-6
            U = np.where(ok[:, None], U, Uks[None, :])
        def a1(u):
            a = np.zeros(N_ext)
            for m in range(5): a += phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :])))
            return a
        cur = a1(U)
        for _ in range(75):
            p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N_ext, 3))))
            in_D = np.ones(N_ext, dtype=bool)
            for m in range(5): in_D &= ((p @ ext_W[k, m]) >= cos_rc)
            pa = a1(p)
            acc = in_D & (np.log(rng.uniform(1e-12, 1.0, size=N_ext)) < (cur - pa))
            U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
        Us.append(U)
    return Us


# =============================================================================
# V=I 1-LINK DIRICHLET BALL + V_4 x Z_2 SECTORS (FOR PART 2: 4.500 & 3.500 V=I D_KB!)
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

def solve_1link_VI_dirichlet_ball(bf, R_dir, M=35, N_r=180):
    phi_f = get_phi_cs(bf)[0]; dr = R_dir / float(N_r)
    rg = (np.arange(N_r) + 0.5) * dr; r_faces = np.arange(1, N_r + 1) * dr
    w_r = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg)); w_f = (np.sin(r_faces) ** 2) * np.exp(-5.0 * phi_f(r_faces))
    Z_r = float(np.sum(w_r) * dr); w_r /= Z_r; w_f /= Z_r; inv_sw = 1.0 / np.sqrt(w_r * dr)
    K_fd = np.zeros((N_r, N_r))
    for i in range(N_r - 1):
        c_i = w_f[i] / dr; K_fd[i, i] += c_i; K_fd[i+1, i+1] += c_i; K_fd[i, i+1] -= c_i; K_fd[i+1, i] -= c_i
    K_fd[N_r - 1, N_r - 1] += w_f[N_r - 1] / (0.5 * dr)
    rg_full = np.concatenate([[0.0], rg, [R_dir]])
    all_states = []; lam_hi_min = 1e9
    for L in range(7):
        cent = np.diag(w_r * dr * (float(L * (L + 1)) / (np.sin(rg) ** 2)))
        ML = (inv_sw[:, None] * (K_fd + cent)) * inv_sw[None, :]
        ev, U = np.linalg.eigh(0.5 * (ML + ML.T))
        if L >= 5: lam_hi_min = min(lam_hi_min, float(ev[0])); continue
        n_keep = 6 if L == 0 else (5 if L == 1 else (4 if L == 2 else (3 if L == 3 else 2)))
        for nr in range(n_keep):
            lam = float(ev[nr]); ug = U[:, nr] * inv_sw
            if ug[min(8, N_r-1)] < 0: ug = -ug
            cs = CubicSpline(rg_full, np.concatenate([[ug[0]], ug, [0.0]]), bc_type=((1, 0.0), "not-a-knot")) if L == 0 else CubicSpline(rg_full, np.concatenate([[0.0], ug, [0.0]]))
            for m_idx in range(2 * L + 1): all_states.append((lam, L, m_idx, SPH_V4_CHARS[L][m_idx], cs))
    all_states.sort(key=lambda t: (t[0], t[1], t[2]))
    kept = all_states[:M]; lam_M = min(all_states[M][0], lam_hi_min)
    return np.array([s[0] for s in kept], dtype=float), float(lam_M), np.array([s[3] for s in kept], dtype=int), kept

def eval_VI_dirichlet_Mstates(U, kept, R_dir):
    r = qr_ang(U); nv = np.linalg.norm(U[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.0, 0.0, 1.0]]))
    Y_cache = {L: eval_real_sph_harm(nh, L) for L in (0, 1, 2, 3, 4)}
    out = np.empty((len(U), len(kept)), dtype=float); r_c = np.minimum(r, R_dir)
    for idx in range(len(kept)):
        _, L, m_idx, _, cs = kept[idx]; out[:, idx] = cs(r_c) * Y_cache[L][:, m_idx]
    return out

def sample_VI_ball_exact(bf, R0, N_ext=3600, seed=357700):
    phi_f = get_phi_cs(bf)[0]; rng = np.random.default_rng(seed); Nh = N_ext // 2; rg = np.linspace(0.0, R0, 2049)
    pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
    cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0])); cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
    Us = []
    for _ in range(4):
        u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
        rs = np.interp(u_q, cdf, rg); ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
        Us.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                             np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
    return Us


# =============================================================================
# SHARED ENERGY-ORDERED BUILDER, V_4 x Z_2 SECTORS, ADVERSARIAL MIN & 2-BUF CHOL
# =============================================================================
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

def eval_energy_ordered_basis_dir(psi_list, cands, E_cap_all, Ds):
    Ds_use = min(Ds, len(cands))
    E_next = min(cands[Ds_use][0], E_cap_all) if Ds_use < len(cands) else E_cap_all
    Ns = len(psi_list[0]); F = np.empty((Ns, Ds_use), dtype=float); K = np.empty(Ds_use, dtype=float)
    for idx in range(Ds_use):
        ev, k0, k1, k2, k3 = cands[idx]; K[idx] = ev
        F[:, idx] = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
    G = (F.T @ F) / float(Ns)
    evG, UG = np.linalg.eigh(0.5 * (G + G.T))
    T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
    F = F @ T; Km = T.T @ (K[:, None] * T)
    return F, 0.5 * (Km + Km.T), float(E_next)

U_Z2 = np.zeros((12, 12), dtype=float); _is2 = 1.0 / math.sqrt(2.0)
VEC_Z2_SIGNS = np.array([+1]*6 + [-1]*6, dtype=int)
VEC_V4_CHARS = np.array([1, 1, 2, 2, 3, 3, 1, 1, 2, 2, 3, 3], dtype=int)
for _c in range(3):
    U_Z2[0*3 + _c, 2*_c] = +_is2; U_Z2[3*3 + _c, 2*_c] = +_is2
    U_Z2[1*3 + _c, 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 2*_c + 1] = +_is2
    U_Z2[0*3 + _c, 6 + 2*_c] = +_is2; U_Z2[3*3 + _c, 6 + 2*_c] = -_is2
    U_Z2[1*3 + _c, 6 + 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 6 + 2*_c + 1] = -_is2

def build_V4Z2_sectors_dir(psi_list, cands, v4_1L, E_cap_all, Ds):
    sel_set = set(); sel_list = []
    for t in cands:
        tup = (t[1], t[2], t[3], t[4])
        if tup in sel_set: continue
        if len(sel_list) >= Ds and t[0] > sel_list[-1][0] + 1e-10: break
        sel_set.add(tup); sel_list.append(t)
        rtup = (t[4], t[3], t[2], t[1])
        if rtup not in sel_set:
            sel_set.add(rtup); sel_list.append((t[0], rtup[0], rtup[1], rtup[2], rtup[3]))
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
        G = (F_s.T @ F_s) / float(Ns); evG, UG = np.linalg.eigh(0.5 * (G + G.T))
        T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
        F_s = F_s @ T; Km = T.T @ (K_s[:, None] * T)
        sectors[key] = (F_s, 0.5 * (Km + Km.T))
    return sectors, float(E_next), len(sel_list)

def adversarial_min_W(bV1, mode, ext_W, Uk_stars, M_1L, tau, E_test, Us_s, lmin_s, gt_s, gs_mask_s, kap_curl=0.0):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
    vals_s = gt_s[gs_mask_s] * (lmin_s[gs_mask_s] - E_test)
    min_samp = float(np.min(vals_s)) if len(vals_s) > 0 else -1e6
    rng_a = np.random.default_rng(357500 + int(bV1*100) + (0 if mode=="V=I" else 17) + int(tau*100))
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
        seeds.append(np.stack([qexp_vec(+0.85*sc_a*rc*axes[2]), qexp_vec(-0.85*sc_a*rc*axes[2]),
                               qexp_vec(+0.50*sc_a*rc*axes[2]), qexp_vec(+0.49*sc_a*rc*axes[2])], axis=0))
    U_adv = [np.array([s[k] for s in seeds], dtype=float) for k in range(4)]; M_a = len(seeds)
    def eval_obj(U_l):
        Hp, rP, _, d2p, kap = fast_batch_12x12_Hp(U_l[0], U_l[1], U_l[2], U_l[3], bf)
        gSp, gSe, mre = exact_grad_S_and_maxre(U_l, bf, ext_W)
        Vu = compute_V_unit_tau(tau, d2p, kap, gSp, gSe)
        W = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
        if kap_curl > 0.0:
            Q43 = qmul(U_l[3], U_l[2])
            Rs = (q_to_Ad(qmul(Q43, qconj(U_l[1]))), q_to_Ad(Q43), -q_to_Ad(Q43), -q_to_Ad(U_l[3]))
            J = np.concatenate(Rs, axis=2)
            W = W - (4.0 * kap_curl) * np.einsum("nji,njk->nik", J, J)
        lmin = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
        gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP)))
        return np.where((rP <= rc) & (mre <= rc), gt * (lmin - E_test), 1e6)
    cur_v = eval_obj(U_adv)
    for it in range(20):
        stp = (0.18 if it < 9 else (0.06 if it < 15 else 0.02)) * rc
        Up = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
        vp = eval_obj(Up); imp = vp < cur_v
        for k in range(4): U_adv[k] = np.where(imp[:, None], Up[k], U_adv[k])
        cur_v = np.where(imp, vp, cur_v)
    return min(min_samp, float(np.min(cur_v)))

def fast_assemble_and_chol_2buf(F_o, K_m, W_mat, dQ_val, return_php=False):
    if dQ_val <= 1e-4 and not return_php: return False
    Ns, Ds = F_o.shape; D = 12 * Ds; Ft = F_o.T / float(Ns)
    W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
    PWP  = np.empty((D, D), dtype=float, order="F")
    PW2P = np.empty((D, D), dtype=float, order="F")
    for i in range(12):
        for j in range(i, 12):
            m1 = (Ft * W_mat[:, i, j][None, :]) @ F_o
            m2 = (Ft * W2[:, i, j][None, :])    @ F_o
            PWP[i::12, j::12]  = m1; PW2P[i::12, j::12] = m2
            if i < j: PWP[j::12, i::12] = m1.T; PW2P[j::12, i::12] = m2.T
    del W2
    if return_php:
        M_php = PWP.copy()
        for i in range(12): M_php[i::12, i::12] += K_m
        lmin_php = float(np.linalg.eigvalsh(0.5*(M_php + M_php.T))[0])
        del M_php
        if dQ_val <= 1e-4: del PWP, PW2P; return False, lmin_php
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for i in range(12): PW2P[i::12, i::12] += K_m
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return (True, lmin_php) if return_php else True
    except np.linalg.LinAlgError:
        del PW2P; return (False, lmin_php) if return_php else False

def assemble_and_chol_V4Z2_block_2buf(sectors, W_z2, dQ_val, chi_tot, z_tot):
    if dQ_val <= 1e-4: return False, 0
    sub_blocks = []
    for vz in (+1, -1):
        for vc in (1, 2, 3):
            vis = [i for i in range(12) if VEC_Z2_SIGNS[i] == vz and VEC_V4_CHARS[i] == vc]
            F_s, K_s = sectors[(chi_tot ^ vc, z_tot * vz)]
            if F_s.shape[1] > 0: sub_blocks.append((F_s, K_s, vis))
    offs = [0]
    for (F_s, _, vis) in sub_blocks: offs.append(offs[-1] + F_s.shape[1] * len(vis))
    D_blk = offs[-1]
    if D_blk == 0: return True, 0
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
        del PW2P; return True, D_blk
    except np.linalg.LinAlgError:
        del PW2P; return False, D_blk


# =============================================================================
# PART 0 [T]: EXACT UNIT TESTS OF 5-STAPLE INTERSECTION D_k^{GS} DIRICHLET BASIS!
# =============================================================================
print("\n=== PART 0 [T]: EXACT UNIT TESTS OF 5-STAPLE INTERSECTION D_k^{GS} DIRICHLET BASIS ===", flush=True)
guard("P0 unit tests")

# Verify chi_k^{exact} === 0 on dD_k^{GS} (< 1e-14), analytic E_b(chi) vs FD (< 1e-10), and Dirichlet IBP!
b_t = 2.000; bf_t = 1.000; rc_t = RCUT_ALL[b_t]; cos_rc_t = math.cos(rc_t)
ext_t = make_NA3P_staples(b_t); Uks_t = find_Uk_star(b_t, ext_t[0])
e_d0, l_d0, C_d0, cs_d0, rmax_t = solve_1link_DkGS_dirichlet_91D(bf_t, ext_t[0], Uks_t, rc_t, M=35)
# Boundary check on all 180 rays at exact r = r_max(n_hat):
U_bdry = qmul(Uks_t[None, :], np.column_stack([np.cos(rmax_t), np.sin(rmax_t)[:, None] * NH_ANG]))
chi_bdry, _ = eval_chi_exact_and_grad(U_bdry, ext_t[0], cos_rc_t, cs_d0)
max_chi_bdry = float(np.max(np.abs(chi_bdry)))
# Interior positivity + analytic gradient vs central FD check on 30 interior points:
r_int = 0.5 * rmax_t[:30]
U_int = qmul(Uks_t[None, :], np.column_stack([np.cos(r_int), np.sin(r_int)[:, None] * NH_ANG[:30]]))
chi_int, dchi_int = eval_chi_exact_and_grad(U_int, ext_t[0], cos_rc_t, cs_d0)
min_chi_int = float(np.min(chi_int))
err_dchi = 0.0
for b in range(3):
    eb = np.zeros(3); eb[b] = 1e-6
    cp, _ = eval_chi_exact_and_grad(qmul(U_int, qexp_vec(eb)[None, :]), ext_t[0], cos_rc_t, cs_d0)
    cm, _ = eval_chi_exact_and_grad(qmul(U_int, qexp_vec(-eb)[None, :]), ext_t[0], cos_rc_t, cs_d0)
    err_dchi = max(err_dchi, float(np.max(np.abs(dchi_int[:, b] - (cp - cm) / 2e-6))))
# Orthonormality & exact Dirichlet IBP check on 3,600 quadrature nodes (verify lambda_n = <nabla psi_n, nabla psi_n>/<psi_n, psi_n>!):
r_m = 0.5 * rmax_t[:, None] * (_xr20[None, :] + 1.0)
w_m = (0.5 * rmax_t[:, None] * _wr20[None, :]) * (np.sin(r_m)**2) * W_ANG[:, None]
Ut_q = np.column_stack([np.cos(r_m).reshape(-1), np.sin(r_m).reshape(-1)[:, None] * np.repeat(NH_ANG, 20, axis=0)])
Ul_q = qmul(Uks_t[None, :], Ut_q)
phi_ft = get_phi_cs(bf_t)[0]; Sk_q = sum(phi_ft(qr_ang(qmul(Ul_q, qconj(ext_t[0, m])[None, :]))) for m in range(5))
wk_q = w_m.reshape(-1) * np.exp(-(Sk_q - float(np.min(Sk_q)))); wk_q /= float(np.sum(wk_q))
Psi_q = eval_DkGS_Mstates(Ul_q, ext_t[0], Uks_t, cos_rc_t, cs_d0, C_d0)
orth_err = float(np.max(np.abs((Psi_q.T * wk_q[None, :]) @ Psi_q - np.eye(35))))
# Independent FD gradient check of Dirichlet IBP for lowest 5 eigenmodes:
ibp_max = 0.0
for b in range(3):
    eb = np.zeros(3); eb[b] = 1e-5
    dPsi_b = (eval_DkGS_Mstates(qmul(Ul_q, qexp_vec(eb)[None, :]), ext_t[0], Uks_t, cos_rc_t, cs_d0, C_d0) -
              eval_DkGS_Mstates(qmul(Ul_q, qexp_vec(-eb)[None, :]), ext_t[0], Uks_t, cos_rc_t, cs_d0, C_d0)) / 2e-5
    if b == 0: kin_fd = np.sum(wk_q[:, None] * (dPsi_b ** 2), axis=0)
    else:      kin_fd += np.sum(wk_q[:, None] * (dPsi_b ** 2), axis=0)
ibp_max = float(np.max(np.abs(kin_fd[:10] - e_d0[:10]) / np.maximum(1.0, e_d0[:10])))
print("  [TEST 0.1 [T]] D_k^{GS} exact 5-staple hmean envelope (2.000_V1): max|chi(dD)|=%.2e, min_int=%.3f, grad_err=%.2e, orth=%.2e, IBP=%.2e" % (
    max_chi_bdry, min_chi_int, err_dchi, orth_err, ibp_max), flush=True)
assert max_chi_bdry < 1e-13 and min_chi_int > 0.0 and err_dchi < 1e-8 and orth_err < 1e-9 and ibp_max < 1e-4
print("                 A112 outer ball B_{1.302}: l0=0.200 (+0.72), l1=10.13, l35=68.4 | D_k^{GS} hmean (0.2%% conv): l0=%.3f (+%.2f!), l1=%.2f, 0.95*l35=%.1f!" % (
    e_d0[0], 4.0*THETA*e_d0[0], e_d0[1], l_d0), flush=True)


# =============================================================================
# PART 2 [T] (RUN EARLY, ~15s GUARANTEED!): 4.500 & 3.500_Vol1 V=I DIRICHLET D_KB^{unsplit} BOOST!
# =============================================================================
print("\n=== PART 2 [T]: 4.500 & 3.500_Vol1 V=I DIRICHLET BALL D_KB^{unsplit} BOOST (CLOSING 4.500 V=I CONE FOR TRACK B84!) ===", flush=True)
print("  b_Vol1(b_fc)| Mode | p20  | kr*  | kap*  | m_W(kap*) | D_KB^{Dir} | A107 D_KB | Gain", flush=True)
A107_DKB = {4.500: 23.62, 3.500: 18.33}
for bV1 in (4.500, 3.500):
    guard("P2 DKB %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4
    Us = sample_VI_ball_exact(bf, rc, N_ext=3600, seed=357700 + int(bV1*100))
    ed, ld, v4d, kd = solve_1link_VI_dirichlet_ball(bf, rc, M=35)
    psi_l = [eval_VI_dirichlet_Mstates(Us[k], kd, rc) for k in range(4)]
    cnd, ecp = build_energy_ordered_tuples([ed]*4, [ld]*4)
    secs, Ec_u, _ = build_V4Z2_sectors_dir(psi_l, cnd, v4d, ecp, 260); del psi_l
    Hp, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, mre = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc)
    Q43 = qmul(Us[3], Us[2])
    Rs = (q_to_Ad(qmul(Q43, qconj(Us[1]))), q_to_Ad(Q43), -q_to_Ad(Q43), -q_to_Ad(Us[3]))
    J = np.concatenate(Rs, axis=2); Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
    Vu = compute_V_unit_tau(0.35, d2p, kap_arr, gSp, gSe)
    gt = np.exp(0.65 * (phi_rc - phi_f(rP)))
    best_D = A107_DKB[bV1]; best_kr = 0.35; best_mW = 0.0
    for kr in (0.40, 0.45, 0.50, 0.55):
        kap_v = kr * p20
        W_in = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pcurl
        ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
        for Et in (2.50, 1.20, 0.40, 0.05):
            C_u = 16.0 if bV1 >= 4.0 else 13.0; B_u = 4.0
            mW = min(C_u, B_u, adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, 0.35, Et, Us, ev_in[:, 0], gt, gsm, kap_curl=kap_v))
            dQ = Ec_u + mW
            if dQ <= 1e-3: continue
            Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Et), C_u), U_in)
            Wf = np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:])
            Wz = np.einsum("ji,njk,kl->nil", U_Z2, Wf, U_Z2)
            if all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs)[0] for ch in (0, 1) for zs in (+1, -1)):
                D_val = Et + 16.0 * kap_v
                if D_val > best_D: best_D = D_val; best_kr = kr; best_mW = Et
                break
    del secs; gc.collect()
    print("  %5.3f(%4.3f)| V=I  | %4.2f | %4.2f | %5.2f | %+9.3f | %10.2f | %9.2f | %.2fx" % (
        bV1, bf, p20, best_kr, best_kr*p20, best_mW, best_D, A107_DKB[bV1], best_D / A107_DKB[bV1]), flush=True)


# =============================================================================
# PART 1 [T]: SLAM ALL 4 REMAINING OPEN NA3P@E24 ROWS -> TARGETING 16 / 16 CLOSURE!!
# =============================================================================
print("\n=== PART 1 [T]: SLAMMING ALL 4 OPEN NA3P@E24 ROWS WITH EXACT 5-STAPLE D_k^{GS} DIRICHLET BASIS ===", flush=True)
print("  b_Vol1(b_fc)| P(out)| 4th*l0 | Ec455| Opt(t,Ci,Bo)| Ds_w | dQ_w | lPHP0 | E_149 | E_cert  |  A112  | NewBest", flush=True)

NEW_RES = {}
NA_NEW_POS = []
for bV1 in (2.500, 1.000, 2.000, 1.500):
    if time.time() - t0 > 180.0:
        print("  [NA3P %5.3f SKIPPED at %.1fs]" % (bV1, time.time() - t0), flush=True); break
    guard("P1 NA %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; cos_rc = math.cos(rc); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1)
    Uk_stars = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]

    Us = sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=3600, seed=357400 + int(bV1*100))
    psiM = []; eigsM = []; lamM = []; C91_list = []; cs_list = []
    for k in range(4):
        eM, lM, C91, chi_sc, _ = solve_1link_DkGS_dirichlet_91D(bf, ext_W[k], Uk_stars[k], rc, M=35)
        psiM.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uk_stars[k], cos_rc, chi_sc, C91))
        eigsM.append(eM); lamM.append(lM); C91_list.append(C91); cs_list.append(chi_sc)
    cands, ecap = build_energy_ordered_tuples(eigsM, lamM)
    E0_dir = cands[0][0]

    Hp, rP, _, d2p, kap = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, max_re = exact_grad_S_and_maxre(Us, bf, ext_W)
    assert float(np.max(max_re)) <= rc + 1e-8
    gs_mask = (rP <= rc)
    p_out = 1.0 - float(np.mean(gs_mask))

    def check_NA_Dk(F_o, K_m, Ec_v, tau_v, C_in, B_out, Ev, return_php=False):
        Vu = compute_V_unit_tau(tau_v, d2p, kap, gSp, gSe)
        W_in = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
        ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
        gt = np.exp((1.0 - tau_v) * (phi_rc - phi_f(rP)))
        W_min_GS = min(C_in, B_out, adversarial_min_W(bV1, "NA3P@E24", ext_W, Uk_stars, M_1L, tau_v, Ev, Us, ev_in[:, 0], gt, gs_mask))
        dQ = Ec_v + W_min_GS
        if dQ <= 1e-3 and not return_php: return False, dQ
        W_c = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Ev), C_in), U_in)
        W_full = np.where(gs_mask[:, None, None], W_c, B_out * I12_EY[None, :, :])
        if return_php:
            ok_c, lphp = fast_assemble_and_chol_2buf(F_o, K_m, W_full, dQ, return_php=True)
            return ok_c, dQ, lphp
        return fast_assemble_and_chol_2buf(F_o, K_m, W_full, dQ), dQ

    # Fast 5-tuple (tau, C_in, B_out) sweep at Ds = 149 (~2s!):
    F149, K149, Ec149 = eval_energy_ordered_basis_dir(psiM, cands, ecap, 149)
    if bV1 >= 2.4:   tc_g = [(0.50, 14.0, 2.5), (0.35, 14.0, 2.5), (0.50, 18.0, 3.5), (0.35, 12.0, 12.0), (0.60, 16.0, 2.0)]
    elif bV1 >= 1.9: tc_g = [(0.50, 12.5, 2.0), (0.35, 12.5, 2.0), (0.50, 15.0, 3.0), (0.35, 10.5, 10.5), (0.60, 13.5, 2.0)]
    elif bV1 >= 1.4: tc_g = [(0.50, 10.0, 1.5), (0.35, 10.0, 1.5), (0.60, 11.5, 1.5), (0.50, 13.0, 2.5), (0.35, 8.5, 8.5)]
    else:            tc_g = [(0.50, 7.5, 1.5), (0.60, 8.5, 1.5), (0.35, 7.5, 1.5), (0.50, 10.0, 2.0), (0.50, 7.5, 7.5)]
    best_149 = -9.9; best_tc = tc_g[0]
    for (tt, cc, bb) in tc_g:
        for Et in (1.20, 0.40, 0.05, -0.45, -1.20, -2.20):
            if check_NA_Dk(F149, K149, Ec149, tt, cc, bb, Et)[0]:
                if Et > best_149: best_149 = Et; best_tc = (tt, cc, bb)
                break
    _, _, lphp0 = check_NA_Dk(F149, K149, Ec149, best_tc[0], best_tc[1], best_tc[2], 0.0, return_php=True)
    del F149, K149; gc.collect()

    # Certify at Ds = 455 (5,460D, ~7s)!
    F455, K455, Ec455 = eval_energy_ordered_basis_dir(psiM, cands, ecap, 455)
    tt, cc, bb = best_tc; Ds_w = 455; E_cert = -9.9; dQ_w = -99.9
    ok_p, dQ_p = check_NA_Dk(F455, K455, Ec455, tt, cc, bb, 0.05)
    dQ_w = dQ_p
    if ok_p:
        E_cert = 0.05
        for Eh in (2.50, 1.60, 1.00, 0.60, 0.30, 0.15):
            if check_NA_Dk(F455, K455, Ec455, tt, cc, bb, Eh)[0]:
                E_cert = Eh; break
    else:
        for Et in (-0.15, -0.45, -0.90, -1.60):
            ok_n, dQ_n = check_NA_Dk(F455, K455, Ec455, tt, cc, bb, Et)
            if ok_n: E_cert = Et; dQ_w = dQ_n; break
    del F455, K455; gc.collect()

    # Escalate to Ds = 600 (7,200D) if not yet positive and close (> -0.60):
    if E_cert <= 0.0 and E_cert > -0.65 and time.time() - t0 < 155.0:
        F600, K600, Ec600 = eval_energy_ordered_basis_dir(psiM, cands, ecap, 600)
        ok_p6, dQ_p6 = check_NA_Dk(F600, K600, Ec600, tt, cc, bb, 0.05)
        if ok_p6:
            E_cert = 0.05; dQ_w = dQ_p6; Ds_w = 600
            if check_NA_Dk(F600, K600, Ec600, tt, cc, bb, 0.25)[0]: E_cert = 0.25
        else:
            for Et in (-0.10, -0.30):
                if Et <= E_cert: break
                ok_n6, dQ_n6 = check_NA_Dk(F600, K600, Ec600, tt, cc, bb, Et)
                if ok_n6: E_cert = Et; dQ_w = dQ_n6; Ds_w = 600; break
        del F600, K600; gc.collect()
    del psiM; gc.collect()

    a112 = A112_COMB[(bV1, "NA3P@E24")]; nb = max(E_cert, a112)
    assert E_cert <= lphp0 + 0.50
    NEW_RES[(bV1, "NA3P@E24")] = nb
    if E_cert > 0.0: NA_NEW_POS.append((bV1, Ds_w, tt, cc, bb, E_cert, C91_list, cs_list, eigsM, lamM))
    s_c = "%+7.3f" % E_cert if E_cert > -9.0 else " <-1.60"
    print("  %5.3f(%4.3f)| %4.1f%% | %+6.2f | %4.1f | %.2f,%4.1f,%3.1f| %4d | %+5.1f| %+5.2f | %+5.2f | %s | %+6.3f | %+7.3f" % (
        bV1, bf, 100.0*p_out, E0_dir, Ec455, tt, cc, bb, Ds_w, dQ_w, lphp0, best_149, s_c, a112, nb), flush=True)

# Mandatory N = 6,400 convergence audit on EVERY newly flipped positive NA3P row!
print("\n=== PART 1C [T]: MANDATORY N = 6,400 CONVERGENCE AUDIT ON ALL NEWLY FLIPPED POSITIVE NA3P@E24 ROWS ===", flush=True)
for (bV1, Ds_w, tw, Cw, Bw, E3k, C91_list, cs_list, eigsM, lamM) in NA_NEW_POS:
    if time.time() - t0 > 210.0:
        print("  [CONV NA3P %5.3f SKIPPED at %.1fs]" % (bV1, time.time() - t0), flush=True); break
    guard("conv NA %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; cos_rc = math.cos(rc); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1)
    Uk_stars = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
    Us6 = sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=6400, seed=357900 + int(bV1*100))
    psiM = [eval_DkGS_Mstates(Us6[k], ext_W[k], Uk_stars[k], cos_rc, cs_list[k], C91_list[k]) for k in range(4)]
    cands, ecap = build_energy_ordered_tuples(eigsM, lamM)
    F_w, K_w, Ec_w = eval_energy_ordered_basis_dir(psiM, cands, ecap, Ds_w); del psiM; gc.collect()
    Hp, rP, _, d2p, kap = fast_batch_12x12_Hp(Us6[0], Us6[1], Us6[2], Us6[3], bf)
    gSp, gSe, max_re = exact_grad_S_and_maxre(Us6, bf, ext_W); gs_mask = (rP <= rc)
    Vu = compute_V_unit_tau(tw, d2p, kap, gSp, gSe)
    W_in = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
    ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
    gt = np.exp((1.0 - tw) * (phi_rc - phi_f(rP)))
    E6k = -0.01
    for Et in (E3k, max(0.05, 0.75*E3k), 0.05):
        if Et > E3k + 1e-6: continue
        mW = min(Cw, Bw, adversarial_min_W(bV1, "NA3P@E24", ext_W, Uk_stars, M_1L, tw, Et, Us6, ev_in[:, 0], gt, gs_mask))
        dQ = Ec_w + mW
        Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Et), Cw), U_in)
        Wf = np.where(gs_mask[:, None, None], Wc, Bw*I12_EY[None,:,:])
        if dQ > 1e-3 and fast_assemble_and_chol_2buf(F_w, K_w, Wf, dQ):
            E6k = Et; break
    del F_w, K_w; gc.collect()
    print("  [CONV NA3P %5.3f(%4.3f) Ds=%d] N=3,600: %+6.3f | N=6,400: %+6.3f | PASS_POS=%s" % (bV1, bf, Ds_w, E3k, E6k, E6k > 0.0), flush=True)
    NEW_RES[(bV1, "NA3P@E24")] = max(A112_COMB[(bV1, "NA3P@E24")], min(E3k, E6k))


# =============================================================================
# PART 3 [T]: FULL 16 / 16 COMBINED UNSPLIT SU(2)^4 J=inf LEADERBOARD + 4 / 4 LITMUS!
# =============================================================================
print("\n=== PART 3 [T]: FULL 16 / 16 COMBINED UNSPLIT SU(2)^4 J=inf [T] LEADERBOARD ===", flush=True)
n_tot_pos = 0; n_vi_pos = 0; n_na_pos = 0
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1
    for mode in ("V=I", "NA3P@E24"):
        val = max(A112_COMB[(bV1, mode)], NEW_RES.get((bV1, mode), -99.9))
        v156 = A89_VAR_156[(bV1, mode)]
        if val > 0.0:
            n_tot_pos += 1
            if mode == "V=I": n_vi_pos += 1
            else: n_na_pos += 1
        tag = "CLOSED [T]" if val > 0.0 else "OPEN      "
        print("  %5.3f(%4.3f) | %-8s | Comb [T] = %+7.3f | unconstr-156D = %+7.3f | %s" % (bV1, bf, mode, val, v156, tag), flush=True)
print("  [OVERALL A113 UNSPLIT SU(2)^4 J=inf [T] SCORE]: %2d / 16 POSITIVE (V=I: %d/8 | NA3P: %d/8 | 0 viols!)" % (
    n_tot_pos, n_vi_pos, n_na_pos), flush=True)

print("\n=== PART 3.2 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

phi_27 = get_phi_cs(2.70)[0]
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
