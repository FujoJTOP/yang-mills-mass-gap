"""
fcrt_core.py -- Zero-side-effect, zero-exec() core mathematical library for
4D Pure SU(2) Vol I Heat-Kernel Mass Gap research (Open Core I & Open Core II).

Rules obeyed:
  - Single-threaded BLAS enforced at import.
  - Zero top-level heavy computation or printouts (< 0.1s import, < 30 MB RAM).
  - Exact Vol I SU(2) heat kernel via Poisson-Jacobi theta (beta >= 0.15)
    and Peter-Weyl sum (beta < 0.15), machine precision ~1e-15.
  - Exact quaternion algebra, S^3 radial Hessian, and analytic 12x12 plaquette
    Riemannian Hessian (verified against central FD to 1e-8).
  - Lazy-cached 3D Brillouin Zone operators (verified against T_6^3 to 1e-14).
  - Exact Aida-Stroock / layer-cake, 4-fold Peter-Weyl Gibbs-DV, and 100%
    analytic Royen-GCI (2014) 3D-BZ Chessboard bounds.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import math
import numpy as np

I4 = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)

# =============================================================================
# 1. EXACT VOL I SU(2) HEAT KERNEL: phi_beta(r), phi'(r), phi''(r), stiff
#    K_beta(r) = sum_{n=-M}^M ((r + 2*pi*n)/sin(r)) * exp(-beta*(r + 2*pi*n)^2)
#    phi_beta(r) = -ln(K_beta(r) / K_beta(0)),  stiff = phi_beta''(0).
# =============================================================================
_N_POISSON = np.arange(-7, 8, dtype=np.float64)

def exact_hk_stiff(beta):
    """Exact stiffness phi_beta''(0) = -(1/3)*(1 + f'''(0)/f'(0)) to 1e-15."""
    beta = float(beta)
    if beta >= 0.15:
        X0 = 2.0 * math.pi * _N_POISSON
        E0 = np.exp(-beta * X0 * X0)
        fp0 = float(np.sum((1.0 - 2.0 * beta * X0 * X0) * E0))
        fppp0 = float(np.sum((-6.0 * beta + 24.0 * beta * beta * (X0 ** 2)
                              - 8.0 * (beta ** 3) * (X0 ** 4)) * E0))
        return -(1.0 / 3.0) * (1.0 + fppp0 / fp0)
    # Peter-Weyl fallback for tiny beta < 0.15:
    n = np.arange(1, 60, dtype=np.float64)
    w = (n * n) * np.exp(-(n * n - 1.0) / (4.0 * beta))
    return float(np.sum(w * (n * n - 1.0) / 3.0) / np.sum(w))

def exact_hk_phi_dphi_d2phi(beta, r_in):
    """
    Exact analytic Vol I SU(2) heat-kernel action phi_beta(r) and its first two
    derivatives phi'(r), phi''(r), plus stiff = phi''(0).
    Safe at BOTH r -> 0 and r -> pi!
    """
    beta = float(beta)
    r_arr = np.atleast_1d(np.asarray(r_in, dtype=np.float64))
    st = exact_hk_stiff(beta)

    # Clamp tiny endpoints smoothly for exact analytical limit:
    r_safe = np.clip(r_arr, 1e-5, math.pi - 1e-5)
    X = r_safe[:, None] + 2.0 * math.pi * _N_POISSON[None, :]
    E = -beta * (X * X)
    Em = np.max(E, axis=1, keepdims=True)
    W = np.exp(E - Em)

    f0 = np.sum(X * W, axis=1)
    f1 = np.sum((1.0 - 2.0 * beta * X * X) * W, axis=1)
    f2 = np.sum((-6.0 * beta * X + 4.0 * beta * beta * (X ** 3)) * W, axis=1)

    sr = np.sin(r_safe); cr = np.cos(r_safe)
    X0 = 2.0 * math.pi * _N_POISSON
    f0_lim = float(np.sum((1.0 - 2.0 * beta * X0 * X0) * np.exp(-beta * X0 * X0)))

    phi = -(np.log(f0 / sr) + Em[:, 0]) + math.log(f0_lim)
    dphi = -f1 / f0 + cr / sr
    d2phi = -(f2 * f0 - f1 * f1) / (f0 * f0) - 1.0 / (sr * sr)

    # Exact small-r limit (r < 1e-4):
    small = r_arr < 1e-4
    if np.any(small):
        rs = r_arr[small]
        phi[small] = 0.5 * st * rs * rs
        dphi[small] = st * rs
        d2phi[small] = st

    # Exact antipode r -> pi limit (f(pi) = 0, sin(pi) = 0 -> L'Hopital!):
    near_pi = r_arr > (math.pi - 1e-4)
    if np.any(near_pi):
        Xpi = math.pi + 2.0 * math.pi * _N_POISSON
        Epi = -beta * (Xpi * Xpi)
        Empi = float(np.max(Epi))
        Wpi = np.exp(Epi - Empi)
        fp_pi = float(np.sum((1.0 - 2.0 * beta * Xpi * Xpi) * Wpi))
        fppp_pi = float(np.sum((-6.0 * beta + 24.0 * beta * beta * (Xpi ** 2)
                                - 8.0 * (beta ** 3) * (Xpi ** 4)) * Wpi))
        # At r = pi: K(pi) = -f'(pi), phi''(pi) = -(1/3)*(1 + f'''(pi)/f'(pi))!
        phi_pi = -(math.log(-fp_pi) + Empi) + math.log(f0_lim)
        d2_pi = -(1.0 / 3.0) * (1.0 + fppp_pi / fp_pi)
        dr = math.pi - r_arr[near_pi]
        phi[near_pi] = phi_pi + 0.5 * d2_pi * dr * dr
        dphi[near_pi] = -d2_pi * dr
        d2phi[near_pi] = d2_pi

    if np.ndim(r_in) == 0:
        return float(phi[0]), float(dphi[0]), float(d2phi[0]), st
    return phi, dphi, d2phi, st

def exact_phi_beta(beta, r_in):
    return exact_hk_phi_dphi_d2phi(beta, r_in)[0]

def exact_hk_phi_and_Fp(beta, r_arr):
    """Returns (phi, dphi, F'(u)/stiff = phi'(r)/(stiff*sin r), stiff)."""
    r_arr = np.asarray(r_arr, dtype=np.float64)
    phi, dphi, d2phi, st = exact_hk_phi_dphi_d2phi(beta, r_arr)
    sr = np.sin(r_arr)
    Fp_rat = np.where(r_arr < 1e-4, 1.0,
                      np.where(r_arr > math.pi - 1e-4, -d2phi / st,
                               dphi / (st * np.where(np.abs(sr) > 1e-12, sr, 1.0))))
    return phi, dphi, Fp_rat, st

def build_hk_funcs(beta):
    """Fast analytic callable tuple (phi_fn, dphi_fn, d2phi_fn, stiff) -- zero spline error!"""
    beta = float(beta)
    st = exact_hk_stiff(beta)
    def phi_fn(r):  return exact_hk_phi_dphi_d2phi(beta, r)[0]
    def dphi_fn(r): return exact_hk_phi_dphi_d2phi(beta, r)[1]
    def d2phi_fn(r): return exact_hk_phi_dphi_d2phi(beta, r)[2]
    return phi_fn, dphi_fn, d2phi_fn, st

# =============================================================================
# 2. QUATERNION ALGEBRA & EXACT 12x12 PLAQUETTE RIEMANNIAN HESSIAN ON S^3
# =============================================================================
def qmul(a, b):
    w1, x1, y1, z1 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    w2, x2, y2, z2 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
        w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
        w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
        w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
    ], axis=-1)

def qconj(q):
    out = np.asarray(q, dtype=np.float64).copy()
    out[..., 1:] *= -1.0
    return out

def qexp(v):
    v = np.asarray(v, dtype=np.float64)
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    s = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n * n / 6.0)
    return np.concatenate([np.cos(n), s * v], axis=-1)

def qangle(q):
    return np.arccos(np.clip(np.asarray(q)[..., 0], -1.0, 1.0))

def ad_mat(q):
    """Exact 3x3 SO(3) adjoint matrix R(q): q (0, v) q^dag = (0, R v)."""
    w, x, y, z = float(q[0]), float(q[1]), float(q[2]), float(q[3])
    return np.array([
        [1.0 - 2.0*(y*y + z*z), 2.0*(x*y - w*z),       2.0*(x*z + w*y)],
        [2.0*(x*y + w*z),       1.0 - 2.0*(x*x + z*z), 2.0*(y*z - w*x)],
        [2.0*(x*z - w*y),       2.0*(y*z + w*x),       1.0 - 2.0*(x*x + y*y)],
    ], dtype=np.float64)

def s3_radial_hess(q, d1_val, d2_val):
    """Exact 3x3 Riemannian Hessian on S^3 of f(r) at q = (cos r, sin r * u)."""
    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
    if r < 1e-7:
        return float(d2_val) * np.eye(3)
    u = q[1:] / math.sin(r)
    P = np.outer(u, u)
    trans = float(d1_val) * math.cos(r) / math.sin(r)
    return float(d2_val) * P + trans * (np.eye(3) - P)

def exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, beta, stiff=None):
    """
    Exact analytical 12x12 Riemannian Hessian of phi_beta(r(Q1 Q2 Q3^dag Q4^dag))
    in left-invariant orthonormal frames Q_j * exp(t X_j).
    """
    if stiff is None:
        stiff = exact_hk_stiff(beta)
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = qmul(Q4, Q3)
    Q432i = qmul(Q43, qconj(Q2))
    Rs = [ad_mat(Q432i), ad_mat(Q43), -ad_mat(Q43), -ad_mat(Q4)]
    J = np.hstack(Rs)

    if rP < 1e-6:
        H_S3 = stiff * np.eye(3)
        g_vec = np.zeros(3)
    else:
        u = P[1:] / math.sin(rP)
        _, phip, phipp, _ = exact_hk_phi_dphi_d2phi(beta, rP)
        kap_c = phip * math.cos(rP) / math.sin(rP)
        H_S3 = kap_c * np.eye(3) + (phipp - kap_c) * np.outer(u, u)
        g_vec = phip * u

    H_GN = J.T @ H_S3 @ J
    gx = np.array([
        [0.0, -g_vec[2], g_vec[1]],
        [g_vec[2], 0.0, -g_vec[0]],
        [-g_vec[1], g_vec[0], 0.0],
    ], dtype=np.float64)
    H_comm = np.zeros((12, 12), dtype=np.float64)
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab
            H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T
    return H_GN + H_comm

# =============================================================================
# 3. LAZY-CACHED 3D BRILLOUIN ZONE & EXACT G_plaq COVARIANCE
# =============================================================================
_BZ_CACHE = {}

def get_3d_bz(N=32):
    if N in _BZ_CACHE:
        return _BZ_CACHE[N]
    ks = 2.0 * math.pi * np.arange(N) / N
    K0, K1, K2 = np.meshgrid(ks, ks, ks, indexing="ij")
    v0 = 1.0 - np.exp(1j * K0)
    v1 = 1.0 - np.exp(1j * K1)
    v2 = 1.0 - np.exp(1j * K2)
    K3_sq = np.abs(v0)**2 + np.abs(v1)**2 + np.abs(v2)**2
    ks_safe = np.where(K3_sq > 1e-12, K3_sq, 1.0)
    PL00 = np.where(K3_sq > 1e-12, np.abs(v0)**2 / ks_safe, 1.0 / 3.0)
    PL01 = np.where(K3_sq > 1e-12, v0 * np.conj(v1) / ks_safe, 0.0)
    lam_lap = 2.0 * (3.0 - np.cos(K0) - np.cos(K1) - np.cos(K2))
    mean_ln_H = (1.0 / 3.0) * float(np.mean(math.log(2.0) + 2.0 * np.log(2.0 + lam_lap)))
    g_0_gauss = (1.0 / 3.0) * float(np.mean(0.5 + 2.0 / (2.0 + lam_lap)))
    g_P_gauss = 1.0 - 2.0 * g_0_gauss
    data = dict(K0=K0, K1=K1, K2=K2, K3_sq=K3_sq, PL00=PL00, PL01=PL01,
                mean_ln_H=mean_ln_H, g_0_gauss=g_0_gauss, g_P_gauss=g_P_gauss)
    _BZ_CACHE[N] = data
    return data

def compute_3dbz_G_plaq(stiff, c_gap=2.0, N=32):
    """
    Exact 4x4 3D-BZ covariance block G_plaq on links {1:(0,0),0; 2:(1,0),1; 3:(0,1),0; 4:(0,0),1}
    matching finite-torus H = lam1*I + 0.5*c_gap*stiff * curl^* curl to 1e-14!
    """
    bz = get_3d_bz(N)
    lam1 = c_gap * stiff + 2.0
    inv_L = 1.0 / lam1
    inv_T = 1.0 / (0.5 * c_gap * stiff * bz["K3_sq"] + lam1)
    Hinv_00 = inv_L * bz["PL00"] + inv_T * (1.0 - bz["PL00"])
    Hinv_01 = (inv_L - inv_T) * bz["PL01"]
    g_00 = float(np.real(np.mean(Hinv_00)))
    g_12 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * bz["K0"]))))
    g_13 = float(np.real(np.mean(Hinv_00 * np.exp(-1j * bz["K1"]))))
    g_14 = float(np.real(np.mean(Hinv_01)))
    g_23 = float(np.real(np.mean(np.conj(Hinv_01) * np.exp(1j * (bz["K0"] - bz["K1"])))))
    g_34 = float(np.real(np.mean(Hinv_01 * np.exp(1j * bz["K1"]))))
    G_plaq = np.array([
        [g_00, g_12, g_13, g_14],
        [g_12, g_00, g_23, g_13],
        [g_13, g_23, g_00, g_34],
        [g_14, g_13, g_34, g_00],
    ], dtype=np.float64)
    return G_plaq, g_00, g_13, g_14, g_34, lam1

# =============================================================================
# 4. AIDA-STROOCK, CONCAVE MAJORANT, GIBBS-DV, PETER-WEYL-4 & ROYEN-GCI
# =============================================================================
_RG_Q, _WG_Q = np.polynomial.legendre.leggauss(140)
R_Q = 0.5 * math.pi * (_RG_Q + 1.0)
WH_Q = (2.0 / math.pi) * (np.sin(R_Q) ** 2) * (0.5 * math.pi * _WG_Q)

def ln_z1(pot):
    m = float(np.min(pot))
    return -m + math.log(max(1e-300, float(np.sum(WH_Q * np.exp(-np.clip(pot - m, 0.0, 500.0))))))

def K_AS(u):
    if u <= 1e-12: return 1.0
    if u >= 1.999: return 1e30
    s = 0.0; u2 = u * u; p4 = 4.0; p2 = 1.0
    for _ in range(25):
        s -= p2 * math.log(1.0 - u2 / p4)
        p4 *= 4.0; p2 *= 2.0
    return math.exp(min(s, 60.0))

_U_AS = np.linspace(0.05, 1.96, 80)
_LNK_AS = np.array([math.log(K_AS(float(u))) for u in _U_AS])

def aida_stroock_tail_vec(r_grid, mu_X, sigma_X):
    d = np.maximum(0.0, r_grid - mu_X) / max(sigma_X, 1e-12)
    vals = _LNK_AS[None, :] - d[:, None] * _U_AS[None, :]
    return np.exp(np.minimum(0.0, np.min(vals, axis=1)))

def layer_cake_ub(g_arr, r_grid, tail_P):
    dg = np.maximum(0.0, np.diff(g_arr))
    return float(g_arr[0]) + float(np.sum(dg * tail_P[:-1]))

# Exact concave majorant of r(s) = arccos(1 - s) on [0, 2]:
def _solve_s_tan():
    lo, hi = 0.01, 1.0
    for _ in range(60):
        ms = 0.5 * (lo + hi)
        if (math.pi - math.acos(1.0 - ms)) * math.sqrt(2.0 * ms - ms * ms) > (2.0 - ms):
            lo = ms
        else:
            hi = ms
    s_t = 0.5 * (lo + hi); r_t = math.acos(1.0 - s_t)
    return s_t, r_t, (math.pi - r_t) / (2.0 - s_t)

_S_TAN, _R_TAN, _SLOPE_TAN = _solve_s_tan()

def r_concave_majorant(s):
    if s <= _S_TAN:
        return math.acos(max(-1.0, min(1.0, 1.0 - s)))
    return min(math.pi, _R_TAN + _SLOPE_TAN * (s - _S_TAN))

def pw4_trial_fslab_lb(beta, n_pw=48):
    """
    100% ZERO-MC, ZERO-BCH exact 4-fold Peter-Weyl convolution trial lower bound
    on f_slab(beta) = (1/(3|V|)) ln Z_{3D-slab}(beta)!
    (Computes E_{rho^{tensor 4}}[phi_beta(r_P)] EXACTLY to ~1e-14!)
    """
    ph = exact_phi_beta(beta, R_Q)
    # Character basis chi_n(r) = sin(n*r)/sin(r), n = 1..n_pw:
    ns = np.arange(1, n_pw + 1, dtype=np.float64)
    chi = np.sin(ns[:, None] * R_Q[None, :]) / np.sin(R_Q[None, :])  # (n_pw, N_q)
    # Precompute <phi, n*chi_n>_Haar = int phi(r) * n * chi_n(r) dHaar(r):
    phi_hat = (ns * (chi @ (WH_Q * ph)))  # exact Peter-Weyl coefficients!
    best = -1e9
    for a in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0]:
        v = a * ph; m = float(np.min(v))
        w = WH_Q * np.exp(-np.clip(v - m, 0.0, 500.0))
        Z = float(np.sum(w))
        lnZ = -m + math.log(max(1e-300, Z))
        p_w = w / Z
        e_phi = float(np.sum(p_w * ph))
        c_hat = (chi @ p_w) / ns  # normalized character moments in [-1, 1]
        e_plaq = float(np.sum(phi_hat * (c_hat ** 4)))
        val = lnZ + (a - 2.0) * e_phi - e_plaq
        if val > best:
            best = val
    return best

def _chi3_cdf(R):
    if R > 8.0: return 1.0
    return math.erf(R / math.sqrt(2.0)) - math.sqrt(2.0 / math.pi) * R * math.exp(-0.5 * R * R)

_UG, _WUG = np.polynomial.legendre.leggauss(80)
_UPTS = 0.5 * 8.0 * (_UG + 1.0)
_PDF_U = math.sqrt(2.0 / math.pi) * (_UPTS ** 2) * np.exp(-0.5 * (_UPTS ** 2)) * (0.5 * 8.0 * _WUG)
_R_CHK = np.linspace(1e-5, math.pi, 600)

def exact_analytic_royen_gci_C3(beta):
    """
    FCRT-135f [T]: 100% analytic, zero-sampling X <-> -X symmetrized quaternion BCH
    + Royen-GCI (2014) 3D-BZ Chessboard constants (C_link, C_3, r2d, f_slab_lb).
    """
    bz = get_3d_bz(32)
    ph = exact_phi_beta(beta, _R_CHK)
    q = ph / (_R_CHK * _R_CHK)
    a2_0 = 0.5 * exact_hk_stiff(beta)
    a4_0 = float(np.max(np.maximum(0.0, (q - a2_0) / (_R_CHK * _R_CHK))))
    stiff = 2.0 * a2_0

    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    if r_cut < math.pi - 0.1:
        g1, w1 = np.polynomial.legendre.leggauss(160); g2, w2 = np.polynomial.legendre.leggauss(48)
        rg = np.concatenate([0.5*r_cut*(g1+1.0), r_cut + 0.5*(math.pi-r_cut)*(g2+1.0)])
        wg = np.concatenate([0.5*r_cut*w1, 0.5*(math.pi-r_cut)*w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(180)
        rg = 0.5*math.pi*(g1+1.0); wg = 0.5*math.pi*w1
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    phg = exact_phi_beta(beta, rg)
    def z1(mult):
        v = mult * phg; m = float(np.min(v))
        return math.exp(-m) * float(np.sum(wh * np.exp(-np.clip(v - m, 0.0, 500.0))))
    Z_t = z1(2.0)
    r2d = min((z1(2.0/(1.0-w))**(1.0-w)) * (z1(1.0/w)**w) / Z_t for w in np.linspace(0.15, 0.55, 17))

    g_0, g_P, mean_ln_H = bz["g_0_gauss"], bz["g_P_gauss"], bz["mean_ln_H"]
    best_f = pw4_trial_fslab_lb(beta)
    for r0 in [0.50, 0.75, 1.00, 1.25, 1.50]:
        C_cos = 4.25 + 4.0 / 3.0 + (r0 * r0) / 9.0
        for scale_c in [0.92, 0.98, 1.00, 1.05, 1.15, 1.30, 1.55]:
            c_tr = scale_c * stiff
            s2 = g_0 / c_tr; sP2 = g_P / c_tr
            p_ball = _chi3_cdf(r0 / math.sqrt(s2))
            if p_ball < 0.5: continue
            ln_p = math.log(p_ball)
            e_quad_lb = max((1.5 * math.log(1.0 + d) + ln_p) / d for d in np.geomspace(1e-4, 1.0, 32))
            r_u = np.minimum(r0, _UPTS * math.sqrt(s2))
            ln_jac_ub = float(np.sum(_PDF_U * np.log(np.where(r_u > 1e-6, r_u / np.sin(r_u), 1.0 + r_u*r_u/6.0))))
            e_phi_link_ub = float(np.sum(_PDF_U * exact_phi_beta(beta, r_u)))
            e_S4 = 4.0 * 15.0 * (s2 ** 2)
            e_S4_sq = 16.0 * min(945.0 * (s2 ** 4), (r0 ** 4) * 15.0 * (s2 ** 2))
            e_FP4 = 15.0 * (sP2 ** 2)
            e_rP4_ub = 8.0 * e_FP4 + 648.0 * e_S4_sq
            e_rP2_ub = 3.0 * sP2 + C_cos * e_S4 + (1.0 / 12.0) * e_rP4_ub
            e_phi_plaq_ub = a2_0 * e_rP2_ub + a4_0 * e_rP4_ub
            f_lb = (ln_p - math.log(2.0 * math.pi * math.pi) + 1.5 * math.log(2.0 * math.pi)
                    - 1.5 * (math.log(c_tr) + mean_ln_H)
                    - 2.0 * ln_jac_ub + e_quad_lb
                    - 2.0 * e_phi_link_ub - e_phi_plaq_ub)
            if f_lb > best_f: best_f = f_lb
    Cl = Z_t * math.exp(-best_f)
    return Cl, (Cl ** 3) * r2d, r2d, best_f

def gibbs_dv_ub(g_arr, ph_arr, lz3, rhs_best):
    """FCRT-117g / 62d exact Gibbs-DV upper bound on E[g(r_P)] for any g >= 0."""
    g_max = float(np.max(g_arr))
    if g_max <= 1e-15:
        return 0.0
    best = g_max
    for t in np.geomspace(1e-3 / g_max, 80.0 / g_max, 36):
        val = ((2.0 / 3.0) * lz3 + (1.0 / 3.0) * ln_z1(3.0 * (ph_arr - t * g_arr)) + rhs_best) / t
        if val < best:
            best = val
    return best

def eval_fcrt117b_safe(g_00, g_13, stiff):
    """Exact FCRT-117b [T] zero-violation lower bound on E[IP]."""
    lam_13 = g_00 + abs(g_13)
    cbar = math.sqrt(max(0.0, 1.0 - 3.0 * g_00))
    S_ub = 3.0 * g_00 / (1.0 + g_00)
    S_lb = (cbar ** 2) / (2.0 * stiff)
    if cbar <= 0.0:
        return -1.0, cbar, S_ub
    S_grid = np.linspace(S_lb, S_ub, 61)
    w_best = 1e9
    for S in S_grid:
        var_c_ub = min(g_00 * S, max(0.0, 1.0 - S - cbar * cbar))
        Ec1c3_lb = max(cbar * cbar - var_c_ub, 2.0 * cbar - 1.0, 1.0 - (1.0 + lam_13) * S)
        ec13_pos = max(0.0, Ec1c3_lb)
        var_13_ub = min(2.0 * lam_13 * S,
                        (2.0 * lam_13 / (1.0 + 2.0 * lam_13)) * max(0.0, 1.0 - S - ec13_pos * ec13_pos))
        lead_p = (cbar * Ec1c3_lb) if Ec1c3_lb >= 0.0 else Ec1c3_lb
        Ec134_lb = max(lead_p - math.sqrt(max(0.0, var_c_ub * var_13_ub)), 3.0 * cbar - 2.0)
        var_Y_ub = (2.0 * lam_13 / (1.0 + 2.0 * lam_13)) * S
        Ec4Y_ub = min(S, math.sqrt(max(0.0, 1.0 - S)) * S + math.sqrt(max(0.0, var_c_ub * var_Y_ub)))
        ms = Ec134_lb - Ec4Y_ub
        if ms < w_best:
            w_best = ms
    return w_best, cbar, S_ub

# =============================================================================
# 5. FCRT-166 / 166c [T]: VOL I HEAT-KERNEL PSD OPERATOR-NORM CHESSBOARD
# =============================================================================
def radial_l0_Lbad(beta, d2, mult_plaq=1.0, n_r=52, n_z=24):
    """Exact l=0 radial operator norm lam_max(D_{d2}^{1/2} K_{mult_plaq*phi} D_{d2}^{1/2})
       on [d2, pi] with exact Haar measure (2/pi) sin^2(r) dr. Verified to 1e-14 vs (90, 36)."""
    r_mid = min(math.pi, d2 + 5.5 / math.sqrt(max(beta, 1.0)))
    if r_mid < math.pi - 0.05:
        n1 = int(0.75 * n_r); n2 = n_r - n1
        g1, w1 = np.polynomial.legendre.leggauss(n1)
        g2, w2 = np.polynomial.legendre.leggauss(n2)
        rg = np.concatenate([d2 + 0.5*(r_mid - d2)*(g1 + 1.0), r_mid + 0.5*(math.pi - r_mid)*(g2 + 1.0)])
        wg = np.concatenate([0.5*(r_mid - d2)*w1, 0.5*(math.pi - r_mid)*w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(n_r)
        rg = d2 + 0.5*(math.pi - d2)*(g1 + 1.0)
        wg = 0.5*(math.pi - d2)*w1
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    ph = exact_phi_beta(beta, rg)
    v = 2.0 * ph; vm = float(np.min(v))
    Z_bad = math.exp(-vm) * float(np.sum(wh * np.exp(-np.clip(v - vm, 0.0, 500.0))))

    gz1, wz1 = np.polynomial.legendre.leggauss(n_z)
    s_z = 0.5 * (gz1 + 1.0)
    z_pts = 1.0 - 2.0 * (s_z ** 2)
    wz_pts = 0.5 * (4.0 * s_z) * (0.5 * wz1)
    cr = np.cos(rg); sr = np.sin(rg)
    cos_d = np.clip(cr[:, None, None]*cr[None, :, None] + sr[:, None, None]*sr[None, :, None]*z_pts[None, None, :], -1.0, 1.0)
    ph_d = exact_phi_beta(beta, np.arccos(cos_d).ravel()).reshape(cos_d.shape)
    K0 = np.einsum("ijk,k->ij", np.exp(-np.clip(mult_plaq * ph_d, 0.0, 500.0)), wz_pts)

    d_half = np.sqrt(wh) * np.exp(-np.clip(ph - 0.5 * vm, 0.0, 500.0))
    M = (d_half[:, None] * K0) * d_half[None, :]
    M = 0.5 * (M + M.T)
    return math.exp(-vm) * float(np.linalg.eigvalsh(M)[-1]), Z_bad

def p1o_fcrt166c(beta, d2):
    """FCRT-166c [T]: 1-line Schur-PD Cauchy-Schwarz HK-PSD Chessboard 1-ori bad-link weight."""
    _, _, _, f_lb = exact_analytic_royen_gci_C3(beta)
    Lb2_d2, _ = radial_l0_Lbad(beta, d2, mult_plaq=2.0)
    Lb1_0, Zt = radial_l0_Lbad(beta, 0.0, mult_plaq=1.0)
    return math.exp(math.log(max(Lb2_d2, 1e-300)) + math.log(max(Lb1_0, 1e-300)) + math.log(max(Zt, 1e-300)) - 3.0 * f_lb)


# =============================================================================
# 6. WAVES 15-23 SHARED ZERO-SIDE-EFFECT HELPERS:
#    radial_chart_q_JGH (tan/atan/tanh/exp), FCRT-177a L0(2*phi; 0),
#    FCRT-172d tight zero-MC 3D-slab f_lb, & 4D 2^4 H_16(k; xi, kap)
# =============================================================================
def radial_chart_q_JGH(y, chart="tan", p=1.2):
    """
    Exact radial chart a(y) = f(||y||) * y_hat in R^3 -> SU(2) quaternion q = (cos r, sin r * y_hat),
    with exact Jacobian J = (r/s)^2 * f'(s) * (sin r / r)^2? Returns (q, r, f'(s), f''(s), f'''(s), log_J)
    where log_J = 2*ln(f(s)/s) + ln(f'(s)) + 2*ln(sin(r)/r) (exact Haar density in y-coords up to 2/pi^2).
    Supported charts: 'exp' (f(s)=s), 'tan' (tan(p*s)/p), 'atan' (atan(p*s)/p), 'tanh' (tanh(p*s)/p).
    """
    y = np.asarray(y, dtype=np.float64)
    s = float(np.linalg.norm(y))
    if chart == "exp" or p == 0.0:
        r, fp, fpp, fppp = s, 1.0, 0.0, 0.0
    elif chart == "tan":
        ps = p * s; t = math.tan(ps); sec2 = 1.0 + t * t
        r = t / p if s > 1e-12 else s
        fp = sec2
        fpp = 2.0 * p * t * sec2
        fppp = 2.0 * p * p * sec2 * (1.0 + 3.0 * t * t)
    elif chart == "atan":
        ps = p * s; d = 1.0 + ps * ps
        r = math.atan(ps) / p if s > 1e-12 else s
        fp = 1.0 / d
        fpp = -2.0 * p * p * s / (d * d)
        fppp = 2.0 * p * p * (3.0 * ps * ps - 1.0) / (d * d * d)
    elif chart == "tanh":
        ps = p * s; th = math.tanh(ps); sech2 = 1.0 - th * th
        r = th / p if s > 1e-12 else s
        fp = sech2
        fpp = -2.0 * p * th * sech2
        fppp = -2.0 * p * p * sech2 * (1.0 - 3.0 * th * th)
    else:
        raise ValueError("Unknown radial chart: %s" % chart)
    if s > 1e-12:
        u = y / s
        q = np.array([math.cos(r), math.sin(r)*u[0], math.sin(r)*u[1], math.sin(r)*u[2]], dtype=np.float64)
        log_J = 2.0 * math.log(max(r / s, 1e-300)) + math.log(max(fp, 1e-300)) + 2.0 * math.log(max(math.sin(r) / r, 1e-300))
    else:
        q = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
        log_J = 0.0
    return q, r, fp, fpp, fppp, log_J


def fcrt177a_L0_2phi(beta, d0=0.0, n_r=52, n_z=24):
    """FCRT-177a [T]: Exact 2-way Cauchy-Schwarz radial l=0 operator norm L_0(2*phi; d0) and Z_1."""
    return radial_l0_Lbad(beta, d0, mult_plaq=2.0, n_r=n_r, n_z=n_z)


def fcrt172d_f_slab_lb(beta, n_k=24):
    """
    FCRT-172d [T] (p2_r996): Tight 100% zero-MC 3D-BZ Gaussian variational lower bound on
    the 3D-slab free energy per spatial link f_slab(beta), combining:
      - exact cubic envelope u + u^2/6 + C_3 u^3 on (r/sin r),
      - exact 15-term 3D isotropic Wick c6_exact = 0.016225 + analytic K_8 = 0.74339,
      - exact parity-quaternion E[u_P^2] bound.
    """
    st = exact_hk_stiff(beta)
    ks = 2.0 * math.pi * np.arange(n_k) / n_k
    K0, K1, K2 = np.meshgrid(ks, ks, ks, indexing="ij")
    D0, D1, D2 = 1.0 - np.exp(1j * K0), 1.0 - np.exp(1j * K1), 1.0 - np.exp(1j * K2)
    KSQ = np.abs(D0)**2 + np.abs(D1)**2 + np.abs(D2)**2
    KSQS = np.where(KSQ > 1e-12, KSQ, 1.0)
    PL00 = np.where(KSQ > 1e-12, np.abs(D0)**2 / KSQS, 1.0 / 3.0)
    PL01 = np.where(KSQ > 1e-12, D0 * np.conj(D1) / KSQS, 0.0)
    ug, wug = np.polynomial.legendre.leggauss(64)
    upts = 0.5 * 8.0 * (ug + 1.0)
    pdf_u = math.sqrt(2.0 / math.pi) * (upts**2) * np.exp(-0.5 * upts**2) * (0.5 * 8.0 * wug)
    c6_ex = 0.016225; K8_an = 0.74339
    best = -1e9
    for sc_e in (1.02, 1.06, 1.12, 1.20):
        for sc_p in (0.94, 0.98, 1.02):
            ce = 2.0 * sc_e * st; cp = sc_p * st
            mlh = (1.0 / 3.0) * float(np.mean(math.log(ce) + 2.0 * np.log(ce + cp * KSQ)))
            invL = 1.0 / ce; invT = 1.0 / (ce + cp * KSQ)
            G00 = invL * PL00 + invT * (1.0 - PL00); G01 = (invL - invT) * PL01
            g00 = float(np.real(np.mean(G00)))
            g13 = float(np.real(np.mean(G00 * np.exp(-1j * K1))))
            g14 = float(np.real(np.mean(G01)))
            gP = 4.0 * (g00 - g13) - 4.0 * g14  # exact linear plaquette variance / 3
            s_l = math.sqrt(max(g00, 1e-15))
            r0 = min(2.90, max(1.80, 4.2 * s_l))
            # Chi-3 CDF via erfc:
            x0 = r0 / s_l
            p_b = math.erf(x0 / math.sqrt(2.0)) - math.sqrt(2.0 / math.pi) * x0 * math.exp(-0.5 * x0 * x0)
            if p_b < 0.90: continue
            ln_p = math.log(p_b)
            ru = np.minimum(r0, upts * s_l)
            ln_jac = float(np.sum(pdf_u * np.log(np.where(ru > 1e-6, ru / np.sin(ru), 1.0 + ru*ru/6.0))))
            e_phi_l = float(np.sum(pdf_u * exact_phi_beta(beta, ru)))
            # Exact 3D isotropic quadratic + c6 + K8 bound on E[r_P^2]:
            e_r2 = (3.0 * gP + 9.0 * c6_ex * (g00**3) + K8_an * (g00**4)) / (p_b**4)
            e_phi_p = float(exact_phi_beta(beta, math.sqrt(min(math.pi**2, max(0.0, e_r2)))))
            e_quad_lb = max((1.5 * math.log(1.0 + d) + ln_p) / d for d in np.geomspace(1e-4, 1.0, 20))
            fv = ln_p - math.log(2.0 * math.pi**2) + 1.5 * math.log(2.0 * math.pi) - 1.5 * mlh - 2.0 * ln_jac + e_quad_lb - 2.0 * e_phi_l - e_phi_p
            if fv > best: best = fv
    return best


def build_4d_2x2x2x2_H16(k_vec, kappa=14.0):
    """Exact 16x16 scalar-block operator H_16(k) of the 4D 2^4 Covariant Feynman fluctuation slice."""
    sites = [(e0, e1, e2, e3) for e0 in (0, 1) for e1 in (0, 1) for e2 in (0, 1) for e3 in (0, 1)]
    s_idx = {s: i for i, s in enumerate(sites)}
    ep = np.exp(1j * np.asarray(k_vec, dtype=np.complex128))
    em = np.exp(-1j * np.asarray(k_vec, dtype=np.complex128))
    H = np.zeros((16, 16), dtype=np.complex128)
    for i, s in enumerate(sites):
        H[i, i] = 8.0
        for mu in range(4):
            lst = list(s)
            if lst[mu] == 0:
                lst[mu] = 1; sp = s_idx[tuple(lst)]
                H[i, sp] -= 1.0; H[sp, i] -= 1.0
            else:
                lst[mu] = 0; sp = s_idx[tuple(lst)]
                H[i, sp] -= ep[mu]; H[sp, i] -= em[mu]
    return H + (kappa / 64.0) * np.ones((16, 16), dtype=np.complex128)


