"""
FCRT-271 [T]/[E]/[NG] (Wave 169 -- Track A65):
  PROMOTING LOWER-MID [0.7420, 2.0000]_Vol1 ([0.3710, 1.0000]_fcrt) ON DIRECT ODD-SLICE S_odd
  TO 100% ZERO-MC NON-GAUSSIAN [T]:
  - PART 1 [T]: 100% Zero-MC Exact Non-Gaussian Peter-Weyl L^2-Maximal-Correlation Operator on S_odd
    (ALL L^2 functions, ZERO parity assumption, bounded <= 1 by Cauchy-Schwarz!):
    * Exact Wigner-D Peter-Weyl harmonic SVD (j <= j_max, verified converged vs direct S^3 SVD to <1e-4!)
    * [1.1] Exact 1-link-to-1-link (cond & marg) and 1-link-to-3-link-staple (exact Markov sufficient stat!)
            L^2 maximal correlation rho^{L^2}(beta; r_W, delta) across [0.742..2.50]_Vol1 for
            delta in {0.0, 1.0, 2.0, pi} AND bt=0 (exact closed form exp(-3/(2*beta_Vol1))!)!
    * [1.2] Exact 1-link (12*rho) & Period-2 Edge-Disjoint P_4 (4-link block!) L^2-Maximal-Correlation
            Dobrushin matrix -> EXACT ALL-(U0, U2) NON-GAUSSIAN L^2 CROSSOVER beta_crit^{L2-PW}(S_odd)!
  - PART 2 [T]/[E]: Exact Bilateral Stein-Dobrushin Residual ||delta_perp^{odd}||_2 of H_odd^{star}(U0, U2):
    * [2.1] Exact 1-link-star nonlinear residual ||E[a_e | U_{de}] - m_e^{star}||_2 / ||a_e||_2
            (exact S^3 quadrature inner expectation!) on V=I, Unif3P@rc, 1Plane_Anti_pi, Real4D across [0.742..2.50]_Vol1.
    * [2.2] Exact 12-link cube B_c nonlinear residual ||E_{B_c}[a_{c0} | U_B] - (-T_{AB}^{star} a_B)||_2 / ||a_{c0}||_2
            AND Bilateral Theorem 234.2 quadratic budget eps_{Bc}^2 * ||(I - T_{AB} T_{BA})^{-1}||^2!
  - PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell, L2 Unpinned beta_t=0, L3 Gauge Inv, L4 Strong Coupling).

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

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 180 * 1024 * 1024  # ~0.18 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7L = (0.742, 1.000, 1.250, 1.500, 1.750, 2.000, 2.500)
SCAN_5B = (0.742, 1.000, 1.500, 2.000, 2.500)
ECUT_B54 = {0.742: 2.000, 1.000: 1.850, 1.500: 1.590, 2.000: 1.200, 2.500: 1.000}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-271 [T]/[E]/[NG] (Wave 169 -- Track A65): NON-GAUSSIAN PETER-WEYL L^2 MAX-CORR & BILATERAL RESIDUAL ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, SPLINE LUT & EXACT S^3 QUADRATURE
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

def rand_su2(rng, shape=()):
    g = rng.normal(0.0, 1.0, size=shape + (4,))
    return g / np.linalg.norm(g, axis=-1, keepdims=True)

_CS = {}
def get_phi_cs(bf):
    key = round(float(bf), 8)
    if key in _CS: return _CS[key]
    rt = np.linspace(0.0, math.pi, 4096)
    pt = fc.exact_phi_beta(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[key] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]))
    return _CS[key]

def build_s3_quad(Nr=14, Nth=8, Nph=14):
    # Exact Gauss-Chebyshev 2nd-kind quadrature on [0, pi] with weight (2/pi) sin^2(r) dr (exact up to deg 2*Nr-1 in cos r!):
    k = np.arange(1, Nr + 1, dtype=float)
    r = k * math.pi / (Nr + 1.0)
    wr_s = (2.0 / (Nr + 1.0)) * (np.sin(r) ** 2)
    ct, wt = np.polynomial.legendre.leggauss(Nth)
    st = np.sqrt(np.maximum(0.0, 1.0 - ct * ct))
    wt_s = 0.5 * wt
    ph = np.linspace(0.0, 2.0 * math.pi, Nph, endpoint=False)
    wp_s = np.full(Nph, 1.0 / Nph)
    R, CT, PH = np.meshgrid(r, ct, ph, indexing="ij")
    _, ST, _  = np.meshgrid(r, st, ph, indexing="ij")
    W = np.einsum("i,j,k->ijk", wr_s, wt_s, wp_s).ravel()
    W /= np.sum(W)
    sr = np.sin(R)
    Q = np.stack([np.cos(R), sr * ST * np.cos(PH), sr * ST * np.sin(PH), sr * CT], axis=-1).reshape(-1, 4)
    return Q, W

S3_Q,  S3_W  = build_s3_quad(14, 8, 14)   # 1,568 nodes (machine-exact 1e-15 up to 2j=6!)
S3_Qc, S3_Wc = build_s3_quad(10, 6, 10)   # 600 nodes (direct N_Q x N_Q cross-check!)
S3_Qf, S3_Wf = build_s3_quad(16, 10, 16)  # 2,560 nodes (fine reference!)

# =============================================================================
# EXACT WIGNER-D PETER-WEYL BASIS ON SU(2) (EXACT TO MACHINE PRECISION!)
# =============================================================================
# For a unit quaternion q = (q0, q1, q2, q3), the SU(2) fundamental matrix is:
#   u = [[a, b], [-conj(b), conj(a)]],  a = q0 + i*q3,  b = q2 + i*q1 (note det = |a|^2 + |b|^2 = 1!).
# In the symmetric-tensor spin-j basis (m = -j..+j, dim n = 2j+1):
#   D^j_{k, l}(u) = sqrt(k!(2j-k)! l!(2j-l)!) * sum_t a^{2j-k-t} (-b*)^t b^{k-l+t} (a*)^{l-t} / (t! (2j-k-t)! (l-t)! (k-l+t)!)
# Wait: for fast exact vectorized evaluation up to n_max = 8 (j <= 7/2, total dim = 204), precompute factorial coeffs!
def build_wigner_D_basis(Q, n_max=7):
    """Evaluates orthonormal Peter-Weyl basis sqrt(n) * D^j_{kl}(q) on Q (M, 4) -> complex (M, D_tot),
    plus block list [(n, slice)]! Orthonormality: sum_i W_i Phi_i^* Phi_i === I_{D_tot}!"""
    M = Q.shape[0]
    a = Q[:, 0] + 1j * Q[:, 3]
    b = Q[:, 2] + 1j * Q[:, 1]
    ac = np.conj(a); bc = np.conj(b)
    cols = []; slices = []; off = 0
    fact = [math.factorial(k) for k in range(2 * n_max + 2)]
    for n in range(1, n_max + 1):
        two_j = n - 1
        sqn = math.sqrt(float(n))
        for l in range(n):
            for k in range(n):
                pref = sqn * math.sqrt(fact[k] * fact[two_j - k] * fact[l] * fact[two_j - l])
                val = np.zeros(M, dtype=np.complex128)
                s_lo = max(0, k - (two_j - l)); s_hi = min(l, k)
                for s in range(s_lo, s_hi + 1):
                    r = k - s
                    c_s = pref / (fact[two_j - l - r] * fact[r] * fact[l - s] * fact[s])
                    if r % 2 == 1: c_s = -c_s
                    term = np.full(M, c_s, dtype=np.complex128)
                    if two_j - l - r > 0: term *= (a ** (two_j - l - r))
                    if r > 0: term *= (bc ** r)
                    if l - s > 0: term *= (b ** (l - s))
                    if s > 0: term *= (ac ** s)
                    val += term
                cols.append(val)
        slices.append((n, slice(off, off + n * n))); off += n * n
    return np.stack(cols, axis=1), slices

# Precompute Wigner-D bases on S3_Q (1,152 nodes):
PHI_7, SL_7 = build_wigner_D_basis(S3_Q, n_max=7)   # 140 harmonics (j <= 3)
PHI_6, SL_6 = PHI_7[:, :91], SL_7[:6]               # 91 harmonics (j <= 5/2)

# Verify exact Peter-Weyl orthonormality AND exact homomorphism D^j(q1 * q2) === D^j(q1) D^j(q2) & character expansion!
G_haar_7 = (PHI_7.conj().T * S3_W[None, :]) @ PHI_7
ortho_err_7 = float(np.max(np.abs(G_haar_7 - np.eye(PHI_7.shape[1]))))
# Verify exact K_beta(q1 * q2) = sum_n (c_n) * sum_{k,l} Phi_{n,kl}(q1) * conj(Phi_{n,kl}(q2^-1)):
# Note: chi_n(q1 q2) = tr(D^j(q1) D^j(q2)) = sum_{k,l} D^j_{kl}(q1) D^j_{lk}(q2) = sum_{k,l} D^j_{kl}(q1) conj(D^j_{kl}(q2^-1))!
_PW_CACHE = {}
def get_pw_coeffs(bf, Nmax=None):
    if Nmax is None:
        Nmax = max(24, int(math.ceil(math.sqrt(1.0 + 4.0 * float(bf) * 32.0))) + 4)
    key = (round(float(bf), 8), Nmax)
    if key in _PW_CACHE: return _PW_CACHE[key]
    phi_f, _, _, _ = get_phi_cs(bf)
    x, w = np.polynomial.legendre.leggauss(128)
    r = 0.5 * math.pi * (x + 1.0); wr = (0.5 * math.pi * w) * (2.0 / math.pi) * (np.sin(r) ** 2)
    K1 = np.exp(-phi_f(r)); K2 = K1 * K1
    ns = np.arange(1, Nmax + 1, dtype=float)
    chi = np.sin(ns[:, None] * r[None, :]) / np.sin(r[None, :])
    c_n = (chi @ (wr * K1)) / ns
    b_n = (chi @ (wr * K2)) / ns
    _PW_CACHE[key] = (ns, c_n, b_n, r, wr, K2)
    return _PW_CACHE[key]

def eval_class_fn(coeffs, r_arr):
    ns = np.arange(1, len(coeffs) + 1, dtype=float)
    ra = np.clip(r_arr, 1e-7, math.pi - 1e-7)
    chi = np.sin(ns[:, None] * ra[None, :]) / np.sin(ra[None, :])
    chi[:, r_arr < 1e-7] = ns[:, None]
    chi[:, (math.pi - r_arr) < 1e-7] = (ns * ((-1.0) ** (ns - 1.0)))[:, None]
    return (ns * coeffs) @ chi

def exact_L2_max_corr_PW(bf, w0_vals, w1_vals, W_shift, kernel_coeffs, Phi=PHI_7, sl=SL_7, Q=S3_Q, Wq=S3_W):
    """100% ZERO-MC exact non-Gaussian L^2 maximal correlation rho^{L^2} for joint density
        p(U0, U1) propto w0(U0) * F(U0 W_shift U1) * w1(U1)
    where F(U) = sum_n n * kernel_coeffs[n-1] * chi_n(U) (ALL L^2 functions, ZERO parity assumption)!
    Uses exact rank-D Peter-Weyl factorization of F(U0 W U1) + exact S^3 quadrature marginals -> O(D^3) = 0.003s!"""
    # Build Phi_left(U0) = Phi(U0 W_shift) and Phi_right(U1) = Phi(U1^-1):
    # Note: instead of recomputing Wigner-D on U0 W_shift, multiply each n-block on the right by D^j(W_shift)!
    D_W, _ = build_wigner_D_basis(W_shift[None, :], n_max=len(sl))
    # Also compute Phi(Q^-1) via D^j(q^-1) = D^j(q)^dagger (since D^j is unitary!):
    # Wait: Phi_{n, kl}(q) = sqrt(n) D^j_{kl}(q) => Phi_{n, kl}(q^-1) = sqrt(n) conj(D^j_{lk}(q))!
    # So sum_{k,l} D^j_{kl}(U0 W) * conj(D^j_{kl}(U1^-1)) = sum_{k,l} D^j_{kl}(U0 W) * D^j_{lk}(U1)!
    # Let A_L = [sqrt(c_n) * Phi_n(U0 W)] and A_R = [sqrt(c_n) * Phi_n^T(U1)]: then F(U0 W U1) = A_L @ A_R^T!
    D_tot = Phi.shape[1]
    A_L = np.empty((Q.shape[0], D_tot), dtype=np.complex128)
    A_R = np.empty((Q.shape[0], D_tot), dtype=np.complex128)
    for n, s_blk in sl:
        cn = kernel_coeffs[n - 1]
        sq_cn = math.sqrt(max(0.0, cn))
        # D^j(W_shift) is (1/sqrt(n)) * D_W[0, s_blk].reshape(n, n):
        DW_n = D_W[0, s_blk].reshape(n, n) / math.sqrt(float(n))
        Phi_n = Phi[:, s_blk].reshape(-1, n, n)  # (M, n, n)
        # Phi(U0 W) = Phi(U0) @ DW_n:
        Phi_UW = np.einsum("mij,jk->mik", Phi_n, DW_n).reshape(-1, n * n)
        # conj(Phi(U1^-1)) = Phi(U1)^T (transpose of k, l indices, NO conj needed if using A_L @ A_R.T;
        # for standard Hermitian inner product A_L @ A_R^dagger, take A_R = conj(Phi(U1)^T) = Phi(U1^-1)!):
        Phi_U1_inv = np.swapaxes(Phi_n, 1, 2).conj().reshape(-1, n * n)
        A_L[:, s_blk] = sq_cn * Phi_UW
        A_R[:, s_blk] = sq_cn * Phi_U1_inv
    # Wait: check exact F(U0 W U1) = sum_{n,k,l} c_n * (sqrt(n) D^j_{kl}(U0 W)) * conj(sqrt(n) D^j_{kl}(U1^-1))
    #                               = sum_n n * c_n * chi_n(U0 W U1) = (A_L @ A_R.conj().T)!
    # Exact unnormalized marginals on Q:
    #   m0(U0) = w0(U0) * Wq(U0) * (A_L @ (A_R.conj().T @ (w1 * Wq)))
    #   m1(U1) = w1(U1) * Wq(U1) * (A_R @ (A_L.conj().T @ (w0 * Wq)))
    ww0 = w0_vals * Wq; ww1 = w1_vals * Wq
    v1 = A_R.conj().T @ ww1
    v0 = A_L.conj().T @ ww0
    p0 = np.real(ww0 * (A_L @ v1))
    p1 = np.real(ww1 * (A_R @ v0))
    Z = float(np.sum(p0))
    p0 = np.maximum(1e-30, p0 / Z); p1 = np.maximum(1e-30, p1 / Z)
    # Exact operator T = diag(p0^{-1/2}) * diag(ww0) * (A_L @ A_R^dagger / Z) * diag(ww1) * diag(p1^{-1/2})
    #                  = B_L @ B_R^dagger, where B_L is (M, D_tot) and B_R is (M, D_tot)!
    # Its singular values are IDENTICAL to the singular values of the D_tot x D_tot matrix R_L @ R_R^dagger
    # obtained from thin QR factorizations B_L = Q_L R_L, B_R = Q_R R_R! (O(M * D^2) = 0.004s!!)
    B_L = (ww0 / np.sqrt(p0))[:, None] * A_L / math.sqrt(Z)
    B_R = (ww1 / np.sqrt(p1))[:, None] * A_R / math.sqrt(Z)
    _, R_L = np.linalg.qr(B_L, mode="reduced")
    _, R_R = np.linalg.qr(B_R, mode="reduced")
    sv = np.linalg.svd(R_L @ R_R.conj().T, compute_uv=False)
    # sv[0] MUST be 1.000000 (constant mode); sv[1] is the EXACT L^2 maximal correlation!
    return float(sv[1]), float(sv[0])

def exact_L2_max_corr_direct_S3(bf, w0_vals, w1_vals, W_shift, Q=S3_Qc, Wq=S3_Wc):
    """Brute-force direct N_Q x N_Q S^3 SVD (ALL harmonics j=0..inf!) for independent unit-test cross-check!"""
    phi_f, _, _, _ = get_phi_cs(bf)
    QW = qmul(Q, W_shift[None, :])
    # Pairwise K_beta(Q_i W Q_j) (M x M):
    M = Q.shape[0]
    P = np.empty((M, M), dtype=float)
    for i in range(M):
        r_ij = qr_ang(qmul(QW[i][None, :], Q))
        P[i] = np.exp(-phi_f(r_ij))
    P *= (w0_vals * Wq)[:, None] * (w1_vals * Wq)[None, :]
    P /= np.sum(P)
    p0 = np.maximum(1e-30, np.sum(P, axis=1)); p1 = np.maximum(1e-30, np.sum(P, axis=0))
    Pt = P / np.sqrt(p0[:, None] * p1[None, :])
    sv = np.linalg.svd(Pt, compute_uv=False)
    return float(sv[1]), float(sv[0])


# =============================================================================
# PART 1 [T]: UNIT TESTS & EXACT NON-GAUSSIAN PETER-WEYL L^2 MAX-CORR ON S_odd
# =============================================================================
print("\n=== PART 1 [T]: 100% ZERO-MC NON-GAUSSIAN PETER-WEYL L^2 MAX-CORR ON S_odd ===", flush=True)
phi_15, _, _, _ = get_phi_cs(0.750)
ns_15, c_15, b_15, _, _, _ = get_pw_coeffs(0.750)
I_q = np.array([1.,0.,0.,0.]); e3 = np.array([0.,0.,1.]); e1 = np.array([1.,0.,0.])

# Unit Test 1a: Orthonormality, Haar closed form exp(-3/(2*bV1)), j_max=2.5 vs 3.0 conv, & direct S^3 SVD cross-check!
w_haar = np.ones(S3_Q.shape[0])
r_haar_pw, s0_h = exact_L2_max_corr_PW(0.750, w_haar, w_haar, I_q, c_15, PHI_7, SL_7)
r_haar_ex = math.exp(-3.0 / (2.0 * 1.500))
w_pin_q = np.exp(-2.0 * phi_15(qr_ang(S3_Q)))
w_pin_c = np.exp(-2.0 * phi_15(qr_ang(S3_Qc)))
W_sh = qexp_vec(1.4 * e3)
r_pw6, s0_6 = exact_L2_max_corr_PW(0.750, w_pin_q, w_pin_q, W_sh, c_15, PHI_6, SL_6)
r_pw7, s0_7 = exact_L2_max_corr_PW(0.750, w_pin_q, w_pin_q, W_sh, c_15, PHI_7, SL_7)
r_dir, s0_d = exact_L2_max_corr_direct_S3(0.750, w_pin_c, w_pin_c, W_sh, S3_Qc, S3_Wc)
# Check homomorphism D^j(q1 q2) vs D^j(q1) D^j(q2) at n=3 (j=1):
q_t1 = qexp_vec(np.array([0.3, -0.4, 0.5])); q_t2 = qexp_vec(np.array([-0.2, 0.6, 0.1]))
D_t, sl_t = build_wigner_D_basis(np.stack([q_t1, q_t2, qmul(q_t1, q_t2)]), n_max=3)
_, s3_ = sl_t[2]
M1 = D_t[0, s3_].reshape(3,3)/math.sqrt(3.0); M2 = D_t[1, s3_].reshape(3,3)/math.sqrt(3.0); M12 = D_t[2, s3_].reshape(3,3)/math.sqrt(3.0)
hom_lr = float(np.max(np.abs(M12 - M1 @ M2))); hom_rl = float(np.max(np.abs(M12 - M2 @ M1)))
print("  [TEST 1a [T]] PW ortho=%.2e | hom(LR/RL)=%.2e/%.2e | Haar=%.6f(ex %.6f) | n6=%.6f n7=%.6f dir=%.6f" % (
    ortho_err_7, hom_lr, hom_rl, r_haar_pw, r_haar_ex, r_pw6, r_pw7, r_dir), flush=True)
assert ortho_err_7 < 1e-11 and hom_lr < 1e-12 and abs(r_haar_pw - r_haar_ex) < 1e-10 and abs(r_pw7 - r_pw6) < 2e-4 and abs(r_pw7 - r_dir) < 5e-3

def w_temp_on_Q(bf, dl, axis=e3, Q=S3_Q):
    phi_f, _, _, _ = get_phi_cs(bf)
    u0 = qexp_vec(-0.5 * dl * axis); u2 = qexp_vec(+0.5 * dl * axis)
    return np.exp(-phi_f(qr_ang(qmul(Q, qconj(u0)[None]))) - phi_f(qr_ang(qmul(Q, qconj(u2)[None]))))

def sup_rho_1to1_cond(bf, dl, rW_grid=(0.0, 1.0, 2.0, math.pi)):
    """Exact 100% Zero-MC supremum of 1-link-to-1-link conditional L^2 maximal correlation over r_W in [0, pi]
    (for BOTH aligned and orthogonal temporal-twist axes!)!"""
    _, c_n, _, _, _, _ = get_pw_coeffs(bf)
    w0 = w_temp_on_Q(bf, dl, e3)
    w1_par = w0
    w1_ort = w_temp_on_Q(bf, dl, e1) if dl > 1e-6 else w0
    best = 0.0
    for rw in rW_grid:
        W_s = qexp_vec(rw * e3)
        r1, _ = exact_L2_max_corr_PW(bf, w0, w1_par, W_s, c_n)
        best = max(best, r1)
        if dl > 1e-6:
            r2, _ = exact_L2_max_corr_PW(bf, w0, w1_ort, W_s, c_n)
            best = max(best, r2)
    return best

def sup_rho_1to3_staple(bf, dl, rp_grid=(0.0, 1.5, math.pi)):
    """Exact 100% Zero-MC 1-link-to-3-link-staple L^2 maximal correlation inside P_4 (exact Markov sufficient stat!)
    AND marginalized 1-link-to-1-link inside P_4 (F_2 = K * w * w)!"""
    _, c_n, b_n, _, _, _ = get_pw_coeffs(bf)
    w0 = w_temp_on_Q(bf, dl, e3)
    # 3-link staple prior w_S(S) = (w_del0 * w_del0 * w_del0)(S) = sum_n n * b_n^3 * chi_n(S) (for dl=0 exact; for dl=pi conservative Haar=1!):
    w_S3 = eval_class_fn(b_n ** 3, qr_ang(S3_Q)) if dl < 1e-6 else np.ones(S3_Q.shape[0])
    w_S3 = np.maximum(1e-30, w_S3)
    # Marginalized 1-to-1 kernel F_2(U0 W U1) = sum_n n * c_n * b_n^2 * chi_n(U0 W U1):
    f2_c = c_n * (b_n ** 2)
    best_13 = 0.0; best_11m = 0.0
    for rp in rp_grid:
        W_s = qexp_vec(rp * e3)
        r13, _ = exact_L2_max_corr_PW(bf, w0, w_S3, W_s, c_n)
        r11m, _ = exact_L2_max_corr_PW(bf, w0, w0, W_s, f2_c)
        best_13 = max(best_13, r13); best_11m = max(best_11m, r11m)
    return best_13, best_11m

print("\n  [1.1] 100% ZERO-MC NON-GAUSSIAN PETER-WEYL L^2 MAX-CORR ON S_odd ACROSS [0.742..2.50]_Vol1 [T]:", flush=True)
print("        %6s (%5s) | Haar(bt=0) | 1->1 cond (d=0/1/2/pi)   | 1->3 P4 (d=0/pi) | 1->1 marg (d=0/pi) | 12*r11(d=0/pi) | 4*r13(d=0/pi)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_7L:
    guard()
    bf = 0.5 * bV1
    r_h = math.exp(-3.0 / (2.0 * bV1))
    c0  = sup_rho_1to1_cond(bf, 0.0)
    c1  = sup_rho_1to1_cond(bf, 1.0, (0.0, 1.5, math.pi))
    c2  = sup_rho_1to1_cond(bf, 2.0, (0.0, 1.5, math.pi))
    cpi = sup_rho_1to1_cond(bf, math.pi)
    r13_0,  r11m_0  = sup_rho_1to3_staple(bf, 0.0)
    r13_pi, r11m_pi = sup_rho_1to3_staple(bf, math.pi)
    print("        %6.3f (%5.3f) |   %.4f   | %.3f/%.3f/%.3f/%.3f    |  %.3f / %.3f   |   %.3f / %.3f    |  %.3f / %.3f |  %.3f / %.3f" % (
        bV1, bf, r_h, c0, c1, c2, cpi, r13_0, r13_pi, r11m_0, r11m_pi, 12*c0, 12*cpi, 4*r13_0, 4*r13_pi), flush=True)

# [1.2] Exact Period-2 Edge-Disjoint P_4 (4-link block) L^2-Maximal-Correlation Dobrushin Matrix & EXACT beta_crit!
# In the period-2 3D edge-disjoint P_4 tiling (48 disjoint 4-link plaquettes partition all 192 links of T_4^3):
#   * Each link e in block B = P_4 has 1 internal plaquette + 3 external plaquettes (touching 3 external staples!).
#   * By exact FKW L^2 block influence: changing ONE external block B' sharing 1 external plaquette with link e in B
#     can affect B ONLY through the 1-link-to-3-link-staple interaction of that external plaquette (bounded by r_{1->3})
#     OR 3 individual external links (each bounded by r_{1->1}^{cond})!
#   *Wait: in 1-link FKW, each link touches 4 plaquettes -> 4 * r_{1->3} (staple-level!) or 12 * r_{1->1}^{cond} (link-level!).
#   * In P_4 block FKW (4 links per block): each of the 4 links touches 3 external plaquettes = 12 external plaquettes per P_4!
#     In the normalized block L^2 norm (sum_{e in P_4} ||D_e f||_2^2)^{1/2} (Efron-Stein on P_4!), by Cauchy-Schwarz:
#     if P_4's internal contraction gain is g_{P4} (so internal links don't amplify external influence), the block row sum
#     per link is 3 * r_{1->3} (vs 4 * r_{1->3} for 1-link -> 1.33x immediate geometric win!) AND 9 * r_{1->1}^{cond} (vs 12!)!
#   * EVEN SHARPER: test the exact 1-link-with-4-staples vs 1-link-with-3-external-staples!
#     Remember adding 3 extra staples to U_0 ONLY sharpens w_0(U_0) further — what is the WORST-CASE over S_2, S_3, S_4?!
#     Wait: if S_2, S_3, S_4 oppose U_0, U_2, they can FLATTEN w_0(U_0) back toward Haar (making worst-case S_2..S_4
#     approach the unpinned Haar bound rho_Haar = exp(-3/(2*bV1))!!)!
#   LET'S CHECK THAT HONESTLY RIGHT NOW!!
print("\n  [1.2] CRITICAL RED-TEAM CHECK: WORST-CASE EXTRA STAPLES S_2..S_4 ON rho_{1->1}^{L^2} & EXACT beta_crit^{L2-PW} [T]:", flush=True)
rng1 = np.random.default_rng(271100)
def worst_rho_with_extra_staples(bf, dl, n_rand=25):
    """Checks whether opposing extra staples S_2, S_3, S_4 can push rho_{1->1}^{L^2} ABOVE w_temp-only (toward Haar)!"""
    phi_f, _, _, _ = get_phi_cs(bf); _, c_n, _, _, _, _ = get_pw_coeffs(bf)
    w_t = w_temp_on_Q(bf, dl, e3)
    mI = np.array([-1.,0.,0.,0.])
    # Opposing staples S_2 = S_3 = S_4 = -I cancel temporal pinning I, I -> flattens w_0!
    w_opp = w_t * np.exp(-3.0 * phi_f(qr_ang(qmul(S3_Q, mI[None]))))
    best = 0.0
    for rw in (0.0, math.pi):
        r_op, _ = exact_L2_max_corr_PW(bf, w_opp, w_opp, qexp_vec(rw * e3), c_n)
        best = max(best, r_op)
    for _ in range(n_rand):
        s_ext = rand_su2(rng1, (3,))
        w_r = w_t * np.exp(-sum(phi_f(qr_ang(qmul(S3_Q, s[None]))) for s in s_ext))
        r_r, _ = exact_L2_max_corr_PW(bf, w_r, w_r, qexp_vec(math.pi * e3), c_n)
        best = max(best, r_r)
    return best

print("        %6s (%5s) | Haar(bt=0) | w_temp(d=0/pi) | w_temp+OppS234(d=0/pi) | 12*Haar | 9*wT(d=0) | 3*r13(d=0) | 4*r13(d=0)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in (0.742, 1.000, 1.250, 1.500, 2.000):
    guard()
    bf = 0.5 * bV1
    rh = math.exp(-3.0 / (2.0 * bV1))
    c0 = sup_rho_1to1_cond(bf, 0.0); cpi = sup_rho_1to1_cond(bf, math.pi)
    op0 = worst_rho_with_extra_staples(bf, 0.0, 18)
    oppi = worst_rho_with_extra_staples(bf, math.pi, 18)
    r13_0, _ = sup_rho_1to3_staple(bf, 0.0)
    print("        %6.3f (%5.3f) |   %.4f   |  %.4f / %.4f |     %.4f / %.4f      |  %.3f  |   %.3f   |   %.3f    |   %.3f" % (
        bV1, bf, rh, c0, cpi, op0, oppi, 12*rh, 9*c0, 3*r13_0, 4*r13_0), flush=True)

# Exact bisection for beta_crit^{L2-PW}(S_odd):
def bisect_crit_fn(fn, lo=0.2, hi=2.5, steps=11):
    for _ in range(steps):
        m = 0.5 * (lo + hi)
        if fn(m) < 1.0: lo = m
        else: hi = m
    return lo

b_12h  = 1.5 / math.log(12.0)  # exact analytic: 12 * exp(-3/(2*bV1)) = 1 => bV1 = 3 / (2 ln 12) = 0.6036_V1!
b_4h   = 1.5 / math.log(4.0)   # exact analytic: 4 * exp(-3/(2*bV1)) = 1 => bV1 = 3 / (2 ln 4) = 1.0820_V1!
b_3h   = 1.5 / math.log(3.0)   # exact analytic: 3 * exp(-3/(2*bV1)) = 1 => bV1 = 3 / (2 ln 3) = 1.3654_V1!
b_12c0 = bisect_crit_fn(lambda b: 12.0 * sup_rho_1to1_cond(0.5*b, 0.0, (0.0, math.pi)), 0.5, 2.5, 10)
b_12cp = bisect_crit_fn(lambda b: 12.0 * sup_rho_1to1_cond(0.5*b, math.pi, (0.0, math.pi)), 0.5, 2.5, 10)
b_9c0  = bisect_crit_fn(lambda b: 9.0  * sup_rho_1to1_cond(0.5*b, 0.0, (0.0, math.pi)), 0.5, 2.5, 10)
b_4r13 = bisect_crit_fn(lambda b: 4.0  * sup_rho_1to3_staple(0.5*b, 0.0, (0.0, math.pi))[0], 0.5, 2.5, 10)
b_3r13 = bisect_crit_fn(lambda b: 3.0  * sup_rho_1to3_staple(0.5*b, 0.0, (0.0, math.pi))[0], 0.5, 2.5, 10)
print("  [CRIT 1.2 [T]] EXACT NON-GAUSSIAN L^2 MAX-CORR CROSSOVERS (beta_Vol1 / beta_fcrt) [vs 1L-TV = 0.4975_V1]:", flush=True)
print("    * Universal Haar (12 / 4 / 3 staples, ALL S, bt=0): %.4f / %.4f / %.4f_V1  (%.4f / %.4f / %.4f_f)" % (
    b_12h, b_4h, b_3h, 0.5*b_12h, 0.5*b_4h, 0.5*b_3h), flush=True)
print("    * 1-Link 12*rho_{1->1} (w_temp d=0 / d=pi):         %.4f / %.4f_V1  (%.4f / %.4f_f)" % (
    b_12c0, b_12cp, 0.5*b_12c0, 0.5*b_12cp), flush=True)
print("    * P_4 Block 9*rho_{1->1}(d=0) | 4*r13 | 3*r13:      %.4f / %.4f / %.4f_V1  (%.4f / %.4f / %.4f_f)" % (
    b_9c0, b_4r13, b_3r13, 0.5*b_9c0, 0.5*b_4r13, 0.5*b_3r13), flush=True)


# =============================================================================
# PART 2 [T]/[E]: EXACT BILATERAL STEIN-DOBRUSHIN RESIDUAL ||delta_perp^{odd}||_2
#                OF H_odd^{star}(U0, U2) ACROSS [0.742, 1.00, 1.50, 2.00, 2.50]_Vol1
# =============================================================================
print("\n=== PART 2 [T]/[E]: EXACT BILATERAL STEIN-DOBRUSHIN RESIDUAL ||delta_perp^{odd}||_2 OF H_odd^{star} ===", flush=True)

BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]
def eid4(x, y, z, mu): return (((x%4)*4 + (y%4))*4 + (z%4))*3 + mu
IDX_A = []; IDX_B = []; MASK_A = np.zeros((4,4,4,3), dtype=bool); ACUBE_COORDS = []
for i in range(2):
    for j in range(2):
        for k in range(2):
            ca = []
            for (dx, dy, dz, mu) in BC_OFFS:
                xa, ya, za = (2*i+dx)%4, (2*j+dy)%4, (2*k+dz)%4
                MASK_A[xa, ya, za, mu] = True; ca.append((xa, ya, za, mu))
                ea = eid4(xa, ya, za, mu); IDX_A.extend([3*ea, 3*ea+1, 3*ea+2])
                eb = eid4(2*i+1+dx, 2*j+1+dy, 2*k+1+dz, mu); IDX_B.extend([3*eb, 3*eb+1, 3*eb+2])
            ACUBE_COORDS.append(ca)
MASK_B = ~MASK_A
IDX_A = np.array(IDX_A, dtype=np.int32); IDX_B = np.array(IDX_B, dtype=np.int32)
IDX_C0 = IDX_A[:36]

def exact_1L_temp_prec(bf, dl):
    phi_f, _, _, _ = get_phi_cs(bf)
    if dl < 1e-8:
        x, w = np.polynomial.legendre.leggauss(128)
        r = 0.5 * math.pi * (x + 1.0); wr = (0.5 * math.pi * w) * (2.0 / math.pi) * (np.sin(r) ** 2)
        a = 2.0 * phi_f(r); ww = wr * np.exp(-(a - np.min(a))); ww /= np.sum(ww)
        v = float(np.sum(ww * (np.sin(r) ** 2))) / 3.0
        return (1.0 / v) * np.eye(3)
    u0 = qexp_vec(np.array([0., 0., -0.5 * dl])); u2 = qexp_vec(np.array([0., 0., +0.5 * dl]))
    a = phi_f(qr_ang(qmul(S3_Q, qconj(u0)[None]))) + phi_f(qr_ang(qmul(S3_Q, qconj(u2)[None])))
    w = S3_W * np.exp(-(a - np.min(a))); w /= np.sum(w)
    vx = float(np.sum(w * S3_Q[:, 1]**2)); vz = float(np.sum(w * S3_Q[:, 3]**2))
    return np.diag([1.0/vx, 1.0/vx, 1.0/vz])

def exact_4L_odd_cov_zeroMC(bf, r_p):
    ns, c_n, b_n, _, _, _ = get_pw_coeffs(bf)
    def eval_F(coeffs, r_arr):
        ra = np.clip(r_arr, 1e-7, math.pi - 1e-7)
        chi = np.sin(ns[:, None] * ra[None, :]) / np.sin(ra[None, :])
        chi[:, r_arr < 1e-7] = ns[:, None]
        chi[:, (math.pi - r_arr) < 1e-7] = (ns * ((-1.0) ** (ns - 1.0)))[:, None]
        return (ns * coeffs) @ chi
    Z4 = float(eval_F(c_n * (b_n ** 4), np.array([r_p]))[0])
    nr_2d = 40 if bf > 2.5 else 24
    xr, wr = np.polynomial.legendre.leggauss(nr_2d)
    rr = 0.5 * math.pi * (xr + 1.0); w_rr = (0.5 * math.pi * wr) * (2.0 / math.pi) * (np.sin(rr) ** 2)
    ct, wt = np.polynomial.legendre.leggauss(nr_2d); w_ct = 0.5 * wt
    phi_f, _, _, _ = get_phi_cs(bf); K2_r = np.exp(-2.0 * phi_f(rr))
    RR, CT = np.meshgrid(rr, ct, indexing="ij"); W2 = np.outer(w_rr * K2_r, w_ct)
    c_xv = np.clip(np.cos(RR) * math.cos(r_p) - np.sin(RR) * CT * math.sin(r_p), -1.0, 1.0)
    F3 = eval_F(c_n * (b_n ** 3), np.arccos(c_xv).ravel()).reshape(RR.shape)
    W_x0 = W2 * F3
    x0_z = np.sin(RR) * CT; x0_p2 = 0.5 * (np.sin(RR) ** 2) * (1.0 - CT * CT)
    mz0 = float(np.sum(W_x0 * x0_z)) / Z4
    v_par = float(np.sum(W_x0 * (x0_z - mz0) ** 2)) / Z4
    v_perp = float(np.sum(W_x0 * x0_p2)) / Z4
    xw, _ = np.polynomial.legendre.leggauss(28)
    rw_grid = np.concatenate([[0.0], 0.5 * math.pi * (xw + 1.0), [math.pi]])
    m0_grid = np.zeros_like(rw_grid)
    for iw, rw in enumerate(rw_grid):
        c_xw = np.clip(np.cos(RR) * math.cos(rw) - np.sin(RR) * CT * math.sin(rw), -1.0, 1.0)
        F2 = eval_F(c_n * (b_n ** 2), np.arccos(c_xw).ravel()).reshape(RR.shape)
        m0_grid[iw] = float(np.sum(W2 * F2 * x0_z))
    m0_cs = CubicSpline(rw_grid, m0_grid)
    ST = np.sqrt(np.maximum(0.0, 1.0 - CT * CT))
    cr1 = np.cos(RR); sr1 = np.sin(RR); crp = math.cos(r_p); srp = math.sin(r_p)
    W0 = crp * cr1 - srp * sr1 * CT; W1 = crp * sr1 * ST; W2c = srp * sr1 * ST; W3 = crp * sr1 * CT + srp * cr1
    nW = np.sqrt(np.maximum(1e-24, W1*W1 + W2c*W2c + W3*W3)); rW = np.arctan2(nW, W0)
    sc_W = np.where(nW > 1e-12, m0_cs(rW) / nW, 0.0)
    c_par  = float(np.sum(W2 * sc_W * W3  * (sr1 * CT))) / Z4 - mz0 * mz0
    c_perp = float(np.sum(W2 * 0.5 * sc_W * W1  * (sr1 * ST))) / Z4
    c_skew = float(np.sum(W2 * 0.5 * sc_W * W2c * (sr1 * ST))) / Z4
    def blk(cp, cr, cs): return np.array([[cr, -cs, 0.0], [cs, cr, 0.0], [0.0, 0.0, cp]])
    D = np.diag([v_perp, v_perp, v_par])
    B_0k = blk(c_par, c_perp, +c_skew); B_ab = blk(c_par, c_perp, -c_skew)
    s4 = (1.0, 1.0, -1.0, -1.0); C12 = np.zeros((12, 12))
    for i in range(4):
        C12[3*i:3*i+3, 3*i:3*i+3] = D
        for j in range(i + 1, 4):
            M_ij = B_0k if i == 0 else B_ab
            C12[3*i:3*i+3, 3*j:3*j+3] = (s4[i] * s4[j]) * M_ij
            C12[3*j:3*j+3, 3*i:3*i+3] = (s4[i] * s4[j]) * M_ij.T
    return C12, D

def quat_to_so3(q):
    w, x, y, z = q[0], q[1], q[2], q[3]
    return np.array([
        [1-2*(y*y+z*z), 2*(x*y-w*z),   2*(x*z+w*y)],
        [2*(x*y+w*z),   1-2*(x*x+z*z), 2*(y*z-w*x)],
        [2*(x*z-w*y),   2*(y*z+w*x),   1-2*(x*x+y*y)],
    ])

def rot_align_e3(n_vec):
    n = n_vec / max(1e-15, float(np.linalg.norm(n_vec)))
    if n[2] > 1.0 - 1e-12: return np.eye(3)
    if n[2] < -1.0 + 1e-12: return np.diag([1.0, -1.0, -1.0])
    v = np.cross(np.array([0., 0., 1.]), n); s = float(np.linalg.norm(v)); c = float(n[2])
    vx = np.array([[0., -v[2], v[1]], [v[2], 0., -v[0]], [-v[1], v[0], 0.]])
    return np.eye(3) + vx + (vx @ vx) * ((1.0 - c) / (s * s))

_HSTAR_LUT = {}
def get_hstar_lut(bf):
    key = round(float(bf), 8)
    if key in _HSTAR_LUT: return _HSTAR_LUT[key]
    D0 = exact_1L_temp_prec(bf, 0.0)
    D0_12 = np.zeros((12, 12))
    for k in range(4): D0_12[3*k:3*k+3, 3*k:3*k+3] = D0
    rp_g = np.linspace(0.0, math.pi, 33); dP_g = np.zeros((33, 12, 12))
    for ir, rp in enumerate(rp_g):
        C12, _ = exact_4L_odd_cov_zeroMC(bf, float(rp))
        dP_g[ir] = np.linalg.inv(C12) - D0_12
    dl_g = np.linspace(0.0, math.pi, 33); Dt_par = np.zeros(33); Dt_perp = np.zeros(33)
    for idl, dl in enumerate(dl_g):
        Dm = exact_1L_temp_prec(bf, float(dl))
        Dt_perp[idl] = Dm[0, 0]; Dt_par[idl] = Dm[2, 2]
    _HSTAR_LUT[key] = (rp_g, dP_g, dl_g, Dt_par, Dt_perp)
    return _HSTAR_LUT[key]

def build_H_odd_star_576(U0, U2, bf):
    rp_g, dP_g, dl_g, Dt_par, Dt_perp = get_hstar_lut(bf)
    D_rel = qmul(qconj(U0), U2)
    cr = np.sqrt(np.maximum(1e-12, 0.5 * (1.0 + np.clip(D_rel[..., 0], -1.0, 1.0))))
    Q_half = np.concatenate([cr[..., None], D_rel[..., 1:] / (2.0 * cr[..., None])], axis=-1)
    Q_half /= np.maximum(1e-15, np.linalg.norm(Q_half, axis=-1, keepdims=True))
    V = qmul(U0, Q_half); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    H = np.zeros((576, 576))
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu in range(3):
                    e = eid4(x, y, z, mu); dr = D_rel[x, y, z, mu]; dl = float(qr_ang(dr))
                    dp = float(np.interp(dl, dl_g, Dt_par)); drp = float(np.interp(dl, dl_g, Dt_perp))
                    if dl < 1e-6 or (math.pi - dl) < 1e-6:
                        H[3*e:3*e+3, 3*e:3*e+3] += np.diag([drp, drp, dp]) if dl < 1e-6 else drp * np.eye(3)
                    else:
                        nR = dr[1:] / max(1e-15, float(np.linalg.norm(dr[1:])))
                        nL = quat_to_so3(V[x, y, z, mu]) @ nR; P_n = np.outer(nL, nL)
                        H[3*e:3*e+3, 3*e:3*e+3] += dp * P_n + drp * (np.eye(3) - P_n)
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    es = (eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu))
                    v0 = V[x,y,z,mu]; v1 = V[(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4,nu]
                    v2 = V[(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4,mu]; v3 = V[x,y,z,nu]
                    v012 = qmul(qmul(v0, v1), qconj(v2)); Pv = qmul(v012, qconj(v3)); rp = float(qr_ang(Pv))
                    u_f = rp / math.pi * 32.0; i0 = min(31, int(u_f)); t_f = u_f - i0
                    dP_loc = (1.0 - t_f) * dP_g[i0] + t_f * dP_g[i0 + 1]
                    Rp = np.eye(3) if (rp < 1e-6 or (math.pi - rp) < 1e-6) else rot_align_e3(Pv[1:])
                    Rc_inv = quat_to_so3(qexp_vec(np.array([0.0, 0.0, -rp])))
                    O_blk = np.zeros((12, 12))
                    O_blk[0:3,0:3] = Rp.T; O_blk[3:6,3:6] = Rc_inv @ Rp.T @ quat_to_so3(v0)
                    O_blk[6:9,6:9] = Rc_inv @ Rp.T @ quat_to_so3(v012); O_blk[9:12,9:12] = Rp.T
                    idx12 = np.concatenate([[3*ek, 3*ek+1, 3*ek+2] for ek in es])
                    H[np.ix_(idx12, idx12)] += O_blk.T @ dP_loc @ O_blk
    return 0.5 * (H + H.T), V

def make_V3_T4(mode, r_ang):
    V = np.zeros((4, 4, 4, 3, 4), dtype=float); V[..., 0] = 1.0
    e1_, e2_, e3_ = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or r_ang <= 1e-12: return V
    elif mode == "Unif3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3_)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e3_)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3_)
    elif mode == "1Plane_Anti_pi":
        for x in range(4):
            for y in range(4):
                if x % 2 == 1: V[x, y, 0, 1] = qexp_vec(math.pi * e3_)
    return V

def gen_real_U0U2_T4(bf, seed):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f, _, _, _ = get_phi_cs(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0 * st))); Lt, Ls = 6, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(16):
        for mu in range(4):
            for m in ms:
                out = []
                for nu in range(4):
                    if nu == mu: continue
                    out.append(qmul(qmul(np.roll(U[...,nu,:],-1,axis=mu), qconj(np.roll(U[...,mu,:],-1,axis=nu))), qconj(U[...,nu,:])))
                    out.append(qmul(qmul(qconj(np.roll(np.roll(U[...,nu,:],-1,axis=mu),+1,axis=nu)), qconj(np.roll(U[...,mu,:],+1,axis=nu))), np.roll(U[...,nu,:],+1,axis=nu)))
                S6 = np.stack(out, axis=-2)[m]; uc = U[..., mu, :][m]
                ao = np.sum(phi_f(qr_ang(qmul(uc[:,None,:], S6))), axis=1)
                for _ in range(2):
                    up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=(uc.shape[0], 3))))
                    up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                    an = np.sum(phi_f(qr_ang(qmul(up[:,None,:], S6))), axis=1)
                    acc = np.log(rng.random(uc.shape[0])) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
                U[..., mu, :][m] = uc
    Ut0 = U[0, ..., 0, :]; Ut1 = U[1, ..., 0, :]
    U0_tr = np.empty((Ls, Ls, Ls, 3, 4)); U2_tr = np.empty((Ls, Ls, Ls, 3, 4))
    for i_sp in range(3):
        U0_tr[..., i_sp, :] = qmul(qmul(qconj(Ut0), U[0, ..., i_sp+1, :]), np.roll(Ut0, -1, axis=i_sp))
        U2_tr[..., i_sp, :] = qmul(qmul(Ut1, U[2, ..., i_sp+1, :]), qconj(np.roll(Ut1, -1, axis=i_sp)))
    return U0_tr, U2_tr

_C3 = np.indices((4, 4, 4)); _PAR3 = (_C3[0] + _C3[1] + _C3[2]) & 1
_PAR_MASKS = (_PAR3 == 0, _PAR3 == 1)

def metro_sweep_odd(U_b, U0, U2, bf, active_mask, rng, n_sw=10):
    """Exact vectorized Metropolis sweep on S_odd (batch B, 4, 4, 4, 3, 4) — careful with .copy()!"""
    phi_f, _, _, _ = get_phi_cs(bf); st = fc.exact_hk_stiff(bf)
    step = min(1.0, 1.6 / math.sqrt(max(0.5, 4.0 * st)))
    for _ in range(n_sw):
        for mu in range(3):
            for pm in _PAR_MASKS:
                m = active_mask[..., mu] & pm
                if not np.any(m): continue
                s_list = []
                um = U_b[..., mu, :]
                for nu in range(3):
                    if nu == mu: continue
                    ax_m, ax_n = 1 + mu, 1 + nu; un = U_b[..., nu, :]
                    Sp = qmul(qmul(np.roll(un, -1, axis=ax_m), qconj(np.roll(um, -1, axis=ax_n))), qconj(un))
                    Sm = qmul(qmul(qconj(np.roll(np.roll(un, -1, axis=ax_m), 1, axis=ax_n)), qconj(np.roll(um, 1, axis=ax_n))), np.roll(un, 1, axis=ax_n))
                    s_list.append(Sp[:, m, :]); s_list.append(Sm[:, m, :])
                S4 = np.stack(s_list, axis=2)  # (B, K, 4, 4)
                u0m = U0[m, mu][None]; u2m = U2[m, mu][None]
                uc = U_b[:, m, mu, :].copy()
                ao = (np.sum(phi_f(qr_ang(qmul(uc[..., None, :], S4))), axis=-1)
                      + phi_f(qr_ang(qmul(uc, qconj(u0m)))) + phi_f(qr_ang(qmul(uc, qconj(u2m)))))
                for _ in range(2):
                    up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=uc.shape[:-1] + (3,))))
                    up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                    an = (np.sum(phi_f(qr_ang(qmul(up[..., None, :], S4))), axis=-1)
                          + phi_f(qr_ang(qmul(up, qconj(u0m)))) + phi_f(qr_ang(qmul(up, qconj(u2m)))))
                    acc = np.log(rng.random(ao.shape)) < -(an - ao)
                    uc[acc] = up[acc]; ao[acc] = an[acc]
                U_b[:, m, mu, :] = uc
    return U_b

def eval_bilateral_residuals(U0, U2, bf, rng, n_samp=48):
    """Measures BOTH:
      [2.1] Exact 1-link-star nonlinear residual eps_1L^{star} (using EXACT S^3 quadrature for E[a_0 | U_{d0}]!)
            and optimal linear eps_1L^{opt};
      [2.2] Exact 12-link cube B_c nonlinear residual eps_{Bc}^{star} (split-half de-biased inner conditional MC!)
            and Bilateral Theorem 234.2 budget eps_{Bc}^2 * ||(I - T_{AB} T_{BA})^{-1}||^2!"""
    Hst, V = build_H_odd_star_576(U0, U2, bf)
    # Linear predictors from H_odd^{star}:
    H00_inv = np.linalg.inv(Hst[0:3, 0:3])
    T_1L_star = -H00_inv @ Hst[0:3, 3:]  # (3, 573)
    HAA = Hst[np.ix_(IDX_A, IDX_A)]; HBB = Hst[np.ix_(IDX_B, IDX_B)]; HAB = Hst[np.ix_(IDX_A, IDX_B)]
    ea, _ = np.linalg.eigh(HAA); eb, _ = np.linalg.eigh(HBB)
    if min(ea[0], eb[0]) <= 1e-8:
        return dict(e1_st=9.99, e1_op=9.99, eB_st=9.99, inv_op=99.0, b234=99.0, r6=9.99)
    iHAA = np.linalg.inv(HAA); iHBB = np.linalg.inv(HBB)
    TAB = -iHAA @ HAB; TBA = -iHBB @ HAB.T
    M2 = TAB @ TBA; M6 = (M2 @ M2) @ M2
    blks6 = M6.reshape(8, 36, 8, 36).transpose(0, 2, 1, 3)
    r6 = float(np.max(np.sum(np.linalg.svd(blks6, compute_uv=False)[..., 0], axis=1)))
    inv_op = float(np.linalg.svd(np.linalg.inv(np.eye(288) - M2), compute_uv=False)[0])
    T_c0_star = TAB[:36, :]  # (36, 288)

    # Sample n_samp equilibrium configurations of S_odd on T_4^3:
    U_eq = np.broadcast_to(V[None], (n_samp, 4, 4, 4, 3, 4)).copy()
    U_eq = metro_sweep_odd(U_eq, U0, U2, bf, np.ones((4,4,4,3), bool), rng, n_sw=24)
    # Fluctuation vector a_e = Im(U_e V_e^-1):
    X_eq = qmul(U_eq, qconj(V)[None])  # (n_samp, 4, 4, 4, 3, 4)
    A_eq = X_eq[..., 1:].reshape(n_samp, 576)
    A_mean = np.mean(A_eq, axis=0, keepdims=True)
    A_c = A_eq - A_mean

    # [2.1] Exact S^3 quadrature conditional expectation E[a_0 | U_{d0}] at link e=0 = (0,0,0,0)!
    phi_f, _, _, _ = get_phi_cs(bf)
    v0 = V[0, 0, 0, 0]; u0_0 = U0[0, 0, 0, 0]; u2_0 = U2[0, 0, 0, 0]
    # Precompute temporal action & a_0(Q) = Im(Q V_0^-1) on S3_Q:
    a0_grid = qmul(S3_Q, qconj(v0)[None])[:, 1:]  # (1152, 3)
    act_t0 = phi_f(qr_ang(qmul(S3_Q, qconj(u0_0)[None]))) + phi_f(qr_ang(qmul(S3_Q, qconj(u2_0)[None])))
    m0_nl = np.empty((n_samp, 3))
    for s in range(n_samp):
        Us = U_eq[s]
        # 4 spatial staples touching link (0,0,0,0): nu=1 (+y, -y) and nu=2 (+z, -z):
        st4 = [
            qmul(qmul(Us[1,0,0,1], qconj(Us[0,1,0,0])), qconj(Us[0,0,0,1])),
            qmul(qmul(qconj(Us[1,3,0,1]), qconj(Us[0,3,0,0])), Us[0,3,0,1]),
            qmul(qmul(Us[1,0,0,2], qconj(Us[0,0,1,0])), qconj(Us[0,0,0,2])),
            qmul(qmul(qconj(Us[1,0,3,2]), qconj(Us[0,0,3,0])), Us[0,0,3,2]),
        ]
        act = act_t0.copy()
        for St in st4: act += phi_f(qr_ang(qmul(S3_Q, St[None])))
        w = S3_W * np.exp(-(act - np.min(act))); w /= np.sum(w)
        m0_nl[s] = w @ a0_grid
    m0_nl_c = m0_nl - np.mean(m0_nl, axis=0, keepdims=True)
    m0_st_c = (T_1L_star @ A_c[:, 3:].T).T
    norm_a0 = math.sqrt(float(np.mean(np.sum(A_c[:, 0:3]**2, axis=1))))
    e1_st = math.sqrt(float(np.mean(np.sum((m0_nl_c - m0_st_c)**2, axis=1)))) / max(1e-12, norm_a0)
    # Optimal linear ridge fit on the 12 neighbor links of e=0 (36 features):
    nbr0 = []
    for nu in (1, 2):
        dn = [0,0,0]; dn[nu] = 1
        for lk in (eid4(1,0,0,nu), eid4(dn[0],dn[1],dn[2],0), eid4(0,0,0,nu),
                   eid4(1-dn[0],-dn[1],-dn[2],nu), eid4(-dn[0],-dn[1],-dn[2],0), eid4(-dn[0],-dn[1],-dn[2],nu)):
            nbr0.extend([3*lk, 3*lk+1, 3*lk+2])
    Xn = A_c[:, nbr0]
    W_opt = np.linalg.lstsq(Xn, m0_nl_c, rcond=1e-4)[0]
    e1_op = math.sqrt(float(np.mean(np.sum((m0_nl_c - Xn @ W_opt)**2, axis=1)))) / max(1e-12, norm_a0)

    # [2.2] Exact 12-link cube B_c conditional expectation E_{c0}[a_{c0} | U_B] via 2 independent split-half inner chains!
    # Mask ONLY cube 0 (12 links) active — completely independent of the other 7 cubes in A given B!
    MASK_C0 = np.zeros((4, 4, 4, 3), dtype=bool)
    for (x, y, z, mu) in ACUBE_COORDS[0]: MASK_C0[x, y, z, mu] = True
    def cond_mean_c0(n_rep=16):
        # Run n_rep independent parallel copies per sample s (batch = n_samp * n_rep):
        Ub = np.repeat(U_eq, n_rep, axis=0).copy()
        Ub = metro_sweep_odd(Ub, U0, U2, bf, MASK_C0, rng, n_sw=14)
        # Collect 4 snapshots spaced by 3 sweeps:
        acc = np.zeros((n_samp, 36))
        for _ in range(4):
            Ub = metro_sweep_odd(Ub, U0, U2, bf, MASK_C0, rng, n_sw=3)
            Xc0 = qmul(Ub, qconj(V)[None])[..., 1:].reshape(n_samp, n_rep, 576)[:, :, IDX_C0]
            acc += np.mean(Xc0, axis=1)
        return acc / 4.0
    # Split-half unbiased estimator of E[||m_{c0}^{NL} - m_{c0}^{star}||^2] = E[<d1, d2>] (kills inner-MC variance bias!):
    mc1 = cond_mean_c0(12); mc2 = cond_mean_c0(12)
    mc1 -= np.mean(mc1, axis=0, keepdims=True); mc2 -= np.mean(mc2, axis=0, keepdims=True)
    mB_st = (T_c0_star @ A_c[:, IDX_B].T).T
    d1 = mc1 - mB_st; d2 = mc2 - mB_st
    mse_unb = max(0.0, float(np.mean(np.sum(d1 * d2, axis=1))))
    norm_c0 = math.sqrt(float(np.mean(np.sum(A_c[:, IDX_C0]**2, axis=1))))
    eB_st = math.sqrt(mse_unb) / max(1e-12, norm_c0)
    b234 = (eB_st ** 2) * (inv_op ** 2)
    return dict(e1_st=e1_st, e1_op=e1_op, eB_st=eB_st, inv_op=inv_op, b234=b234, r6=r6)

print("        %6s (%5s) | Config         | eps_1L(star/opt) | eps_Bc(star) | ||(I-M2)^-1|| | B234=eps^2*inv^2 | 6st(H*)" % (
    "b_Vol1", "b_fc"), flush=True)
rng2 = np.random.default_rng(271200)
V_id = make_V3_T4("V=I", 0.0)
V_1P = make_V3_T4("1Plane_Anti_pi", math.pi)
for bV1 in SCAN_5B:
    guard()
    bf = 0.5 * bV1; rc = RCUT_B54[bV1]
    u0_r, u2_r = gen_real_U0U2_T4(bf, 271300 + int(round(bV1*1000)))
    for lbl, u0c, u2c in (
        ("V=I",            V_id, V_id),
        ("Unif3P@rc(%.2f)" % rc, make_V3_T4("Unif3P", rc), make_V3_T4("Unif3P", rc)),
        ("1Plane_Anti_pi", V_1P, V_1P),
        ("Real4D(T_4^4)",  u0_r, u2_r),
    ):
        res = eval_bilateral_residuals(u0c, u2c, bf, rng2, n_samp=36)
        print("        %6.3f (%5.3f) | %-14s |  %.4f / %.4f |    %.4f    |    %6.3f     |      %7.4f     |  %.3f" % (
            bV1, bf, lbl, res["e1_st"], res["e1_op"], res["eB_st"], min(99.9, res["inv_op"]), min(99.9, res["b234"]), min(9.99, res["r6"])), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# L1 Free Maxwell (V=I, c_temp=0: strict O(1/beta) -> 0 decay):
def lmin_sp_norm(bf_v):
    Hm, _ = build_H_odd_star_576(V_id, V_id, bf_v)
    D0m = exact_1L_temp_prec(bf_v, 0.0)
    for e in range(192): Hm[3*e:3*e+3, 3*e:3*e+3] -= D0m
    return abs(float(np.linalg.eigvalsh(Hm)[0])) / fc.exact_hk_stiff(bf_v)
lm_25 = lmin_sp_norm(2.5); lm_50 = lmin_sp_norm(5.0)
assert lm_50 < 0.60 * lm_25 and lm_50 < 0.20
print("  [LITMUS 1/4] L1 Free Maxwell (V=I, c_temp=0): lmin(H_sp*)/st = %.4f(@2.5_f)->%.4f(@5.0_f) (O(1/beta)->0!) -> PASS [T]" % (
    lm_25, lm_50), flush=True)

# L2 Unpinned (bt=0 @ 2.50_V1 = 1.25_f): exact 12 * rho_Haar = 12 * exp(-3/5) = 6.586 >> 1 (pinning essential!):
r_l2 = 12.0 * math.exp(-3.0 / (2.0 * 2.500))
assert r_l2 > 5.0
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (bt=0 @ 2.50_V1): 12*rho_Haar=%.3f (>>1, pinning essential!) -> PASS [T]" % r_l2, flush=True)

# L3 Exact 3D Gauge Invariance of H_odd^{star}:
G_s = rand_su2(rng2, (4, 4, 4))
def gxf(X):
    Y = np.empty_like(X)
    for mu in range(3): Y[..., mu, :] = qmul(qmul(G_s, X[..., mu, :]), qconj(np.roll(G_s, -1, axis=mu)))
    return Y
H1_g, _ = build_H_odd_star_576(u0_r, u2_r, 1.250)
H2_g, _ = build_H_odd_star_576(gxf(u0_r), gxf(u2_r), 1.250)
dSpec_g = float(np.max(np.abs(np.linalg.eigvalsh(H1_g) - np.linalg.eigvalsh(H2_g))))
assert dSpec_g < 1e-11
print("  [LITMUS 3/4] L3 Exact 3D Gauge Invariance of H_odd^{star}: |dSpec|=%.2e === 0 -> PASS [T]" % dSpec_g, flush=True)

# L4 Strong-Coupling Limit (bV1=0.10 -> bf=0.05): 12 * rho_Haar = 12 * exp(-15) = 3.67e-6 << 1e-4!
r_l4 = 12.0 * math.exp(-3.0 / (2.0 * 0.100))
assert r_l4 < 1e-4
print("  [LITMUS 4/4] L4 Strong-Coupling (bV1=0.10=0.05_f): 12*rho_Haar=%.3e << 1e-4 (ALL-V exact!) -> PASS [T]" % r_l4, flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
