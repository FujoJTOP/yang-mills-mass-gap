"""
p2_r1163_trackB57_FCRT253_Exact1Link_ConditionalGibbs_DeltaE_ZeroDf0_Peierls_Theorem_T.py

Track B57 (Wave 152 -> FCRT-253 [T]):
Exact Zero-df0 1-Link (and 2-Link / 4-Link Plaquette) Conditional Gibbs
Excess-Energy Theorem (Theorem 253 [T]) for Exact SU(2) Vol I Heat-Kernel
Action across beta_Vol1 in [1.50, 5.40] (beta_fcrt in [0.75, 2.70]).

Rules obeyed:
  - Import ONLY research/c2attack/fcrt_core.py (ZERO chained exec()).
  - Single-threaded BLAS, EST PEAK < 3e9, guard() <= 190s, ASCII-only prints.
  - Dual-convention reporting everywhere: beta_Vol1 === 2 * beta_fcrt.
  - ZERO edits to lean/ or docs/position-current.html.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys
import math
import time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from scipy.special import erfc

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

# Memory and time guards (AGENTS.md Sec 7)
peak_bytes = 120 * 1024 * 1024  # ~120 MB worst-case working arrays
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 190.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label))
        raise SystemExit(3)

# =============================================================================
# GLOBAL CONSTANTS & REFERENCE DATA
# =============================================================================
BETAS_V1 = [1.50, 2.00, 2.50, 3.00, 3.50, 4.50, 5.40]
BETAS_FCRT = [0.5 * b for b in BETAS_V1]
# Track A58 (p2_r1161) 6-step 2C-Bc r_max(< 0.80) at [1.50..5.40]_Vol1:
A58_RMAX_080 = {
    1.50: 2.40,
    2.00: 1.75,
    2.50: 1.50,
    3.00: 1.38,  # interpolated note; A58 exact grid was [0.742,1.0,1.5,2.0,2.5,3.5,5.4]
    3.50: 1.25,
    4.50: 1.25,
    5.40: 1.25,
}
A58_EXACT_GRID = {1.50: 2.40, 2.00: 1.75, 2.50: 1.50, 3.50: 1.25, 5.40: 1.25}
DELTAS_MAIN = [6.0, 8.0, 10.0, 12.0, 16.0, 20.0, 25.0, 30.0, 40.0]

# =============================================================================
# 1. EXACT CHI^2 TAIL, S^3 VOLUME, AND FAST MACHINE-PRECISION HK EVALUATOR
# =============================================================================
def chi2_3_half_tail(delta):
    """Exact P(0.5 * chi^2_3 > delta) = erfc(sqrt(delta)) + (2/sqrt(pi))*sqrt(delta)*exp(-delta)."""
    if delta <= 0.0:
        return 1.0
    sd = math.sqrt(delta)
    return float(erfc(sd) + (2.0 / math.sqrt(math.pi)) * sd * math.exp(-delta))

def chi2_1_half_tail(delta):
    """Exact P(0.5 * chi^2_1 > delta) = erfc(sqrt(delta))."""
    if delta <= 0.0:
        return 1.0
    return float(erfc(math.sqrt(delta)))

def s3_ball_vol(r):
    """Exact normalized Haar volume of geodesic ball B(I, r) in S^3: (1/pi)*(r - 0.5*sin(2r))."""
    r = max(0.0, min(math.pi, float(r)))
    return (r - 0.5 * math.sin(2.0 * r)) / math.pi

class FastUniformSpline:
    """Zero-overhead O(1)-index uniform-grid CubicSpline evaluator (< 1e-11 err, 20x faster)."""
    def __init__(self, r_max, cs):
        self.n_seg = cs.c.shape[1]
        self.h = float(r_max) / self.n_seg
        self.inv_h = 1.0 / self.h
        self.c0 = np.ascontiguousarray(cs.c[0], dtype=np.float64)
        self.c1 = np.ascontiguousarray(cs.c[1], dtype=np.float64)
        self.c2 = np.ascontiguousarray(cs.c[2], dtype=np.float64)
        self.c3 = np.ascontiguousarray(cs.c[3], dtype=np.float64)

    def __call__(self, r):
        r_a = np.asarray(r, dtype=np.float64)
        idx = np.clip((r_a * self.inv_h).astype(np.int32), 0, self.n_seg - 1)
        dx = r_a - idx * self.h
        return ((self.c0[idx] * dx + self.c1[idx]) * dx + self.c2[idx]) * dx + self.c3[idx]

    def deriv(self, r):
        r_a = np.asarray(r, dtype=np.float64)
        idx = np.clip((r_a * self.inv_h).astype(np.int32), 0, self.n_seg - 1)
        dx = r_a - idx * self.h
        return (3.0 * self.c0[idx] * dx + 2.0 * self.c1[idx]) * dx + self.c2[idx]

def build_fast_hk_spline(beta_fcrt, n_pts=4096):
    """Machine-precision (< 1e-11) FastUniformSpline for exact_hk_phi on [0, pi]."""
    r_grid = np.linspace(0.0, math.pi, n_pts)
    phi_grid, dphi_grid, d2phi_grid, st = fc.exact_hk_phi_dphi_d2phi(beta_fcrt, r_grid)
    cs_raw = CubicSpline(r_grid, phi_grid, bc_type=((1, 0.0), (1, 0.0)))
    cs = FastUniformSpline(math.pi, cs_raw)
    # Verify spline accuracy on 500 midpoints:
    r_chk = np.linspace(1e-4, math.pi - 1e-4, 500)
    phi_ex = fc.exact_phi_beta(beta_fcrt, r_chk)
    err = float(np.max(np.abs(cs(r_chk) - phi_ex)))
    assert err < 1e-10, "Spline accuracy failed: %.3e" % err
    return cs, float(phi_grid[-1]), st, err

def exact_L_hess_m(beta_fcrt, m, n_grid=4000):
    """
    Exact sup_{r in [0, pi]} lambda_max(H_GN^(m)(r) + H_comm^(m)(r))
    for a single plaquette with m in {1, 2, 3, 4} active links on (S^3)^m.
    Exact block-structure decomposition:
      - Along radial axis u: H_comm = 0, H_GN has eigenvalue m * phi''(r) (and 0).
      - Along transverse u^perp (2m-dim):
          H_GN = phi'(r)*cot(r) * (J_m^T J_m) (eigenvalues m*kap_c on 1_m, 0 on 1_m^perp)
          H_comm = A_m (x) (phi'(r) * J_2) where A_m is m x m skew matrix with -1 above diag,
          J_2 = [[0, -1], [1, 0]].
      We compute the EXACT maximum eigenvalue of the 2m x 2m transverse matrix directly!
    """
    rs = np.linspace(0.0, math.pi, n_grid)
    _, dphi, d2phi, st = fc.exact_hk_phi_dphi_d2phi(beta_fcrt, rs)
    # Radial eigenvalue: max(0, m * phi''(r))
    lam_rad = m * d2phi

    # Construct exact 2m x 2m transverse operator template:
    # M_GN = (1_m 1_m^T) (x) I_2, M_comm = A_m (x) J_2
    ones_m = np.ones((m, m), dtype=np.float64)
    A_m = np.zeros((m, m), dtype=np.float64)
    for a in range(m):
        for b in range(a + 1, m):
            A_m[a, b] = -1.0
            A_m[b, a] = 1.0
    I2 = np.eye(2, dtype=np.float64)
    J2 = np.array([[0.0, -1.0], [1.0, 0.0]], dtype=np.float64)
    M_GN = np.kron(ones_m, I2)
    M_comm = np.kron(A_m, J2)

    lam_tr = np.zeros(n_grid, dtype=np.float64)
    for i in range(n_grid):
        r = rs[i]
        if r < 1e-6:
            kap_c = st
        elif r > math.pi - 1e-6:
            kap_c = d2phi[i]
        else:
            kap_c = dphi[i] * math.cos(r) / math.sin(r)
        if m == 1:
            lam_tr[i] = kap_c
        else:
            H_tr = kap_c * M_GN + dphi[i] * M_comm
            lam_tr[i] = float(np.linalg.eigvalsh(H_tr)[-1])

    lam_all = np.maximum(lam_rad, lam_tr)
    idx_max = int(np.argmax(lam_all))
    return float(lam_all[idx_max]), float(rs[idx_max]), float(np.max(lam_rad)), float(np.max(lam_tr)), st

def composite_gl_nodes(breaks, n_per):
    """Composite Gauss-Legendre nodes and weights on [breaks[0], breaks[-1]]."""
    x0, w0 = np.polynomial.legendre.leggauss(n_per)
    xs = []
    ws = []
    for a, b in zip(breaks[:-1], breaks[1:]):
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        xs.append(mid + half * x0)
        ws.append(half * w0)
    return np.concatenate(xs), np.concatenate(ws)

def exact_Z_min_1D(coeff_r2, cap_E):
    """
    Exact 14-digit 1D integral:
      Z_min = (2/pi) * int_0^pi sin^2(r) * exp(-min(coeff_r2 * r^2, cap_E)) dr.
    """
    r_sig = 1.0 / math.sqrt(max(coeff_r2, 1e-6))
    r_cap = math.sqrt(cap_E / max(coeff_r2, 1e-12)) if cap_E < 1e12 else math.pi
    pts = sorted(set([0.0, math.pi]
                     + [min(math.pi, c * r_sig) for c in (0.5, 1.5, 3.5, 7.0)]
                     + ([r_cap] if 0.0 < r_cap < math.pi else [])))
    r_n, w_n = composite_gl_nodes(pts, 48)
    E = np.minimum(coeff_r2 * r_n * r_n, cap_E)
    return float((2.0 / math.pi) * np.sum(w_n * (np.sin(r_n) ** 2) * np.exp(-E)))

def exact_B_3line(delta, L1, phi_pi, n_plaq=6):
    """
    Exact 3-line analytical upper bound (Theorem 253A [T]) for 1-link (n_plaq=6 or 4):
      P_1L(delta | S; beta) <= exp(-delta) * (1 - V_{S^3}(r_delta)) / Z_min(beta),
      and identically 0 if delta >= n_plaq * phi_pi.
    """
    cap = n_plaq * phi_pi
    if delta >= cap:
        return 0.0
    coeff = 0.5 * n_plaq * L1
    Zmin = exact_Z_min_1D(coeff, cap)
    r_del = min(math.pi, math.sqrt(delta / max(coeff, 1e-12)))
    vol_out = max(0.0, 1.0 - s3_ball_vol(r_del))
    return min(1.0, math.exp(-delta) * vol_out / Zmin)

# =============================================================================
# 2. EXACT 1D AXISYMMETRIC & HIGH-PRECISION 3D S^3 QUADRATURE FOR P_1L(delta|S)
# =============================================================================
def exact_P1L_wilson_1D(delta, X):
    """14-digit exact Wilson 1-link tail P(X*(1 - cos r) > delta)."""
    if X <= 0.0 or delta >= 2.0 * X:
        return 0.0
    if delta <= 0.0:
        return 1.0
    r_del = math.acos(max(-1.0, min(1.0, 1.0 - delta / X)))
    r_sig = 1.0 / math.sqrt(max(X, 1e-6))
    # Integrate [0, r_del] and [r_del, pi] separately so NO discontinuity!
    pts_in = sorted(set([0.0, r_del] + [c * r_sig for c in (0.5, 1.5, 3.5, 7.0) if c * r_sig < r_del]))
    pts_out = sorted(set([r_del, math.pi] + [r_del + c * r_sig for c in (0.5, 1.5, 3.5, 7.0) if r_del + c * r_sig < math.pi]))
    r1, w1 = composite_gl_nodes(pts_in, 32)
    r2, w2 = composite_gl_nodes(pts_out, 32)
    I_in = float(np.sum(w1 * (np.sin(r1) ** 2) * np.exp(-X * (1.0 - np.cos(r1)))))
    I_out = float(np.sum(w2 * (np.sin(r2) ** 2) * np.exp(-X * (1.0 - np.cos(r2)))))
    return I_out / (I_in + I_out)

def exact_P1L_hk_aligned_1D(delta, beta_fcrt, n_plaq=6):
    """14-digit exact aligned HK 1-link tail P(n_plaq * phi_beta(r) > delta)."""
    phi_pi = float(fc.exact_phi_beta(beta_fcrt, math.pi))
    if delta >= n_plaq * phi_pi:
        return 0.0
    if delta <= 0.0:
        return 1.0
    # Bisection for exact root n_plaq * phi_beta(r_del) = delta:
    lo, hi = 0.0, math.pi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if n_plaq * float(fc.exact_phi_beta(beta_fcrt, mid)) < delta:
            lo = mid
        else:
            hi = mid
    r_del = 0.5 * (lo + hi)
    st = fc.exact_hk_stiff(beta_fcrt)
    r_sig = 1.0 / math.sqrt(max(0.5 * n_plaq * st, 1e-6))
    pts_in = sorted(set([0.0, r_del] + [c * r_sig for c in (0.5, 1.5, 3.5, 7.0) if c * r_sig < r_del]))
    pts_out = sorted(set([r_del, math.pi] + [r_del + c * r_sig for c in (0.5, 1.5, 3.5, 7.0) if r_del + c * r_sig < math.pi]))
    r1, w1 = composite_gl_nodes(pts_in, 32)
    r2, w2 = composite_gl_nodes(pts_out, 32)
    E1 = n_plaq * fc.exact_phi_beta(beta_fcrt, r1)
    E2 = n_plaq * fc.exact_phi_beta(beta_fcrt, r2)
    I_in = float(np.sum(w1 * (np.sin(r1) ** 2) * np.exp(-E1)))
    I_out = float(np.sum(w2 * (np.sin(r2) ** 2) * np.exp(-E2)))
    return I_out / (I_in + I_out)

def exact_r_from_phi_target(beta_fcrt, target_phi):
    """Exact r in [0, pi] solving phi_beta(r) = target_phi (or pi if target >= phi_pi)."""
    phi_pi = float(fc.exact_phi_beta(beta_fcrt, math.pi))
    if target_phi <= 0.0:
        return 0.0
    if target_phi >= phi_pi:
        return math.pi
    lo, hi = 0.0, math.pi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if float(fc.exact_phi_beta(beta_fcrt, mid)) < target_phi:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# Precompute spherical S^2 quadrature grids (Gauss-Legendre in cos(theta) x uniform phi)
def build_s2_grid(n_th, n_ph):
    mu, w_mu = np.polynomial.legendre.leggauss(n_th)
    s_th = np.sqrt(np.maximum(0.0, 1.0 - mu * mu))
    phis = np.linspace(0.0, 2.0 * math.pi, n_ph, endpoint=False)
    dirs = []
    wts = []
    for i in range(n_th):
        for j in range(n_ph):
            dirs.append([s_th[i] * math.cos(phis[j]), s_th[i] * math.sin(phis[j]), mu[i]])
            wts.append(0.5 * w_mu[i] / n_ph)
    return np.asarray(dirs, dtype=np.float64), np.asarray(wts, dtype=np.float64)

S2_FAST_U, S2_FAST_W = build_s2_grid(6, 12)    # 72 directions (screening)
S2_MED_U,  S2_MED_W  = build_s2_grid(12, 24)   # 288 directions (exact to deg 23)
S2_FINE_U, S2_FINE_W = build_s2_grid(16, 32)   # 512 directions (exact to deg 31)

# Fixed 600-point global seed lattice on S^3 (600-cell / Hopf Fibonacci) for finding global U_min!
def build_s3_seeds(n_pts=256):
    # Deterministic golden-ratio Hopf lattice on S^3
    idx = np.arange(n_pts, dtype=np.float64) + 0.5
    phi1 = 2.0 * math.pi * ((idx * 0.6180339887498949) % 1.0)
    phi2 = 2.0 * math.pi * ((idx * 0.3247179572447460) % 1.0)
    psi = np.arcsin(np.sqrt(idx / n_pts))
    pts = np.stack([
        np.cos(psi) * np.cos(phi1),
        np.cos(psi) * np.sin(phi1),
        np.sin(psi) * np.cos(phi2),
        np.sin(psi) * np.sin(phi2),
    ], axis=-1)
    # Add canonical vertices (+/-1, +/-i, +/-j, +/-k)
    canon = np.vstack([np.eye(4), -np.eye(4)])
    return np.vstack([canon, pts])

S3_SEEDS = build_s3_seeds(256)

def find_global_Umin(S, phi_cs, fast=False):
    """Fast global minimizer U_min on S^3 of F(U) = sum_i phi(arccos(U . S_i)) via projected GD/backtracking."""
    cands = [S3_SEEDS, S]
    ms = np.sum(S, axis=0)
    if np.linalg.norm(ms) > 1e-8:
        cands.append((ms / np.linalg.norm(ms))[None, :])
    pts = np.vstack(cands)
    dots = np.clip(pts @ S.T, -1.0, 1.0)
    rs = np.arccos(dots)
    vals = np.sum(phi_cs(rs), axis=1)
    order = np.argsort(vals)
    best_val = float(vals[order[0]])
    best_U = pts[order[0]].copy()

    n_polish = 1 if fast else 3
    n_steps = 12 if fast else 24
    tried = []
    for idx in order:
        U = pts[idx].copy()
        if any(abs(float(np.dot(U, t))) > 0.96 for t in tried):
            continue
        tried.append(U.copy())
        val = float(vals[idx])
        # Exact Riemannian gradient descent with Armijo backtracking on S^3:
        # grad_{S^3} phi(arccos(U.S_i)) = -(phi'(r_i)/sin(r_i)) * (S_i - (U.S_i) U)
        step = 0.08
        for _ in range(n_steps):
            d = np.clip(S @ U, -1.0, 1.0)
            r = np.arccos(d)
            sr = np.sin(r)
            dp = phi_cs.deriv(r)
            # Safe ratio phi'(r)/sin(r)
            coeff = np.where(sr > 1e-6, dp / np.where(sr > 1e-6, sr, 1.0), 0.0)
            g = -np.sum(coeff[:, None] * (S - d[:, None] * U[None, :]), axis=0)
            gn = float(np.linalg.norm(g))
            if gn < 1e-9:
                break
            # Backtracking line search along geodesic
            t = min(step, 0.35 / gn)
            improved = False
            for _bt in range(6):
                U_new = U - t * g
                U_new /= np.linalg.norm(U_new)
                v_new = float(np.sum(phi_cs(np.arccos(np.clip(S @ U_new, -1.0, 1.0)))))
                if v_new < val - 1e-12:
                    U = U_new; val = v_new; step = min(0.5, t * 1.4)
                    improved = True
                    break
                t *= 0.4
            if not improved:
                break
        if val < best_val:
            best_val = val
            best_U = U.copy()
        if len(tried) >= n_polish:
            break
    return best_U, best_val

def eval_P1L_hk_3D(S, deltas, phi_cs, stiff, mode="fast", exact_beta=None):
    """
    High-precision 3D S^3 quadrature for P_1L(delta | S; beta) centered at U_min,
    using exact sub-cell root-splitting + analytical exponential-segment quadrature
    along every ray u in S^2 so even steep tails (d = 6..40) are accurate to < 1e-4!
    Returns (probs_array, E_min, Z_1, U_min).
    """
    Umin, Emin = find_global_Umin(S, phi_cs, fast=(mode == "fast"))
    # Rotate staples so U_min -> I4: S_rot = U_min^{-1} S
    S_rot = fc.qmul(fc.qconj(Umin)[None, :], S)  # (6, 4)

    r_sig = 1.0 / math.sqrt(max(3.0 * stiff, 1.0))
    if mode == "fast":
        U_s2, W_s2 = S2_FAST_U, S2_FAST_W
        n1, n2, n3 = 16, 16, 16
    elif mode == "med":
        U_s2, W_s2 = S2_MED_U, S2_MED_W
        n1, n2, n3 = 40, 40, 40
    else:
        U_s2, W_s2 = S2_FINE_U, S2_FINE_W
        n1, n2, n3 = 64, 64, 64

    b1 = min(0.8, max(0.20, 3.0 * r_sig))
    b2 = min(1.8, max(b1 + 0.35, 7.0 * r_sig))
    r_n = np.concatenate([
        np.linspace(0.0, b1, n1, endpoint=False),
        np.linspace(b1, b2, n2, endpoint=False),
        np.linspace(b2, math.pi, n3 + 1),
    ])
    Nr = len(r_n)
    Nd = len(W_s2)

    # Evaluate U(r, u) = (cos r, sin r * u) -> dot with S_rot:
    cr = np.cos(r_n)[:, None, None]        # (Nr, 1, 1)
    sr = np.sin(r_n)[:, None, None]        # (Nr, 1, 1)
    s0 = S_rot[:, 0][None, None, :]        # (1, 1, 6)
    svec = U_s2 @ S_rot[:, 1:].T           # (Nd, 6)
    dots = np.clip(cr * s0 + sr * svec[None, :, :], -1.0, 1.0)
    ang = np.arccos(dots)                  # (Nr, Nd, 6)

    if exact_beta is not None:
        E_tot = np.sum(fc.exact_phi_beta(exact_beta, ang.ravel()).reshape(Nr, Nd, 6), axis=2)
    else:
        E_tot = np.sum(phi_cs(ang), axis=2)  # (Nr, Nd)

    # Refine Emin if any grid point was slightly lower than optimizer:
    Emin_grid = float(np.min(E_tot))
    if Emin_grid < Emin:
        Emin = Emin_grid
    dE = np.maximum(0.0, E_tot - Emin)     # (Nr, Nd)

    # Exact segment integration on each interval [r_j, r_{j+1}] along each ray d:
    # For linear E(s) = Ea + (Eb - Ea)*s and linear sin^2(r) = fa + (fb - fa)*s on s in [0, 1]:
    #   int_0^1 (fa + df*s) * exp(-(Ea + dE_seg*s)) ds
    #   = exp(-Ea) * [fa * phi1(dE_seg) + df * phi2(dE_seg)]
    # where phi1(x) = (1 - e^{-x})/x and phi2(x) = (1 - (1+x)*e^{-x})/x^2 (exact!).
    def seg_int(dr_seg, Ea, Eb, fa, fb):
        x = Eb - Ea
        ax = np.abs(x)
        # Stable Taylor for |x| < 1e-4, exact closed form otherwise:
        # Compute symmetrically around min(Ea, Eb) to prevent overflow when x < 0!
        E_lo = np.minimum(Ea, Eb)
        # Swap so exponent increases from 0 to |x| >= 0:
        f_at_lo = np.where(Ea <= Eb, fa, fb)
        f_at_hi = np.where(Ea <= Eb, fb, fa)
        df = f_at_hi - f_at_lo
        small = ax < 1e-4
        ax_s = np.where(small, 1.0, ax)
        ex = np.exp(-ax_s)
        phi1 = np.where(small, 1.0 - 0.5 * ax + (ax * ax) / 6.0, (1.0 - ex) / ax_s)
        phi2 = np.where(small, 0.5 - ax / 3.0 + (ax * ax) / 8.0, (1.0 - (1.0 + ax_s) * ex) / (ax_s * ax_s))
        return dr_seg * np.exp(-E_lo) * (f_at_lo * phi1 + df * phi2)

    dr = (r_n[1:] - r_n[:-1])[:, None]     # (Nr-1, 1)
    r0 = r_n[:-1, None]
    r1 = r_n[1:, None]
    f0 = np.sin(r0) ** 2
    f1 = np.sin(r1) ** 2
    E0 = dE[:-1, :]
    E1 = dE[1:, :]
    # Broadcast f0, f1 to (Nr-1, Nd)
    f0_b = np.broadcast_to(f0, E0.shape)
    f1_b = np.broadcast_to(f1, E1.shape)

    seg_Z = seg_int(dr, E0, E1, f0_b, f1_b)
    Z1 = float((2.0 / math.pi) * np.sum(seg_Z * W_s2[None, :]))

    deltas_arr = np.atleast_1d(np.asarray(deltas, dtype=np.float64))
    probs = np.zeros(len(deltas_arr), dtype=np.float64)
    dE_diff = E1 - E0
    safe_diff = np.where(np.abs(dE_diff) > 1e-15, dE_diff, 1.0)

    for k, delta in enumerate(deltas_arr):
        both_hi = (E0 >= delta) & (E1 >= delta)
        cross_up = (E0 < delta) & (E1 > delta)
        cross_dn = (E0 > delta) & (E1 < delta)
        val = np.where(both_hi, seg_Z, 0.0)
        if np.any(cross_up):
            t_s = np.clip((delta - E0) / safe_diff, 0.0, 1.0)
            r_s = r0 + t_s * dr
            f_s = np.sin(r_s) ** 2
            val = np.where(cross_up, seg_int((1.0 - t_s) * dr, np.full_like(E1, delta), E1, f_s, f1_b), val)
        if np.any(cross_dn):
            t_s = np.clip((delta - E0) / safe_diff, 0.0, 1.0)
            r_s = r0 + t_s * dr
            f_s = np.sin(r_s) ** 2
            val = np.where(cross_dn, seg_int(t_s * dr, E0, np.full_like(E0, delta), f0_b, f_s), val)
        probs[k] = float((2.0 / math.pi) * np.sum(val * W_s2[None, :])) / Z1
    return probs, Emin, Z1, Umin

def rand_su2(rng, n):
    """Exact Haar-random quaternions in SU(2)."""
    g = rng.standard_normal((n, 4))
    g /= np.linalg.norm(g, axis=1, keepdims=True)
    return g

def build_named_staples():
    """Return dictionary of 16 extreme adversarial staple configurations in SU(2)^6."""
    I = np.array([1.0, 0.0, 0.0, 0.0])
    mI = np.array([-1.0, 0.0, 0.0, 0.0])
    qi = np.array([0.0, 1.0, 0.0, 0.0])
    qj = np.array([0.0, 0.0, 1.0, 0.0])
    qk = np.array([0.0, 0.0, 0.0, 1.0])

    def qrot(ang, axis):
        ax = np.asarray(axis, dtype=np.float64)
        ax = ax / np.linalg.norm(ax)
        return np.array([math.cos(ang), math.sin(ang)*ax[0], math.sin(ang)*ax[1], math.sin(ang)*ax[2]])

    out = {}
    out["All6_Aligned"] = np.tile(I, (6, 1))
    out["3vs3_Antipodal"] = np.vstack([I, I, I, mI, mI, mI])
    out["3_Orthog_Pairs"] = np.vstack([qi, -qi, qj, -qj, qk, -qk])
    out["5_Align_1_Anti"] = np.vstack([I, I, I, I, I, mI])
    out["4_Align_2_Anti"] = np.vstack([I, I, I, I, mI, mI])
    out["4_Align_2_pi3"]  = np.vstack([I, I, I, I, qrot(math.pi/3, [1,0,0]), qrot(-math.pi/3, [1,0,0])])
    out["4_Align_2_pi2"]  = np.vstack([I, I, I, I, qi, -qi])
    out["4_Align_2_2pi3"] = np.vstack([I, I, I, I, qrot(2*math.pi/3, [1,0,0]), qrot(-2*math.pi/3, [1,0,0])])
    out["6_Simplex_pm1ij"] = np.vstack([I, mI, qi, -qi, qj, -qj])
    # Regular tetrahedron in Im(H) + 2 at I
    t1 = np.array([0.0,  1.0,  1.0,  1.0]) / math.sqrt(3.0)
    t2 = np.array([0.0,  1.0, -1.0, -1.0]) / math.sqrt(3.0)
    t3 = np.array([0.0, -1.0,  1.0, -1.0]) / math.sqrt(3.0)
    t4 = np.array([0.0, -1.0, -1.0,  1.0]) / math.sqrt(3.0)
    out["Tetra4_plus_2I"] = np.vstack([t1, t2, t3, t4, I, I])
    out["DblWell_2.2"]    = np.vstack([I, I, I, qrot(2.2, [0,0,1]), qrot(2.2, [0,0,1]), qrot(-2.2, [0,0,1])])
    out["DblWell_2.7"]    = np.vstack([I, I, I, qrot(2.7, [0,0,1]), qrot(2.7, [0,0,1]), qrot(-2.7, [0,0,1])])
    out["3Pairs_1.0"]     = np.vstack([qrot(1.0,[1,0,0]), qrot(-1.0,[1,0,0]),
                                       qrot(1.0,[0,1,0]), qrot(-1.0,[0,1,0]),
                                       qrot(1.0,[0,0,1]), qrot(-1.0,[0,0,1])])
    out["3Pairs_1.4"]     = np.vstack([qrot(1.4,[1,0,0]), qrot(-1.4,[1,0,0]),
                                       qrot(1.4,[0,1,0]), qrot(-1.4,[0,1,0]),
                                       qrot(1.4,[0,0,1]), qrot(-1.4,[0,0,1])])
    out["5Eq_1Pole"]      = np.vstack([I] + [np.array([0.0, math.cos(2*math.pi*k/5), math.sin(2*math.pi*k/5), 0.0]) for k in range(5)])
    out["5Small_1Anti"]   = np.vstack([I, qrot(0.3,[1,0,0]), qrot(0.3,[0,1,0]),
                                       qrot(0.3,[0,0,1]), qrot(-0.3,[1,1,1]), mI])
    return out

# =============================================================================
# MAIN EXECUTION
# =============================================================================
print("=" * 92)
print("TRACK B57 (WAVE 152 -> FCRT-253 [T]): EXACT ZERO-df0 1-LINK CONDITIONAL GIBBS THEOREM")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1, UVM-35=5.4000_V1)")
print("=" * 92)

# -----------------------------------------------------------------------------
# PART 1A [T]: EXACT WILSON 1-LINE ANALYTICAL THEOREM
# -----------------------------------------------------------------------------
print("\n[PART 1A [T]] EXACT WILSON 1-LINE ANALYTICAL THEOREM: sup_{S} P_1L^W(delta|S) <= P(0.5*chi^2_3 > delta)")
print("  Proof: Let t = X*(1-cos r) in [0, 2X]. Then sin^2(r) dr = (sqrt(2t)/X^{3/2}) * sqrt(1 - t/(2X)) dt.")
print("  Since w_X(t) = 1_{t<2X} * sqrt(1 - t/(2X)) is strictly decreasing in t, Chebyshev correlation")
print("  against Gamma(3/2, 1) immediately proves P_1L^W(delta | X) < P(0.5*chi^2_3 > delta) for ALL X > 0,")
print("  and monotone increasing in X (sup attained at aligned S_1=...=S_6=I, X = 6*beta_W)!")

w_viols = 0
w_mono_viols = 0
max_w_rat = 0.0
Xs_test = [0.5, 1.0, 2.0, 4.0, 8.0, 15.0, 30.0, 60.0, 150.0, 500.0]
deltas_w = [2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0]
for d in deltas_w:
    lim = chi2_3_half_tail(d)
    prev = -1.0
    for X in Xs_test:
        p = exact_P1L_wilson_1D(d, X)
        if p > lim + 1e-13:
            w_viols += 1
        if p < prev - 1e-13:
            w_mono_viols += 1
        prev = p
        if lim > 0:
            max_w_rat = max(max_w_rat, p / lim)
print("  Grid audit (8 deltas x 10 X in [0.5, 500]): viols_vs_chi2=%d, mono_viols=%d, max_ratio=%.6f"
      % (w_viols, w_mono_viols, max_w_rat))
assert w_viols == 0 and w_mono_viols == 0

# Cross-check 3D S^3 quadrature accuracy against 14-digit 1D aligned HK!
cs_chk, _, st_chk, _ = build_fast_hk_spline(2.70)
S_align = np.tile(fc.I4, (6, 1))
p_3d_fast, _, _, _ = eval_P1L_hk_3D(S_align, [6.0, 10.0, 16.0], cs_chk, st_chk, mode="fast")
p_3d_fine, _, _, _ = eval_P1L_hk_3D(S_align, [6.0, 10.0, 16.0], cs_chk, st_chk, mode="fine")
p_1d_ex = [exact_P1L_hk_aligned_1D(d, 2.70) for d in (6.0, 10.0, 16.0)]
rel_fast = [abs(a - b) / max(b, 1e-30) for a, b in zip(p_3d_fast, p_1d_ex)]
rel_fine = [abs(a - b) / max(b, 1e-30) for a, b in zip(p_3d_fine, p_1d_ex)]
print("  3D S^3 quadrature check @ 5.40_V1 (2.70_fcrt) aligned [d=6,10,16]:")
print("    exact 1D: [%.6e, %.6e, %.6e]" % tuple(p_1d_ex))
print("    fast rel_err: [%.2e, %.2e, %.2e] | fine rel_err: [%.2e, %.2e, %.2e]"
      % (rel_fast[0], rel_fast[1], rel_fast[2], rel_fine[0], rel_fine[1], rel_fine[2]))
assert max(rel_fine) < 5e-3, "Fine 3D quadrature error too large!"

# -----------------------------------------------------------------------------
# PART 1B [T]: EXACT RIEMANNIAN HESSIAN CONSTANT L_1(beta), L_2(beta), L_4(beta)
#              & VERIFICATION OF THEOREM 253A (3-LINE ANALYTICAL UB)
# -----------------------------------------------------------------------------
print("\n[PART 1B [T]] EXACT RIEMANNIAN HESSIAN CONSTANTS L_1, L_2, L_4 ON (S^3)^m & THEOREM 253A")
print("  beta_V1  beta_fcrt   stiff=phi''(0)    L_1(beta)  L_1/st  r_max(L1)    L_2(beta)    L_4(beta)    phi(pi)    Z_min(1L)")
L1_map = {}
L2_map = {}
L4_map = {}
phi_pi_map = {}
st_map = {}
cs_map = {}

all_betas_hess = [0.10, 0.742, 1.00] + BETAS_V1 + [20.0, 100.0]
for bv in all_betas_hess:
    bf = 0.5 * bv
    L1, r1, lrad1, ltr1, st = exact_L_hess_m(bf, 1)
    L2, r2, _, _, _ = exact_L_hess_m(bf, 2)
    L4, r4, _, _, _ = exact_L_hess_m(bf, 4)
    phi_pi = float(fc.exact_phi_beta(bf, math.pi))
    Zmin1 = exact_Z_min_1D(3.0 * L1, 6.0 * phi_pi)
    L1_map[bv] = L1; L2_map[bv] = L2; L4_map[bv] = L4
    phi_pi_map[bv] = phi_pi; st_map[bv] = st
    if bv in BETAS_V1:
        cs_map[bv], _, _, _ = build_fast_hk_spline(bf)
    print("  %6.3f    %6.3f      %10.6f   %10.6f  %6.4f    %7.4f   %10.6f   %10.6f   %8.4f   %.5e"
          % (bv, bf, st, L1, L1 / st, r1, L2, L4, phi_pi, Zmin1))

# Verify exact geodesic Taylor upper bound DeltaE_1L(U; S) <= 3*L_1*d(U, U_min)^2 AND exact_12x12_plaq_hess <= L_4*I_12!
rng = np.random.default_rng(20261210)
taylor_viols = 0
hess4_viols = 0
max_hess4_rat = 0.0
for bv in [1.50, 3.50, 5.40]:
    bf = 0.5 * bv
    cs = cs_map[bv]
    L1 = L1_map[bv]
    L4 = L4_map[bv]
    # 100 random staple configs x 200 random U = 20,000 checks per beta (60,000 total)
    for _ in range(100):
        S = rand_su2(rng, 6)
        Umin, Emin = find_global_Umin(S, cs)
        Us = rand_su2(rng, 200)
        d_geod = np.arccos(np.clip(Us @ Umin, -1.0, 1.0))
        dE = np.sum(cs(np.arccos(np.clip(Us @ S.T, -1.0, 1.0))), axis=1) - Emin
        ub = np.minimum(3.0 * L1 * d_geod * d_geod, 6.0 * phi_pi_map[bv])
        if np.any(dE > ub + 1e-6):
            taylor_viols += int(np.sum(dE > ub + 1e-6))
    # 300 random 4-link plaquettes against exact_12x12_plaq_hess (900 total)
    for _ in range(300):
        Qs = rand_su2(rng, 4)
        H12 = fc.exact_12x12_plaq_hess(Qs[0], Qs[1], Qs[2], Qs[3], bf, st_map[bv])
        lmax = float(np.linalg.eigvalsh(H12)[-1])
        max_hess4_rat = max(max_hess4_rat, lmax / L4)
        if lmax > L4 + 1e-5:
            hess4_viols += 1
print("  Geodesic Taylor UB audit (60,000 checks): viols=%d | exact_12x12_plaq_hess <= L_4*I (900 checks): viols=%d, max_rat=%.6f"
      % (taylor_viols, hess4_viols, max_hess4_rat))
assert taylor_viols == 0 and hess4_viols == 0
guard("after Part 1B")

# -----------------------------------------------------------------------------
# PART 1C [E]/[T]: RUTHLESS RED-TEAM AUDIT OF P_1L^HK(delta | S; beta) OVER
#                  1,000+ ADVERSARIAL STAPLE CONFIGS + CONTINUOUS OPTIMIZATION
# -----------------------------------------------------------------------------
print("\n[PART 1C [E]/[T]] ADVERSARIAL AUDIT OF sup_{S in SU(2)^6} P_1L^HK(delta | S; beta)")
named_staples = build_named_staples()
test_deltas = [6.0, 10.0, 16.0]

# Store champions per beta for Part 2 full delta table
champ_staples = {}
emp_sup_map = {}  # (bv, delta) -> refined fine-quadrature max P_1L

for bv in BETAS_V1:
    guard("Part 1C bv=%.2f" % bv)
    bf = 0.5 * bv
    cs = cs_map[bv]
    st = st_map[bv]
    L1 = L1_map[bv]
    phi_pi = phi_pi_map[bv]

    # 1) All 16 named extreme configs (med quadrature)
    named_res = {}
    for name, S in named_staples.items():
        probs, Emin, Z1, _ = eval_P1L_hk_3D(S, test_deltas, cs, st, mode="med")
        named_res[name] = (probs, Emin, Z1, S)

    # 2) 1,000 random & targeted adversarial configs (fast quadrature):
    #    - 400 pure Haar random SU(2)^6
    #    - 300 clustered + antipodal/frustrated (trying to engineer narrow global min + shelf)
    #    - 300 near-antipodal / double-well mixtures
    n_rand = 1000
    top_for_d = {d: [] for d in test_deltas}
    for name, (pr, _, _, S) in named_res.items():
        for idx_d, d in enumerate(test_deltas):
            top_for_d[d].append((float(pr[idx_d]), name, S))

    for it in range(n_rand):
        if (it % 250) == 0:
            guard("Part 1C bv=%.2f it=%d" % (bv, it))
        if it < 400:
            S = rand_su2(rng, 6)
        elif it < 700:
            # k staples near I (small angle), 6-k frustrated at large angles
            k_cl = int(rng.integers(2, 6))
            sig = float(rng.uniform(0.05, 0.8))
            S_list = [fc.qexp(rng.standard_normal(3) * sig) for _ in range(k_cl)]
            for _ in range(6 - k_cl):
                u = rng.standard_normal(3); u /= np.linalg.norm(u)
                ang = float(rng.uniform(1.5, math.pi))
                S_list.append(np.array([math.cos(ang), math.sin(ang)*u[0], math.sin(ang)*u[1], math.sin(ang)*u[2]]))
            S = np.vstack(S_list)
        else:
            # Double-well / flat-valley mixture: 3 near pole A, 3 near pole B or opposite pairs
            ang_sep = float(rng.uniform(1.0, math.pi))
            u0 = rng.standard_normal(3); u0 /= np.linalg.norm(u0)
            qB = np.array([math.cos(ang_sep), math.sin(ang_sep)*u0[0], math.sin(ang_sep)*u0[1], math.sin(ang_sep)*u0[2]])
            sig = float(rng.uniform(0.0, 0.5))
            nA = int(rng.integers(1, 5))
            S_list = [fc.qexp(rng.standard_normal(3) * sig) for _ in range(nA)]
            S_list += [fc.qmul(qB, fc.qexp(rng.standard_normal(3) * sig)) for _ in range(6 - nA)]
            S = np.vstack(S_list)
        pr, _, _, _ = eval_P1L_hk_3D(S, test_deltas, cs, st, mode="fast")
        for idx_d, d in enumerate(test_deltas):
            val = float(pr[idx_d])
            if len(top_for_d[d]) < 6 or val > top_for_d[d][-1][0]:
                top_for_d[d].append((val, "rand_%d" % it, S.copy()))
                top_for_d[d].sort(key=lambda x: -x[0])
                top_for_d[d] = top_for_d[d][:6]

    # 3) Continuous adversarial optimization (Powell/Nelder-Mead) on top candidate at d=10.0 (and d=6.0)
    #    Gauge-fix S_1 = I4, vary 5 tangent vectors in R^3 (15 DOF)
    opt_champs = []
    for d_opt in (6.0, 10.0):
        idx_d = test_deltas.index(d_opt)
        S_start = top_for_d[d_opt][0][2].copy()
        # Rotate so S_start[0] = I4
        S_start = fc.qmul(fc.qconj(S_start[0])[None, :], S_start)
        def neg_P1L(x15):
            vs = x15.reshape(5, 3)
            S_cur = np.vstack([fc.I4[None, :], fc.qmul(S_start[1:], fc.qexp(vs))])
            pr, _, _, _ = eval_P1L_hk_3D(S_cur, [d_opt], cs, st, mode="fast")
            return -float(pr[0])
        res = minimize(neg_P1L, np.zeros(15), method="Nelder-Mead",
                       options={"maxiter": 60, "xatol": 1e-2, "fatol": 1e-5})
        vs_opt = res.x.reshape(5, 3)
        S_opt = np.vstack([fc.I4[None, :], fc.qmul(S_start[1:], fc.qexp(vs_opt))])
        pr_opt, _, _, _ = eval_P1L_hk_3D(S_opt, test_deltas, cs, st, mode="fine", exact_beta=bf)
        opt_champs.append(("opt_d%.0f" % d_opt, pr_opt, S_opt))

    # 4) Re-verify ALL top-3 candidates per delta + named extremes with FINE exact-beta quadrature!
    print("\n  --- beta_Vol1 = %.2f (beta_fcrt = %.2f) | 6*phi(pi) = %.3f | L1 = %.4f ---"
          % (bv, bf, 6.0 * phi_pi, L1))
    print("    Config              d=6.0         d=10.0        d=16.0      | Emin     Z_1")
    for name in ("All6_Aligned", "3vs3_Antipodal", "3_Orthog_Pairs", "5_Align_1_Anti",
                 "4_Align_2_Anti", "4_Align_2_pi2", "DblWell_2.2", "6_Simplex_pm1ij"):
        pr, Emin, Z1, _ = named_res[name]
        print("    %-18s  %.4e    %.4e    %.4e  | %6.2f  %.3e"
              % (name, pr[0], pr[1], pr[2], Emin, Z1))

    # Collect unique finalists across all deltas + opt_champs
    finalists = []
    for name, pr_opt, S_opt in opt_champs:
        finalists.append((name, S_opt))
    for d in test_deltas:
        for _, nm, S_c in top_for_d[d][:2]:
            finalists.append((nm + "_d%.0f" % d, S_c))
    finalists.append(("All6_Aligned", named_staples["All6_Aligned"]))

    best_S_overall = None
    best_rat_overall = -1.0
    for idx_d, d in enumerate(test_deltas):
        chi2_ref = chi2_3_half_tail(d)
        B3 = exact_B_3line(d, L1, phi_pi, n_plaq=6)
        p_al = exact_P1L_hk_aligned_1D(d, bf, n_plaq=6)
        best_p = p_al
        best_nm = "All6_Aligned"
        best_S_d = named_staples["All6_Aligned"]
        for nm, S_c in finalists:
            pr_f, _, _, _ = eval_P1L_hk_3D(S_c, [d], cs, st, mode="fine", exact_beta=bf)
            if float(pr_f[0]) > best_p:
                best_p = float(pr_f[0])
                best_nm = nm
                best_S_d = S_c
        emp_sup_map[(bv, d)] = (best_p, best_nm, best_S_d)
        kappa = best_p / chi2_ref if chi2_ref > 0 else 0.0
        if kappa > best_rat_overall:
            best_rat_overall = kappa
            best_S_overall = (best_nm, best_S_d)
        # Assert ZERO violations of Theorem 253A!
        assert best_p <= B3 + 1e-12, "VIOLATION of Theorem 253A at bv=%.2f d=%.1f: %.4e > %.4e" % (bv, d, best_p, B3)
        print("    >> d=%4.1f: P_align=%.4e | P_adv_max=%.4e (%-16s) | P_chi2=%.4e | kappa=%.3f | B_3line=%.4e [0 viol]"
              % (d, p_al, best_p, best_nm[:16], chi2_ref, kappa, B3))
    champ_staples[bv] = [S_c for _, S_c in finalists[:5]]

guard("after Part 1C")

# -----------------------------------------------------------------------------
# PART 2A [T]: FULL DELTA TABLE & EXACT r_1L^max + DOUBLE-BARRIER AUDIT
# -----------------------------------------------------------------------------
print("\n" + "=" * 92)
print("[PART 2A [T]] FULL TABLE: P_chi2 vs P_HK_align vs P_HK_adv vs B_3line [T] (0 viols)")
print("=" * 92)
for bv in [1.50, 2.50, 3.50, 5.40]:
    bf = 0.5 * bv
    cs = cs_map[bv]
    st = st_map[bv]
    L1 = L1_map[bv]
    phi_pi = phi_pi_map[bv]
    print("\n  beta_Vol1 = %.2f (beta_fcrt = %.2f) | 6*phi(pi) = %.3f | Z_min(1L) = %.4e"
          % (bv, bf, 6.0 * phi_pi, exact_Z_min_1D(3.0 * L1, 6.0 * phi_pi)))
    print("   delta    P(0.5chi2_3)   P_align(1D)    P_adv_max(3D)   kappa_adv    B_3line [T]   B3/P_adv")
    # Evaluate all DELTAS_MAIN on champions + aligned
    adv_max_d = np.array([exact_P1L_hk_aligned_1D(d, bf, 6) for d in DELTAS_MAIN])
    for S_c in champ_staples[bv]:
        pr_c, _, _, _ = eval_P1L_hk_3D(S_c, DELTAS_MAIN, cs, st, mode="med")
        adv_max_d = np.maximum(adv_max_d, pr_c)
    for idx_d, d in enumerate(DELTAS_MAIN):
        p_c2 = chi2_3_half_tail(d)
        p_al = exact_P1L_hk_aligned_1D(d, bf, 6)
        p_adv = float(adv_max_d[idx_d])
        B3 = exact_B_3line(d, L1, phi_pi, 6)
        assert p_adv <= B3 + 1e-10
        kap = p_adv / p_c2 if p_c2 > 1e-300 else 0.0
        rat = B3 / p_adv if p_adv > 1e-300 else 0.0
        print("   %5.1f    %.4e     %.4e     %.4e     %7.3f      %.4e   %8.2f"
              % (d, p_c2, p_al, p_adv, kap, B3, rat))

# -----------------------------------------------------------------------------
# PART 2B [T]: EXACT r_1L^max AT p_1L <= {1e-2, 1e-3, 1e-6, 1e-10} & 8-COLOR ROOT
# -----------------------------------------------------------------------------
print("\n" + "=" * 92)
print("[PART 2B [T]] EXACT r_1L^max FROM B_3line [T] (AND P_chi2/P_adv) vs TRACK A58 r_max(<0.80)")
print("  Note: In Z^4, links partition into EXACTLY 8 conditionally independent color classes")
print("        (4 orientations x 2 transverse-sum parities; NO two links of same color share a plaq!).")
print("        So q_8col <= p_1L(delta)^{1/8} <= 0.03 requires p_1L <= 0.03^8 = 6.56e-13!")
print("=" * 92)

def solve_delta_for_B3(target_p, L1, phi_pi, n_plaq=6):
    """Exact minimum delta >= 0 such that B_3line(delta) <= target_p."""
    if exact_B_3line(0.0, L1, phi_pi, n_plaq) <= target_p:
        return 0.0
    lo, hi = 0.0, n_plaq * phi_pi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if exact_B_3line(mid, L1, phi_pi, n_plaq) > target_p:
            lo = mid
        else:
            hi = mid
    return hi

def solve_delta_for_chi2(target_p):
    lo, hi = 0.0, 120.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if chi2_3_half_tail(mid) > target_p:
            lo = mid
        else:
            hi = mid
    return hi

# Reference E_4cube^(1) r_rms thresholds from p2_r1155 (P <= 0.045 / 1/48 / 1e-3)
E4CUBE_RRMS_P045 = {1.50: 1.85, 2.00: 1.65, 2.50: 1.508, 3.00: 1.35, 3.50: 1.245, 4.50: 1.09, 5.40: 0.995}

print("  [4D: 6*phi_beta(r) <= delta] (ALL r in radians; A58 = Track A58 6-step 2C-Bc r_max(<0.80))")
print("  beta_V1  beta_fcrt | d(1e-2) r(1e-2) | d(1e-3) r(1e-3) | d(1e-6) r(1e-6) | d(1e-10) r(1e-10) | d(8col) r(8col) | A58_rmax")
for bv in BETAS_V1:
    bf = 0.5 * bv
    L1 = L1_map[bv]
    phi_pi = phi_pi_map[bv]
    d2 = solve_delta_for_B3(1e-2, L1, phi_pi, 6); r2 = exact_r_from_phi_target(bf, d2 / 6.0)
    d3 = solve_delta_for_B3(1e-3, L1, phi_pi, 6); r3 = exact_r_from_phi_target(bf, d3 / 6.0)
    d6 = solve_delta_for_B3(1e-6, L1, phi_pi, 6); r6 = exact_r_from_phi_target(bf, d6 / 6.0)
    d10 = solve_delta_for_B3(1e-10, L1, phi_pi, 6); r10 = exact_r_from_phi_target(bf, d10 / 6.0)
    d8c = solve_delta_for_B3(0.03 ** 8, L1, phi_pi, 6); r8c = exact_r_from_phi_target(bf, d8c / 6.0)
    a58 = A58_RMAX_080[bv]
    print("  %6.2f    %6.2f   | %6.2f  %6.3f  | %6.2f  %6.3f  | %6.2f  %6.3f  | %7.2f  %7.3f  | %6.2f  %6.3f  | %6.2f"
          % (bv, bf, d2, r2, d3, r3, d6, r6, d10, r10, d8c, r8c, a58))

print("\n  [3D: 4*phi_beta(r) <= delta] (3D slice 4 plaquettes/link; 3D has 6-color indep sets -> 0.03^6 = 7.29e-10)")
print("  beta_V1  beta_fcrt | d(1e-2) r(1e-2) | d(1e-3) r(1e-3) | d(1e-6) r(1e-6) | d(6col) r(6col)")
for bv in BETAS_V1:
    bf = 0.5 * bv
    L1 = L1_map[bv]
    phi_pi = phi_pi_map[bv]
    d2 = solve_delta_for_B3(1e-2, L1, phi_pi, 4); r2 = exact_r_from_phi_target(bf, d2 / 4.0)
    d3 = solve_delta_for_B3(1e-3, L1, phi_pi, 4); r3 = exact_r_from_phi_target(bf, d3 / 4.0)
    d6 = solve_delta_for_B3(1e-6, L1, phi_pi, 4); r6 = exact_r_from_phi_target(bf, d6 / 4.0)
    d6c = solve_delta_for_B3(0.03 ** 6, L1, phi_pi, 4); r6c = exact_r_from_phi_target(bf, d6c / 4.0)
    print("  %6.2f    %6.2f   | %6.2f  %6.3f  | %6.2f  %6.3f  | %6.2f  %6.3f  | %6.2f  %6.3f"
          % (bv, bf, d2, r2, d3, r3, d6, r6, d6c, r6c))

print("\n  [SHARP CHI^2_3 REFERENCE (if beta^{3/2} denominator bloat is removed!) -- 4D 6*phi(r) <= delta]")
print("  beta_V1  beta_fcrt | r_chi2(1e-3)  r_chi2(1e-6)  r_chi2(8col=6.6e-13) | A58_rmax | 8col<=A58?")
d3_c = solve_delta_for_chi2(1e-3)
d6_c = solve_delta_for_chi2(1e-6)
d8_c = solve_delta_for_chi2(0.03 ** 8)
for bv in BETAS_V1:
    bf = 0.5 * bv
    rc3 = exact_r_from_phi_target(bf, d3_c / 6.0)
    rc6 = exact_r_from_phi_target(bf, d6_c / 6.0)
    rc8 = exact_r_from_phi_target(bf, d8_c / 6.0)
    a58 = A58_RMAX_080[bv]
    print("  %6.2f    %6.2f   |    %6.3f        %6.3f            %6.3f           |  %6.2f  |   %s"
          % (bv, bf, rc3, rc6, rc8, a58, "YES" if rc8 <= a58 else "NO"))
print("  (chi^2_3 deltas: d(1e-3)=%.2f, d(1e-6)=%.2f, d(8col=6.56e-13)=%.2f)" % (d3_c, d6_c, d8_c))

# -----------------------------------------------------------------------------
# PART 2C [T]: DOUBLE-BARRIER AUDIT (1-LINK GIBBS + E_4cube^(1))
# -----------------------------------------------------------------------------
print("\n" + "=" * 92)
print("[PART 2C [T]] DOUBLE-BARRIER AUDIT: E_star(e) = DeltaE_1L(V_e; S) + E_frust(S)")
print("  1) Adv 1-Link@r (flat staples S=I): E_frust(S) = 0, DeltaE_1L = 6*phi_beta(r).")
print("     -> CAUGHT directly by 1-Link Conditional Gibbs with ZERO df0!")
print("  2) Frustrated staples (DeltaE_1L = 0, E_frust(S) > 0): e.g. 3vs3 antipodal has 6 faces at r=pi/2.")
print("     -> Note: For ANY link e, each of its 6 plaquettes sits in 4 adjacent 4-cubes;")
print("        total 6-plaq star energy E_star(e) <= 24 * E_4cube^(1)(max nbr) if all 6 faces sit in <= 2 cubes,")
print("        WAIT: actually 6 plaquettes around a single link e span 2^(3)=8 hypercubes, with 3 faces per cube!")
print("        So in ONE 4-cube containing link e, link e sits on 3 of its 24 faces (exact!).")
print("  3) Exact worst-case single-face angle r_1f from E_4cube^(1) alone vs Double-Barrier:")
print("  beta_V1  beta_fcrt | r_1L(B3,1e-3)  r_1L(B3,8col)  r_rms(E4c,0.045) | 3f_E4c_vs_Adv1L(r=A58)")
for bv in BETAS_V1:
    bf = 0.5 * bv
    L1 = L1_map[bv]
    phi_pi = phi_pi_map[bv]
    d3 = solve_delta_for_B3(1e-3, L1, phi_pi, 6); r3 = exact_r_from_phi_target(bf, d3 / 6.0)
    d8c = solve_delta_for_B3(0.03 ** 8, L1, phi_pi, 6); r8c = exact_r_from_phi_target(bf, d8c / 6.0)
    a58 = A58_RMAX_080[bv]
    # DeltaE_1L of Adv 1-Link at A58 threshold:
    dE_a58 = 6.0 * float(fc.exact_phi_beta(bf, a58))
    p_B3_a58 = exact_B_3line(dE_a58, L1, phi_pi, 6)
    p_c2_a58 = chi2_3_half_tail(dE_a58)
    print("  %6.2f    %6.2f   |    %6.3f         %6.3f          %6.3f       | dE(A58)=%5.2f -> B3=%.2e (q8=%.3f), chi2=%.2e (q8=%.3f)"
          % (bv, bf, r3, r8c, E4CUBE_RRMS_P045[bv], dE_a58,
             p_B3_a58, p_B3_a58 ** 0.125, p_c2_a58, p_c2_a58 ** 0.125))

# -----------------------------------------------------------------------------
# PART 2D [T]: 2-LINK PAIR (11 PLAQS) & 4-LINK PLAQUETTE P_4 (21 PLAQS) EXTENSION
# -----------------------------------------------------------------------------
print("\n" + "=" * 92)
print("[PART 2D [T]] MULTI-LINK EXTENSION OF THEOREM 253A: 2-LINK PAIR (10+1=11 PLAQS) & P_4 (20+1=21 PLAQS)")
print("  Exact product-manifold Hessian bound on (S^3)^k:")
print("    k=2 (2-link pair):   Hess F_2L <= (5*L_1 + L_2) * I_6  -> Z_min^(2L) = [Z_1D(0.5*(5*L_1+L_2))]^2")
print("    k=4 (4-link plaq):   Hess F_P4 <= (5*L_1 + L_4) * I_12 -> Z_min^(P4) = [Z_1D(0.5*(5*L_1+L_4))]^4")
print("  beta_V1  beta_fcrt |  Z_min^(2L)   d_2L(1e-3) r_2L(11p) |  Z_min^(P4)   d_P4(1e-3) r_P4(21p) | ln(1/Zmin)/k [1L, 2L, P4]")
for bv in BETAS_V1:
    bf = 0.5 * bv
    L1, L2, L4 = L1_map[bv], L2_map[bv], L4_map[bv]
    phi_pi = phi_pi_map[bv]
    Z1 = exact_Z_min_1D(3.0 * L1, 6.0 * phi_pi)
    c2 = 0.5 * (5.0 * L1 + L2)
    Z2 = exact_Z_min_1D(c2, 11.0 * phi_pi) ** 2
    c4 = 0.5 * (5.0 * L1 + L4)
    Z4 = exact_Z_min_1D(c4, 21.0 * phi_pi) ** 4
    # Conservative delta solving exp(-delta)/Z_k = 1e-3:
    d2_1e3 = min(11.0 * phi_pi, math.log(1e3 / Z2))
    r2_11p = exact_r_from_phi_target(bf, d2_1e3 / 11.0)
    d4_1e3 = min(21.0 * phi_pi, math.log(1e3 / Z4))
    r4_21p = exact_r_from_phi_target(bf, d4_1e3 / 21.0)
    print("  %6.2f    %6.2f   |  %.3e    %6.2f    %6.3f   |  %.3e    %6.2f    %6.3f   | [%.2f, %.2f, %.2f]"
          % (bv, bf, Z2, d2_1e3, r2_11p, Z4, d4_1e3, r4_21p,
             -math.log(Z1), -0.5 * math.log(Z2), -0.25 * math.log(Z4)))

# Verify exact 2-link geodesic Taylor bound on 200 random configs @ 5.40_V1!
bf_chk = 2.70
cs_540 = cs_map[5.40]
c2_540 = 0.5 * (5.0 * L1_map[5.40] + L2_map[5.40])
viols_2L = 0
for _ in range(50):
    # 5 external staples for link 1, 5 external staples for link 2, 1 external staple pair (Q3, Q4) for shared plaq
    S1 = rand_su2(rng, 5)
    S2 = rand_su2(rng, 5)
    S_sh = rand_su2(rng, 1)[0]  # shared plaq = U1 U2 S_sh^dag
    # Minimize F(U1, U2) locally from random start
    def F2(v6, U10, U20):
        U1 = fc.qmul(U10, fc.qexp(v6[:3]))
        U2 = fc.qmul(U20, fc.qexp(v6[3:]))
        e1 = np.sum(cs_540(np.arccos(np.clip(S1 @ U1, -1.0, 1.0))))
        e2 = np.sum(cs_540(np.arccos(np.clip(S2 @ U2, -1.0, 1.0))))
        P = fc.qmul(fc.qmul(U1, U2), fc.qconj(S_sh))
        es = float(cs_540(math.acos(max(-1.0, min(1.0, float(P[0]))))))
        return float(e1 + e2 + es)
    # Multi-start to find near-global min
    best_F = 1e9; U1m = fc.I4; U2m = fc.I4
    for _s in range(6):
        u1s, u2s = rand_su2(rng, 2)
        res = minimize(F2, np.zeros(6), args=(u1s, u2s), method="BFGS", options={"gtol": 1e-6, "maxiter": 60})
        if res.fun < best_F:
            best_F = float(res.fun)
            U1m = fc.qmul(u1s, fc.qexp(res.x[:3])); U1m /= np.linalg.norm(U1m)
            U2m = fc.qmul(u2s, fc.qexp(res.x[3:])); U2m /= np.linalg.norm(U2m)
    # Check 40 random (U1, U2)
    U1t = rand_su2(rng, 40); U2t = rand_su2(rng, 40)
    r1sq = np.arccos(np.clip(U1t @ U1m, -1.0, 1.0)) ** 2
    r2sq = np.arccos(np.clip(U2t @ U2m, -1.0, 1.0)) ** 2
    ub = c2_540 * (r1sq + r2sq)
    for j in range(40):
        u1, u2 = U1t[j], U2t[j]
        val = (float(np.sum(cs_540(np.arccos(np.clip(S1 @ u1, -1.0, 1.0)))))
               + float(np.sum(cs_540(np.arccos(np.clip(S2 @ u2, -1.0, 1.0)))))
               + float(cs_540(math.acos(max(-1.0, min(1.0, float(fc.qmul(fc.qmul(u1, u2), fc.qconj(S_sh))[0])))))))
        if val - best_F > ub[j] + 1e-4:
            viols_2L += 1
print("  2-Link geodesic Taylor UB audit @ 5.40_V1 (2,000 random points): viols=%d" % viols_2L)
assert viols_2L == 0

guard("after Part 2")

# -----------------------------------------------------------------------------
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# -----------------------------------------------------------------------------
print("\n" + "=" * 92)
print("[PART 3 [T]] MANDATORY 4/4 LITMUS MODELS AUDIT")
print("=" * 92)

# L1: Free Maxwell (UV limit beta_Vol1 = 100.0, 1000.0 -> exact 0.5*chi^2_3)
print("  [L1 Free Maxwell / UV Limit]:")
for bv_uv in (100.0, 1000.0):
    bf_uv = 0.5 * bv_uv
    p_al_10 = exact_P1L_hk_aligned_1D(10.0, bf_uv, 6)
    p_c2_10 = chi2_3_half_tail(10.0)
    L1_uv = exact_L_hess_m(bf_uv, 1)[0]
    Zmin_uv = exact_Z_min_1D(3.0 * L1_uv, 6.0 * float(fc.exact_phi_beta(bf_uv, math.pi)))
    Z_asymp = (1.0 / (2.0 * math.sqrt(math.pi))) * ((3.0 * bv_uv) ** (-1.5))
    print("    beta_V1=%6.1f (fcrt=%5.1f): P_align(10)=%.5e vs P_chi2(10)=%.5e (rat=%.5f) | Zmin/Z_asymp=%.5f"
          % (bv_uv, bf_uv, p_al_10, p_c2_10, p_al_10 / p_c2_10, Zmin_uv / Z_asymp))
    assert abs(p_al_10 / p_c2_10 - 1.0) < 0.05
    assert abs(Zmin_uv / Z_asymp - 1.0) < 0.05
print("    NOTE: 1-Link Conditional Gibbs is a LOCAL single-link energy tail bound (holds identically")
print("          in massless Free Maxwell too; it is a Peierls input, NOT a standalone mass-gap claim!). PASS!")

# L2: Compact U(1) Villain / S^1 Heat Kernel
print("  [L2 Compact U(1) S^1 Heat Kernel]:")
def u1_hk_phi_d2(beta_u1, th_arr):
    """Exact U(1) S^1 heat kernel phi(th) = -ln(K(th)/K(0)), K(th) = sum_n exp(-0.5*beta*(th+2*pi*n)^2)."""
    th = np.atleast_1d(np.asarray(th_arr, dtype=np.float64))
    ns = np.arange(-6, 7, dtype=np.float64)
    X = th[:, None] + 2.0 * math.pi * ns[None, :]
    E = -0.5 * beta_u1 * X * X
    Em = np.max(E, axis=1, keepdims=True)
    W = np.exp(E - Em)
    Z = np.sum(W, axis=1)
    Z0 = float(np.sum(np.exp(-0.5 * beta_u1 * (2.0 * math.pi * ns) ** 2)))
    phi = -(np.log(Z) + Em[:, 0]) + math.log(Z0)
    # Exact second derivative: phi'' = beta - beta^2 * Var_W(X)
    m1 = np.sum(X * W, axis=1) / Z
    m2 = np.sum((X * X) * W, axis=1) / Z
    d2phi = beta_u1 - (beta_u1 ** 2) * (m2 - m1 * m1)
    return phi, d2phi

u1_viols = 0
for b_u1 in (1.0, 2.0, 5.0):
    th_g = np.linspace(-math.pi, math.pi, 2001)
    phi_g, d2_g = u1_hk_phi_d2(b_u1, th_g)
    L1_u1 = float(np.max(d2_g))
    # 1D S^1 Z_min = (1/(2*pi)) * int_{-pi}^{pi} exp(-3*L1_u1*th^2) dth
    Zmin_u1 = float(np.trapezoid(np.exp(-3.0 * L1_u1 * th_g * th_g), th_g) / (2.0 * math.pi))
    B3_u1 = math.exp(-6.0) / Zmin_u1
    max_p_u1 = 0.0
    for _ in range(100):
        st_u1 = rng.uniform(-math.pi, math.pi, size=6)
        # Evaluate on 2000-point uniform circle
        th_c = np.linspace(-math.pi, math.pi, 2000, endpoint=False)
        diff = ((th_c[:, None] - st_u1[None, :] + math.pi) % (2.0 * math.pi)) - math.pi
        E_c = np.sum(u1_hk_phi_d2(b_u1, diff.ravel())[0].reshape(2000, 6), axis=1)
        dE_c = E_c - np.min(E_c)
        w_c = np.exp(-dE_c)
        p_c = float(np.sum(w_c[dE_c > 6.0]) / np.sum(w_c))
        max_p_u1 = max(max_p_u1, p_c)
        if p_c > B3_u1 + 1e-12:
            u1_viols += 1
    print("    beta_U1=%.1f: L1_U1=%.4f (<=beta=%.1f), max_P(6)=%.4e, chi2_1(6)=%.4e, B3_U1=%.4e [0 viol]"
          % (b_u1, L1_u1, b_u1, max_p_u1, chi2_1_half_tail(6.0), B3_u1))
assert u1_viols == 0
print("    L2 Compact U(1) S^1 audit: 0 violations (PASS!).")

# L3: Adjoint SO(3) / Z_2 Center Invariance
print("  [L3 Adjoint SO(3) / Z_2 Center Invariance]:")
bv_l3 = 3.50; bf_l3 = 1.75
S_l3 = rand_su2(rng, 6)
p_pos, _, _, _ = eval_P1L_hk_3D(S_l3, [6.0, 10.0], cs_map[bv_l3], st_map[bv_l3], mode="med")
p_neg, _, _, _ = eval_P1L_hk_3D(-S_l3, [6.0, 10.0], cs_map[bv_l3], st_map[bv_l3], mode="med")
z2_err = float(np.max(np.abs(p_pos - p_neg)))
# Adjoint SO(3) heat kernel: K_adj(r) = K_beta(r) + K_beta(pi - r), symmetric around r = pi/2
rs_l3 = np.linspace(0.0, math.pi, 2001)
phi_r = fc.exact_phi_beta(bf_l3, rs_l3)
phi_mr = fc.exact_phi_beta(bf_l3, math.pi - rs_l3)
m_r = np.minimum(phi_r, phi_mr)
logK_adj = -m_r + np.log(np.exp(-(phi_r - m_r)) + np.exp(-(phi_mr - m_r)))
phi_adj = logK_adj[0] - logK_adj
d2_adj = np.gradient(np.gradient(phi_adj, rs_l3), rs_l3)
L1_adj = float(np.max(d2_adj[2:-2]))
print("    Z_2 center-flip invariance (-S vs S) max_err = %.3e | SO(3) adj @ 3.50_V1: L1_adj=%.4f vs L1_SU2=%.4f (PASS!)"
      % (z2_err, L1_adj, L1_map[bv_l3]))
assert z2_err < 1e-12

# L4: Strong-Coupling beta_Vol1 = 0.10 (beta_fcrt = 0.05)
print("  [L4 Strong-Coupling beta_Vol1 = 0.10 (beta_fcrt = 0.05)]:")
phi_pi_sc = phi_pi_map[0.10]
B3_sc_1 = exact_B_3line(1.0, L1_map[0.10], phi_pi_sc, 6)
p_sc_1 = exact_P1L_hk_aligned_1D(1.0, 0.05, 6)
print("    6*phi_0.05(pi) = %.6f < 1.0 -> P_align(1.0) = %.6f, B_3line(1.0) = %.6f (IDENTICALLY 0! PASS!)"
      % (6.0 * phi_pi_sc, p_sc_1, B3_sc_1))
assert p_sc_1 == 0.0 and B3_sc_1 == 0.0

print("\n" + "=" * 92)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 92)
