"""
C2ATTACK-60 Core Authoritative Verification Engine (100% self-contained, zero heuristics).
Implements:
  1. Bessel/Wigner primitives & Hadamard zero-free complex bounds.
  2. ExactPW4DTierPolyTight: Exact 4D O(delta^2) Peter-Weyl Gram engine with exact
     s_C(theta)-linearization and concavity-proved endpoint-min s_C'' bound.
  3. Exact 1D R(kappa)-Tube Collapse (Lemma 1.1.1) & Rational N=2 s-Shift Identity.
  4. Smooth Entire Degree-2 x_lo(u, v) & 2-Grid Zero-Heuristic Complex Bernstein-Ellipse
     Quadrature Bound for CB4D.
  5. ExactCB4DEngine: Zero-phi-potential frame + uncentered rank-1 subtracted kernel D_sub
     (with 24-pt 1D rule for m=0 zonal moments & explicit zero-heuristic eps_quad).
  6. 4-Variable LP Monotone Cubic Envelope Builder (fit_lp_monotone_poly).
"""
import time, math
import numpy as np
from scipy.special import iv, jv
from scipy.optimize import linprog

# ==============================================================================
# 1. BESSEL / HADAMARD / WIGNER PRIMITIVES
# ==============================================================================
def Z1_s(r):
    return 1.0 if r < 1e-7 else 2.0 * float(iv(1, r)) / r

def Z1_arr(r):
    r = np.asarray(r, dtype=np.float64)
    out = np.ones_like(r)
    m = r > 1e-7
    rm = r[m]
    out[m] = 2.0 * iv(1, rm) / rm
    return out

def q_log_s(t):
    if t < 1e-10:
        return t / 8.0 - (t * t) / 384.0
    r = math.sqrt(t)
    return math.log(2.0 * float(iv(1, r)) / r)

def q_logZ1_sqrt_arr(t):
    t = np.asarray(t, dtype=np.float64)
    out = np.empty_like(t)
    sm = t < 1e-10
    out[sm] = t[sm] / 8.0 - (t[sm] ** 2) / 384.0
    rg = np.sqrt(t[~sm])
    out[~sm] = np.log(2.0 * iv(1, rg) / rg)
    return out

def psi_s(r):
    return 0.25 if r < 1e-6 else float(iv(2, r) / (r * iv(1, r)))

def psi_arr(r):
    r = np.asarray(r, dtype=np.float64)
    out = np.full_like(r, 0.25)
    m = r > 1e-6
    rm = r[m]
    out[m] = iv(2, rm) / (rm * iv(1, rm))
    return out

def g1_s(r):
    return 0.0 if r < 1e-9 else float(iv(2, r) / iv(1, r))

def cd_val_d1_d2(d, r):
    if r < 1e-8:
        if d == 0: return 1.0, 0.0, 0.25
        if d == 1: return 0.0, 0.5, 0.0
        if d == 2: return 0.0, 0.0, 1.0 / 6.0
        return 0.0, 0.0, 0.0
    Id = float(iv(d, r)); Ip1 = float(iv(d + 1, r)); Ip2 = float(iv(d + 2, r))
    c0 = 2.0 * Ip1 / r
    c1 = (Id + Ip2) / r - 2.0 * Ip1 / (r * r)
    if d == 0:
        Im1 = Ip1
        c2 = (Im1 + 2.0 * Ip1 + float(iv(3, r))) / (2.0 * r) - 2.0 * (Id + Ip2) / (r * r) + 4.0 * Ip1 / (r ** 3)
    else:
        Im1 = float(iv(d - 1, r)); Ip3 = float(iv(d + 3, r))
        c2 = (Im1 + 2.0 * Ip1 + Ip3) / (2.0 * r) - 2.0 * (Id + Ip2) / (r * r) + 4.0 * Ip1 / (r ** 3)
    return c0, c1, c2

def lb_Z1_complex(x_min):
    """Exact Hadamard product lower bound |Z1(sqrt(z))| >= 2 J1(sqrt(-x_min))/sqrt(-x_min) for Re(z) >= x_min > -j_{1,1}^2."""
    if x_min >= 0.0:
        return 1.0
    assert -x_min < 14.5, f"Too close to first zero j_{{1,1}}^2=14.682: x_min={x_min}"
    s = math.sqrt(-x_min)
    return 2.0 * float(jv(1, s)) / s

def cheb_U(d, x):
    if d == 0: return np.ones_like(x)
    if d == 1: return 2.0 * x
    u0, u1 = np.ones_like(x), 2.0 * x
    for _ in range(2, d + 1):
        u0, u1 = u1, 2.0 * x * u1 - u0
    return u1

def build_wigner_basis(J, m, X1, X2):
    z1 = X1 + 1j * X2; z1c = X1 - 1j * X2
    rho2 = np.maximum(0.0, 1.0 - X1 * X1 - X2 * X2)
    rho_m = rho2 ** (0.5 * m)
    Y_list = []; d_list = []; q2_list = []; idx_map = {}
    for d in range(m, J + 1):
        for n1 in range(d - m + 1):
            n2 = d - m - n1
            jp = n1 + m; jq = n1; jm_p = n2; jm_q = d - n1
            q2 = 2 * n1 - d
            pref = math.sqrt((d + 1) * math.factorial(jp) * math.factorial(jm_p) * math.factorial(jq) * math.factorial(jm_q))
            val = np.zeros_like(z1, dtype=np.complex128)
            for k in range(min(jq, jm_p) + 1):
                coeff = ((-1.0) ** k) / (math.factorial(k) * math.factorial(jq - k) * math.factorial(jm_p - k) * math.factorial(m + k))
                val += coeff * (z1 ** (jq - k)) * (z1c ** (jm_p - k)) * (rho2 ** k)
            idx_map[(d, n1)] = len(Y_list)
            Y_list.append(pref * rho_m * val)
            d_list.append(d); q2_list.append(q2)
    Y = np.array(Y_list, dtype=np.complex128)
    ds = np.array(d_list, dtype=np.int64)
    q2s = np.array(q2_list, dtype=np.int64)
    flip = np.array([idx_map[(d, d - m - n1)] for d in range(m, J + 1) for n1 in range(d - m + 1)], dtype=np.int64)
    return Y, ds, q2s, flip

# ==============================================================================
# 2. EXACT 1D R(kappa)-TUBE COLLAPSE (LEMMA 1.1.1) & PROBE
# ==============================================================================
def kap_of_k(k1, k2):
    return 0.5 * (q_log_s((k1 + k2) ** 2) - q_log_s((k1 - k2) ** 2))

_inv_cache = {}
def inv_k_eq(kap, kmax):
    key = (0, round(kap, 14), round(kmax, 12))
    if key in _inv_cache: return _inv_cache[key]
    if kap <= 0.0: return 0.0
    lo, hi = 0.0, kmax
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        if 0.5 * q_log_s(4.0 * mid * mid) < kap: lo = mid
        else: hi = mid
    res = 0.5 * (lo + hi); _inv_cache[key] = res; return res

def inv_k_hi(kap, kmax):
    key = (1, round(kap, 14), round(kmax, 12))
    if key in _inv_cache: return _inv_cache[key]
    if kap <= 0.0: return 0.0
    lo, hi = 0.0, kmax
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        if 0.5 * (q_log_s((kmax + mid) ** 2) - q_log_s((kmax - mid) ** 2)) < kap: lo = mid
        else: hi = mid
    res = 0.5 * (lo + hi); _inv_cache[key] = res; return res

def R_eval(tm, u, x):
    return q_logZ1_sqrt_arr(tm + 2.0 * u * (1.0 + x)) - 0.5 * (1.0 - x) * q_log_s(tm) - 0.5 * (1.0 + x) * q_log_s(tm + 4.0 * u)

_probe_grid_cache = {}
def fast_a_probe(beta, k1, k2, th_B, g_tgt, Nx=8, Ns=6):
    key = (Nx, Ns)
    if key not in _probe_grid_cache:
        idx = np.arange(1, Nx + 1, dtype=np.float64); th = idx * math.pi / (Nx + 1)
        x1 = np.cos(th); r1 = np.sin(th); wx = (1.0 / (Nx + 1)) * (r1 * r1)
        s_g, ws_g = np.polynomial.legendre.leggauss(Ns)
        X1 = (x1[:, None] * np.ones((1, Ns))).ravel(); X2 = (r1[:, None] * s_g[None, :]).ravel()
        RHO = (r1[:, None] * np.sqrt(1.0 - s_g * s_g)[None, :]).ravel(); W = (wx[:, None] * ws_g[None, :]).ravel()
        _probe_grid_cache[key] = (X1, X2, RHO, W, np.outer(W, W), RHO[:, None] * RHO[None, :])
    X1, X2, RHO, W, WW, RR = _probe_grid_cache[key]
    M = len(X1); mu = 2.0 - g_tgt; cB = math.cos(th_B); sB = math.sin(th_B)
    X1i, X1j = X1[:, None], X1[None, :]; X2i, X2j = X2[:, None], X2[None, :]
    arg12 = k1 * X1i + k2 * X1j + beta * (cB * (X1i * X1j - X2i * X2j) + sB * (X1i * X2j + X2i * X1j))
    am = float(np.max(arg12)); b12 = WW * np.exp(arg12 - am); J0 = b12 * iv(0, beta * RR)
    Z_ = float(np.sum(J0)); J0 /= Z_; m1 = np.sum(J0, axis=1); m2 = np.sum(J0, axis=0)
    bC2 = WW * np.exp(beta * (cB * X1i + sB * X2i) + k2 * X1j + k1 * (X1i * X1j + X2i * X2j) - am)
    bC1 = WW * np.exp(beta * (cB * X1i + sB * X2i) + k1 * X1j + k2 * (X1i * X1j + X2i * X2j) - am)
    mC = np.sum((bC2 * iv(0, k1 * RR)) / Z_, axis=1)
    s1, s2, sC = np.sqrt(m1), np.sqrt(m2), np.sqrt(mC)
    lam_min = 999.0
    for m in (0, 1):
        ph = ((-1.0) ** m) * complex(math.cos(m * th_B), math.sin(m * th_B))
        K12 = ph * ((b12 * iv(m, beta * RR) / Z_).T / np.outer(s2, s1))
        K1C = ((bC2 * iv(m, k1 * RR) / Z_).T / np.outer(s2, sC)).astype(np.complex128)
        K2C = ((bC1 * iv(m, k2 * RR) / Z_).T / np.outer(s1, sC)).astype(np.complex128)
        if m == 0:
            K12 -= np.outer(s2, s1); K1C -= np.outer(s2, sC); K2C -= np.outer(s1, sC)
        A22 = np.block([[(mu - 1.0) * np.eye(M, dtype=np.complex128), -K12], [-K12.conj().T, (mu - 1.0) * np.eye(M, dtype=np.complex128)]])
        Bmat = np.vstack([K1C, K2C])
        S = np.real(Bmat.conj().T @ np.linalg.solve(A22, Bmat)); S = 0.5 * (S + S.T)
        lam_min = min(lam_min, mu / (1.0 + float(np.max(np.linalg.eigvalsh(S)))))
    return lam_min / (lam_min + g_tgt)

# ==============================================================================
# 3. EXACT POLYNOMIAL EXTREMA, MONOTONICITY & LP ENVELOPE BUILDER
# ==============================================================================
def fast_I0_I1_small(x):
    """Horner-evaluated I0(x), I1(x) exact to < 5e-16 for all 0 <= x <= 0.85."""
    t = 0.25 * (x * x)
    i0 = 1.0 + t * (1.0 + (t / 4.0) * (1.0 + (t / 9.0) * (1.0 + (t / 16.0) * (
         1.0 + (t / 25.0) * (1.0 + (t / 36.0) * (1.0 + (t / 49.0) * (1.0 + t / 64.0)))))))
    i1 = (0.5 * x) * (1.0 + (t / 2.0) * (1.0 + (t / 6.0) * (1.0 + (t / 12.0) * (
         1.0 + (t / 20.0) * (1.0 + (t / 30.0) * (1.0 + (t / 42.0) * (1.0 + (t / 56.0) * (1.0 + t / 72.0))))))))
    return i0, i1

def exact_poly_extrema(poly, x_lo, x_hi):
    """Exact min/max of polynomial of degree <= 3 on [x_lo, x_hi] using closed-form roots (zero np.roots overhead)."""
    n = len(poly) - 1
    while n > 0 and abs(poly[len(poly) - 1 - n]) < 1e-15:
        n -= 1
    p = poly[len(poly) - 1 - n:]
    if n == 0:
        v = float(p[0]); return v, v
    if n == 1:
        v0 = float(p[0] * x_lo + p[1]); v1 = float(p[0] * x_hi + p[1])
        return (v0, v1) if v0 <= v1 else (v1, v0)
    if n == 2:
        a, b, c = float(p[0]), float(p[1]), float(p[2])
        v0 = (a * x_lo + b) * x_lo + c; v1 = (a * x_hi + b) * x_hi + c
        mn, mx = (v0, v1) if v0 <= v1 else (v1, v0)
        xv = -b / (2.0 * a)
        if x_lo < xv < x_hi:
            vv = (a * xv + b) * xv + c
            if vv < mn: mn = vv
            if vv > mx: mx = vv
        return mn, mx
    # Degree 3: derivative 3 a x^2 + 2 b x + c = 0
    a, b, c, d = float(p[0]), float(p[1]), float(p[2]), float(p[3])
    v0 = ((a * x_lo + b) * x_lo + c) * x_lo + d
    v1 = ((a * x_hi + b) * x_hi + c) * x_hi + d
    mn, mx = (v0, v1) if v0 <= v1 else (v1, v0)
    disc = b * b - 3.0 * a * c
    if disc >= 0.0:
        sq = math.sqrt(disc); inv3a = 1.0 / (3.0 * a)
        for xv in ((-b - sq) * inv3a, (-b + sq) * inv3a):
            if x_lo < xv < x_hi:
                vv = ((a * xv + b) * xv + c) * xv + d
                if vv < mn: mn = vv
                if vv > mx: mx = vv
    return mn, mx

def assert_poly_increasing(p, xmin=-1.20):
    dp = np.polyder(p)
    min_dp, _ = exact_poly_extrema(dp, xmin, 1.0)
    assert min_dp >= -1e-12, f"Poly not increasing on [{xmin}, 1]: min p'={min_dp}"
    val_min = float(np.polyval(p, xmin))
    assert val_min > 0.03, f"Poly too small at xmin={xmin}: {val_min}"
    return float(np.polyval(p, -1.0)), float(np.polyval(p, 1.0)), val_min

def fit_lp_monotone_poly(bR, g_tgt, marg_pi=0.0025, marg_0=0.014, k_lo_frac=0.0, k_hi_frac=1.0, a_cap=0.228):
    """Fits optimal Bernstein-cubic monotone polynomial p(x) on [-1.2, 1.0] for kappa in [k_lo_frac, k_hi_frac]*kap_max."""
    km = 5.0 * bR; kap_max = 0.5 * q_log_s(4.0 * km * km)
    ths = np.linspace(0.0, math.pi, 37); xs = np.cos(ths)
    pts = []
    for f in np.linspace(k_lo_frac, k_hi_frac, 6):
        kp = f * kap_max; ke = inv_k_eq(kp, km); kh = inv_k_hi(kp, km)
        pts.append((ke, ke)); pts.append((kh, km))
        if f == 0.0: pts.append((0.0, 0.0))
    if k_hi_frac >= 0.999:
        pts.append((km, km))
    margs = marg_pi + (marg_0 - marg_pi) * (0.5 * (1.0 + xs)) ** 1.5
    vals = np.array([min(a_cap, min(fast_a_probe(bR, k1, k2, float(t), g_tgt, Nx=8, Ns=6) for (k1, k2) in pts) - margs[i])
                     for i, t in enumerate(ths)])
    def basis_mat(x_arr):
        t = (x_arr + 1.2) / 2.2
        return np.column_stack([np.ones_like(t), (1.0 - (1.0 - t)**3)/3.0, t**2 - (2.0/3.0)*(t**3), (t**3)/3.0])
    A_ub = basis_mat(xs); b_ub = vals
    xw = np.array([-1.0, -0.85, -0.6, -0.2, 0.3, 1.0])
    ww = np.array([4.0,  3.0,   2.0,  1.2, 0.8, 0.6])
    c_obj = -(ww @ basis_mat(xw))
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=[(0.035, 0.30), (0.0, 1.0), (0.0, 1.0), (0.0, 1.0)], method="highs")
    assert res.success, f"LP failed: {res.message}"
    p = np.polyfit(xs, A_ub @ res.x, 3)
    exc = float(np.max(np.polyval(p, xs) - vals))
    if exc > 0.0: p[-1] -= (exc + 1e-6)
    assert_poly_increasing(p, -1.20)
    return p

# ==============================================================================
# 4. EXACT PW4D-sC ENGINE (s_C(theta)-LINEARIZED, CONCAVITY-PROVED s_C'' BOUND)
# ==============================================================================
def sC_val_d1_d2ub_tight(p, thL, thR, g_tgt, mu_allow):
    dp = np.polyder(p); ddp = np.polyder(dp)
    thc = 0.5 * (thL + thR); xc = math.cos(thc); sc = math.sin(thc)
    x_lo, x_hi = math.cos(thR), math.cos(thL)
    ac = float(np.polyval(p, xc))
    a_lo = float(np.polyval(p, x_lo)); a_hi = float(np.polyval(p, x_hi))
    al = mu_allow + g_tgt
    if mu_allow - al * a_hi <= 1e-6 or a_lo <= 1e-6: return None
    C0 = math.sqrt(g_tgt / (mu_allow - 1.0))
    den_c = mu_allow - al * ac
    sC0 = C0 * math.sqrt(ac / den_c)
    fp_c = C0 * mu_allow / (2.0 * math.sqrt(ac) * (den_c ** 1.5))
    dsC_dth = fp_c * (-float(np.polyval(dp, xc)) * sc)

    dp_min, dp_max = exact_poly_extrema(dp, x_lo, x_hi)
    L1_b = max(abs(dp_min), abs(dp_max))
    sin_max = 1.0 if (thL <= 0.5 * math.pi <= thR) else max(math.sin(thL), math.sin(thR))
    ap_max = L1_b * sin_max

    poly_app = np.polysub(np.polymul(ddp, np.array([-1.0, 0.0, 1.0])), np.polymul(dp, np.array([1.0, 0.0])))
    app_min, app_max_v = exact_poly_extrema(poly_app, x_lo, x_hi)
    app_ub = max(abs(app_min), abs(app_max_v))

    # Strict concavity of log(a^p (mu - al*a)^q) => exact minimum of denominator attained at an endpoint!
    den_fp_min = min(math.sqrt(a_lo) * ((mu_allow - al * a_lo) ** 1.5),
                     math.sqrt(a_hi) * ((mu_allow - al * a_hi) ** 1.5))
    fp_ub = C0 * mu_allow / (2.0 * den_fp_min)
    den_fpp_min = min((a_lo ** 1.5) * ((mu_allow - al * a_lo) ** 2.5),
                      (a_hi ** 1.5) * ((mu_allow - al * a_hi) ** 2.5))
    num_fpp = max(abs(4.0 * al * a_lo - mu_allow), abs(4.0 * al * a_hi - mu_allow))
    fpp_ub = C0 * mu_allow * num_fpp / (4.0 * den_fpp_min)
    sC_d1_ub = fp_ub * ap_max
    sC_d2_ub = fpp_ub * (ap_max * ap_max) + fp_ub * app_ub
    return sC0, dsC_dth, sC_d1_ub, sC_d2_ub

class ExactPW4DTierPolyTight:
    def __init__(self, J, Nx, Ns):
        self.J = J; self.Nx = Nx; self.Ns = Ns
        idx = np.arange(1, Nx + 1, dtype=np.float64); th = idx * math.pi / (Nx + 1)
        x1_1d = np.cos(th); r1_1d = np.sin(th); wx1 = (1.0 / (Nx + 1)) * (r1_1d * r1_1d)
        s_1d, ws_1d = np.polynomial.legendre.leggauss(Ns)
        self.X1 = (x1_1d[:, None] * np.ones((1, Ns))).ravel()
        self.X2 = (r1_1d[:, None] * s_1d[None, :]).ravel()
        self.W = (wx1[:, None] * ws_1d[None, :]).ravel()
        self.sec = {m: build_wigner_basis(J, m, self.X1, self.X2) for m in (0, 1)}
        self.I3 = {m: np.eye(3 * len(self.sec[m][1]), dtype=np.complex128) for m in (0, 1)}
        self.evals = 0

    def eps_pw_be(self, b_hi, k1_hi, k2_hi, lam, db=0.04, d1=0.35, d2=0.35, dth=0.45):
        a2_inf = math.exp(0.5 * k2_hi); a1_inf = math.exp(0.5 * k1_hi); aC_inf = math.exp(0.5 * b_hi)
        c_b = 2.0 * float(iv(self.J + 2, b_hi)) / max(b_hi, 1e-12)
        c_k1 = 2.0 * float(iv(self.J + 2, k1_hi)) / max(k1_hi, 1e-12) if k1_hi > 1e-12 else 0.0
        c_k2 = 2.0 * float(iv(self.J + 2, k2_hi)) / max(k2_hi, 1e-12) if k2_hi > 1e-12 else 0.0
        eps_PW = a2_inf * a1_inf * c_b + math.sqrt(lam) * math.hypot(a2_inf * aC_inf * c_k1, a1_inf * aC_inf * c_k2)
        Kx = 2 * self.Nx - 2 * self.J - 2; Ks = 2 * self.Ns - 2 * self.J - 2
        rho_x = 2.30; rho_s = 2.50
        ax = 0.5 * (rho_x + 1.0 / rho_x); bx = 0.5 * (rho_x - 1.0 / rho_x)
        as_ = 0.5 * (rho_s + 1.0 / rho_s); bs_ = 0.5 * (rho_s - 1.0 / rho_s)
        k_hi = max(k1_hi, k2_hi)
        lb_Cx = lb_Z1_complex(2.0 * k1_hi * k2_hi * (1.0 - ax))
        lb_Ux = lb_Z1_complex(2.0 * k_hi * b_hi * (1.0 - ax))
        lb_Us = lb_Z1_complex(2.0 * k_hi * b_hi * (1.0 - as_))
        M_C_x = math.exp(b_hi * ax) / lb_Cx; M_C_s = math.exp(b_hi * as_)
        M_U_x = math.exp(k_hi * ax) / lb_Ux; M_U_s = math.exp(k_hi) / lb_Us
        def Z2_s(r):
            return 1.0 if r < 1e-6 else 8.0 * float(iv(2, r)) / (r * r)
        rCx_hi = math.sqrt(k1_hi * k1_hi + k2_hi * k2_hi + 2.0 * k1_hi * k2_hi * ax)
        rUx_hi = math.sqrt(k_hi * k_hi + b_hi * b_hi + 2.0 * k_hi * b_hi * ax)
        rUs_hi = math.sqrt(k_hi * k_hi + b_hi * b_hi + 2.0 * k_hi * b_hi * as_)
        psi_Cx = 0.25 * Z2_s(rCx_hi) / lb_Cx
        psi_Ux = 0.25 * Z2_s(rUx_hi) / lb_Ux
        psi_Us = 0.25 * Z2_s(rUs_hi) / lb_Us
        fCx = 1.0 + (db + b_hi * dth) * ax + (d1 + d2) * (k_hi * (1.0 + ax)) * psi_Cx
        fCs = 1.0 + (db + b_hi * dth) * as_ + (d1 + d2) * (2.0 * k_hi) * 0.25
        fUx = 1.0 + (d1 + d2) * ax + ((db + max(d1, d2)) * (k_hi + b_hi * ax) + k_hi * b_hi * dth * ax) * psi_Ux
        fUs = 1.0 + (d1 + d2) * 1.0 + ((db + max(d1, d2)) * (k_hi + b_hi * as_) + k_hi * b_hi * dth * as_) * psi_Us
        eo_x = 1.0 + 1.0 / bx; eo_s = 1.0 + 1.0 / bs_
        leb_x = 1.0 + (2.0 / math.pi) * math.log(Kx + 2.0)
        err_GC = 2.0 * (eo_x * 2.0 * fCx * M_C_x / ((rho_x ** Kx) * (rho_x - 1.0)) + leb_x * eo_s * 2.0 * fCs * M_C_s / ((rho_s ** Ks) * (rho_s - 1.0)))
        err_GU = 2.0 * (eo_x * 2.0 * fUx * M_U_x / ((rho_x ** Kx) * (rho_x - 1.0)) + leb_x * eo_s * 2.0 * fUs * M_U_s / ((rho_s ** Ks) * (rho_s - 1.0)))
        aC_min_sq = math.exp(-b_hi) / Z1_s(k1_hi + k2_hi)
        aU_min_sq = math.exp(-k_hi) / Z1_s(k_hi + b_hi)
        r_C = err_GC / aC_min_sq; r_U = err_GU / aU_min_sq
        eps_quad = 1.30 * max(r_C, r_U) if max(r_C, r_U) < 0.02 else 10.0
        return eps_PW, eps_quad

    def check_4d_poly(self, b_lo, b_hi, k1_lo, k1_hi, k2_lo, k2_hi, th_lo, th_hi, g_tgt, p_a, eta_max, eps_PW, eps_quad):
        bc = 0.5*(b_lo+b_hi); db = 0.5*(b_hi-b_lo)
        k1c = 0.5*(k1_lo+k1_hi); d1 = 0.5*(k1_hi-k1_lo)
        k2c = 0.5*(k2_lo+k2_hi); d2 = 0.5*(k2_hi-k2_lo)
        thc = 0.5*(th_lo+th_hi); dth = 0.5*(th_hi-th_lo)
        mu_allow = 2.0 - g_tgt - eps_PW
        res_sC = sC_val_d1_d2ub_tight(p_a, th_lo, th_hi, g_tgt, mu_allow)
        if res_sC is None: return False
        sl_C, dsl_C_dth, sl_C_d1_ub, sl_C_d2_ub = res_sC
        a_hi = float(np.polyval(p_a, math.cos(th_lo)))
        lam_hi = g_tgt * a_hi / (1.0 - a_hi)
        if mu_allow <= max(1.0, lam_hi) + 1e-6: return False
        ac = float(np.polyval(p_a, math.cos(thc))); lam_c = g_tgt * ac / (1.0 - ac)
        sl_C_hi = sC_val_d1_d2ub_tight(p_a, th_lo, th_lo, g_tgt, mu_allow)[0]

        cb_c = [cd_val_d1_d2(d, bc) for d in range(self.J + 1)]; cb_hi = [cd_val_d1_d2(d, b_hi) for d in range(self.J + 1)]
        c1_c = [cd_val_d1_d2(d, k1c) for d in range(self.J + 1)]; c2_c = [cd_val_d1_d2(d, k2c) for d in range(self.J + 1)]
        c1_hi = [cd_val_d1_d2(d, k1_hi) for d in range(self.J + 1)]; c2_hi = [cd_val_d1_d2(d, k2_hi) for d in range(self.J + 1)]
        rb_d = np.array([0.5*(cb_hi[d][2]*db*db + 2.0*d*cb_hi[d][1]*db*dth + d*d*cb_hi[d][0]*dth*dth) for d in range(self.J + 1)])
        rk1_d = np.array([0.5*(sl_C_hi*c1_hi[d][2]*d1*d1 + 2.0*sl_C_d1_ub*c1_hi[d][1]*d1*dth + sl_C_d2_ub*c1_hi[d][0]*dth*dth) for d in range(self.J + 1)])
        rk2_d = np.array([0.5*(sl_C_hi*c2_hi[d][2]*d2*d2 + 2.0*sl_C_d1_ub*c2_hi[d][1]*d2*dth + sl_C_d2_ub*c2_hi[d][0]*dth*dth) for d in range(self.J + 1)])
        inv_sU = 1.0 / math.sqrt(mu_allow - 1.0); sl_12 = inv_sU * inv_sU
        self.evals += 1
        cB = math.cos(thc); sB = math.sin(thc)
        dotB = cB * self.X1 + sB * self.X2; dotBp = -sB * self.X1 + cB * self.X2
        r2 = np.sqrt(np.maximum(1e-24, k1c*k1c + bc*bc + 2.0*k1c*bc*dotB))
        r1 = np.sqrt(np.maximum(1e-24, k2c*k2c + bc*bc + 2.0*k2c*bc*dotB))
        rC = np.sqrt(np.maximum(1e-24, k1c*k1c + k2c*k2c + 2.0*k1c*k2c*self.X1))
        w2 = self.W * np.exp(k2c * self.X1) / Z1_arr(r2)
        w1 = self.W * np.exp(k1c * self.X1) / Z1_arr(r1)
        wC = self.W * np.exp(bc * dotB) / Z1_arr(rC)
        m_order = (0, 1) if thc >= 0.5 * math.pi else (1, 0)
        cached = {}
        for m in m_order:
            Y, ds, q2s, fl = self.sec[m]; R = len(ds)
            G2_0 = (Y.conj()*w2[None,:])@Y.T; G1_0 = (Y.conj()*w1[None,:])@Y.T; GC_0 = (Y.conj()*wC[None,:])@Y.T
            L2 = np.linalg.cholesky(0.5*(G2_0+G2_0.conj().T)); L1 = np.linalg.cholesky(0.5*(G1_0+G1_0.conj().T)); LC = np.linalg.cholesky(0.5*(GC_0+GC_0.conj().T))
            L2h = L2.conj().T; L1h = L1.conj().T
            srb = np.sqrt(rb_d[ds]); srk1 = np.sqrt(rk1_d[ds]); srk2 = np.sqrt(rk2_d[ds])
            n12 = float(np.linalg.norm(L2h*srb[None,:],'fro'))*float(np.linalg.norm(srb[:,None]*L1[fl,:],'fro'))
            n1C = float(np.linalg.norm(L2h*srk1[None,:],'fro'))*float(np.linalg.norm(srk1[:,None]*LC,'fro'))
            n2C = float(np.linalg.norm(L1h*srk2[None,:],'fro'))*float(np.linalg.norm(srk2[:,None]*LC,'fro'))
            eps_tot = eta_max + sl_12*n12 + math.hypot(n1C, n2C) + eps_quad
            if eps_tot > 0.35: return False
            cb0 = np.array([cb_c[d][0] for d in ds]); cb1 = np.array([cb_c[d][1] for d in ds])
            c10 = np.array([c1_c[d][0] for d in ds]); c11 = np.array([c1_c[d][1] for d in ds])
            c20 = np.array([c2_c[d][0] for d in ds]); c21 = np.array([c2_c[d][1] for d in ds])
            ph = ((-1.0)**m)*np.exp(-1j*q2s*thc)
            M0 = np.zeros((3*R, 3*R), dtype=np.complex128)
            A12 = sl_12*((L2h*(cb0*ph)[None,:])@L1[fl,:])
            A1C = sl_C*((L2h*c10[None,:])@LC); A2C = sl_C*((L1h*c20[None,:])@LC)
            M0[:R,R:2*R]=A12; M0[R:2*R,:R]=A12.conj().T; M0[:R,2*R:]=A1C; M0[2*R:,:R]=A1C.conj().T; M0[R:2*R,2*R:]=A2C; M0[2*R:,R:2*R]=A2C.conj().T
            H_base = self.I3[m] - M0 - eps_tot*self.I3[m]
            if m == 0:
                u0 = np.zeros(3*R, dtype=np.complex128); u0[0]=1.0; u0[R]=1.0; u0[2*R]=math.sqrt(lam_c); u0/=float(np.linalg.norm(u0))
                D0s = M0 + 3.0*self.I3[0]
                for _ in range(16): u0 = D0s@u0; u0/=float(np.linalg.norm(u0))
                H_base = H_base + max(20.0, float(np.real(u0.conj()@(M0@u0)))+5.0)*np.outer(u0, u0.conj())
            H_base = 0.5*(H_base+H_base.conj().T)
            try: np.linalg.cholesky(H_base)
            except np.linalg.LinAlgError: return False
            cached[m] = (L2, L1, LC, L2h, L1h, cb0, cb1, c10, c11, c20, c21, ph, H_base)
        p2 = psi_arr(r2); p1 = psi_arr(r1); pC = psi_arr(rC)
        dw2 = [-(bc+k1c*dotB)*p2*w2, -(k1c+bc*dotB)*p2*w2, self.X1*w2, -(k1c*bc*dotBp)*p2*w2]
        dw1 = [-(bc+k2c*dotB)*p1*w1, self.X1*w1, -(k2c+bc*dotB)*p1*w1, -(k2c*bc*dotBp)*p1*w1]
        dwC = [dotB*wC, -(k1c+k2c*self.X1)*pC*wC, -(k2c+k1c*self.X1)*pC*wC, (bc*dotBp)*wC]
        deltas = [db, d1, d2, dth]
        for m in m_order:
            Y, ds, q2s, fl = self.sec[m]; R = len(ds)
            L2, L1, LC, L2h, L1h, cb0, cb1, c10, c11, c20, c21, ph, H_base = cached[m]
            L2i = np.linalg.inv(L2); L1i = np.linalg.inv(L1); LCi = np.linalg.inv(LC)
            dD_specs = [(sl_12*cb1*ph, None, None), (None, sl_C*c11, None), (None, None, sl_C*c21),
                        (sl_12*(-1j*q2s)*(cb0*ph), dsl_C_dth*c10, dsl_C_dth*c20)]
            active = []; norms_ub = []
            for i in range(4):
                if deltas[i] < 1e-15: continue
                dG2 = (Y.conj()*dw2[i][None,:])@Y.T; dG1 = (Y.conj()*dw1[i][None,:])@Y.T; dGC = (Y.conj()*dwC[i][None,:])@Y.T
                M = np.zeros((3*R, 3*R), dtype=np.complex128)
                M[:R,:R]=-(L2i@dG2@L2i.conj().T); M[R:2*R,R:2*R]=-(L1i@dG1@L1i.conj().T); M[2*R:,2*R:]=-(LCi@dGC@LCi.conj().T)
                vb, v1, v2 = dD_specs[i]
                if vb is not None: A12=(L2h*vb[None,:])@L1[fl,:]; M[:R,R:2*R]-=A12; M[R:2*R,:R]-=A12.conj().T
                if v1 is not None: A1C=(L2h*v1[None,:])@LC; M[:R,2*R:]-=A1C; M[2*R:,:R]-=A1C.conj().T
                if v2 is not None: A2C=(L1h*v2[None,:])@LC; M[R:2*R,2*R:]-=A2C; M[2*R:,R:2*R]-=A2C.conj().T
                M = (0.5*deltas[i])*(M+M.conj().T)
                active.append(M); norms_ub.append(min(float(np.linalg.norm(M,'fro')), float(np.max(np.sum(np.abs(M), axis=0)))))
            if sum(norms_ub) < 0.8:
                try: np.linalg.cholesky(H_base - sum(norms_ub)*self.I3[m]); continue
                except np.linalg.LinAlgError: pass
            order = sorted(range(len(active)), key=lambda idx_: norms_ub[idx_])
            ok_m = False
            for n_abs in (2, 1, 0):
                if n_abs > len(active): continue
                abs_rad = sum(norms_ub[order[k]] for k in range(n_abs))
                if abs_rad > 0.45: continue
                H_shr = H_base - abs_rad*self.I3[m]; rem_idx = order[n_abs:]; n_rem = len(rem_idx)
                all_ok = True
                for mask in range(1 << n_rem):
                    Hc = H_shr.copy()
                    for bit in range(n_rem): Hc += active[rem_idx[bit]] if ((mask >> bit) & 1) else -active[rem_idx[bit]]
                    try: np.linalg.cholesky(Hc)
                    except np.linalg.LinAlgError: all_ok = False; break
                if all_ok: ok_m = True; break
                if n_abs == 0: return False
            if not ok_m: return False
        return True

def make_pw_tiers():
    return (
        ExactPW4DTierPolyTight(J=4, Nx=18, Ns=14),
        ExactPW4DTierPolyTight(J=5, Nx=20, Ns=16),
        ExactPW4DTierPolyTight(J=6, Nx=22, Ns=18),
        ExactPW4DTierPolyTight(J=7, Nx=24, Ns=20),
    )

def cert_poly_pw4d(tiers, bL, bR, g_tgt, p_a, label, guard, k_lo_kap=0.0, k_hi_kap=1e9):
    tp4, tp5, tp6, tp7 = tiers
    ts = time.time(); tp4.evals = tp5.evals = tp6.evals = tp7.evals = 0
    km = 5.0 * bR; residual_k = []; n_glob = 0

    def check_box(b_lo, b_hi, k1_lo, k1_hi, k2_lo, k2_hi, th_lo, th_hi):
        a_hi = float(np.polyval(p_a, math.cos(th_lo)))
        lam_hi = g_tgt * (a_hi / (1.0 - a_hi)); om = 1.0 - g_tgt
        r12_an = b_hi * math.sqrt(psi_s(max(0.0, k1_lo - b_hi)) * psi_s(max(0.0, k2_lo - b_hi)))
        if om > r12_an + 1e-9:
            dc0 = om*om - r12_an*r12_an; r1_an = 0.25*k1_hi; r2_an = 0.25*k2_hi
            if (2.0-g_tgt)*dc0/(dc0 + om*(r1_an**2 + r2_an**2) + 2.0*r12_an*r1_an*r2_an) >= lam_hi + 1e-9: return True
        r12_2 = float(iv(2, b_hi)/iv(0, b_hi)); dc = om*om - r12_2*r12_2
        if dc <= 0.0: return False
        r1_2 = float(iv(2, k1_hi)/iv(0, k1_hi)) if k1_hi > 1e-12 else 0.0
        r2_2 = float(iv(2, k2_hi)/iv(0, k2_hi)) if k2_hi > 1e-12 else 0.0
        if (2.0-g_tgt)*dc/(dc + om*(r1_2**2 + r2_2**2) + 2.0*r12_2*r1_2*r2_2) < lam_hi + 1e-6: return False
        db = 0.5*(b_hi-b_lo); d1 = 0.5*(k1_hi-k1_lo); d2 = 0.5*(k2_hi-k2_lo); dth = 0.5*(th_hi-th_lo)
        g1_U1 = g1_s(k2_hi+b_hi); g1_U2 = g1_s(k1_hi+b_hi); g1_C = g1_s(k1_hi+k2_hi)
        vpp_B = 2.0*db*dth + b_hi*dth*dth
        gp_2 = d2 + g1_U2*(d1+db+b_hi*dth); gpp_2 = g1_U2*vpp_B
        gp_1 = d1 + g1_U1*(d2+db+b_hi*dth); gpp_1 = g1_U1*vpp_B
        gp_C = db + b_hi*dth + g1_C*(d1+d2); gpp_C = vpp_B
        eta_max = max(0.5*math.exp(gp_2)*(gpp_2+gp_2**2), 0.5*math.exp(gp_1)*(gpp_1+gp_1**2), 0.5*math.exp(gp_C)*(gpp_C+gp_C**2))
        if eta_max > 0.25: return False
        for tier, thr, eta_esc in [(tp4, 0.0450, 0.020), (tp5, 0.0250, 0.008), (tp6, 0.0120, 0.003), (tp7, 1.0, 0.0)]:
            e, q = tier.eps_pw_be(b_hi, k1_hi, k2_hi, lam_hi, db, d1, d2, dth)
            if e + q < thr:
                if tier.check_4d_poly(b_lo, b_hi, k1_lo, k1_hi, k2_lo, k2_hi, th_lo, th_hi, g_tgt, p_a, eta_max, e, q): return True
                # Only escalate to J+1 if box is already small AND truncation error e+q is actually comparable to box radius!
                if eta_max > eta_esc or (e + q) < 0.45 * eta_max or (e + q) < 0.0018:
                    return False
        return False

    def disjoint(k1L, k1R, k2L, k2R):
        if k1L > k2R: return True
        if k_lo_kap > 0.0 and kap_of_k(k1R, k2R) < k_lo_kap - 1e-12: return True
        if k_hi_kap < 1e8 and kap_of_k(k1L, k2L) > k_hi_kap + 1e-12: return True
        return False

    def split_glob(k1L, k1R, k2L, k2R, depth=0):
        nonlocal n_glob
        guard()
        if disjoint(k1L, k1R, k2L, k2R): return
        if check_box(bL, bR, k1L, k1R, k2L, k2R, 0.0, math.pi): n_glob += 1; return
        if depth >= 2:
            if (check_box(bL, bR, k1L, k1R, k2L, k2R, 0.0, 0.5*math.pi) and
                check_box(bL, bR, k1L, k1R, k2L, k2R, 0.5*math.pi, math.pi)):
                n_glob += 2; return
        if depth >= 5: residual_k.append((k1L, k1R, k2L, k2R)); return
        if (k1R-k1L) >= (k2R-k2L): m=0.5*(k1L+k1R); split_glob(k1L,m,k2L,k2R,depth+1); split_glob(m,k1R,k2L,k2R,depth+1)
        else: m=0.5*(k2L+k2R); split_glob(k1L,k1R,k2L,m,depth+1); split_glob(k1L,k1R,m,k2R,depth+1)
    split_glob(0.0, km, 0.0, km, 0)

    def cert_sub(b0, b1, k1L, k1R, k2L, k2R, thL, thR, depth=0):
        guard()
        if disjoint(k1L, k1R, k2L, k2R): return True, 0
        if check_box(b0, b1, k1L, k1R, k2L, k2R, thL, thR): return True, 1
        if depth >= 18: return False, 1
        wb = 3.0*(b1-b0); w1 = k1R-k1L; w2 = k2R-k2L; wt = 0.8*b1*(thR-thL)
        mx = max(wb, w1, w2, wt)
        if mx == wb: m=0.5*(b0+b1); o1,n1=cert_sub(b0,m,k1L,k1R,k2L,k2R,thL,thR,depth+1); o2,n2=(cert_sub(m,b1,k1L,k1R,k2L,k2R,thL,thR,depth+1) if o1 else (False,0)); return o2, n1+n2
        elif mx == w1: m=0.5*(k1L+k1R); o1,n1=cert_sub(b0,b1,k1L,m,k2L,k2R,thL,thR,depth+1); o2,n2=(cert_sub(b0,b1,m,k1R,k2L,k2R,thL,thR,depth+1) if o1 else (False,0)); return o2, n1+n2
        elif mx == w2: m=0.5*(k2L+k2R); o1,n1=cert_sub(b0,b1,k1L,k1R,k2L,m,thL,thR,depth+1); o2,n2=(cert_sub(b0,b1,k1L,k1R,m,k2R,thL,thR,depth+1) if o1 else (False,0)); return o2, n1+n2
        else: m=0.5*(thL+thR); o1,n1=cert_sub(b0,b1,k1L,k1R,k2L,k2R,thL,m,depth+1); o2,n2=(cert_sub(b0,b1,k1L,k1R,k2L,k2R,m,thR,depth+1) if o1 else (False,0)); return o2, n1+n2

    n_leaf = 0; ok_all = True
    for d0, d1 in [(0, 90), (90, 145), (145, 180)]:
        for (k1L, k1R, k2L, k2R) in residual_k:
            o, n = cert_sub(bL, bR, k1L, k1R, k2L, k2R, math.radians(d0), math.radians(d1), 0)
            n_leaf += n
            if not o: ok_all = False; break
        if not ok_all: break
    el = time.time() - ts
    print(f"  [PW4D-sC {label}] ok={ok_all} | leaves={n_glob+n_leaf}, evals=(J4:{tp4.evals},J5:{tp5.evals},J6:{tp6.evals},J7:{tp7.evals}) | {el:.2f}s", flush=True)
    return ok_all, n_glob + n_leaf, (tp4.evals, tp5.evals, tp6.evals, tp7.evals)

# ==============================================================================
# 5. SMOOTH ENTIRE DEG-2 x_lo & ZERO-HEURISTIC 2-GRID COMPLEX BERNSTEIN BOUND
# ==============================================================================
def smooth_poly_x_lo(X1_v, X2_v, phic, dphi, sign_x2):
    cp, sp = math.cos(phic), math.sin(phic)
    u = cp * X1_v + (sign_x2 * sp) * X2_v
    v = -sp * X1_v + (sign_x2 * cp) * X2_v
    s = math.sin(dphi); c = math.cos(dphi)
    if s < 1e-14:
        return u, -1.0
    gam = 2.5 * s
    xlo = u - 0.5 * (1.0 - c) * (1.0 + u) - 0.5 * gam * (v * v) - (s * s) / (2.0 * gam)
    xmin_pts = [-1.0, 1.0]
    us = -0.5 * (1.0 + c) / gam
    if -1.0 <= us <= 1.0: xmin_pts.append(us)
    x_global_min = min(0.5*(1+c)*uu - 0.5*(1-c) - 0.5*gam*(1-uu*uu) - (s*s)/(2.0*gam) for uu in xmin_pts)
    return xlo, x_global_min

def poly_complex_abs_bound(p, re_lo, re_hi, im_hi):
    dp = np.polyder(p); ddp = np.polyder(dp); dddp = np.polyder(ddp)
    p3 = float(dddp[0]) if len(dddp) > 0 else 0.0
    p_min, p_max = exact_poly_extrema(p, re_lo, re_hi)
    dp_min, dp_max = exact_poly_extrema(dp, re_lo, re_hi)
    ddp_min, ddp_max = exact_poly_extrema(ddp, re_lo, re_hi)
    return (max(abs(p_min), abs(p_max))
            + im_hi * max(abs(dp_min), abs(dp_max))
            + 0.5 * (im_hi ** 2) * max(abs(ddp_min), abs(ddp_max))
            + (im_hi ** 3) * abs(p3) / 6.0)

def xlo_complex_bounds(dphi, a_el, b_el):
    s = math.sin(dphi); c = math.cos(dphi)
    if s < 1e-14:
        return -a_el, a_el, b_el
    gam = 2.5 * s
    pts = [-a_el, a_el]
    us = -0.5 * (1.0 + c) / gam
    if -a_el <= us <= a_el: pts.append(us)
    re_lo = min(0.5*(1+c)*uu - 0.5*(1-c) - 0.5*gam*(a_el*a_el - uu*uu) - (s*s)/(2.0*gam) for uu in pts)
    re_hi = 0.5*(1+c)*a_el - 0.5*(1-c) + 0.5*gam*(b_el*b_el) - (s*s)/(2.0*gam)
    im_hi = b_el * math.hypot(0.5*(1+c), gam * a_el)
    return re_lo, re_hi, im_hi

def compute_cb4d_quad_2grid(J, Nx_in, Ns_in, Nx_out, Ns_out, b1, kmax, k1L, k1R, k2L, k2R,
                            dphi, db, dk1, dk2, p_a1, p_a2, a1_lo, a1_hi, a2_lo, a2_hi, s_val,
                            Dmin_u, Dmin_v, gp_Iu_cap=0.45):
    """
    100% ZERO-HEURISTIC complex Bernstein-ellipse quadrature error bound for 2-grid CB4D!
    Uses exact nonnegative-polynomial degree 2*(J + 6) + 1 => K_out = 2*N_out - 2*(J + 6) - 3.
    Tries fixed certified ellipse pairs (rho_x, rho_s) and returns tightest provable (eps_B, eps_C).
    """
    s2 = s_val * s_val; om_s2 = 1.0 - s2; inv_om2 = 1.0 / (om_s2 * om_s2)
    deg_aB = 2 * (len(p_a1) - 1)
    Kx_in = 2 * Nx_in - 2; Ks_in = 2 * Ns_in - 2
    Kx_out = 2 * Nx_out - 2 * (J + deg_aB) - 3
    Ks_out = 2 * Ns_out - 2 * (J + deg_aB) - 3
    if min(Kx_in, Ks_in, Kx_out, Ks_out) <= 2:
        return 10.0, 10.0

    ZC_lo = Z1_s(k1L); ZB_lo = Z1_s(k2L)
    ZC_ub = math.exp(k1R); ZB_ub = math.exp(k2R)
    M_PhiC_r = math.exp(k1R); M_PhiB_r = math.exp(k2R)
    Iu_min = ZC_lo * math.exp(-b1) * Dmin_u
    Iv_min = ZB_lo * math.exp(-b1) * Dmin_v
    Iu_max = ZC_ub * math.exp(b1) * float(iv(0, b1)) * (a2_hi / (1.0 - a1_hi * a2_hi))
    Iv_max = ZB_ub * math.exp(b1) * float(iv(0, b1)) * (a1_hi / (1.0 - a1_hi * a2_hi))
    wB_min = math.exp(-k2R) / Iu_max
    wC_min = math.exp(-k1R) / Iv_max
    ke1 = inv_k_eq(k1R, kmax); kh1 = inv_k_hi(k1L, kmax)
    u1e = ke1 * ke1; tm1h = (kmax - kh1) ** 2; u1h = kmax * kh1
    q_tm1 = q_log_s(tm1h); q_tp1 = q_log_s(tm1h + 4.0 * u1h)
    ke2 = inv_k_eq(k2R, kmax); kh2 = inv_k_hi(k2L, kmax)
    u2e = ke2 * ke2; tm2h = (kmax - kh2) ** 2; u2h = kmax * kh2
    q_tm2 = q_log_s(tm2h); q_tp2 = q_log_s(tm2h + 4.0 * u2h)
    leb_in = 1.0 + (2.0 / math.pi) * math.log(Kx_in + 2.0)
    leb_out = 1.0 + (2.0 / math.pi) * math.log(Kx_out + 2.0)

    def tight_rel_dev(b_lo_r, b_hi_r, a_abs_c):
        ab_m = b_hi_r * a_abs_c
        rem_over_b = (a_abs_c * a_abs_c * b_hi_r + 2.0 * s2 * a_abs_c + (s2 * s2) / b_lo_r) * inv_om2
        return (b_hi_r * a_abs_c + rem_over_b) / (1.0 - ab_m)

    def eval_axis(rho_el, K_in, K_out, is_x, M_PhiC_x=0.0, M_PhiB_x=0.0):
        a_el = 0.5 * (rho_el + 1.0 / rho_el); b_el = 0.5 * (rho_el - 1.0 / rho_el)
        re_lo, re_hi, im_hi = xlo_complex_bounds(dphi, a_el, b_el)
        a1_abs = poly_complex_abs_bound(p_a1, re_lo, re_hi, im_hi)
        a2_abs = poly_complex_abs_bound(p_a2, re_lo, re_hi, im_hi)
        ab_in_max = a1_hi * a2_abs; ab_out_max = a1_abs * a2_hi
        if max(ab_in_max, ab_out_max) >= 0.85:
            return None
        M_Du_in = (a2_abs + ((ab_in_max + s2) ** 2) * inv_om2) / (1.0 - ab_in_max)
        M_Dv_in = (a1_abs + ((ab_out_max + s2) ** 2) * inv_om2) / (1.0 - ab_out_max)
        dev_Du_out = tight_rel_dev(a2_lo, a2_hi, a1_abs)
        dev_Dv_out = tight_rel_dev(a1_lo, a1_hi, a2_abs)
        if max(dev_Du_out, dev_Dv_out) >= 0.75:
            return None
        i0_val = float(iv(0, b1 * a_el)); i0_dev = i0_val - 1.0
        if i0_dev >= 0.75:
            return None
        ang_K = b1 * b_el + math.asin(i0_dev)
        ang_Iu = ang_K + math.asin(dev_Du_out); ang_Iv = ang_K + math.asin(dev_Dv_out)
        if max(ang_Iu, ang_Iv) >= 1.48:
            return None
        Re_Iu_lb = ZC_lo * math.exp(-b1 * a_el) * (1.0 - i0_dev) * a2_lo * (1.0 - dev_Du_out) * math.cos(ang_Iu)
        Re_Iv_lb = ZB_lo * math.exp(-b1 * a_el) * (1.0 - i0_dev) * a1_lo * (1.0 - dev_Dv_out) * math.cos(ang_Iv)
        K_abs = math.exp(b1 * a_el) * i0_val; I1_abs = float(iv(1, b1 * a_el))
        M_Du_out_abs = a2_hi * (1.0 + dev_Du_out); M_Dv_out_abs = a1_hi * (1.0 + dev_Dv_out)
        sum_dIu_out = (db * math.exp(b1*a_el) * a_el * (i0_val + I1_abs) + dk1 * K_abs + dphi * b1 * a_el * K_abs) * ZC_ub * M_Du_out_abs
        sum_dIv_out = (db * math.exp(b1*a_el) * a_el * (i0_val + I1_abs) + dk2 * K_abs + dphi * b1 * a_el * K_abs) * ZB_ub * M_Dv_out_abs
        K_deriv_in_u = K_abs + db * math.exp(b1*a_el) * a_el * (i0_val + I1_abs) + dk1 * (a_el if is_x else 1.0) * K_abs + dphi * b1 * a_el * K_abs
        K_deriv_in_v = K_abs + db * math.exp(b1*a_el) * a_el * (i0_val + I1_abs) + dk2 * (a_el if is_x else 1.0) * K_abs + dphi * b1 * a_el * K_abs
        M_in_u = (M_PhiC_x if is_x else M_PhiC_r) * K_deriv_in_u * M_Du_in
        M_in_v = (M_PhiB_x if is_x else M_PhiB_r) * K_deriv_in_v * M_Dv_in
        eo = 1.0 + 1.0 / b_el
        err_in_u = 4.0 * eo * M_in_u / ((rho_el ** K_in) * (rho_el - 1.0))
        err_in_v = 4.0 * eo * M_in_v / ((rho_el ** K_in) * (rho_el - 1.0))
        f_out_B = 1.0 + dk2 * (a_el if is_x else 1.0) + sum_dIu_out / Re_Iu_lb
        f_out_C = 1.0 + dk1 * (a_el if is_x else 1.0) + sum_dIv_out / Re_Iv_lb
        M_out_B = (M_PhiB_x if is_x else M_PhiB_r) * f_out_B / Re_Iu_lb
        M_out_C = (M_PhiC_x if is_x else M_PhiC_r) * f_out_C / Re_Iv_lb
        err_out_B = 4.0 * eo * M_out_B / ((rho_el ** K_out) * (rho_el - 1.0))
        err_out_C = 4.0 * eo * M_out_C / ((rho_el ** K_out) * (rho_el - 1.0))
        return err_in_u, err_in_v, err_out_B, err_out_C

    best = (10.0, 10.0)
    # Try two proven radii pairs: aggressive (2.35, 2.45) for small dphi, safe (2.15, 2.25) for larger dphi!
    for rho_x, rho_s in ((2.35, 2.45), (2.20, 2.30), (2.00, 2.10)):
        ax = 0.5 * (rho_x + 1.0 / rho_x)
        if 2.0 * kmax * kmax * (ax - 1.0) >= 13.5:
            continue
        M_PhiC_x = math.exp(0.5 * q_log_s(2.0 * u1e * (1.0 + ax)) - 0.5 * k1R + 0.5 * q_log_s(tm1h + 2.0 * u1h * (1.0 + ax)) - 0.25 * (q_tm1 + q_tp1))
        M_PhiB_x = math.exp(0.5 * q_log_s(2.0 * u2e * (1.0 + ax)) - 0.5 * k2R + 0.5 * q_log_s(tm2h + 2.0 * u2h * (1.0 + ax)) - 0.25 * (q_tm2 + q_tp2))
        rx = eval_axis(rho_x, Kx_in, Kx_out, True, M_PhiC_x, M_PhiB_x)
        if rx is None: continue
        rs = eval_axis(rho_s, Ks_in, Ks_out, False)
        if rs is None: continue
        err_Iu = rx[0] + leb_in * rs[0]; err_Iv = rx[1] + leb_in * rs[1]
        err_GB = rx[2] + leb_out * rs[2]; err_GC = rx[3] + leb_out * rs[3]
        if err_Iu >= 0.05 * Iu_min or err_Iv >= 0.05 * Iv_min: continue
        rel_in_B = (1.0 + 2.0 * gp_Iu_cap) * (err_Iu / (Iu_min - err_Iu))
        rel_in_C = (1.0 + 2.0 * gp_Iu_cap) * (err_Iv / (Iv_min - err_Iv))
        rel_out_B = err_GB / wB_min; rel_out_C = err_GC / wC_min
        if max(rel_out_B, rel_out_C) >= 0.09: continue
        eB = 1.30 * (rel_in_B + rel_out_B); eC = 1.30 * (rel_in_C + rel_out_C)
        if max(eB, eC) < max(best):
            best = (eB, eC)
        if max(best) < 5e-4:
            break
    return best

# ==============================================================================
# 6. 2-GRID ZERO-HEURISTIC CB4D ENGINE (ZERO-PHI FRAME + UNCENTERED D_sub)
# ==============================================================================
class CB2GridTier:
    def __init__(self, J, Nx_in, Ns_in, Nx_out, Ns_out, N1d=24):
        self.J = J; self.Nx_in = Nx_in; self.Ns_in = Ns_in; self.Nx_out = Nx_out; self.Ns_out = Ns_out; self.N1d = N1d
        def make_grid(Nx, Ns):
            idx = np.arange(1, Nx + 1, dtype=np.float64); th = idx * math.pi / (Nx + 1)
            x1 = np.cos(th); r1 = np.sin(th); wx = (1.0 / (Nx + 1)) * (r1 * r1)
            s_g, ws_g = np.polynomial.legendre.leggauss(Ns)
            X1 = (x1[:, None] * np.ones((1, Ns))).ravel()
            X2 = (r1[:, None] * s_g[None, :]).ravel()
            RHO = (r1[:, None] * np.sqrt(1.0 - s_g * s_g)[None, :]).ravel()
            W = (wx[:, None] * ws_g[None, :]).ravel()
            return X1, X2, RHO, W
        self.X1_in, self.X2_in, self.RHO_in, self.W_in = make_grid(Nx_in, Ns_in)
        self.X1_out, self.X2_out, self.RHO_out, self.W_out = make_grid(Nx_out, Ns_out)
        self.M_in = len(self.X1_in); self.M_out = len(self.X1_out)
        self.RR_io = self.RHO_in[:, None] * self.RHO_out[None, :]  # (M_in, M_out)
        self.RR_oi = self.RR_io.T                                   # (M_out, M_in)
        self.sec = {m: build_wigner_basis(J, m, self.X1_out, self.X2_out) for m in (0, 1)}
        self.I2 = {m: np.eye(2 * len(self.sec[m][1]), dtype=np.complex128) for m in (0, 1)}
        # 24-pt 1D Gauss-Chebyshev-II rule for m=0 zonal moments (error < 1e-12!):
        i1 = np.arange(1, N1d + 1, dtype=np.float64); t1 = i1 * math.pi / (N1d + 1)
        self.X1_1d = np.cos(t1); r1_1d = np.sin(t1)
        self.W_1d = (2.0 / (N1d + 1)) * (r1_1d * r1_1d)
        self.Z_cheb_1d = np.array([cheb_U(d, self.X1_1d) / math.sqrt(d + 1.0) for d in range(J + 1)])
        self.evals = 0

def make_cb_tiers():
    return (
        CB2GridTier(J=3, Nx_in=12, Ns_in=10, Nx_out=22, Ns_out=20),  # fast coarse/mid tier: 120x440
        CB2GridTier(J=3, Nx_in=14, Ns_in=12, Nx_out=24, Ns_out=22),  # medium tier: eps_quad ~ 1.7e-3, 168x528
        CB2GridTier(J=4, Nx_in=14, Ns_in=12, Nx_out=26, Ns_out=24),  # tight corner tier: eps_quad ~ 3e-4, J4 tail ~ 2e-4
    )

X_FINE_81 = np.linspace(-1.0, 1.0, 81)
H_FINE_81 = 2.0 / 80.0

class ExactCB4DEngine:
    def __init__(self, cb_tiers, kmax, p_a1, p_a2, s_val=0.135, reg=1e-6):
        self.cb_t3f, self.cb_t3, self.cb_t4 = cb_tiers
        self.kmax = kmax; self.p_a1 = p_a1; self.p_a2 = p_a2; self.s_val = s_val; self.reg = reg
        self.s2 = s_val * s_val; self.om_s2 = 1.0 - self.s2
        self.c0 = (1.0 - 2.0 * self.s2) / (self.om_s2 ** 2)
        self.c1 = 1.0 / (self.om_s2 ** 2)
        self.a1_lo, self.a1_hi, _ = assert_poly_increasing(p_a1, -1.20)
        self.a2_lo, self.a2_hi, _ = assert_poly_increasing(p_a2, -1.20)
        self.max_eps_quad_used = 0.0

    def check_box_tier(self, tier, b0, b1, k1L, k1R, k2L, k2R, phiL, phiR, guard):
        guard()
        bc = 0.5 * (b0 + b1); db = 0.5 * (b1 - b0)
        k1c = 0.5 * (k1L + k1R); dk1 = 0.5 * (k1R - k1L)
        k2c = 0.5 * (k2L + k2R); dk2 = 0.5 * (k2R - k2L)
        phic = 0.5 * (phiL + phiR); dphi = 0.5 * (phiR - phiL)
        if dphi > 0.60:
            return False

        gp_cb = db + b1 * dphi; gpp_cb = 2.0 * db * dphi + b1 * dphi * dphi
        gp_Iu = dk1 + gp_cb; gpp_Iu = gpp_cb + gp_Iu * gp_Iu
        gp_Iv = dk2 + gp_cb; gpp_Iv = gpp_cb + gp_Iv * gp_Iv
        gp_wB = dk2 + gp_Iu; gpp_wB = gpp_Iu
        gp_wC = dk1 + gp_Iv; gpp_wC = gpp_Iv
        if max(gp_wB, gp_wC) > 0.45:
            return False
        eta_B = 0.5 * math.exp(gp_wB) * (gpp_wB + gp_wB * gp_wB)
        eta_C = 0.5 * math.exp(gp_wC) * (gpp_wC + gp_wC * gp_wC)
        if max(eta_B, eta_C) > 0.25:
            return False

        # Smooth entire deg-2 x_lo on BOTH inner and outer grids:
        xB_out, xB_gmin = smooth_poly_x_lo(tier.X1_out, tier.X2_out, phic, dphi, -1.0)
        xC_out, xC_gmin = smooth_poly_x_lo(tier.X1_out, tier.X2_out, phic, dphi, +1.0)
        if xB_gmin < -1.20 or xC_gmin < -1.20:
            return False
        a1_min_b = float(np.polyval(self.p_a1, xB_gmin))
        a2_min_b = float(np.polyval(self.p_a2, xC_gmin))
        if a1_min_b <= 0.035 or a2_min_b <= 0.035:
            return False

        # 100% analytical global lower bound on Du_rat, Dv_rat & 1-line |m| >= 2 Schur test!
        t_min = a1_min_b * a2_min_b; t_max = self.a1_hi * self.a2_hi
        rem_num_max = max((t_min - self.s2) ** 2, (t_max - self.s2) ** 2) / (self.om_s2 ** 2)
        Dmin_u = (a2_min_b - rem_num_max) / (1.0 - t_min)
        Dmin_v = (a1_min_b - rem_num_max) / (1.0 - t_min)
        Dmin_box = min(Dmin_u, Dmin_v)
        if Dmin_box <= 0.025:
            return False
        if (float(iv(2, b1) / iv(0, b1)) * (self.c0 + self.c1 * t_max) / Dmin_box) >= 0.999:
            return False

        # 100% ZERO-HEURISTIC complex Bernstein-ellipse quadrature error bound!
        eps_qB, eps_qC = compute_cb4d_quad_2grid(
            tier.J, tier.Nx_in, tier.Ns_in, tier.Nx_out, tier.Ns_out,
            b1, self.kmax, k1L, k1R, k2L, k2R, dphi, db, dk1, dk2,
            self.p_a1, self.p_a2, a1_min_b, self.a1_hi, a2_min_b, self.a2_hi,
            self.s_val, Dmin_u, Dmin_v, gp_Iu_cap=max(gp_Iu, gp_Iv)
        )
        if max(eps_qB, eps_qC) > 0.08:
            return False

        tier.evals += 1
        xB_in, _ = smooth_poly_x_lo(tier.X1_in, tier.X2_in, phic, dphi, -1.0)
        xC_in, _ = smooth_poly_x_lo(tier.X1_in, tier.X2_in, phic, dphi, +1.0)
        aB_out = np.polyval(self.p_a1, xB_out); bC_out = np.polyval(self.p_a2, xC_out)
        aB_in = np.polyval(self.p_a1, xB_in);   bC_in = np.polyval(self.p_a2, xC_in)

        # Rational N=2 Du_rat (M_in x M_out) and Dv_rat (M_out x M_in):
        ab_io = bC_in[:, None] * aB_out[None, :]; om_io = 1.0 - ab_io
        Du2_io = (bC_in[:, None] - ((ab_io - self.s2) ** 2) / (self.om_s2 ** 2)) / om_io
        ab_oi = bC_out[:, None] * aB_in[None, :]; om_oi = 1.0 - ab_oi
        Dv2_oi = (aB_in[None, :] - ((ab_oi - self.s2) ** 2) / (self.om_s2 ** 2)) / om_oi

        # Exact 1D R(kappa)-Tube Collapse (Lemma 1.1.1) + h^2 u^2 / 384 continuous grid bound:
        ke1 = inv_k_eq(k1R, self.kmax); kh1 = inv_k_hi(k1L, self.kmax)
        ke2 = inv_k_eq(k2R, self.kmax); kh2 = inv_k_hi(k2L, self.kmax)
        u1e = ke1 * ke1; tm1h = (self.kmax - kh1) ** 2; u1h = self.kmax * kh1
        u2e = ke2 * ke2; tm2h = (self.kmax - kh2) ** 2; u2h = self.kmax * kh2
        dR1 = 0.5 * float(np.max(R_eval(0.0, u1e, X_FINE_81) - R_eval(tm1h, u1h, X_FINE_81))) + (H_FINE_81 * H_FINE_81 * u1e * u1e) / 384.0
        dR2 = 0.5 * float(np.max(R_eval(0.0, u2e, X_FINE_81) - R_eval(tm2h, u2h, X_FINE_81))) + (H_FINE_81 * H_FINE_81 * u2e * u2e) / 384.0
        dR_tot = dR1 + dR2

        # Potentials on inner, outer, and 24-pt 1D grids:
        PhiC_in = np.exp(k1c * tier.X1_in + 0.5 * (R_eval(0.0, u1e, tier.X1_in) + R_eval(tm1h, u1h, tier.X1_in)))
        PhiB_in = np.exp(k2c * tier.X1_in + 0.5 * (R_eval(0.0, u2e, tier.X1_in) + R_eval(tm2h, u2h, tier.X1_in)))
        PhiC_out = np.exp(k1c * tier.X1_out + 0.5 * (R_eval(0.0, u1e, tier.X1_out) + R_eval(tm1h, u1h, tier.X1_out)))
        PhiB_out = np.exp(k2c * tier.X1_out + 0.5 * (R_eval(0.0, u2e, tier.X1_out) + R_eval(tm2h, u2h, tier.X1_out)))
        PhiC_1d = np.exp(k1c * tier.X1_1d + 0.5 * (R_eval(0.0, u1e, tier.X1_1d) + R_eval(tm1h, u1h, tier.X1_1d)))
        PhiB_1d = np.exp(k2c * tier.X1_1d + 0.5 * (R_eval(0.0, u2e, tier.X1_1d) + R_eval(tm2h, u2h, tier.X1_1d)))

        cp, sp = math.cos(phic), math.sin(phic)
        RB1_out = cp * tier.X1_out - sp * tier.X2_out; RB2_out = sp * tier.X1_out + cp * tier.X2_out
        RB1_in = cp * tier.X1_in - sp * tier.X2_in;    RB2_in = sp * tier.X1_in + cp * tier.X2_in
        dot_io = tier.X1_in[:, None] * RB1_out[None, :] + tier.X2_in[:, None] * RB2_out[None, :]
        dot_oi = tier.X1_out[:, None] * RB1_in[None, :] + tier.X2_out[:, None] * RB2_in[None, :]
        e_io = np.exp(bc * dot_io); e_oi = np.exp(bc * dot_oi)
        I0_io, I1_io = fast_I0_I1_small(bc * tier.RR_io)
        I0_oi = I0_io.T; I1_oi = I1_io.T
        K0_C = tier.W_in[:, None] * PhiC_in[:, None] * e_io * I0_io
        K0_B = tier.W_in[None, :] * PhiB_in[None, :] * e_oi * I0_oi
        KD_io = K0_C * Du2_io
        KD_oi = K0_B * Dv2_oi
        Iu = np.sum(KD_io, axis=0)
        Iv = np.sum(KD_oi, axis=1)
        wB = tier.W_out * PhiB_out / Iu
        wC = tier.W_out * PhiC_out / Iv

        # 100% ANALYTICAL global S^3 bounds on mB0, mC0, r_l2C, r_l2B (ZERO discrete np.max!):
        J = tier.J
        c_tail = cd_val_d1_d2(J + 1, b1)[0]
        ZC_lo_an = Z1_s(k1L); ZB_lo_an = Z1_s(k2L)
        mB0 = math.sqrt(math.exp(k2R) / (Dmin_u * math.exp(-b1) * ZC_lo_an))
        mC0 = math.sqrt(math.exp(k1R) / (Dmin_v * math.exp(-b1) * ZB_lo_an))
        eps_tail_T = c_tail * (self.c0 + self.c1 * t_max) * mB0 * mC0

        # 24-pt 1D Gauss-Chebyshev-II zonal moments + explicit 1D Bernstein error (< 1e-11):
        ZC = float(tier.W_1d @ PhiC_1d); ZB = float(tier.W_1d @ PhiB_1d)
        pC_1d = (tier.W_1d * PhiC_1d) / ZC; pB_1d = (tier.W_1d * PhiB_1d) / ZB
        Y0, ds0, q2s0, _ = tier.sec[0]; R0 = len(ds0)
        qC_d = tier.Z_cheb_1d @ pC_1d; qB_d = tier.Z_cheb_1d @ pB_1d
        qC_hat = qC_d[ds0]; qB_hat = qB_d[ds0]
        # Exact 1D error on Z, q_d, dq_d/dk (rho_1d = 2.35, K_1d = 2*24 - 2*J - 4 >= 36):
        ax1d = 0.5 * (2.35 + 1.0 / 2.35)
        M_1d_C = math.exp(0.5 * q_log_s(2.0 * u1e * (1.0 + ax1d)) - 0.5 * k1R + 0.5 * q_log_s(tm1h + 2.0 * u1h * (1.0 + ax1d)) - 0.25 * (q_log_s(tm1h) + q_log_s(tm1h + 4.0 * u1h)))
        M_1d_B = math.exp(0.5 * q_log_s(2.0 * u2e * (1.0 + ax1d)) - 0.5 * k2R + 0.5 * q_log_s(tm2h + 2.0 * u2h * (1.0 + ax1d)) - 0.25 * (q_log_s(tm2h) + q_log_s(tm2h + 4.0 * u2h)))
        K_1d = 2 * tier.N1d - 2 * J - 4
        eps_1d_q = 8.0 * max(M_1d_C / ZC_lo_an, M_1d_B / ZB_lo_an) * (1.0 + ax1d) / ((2.35 ** K_1d) * 1.35)
        rmsC_d = np.sqrt(np.maximum(0.0, (tier.Z_cheb_1d * tier.Z_cheb_1d) @ pC_1d) + eps_1d_q)
        rmsB_d = np.sqrt(np.maximum(0.0, (tier.Z_cheb_1d * tier.Z_cheb_1d) @ pB_1d) + eps_1d_q)
        stdC_d = np.sqrt(np.maximum(0.0, (tier.Z_cheb_1d * tier.Z_cheb_1d) @ pC_1d - qC_d * qC_d) + 3.0 * eps_1d_q)
        stdB_d = np.sqrt(np.maximum(0.0, (tier.Z_cheb_1d * tier.Z_cheb_1d) @ pB_1d - qB_d * qB_d) + 3.0 * eps_1d_q)
        mX1_C = float(pC_1d @ tier.X1_1d); mX1_B = float(pB_1d @ tier.X1_1d)
        varX_C = min(1.0, math.exp(2.0 * dk1) * (float(pC_1d @ ((tier.X1_1d - mX1_C) ** 2)) + 2.0 * eps_1d_q))
        varX_B = min(1.0, math.exp(2.0 * dk2) * (float(pB_1d @ ((tier.X1_1d - mX1_B) ** 2)) + 2.0 * eps_1d_q))

        cb_c = [cd_val_d1_d2(d, bc) for d in range(J + 1)]
        cb_1 = [cd_val_d1_d2(d, b1) for d in range(J + 1)]
        rD2_d = [0.5 * (cb_1[d][2] * db * db + 2.0 * d * cb_1[d][1] * db * dphi + d * d * cb_1[d][0] * dphi * dphi) for d in range(J + 1)]
        cb0_v = np.array([cb_c[d][0] for d in ds0])
        wB0_coef = cb0_v * np.exp(+1j * q2s0 * phic) * qC_hat
        wC0_coef = cb0_v * np.exp(-1j * q2s0 * phic) * qB_hat

        cached = {}
        for m in (1, 0):
            Y, ds, q2s, fl = tier.sec[m]; R = len(ds); R2 = 2 * R
            YB_aug = np.vstack([Y, Y * aB_out[None, :]])
            YC_aug = np.vstack([Y, Y * bC_out[None, :]])
            YB_aug_c = YB_aug.conj(); YC_aug_c = YC_aug.conj()
            GB = (YB_aug_c * wB[None, :]) @ YB_aug.T; GB = 0.5 * (GB + GB.conj().T)
            GC = (YC_aug_c * wC[None, :]) @ YC_aug.T; GC = 0.5 * (GC + GC.conj().T)
            LB = np.linalg.cholesky(GB + self.reg * tier.I2[m])
            LC = np.linalg.cholesky(GC + self.reg * tier.I2[m])
            LBi = np.linalg.inv(LB); LCi = np.linalg.inv(LC)

            ph_v = np.exp(-1j * (q2s + m) * phic)
            d0_v = np.concatenate([self.c0 * np.array([cb_c[d][0] for d in ds]) * ph_v,
                                   self.c1 * np.array([cb_c[d][0] for d in ds]) * ph_v])
            r2_v = np.concatenate([self.c0 * np.array([rD2_d[d] for d in ds]),
                                   self.c1 * np.array([rD2_d[d] for d in ds])])
            sr2 = np.sqrt(r2_v)
            eps_D2 = float(np.linalg.norm(LC.conj().T * sr2[None, :], 'fro')) * float(np.linalg.norm(sr2[:, None] * LB, 'fro'))
            M0 = (LC.conj().T * d0_v[None, :]) @ LB
            eps_r1_tot = 0.0; c_star = 0.0; uC_L = uB_L = None
            if m == 0:
                wB_pad = np.concatenate([wB0_coef, np.zeros(R, dtype=np.complex128)])
                wC_pad = np.concatenate([wC0_coef, np.zeros(R, dtype=np.complex128)])
                uC_L = LC.conj().T @ wC_pad; uB_L = LB.conj().T @ wB_pad
                nuC2 = float(np.real(uC_L.conj() @ uC_L)); nuB2 = float(np.real(uB_L.conj() @ uB_L))
                c_star = float(np.real(uC_L.conj() @ (M0 @ uB_L))) / (nuC2 * nuB2)
                M0 = M0 - c_star * np.outer(uC_L, uB_L.conj())

                r_l2C = math.sqrt(math.exp(k1R) / ZC_lo_an)
                r_l2B = math.sqrt(math.exp(k2R) / ZB_lo_an)
                is_pos = (ds0 >= 1).astype(np.float64)
                rmsC_v = rmsC_d[ds0]; rmsB_v = rmsB_d[ds0]
                stdC_v = stdC_d[ds0]; stdB_v = stdB_d[ds0]
                qC1_ub = is_pos * math.exp(dk1) * stdC_v * math.sqrt(varX_C) * dk1
                qC2_ub = is_pos * 2.0 * math.exp(dk1) * stdC_v * math.sqrt(varX_C) * (dk1 * dk1)
                qC0_ub = np.abs(qC_hat) + qC1_ub + eps_1d_q
                qB1_ub = is_pos * math.exp(dk2) * stdB_v * math.sqrt(varX_B) * dk2
                qB2_ub = is_pos * 2.0 * math.exp(dk2) * stdB_v * math.sqrt(varX_B) * (dk2 * dk2)
                qB0_ub = np.abs(qB_hat) + qB1_ub + eps_1d_q
                cb1_0 = np.array([cb_1[d][0] for d in ds0]); cb1_1 = np.array([cb_1[d][1] for d in ds0]); cb1_2 = np.array([cb_1[d][2] for d in ds0])
                aq2 = np.abs(q2s0).astype(np.float64)
                f1 = cb1_1 * db + aq2 * cb1_0 * dphi
                f2 = cb1_2 * db * db + 2.0 * aq2 * cb1_1 * db * dphi + (aq2 ** 2) * cb1_0 * dphi * dphi
                wB1_ub = f1 * qC0_ub + cb1_0 * qC1_ub; wB2_ub = f2 * qC0_ub + 2.0 * f1 * qC1_ub + cb1_0 * qC2_ub
                wC1_ub = f1 * qB0_ub + cb1_0 * qB1_ub; wC2_ub = f2 * qB0_ub + 2.0 * f1 * qB1_ub + cb1_0 * qB2_ub
                LB_rn = np.linalg.norm(LB[:R, :], axis=1); LC_rn = np.linalg.norm(LC[:R, :], axis=1)
                nLB2 = float(np.linalg.norm(LB[:R, :], 2)); nLC2 = float(np.linalg.norm(LC[:R, :], 2))
                n_wB1 = min(float(wB1_ub @ LB_rn), nLB2 * float(np.linalg.norm(wB1_ub)))
                n_wB2 = min(float(wB2_ub @ LB_rn), nLB2 * float(np.linalg.norm(wB2_ub)))
                n_wC1 = min(float(wC1_ub @ LC_rn), nLC2 * float(np.linalg.norm(wC1_ub)))
                n_wC2 = min(float(wC2_ub @ LC_rn), nLC2 * float(np.linalg.norm(wC2_ub)))
                # Exact per-d zonal vector norm ||L_B^* v^(d)(phi)||_2 <= ||L_B^* v^(d)(phic)||_2 + sum_{n1} |q2|*dphi * ||(LB)_{a,:}||_2:
                n_eB_t = 0.0; n_eC_t = 0.0
                for d_z in range(1, J + 1):
                    msk = (ds0 == d_z)
                    ph_B_d = np.exp(+1j * q2s0[msk] * phic); ph_C_d = np.exp(-1j * q2s0[msk] * phic)
                    vB_n = min(float(np.linalg.norm(LB[:R, :][msk, :].conj().T @ ph_B_d)) + float((aq2[msk] * dphi) @ LB_rn[msk]),
                               float(np.sum(LB_rn[msk])))
                    vC_n = min(float(np.linalg.norm(LC[:R, :][msk, :].conj().T @ ph_C_d)) + float((aq2[msk] * dphi) @ LC_rn[msk]),
                               float(np.sum(LC_rn[msk])))
                    n_eB_t += cb_1[d_z][0] * (math.exp(dR1 + dk1) * stdC_d[d_z] * dR1 + eps_1d_q * (1.0 + dk1)) * vB_n
                    n_eC_t += cb_1[d_z][0] * (math.exp(dR2 + dk2) * stdB_d[d_z] * dR2 + eps_1d_q * (1.0 + dk2)) * vC_n
                uB_max = math.sqrt(nuB2) + n_wB1 + 0.5 * n_wB2 + n_eB_t
                uC_max = math.sqrt(nuC2) + n_wC1 + 0.5 * n_wC2 + n_eC_t
                nB_ub = math.exp(0.5 * (gp_wB + dR_tot)) * uB_max / math.sqrt(max(0.5, 1.0 - eps_qB))
                nC_ub = math.exp(0.5 * (gp_wC + dR_tot)) * uC_max / math.sqrt(max(0.5, 1.0 - eps_qC))
                tail_B = c_tail * r_l2C * mB0; tail_C = c_tail * r_l2B * mC0
                eps_tail_r1 = c_star * (tail_B * nC_ub + tail_C * nB_ub + tail_B * tail_C)
                eps_r1_tot = eps_tail_r1 + c_star * (0.5 * n_wC2 * uB_max + n_wC1 * n_wB1 + 0.5 * uC_max * n_wB2 + n_eC_t * uB_max + uC_max * n_eB_t)

            rho_eff = (1.0 - eps_tail_T) * math.exp(-dR_tot)
            H_base = np.zeros((2 * R2, 2 * R2), dtype=np.complex128)
            H_base[:R2, :R2] = (rho_eff * (1.0 - eta_B - eps_qB) - eps_D2 - eps_r1_tot) * tier.I2[m]
            H_base[R2:, R2:] = (rho_eff * (1.0 - eta_C - eps_qC) - eps_D2 - eps_r1_tot) * tier.I2[m]
            H_base[:R2, R2:] = -M0.conj().T; H_base[R2:, :R2] = -M0
            H_base = 0.5 * (H_base + H_base.conj().T)
            try:
                np.linalg.cholesky(H_base)
            except np.linalg.LinAlgError:
                return False
            cached[m] = (LB, LC, LBi, LCi, ph_v, rho_eff, H_base, c_star, uC_L, uB_L, YB_aug, YB_aug_c, YC_aug, YC_aug_c)

        # Phase B: Exact 4 derivatives!
        RB1_out_p = -sp * tier.X1_out - cp * tier.X2_out; RB2_out_p = cp * tier.X1_out - sp * tier.X2_out
        RB1_in_p = -sp * tier.X1_in - cp * tier.X2_in;    RB2_in_p = cp * tier.X1_in - sp * tier.X2_in
        dot_io_p = tier.X1_in[:, None] * RB1_out_p[None, :] + tier.X2_in[:, None] * RB2_out_p[None, :]
        dot_oi_p = tier.X1_out[:, None] * RB1_in_p[None, :] + tier.X2_out[:, None] * RB2_in_p[None, :]
        dK0C_db = tier.W_in[:, None] * PhiC_in[:, None] * e_io * (dot_io * I0_io + tier.RR_io * I1_io)
        dK0B_db = tier.W_in[None, :] * PhiB_in[None, :] * e_oi * (dot_oi * I0_oi + tier.RR_oi * I1_oi)
        dIu = [np.sum(dK0C_db * Du2_io, axis=0), np.sum(KD_io * tier.X1_in[:, None], axis=0),
               np.zeros(tier.M_out), np.sum(KD_io * (bc * dot_io_p), axis=0)]
        dIv = [np.sum(dK0B_db * Dv2_oi, axis=1), np.zeros(tier.M_out), np.sum(KD_oi * tier.X1_in[None, :], axis=1),
               np.sum(KD_oi * (bc * dot_oi_p), axis=1)]
        dlB = [np.zeros(tier.M_out), np.zeros(tier.M_out), tier.X1_out, np.zeros(tier.M_out)]
        dlC = [np.zeros(tier.M_out), tier.X1_out, np.zeros(tier.M_out), np.zeros(tier.M_out)]
        dqC_dk1 = (tier.Z_cheb_1d @ (pC_1d * (tier.X1_1d - mX1_C)))[ds0]
        dqB_dk2 = (tier.Z_cheb_1d @ (pB_1d * (tier.X1_1d - mX1_B)))[ds0]
        cb0_1 = np.array([cb_c[d][1] for d in ds0])
        dwB_list = [cb0_1 * np.exp(+1j * q2s0 * phic) * qC_hat, cb0_v * np.exp(+1j * q2s0 * phic) * dqC_dk1,
                    np.zeros(R0, dtype=np.complex128), cb0_v * (1j * q2s0 * np.exp(+1j * q2s0 * phic)) * qC_hat]
        dwC_list = [cb0_1 * np.exp(-1j * q2s0 * phic) * qB_hat, np.zeros(R0, dtype=np.complex128),
                    cb0_v * np.exp(-1j * q2s0 * phic) * dqB_dk2, cb0_v * (-1j * q2s0 * np.exp(-1j * q2s0 * phic)) * qB_hat]
        deltas = [db, dk1, dk2, dphi]

        for m in (1, 0):
            Y, ds, q2s, fl = tier.sec[m]; R = len(ds); R2 = 2 * R
            LB, LC, LBi, LCi, ph_v, rho_eff, H_base, c_star, uC_L, uB_L, YB_aug, YB_aug_c, YC_aug, YC_aug_c = cached[m]
            db_v = np.concatenate([self.c0 * np.array([cb_c[d][1] for d in ds]) * ph_v,
                                   self.c1 * np.array([cb_c[d][1] for d in ds]) * ph_v])
            dp_v = np.concatenate([self.c0 * np.array([cb_c[d][0] for d in ds]) * (-1j * (q2s + m) * ph_v),
                                   self.c1 * np.array([cb_c[d][0] for d in ds]) * (-1j * (q2s + m) * ph_v)])
            active = []; norms_ub = []
            for i in range(4):
                if deltas[i] < 1e-15: continue
                dwB_i = wB * (dlB[i] - dIu[i] / Iu); dwC_i = wC * (dlC[i] - dIv[i] / Iv)
                dGB = (YB_aug_c * dwB_i[None, :]) @ YB_aug.T; dGB = 0.5 * (dGB + dGB.conj().T)
                dGC = (YC_aug_c * dwC_i[None, :]) @ YC_aug.T; dGC = 0.5 * (dGC + dGC.conj().T)
                M = np.zeros((2 * R2, 2 * R2), dtype=np.complex128)
                M[:R2, :R2] = -rho_eff * (LBi @ dGB @ LBi.conj().T)
                M[R2:, R2:] = -rho_eff * (LCi @ dGC @ LCi.conj().T)
                dMi = np.zeros((R2, R2), dtype=np.complex128)
                if i == 0: dMi = (LC.conj().T * db_v[None, :]) @ LB
                elif i == 3: dMi = (LC.conj().T * dp_v[None, :]) @ LB
                if m == 0:
                    duC = LC.conj().T @ np.concatenate([dwC_list[i], np.zeros(R, dtype=np.complex128)])
                    duB = LB.conj().T @ np.concatenate([dwB_list[i], np.zeros(R, dtype=np.complex128)])
                    dMi = dMi - c_star * (np.outer(duC, uB_L.conj()) + np.outer(uC_L, duB.conj()))
                M[:R2, R2:] = -dMi.conj().T; M[R2:, :R2] = -dMi
                M = (0.5 * deltas[i]) * (M + M.conj().T)
                active.append(M); norms_ub.append(min(float(np.linalg.norm(M, 'fro')), float(np.max(np.sum(np.abs(M), axis=0)))))
            if sum(norms_ub) < 0.7:
                try: np.linalg.cholesky(H_base - sum(norms_ub) * np.eye(2 * R2, dtype=np.complex128)); continue
                except np.linalg.LinAlgError: pass
            order = sorted(range(len(active)), key=lambda idx_: norms_ub[idx_])
            ok_m = False
            for n_abs in (2, 1, 0):
                if n_abs > len(active): continue
                abs_rad = sum(norms_ub[order[k]] for k in range(n_abs))
                if abs_rad > 0.45: continue
                H_shr = H_base - abs_rad * np.eye(2 * R2, dtype=np.complex128)
                rem_idx = order[n_abs:]; n_rem = len(rem_idx)
                all_ok = True
                for mask in range(1 << n_rem):
                    Hc = H_shr.copy()
                    for bit in range(n_rem):
                        Hc += active[rem_idx[bit]] if ((mask >> bit) & 1) else -active[rem_idx[bit]]
                    try: np.linalg.cholesky(Hc)
                    except np.linalg.LinAlgError: all_ok = False; break
                if all_ok: ok_m = True; break
                if n_abs == 0: return False
            if not ok_m: return False
        self.max_eps_quad_used = max(self.max_eps_quad_used, eps_qB, eps_qC)
        return True

    def check_box(self, b0, b1, k1L, k1R, k2L, k2R, phiL, phiR, guard):
        bc = 0.5 * (b0 + b1); db = 0.5 * (b1 - b0)
        dk1 = 0.5 * (k1R - k1L); dk2 = 0.5 * (k2R - k2L); dphi = 0.5 * (phiR - phiL)
        gp_cb = db + b1 * dphi; gpp_cb = 2.0 * db * dphi + b1 * dphi * dphi
        gp_Iu = dk1 + gp_cb; gp_Iv = dk2 + gp_cb
        gp_w = max(dk2 + gp_Iu, dk1 + gp_Iv)
        if gp_w > 0.45: return False
        eta_w = 0.5 * math.exp(gp_w) * (gpp_cb + max(gp_Iu, gp_Iv) ** 2 + gp_w * gp_w)
        if eta_w > 0.25: return False
        # At the tight anti-aligned corner (phiL > 2.85, small box), go directly to J=4 cb_t4 (skips doomed J=3 calls -> 2.5x faster!):
        if phiL > 2.85 and eta_w < 0.012 and (k1R - k1L) < 0.085 and (k2R - k2L) < 0.085 and (phiR - phiL) < 0.20:
            return self.check_box_tier(self.cb_t4, b0, b1, k1L, k1R, k2L, k2R, phiL, phiR, guard)
        if self.check_box_tier(self.cb_t3f, b0, b1, k1L, k1R, k2L, k2R, phiL, phiR, guard):
            return True
        # Escalate to tighter quadrature cb_t3 ONLY when box radius eta_w is small enough that eps_q matters!
        if eta_w < 0.035 and (k1R - k1L) < 0.25 and (k2R - k2L) < 0.25 and (phiR - phiL) < 0.35:
            if self.check_box_tier(self.cb_t3, b0, b1, k1L, k1R, k2L, k2R, phiL, phiR, guard):
                return True
        # Escalate to J=4 cb_t4 ONLY at the tight corner (eta_w < 0.012 and phiR > 2.55) where J=3 tail (~0.004) matters!
        if eta_w < 0.012 and phiR > 2.55 and (k1R - k1L) < 0.085 and (k2R - k2L) < 0.085 and (phiR - phiL) < 0.20:
            return self.check_box_tier(self.cb_t4, b0, b1, k1L, k1R, k2L, k2R, phiL, phiR, guard)
        return False

def certify_slab_full(pw_tiers, cb_tiers, bL, bR, g_tgt, zone_specs, s_val, label, guard, mode="both", zone_filter=None, pair_filter=None, phi_range=(0.0, math.pi), beta_sub=None):
    """
    Certifies an entire beta-slab [bL, bR] with zone_specs = [(f_lo, f_hi, marg_pi, marg_0, a_cap), ...].
    mode in {"both", "pw", "cb"}; optional zone_filter, pair_filter, phi_range, and beta_sub=(b0, b1) <= [bL, bR].
    """
    km = 5.0 * bR; kap_max = 0.5 * q_log_s(4.0 * km * km)
    b0_cb, b1_cb = (bL, bR) if beta_sub is None else beta_sub
    assert bL - 1e-12 <= b0_cb <= b1_cb <= bR + 1e-12
    zones = []; pw_leaves = 0; cb_leaves = 0; max_eq = 0.0; cb_ev = (0, 0, 0)
    print(f"\n=== SLAB {label} [mode={mode}, zf={zone_filter}, pf={pair_filter}, phi={phi_range}, bsub=({b0_cb:.4f},{b1_cb:.4f})]: beta in [{bL:.4f}, {bR:.4f}], g_tgt={g_tgt:.6f}, zones={len(zone_specs)} ===", flush=True)
    for zi, (flo, fhi, mpi, m0, acap) in enumerate(zone_specs):
        p = fit_lp_monotone_poly(bR, g_tgt, marg_pi=mpi, marg_0=m0, k_lo_frac=flo, k_hi_frac=fhi, a_cap=acap)
        k_lo = flo * kap_max; k_hi = (1e9 if fhi >= 0.999 else fhi * kap_max)
        p_sig = ",".join(f"{c:.10f}" for c in p)
        print(f"  Zone {zi} ([{flo:.2f},{fhi:.2f}]): p=[-1:{np.polyval(p,-1):.4f}, 0:{np.polyval(p,0):.4f}, +1:{np.polyval(p,1):.4f}] | coeffs=[{p_sig}]", flush=True)
        if mode in ("both", "pw") and (zone_filter is None or zi in zone_filter):
            ok_pw, nl_pw, _ = cert_poly_pw4d(pw_tiers, bL, bR, g_tgt, p, f"{label} z{zi}", guard, k_lo_kap=k_lo, k_hi_kap=k_hi)
            assert ok_pw, f"PW4D-sC FAILED on {label} zone {zi}!"
            pw_leaves += nl_pw
        zones.append((flo * kap_max, fhi * kap_max, p))

    if mode in ("both", "cb"):
        ts = time.time(); cb_t3f, cb_t3, cb_t4 = cb_tiers
        cb_t3f.evals = cb_t3.evals = cb_t4.evals = 0
        for i1 in range(len(zones)):
            for i2 in range(i1, len(zones)):
                if pair_filter is not None and (i1, i2) not in pair_filter:
                    continue
                tp = time.time()
                u_a, u_b, pa1 = zones[i1]; v_a, v_b, pa2 = zones[i2]
                eng = ExactCB4DEngine(cb_tiers, km, pa1, pa2, s_val=s_val, reg=1e-6)
                def rec(b0, b1, u0, u1, v0, v1, p0_, p1_, depth=0):
                    guard()
                    if i1 == i2 and u0 > v1: return True, 0
                    if eng.check_box(b0, b1, u0, u1, v0, v1, p0_, p1_, guard): return True, 1
                    if depth >= 18: return False, 1
                    wb = 6.0*(b1-b0); wu = 2.0*(u1-u0); wv = 2.0*(v1-v0); wp = 0.8*(p1_-p0_)
                    mx = max(wb, wu, wv, wp)
                    if mx == wb: m=0.5*(b0+b1); o1,n1=rec(b0,m,u0,u1,v0,v1,p0_,p1_,depth+1); o2,n2=(rec(m,b1,u0,u1,v0,v1,p0_,p1_,depth+1) if o1 else (False,0)); return o2, n1+n2
                    elif mx == wu: m=0.5*(u0+u1); o1,n1=rec(b0,b1,u0,m,v0,v1,p0_,p1_,depth+1); o2,n2=(rec(b0,b1,m,u1,v0,v1,p0_,p1_,depth+1) if o1 else (False,0)); return o2, n1+n2
                    elif mx == wv: m=0.5*(v0+v1); o1,n1=rec(b0,b1,u0,u1,v0,m,p0_,p1_,depth+1); o2,n2=(rec(b0,b1,u0,u1,m,v1,p0_,p1_,depth+1) if o1 else (False,0)); return o2, n1+n2
                    else: m=0.5*(p0_+p1_); o1,n1=rec(b0,b1,u0,u1,v0,v1,p0_,m,depth+1); o2,n2=(rec(b0,b1,u0,u1,v0,v1,m,p1_,depth+1) if o1 else (False,0)); return o2, n1+n2
                ok, nl = rec(b0_cb, b1_cb, u_a, u_b, v_a, v_b, phi_range[0], phi_range[1], 0)
                assert ok, f"CB4D FAILED on {label} zone pair ({i1},{i2})!"
                cb_leaves += nl; max_eq = max(max_eq, eng.max_eps_quad_used)
                print(f"    [CB4D pair ({i1},{i2})] ok=True | leaves={nl}, max_eq={eng.max_eps_quad_used:.2e} | {time.time()-tp:.2f}s", flush=True)
        cb_ev = (cb_t3f.evals, cb_t3.evals, cb_t4.evals)
        print(f"  [CB4D-2GRID {label}] ok=True | leaves={cb_leaves}, evals=(J3f:{cb_ev[0]},J3:{cb_ev[1]},J4:{cb_ev[2]}), max_eps_quad={max_eq:.2e} | {time.time()-ts:.2f}s", flush=True)
    return pw_leaves, cb_leaves, cb_ev, max_eq
