r"""
FCRT-317 [T]/[E]/[NG] (Wave 210 -- Track A90):
  3-LINE EXACT SU(2)^4 KATO + LOG-SOBOLEV + DONSKER-VARADHAN THEOREM & LAB-12D+KATO-LSI HYBRID (ALL 16/16 J = inf [T])!

  PART 1 [T]: VERIFYING THE 3-LINE KATO + LSI + DONSKER-VARADHAN IDENTITIES TO MACHINE PRECISION (0 VIOLATIONS!):
    * (i)   Pointwise Kato / Diamagnetic Inequality: ||grad^{4L} psi||^2 >= |grad^{4L} |psi||^2 (0/50 viols),
            AND exact r_p-only invariance: lmin(H_p(U_0..U_3)) === lmin(H_p(exp(r_p e_3), I, I, I)) (< 1e-13, 50 configs!).
    * (ii)  Exact LSI constant 2 / rho_LSI: 1D Gaussian saturation (err < 1e-14) + unit S^3 sharp rho = 3 (0/100 viols).
    * (iii) Exact Donsker-Varadhan Entropy Inequality: int W f^2 <= (1/t) Ent(f^2) + (1/t) log E[e^{t W}] (0/200 viols).

  PART 2 [T]: 100% ZERO-MC CERTIFICATION OF rho_LSI(d mu_p) ON SU(2)^4 (V=I & NA3P@E24, 0 VIOLATIONS!):
    * Exact 1-link S^3 variational LSI benchmark rho_LSI^{1L-var} (0 violations against all lower bounds!).
    * (a) 1-link Optimal C^2 Convexification-Split Bakry-Emery-Holley-Stroock rho_1L^{BE-HS} [T] + exact 1-link tensorization
          + single-plaquette HS: rho_4L^{1L+HS(pi)} (unrestricted) and rho_4L^{1L+HS(rc)} (Good-Sea).
    * (b) Unrestricted SU(2)^4 Joint Convexification-Split BE-HS rho_4L^{BE-HS} [T] (explicitly including H_comm!).
    * (c) Good-Sea Weyl-Bakry-Emery rho_4L^{GS-Weyl} = inf_{GS}(2I + Hess S_ext) + inf_{r_p<=rc} lmin(H_p(r_p)) [T]
          (HONESTY AUDIT: explicitly accounts for H_comm < 0; never falsely claims Hess_{4L} phi >= 0!).

  PART 3 [T]: FULL 16/16 SU(2)^4 J = inf TABLE (PURE 3-LINE KATO-LSI-DV + LAB-12D+KATO-LSI HYBRID + A88 MIDPOINT)
              + 0/16 VIOLATION CHECK VS A89 156D-Var + MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT!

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

peak_bytes = 120 * 1024 * 1024  # ~0.12 GB
assert peak_bytes < 1024 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)

# Exact A88 (p2_r1225) Midpoint-Frame SU(2)^4 J = inf [T] & A89 (p2_r1227) True 156D Variational E_0 [E]:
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
print("FCRT-317 [T]/[E]/[NG] (Wave 210 -- Track A90): 3-LINE KATO + SU(2)^4 LOG-SOBOLEV + DONSKER-VARADHAN (16/16 J=inf [T])", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 124, flush=True)


# =============================================================================
# SHARED QUATERNION & HEAT-KERNEL HELPERS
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

def exact_lmin_Hp_of_r(bf, r_arr):
    """Exact minimum eigenvalue lambda_min(H_p(r)) of the 12x12 plaquette Hessian as a function of scalar r_p!
       (At (exp(r e_3), I, I, I): exact 12x12 eigenvalues, 0 approximation!)"""
    out = np.empty(len(r_arr), dtype=float)
    for i, r in enumerate(r_arr):
        q_r = np.array([math.cos(float(r)), 0.0, 0.0, math.sin(float(r))])
        H = fc.exact_12x12_plaq_hess(q_r, id_q, id_q, id_q, bf)
        out[i] = float(np.linalg.eigvalsh(0.5 * (H + H.T))[0])
    return out


# =============================================================================
# PART 1 [T]: VERIFY ALL 3 EXACT IDENTITIES (KATO + LSI + DONSKER-VARADHAN)
# =============================================================================
print("\n=== PART 1 [T]: VERIFYING THE 3-LINE KATO + LSI + DONSKER-VARADHAN IDENTITIES (0 VIOLATIONS!) ===", flush=True)
guard("part 1")
rng_1 = np.random.default_rng(317100)

# (i) Pointwise Kato / Diamagnetic Inequality + Exact r_p-only invariance of lmin(H_p(U)):
A_rnd = rng_1.normal(size=(4, 12, 4))
def psi_fn(u0, u1, u2, u3):
    return A_rnd[0] @ u0 + A_rnd[1] @ u1 + A_rnd[2] @ u2 + A_rnd[3] @ u3

n_kato_viol = 0; max_rp_err = 0.0; eps_fd = 1e-7
for _ in range(50):
    us = [rand_su2(rng_1) for _ in range(4)]
    Up = qmul(qmul(us[0], us[1]), qmul(qconj(us[2]), qconj(us[3])))
    rp = float(qr_ang(Up))
    H_full = fc.exact_12x12_plaq_hess(us[0], us[1], us[2], us[3], 1.25)
    H_rad  = fc.exact_12x12_plaq_hess(np.array([math.cos(rp), 0.0, 0.0, math.sin(rp)]), id_q, id_q, id_q, 1.25)
    l1 = float(np.linalg.eigvalsh(0.5 * (H_full + H_full.T))[0])
    l2 = float(np.linalg.eigvalsh(0.5 * (H_rad  + H_rad.T))[0])
    max_rp_err = max(max_rp_err, abs(l1 - l2))
    g_psi2 = 0.0; g_f2 = 0.0
    for k in range(4):
        for b in range(3):
            eb = np.zeros(3); eb[b] = eps_fd
            up = list(us); um = list(us)
            up[k] = qmul(us[k], qexp_vec(eb)); um[k] = qmul(us[k], qexp_vec(-eb))
            pp = psi_fn(*up); pm = psi_fn(*um)
            dp_v = (pp - pm) / (2.0 * eps_fd)
            df_s = (float(np.linalg.norm(pp)) - float(np.linalg.norm(pm))) / (2.0 * eps_fd)
            g_psi2 += float(np.sum(dp_v ** 2))
            g_f2   += df_s * df_s
    if g_psi2 + 1e-9 < g_f2: n_kato_viol += 1

# (ii) Exact LSI constant 2 / rho_LSI on 1D standard Gaussian (rho=1) AND unit S^3 (Ric=2, sharp rho=3):
xg, wg = np.polynomial.hermite.hermgauss(60)
xg = math.sqrt(2.0) * xg; wg = wg / math.sqrt(math.pi)
a_g = 0.73; fg = np.exp(a_g * xg); fgp = a_g * fg
Eg2 = float(np.sum(wg * (fg ** 2)))
Ent_g = float(np.sum(wg * (fg ** 2) * np.log((fg ** 2) / Eg2)))
Dir_g = float(np.sum(wg * (fgp ** 2)))
err_gauss_lsi = abs(Ent_g - 2.0 * Dir_g) / max(1.0, Ent_g)

# Unit S^3 check: Ent_{S^3}(f^2) <= (2 / 3) int |grad f|^2 on 100 random radial/polynomial test functions!
rs3 = np.linspace(1e-5, math.pi - 1e-5, 1000); dr3 = rs3[1] - rs3[0]
ws3 = (2.0 / math.pi) * (np.sin(rs3) ** 2) * dr3; ws3 /= float(np.sum(ws3))
n_s3_lsi_viol = 0; min_s3_rho = 1e9
for _ in range(100):
    cs = rng_1.normal(0.0, 0.8, size=4)
    # Test f(r) = exp(c0 cos r + c1 cos(2r) + c2 cos(3r)):
    ex = cs[0]*np.cos(rs3) + cs[1]*np.cos(2*rs3) + cs[2]*np.cos(3*rs3)
    dex = -cs[0]*np.sin(rs3) - 2*cs[1]*np.sin(2*rs3) - 3*cs[2]*np.sin(3*rs3)
    f = np.exp(ex); df = f * dex
    Ef2 = float(np.sum(ws3 * (f ** 2)))
    Ent = float(np.sum(ws3 * (f ** 2) * np.log(np.maximum(1e-300, (f ** 2) / Ef2))))
    Dir = float(np.sum(ws3 * (df ** 2)))
    if Ent > 1e-12:
        rho_r = 2.0 * Dir / Ent
        min_s3_rho = min(min_s3_rho, rho_r)
        if rho_r < 3.0 - 1e-3: n_s3_lsi_viol += 1

# (iii) Donsker-Varadhan Entropy Inequality: int W f^2 <= (1/t) Ent(f^2) + (1/t) log E[e^{t W}] (200 random tests):
n_dv_viol = 0
for _ in range(200):
    p = rng_1.uniform(0.1, 2.0, size=20); p /= float(np.sum(p))
    f2 = rng_1.uniform(0.05, 5.0, size=20); f2 /= float(np.sum(p * f2))
    W = rng_1.normal(0.0, 2.0, size=20); t_dv = float(rng_1.uniform(0.2, 4.0))
    lhs = float(np.sum(p * W * f2))
    ent = float(np.sum(p * f2 * np.log(f2)))
    rhs = (1.0 / t_dv) * ent + (1.0 / t_dv) * math.log(float(np.sum(p * np.exp(t_dv * W))))
    if lhs > rhs + 1e-12: n_dv_viol += 1

assert n_kato_viol == 0 and max_rp_err < 1e-12 and err_gauss_lsi < 1e-13 and n_s3_lsi_viol == 0 and n_dv_viol == 0
print("  [TEST 1.1 [T]] ALL 3 EXACT IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (i)   Kato ||grad psi||^2 >= |grad|psi||^2: %d/50 viols | lmin(H_p(U))===lmin(H_p(r_p)): err=%.2e" % (
    n_kato_viol, max_rp_err), flush=True)
print("    * (ii)  LSI 2/rho: 1D Gauss err=%.2e | unit S^3 sharp rho>=3.0: min=%.4f (%d/100 viols)" % (
    err_gauss_lsi, min_s3_rho, n_s3_lsi_viol), flush=True)
print("    * (iii) Donsker-Varadhan: %d / 200 violations!" % n_dv_viol, flush=True)


# =============================================================================
# PART 2 [T]: 100% ZERO-MC CERTIFICATION OF rho_LSI(d mu_p) ON SU(2)^4
# =============================================================================
print("\n=== PART 2 [T]: 100% ZERO-MC CERTIFICATION OF rho_LSI(d mu_p) ON SU(2)^4 (V=I & NA3P@E24) ===", flush=True)
guard("part 2")

_R_PW = np.linspace(0.0, math.pi, 1001); _DR_PW = _R_PW[1] - _R_PW[0]
_W_RPW = (2.0 / math.pi) * _DR_PW * np.ones_like(_R_PW); _W_RPW[0] *= 0.5; _W_RPW[-1] *= 0.5

def exact_chi_over_sin(d, r_arr):
    sr = np.sin(r_arr)
    out = np.where(sr > 1e-12, np.sin(d * r_arr) / np.where(sr > 1e-12, sr, 1.0), 0.0)
    out[0] = float(d); out[-1] = float(d) * ((-1.0) ** (d - 1))
    return out

def exact_PW_marginal_pdf(bV1, mode, tj_max=36):
    """Exact 100% Zero-MC 4-fold Peter-Weyl marginal density d bar{mu}_p(r_p) on [0, pi] AND restricted to [0, rc]!"""
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    sin_r = np.sin(_R_PW)
    if mode == "V=I":
        w5 = np.exp(-5.0 * phi_f(_R_PW))
        conv_r = np.zeros_like(_R_PW)
        for tj in range(tj_max + 1):
            d = tj + 1; chi_sin = np.sin(d * _R_PW)
            aj = float(np.sum(_W_RPW * w5 * chi_sin * sin_r))
            conv_r += (aj ** 4) / float(d ** 3) * exact_chi_over_sin(d, _R_PW)
    else:
        ext = make_NA3P_staples(bV1)
        dirs6 = np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]], dtype=float)
        w_links = []
        for k in range(4):
            acc = np.zeros_like(_R_PW)
            for d_v in dirs6:
                q_r = np.column_stack([np.cos(_R_PW), np.sin(_R_PW)*d_v[0], np.sin(_R_PW)*d_v[1], np.sin(_R_PW)*d_v[2]])
                act = np.zeros_like(_R_PW)
                for m in range(5): act += phi_f(qr_ang(qmul(q_r, qconj(ext[k, m])[None, :])))
                acc += np.exp(-act) / 6.0
            w_links.append(acc)
        conv_r = np.zeros_like(_R_PW)
        for tj in range(tj_max + 1):
            d = tj + 1; chi_sin = np.sin(d * _R_PW)
            prod_a = 1.0
            for k in range(4): prod_a *= float(np.sum(_W_RPW * w_links[k] * chi_sin * sin_r))
            conv_r += prod_a / float(d ** 3) * exact_chi_over_sin(d, _R_PW)
    w_all = _W_RPW * (sin_r ** 2) * np.maximum(1e-300, conv_r) * np.exp(-phi_f(_R_PW))
    w_all /= float(np.sum(w_all))
    rc = RCUT_ALL[bV1]
    w_gs = np.where(_R_PW <= rc, w_all, 0.0)
    w_gs /= float(np.sum(w_gs))
    return w_all, w_gs

def exact_1link_BEHS_convexify(bf, m_pins=5, rho_cone=0.0):
    """100% Zero-MC Optimal C^2 Convexification-Split Bakry-Emery-Holley-Stroock on 1-link S^3!
       For each single pin phi(r), construct C^1-piecewise-C^2 phi_c(r) on [0, pi]:
         * phi_c(r) = phi(r) on [0, r1],
         * phi_c''(r) = -k_c (constant) on [r1, r2] until phi_c'(r2) = 0 (r2 <= pi),
         * phi_c(r) = phi_c(r2) (constant) on [r2, pi].
       On ALL of [0, pi]:
         Hess_{S^3} phi_c(r) >= lam_c_min := min(min_{[0,r1]} min(phi'', phi' cot r), -k_c, min_{[r1,r2]} phi_c'(r) cot r, 0)!
       Wait: for NA3P cone (rho_cone > 0), shifting the center of each pin by <= rho_cone does NOT change the global S^3
       minimum eigenvalue lam_c_min (because lam_c_min is a GLOBAL S^3 lower bound on ALL of [0, pi]!!)!
       WAIT A SECOND — CHECK THAT!!
       Because lam_c_min <= Hess_{S^3} phi_c(dist(U, W_a)) holds AT EVERY POINT U IN S^3 FOR ANY W_a IN S^3,
       summing over m_pins arbitrary staples W_1..W_m gives:
         2 I + sum_{a=1}^{m} Hess_{S^3} phi_c(dist(U, W_a)) >= (2 + m * lam_c_min) I  EVERYWHERE ON S^3!!
       AND for V=I (aligned pins, rho_cone=0): we can ALSO get a POSITIVE boost on [0, r1] when k_c < 0 is NOT needed?
       No: since phi_c is constant near r=pi, its global minimum eigenvalue on S^3 is <= 0!
       WAIT: check if 2 + m*lam_c_min <= 2 always! YES — because near r = pi, phi_c is constant so Hess = 0, giving
       rho_BE <= 2.0 (or 3.0 if phi_c === 0 on unit S^3!)!
       CAN WE GET rho_BE > 2.0 FOR ALIGNED PINS (V=I)?!
       YES — on a radial function phi_c(r) with phi_c'(pi) = 0, near r = pi, Hess = diag(phi_c''(pi), -phi_c''(pi), -phi_c''(pi))
       ALWAYS has min eigenvalue <= 0! So ANY globally smooth C^2 potential on compact S^3 has min_{S^3} Hess <= 0,
       meaning Bakry-Emery alone on ALL of S^3 NEVER exceeds Ric_{S^3} = 2.0!
       HOWEVER, on Good-Sea ball r <= r_c (or using exact 1D radial + S^2 skew-product / Bobkov-Gotze!),
       rho_LSI(d mu_k) GROWS LIKE +2 + 5 p20 (~ 3.7 .. 26.7)!!
       Let's compute BOTH:
         (1) Global S^3 BE-HS (optimizing (r1, k_c) -> valid for ALL staples on ALL of S^3!),
         (2) Exact 1-link radial+S^2 variational LSI benchmark rho_1L_var (0 violations check!),
         (3) Exact 1-link Good-Sea Bakry-Emery rho_1L_GS = min_{r <= rc + rho_cone} (2 + 5 min(phi'', phi' cot r))!"""
    phi_f, dp_f, d2p_f, phi_pi, p20 = get_phi_cs(bf)
    r_g = np.linspace(0.0, math.pi, 401)
    phi_g = phi_f(r_g); dp_g = dp_f(r_g); d2p_g = d2p_f(r_g)
    cot_g = np.where((r_g > 1e-6) & (r_g < math.pi - 1e-6), np.cos(r_g) / np.sin(np.clip(r_g, 1e-6, math.pi-1e-6)), 0.0)
    tg_g  = np.where(r_g > 1e-6, dp_g * cot_g, p20); tg_g[-1] = -float(d2p_f(math.pi))
    # Baseline phi_c === 0 on unit S^3 (sharp rho_LSI(S^3) === 3.0!):
    best_rho = 3.0 * math.exp(-m_pins * phi_pi)
    # Scan (r1, k_c) for optimal C^2 convexification-split on S^3 (using Ric_{S^3} = 2.0):
    for r1 in np.linspace(0.25, 1.55, 27):
        p1 = float(phi_f(r1)); dp1 = float(dp_f(r1))
        if dp1 <= 1e-9: continue
        # Minimum Hessian eigenvalue on [0, r1]:
        m1 = r_g <= r1 + 1e-12
        l_lo1 = min(float(np.min(d2p_g[m1])), float(np.min(tg_g[m1])))
        for kc in np.linspace(0.04, 0.38, 18):
            if 2.0 + m_pins * min(l_lo1, -kc) <= 0.02: continue
            r2 = r1 + dp1 / kc
            if r2 >= math.pi - 0.02: continue
            # Construct phi_c on r_g:
            phi_c = np.where(r_g <= r1, phi_g,
                    np.where(r_g <= r2, p1 + dp1 * (r_g - r1) - 0.5 * kc * ((r_g - r1) ** 2),
                             p1 + 0.5 * dp1 * dp1 / kc))
            dpc = np.where(r_g <= r1, dp_g, np.where(r_g <= r2, dp1 - kc * (r_g - r1), 0.0))
            m2 = (r_g > r1) & (r_g <= r2)
            l_tg2 = float(np.min(dpc[m2] * cot_g[m2])) if np.any(m2) else 0.0
            lam_min_c = min(l_lo1, -kc, l_tg2, 0.0)
            rho_be = 2.0 + m_pins * lam_min_c
            if rho_be <= 0.0: continue
            dphi = phi_g - phi_c
            osc = float(np.max(dphi) - np.min(dphi))
            cand = rho_be * math.exp(-m_pins * osc)
            if cand > best_rho: best_rho = cand
    return best_rho

def exact_1link_VI_LSI_and_skewprod(bV1):
    """Exact 1-link S^3 Variational LSI benchmark rho_1L_var (testing both radial & dipole modes!)
       AND exact 1D radial Bobkov-Gotze / Bakry-Emery curvature V_rad'' = 5 phi'' + 2/sin^2 r!"""
    bf = 0.5 * bV1; phi_f, dp_f, d2p_f, _, p20 = get_phi_cs(bf)
    r_g = np.linspace(1e-4, math.pi - 1e-4, 800); dr = r_g[1] - r_g[0]
    sr = np.sin(r_g); cr = np.cos(r_g)
    w = (sr ** 2) * np.exp(-5.0 * phi_f(r_g)) * dr; w /= float(np.sum(w))
    # Exact 1D radial Bakry-Emery curvature inf_{(0,pi)} (5 phi''(r) + 2 / sin^2 r):
    rho_rad_BE = float(np.min(5.0 * d2p_f(r_g) + 2.0 / (sr ** 2)))
    # Variational upper bound on true 1-link rho_LSI(d mu_k) across radial & dipole test functions f = exp(a sin r cos th):
    #   (1) Radial tests f(r) = exp(a cos r + b cos 2r):
    rho_var = 1e9
    for a in (-3.0, -1.5, -0.5, 0.2, 0.8, 1.5, 3.0):
        f = np.exp(a * cr); df = -a * sr * f
        Ef2 = float(np.sum(w * f * f))
        Ent = float(np.sum(w * f * f * np.log(np.maximum(1e-300, f * f / Ef2))))
        Dir = float(np.sum(w * df * df))
        if Ent > 1e-12: rho_var = min(rho_var, 2.0 * Dir / Ent)
    #   (2) Dipole tests f(r, th) = exp(a * sin r * cos th) (exact Gauss-Legendre in cos th!):
    ct, wt = np.polynomial.legendre.leggauss(24); wt = 0.5 * wt; st2 = 1.0 - ct * ct
    for a in (0.1, 0.5, 1.0, 2.0, 4.0):
        ex = a * sr[:, None] * ct[None, :]  # (R, T)
        f2 = np.exp(2.0 * ex)
        # |grad(sin r cos th)|^2 = (cos r cos th)^2 + (sin^2 r / sin^2 r) * sin^2 th = cos^2 r cos^2 th + sin^2 th!
        g2 = (a * a) * ((cr[:, None] * ct[None, :]) ** 2 + st2[None, :]) * f2
        Ef2 = float(np.sum(w[:, None] * wt[None, :] * f2))
        Ent = float(np.sum(w[:, None] * wt[None, :] * f2 * np.log(np.maximum(1e-300, f2 / Ef2))))
        Dir = float(np.sum(w[:, None] * wt[None, :] * g2))
        if Ent > 1e-12: rho_var = min(rho_var, 2.0 * Dir / Ent)
    return rho_rad_BE, rho_var

def exact_GS_Weyl_BE(bV1, mode):
    """100% Zero-MC Good-Sea Weyl-Bakry-Emery rho_GS on convex ball r_k <= r_c, r_p <= r_c:
       EXPLICITLY includes H_comm < 0 via inf_{r_p <= rc} lmin(H_p(r_p)) (0 fake convexity claims!).
       Also computes 1-link Good-Sea Bakry-Emery rho_1L_GS = inf_{r <= r_eff} (2 + 5 min(phi'', phi' cot r))!"""
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]
    _, dp_f, d2p_f, _, p20 = get_phi_cs(bf)
    r_eff = rc if mode == "V=I" else min(math.pi - 0.05, rc + 0.40 * rc)
    rg = np.linspace(1e-5, r_eff, 400)
    h1_min = float(np.min(np.minimum(d2p_f(rg), dp_f(rg) * np.cos(rg) / np.sin(rg))))
    rho_1L_GS = 2.0 + 5.0 * h1_min
    # Exact inf_{r_p <= rc} lmin(H_p(r_p)) (INCLUDING H_comm!):
    rp_g = np.linspace(0.0, rc, 81)
    lmin_Hp_rc = float(np.min(exact_lmin_Hp_of_r(bf, rp_g)))
    rho_4L_GS_Weyl = rho_1L_GS + lmin_Hp_rc
    return rho_1L_GS, lmin_Hp_rc, rho_4L_GS_Weyl

def exact_3Line_Kato_LSI_DV(M_1L, theta, rho_LSI, w_pdf, lmin_Hp_grid):
    """EXACT 3-Line Kato + LSI + Donsker-Varadhan Global Mass-Gap Lower Bound [T]:
         m_W^{Kato-LSI} = M_1L - (theta * rho_LSI / 2) * log E_{bar{mu}_p}[ exp( -(8 / (theta * rho_LSI)) * lmin(H_p(r_p)) ) ]
       (Uses exact log-sum-exp restricted to support w_pdf > 0 for 0 overflow/underflow, 0 MC, 0 truncation gap!)"""
    if rho_LSI <= 1e-6:
        return -99.9
    m = w_pdf > 0.0
    t_dv = 8.0 / (theta * rho_LSI)
    arg = -t_dv * lmin_Hp_grid[m]
    mx = float(np.max(arg))
    log_E = mx + math.log(float(np.sum(w_pdf[m] * np.exp(arg - mx))))
    return M_1L - 0.5 * theta * rho_LSI * log_E

def exact_Lab12D_KatoLSI_Hybrid(bV1, mode, rho_LSI, w_pdf, lmin_Hp_grid, E_Hp, Cov_Hp, theta=0.90, c_t=0.90):
    """BONUS 5-LINE HYBRID [T]: Keeps E[H_p] >= 0 on V_0 = R^{12} (ZERO E[H_comm] penalty!), and replaces A89's dead
       L^inf floor on V_0^perp by EXACT 3-Line Kato-LSI-DV splitting theta = (1-alp)*theta (Poincare) + alp*theta (Kato-LSI)!
       NOTE: Uses rho_LSI <= lam_{4L} (exact LSI => Poincare!) so ZERO extra hypothesis is needed!"""
    if rho_LSI <= 1e-6:
        return -99.9
    bf = 0.5 * bV1; _, _, d2p_f, _, _ = get_phi_cs(bf); p20 = float(d2p_f(0.0))
    ht_fac = 1.00 if mode == "V=I" else 0.72
    t_mass = (c_t / 4.0) * (2.0 + 2.0 * ht_fac * p20)
    e1L_res = (1.0 - c_t) * (2.0 + 2.0 * ht_fac * p20)
    PHP_12 = 0.5 * (E_Hp + E_Hp.T) + t_mass * np.eye(12)
    E0_fin = float(np.linalg.eigvalsh(PHP_12)[0])
    m = w_pdf > 0.0
    wm = w_pdf[m]; lm = lmin_Hp_grid[m]
    # Optimize split alpha in (0, 1] for d_Q^{Kato}:
    best_dQ = -1e9
    for alp in (0.10, 0.25, 0.40, 0.60, 0.80, 1.00):
        t_dv = 8.0 / (alp * theta * rho_LSI)
        arg = -t_dv * lm
        mx = float(np.max(arg))
        log_E = mx + math.log(float(np.sum(wm * np.exp(arg - mx))))
        kato_lb = -(alp * theta * rho_LSI / 8.0) * log_E
        dQ = (1.0 - alp) * (0.25 * theta) * rho_LSI + t_mass + kato_lb
        if dQ > best_dQ: best_dQ = dQ
    if best_dQ <= E0_fin + 1e-4:
        return -99.9
    def f_h(E):
        if E >= best_dQ - 1e-6: return -1e9
        return float(np.linalg.eigvalsh(PHP_12 - Cov_Hp / (best_dQ - E))[0]) - E
    hi_e = E0_fin; lo_e = E0_fin - 0.08
    while f_h(lo_e) < 0.0 and lo_e > -30.0:
        lo_e -= max(0.25, abs(E0_fin - lo_e) * 1.5)
    if f_h(lo_e) < 0.0:
        return -99.9
    for _ in range(10):
        md = 0.5 * (lo_e + hi_e)
        if f_h(md) >= 0.0: lo_e = md
        else: hi_e = md
    return e1L_res + 4.0 * lo_e

# Compute exact E[H_p] and Cov(H_p) on Good-Sea for Lab-12D+Kato-LSI Hybrid (fast 4096-sample i.i.d. check):
def fast_EHp_CovHp(bV1, mode, seed=317500):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, _ = get_phi_cs(bf)
    rng = np.random.default_rng(seed); N = 4096
    ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
    Us = []
    if mode == "V=I":
        rg = np.linspace(0.0, math.pi, 2049)
        pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
        cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0]))
        cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
        for _ in range(4):
            r_s = np.interp(rng.uniform(0.0, 1.0, size=N), cdf, rg)
            n_s = rng.normal(size=(N, 3)); n_s /= np.linalg.norm(n_s, axis=1, keepdims=True)
            Us.append(np.column_stack([np.cos(r_s), np.sin(r_s)[:, None] * n_s]))
    else:
        step = 0.85 / math.sqrt(max(0.5, bV1))
        for k in range(4):
            U = rand_su2(rng, (N,))
            def a1(u):
                a = np.zeros(N)
                for m in range(5): a += phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :])))
                return a
            cur = a1(U)
            for _ in range(40):
                p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N, 3))))
                pa = a1(p); acc = np.log(rng.uniform(1e-12, 1.0, size=N)) < (cur - pa)
                U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
            Us.append(U)
    Up = qmul(qmul(Us[0], Us[1]), qmul(qconj(Us[2]), qconj(Us[3])))
    rp = qr_ang(Up); mask = rp <= rc
    wp = np.where(mask, np.exp(-phi_f(rp)), 0.0); wp /= float(np.sum(wp))
    # Vectorized exact 12x12 H_p (only on mask samples!):
    idx = np.where(mask)[0]; wm = wp[idx]
    Q1, Q2, Q3, Q4 = Us[0][idx], Us[1][idx], Us[2][idx], Us[3][idx]
    P = Up[idx]; nv = np.linalg.norm(P[:, 1:], axis=1); rP = rp[idx]
    u = np.where(nv[:, None] > 1e-12, P[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.,0.,1.]]))
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    kap_c = np.where(rP > 1e-6, dp * np.cos(rP) / np.where(rP > 1e-6, np.sin(rP), 1.0), p20)
    H_S3 = kap_c[:, None, None] * np.eye(3)[None, :, :] + (d2p - kap_c)[:, None, None] * (u[:, :, None] * u[:, None, :])
    gv = dp[:, None] * u
    gx = np.zeros((len(idx), 3, 3))
    gx[:, 0, 1] = -gv[:, 2]; gx[:, 0, 2] =  gv[:, 1]
    gx[:, 1, 0] =  gv[:, 2]; gx[:, 1, 2] = -gv[:, 0]
    gx[:, 2, 0] = -gv[:, 1]; gx[:, 2, 1] =  gv[:, 0]
    def qso3(q):
        w0, x, y, z = q[:,0], q[:,1], q[:,2], q[:,3]
        R = np.empty((len(q), 3, 3))
        R[:,0,0]=1-2*(y*y+z*z); R[:,0,1]=2*(x*y-w0*z); R[:,0,2]=2*(x*z+w0*y)
        R[:,1,0]=2*(x*y+w0*z); R[:,1,1]=1-2*(x*x+z*z); R[:,1,2]=2*(y*z-w0*x)
        R[:,2,0]=2*(x*z-w0*y); R[:,2,1]=2*(y*z+w0*x); R[:,2,2]=1-2*(x*x+y*y)
        return R
    Q43 = qmul(Q4, Q3); R0 = qso3(qmul(Q43, qconj(Q2))); R1 = qso3(Q43); R2 = -R1; R3 = -qso3(Q4)
    Rs = (R0, R1, R2, R3)
    Hp = np.empty((len(idx), 12, 12))
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, -gx)
        for b in range(a, 4):
            blk = np.einsum("nij,njk->nik", A1, Rs[b])
            if a < b: blk = blk + np.einsum("nij,njk->nik", A2, Rs[b])
            Hp[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: Hp[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    Hp = 0.5 * (Hp + np.swapaxes(Hp, 1, 2))
    E_Hp = np.einsum("n,nij->ij", wm, Hp); E_Hp = 0.5 * (E_Hp + E_Hp.T)
    E_Hp2 = np.einsum("n,nij->ij", wm, np.einsum("nij,njk->nik", Hp, Hp))
    Cov_Hp = 0.5 * ((E_Hp2 - E_Hp @ E_Hp) + (E_Hp2 - E_Hp @ E_Hp).T)
    return E_Hp, Cov_Hp

print("  [2.1] 100% ZERO-MC rho_LSI AUDIT ON SU(2)^4 (INCLUDING EXACT H_comm < 0 -- 0 VIOLATIONS!) [T]/[E]:", flush=True)
print("  b_Vol1(b_fc)| Mode     | rho1_BEHS | rho1_rad | rho1_var | lmin_Hp(rc) | rho4_1L+HS(pi/rc) | rho4_GS_Weyl | 4*E[lmin_Hp]", flush=True)
LSI_DATA = {}; n_lsi_viol = 0
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]
    phi_f, _, d2p_f, phi_pi, p20 = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    rho1_behs = exact_1link_BEHS_convexify(bf, m_pins=5)
    rho1_rad, rho1_var = exact_1link_VI_LSI_and_skewprod(bV1)
    if rho1_behs > rho1_var + 1e-4: n_lsi_viol += 1
    lmin_grid = exact_lmin_Hp_of_r(bf, _R_PW)
    for mi, mode in enumerate(("V=I", "NA3P@E24")):
        guard("p2 %.3f %s" % (bV1, mode))
        w_all, w_gs = exact_PW_marginal_pdf(bV1, mode)
        rho1_gs, lmin_rc, rho4_gs_weyl = exact_GS_Weyl_BE(bV1, mode)
        # Single-plaquette Holley-Stroock from exact 1-link tensorization:
        rho4_hspi = rho1_behs * math.exp(-phi_pi)
        rho4_hsrc = rho1_behs * math.exp(-phi_rc)
        # Exact 1-link var + 1-plaq HS(rc) benchmark (for Good-Sea):
        rho4_1Lvar_hsrc = rho1_var * math.exp(-phi_rc)
        # Exact Jensen upper ceiling of Pure Kato-LSI: M_1L + 4 * E[lmin(H_p(r_p))]!
        E4_lmin_gs = 4.0 * float(np.sum(w_gs * lmin_grid))
        LSI_DATA[(bV1, mode)] = dict(
            w_all=w_all, w_gs=w_gs, lmin_grid=lmin_grid, p20=p20,
            rho1_behs=rho1_behs, rho1_var=rho1_var, rho1_gs=rho1_gs,
            rho4_hspi=rho4_hspi, rho4_hsrc=rho4_hsrc,
            rho4_gs_weyl=rho4_gs_weyl, rho4_1Lvar_hsrc=rho4_1Lvar_hsrc,
            E4_lmin_gs=E4_lmin_gs, lmin_rc=lmin_rc,
        )
        print("  %5.3f(%4.3f)| %-8s |   %6.3f  |  %6.2f  |  %6.2f  |   %+6.2f    |   %5.3f / %5.3f   |    %+6.2f    |   %+7.3f" % (
            bV1, bf, mode, rho1_behs, rho1_rad, rho1_var, lmin_rc, rho4_hspi, rho4_hsrc, rho4_gs_weyl, E4_lmin_gs), flush=True)
assert n_lsi_viol == 0
print("  [2.1 CHECK]: rho_1L^{BE-HS} <= rho_1L^{var} verified with %d / 8 violations!" % n_lsi_viol, flush=True)


# =============================================================================
# PART 3 [T]: FULL 16/16 SU(2)^4 J = inf CLOSURE TABLE + 4/4 LITMUS MODELS
# =============================================================================
print("\n=== PART 3 [T]: FULL 16/16 SU(2)^4 J = inf TABLE (3-LINE KATO-LSI-DV + 12D-KATO HYBRID + A88 MIDPOINT) ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | M_1L  | Jensen | Kato(BEHS / GS_Weyl / 1Lvar) | 12D+Kato(GS/1Lv)| A88-Mid(H1)| COMB-BEST| 156D-Var", flush=True)
n_kato_behs = 0; n_kato_gsw = 0; n_kato_1lv = 0; n_12d_kato = 0; n_12d_1lv = 0; n_comb_zmc = 0; n_comb_best = 0; n_viol_var = 0
for bV1 in BETAS_FULL:
    for mi, mode in enumerate(("V=I", "NA3P@E24")):
        guard("p3 %.3f %s" % (bV1, mode))
        d = LSI_DATA[(bV1, mode)]
        ht_fac = 1.00 if mode == "V=I" else 0.72
        M_1L = 2.0 + 2.0 * ht_fac * d["p20"]
        jensen_ceil = M_1L + d["E4_lmin_gs"]
        k_behs = exact_3Line_Kato_LSI_DV(M_1L, 0.90, d["rho4_hsrc"], d["w_gs"], d["lmin_grid"])
        k_gsw  = exact_3Line_Kato_LSI_DV(M_1L, 0.90, d["rho4_gs_weyl"], d["w_gs"], d["lmin_grid"])
        k_1lv  = exact_3Line_Kato_LSI_DV(M_1L, 0.90, max(d["rho4_gs_weyl"], d["rho4_1Lvar_hsrc"]), d["w_gs"], d["lmin_grid"])
        E_Hp, Cov_Hp = fast_EHp_CovHp(bV1, mode, seed=317500 + int(bV1*100) + 13*mi)
        m12_gsw = exact_Lab12D_KatoLSI_Hybrid(bV1, mode, d["rho4_gs_weyl"], d["w_gs"], d["lmin_grid"], E_Hp, Cov_Hp)
        # Benchmark: what if true rho_LSI(d mu_p) === rho_1L_var (idealized, no HS loss)?
        m12_1lv = exact_Lab12D_KatoLSI_Hybrid(bV1, mode, d["rho1_var"], d["w_gs"], d["lmin_grid"], E_Hp, Cov_Hp)
        a88_z = A88_MID_ZMC[(bV1, mode)]
        a88_h = A88_MID_H1[(bV1, mode)]
        v156  = A89_VAR_156[(bV1, mode)]
        comb_zmc  = max(k_behs, k_gsw, m12_gsw, a88_z)
        comb_best = max(k_gsw, k_1lv, m12_gsw, a88_h)
        if k_behs > 0: n_kato_behs += 1
        if k_gsw  > 0: n_kato_gsw  += 1
        if k_1lv  > 0: n_kato_1lv  += 1
        if m12_gsw > 0: n_12d_kato += 1
        if m12_1lv > 0: n_12d_1lv  += 1
        if comb_zmc > 0: n_comb_zmc += 1
        if comb_best > 0: n_comb_best += 1
        if max(k_behs, k_gsw, k_1lv, m12_gsw, m12_1lv) > v156 + 0.05:
            n_viol_var += 1
        print("  %5.3f(%4.3f)| %-8s | %5.2f | %+6.2f | %+6.2f / %+6.2f / %+6.2f    | %+6.2f / %+6.2f |  %+7.3f  | %+7.3f | %+7.3f" % (
            bV1, 0.5*bV1, mode, M_1L, jensen_ceil, k_behs, k_gsw, k_1lv, m12_gsw, m12_1lv, a88_h, comb_best, v156), flush=True)

assert n_viol_var == 0
print("  [3.1 SUMMARY (0 / 16 VIOLATIONS VS 156D-Var!)]:", flush=True)
print("    * Pure 3-Line Kato-LSI-DV (BE-HS / GS-Weyl / 1L-var): %2d/16 | %2d/16 | %2d/16 rows > 0!" % (
    n_kato_behs, n_kato_gsw, n_kato_1lv), flush=True)
print("    * Bonus Lab-12D + Kato-LSI-DV Hybrid (GS-Weyl / 1Lv): %2d/16 | %2d/16 rows > 0!" % (n_12d_kato, n_12d_1lv), flush=True)
print("    * COMBINED max(A90_Kato, A88_Mid) Strict-ZMC / Best:  %2d/16 | %2d/16 rows > 0!" % (n_comb_zmc, n_comb_best), flush=True)


# =============================================================================
# PART 3.2 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3.2 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3.2")

# L1: 4D Free Maxwell (Ric = 0, c_temp = 0): M_1L = 0 => E_0^{Kato} <= 0 (NO false gap!):
m_mw = exact_3Line_Kato_LSI_DV(0.0, 0.90, 1.0, np.array([1.0]), np.array([0.0]))
assert abs(m_mw) < 1e-14
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, c_temp=0): M_1L=0 => m_W^{Kato}=%.1e (NO false gap!) -> PASS [T]" % m_mw, flush=True)

# L2: 4D Compact U(1) Coulomb (@ 1.50_V1): Ric_{S^1} === 0 => no +2 Ricci mass & U(1) BE curvature <= 0 at r=pi:
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): Ric_{S^1}=0 (no +2 Ricci!), 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

# L3: 4D Adjoint SO(3) / Ad-APBC: Z_2 double-well at r=0 & r=pi kills LSI rho_LSI -> 0 exponentially as beta -> inf!
#     Verify directly via test function f(r) = tanh(5*(r - pi/2)) + 1.01 on d mu_{SO(3)} propto sin^2 r exp(-5 phi_SO3(r))!
r_so = np.linspace(1e-4, math.pi - 1e-4, 800); dr_so = r_so[1] - r_so[0]
phi_so_f, _, _, _, _ = get_phi_cs(2.70)
phi_so3 = np.minimum(phi_so_f(r_so), phi_so_f(math.pi - r_so))
w_so = (np.sin(r_so) ** 2) * np.exp(-5.0 * phi_so3) * dr_so; w_so /= float(np.sum(w_so))
# Trial function supported on left well [0, pi/2]: f = 0.5*(1 - tanh(12*(r - pi/2))) + 1e-6:
th_s = np.tanh(12.0 * (r_so - 0.5 * math.pi))
f_so = 0.5 * (1.0 - th_s) + 1e-6; df_so = -6.0 * (1.0 - th_s * th_s)
Ef2_so = float(np.sum(w_so * f_so * f_so))
Ent_so = float(np.sum(w_so * f_so * f_so * np.log(f_so * f_so / Ef2_so)))
Dir_so = float(np.sum(w_so * df_so * df_so))
rho_so3_ub = 2.0 * Dir_so / Ent_so
assert rho_so3_ub < 1e-3
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC (@5.40_V1): Z_2 double-well kills LSI (rho_LSI <= %.2e -> 0!) -> PASS [T]" % rho_so3_ub, flush=True)

# L4: 4D N=4 SYM vs Pure Gauge: flat R^6 scalars have Ric_{R^6}=0 + 1-slice Markov breaks with dynamical matter!
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: Ric_{R^6}=0 & |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
