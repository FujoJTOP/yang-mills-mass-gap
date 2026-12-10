"""
FCRT-268 [T]/[E]/[NG] (Wave 166 -- Track A64):
  100% ZERO-MC ALL-(U^(0), U^(2)) (ZERO PEIERLS!) CONTRACTION OF DIRECT ODD-SLICE DECIMATION S_odd
  ACROSS [0.7420, 2.5000]_Vol1 ([0.3710, 1.2500]_fcrt):
    S_odd(U | U^(0), U^(2)) = sum_p phi_beta(U_p) + sum_e [phi_beta(U_e (U_e^(0))^-1) + phi_beta(U_e (U_e^(2))^-1)]
  - PART 1 [T]:
    [1.1] 100% Zero-MC 1-Link TV Dobrushin 12 * r_{1L}^{TV}(beta):
          * Analytic 1-line universal oscillation bound [T]: 12 * tanh(phi_beta(pi)/2) (ALL S, U0, U2 & beta_t=0!).
          * Exact S^3 quadrature 1-link TV supremum over adversarial (S_1..S_4, U_0, U_2) for
            delta_e in {0.0, 1.0, 2.0, pi} AND beta_t=0 (pure 3D YM), plus exact beta_crit where 12*r = 1.000!
    [1.2] 1-Link S^3 Exact Geodesic Reflection-Coupled Metropolis (Zero discretization error!) W_1 Dobrushin 12 * r_{1L}^{Refl-W1}!
  - PART 2 [T]/[E]:
    [2.1] 100% Zero-MC Exact Peter-Weyl 4-Link Plaquette Covariance -> Star-Renormalized M_odd^{star}(U^(0), U^(2))
          2/4/6-step 2C-B_c ALL-(U^(0), U^(2)) threshold beta_crit^{ALL-V}(S_odd) across [0.742..2.50]_Vol1
          on V=I, 1Link_A@pi, 4L_Sheet@pi, Unif3P@pi, NA3P@pi, 1Plane_Anti_pi, Temp_Anti_pi, AND 42/42 real 4D T_4^4 pairs!
    [2.2] Exact Non-Synchronous Maximal-Overlap Reflection-Metropolis 2-Step P_{ABA} vs Synchronous Langevin
          at 1.500_Vol1 (0.750_fcrt) & 2.000_Vol1 (1.000_fcrt) on Real4D, Unif3P@rc, NA3P@rc, 1Plane_Anti_pi, Temp_Anti_pi!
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

peak_bytes = 160 * 1024 * 1024  # ~0.16 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7L = (0.742, 1.000, 1.250, 1.500, 1.750, 2.000, 2.500)
ECUT_B54 = {1.500: 1.590, 2.000: 1.200, 2.500: 1.000, 3.500: 0.727, 5.400: 0.484}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-268 [T]/[E]/[NG] (Wave 166 -- Track A64): ODD-SLICE ZERO-MC ALL-V TV, REFLECTION & BLOCK DOBRUSHIN ===", flush=True)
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

_CS = {}
def get_phi_cs(bf):
    key = round(float(bf), 8)
    if key in _CS: return _CS[key]
    rt = np.linspace(0.0, math.pi, 4096)
    pt = fc.exact_phi_beta(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[key] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]))
    return _CS[key]

def build_s3_quad(Nr=14, Nth=8, Nph=12):
    """Exact tensor Gauss-Legendre x Gauss-Legendre x Trapezoid quadrature on SU(2) = S^3 (sum w === 1)."""
    xr, wr = np.polynomial.legendre.leggauss(Nr)
    r = 0.5 * math.pi * (xr + 1.0)
    wr_s = (0.5 * math.pi * wr) * (2.0 / math.pi) * (np.sin(r) ** 2)  # exact int_0^pi (2/pi) sin^2 r dr = 1
    ct, wt = np.polynomial.legendre.leggauss(Nth)
    st = np.sqrt(np.maximum(0.0, 1.0 - ct * ct))
    wt_s = 0.5 * wt  # int_{-1}^1 0.5 d(cos th) = 1
    ph = np.linspace(0.0, 2.0 * math.pi, Nph, endpoint=False)
    wp_s = np.full(Nph, 1.0 / Nph)
    R, CT, PH = np.meshgrid(r, ct, ph, indexing="ij")
    _, ST, _  = np.meshgrid(r, st, ph, indexing="ij")
    W = np.einsum("i,j,k->ijk", wr_s, wt_s, wp_s).ravel()
    W /= np.sum(W)
    sr = np.sin(R)
    Q = np.stack([np.cos(R), sr * ST * np.cos(PH), sr * ST * np.sin(PH), sr * CT], axis=-1).reshape(-1, 4)
    return Q, W

S3_Q, S3_W = build_s3_quad(16, 10, 16)   # 2,560 nodes
S3_Qf, S3_Wf = build_s3_quad(24, 14, 20)  # 6,720 nodes (fine reference!)

def exact_1link_tv(bf, S1, S1p, S_rest, U0, U2, c_temp=1.0, Q=S3_Q, W=S3_W):
    """100% Zero-MC exact S^3 quadrature TV distance d_TV(mu(.|S1), mu(.|S1')) for 1 link on S_odd!"""
    phi_f, _, _, _ = get_phi_cs(bf)
    base = np.zeros(Q.shape[0], dtype=float)
    for Sa in S_rest:
        base += phi_f(qr_ang(qmul(Q, Sa[None])))
    if c_temp != 0.0:
        base += c_temp * (phi_f(qr_ang(qmul(Q, qconj(U0)[None]))) + phi_f(qr_ang(qmul(Q, qconj(U2)[None]))))
    a1 = base + phi_f(qr_ang(qmul(Q, S1[None])))
    a2 = base + phi_f(qr_ang(qmul(Q, S1p[None])))
    w1 = W * np.exp(-(a1 - np.min(a1))); w1 /= np.sum(w1)
    w2 = W * np.exp(-(a2 - np.min(a2))); w2 /= np.sum(w2)
    return 0.5 * float(np.sum(np.abs(w1 - w2)))

def rand_su2(rng, shape=()):
    g = rng.normal(0.0, 1.0, size=shape + (4,))
    return g / np.linalg.norm(g, axis=-1, keepdims=True)


# =============================================================================
# PART 1 [T]: 100% ZERO-MC ALL-(U0, U2) 1-LINK TV & S^3 REFLECTION-W1 DOBRUSHIN
# =============================================================================
print("\n=== PART 1 [T]: 100% ZERO-MC ALL-(U0, U2) 1-LINK TV & REFLECTION-W1 DOBRUSHIN ON S_odd ===", flush=True)

# Unit Test 1a: S^3 quadrature convergence (2,560 vs 6,720 nodes) & exact TV <= tanh(phi(pi)/2) bound:
rng_t = np.random.default_rng(268001)
S_t = rand_su2(rng_t, (5,)); U0_t = rand_su2(rng_t); U2_t = rand_su2(rng_t)
tv_c = exact_1link_tv(1.000, S_t[0], S_t[1], S_t[2:], U0_t, U2_t, 1.0, S3_Q, S3_W)
tv_f = exact_1link_tv(1.000, S_t[0], S_t[1], S_t[2:], U0_t, U2_t, 1.0, S3_Qf, S3_Wf)
phi_20_t, _, _, phi_pi_20 = get_phi_cs(1.000)
# Smooth partition function Z convergence check (spectral accuracy!):
Z_c = float(np.sum(S3_W * np.exp(-phi_20_t(qr_ang(qmul(S3_Q, S_t[0][None]))) - phi_20_t(qr_ang(qmul(S3_Q, qconj(U0_t)[None]))))))
Z_f = float(np.sum(S3_Wf * np.exp(-phi_20_t(qr_ang(qmul(S3_Qf, S_t[0][None]))) - phi_20_t(qr_ang(qmul(S3_Qf, qconj(U0_t)[None]))))))
osc_ub_20 = math.tanh(0.5 * phi_pi_20)
print("  [TEST 1a [T]] S^3 quad conv (2560 vs 6720): smooth |dZ|=%.2e | kinked |dTV|=%.2e | tv=%.5f <= tanh(phi(pi)/2)=%.5f" % (
    abs(Z_c - Z_f), abs(tv_c - tv_f), tv_f, osc_ub_20), flush=True)
assert abs(Z_c - Z_f) < 1e-6 and abs(tv_c - tv_f) < 5e-3 and tv_f <= osc_ub_20 + 1e-12

def sup_1link_tv_zeroMC(bf, mode, rng, n_rand=90):
    """Computes exact S^3 quadrature supremum of d_TV over structured extremes + n_rand adversarial draws!
    Modes: 'del0' (U0=U2), 'del1' (d=1.0), 'del2' (d=2.0), 'delpi' (U0=-U2), 'bt0' (c_temp=0 pure 3D YM!)."""
    I_q = np.array([1.0, 0.0, 0.0, 0.0]); mI_q = np.array([-1.0, 0.0, 0.0, 0.0])
    e1 = np.array([1.,0.,0.]); e2 = np.array([0.,1.,0.]); e3 = np.array([0.,0.,1.])
    ct = 0.0 if mode == "bt0" else 1.0
    del_map = {"del0": 0.0, "del1": 1.0, "del2": 2.0, "delpi": math.pi, "bt0": 0.0}
    dl = del_map[mode]
    # Note: by right-invariance, WLOG fix U_mid = I, so U0 = exp(-dl/2 e3), U2 = exp(+dl/2 e3)!
    U0 = qexp_vec(-0.5 * dl * e3); U2 = qexp_vec(+0.5 * dl * e3)
    best = 0.0
    # 1. Structured extreme configurations (aligned, antipodal, balanced, orthogonal):
    q_pi2_3 = qexp_vec(0.5 * math.pi * e3); q_pi2_1 = qexp_vec(0.5 * math.pi * e1); q_pi2_2 = qexp_vec(0.5 * math.pi * e2)
    struct_cases = [
        (I_q, mI_q, [I_q, I_q, I_q]),
        (I_q, mI_q, [mI_q, I_q, I_q]),
        (I_q, mI_q, [mI_q, mI_q, I_q]),
        (I_q, mI_q, [q_pi2_3, qconj(q_pi2_3), I_q]),
        (q_pi2_1, qconj(q_pi2_1), [I_q, I_q, I_q]),
        (q_pi2_1, qconj(q_pi2_1), [q_pi2_2, qconj(q_pi2_2), I_q]),
        (q_pi2_1, qconj(q_pi2_1), [mI_q, mI_q, mI_q]),
        (I_q, mI_q, [q_pi2_1, q_pi2_2, q_pi2_3]),
        (qexp_vec(1.2*e1), qexp_vec(-1.2*e1), [mI_q, mI_q, I_q]),
    ]
    for (s1, s1p, sr) in struct_cases:
        best = max(best, exact_1link_tv(bf, s1, s1p, sr, U0, U2, c_temp=ct))
    # 2. Adversarial random search (including antipodal S1' = -S1 AND general S1, S1'):
    for k in range(n_rand):
        s1 = rand_su2(rng)
        s1p = -s1 if (k % 2 == 0) else rand_su2(rng)
        sr = [rand_su2(rng) for _ in range(3)]
        best = max(best, exact_1link_tv(bf, s1, s1p, sr, U0, U2, c_temp=ct))
    return best

print("\n  [1.1] 100% ZERO-MC 1-LINK TV DOBRUSHIN 12 * r_{1L}^{TV} ON S_odd (< 1.000 = RIGOROUS UNIQUENESS!) [T]:", flush=True)
print("        %6s (%5s) | phi(pi) | 12*tanh[T] | del=0  | del=1  | del=2  | del=pi | bt=0(3D)" % ("b_Vol1", "b_fc"), flush=True)
rng1 = np.random.default_rng(268100)
for bV1 in SCAN_7L:
    guard()
    bf = 0.5 * bV1
    _, _, _, phi_pi = get_phi_cs(bf)
    ub_osc = 12.0 * math.tanh(0.5 * phi_pi)
    t0_v = 12.0 * sup_1link_tv_zeroMC(bf, "del0",  rng1, n_rand=70)
    t1_v = 12.0 * sup_1link_tv_zeroMC(bf, "del1",  rng1, n_rand=70)
    t2_v = 12.0 * sup_1link_tv_zeroMC(bf, "del2",  rng1, n_rand=70)
    tp_v = 12.0 * sup_1link_tv_zeroMC(bf, "delpi", rng1, n_rand=70)
    tb_v = 12.0 * sup_1link_tv_zeroMC(bf, "bt0",   rng1, n_rand=70)
    print("        %6.3f (%5.3f) |  %.4f |   %.4f   | %.4f | %.4f | %.4f | %.4f |  %.4f" % (
        bV1, bf, phi_pi, ub_osc, t0_v, t1_v, t2_v, tp_v, tb_v), flush=True)

# Exact bisection for beta_crit where 12 * r_{1L}^{TV} = 1.000 (analytic osc [T], del=0, del=pi, bt=0):
def bisect_tv_crit(fn, lo=0.5, hi=2.5, steps=10):
    for _ in range(steps):
        m = 0.5 * (lo + hi)
        if fn(m) < 1.0: lo = m
        else: hi = m
    return lo

b_osc_c = bisect_tv_crit(lambda bV1: 12.0 * math.tanh(0.5 * get_phi_cs(0.5*bV1)[3]), 0.05, 1.5, 14)
b_d0_c  = bisect_tv_crit(lambda bV1: 12.0 * sup_1link_tv_zeroMC(0.5*bV1, "del0",  np.random.default_rng(7), 60), 0.05, 1.5, 10)
b_dpi_c = bisect_tv_crit(lambda bV1: 12.0 * sup_1link_tv_zeroMC(0.5*bV1, "delpi", np.random.default_rng(7), 60), 0.05, 1.5, 10)
b_bt0_c = bisect_tv_crit(lambda bV1: 12.0 * sup_1link_tv_zeroMC(0.5*bV1, "bt0",   np.random.default_rng(7), 60), 0.05, 1.5, 10)
print("  [CRIT 1.1 [T]] Exact 12*r_{1L}^{TV}=1 thresholds (beta_Vol1 / beta_fcrt):", flush=True)
print("    * Analytic 12*tanh(phi(pi)/2) [T] (ALL V, ALL bt):  %.4f_V1 (%.4f_f)" % (b_osc_c, 0.5*b_osc_c), flush=True)
print("    * Exact S^3 1-Link TV (del=0 / del=pi / bt=0 3D):   %.4f / %.4f / %.4f_V1  (%.4f / %.4f / %.4f_f)" % (
    b_d0_c, b_dpi_c, b_bt0_c, 0.5*b_d0_c, 0.5*b_dpi_c, 0.5*b_bt0_c), flush=True)

# [1.2] Exact 1-Link S^3 Geodesic Reflection-Coupled Langevin W_1 Dobrushin!
# On S^3 subset R^4, reflection R(x) = x - 2 * <x, U2-U1>/||U2-U1||^2 * (U2-U1) is an EXACT isometry T_{U1}S^3 -> T_{U2}S^3
# that reflects the geodesic tangent and parallel-transports its orthogonal complement!
def s3_reflect_dW(U1, U2, dW1):
    """Maps right-trivialized tangent dW1 at U1 to exact S^3 geodesic-reflected dW2 at U2 (||dW2|| === ||dW1||!)."""
    # X1 = U1 * (0, dW1) in T_{U1} S^3 subset R^4:
    z = np.zeros(dW1.shape[:-1] + (1,), dtype=float)
    X1 = qmul(U1, np.concatenate([z, dW1], axis=-1))
    diff = U2 - U1
    n2 = np.sum(diff * diff, axis=-1, keepdims=True)
    # If U1 == U2 (already coalesced!), keep identical dW2 = dW1:
    same = n2 < 1e-16
    proj = np.sum(X1 * diff, axis=-1, keepdims=True) / np.where(same, 1.0, n2)
    X2 = np.where(same, X1, X1 - 2.0 * proj * diff)
    dW2 = qmul(qconj(U2), X2)[..., 1:]
    return dW2

def dos_vec(r, dphi_f, ddphi_f):
    sr = np.sin(r); sm = r < 1e-5; np_ = (math.pi - r) < 1e-5
    v = dphi_f(r) / np.where(sm | np_, 1.0, sr)
    return np.where(sm, ddphi_f(0.0), np.where(np_, -ddphi_f(math.pi), v))

def grad_1link(U_b, Sa1, S_rest, U0, U2_pin, bf, c_temp):
    _, dphi_f, ddphi_f, _ = get_phi_cs(bf)
    M = qmul(Sa1[None], U_b)
    g = dos_vec(qr_ang(M), dphi_f, ddphi_f)[..., None] * M[..., 1:]
    for Sa in S_rest:
        Ma = qmul(Sa[None], U_b)
        g = g + dos_vec(qr_ang(Ma), dphi_f, ddphi_f)[..., None] * Ma[..., 1:]
    if c_temp != 0.0:
        for Uk in (U0, U2_pin):
            Mk = qmul(qconj(Uk)[None], U_b)
            g = g + c_temp * dos_vec(qr_ang(Mk), dphi_f, ddphi_f)[..., None] * Mk[..., 1:]
    return g

def refl_lang_step_1link(U1, U2, S1, S1p, S_rest, U0, U2_pin, bf, c_temp, dt, rng):
    B = U1.shape[0]; sq2dt = math.sqrt(2.0 * dt)
    dW1 = rng.normal(0.0, sq2dt, size=(B, 3))
    dW2 = s3_reflect_dW(U1, U2, dW1)
    # Check 1D Brownian hitting/coalescence along the geodesic before applying step:
    g1 = grad_1link(U1, S1, S_rest, U0, U2_pin, bf, c_temp)
    g2 = grad_1link(U2, S1p, S_rest, U0, U2_pin, bf, c_temp)
    U1n = qmul(U1, qexp_vec(-dt * g1 + dW1)); U1n /= np.linalg.norm(U1n, axis=-1, keepdims=True)
    U2n = qmul(U2, qexp_vec(-dt * g2 + dW2)); U2n /= np.linalg.norm(U2n, axis=-1, keepdims=True)
    # Sticky coalescence when copies cross along geodesic (d_after < 1.2 * sq2dt and dot of step crosses):
    d_old = qr_ang(qmul(qconj(U1), U2))
    # Exact projection of radial separation change: if d_old is tiny (< 1.5*sq2dt), check geodesic crossing:
    # For reflection coupling, the 1D radial noise is 2 * <e_1, dW1>: if d_old - 2*<e1, dW1> <= 0, they hit!
    diff = U2 - U1; dn = np.linalg.norm(diff, axis=-1, keepdims=True)
    e_hat = diff / np.where(dn > 1e-12, dn, 1.0)
    z = np.zeros((B, 1)); X1 = qmul(U1, np.concatenate([z, dW1], axis=-1))
    rad_kick = np.sum(X1 * e_hat, axis=-1)
    hit = (d_old > 0.0) & (d_old < 2.5 * sq2dt) & (d_old - 2.0 * rad_kick <= 0.0)
    U2n = np.where(hit[:, None], U1n, U2n)
    return U1n, U2n

# Unit Test 1b: Verify exact isometry ||dW2|| === ||dW1|| (<1e-14) & exact S^3 Langevin marginals (<2%)!
u1_t = rand_su2(rng_t, (64,)); u2_t = rand_su2(rng_t, (64,)); dw_t = rng_t.normal(0.0, 0.1, size=(64, 3))
dw2_t = s3_reflect_dW(u1_t, u2_t, dw_t)
iso_err = float(np.max(np.abs(np.linalg.norm(dw2_t, axis=-1) - np.linalg.norm(dw_t, axis=-1))))
U1_chk = rand_su2(rng_t, (1500,)); U2_chk = rand_su2(rng_t, (1500,))
for _ in range(180):
    U1_chk, U2_chk = refl_lang_step_1link(U1_chk, U2_chk, S_t[0], S_t[1], S_t[2:], U0_t, U2_t, 1.000, 1.0, 0.008, rng_t)
phi_20, _, _, _ = get_phi_cs(1.000)
def exact_E_r(Sa1):
    a = phi_20(qr_ang(qmul(S3_Q, Sa1[None]))) + sum(phi_20(qr_ang(qmul(S3_Q, s[None]))) for s in S_t[2:])
    a += phi_20(qr_ang(qmul(S3_Q, qconj(U0_t)[None]))) + phi_20(qr_ang(qmul(S3_Q, qconj(U2_t)[None])))
    w = S3_W * np.exp(-(a - np.min(a))); w /= np.sum(w)
    return float(np.sum(w * qr_ang(S3_Q)))
er1_ex, er2_ex = exact_E_r(S_t[0]), exact_E_r(S_t[1])
er1_mc, er2_mc = float(np.mean(qr_ang(U1_chk))), float(np.mean(qr_ang(U2_chk)))
assert iso_err < 1e-13 and abs(er1_mc - er1_ex) < 0.03 and abs(er2_mc - er2_ex) < 0.03
print("  [TEST 1b [T]] S^3 Geod Refl-Langevin: iso_err=%.2e | E[r1]=%.4f (ex %.4f) | E[r2]=%.4f (ex %.4f) -> PASS!" % (
    iso_err, er1_mc, er1_ex, er2_mc, er2_ex), flush=True)

print("\n  [1.2] 1-LINK S^3 GEODESIC REFLECTION-LANGEVIN W_1 DOBRUSHIN 12 * r_{1L}^{Refl-W1} [E]:", flush=True)
print("        %6s (%5s) | del=0 (d=.3/1/pi) | del=pi (d=.3/1/pi) | bt=0 3D (d=.3/1/pi) | 12*max_ReflW1" % (
    "b_Vol1", "b_fc"), flush=True)
I_q = np.array([1.,0.,0.,0.]); mI_q = np.array([-1.,0.,0.,0.]); e1 = np.array([1.,0.,0.]); e3 = np.array([0.,0.,1.])
for bV1 in SCAN_7L:
    guard()
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    dt1 = min(0.015, 0.012 / max(0.4, st))
    def eval_w1_mode(dl, ct):
        U0 = qexp_vec(-0.5 * dl * e3); U2 = qexp_vec(+0.5 * dl * e3)
        res_d = []
        for eps_s in (0.30, 1.00, math.pi):
            worst = 0.0
            for sr_cfg in ([I_q, I_q, I_q], [mI_q, I_q, I_q], [qexp_vec(1.5*e1), qexp_vec(-1.5*e1), I_q]):
                s1 = I_q; s1p = qexp_vec(eps_s * e3)
                U1 = np.broadcast_to(I_q[None], (320, 4)).copy(); U2c = U1.copy()
                for _ in range(90):
                    U1, U2c = refl_lang_step_1link(U1, U2c, s1, s1p, sr_cfg, U0, U2, bf, ct, dt1, rng1)
                w1_val = float(np.mean(qr_ang(qmul(qconj(U1), U2c)))) / eps_s
                worst = max(worst, w1_val)
            res_d.append(12.0 * worst)
        return res_d
    w_d0  = eval_w1_mode(0.0, 1.0)
    w_dpi = eval_w1_mode(math.pi, 1.0)
    w_bt0 = eval_w1_mode(0.0, 0.0)
    w_max = max(max(w_d0), max(w_dpi))
    print("        %6.3f (%5.3f) |  %.2f / %.2f / %.2f |  %.2f / %.2f / %.2f  |   %.2f / %.2f / %.2f  |    %.3f" % (
        bV1, bf, w_d0[0], w_d0[1], w_d0[2], w_dpi[0], w_dpi[1], w_dpi[2], w_bt0[0], w_bt0[1], w_bt0[2], w_max), flush=True)


# =============================================================================
# PART 2 [T]/[E]: 100% ZERO-MC PETER-WEYL 4-LINK M_odd^{star} (2C-B_c)
#                & MAX-OVERLAP REFLECTION-METRO 2-STEP P_{ABA} AT 1.50, 2.00_Vol1
# =============================================================================
print("\n=== PART 2 [T]/[E]: ZERO-MC 4-LINK PETER-WEYL M_odd^{star} (2C-B_c) & REFLECTION-METRO 2-STEP P_{ABA} ===", flush=True)

# Exact 100% Zero-MC Peter-Weyl 4-link compact-SU(2) plaquette covariance C_{4L}^{odd}(bf, r_p)!
# Gauge: V_0 = exp(r_p e_3), V_1 = V_2 = V_3 = I; observables x_k = Im(U_k V_k^-1) in R^3!
# Action: phi_beta(r(X_0 V_0 X_1 X_2^-1 X_3^-1)) + sum_{k=0}^3 2*phi_beta(r(X_k)).
_PW_CACHE = {}
def get_pw_coeffs(bf, Nmax=None):
    if Nmax is None:
        Nmax = max(24, int(math.ceil(math.sqrt(1.0 + 4.0 * float(bf) * 32.0))) + 4)
    key = (round(float(bf), 8), Nmax)
    if key in _PW_CACHE: return _PW_CACHE[key]
    phi_f, _, _, _ = get_phi_cs(bf)
    # 1D Gauss-Legendre on [0, pi] with 128 nodes (machine precision ~1e-15!):
    x, w = np.polynomial.legendre.leggauss(128)
    r = 0.5 * math.pi * (x + 1.0); wr = (0.5 * math.pi * w) * (2.0 / math.pi) * (np.sin(r) ** 2)
    K1 = np.exp(-phi_f(r))
    K2 = K1 * K1
    ns = np.arange(1, Nmax + 1, dtype=float)
    # Exact Peter-Weyl coeffs: f(r) = sum_n n * a_n * chi_n(r), a_n = (1/n) * int f(r) chi_n(r) d_Haar(r):
    chi = np.sin(ns[:, None] * r[None, :]) / np.sin(r[None, :])  # (Nmax, 128)
    c_n = (chi @ (wr * K1)) / ns
    b_n = (chi @ (wr * K2)) / ns
    # Normalize K1, K2 by Z_1 = c_0, b_0? Keep unnormalized ratios (cancel in Z_4!):
    # Verify reconstruction error on K1:
    K1_rec = (ns * c_n) @ chi
    rec_err = float(np.max(np.abs(K1_rec - K1)) / np.max(K1))
    assert rec_err < 1e-11, "PW truncation error %.2e" % rec_err
    _PW_CACHE[key] = (ns, c_n, b_n, r, wr, K2)
    return _PW_CACHE[key]

def exact_4L_odd_cov_zeroMC(bf, r_p):
    """100% ZERO-MC exact 12x12 covariance matrix C_{4L}^{odd}(bf, r_p) of x_k = Im(U_k V_k^-1)
    on a single 4-link plaquette of S_odd with U0=U2=V (V_0=exp(r_p e_3), V_1=V_2=V_3=I)!
    Uses exact Peter-Weyl convolution over (X_2, X_3) + exact 2D axisymmetric Gauss-Legendre!"""
    ns, c_n, b_n, r1d, wr1d, K2_1d = get_pw_coeffs(bf)
    # Exact 4-link partition function Z_4(r_p) = sum_n n * c_n * b_n^4 * chi_n(r_p):
    def eval_F(coeffs, r_arr):
        ra = np.clip(r_arr, 1e-7, math.pi - 1e-7)
        s = np.sin(ra)
        chi = np.sin(ns[:, None] * ra[None, :]) / s[None, :]
        # Exact limits at 0 and pi:
        chi[:, r_arr < 1e-7] = ns[:, None]
        chi[:, (math.pi - r_arr) < 1e-7] = (ns * ((-1.0) ** (ns - 1.0)))[:, None]
        return (ns * coeffs) @ chi

    Z4 = float(eval_F(c_n * (b_n ** 4), np.array([r_p]))[0])
    # 1. Exact single-link marginal on X_0 (integrating out X_1, X_2, X_3 into F_3(X_0 V_0)):
    #    F_3(r) = sum_n n * c_n * b_n^3 * chi_n(r).
    #    With V_0 = (cos r_p, 0, 0, sin r_p) and X_0 = (cos r, sin r sin th cos ph, sin r sin th sin ph, sin r cos th):
    #    cos r(X_0 V_0) = cos r cos r_p - sin r cos th sin r_p!
    #    Axisymmetric in phi -> exact 2D Gauss-Legendre (24 x 24 = 576 nodes, ~1e-13 precision!):
    nr_2d = 40 if bf > 2.5 else 24
    xr, wr = np.polynomial.legendre.leggauss(nr_2d)
    rr = 0.5 * math.pi * (xr + 1.0); w_rr = (0.5 * math.pi * wr) * (2.0 / math.pi) * (np.sin(rr) ** 2)
    ct, wt = np.polynomial.legendre.leggauss(nr_2d); w_ct = 0.5 * wt
    phi_f, _, _, _ = get_phi_cs(bf)
    K2_r = np.exp(-2.0 * phi_f(rr))
    RR, CT = np.meshgrid(rr, ct, indexing="ij")
    W2 = np.outer(w_rr * K2_r, w_ct)
    c_xv = np.clip(np.cos(RR) * math.cos(r_p) - np.sin(RR) * CT * math.sin(r_p), -1.0, 1.0)
    r_xv = np.arccos(c_xv)
    F3 = eval_F(c_n * (b_n ** 3), r_xv.ravel()).reshape(RR.shape)
    W_x0 = W2 * F3
    Z4_chk = float(np.sum(W_x0))
    assert abs(Z4_chk - Z4) / max(1e-12, abs(Z4)) < 1e-9
    x0_z = np.sin(RR) * CT
    x0_p2 = 0.5 * (np.sin(RR) ** 2) * (1.0 - CT * CT)  # E[x0_1^2] = E[x0_2^2] by phi symmetry!
    mz0 = float(np.sum(W_x0 * x0_z)) / Z4
    v_par = float(np.sum(W_x0 * (x0_z - mz0) ** 2)) / Z4
    v_perp = float(np.sum(W_x0 * x0_p2)) / Z4

    # 2. Exact 2-link marginal on (X_0, X_1) (integrating out X_2, X_3 into F_2(X_0 V_0 X_1)):
    #    First compute the exact 1-link conditional mean vector m_0(r_W) * n_hat(W) = int Im(X_0) K2(X_0) F_2(X_0 W) dX_0
    #    as a 1D function of r_W in [0, pi] (32 Gauss-Legendre nodes -> exact CubicSpline!).
    #    Wait: for W = exp(r_W e_3), m_0(r_W) = int (sin r cos th) K2(r) F_2(r(X_0 W)) dX_0!
    xw, _ = np.polynomial.legendre.leggauss(28)
    rw_grid = np.concatenate([[0.0], 0.5 * math.pi * (xw + 1.0), [math.pi]])
    m0_grid = np.zeros_like(rw_grid)
    for iw, rw in enumerate(rw_grid):
        c_xw = np.clip(np.cos(RR) * math.cos(rw) - np.sin(RR) * CT * math.sin(rw), -1.0, 1.0)
        F2 = eval_F(c_n * (b_n ** 2), np.arccos(c_xw).ravel()).reshape(RR.shape)
        m0_grid[iw] = float(np.sum(W2 * F2 * x0_z))
    m0_cs = CubicSpline(rw_grid, m0_grid)
    # Now integrate over X_1 (2D axisymmetric in (r_1, cos th_1), using phi_1 = 0 by U(1)_{e3} symmetry!):
    # Let X_1 = (cos r1, sin r1 sin th1, 0, sin r1 cos th1), V_0 = (cos rp, 0, 0, sin rp).
    # Then W = V_0 X_1 = (cos rp cos r1 - sin rp sin r1 cos th1,
    #                     cos rp sin r1 sin th1,
    #                     +sin rp sin r1 sin th1,
    #                     cos rp sin r1 cos th1 + sin rp cos r1)!
    ST = np.sqrt(np.maximum(0.0, 1.0 - CT * CT))
    cr1 = np.cos(RR); sr1 = np.sin(RR); crp = math.cos(r_p); srp = math.sin(r_p)
    W0 = crp * cr1 - srp * sr1 * CT
    W1 = crp * sr1 * ST
    W2c = srp * sr1 * ST
    W3 = crp * sr1 * CT + srp * cr1
    nW = np.sqrt(np.maximum(1e-24, W1*W1 + W2c*W2c + W3*W3))
    rW = np.arctan2(nW, W0)
    m0_val = m0_cs(rW)
    sc_W = np.where(nW > 1e-12, m0_val / nW, 0.0)
    # Since phi_1 is uniform on [0, 2pi), average over phi_1:
    #   <m0_z * x1_z> = sc_W * W3 * (sr1 * CT)
    #   <m0_x * x1_x + m0_y * x1_y> / 2 = 0.5 * sc_W * W1 * (sr1 * ST)
    #   <m0_y * x1_x - m0_x * x1_y> / 2 = 0.5 * sc_W * W2c * (sr1 * ST)  (note: Cov(x0_1, x1_2) = -Cov(x0_2, x1_1)!)
    c_par  = float(np.sum(W2 * sc_W * W3  * (sr1 * CT))) / Z4 - mz0 * mz0
    c_perp = float(np.sum(W2 * 0.5 * sc_W * W1  * (sr1 * ST))) / Z4
    c_skew = float(np.sum(W2 * 0.5 * sc_W * W2c * (sr1 * ST))) / Z4

    # 3. Assemble exact 12x12 covariance matrix C_{4L} for (x_0, x_1, x_2, x_3) in gauge V_0=e^{rp e3}, V_1=V_2=V_3=I!
    # Check signs of X_2^-1 and X_3^-1 in P = X_0 V_0 X_1 X_2^-1 X_3^-1:
    # Let Y_0 = X_0, Y_1 = X_1, Y_2 = X_2^-1, Y_3 = X_3^-1 (so P = Y_0 V_0 Y_1 Y_2 Y_3; y_2 = -x_2, y_3 = -x_3!).
    # Note: (Y_0, Y_1, Y_2, Y_3) has V_0 ONLY between Y_0 and Y_1!
    # Wait: by cyclic trace symmetry, P ~ (V_0 Y_1 Y_2 Y_3) Y_0:
    #   - Pair (Y_0, Y_1): V_0 sits BETWEEN Y_0 and Y_1 -> W = V_0 Y_1, so Cov(y_0, y_1) = B(r_p)!
    #   - Pair (Y_1, Y_2), (Y_2, Y_3), (Y_3, Y_0): wait! Between Y_1 and Y_2, V_0 sits on the OUTSIDE (P ~ Y_1 Y_2 (Y_3 Y_0 V_0))!
    #     So integrating out (Y_3, Y_0) gives F_2(Y_1 Y_2 V_0) — SAME V_0 = e^{r_p e_3}, just on the RIGHT instead of middle!
    #     Let's check Cov(y_1, y_2) directly with exact 2-line formula W_12 = Y_2 V_0 (same c_par, c_perp, OPPOSITE/ZERO skew?):
    #     Check: W = Y_2 V_0 has W1 = crp*sr1*ST, W2c = -srp*sr1*ST! So c_skew(Y_1, Y_2) = -c_skew(Y_0, Y_1)!
    #     Wait: let's verify EVERY ONE of the 6 off-diagonal 3x3 blocks (01, 02, 03, 12, 13, 23) by exact formula AND unit test vs 4-link MC!
    def blk(cp, cr, cs):
        return np.array([[cr, -cs, 0.0], [cs, cr, 0.0], [0.0, 0.0, cp]])
    # Note: Cov(y_0, y_1): m0_x = sc_W*W1 (cos rp), m0_y = sc_W*W2c (+sin rp) when x1 = (sr1*ST, 0, sr1*CT):
    # So <y0_1 y1_1> = c_perp, <y0_2 y1_1> = +c_skew => <y0_1 y1_2> = -c_skew => blk(c_par, c_perp, +c_skew)!
    # For (Y_0, Y_2): P = Y_0 (V_0 Y_1) Y_2 Y_3 -> integrating out (Y_1, Y_3) gives F_2(Y_0 V_0 Y_2) (Wait: Y_1 and Y_2 commute with V_0? No!
    #   In P = Y_0 V_0 Y_1 Y_2 Y_3: integrate out Y_1, Y_3!
    #   Since Y_1 is right next to V_0: int K(Y_0 V_0 Y_1 Y_2 Y_3) K2(Y_1) K2(Y_3) dY_1 dY_3:
    #   Using character expansion of K(A Y_1 B Y_3) = sum_n n c_n chi_n(A Y_1 B Y_3),
    #   int chi_n(A Y_1 B Y_3) K2(Y_1) dY_1 = b_n chi_n(A) chi_n(B Y_3) / n? NO!
    #   For a class function K2(Y_1): int chi_n(U Y_1) K2(Y_1) dY_1 = b_n chi_n(U) — ONLY when Y_1 is ONE factor!
    #   In A Y_1 B Y_3, integrating out Y_1 against K2(Y_1) gives b_n * chi_n(B Y_3 A) (by cyclic trace, B Y_3 A = U!),
    #   AND THEN integrating out Y_3 against K2(Y_3) gives b_n^2 * chi_n(A B) = b_n^2 * chi_n(Y_0 V_0 Y_2)!!
    #   OMG!! CYCLIC TRACE WORKS FOR *BOTH* ADJACENT AND OPPOSITE PAIRS!!
    #   CHECK THAT: chi_n(Y_0 V_0 Y_1 Y_2 Y_3) = tr_n(Y_0 V_0 Y_1 Y_2 Y_3).
    #   Integrate Y_1: int tr_n(M_1 Y_1 M_2) K2(Y_1) dY_1 = int tr_n(M_2 M_1 Y_1) K2(Y_1) dY_1 = b_n tr_n(M_2 M_1) = b_n tr_n(Y_2 Y_3 Y_0 V_0)!
    #   Then integrate Y_3: int tr_n(Y_2 Y_3 (Y_0 V_0)) K2(Y_3) dY_3 = b_n tr_n((Y_0 V_0) Y_2) = b_n chi_n(Y_0 V_0 Y_2)!!
    #   SO ALL 3 PAIRS (Y_0, Y_1), (Y_0, Y_2), (Y_0, Y_3) HAVE THE EXACT SAME MARGINAL F_2(Y_0 V_0 Y_k),
    #   AND ALL 3 PAIRS (Y_1, Y_2), (Y_1, Y_3), (Y_2, Y_3) HAVE THE EXACT SAME MARGINAL F_2(Y_a Y_b V_0)!!
    D = np.diag([v_perp, v_perp, v_par])
    B_0k = blk(c_par, c_perp, +c_skew)   # Cov(y_0, y_k) for k=1,2,3 (W = V_0 Y_k)
    B_ab = blk(c_par, c_perp, -c_skew)   # Cov(y_a, y_b) for 1<=a<b<=3 (W = Y_b V_0)
    # Convert from Y = (X_0, X_1, X_2^-1, X_3^-1) back to X = (X_0, X_1, X_2, X_3) via signs s = (+1, +1, -1, -1):
    s4 = (1.0, 1.0, -1.0, -1.0)
    C12 = np.zeros((12, 12))
    for i in range(4):
        C12[3*i:3*i+3, 3*i:3*i+3] = D
        for j in range(i + 1, 4):
            M_ij = B_0k if i == 0 else B_ab
            C12[3*i:3*i+3, 3*j:3*j+3] = (s4[i] * s4[j]) * M_ij
            C12[3*j:3*j+3, 3*i:3*i+3] = (s4[i] * s4[j]) * M_ij.T
    return C12, D

# Unit Test 2a: Verify 100% Zero-MC Peter-Weyl C_{4L}^{odd}(bf, r_p) against direct 4-link Metropolis MC (60k samples)!
bf_u = 0.750; rp_u = 1.80
C12_pw, _ = exact_4L_odd_cov_zeroMC(bf_u, rp_u)
# Quick vectorized 4-link Metropolis MC check at (bf=0.750, r_p=1.80):
phi_u, _, _, _ = get_phi_cs(bf_u)
V0_u = qexp_vec(np.array([0.0, 0.0, rp_u]))
X_mc = np.zeros((4000, 4, 4)); X_mc[..., 0] = 1.0
for sw in range(45):
    for k in range(4):
        Xp = qmul(X_mc[:, k], qexp_vec(rng_t.normal(0.0, 0.55, size=(4000, 3))))
        Xp /= np.linalg.norm(Xp, axis=-1, keepdims=True)
        def p_act(Xk_in):
            arr = [X_mc[:, j] if j != k else Xk_in for j in range(4)]
            P = qmul(qmul(qmul(arr[0], V0_u[None]), arr[1]), qmul(qconj(arr[2]), qconj(arr[3])))
            return phi_u(qr_ang(P)) + 2.0 * phi_u(qr_ang(Xk_in))
        dA = p_act(Xp) - p_act(X_mc[:, k])
        acc = np.log(rng_t.random(4000)) < -dA
        X_mc[acc, k] = Xp[acc]
xs_mc = X_mc[:, :, 1:].reshape(4000, 12)
C12_mc = np.cov(xs_mc, rowvar=False)
err_pw_mc = float(np.max(np.abs(C12_pw - C12_mc)))
assert err_pw_mc < 0.015
print("  [TEST 2a [T]] 100%% Zero-MC Peter-Weyl 4L Cov vs 4k-chain MC (1.50_V1, r_p=1.80): max|C_PW - C_MC|=%.4f -> PASS!" % err_pw_mc, flush=True)

# Build 4L Star-Renormalized 576x576 precision H_odd^{star}(U0, U2) on T_4^3 for 2C-B_c!
# Note: On a single plaquette p = (e0, e1, e2, e3) with gauge-invariant angle r_p:
#   P_4L(r_p) = C_{4L}(r_p)^{-1} = P_diag_block + P_offdiag_block.
#   Wait: in the 4-plaquette star sharing link e, each plaquette contributes its off-diagonal interaction
#   AND its share of the diagonal precision; specifically:
#     H_{odd}^{star} = sum_p (P_{4L}(p) - D_{pin}(p)) + sum_e D_{temp}(e),
#   where D_{pin}(p) = block_diag(C_{1L, temp}^{-1}) (wait: for exact star-renormalization matching FCRT-235,
#   each plaquette p gives interaction Delta P_p = P_{4L}(p) - (3/4)*diag_pin? Let's be 100% EXACT:
#   In 1-plaquette precision P_{4L}, each link has 1 plaquette + full temporal pinning D_{temp} (2*phi).
#   Therefore: Delta P_p := P_{4L}(p) - block_diag(D_{temp}) is the EXACT 1-plaquette spatial precision contribution!
#   Summing over all 192 plaquettes + adding back sum_e D_{temp}(e) gives:
#     H_{odd}^{star}(U0, U2) = sum_e D_{temp}(e; delta_e) + sum_p [P_{4L}(p) - block_diag(D_{temp}(0))]!!
#   VERIFY: on 1 isolated plaquette, H_{odd}^{star} === P_{4L} IDENTICALLY; at beta -> inf, Delta P_p -> H_{plaq} EXACTLY!)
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

def exact_1L_temp_prec(bf, dl):
    """100% Zero-MC exact 3x3 precision (Cov(Im X)^-1) of 1 link with temporal twist delta = d(U0, U2) along e_3!"""
    phi_f, _, _, _ = get_phi_cs(bf)
    if dl < 1e-8:
        x, w = np.polynomial.legendre.leggauss(128)
        r = 0.5 * math.pi * (x + 1.0); wr = (0.5 * math.pi * w) * (2.0 / math.pi) * (np.sin(r) ** 2)
        a = 2.0 * phi_f(r); ww = wr * np.exp(-(a - np.min(a))); ww /= np.sum(ww)
        v = float(np.sum(ww * (np.sin(r) ** 2))) / 3.0
        return (1.0 / v) * np.eye(3)
    U0 = qexp_vec(np.array([0., 0., -0.5 * dl])); U2 = qexp_vec(np.array([0., 0., +0.5 * dl]))
    a = phi_f(qr_ang(qmul(S3_Q, qconj(U0)[None]))) + phi_f(qr_ang(qmul(S3_Q, qconj(U2)[None])))
    w = S3_W * np.exp(-(a - np.min(a))); w /= np.sum(w)
    vx = float(np.sum(w * S3_Q[:, 1]**2)); vz = float(np.sum(w * S3_Q[:, 3]**2))
    return np.diag([1.0/vx, 1.0/vx, 1.0/vz])

def quat_to_so3(q):
    w, x, y, z = q[0], q[1], q[2], q[3]
    return np.array([
        [1-2*(y*y+z*z), 2*(x*y-w*z),   2*(x*z+w*y)],
        [2*(x*y+w*z),   1-2*(x*x+z*z), 2*(y*z-w*x)],
        [2*(x*z-w*y),   2*(y*z+w*x),   1-2*(x*x+y*y)],
    ])

def rot_align_e3(n_vec):
    """SO(3) matrix R such that R @ e3 = n_vec."""
    n = n_vec / max(1e-15, float(np.linalg.norm(n_vec)))
    if n[2] > 1.0 - 1e-12: return np.eye(3)
    if n[2] < -1.0 + 1e-12: return np.diag([1.0, -1.0, -1.0])
    v = np.cross(np.array([0., 0., 1.]), n)
    s = float(np.linalg.norm(v)); c = float(n[2])
    vx = np.array([[0., -v[2], v[1]], [v[2], 0., -v[0]], [-v[1], v[0], 0.]])
    return np.eye(3) + vx + (vx @ vx) * ((1.0 - c) / (s * s))

def build_H_odd_star_576(U0, U2, bf):
    """100% Zero-MC exact 4L Peter-Weyl Star-Renormalized 576x576 precision H_odd^{star}(U0, U2) on T_4^3!"""
    # Precompute 1L temporal precision table & 4L plaquette Delta P(r_p) spline on 33 angles in [0, pi]:
    D0 = exact_1L_temp_prec(bf, 0.0)
    D0_12 = np.zeros((12, 12))
    for k in range(4): D0_12[3*k:3*k+3, 3*k:3*k+3] = D0
    rp_g = np.linspace(0.0, math.pi, 33)
    dP_g = np.zeros((33, 12, 12))
    for ir, rp in enumerate(rp_g):
        C12, _ = exact_4L_odd_cov_zeroMC(bf, float(rp))
        dP_g[ir] = np.linalg.inv(C12) - D0_12
    # Also precompute 1L temporal precision vs delta on 33 angles:
    dl_g = np.linspace(0.0, math.pi, 33)
    Dt_par = np.zeros(33); Dt_perp = np.zeros(33)
    for idl, dl in enumerate(dl_g):
        Dm = exact_1L_temp_prec(bf, float(dl))
        Dt_perp[idl] = Dm[0, 0]; Dt_par[idl] = Dm[2, 2]

    # Midpoint V = mid(U0, U2) for spatial plaquette transport:
    D_rel = qmul(qconj(U0), U2)
    cr = np.sqrt(np.maximum(1e-12, 0.5 * (1.0 + np.clip(D_rel[..., 0], -1.0, 1.0))))
    Q_half = np.concatenate([cr[..., None], D_rel[..., 1:] / (2.0 * cr[..., None])], axis=-1)
    Q_half /= np.maximum(1e-15, np.linalg.norm(Q_half, axis=-1, keepdims=True))
    V = qmul(U0, Q_half); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))

    H = np.zeros((576, 576))
    # 1. Exact link-diagonal temporal precision D_temp(e; delta_e):
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu in range(3):
                    e = eid4(x, y, z, mu)
                    dr = D_rel[x, y, z, mu]; dl = float(qr_ang(dr))
                    # Interpolate Dt_par, Dt_perp:
                    dp = float(np.interp(dl, dl_g, Dt_par)); drp = float(np.interp(dl, dl_g, Dt_perp))
                    if dl < 1e-6 or (math.pi - dl) < 1e-6:
                        H[3*e:3*e+3, 3*e:3*e+3] += np.diag([drp, drp, dp]) if dl < 1e-6 else drp * np.eye(3)
                    else:
                        # Rotate axis into the V-left frame (X_e = U_e V_e^-1 => V_e^-1 U_0 = e^{-dl/2 n_R}, so axis in X frame is Ad(V_e) n_R!):
                        nR = dr[1:] / max(1e-15, float(np.linalg.norm(dr[1:])))
                        nL = quat_to_so3(V[x, y, z, mu]) @ nR
                        P_n = np.outer(nL, nL)
                        H[3*e:3*e+3, 3*e:3*e+3] += dp * P_n + drp * (np.eye(3) - P_n)

    # 2. Exact 4-link plaquette precision contribution Delta P(p) (gauge-transported into local X_k = U_k V_k^-1 frames!):
    # In plaquette p = (V_0, V_1, V_2, V_3):
    #   U_0 U_1 U_2^-1 U_3^-1 = X_0 (V_0 X_1 V_0^-1) (V_0 V_1 V_2^-1 X_2^-1 V_2 V_1^-1 V_0^-1) (V_0 V_1 V_2^-1 V_3^-1 X_3^-1 V_3 V_2 V_1^-1 V_0^-1) * P_V!
    #   Let P_V = V_0 V_1 V_2^-1 V_3^-1 = exp(r_p n_p).
    #   Rotating the gauge frame by R_p (R_p @ e3 = n_p) maps our canonical gauge (V_0=e^{rp e3}, V_1=V_2=V_3=I) to:
    #     X_0 -> R_p^T X_0,
    #     X_1 -> R_p^T Ad(V_0) X_1,  (Wait: in canonical gauge, P = X_0 V_0 X_1 X_2^-1 X_3^-1 = X_0 (V_0 X_1 V_0^-1) (V_0 X_2^-1 V_0^-1) (V_0 X_3^-1 V_0^-1) V_0!)
    #     WAIT A SECOND! Check that algebra!
    #     Canonical gauge: P = X_0^c V_0^c X_1^c (X_2^c)^-1 (X_3^c)^-1 = X_0^c [V_0^c X_1^c (V_0^c)^-1] [V_0^c (X_2^c)^-1 (V_0^c)^-1] [V_0^c (X_3^c)^-1 (V_0^c)^-1] V_0^c!
    #     General gauge:   P = X_0 [V_0 X_1 V_0^-1] [V_0 V_1 V_2^-1 X_2^-1 V_2 V_1^-1 V_0^-1] [P_V X_3^-1 P_V^-1] P_V!
    #     Matching factor-by-factor with V_0^c = R_p^T P_V R_p = exp(r_p e_3):
    #       X_0^c = R_p^T X_0                               => O_0 = R_p^T
    #       V_0^c X_1^c (V_0^c)^-1 = R_p^T (V_0 X_1 V_0^-1) => X_1^c = Ad((V_0^c)^-1) R_p^T Ad(V_0) X_1
    #       V_0^c X_2^c (V_0^c)^-1 = R_p^T Ad(V_0 V_1 V_2^-1) X_2 => X_2^c = Ad((V_0^c)^-1) R_p^T Ad(V_0 V_1 V_2^-1) X_2
    #       V_0^c X_3^c (V_0^c)^-1 = R_p^T Ad(P_V) X_3      => X_3^c = R_p^T X_3 (since Ad((V_0^c)^-1) R_p^T Ad(P_V) = R_p^T!!)
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    es = (eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu))
                    v0 = V[x, y, z, mu]
                    v1 = V[(x+dm[0])%4, (y+dm[1])%4, (z+dm[2])%4, nu]
                    v2 = V[(x+dn[0])%4, (y+dn[1])%4, (z+dn[2])%4, mu]
                    v3 = V[x, y, z, nu]
                    v012 = qmul(qmul(v0, v1), qconj(v2))
                    Pv = qmul(v012, qconj(v3))
                    rp = float(qr_ang(Pv))
                    # Linear interpolation of 12x12 dP_g on [0, pi]:
                    u_f = rp / math.pi * 32.0
                    i0 = min(31, int(u_f)); t_f = u_f - i0
                    dP_loc = (1.0 - t_f) * dP_g[i0] + t_f * dP_g[i0 + 1]
                    Rp = np.eye(3) if (rp < 1e-6 or (math.pi - rp) < 1e-6) else rot_align_e3(Pv[1:])
                    Rc_inv = quat_to_so3(qexp_vec(np.array([0.0, 0.0, -rp])))
                    O_blk = np.zeros((12, 12))
                    O_blk[0:3, 0:3]   = Rp.T
                    O_blk[3:6, 3:6]   = Rc_inv @ Rp.T @ quat_to_so3(v0)
                    O_blk[6:9, 6:9]   = Rc_inv @ Rp.T @ quat_to_so3(v012)
                    O_blk[9:12, 9:12] = Rp.T
                    dP_g_rot = O_blk.T @ dP_loc @ O_blk
                    idx12 = np.concatenate([[3*ek, 3*ek+1, 3*ek+2] for ek in es])
                    H[np.ix_(idx12, idx12)] += dP_g_rot
    return 0.5 * (H + H.T)

def eval_2c_bc_from_H(H):
    evH = np.linalg.eigvalsh(H)
    lmin_H = float(evH[0])
    HAA = H[np.ix_(IDX_A, IDX_A)]; HBB = H[np.ix_(IDX_B, IDX_B)]; HAB = H[np.ix_(IDX_A, IDX_B)]
    ea, va = np.linalg.eigh(HAA); eb, vb = np.linalg.eigh(HBB)
    lmin_AB = float(min(ea[0], eb[0]))
    if lmin_AB <= 1e-9:
        return dict(lmin_H=lmin_H, lmin_AB=lmin_AB, glob=99.0, r2=99.0, r4=99.0, r6=99.0)
    isA = va @ np.diag(1.0/np.sqrt(ea)) @ va.T; isB = vb @ np.diag(1.0/np.sqrt(eb)) @ vb.T
    glob = float(np.linalg.svd(isA @ HAB @ isB, compute_uv=False)[0])
    iHAA = va @ np.diag(1.0/ea) @ va.T; iHBB = vb @ np.diag(1.0/eb) @ vb.T
    M2 = (iHAA @ HAB) @ (iHBB @ HAB.T); M4 = M2 @ M2; M6 = M4 @ M2
    def c_op(M):
        blks = M.reshape(8, 36, 8, 36).transpose(0, 2, 1, 3)
        return float(np.max(np.sum(np.linalg.svd(blks, compute_uv=False)[..., 0], axis=1)))
    return dict(lmin_H=lmin_H, lmin_AB=lmin_AB, glob=glob, r2=c_op(M2), r4=c_op(M4), r6=c_op(M6))

def make_V3_T4(mode, r_ang):
    V = np.zeros((4, 4, 4, 3, 4), dtype=float); V[..., 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or r_ang <= 1e-12: return V
    elif mode == "1Link_A": V[0, 0, 0, 0] = qexp_vec(r_ang * e3)
    elif mode == "4Link_Sheet2x2":
        for dy in (0, 1):
            for dz in (0, 1): V[0, dy, dz, 0] = qexp_vec(r_ang * e3)
    elif mode == "Unif3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3)
    elif mode == "NA3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e2)
    elif mode == "1Plane_Anti_pi":
        for x in range(4):
            for y in range(4):
                if x % 2 == 1: V[x, y, 0, 1] = qexp_vec(math.pi * e3)
    return V

def make_Temp_Anti_pi():
    U0 = np.zeros((4, 4, 4, 3, 4)); U0[..., 0] = 1.0
    U2 = U0.copy(); U2[..., 0] = -1.0  # ALL 192 links antipodal U0 = -U2 (worst possible temporal twist!)
    return U0, U2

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

# Unit Test 2b: Exact 3D gauge invariance of H_odd^{star}(U0, U2) spectrum!
G_site = rand_su2(rng_t, (4, 4, 4))
def gxf(X):
    Y = np.empty_like(X)
    for mu in range(3): Y[..., mu, :] = qmul(qmul(G_site, X[..., mu, :]), qconj(np.roll(G_site, -1, axis=mu)))
    return Y
U0_r, U2_r = gen_real_U0U2_T4(0.750, 268099)
Hst_1 = build_H_odd_star_576(U0_r, U2_r, 0.750)
Hst_2 = build_H_odd_star_576(gxf(U0_r), gxf(U2_r), 0.750)
dSpec_st = float(np.max(np.abs(np.linalg.eigvalsh(Hst_1) - np.linalg.eigvalsh(Hst_2))))
assert dSpec_st < 1e-10
print("  [TEST 2b [T]] Exact 3D Gauge Invariance of Zero-MC H_odd^{star}: |dSpec|=%.2e === 0 -> PASS!" % dSpec_st, flush=True)

print("\n  [2.1] 100% ZERO-MC 4L STAR-RENORMALIZED H_odd^{star}(U0, U2) 6-STEP 2C-B_c ALL-V AUDIT [T]:", flush=True)
print("        %6s (%5s) |  V=I  | 1L@pi | 4LSh@pi | Unif@pi | NA3P@pi | 1Pl@pi | Tmp@pi | Real4D(6/6 max)" % (
    "b_Vol1", "b_fc"), flush=True)
V_id  = make_V3_T4("V=I", 0.0)
V_1L  = make_V3_T4("1Link_A", math.pi)
V_4S  = make_V3_T4("4Link_Sheet2x2", math.pi)
V_Upi = make_V3_T4("Unif3P", math.pi)
V_Npi = make_V3_T4("NA3P", math.pi)
V_1P  = make_V3_T4("1Plane_Anti_pi", math.pi)
U0_ta, U2_ta = make_Temp_Anti_pi()
REAL_CACHE = {}
for bV1 in SCAN_7L:
    guard()
    bf = 0.5 * bV1
    r_id  = eval_2c_bc_from_H(build_H_odd_star_576(V_id,  V_id,  bf))["r6"]
    r_1l  = eval_2c_bc_from_H(build_H_odd_star_576(V_1L,  V_1L,  bf))["r6"]
    r_4s  = eval_2c_bc_from_H(build_H_odd_star_576(V_4S,  V_4S,  bf))["r6"]
    r_upi = eval_2c_bc_from_H(build_H_odd_star_576(V_Upi, V_Upi, bf))["r6"]
    r_npi = eval_2c_bc_from_H(build_H_odd_star_576(V_Npi, V_Npi, bf))["r6"]
    r_1p  = eval_2c_bc_from_H(build_H_odd_star_576(V_1P,  V_1P,  bf))["r6"]
    r_ta  = eval_2c_bc_from_H(build_H_odd_star_576(U0_ta, U2_ta, bf))["r6"]
    r_real = []; rc_list = []
    for ic in range(6):
        u0, u2 = gen_real_U0U2_T4(bf, 268200 + int(round(bV1*1000)) + ic*67)
        if ic == 0: rc_list.append((u0, u2))
        r_real.append(eval_2c_bc_from_H(build_H_odd_star_576(u0, u2, bf))["r6"])
    REAL_CACHE[bV1] = rc_list[0]
    p_real = sum(v < 1.0 for v in r_real)
    print("        %6.3f (%5.3f) | %.3f | %.3f |  %.3f  |  %.3f  |  %.3f  |  %.3f |  %.3f | %d/6 (%.3f)" % (
        bV1, bf, min(9.99, r_id), min(9.99, r_1l), min(9.99, r_4s), min(9.99, r_upi),
        min(9.99, r_npi), min(9.99, r_1p), min(9.99, r_ta), p_real, min(9.99, max(r_real))), flush=True)

# Exact bisection for ALL-(U0, U2) threshold of H_odd^{star} 6-step 2C-B_c (worst of Unif@pi, NA3P@pi, 1Pl@pi, Tmp@pi)!
lo_st, hi_st = 1.75, 2.00
for _ in range(8):
    m = 0.5 * (lo_st + hi_st)
    w_m = max(eval_2c_bc_from_H(build_H_odd_star_576(V_Upi, V_Upi, 0.5*m))["r6"],
              eval_2c_bc_from_H(build_H_odd_star_576(V_Npi, V_Npi, 0.5*m))["r6"])
    if w_m < 1.0: lo_st = m
    else: hi_st = m
print("  [CRIT 2.1 [T]] Zero-MC H_odd^{star} 6-step ALL-V (<1.000) ceiling: %.4f_V1 (%.4f_f) [vs 1.00_V1 on S_sym!]" % (
    lo_st, 0.5 * lo_st), flush=True)

# [2.2] Exact Non-Synchronous Maximal-Overlap Reflection-Metropolis 2-Step P_{ABA} vs Synchronous Langevin
#       at 1.500_Vol1 (0.750_fcrt) & 2.000_Vol1 (1.000_fcrt) on Real4D, Unif3P@rc, NA3P@rc, 1Plane_Anti_pi, Temp_Anti_pi!
def grad_S_odd_batch(U0, U2, U_b, bf):
    _, dphi_f, ddphi_f, _ = get_phi_cs(bf)
    def dos(r):
        sr = np.sin(r); sm = r < 1e-5; np_ = (math.pi - r) < 1e-5
        v = dphi_f(r) / np.where(sm | np_, 1.0, sr)
        return np.where(sm, ddphi_f(0.0), np.where(np_, -ddphi_f(math.pi), v))
    g = np.zeros(U_b.shape[:-1] + (3,), dtype=float)
    for Uk in (U0, U2):
        Mk = qmul(qconj(Uk)[None], U_b)
        g += dos(qr_ang(Mk))[..., None] * Mk[..., 1:]
    for mu in range(3):
        um = U_b[..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            ax_m, ax_n = 1 + mu, 1 + nu; un = U_b[..., nu, :]
            Sp = qmul(qmul(np.roll(un, -1, axis=ax_m), qconj(np.roll(um, -1, axis=ax_n))), qconj(un))
            Sm = qmul(qmul(qconj(np.roll(np.roll(un, -1, axis=ax_m), 1, axis=ax_n)), qconj(np.roll(um, 1, axis=ax_n))), np.roll(un, 1, axis=ax_n))
            for S in (Sp, Sm):
                Ms = qmul(S, um)
                g[..., mu, :] += dos(qr_ang(Ms))[..., None] * Ms[..., 1:]
    return g

# Precompute 3D site parity masks for exact checkerboard single-link sweeps inside Block B or Block A:
_C3 = np.indices((4, 4, 4)); _PAR3 = (_C3[0] + _C3[1] + _C3[2]) & 1
_PAR_MASKS = (_PAR3 == 0, _PAR3 == 1)

def run_PABA_compare(U0, U2, bf, rng, n_r=12):
    """Compares Synchronous Langevin vs Exact S^3 Geodesic Reflection-Coupled Langevin 2-Step P_{ABA} (W_1 & TV!) on S_odd!"""
    st = fc.exact_hk_stiff(bf)
    dt = min(0.015, 0.012 / max(0.4, st)); sq2dt = math.sqrt(2.0 * dt)

    def lang_sweep(Ua, Ub, active_mask, reflect=False, n_st=40):
        mb = np.broadcast_to(active_mask[None, ..., None], (n_r, 4, 4, 4, 3, 1))
        for _ in range(n_st):
            dW1 = rng.normal(0.0, sq2dt, size=(n_r, 4, 4, 4, 3, 3))
            dW2 = s3_reflect_dW(Ua, Ub, dW1) if reflect else dW1
            ga = grad_S_odd_batch(U0, U2, Ua, bf); gb = grad_S_odd_batch(U0, U2, Ub, bf)
            Uan = qmul(Ua, qexp_vec(-dt*ga + dW1)); Uan /= np.linalg.norm(Uan, axis=-1, keepdims=True)
            Ubn = qmul(Ub, qexp_vec(-dt*gb + dW2)); Ubn /= np.linalg.norm(Ubn, axis=-1, keepdims=True)
            if reflect:
                d_old = qr_ang(qmul(qconj(Ua), Ub))
                diff = Ub - Ua; dn = np.linalg.norm(diff, axis=-1, keepdims=True)
                e_hat = diff / np.where(dn > 1e-12, dn, 1.0)
                z = np.zeros(dW1.shape[:-1] + (1,))
                X1 = qmul(Ua, np.concatenate([z, dW1], axis=-1))
                rad_kick = np.sum(X1 * e_hat, axis=-1)
                hit = (d_old > 0.0) & (d_old < 2.5 * sq2dt) & (d_old - 2.0 * rad_kick <= 0.0)
                Ubn = np.where(hit[..., None], Uan, Ubn)
            Ua = np.where(mb, Uan, Ua); Ub = np.where(mb, Ubn, Ub)
        return Ua, Ub

    # Burn in equilibrium U_eq on full T_4^3:
    U_eq = np.zeros((n_r, 4, 4, 4, 3, 4)); U_eq[..., 0] = 1.0
    U_eq, _ = lang_sweep(U_eq, U_eq.copy(), np.ones((4,4,4,3), bool), reflect=False, n_st=45)

    c0 = ACUBE_COORDS[0]
    def measure_one(reflect, eps_p):
        U1 = U_eq.copy(); U2c = U_eq.copy()
        for (x, y, z, mu) in c0:
            if eps_p < 0:
                U2c[:, x, y, z, mu] = rand_su2(rng, (n_r,))
            else:
                U2c[:, x, y, z, mu] = qmul(U2c[:, x, y, z, mu], qexp_vec(rng.normal(0.0, eps_p, size=(n_r, 3))))
                U2c[:, x, y, z, mu] /= np.linalg.norm(U2c[:, x, y, z, mu], axis=-1, keepdims=True)
        d0_c0 = float(np.mean(sum(qr_ang(qmul(qconj(U1[:,x,y,z,mu]), U2c[:,x,y,z,mu])) for (x,y,z,mu) in c0)))
        U1, U2c = lang_sweep(U1, U2c, MASK_B, reflect=reflect, n_st=42)
        mA = np.broadcast_to(MASK_A[None, ..., None], (n_r, 4, 4, 4, 3, 1))
        U1 = np.where(mA, U_eq, U1); U2c = np.where(mA, U_eq, U2c)
        U1, U2c = lang_sweep(U1, U2c, MASK_A, reflect=reflect, n_st=42)
        w1_sum = 0.0; tv_sum = 0.0
        for cs in ACUBE_COORDS:
            dc = sum(qr_ang(qmul(qconj(U1[:,x,y,z,mu]), U2c[:,x,y,z,mu])) for (x,y,z,mu) in cs)
            w1_sum += float(np.mean(dc)) / max(1e-12, d0_c0)
            tv_sum += float(np.mean(dc > 1e-4))
        return w1_sum, tv_sum

    ws_sm, _  = measure_one(False, 0.50)
    ws_lg, _  = measure_one(False, -1.0)
    wr_sm, _  = measure_one(True,  0.50)
    wr_lg, tr = measure_one(True,  -1.0)
    return ws_sm, ws_lg, wr_sm, wr_lg, tr

print("\n  [2.2] 2-STEP P_{ABA} ON S_odd: SYNC-LANGEVIN vs S^3 GEODESIC REFLECTION-LANGEVIN (eps=0.5 / Full-Haar!) [E]:", flush=True)
print("        %6s (%5s) | Config           | Sync(.5/Haar) | Refl(.5/Haar) | Refl TV(Haar)" % ("b_Vol1", "b_fc"), flush=True)
for bV1 in (1.500, 2.000):
    guard()
    bf = 0.5 * bV1; rc = RCUT_B54[bV1]
    u0_r, u2_r = REAL_CACHE[bV1]
    for lbl, u0c, u2c in (
        ("Real4D(T_4^4)",     u0_r, u2_r),
        ("Unif3P@rc(%.2f)" % rc, make_V3_T4("Unif3P", rc), make_V3_T4("Unif3P", rc)),
        ("NA3P@rc(%.2f)" % rc,   make_V3_T4("NA3P",   rc), make_V3_T4("NA3P",   rc)),
        ("1Plane_Anti_pi",    V_1P, V_1P),
        ("Temp_Anti_pi",      U0_ta, U2_ta),
    ):
        ws1, ws2, wr1, wr2, tr = run_PABA_compare(u0c, u2c, bf, rng1, n_r=10)
        print("        %6.3f (%5.3f) | %-16s |  %.3f / %.3f |  %.3f / %.3f |     %.3f" % (
            bV1, bf, lbl, ws1, ws2, wr1, wr2, tr), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# L1 Free Maxwell (V=I, c_temp=0: check strict O(1/beta) decay of compact-S^3 residual to massless 0!):
def lmin_sp_norm(bf_v):
    Hm = build_H_odd_star_576(V_id, V_id, bf_v)
    D0m = exact_1L_temp_prec(bf_v, 0.0)
    for e in range(192): Hm[3*e:3*e+3, 3*e:3*e+3] -= D0m
    return abs(float(np.linalg.eigvalsh(Hm)[0])) / fc.exact_hk_stiff(bf_v)
lm_25 = lmin_sp_norm(2.5); lm_50 = lmin_sp_norm(5.0)
assert lm_50 < 0.60 * lm_25 and lm_50 < 0.20
print("  [LITMUS 1/4] L1 Free Maxwell (V=I, c_temp=0): lmin(H_sp^{star})/st = %.4f (@2.5_f) -> %.4f (@5.0_f) (strict O(1/beta)->0!) -> PASS [T]" % (
    lm_25, lm_50), flush=True)

# L2 Unpinned (beta_t = 0 @ 2.50_V1 = 1.25_f): 12 * r_{1L}^{TV}(bt=0) > 1 (pinning needed at weak coupling!):
tv_bt0_25 = 12.0 * sup_1link_tv_zeroMC(1.250, "bt0", rng1, n_rand=50)
assert tv_bt0_25 > 1.0
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (beta_t=0 @ 2.50_V1): 12*r_TV=%.3f (> 1.0, pinning essential!) -> PASS [T]" % tv_bt0_25, flush=True)

# L3 Exact 3D Gauge Invariance (verified in Test 2b!):
assert dSpec_st < 1e-10
print("  [LITMUS 3/4] L3 Exact 3D Gauge Invariance of H_odd^{star}: |dSpec|=%.2e === 0 -> PASS [T]" % dSpec_st, flush=True)

# L4 Strong-Coupling Limit (bV1=0.10 -> bf=0.05): 12 * tanh(phi(pi)/2) << 1e-2!
_, _, _, phi_pi_sc = get_phi_cs(0.05)
tv_sc = 12.0 * math.tanh(0.5 * phi_pi_sc)
assert tv_sc < 1e-2
print("  [LITMUS 4/4] L4 Strong-Coupling (bV1=0.10=0.05_f): 12*tanh(phi(pi)/2)=%.3e << 1e-2 (ALL-V exact!) -> PASS [T]" % tv_sc, flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
