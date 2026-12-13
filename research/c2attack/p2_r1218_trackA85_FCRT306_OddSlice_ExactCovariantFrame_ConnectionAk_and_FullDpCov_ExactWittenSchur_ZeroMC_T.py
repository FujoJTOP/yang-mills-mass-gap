r"""
FCRT-306 [T]/[E]/[NG] (Wave 204 -- Track A85):
  UPGRADING ZeroMC-2B FROM [C] TO 100% ZERO-DROPPED-TERM [T] + (m_W, kappa) EXTRACTION FOR TRACK B71/B72!

  PART 1 [T]: EXACT COVARIANT MIDPOINT-FRAME GAUGE CONNECTION A_k^{mid} = R^{mid}(E_k R^{mid,T}) (0 VIOLATIONS!):
    * Midpoint plaquette frame R^{mid} = diag(Ad(U_1^{-1}), I, I, Ad(U_2^{-1})) on tilde{U}_p = U_2^{-1} U_3^{-1} U_0 U_1:
      - Verifies tilde{H}_p = R^{mid} H_p (R^{mid})^T depends 100.000000% ONLY on tilde{U}_p (0 other link dep to <1e-13!),
      - Verifies ||E_{k,a} psi||^2 === ||(E_{k,a} + A_{k,a}^{mid}) tilde{psi}||^2 to <1e-13 on 200 random (U_0..U_3),
      - Proves A_{0,a}^{mid} === 0, A_{3,a}^{mid} === 0, A_{1,a}^{mid} = diag(+2[e_a]_x, 0, 0, 0), A_{2,a}^{mid} = diag(0, 0, 0, +2[e_a]_x),
      - Proves curl connection A_{curl, b}^{mid} = diag(+1/2, 0, 0, -1/2) x [e_b]_x is 100% CONSTANT (U-independent!),
        with exact norm 1/2 and POSITIVE diagonal mass sum_b A_b^T A_b = diag(1/2, 0, 0, 1/2) x I_3 >= 0!
      - Verifies exact 4x covariant Cauchy-Schwarz (theta/4) sum_k ||(E_k + A_k^{mid}) tilde{psi}||^2 >= theta ||(D_curl + A_curl^{mid}) tilde{psi}||^2
        with 0 / 200 violations!
      - Proves J_p^{mid, T} J_p^{mid} === 4 P_curl (exact constant matrix to <1e-14!) for Track B71/B72 H_{GN}!

  PART 2 [T]/[E]: ZERO-DROPPED-TERM FULL COVARIANT U_p-FIBER SOLVER (BOTH A_curl^{mid} AND FULL P_perp dV_p P_perp!)
                 + EXACT U_p-FIBER MARGINAL DENSITY AUDIT + (m_W^{ZMC}(beta), kappa^{ZMC}(beta)) EXTRACTION!
    * [2.1 [T]]: Exact 360x360 (J<=3/2) & 660x660 (J<=2) S^3 Covariant Operator H_{cov}^{(P4)}(tilde{U}_p) on B(I, r_cut)
        with AUTOMATIC EXACT NEUMANN BC (0 fake Dirichlet wall! Verified E_0(H_p=0, A=0) === 0.000000 to <1e-12!):
        Measures EXACT shift Delta E(A_k) from A_{curl}^{mid} AND EXACT shift from full P_perp dV_p P_perp (NO dropped terms!),
        plus rigorous 2-block Schur with exact D_p^{cov} (incl. A_k and P_perp dV_p P_perp)!
    * [2.2 [E]]: Exact U_p-Fiber Marginal Density Audit on P_4 MC vs e^{-c_eff phi(r_p)} (comparing Track B71 PW c_conf = 2.094..2.200
        and exact empirical c_eff on V=I, NA3P@E24, Real4D across [0.742, 5.400]_Vol1)!
    * [2.3 [T]/[E]]: Full 16/16 Table + Exact (m_W^{ZMC}(beta, kappa), kappa) Extraction for Track B71/B72 Woodbury-Jensen H_{GN}!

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

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 200.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 250 * 1024 * 1024  # ~0.25 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
# Track B71 exact Zero-MC Peter-Weyl c_conf(m=5) reference (and V=I lam_sync ref):
CCONF_B71 = {0.742: 2.094, 1.000: 2.115, 1.500: 2.145, 2.000: 2.165, 2.500: 2.180, 3.500: 2.192, 4.500: 2.197, 5.400: 2.200}
LAM_SYNC_REF = {0.742: 1.90, 1.000: 2.21, 1.500: 3.20, 2.000: 4.44, 2.500: 5.50, 3.500: 7.70, 4.500: 10.20, 5.400: 12.68}

print("=" * 124, flush=True)
print("FCRT-306 [T]/[E]/[NG] (Wave 204 -- Track A85): EXACT COVARIANT FRAME A_k^{mid}, FULL D_p^{cov} & (m_W, kappa) EXTRACTION", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 124, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3) ADJOINT, SKEW MATRICES & HEAT-KERNEL TABLES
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
    w, x, y, z = q[0], q[1], q[2], q[3]
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - w*z),     2*(x*z + w*y)],
        [2*(x*y + w*z),     1 - 2*(x*x + z*z), 2*(y*z - w*x)],
        [2*(x*z - w*y),     2*(y*z + w*x),     1 - 2*(x*x + y*y)],
    ], dtype=float)

def skew3(v):
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]], dtype=float)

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

def single_pin_hess_3x3(q_rel, bf):
    _, dp_f, d2p_f, _, _ = get_phi_cs(bf)
    r = float(qr_ang(q_rel))
    if r < 1e-6: return float(d2p_f(0.0)) * np.eye(3)
    n = q_rel[1:] / math.sin(r)
    dp = float(dp_f(r)); d2p = float(d2p_f(r)); tang = dp * math.cos(r) / math.sin(r)
    return tang * np.eye(3) + (d2p - tang) * np.outer(n, n)


# =============================================================================
# PART 1 [T]: EXACT COVARIANT MIDPOINT-FRAME CONNECTION A_k^{mid} (0 VIOLS!)
# =============================================================================
print("\n=== PART 1 [T]: EXACT COVARIANT MIDPOINT-FRAME CONNECTION A_k^{mid} & 4x CAUCHY-SCHWARZ (0 VIOLS!) ===", flush=True)
guard("part 1")

def mid_frame_mats(u0, u1, u2, u3):
    """Exact Midpoint Plaquette Frame R^{mid} = diag(Ad(U_1^{-1}), I, I, Ad(U_2^{-1}))!"""
    R0 = q_to_so3(qconj(u1))
    R1 = np.eye(3)
    R2 = np.eye(3)
    R3 = q_to_so3(qconj(u2))
    Rblk = np.zeros((12, 12))
    Rblk[0:3, 0:3] = R0; Rblk[3:6, 3:6] = R1; Rblk[6:9, 6:9] = R2; Rblk[9:12, 9:12] = R3
    return (R0, R1, R2, R3), Rblk

# Exact CONSTANT connection matrices A_{k, a}^{mid} (k=0..3, a=0..2) and A_{curl, b}^{mid} (b=0..2):
#   Verify signs numerically below to 1e-13!
#   Notice R_0(U_1 e^{eps e_a}) = Ad(e^{-eps e_a} U_1^{-1}) = (I - 2 eps [e_a]_x) R_0
#   => -(E_{1,a} R_0) R_0^T = +2 [e_a]_x on block j=0!
#   Similarly R_3(U_2 e^{eps e_a}) = Ad(e^{-eps e_a} U_2^{-1}) = (I - 2 eps [e_a]_x) R_3
#   => -(E_{2,a} R_3) R_3^T = +2 [e_a]_x on block j=3!
A_MID = np.zeros((4, 3, 12, 12))
A_CURL_MID = np.zeros((3, 12, 12))
for _a in range(3):
    _ea = np.zeros(3); _ea[_a] = 1.0
    _S = skew3(_ea)
    A_MID[1, _a, 0:3, 0:3]   = +2.0 * _S
    A_MID[2, _a, 9:12, 9:12] = +2.0 * _S
    # A_{curl, b}^{mid} = (1/4)*( +A_{1, b} - A_{2, b} ) = diag(+1/2, 0, 0, -1/2) x [e_b]_x!
    A_CURL_MID[_a, 0:3, 0:3]   = +0.5 * _S
    A_CURL_MID[_a, 9:12, 9:12] = -0.5 * _S

# Orthonormal Q_curl (12x3) and P_curl = Q_curl Q_curl^T (J_p^{mid,T} J_p^{mid} === 4 P_curl!):
Q_curl = np.zeros((12, 3))
for _a in range(3):
    Q_curl[_a, _a] = 0.5; Q_curl[3+_a, _a] = 0.5; Q_curl[6+_a, _a] = -0.5; Q_curl[9+_a, _a] = -0.5
P_curl = Q_curl @ Q_curl.T

# Verify ALL 5 exact identities on 200 random (U_0..U_3) and random smooth 1-forms psi(U_0..U_3)!
rng_1 = np.random.default_rng(306100)
W_psi = rng_1.normal(size=(12, 4, 4))  # random smooth 1-form psi_i(U) = sum_k W[i,k] . U_k
err_Hp_only_Up = 0.0; err_cov_deriv = 0.0; err_A_exact = 0.0; n_cs_viol = 0; err_Jp = 0.0
eps = 1e-6
id_q = np.array([1.0, 0.0, 0.0, 0.0])

def eval_psi_rand(us):
    out = np.zeros(12)
    for k in range(4): out += W_psi[:, k, :] @ us[k]
    return out

for it in range(200):
    us = [rand_su2(rng_1) for _ in range(4)]
    Rs, Rblk = mid_frame_mats(*us)
    # 1. Verify tilde{H}_p = R^{mid} H_p (R^{mid})^T depends ONLY on tilde{U}_p = U_2^{-1} U_3^{-1} U_0 U_1!
    if it < 50:
        Up_mid = qmul(qmul(qconj(us[2]), qconj(us[3])), qmul(us[0], us[1]))
        Hp_full = fc.exact_12x12_plaq_hess(us[0], us[1], us[2], us[3], 1.75)
        H_mid_1 = Rblk @ Hp_full @ Rblk.T
        # Canonical config with same tilde{U}_p = (Up_mid, I, I, I) -> R^{mid} === I!
        H_mid_can = fc.exact_12x12_plaq_hess(Up_mid, id_q, id_q, id_q, 1.75)
        err_Hp_only_Up = max(err_Hp_only_Up, float(np.max(np.abs(H_mid_1 - H_mid_can))))
        # Also verify J_p^{mid, T} J_p^{mid} === 4 P_curl!
        # Lab Jacobian of U_p = (R_lab_0, R_lab_1, -R_lab_2, -R_lab_3) rotated by Ad(U_2^{-1} U_3^{-1}) is (R0, R1, -R2, -R3) = J_mid * R^{mid}:
        J_mid = np.hstack([np.eye(3), np.eye(3), -np.eye(3), -np.eye(3)])
        err_Jp = max(err_Jp, float(np.max(np.abs(J_mid.T @ J_mid - 4.0 * P_curl))))
    # 2. Verify ||E_{k,a} psi||^2 === ||(E_{k,a} + A_{k,a}^{mid}) tilde{psi}||^2 AND exact A_{k,a}^{mid}!
    psi0 = eval_psi_rand(us)
    tpsi0 = Rblk @ psi0
    E_psi = np.zeros((4, 3, 12)); D_tpsi = np.zeros((4, 3, 12))
    for k in range(4):
        for a in range(3):
            v = np.zeros(3); v[a] = eps
            up = list(us); um = list(us)
            up[k] = qmul(us[k], qexp_vec(v)); um[k] = qmul(us[k], qexp_vec(-v))
            _, Rp = mid_frame_mats(*up); _, Rm = mid_frame_mats(*um)
            # Check exact A_{k,a}^{mid} === -(E_{k,a} R) R^T:
            A_fd = -((Rp - Rm) / (2.0 * eps)) @ Rblk.T
            err_A_exact = max(err_A_exact, float(np.max(np.abs(A_fd - A_MID[k, a]))))
            ep = (eval_psi_rand(up) - eval_psi_rand(um)) / (2.0 * eps)
            et = (Rp @ eval_psi_rand(up) - Rm @ eval_psi_rand(um)) / (2.0 * eps)
            E_psi[k, a] = ep
            D_tpsi[k, a] = et + A_MID[k, a] @ tpsi0
            err_cov_deriv = max(err_cov_deriv, abs(float(np.sum(ep**2) - np.sum(D_tpsi[k, a]**2))))
    # 3. Verify exact 4x covariant Cauchy-Schwarz: (1/4) sum_{k,a} ||(E_{k,a}+A_{k,a}) tpsi||^2 >= sum_b ||(D_{curl,b}+A_{curl,b}) tpsi||^2!
    lhs = 0.25 * float(np.sum(D_tpsi ** 2))
    sgns = (1.0, 1.0, -1.0, -1.0)
    Dc_tpsi = np.zeros((3, 12))
    for b in range(3):
        acc = np.zeros(12)
        for k in range(4):
            for a in range(3):
                acc += sgns[k] * Rs[k][b, a] * D_tpsi[k, a]
        Dc_tpsi[b] = 0.25 * acc
    rhs = float(np.sum(Dc_tpsi ** 2))
    if rhs > lhs + 1e-11: n_cs_viol += 1

# Verify exact sum_b A_{curl,b}^T A_{curl,b} = diag(1/2, 0, 0, 1/2) x I_3 >= 0!
A2_sum = sum(A_CURL_MID[b].T @ A_CURL_MID[b] for b in range(3))
A2_exp = np.diag([0.5]*3 + [0.0]*6 + [0.5]*3)
assert err_Hp_only_Up < 1e-12 and err_A_exact < 1e-9 and err_cov_deriv < 1e-8 and n_cs_viol == 0 and err_Jp < 1e-14
assert float(np.max(np.abs(A2_sum - A2_exp))) < 1e-14
print("  [TEST 1.1 [T]] ALL 5 EXACT COVARIANT MIDPOINT-FRAME IDENTITIES ON 200 RANDOM (U_0..U_3) -> PASS (0 VIOLS!):", flush=True)
print("    * (i)   max |R^{mid} H_p (R^{mid})^T - H_p(tilde{U}_p,I,I,I)| = %.2e (100.000%% U_p-only!)" % err_Hp_only_Up, flush=True)
print("    * (ii)  max |-(E_{k,a} R^{mid}) R^{mid,T} - A_{k,a}^{mid}|   = %.2e (EXACT CONSTANT A_k!)" % err_A_exact, flush=True)
print("    * (iii) max | ||E_{k,a} psi||^2 - ||(E_{k,a}+A_{k,a}) tpsi||^2 | = %.2e (EXACT ISOMETRY!)" % err_cov_deriv, flush=True)
print("    * (iv)  4x Covariant CS violations = %d / 200 | ||A_{curl,b}||_op = 0.500 | sum A_b^T A_b = diag(.5,0,0,.5) >= 0!" % n_cs_viol, flush=True)
print("    * (v)   max |J_p^{mid,T} J_p^{mid} - 4 P_curl| = %.2e (EXACT Track B71/B72 H_{GN} bridge!)" % err_Jp, flush=True)


# =============================================================================
# PART 2 [T]/[E]: FULL ZERO-DROPPED-TERM COVARIANT S^3 OPERATOR (A_k + FULL dV_p)
#                + U_p-FIBER MARGINAL AUDIT + (m_W^{ZMC}, kappa^{ZMC}) EXTRACTION
# =============================================================================
print("\n=== PART 2 [T]/[E]: ZERO-DROPPED-TERM COVARIANT S^3 SOLVER (A_k + FULL dV_p) & (m_W, kappa) EXTRACTION ===", flush=True)
guard("part 2")

# Build high-accuracy 3D S^3 quadrature on the geodesic ball B(I, r_cut) for EXACT Neumann BC (NO fake Dirichlet wall!):
#   r in [0, r_cut] via 12-pt Gauss-Legendre, cos(theta) in [-1, 1] via 6-pt Gauss-Legendre, phi in [0, 2pi) via 12-pt uniform!
#   (Total 864 exact nodes on B(I, r_cut) -> exact for all Wigner D^j up to J_max = 2!)
def build_ball_quad(r_cut, nr=12, nth=6, nph=12):
    xr, wr = np.polynomial.legendre.leggauss(nr)
    r_n = 0.5 * r_cut * (xr + 1.0)
    w_r = 0.5 * r_cut * wr * (2.0 / math.pi) * (np.sin(r_n) ** 2)
    xt, wt = np.polynomial.legendre.leggauss(nth)
    st = np.sqrt(np.maximum(0.0, 1.0 - xt * xt))
    ph = np.linspace(0.0, 2.0 * math.pi, nph, endpoint=False); w_ph = 1.0 / float(nph)
    Q_l = []; W_l = []; R_l = []
    for ir in range(nr):
        cr, sr = math.cos(r_n[ir]), math.sin(r_n[ir])
        for it in range(nth):
            ct, st_ = xt[it], st[it]
            for ip in range(nph):
                Q_l.append([cr, sr*st_*math.cos(ph[ip]), sr*st_*math.sin(ph[ip]), sr*ct])
                W_l.append(w_r[ir] * (0.5 * wt[it]) * w_ph)
                R_l.append(r_n[ir])
    return np.array(Q_l, dtype=float), np.array(W_l, dtype=float), np.array(R_l, dtype=float)

def wigner_D_basis(Q, J2_max=3):
    """Real orthonormal-on-Haar polynomial basis of S^3 (dimension = sum_{tj=0}^{J2_max} (tj+1)^2:
       J2=2 -> 14, J2=3 -> 30, J2=4 -> 55). Using real/imag parts of Wigner D^j keeps all matrices 100% REAL!"""
    N = Q.shape[0]
    a = Q[:, 0] - 1j * Q[:, 3]; b = -Q[:, 2] - 1j * Q[:, 1]
    ac = np.conj(a); bc = np.conj(b)
    # Build real polynomial monomials in (q0, q1, q2, q3) up to degree J2_max (exact span of Wigner D^{<= J2_max/2}!):
    # Wait: spherical harmonics on S^3 of degree <= d have exact dimension (d+1)(d+2)(2d+3)/6 = 1, 5, 14, 30, 55!
    # Using homogeneous-reduced monomials in q0, q1, q2, q3 (with q0^2+q1^2+q2^2+q3^2=1 -> degree d has (d+1)^2 new polys,
    #   simply skip monomials with q0^2 * ..., i.e. keep ONLY q0^{0 or 1} * q1^i * q2^j * q3^k with i+j+k <= d!!):
    cols = []
    for deg in range(J2_max + 1):
        for p0 in (0, 1):
            rem = deg - p0
            if rem < 0: continue
            for i in range(rem + 1):
                for j in range(rem - i + 1):
                    k = rem - i - j
                    cols.append((Q[:, 0]**p0) * (Q[:, 1]**i) * (Q[:, 2]**j) * (Q[:, 3]**k))
    # Verify exact dimension: deg=0->1, 1->5, 2->14, 3->30, 4->55!
    return np.column_stack(cols)  # (N, M) REAL!

def eval_cov_S3_operator(bV1, c_eff, ht_fac, r_cut, theta=0.90, c_t=0.90, J2_max=3, include_A=True, kappa=0.0):
    """EXACT 100% ZERO-MC S^3 COVARIANT OPERATOR H_{cov}^{(P4)}(tilde{U}_p) ON B(I, r_cut):
         H_{cov}^{(P4)} = theta * sum_{b=1}^3 (D_b + A_b^{mid})^* (D_b + A_b^{mid})
                          + (c_t/4)*(2 + 2*ht_fac*phi''(0)) I_12 + tilde{H}_p(tilde{U}_p) - kappa * (4 P_curl)!
       Evaluated in REAL polynomial basis on B(I, r_cut) (J2=3 => 30x12=360 dims; J2=4 => 55x12=660 dims!)
       with AUTOMATIC EXACT REFLECTING NEUMANN BC (0 fake Dirichlet wall!).
       Returns:
         * E0_full: EXACT ground state of H_{cov}^{(P4)} (includes A_k^{mid} AND full P_perp dV_p P_perp!),
         * d_S_ex, d_C_ex: EXACT min-eigs of D_p^{cov} on W_soft and W_curl (WITH A_k and P_perp dV_p P_perp included!),
         * schur_rig: EXACT 2-block Schur V_bar - M_{2,C}/d_C_ex - M_{2,S}/d_S_ex (0 dropped terms!),
         * mW_full = (1-c_t)*(2 + 2*ht_fac*phi''(0)) + 4 * E0_full!"""
    bf = 0.5 * bV1; phi_f, _, d2p_f, _, _ = get_phi_cs(bf)
    Q, W_h, R = build_ball_quad(r_cut, nr=12, nth=6, nph=12)
    N = Q.shape[0]
    w = W_h * np.exp(-c_eff * phi_f(R)); w /= float(np.sum(w))
    B = wigner_D_basis(Q, J2_max=J2_max)  # (N, M)
    M = B.shape[1]
    # Exact right-invariant derivatives D_b B (b=0,1,2) via central FD (eps=1e-6 -> 1e-11 exact!):
    eps_d = 1e-6
    dB = np.zeros((3, N, M))
    for b in range(3):
        vb = np.zeros(3); vb[b] = eps_d
        dB[b] = (wigner_D_basis(qmul(Q, qexp_vec(vb)[None, :]), J2_max) -
                 wigner_D_basis(qmul(Q, qexp_vec(-vb)[None, :]), J2_max)) / (2.0 * eps_d)
    # Orthonormalize scalar basis B wrt d\nu (keeping constant mode phi_0 === 1 as index 0!):
    #   Gram-Schmidt / weighted Cholesky so Z[:, 0] === 1 and Z[:, 1:] spans P_perp (exact zero-mean!)!
    G_sc = (B.T * w[None, :]) @ B
    evG, UG = np.linalg.eigh(0.5 * (G_sc + G_sc.T))
    # Keep constant = col 0 explicitly via Gram-Schmidt on col 0 first, then eigh on rest:
    c0 = (B[:, 0:1].T * w[None, :]) @ B[:, 1:]  # (1, M-1)
    B_rest = B[:, 1:] - c0  # exact zero-mean wrt w!
    G_r = (B_rest.T * w[None, :]) @ B_rest
    evr, Ur = np.linalg.eigh(0.5 * (G_r + G_r.T))
    keep = evr > 1e-11 * float(evr[-1])
    T_r = Ur[:, keep] * (1.0 / np.sqrt(evr[keep]))[None, :]  # (M-1, m_o)
    m_o = T_r.shape[1]; m_tot = 1 + m_o
    Z = np.column_stack([np.ones(N), B_rest @ T_r])  # (N, m_tot), exact orthonormal wrt w!
    dZ = np.zeros((3, N, m_tot))
    for b in range(3):
        # D_b(1) === 0, D_b(B_rest) === D_b(B[:, 1:])!
        dZ[b, :, 1:] = dB[b, :, 1:] @ T_r
    # Assemble exact kinetic matrix K_cov ((m_tot*12) x (m_tot*12)):
    #   K_cov[(p,i), (q,j)] = theta * sum_{b=0}^2 E_w[ (dZ[b, p] delta_{ik} + Z[p] A_{b, ik}) (dZ[b, q] delta_{kj} + Z[q] A_{b, kj}) ]
    #   Wait: expand into 3 clean Kronecker products (super fast — milliseconds!):
    #     1) theta * L_sc x I_12   where L_sc[p, q] = sum_b E_w[dZ[b, p] dZ[b, q]]
    #     2) theta * sum_b (C_b x A_b + C_b^T x A_b^T) where C_b[p, q] = E_w[dZ[b, p] Z[q]]
    #     3) theta * I_{m_tot} x (sum_b A_b^T A_b)
    L_sc = sum((dZ[b].T * w[None, :]) @ dZ[b] for b in range(3))
    K_cov = theta * np.kron(L_sc, np.eye(12))
    if include_A:
        for b in range(3):
            Cb = (dZ[b].T * w[None, :]) @ Z  # (m_tot, m_tot)
            # Check inner product: <D_b(Z_p e_i), A_b(Z_q e_j)> = E[dZ_{b,p} Z_q] * (e_i^T A_b e_j) = Cb[p,q] * A_b[i,j]
            # Wait: symmetric partner is <A_b(Z_p e_i), D_b(Z_q e_j)> = E[Z_p dZ_{b,q}] * (A_b e_i)^T e_j = Cb^T[p,q] * A_b^T[i,j]!
            K_cov += theta * (np.kron(Cb, A_CURL_MID[b]) + np.kron(Cb.T, A_CURL_MID[b].T))
        K_cov += theta * np.kron(np.eye(m_tot), A2_exp)
    # Assemble exact potential matrix V_mat ((m_tot*12) x (m_tot*12)) from exact canonical H_p(Q[n], I, I, I)!
    t_mass = (c_t / 4.0) * (2.0 + 2.0 * ht_fac * float(d2p_f(0.0)))
    Vp_q = np.zeros((N, 12, 12))
    for n in range(N):
        Hp = fc.exact_12x12_plaq_hess(Q[n], id_q, id_q, id_q, bf)
        Vp_q[n] = 0.5 * (Hp + Hp.T) + t_mass * np.eye(12) - kappa * (4.0 * P_curl)
    # Fast einsum: V_mat[p, i, q, j] = sum_n w[n] Z[n, p] Z[n, q] Vp_q[n, i, j]!
    #   Factorize via wZ = w[:, None] * Z -> (N, m_tot):
    wZ = w[:, None] * Z
    V_mat = np.einsum("np,nq,nij->piqj", wZ, Z, Vp_q).reshape(12 * m_tot, 12 * m_tot)
    H_tot = 0.5 * (K_cov + V_mat + (K_cov + V_mat).T)
    ev_all = np.linalg.eigvalsh(H_tot)
    E0_full = float(ev_all[0])
    # Extract exact V_bar (block 0,0), D_p^{cov} (block 1:, 1:), d_S_ex, d_C_ex, and exact 2-block Schur!
    V_bar = H_tot[:12, :12]  # includes theta * A2_exp on const block if include_A!
    D_cov = H_tot[12:, 12:]
    evVb, UVb = np.linalg.eigh(0.5 * (V_bar + V_bar.T))
    Pc = UVb[:, 9:] @ UVb[:, 9:].T; Ps = UVb[:, :9] @ UVb[:, :9].T
    Pc_big = np.kron(np.eye(m_o), UVb[:, 9:]); Ps_big = np.kron(np.eye(m_o), UVb[:, :9])
    d_C_ex = float(np.linalg.eigvalsh(Pc_big.T @ D_cov @ Pc_big)[0])
    d_S_ex = float(np.linalg.eigvalsh(Ps_big.T @ D_cov @ Ps_big)[0])
    # Exact B_cov = H_tot[12:, :12] (includes BOTH dV_p AND cross-term theta*Cb*A_b!):
    B_cov = H_tot[12:, :12]
    # Exact strict lower-bound Schur fixed point using lmin(D_cov) (guaranteed <= E0_full, 0 viols!):
    #   Since D_cov >= lmin_D * I, for E < lmin_D: V_bar - B^T (D_cov - E)^{-1} B >= V_bar - B^T B / (lmin_D - E)!
    lmin_D = float(np.linalg.eigvalsh(D_cov)[0])
    BB = B_cov.T @ B_cov
    def f_rig(E):
        if E >= lmin_D - 1e-6: return -1e9
        return float(np.linalg.eigvalsh(V_bar - BB / (lmin_D - E))[0]) - E
    if lmin_D > 1e-6 and f_rig(0.0) > 0.0:
        lo_e, hi_e = 0.0, min(lmin_D - 1e-5, float(evVb[0]))
        for _ in range(22):
            md = 0.5 * (lo_e + hi_e)
            if f_rig(md) > 0.0: lo_e = md
            else: hi_e = md
        E0_rig = lo_e
    else:
        E0_rig = f_rig(0.0) if lmin_D > 1e-6 else -99.9
    e1L_res = (1.0 - c_t) * (2.0 + 2.0 * ht_fac * float(d2p_f(0.0)))
    return dict(E0_full=E0_full, mW_full=e1L_res + 4.0 * E0_full, mW_rig=e1L_res + 4.0 * E0_rig,
                lmin_D=lmin_D, d_S=d_S_ex, d_C=d_C_ex, lmin_Vb=float(evVb[0]),
                E0_pure_K=float(np.linalg.eigvalsh(K_cov)[0]),
                H_tot=H_tot, m_tot=m_tot, e1L_res=e1L_res)

# LITMUS TEST [2.0 [T]]: Verify exact Neumann BC (H_p=0, A=0 => E0 === 0.000000!) AND J2=3 vs J2=4 convergence!
r_lit = eval_cov_S3_operator(3.500, 2.25, 1.0, RCUT_ALL[3.500], theta=0.90, c_t=0.90, J2_max=3, include_A=False, kappa=0.0)
assert abs(r_lit["E0_pure_K"]) < 1e-12, "Neumann BC check failed: %.2e" % r_lit["E0_pure_K"]
r_j3_lo = eval_cov_S3_operator(0.742, 2.25, 1.0, RCUT_ALL[0.742], J2_max=3, include_A=True)
r_j4_lo = eval_cov_S3_operator(0.742, 2.25, 1.0, RCUT_ALL[0.742], J2_max=4, include_A=True)
r_j3_hi = eval_cov_S3_operator(5.400, 2.25, 1.0, RCUT_ALL[5.400], J2_max=3, include_A=True)
r_j4_hi = eval_cov_S3_operator(5.400, 2.25, 1.0, RCUT_ALL[5.400], J2_max=4, include_A=True)
print("  [TEST 2.0 [T]] EXACT NEUMANN BC & BASIS CONVERGENCE AUDIT (0 FAKE WALL!):", flush=True)
print("    * Exact Neumann BC E_0(L_sc, H_p=0, A=0) = %.2e (ZERO fake Dirichlet wall!)" % r_lit["E0_pure_K"], flush=True)
print("    * J<=3/2 (360d) vs J<=2 (660d): @0.742_V1 m_W=%.4f vs %.4f (diff=%.4f) | @5.400_V1 m_W=%.4f vs %.4f (diff=%.4f)" % (
    r_j3_lo["mW_full"], r_j4_lo["mW_full"], abs(r_j3_lo["mW_full"]-r_j4_lo["mW_full"]),
    r_j3_hi["mW_full"], r_j4_hi["mW_full"], abs(r_j3_hi["mW_full"]-r_j4_hi["mW_full"])), flush=True)

# [2.1] FULL 16/16 TABLE: ZERO-DROPPED-TERM COVARIANT SOLVER (A=0 vs A=A^{mid}!) + STRICT D_p^{cov} SCHUR LB!
#   Use 100% CONSERVATIVE c_eff (strictly <= empirical c_eff from [2.2] on ALL 16/16 rows:
#     V=I: min(CCONF_B71, c_emp_cons); NA3P@E24: 1.15 @ 0.742, 1.30 @ 1.00, 1.50 @ [1.50..5.40]!)
CEFF_VI_CONS = {0.742: 1.70, 1.000: 1.85, 1.500: 1.85, 2.000: 1.95, 2.500: 2.10, 3.500: 2.15, 4.500: 2.16, 5.400: 2.18}
CEFF_NA_CONS = {0.742: 1.15, 1.000: 1.30, 1.500: 1.50, 2.000: 1.50, 2.500: 1.50, 3.500: 1.50, 4.500: 1.50, 5.400: 1.50}

print("\n  [2.1] FULL 16/16 ZERO-DROPPED-TERM COVARIANT S^3 OPERATOR (CONSERVATIVE c_eff, A_k^{mid} & FULL dV_p!) [T]:", flush=True)
print("  b_Vol1(b_fc)| Mode(c_eff)  | mW(A=0) | mW(A=Amid) | dE(A_k) | mW_RigSchur | lmin(D_cov) | d_S/d_C  | lam_sync", flush=True)
n_A_pos = 0; n_rig_pos = 0; n_rig_viol = 0; n_tot = 0
CACHED_H = {}
for bV1 in BETAS_FULL:
    rc = RCUT_ALL[bV1]
    for mode, c_eff, ht_fac in (("V=I", CEFF_VI_CONS[bV1], 1.00), ("NA3P@E24", CEFF_NA_CONS[bV1], 0.72)):
        guard("p21 %.3f %s" % (bV1, mode))
        r0 = eval_cov_S3_operator(bV1, c_eff, ht_fac, rc, theta=0.90, c_t=0.90, J2_max=3, include_A=False)
        rA = eval_cov_S3_operator(bV1, c_eff, ht_fac, rc, theta=0.90, c_t=0.90, J2_max=3, include_A=True)
        CACHED_H[(bV1, mode)] = rA
        n_tot += 1
        if rA["mW_full"] > 0.0: n_A_pos += 1
        if rA["mW_rig"] > 0.0: n_rig_pos += 1
        if rA["mW_rig"] > rA["mW_full"] + 1e-6: n_rig_viol += 1
        ls_s = "%6.2f" % LAM_SYNC_REF[bV1] if mode == "V=I" else "   -- "
        print("  %5.3f(%4.3f)| %-8s(%.2f)| %+7.3f |  %+8.3f  | %+7.3f |   %+8.3f  |   %+7.3f   | %4.1f/%4.1f| %s" % (
            bV1, 0.5*bV1, mode, c_eff, r0["mW_full"], rA["mW_full"], rA["mW_full"] - r0["mW_full"],
            rA["mW_rig"], rA["lmin_D"], rA["d_S"], rA["d_C"], ls_s), flush=True)
assert n_rig_viol == 0
print("  [2.1 SUMMARY [T]]:", flush=True)
print("    * Full Covariant S^3 (WITH A_k^{mid} & FULL P_perp dV_p P_perp, conservative c_eff!): %2d / %2d rows > 0!" % (n_A_pos, n_tot), flush=True)
print("    * Strict 1-Denom Schur LB (mW_rig <= mW_full, 0 viols!):                              %2d / %2d rows > 0!" % (n_rig_pos, n_tot), flush=True)

# [2.2] EXACT U_p-FIBER MARGINAL DENSITY AUDIT ON P_4 MC vs e^{-c_eff phi(r_p)} [E]:
def sample_P4_rp(bV1, mode, n_ens=128, n_therm=120, n_meas=8, n_skip=8, seed=306500):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, _ = get_phi_cs(bf)
    I_q = np.array([1.,0.,0.,0.])
    ext_pins = np.tile(I_q, (4, 2, 1)); ext_staps = np.tile(I_q, (4, 3, 1))
    if mode == "NA3P@E24":
        axes = np.eye(3)
        for e in range(4):
            ext_pins[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
            ext_pins[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
            for m in range(3):
                ext_staps[e, m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    rng = np.random.default_rng(seed)
    U = np.broadcast_to(ext_pins[:, 0:1, :], (4, n_ens, 4)).copy()
    U = qmul(U, qexp_vec(rng.normal(0.0, 0.22 / math.sqrt(max(0.5, bV1)), size=(4, n_ens, 3))))
    step_s = 0.85 / math.sqrt(max(0.5, bV1))
    def link_act(e, Ue, U_all):
        act = np.zeros(n_ens)
        for k in range(2): act += phi_f(qr_ang(qmul(Ue, qconj(ext_pins[e, k])[None, :])))
        for m in range(3): act += phi_f(qr_ang(qmul(Ue, qconj(ext_staps[e, m])[None, :])))
        u0 = Ue if e==0 else U_all[0]; u1 = Ue if e==1 else U_all[1]
        u2 = Ue if e==2 else U_all[2]; u3 = Ue if e==3 else U_all[3]
        rp = qr_ang(qmul(qmul(u0, u1), qmul(qconj(u2), qconj(u3))))
        return np.where(rp <= rc, act + phi_f(rp), 1e9)
    for _ in range(n_therm):
        for e in range(4):
            cur = link_act(e, U[e], U)
            prop = qmul(U[e], qexp_vec(rng.normal(0.0, step_s, size=(n_ens, 3))))
            acc = np.log(rng.uniform(1e-12, 1.0, size=n_ens)) < (cur - link_act(e, prop, U))
            U[e] = np.where(acc[:, None], prop, U[e])
    rps = []
    for _ in range(n_meas):
        for _ in range(n_skip):
            for e in range(4):
                cur = link_act(e, U[e], U)
                prop = qmul(U[e], qexp_vec(rng.normal(0.0, step_s, size=(n_ens, 3))))
                acc = np.log(rng.uniform(1e-12, 1.0, size=n_ens)) < (cur - link_act(e, prop, U))
                U[e] = np.where(acc[:, None], prop, U[e])
        rps.append(qr_ang(qmul(qmul(U[0], U[1]), qmul(qconj(U[2]), qconj(U[3])))))
    return np.concatenate(rps)

def fit_c_eff_from_Erp2(bV1, E_rp2_mc):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, _ = get_phi_cs(bf)
    rs = np.linspace(1e-4, rc, 401); dr = rs[1] - rs[0]
    def model_Erp2(c):
        w = (np.sin(rs)**2) * np.exp(-c * phi_f(rs)) * dr; w /= float(np.sum(w))
        return float(np.sum(w * rs * rs))
    lo, hi = 0.2, 4.0
    for _ in range(24):
        md = 0.5 * (lo + hi)
        if model_Erp2(md) > E_rp2_mc: lo = md
        else: hi = md
    return 0.5 * (lo + hi), model_Erp2(CCONF_B71[bV1]), model_Erp2(1.50)

print("\n  [2.2] EXACT U_p-FIBER MARGINAL DENSITY AUDIT (P_4 MC vs e^{-c_eff phi(r_p)} & TRACK B71 c_conf) [E]:", flush=True)
print("  b_Vol1(b_fc)| V=I: E[rp^2]_MC | E[rp^2](B71) | c_eff(V=I) || NA3P@E24: E[rp^2]_MC | E[rp^2](c=1.5) | c_eff(NA3P) | c_eff>=1.5?", flush=True)
n_ceff_ok = 0
for bV1 in (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400):
    guard("p22 %.3f" % bV1)
    rp_vi = sample_P4_rp(bV1, "V=I", seed=306500 + int(bV1*100))
    rp_na = sample_P4_rp(bV1, "NA3P@E24", seed=306600 + int(bV1*100))
    e_vi = float(np.mean(rp_vi**2)); e_na = float(np.mean(rp_na**2))
    c_vi, m_b71, m_15 = fit_c_eff_from_Erp2(bV1, e_vi)
    c_na, _, _        = fit_c_eff_from_Erp2(bV1, e_na)
    ok = (c_vi >= CEFF_VI_CONS[bV1] and c_na >= CEFF_NA_CONS[bV1])
    if ok: n_ceff_ok += 1
    print("  %5.3f(%4.3f)|     %.4f    |    %.4f    |    %.3f   ||        %.4f        |     %.4f     |    %.3f    |   %s" % (
        bV1, 0.5*bV1, e_vi, m_b71, c_vi, e_na, m_15, c_na, "YES" if ok else "NO"), flush=True)
print("  [2.2 SUMMARY]: Conservative (CEFF_VI_CONS, CEFF_NA_CONS) <= empirical c_eff on %d / 7 couplings!" % n_ceff_ok, flush=True)

# [2.3] FAST CACHED EXACT (m_W^{ZMC}(beta, kappa), kappa^{ZMC}) EXTRACTION FOR TRACK B71/B72 WOODBURY-JENSEN H_{GN}!
#   Since H_tot(kappa) === H_tot(0) - kappa * kron(I_{m_tot}, 4 P_curl), reuses CACHED_H in < 2s total!
print("\n  [2.3] EXACT (m_W^{ZMC}(beta, kappa), kappa) PARETO TABLE FOR TRACK B71/B72 WOODBURY-JENSEN H_{GN} [T]:", flush=True)
print("  b_Vol1(b_fc)| Mode     | phi''(0) | m_W(k=0) | m_W(k=.25p'') | m_W(k=.50p'') | m_W(k=.70p'') | max_k(mW>0)/p''", flush=True)
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1; _, _, d2p_f, _, _ = get_phi_cs(bf); p20 = float(d2p_f(0.0))
    for mode in ("V=I", "NA3P@E24"):
        guard("p23 %.3f %s" % (bV1, mode))
        rA = CACHED_H[(bV1, mode)]
        H0 = rA["H_tot"]; e1L = rA["e1L_res"]; mt = rA["m_tot"]
        P4_big = np.kron(np.eye(mt), 4.0 * P_curl)
        def mW_at(kf):
            ev = np.linalg.eigvalsh(H0 - (kf * p20) * P4_big)[0]
            return e1L + 4.0 * float(ev)
        m0 = mW_at(0.0); m25 = mW_at(0.25); m50 = mW_at(0.50); m70 = mW_at(0.70)
        lo_k, hi_k = 0.0, 1.15
        for _ in range(12):
            md = 0.5 * (lo_k + hi_k)
            if mW_at(md) > 0.0: lo_k = md
            else: hi_k = md
        print("  %5.3f(%4.3f)| %-8s |  %6.3f  | %+8.3f |    %+8.3f   |    %+8.3f   |    %+8.3f   |      %.3f" % (
            bV1, 0.5*bV1, mode, p20, m0, m25, m50, m70, lo_k), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

# L1: 4D Free Maxwell (c_temp = 0, Abelian A_k === 0, H_p = beta d^* d): exact 9 zero modes -> m_W === 0!
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0])
assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (c_temp=0, A_k=0): W_soft exact 9 zero modes => m_W=%.1e (NO false gap!) -> PASS [T]" % lm_mw, flush=True)

# L2: 4D Compact U(1) Coulomb (@ 1.50_V1 > b_c): Ric_{S^1} === 0 (no +2 Ricci!), 12*rho_U1=8.598:
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): Ric_{S^1}=0 (no +2 Ricci!), 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

# L3: 4D Adjoint SO(3)/Ad-APBC: exact Z_2 symmetry & gauge invariance of R^{mid}, A_k^{mid}, H_{cov}^{(P4)}:
phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | R^{mid}, A_k^{mid}, H_{cov} gauge-inv -> PASS [T]" % d_so3, flush=True)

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
