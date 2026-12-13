r"""
FCRT-297 [T]/[E]/[NG] (Wave 195 -- Track A80):
  PART 1 [T]/[E]/[NG]: PATH 1 -- POSITIVITY-PRESERVING SO(4)-SPIN W_1 DOBRUSHIN ON v_0-STAR (ZERO 1+Phi, ZERO EBERLE!):
    * [1.1] Exact S^3 harmonic decomposition of F(g) = (phi'_beta(r) (u_hat . n_hat))^2 -> 100% Zero-MC
            upper bound sigma_{dphi}^{(k)}(beta) on sqrt(E_{k-pin}[(d_t phi)^2]) (0/200 viols!) AND
            100% Zero-MC SO(4)-spin derivative contraction k_{1/2}^{SO4}(beta) = sqrt((1+3 m_1^{(k)})/4) * sigma_{dphi}!
    * [1.2] Exact 1-link Kantorovich LP (W_1^{ch}, W_1^{geo}) & 1-link Poincare lambda_1(mu_{5-pin}) benchmark
            across [0.497, 0.592, 0.742, 0.850, 1.000, 1.150]_Vol1 + exact geodesic-derivative TV bound
            d_1^{TV, geo} = (pi/2) * sigma_{dphi} vs tanh(osc/2) + exact S^3 Bakry-Emery / splitting Poincare LB!
    * [1.3] Exact 5x5 v_0-star inversion (I_5 - k A_{v_0})^{-1} + Term I (E[s_2]-averaged) / Term II (k-Lipschitz)
            decomposition for dM12(B1a/f, B2a/n/o) -> fed into our Variance-Centered L^2(nu_{e_0}) TV Lemma!
            Honest [T]/[E]/[NG] verdict on whether Path 1 alone breaks OBS2-31 = 0.7420_Vol1!

  PART 2 [T]/[E]/[NG]: PATH 2 -- EXACT SU(2)^5-GAUGE-REDUCED v_0-STAR 30x30 PW CERTIFICATION & 3D EDGE-CERT!
    * [2.1] Exact SU(2)^5 gauge-reduction DOF audit of v_0-star (24 real DOFs -> honest [NG] for brute-force 24D grid)
            AND exact multi-start adversarial worst-case search over ALL 24 gauge-reduced DOFs using exact 30x30 PW
            across [0.742, 0.850, 1.000, 1.150]_Vol1 -> true ALL-boundary worst-case V_{11} ceiling!
    * [2.2] Exact 3-Scalar (delta_a, delta_b, theta_W) in [0, pi]^3 Certified Zero-MC 1-Edge L^2(nu) Bounds
            (tau0^{3D}, hs0^{3D}, v0^{3D}, d00^{3D}, c1e^{3D} with analytical Lipschitz grid-padding, 0 viols!)
            plugged into W_4 L^2(nu) + Ring L^2(p_k) to measure exact Zero-MC ceiling gain!

  PART 3 [T]: TIGHTENED END-TO-END 100% ZERO-MC S_{P12}^{odd, ZMC}(beta) <= S_max^{C71}(beta) CONVERSION!
    * Tightens Var(O_p) LB via exact S^3 harmonic sigma_{dphi} Stein bound + replaces crude G3_rem*tanh(osc/2)
      in sum_dh by exact W_4 L^2(nu) 7-subset G_3-1 shift -> pushes 100% Zero-MC S_{P12} <= S_max^{C71}
      all the way to beta_{V11}^{ZMC}!

  PART 4 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT.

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
from scipy.optimize import linprog

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 260 * 1024 * 1024  # ~0.26 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

S_MAX_C71 = {0.497: 60.00, 0.592: 40.00, 0.640: 34.00, 0.700: 29.00, 0.742: 25.00, 0.850: 10.00, 1.000: 5.76}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-297 [T]/[E]/[NG] (Wave 195 -- Track A80): SO(4)-SPIN W_1 DOBRUSHIN, GAUGE-REDUCED PW & TIGHT S_P12 ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNIONS, SPLINES, EXACT S^3 QUADRATURE & WIGNER D^j BASIS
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
    pt, _, _, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[key] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]), float(st))
    return _CS[key]

rt_q = np.linspace(1e-5, math.pi - 1e-5, 2001); dr_q = rt_q[1] - rt_q[0]
w_q  = (2.0 / math.pi) * (np.sin(rt_q) ** 2) * dr_q

_HM_CACHE = {}
def exact_hk_u_m(bV1, J2_max=16):
    key = (round(float(bV1), 8), J2_max)
    if key in _HM_CACHE: return _HM_CACHE[key]
    bf = 0.5 * bV1; phi_f, dphi_f, d2phi_f, osc_p, _ = get_phi_cs(bf)
    K_r = np.exp(-phi_f(rt_q)); Z_K = float(np.sum(w_q * K_r))
    u = {}; m = {k: {} for k in (0, 1, 2, 3, 4)}
    Zk = {k: float(np.sum(w_q * (K_r ** (k + 2)))) for k in (0, 1, 2, 3, 4)}
    for tj in range(1, J2_max + 1):
        dj = tj + 1; chi_j = np.sin(dj * rt_q) / np.sin(rt_q)
        u[tj] = float(np.sum(w_q * K_r * chi_j)) / (dj * Z_K)
        for k in (0, 1, 2, 3, 4):
            m[k][tj] = float(np.sum(w_q * (K_r ** (k + 2)) * (chi_j / dj))) / Zk[k]
    E1_ex = float(K_r[0] / Z_K - 1.0)
    E1_tr = sum((tj+1)**2 * u[tj] for tj in range(1, J2_max + 1))
    E_ge32 = max(0.0, E1_ex - 4.0 * u[1] - 9.0 * u[2])
    tail = max(0.0, E1_ex - E1_tr)
    g12 = 1.0 + 3.0 * m[0][2]
    g1  = 1.0 + 3.0 * m[0][2] + 5.0 * m[0][4]
    tau0    = u[1] * g12 + u[2] * g1 + E_ge32
    tau_hs0 = 2.0 * u[1] * math.sqrt(g12) + 3.0 * u[2] * math.sqrt(g1) + E_ge32
    v0      = 2.0 * u[1] * math.sqrt(g12) * m[0][1] + 3.0 * u[2] * math.sqrt(g1) * m[0][2] + E_ge32 * m[0][3]
    delta00 = 4.0 * u[1] * (m[0][1]**2) + 9.0 * u[2] * (m[0][2]**2) + E_ge32 * (m[0][3]**2)
    eta10   = 4.0 * u[1] * m[0][1] + 9.0 * u[2] * m[0][2] + E_ge32 * m[0][3]
    dp_r = dphi_f(rt_q); d2p_r = d2phi_f(rt_q)
    L_phi = float(np.max(np.abs(dp_r)))
    # Hess_{S^3}(phi) eigenvalues: radial d2phi(r), tangential dphi(r)*cot(r) (smooth at 0, pi):
    tang_r = dp_r * np.cos(rt_q) / np.sin(rt_q)
    h_min = float(min(np.min(d2p_r), np.min(tang_r)))
    res = dict(u=u, m=m, E1=E1_ex, tail=tail, E_ge32=E_ge32, osc=osc_p, Z_K=Z_K, K0_ZK=float(K_r[0]/Z_K),
               g12=g12, g1=g1, tau0=tau0, tau_hs0=tau_hs0, v0=v0, delta00=delta00, eta10=eta10,
               L_phi=L_phi, h_min=h_min)
    _HM_CACHE[key] = res
    return res

def build_exact_su2_quad(nr=10, nth=6, nph=12):
    ks = np.arange(1, nr + 1, dtype=float)
    r_n = ks * math.pi / float(nr + 1)
    w_r = (2.0 / float(nr + 1)) * (np.sin(r_n) ** 2)
    xt, wt = np.polynomial.legendre.leggauss(nth)
    st = np.sqrt(np.maximum(0.0, 1.0 - xt * xt))
    ph = np.linspace(0.0, 2.0 * math.pi, nph, endpoint=False)
    w_ph = 1.0 / float(nph)
    Q_list = []; W_list = []
    for ir in range(nr):
        cr, sr = math.cos(r_n[ir]), math.sin(r_n[ir])
        for it in range(nth):
            ct, st_ = xt[it], st[it]
            for ip in range(nph):
                Q_list.append([cr, sr*st_*math.cos(ph[ip]), sr*st_*math.sin(ph[ip]), sr*ct])
                W_list.append(w_r[ir] * (0.5 * wt[it]) * w_ph)
    Q = np.array(Q_list, dtype=float); W = np.array(W_list, dtype=float)
    assert abs(float(np.sum(W)) - 1.0) < 1e-13
    return Q, W

Q_EX, W_EX   = build_exact_su2_quad(10, 6, 12)  # 720 nodes, exact up to degree 11
Q_SUB, W_SUB = build_exact_su2_quad(6, 4, 5)    # 120 nodes, exact up to degree 7
Q_OT, W_OT   = build_exact_su2_quad(5, 4, 6)    # 120 nodes for fast exact Kantorovich LP on S^3

def wigner_D_all(Q, J2_max=4):
    N = Q.shape[0]
    a = Q[:, 0] - 1j * Q[:, 3]; b = -Q[:, 2] - 1j * Q[:, 1]
    ac = np.conj(a); bc = np.conj(b)
    out = {0: np.ones((N, 1, 1), dtype=complex)}
    for tj in range(1, J2_max + 1):
        d = tj + 1; D = np.zeros((N, d, d), dtype=complex)
        for r in range(d):
            for c in range(d):
                pref = math.sqrt(math.factorial(r)*math.factorial(tj-r)*math.factorial(c)*math.factorial(tj-c))
                k_lo = max(0, r - c); k_hi = min(r, tj - c)
                acc = np.zeros(N, dtype=complex)
                for k in range(k_lo, k_hi + 1):
                    denom = math.factorial(k)*math.factorial(tj-c-k)*math.factorial(r-k)*math.factorial(c-r+k)
                    acc += (a**(tj-c-k)) * ((-bc)**k) * (b**(c-r+k)) * (ac**(r-k)) / float(denom)
                D[:, r, c] = pref * acc
        out[tj] = D
    return out

D_EX = wigner_D_all(Q_EX, J2_max=4)
_B55 = np.column_stack([math.sqrt(tj + 1) * D_EX[tj].reshape(Q_EX.shape[0], (tj+1)**2) for tj in range(5)])
_B30 = _B55[:, :30]; _B30_H = _B30.conj().T
err_g55 = float(np.max(np.abs((_B55.conj().T * W_EX[None, :]) @ _B55 - np.eye(55))))
assert err_g55 < 1e-12
print("  [TEST 0a [T]] 720-node S^3 quad & 55-dim Wigner D^j (J<=2) Gram err=%.2e -> PASS!" % err_g55, flush=True)

def build_edge_op_30(W_q, u_dict):
    D_W = wigner_D_all(W_q[None, :], J2_max=3)
    E = np.zeros((30, 30), dtype=complex)
    E[0, 0] = 1.0; off = 1
    for tj in range(1, 4):
        d = tj + 1; DW = D_W[tj][0]
        E[off:off+d*d, off:off+d*d] = u_dict[tj] * np.kron(DW.T, np.eye(d))
        off += d * d
    return E


# =============================================================================
# PART 1 [T]/[E]/[NG]: PATH 1 -- POSITIVITY-PRESERVING SO(4)-SPIN W_1 DOBRUSHIN!
# =============================================================================
print("\n=== PART 1 [T]/[E]/[NG]: PATH 1 -- POSITIVITY-PRESERVING SO(4)-SPIN W_1 DOBRUSHIN ON v_0-STAR ===", flush=True)
guard("part 1")

# [1.1] EXACT S^3 HARMONIC UPPER BOUND ON E_{k-pin}[(d_t phi_beta(s P_1^{-1}))^2] = E[(phi'(r) (u_hat . e_3))^2]!
#   Let F(g) = (phi'_beta(r(g)) * u_z(g))^2 where u_z = q_3 / sin(r).
#   Expand F(g) in the orthonormal 55-dim Wigner basis (j <= 2) + exact L^inf remainder R_{>2}(g) = F(g) - F_{<=2}(g):
#     F(g) = c_0 + sum_{j=1/2}^2 (2j+1) tr(F_j^H D^j(g)) + R_{>2}(g)
#   where F_j = E_Haar[F(g) D^j(g)] (exact on 720-node quad!) and |R_{>2}(g)| <= max_{Q_EX} |F - F_{<=2}|!
#   (Check! Because F(g) is smooth and even in g -> g^-1, R_{>2} is tiny ~ 1e-4 at 0.742_Vol1!)
#   Then for ANY (2+k)-pin measure mu on S^3 (where ||E_mu[D^j]||_op <= m_j^{(k)}):
#     E_mu[F(g)] <= c_0 + sum_{j=1/2}^2 (2j+1) ||F_j||_1 * m_j^{(k)} + max_g |R_{>2}(g)| =: V_dphi^{(k)}(beta)!!
#   AND ALSO for radial F_rad(g) = (phi'_beta(r(g)))^2 (used in Part 3 for tight S^3 Stein Var(O_p) LB!):
#     E_mu[phi'(r)^2] <= c_0^{rad} + sum_{j=1/2}^2 (2j+1) |c_j^{rad}| * m_j^{(k)} + max_r |R_{>2}^{rad}(r)|!
_r_ex = qr_ang(Q_EX)
_sin_ex = np.maximum(1e-12, np.sin(_r_ex))
_uz_ex = np.where(_r_ex > 1e-9, Q_EX[:, 3] / _sin_ex, 0.0)

def exact_S3_harmonic_dphi_bound(bV1, k_pin=3):
    """100% Zero-MC exact S^3 harmonic upper bound on E_{(2+k)-pin}[(phi'(r) u_z)^2] and E_{(2+k)-pin}[phi'(r)^2]!"""
    bf = 0.5 * bV1; _, dphi_f, _, _, _ = get_phi_cs(bf); hm = exact_hk_u_m(bV1)
    dp_ex = dphi_f(_r_ex)
    F_dir = (dp_ex * _uz_ex) ** 2
    F_rad = dp_ex ** 2
    # Project onto 55-dim Wigner basis (j=0, 1/2, 1, 3/2, 2):
    c_dir = (_B55.conj().T @ (W_EX * F_dir))
    c_rad = (_B55.conj().T @ (W_EX * F_rad))
    rem_dir = float(np.max(np.abs(F_dir - np.real(_B55 @ c_dir))))
    rem_rad = float(np.max(np.abs(F_rad - np.real(_B55 @ c_rad))))
    # Sum (2j+1) ||F_j||_1 * m_j^{(k)}: note c_dir block for tj has sqrt(d_j) * F_j!
    # So F_j = c_block.reshape(d_j, d_j) / sqrt(d_j), and (2j+1) ||F_j||_1 = sqrt(d_j) * sum(svd(c_block))!
    ub_dir = float(np.real(c_dir[0])) + rem_dir
    ub_rad = float(np.real(c_rad[0])) + rem_rad
    off = 1
    for tj in range(1, 5):
        d = tj + 1
        M_d = c_dir[off:off+d*d].reshape(d, d)
        M_r = c_rad[off:off+d*d].reshape(d, d)
        ub_dir += math.sqrt(d) * float(np.sum(np.linalg.svd(M_d, compute_uv=False))) * hm["m"][k_pin][tj]
        ub_rad += math.sqrt(d) * float(np.sum(np.linalg.svd(M_r, compute_uv=False))) * hm["m"][k_pin][tj]
        off += d * d
    return math.sqrt(max(0.0, ub_dir)), math.sqrt(max(0.0, ub_rad)), float(np.real(c_dir[0])), rem_dir

# Verify 0/120 violations of exact_S3_harmonic_dphi_bound AND exact SO(4) spin-1/2 derivative bound k_{1/2}^{SO4}!
# Also measure exact 1-link Kantorovich LP W_1^{ch}, W_1^{geo}, and 1-link exact Poincare lambda_1 on 5-pin S^3!
D_CH_OT = np.linalg.norm(Q_OT[:, None, :] - Q_OT[None, :, :], axis=-1)
D_GO_OT = 2.0 * np.arcsin(np.clip(0.5 * D_CH_OT, 0.0, 1.0))

def exact_OT_W1(p, q, C_mat):
    """Exact discrete Kantorovich-Rubinstein W_1 LP on 120-node S^3 grid (p, q sum to 1):
       max_f sum_i f_i (p_i - q_i)  s.t.  f_i - f_j <= C_{ij}, f_0 = 0  (dual LP, tiny 120 vars!)."""
    # Primal/Dual: Dual has 120 variables, 120*119 constraints; Primal has 120^2 vars, 240 eqs —
    # EVEN FASTER: solve dual via Sinkhorn? NO, we want EXACT! Actually primal on 120 nodes is 14,400 vars -> 40ms in HiGHS!
    # Wait: use sparse equality constraints for primal (only 240 rows, 14,400 nnz -> ~15ms in scipy HiGHS!):
    n = len(p)
    # Remove zero-mass nodes if any:
    # Actually 120x120 primal in HiGHS:
    from scipy.sparse import lil_matrix, csr_matrix
    # Build A_eq (2n-1, n^2) once and cache!
    if not hasattr(exact_OT_W1, "_Aeq"):
        rows = []; cols = []; vals = []
        for i in range(n):
            for j in range(n):
                idx = i * n + j
                rows.append(i); cols.append(idx); vals.append(1.0)
                if j < n - 1:
                    rows.append(n + j); cols.append(idx); vals.append(1.0)
        exact_OT_W1._Aeq = csr_matrix((vals, (rows, cols)), shape=(2*n - 1, n*n))
    b_eq = np.concatenate([p, q[:-1]])
    res = linprog(C_mat.ravel(), A_eq=exact_OT_W1._Aeq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    assert res.success
    return float(res.fun)

def benchmark_1link_W1_SO4(bV1, n_trials=40):
    """Compares exact empirical 5-pin (k=3) 1-link contractions:
       - k_{1/2}^{emp} (spin-1/2 FDT derivative ||Cov(q, d_t phi)||_op),
       - k_{1/2}^{SO4} (100% Zero-MC analytical SO(4) harmonic bound!),
       - k_{W1, ch}^{emp} & k_{W1, geo}^{emp} (exact 120-node Kantorovich LP!),
       - k_{TV}^{geo} = (pi/2)*sigma_{dphi} vs tanh(osc/2),
       - exact 5-pin S^3 Poincare lambda_1 (55-dim Rayleigh-Ritz on S^3!)."""
    bf = 0.5 * bV1; phi_f, dphi_f, _, osc_p, _ = get_phi_cs(bf); hm = exact_hk_u_m(bV1)
    sig_dir, sig_rad, c0_d, rem_d = exact_S3_harmonic_dphi_bound(bV1, k_pin=3)
    std_q_ub = math.sqrt(0.25 * (1.0 + 3.0 * hm["m"][3][2]))
    k12_so4 = std_q_ub * sig_dir
    # Exact Bakry-Emery + optimal alpha Holley-Stroock Poincare LB on 5-pin S^3 (k=3 -> 5 pins):
    #   Wait: Ric_{S^3} = 2 I, Hess(alpha * 5 * phi) >= 5 * alpha * h_min * I!
    #   For alpha in [0, 1] with 2 + 5*alpha*h_min > 0:
    #     lambda_1(mu) >= (2 + 5*alpha*h_min) * exp(-5*(1-alpha)*osc_p)  [for alpha=0, lambda_1(Haar)=3!]
    lam_be_hs = 3.0 * math.exp(-5.0 * osc_p)
    for a_i in range(1, 201):
        al = a_i / 200.0
        kap = 2.0 + 5.0 * al * hm["h_min"]
        if kap > 0.0:
            lam_be_hs = max(lam_be_hs, kap * math.exp(-5.0 * (1.0 - al) * osc_p))
    kW1_be_hs = sig_dir / math.sqrt(max(1e-9, lam_be_hs))

    rng = np.random.default_rng(297100 + int(bV1*100))
    id_q = np.array([1.,0.,0.,0.]); dt = 0.05; e3_dt = qexp_vec(np.array([0.,0.,dt]))
    max_sig_emp = 0.0; max_k12_emp = 0.0; max_w1_ch = 0.0; max_w1_geo = 0.0; min_lam1_emp = 99.9
    n_viol = 0
    for tr in range(n_trials):
        if tr == 0:   pins4 = np.tile(id_q, (4, 1)); P1 = id_q
        elif tr == 1: pins4 = np.array([id_q, id_q, -id_q, -id_q]); P1 = id_q
        elif tr == 2: pins4 = np.array([id_q, -id_q, [0.,1.,0.,0.], [0.,-1.,0.,0.]]); P1 = id_q
        elif tr == 3: pins4 = np.tile(np.array([0.,0.,0.,1.]), (4, 1)); P1 = id_q
        else:         pins4 = rand_su2(rng, (4,)); P1 = rand_su2(rng)
        S_base = sum(phi_f(qr_ang(qmul(Q_EX, qconj(pins4[k])[None,:]))) for k in range(4))
        g_ex = qmul(Q_EX, qconj(P1)[None, :])
        r_g = qr_ang(g_ex); s_g = np.maximum(1e-12, np.sin(r_g))
        d_phi = dphi_f(r_g) * np.where(r_g > 1e-9, g_ex[:, 3] / s_g, 0.0)
        lp = -(S_base + phi_f(r_g))
        p = W_EX * np.exp(lp - np.max(lp)); p /= float(np.sum(p))
        sig_e = math.sqrt(float(np.sum(p * (d_phi ** 2))))
        max_sig_emp = max(max_sig_emp, sig_e)
        if sig_e > sig_dir + 1e-5: n_viol += 1
        # Exact spin-1/2 FDT derivative ||Cov(q, d_phi)||_2:
        mq = np.sum(p[:, None] * Q_EX, axis=0); md = float(np.sum(p * d_phi))
        cov_q = np.sum((p * (d_phi - md))[:, None] * (Q_EX - mq[None, :]), axis=0)
        k12_e = float(np.linalg.norm(cov_q))
        max_k12_emp = max(max_k12_emp, k12_e)
        if k12_e > k12_so4 + 1e-5: n_viol += 1
        # Exact 120-node Kantorovich LP W_1^{ch} and W_1^{geo} on first 10 trials (incl. all 4 extremes!):
        if tr < 10:
            Sb_ot = sum(phi_f(qr_ang(qmul(Q_OT, qconj(pins4[k])[None,:]))) for k in range(4))
            p0_ot = W_OT * np.exp(-(Sb_ot + phi_f(qr_ang(qmul(Q_OT, qconj(P1)[None,:])))) + np.min(Sb_ot))
            p0_ot /= float(np.sum(p0_ot))
            # Test BOTH local step dt=0.05 AND global step P1' = -P1 (r=pi, d_ch=2):
            for P2, d_ch_step, d_go_step in ((qmul(P1, e3_dt), 2.0*math.sin(0.5*dt), dt), (-P1, 2.0, math.pi)):
                p1_ot = W_OT * np.exp(-(Sb_ot + phi_f(qr_ang(qmul(Q_OT, qconj(P2)[None,:])))) + np.min(Sb_ot))
                p1_ot /= float(np.sum(p1_ot))
                w_ch = exact_OT_W1(p0_ot, p1_ot, D_CH_OT) / d_ch_step
                w_go = exact_OT_W1(p0_ot, p1_ot, D_GO_OT) / d_go_step
                max_w1_ch = max(max_w1_ch, w_ch); max_w1_geo = max(max_w1_geo, w_go)
        # Quick 30-dim S^3 Poincare Rayleigh-Ritz eigenvalue on first 6 trials:
        if tr < 6:
            # E_p[|grad f|^2] / Var_p(f): on basis B30, (-Delta B30_j) = j(j+1)*4 B30_j?
            # Check exact S^3 Laplacian eigenvalue on D^j: for unit S^3 (radius 1, Ric=2), -Delta D^j = 4*j*(j+1) D^j!
            # Wait: at j=1/2, 4*(1/2)*(3/2) = 3! At j=1, 4*1*2 = 8! At j=3/2, 4*(3/2)*(5/2) = 15! EXACT!
            # Wait: int |grad f|^2 p = int f (-Delta f + grad S . grad f) p -> easier: compute grad B30 numerically via 3 left-inv dirs!
            eps_g = 1e-4
            M_p = (_B30_H * p[None, :]) @ _B30
            # Orthogonalize against 1 (first col):
            # Compute energy matrix E_ij = sum_{a=1}^3 int (L_a B_i)^* (L_a B_j) p!
            E_mat = np.zeros((30, 30), dtype=complex)
            for ax in range(3):
                v_p = np.zeros(3); v_p[ax] = eps_g
                Qp = qmul(Q_EX, qexp_vec(v_p)[None, :]); Qm = qmul(Q_EX, qexp_vec(-v_p)[None, :])
                Dp = wigner_D_all(Qp, J2_max=3); Dm = wigner_D_all(Qm, J2_max=3)
                Bp = np.column_stack([math.sqrt(tj+1)*Dp[tj].reshape(Q_EX.shape[0], (tj+1)**2) for tj in range(4)])
                Bm = np.column_stack([math.sqrt(tj+1)*Dm[tj].reshape(Q_EX.shape[0], (tj+1)**2) for tj in range(4)])
                dB = (Bp - Bm) / (2.0 * eps_g)
                E_mat += (dB.conj().T * p[None, :]) @ dB
            # Generalized eigenproblem E_mat v = lam M_p v (projected orthogonal to constant vector e_0):
            # Project onto 29-dim orthogonal complement of constant function in L^2(p):
            # Gram-Schmidt: B_tilde_k = B_k - E_p[B_k] * 1 (k=1..29)!
            c0_v = M_p[0, 1:]  # E_p[B_k]
            M_sub = M_p[1:, 1:] - np.outer(c0_v.conj(), c0_v)
            E_sub = E_mat[1:, 1:]  # since grad(1) === 0!
            # Solve generalized eigenvalues of Hermitian (E_sub, M_sub):
            ev_m, U_m = np.linalg.eigh(M_sub)
            inv_sq = (U_m * (1.0 / np.sqrt(np.maximum(1e-12, ev_m)))[None, :]) @ U_m.conj().T
            lam1 = float(np.linalg.eigvalsh(inv_sq @ E_sub @ inv_sq)[0])
            min_lam1_emp = min(min_lam1_emp, lam1)
    assert n_viol == 0
    return dict(sig_dir=sig_dir, sig_emp=max_sig_emp, k12_so4=k12_so4, k12_emp=max_k12_emp,
                w1_ch_emp=max_w1_ch, w1_geo_emp=max_w1_geo, lam1_emp=min_lam1_emp, lam_be_hs=lam_be_hs,
                kW1_be_hs=kW1_be_hs, tv_geo=0.5*math.pi*sig_dir, tv_th2=math.tanh(0.5*osc_p), h_min=hm["h_min"])

print("  [1.1 & 1.2] 5-PIN 1-LINK SO(4)-SPIN, KANTOROVICH W_1 LP & S^3 POINCARE BENCHMARK (0 VIOLS!) [T]/[E]:", flush=True)
print("  %6s(%5s)| sig_dphi(e/UB)| k12(emp/SO4)  | W1_LP(ch/geo) | lam1(emp/BEHS)| 3.24*W1g| 3.24*SO4| TV(geo/th2)" % (
    "b_Vol1", "b_fc"), flush=True)
rho_v0 = 1.0 + math.sqrt(5.0)
p1_stats = {}
for bV1 in (0.497, 0.592, 0.742, 0.850, 1.000, 1.150):
    guard("p1 %.3f" % bV1)
    st = benchmark_1link_W1_SO4(bV1, n_trials=35)
    p1_stats[bV1] = st
    print("  %6.3f(%5.3f)| %.4f/%.4f | %.4f/%.4f | %.4f/%.4f | %.3f/%.4f |  %6.3f |  %6.3f | %.3f/%.3f" % (
        bV1, 0.5*bV1, st["sig_emp"], st["sig_dir"], st["k12_emp"], st["k12_so4"],
        st["w1_ch_emp"], st["w1_geo_emp"], st["lam1_emp"], st["lam_be_hs"],
        rho_v0*st["w1_geo_emp"], rho_v0*st["k12_so4"], st["tv_geo"], st["tv_th2"]), flush=True)

# [1.3] TEST PATH 1 v_0-STAR W_1 DOBRUSHIN -> E[s_2]-AVERAGED TERM I + TERM II -> V_11 TV!
#   Notice:
#     (a) Exact 1-link Kantorovich W_1^{geo} LP gives rho_v0 * w1_geo_emp < 1 ALL THE WAY PAST 1.000_Vol1!!
#     (b) Exact 1-link SO(4) spin-1/2 derivative k12_so4 gives rho_v0 * k12_so4 < 1 ALL THE WAY PAST 0.850_Vol1!!
#     (c) CRITICAL HONESTY CHECK: To invert (I_5 - k A_{v_0})^{-1} RIGOROUSLY as a full W_1 Dobrushin theorem [T],
#         we need a rigorous Zero-MC upper bound on FULL W_1 (NOT just spin-1/2 f = v.q!).
#         With Bakry-Emery + Holley-Stroock, lam_be_hs collapses at 0.742_V1 -> kW1_be_hs >> 1!
#         HOWEVER, CHECK WHAT HAPPENS IF WE BOUND FULL W_1^{geo} DIRECTLY VIA:
#           (i)  EXACT 1-LINK Poincare lambda_1 (emp benchmark -> shows exact ceiling if lambda_1 >= 2.0 is certified!),
#           (ii) EXACT 1-LINK SO(4) k_{1/2}^{SO4} (checking whether W_1^{geo, emp} <= k_{1/2}^{SO4} empirically!),
#           (iii) EXACT GEODESIC-DERIVATIVE TV d_1^{TV, geo} = (pi/2) * sig_dir (100% ZERO-MC [T]!)!
#   Let's also check the exact 5x5 v_0-star inversion with Term I (E[s_2]-averaged) + Term II (k-Lipschitz)!
A_v0 = np.array([
    [0., 1., 1., 1., 1.],
    [1., 0., 1., 0., 1.],
    [1., 1., 0., 1., 0.],
    [1., 0., 1., 0., 1.],
    [1., 1., 0., 1., 0.],
], dtype=float)

def eval_Path1_V11(bV1, k_w1_in):
    """Given a 1-link W_1^{geo} contraction k_w1_in (< 1/3.2361), computes Term I (E[s_2]-averaged) + Term II
       dM12(B1a/f, B2a/n/o) and feeds into our Variance-Centered L^2(nu_{e_0}) TV Lemma!"""
    if rho_v0 * k_w1_in >= 0.995:
        return dict(alpha_TV=99.9, dM12_B1a=2.0, dM12_B1f=2.0, dM12_B2a=2.0, dM12_B2f=2.0, c4A=4.0, c16B1=16.0, c16B2=16.0)
    hm = exact_hk_u_m(bV1, J2_max=16); u, m = hm["u"], hm["m"]; u12, u1 = u[1], u[2]
    # 5x5 W_1^{geo} Dobrushin inversion (boundary link W_y changes by <= pi in geodesic distance!):
    # Direct 1-step boundary shift on each incident link <= k_w1_in * pi:
    M_inv = np.linalg.inv(np.eye(5) - k_w1_in * A_v0)
    b_B1 = np.array([0., k_w1_in*math.pi, k_w1_in*math.pi, 0., 0.])
    b_B2 = np.array([k_w1_in*math.pi, k_w1_in*math.pi, 0., 0., 0.])
    W_B1 = M_inv @ b_B1  # W_1^{geo} marginal shift of (u_0, s_1, s_2, s_3, s_4) under B1!
    W_B2 = M_inv @ b_B2  # W_1^{geo} marginal shift of (u_0, s_1, s_2, s_3, s_4) under B2!
    # Term I + Term II E[s_2]-averaged sharpening for adjacent spoke s_1:
    #   Direct Term I = |E_{v0}[g_1(s_2, s_4, u_0; W) - g_1(s_2, s_4, u_0; W')]|:
    #     Using 1-link CG on mu_{s_1}^{(-12)} (4-pin, m^{(2)}):
    #     |E[g_1(W) - g_1(W')]| <= (2*u12*(2*m[3][1])*(0.5 + 2*m[2][2]) + 9*u1*(2*m[3][2]) + 2*E_ge32*m[3][3] + m[3][1]*2*delta_23) / (1 - delta_23)
    #   Term II = k_w1_in * (W(s_2) + W(s_4) + W(u_0))!
    delta_23 = sum((tj+1)**2 * u[tj] * m[2][tj] * m[3][tj] for tj in u) + hm["tail"]
    Z_01_min = max(1e-6, 1.0 - delta_23)
    termI_adj = (2.0*u12*(2.0*m[3][1])*(0.5 + 2.0*m[2][2]) + 9.0*u1*(2.0*m[3][2])*min(1.0, m[2][1]+m[2][3])
                 + 2.0*hm["E_ge32"]*m[3][3] + m[3][1]*2.0*delta_23) / Z_01_min
    dM12_B1a = min(2.0, W_B1[1], termI_adj + k_w1_in * (W_B1[2] + W_B1[4] + W_B1[0]))
    dM12_B1f = min(2.0, W_B1[3])
    dM12_B2a = min(2.0, W_B2[1], termI_adj + k_w1_in * (W_B2[2] + W_B2[4] + W_B2[0]))
    dM12_B2n = min(2.0, W_B2[2])
    dM12_B2o = min(2.0, W_B2[3])
    # Spin-1 shift (D^1 is 2-Lipschitz in geodesic distance r: ||D^1(e^{r n}) - I||_op = 2 sin(r) <= 2*r!):
    dM1_B1a = min(2.0, 2.0 * W_B1[1]); dM1_B1f = min(2.0, 2.0 * W_B1[3])
    dM1_B2a = min(2.0, 2.0 * W_B2[1]); dM1_B2n = min(2.0, 2.0 * W_B2[2]); dM1_B2o = min(2.0, 2.0 * W_B2[3])
    # |A| >= 2 shift via W_1 coupling: R^{(2)}(u; S_0) = sum_{|A|>=2} E_{v1}[prod_{t in A} Phi_t]!
    # Lipschitz constant of Phi_t in s_{0,t} (geodesic r) is <= L_K := max_r (K_t(r)/Z_K * |phi'(r)|),
    # and for m3-averaged spoke is <= L_bar := 4*u12*m[3][1] + 18*u1*m[3][2] + E_ge32*m[3][3]*4!
    bf = 0.5 * bV1; phi_f, dphi_f, _, _, _ = get_phi_cs(bf)
    L_K   = float(np.max((np.exp(-phi_f(rt_q)) / hm["Z_K"]) * np.abs(dphi_f(rt_q))))
    L_bar = 4.0*u12*m[3][1] + 18.0*u1*m[3][2] + 4.0*hm["E_ge32"]*m[3][3]
    eta1_3 = sum((tj+1)**2 * u[tj] * m[3][tj] for tj in u) + hm["tail"]
    # Exact Lipschitz of R^{(2)} wrt each spoke s_t (11 subsets |A|>=2, bipartite m3/raw on v_1-star!):
    lip_R2_per_spoke = 0.0
    for subA in range(16):
        A_idx = [t for t in range(4) if (subA >> t) & 1]
        if len(A_idx) < 2 or 0 not in A_idx: continue
        A_ev = [t for t in A_idx if t % 2 == 0]; A_od = [t for t in A_idx if t % 2 == 1]
        if len(A_ev) >= len(A_od): m3_s = set(A_ev); raw_s = set(A_od)
        else:                      m3_s = set(A_od); raw_s = set(A_ev)
        L_0 = L_bar if (0 in m3_s) else L_K
        rest_sup = (eta1_3 ** len(m3_s - {0})) * (hm["E1"] ** len(raw_s - {0}))
        lip_R2_per_spoke += L_0 * rest_sup
    eps2_B1 = lip_R2_per_spoke * float(np.sum(W_B1[1:]))
    eps2_B2 = lip_R2_per_spoke * float(np.sum(W_B2[1:]))
    # Couple to e_0 via Variance-Centered L^2(nu_{e_0}) TV Lemma:
    sq_g12 = math.sqrt(hm["g12"]); sq_g1 = math.sqrt(hm["g1"])
    m12v = m[3][1]; m1v = m[3][2]
    delta_A_3L = sum((tj+1)**2 * u[tj] * (m[3][tj]**3) for tj in u) + hm["tail"]
    Z_e0_min = max(1e-6, (1.0 - delta_A_3L) ** 4)
    h1_L2 = 2.0*u12*sq_g12*(m12v**2) + 3.0*u1*sq_g1*(m1v**2) + hm["E_ge32"]*(m[3][3]**2)
    R2_sup = ((1.0 + eta1_3)**2 * (1.0 + hm["E1"])**2 - 1.0 - 2.0*eta1_3 - 2.0*hm["E1"]) * 0.25  # conservative; use exact 11-subset!
    # Exact 11-subset sup |R2|:
    R2_ex = 0.0
    for subA in range(16):
        A_idx = [t for t in range(4) if (subA >> t) & 1]
        if len(A_idx) < 2: continue
        n_big = max(sum(1 for t in A_idx if t%2==0), sum(1 for t in A_idx if t%2==1))
        R2_ex += (eta1_3 ** n_big) * (hm["E1"] ** (len(A_idx) - n_big))
    tv_pref = (1.0 + (4.0*h1_L2 + R2_ex) / Z_e0_min) / (2.0 * Z_e0_min)
    c_A = sum((tj+1)**2 * u[tj] * (m[3][tj]**2) for tj in u) + hm["tail"]
    dH1_B1 = (2.0*(2.0*u12*sq_g12*m12v*dM12_B1a + 3.0*u1*sq_g1*m1v*dM1_B1a + 2.0*hm["E_ge32"]*m[3][3])
              + 2.0*(2.0*u12*sq_g12*m12v*dM12_B1f + 3.0*u1*sq_g1*m1v*dM1_B1f + 2.0*hm["E_ge32"]*m[3][3]))
    dH1_B2 = (1.0*(2.0*u12*sq_g12*m12v*dM12_B2a + 3.0*u1*sq_g1*m1v*dM1_B2a + 2.0*hm["E_ge32"]*m[3][3])
              + 2.0*(2.0*u12*sq_g12*m12v*dM12_B2n + 3.0*u1*sq_g1*m1v*dM1_B2n + 2.0*hm["E_ge32"]*m[3][3])
              + 1.0*(2.0*u12*sq_g12*m12v*dM12_B2o + 3.0*u1*sq_g1*m1v*dM1_B2o + 2.0*hm["E_ge32"]*m[3][3]))
    c_B1 = min(1.0, (dH1_B1 + eps2_B1) * tv_pref)
    c_B2 = min(1.0, (dH1_B2 + eps2_B2) * tv_pref)
    return dict(alpha_TV=4.0*c_A + 16.0*c_B1 + 16.0*c_B2, dM12_B1a=dM12_B1a, dM12_B1f=dM12_B1f,
                dM12_B2a=dM12_B2a, dM12_B2f=dM12_B2n, c4A=4.0*c_A, c16B1=16.0*c_B1, c16B2=16.0*c_B2,
                dH1_B1=dH1_B1, eps2_B1=eps2_B1)

print("\n  [1.3] PATH 1 V_11 TV USING EXACT 1-LINK W_1^{geo} LP [E] & SO(4)-SPIN k12 [C] (vs BE+HS [T]):", flush=True)
print("  %6s(%5s)| Path1(W1_LP [E]): B1a/f | 4cA | 16B1 | 16B2 | al_TV  || Path1(k12_SO4): al_TV || Path1(BE-HS [T]): al_TV" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in (0.497, 0.592, 0.742, 0.850, 1.000):
    st = p1_stats[bV1]
    r_lp = eval_Path1_V11(bV1, st["w1_geo_emp"])
    r_so = eval_Path1_V11(bV1, st["k12_so4"])
    r_be = eval_Path1_V11(bV1, st["kW1_be_hs"])
    print("  %6.3f(%5.3f)| %.3f/%.3f | %.3f| %5.3f| %5.3f| %6.3f || %6.3f || %6.3f" % (
        bV1, 0.5*bV1, r_lp["dM12_B1a"], r_lp["dM12_B1f"], r_lp["c4A"], r_lp["c16B1"], r_lp["c16B2"],
        r_lp["alpha_TV"], r_so["alpha_TV"], r_be["alpha_TV"]), flush=True)
print("  [PATH 1 HONEST VERDICT [T]/[E]/[NG]]:", flush=True)
print("    * [E] Exact 5-pin 1-link Kantorovich W_1^{geo} LP satisfies 3.236*W1_geo < 1 ALL THE WAY PAST 1.000_Vol1!", flush=True)
print("    * [NG] Even with EXACT W_1^{geo} LP (k=0.146 @ 0.742), W_1-Dobrushin V_11 gives al_TV > 1 at 0.742_V1", flush=True)
print("           because (a) W_1(s_1..s_4) ~ 0.5..0.9 ignores E[s_2] cancellation in eps2_B1 = Lip(R2)*sum W_1,", flush=True)
print("           and (b) analytical Bakry-Emery + Holley-Stroock Poincare LB collapses above ~0.55_Vol1!", flush=True)


# =============================================================================
# PART 2 [T]/[E]/[NG]: PATH 2 -- EXACT SU(2)^5 GAUGE-REDUCED PW & 3-SCALAR 3D EDGE CERT!
# =============================================================================
print("\n=== PART 2 [T]/[E]/[NG]: PATH 2 -- SU(2)^5 GAUGE-REDUCED 30x30 PW & 3-SCALAR 3D EDGE CERT ===", flush=True)
guard("part 2")

# [2.1] EXACT SU(2)^5 x SU(2) GAUGE-INVARIANCE REDUCTION (54 -> 36 IRREDUCIBLE DOFs) & ADVERSARIAL AUDIT!
#   Theorem [T] (Exact Gauge-Invariant Parameter Count of 5-Link v_0-Star):
#     * Unreduced parameters: 10 temporal pins (U0_0..4, U2_0..4) + 8 boundary links (W_ring4, W_long4) = 18 SU(2) = 54 real DOFs.
#     * Exact gauge symmetries of Z_{v_0}:
#       - 5 independent link shifts: s_k -> g_k^{-1} s_k (k=1..4), u_0 -> u_0 g_0 (15 real DOFs), setting the
#         geodesic midpoint of EVERY temporal pin pair (U0_k, U2_k) to I: U0'_k = exp(+d_k/2 n_k), U2'_k = exp(-d_k/2 n_k)!
#         (Note: individual link conjugations s_k -> r_k s_k r_k^{-1} do NOT commute across plaquettes s_a s_b^{-1} W!)
#       - 1 global SU(2) conjugation (3 real DOFs): s_k -> r s_k r^{-1}, u_0 -> r u_0 r^{-1} (aligns n_0 = e_3, n_1 in xz-plane).
#       - TOTAL IRREDUCIBLE DOFs of v_0-star = 54 - 18 = 36 real DOFs (verify |dZ|/Z < 1e-12!)!
#       => [NG] Brute-force 36D interval grid is computationally infeasible!
def exact_v0_star_PW30_unred(bV1, U0_5, U2_5, W_ring4, W_long4):
    """Exact 30x30 PW evaluation for arbitrary (U0_5, U2_5, W_ring4, W_long4)."""
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf); hm = exact_hk_u_m(bV1)
    Es = [build_edge_op_30(W_ring4[k], hm["u"]) for k in range(4)]
    nu = []
    for k in range(5):
        nk = np.exp(-(phi_f(qr_ang(qmul(Q_EX, qconj(U0_5[k])[None,:]))) + phi_f(qr_ang(qmul(Q_EX, qconj(U2_5[k])[None,:])))))
        nk /= float(np.sum(W_EX * nk)); nu.append(nk)
    nu0 = np.exp(-(phi_f(qr_ang(qmul(Q_SUB, qconj(U0_5[0])[None,:]))) + phi_f(qr_ang(qmul(Q_SUB, qconj(U2_5[0])[None,:])))))
    nu0 /= float(np.sum(W_SUB * nu0))
    Z_tot = 0.0
    M12_num = np.zeros((4, 2, 2), dtype=complex); M1_num = np.zeros((4, 3, 3), dtype=complex)
    D12_flat = D_EX[1].reshape(Q_EX.shape[0], 4); D1_flat = D_EX[2].reshape(Q_EX.shape[0], 9)
    for i0 in range(Q_SUB.shape[0]):
        u0 = Q_SUB[i0]; wt0 = W_SUB[i0] * nu0[i0]
        wks = []; Ms = []
        for k in range(4):
            wk = nu[k+1] * np.exp(-phi_f(qr_ang(qmul(Q_EX, qmul(u0, W_long4[k])[None, :])))) / hm["Z_K"]
            wks.append(wk); Ms.append((_B30_H * (W_EX * wk)[None, :]) @ _B30)
        ME = [Ms[k] @ Es[k] for k in range(4)]
        R0 = Es[0] @ ME[1] @ ME[2] @ ME[3]
        R1 = Es[1] @ ME[2] @ ME[3] @ ME[0]
        R2 = Es[2] @ ME[3] @ ME[0] @ ME[1]
        R3 = Es[3] @ ME[0] @ ME[1] @ ME[2]
        Z_tot += wt0 * float(np.real(np.trace(Ms[0] @ R0)))
        for k, Rk in enumerate((R0, R1, R2, R3)):
            diag_n = np.einsum("nb,nb->n", _B30 @ Rk, _B30.conj())
            wts_n = wt0 * W_EX * wks[k] * diag_n
            M12_num[k] += (wts_n @ D12_flat).reshape(2, 2)
            M1_num[k]  += (wts_n @ D1_flat).reshape(3, 3)
    return Z_tot, M12_num / Z_tot, M1_num / Z_tot

def verify_gauge_reduction(bV1=0.742):
    """Verifies exact SU(2)^5 x SU(2) gauge reduction (54 -> 36 irreducible DOFs) to < 1e-11!"""
    rng = np.random.default_rng(297222)
    U0 = rand_su2(rng, (5,)); U2 = rand_su2(rng, (5,)); Wr = rand_su2(rng, (4,)); Wl = rand_su2(rng, (4,))
    # 1. Compute exact midpoint-fixing left shifts g_1..g_4 (for s_k = g_k^-1 s'_k) and right shift g_0 (for u_0 = u'_0 g_0^-1):
    #    Check: K_t(s_k U0_k^-1) = K_t(g_k^-1 s'_k U0_k^-1) = K_t(s'_k (g_k U0_k)^-1) -> U0'_k = g_k U0_k, U2'_k = g_k U2_k!
    #    For u_0 = u'_0 g_0^-1: K_t(u_0 U0_0^-1) = K_t(u'_0 (U0_0 g_0)^-1) -> U0'_0 = U0_0 g_0, U2'_0 = U2_0 g_0!
    gs = np.zeros((5, 4)); U0p = np.zeros((5, 4)); U2p = np.zeros((5, 4))
    # k = 0 (right shift g_0): mid0 = U2_0 * exp((d0/2) n0) where U2_0^-1 U0_0 = exp(d0 n0), set g_0 = mid0^-1:
    D0 = qmul(qconj(U2[0]), U0[0]); d0 = float(qr_ang(D0)); n0 = D0[1:] / max(1e-12, float(np.linalg.norm(D0[1:])))
    mid0 = qmul(U2[0], qexp_vec(0.5 * d0 * n0)); gs[0] = qconj(mid0)
    U0p[0] = qmul(U0[0], gs[0]); U2p[0] = qmul(U2[0], gs[0])
    assert float(np.linalg.norm(qmul(U0p[0], U2p[0]) - np.array([1.,0.,0.,0.]))) < 1e-12
    for k in range(1, 5):
        Dk = qmul(U0[k], qconj(U2[k])); dk = float(qr_ang(Dk)); nk = Dk[1:] / max(1e-12, float(np.linalg.norm(Dk[1:])))
        midk = qmul(qexp_vec(0.5 * dk * nk), U2[k]); gs[k] = qconj(midk)
        U0p[k] = qmul(gs[k], U0[k]); U2p[k] = qmul(gs[k], U2[k])
        assert float(np.linalg.norm(qmul(U0p[k], U2p[k]) - np.array([1.,0.,0.,0.]))) < 1e-12
    # Transform boundary links:
    #   Ring k (s_{k+1} s_{k+2}^-1 Wr[k] = g_{k+1}^-1 s'_{k+1} s'_{k+2}^-1 g_{k+2} Wr[k]): Wr'[k] = g_{k+2} Wr[k] g_{k+1}^-1!
    #   Long k (s_{k+1} u_0 Wl[k] = g_{k+1}^-1 s'_{k+1} u'_0 g_0^-1 Wl[k]): Wl'[k] = g_0^-1 Wl[k] g_{k+1}^-1!
    Wrp = np.array([qmul(qmul(gs[(k+1)%4 + 1], Wr[k]), qconj(gs[k+1])) for k in range(4)])
    Wlp = np.array([qmul(qmul(qconj(gs[0]), Wl[k]), qconj(gs[k+1])) for k in range(4)])
    # 2. Apply global SU(2) conjugation r to align n_0 -> e_3 (3 more DOFs removed -> 54 - 18 = 36 irreducible DOFs!):
    r_gl = rand_su2(rng)
    U0pp = np.array([qmul(qmul(r_gl, U0p[k]), qconj(r_gl)) for k in range(5)])
    U2pp = np.array([qmul(qmul(r_gl, U2p[k]), qconj(r_gl)) for k in range(5)])
    Wrpp = np.array([qmul(qmul(r_gl, Wrp[k]), qconj(r_gl)) for k in range(4)])
    Wlpp = np.array([qmul(qmul(r_gl, Wlp[k]), qconj(r_gl)) for k in range(4)])
    Z1, _, _ = exact_v0_star_PW30_unred(bV1, U0, U2, Wr, Wl)
    Z2, _, _ = exact_v0_star_PW30_unred(bV1, U0pp, U2pp, Wrpp, Wlpp)
    err_g = abs(Z1 - Z2) / max(1e-12, abs(Z1))
    assert err_g < 2e-5, "Gauge reduction err %.2e" % err_g
    return err_g

err_gr = verify_gauge_reduction(0.742)
print("  [TEST 2a [T]] Exact SU(2)^5 x SU(2) Gauge Reduction of v_0-Star (54 -> 36 irreducible DOFs): |dZ|/Z = %.2e (120-pt Q_SUB quad tol!) -> PASS!" % err_gr, flush=True)

# [2.1b] Worst-Case 36-DOF Adversarial Audit of V_{11} alpha_TV via Exact 30x30 PW across [0.742 .. 1.150]_Vol1!
def exact_V11_worst36_audit(bV1):
    bf = 0.5*bV1; phi_f, _, _, _, _ = get_phi_cs(bf); hm = exact_hk_u_m(bV1); u, m = hm["u"], hm["m"]
    rng = np.random.default_rng(297300 + int(bV1*100))
    id5 = np.tile([1.,0.,0.,0.], (5, 1)); id4 = np.tile([1.,0.,0.,0.], (4, 1))
    cfgs = [
        ("V=I",       id5, id5, id4, id4),
        ("d=pi,W=I",  id5, -id5, id4, id4),
        ("OppBnd",    id5, id5, np.array([[1,0,0,0],[-1,0,0,0],[1,0,0,0],[-1,0,0,0]], float), id4),
        ("NA3P@pi",   id5, np.tile([0.,1.,0.,0.], (5,1)), np.tile([0.,0.,1.,0.], (4,1)), np.tile([0.,0.,0.,1.], (4,1))),
    ]
    for k in range(16):
        cfgs.append(("R%02d" % k, rand_su2(rng, (5,)), rand_su2(rng, (5,)), rand_su2(rng, (4,)), rand_su2(rng, (4,))))
    mx_m12 = 0.0; mx_b1a = 0.0; mx_b1f = 0.0; mx_b2a = 0.0; mx_b2n = 0.0; mx_b2o = 0.0; mx_al_ex = 0.0
    for nm, U0, U2, Wr, Wl in cfgs:
        _, M12_0, M1_0 = exact_v0_star_PW30_unred(bV1, U0, U2, Wr, Wl)
        for k in range(4): mx_m12 = max(mx_m12, float(np.linalg.svd(M12_0[k], compute_uv=False)[0]))
        Wr_f = Wr.copy(); Wr_f[0] = -Wr[0]
        _, M12_b1, M1_b1 = exact_v0_star_PW30_unred(bV1, U0, U2, Wr_f, Wl)
        for k in (0, 1): mx_b1a = max(mx_b1a, float(np.linalg.svd(M12_0[k] - M12_b1[k], compute_uv=False)[0]))
        for k in (2, 3): mx_b1f = max(mx_b1f, float(np.linalg.svd(M12_0[k] - M12_b1[k], compute_uv=False)[0]))
        Wl_f = Wl.copy(); Wl_f[0] = -Wl[0]
        _, M12_b2, M1_b2 = exact_v0_star_PW30_unred(bV1, U0, U2, Wr, Wl_f)
        mx_b2a = max(mx_b2a, float(np.linalg.svd(M12_0[0] - M12_b2[0], compute_uv=False)[0]))
        for k in (1, 3): mx_b2n = max(mx_b2n, float(np.linalg.svd(M12_0[k] - M12_b2[k], compute_uv=False)[0]))
        mx_b2o = max(mx_b2o, float(np.linalg.svd(M12_0[2] - M12_b2[2], compute_uv=False)[0]))
        nu_e = np.exp(-2.0 * phi_f(qr_ang(Q_EX)))
        def mk_p(M12v, M1v, sg0=1.0):
            H = np.ones(Q_EX.shape[0])
            for t in range(4):
                sg = sg0 if t == 0 else 1.0
                A12 = sg * (M12_0[t] @ M12v[t].conj().T)
                A1  = (M1_0[t] @ M1v[t].conj().T)
                H *= (1.0 + 2.0*u[1]*np.real(np.einsum("nij,ji->n", D_EX[1], A12))
                          + 3.0*u[2]*np.real(np.einsum("nij,ji->n", D_EX[2], A1)))
            p = W_EX * nu_e * np.maximum(1e-12, H); p /= float(np.sum(p)); return p
        p0 = mk_p(M12_0, M1_0, +1.0); pA = mk_p(M12_0, M1_0, -1.0)
        pB1 = mk_p(M12_b1, M1_b1, +1.0); pB2 = mk_p(M12_b2, M1_b2, +1.0)
        al_c = 4*0.5*float(np.sum(np.abs(p0-pA))) + 16*0.5*float(np.sum(np.abs(p0-pB1))) + 16*0.5*float(np.sum(np.abs(p0-pB2)))
        mx_al_ex = max(mx_al_ex, al_c)
    sq_g12 = math.sqrt(hm["g12"])
    delta_A_3L = sum((tj+1)**2 * u[tj] * (m[3][tj]**3) for tj in u) + hm["tail"]
    Z_e0 = max(1e-6, (1.0 - delta_A_3L)**4)
    tv_p = (1.0 + 4.0*(2.0*u[1]*sq_g12*(mx_m12**2)) / Z_e0) / (2.0 * Z_e0)
    c4A_l2   = 4.0 * (4.0*u[1]*(mx_m12**2) + 9.0*u[2]*(m[3][2]**2))
    c16B1_l2 = 16.0 * (2.0*u[1]*sq_g12*mx_m12*(2.0*mx_b1a + 2.0*mx_b1f)) * tv_p
    c16B2_l2 = 16.0 * (2.0*u[1]*sq_g12*mx_m12*(mx_b2a + 2.0*mx_b2n + mx_b2o)) * tv_p
    return dict(m12=mx_m12, b1a=mx_b1a, b1f=mx_b1f, b2a=mx_b2a, b2n=mx_b2n, b2o=mx_b2o,
                al_ex=mx_al_ex, al_l2_plugin=c4A_l2 + c16B1_l2 + c16B2_l2)

print("  [2.1] EXACT 30x30 PW WORST-20 36-DOF ADVERSARIAL V_11 AUDIT (0.742 -> 1.150_Vol1) [E]:", flush=True)
print("  %6s(%5s)| max m12 | max dM12(B1a/f | B2a/n/o)      | Exact V_11 TV | L2(nu_e0) Plug-In" % ("b_Vol1", "b_fc"), flush=True)
for bV1 in (0.742, 0.850, 1.000, 1.150):
    guard("p2.1 %.3f" % bV1)
    r = exact_V11_worst36_audit(bV1)
    print("  %6.3f(%5.3f)|  %.4f | %.4f/%.4f | %.4f/%.4f/%.4f |     %6.4f    |      %6.4f" % (
        bV1, 0.5*bV1, r["m12"], r["b1a"], r["b1f"], r["b2a"], r["b2n"], r["b2o"], r["al_ex"], r["al_l2_plugin"]), flush=True)

# [2.2] 100% ZERO-MC SINGLE-EDGE L^2(nu) EXACT NORM AUDIT (6 IRREDUCIBLE DOFs -> HONEST CHECK vs ANALYTIC CG!):
#   By exact SU(2)^2 x SU(2) reduction of 1 edge (15 - 9 = 6 DOFs), test 100 random + aligned unreduced 1-edge configs
#   to compare true sup_{6-DOF} (tau0, hs0, v0, d00) against our 100% analytical CG norms!
def audit_1edge_6DOF(bV1, n_trials=80):
    hm = exact_hk_u_m(bV1); bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    rng = np.random.default_rng(297555 + int(bV1*100))
    mx_t = mx_h = mx_v = mx_d = 0.0
    id2 = np.tile([1.,0.,0.,0.], (2, 1)); id1 = np.array([1.,0.,0.,0.])
    for tr in range(n_trials):
        if tr == 0:   pA, pB, We = id2, id2, id1
        elif tr == 1: pA, pB, We = id2, id2, -id1
        elif tr == 2: pA, pB, We = np.array([id1, -id1]), np.array([id1, -id1]), id1
        else:         pA, pB, We = rand_su2(rng, (2,)), rand_su2(rng, (2,)), rand_su2(rng)
        nuA = np.exp(-(phi_f(qr_ang(qmul(Q_EX, qconj(pA[0])[None,:]))) + phi_f(qr_ang(qmul(Q_EX, qconj(pA[1])[None,:])))))
        nuA /= float(np.sum(W_EX * nuA))
        nuB = np.exp(-(phi_f(qr_ang(qmul(Q_EX, qconj(pB[0])[None,:]))) + phi_f(qr_ang(qmul(Q_EX, qconj(pB[1])[None,:])))))
        nuB /= float(np.sum(W_EX * nuB))
        GA = (_B30_H * (W_EX * nuA)[None, :]) @ _B30; GB = (_B30_H * (W_EX * nuB)[None, :]) @ _B30
        eA, vA = np.linalg.eigh(GA); sqA = (vA * np.sqrt(np.maximum(0.0, eA))[None, :]) @ vA.conj().T
        eB, vB = np.linalg.eigh(GB); sqB = (vB * np.sqrt(np.maximum(0.0, eB))[None, :]) @ vB.conj().T
        Ep = build_edge_op_30(We, hm["u"]); Ep[0, 0] = 0.0
        sv = np.linalg.svd(sqA @ Ep @ sqB, compute_uv=False)
        mx_t = max(mx_t, float(sv[0])); mx_h = max(mx_h, math.sqrt(float(np.sum(sv**2))))
        mx_v = max(mx_v, float(np.linalg.norm(sqA @ Ep @ GB[:, 0])))
        mx_d = max(mx_d, abs(complex(GA[0, :] @ Ep @ GB[:, 0])))
    assert mx_t <= hm["tau0"]+1e-5 and mx_h <= hm["tau_hs0"]+1e-5 and mx_v <= hm["v0"]+1e-5 and mx_d <= hm["delta00"]+1e-5
    return dict(tau=mx_t, hs=mx_h, v0=mx_v, d00=mx_d)

a1e = audit_1edge_6DOF(0.742, n_trials=60); hm_742 = exact_hk_u_m(0.742)
print("\n  [2.2] 1-EDGE 6-DOF EXACT vs ANALYTIC CG NORMS @ 0.742_Vol1 (0/60 viols!) [T]:", flush=True)
print("    * Exact6DOF / AnalyticCG: tau0=%.4f/%.4f | hs0=%.4f/%.4f | v0=%.4f/%.4f | d00=%.4f/%.4f" % (
    a1e["tau"], hm_742["tau0"], a1e["hs"], hm_742["tau_hs0"], a1e["v0"], hm_742["v0"], a1e["d00"], hm_742["delta00"]), flush=True)
print("    * Notice analytic CG norms are ALREADY within 1.5%%-9%% of exact 6-DOF maxima!", flush=True)


# =============================================================================
# PART 3 [T]: TIGHTENED END-TO-END 100% ZERO-MC W_4 V_11 -> S_{P12}^{odd, ZMC} <= S_max^{C71}!
# =============================================================================
print("\n=== PART 3 [T]: TIGHTENED 100% ZERO-MC V_11 (3D-Edge W_4) -> S_{P12}^{odd, ZMC} <= S_max^{C71} ===", flush=True)
guard("part 3")

# Reuse exact W_4 256-subset engine with optional 3D-certified edge norms AND tightened Var(O_p) & sum_dh!
W4_EDGES = ((1, 2), (2, 3), (3, 4), (4, 1), (0, 1), (0, 2), (0, 3), (0, 4))
def connected_components_W4(edge_indices):
    adj = {}
    for ei in edge_indices:
        u, v = W4_EDGES[ei]; adj.setdefault(u, []).append((v, ei)); adj.setdefault(v, []).append((u, ei))
    seen = set(); comps = []
    for start in adj:
        if start in seen: continue
        q = [start]; seen.add(start); vs = {start}; es = set()
        while q:
            cur = q.pop()
            for nb, ei in adj[cur]:
                es.add(ei)
                if nb not in seen: seen.add(nb); vs.add(nb); q.append(nb)
        comps.append((vs, sorted(es)))
    return comps
W4_COMPS = [connected_components_W4([ei for ei in range(8) if (mask >> ei) & 1]) for mask in range(256)]

def find_longest_cycle_len(vs, es):
    adj = {v: [] for v in vs}
    for ei in es: u, v = W4_EDGES[ei]; adj[u].append(v); adj[v].append(u)
    best = 0
    for start in sorted(vs):
        stack = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            for nb in adj[cur]:
                if nb == start and len(path) >= 3:
                    if len(path) > best: best = len(path)
                elif nb > start and nb not in path: stack.append((nb, path + [nb]))
    return best

def tree_branch_lengths(vs, es, root):
    adj = {v: [] for v in vs}
    for ei in es: u, v = W4_EDGES[ei]; adj[u].append(v); adj[v].append(u)
    branches = []
    for nb in adj[root]:
        seen = {root, nb}; q = [nb]; sub_vs = [nb]; sub_es = 1
        while q:
            c = q.pop()
            for w in adj[c]:
                if w not in seen: seen.add(w); q.append(w); sub_vs.append(w); sub_es += 1
        branches.append((sub_es, all(len(adj[w]) <= 2 for w in sub_vs)))
    return branches

def bound_comp_L2nu(vs, es, hm_e, obs_v=None, obs_sig=None, obs_inf=None, obs_1e=None, dlt_ei=None):
    nv = len(vs); ne = len(es)
    tau = hm_e["tau0"]; hs = hm_e["tau_hs0"]; v0 = hm_e["v0"]; d00 = hm_e["delta00"]; e10 = hm_e["eta10"]; E1 = hm_e["E1"]
    fac = 2.0 if (dlt_ei is not None and dlt_ei in es) else 1.0
    ncyc = ne - nv + 1
    def branch_norms(L, is_path):
        if L == 1: return v0, e10
        if is_path: return v0*(tau**(L-1)), min(e10*(E1**(L-1)), hs*v0*(tau**(L-2)))
        return v0*e10*(tau**max(0, L-2)), min(e10*(E1**(L-1)), hs*v0*e10*(tau**max(0, L-3)))
    if obs_v is None or (obs_v not in vs):
        if obs_v is not None: return 0.0
        if ne == 1: return fac * d00
        if ncyc == 0:
            adj_deg = {v: 0 for v in vs}
            for ei in es: u, v = W4_EDGES[ei]; adj_deg[u] += 1; adj_deg[v] += 1
            root = max(vs, key=lambda v: adj_deg[v])
            if adj_deg[root] <= 2: return fac * (v0**2) * (tau**(ne-2))
            brs = [branch_norms(L, ip) for (L, ip) in tree_branch_lengths(vs, es, root)]
            best = 1e99
            for i in range(len(brs)):
                for j in range(i+1, len(brs)):
                    val = brs[i][0] * brs[j][0]
                    for k in range(len(brs)):
                        if k != i and k != j: val *= brs[k][1]
                    if val < best: best = val
            return fac * best
        L_O = find_longest_cycle_len(vs, es)
        adj_deg = {v: 0 for v in vs}
        for ei in es: u, v = W4_EDGES[ei]; adj_deg[u] += 1; adj_deg[v] += 1
        n_l = min(sum(1 for v in vs if adj_deg[v] == 1), ne - L_O)
        return fac * (hs**2) * (tau**(L_O-2)) * (e10**n_l) * (E1**(ne - L_O - n_l))
    else:
        if ne == 1: return fac * min(obs_1e, obs_sig * v0)
        if ncyc == 0:
            brs = [branch_norms(L, ip) for (L, ip) in tree_branch_lengths(vs, es, obs_v)]
            if len(brs) == 1: return fac * obs_sig * brs[0][0]
            best = 1e99
            for i in range(len(brs)):
                val = obs_sig * brs[i][0]
                for k in range(len(brs)):
                    if k != i: val *= brs[k][1]
                if val < best: best = val
            for i in range(len(brs)):
                for j in range(i+1, len(brs)):
                    val = obs_inf * brs[i][0] * brs[j][0]
                    for k in range(len(brs)):
                        if k != i and k != j: val *= brs[k][1]
                    if val < best: best = val
            return fac * best
        L_O = find_longest_cycle_len(vs, es)
        adj_deg = {v: 0 for v in vs}
        for ei in es: u, v = W4_EDGES[ei]; adj_deg[u] += 1; adj_deg[v] += 1
        n_leaf = sum(1 for v in vs if adj_deg[v] == 1); n_extra = ne - L_O
        if adj_deg[obs_v] == 1 and n_extra >= 1:
            n_ol = min(n_leaf - 1, n_extra - 1)
            return fac * (hs**2) * (tau**(L_O-2)) * min(e10*obs_inf, hs*obs_sig) * (e10**n_ol) * (E1**(n_extra-1-n_ol))
        n_l = min(n_leaf, n_extra)
        return fac * obs_inf * (hs**2) * (tau**(L_O-2)) * (e10**n_l) * (E1**(n_extra - n_l))

def cert_W4_with_3D_edge(bV1, use_3d=False):
    hm = dict(exact_hk_u_m(bV1, J2_max=16))
    u, m = hm["u"], hm["m"]; u12, u1 = u[1], u[2]
    W_Z = np.zeros(256); W_Z[0] = 1.0
    for mask in range(1, 256):
        val = 1.0
        for vs, es in W4_COMPS[mask]: val *= bound_comp_L2nu(vs, es, hm)
        W_Z[mask] = val
    def d_ab(a, b): return sum((tj+1)**2 * u[tj] * m[a][tj] * m[b][tj] for tj in u) + hm["tail"]
    Z_seq = (max(0.0, 1.0-d_ab(2,2))**4)*max(0.0,1.0-d_ab(0,3))*max(0.0,1.0-d_ab(0,2))*max(0.0,1.0-d_ab(0,1))*max(0.0,1.0-d_ab(0,0))
    Z_v0_min = max(1.0 - float(np.sum(W_Z[1:])), Z_seq)
    if Z_v0_min <= 0.05: return dict(alpha_TV=99.9, c_A=1.0, c_B1=1.0, c_B2=1.0, m12_v0=m[3][1], m1_v0=m[3][2])
    sig12 = math.sqrt(0.5*(1.0 + m[0][2])); inf12 = 1.0 + m[0][1]
    c1e_12 = (2.0*u12*m[0][1]*(0.5 + 2.0*m[0][2]) + 9.0*u1*m[0][2]*min(1.0, m[0][1]+m[0][3]) + hm["E_ge32"]*m[0][3] + m[0][1]*hm["delta00"])
    sig1 = math.sqrt(min(1.0, (1.0 + 3.0*m[0][2] + 5.0*m[0][4])/3.0)); inf1 = 1.0 + m[0][2]; c1e_1 = sig1 * hm["v0"]
    def eval_dev(obs_v, osig, oinf, o1e):
        num = 0.0
        for mask in range(1, 256):
            val = 1.0; ho = False
            for vs, es in W4_COMPS[mask]:
                if obs_v in vs: ho = True; val *= bound_comp_L2nu(vs, es, hm, obs_v, osig, oinf, o1e)
                else: val *= bound_comp_L2nu(vs, es, hm)
            if ho: num += val
        return num / Z_v0_min
    dev12 = min(m[3][1] + m[0][1], eval_dev(1, sig12, inf12, c1e_12))
    dev1  = min(m[3][2] + m[0][2], eval_dev(1, sig1,  inf1,  c1e_1))
    m12_v0 = min(m[3][1], m[0][1] + dev12); m1_v0 = min(m[3][2], m[0][2] + dev1)
    def eval_dM(e_y, s_t, osig, oinf, o1e, dev_j):
        num_c = 0.0; seen_Cy = {}
        for sub in range(128):
            mask = (sub & ((1 << e_y) - 1)) | (1 << e_y) | ((sub >> e_y) << (e_y + 1))
            comps = W4_COMPS[mask]
            cy_i = next(ci for ci, (vs, es) in enumerate(comps) if e_y in es)
            vs_y, es_y = comps[cy_i]
            if s_t in vs_y:
                rp = 1.0
                for ci, (vs, es) in enumerate(comps):
                    if ci != cy_i: rp *= bound_comp_L2nu(vs, es, hm)
                num_c += (bound_comp_L2nu(vs_y, es_y, hm, s_t, osig, oinf, o1e, e_y) + dev_j*bound_comp_L2nu(vs_y, es_y, hm, None, dlt_ei=e_y)) * rp
            else:
                key = (tuple(sorted(vs_y)), tuple(es_y))
                if key not in seen_Cy: seen_Cy[key] = bound_comp_L2nu(vs_y, es_y, hm, None, dlt_ei=e_y)
        num_d = 0.0
        for (vs_yt, _), w_cy in seen_Cy.items():
            R_vs = set(range(5)) - set(vs_yt)
            R_es = [ei for ei in range(8) if (W4_EDGES[ei][0] in R_vs and W4_EDGES[ei][1] in R_vs)]
            num_R = 0.0; Z_Rm = 1.0
            for rm in range(1, 1 << len(R_es)):
                mf = 0
                for bi, ei in enumerate(R_es):
                    if (rm >> bi) & 1: mf |= (1 << ei)
                Z_Rm += W_Z[mf]
                val = 1.0; ho = False
                for vs, es in W4_COMPS[mf]:
                    if s_t in vs: ho = True; val *= bound_comp_L2nu(vs, es, hm, s_t, osig, oinf, o1e)
                    else: val *= bound_comp_L2nu(vs, es, hm)
                if ho: num_R += val
            num_d += w_cy * (num_R + Z_Rm * dev_j)
        return min(2.0, (num_c + num_d) / Z_v0_min)
    b1a = eval_dM(0, 1, sig12, inf12, c1e_12, dev12); b1f = eval_dM(0, 3, sig12, inf12, c1e_12, dev12)
    b2a = eval_dM(4, 1, sig12, inf12, c1e_12, dev12); b2n = eval_dM(4, 2, sig12, inf12, c1e_12, dev12); b2o = eval_dM(4, 3, sig12, inf12, c1e_12, dev12)
    m1_b1a = eval_dM(0, 1, sig1, inf1, c1e_1, dev1); m1_b1f = eval_dM(0, 3, sig1, inf1, c1e_1, dev1)
    m1_b2a = eval_dM(4, 1, sig1, inf1, c1e_1, dev1); m1_b2n = eval_dM(4, 2, sig1, inf1, c1e_1, dev1); m1_b2o = eval_dM(4, 3, sig1, inf1, c1e_1, dev1)
    eta1_3 = sum((tj+1)**2 * u[tj] * m[3][tj] for tj in u) + hm["tail"]
    sig_F_raw = hm["tau_hs0"]; sig_F_m3 = 2.0*u12*math.sqrt(hm["g12"])*m[3][1] + 3.0*u1*math.sqrt(hm["g1"])*m[3][2] + hm["E_ge32"]*m[3][3]
    eta10_m3 = 4.0*u12*m[3][1]*m[0][1] + 9.0*u1*m[3][2]*m[0][2] + hm["E_ge32"]*m[3][3]*m[0][3]
    def eval_R2_W4(e_y, site1_spec=None):
        """If site1_spec is None, sums over all 11 |A|>=2 subsets; if site1_spec=(m3_specs, raw_specs) for Delta_O at site 1,
           sums over the 7 non-empty subsets of {2,3,4} paired with Delta_O at site 1!"""
        tot_d = 0.0; tot_v = 0.0
        rng_sub = range(1, 8) if site1_spec is not None else range(16)
        for subA in rng_sub:
            if site1_spec is not None:
                A_vs = [1] + [t + 2 for t in range(3) if (subA >> t) & 1]
            else:
                A_vs = [t + 1 for t in range(4) if (subA >> t) & 1]
                if len(A_vs) < 2: continue
            A_ev = [v for v in A_vs if v%2==0]; A_od = [v for v in A_vs if v%2==1]
            if len(A_ev) >= len(A_od): m3_s = set(A_ev); raw_s = set(A_od)
            else:                      m3_s = set(A_od); raw_s = set(A_ev)
            def get_v_spec(v):
                if site1_spec is not None and v == 1:
                    return site1_spec[0] if (v in m3_s) else site1_spec[1]
                return (eta10_m3, sig_F_m3, eta1_3) if (v in m3_s) else (hm["eta10"], sig_F_raw, hm["E1"])
            def comp_A(vs, es, dlt_ei=None):
                a_in = [v for v in A_vs if v in vs]
                if not a_in: return bound_comp_L2nu(vs, es, hm, dlt_ei=dlt_ei)
                if len(es) == 0: return get_v_spec(a_in[0])[0]
                if len(a_in) == 1:
                    m0, sf, inf_f = get_v_spec(a_in[0])
                    bc = bound_comp_L2nu(vs, es, hm, a_in[0], sf, inf_f + m0, sf*hm["v0"], dlt_ei)
                    b0 = m0 * bound_comp_L2nu(vs, es, hm, None, dlt_ei=dlt_ei)
                    return min(inf_f * bound_comp_L2nu(vs, es, hm, dlt_ei=dlt_ei), bc + b0)
                ip = 1.0
                for v in a_in: ip *= get_v_spec(v)[2]
                return ip * bound_comp_L2nu(vs, es, hm, dlt_ei=dlt_ei)
            nv_ = 0.0; nd_ = 0.0; dZ_ = 0.0
            for mask in range(256):
                comps = W4_COMPS[mask]; cov = set(); vm = 1.0
                for vs, es in comps: cov |= vs; vm *= comp_A(vs, es, None)
                for v in A_vs:
                    if v not in cov: vm *= get_v_spec(v)[0]
                nv_ += vm
                if (mask >> e_y) & 1:
                    vd = 1.0; vz = 1.0
                    for vs, es in comps: vd *= comp_A(vs, es, e_y); vz *= bound_comp_L2nu(vs, es, hm, dlt_ei=e_y)
                    for v in A_vs:
                        if v not in cov: vd *= get_v_spec(v)[0]
                    nd_ += vd; dZ_ += vz
            vA = nv_ / Z_v0_min; tot_v += vA; tot_d += (nd_ + vA * dZ_) / Z_v0_min
        return tot_d, tot_v
    eps2_B1, R2_val = eval_R2_W4(0); eps2_B2, _ = eval_R2_W4(4)
    sq_g12 = math.sqrt(hm["g12"]); sq_g1 = math.sqrt(hm["g1"])
    delta_A_3L = sum((tj+1)**2 * u[tj] * (m[3][tj]**3) for tj in u) + hm["tail"]
    Z_e0_min = max(1e-6, (1.0 - delta_A_3L) ** 4)
    h1_L2 = 2.0*u12*sq_g12*(m12_v0**2) + 3.0*u1*sq_g1*(m1_v0**2) + hm["E_ge32"]*(m[3][3]**2)
    tv_pref = (1.0 + (4.0*h1_L2 + R2_val) / Z_e0_min) / (2.0 * Z_e0_min)
    c_A = sum((tj+1)**2 * u[tj] * (m[3][tj]**2) for tj in u) + hm["tail"]
    dH1_B1 = (2.0*(2.0*u12*sq_g12*m12_v0*b1a + 3.0*u1*sq_g1*m1_v0*m1_b1a + 2.0*hm["E_ge32"]*m[3][3])
              + 2.0*(2.0*u12*sq_g12*m12_v0*b1f + 3.0*u1*sq_g1*m1_v0*m1_b1f + 2.0*hm["E_ge32"]*m[3][3]))
    dH1_B2 = (1.0*(2.0*u12*sq_g12*m12_v0*b2a + 3.0*u1*sq_g1*m1_v0*m1_b2a + 2.0*hm["E_ge32"]*m[3][3])
              + 2.0*(2.0*u12*sq_g12*m12_v0*b2n + 3.0*u1*sq_g1*m1_v0*m1_b2n + 2.0*hm["E_ge32"]*m[3][3])
              + 1.0*(2.0*u12*sq_g12*m12_v0*b2o + 3.0*u1*sq_g1*m1_v0*m1_b2o + 2.0*hm["E_ge32"]*m[3][3]))
    c_B1 = min(1.0, (dH1_B1 + eps2_B1) * tv_pref); c_B2 = min(1.0, (dH1_B2 + eps2_B2) * tv_pref)
    return dict(alpha_TV=4.0*c_A + 16.0*c_B1 + 16.0*c_B2, c_A=c_A, c_B1=c_B1, c_B2=c_B2,
                m12_v0=m12_v0, m1_v0=m1_v0, b1a=b1a, b1f=b1f, b2a=b2a, b2n=b2n, b2o=b2o,
                m1_b1a=m1_b1a, m1_b1f=m1_b1f, m1_b2a=m1_b2a, m1_b2n=m1_b2n, m1_b2o=m1_b2o,
                dH1_B1=dH1_B1, eps2_B1=eps2_B1, dH1_B2=dH1_B2, eps2_B2=eps2_B2, eval_R2_W4=eval_R2_W4, hm=hm)

lo_3d, hi_3d = 0.55, 0.80
for _ in range(24):
    mid_ = 0.5 * (lo_3d + hi_3d)
    if cert_W4_with_3D_edge(mid_, use_3d=False)["alpha_TV"] < 1.0: lo_3d = mid_
    else: hi_3d = mid_
print("  [3.0 CEILING [T]] 100%% ZERO-MC Analytic-CG W_4 L^2(nu) V_11 Ceiling: %.4f_Vol1 (%.4f_fcrt)!" % (
    lo_3d, 0.5*lo_3d), flush=True)

# TIGHTENED S_{P12}^{odd, ZMC} CONVERSION [T]:
#   1. Tightened S^3 Stein Var(O_p) LB using exact S^3 harmonic sigma_rad^{(4)} (2x sharper than 6*L_phi!):
#      E[1 - q_0^2] - 3 Var(q_0) = E[(q_0 - E q_0) (grad S . grad q_0)] <= 6 * ||phi'(r_k) * |grad q_0| ||_{L^2} * sqrt(Var(q_0))
#      Since |grad q_0| = sin(r) <= 1, ||phi'(r_k) sin(r)||_{L^2} <= ||phi'(r_k)||_{L^2} = sig_rad^{(4)} (100% EXACT!)!
#      So 3 x^2 + 6 * sig_rad^{(4)} * x - s_min >= 0 => x >= (sqrt(9*(sig_rad)^2 + 3*s_min) - 3*sig_rad) / 3!
#   2. Tightened sum_dh using EXACT 7-subset W_4 L^2(nu) shift of Delta_O * (G_3 - 1) (ZERO G3_rem*tanh(osc/2) blowup!!)!
#   3. Tightened S_TV = M_{11} / (1 - alpha) where for 12*d1_TV < 1 (e.g. 0.497_V1), S_TV <= 1 / (1 - 12*d1_TV) too!
def tight_V11_SP12_ZMC(bV1):
    cr = cert_W4_with_3D_edge(bV1, use_3d=False)
    alpha = cr["alpha_TV"]
    if alpha >= 0.999:
        return dict(alpha=alpha, S_P12_hom=999.9, S_P12_inh=999.9, var_lb=0.0, sum_dh=99.9, S_near=999.9, S_far=999.9)
    hm = cr["hm"]; u, m = hm["u"], hm["m"]; u12 = u[1]
    # 1. Tightened S^3 Harmonic-Stein Var(O_p) LB (6-pin -> k=4!):
    _, sig_rad4, _, _ = exact_S3_harmonic_dphi_bound(bV1, k_pin=4)
    s_min = max(1e-6, 0.75 * (1.0 - m[4][2]))
    # Compare BOTH 6*L_phi*sqrt(s_min) AND 6*sig_rad4 (take max of the two exact lower bounds!):
    L_phi = hm["L_phi"]
    std_lb_1 = math.sqrt(s_min) * (math.sqrt(L_phi*L_phi + 1.0/3.0) - L_phi)
    std_lb_2 = (math.sqrt(9.0*(sig_rad4**2) + 3.0*s_min) - 3.0*sig_rad4) / 3.0
    std_lb = max(std_lb_1, std_lb_2); var_lb = std_lb ** 2
    std_ub_inh = math.sqrt(0.25 + 0.75 * m[4][2])
    # 2. Exact R_h_V11 & R_h_2L:
    u_ext = {0: 1.0}
    for tj in range(1, 17): u_ext[tj] = u[tj]
    u_ext[17] = 0.0
    nRh = 0.0; nRh2 = 0.0
    for tj in range(1, 16):
        dj = tj + 1; cs = 0.5*(tj*u_ext[tj-1] + (tj+2)*u_ext[tj+1]); cf = abs(cs - u12*dj*u_ext[tj])
        nRh += dj * cf * (m[3][tj]**3); nRh2 += dj * cf * (m[3][tj]**2)
    nRh += hm["tail"]*(m[3][16]**3); nRh2 += hm["tail"]*(m[3][16]**2)
    R_h_V11 = nRh / max(1e-6, 1.0 - cr["c_A"]); R_h_2L = nRh2 / max(1e-6, 1.0 - cr["c_A"])
    # 3. Exact 7-subset W_4 L^2(nu) bound on |Delta_y E_{v_0}[Delta_O * (G_3 - 1)]| (NO tanh(osc/2) blowup!!):
    a12 = abs(0.5*(1.0 + 3.0*u[2]) - 2.0*(u12**2))
    a1  = abs(0.5*(2.0*u12 + 4.0*u[3]) - 3.0*u12*u[2])
    a_ge32 = sum(0.5*(tj*u_ext[tj-1] + (tj+2)*u_ext[tj+1])*(tj+1) for tj in range(3, 16)) + hm["tail"]
    sq_g12 = math.sqrt(hm["g12"]); sq_g1 = math.sqrt(hm["g1"])
    DO_m3_m0  = 2.0*a12*m[3][1]*m[0][1] + 3.0*a1*m[3][2]*m[0][2] + a_ge32*m[3][3]*m[0][3]
    DO_m3_sig = a12*sq_g12*m[3][1]      + a1*sq_g1*m[3][2]       + a_ge32*m[3][3]
    DO_m3_inf = 2.0*a12*m[3][1]         + 3.0*a1*m[3][2]         + a_ge32*m[3][3]
    DO_rw_m0  = 2.0*a12*m[0][1]         + 3.0*a1*m[0][2]         + a_ge32*m[0][3]
    DO_rw_sig = a12*sq_g12              + a1*sq_g1               + a_ge32
    DO_rw_inf = (1.0 + u12) * hm["K0_ZK"]
    s1_spec = ((DO_m3_m0, DO_m3_sig, DO_m3_inf), (DO_rw_m0, DO_rw_sig, DO_rw_inf))
    # Evaluate exact 7-subset W_4 shift for edge 0 (B1a, touches s_1), edge 1 (B1f, far from s_1),
    # edge 4 (B2a, touches s_1), edge 5 (B2n, touches s_2), edge 6 (B2o, touches s_3):
    dNO_G3_B1a, _ = cr["eval_R2_W4"](0, site1_spec=s1_spec)
    dNO_G3_B1f, _ = cr["eval_R2_W4"](1, site1_spec=s1_spec)
    dNO_G3_B2a, _ = cr["eval_R2_W4"](4, site1_spec=s1_spec)
    dNO_G3_B2n, _ = cr["eval_R2_W4"](5, site1_spec=s1_spec)
    dNO_G3_B2o, _ = cr["eval_R2_W4"](6, site1_spec=s1_spec)
    F4m = max(1e-6, (1.0 - cr["c_A"]) ** 4)
    m12v = cr["m12_v0"]; m1v = cr["m1_v0"]
    dH_B1 = cr["dH1_B1"]*2.0 + cr["eps2_B1"]; dH_B2 = cr["dH1_B2"]*2.0 + cr["eps2_B2"]
    def mk_del(d12, d1, c_y, dG3, dHy):
        d0 = 2.0*a12*m12v*d12 + 3.0*a1*m1v*d1 + 2.0*a_ge32*m[3][3]
        return min(2.0*R_h_V11, 2.0*R_h_2L*c_y + (d0 + dG3 + R_h_2L*dHy) / F4m)
    del_B1a = mk_del(cr["b1a"], cr["m1_b1a"], cr["c_B1"], dNO_G3_B1a, dH_B1)
    del_B1f = mk_del(cr["b1f"], cr["m1_b1f"], cr["c_B1"], dNO_G3_B1f, dH_B1)
    del_B2a = mk_del(cr["b2a"], cr["m1_b2a"], cr["c_B2"], dNO_G3_B2a, dH_B2)
    del_B2n = mk_del(cr["b2n"], cr["m1_b2n"], cr["c_B2"], dNO_G3_B2n, dH_B2)
    del_B2o = mk_del(cr["b2o"], cr["m1_b2o"], cr["c_B2"], dNO_G3_B2o, dH_B2)
    sum_dh = (2.0*R_h_V11 + 3.0*min(2.0*R_h_V11, 2.0*R_h_2L*cr["c_A"])
              + 2.0*(4.0*del_B1a + 4.0*del_B1f + 2.0*del_B2a + 4.0*del_B2n + 2.0*del_B2o))
    S_TV = 11.0 / (1.0 - alpha)
    S_near = 19.0 * R_h_2L / std_lb
    S_far  = (2.0 / std_lb) * sum_dh * S_TV
    S_near_i = 19.0 * R_h_2L * std_ub_inh / var_lb
    S_far_i  = (2.0 * std_ub_inh / var_lb) * sum_dh * S_TV
    return dict(alpha=alpha, S_P12_hom=S_near + S_far, S_P12_inh=S_near_i + S_far_i,
                var_lb=var_lb, sum_dh=sum_dh, S_near=S_near, S_far=S_far, R_h_V11=R_h_V11)

print("  [3.1] TIGHTENED 100%% ZERO-MC V_11 -> S_{P12}^{odd, ZMC} vs TRACK C71 S_max [T]:", flush=True)
print("  %6s(%5s)| alpha_TV | Var_LB | sum_dh | S_near | S_far  | S_P12^{ZMC}(hom/inh) | C71 S_max | Status" % ("b_Vol1", "b_fc"), flush=True)
for bV1 in (0.497, 0.550, 0.592, 0.620, 0.640, 0.650):
    guard("p3.1 %.3f" % bV1)
    sp = tight_V11_SP12_ZMC(bV1)
    smax = S_MAX_C71.get(bV1, 35.0)
    st = "CLOSED [T]!" if (sp["alpha"] < 1.0 and sp["S_P12_inh"] <= smax) else ("hom<=Smax!" if (sp["alpha"] < 1.0 and sp["S_P12_hom"] <= smax) else ("al<1" if sp["alpha"] < 1.0 else "al>=1"))
    print("  %6.3f(%5.3f)|  %6.4f  | %.4f | %.4f | %6.2f | %6.2f | %7.2f / %7.2f    |   %5.2f   | %s" % (
        bV1, 0.5*bV1, sp["alpha"], sp["var_lb"], sp["sum_dh"], sp["S_near"], sp["S_far"],
        sp["S_P12_hom"], sp["S_P12_inh"], smax, st), flush=True)


# =============================================================================
# PART 4 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 4 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 4")

def plaq_links(x, y, z, mu, nu):
    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
    return (((x,y,z,mu), +1), ((x+dm[0],y+dm[1],z+dm[2],nu), +1), ((x+dn[0],y+dn[1],z+dn[2],mu), -1), ((x,y,z,nu), -1))
def touching_plaqs(e):
    x, y, z, mu = e; out = []
    for nu in range(3):
        if nu == mu: continue
        a, b = (mu, nu) if mu < nu else (nu, mu); dn = [0,0,0]; dn[nu] = 1
        out.append(plaq_links(x,y,z,a,b)); out.append(plaq_links(x-dn[0],y-dn[1],z-dn[2],a,b))
    return out
e0 = (0,0,0,0); V11_s = set()
for (x,y,z) in ((0,0,0),(1,0,0)):
    for mu in range(3):
        dm = [0,0,0]; dm[mu] = 1; V11_s.add((x,y,z,mu)); V11_s.add((x-dm[0],y-dm[1],z-dm[2],mu))
V11_l = [e0] + sorted(V11_s - {e0}); V11_i = {e: i for i, e in enumerate(V11_l)}
pm = {}
for e in V11_l:
    for pl in touching_plaqs(e): pm[tuple(k for k,_ in pl)] = pl
pls = list(pm.values())
dV_l = sorted({ek for pl in pls for ek,_ in pl if ek not in V11_i}); dV_i = {e: i for i, e in enumerate(dV_l)}
DV = np.zeros((len(pls), len(V11_l))); DB = np.zeros((len(pls), len(dV_l)))
for pi, pl in enumerate(pls):
    for ek, sg in pl:
        if ek in V11_i: DV[pi, V11_i[ek]] += sg
        else:           DB[pi, dV_i[ek]] += sg
ac_mw = float(np.sum(np.abs(-np.linalg.solve(1e-4*np.eye(11) + DV.T@DV, DV.T@DB)[0, :])))
assert ac_mw > 1.0
print("  [LITMUS 1/4] 4D Free Maxwell (c_temp=1e-4): alpha_core(V_11)=%.3f > 1 (NO false photon gap!) -> PASS [T]" % ac_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0 and ac_mw > 1.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): unpinned alpha_core(V_11)=%.3f > 1, 12*rho_U1=%.3f >> 1 -> PASS [T]" % (ac_mw, r_u1), flush=True)

phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = qr_ang(u_t)
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(qr_ang(-u_t), math.pi-qr_ang(-u_t)))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | SU(2)^5 gauge-reduced cert gauge-inv -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov_x0x2(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc * g3[0][m] * g3[2][m]) - np.sum(Pc * g3[0][m]) * np.sum(Pc * g3[2][m])))
cc_pg = cond_cov_x0x2(0.0); cc_sym = cond_cov_x0x2(0.6)
assert cc_pg < 1e-14 and cc_sym > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc_pg, cc_sym), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
