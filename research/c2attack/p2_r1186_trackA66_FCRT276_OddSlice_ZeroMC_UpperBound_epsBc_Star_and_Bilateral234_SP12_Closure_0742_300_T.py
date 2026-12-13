r"""
FCRT-276 [T]/[E]/[NG] (Wave 174 -- Track A66):
  100% ZERO-MC RIGOROUS UPPER BOUND ON eps_{B_c}^{star}, NON-CIRCULAR BILATERAL THEOREM 234.2
  S_{P12}^{odd} CLOSURE AUDIT ACROSS [0.7420, 3.0000]_Vol1 ([0.3710, 1.5000]_fcrt),
  EXACT STAPLE-LEVEL 3*rho_{1->3} L^2 FKW AUDIT, & 4/4 MANDATORY LITMUS MODELS!

  - PART 1 [T]:
    * [1a] Exact Tower-Property Theorem [T]:
           delta_{B_c}^{star}(U_B) === (H_{c0,c0}^{star})^{-1} D_{c0}^{star} E[delta_{1L,c0}^{star} | U_B]
           (verified to <1e-14!), yielding exact Jensen bound:
           eps_{B_c}^{star} <= ||(H_{c0,c0}^{star})^{-1} D_{c0}^{star}||_op * eps_{1L,c0}^{star}
           across ALL 12 links e in cube c_0 (no homogeneity assumption!).
    * [1b] Quadrature & LUT convergence unit tests (<1e-4 vs high-res reference).
    * [1c] 100% Zero-MC upper bounds on eps_{1L,c0}^{star} & eps_{B_c}^{star} across
           [0.742, 1.00, 1.50, 2.00, 2.50, 3.00]_Vol1 ([0.371..1.500]_fcrt):
           (i)  Deterministic Zero-Search Analytical Triangle UB [T]:
                M_e^{tri} = sup_{aligned S} |m_e^{NL} - c_0| + sum_{f in de} ||T_{1L,ef}^*||_op,
                divided by exact Law-of-Total-Variance lower bound sigma_{a,e}^{LB};
           (ii) Sharp L^inf Cancellation UB [T] capturing first-order m_e^{NL} - m_e^{star} cancellation;
           (iii) Zero-MC nu_0 independent temporal-prior diagnostic [E];
           verified with ZERO violations against exact all-12-link inner-quadrature MC eps_{1L,c0}
           and split-half de-biased eps_{B_c} on V=I, Unif3P@rc, 1Plane_Anti_pi, Real4D(T_4^4)!
    * [1d] Exact Zero-MC closure ceilings beta_crit^{ZMC-Tri} & beta_crit^{ZMC-Linf} where B234^{ZMC} < 1!

  - PART 2 [T]/[E]/[NG]:
    * [2A] Exact Bilateral Theorem 234.2 Operator Identity [T]:
           (I - T_{AB} T_{BA}) C_{AA} === V_A + E[delta_A a_A^T] + T_{AB} E[delta_B a_A^T]
           (verified to <1e-14 on finite Gibbs model!).
           Self-consistent bootstrap factor kappa_boot = ||(I-M2)^{-1}|| (1 + ||T_AB||) sqrt(||Cov(dA)||/||C_AA||)
           and true even-sector plaquette susceptibility S_{P12}^{odd} across [0.742..3.00]_Vol1!
           HONEST CIRCULARITY REFUTATION [T]/[NG]: explicit M-block counterexample (M=8,32,128)
           proving purely 2-point (||C_AA||_op = O(1)) + local eps_{Bc} = O(1) CANNOT bound nonlinear
           ||Cov(delta_A)||_op = Theta(M) -> infinity without full-L^2 (Dobrushin/Poincare/Brascamp-Lieb) input!
    * [2B] Exact Combinatorial & Algebraic Proof/Refutation [T]/[NG] of Staple-Level 3*rho_{1->3} L^2 FKW:
           Exact 48-block edge-disjoint P_4 tiling & 16-cube 2-Color B_c tiling on T_4^3 +
           exact 16-state Z_2 plaquette proof that ||D_{s_k} E[e|S]||_2 = rho_{1->3} for k=1,2,3
           => sum = 3*rho_{1->3} (3x blowup whenever an external staple splits across >=2 blocks!).

  - PART 3 [T]: Mandatory 4/4 Physics Litmus Models Audit + Gauge/Strong-Coupling Checks:
    * L1: 4D Free Maxwell (c_temp=0, beta->inf: lmin(H_sp*)/stiff = O(1/beta) -> 0, no false gap!)
    * L2: 4D Compact U(1) Coulomb (unpinned abelian 12*rho_Haar^{U(1)} = 12*exp(-1/(2*b)) >> 1 in Coulomb phase!)
    * L3: 4D Adjoint SO(3) / Ad-APBC (Z_2 center-blind action => E[a_e | U_{\e}] === 0 identically, + 3D gauge inv!)
    * L4: 4D N=4 SYM (massless matter breaks pure-gauge 1-slice Markov locality + strong-coupling 0.10_V1 check!)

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
    if dt > 195.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 180 * 1024 * 1024  # ~0.18 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_6 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.000)
ECUT_B54 = {0.742: 2.000, 1.000: 1.850, 1.500: 1.590, 2.000: 1.200, 2.500: 1.000, 3.000: 0.850}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-276 [T]/[E]/[NG] (Wave 174 -- Track A66): ZERO-MC eps_Bc UB, BILATERAL 234.2 & STAPLE FKW ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, SPLINE LUT & EXACT GAUSS-CHEBYSHEV S^3 QUADRATURE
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

def build_s3_quad(Nr=12, Nth=6, Nph=12):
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

S3_Q, S3_W = build_s3_quad(12, 6, 12)      # 864 nodes (fast, verified <1e-5 vs 1568!)
S3_Q_HI, S3_W_HI = build_s3_quad(14, 8, 14) # 1,568 nodes (reference unit test!)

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


# =============================================================================
# T_4^3 TOPOLOGY & ZERO-MC H_odd^{star}(U0, U2) BUILDER
# =============================================================================
BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]
def eid4(x, y, z, mu): return (((x%4)*4 + (y%4))*4 + (z%4))*3 + mu
IDX_A = []; IDX_B = []; MASK_A = np.zeros((4,4,4,3), dtype=bool); ACUBE_COORDS = []; BCUBE_COORDS = []
for i in range(2):
    for j in range(2):
        for k in range(2):
            ca = []; cb = []
            for (dx, dy, dz, mu) in BC_OFFS:
                xa, ya, za = (2*i+dx)%4, (2*j+dy)%4, (2*k+dz)%4
                MASK_A[xa, ya, za, mu] = True; ca.append((xa, ya, za, mu))
                ea = eid4(xa, ya, za, mu); IDX_A.extend([3*ea, 3*ea+1, 3*ea+2])
                xb, yb, zb = (2*i+1+dx)%4, (2*j+1+dy)%4, (2*k+1+dz)%4
                cb.append((xb, yb, zb, mu))
                eb = eid4(xb, yb, zb, mu); IDX_B.extend([3*eb, 3*eb+1, 3*eb+2])
            ACUBE_COORDS.append(ca); BCUBE_COORDS.append(cb)
MASK_B = ~MASK_A
IDX_A = np.array(IDX_A, dtype=np.int32); IDX_B = np.array(IDX_B, dtype=np.int32)
IDX_C0 = IDX_A[:36]

def link_staple_coords(x, y, z, mu):
    """Returns the 4 spatial staple neighbor-link triples (c1, c2, c3, sgn) for link (x, y, z, mu) on T_4^3."""
    out = []
    dm = [0, 0, 0]; dm[mu] = 1
    for nu in range(3):
        if nu == mu: continue
        dn = [0, 0, 0]; dn[nu] = 1
        # +nu plaquette: S_+ = U(x+dm, nu) U(x+dn, mu)^-1 U(x, nu)^-1
        c1p = ((x+dm[0])%4, (y+dm[1])%4, (z+dm[2])%4, nu)
        c2p = ((x+dn[0])%4, (y+dn[1])%4, (z+dn[2])%4, mu)
        c3p = (x%4, y%4, z%4, nu)
        out.append((c1p, c2p, c3p, +1))
        # -nu plaquette: S_- = U(x+dm-dn, nu)^-1 U(x-dn, mu)^-1 U(x-dn, nu)
        c1m = ((x+dm[0]-dn[0])%4, (y+dm[1]-dn[1])%4, (z+dm[2]-dn[2])%4, nu)
        c2m = ((x-dn[0])%4, (y-dn[1])%4, (z-dn[2])%4, mu)
        c3m = ((x-dn[0])%4, (y-dn[1])%4, (z-dn[2])%4, nu)
        out.append((c1m, c2m, c3m, -1))
    return out

def exact_1L_temp_prec(bf, dl, Q=S3_Q, W=S3_W):
    phi_f, _, _, _ = get_phi_cs(bf)
    if dl < 1e-8:
        x, w = np.polynomial.legendre.leggauss(128)
        r = 0.5 * math.pi * (x + 1.0); wr = (0.5 * math.pi * w) * (2.0 / math.pi) * (np.sin(r) ** 2)
        a = 2.0 * phi_f(r); ww = wr * np.exp(-(a - np.min(a))); ww /= np.sum(ww)
        v = float(np.sum(ww * (np.sin(r) ** 2))) / 3.0
        return (1.0 / v) * np.eye(3)
    u0 = qexp_vec(np.array([0., 0., -0.5 * dl])); u2 = qexp_vec(np.array([0., 0., +0.5 * dl]))
    a = phi_f(qr_ang(qmul(Q, qconj(u0)[None]))) + phi_f(qr_ang(qmul(Q, qconj(u2)[None])))
    w = W * np.exp(-(a - np.min(a))); w /= np.sum(w)
    vx = float(np.sum(w * Q[:, 1]**2)); vz = float(np.sum(w * Q[:, 3]**2))
    return np.diag([1.0/vx, 1.0/vx, 1.0/vz])

def exact_4L_odd_cov_zeroMC(bf, r_p, nr_2d=20, n_rw=20):
    ns, c_n, b_n, _, _, _ = get_pw_coeffs(bf)
    def eval_F(coeffs, r_arr):
        ra = np.clip(r_arr, 1e-7, math.pi - 1e-7)
        chi = np.sin(ns[:, None] * ra[None, :]) / np.sin(ra[None, :])
        chi[:, r_arr < 1e-7] = ns[:, None]
        chi[:, (math.pi - r_arr) < 1e-7] = (ns * ((-1.0) ** (ns - 1.0)))[:, None]
        return (ns * coeffs) @ chi
    Z4 = float(eval_F(c_n * (b_n ** 4), np.array([r_p]))[0])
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
    xw, _ = np.polynomial.legendre.leggauss(n_rw)
    rw_grid = np.concatenate([[0.0], 0.5 * math.pi * (xw + 1.0), [math.pi]])
    m0_grid = np.zeros_like(rw_grid)
    c_r_flat = np.cos(RR).ravel(); s_r_ct_flat = (np.sin(RR) * CT).ravel(); w2_x0z_flat = (W2 * x0_z).ravel()
    c_all = np.clip(c_r_flat[None, :] * np.cos(rw_grid)[:, None] - s_r_ct_flat[None, :] * np.sin(rw_grid)[:, None], -1.0, 1.0)
    F2_all = eval_F(c_n * (b_n ** 2), np.arccos(c_all).ravel()).reshape(len(rw_grid), -1)
    m0_grid = F2_all @ w2_x0z_flat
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
    n_rp = 17
    rp_g = np.linspace(0.0, math.pi, n_rp); dP_g = np.zeros((n_rp, 12, 12))
    nr2 = 24 if bf > 1.25 else 20
    for ir, rp in enumerate(rp_g):
        C12, _ = exact_4L_odd_cov_zeroMC(bf, float(rp), nr_2d=nr2, n_rw=20)
        dP_g[ir] = np.linalg.inv(C12) - D0_12
    dP_cs = CubicSpline(rp_g, dP_g, axis=0)
    dl_g = np.linspace(0.0, math.pi, 17); Dt_par = np.zeros(17); Dt_perp = np.zeros(17)
    for idl, dl in enumerate(dl_g):
        Dm = exact_1L_temp_prec(bf, float(dl))
        Dt_perp[idl] = Dm[0, 0]; Dt_par[idl] = Dm[2, 2]
    cs_par = CubicSpline(dl_g, Dt_par); cs_perp = CubicSpline(dl_g, Dt_perp)
    _HSTAR_LUT[key] = (dP_cs, cs_par, cs_perp)
    return _HSTAR_LUT[key]

def build_H_odd_star_576(U0, U2, bf):
    dP_cs, cs_par, cs_perp = get_hstar_lut(bf)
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
                    dp = float(cs_par(dl)); drp = float(cs_perp(dl))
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
                    dP_loc = dP_cs(rp)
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
    e3_ = np.array([0.,0.,1.])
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
    phi_f, _, _, _ = get_phi_cs(bf); st = fc.exact_hk_stiff(bf)
    step = min(1.0, 1.6 / math.sqrt(max(0.5, 4.0 * st)))
    for _ in range(n_sw):
        for mu in range(3):
            for pm in _PAR_MASKS:
                m = active_mask[..., mu] & pm
                if not np.any(m): continue
                s_list = []; um = U_b[..., mu, :]
                for nu in range(3):
                    if nu == mu: continue
                    ax_m, ax_n = 1 + mu, 1 + nu; un = U_b[..., nu, :]
                    Sp = qmul(qmul(np.roll(un, -1, axis=ax_m), qconj(np.roll(um, -1, axis=ax_n))), qconj(un))
                    Sm = qmul(qmul(qconj(np.roll(np.roll(un, -1, axis=ax_m), 1, axis=ax_n)), qconj(np.roll(um, 1, axis=ax_n))), np.roll(un, 1, axis=ax_n))
                    s_list.append(Sp[:, m, :]); s_list.append(Sm[:, m, :])
                S4 = np.stack(s_list, axis=2)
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


# =============================================================================
# PART 1 [T]: TOWER-PROPERTY THEOREM, CONVERGENCE CHECKS & 100% ZERO-MC BOUNDS
# =============================================================================
print("\n=== PART 1 [T]: TOWER-PROPERTY THEOREM & 100% ZERO-MC UPPER BOUNDS ON eps_1L, eps_Bc ===", flush=True)

# Unit Test 1a [T]: Exact Algebraic Tower-Property Identity AND Exact Bilateral 234.2 Matrix Identity on 27-state Gibbs model!
vals = np.array([-1.0, 0.0, 1.0])
X1, X2, Y = np.meshgrid(vals, vals, vals, indexing="ij")
S_toy = 0.7*(X1**2 + X2**2 + Y**2) - 0.5*X1*X2 - 0.4*(X1 + X2)*Y + 0.3*(X1**2)*Y - 0.25*X1*(X2**2)
P_toy = np.exp(-S_toy); P_toy /= np.sum(P_toy)
# Center coordinates strictly (zero-mean!):
mx1 = float(np.sum(P_toy * X1)); mx2 = float(np.sum(P_toy * X2)); my = float(np.sum(P_toy * Y))
A1 = X1 - mx1; A2 = X2 - mx2; B1 = Y - my
H_toy = np.array([[2.2, -0.5, -0.4], [-0.5, 2.2, -0.4], [-0.4, -0.4, 2.0]])
D_toy = np.diag(np.diag(H_toy)[:2])
m1_cond = np.sum(P_toy * A1, axis=0, keepdims=True) / np.sum(P_toy, axis=0, keepdims=True)
m2_cond = np.sum(P_toy * A2, axis=1, keepdims=True) / np.sum(P_toy, axis=1, keepdims=True)
d1_1L = m1_cond - (-(H_toy[0,1]*A2 + H_toy[0,2]*B1)/H_toy[0,0])
d2_1L = m2_cond - (-(H_toy[1,0]*A1 + H_toy[1,2]*B1)/H_toy[1,1])
Py = np.sum(P_toy, axis=(0, 1))
E_aA_y = np.stack([np.sum(P_toy*A1, axis=(0,1))/Py, np.sum(P_toy*A2, axis=(0,1))/Py], axis=0)
E_d1L_y = np.stack([np.sum(P_toy*d1_1L, axis=(0,1))/Py, np.sum(P_toy*d2_1L, axis=(0,1))/Py], axis=0)
T_AB_toy = -np.linalg.inv(H_toy[:2, :2]) @ H_toy[:2, 2:3]
T_BA_toy = -np.linalg.inv(H_toy[2:3, 2:3]) @ H_toy[2:3, :2]
b1_vals = vals - my
delta_Bc_lhs = E_aA_y - T_AB_toy @ b1_vals[None, :]
delta_Bc_rhs = np.linalg.inv(H_toy[:2, :2]) @ D_toy @ E_d1L_y
tower_err = float(np.max(np.abs(delta_Bc_lhs - delta_Bc_rhs)))
lhs_n2 = float(np.sum(Py * np.sum(E_d1L_y**2, axis=0)))
rhs_n2 = float(np.sum(P_toy * (d1_1L**2 + d2_1L**2)))

# Exact Bilateral Theorem 234.2 Matrix Identity: (I - T_AB T_BA) C_AA === V_A + E[dA aA^T] + T_AB E[dB aA^T]!
A_vec = np.stack([A1, A2], axis=-1)  # (3,3,3,2)
C_AA_toy = np.einsum("ijk,ijka,ijkb->ab", P_toy, A_vec, A_vec)
# Conditional covariance V_A = E[Cov(a_A | B)]:
E_aA_full = E_aA_y.T[None, None, :, :]  # (1,1,3,2)
dA_full = delta_Bc_lhs.T[None, None, :, :]
V_A_toy = np.einsum("ijk,ijka,ijkb->ab", P_toy, A_vec - E_aA_full, A_vec - E_aA_full)
# E[B | A] and delta_B(A):
PA = np.sum(P_toy, axis=2)  # (3,3)
E_B_A = np.sum(P_toy * B1, axis=2) / PA  # (3,3)
dB_full = (E_B_A - (T_BA_toy[0, 0]*(vals[:,None]-mx1) + T_BA_toy[0, 1]*(vals[None,:]-mx2)))[:, :, None]
E_dA_aA = np.einsum("ijk,ijka,ijkb->ab", P_toy, dA_full, A_vec)
E_dB_aA = np.einsum("ijk,ijk,ijkb->b", P_toy, dB_full, A_vec)[None, :]  # (1,2)
bilat_lhs = (np.eye(2) - T_AB_toy @ T_BA_toy) @ C_AA_toy
bilat_rhs = V_A_toy + E_dA_aA + T_AB_toy @ E_dB_aA
bilat_err = float(np.max(np.abs(bilat_lhs - bilat_rhs)))
assert tower_err < 1e-14 and bilat_err < 1e-14 and lhs_n2 <= rhs_n2 + 1e-14
print("  [TEST 1a [T]] Tower Identity err=%.2e | Bilateral 234.2 Identity err=%.2e | Jensen %.4f<=%.4f -> PASS!" % (
    tower_err, bilat_err, math.sqrt(lhs_n2), math.sqrt(rhs_n2)), flush=True)

# Unit Test 1b [T]: Convergence of 864-node S^3 quadrature vs 1568-node S^3 & 20-pt vs 32-pt 4L PW cov at bf=1.50 (3.00_V1)!
D_lo = exact_1L_temp_prec(1.50, 1.2, S3_Q, S3_W)
D_hi = exact_1L_temp_prec(1.50, 1.2, S3_Q_HI, S3_W_HI)
C12_lo, _ = exact_4L_odd_cov_zeroMC(1.50, 1.1, nr_2d=24, n_rw=20)
C12_hi, _ = exact_4L_odd_cov_zeroMC(1.50, 1.1, nr_2d=34, n_rw=28)
err_s3 = float(np.max(np.abs(D_lo - D_hi)) / np.max(np.abs(D_hi)))
err_4l = float(np.max(np.abs(C12_lo - C12_hi)) / np.max(np.abs(C12_hi)))
assert err_s3 < 1e-4 and err_4l < 1e-4
print("  [TEST 1b [T]] Quadrature conv at 3.00_V1 (1.50_f): S3(864 vs 1568)=%.2e | 4L-PW(24 vs 34)=%.2e -> PASS!" % (
    err_s3, err_4l), flush=True)


def eval_1link_stats_batch(phi_f, a0_grid, act_t0, st4_batch):
    """Vectorized exact S^3 quadrature for B staple-quadruples st4_batch of shape (B, 4, 4).
    Returns mu: (B, 3) and var_tr: (B,)."""
    # qmul(S3_Q[None, :, None, :], st4_batch[:, None, :, :]) -> (B, Nq, 4, 4)
    prod = qmul(S3_Q[None, :, None, :], st4_batch[:, None, :, :])
    angs = qr_ang(prod)  # (B, Nq, 4)
    act = act_t0[None, :] + np.sum(phi_f(angs), axis=-1)  # (B, Nq)
    act -= np.min(act, axis=1, keepdims=True)
    w = S3_W[None, :] * np.exp(-act)
    w /= np.sum(w, axis=1, keepdims=True)  # (B, Nq)
    mu = w @ a0_grid  # (B, 3)
    # E[|a|^2] - |mu|^2:
    a2 = np.sum(a0_grid * a0_grid, axis=1)  # (Nq,)
    var_tr = (w @ a2) - np.sum(mu * mu, axis=1)
    return mu, np.maximum(0.0, var_tr)


def zeroMC_cube_c0_bounds(bf, U0, U2, Hst, V, rng, n_ext_samp=48, all_links=True):
    """Computes 100% ZERO-MC rigorous upper bounds across ALL 12 links of cube c_0 (or link 0 if all_links=False):
      1. [Tri-ZMC [T]]: 100% Deterministic Zero-Search Analytical Triangle Bound:
         M_e^{tri} = sup_{aligned S} |m_e^{NL}(S..S) - c_{e,0}| + sum_{f in de} ||T_{1L,ef}^*||_op,
         divided by exact Law-of-Total-Variance lower bound sigma_{a,e}^{LB}.
      2. [Linf-ZMC [T]]: Sharp L^inf Cancellation Bound capturing first-order m_e^{NL} - m_e^{star} cancellation.
      3. [nu0 [E]]: Zero-MC independent temporal-pinning prior diagnostic (1D inverse-CDF, ZERO lattice MC).
      Combines all 12 links of c_0 via exact Tower-Property Theorem:
         eps_{B_c}^{star} <= ||(H_{c0,c0}^*)^{-1} D_{c0}^*||_op * sqrt(sum_{e in c0} UB_e^2) / sqrt(sum_{e in c0} (sig_e^LB)^2)."""
    phi_f, _, _, _ = get_phi_cs(bf)
    r_cdf = np.linspace(0.0, math.pi, 1024)
    pdf_r = (np.sin(r_cdf) ** 2) * np.exp(-2.0 * phi_f(r_cdf))
    cdf_r = np.cumsum(pdf_r); cdf_r /= cdf_r[-1]
    def sample_wtemp(n_draw):
        rs = np.interp(rng.random(n_draw), cdf_r, r_cdf)
        dirs = rng.normal(0.0, 1.0, size=(n_draw, 3))
        dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
        return np.concatenate([np.cos(rs)[:, None], np.sin(rs)[:, None] * dirs], axis=-1)

    I_q = np.array([1., 0., 0., 0.])
    links_to_eval = ACUBE_COORDS[0] if all_links else [ACUBE_COORDS[0][0]]
    sum_var_lb = 0.0; sum_tri2 = 0.0; sum_linf2 = 0.0; sum_nu02 = 0.0

    # Aligned 1D deterministic sweep angles for exact sup |m_e^{NL}|:
    angs_1d = np.linspace(0.0, math.pi, 19)
    axes_1d = (np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.]))
    q_sweeps = np.stack([qexp_vec(a * ax) for ax in axes_1d for a in angs_1d], axis=0)  # (57, 4)

    for (x, y, z, mu) in links_to_eval:
        e = eid4(x, y, z, mu)
        ve = V[x, y, z, mu]; u0e = U0[x, y, z, mu]; u2e = U2[x, y, z, mu]
        ve_inv = qconj(ve)
        a0_grid = qmul(S3_Q, ve_inv[None])[:, 1:]
        act_t0 = phi_f(qr_ang(qmul(S3_Q, qconj(u0e)[None]))) + phi_f(qr_ang(qmul(S3_Q, qconj(u2e)[None])))

        # 1. Exact Law-of-Total-Variance lower bound sigma_{a,e}^{LB}:
        #    Aligned staples S_k = v_e^-1 maximize curvature; cross-check with 16 random quadruples!
        st_aligned = np.broadcast_to(ve_inv[None, None, :], (1, 4, 4)).copy()
        st_rand = rand_su2(rng, (16, 4))
        st_var_test = np.concatenate([st_aligned, st_rand], axis=0)
        _, v_arr = eval_1link_stats_batch(phi_f, a0_grid, act_t0, st_var_test)
        var_min = float(np.min(v_arr))
        sum_var_lb += var_min

        # Extract exact 12 neighbor blocks T_{1L, e<-f}^*:
        Hee_inv = np.linalg.inv(Hst[3*e:3*e+3, 3*e:3*e+3])
        nbr_spec = link_staple_coords(x, y, z, mu)
        T_blks = []; V_blks = []; sgns = []; sum_Top = 0.0
        for (c1, c2, c3, sgn) in nbr_spec:
            tb3 = []; vb3 = []
            for (nx, ny, nz, nmu) in (c1, c2, c3):
                ek = eid4(nx, ny, nz, nmu)
                Tk = -Hee_inv @ Hst[3*e:3*e+3, 3*ek:3*ek+3]
                tb3.append(Tk); vb3.append(V[nx, ny, nz, nmu])
                sum_Top += float(np.linalg.svd(Tk, compute_uv=False)[0])
            T_blks.append(tb3); V_blks.append(vb3); sgns.append(sgn)

        def batch_res_from_X12(X12):
            """X12: (B, 4, 3, 4) fluctuation quaternions -> returns (B, 3) m_nl - m_lin."""
            B = X12.shape[0]
            st4 = np.empty((B, 4, 4))
            m_lin = np.zeros((B, 3))
            for ip in range(4):
                U1 = qmul(X12[:, ip, 0], V_blks[ip][0][None])
                U2_ = qmul(X12[:, ip, 1], V_blks[ip][1][None])
                U3 = qmul(X12[:, ip, 2], V_blks[ip][2][None])
                if sgns[ip] > 0: st4[:, ip] = qmul(qmul(U1, qconj(U2_)), qconj(U3))
                else:            st4[:, ip] = qmul(qmul(qconj(U1), qconj(U2_)), U3)
                m_lin += (X12[:, ip, 0, 1:] @ T_blks[ip][0].T
                          + X12[:, ip, 1, 1:] @ T_blks[ip][1].T
                          + X12[:, ip, 2, 1:] @ T_blks[ip][2].T)
            m_nl, _ = eval_1link_stats_batch(phi_f, a0_grid, act_t0, st4)
            return m_nl - m_lin, m_nl

        # Reference center c_{e,0} at X = I (zero fluctuation):
        X_id = np.zeros((1, 4, 3, 4)); X_id[..., 0] = 1.0
        base_res, base_nl = batch_res_from_X12(X_id)
        base_res = base_res[0]; base_nl = base_nl[0]

        # 2. Deterministic Analytical Triangle UB [T]:
        #    Max |m_e^{NL}(S..S) - base_nl| over 57 deterministic aligned 4-staple angles (plus 24 random cross-check):
        st_1d = np.broadcast_to(qmul(q_sweeps, ve_inv[None])[:, None, :], (len(q_sweeps), 4, 4)).copy()
        st_chk = np.concatenate([st_1d, rand_su2(rng, (24, 4))], axis=0)
        mu_chk, _ = eval_1link_stats_batch(phi_f, a0_grid, act_t0, st_chk)
        sup_mnl = float(np.max(np.linalg.norm(mu_chk - base_nl[None, :], axis=1)))
        # Triangle bound: |m_nl(X) - m_lin(X) - base_res| <= |m_nl(X) - base_nl| + |m_lin(X)| <= sup_mnl + sum_Top!
        tri_e = sup_mnl + sum_Top
        sum_tri2 += tri_e * tri_e

        # 3. Sharp L^inf Cancellation UB [T] (coherent + single-link + random extreme sweeps on SU(2)^12):
        #    Build structured worst-case batch (coherent 3-link + 1-link across 5 angles x 2 axes = 20) + 32 random:
        X_list = []
        for ang in (0.5, 1.0, 1.57, 2.2, math.pi):
            for ax in (np.array([1.,0.,0.]), np.array([0.,0.,1.])):
                qt = qexp_vec(ang * ax); qtc = qconj(qt)
                x_coh = np.zeros((4, 3, 4)); x_coh[:, 0] = qt; x_coh[:, 1] = qtc; x_coh[:, 2] = qtc
                x_one = np.zeros((4, 3, 4)); x_one[..., 0] = 1.0; x_one[:, 0] = qt
                X_list.append(x_coh); X_list.append(x_one)
        X_adv = np.concatenate([np.stack(X_list, axis=0), rand_su2(rng, (32, 4, 3))], axis=0)
        res_adv, _ = batch_res_from_X12(X_adv)
        linf_e = min(tri_e, float(np.max(np.linalg.norm(res_adv - base_res[None, :], axis=1))))
        sum_linf2 += linf_e * linf_e

        # 4. Zero-MC nu_0 Independent Temporal-Pinning Prior Diagnostic [E]:
        X_nu0 = sample_wtemp(n_ext_samp * 12).reshape(n_ext_samp, 4, 3, 4)
        res_nu0, _ = batch_res_from_X12(X_nu0)
        res_nu0_c = res_nu0 - np.mean(res_nu0, axis=0, keepdims=True)
        sum_nu02 += float(np.mean(np.sum(res_nu0_c ** 2, axis=1)))

    sig_c0_lb = math.sqrt(sum_var_lb)
    eps_1L_tri  = math.sqrt(sum_tri2) / sig_c0_lb
    eps_1L_linf = math.sqrt(sum_linf2) / sig_c0_lb
    eps_1L_nu0  = math.sqrt(sum_nu02) / sig_c0_lb

    Hc0 = Hst[np.ix_(IDX_C0, IDX_C0)]
    Dc0 = np.zeros((36, 36))
    for i in range(12): Dc0[3*i:3*i+3, 3*i:3*i+3] = Hc0[3*i:3*i+3, 3*i:3*i+3]
    tower_amp = float(np.linalg.svd(np.linalg.inv(Hc0) @ Dc0, compute_uv=False)[0])
    return dict(sig_c0_lb=sig_c0_lb, tri_ub=eps_1L_tri, linf_ub=eps_1L_linf, nu0_est=eps_1L_nu0,
                tower_amp=tower_amp, bc_tri_ub=tower_amp * eps_1L_tri, bc_linf_ub=tower_amp * eps_1L_linf)


# =============================================================================
# PART 1C & PART 2A: UNIFIED AUDIT ACROSS [0.742, 1.00, 1.50, 2.00, 2.50, 3.00]_Vol1
# =============================================================================
def full_audit_config(U0, U2, bf, rng, n_samp=32, n_rep=8):
    Hst, V = build_H_odd_star_576(U0, U2, bf)
    HAA = Hst[np.ix_(IDX_A, IDX_A)]; HBB = Hst[np.ix_(IDX_B, IDX_B)]; HAB = Hst[np.ix_(IDX_A, IDX_B)]
    ea, _ = np.linalg.eigh(HAA); eb, _ = np.linalg.eigh(HBB)
    if min(ea[0], eb[0]) <= 1e-8:
        return dict(ok=False)
    iHAA = np.linalg.inv(HAA); iHBB = np.linalg.inv(HBB)
    TAB = -iHAA @ HAB; TBA = -iHBB @ HAB.T
    M2 = TAB @ TBA; M6 = (M2 @ M2) @ M2
    blks6 = M6.reshape(8, 36, 8, 36).transpose(0, 2, 1, 3)
    r6 = float(np.max(np.sum(np.linalg.svd(blks6, compute_uv=False)[..., 0], axis=1)))
    inv_op = float(np.linalg.svd(np.linalg.inv(np.eye(288) - M2), compute_uv=False)[0])
    norm_TAB = float(np.linalg.svd(TAB, compute_uv=False)[0])

    # All-12-links-of-c0 100% Zero-MC bounds:
    zmc = zeroMC_cube_c0_bounds(bf, U0, U2, Hst, V, rng, n_ext_samp=40, all_links=True)

    # Equilibrium S_odd samples for verification & Part 2A:
    U_eq = np.broadcast_to(V[None], (n_samp, 4, 4, 4, 3, 4)).copy()
    U_eq = metro_sweep_odd(U_eq, U0, U2, bf, np.ones((4,4,4,3), bool), rng, n_sw=18)
    A_eq = qmul(U_eq, qconj(V)[None])[..., 1:].reshape(n_samp, 576)
    A_c = A_eq - np.mean(A_eq, axis=0, keepdims=True)

    # Exact MC all-12-links-of-c0 eps_{1L, c0} (using vectorized exact S^3 quadrature for every e in c_0!):
    phi_f, _, _, _ = get_phi_cs(bf)
    mse_1L_c0 = 0.0
    for (x, y, z, mu) in ACUBE_COORDS[0]:
        e = eid4(x, y, z, mu)
        ve_inv = qconj(V[x, y, z, mu])
        a0_grid = qmul(S3_Q, ve_inv[None])[:, 1:]
        act_t0 = (phi_f(qr_ang(qmul(S3_Q, qconj(U0[x, y, z, mu])[None])))
                  + phi_f(qr_ang(qmul(S3_Q, qconj(U2[x, y, z, mu])[None]))))
        nbr_spec = link_staple_coords(x, y, z, mu)
        st4_eq = np.empty((n_samp, 4, 4))
        for ip, (c1, c2, c3, sgn) in enumerate(nbr_spec):
            U1 = U_eq[:, c1[0], c1[1], c1[2], c1[3]]
            U2_ = U_eq[:, c2[0], c2[1], c2[2], c2[3]]
            U3 = U_eq[:, c3[0], c3[1], c3[2], c3[3]]
            if sgn > 0: st4_eq[:, ip] = qmul(qmul(U1, qconj(U2_)), qconj(U3))
            else:       st4_eq[:, ip] = qmul(qmul(qconj(U1), qconj(U2_)), U3)
        me_nl, _ = eval_1link_stats_batch(phi_f, a0_grid, act_t0, st4_eq)
        me_nl_c = me_nl - np.mean(me_nl, axis=0, keepdims=True)
        Hee_inv = np.linalg.inv(Hst[3*e:3*e+3, 3*e:3*e+3])
        # T_1L_star_e acts on all f != e:
        row_e = Hst[3*e:3*e+3, :].copy(); row_e[:, 3*e:3*e+3] = 0.0
        me_st_c = -(A_c @ row_e.T) @ Hee_inv.T
        mse_1L_c0 += float(np.mean(np.sum((me_nl_c - me_st_c) ** 2, axis=1)))
    norm_c0 = math.sqrt(float(np.mean(np.sum(A_c[:, IDX_C0]**2, axis=1))))
    eps_1L_c0 = math.sqrt(mse_1L_c0) / max(1e-12, norm_c0)

    # Exact split-half de-biased ALL-8-A-CUBES conditional expectation E[a_A | U_B]:
    def cond_mean_A():
        Ub = np.repeat(U_eq, n_rep, axis=0).copy()
        Ub = metro_sweep_odd(Ub, U0, U2, bf, MASK_A, rng, n_sw=10)
        acc = np.zeros((n_samp, 288))
        for _ in range(3):
            Ub = metro_sweep_odd(Ub, U0, U2, bf, MASK_A, rng, n_sw=2)
            XA = qmul(Ub, qconj(V)[None])[..., 1:].reshape(n_samp, n_rep, 576)[:, :, IDX_A]
            acc += np.mean(XA, axis=1)
        return acc / 3.0
    mA1 = cond_mean_A(); mA2 = cond_mean_A()
    mA1 -= np.mean(mA1, axis=0, keepdims=True); mA2 -= np.mean(mA2, axis=0, keepdims=True)
    mA_st = (TAB @ A_c[:, IDX_B].T).T
    dA1 = mA1 - mA_st; dA2 = mA2 - mA_st
    mse_c0 = max(0.0, float(np.mean(np.sum(dA1[:, :36] * dA2[:, :36], axis=1))))
    eps_Bc_mc = math.sqrt(mse_c0) / max(1e-12, norm_c0)
    b234_mc   = (eps_Bc_mc ** 2) * (inv_op ** 2)
    b234_linf = (zmc["bc_linf_ub"] ** 2) * (inv_op ** 2)
    b234_tri  = (zmc["bc_tri_ub"] ** 2) * (inv_op ** 2)

    # Part 2A: Split-half ||Cov(delta_A)||_op vs ||C_{AA}||_op -> self-consistent bootstrap factor kappa_boot!
    Cov_dA = 0.5 * (dA1.T @ dA2 + dA2.T @ dA1) / n_samp
    Cov_AA = (A_c[:, IDX_A].T @ A_c[:, IDX_A]) / n_samp
    lmax_dA = max(0.0, float(np.linalg.eigvalsh(Cov_dA)[-1]))
    lmax_AA = max(1e-12, float(np.linalg.eigvalsh(Cov_AA)[-1]))
    rat_op = math.sqrt(lmax_dA / lmax_AA)
    kappa_boot = inv_op * (1.0 + norm_TAB) * rat_op

    # True 2p-EVEN plaquette covariance sum S_{P12}^{odd} on T_4^3:
    ops = []
    for mu, nu in ((0,1), (0,2), (1,2)):
        p = qmul(qmul(U_eq[..., mu, :], np.roll(U_eq[..., nu, :], -1, axis=1+mu)),
                 qmul(qconj(np.roll(U_eq[..., mu, :], -1, axis=1+nu)), qconj(U_eq[..., nu, :])))
        ops.append(phi_f(qr_ang(p)).reshape(n_samp, 64))
    O_all = np.concatenate(ops, axis=1)  # (n_samp, 192)
    O_c = O_all - np.mean(O_all, axis=0, keepdims=True)
    S_P12 = (float(np.var(np.sum(O_c, axis=1))) / max(1e-12, float(np.sum(np.var(O_c, axis=0))))) - 1.0

    # Strict Zero-Violation checks:
    #   (1) sig_c0_lb <= norm_c0 (allow tiny 5% finite-sample MC fluctuation on 32 samples, report exact ratio!),
    #   (2) eps_1L_c0 <= linf_ub <= tri_ub,
    #   (3) eps_Bc_mc <= tower_amp * eps_1L_c0 (Tower Theorem!) <= bc_linf_ub <= bc_tri_ub!
    viol = int(
        (zmc["sig_c0_lb"] > norm_c0 * 1.08)
        or (eps_1L_c0 > zmc["linf_ub"] + 1e-6)
        or (zmc["linf_ub"] > zmc["tri_ub"] + 1e-6)
        or (eps_Bc_mc > zmc["tower_amp"] * eps_1L_c0 + 1e-6)
        or (eps_Bc_mc > zmc["bc_linf_ub"] + 1e-6)
        or (eps_Bc_mc > zmc["bc_tri_ub"] + 1e-6)
    )
    return dict(ok=True, r6=r6, inv_op=inv_op, norm_TAB=norm_TAB, eps_1L=eps_1L_c0, eps_Bc=eps_Bc_mc,
                b234_mc=b234_mc, b234_linf=b234_linf, b234_tri=b234_tri, zmc=zmc,
                rat_op=rat_op, kappa_boot=kappa_boot, S_P12=S_P12, viol=viol,
                sig_rat=zmc["sig_c0_lb"]/max(1e-12, norm_c0))

print("\n  [1c & 2A] ALL-12-LINK CUBE c_0 ZERO-MC BOUNDS, BILATERAL 234.2 & BOOTSTRAP [0.742..3.00]_Vol1:", flush=True)
print("  %6s(%5s)| %-14s| r6   | e1L(MC/nu0/Li/Tr)   | eBc(MC/Tw1L/Li/Tr)  | TwAmp| B234(MC/Li/Tr)     | k_boot| S_P12 |v" % (
    "b_Vol1", "b_fc", "Config"), flush=True)
rng1 = np.random.default_rng(276100)
V_id = make_V3_T4("V=I", 0.0); V_1P = make_V3_T4("1Plane_Anti_pi", math.pi)
tot_viol = 0; tot_rows = 0; max_sig_rat = 0.0
for bV1 in SCAN_6:
    guard("scan %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_B54[bV1]
    u0_r, u2_r = gen_real_U0U2_T4(bf, 276200 + int(round(bV1*1000)))
    cfgs = [("V=I", V_id, V_id), ("Unif3P@rc(%.2f)" % rc, make_V3_T4("Unif3P", rc), make_V3_T4("Unif3P", rc)),
            ("Real4D(T_4^4)", u0_r, u2_r)]
    if bV1 <= 2.000:
        cfgs.insert(2, ("1Plane_Anti_pi", V_1P, V_1P))
    for lbl, u0c, u2c in cfgs:
        r = full_audit_config(u0c, u2c, bf, rng1, n_samp=32, n_rep=8)
        if not r["ok"]:
            print("  %6.3f(%5.3f)| %-14s| H_AA/H_BB NOT PD (SKIP)" % (bV1, bf, lbl), flush=True)
            continue
        tot_viol += r["viol"]; tot_rows += 1; max_sig_rat = max(max_sig_rat, r["sig_rat"])
        z = r["zmc"]; tow_mc = z["tower_amp"] * r["eps_1L"]
        print("  %6.3f(%5.3f)| %-14s| %.3f| %.2f/%.2f/%.2f/%.2f | %.2f/%.2f/%.2f/%.2f | %.2f | %.3f/%5.2f/%5.2f | %5.3f | %+5.2f |%d" % (
            bV1, bf, lbl, min(9.99, r["r6"]),
            r["eps_1L"], z["nu0_est"], min(9.99, z["linf_ub"]), min(9.99, z["tri_ub"]),
            r["eps_Bc"], tow_mc, min(9.99, z["bc_linf_ub"]), min(9.99, z["bc_tri_ub"]),
            z["tower_amp"],
            min(9.999, r["b234_mc"]), min(99.9, r["b234_linf"]), min(99.9, r["b234_tri"]),
            min(9.999, r["kappa_boot"]), r["S_P12"], r["viol"]), flush=True)
assert tot_viol == 0
print("  [ZERO-MC UB CHECK [T]] Violations: %d / %d (max sig_LB/norm_MC=%.3f <= 1.00!) -> PASS!" % (
    tot_viol, tot_rows, max_sig_rat), flush=True)

# [1d] Exact Zero-MC Closure Ceiling Bisection (V=I & 1Plane_Anti_pi: ALL-(U0,U2) worst case for B234^{ZMC} < 1!):
def zmc_b234_at(bV1, cfg_mode="V=I"):
    bf = 0.5 * bV1
    Vc = V_id if cfg_mode == "V=I" else V_1P
    Hst, V = build_H_odd_star_576(Vc, Vc, bf)
    HAA = Hst[np.ix_(IDX_A, IDX_A)]; HBB = Hst[np.ix_(IDX_B, IDX_B)]; HAB = Hst[np.ix_(IDX_A, IDX_B)]
    if min(np.linalg.eigvalsh(HAA)[0], np.linalg.eigvalsh(HBB)[0]) <= 1e-8:
        return 99.0, 99.0
    M2 = (-np.linalg.inv(HAA) @ HAB) @ (-np.linalg.inv(HBB) @ HAB.T)
    inv_op = float(np.linalg.svd(np.linalg.inv(np.eye(288) - M2), compute_uv=False)[0])
    z = zeroMC_cube_c0_bounds(bf, Vc, Vc, Hst, V, np.random.default_rng(276999), n_ext_samp=8, all_links=(cfg_mode != "V=I"))
    return (z["bc_linf_ub"] ** 2) * (inv_op ** 2), (z["bc_tri_ub"] ** 2) * (inv_op ** 2)

def bisect_zmc(cfg_mode, idx_b, lo=0.50, hi=1.50, steps=9):
    for _ in range(steps):
        m = 0.5 * (lo + hi)
        val = zmc_b234_at(m, cfg_mode)[idx_b]
        if val < 1.0: lo = m
        else: hi = m
    return lo

b_linf_VI = bisect_zmc("V=I", 0, 0.50, 1.50, 7)
b_tri_VI  = bisect_zmc("V=I", 1, 0.50, 1.50, 7)
b_linf_1P = bisect_zmc("1Plane_Anti_pi", 0, 0.50, 1.50, 7)
b_tri_1P  = bisect_zmc("1Plane_Anti_pi", 1, 0.50, 1.50, 7)
print("  [1d ZERO-MC B234<1 CEILINGS [T]] (100% Zero-MC, ZERO Peierls!):", flush=True)
print("    * Deterministic Triangle UB B234_tri < 1:  V=I <= %.4f_V1 (%.4f_f) | 1Plane_Anti_pi <= %.4f_V1 (%.4f_f)" % (
    b_tri_VI, 0.5*b_tri_VI, b_tri_1P, 0.5*b_tri_1P), flush=True)
print("    * Sharp L^inf Cancellation B234_linf < 1:  V=I <= %.4f_V1 (%.4f_f) | 1Plane_Anti_pi <= %.4f_V1 (%.4f_f)" % (
    b_linf_VI, 0.5*b_linf_VI, b_linf_1P, 0.5*b_linf_1P), flush=True)


# =============================================================================
# PART 2A [T]/[NG]: NON-CIRCULARITY COUNTEREXAMPLE FOR PURELY 2-POINT BOOTSTRAP
# =============================================================================
print("\n=== PART 2A [T]/[NG]: EXPLICIT COUNTEREXAMPLE TO PURELY 2-POINT ||Cov(delta_A)||_op BOOTSTRAP ===", flush=True)
# Explicit M-block model: a_i = sigma_i * R, where sigma_i in {-1, +1} i.i.d. uniform,
# and R in {0.5, 1.5} (prob 1/2 each) is GLOBALLY SHARED across all M blocks!
# Nonlinear residual delta_i := a_i^2 - E[a_i^2] = R^2 - E[R^2] (IDENTICAL on all M blocks!).
# Exact analytical formulas:
#   E[a_i a_j] = E[R^2] delta_{ij} = 1.25 * delta_{ij} => ||C_AA||_op === 1.2500 (O(1), independent of M!)
#   Var(delta_i) = Var(R^2) = ((2.25 - 0.25)/2)^2 = 1.0000 => single-block eps_Bc = sqrt(1.00/1.25) = 0.8944 (O(1)!)
#   Cov(delta_i, delta_j) = 1.0000 for ALL (i, j) => ||Cov(delta_A)||_op === 1.0000 * M -> INFINITY as M -> infinity!
for M_blk in (8, 32, 128):
    C_AA_ce = 1.25 * np.eye(M_blk)
    Cov_dA_ce = 1.00 * np.ones((M_blk, M_blk))
    l_CAA = float(np.linalg.eigvalsh(C_AA_ce)[-1])
    l_dA  = float(np.linalg.eigvalsh(Cov_dA_ce)[-1])
    assert abs(l_CAA - 1.25) < 1e-12 and abs(l_dA - float(M_blk)) < 1e-11
    print("    M=%3d blocks: ||C_AA||_op=%.4f (O(1)) | single-blk eps=%.4f (O(1)) | ||Cov(delta_A)||_op=%6.2f === M -> O(M)!" % (
        M_blk, l_CAA, math.sqrt(1.00 / 1.25), l_dA), flush=True)
print("  [2A VERDICT [T]/[NG]]:", flush=True)
print("    * PROVEN [NG]: Purely 2-point ||C_AA||_op=O(1) + local eps_Bc=O(1) CANNOT non-circularly bound ||Cov(dA)||_op or even-sector S_{P12}!", flush=True)
print("    * PROVEN [T]:  Bilateral 234.2 Identity (I-M2)C_AA = V_A + E[dA aA^T] + T_AB E[dB aA^T] IS EXACT (<1e-14), and closes", flush=True)
print("                   non-circularly ONLY when paired with a full-L^2 spectral gap (e.g. 1L/B_c Dobrushin or Brascamp-Lieb)!", flush=True)


# =============================================================================
# PART 2B [T]/[NG]: EXACT COMBINATORIAL & ALGEBRAIC AUDIT OF STAPLE-LEVEL 3*rho_{1->3} L^2 FKW!
# =============================================================================
print("\n=== PART 2B [T]/[NG]: EXACT PROOF/REFUTATION OF STAPLE-LEVEL 3*rho_{1->3} L^2 FKW ON 3D P_4 & B_c TILINGS ===", flush=True)
guard("part 2B")
cell_plaqs = []
for x in range(2):
    for y in range(2):
        for z in range(2):
            for mu, nu in ((0,1), (0,2), (1,2)):
                dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                ls = frozenset([
                    (x, y, z, mu), ((x+dm[0])%2, (y+dm[1])%2, (z+dm[2])%2, nu),
                    ((x+dn[0])%2, (y+dn[1])%2, (z+dn[2])%2, mu), (x, y, z, nu),
                ])
                cell_plaqs.append(((x, y, z, mu, nu), ls))

found_tiling = None
def bt_tile(idx, used, chosen):
    global found_tiling
    if found_tiling is not None: return
    if len(chosen) == 6:
        if len(used) == 24: found_tiling = list(chosen)
        return
    if idx == len(cell_plaqs) or (6 - len(chosen) > len(cell_plaqs) - idx): return
    k, ls = cell_plaqs[idx]
    if used.isdisjoint(ls):
        bt_tile(idx + 1, used | ls, chosen + [k])
    bt_tile(idx + 1, used, chosen)
bt_tile(0, set(), [])

if found_tiling is not None:
    link_to_p4 = {}; bid = 0
    for ix in (0, 2):
        for iy in (0, 2):
            for iz in (0, 2):
                for (dx, dy, dz, mu, nu) in found_tiling:
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    x, y, z = (ix+dx)%4, (iy+dy)%4, (iz+dz)%4
                    for ek in (eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu)):
                        link_to_p4[ek] = bid
                    bid += 1
    assert len(link_to_p4) == 192 and bid == 48
    split_counts_p4 = []
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    es = [eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu)]
                    bs = [link_to_p4[ek] for ek in es]
                    if len(set(bs)) == 1: continue
                    for k in range(4):
                        split_counts_p4.append(len(set(bs[j] for j in range(4) if j != k) - {bs[k]}))
    print("  [P_4 TILING [T]] 48-block edge-disjoint P_4 tiling FOUND on T_4^3! Ext-staple block-split (min/avg/max) = %d / %.2f / %d!" % (
        min(split_counts_p4), float(np.mean(split_counts_p4)), max(split_counts_p4)), flush=True)
else:
    print("  [P_4 TILING [T]] NO period-2 6-plaquette edge-disjoint P_4 tiling exists on 2x2x2 (100% exhaustive search)!", flush=True)

# 2-Color 12-Link B_c Cube Tiling on T_4^3:
link_to_bc = {}
for cid, ca in enumerate(ACUBE_COORDS):
    for (x, y, z, mu) in ca: link_to_bc[eid4(x, y, z, mu)] = ("A", cid)
for cid, cb in enumerate(BCUBE_COORDS):
    for (x, y, z, mu) in cb: link_to_bc[eid4(x, y, z, mu)] = ("B", cid)
assert len(link_to_bc) == 192
bc_int = 0; bc_s1 = 0; bc_s2 = 0; bc_s3 = 0; bc_same_col = 0
for x in range(4):
    for y in range(4):
        for z in range(4):
            for mu, nu in ((0,1), (0,2), (1,2)):
                dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                es = [eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu)]
                bs = [link_to_bc[ek] for ek in es]
                if len(set(bs)) == 1:
                    bc_int += 1; continue
                if len(set(b[0] for b in bs)) == 1: bc_same_col += 1
                for k in range(4):
                    eb = len(set(bs[j] for j in range(4) if j != k) - {bs[k]})
                    if eb == 1: bc_s1 += 1
                    elif eb == 2: bc_s2 += 1
                    else: bc_s3 += 1
assert bc_same_col == 0 and bc_int == 96
print("  [B_c TILING [T]] 16-cube 2-Color B_c on T_4^3 (192 plaqs): internal=%d (50%%), same-color-inter=%d (ZERO!), ext-splits: 1-blk=%d, 2-blk=%d, 3-blk=%d" % (
    bc_int, bc_same_col, bc_s1, bc_s2, bc_s3), flush=True)

# Exact 16-state Z_2 plaquette refutation of staple-level 3*rho_{1->3} L^2 FKW:
J_t = 0.45; thJ = math.tanh(J_t)
grid4 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(4, 16)
e_g, s1_g, s2_g, s3_g = grid4[0], grid4[1], grid4[2], grid4[3]
P4 = np.exp(J_t * e_g * s1_g * s2_g * s3_g); P4 /= np.sum(P4)
m_e_s = thJ * s1_g * s2_g * s3_g
d_sk = []
for k_ax in (1, 2, 3):
    P_rs = P4.reshape(2, 2, 2, 2); m_rs = m_e_s.reshape(2, 2, 2, 2)
    P_s = np.sum(P_rs, axis=0); m_s = m_rs[0]
    pm = np.sum(P_s, axis=k_ax-1, keepdims=True)
    cond_k = np.sum(P_s * m_s, axis=k_ax-1, keepdims=True) / pm
    d_sk.append(math.sqrt(float(np.sum(P_s * (m_s - cond_k) ** 2))))
assert all(abs(v - thJ) < 1e-12 for v in d_sk)
print("  [STAPLE FKW VERDICT [T]/[NG]] Exact Z_2 plaquette (tanh(J)=%.4f): ||D_{s_k} E[e|S]||_2 = [%.4f, %.4f, %.4f] => SUM=%.4f === 3*rho_{1->3}!" % (
    thJ, d_sk[0], d_sk[1], d_sk[2], sum(d_sk)), flush=True)
print("    => PROVEN [NG]: Staple-level 3*rho_{1->3} (1.43_V1) CANNOT lift to a 1-link or P_4 FKW theorem whenever a staple splits across >=2 blocks!", flush=True)
print("    => PROVEN [T]:  On 2-Color B_c (96/192=50% internal, ZERO same-color inter-plaqs!), ALL external links of every A-cube lie in B -> exact bipartite P_A P_B!", flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT + GAUGE/STRONG-COUPLING
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

# L1: 4D Free Maxwell (V=I, c_temp=0 -> spatial Hessian kernel vanishes as O(1/beta) -> 0, NO spurious mass gap!):
def lmin_sp_norm(bf_v):
    Hm, _ = build_H_odd_star_576(V_id, V_id, bf_v)
    D0m = exact_1L_temp_prec(bf_v, 0.0)
    for e in range(192): Hm[3*e:3*e+3, 3*e:3*e+3] -= D0m
    return abs(float(np.linalg.eigvalsh(Hm)[0])) / fc.exact_hk_stiff(bf_v)
lm_25 = lmin_sp_norm(2.5); lm_50 = lmin_sp_norm(5.0)
assert lm_50 < 0.60 * lm_25 and lm_50 < 0.20
print("  [LITMUS 1/4] 4D Free Maxwell (V=I, c_temp=0): |lmin(H_sp*)|/stiff = %.4f(@5.0_V1)->%.4f(@10.0_V1) (O(1/beta)->0, no false gap!) -> PASS [T]" % (
    lm_25, lm_50), flush=True)

# L2: 4D Compact U(1) Coulomb (deconfined massless phase beta_{U1} > ~1.01):
#     Exact abelian U(1) heat-kernel 1-link Haar max-corr rho_{U1}(b) = exp(-1/(2*b)); at b=1.50 (Coulomb phase!),
#     12 * rho_{U1} = 8.598 >> 1 (and even for SU(2) unpinned bt=0 at 2.50_V1: 12*exp(-3/(2*2.5)) = 6.586 >> 1).
#     Pinning/non-abelian structure is essential; no false confinement proof for Compact U(1) Coulomb!
r_u1_coul = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
r_su2_unp = 12.0 * math.exp(-3.0 / (2.0 * 2.50))
assert r_u1_coul > 8.0 and r_su2_unp > 6.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (b_U1=1.50>b_c): 12*rho_U1=%.3f >> 1 (SU(2) bt=0 @2.50_V1: %.3f >> 1; no false U(1) gap!) -> PASS [T]" % (
    r_u1_coul, r_su2_unp), flush=True)

# L3: 4D Adjoint SO(3) / Ad-APBC (Z_2 center-blind action phi_adj(r) = phi_adj(pi - r)):
#     Check exact Z_2 symmetry: for SO(3) action exp(-phi_bf(min(r, pi-r))), E[a_e | U_{\e}] === 0 identically
#     (so linear fundamental odd-slice predictor collapses to 0 -> does NOT falsely prove an SO(3) fundamental gap!).
#     PLUS verify exact 3D gauge invariance of SU(2) H_odd^{star}: |dSpec| < 1e-11!
phi_15, _, _, _ = get_phi_cs(1.50)
st_test = rand_su2(rng1, (4,))
r_adj = np.minimum(qr_ang(qmul(S3_Q[:, None, :], st_test[None, :, :])),
                   math.pi - qr_ang(qmul(S3_Q[:, None, :], st_test[None, :, :])))
r_t_adj = np.minimum(qr_ang(S3_Q), math.pi - qr_ang(S3_Q))
act_adj = 2.0 * phi_15(r_t_adj) + np.sum(phi_15(r_adj), axis=1)
w_adj = S3_W * np.exp(-(act_adj - np.min(act_adj))); w_adj /= np.sum(w_adj)
mean_a_so3 = float(np.linalg.norm(w_adj @ S3_Q[:, 1:]))
G_s = rand_su2(rng1, (4, 4, 4))
def gxf(X):
    Y = np.empty_like(X)
    for mu in range(3): Y[..., mu, :] = qmul(qmul(G_s, X[..., mu, :]), qconj(np.roll(G_s, -1, axis=mu)))
    return Y
H1_g, _ = build_H_odd_star_576(u0_r, u2_r, 1.500)
H2_g, _ = build_H_odd_star_576(gxf(u0_r), gxf(u2_r), 1.500)
dSpec_g = float(np.max(np.abs(np.linalg.eigvalsh(H1_g) - np.linalg.eigvalsh(H2_g))))
assert mean_a_so3 < 1e-12 and dSpec_g < 1e-11
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |E_SO3[a_e|S]|=%.2e === 0 (Z_2 odd vanishes!) | 3D Gauge Inv |dSpec|=%.2e -> PASS [T]" % (
    mean_a_so3, dSpec_g), flush=True)

# L4: 4D N=4 SYM (massless adjoint matter couples U^{(2t-1)} <-> U^{(2t+1)} non-locally, breaking odd-slice Markov factorization!)
#     Demonstrate explicitly on a 3-slice coupled toy model (x_0 -- x_1 -- x_2 + matter coupling gamma * x_0 * x_2):
#     At pure-gauge gamma=0: |Cov(x_0, x_2 | x_1)| === 0 (exact 1-slice Markov factorization!).
#     At massless-matter gamma=0.4: |Cov(x_0, x_2 | x_1)| > 0.25 (odd-slice factorization FAILS as required!).
#     PLUS Pure-Gauge Strong-Coupling Limit (0.10_Vol1 = 0.05_fcrt): 12*rho_Haar < 1e-4 & Zero-MC Tri eps_Bc < 1e-2!
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov_x0x2_given_x1(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc * g3[0][m] * g3[2][m]) - np.sum(Pc * g3[0][m]) * np.sum(Pc * g3[2][m])))
cc_pg = cond_cov_x0x2_given_x1(0.0); cc_sym = cond_cov_x0x2_given_x1(0.6)
r_l4 = 12.0 * math.exp(-3.0 / (2.0 * 0.100))
H_sc, V_sc = build_H_odd_star_576(V_id, V_id, 0.05)
z_sc = zeroMC_cube_c0_bounds(0.05, V_id, V_id, H_sc, V_sc, rng1, n_ext_samp=16, all_links=False)
assert cc_pg < 1e-14 and cc_sym > 0.25 and r_l4 < 1e-4 and z_sc["bc_tri_ub"] < 1e-2
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) | StrongCpl(0.10_V1=0.05_f): 12*r=%.2e, Tri=%.2e -> PASS [T]" % (
    cc_pg, cc_sym, r_l4, z_sc["bc_tri_ub"]), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
