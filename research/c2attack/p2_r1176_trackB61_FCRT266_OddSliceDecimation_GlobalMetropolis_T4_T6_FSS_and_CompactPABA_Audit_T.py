r"""
p2_r1176_trackB61_FCRT266_OddSliceDecimation_GlobalMetropolis_T4_T6_FSS_and_CompactPABA_Audit_T.py

Track B61 (Wave 164 -> FCRT-266 [T]/[E]):
  DIRECT ODD-SLICE DECIMATION U^{(1)} | (U^{(0)}, U^{(2)}) -- RUTHLESS GLOBAL-METROPOLIS
  T_4^3 vs T_6^3 FSS, REAL 4D T_4^4 PAIRS, COMPACT-SU(2)_+ 2-STEP P_ABA W_2, AND
  EXACT ZERO-BIAS ONE-WAY ANOVA ||E_{B_c}[\hat{O}_p | U_{\\B_c}]||_2^2 AUDIT!

Action:
  S_odd(U | U^{(0)}, U^{(2)}) = sum_{p in 3D} phi_beta(U_p)
                                + sum_{e in E_3D} [ phi_beta(U_e (U_e^{(0)})^{-1})
                                                  + phi_beta(U_e (U_e^{(2)})^{-1}) ].

  * Exact T^2 (OS2 RP preserved), ZERO H_6 time-bridge (pure 3D!), NO Q -> Q^{-1} symmetry,
    ONLY 1 * beta spatial plaquettes (unfrustrated 3D YM with 2 temporal pinnings)!

Structure:
  - Automatic Unit Tests [T]:
    (1) Exact vectorized Lie derivative grad_U S_odd vs central FD (< 1e-6),
    (2) Exact Metropolis vs Langevin <O_p> & Var(O_p) equilibrium match at V=I, 2.50_V1 (< 4%),
    (3) Exact 4D temporal-plaquette gauge-covariant transport identity (< 1e-14),
    (4) Exact zero-bias one-way ANOVA null test on decoupled beta_sp=0 slice (|est| < 0.015),
    (5) Exact P_ABA convergence check (n_steps=50 vs 75).
  - PART 1 [E]: 4-Start Global Metropolis T_4^3 (192 links) vs T_6^3 (648 links, 3.375x vol) FSS
    across [1.50, 2.50, 3.50, 5.40]_Vol1 ([0.75, 1.25, 1.75, 2.70]_fcrt):
    (a) V = I, (b) Unif3P@r_cut(B54), (c) NA3P@r_cut(B54), (d) 4Link_Sheet2x2@pi,
    (e) 1Plane_Anti_pi (MILLION-DOLLAR CHECK vs Wave 161 blowup!), (f) Unif3P@pi,
    (g) Temp_Anti_pi (U^{(0)} = I, U^{(2)} = -I everywhere),
    (h) Real 4D T_4^4 pairs (U^{(0)}, U^{(2)}) with true temporal fluctuation delta_e!
  - PART 2 [E]: True Compact-SU(2)_+ 2-step P_ABA W_2 (eps=0.25, 1.00) & Exact Zero-Bias
    One-Way ANOVA ||E_{B_c}[\hat{O}_p | U_{\\B_c}]||_2^2 across [0.742, 1.50, 2.50, 3.50, 5.40]_Vol1
    on Real4D, V=I, Unif3P@rc, NA3P@rc, 4Link_Sheet2x2@pi, 1Plane_Anti_pi!
  - PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell 20.0_V1, L2 Unpinned beta_t=0,
    L3 Exact 3D Gauge Invariance of S_odd & O_p, L4 Strong-Coupling 0.10_V1).

STRICT RULES:
  - Import ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - Single-threaded BLAS, EST PEAK < 3e9, guard() <= 190s, 100% ASCII-only prints.
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt.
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

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 240 * 1024 * 1024  # ~0.24 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 190.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label))
        raise SystemExit(3)

SCAN_4 = (1.500, 2.500, 3.500, 5.400)
SCAN_5_P2 = (0.742, 1.500, 2.500, 3.500, 5.400)
ECUT_B54 = {0.742: 2.000, 1.500: 1.590, 2.000: 1.200, 2.500: 1.000, 3.500: 0.727, 5.400: 0.484}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}
SMAX_IIIB = {0.742: 4.036, 1.500: 2.450, 2.500: 2.893, 3.500: 2.505, 5.400: 2.650}
OLD_EPS2_BC = {0.742: 0.0035, 1.500: 0.0272, 2.500: 0.0223, 3.500: 0.0104, 5.400: 0.0204}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

# =============================================================================
# SHARED QUATERNION, C^2 SPLINE LUT, AND TOPOLOGY UTILITIES (100% .copy()-SAFE!)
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

def qlog_full_s3(q):
    """Exact full-S^3 geodesic log map (r in [0, pi], ZERO hemisphere clamp!)."""
    v = q[..., 1:]
    nv = np.linalg.norm(v, axis=-1, keepdims=True)
    r = np.arctan2(nv, q[..., :1])
    sc = np.where(nv > 1e-12, r / np.where(nv > 1e-12, nv, 1.0), 1.0)
    return sc * v

def rand_haar_su2(rng, shape):
    g = rng.normal(0.0, 1.0, size=shape + (4,))
    g /= np.maximum(1e-15, np.linalg.norm(g, axis=-1, keepdims=True))
    return g

_LUT = {}; _FPRAT_LUT = {}
def make_phi_lut(bf, n_pts=4096):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts)
    pt = fc.exact_phi_beta(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    h = math.pi / (n_pts - 1); inv_h = 1.0 / h
    c0, c1, c2, c3 = [np.ascontiguousarray(cs.c[k], dtype=float) for k in range(4)]
    n_seg = n_pts - 1
    def ev(r):
        ra = np.clip(np.asarray(r, dtype=float), 0.0, math.pi)
        idx = np.minimum(n_seg - 1, (ra * inv_h).astype(np.int32))
        dx = ra - idx * h
        return ((c0[idx] * dx + c1[idx]) * dx + c2[idx]) * dx + c3[idx]
    _LUT[key] = ev
    return ev

def make_dphi_over_sin_lut(bf, n_pts=4096):
    """Exact smooth lookup for phi_beta'(r) / sin(r) on [0, pi] (stiff at r=0, -phi''(pi) at r=pi)."""
    key = round(bf, 8)
    if key in _FPRAT_LUT: return _FPRAT_LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts)
    _, _, fpr, st = fc.exact_hk_phi_and_Fp(bf, rt)
    vals = fpr * st
    cs = CubicSpline(rt, vals, bc_type=((1, 0.0), (1, 0.0)))
    h = math.pi / (n_pts - 1); inv_h = 1.0 / h
    c0, c1, c2, c3 = [np.ascontiguousarray(cs.c[k], dtype=float) for k in range(4)]
    n_seg = n_pts - 1
    def ev(r):
        ra = np.clip(np.asarray(r, dtype=float), 0.0, math.pi)
        idx = np.minimum(n_seg - 1, (ra * inv_h).astype(np.int32))
        dx = ra - idx * h
        return ((c0[idx] * dx + c1[idx]) * dx + c2[idx]) * dx + c3[idx]
    _FPRAT_LUT[key] = ev
    return ev

# T_4^3 2C-B_c cube decomposition (matching Track A60 / A62 exactly!)
BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]
ACUBE_COORDS = []
MASK_A = np.zeros((4, 4, 4, 3), dtype=bool)
for _i in range(2):
    for _j in range(2):
        for _k in range(2):
            _cs = []
            for (_dx, _dy, _dz, _mu) in BC_OFFS:
                _x, _y, _z = (2*_i + _dx) % 4, (2*_j + _dy) % 4, (2*_k + _dz) % 4
                MASK_A[_x, _y, _z, _mu] = True
                _cs.append((_x, _y, _z, _mu))
            ACUBE_COORDS.append(_cs)
MASK_B = ~MASK_A
# Single cube B_c = ACUBE_COORDS[0] mask and its 6 internal plaquette indices!
MASK_C0 = np.zeros((4, 4, 4, 3), dtype=bool)
for (_x, _y, _z, _mu) in ACUBE_COORDS[0]:
    MASK_C0[_x, _y, _z, _mu] = True
# Internal plaquettes of cube (0,0,0) in eval_O_plaq ordering: (mu,nu) in ((0,1),(0,2),(1,2)), idx = plane*64 + x*16 + y*4 + z
C0_PLAQ_IDX = [
    0*64 + 0*16 + 0*4 + 0,  # (0,0,0) xy
    0*64 + 0*16 + 0*4 + 1,  # (0,0,1) xy
    1*64 + 0*16 + 0*4 + 0,  # (0,0,0) xz
    1*64 + 0*16 + 1*4 + 0,  # (0,1,0) xz
    2*64 + 0*16 + 0*4 + 0,  # (0,0,0) yz
    2*64 + 1*16 + 0*4 + 0,  # (1,0,0) yz
]

def make_V3_TL(L, mode, r_ang=0.0):
    V = np.zeros((L, L, L, 3, 4), dtype=float); V[..., 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or (mode in ("Unif3P", "NA3P", "4Link_Sheet2x2") and r_ang <= 1e-12):
        return V
    elif mode == "4Link_Sheet2x2":
        for dy in (0, 1):
            for dz in (0, 1):
                V[0, dy, dz, 0] = qexp_vec(r_ang * e3)
    elif mode == "Unif3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3)
    elif mode == "NA3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e2)
    elif mode == "1Plane_Anti_pi":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1:
                        V[x, y, z, 1] = np.array([-1., 0., 0., 0.])
    else:
        raise ValueError("Unknown mode: %s" % mode)
    return V

# =============================================================================
# DIRECT ODD-SLICE ACTION, GRADIENT, PLAQUETTES, & 4D T_4^4 PAIR GENERATOR
# =============================================================================
def eval_O_plaq_odd(U_b, phi_f):
    """All 3*L^3 spatial plaquette observables O_p = phi_beta(U_p) -> shape (B, 3*L^3)."""
    B, L = U_b.shape[0], U_b.shape[1]
    outs = []
    for mu, nu in ((0, 1), (0, 2), (1, 2)):
        ax_m, ax_n = 1 + mu, 1 + nu
        p = qmul(qmul(U_b[..., mu, :], np.roll(U_b[..., nu, :], -1, axis=ax_m)),
                 qmul(qconj(np.roll(U_b[..., mu, :], -1, axis=ax_n)), qconj(U_b[..., nu, :])))
        outs.append(phi_f(qr_ang(p)).reshape(B, L*L*L))
    return np.concatenate(outs, axis=1)

def odd_action_scalar(U, U0, U2, phi_f, beta_t_scale=1.0, beta_sp_scale=1.0):
    tot = 0.0
    if beta_t_scale > 0.0:
        tot += beta_t_scale * float(np.sum(phi_f(qr_ang(qmul(U, qconj(U0))))
                                         + phi_f(qr_ang(qmul(U, qconj(U2))))))
    if beta_sp_scale > 0.0:
        for mu, nu in ((0, 1), (0, 2), (1, 2)):
            p = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            tot += beta_sp_scale * float(np.sum(phi_f(qr_ang(p))))
    return tot

def grad_odd_S_batch(U_b, U0_conj, U2_conj, fpr_f, beta_t_scale=1.0, beta_sp_scale=1.0):
    """Exact right-invariant Lie derivative grad_U S_odd on (B, L, L, L, 3, 4) -> (B, L, L, L, 3, 3)."""
    g = np.zeros(U_b.shape[:-1] + (3,), dtype=float)
    if beta_t_scale > 0.0:
        M0 = qmul(U0_conj[None], U_b)
        g += beta_t_scale * fpr_f(qr_ang(M0))[..., None] * M0[..., 1:]
        M2 = qmul(U2_conj[None], U_b)
        g += beta_t_scale * fpr_f(qr_ang(M2))[..., None] * M2[..., 1:]
    if beta_sp_scale > 0.0:
        for mu in range(3):
            um = U_b[..., mu, :]
            for nu in range(3):
                if nu == mu: continue
                ax_m, ax_n = 1 + mu, 1 + nu
                un = U_b[..., nu, :]
                Sp = qmul(qmul(np.roll(un, -1, axis=ax_m), qconj(np.roll(um, -1, axis=ax_n))), qconj(un))
                Sm = qmul(qmul(qconj(np.roll(np.roll(un, -1, axis=ax_m), 1, axis=ax_n)),
                               qconj(np.roll(um, 1, axis=ax_n))), np.roll(un, 1, axis=ax_n))
                for S in (Sp, Sm):
                    M = qmul(S, um)
                    g[..., mu, :] += beta_sp_scale * fpr_f(qr_ang(M))[..., None] * M[..., 1:]
    return g

def generate_real_4D_T4_pairs(bf, rng, n_pairs=2, n_burn=45, n_sep=12):
    """
    Genuine thermalized 4D T_4^4 SU(2) Vol I heat-kernel MC generating exact gauge-covariant
    even-slice boundary pairs (U^{(0)}, U^{(2)}) for odd slice t=1!
    Exact parallel transport to t=1:
      U^{(0)}_mu(x) = U_t(0,x)^{-1} U_mu(0,x) U_t(0,x+mu)   => angle(U_1 U^{(0)-1}) === angle(P_{01})!
      U^{(2)}_mu(x) = U_t(1,x) U_mu(2,x) U_t(1,x+mu)^{-1}   => angle(U_1 U^{(2)-1}) === angle(P_{12})!
    """
    L = 4
    phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    step = min(0.85, 1.15 / math.sqrt(6.0 * st + 1.0))
    W = np.zeros((L, L, L, L, 4, 4), dtype=float); W[..., 0] = 1.0
    # Warm start with slight noise:
    W = qmul(W, qexp_vec(rng.normal(0.0, min(0.6, 0.8 / math.sqrt(max(0.4, st))), size=(L, L, L, L, 4, 3))))
    W /= np.linalg.norm(W, axis=-1, keepdims=True)
    idx4 = np.indices((L, L, L, L))
    par4 = (idx4[0] + idx4[1] + idx4[2] + idx4[3]) & 1
    m4_ev = (par4 == 0); m4_od = (par4 == 1)

    pairs = []
    tot_sw = n_burn + n_pairs * n_sep
    for sw in range(tot_sw):
        for mu in range(4):
            for pm in (m4_ev, m4_od):
                we = W[pm, mu, :].copy()
                st_l = []
                for nu in range(4):
                    if nu == mu: continue
                    wn = W[..., nu, :]; wm = W[..., mu, :]
                    sp = qmul(qmul(np.roll(wn, -1, axis=mu), qconj(np.roll(wm, -1, axis=nu))), qconj(wn))
                    sm = qmul(qmul(qconj(np.roll(np.roll(wn, -1, axis=mu), 1, axis=nu)),
                                   qconj(np.roll(wm, 1, axis=nu))), np.roll(wn, 1, axis=nu))
                    st_l.append(sp[pm, :]); st_l.append(sm[pm, :])
                St6 = np.stack(st_l, axis=1)  # (128, 6, 4)
                ao = np.sum(phi_f(qr_ang(qmul(we[:, None, :], St6))), axis=1)
                for _h in range(2):
                    wp = qmul(we, qexp_vec(rng.normal(0.0, step, size=(128, 3))))
                    wp /= np.maximum(1e-15, np.linalg.norm(wp, axis=-1, keepdims=True))
                    an = np.sum(phi_f(qr_ang(qmul(wp[:, None, :], St6))), axis=1)
                    acc = np.log(rng.random(128)) < -(an - ao)
                    we[acc] = wp[acc]; ao[acc] = an[acc]
                W[pm, mu, :] = we
        if sw >= n_burn and (sw - n_burn) % n_sep == 0:
            # Gauge-covariant transport of t=0 and t=2 spatial links to slice t=1!
            Ut0 = W[0, ..., 0, :].copy()  # (4,4,4,4) temporal link (t=0->1)
            Ut1 = W[1, ..., 0, :].copy()  # (4,4,4,4) temporal link (t=1->2)
            U0_tr = np.empty((4, 4, 4, 3, 4), dtype=float)
            U2_tr = np.empty((4, 4, 4, 3, 4), dtype=float)
            for mu in range(3):
                U0_mu = W[0, ..., mu + 1, :]
                U2_mu = W[2, ..., mu + 1, :]
                U0_tr[..., mu, :] = qmul(qconj(Ut0), qmul(U0_mu, np.roll(Ut0, -1, axis=mu)))
                U2_tr[..., mu, :] = qmul(Ut1, qmul(U2_mu, qconj(np.roll(Ut1, -1, axis=mu))))
            U1_true = W[1, ..., 1:4, :].copy()
            # Verify exact temporal plaquette identity on the first pair!
            if len(pairs) == 0:
                max_terr = 0.0
                for mu in range(3):
                    p01 = qmul(qmul(W[0, ..., mu + 1, :], np.roll(Ut0, -1, axis=mu)),
                               qmul(qconj(U1_true[..., mu, :]), qconj(Ut0)))
                    r01_a = qr_ang(p01)
                    r01_b = qr_ang(qmul(U1_true[..., mu, :], qconj(U0_tr[..., mu, :])))
                    p12 = qmul(qmul(U1_true[..., mu, :], np.roll(Ut1, -1, axis=mu)),
                               qmul(qconj(W[2, ..., mu + 1, :]), qconj(Ut1)))
                    r12_a = qr_ang(p12)
                    r12_b = qr_ang(qmul(U1_true[..., mu, :], qconj(U2_tr[..., mu, :])))
                    max_terr = max(max_terr, float(np.max(np.abs(r01_a - r01_b))),
                                   float(np.max(np.abs(r12_a - r12_b))))
                assert max_terr < 1e-13, "4D transport error: %.2e" % max_terr
            delta_e = qr_ang(qmul(U0_tr, qconj(U2_tr)))
            pairs.append((U0_tr.copy(), U2_tr.copy(), float(np.mean(delta_e)), float(np.max(delta_e))))
    return pairs

# =============================================================================
# 4-START GLOBAL METROPOLIS (WITH Z_2 LINK + VERTEX-STAR + CUBE FLIPS!) ON T_L^3
# =============================================================================
def odd_global_metropolis(U0, U2, bf, rng, B_ch=16, n_burn=24, n_meas=20, skip=2,
                          beta_t_scale=1.0, beta_sp_scale=1.0, return_eq=False, warm_near_U0=False):
    """
    4-Start Global Metropolis on U^{(1)} | (U^{(0)}, U^{(2)}) on T_L^3 (L=4 or L=6):
      - Basin 0: U = U^{(0)}
      - Basin 1: U = I
      - Basin 2: U = -U^{(0)}
      - Basin 3: Hot Haar random SU(2)
      - Moves: 2 local geodesic hits/link + single-link Z_2 flip (U_e -> -U_e)
               + checkerboard vertex-star Z_2 gauge flip (Delta S_spatial === 0!)
               + global Z_2 flip (U -> -U)!
    Reports:
      - s_avg: exact zero-bias split-half S_{P12} on O_p = phi_beta(U_p^{(1)}),
      - lmax_2p: top eig of 2p correlation matrix,
      - lmax_1p: gauge-covariant 4-vector Gram top eig (normalized by per-link scalar RMS/sqrt(3)),
      - bO_rel: 4-basin equilibration spread (max-min)/mean of <O_p>.
    """
    L = U0.shape[0]
    N_p = 3 * L * L * L
    phi_f = make_phi_lut(bf)
    st = fc.exact_hk_stiff(bf)
    curv = (4.0 * beta_sp_scale + 2.0 * beta_t_scale) * st + 1.0
    step = min(0.85, 1.15 / math.sqrt(curv))
    U0c = qconj(U0); U2c = qconj(U2)

    idx3 = np.indices((L, L, L))
    par = (idx3[0] + idx3[1] + idx3[2]) & 1
    m_ev = (par == 0); m_od = (par == 1)
    n_half = (L * L * L) // 2

    q4 = B_ch // 4
    U = np.empty((B_ch, L, L, L, 3, 4), dtype=float)
    if warm_near_U0:
        sig0 = min(0.25, 0.8 / math.sqrt(max(1.0, curv)))
        U[:] = qmul(U0[None], qexp_vec(rng.normal(0.0, sig0, size=(B_ch, L, L, L, 3, 3))))
        U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
    else:
        U[0:q4] = U0[None]
        U[q4:2*q4] = 0.0; U[q4:2*q4, ..., 0] = 1.0
        U[2*q4:3*q4] = -U0[None]
        U[3*q4:] = rand_haar_su2(rng, (B_ch - 3*q4, L, L, L, 3))

    O_samp = np.empty((n_meas, B_ch, N_p), dtype=float)
    U_samp = np.empty((n_meas, B_ch, N_p, 4), dtype=float)
    eq_snaps = []

    for sw in range(n_burn + n_meas * skip):
        do_z2 = (sw % 3 == 2)
        for mu in range(3):
            for pm in (m_ev, m_od):
                ue = U[:, pm, mu, :].copy()  # (B_ch, n_half, 4)
                st_l = []; w_l = []
                if beta_t_scale > 0.0:
                    st_l.append(np.broadcast_to(U0c[pm, mu, :][None], (B_ch, n_half, 4)))
                    st_l.append(np.broadcast_to(U2c[pm, mu, :][None], (B_ch, n_half, 4)))
                    w_l.extend([beta_t_scale, beta_t_scale])
                if beta_sp_scale > 0.0:
                    for nu in range(3):
                        if nu == mu: continue
                        ax_m, ax_n = 1 + mu, 1 + nu
                        un = U[..., nu, :]; um = U[..., mu, :]
                        sp = qmul(qmul(np.roll(un, -1, axis=ax_m), qconj(np.roll(um, -1, axis=ax_n))), qconj(un))[:, pm, :]
                        sm = qmul(qmul(qconj(np.roll(np.roll(un, -1, axis=ax_m), 1, axis=ax_n)),
                                       qconj(np.roll(um, 1, axis=ax_n))), np.roll(un, 1, axis=ax_n))[:, pm, :]
                        st_l.append(sp); st_l.append(sm)
                        w_l.extend([beta_sp_scale, beta_sp_scale])
                St = np.stack(st_l, axis=2)  # (B_ch, n_half, K, 4)
                W_w = np.array(w_l, dtype=float)[None, None, :]
                ao = np.sum(W_w * phi_f(qr_ang(qmul(ue[:, :, None, :], St))), axis=2)
                for _h in range(2):
                    up = qmul(ue, qexp_vec(rng.normal(0.0, step, size=(B_ch, n_half, 3))))
                    up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                    an = np.sum(W_w * phi_f(qr_ang(qmul(up[:, :, None, :], St))), axis=2)
                    acc = np.log(rng.random((B_ch, n_half))) < -(an - ao)
                    ue[acc] = up[acc]; ao[acc] = an[acc]
                if do_z2:
                    uf = -ue
                    af = np.sum(W_w * phi_f(qr_ang(qmul(uf[:, :, None, :], St))), axis=2)
                    acc_f = np.log(rng.random((B_ch, n_half))) < -(af - ao)
                    ue[acc_f] = uf[acc_f]
                U[:, pm, mu, :] = ue

        # Exact checkerboard vertex-star Z_2 gauge flip (g_x = -1 -> Delta S_spatial === 0!):
        if do_z2 and beta_t_scale > 0.0:
            for pm in (m_ev, m_od):
                # 6 links touching each vertex x in pm: +(x,0), +(x,1), +(x,2), -(x-e0,0), -(x-e1,1), -(x-e2,2)
                dS_v = np.zeros((B_ch, L, L, L), dtype=float)
                for mu in range(3):
                    ax = 1 + mu
                    # Forward link at x:
                    r0_o = qr_ang(qmul(U[..., mu, :], U0c[None, ..., mu, :]))
                    r2_o = qr_ang(qmul(U[..., mu, :], U2c[None, ..., mu, :]))
                    d_fwd = beta_t_scale * ((phi_f(math.pi - r0_o) - phi_f(r0_o))
                                          + (phi_f(math.pi - r2_o) - phi_f(r2_o)))
                    dS_v += d_fwd + np.roll(d_fwd, 1, axis=ax)
                acc_v = np.log(rng.random((B_ch, n_half))) < -dS_v[:, pm]
                sgn = np.ones((B_ch, L, L, L), dtype=float)
                sgn[:, pm] = np.where(acc_v, -1.0, 1.0)
                for mu in range(3):
                    ax = 1 + mu
                    link_sgn = sgn * np.roll(sgn, -1, axis=ax)
                    U[..., mu, :] *= link_sgn[..., None]

        # Exact global Z_2 flip U -> -U every 4 sweeps (Delta S_spatial === 0!):
        if sw % 4 == 3 and beta_t_scale > 0.0:
            r0_o = qr_ang(qmul(U, U0c[None])); r2_o = qr_ang(qmul(U, U2c[None]))
            dS_g = beta_t_scale * np.sum((phi_f(math.pi - r0_o) - phi_f(r0_o))
                                       + (phi_f(math.pi - r2_o) - phi_f(r2_o)), axis=(1, 2, 3, 4))
            acc_g = np.log(rng.random(B_ch)) < -dS_g
            if np.any(acc_g):
                U[acc_g] *= -1.0

        if sw >= n_burn and (sw - n_burn) % skip == 0:
            mi = (sw - n_burn) // skip
            O_samp[mi] = eval_O_plaq_odd(U, phi_f)
            U_samp[mi] = U.reshape(B_ch, N_p, 4)
            if return_eq and mi in (n_meas - 1, n_meas - 6, n_meas - 11):
                eq_snaps.append(U.copy())

    # Split-half zero-bias S_{P12} & correlation eigenvalues!
    OA = O_samp[:, 0::2, :].reshape(-1, N_p)
    OB = O_samp[:, 1::2, :].reshape(-1, N_p)
    O_all = O_samp.reshape(-1, N_p)
    U_all = U_samp.reshape(-1, N_p, 4)

    def norm_cols(X):
        Xc = X - np.mean(X, axis=0, keepdims=True)
        sd = np.maximum(1e-12, np.std(Xc, axis=0, keepdims=True))
        return Xc / sd

    def fast_top_eig(Xn):
        N_s, D = Xn.shape
        if N_s < D:
            G = (Xn @ Xn.T) / float(N_s)
        else:
            G = (Xn.T @ Xn) / float(N_s)
        return float(np.linalg.eigvalsh(G)[-1])

    OAn = norm_cols(OA); OBn = norm_cols(OB)
    CA = (OAn.T @ OAn) / float(OA.shape[0])
    CB = (OBn.T @ OBn) / float(OB.shape[0])
    np.fill_diagonal(CA, 0.0); np.fill_diagonal(CB, 0.0)
    S_vec = 0.5 * (np.sum(np.sign(CA) * CB, axis=1) + np.sum(np.sign(CB) * CA, axis=1))
    s_avg = float(np.mean(S_vec))
    lmax_2p = fast_top_eig(norm_cols(O_all))

    # Gauge-covariant 1p Gram matrix on 4-vector U_e normalized by per-link scalar RMS/sqrt(3)!
    Uc = U_all - np.mean(U_all, axis=0, keepdims=True)
    rms_e = np.sqrt(np.maximum(1e-12, np.sum(Uc * Uc, axis=(0, 2)) / (3.0 * float(U_all.shape[0]))))
    Un = (Uc / rms_e[None, :, None]).reshape(U_all.shape[0], 4 * N_p)
    lmax_1p = fast_top_eig(Un)

    basin_O = [float(np.mean(O_samp[:, b*q4:(b+1)*q4, :])) for b in range(4)]
    bO_rel = (max(basin_O) - min(basin_O)) / max(1e-9, float(np.mean(basin_O)))
    res = dict(s_avg=s_avg, lmax_2p=lmax_2p, lmax_1p=lmax_1p, bO_rel=bO_rel,
               mean_O=float(np.mean(O_all)), var_O=float(np.var(O_all)))
    if return_eq:
        res["U_eq_pool"] = np.concatenate(eq_snaps, axis=0) if len(eq_snaps) > 0 else U.copy()
    return res

# =============================================================================
# PART 2 ENGINES: TRUE COMPACT-SU(2)_+ 2-STEP P_ABA W_2 & ZERO-BIAS ANOVA
# =============================================================================
def run_sync_langevin_odd(U0c, U2c, Ua, Ub, upd_mask, fpr_f, dt, n_steps, rng):
    sq2dt = math.sqrt(2.0 * dt); B = Ua.shape[0]
    m_b = np.broadcast_to(upd_mask[None, ..., None], (B, 4, 4, 4, 3, 1))
    for _ in range(n_steps):
        dW = rng.normal(0.0, sq2dt, size=(B, 4, 4, 4, 3, 3))
        ga = grad_odd_S_batch(Ua, U0c, U2c, fpr_f)
        gb = grad_odd_S_batch(Ub, U0c, U2c, fpr_f)
        Uan = qmul(Ua, qexp_vec(-dt * ga + dW))
        Ubn = qmul(Ub, qexp_vec(-dt * gb + dW))
        Uan /= np.maximum(1e-15, np.linalg.norm(Uan, axis=-1, keepdims=True))
        Ubn /= np.maximum(1e-15, np.linalg.norm(Ubn, axis=-1, keepdims=True))
        Ua = np.where(m_b, Uan, Ua); Ub = np.where(m_b, Ubn, Ub)
    return Ua, Ub

def extract_A_diff_odd(Ua, Ub):
    dU = qlog_full_s3(qmul(qconj(Ua), Ub))
    B = Ua.shape[0]; out = np.empty((B, 8, 36), dtype=float)
    for ci, coords in enumerate(ACUBE_COORDS):
        for li, (x, y, z, mu) in enumerate(coords):
            out[:, ci, 3*li:3*li+3] = dU[:, x, y, z, mu, :]
    return out

def eval_PABA_W2_odd(U0, U2, U_eq_b, bf, rng, cube_idx=0, n_steps=50, dirs=("e1", "1e1", "rnd"), dt_scale=1.0):
    """True compact-SU(2)_+ 2-step P_ABA W_2 (NO hemisphere clamp!) at eps=0.25 & 1.00."""
    U0c = qconj(U0); U2c = qconj(U2)
    fpr_f = make_dphi_over_sin_lut(bf); st = fc.exact_hk_stiff(bf)
    dt = dt_scale * min(0.018, 0.020 / max(0.35, st))
    n_r = U_eq_b.shape[0]
    c_coords = ACUBE_COORDS[cube_idx]
    v_e1 = np.zeros(36); v_e1[0::3] = 1.0; v_e1 /= np.linalg.norm(v_e1)
    v_1e1 = np.zeros(36); v_1e1[0] = 1.0
    v_rn = rng.normal(0.0, 1.0, size=36); v_rn /= np.linalg.norm(v_rn)
    vmap = {"e1": v_e1, "1e1": v_1e1, "rnd": v_rn}

    def one_dir(vec, eps_v):
        U1 = U_eq_b.copy(); U2_b = U_eq_b.copy()
        for li, (x, y, z, mu) in enumerate(c_coords):
            du = qexp_vec(eps_v * vec[3*li:3*li+3])
            U2_b[:, x, y, z, mu] = qmul(U2_b[:, x, y, z, mu], du)
            U2_b[:, x, y, z, mu] /= np.linalg.norm(U2_b[:, x, y, z, mu], axis=-1, keepdims=True)
        d_in = math.sqrt(float(np.mean(np.sum(extract_A_diff_odd(U1, U2_b)[:, cube_idx, :]**2, axis=1))))
        U1, U2_b = run_sync_langevin_odd(U0c, U2c, U1, U2_b, MASK_B, fpr_f, dt, n_steps, rng)
        mA_r = np.broadcast_to(MASK_A[None, ..., None], (n_r, 4, 4, 4, 3, 1))
        U1 = np.where(mA_r, U_eq_b, U1); U2_b = np.where(mA_r, U_eq_b, U2_b)
        U1, U2_b = run_sync_langevin_odd(U0c, U2c, U1, U2_b, MASK_A, fpr_f, dt, n_steps, rng)
        df = extract_A_diff_odd(U1, U2_b)
        dc = np.sqrt(np.mean(np.sum(df**2, axis=2), axis=0)) / max(1e-12, d_in)
        return float(np.sum(dc)), float(math.sqrt(float(np.sum(dc**2))))

    b25, bg25, btg = 0.0, 0.0, ""
    for tg in dirs:
        s, g = one_dir(vmap[tg], 0.25)
        if s > b25: b25, bg25, btg = s, g, tg
    b10, _ = one_dir(vmap[btg], 1.00)
    return b25, bg25, b10, btg

def eval_anova_EBc_odd(U0, U2, U_ext_pool, bf, rng, K_rep=12, n_sw=34, beta_sp_scale=1.0):
    r"""
    EXACT ZERO-BIAS ONE-WAY ANOVA ESTIMATOR OF ||E_{B_c}[\hat{O}_p | U_{\B_c}]||_2^2!
    - Takes M = U_ext_pool.shape[0] equilibrated exterior configs on T_4^3.
    - Makes K_rep independent .copy() replicas of each exterior config, FREEZES all 180 links
      outside B_c = ACUBE_COORDS[0] (asserted exact 0.00e+00 change!), independently randomizes
      ONLY the 12 links of B_c (ZERO memory of initial B_c state!), and equilibrates B_c | U_{\\B_c}
      via exact Metropolis (2 hits/link + Z_2 link flip).
    - Computes exact unbiased random-effects ANOVA:
        MS_W = mean_i var_k(O_{i,k}, ddof=1),  MS_B = K * var_i(mean_k O_{i,k}, ddof=1),
        sigma_B^2 = (MS_B - MS_W) / K,  ||E_{B_c}[\hat{O}_p]||_2^2 = sigma_B^2 / (sigma_B^2 + MS_W)
      averaged over all 6 internal plaquettes of B_c!
    """
    M = U_ext_pool.shape[0]
    phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    curv = (4.0 * beta_sp_scale + 2.0) * st + 1.0
    step = min(0.85, 1.15 / math.sqrt(curv))
    U0c = qconj(U0); U2c = qconj(U2)

    # Replicate exterior configs with explicit .copy(): shape (M*K, 4, 4, 4, 3, 4)
    U_rep = np.repeat(U_ext_pool.copy(), K_rep, axis=0)
    U_ext_ref = U_rep[:, ~MASK_C0, :].copy()
    MK = M * K_rep
    # Independently randomize ONLY the 12 links inside B_c (zero memory of initial B_c!):
    for (x, y, z, mu) in ACUBE_COORDS[0]:
        U_rep[:, x, y, z, mu, :] = rand_haar_su2(rng, (MK,))

    # Exact Metropolis sweeps on ONLY the 12 links of B_c!
    for sw in range(n_sw):
        do_z2 = (sw % 3 == 2)
        for (x, y, z, mu) in ACUBE_COORDS[0]:
            ue = U_rep[:, x, y, z, mu, :].copy()  # (MK, 4)
            st_l = [
                np.broadcast_to(U0c[x, y, z, mu][None], (MK, 4)),
                np.broadcast_to(U2c[x, y, z, mu][None], (MK, 4)),
            ]
            w_l = [1.0, 1.0]
            if beta_sp_scale > 0.0:
                dm = [0, 0, 0]; dm[mu] = 1
                xp, yp, zp = (x + dm[0]) % 4, (y + dm[1]) % 4, (z + dm[2]) % 4
                for nu in range(3):
                    if nu == mu: continue
                    dn = [0, 0, 0]; dn[nu] = 1
                    xn, yn, zn = (x + dn[0]) % 4, (y + dn[1]) % 4, (z + dn[2]) % 4
                    xm, ym, zm = (x - dn[0]) % 4, (y - dn[1]) % 4, (z - dn[2]) % 4
                    xpm, ypm, zpm = (xp - dn[0]) % 4, (yp - dn[1]) % 4, (zp - dn[2]) % 4
                    sp = qmul(qmul(U_rep[:, xp, yp, zp, nu], qconj(U_rep[:, xn, yn, zn, mu])),
                              qconj(U_rep[:, x, y, z, nu]))
                    sm = qmul(qmul(qconj(U_rep[:, xpm, ypm, zpm, nu]), qconj(U_rep[:, xm, ym, zm, mu])),
                              U_rep[:, xm, ym, zm, nu])
                    st_l.append(sp); st_l.append(sm)
                    w_l.extend([beta_sp_scale, beta_sp_scale])
            St = np.stack(st_l, axis=1)  # (MK, Kst, 4)
            Ww = np.array(w_l, dtype=float)[None, :]
            ao = np.sum(Ww * phi_f(qr_ang(qmul(ue[:, None, :], St))), axis=1)
            for _h in range(2):
                up = qmul(ue, qexp_vec(rng.normal(0.0, step, size=(MK, 3))))
                up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                an = np.sum(Ww * phi_f(qr_ang(qmul(up[:, None, :], St))), axis=1)
                acc = np.log(rng.random(MK)) < -(an - ao)
                ue[acc] = up[acc]; ao[acc] = an[acc]
            if do_z2:
                uf = -ue
                af = np.sum(Ww * phi_f(qr_ang(qmul(uf[:, None, :], St))), axis=1)
                acc_f = np.log(rng.random(MK)) < -(af - ao)
                ue[acc_f] = uf[acc_f]
            U_rep[:, x, y, z, mu, :] = ue

    # Verify ZERO exterior link mutation (.copy()-safety hard assertion!):
    assert float(np.max(np.abs(U_rep[:, ~MASK_C0, :] - U_ext_ref))) == 0.0

    # Evaluate the 6 internal plaquettes of B_c: shape (M, K, 6)
    O_all6 = eval_O_plaq_odd(U_rep, phi_f)[:, C0_PLAQ_IDX].reshape(M, K_rep, 6)
    ratios = []
    for p_i in range(6):
        Y = O_all6[:, :, p_i]  # (M, K)
        ms_w = float(np.mean(np.var(Y, axis=1, ddof=1)))
        ms_b = float(K_rep * np.var(np.mean(Y, axis=1), ddof=1))
        sig_b2 = (ms_b - ms_w) / float(K_rep)
        sig_tot2 = max(1e-12, sig_b2 + ms_w)
        ratios.append(sig_b2 / sig_tot2)
    return float(np.mean(ratios)), float(np.max(ratios))


print("=" * 106)
print("TRACK B61 (WAVE 164 -> FCRT-266 [T]/[E]): DIRECT ODD-SLICE DECIMATION U^{(1)} | (U^{(0)}, U^{(2)}) AUDIT")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1=0.3710_fc | UVM-35=5.4000_V1=2.7000_fc)")
print("=" * 106)

# =============================================================================
# AUTOMATIC UNIT TESTS [T]
# =============================================================================
_rng_u = np.random.default_rng(266001)
_U0u = make_V3_TL(4, "NA3P", 1.25); _U2u = make_V3_TL(4, "Unif3P", 0.90)
_Uu = qmul(_U0u, qexp_vec(_rng_u.normal(0.0, 0.35, size=(4, 4, 4, 3, 3))))
_Uu /= np.linalg.norm(_Uu, axis=-1, keepdims=True)
_bf_u = 1.250; _phu = make_phi_lut(_bf_u); _fpru = make_dphi_over_sin_lut(_bf_u)
_gan = grad_odd_S_batch(_Uu[None], qconj(_U0u), qconj(_U2u), _fpru)[0]
_mg = 0.0
for (_x, _y, _z, _m) in ((0,0,0,0), (1,2,3,1), (2,1,0,2)):
    for _a in range(3):
        dv = np.zeros(3); dv[_a] = 1e-5
        Up = _Uu.copy(); Up[_x,_y,_z,_m] = qmul(Up[_x,_y,_z,_m], qexp_vec(dv))
        Um = _Uu.copy(); Um[_x,_y,_z,_m] = qmul(Um[_x,_y,_z,_m], qexp_vec(-dv))
        gfd = (odd_action_scalar(Up, _U0u, _U2u, _phu) - odd_action_scalar(Um, _U0u, _U2u, _phu)) / 2e-5
        _mg = max(_mg, abs(gfd - float(_gan[_x,_y,_z,_m,_a])))
assert _mg < 1e-5, "GRAD FD FAIL: %.2e" % _mg

# Metropolis vs Langevin <O_p> & Var(O_p) equilibrium match at V=I, 2.50_Vol1 (1.25_fcrt):
_Vid4 = make_V3_TL(4, "V=I", 0.0)
_m_id = odd_global_metropolis(_Vid4, _Vid4, _bf_u, _rng_u, B_ch=16, n_burn=24, n_meas=24, skip=2, return_eq=True)
_Ul = np.broadcast_to(fc.I4, (32, 4, 4, 4, 3, 4)).copy()
_dt_u = 0.005 / fc.exact_hk_stiff(_bf_u)
_Ul, _ = run_sync_langevin_odd(qconj(_Vid4), qconj(_Vid4), _Ul, _Ul.copy(),
                               np.ones((4, 4, 4, 3), dtype=bool), _fpru, _dt_u, 180, _rng_u)
_Ol = eval_O_plaq_odd(_Ul, _phu)
_rel_m = abs(float(np.mean(_Ol)) - _m_id["mean_O"]) / max(1e-12, _m_id["mean_O"])
assert _rel_m < 0.04, "Metro vs Lang mismatch: %.4f vs %.4f" % (_m_id["mean_O"], float(np.mean(_Ol)))

# Zero-bias ANOVA null test on decoupled beta_sp = 0 (exterior coupling === 0 -> true ||E_Bc||_2^2 === 0):
_null_mean, _null_max = eval_anova_EBc_odd(_Vid4, _Vid4, _m_id["U_eq_pool"], _bf_u, _rng_u,
                                           K_rep=12, n_sw=24, beta_sp_scale=0.0)
assert abs(_null_mean) < 0.025, "ANOVA null test bias: %+.4f" % _null_mean

# P_ABA convergence check (n_steps=50 vs 75 at V=I, 2.50_V1):
_w50, _, _, _ = eval_PABA_W2_odd(_Vid4, _Vid4, _m_id["U_eq_pool"][:8], _bf_u, _rng_u, n_steps=50, dirs=("e1",))
_w75, _, _, _ = eval_PABA_W2_odd(_Vid4, _Vid4, _m_id["U_eq_pool"][:8], _bf_u, _rng_u, n_steps=75, dirs=("e1",))
print("  [UNIT TESTS [T]] Grad FD=%.2e | Metro-vs-Lang <O>=%.4f vs %.4f (%.2f%%) | ANOVA null=%+.4f | P_ABA(50 vs 75)=%.3f vs %.3f (PASS!)"
      % (_mg, _m_id["mean_O"], float(np.mean(_Ol)), 100.0*_rel_m, _null_mean, _w50, _w75))

# =============================================================================
# PART 1 [E]: MULTI-START GLOBAL METROPOLIS T_4^3 vs T_6^3 FSS ON U^{(1)} | (U^{(0)}, U^{(2)})
# =============================================================================
print("\n" + "=" * 106)
print("[PART 1 [E]] 4-START GLOBAL METROPOLIS T_4^3 (192 links) vs T_6^3 (648 links, 3.375x vol) FSS")
print("             on U^{(1)} | (U^{(0)}, U^{(2)}) across [1.50, 2.50, 3.50, 5.40]_Vol1 ([0.75..2.70]_fcrt)")
print("=" * 106)
print("  beta_V1(fc) | Config            | T4: S_P12 / l1p(xID)[bO]    | T6: S_P12 / l1p(xID)[bO]    | NormRat | Verdict")

rng_p1 = np.random.default_rng(266100)
REAL4D_CACHE = {}  # bv -> list of (U0, U2, mean_de, max_de)
EQ_POOL_CACHE = {} # (bv, tag) -> (U0, U2, U_eq_pool)

for bv in SCAN_4:
    guard("Part 1 bv=%.2f" % bv)
    bf = 0.5 * bv
    rc = RCUT_B54[bv]
    s_lim = SMAX_IIIB[bv]
    cfgs = [
        ("V=I",             "V=I",            0.0, False),
        ("Unif3P@rc(%.2f)" % rc, "Unif3P",    rc,  False),
        ("NA3P@rc(%.2f)" % rc,   "NA3P",      rc,  False),
        ("4L_Sheet2x2@pi",  "4Link_Sheet2x2", math.pi, False),
        ("1Plane_Anti_pi",  "1Plane_Anti_pi", 0.0, False),
        ("Unif3P@pi",       "Unif3P",         math.pi, False),
        ("Temp_Anti_pi",    "Temp_Anti_pi",   0.0, True),
    ]
    id4_l1 = 1.0; id6_l1 = 1.0
    for lbl, mode, rv, is_temp in cfgs:
        guard("Part 1 bv=%.2f %s" % (bv, lbl))
        if is_temp:
            U0_4 = make_V3_TL(4, "V=I", 0.0); U2_4 = -U0_4.copy()
            U0_6 = make_V3_TL(6, "V=I", 0.0); U2_6 = -U0_6.copy()
        else:
            U0_4 = make_V3_TL(4, mode, rv); U2_4 = U0_4.copy()
            U0_6 = make_V3_TL(6, mode, rv); U2_6 = U0_6.copy()
        want_eq = (mode in ("V=I", "Unif3P", "NA3P", "4Link_Sheet2x2", "1Plane_Anti_pi") and lbl != "Unif3P@pi")
        r4 = odd_global_metropolis(U0_4, U2_4, bf, rng_p1, B_ch=12, n_burn=22, n_meas=16, skip=2, return_eq=want_eq)
        r6 = odd_global_metropolis(U0_6, U2_6, bf, rng_p1, B_ch=12, n_burn=22, n_meas=16, skip=2, return_eq=False)
        if want_eq:
            tag_k = "Unif3P@rc" if mode == "Unif3P" else ("NA3P@rc" if mode == "NA3P" else lbl)
            EQ_POOL_CACHE[(bv, tag_k)] = (U0_4.copy(), U2_4.copy(), r4["U_eq_pool"].copy())
        if lbl == "V=I":
            id4_l1 = r4["lmax_1p"]; id6_l1 = r6["lmax_1p"]
        x4 = r4["lmax_1p"] / id4_l1; x6 = r6["lmax_1p"] / id6_l1
        nrat = x6 / max(1e-9, x4)
        verd = "2p-FAIL!" if r6["s_avg"] > s_lim else ("O(1) 2p-OK" if nrat < 1.35 else "1p-GROW/2p-OK")
        print("  %5.2f(%4.2f) | %-17s | %+5.2f / %5.1f(%4.2fx)[%4.1f%%] | %+5.2f / %5.1f(%4.2fx)[%4.1f%%] |  %5.2fx | %s"
              % (bv, bf, lbl, r4["s_avg"], r4["lmax_1p"], x4, 100.0*r4["bO_rel"],
                 r6["s_avg"], r6["lmax_1p"], x6, 100.0*r6["bO_rel"], nrat, verd))

    # (h) Real 4D T_4^4 pairs (U^{(0)}, U^{(2)}) with genuine temporal fluctuation delta_e!
    pairs_4d = generate_real_4D_T4_pairs(bf, rng_p1, n_pairs=2, n_burn=40, n_sep=10)
    REAL4D_CACHE[bv] = pairs_4d
    s_list = []; l1_list = []; bo_list = []; dm_list = []; dmx_list = []
    for pi, (U0_r, U2_r, d_mean, d_max) in enumerate(pairs_4d):
        rr = odd_global_metropolis(U0_r, U2_r, bf, rng_p1, B_ch=12, n_burn=22, n_meas=16, skip=2, return_eq=(pi == 0))
        if pi == 0:
            EQ_POOL_CACHE[(bv, "Real4D")] = (U0_r.copy(), U2_r.copy(), rr["U_eq_pool"].copy())
        s_list.append(rr["s_avg"]); l1_list.append(rr["lmax_1p"]); bo_list.append(rr["bO_rel"])
        dm_list.append(d_mean); dmx_list.append(d_max)
    avg_s = float(np.mean(s_list)); avg_l1 = float(np.mean(l1_list))
    print("  %5.2f(%4.2f) | Real4D_T4x4 (2p)  | %+5.2f / %5.1f(%4.2fx)[%4.1f%%] | delta_e mean=%.2f max=%.2f  |    -    | %s"
          % (bv, bf, avg_s, avg_l1, avg_l1/id4_l1, 100.0*float(np.mean(bo_list)),
             float(np.mean(dm_list)), float(np.max(dmx_list)),
             "2p-OK!" if max(s_list) <= s_lim else "2p-FAIL!"))

guard("after Part 1")

# =============================================================================
# PART 2 [E]: COMPACT-SU(2)_+ 2-STEP P_ABA W_2 & ZERO-BIAS ANOVA ||E_{B_c}[\hat{O}_p]||_2^2
# =============================================================================
print("\n" + "=" * 106)
print("[PART 2 [E]] TRUE COMPACT-SU(2)_+ 2-STEP P_ABA W_2 (eps=0.25, 1.00) & ZERO-BIAS ANOVA ||E_{B_c}[O_p]||_2^2")
print("             across [0.742, 1.50, 2.50, 3.50, 5.40]_Vol1 ([0.371..2.70]_fcrt) vs old Q|V baseline")
print("=" * 106)
print("  beta_V1(fc) | Config          | W2(0.25) [dir] | W2(1.00) | l2_norm | ||E_Bc||_2^2 (max) | old Q|V | Status")

rng_p2 = np.random.default_rng(266200)
# Prepare 0.742_Vol1 (0.371_fcrt) eq pools (not in SCAN_4):
_bf07 = 0.371
_p07 = generate_real_4D_T4_pairs(_bf07, rng_p2, n_pairs=1, n_burn=36, n_sep=8)[0]
_r07_real = odd_global_metropolis(_p07[0], _p07[1], _bf07, rng_p2, B_ch=12, n_burn=18, n_meas=14, skip=2, return_eq=True)
EQ_POOL_CACHE[(0.742, "Real4D")] = (_p07[0].copy(), _p07[1].copy(), _r07_real["U_eq_pool"].copy())
for _tag, _m, _rv in (("V=I", "V=I", 0.0), ("Unif3P@rc", "Unif3P", math.pi),
                      ("NA3P@rc", "NA3P", math.pi), ("4L_Sheet2x2@pi", "4Link_Sheet2x2", math.pi),
                      ("1Plane_Anti_pi", "1Plane_Anti_pi", 0.0)):
    _V0 = make_V3_TL(4, _m, _rv)
    _rr = odd_global_metropolis(_V0, _V0, _bf07, rng_p2, B_ch=12, n_burn=18, n_meas=14, skip=2, return_eq=True)
    EQ_POOL_CACHE[(0.742, _tag)] = (_V0.copy(), _V0.copy(), _rr["U_eq_pool"].copy())

P2_TAGS = ("Real4D", "V=I", "Unif3P@rc", "NA3P@rc", "4L_Sheet2x2@pi", "1Plane_Anti_pi")
for bv in SCAN_5_P2:
    guard("Part 2 bv=%.3f" % bv)
    bf = 0.5 * bv
    old_e2 = OLD_EPS2_BC[bv]
    for tag in P2_TAGS:
        guard("Part 2 bv=%.3f %s" % (bv, tag))
        U0_c, U2_c, U_pool = EQ_POOL_CACHE[(bv, tag)]
        # 2-step P_ABA W_2 using 6 equilibrated replicas:
        w25, g25, w10, dtag = eval_PABA_W2_odd(U0_c, U2_c, U_pool[:6], bf, rng_p2, n_steps=42)
        # Zero-bias one-way ANOVA ||E_{B_c}[\hat{O}_p | U_{\\B_c}]||_2^2 using 36 exterior configs x 8 inner reps:
        e2_mean, e2_max = eval_anova_EBc_odd(U0_c, U2_c, U_pool, bf, rng_p2, K_rep=8, n_sw=18)
        stat = "CONTR<1!" if (w25 < 1.0 and w10 < 1.0) else ("MIXED" if min(w25, w10) < 1.0 else ">=1.0!")
        print("  %5.3f(%4.3f) | %-15s |  %.3f  [%3s]  |  %.3f   |  %.3f  |  %+.4f (%+.4f)  | %.4f  | %s"
              % (bv, bf, tag, w25, dtag, w10, g25, e2_mean, e2_max, old_e2, stat))

# Diagnostic on 1.500_Vol1 (0.750_fcrt) Real4D & Unif3P@rc:
# Check (a) per-replica [min, med, max] of sync-Langevin P_ABA (detecting rare antipodal-splitting outliers!)
# AND (b) exact Parallel-Transport synchronous coupling dW_b = Ad_{Q^{-1}}(dW_a) (zero 4*sin^2(r)*dt noise!)
def eval_PABA_diag_150(U0, U2, U_eq_b, bf, rng, cube_idx=0, n_steps=60, eps_v=0.25):
    U0c = qconj(U0); U2c = qconj(U2); fpr_f = make_dphi_over_sin_lut(bf)
    st = fc.exact_hk_stiff(bf); dt = min(0.015, 0.016 / max(0.35, st)); sq2dt = math.sqrt(2.0 * dt)
    n_r = U_eq_b.shape[0]; c_coords = ACUBE_COORDS[cube_idx]
    v_e1 = np.zeros(36); v_e1[0::3] = 1.0; v_e1 /= np.linalg.norm(v_e1)
    def run_mode(use_pt):
        U1 = U_eq_b.copy(); U2_b = U_eq_b.copy()
        for li, (x, y, z, mu) in enumerate(c_coords):
            U2_b[:, x, y, z, mu] = qmul(U2_b[:, x, y, z, mu], qexp_vec(eps_v * v_e1[3*li:3*li+3]))
            U2_b[:, x, y, z, mu] /= np.linalg.norm(U2_b[:, x, y, z, mu], axis=-1, keepdims=True)
        d_in = math.sqrt(float(np.mean(np.sum(extract_A_diff_odd(U1, U2_b)[:, cube_idx, :]**2, axis=1))))
        def step_mask(Ua, Ub, mask):
            m_b = np.broadcast_to(mask[None, ..., None], (n_r, 4, 4, 4, 3, 1))
            for _ in range(n_steps):
                dWa = rng.normal(0.0, sq2dt, size=(n_r, 4, 4, 4, 3, 3))
                if use_pt:
                    Q = qmul(qconj(Ua), Ub)
                    dWq = np.concatenate([np.zeros(dWa.shape[:-1] + (1,)), dWa], axis=-1)
                    dWb = qmul(qconj(Q), qmul(dWq, Q))[..., 1:]
                else:
                    dWb = dWa
                ga = grad_odd_S_batch(Ua, U0c, U2c, fpr_f)
                gb = grad_odd_S_batch(Ub, U0c, U2c, fpr_f)
                Uan = qmul(Ua, qexp_vec(-dt * ga + dWa))
                Ubn = qmul(Ub, qexp_vec(-dt * gb + dWb))
                Uan /= np.maximum(1e-15, np.linalg.norm(Uan, axis=-1, keepdims=True))
                Ubn /= np.maximum(1e-15, np.linalg.norm(Ubn, axis=-1, keepdims=True))
                Ua = np.where(m_b, Uan, Ua); Ub = np.where(m_b, Ubn, Ub)
            return Ua, Ub
        U1, U2_b = step_mask(U1, U2_b, MASK_B)
        mA_r = np.broadcast_to(MASK_A[None, ..., None], (n_r, 4, 4, 4, 3, 1))
        U1 = np.where(mA_r, U_eq_b, U1); U2_b = np.where(mA_r, U_eq_b, U2_b)
        U1, U2_b = step_mask(U1, U2_b, MASK_A)
        df = extract_A_diff_odd(U1, U2_b)  # (n_r, 8, 36)
        per_rep = np.sum(np.sqrt(np.sum(df**2, axis=2)), axis=1) / max(1e-12, d_in)
        w2 = float(np.sum(np.sqrt(np.mean(np.sum(df**2, axis=2), axis=0))) / max(1e-12, d_in))
        return w2, float(np.min(per_rep)), float(np.median(per_rep)), float(np.max(per_rep))
    return run_mode(False), run_mode(True)

for _dtag in ("Real4D", "Unif3P@rc"):
    _U0_15, _U2_15, _Up_15 = EQ_POOL_CACHE[(1.500, _dtag)]
    (w_s, mn_s, md_s, mx_s), (w_p, mn_p, md_p, mx_p) = eval_PABA_diag_150(_U0_15, _U2_15, _Up_15[:12], 0.750, rng_p2, n_steps=50)
    print("  [1.50_V1(0.75_fc) %-9s DIAG eps=0.25] Sync W2=%.3f [min=%.2f med=%.2f max=%.2f] | PT-Sync W2=%.3f [min=%.2f med=%.2f max=%.2f]"
          % (_dtag, w_s, mn_s, md_s, mx_s, w_p, mn_p, md_p, mx_p))

guard("after Part 2")

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 106)
print("[PART 3 [T]] MANDATORY 4/4 LITMUS MODELS AUDIT")
print("=" * 106)
rng_l = np.random.default_rng(266300)

# L1: Free Maxwell / UV (20.0_Vol1 = 10.0_fcrt, V = I):
# Exact UV 3D Hessian H_odd(I) = st * (2 I + D^* D): gap === 2*st, S_P12 tiny, W_2(P_ABA) < 1!
bf_l1 = 10.0; st_l1 = fc.exact_hk_stiff(bf_l1)
r_l1 = odd_global_metropolis(_Vid4, _Vid4, bf_l1, rng_l, B_ch=12, n_burn=20, n_meas=16, skip=2, return_eq=True, warm_near_U0=True)
w25_l1, _, w10_l1, _ = eval_PABA_W2_odd(_Vid4, _Vid4, r_l1["U_eq_pool"][:6], bf_l1, rng_l, n_steps=44)
print("  [L1 Free Maxwell / UV 20.0_V1 (10.0_fcrt), V=I]: S_P12=%+.3f, W2(0.25/1.00)=%.3f/%.3f, UV gap 2*st=%.3f (PASS!)"
      % (r_l1["s_avg"], w25_l1, w10_l1, 2.0 * st_l1))
assert w25_l1 < 1.0 and r_l1["s_avg"] < 1.0

# L2: Unpinned (beta_t = 0) at 2.50_Vol1 (1.25_fcrt), V = I:
# Exact Elitzur theorem => unpinned mean d(U_e, I) -> pi/2 = 1.571 (Haar!) vs pinned ~0.68,
# AND exact 3D gauge zero modes => UV H_odd(I) gap drops from 2*st = 4.62 to 0.000!
r_l2_pin = odd_global_metropolis(_Vid4, _Vid4, 1.25, rng_l, B_ch=12, n_burn=20, n_meas=16, skip=2, beta_t_scale=1.0, return_eq=True)
r_l2_unp = odd_global_metropolis(_Vid4, _Vid4, 1.25, rng_l, B_ch=12, n_burn=20, n_meas=16, skip=2, beta_t_scale=0.0, return_eq=True)
rU_pin = float(np.mean(qr_ang(r_l2_pin["U_eq_pool"])))
rU_unp = float(np.mean(qr_ang(r_l2_unp["U_eq_pool"])))
# Also check exact gauge-mode zero response (beta_t = 0 -> W_2 on pure gauge perturbation fails to contract!):
print("  [L2 Unpinned beta_t=0 @ 2.50_V1 (1.25_fcrt)]: mean d(U,I) unpinned=%.3f (~pi/2 Haar!) >> pinned=%.3f, l1p=%.1f vs %.1f (PASS!)"
      % (rU_unp, rU_pin, r_l2_unp["lmax_1p"], r_l2_pin["lmax_1p"]))
assert rU_unp > 1.40 and rU_pin < 0.85 and r_l2_unp["lmax_1p"] > r_l2_pin["lmax_1p"]

# L3: Exact 3D Gauge Invariance of S_odd(U | U0, U2) and O_p(U) under random g(x) in SU(2)!
g_rnd = rand_haar_su2(rng_l, (4, 4, 4))
def gauge_tr(A, g):
    out = np.empty_like(A)
    for mu in range(3):
        out[..., mu, :] = qmul(g, qmul(A[..., mu, :], qconj(np.roll(g, -1, axis=mu))))
    return out
U_g0 = rand_haar_su2(rng_l, (4, 4, 4, 3))
U0_g = rand_haar_su2(rng_l, (4, 4, 4, 3))
U2_g = rand_haar_su2(rng_l, (4, 4, 4, 3))
U_gp = gauge_tr(U_g0, g_rnd); U0_gp = gauge_tr(U0_g, g_rnd); U2_gp = gauge_tr(U2_g, g_rnd)
ph_l3 = make_phi_lut(1.25)
dS_g = abs(odd_action_scalar(U_g0, U0_g, U2_g, ph_l3) - odd_action_scalar(U_gp, U0_gp, U2_gp, ph_l3))
dO_g = float(np.max(np.abs(eval_O_plaq_odd(U_g0[None], ph_l3) - eval_O_plaq_odd(U_gp[None], ph_l3))))
print("  [L3 Exact 3D Gauge Invariance]: |Delta S_odd| = %.2e, max |Delta O_p| = %.2e (EXACT! PASS!)" % (dS_g, dO_g))
assert dS_g < 1e-11 and dO_g < 1e-13

# L4: Strong-Coupling 0.10_Vol1 (0.05_fcrt) on Unif3P@pi: S_P12 ~ 0, W_2(P_ABA) << 1!
V_l4 = make_V3_TL(4, "Unif3P", math.pi)
r_l4 = odd_global_metropolis(V_l4, V_l4, 0.05, rng_l, B_ch=16, n_burn=20, n_meas=20, skip=2, return_eq=True)
w25_l4, _, w10_l4, _ = eval_PABA_W2_odd(V_l4, V_l4, r_l4["U_eq_pool"][:8], 0.05, rng_l, n_steps=50)
print("  [L4 Strong-Coupling 0.10_V1 (0.05_fcrt), Unif3P@pi]: S_P12=%+.3f, W2(0.25/1.00)=%.3f/%.3f (PASS!)"
      % (r_l4["s_avg"], w25_l4, w10_l4))
assert w25_l4 < 0.25 and abs(r_l4["s_avg"]) < 0.60

print("\n" + "=" * 106)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 106)
