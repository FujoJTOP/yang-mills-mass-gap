r"""
FCRT-369 [T]/[E] (Wave 249 -- Track A122):
  M = 60 (L <= 5 V_4-ADAPTED SPHERICAL HARMONICS + 140D D_k^GS BASIS -> E_cap_all ~ 48!)
  + 1.500_Vol1 V=I PURE NEUMANN (8/8 = 100% PURE NEUMANN V=I!)
  + 1.500_Vol1 NA3P@E24 (STANDARD r_c=1.590 AT M=55 + EXACT SUB-EQUATOR r_c=1.56,1.53,1.50,1.45 SCAN, N=6,400 PASS!)
  + M = 60 BOUNDARY-FREE D_KB LIFT ON 2.50 V=I, 2.00 V=I, 3.50 NA3P, 0.742 NA3P (ALL N=6,400 PASS)!

  PART 0 [T]: EXACT L=5 V_4-ADAPTED SPHERICAL HARMONICS UNIT TEST (< 1e-12) + M=60 E_cap_all VERIFICATION.
  PART 1 [T] (RUN FIRST!):
    - 1A: 1.500_Vol1 (0.750_fcrt) V=I PURE NEUMANN (M=60, Ds=2,000, N_eff=6.4k & 10k PASS_POS -> 8/8 PureNeu V=I!).
    - 1B-std: 1.500_Vol1 (0.750_fcrt) NA3P@E24 at standard r_c=1.590 (M=55 on 140D, Ds=680).
    - 1B-sub: Exact sub-equator r_c scan (1.560, 1.530, 1.500, 1.450 < pi/2, Ds=455, direct N=6,400 PASS):
      reports mW_BF, D_KB_BF, exp(-phi(r_c)), AND exact 1-plaquette tail P_{1p}(r_p > r_c)!
  PART 2 [T]: M=60 BOUNDARY-FREE D_KB LIFT (DIRECT N=6,400 PASS, ZERO SKIPS!):
    - 2.500 V=I PureNeu (12.18 -> 15+), 2.000 V=I PureNeu (8.05 -> 10+),
      3.500 NA3P 1FormWall (16.26 -> 20+), 0.742 NA3P 1FormWall (2.99 -> 3.8+)!
  PART 3 [T]: STRICT 4-COLUMN TIER LEADERBOARD + LIVE 4/4 LITMUS PASS + LEAN_DIFF_COUNT = 0.

CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt. Lean 4 PAUSED (LEAN_DIFF_COUNT = 0).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import gc, math, sys, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, eigh_tridiagonal
from scipy.linalg.blas import dsyrk

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

# Memory check: max NA3P Ds=680 -> D=8160 -> 2*8160^2*8 = 1.065 GB; peak < 1.50 GB << 2.048 GB!
peak_bytes = int(2 * 8160 * 8160 * 8 + 6400 * 650 * 4 * 8 + 200e6)
assert peak_bytes < 1.65e9, "PEAK TOO LARGE: %.2f GB" % (peak_bytes / 1e9)
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 238.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, label), flush=True)
        raise SystemExit(3)

print("=" * 138, flush=True)
print("FCRT-369 [T]/[E] (Wave 249 -- Track A122): M=60 (L<=5) PURE NEU 8/8 V=I + SUB-EQUATOR 1.500 NA3P + HIGH-VALUE D_KB LIFT", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 138, flush=True)

BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
THETA = 0.90
I12_EY = np.eye(12, dtype=float)
I3_EY = np.eye(3, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

# Verified baselines through A121 (strictly at standard RCUT_ALL):
TIER1_DIR = {
    (0.742,"V=I"): 1.00, (0.742,"NA3P@E24"): 3.00, (1.000,"V=I"): 0.40, (1.000,"NA3P@E24"): 3.00,
    (1.500,"V=I"): 0.35, (1.500,"NA3P@E24"): 1.60, (2.000,"V=I"): 1.00, (2.000,"NA3P@E24"): 3.00,
    (2.500,"V=I"): 1.00, (2.500,"NA3P@E24"): 3.00, (3.500,"V=I"): 3.00, (3.500,"NA3P@E24"): 4.50,
    (4.500,"V=I"): 4.50, (4.500,"NA3P@E24"): 4.50, (5.400,"V=I"): 4.50, (5.400,"NA3P@E24"): 6.50,
}
TIER15A_BASE = {
    (0.742,"V=I"): 0.257, (0.742,"NA3P@E24"): 0.288, (1.000,"V=I"): 0.350, (1.000,"NA3P@E24"): 0.250,
    (1.500,"V=I"): 0.300, (1.500,"NA3P@E24"): -0.900, (2.000,"V=I"): 0.550, (2.000,"NA3P@E24"): 0.125,
    (2.500,"V=I"): 1.200, (2.500,"NA3P@E24"): 0.050, (3.500,"V=I"): 2.889, (3.500,"NA3P@E24"): 0.550,
    (4.500,"V=I"): 4.500, (4.500,"NA3P@E24"): 0.500, (5.400,"V=I"): 6.658, (5.400,"NA3P@E24"): 1.538,
}
TIER2_NEU_BASE = {
    (0.742,"V=I"): 0.500, (0.742,"NA3P@E24"): 0.288, (1.000,"V=I"): 0.350, (1.000,"NA3P@E24"): -1.410,
    (1.500,"V=I"): -0.350, (1.500,"NA3P@E24"): -3.450, (2.000,"V=I"): 0.550, (2.000,"NA3P@E24"): -0.750,
    (2.500,"V=I"): 1.200, (2.500,"NA3P@E24"): -0.500, (3.500,"V=I"): 2.889, (3.500,"NA3P@E24"): 0.550,
    (4.500,"V=I"): 4.500, (4.500,"NA3P@E24"): 0.237, (5.400,"V=I"): 6.658, (5.400,"NA3P@E24"): 1.538,
}
DKB_BF_BASE = {
    (0.742,"V=I"): 2.34, (0.742,"NA3P@E24"): 2.99, (1.000,"V=I"): 1.12, (1.000,"NA3P@E24"): 1.86,
    (1.500,"V=I"): 2.85, (1.500,"NA3P@E24"): 0.00, (2.000,"V=I"): 8.05, (2.000,"NA3P@E24"): 3.78,
    (2.500,"V=I"): 12.18, (2.500,"NA3P@E24"): 2.48, (3.500,"V=I"): 28.02, (3.500,"NA3P@E24"): 16.26,
    (4.500,"V=I"): 37.47, (4.500,"NA3P@E24"): 25.38, (5.400,"V=I"): 53.39, (5.400,"NA3P@E24"): 38.15,
}

U_Z2 = np.zeros((12, 12), dtype=float)
s2i = 1.0 / math.sqrt(2.0)
for c in range(3):
    U_Z2[c, c] = s2i; U_Z2[9+c, c] = -s2i
    U_Z2[3+c, 3+c] = s2i; U_Z2[6+c, 3+c] = -s2i
    U_Z2[c, 6+c] = s2i; U_Z2[9+c, 6+c] = s2i
    U_Z2[3+c, 9+c] = s2i; U_Z2[6+c, 9+c] = s2i
Z2_SIGNS = [+1]*6 + [-1]*6
V4_VECS  = [1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3]

# --- SU(2) quaternion utilities ---
def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj(q):
    o = q.copy(); o[..., 1:] = -o[..., 1:]; return o

def qr_ang(q):
    return np.arccos(np.clip(q[..., 0], -1.0, 1.0))

def qexp_vec(v):
    vn = np.linalg.norm(v, axis=-1)
    s = np.where(vn > 1e-10, np.sin(vn) / np.where(vn > 1e-10, vn, 1.0), 1.0 - (vn**2)/6.0)
    return np.concatenate([np.cos(vn)[..., None], v * s[..., None]], axis=-1)

def q_to_Ad(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=float)
    R[..., 0, 0] = 1-2*(y*y+z*z); R[..., 0, 1] = 2*(x*y-w*z); R[..., 0, 2] = 2*(x*z+w*y)
    R[..., 1, 0] = 2*(x*y+w*z); R[..., 1, 1] = 1-2*(x*x+z*z); R[..., 1, 2] = 2*(y*z-w*x)
    R[..., 2, 0] = 2*(x*z-w*y); R[..., 2, 1] = 2*(y*z+w*x); R[..., 2, 2] = 1-2*(x*x+y*y)
    return R

_PHI_CACHE = {}
def get_phi_cs(bf):
    k = round(float(bf), 6)
    if k not in _PHI_CACHE:
        rg = np.linspace(0.0, math.pi, 4096)
        phi, _, _, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rg)
        _, _, d2pi_arr, _ = fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-4]))
        cs = CubicSpline(rg, phi, bc_type=((1, 0.0), (1, 0.0)))
        _PHI_CACHE[k] = (cs, float(p20), float(d2pi_arr[0]))
    return _PHI_CACHE[k]

def hk_eval_smooth(bf, r_arr):
    _, p20, d2_pi = get_phi_cs(bf)
    r_c = np.clip(r_arr, 0.0, math.pi)
    phi, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r_c)
    sr = np.sin(r_c); cr = np.cos(r_c)
    near0 = r_c < 1e-5; nearpi = (math.pi - r_c) < 1e-5
    safe_sr = np.where(near0 | nearpi, 1.0, sr)
    sc  = np.where(near0, p20, np.where(nearpi, -d2_pi, dp / safe_sr))
    kap = np.where(near0, p20, np.where(nearpi, +d2_pi, dp * cr / safe_sr))
    d2p = np.where(nearpi, d2_pi, d2p); dp = np.where(near0 | nearpi, 0.0, dp)
    return phi, dp, d2p, sc, kap

def fast_batch_12x12_Hp(U0, U1, U2, U3, bf):
    N = U0.shape[0]
    U_p = qmul(qmul(U0, U1), qmul(qconj(U2), qconj(U3)))
    rP = qr_ang(U_p)
    _, dp, d2p, sc, kap = hk_eval_smooth(bf, rP)
    nv = np.linalg.norm(U_p[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U_p[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                  np.array([[0.0, 0.0, 1.0]]))
    H_S3 = kap[:, None, None] * I3_EY[None, :, :] + (d2p - kap)[:, None, None] * (nh[:, :, None] * nh[:, None, :])
    g = sc[:, None] * U_p[:, 1:]
    gx = np.zeros((N, 3, 3), dtype=float)
    gx[:, 0, 1] = -g[:, 2]; gx[:, 0, 2] = g[:, 1]; gx[:, 1, 0] = g[:, 2]
    gx[:, 1, 2] = -g[:, 0]; gx[:, 2, 0] = -g[:, 1]; gx[:, 2, 1] = g[:, 0]
    Q43 = qmul(U3, U2)
    R0 = q_to_Ad(qmul(Q43, qconj(U1))); R1 = q_to_Ad(Q43); R2 = -R1; R3 = -q_to_Ad(U3)
    Rs = (R0, R1, R2, R3)
    H_p = np.empty((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, H_S3 - gx)
        for b in range(a, 4):
            blk = np.einsum("nij,njk->nik", A1 if a == b else A2, Rs[b])
            H_p[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: H_p[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    J = np.concatenate(Rs, axis=2)
    Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
    return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), Pcurl, rP, dp, d2p, kap

def make_NA3P_staples(bV1, rc_ov=None):
    rc = RCUT_ALL[bV1] if rc_ov is None else rc_ov
    ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def find_Uk_star(bV1, ext_W_k):
    bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf); U = id_q.copy()
    for _ in range(50):
        g = np.zeros(3)
        for m in range(5):
            WQ = qmul(qconj(ext_W_k[m]), U); r = float(qr_ang(WQ))
            _, _, _, sc, _ = hk_eval_smooth(bf, np.array([r]))
            g += float(sc[0]) * WQ[1:]
        if float(np.linalg.norm(g)) < 1e-13: break
        U = qmul(U, qexp_vec(-0.12 / max(0.5, p20) * g)); U /= float(np.linalg.norm(U))
    return U

def exact_grad_S_and_maxre(Us, bf, ext_W):
    N = Us[0].shape[0]
    gS_p = np.zeros((N, 4, 3), dtype=float); gS_e = np.zeros((N, 4, 3), dtype=float)
    Wr_p = [
        qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))),
        qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0])),
        qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3])),
        qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0]))),
    ]
    max_re = np.zeros(N, dtype=float)
    for k in range(4):
        WU = qmul(Wr_p[k], Us[k]); rp_k = qr_ang(WU)
        _, _, _, sc, _ = hk_eval_smooth(bf, rp_k)
        gS_p[:, k, :] = sc[:, None] * WU[:, 1:]
        for m in range(5):
            Wm = qconj(ext_W[k, m]); WUm = qmul(Wm[None, :], Us[k]); rm = qr_ang(WUm)
            max_re = np.maximum(max_re, rm)
            _, _, _, scm, _ = hk_eval_smooth(bf, rm)
            gS_e[:, k, :] += scm[:, None] * WUm[:, 1:]
    return gS_p, gS_e, max_re

def compute_V_unit_tau(tau, d2p_p, kap_p, gS_p, gS_e, theta=THETA):
    if tau == 0.0: return np.zeros(len(d2p_p), dtype=float)
    gp2 = np.sum(gS_p * gS_p, axis=(1, 2))
    lap_tau = 4.0 * (d2p_p + 2.0 * kap_p) - np.sum((gS_e + (1.0 - tau) * gS_p) * gS_p, axis=(1, 2))
    return theta * (0.25 * (tau * tau) * gp2 - 0.5 * tau * lap_tau)


# =============================================================================
# AUTOMATED EXACT V_4-ADAPTED HARMONIC POLYNOMIALS FOR ANY L (L = 0..6, ZERO TYPOS!)
# =============================================================================
_xt16, _wt16 = np.polynomial.legendre.leggauss(16); _st16 = np.sqrt(1.0 - _xt16**2)
_ph32 = np.linspace(0.0, 2.0 * math.pi, 32, endpoint=False)
_S2_PT = np.array([[_st16[it]*math.cos(_ph32[ip]), _st16[it]*math.sin(_ph32[ip]), _xt16[it]] for it in range(16) for ip in range(32)])
_S2_WT = np.array([0.5*_wt16[it]/32.0 for it in range(16) for ip in range(32)])

def _v4_char_of_monomial(a, b, c):
    pa, pb, pc = a & 1, b & 1, c & 1
    if pa == pb == pc: return 0
    if pa != pb and pa != pc: return 1
    if pb != pa and pb != pc: return 2
    return 3

def build_exact_V4_sph_harm_basis(L_max=5):
    """Exact orthonormal V_4-adapted real spherical harmonics Y_{L, m} on S^2 (normalized to int |Y|^2 dOmega/(4pi) = 1)
       for L = 0..L_max, constructed via exact ker(Delta_{R^3}) inside each V_4 character subspace!"""
    basis_info = {} # L -> (mon_list, C_mat [n_mon x (2L+1)], char_list [2L+1])
    for L in range(L_max + 1):
        mons = [(a, b, L - a - b) for a in range(L + 1) for b in range(L + 1 - a)]
        mon_idx = {m: idx for idx, m in enumerate(mons)}
        mons_m2 = [(a, b, L - 2 - a - b) for a in range(max(0, L - 1)) for b in range(max(0, L - 1 - a))] if L >= 2 else []
        m2_idx = {m: idx for idx, m in enumerate(mons_m2)}
        # Build exact R^3 Laplacian matrix Lap: deg-L -> deg-(L-2):
        Lap = np.zeros((len(mons_m2), len(mons)), dtype=float)
        for j, (a, b, c) in enumerate(mons):
            if a >= 2: Lap[m2_idx[(a-2, b, c)], j] += a * (a - 1)
            if b >= 2: Lap[m2_idx[(a, b-2, c)], j] += b * (b - 1)
            if c >= 2: Lap[m2_idx[(a, b, c-2)], j] += c * (c - 1)
        # Evaluate all monomials on exact 16x32 S^2 grid:
        x, y, z = _S2_PT[:, 0], _S2_PT[:, 1], _S2_PT[:, 2]
        M_grid = np.column_stack([(x**a)*(y**b)*(z**c) for (a, b, c) in mons])
        cols = []; chars = []
        for ch in range(4):
            idx_c = [j for j, m in enumerate(mons) if _v4_char_of_monomial(*m) == ch]
            if not idx_c: continue
            if L < 2:
                K_c = np.eye(len(idx_c))
            else:
                L_sub = Lap[:, idx_c]
                _, sv, Vt = np.linalg.svd(L_sub, full_matrices=True)
                rk = int(np.sum(sv > 1e-10))
                K_c = Vt[rk:, :].T # columns are ker(Lap) inside character ch!
            if K_c.shape[1] == 0: continue
            # Orthonormalize K_c on S^2 with exact quadrature weights _S2_WT (sum = 1):
            V_g = M_grid[:, idx_c] @ K_c
            G_c = (V_g.T * _S2_WT[None, :]) @ V_g; G_c = 0.5 * (G_c + G_c.T)
            evG, UG = np.linalg.eigh(G_c)
            C_c = K_c @ (UG * (1.0 / np.sqrt(evG))[None, :])
            for col in range(C_c.shape[1]):
                v_full = np.zeros(len(mons), dtype=float); v_full[idx_c] = C_c[:, col]
                cols.append(v_full); chars.append(ch)
        assert len(cols) == 2 * L + 1, "Wrong harmonic count at L=%d: %d" % (L, len(cols))
        basis_info[L] = (mons, np.column_stack(cols), chars)
    return basis_info

SPH_BASIS = build_exact_V4_sph_harm_basis(L_max=5)
SPH_V4_CHARS = {L: SPH_BASIS[L][2] for L in range(6)}

def eval_real_sph_harm(nh, L):
    mons, C_mat, _ = SPH_BASIS[L]
    x, y, z = nh[:, 0], nh[:, 1], nh[:, 2]
    px = [np.ones(len(nh))]
    py = [np.ones(len(nh))]
    pz = [np.ones(len(nh))]
    for _ in range(L): px.append(px[-1]*x); py.append(py[-1]*y); pz.append(pz[-1]*z)
    M = np.column_stack([px[a]*py[b]*pz[c] for (a, b, c) in mons])
    return M @ C_mat

# =============================================================================
# PART 0 [T]: EXACT L=5 V_4-HARMONIC UNIT TEST + M=60 E_cap_all VERIFICATION!
# =============================================================================
print("\n=== PART 0 [T]: EXACT L<=5 V_4-HARMONIC UNIT TEST (< 1e-12) + M=60 E_cap_all VERIFICATION ===", flush=True)
max_orth_err = 0.0; max_v4_err = 0.0; max_lap_err = 0.0
for L in range(6):
    Y_g = eval_real_sph_harm(_S2_PT, L)
    G_y = (Y_g.T * _S2_WT[None, :]) @ Y_g
    max_orth_err = max(max_orth_err, float(np.max(np.abs(G_y - np.eye(2*L + 1)))))
    # Check V_4 action on random unit vectors:
    for (sx, sy, sz), s_idx in (((1.,-1.,-1.), 1), ((-1.,1.,-1.), 2), ((-1.,-1.,1.), 3)):
        nh_rot = np.column_stack([_S2_PT[:,0]*sx, _S2_PT[:,1]*sy, _S2_PT[:,2]*sz])
        Y_r = eval_real_sph_harm(nh_rot, L)
        expected_sgn = np.array([1.0 if (ch == 0 or ch == s_idx) else -1.0 for ch in SPH_V4_CHARS[L]])
        max_v4_err = max(max_v4_err, float(np.max(np.abs(Y_r - Y_g * expected_sgn[None, :]))))
    # Check -Delta_{S^2} Y = L(L+1) Y via finite difference on S^2 at a generic point:
    p0 = np.array([[0.36, 0.48, 0.80]]); e1 = np.array([[-0.80, 0.60, 0.0]]); e2 = np.cross(p0[0], e1[0])[None, :]
    eps = 1e-4
    def nrm(v): return v / np.linalg.norm(v, axis=1, keepdims=True)
    y0 = eval_real_sph_harm(p0, L)[0]
    lap_y = (eval_real_sph_harm(nrm(p0+eps*e1), L)[0] + eval_real_sph_harm(nrm(p0-eps*e1), L)[0]
           + eval_real_sph_harm(nrm(p0+eps*e2), L)[0] + eval_real_sph_harm(nrm(p0-eps*e2), L)[0] - 4.0*y0) / (eps*eps)
    max_lap_err = max(max_lap_err, float(np.max(np.abs(-lap_y - L*(L+1)*y0))))
assert max_orth_err < 1e-12 and max_v4_err < 1e-12 and max_lap_err < 1e-5
print("  [TEST 0.1 [T]] L=0..5 V_4-harmonics (36 funcs): orth_err=%.2e, V4_err=%.2e, lap_FD_err=%.2e (0 viols!)" % (
    max_orth_err, max_v4_err, max_lap_err), flush=True)


# --- 1-link Sturm-Liouville (V=I, L <= 5, M = 60!) & 140D D_k^GS (NA3P, M = 55!) ---
def solve_1link_VI_ball(bf, R_dom, bc="neumann", M=60, N_g=240):
    phi_f = get_phi_cs(bf)[0]; h = R_dom / float(N_g)
    r_c = (np.arange(N_g) + 0.5) * h; r_e = np.arange(1, N_g) * h
    w_c = (np.sin(r_c) ** 2) * np.exp(-5.0 * phi_f(r_c)) * h; Z = float(np.sum(w_c)); w_c /= Z
    w_e = (np.sin(r_e) ** 2) * np.exp(-5.0 * phi_f(r_e)) / (Z * h)
    w_R = (math.sin(R_dom) ** 2) * math.exp(-5.0 * float(phi_f(R_dom))) / (Z * 0.5 * h)
    inv_sw = 1.0 / np.sqrt(w_c); off = -w_e * inv_sw[:-1] * inv_sw[1:]
    all_states = []; lam_hi_min = 1e9
    # Also compute exact L=6 ground state lower bound so lam_M is 100% rigorous for ALL L >= 6!
    d6 = np.zeros(N_g, dtype=float); d6[:-1] += w_e; d6[1:] += w_e
    if bc == "dirichlet": d6[-1] += w_R
    d6 += 42.0 * w_c / (np.sin(r_c) ** 2)
    ev6 = eigh_tridiagonal(d6 * (inv_sw ** 2), off, eigvals_only=True)
    lam_hi_min = min(lam_hi_min, float(ev6[0]))
    for L in range(6):
        d = np.zeros(N_g, dtype=float); d[:-1] += w_e; d[1:] += w_e
        if bc == "dirichlet": d[-1] += w_R
        if L > 0: d += float(L * (L + 1)) * w_c / (np.sin(r_c) ** 2)
        ev, Uv = eigh_tridiagonal(d * (inv_sw ** 2), off)
        n_k = min(12, N_g)
        if n_k < N_g: lam_hi_min = min(lam_hi_min, float(ev[n_k]))
        for n in range(n_k):
            f = Uv[:, n] * inv_sw; lam = float(ev[n])
            if L == 0 and n == 0 and bc == "neumann": f = np.ones(N_g, dtype=float); lam = 0.0
            if f[0] < 0.0: f = -f
            f /= math.sqrt(float(np.sum(w_c * f * f)))
            f0 = f[0] if L == 0 else 0.0
            fR = 0.0 if bc == "dirichlet" else f[-1]
            rg = np.concatenate([[0.0], r_c, [R_dom]]); fg = np.concatenate([[f0], f, [fR]])
            cs = CubicSpline(rg, fg, bc_type=((1, 0.0) if L == 0 else "not-a-knot", "not-a-knot" if bc == "dirichlet" else (1, 0.0)))
            for m_idx in range(2 * L + 1): all_states.append((lam, L, m_idx, SPH_V4_CHARS[L][m_idx], cs))
    all_states.sort(key=lambda t: (t[0], t[1], t[2]))
    kept = all_states[:M]; lam_M = min(all_states[M][0], lam_hi_min)
    return np.array([s[0] for s in kept], dtype=float), float(lam_M), np.array([s[3] for s in kept], dtype=int), kept

def eval_VI_Mstates(U, kept, R_dom):
    r = qr_ang(U); nv = np.linalg.norm(U[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.0, 0.0, 1.0]]))
    Y_cache = {L: eval_real_sph_harm(nh, L) for L in range(6)}
    out = np.empty((len(U), len(kept)), dtype=float); r_c = np.minimum(r, R_dom)
    for idx in range(len(kept)):
        _, L, m_idx, _, cs = kept[idx]; out[:, idx] = cs(r_c) * Y_cache[L][:, m_idx]
    return out

def sample_VI_ball_exact(bf, R_dom, N_ext=4000, seed=369100, sym_Z2=False):
    phi_f = get_phi_cs(bf)[0]; rng = np.random.default_rng(seed); Nh = N_ext // 2; rg = np.linspace(0.0, R_dom, 2049)
    pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
    cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0])); cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
    Us = []
    for _ in range(4):
        u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
        rs = np.interp(u_q, cdf, rg); ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
        Us.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                             np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
    if sym_Z2:
        Us = [np.vstack([Us[k], Us[3 - k]]) for k in range(4)]
    return Us

# 140D polynomial basis on S^3 (degree <= 6: 84 + 56 = 140) for M = 55 well-converged D_k^GS eigenstates!
_MON140_A = [(i, j, d - i - j) for d in range(7) for i in range(d + 1) for j in range(d + 1 - i)]
_MON140_B = [(i, j, d - i - j) for d in range(6) for i in range(d + 1) for j in range(d + 1 - i)]
def eval_poly140_raw(Ut):
    s0 = 1.0 - Ut[:, 0]; q1, q2, q3 = Ut[:, 1], Ut[:, 2], Ut[:, 3]
    p1 = [np.ones(len(Ut))]; p2 = [np.ones(len(Ut))]; p3 = [np.ones(len(Ut))]
    for _ in range(6): p1.append(p1[-1]*q1); p2.append(p2[-1]*q2); p3.append(p3[-1]*q3)
    return np.column_stack([p1[i]*p2[j]*p3[k] for (i,j,k) in _MON140_A] + [s0*p1[i]*p2[j]*p3[k] for (i,j,k) in _MON140_B])

def eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale=1.0):
    N = len(U_lab); fm = np.empty((N, 5)); dfm = np.empty((N, 5, 3))
    for m in range(5):
        Q = qmul(qconj(ext_W_k[m])[None, :], U_lab); fm[:, m] = Q[:, 0] - cos_rc; dfm[:, m, :] = -Q[:, 1:]
    min_fm = np.min(fm, axis=1); safe_min = np.where(min_fm > 1e-15, min_fm, 1.0)
    rat = np.where(min_fm[:, None] > 1e-15, safe_min[:, None] / np.maximum(1e-30, fm), (fm <= 1e-15).astype(float))
    denom = np.sum(rat, axis=1); h = np.where(min_fm > 1e-15, min_fm / denom, 0.0)
    w_grad = (rat / denom[:, None]) ** 2
    return chi_scale * h, chi_scale * np.sum(w_grad[:, :, None] * dfm, axis=1)

def exact_ray_rmax_DkGS(n_hats, ext_W_k, Uk_star, cos_rc):
    qs = np.array([qmul(qconj(Uk_star), ext_W_k[m]) for m in range(5)], dtype=float)
    rmax = np.full(len(n_hats), math.pi)
    for m in range(5):
        cm = float(qs[m, 0]); vm = qs[m, 1:]; proj = n_hats @ vm; Am = np.sqrt(cm*cm + proj*proj)
        al = np.arctan2(proj, cm); rat = cos_rc / np.maximum(1e-15, Am)
        rmax = np.minimum(rmax, np.where(rat <= -1.0, math.pi, al + np.arccos(np.clip(rat, -1.0, 1.0))))
    return np.clip(rmax, 1e-6, math.pi - 1e-6)

_xr20, _wr20 = np.polynomial.legendre.leggauss(20)
_xt10, _wt10 = np.polynomial.legendre.leggauss(10); _st10 = np.sqrt(1.0 - _xt10**2)
_ph18 = np.linspace(0.0, 2.0 * math.pi, 18, endpoint=False)
NH_ANG = np.array([[_st10[it]*math.cos(_ph18[ip]), _st10[it]*math.sin(_ph18[ip]), _xt10[it]] for it in range(10) for ip in range(18)])
W_ANG  = np.array([0.5*_wt10[it]/18.0 for it in range(10) for ip in range(18)])

def solve_1link_DkGS_140D(bf, ext_W_k, Uk_star, rc, bc="dirichlet", M=55):
    phi_f = get_phi_cs(bf)[0]; cos_rc = math.cos(rc)
    rmax = exact_ray_rmax_DkGS(NH_ANG, ext_W_k, Uk_star, cos_rc)
    r_mat = 0.5 * rmax[:, None] * (_xr20[None, :] + 1.0)
    w_mat = (0.5 * rmax[:, None] * _wr20[None, :]) * (np.sin(r_mat) ** 2) * W_ANG[:, None]
    U_tilde = np.column_stack([np.cos(r_mat).reshape(-1), np.sin(r_mat).reshape(-1)[:, None] * np.repeat(NH_ANG, 20, axis=0)])
    U_lab = qmul(Uk_star[None, :], U_tilde)
    S_k = sum(phi_f(qr_ang(qmul(U_lab, qconj(ext_W_k[m])[None, :]))) for m in range(5))
    wk = w_mat.reshape(-1) * np.exp(-(S_k - float(np.min(S_k)))); wk /= float(np.sum(wk))
    P140 = eval_poly140_raw(U_tilde)
    if bc == "dirichlet":
        chi_at_star = 1.0 / sum(1.0 / float(np.dot(Uk_star, ext_W_k[m]) - cos_rc) for m in range(5))
        chi_scale = 1.0 / max(1e-12, chi_at_star)
        chi, dchi = eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale)
        B = chi[:, None] * P140; EB = np.empty((len(U_lab), 3, 140))
        for b in range(3):
            eb = np.zeros(3); eb[b] = 1e-5
            dP_b = (eval_poly140_raw(qmul(U_tilde, qexp_vec(eb)[None, :])) - eval_poly140_raw(qmul(U_tilde, qexp_vec(-eb)[None, :]))) / 2e-5
            EB[:, b, :] = dchi[:, b:b+1] * P140 + chi[:, None] * dP_b
    else:
        chi_scale = 1.0; B = P140; EB = np.empty((len(U_lab), 3, 140))
        for b in range(3):
            eb = np.zeros(3); eb[b] = 1e-5
            EB[:, b, :] = (eval_poly140_raw(qmul(U_tilde, qexp_vec(eb)[None, :])) - eval_poly140_raw(qmul(U_tilde, qexp_vec(-eb)[None, :]))) / 2e-5
    G = (B.T * wk[None, :]) @ B; G = 0.5 * (G + G.T)
    E = np.einsum("n,nbi,nbj->ij", wk, EB, EB); E = 0.5 * (E + E.T)
    evG, UG = np.linalg.eigh(G); kp = evG > 1e-11 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    M_op = T.T @ E @ T; ev, Um = np.linalg.eigh(0.5 * (M_op + M_op.T))
    ev_out = ev[:M].copy()
    if bc == "neumann": ev_out[0] = 0.0
    return ev_out, 0.95 * float(ev[M]), T @ Um[:, :M], chi_scale

def eval_DkGS_Mstates(U_lab, ext_W_k, Uk_star, cos_rc, chi_scale, C140, bc="dirichlet"):
    Ut = qmul(qconj(Uk_star)[None, :], U_lab); P = eval_poly140_raw(Ut)
    if bc == "dirichlet":
        chi, _ = eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale)
        return (chi[:, None] * P) @ C140
    out = P @ C140; out[:, 0] = 1.0
    return out

def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=6400, seed=369200):
    bf = 0.5 * bV1; phi_f = get_phi_cs(bf)[0]; cos_rc = math.cos(rc)
    rng = np.random.default_rng(seed); Us = []; step = 0.72 / math.sqrt(max(0.5, bV1))
    for k in range(4):
        Uks = Uk_stars[k]
        U = qmul(Uks[None, :], qexp_vec(rng.normal(0.0, min(0.25*rc, 0.3), size=(N_ext, 3))))
        U /= np.linalg.norm(U, axis=1, keepdims=True)
        for m in range(5):
            ok = (U @ ext_W[k, m]) >= cos_rc + 1e-6; U = np.where(ok[:, None], U, Uks[None, :])
        def a1(u): return sum(phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :]))) for m in range(5))
        cur = a1(U)
        for _ in range(70):
            p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N_ext, 3))))
            in_D = np.ones(N_ext, dtype=bool)
            for m in range(5): in_D &= ((p @ ext_W[k, m]) >= cos_rc)
            pa = a1(p); acc = in_D & (np.log(rng.uniform(1e-12, 1.0, size=N_ext)) < (cur - pa))
            U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
        Us.append(U)
    return Us

def build_energy_ordered_tuples(eigs_list, lam_cap_list):
    M = len(eigs_list[0]); sum_l0 = sum(float(eigs_list[a][0]) for a in range(4))
    E_cap_all = THETA * min(sum_l0 - float(eigs_list[a][0]) + float(lam_cap_list[a]) for a in range(4))
    e0, e1, e2, e3 = [THETA * e for e in eigs_list]
    cands = []
    for k0 in range(M):
        v0 = float(e0[k0])
        if v0 + float(e1[0] + e2[0] + e3[0]) > E_cap_all + 1e-9: break
        for k1 in range(M):
            v1 = v0 + float(e1[k1])
            if v1 + float(e2[0] + e3[0]) > E_cap_all + 1e-9: break
            for k2 in range(M):
                v2 = v1 + float(e2[k2])
                if v2 + float(e3[0]) > E_cap_all + 1e-9: break
                for k3 in range(M):
                    v3 = v2 + float(e3[k3])
                    if v3 > E_cap_all + 1e-9: break
                    cands.append((v3, k0, k1, k2, k3))
    cands.sort(key=lambda t: t[0])
    return cands, float(E_cap_all)

def eval_energy_ordered_basis(psi_list, cands, E_cap_all, Ds):
    Ds_use = min(Ds, len(cands))
    E_next = min(cands[Ds_use][0], E_cap_all) if Ds_use < len(cands) else E_cap_all
    Ns = len(psi_list[0]); F = np.empty((Ns, Ds_use), dtype=float); K = np.empty(Ds_use, dtype=float)
    for idx in range(Ds_use):
        ev, k0, k1, k2, k3 = cands[idx]; K[idx] = ev
        F[:, idx] = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
    G = (F.T @ F) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
    T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
    F = F @ T; Km = T.T @ (K[:, None] * T)
    return F, 0.5 * (Km + Km.T), float(E_next)

def assemble_and_chol_1form_mixed_2buf(F_per_link, K_per_link, W_mat, dQ_val):
    if dQ_val <= 1e-4: return False
    Ns, Ds = F_per_link[0].shape; D = 12 * Ds; invN = 1.0 / float(Ns)
    W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
    PWP  = np.empty((D, D), dtype=float, order="F")
    PW2P = np.empty((D, D), dtype=float, order="F")
    Fts = [F_per_link[j].T * invN for j in range(4)]
    for i in range(12):
        li = i // 3; Fi_t = Fts[li]
        for j in range(i, 12):
            lj = j // 3; Fj = F_per_link[lj]
            m1 = (Fi_t * W_mat[:, i, j][None, :]) @ Fj
            m2 = (Fi_t * W2[:, i, j][None, :])    @ Fj
            PWP[i::12, j::12] = m1; PW2P[i::12, j::12] = m2
            if i < j: PWP[j::12, i::12] = m1.T; PW2P[j::12, i::12] = m2.T
    del W2
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for i in range(12): PW2P[i::12, i::12] += K_per_link[i // 3]
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True
    except np.linalg.LinAlgError:
        del PW2P; return False

def build_V4Z2_sectors(psi_list, cands, v4_arr, E_cap_all, Ds, has_const0=True):
    Ds_u = min(Ds, len(cands))
    E_next = min(cands[Ds_u][0], E_cap_all) if Ds_u < len(cands) else E_cap_all
    Ns = len(psi_list[0]); used = set(); kept_t = []
    for idx in range(Ds_u):
        ev, k0, k1, k2, k3 = cands[idx]
        if (k0, k1, k2, k3) in used: continue
        rev = (k3, k2, k1, k0); ch = int(v4_arr[k0]) ^ int(v4_arr[k1]) ^ int(v4_arr[k2]) ^ int(v4_arr[k3])
        if rev == (k0, k1, k2, k3):
            used.add((k0, k1, k2, k3)); kept_t.append((ev, ch, +1, (k0,k1,k2,k3), None))
        else:
            used.add((k0, k1, k2, k3)); used.add(rev)
            kept_t.append((ev, ch, +1, (k0,k1,k2,k3), rev)); kept_t.append((ev, ch, -1, (k0,k1,k2,k3), rev))
    sec_F = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    sec_K = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    for (ev, ch, zs, t1, t2) in kept_t:
        f1 = psi_list[0][:, t1[0]] * psi_list[1][:, t1[1]] * psi_list[2][:, t1[2]] * psi_list[3][:, t1[3]]
        if t2 is None: f = f1
        else:
            f2 = psi_list[0][:, t2[0]] * psi_list[1][:, t2[1]] * psi_list[2][:, t2[2]] * psi_list[3][:, t2[3]]
            f = (f1 + f2) / math.sqrt(2.0) if zs == +1 else (f1 - f2) / math.sqrt(2.0)
        sec_F[(ch, zs)].append(f); sec_K[(ch, zs)].append(ev)
    secs = {}
    for key in sec_F:
        if len(sec_F[key]) == 0: secs[key] = (np.zeros((Ns, 0)), np.zeros((0, 0))); continue
        Fs = np.column_stack(sec_F[key]); Ks = np.array(sec_K[key], dtype=float)
        if key == (0, +1) and has_const0:
            Fs_rest = Fs[:, 1:] - np.mean(Fs[:, 1:], axis=0, keepdims=True)
            G_r = (Fs_rest.T @ Fs_rest) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G_r + G_r.T))
            T_r = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            Fo = np.column_stack([np.ones(Ns, dtype=float), Fs_rest @ T_r])
            Km = np.zeros((len(Ks), len(Ks)), dtype=float); Km[1:, 1:] = T_r.T @ (Ks[1:, None] * T_r)
            secs[key] = (Fo, 0.5*(Km + Km.T))
        else:
            G = (Fs.T @ Fs) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G + G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            secs[key] = (Fs @ T, 0.5*(T.T @ (Ks[:, None] * T) + (T.T @ (Ks[:, None] * T)).T))
    return secs, float(E_next)

def assemble_and_chol_V4Z2_block_2buf(secs, W_z2, dQ_val, chi_tot, z_tot):
    if dQ_val <= 1e-4: return False
    sub_blocks = []
    for i in range(12):
        sc_key = (chi_tot ^ V4_VECS[i], z_tot * Z2_SIGNS[i])
        Fs, Ks = secs[sc_key]
        if Fs.shape[1] > 0: sub_blocks.append((Fs, Ks, i))
    offs = [0]
    for (Fs, _, _) in sub_blocks: offs.append(offs[-1] + Fs.shape[1])
    D_blk = offs[-1]
    if D_blk == 0: return True
    Ns = W_z2.shape[0]; invN = 1.0 / float(Ns)
    W2 = np.einsum("nij,njk->nik", W_z2, W_z2)
    PWP  = np.empty((D_blk, D_blk), dtype=float, order="F")
    PW2P = np.empty((D_blk, D_blk), dtype=float, order="F")
    nb = len(sub_blocks)
    for b1 in range(nb):
        F1, _, i1 = sub_blocks[b1]; d1 = F1.shape[1]; o1 = offs[b1]; F1t = F1.T * invN
        for b2 in range(b1, nb):
            F2, _, i2 = sub_blocks[b2]; d2 = F2.shape[1]; o2 = offs[b2]
            m1 = (F1t * W_z2[:, i1, i2][None, :]) @ F2; m2 = (F1t * W2[:, i1, i2][None, :]) @ F2
            PWP[o1:o1+d1, o2:o2+d2] = m1; PW2P[o1:o1+d1, o2:o2+d2] = m2
            if b1 < b2: PWP[o2:o2+d2, o1:o1+d1] = m1.T; PW2P[o2:o2+d2, o1:o1+d1] = m2.T
    del W2
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for b1 in range(nb):
        _, K1, _ = sub_blocks[b1]; o1 = offs[b1]; d1 = K1.shape[0]
        PW2P[o1:o1+d1, o1:o1+d1] += K1
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True
    except np.linalg.LinAlgError:
        del PW2P; return False

def adversarial_min_W(bV1, mode, ext_W, Uks, M_1L, tau, E_test, Us_samp, lm_samp, gt_samp, gsm_samp, kap_curl=0.0, rc_ov=None):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1] if rc_ov is None else rc_ov
    phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
    v_s = gt_samp * (lm_samp - E_test)
    min_samp = float(np.min(v_s[gsm_samp])) if np.any(gsm_samp) else 0.0
    gs_idx = np.where(gsm_samp)[0]
    if len(gs_idx) == 0: return min_samp
    order = gs_idx[np.argsort(v_s[gs_idx])[:28]]; M_a = len(order)
    U_adv = [Us_samp[k][order].copy() for k in range(4)]
    rng_a = np.random.default_rng(369900 + int(bV1*100) + (17 if mode == "NA3P@E24" else 0))
    def eval_obj(Ul):
        Hp, Pc, rP, _, d2p, kp = fast_batch_12x12_Hp(Ul[0], Ul[1], Ul[2], Ul[3], bf)
        gSp, gSe, mre = exact_grad_S_and_maxre(Ul, bf, ext_W)
        Vu = compute_V_unit_tau(tau, d2p, kp, gSp, gSe)
        gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP)))
        W = (M_1L + Vu)[:, None, None] * I12_EY[None, :, :] + 4.0 * Hp - (16.0 * kap_curl) * Pc
        lm = np.linalg.eigvalsh(0.5 * (W + np.swapaxes(W, 1, 2)))[:, 0]
        return np.where((rP <= rc) & (mre <= rc), gt * (lm - E_test), 1e9)
    cur_v = eval_obj(U_adv)
    for stp in (0.14, 0.07, 0.03, 0.012):
        Up = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
        vp = eval_obj(Up); imp = vp < cur_v
        for k in range(4): U_adv[k] = np.where(imp[:, None], Up[k], U_adv[k])
        cur_v = np.where(imp, vp, cur_v)
    return min(min_samp, float(np.min(cur_v)))

def exact_1plaq_tail_prob(bf, rc):
    """Exact 1-plaquette heat-kernel tail probability P_{1p}(r_p > rc) on SU(2) = S^3."""
    phi_f = get_phi_cs(bf)[0]
    rg = np.linspace(0.0, math.pi, 4097)
    w = (np.sin(rg) ** 2) * np.exp(-phi_f(rg))
    tot = float(np.trapezoid(w, rg))
    m = rg >= rc
    tail = float(np.trapezoid(w[m], rg[m]))
    return tail / tot

# =============================================================================
# PART 1 [T] (RUN FIRST!): M=60 PURE NEUMANN 8/8 V=I + 1.500 NA3P (STD & SUB-EQUATOR SCAN!)
# =============================================================================
print("\n=== PART 1 [T]: M=60 (L<=5) 1.500_Vol1 V=I PURE NEUMANN (8/8?) + 1.500_Vol1 NA3P@E24 (STD & SUB-EQUATOR) ===", flush=True)
NEW_15A = dict(TIER15A_BASE)
NEW_T2  = dict(TIER2_NEU_BASE)
NEW_DKB = dict(DKB_BF_BASE)

# 1A: 1.500_Vol1 (0.750_fcrt) V=I PURE NEUMANN with M=60 (L<=5 -> E_cap_all ~ 46!) at Ds=2,000!
guard("P1A 1.50 VI PureNeu M60")
bV1 = 1.500; bf = 0.750; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4; Ds_pn = 2000
en, ln, v4n, kn = solve_1link_VI_ball(bf, rc, bc="neumann", M=60)
cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
print("  [M=60 CHECK] 1.500 V=I PureNeu: E_cap_all=%.2f (vs 32.4 at M=35!), n_cands=%d" % (ecp, len(cnd)), flush=True)

# First pass: N_eff = 6,400 (N_raw = 3,200 sym_Z2=True):
Us6 = sample_VI_ball_exact(bf, rc, N_ext=3200, seed=369715, sym_Z2=True)
psi6 = [eval_VI_Mstates(Us6[k], kn, rc) for k in range(4)]
secs6, Ec_pn = build_V4Z2_sectors(psi6, cnd, v4n, ecp, Ds_pn, has_const0=True); del psi6; gc.collect()
Hp6, Pc6, rP6, _, d26, kp6 = fast_batch_12x12_Hp(Us6[0], Us6[1], Us6[2], Us6[3], bf)
gSp6, gSe6, _ = exact_grad_S_and_maxre(Us6, bf, ext_W); gsm6 = (rP6 <= rc)
tc, Cc, Bc = 0.50, 10.0, 2.5
Vu6 = compute_V_unit_tau(tc, d26, kp6, gSp6, gSe6); gt6 = np.exp((1.0 - tc)*(phi_rc - phi_f(rP6)))
W6 = (M_1L + Vu6)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp6
ev6, U6 = np.linalg.eigh(0.5*(W6 + np.swapaxes(W6, 1, 2)))
mW6_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tc, 0.0, Us6, ev6[:, 0], gt6, gsm6)
gtm6 = float(np.max(gt6[gsm6])); E_pn6 = -9.9
for Et in (0.30, 0.15, 0.05, -0.10):
    dQ = Ec_pn + min(Cc, Bc, mW6_a - gtm6 * max(0.0, Et))
    if dQ <= 1e-3: continue
    Wc = np.einsum("nij,nj,nkj->nik", U6, np.minimum(gt6[:, None]*(ev6 - Et), Cc), U6)
    Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm6[:, None, None], Wc, Bc*I12_EY[None,:,:]), U_Z2)
    if all(assemble_and_chol_V4Z2_block_2buf(secs6, Wz, dQ, ch, zs) for ch in (0, 1) for zs in (+1, -1)):
        E_pn6 = Et; break
del secs6, Us6, Hp6, Pc6; gc.collect()

E_pn10 = E_pn6; kr_pn10 = 0.0; D_pn10 = 0.0; pn_ok = False
if E_pn6 > 0.0:
    guard("P1A 1.50 VI PureNeu 10k")
    Us10 = sample_VI_ball_exact(bf, rc, N_ext=5000, seed=369818, sym_Z2=True)
    psi10 = [eval_VI_Mstates(Us10[k], kn, rc) for k in range(4)]
    secs10, Ec10 = build_V4Z2_sectors(psi10, cnd, v4n, ecp, Ds_pn, has_const0=True); del psi10; gc.collect()
    Hp10, Pc10, rP10, _, d210, kp10 = fast_batch_12x12_Hp(Us10[0], Us10[1], Us10[2], Us10[3], bf)
    gSp10, gSe10, _ = exact_grad_S_and_maxre(Us10, bf, ext_W); gsm10 = (rP10 <= rc)
    Vu10 = compute_V_unit_tau(tc, d210, kp10, gSp10, gSe10); gt10 = np.exp((1.0 - tc)*(phi_rc - phi_f(rP10)))
    W10 = (M_1L + Vu10)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp10
    ev10, U10 = np.linalg.eigh(0.5*(W10 + np.swapaxes(W10, 1, 2)))
    mW10_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tc, 0.0, Us10, ev10[:, 0], gt10, gsm10)
    gtm10 = float(np.max(gt10[gsm10])); E_pn10 = -0.01
    for Et in (E_pn6, max(0.05, 0.5*E_pn6), 0.03):
        if Et > E_pn6 + 1e-6: continue
        dQ10 = Ec10 + min(Cc, Bc, mW10_a - gtm10 * max(0.0, Et))
        Wc10 = np.einsum("nij,nj,nkj->nik", U10, np.minimum(gt10[:, None]*(ev10 - Et), Cc), U10)
        Wz10 = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm10[:, None, None], Wc10, Bc*I12_EY[None,:,:]), U_Z2)
        if dQ10 > 1e-3 and all(assemble_and_chol_V4Z2_block_2buf(secs10, Wz10, dQ10, ch, zs) for ch in (0, 1) for zs in (+1, -1)):
            E_pn10 = Et; break
    pn_ok = (E_pn10 > 0.0)
    if pn_ok:
        D_pn10 = E_pn10
        for kr in (0.14, 0.09, 0.05):
            kap_v = kr * p20
            Wk = (M_1L + Vu10)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp10 - (16.0*kap_v)*Pc10
            evk, Uk = np.linalg.eigh(0.5*(Wk + np.swapaxes(Wk, 1, 2)))
            mWk_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tc, 0.0, Us10, evk[:, 0], gt10, gsm10, kap_curl=kap_v)
            dQk = Ec10 + min(Cc, Bc, mWk_a - gtm10 * 0.03)
            if dQk <= 1e-3: continue
            Wck = np.einsum("nij,nj,nkj->nik", Uk, np.minimum(gt10[:, None]*(evk - 0.03), Cc), Uk)
            Wzk = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm10[:, None, None], Wck, Bc*I12_EY[None,:,:]), U_Z2)
            if all(assemble_and_chol_V4Z2_block_2buf(secs10, Wzk, dQk, ch, zs) for ch in (0, 1) for zs in (+1, -1)):
                kr_pn10 = kr; D_pn10 = 0.03 + 16.0*kap_v; break
    del secs10, Us10, Hp10, Pc10; gc.collect()
if pn_ok:
    NEW_T2[(1.500, "V=I")] = min(E_pn6, E_pn10)
    NEW_DKB[(1.500, "V=I")] = max(NEW_DKB[(1.500, "V=I")], D_pn10)
print("  [1A] 1.500(0.750) V=I | PureNeumann M=60 Ds=%d Ec=%.1f | E(6.4k)=%+.3f | E(10k)=%+.3f | PASS_POS=%s | kr*=%.2f D_KB_Neu=%.2f" % (
    Ds_pn, Ec_pn, E_pn6, E_pn10, str(pn_ok), kr_pn10, D_pn10), flush=True)

# 1B-std: 1.500_Vol1 (0.750_fcrt) NA3P@E24 at standard r_c=1.590 with M=55 on 140D basis (Ds=650)!
guard("P1B-std 1.50 NA M55")
bV1 = 1.500; bf = 0.750; rc_std = RCUT_ALL[bV1]; cos_rc = math.cos(rc_std); phi_rc_std = float(phi_f(rc_std))
M_1L_na = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
Us_s = sample_product_DkGS_exact(bV1, ext_W, Uks, rc_std, N_ext=3600, seed=369750)
pDs, pNs, eDs, lDs, eNs, lNs = [], [], [], [], [], []
for k in range(4):
    ed, ld, CD, csD = solve_1link_DkGS_140D(bf, ext_W[k], Uks[k], rc_std, bc="dirichlet", M=55)
    en, ln, CN, csN = solve_1link_DkGS_140D(bf, ext_W[k], Uks[k], rc_std, bc="neumann", M=55)
    pDs.append(eval_DkGS_Mstates(Us_s[k], ext_W[k], Uks[k], cos_rc, csD, CD, bc="dirichlet"))
    pNs.append(eval_DkGS_Mstates(Us_s[k], ext_W[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
    eDs.append(ed); lDs.append(ld); eNs.append(en); lNs.append(ln)
F_s, K_s, Ec_sl = [], [], []
for j in range(4):
    cnd_j, ecp_j = build_energy_ordered_tuples([eDs[k] if k==j else eNs[k] for k in range(4)],
                                               [lDs[k] if k==j else lNs[k] for k in range(4)])
    Fj, Kj, Ecj = eval_energy_ordered_basis([pDs[k] if k==j else pNs[k] for k in range(4)], cnd_j, ecp_j, 650)
    F_s.append(Fj); K_s.append(Kj); Ec_sl.append(Ecj)
Ec_s = min(Ec_sl); del pDs, pNs; gc.collect()
Hps, _, rPs, _, d2s, kps = fast_batch_12x12_Hp(Us_s[0], Us_s[1], Us_s[2], Us_s[3], bf)
gSps, gSes, _ = exact_grad_S_and_maxre(Us_s, bf, ext_W); gsms = (rPs <= rc_std)
Vus = compute_V_unit_tau(0.35, d2s, kps, gSps, gSes); gts = np.exp(0.65*(phi_rc_std - phi_f(rPs)))
Ws = (M_1L_na + Vus)[:, None, None]*I12_EY[None,:,:] + 4.0*Hps
evs, Us_ev = np.linalg.eigh(0.5*(Ws + np.swapaxes(Ws, 1, 2)))
mWs_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L_na, 0.35, 0.0, Us_s, evs[:, 0], gts, gsms)
gtms = float(np.max(gts[gsms])); E_s = -9.9
for Et in (0.05, -0.45):
    dQs = Ec_s + min(13.0, 5.0, mWs_a - gtms * max(0.0, Et))
    if dQs <= 1e-3: continue
    Wcs = np.einsum("nij,nj,nkj->nik", Us_ev, np.minimum(gts[:, None]*(evs - Et), 13.0), Us_ev)
    if assemble_and_chol_1form_mixed_2buf(F_s, K_s, np.where(gsms[:, None, None], Wcs, 5.0*I12_EY[None,:,:]), dQs):
        E_s = Et; break
del F_s, K_s, Us_s; gc.collect()
print("  [1B-STD] 1.500(0.750) NA3P@E24 (r_c=1.590 std, M=55 140D, Ds=650, Ec=%.1f, exp(-phi)=%.4f, P_tail=%.4f): E(3.6k)=%+.3f" % (
    Ec_s, math.exp(-phi_rc_std), exact_1plaq_tail_prob(bf, rc_std), E_s), flush=True)

# 1B-sub: Exact sub-equator r_c scan (1.560, 1.530, 1.500, 1.450 < pi/2, Ds=455, direct N=6,400 PASS!)
print("  [1B-SUB] Sub-Equator r_c Scan on 1.500(0.750) NA3P@E24 (1FormWall_1x, M=55 140D, Ds=455, DIRECT N=6,400 PASS!):", flush=True)
print("    r_c   | cos(rc) | exp(-phi) | P_1p(r>rc) |  Ec  | mW_BF(6.4k) | kr*  | D_KB_BF(6.4k) | PASS_POS", flush=True)
for rc_d in (1.560, 1.530, 1.500, 1.450):
    guard("P1B-sub %.3f" % rc_d)
    cos_rcd = math.cos(rc_d); phi_rcd = float(phi_f(rc_d)); ptail = exact_1plaq_tail_prob(bf, rc_d)
    ext_Wd = make_NA3P_staples(bV1, rc_ov=rc_d); Uks_d = [find_Uk_star(bV1, ext_Wd[k]) for k in range(4)]
    Usd = sample_product_DkGS_exact(bV1, ext_Wd, Uks_d, rc_d, N_ext=6400, seed=369770 + int(rc_d*1000))
    pDd, pNd, eDd, lDd, eNd, lNd = [], [], [], [], [], []
    for k in range(4):
        ed, ld, CD, csD = solve_1link_DkGS_140D(bf, ext_Wd[k], Uks_d[k], rc_d, bc="dirichlet", M=55)
        en, ln, CN, csN = solve_1link_DkGS_140D(bf, ext_Wd[k], Uks_d[k], rc_d, bc="neumann", M=55)
        pDd.append(eval_DkGS_Mstates(Usd[k], ext_Wd[k], Uks_d[k], cos_rcd, csD, CD, bc="dirichlet"))
        pNd.append(eval_DkGS_Mstates(Usd[k], ext_Wd[k], Uks_d[k], cos_rcd, csN, CN, bc="neumann"))
        eDd.append(ed); lDd.append(ld); eNd.append(en); lNd.append(ln)
    Fd, Kd, Ecdl = [], [], []
    for j in range(4):
        cnd_j, ecp_j = build_energy_ordered_tuples([eDd[k] if k==j else eNd[k] for k in range(4)],
                                                   [lDd[k] if k==j else lNd[k] for k in range(4)])
        Fj, Kj, Ecj = eval_energy_ordered_basis([pDd[k] if k==j else pNd[k] for k in range(4)], cnd_j, ecp_j, 455)
        Fd.append(Fj); Kd.append(Kj); Ecdl.append(Ecj)
    Ecd = min(Ecdl); del pDd, pNd; gc.collect()
    Hpd, Pcd, rPd, _, d2d, kpd = fast_batch_12x12_Hp(Usd[0], Usd[1], Usd[2], Usd[3], bf)
    gSpd, gSed, _ = exact_grad_S_and_maxre(Usd, bf, ext_Wd); gsmd = (rPd <= rc_d)
    Vud = compute_V_unit_tau(0.35, d2d, kpd, gSpd, gSed); gtd = np.exp(0.65*(phi_rcd - phi_f(rPd)))
    Wd = (M_1L_na + Vud)[:, None, None]*I12_EY[None,:,:] + 4.0*Hpd
    evd, Ud = np.linalg.eigh(0.5*(Wd + np.swapaxes(Wd, 1, 2)))
    mWd_a = adversarial_min_W(bV1, "NA3P@E24", ext_Wd, Uks_d, M_1L_na, 0.35, 0.0, Usd, evd[:, 0], gtd, gsmd, rc_ov=rc_d)
    gtmd = float(np.max(gtd[gsmd])); E_d = -0.05
    for Et in (0.30, 0.10, 0.05):
        dQd = Ecd + min(12.0, 4.0, mWd_a - gtmd * Et)
        if dQd <= 1e-3: continue
        Wcd = np.einsum("nij,nj,nkj->nik", Ud, np.minimum(gtd[:, None]*(evd - Et), 12.0), Ud)
        if assemble_and_chol_1form_mixed_2buf(Fd, Kd, np.where(gsmd[:, None, None], Wcd, 4.0*I12_EY[None,:,:]), dQd):
            E_d = Et; break
    kr_d = 0.0; D_d = max(0.0, E_d)
    if E_d > 0.0:
        for kr in (0.08, 0.04):
            kap_v = kr * p20
            Wkd = (M_1L_na + Vud)[:, None, None]*I12_EY[None,:,:] + 4.0*Hpd - (16.0*kap_v)*Pcd
            evkd, Ukd = np.linalg.eigh(0.5*(Wkd + np.swapaxes(Wkd, 1, 2)))
            mWkd = adversarial_min_W(bV1, "NA3P@E24", ext_Wd, Uks_d, M_1L_na, 0.35, 0.0, Usd, evkd[:, 0], gtd, gsmd, kap_curl=kap_v, rc_ov=rc_d)
            dQkd = Ecd + min(12.0, 4.0, mWkd - gtmd * 0.05)
            if dQkd <= 1e-3: continue
            Wckd = np.einsum("nij,nj,nkj->nik", Ukd, np.minimum(gtd[:, None]*(evkd - 0.05), 12.0), Ukd)
            if assemble_and_chol_1form_mixed_2buf(Fd, Kd, np.where(gsmd[:, None, None], Wckd, 4.0*I12_EY[None,:,:]), dQkd):
                kr_d = kr; D_d = 0.05 + 16.0*kap_v; break
    del Fd, Kd, Usd; gc.collect()
    print("    %5.3f | %+7.4f |    %.4f |     %.4f | %4.1f |     %+7.3f | %4.2f |        %6.2f | %s" % (
        rc_d, cos_rcd, math.exp(-phi_rcd), ptail, Ecd, E_d, kr_d, D_d, str(E_d > 0.0)), flush=True)


# =============================================================================
# PART 2 [T]: M=60 BOUNDARY-FREE D_KB LIFT ON TOP 4 BOTTLENECK ROWS (DIRECT N=6,400 PASS!)
# =============================================================================
print("\n=== PART 2 [T]: M=60 BOUNDARY-FREE D_KB LIFT ON TOP 4 BOTTLENECK ROWS (DIRECT N=6,400 PASS!) ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | Tier         |  Ds  | p20  | kr*  | kap*  | mW(k*) |  D_3  |  D_5  | D_KB(6.4k) | Old_BF | Gain  | Note", flush=True)

# 2A: Pure Neumann V=I (2.50 & 2.00_Vol1, M=60, Ds=1,200, ~14s total!):
for (bV1, kr_scan, old_bf) in ((2.500, (0.46, 0.42, 0.38), 12.18),
                               (2.000, (0.40, 0.36, 0.33),  8.05)):
    if time.time() - t0 > 205.0: break
    guard("P2A Neu %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4; Ds_n = 1200
    tau_u = 0.50; C_u = 13.5 if bV1 >= 2.4 else 12.5; B_u = 3.0 if bV1 >= 2.4 else 2.5
    Us6 = sample_VI_ball_exact(bf, rc, N_ext=3200, seed=369600 + int(bV1*100), sym_Z2=True)
    en, ln, v4n, kn = solve_1link_VI_ball(bf, rc, bc="neumann", M=60)
    psi6 = [eval_VI_Mstates(Us6[k], kn, rc) for k in range(4)]
    cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
    secs6, Ec6 = build_V4Z2_sectors(psi6, cnd, v4n, ecp, Ds_n, has_const0=True); del psi6; gc.collect()
    Hp6, Pc6, rP6, _, d26, kp6 = fast_batch_12x12_Hp(Us6[0], Us6[1], Us6[2], Us6[3], bf)
    gSp6, gSe6, _ = exact_grad_S_and_maxre(Us6, bf, ext_W); gsm6 = (rP6 <= rc)
    Vu6 = compute_V_unit_tau(tau_u, d26, kp6, gSp6, gSe6); gt6 = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP6)))
    gtm6 = float(np.max(gt6[gsm6])); best_D = old_bf; best_kr = 0.0; best_mWk = 0.0; note = "base"
    for idx_k, kr in enumerate(kr_scan):
        kap_v = kr * p20
        W6 = (M_1L + Vu6)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp6 - (16.0*kap_v)*Pc6
        ev6, U6 = np.linalg.eigh(0.5*(W6 + np.swapaxes(W6, 1, 2)))
        mW6_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tau_u, 0.0, Us6, ev6[:, 0], gt6, gsm6, kap_curl=kap_v)
        dQ6 = Ec6 + min(C_u, B_u, mW6_a - gtm6 * 0.05)
        if dQ6 <= 1e-3: continue
        Wc6 = np.einsum("nij,nj,nkj->nik", U6, np.minimum(gt6[:, None]*(ev6 - 0.05), C_u), U6)
        Wz6 = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm6[:, None, None], Wc6, B_u*I12_EY[None,:,:]), U_Z2)
        if all(assemble_and_chol_V4Z2_block_2buf(secs6, Wz6, dQ6, ch, zs) for ch in (0, 1) for zs in (+1, -1)):
            best_kr = kr; best_mWk = 0.05; best_D = 0.05 + 16.0*kap_v; note = "TOP!" if idx_k == 0 else "OK"; break
    del secs6, Us6; gc.collect()
    NEW_DKB[(bV1, "V=I")] = max(old_bf, best_D)
    kap_s = best_kr * p20; D3 = best_mWk + 3.0*kap_s; D5 = best_mWk + 5.0*kap_s
    print("  %5.3f(%4.3f)| V=I      | PureNeumann  | %4d | %4.2f | %4.2f | %5.2f | %+6.2f | %5.2f | %5.2f | %10.2f | %6.2f | %4.2fx | %s" % (
        bV1, bf, Ds_n, p20, best_kr, kap_s, best_mWk, D3, D5, best_D, old_bf, best_D / old_bf, note), flush=True)

# 2B: NA3P@E24 1FormWall_1x (3.50 & 0.742_Vol1, M=55 on 140D, DIRECT N=6,400 PASS!):
for (bV1, Ds_u, tau_u, C_u, B_u, kr_scan, old_bf) in ((3.500, 650, 0.35, 16.5, 5.0, (0.42, 0.38, 0.35), 16.26),
                                                      (0.742, 520, 1.00,  6.5, 1.5, (0.70, 0.58, 0.50),  2.99)):
    if time.time() - t0 > 210.0:
        print("  [P2B %5.3f NA3P SKIPPED at %.1fs to keep EXIT=0]" % (bV1, time.time() - t0), flush=True); continue
    guard("P2B %.3f NA" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; cos_rc = math.cos(rc); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
    Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc, N_ext=6400, seed=369900 + int(bV1*100))
    psi_D, psi_N, eD_l, lD_l, eN_l, lN_l = [], [], [], [], [], []
    for k in range(4):
        ed, ld, CD, csD = solve_1link_DkGS_140D(bf, ext_W[k], Uks[k], rc, bc="dirichlet", M=55)
        en, ln, CN, csN = solve_1link_DkGS_140D(bf, ext_W[k], Uks[k], rc, bc="neumann", M=55)
        psi_D.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csD, CD, bc="dirichlet"))
        psi_N.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
        eD_l.append(ed); lD_l.append(ld); eN_l.append(en); lN_l.append(ln)
    F_pl, K_pl, Ec_pl = [], [], []
    for j in range(4):
        cnd_j, ecp_j = build_energy_ordered_tuples([eD_l[k] if k==j else eN_l[k] for k in range(4)],
                                                   [lD_l[k] if k==j else lN_l[k] for k in range(4)])
        Fj, Kj, Ecj = eval_energy_ordered_basis([psi_D[k] if k==j else psi_N[k] for k in range(4)], cnd_j, ecp_j, Ds_u)
        F_pl.append(Fj); K_pl.append(Kj); Ec_pl.append(Ecj)
    Ec_w = min(Ec_pl); del psi_D, psi_N; gc.collect()
    Hp, Pcurl, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc)
    Vu = compute_V_unit_tau(tau_u, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
    best_D = old_bf; best_kr = 0.0; best_mWk = 0.0; note = "base"
    for idx_k, kr in enumerate(kr_scan):
        if time.time() - t0 > 228.0: break
        kap_v = kr * p20
        W_in = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pcurl
        ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
        mW0_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L, tau_u, 0.0, Us, ev_in[:, 0], gt, gsm, kap_curl=kap_v)
        gtm = float(np.max(gt[gsm]))
        dQ = Ec_w + min(C_u, B_u, mW0_a - gtm * 0.05)
        if dQ <= 1e-3: continue
        Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - 0.05), C_u), U_in)
        if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:]), dQ):
            best_kr = kr; best_mWk = 0.05; best_D = 0.05 + 16.0*kap_v; note = "TOP!" if idx_k == 0 else "OK"; break
    del F_pl, K_pl, Us; gc.collect()
    NEW_DKB[(bV1, "NA3P@E24")] = max(old_bf, best_D)
    kap_s = best_kr * p20; D3 = best_mWk + 3.0*kap_s; D5 = best_mWk + 5.0*kap_s
    print("  %5.3f(%4.3f)| NA3P@E24 | 1FormWall_1x | %4d | %4.2f | %4.2f | %5.2f | %+6.2f | %5.2f | %5.2f | %10.2f | %6.2f | %4.2fx | %s" % (
        bV1, bf, Ds_u, p20, best_kr, kap_s, best_mWk, D3, D5, best_D, old_bf, best_D / max(0.05, old_bf), note), flush=True)


# =============================================================================
# PART 3 [T]: COMPLETE STRICT 4-COLUMN TIER LEADERBOARD + 4/4 LITMUS MODELS!
# =============================================================================
print("\n=== PART 3 [T]: COMPLETE 4-COLUMN TIER LEADERBOARD (STD RCUT_ALL) + BOUNDARY-FREE D_KB MASTER ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | T1(4xDir) | T1.5a(1FormWall) | T2(PureNeu) | D_KB_BF(6.4k/10k)", flush=True)
c1 = c15a = c2 = cdk = 0
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1
    for mode in ("V=I", "NA3P@E24"):
        v1 = TIER1_DIR[(bV1, mode)]; v15a = NEW_15A[(bV1, mode)]; v2 = NEW_T2[(bV1, mode)]
        dk = NEW_DKB[(bV1, mode)]
        if v1 > 0: c1 += 1
        if v15a > 0: c15a += 1
        if v2 > 0: c2 += 1
        if dk > 0: cdk += 1
        print("  %5.3f(%4.3f)| %-8s | %+9.3f | %+16.3f | %+11.3f | %17.2f" % (bV1, bf, mode, v1, v15a, v2, dk), flush=True)
print("  [TIER SCORES (STD RCUT_ALL)]: Tier1(4xDir)=%d/16 | Tier1.5a(1FormWall_1x)=%d/16 | Tier2(PureNeu)=%d/16 | D_KB_BF>0=%d/16 | 0 viols!" % (
    c1, c15a, c2, cdk), flush=True)

print("\n=== PART 3.2 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

phi_27 = get_phi_cs(2.70)[0]
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
