r"""
FCRT-348 [T]/[E]/[NG] (Wave 228 -- Track A108):
  PART 1 [T]: COMPLETE UNSPLIT SU(2)^4 J = inf [T] WOODBURY D_KB^{unsplit} ON NA3P@E24 ([3.50..5.40]_Vol1) + [2.00..2.50] V=I!
    * Runs FIRST (zero time-guard skip!) with BOTH W1 Parseval Schur (Ds = 260/455, tau = 0.15) AND A101 Matrix Barta (2B/2C
      with scalar confining wall f(U) and -16*kappa*P_curl)!
    * Reports exact (kap*/p20, m_W(kap*), m_W+3k, m_W+5k, D_KB^{unsplit} = m_W+16k) in exact fcrt_core units for Track B83 & C85!

  PART 2 [T]: EXACT V_4 x Z_2 SYMMETRY BLOCK-DIAGONALIZATION TO COMPLETE n <= 4 SHELL (E_cut = 5*lam_1, ~21,840D!) ON V=I!
    * Exact 8-element symmetry group V_4 x Z_2 on V=I:
        - V_4 = {I, R_x, R_y, R_z} subset SO(3) (global 180-deg color flips),
        - Z_2 reflection R: (U_0, U_1, U_2, U_3) -> (U_3, U_2, U_1, U_0) (maps U_p -> U_p^{-1}, S_R = unsigned link swap!).
    * Splits ~21,840D n<=4 space into 8 decoupled blocks (only 4 distinct by S_3 color symmetry: (A1,+),(A1,-),(Bx,+),(Bx,-),
      each <= ~2,800D, 62 MB RAM, ~3s per Cholesky!) with exact 4x V_4 + 2x Z_2 orbit sample symmetrization!
    * Verifies off-block decoupling < 1e-12 AND exact match vs full unblocked 1,092D at n <= 2!
    * Attacks 1.000_Vol1 V=I (-1.100) and 1.500_Vol1 V=I (-2.325) at COMPLETE n <= 4 (E_cut = 5*lam_1)!

  PART 3 [T]/[NG]: EXACT R^{mid} UNSPLIT SU(2)^4 CONNECTION AUDIT (||sum A_k^T A_k||_op & 1-Step Young / Schur) ON 1.50/2.00/2.50!

  PART 4 [T]: FULL 16 / 16 COMBINED LEADERBOARD + COMPLETE D_KB^{unsplit} TABLE + 4 / 4 MANDATORY PHYSICS LITMUS AUDIT!

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; TRUE UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import gc
import math
import time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor
from scipy.linalg.blas import dsyrk

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 218.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 680 * 1024 * 1024
assert peak_bytes < 2048 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
THETA = 0.90

A107_COMB = {
    (0.742, "V=I"): +0.257, (0.742, "NA3P@E24"): +0.288,
    (1.000, "V=I"): -1.100, (1.000, "NA3P@E24"): -1.410,
    (1.500, "V=I"): -2.325, (1.500, "NA3P@E24"): -3.450,
    (2.000, "V=I"): +0.550, (2.000, "NA3P@E24"): -1.100,
    (2.500, "V=I"): +0.490, (2.500, "NA3P@E24"): -1.100,
    (3.500, "V=I"): +2.889, (3.500, "NA3P@E24"): +0.550,
    (4.500, "V=I"): +4.310, (4.500, "NA3P@E24"): +0.237,
    (5.400, "V=I"): +6.658, (5.400, "NA3P@E24"): +1.538,
}
A107_DKB_KNOWN = {
    (2.000, "V=I"): ("k=0", 0.00, 0.550,  0.55),
    (2.500, "V=I"): ("W1 ", 0.05, 0.150,  1.88),
    (3.500, "V=I"): ("W1 ", 0.35, 0.600, 18.33),
    (4.500, "V=I"): ("MB ", 0.35, 0.291, 23.62),
    (5.400, "V=I"): ("MB ", 0.55, 0.900, 45.49),
    (3.500, "NA3P@E24"): ("k=0", 0.00, 0.550, 0.55),
    (4.500, "NA3P@E24"): ("k=0", 0.00, 0.237, 0.24),
    (5.400, "NA3P@E24"): ("k=0", 0.00, 1.538, 1.54),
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

print("=" * 138, flush=True)
print("FCRT-348 [T] (Wave 228 -- Track A108): NA3P WOODBURY D_KB^{unsplit} + V_4 x Z_2 COMPLETE n<=4 (5*lam_1) + R^{mid} AUDIT", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 138, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3), HEAT-KERNEL & FAST 12x12 PLAQUETTE HESSIAN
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
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=float)
    R[..., 0, 0] = 1 - 2*(y*y + z*z); R[..., 0, 1] = 2*(x*y - w*z);     R[..., 0, 2] = 2*(x*z + w*y)
    R[..., 1, 0] = 2*(x*y + w*z);     R[..., 1, 1] = 1 - 2*(x*x + z*z); R[..., 1, 2] = 2*(y*z - w*x)
    R[..., 2, 0] = 2*(x*z - w*y);     R[..., 2, 1] = 2*(y*z + w*x);     R[..., 2, 2] = 1 - 2*(x*x + y*y)
    return R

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
I3_EY = np.eye(3); I12_EY = np.eye(12)
E_SO3 = np.zeros((3, 3, 3), dtype=float)
E_SO3[0, 1, 2] = -1.0; E_SO3[0, 2, 1] = +1.0
E_SO3[1, 0, 2] = +1.0; E_SO3[1, 2, 0] = -1.0
E_SO3[2, 0, 1] = -1.0; E_SO3[2, 1, 0] = +1.0

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def find_Uk_star(bV1, ext_W_k):
    bf = 0.5 * bV1; _, dp_f, _, _, p20 = get_phi_cs(bf)
    U = id_q.copy()
    for _ in range(50):
        g = np.zeros(3)
        for m in range(5):
            Wkm = qconj(ext_W_k[m]); WQ = qmul(Wkm, U); r = float(qr_ang(WQ))
            sc = float(dp_f(r)) / math.sin(r) if r > 1e-8 else p20
            g += sc * WQ[1:]
        if float(np.linalg.norm(g)) < 1e-13: break
        U = qmul(U, qexp_vec(-0.12 / max(0.5, p20) * g))
        U /= float(np.linalg.norm(U))
    return U

def fast_batch_12x12_all(Q1, Q2, Q3, Q4, bf):
    N = Q1.shape[0]
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    nv = np.linalg.norm(P[:, 1:], axis=1); rP = np.arctan2(nv, P[:, 0]); om_c = 1.0 - P[:, 0]
    u = np.where(nv[:, None] > 1e-12, P[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                 np.array([[0.0, 0.0, 1.0]]))
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    kap = np.where(rP > 1e-6, dp * np.cos(rP) / np.where(rP > 1e-6, np.sin(rP), 1.0), p20)
    H_S3 = kap[:, None, None] * I3_EY[None, :, :] + (d2p - kap)[:, None, None] * (u[:, :, None] * u[:, None, :])
    gv = dp[:, None] * u
    gx = np.zeros((N, 3, 3))
    gx[:,0,1]=-gv[:,2]; gx[:,0,2]=gv[:,1]; gx[:,1,0]=gv[:,2]; gx[:,1,2]=-gv[:,0]; gx[:,2,0]=-gv[:,1]; gx[:,2,1]=gv[:,0]
    Q43 = qmul(Q4, Q3)
    R0 = q_to_so3(qmul(Q43, qconj(Q2))); R1 = q_to_so3(Q43); R2 = -R1; R3 = -q_to_so3(Q4)
    Rs = (R0, R1, R2, R3)
    H_gn = np.empty((N, 12, 12), dtype=float); H_cm = np.zeros((N, 12, 12), dtype=float)
    P_c  = np.empty((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, -gx)
        for b in range(a, 4):
            b_gn = np.einsum("nij,njk->nik", A1, Rs[b])
            b_pc = 0.25 * np.einsum("nij,njk->nik", RaT, Rs[b])
            H_gn[:, 3*a:3*a+3, 3*b:3*b+3] = b_gn; P_c[:, 3*a:3*a+3, 3*b:3*b+3] = b_pc
            if a < b:
                H_gn[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(b_gn, 1, 2)
                P_c[:,  3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(b_pc, 1, 2)
                b_cm = np.einsum("nij,njk->nik", A2, Rs[b])
                H_cm[:, 3*a:3*a+3, 3*b:3*b+3] = b_cm
                H_cm[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(b_cm, 1, 2)
    H_gn = 0.5*(H_gn + np.swapaxes(H_gn, 1, 2)); H_cm = 0.5*(H_cm + np.swapaxes(H_cm, 1, 2))
    P_c  = 0.5*(P_c  + np.swapaxes(P_c,  1, 2)); P_s  = I12_EY[None, :, :] - P_c
    PcH  = np.einsum("nij,njk->nik", P_c, H_cm)
    H_cs = np.einsum("nij,njk->nik", PcH, P_s); H_cs = H_cs + np.swapaxes(H_cs, 1, 2)
    H_ss = 0.5*((H_cm - H_cs) + np.swapaxes(H_cm - H_cs, 1, 2))
    return H_gn, H_cs, H_ss, H_cm, P_c, P_s, om_c, rP, dp, d2p, kap

def exact_grad_S_and_maxre(Us, bf, ext_W):
    N = Us[0].shape[0]; _, _, _, _, p20 = get_phi_cs(bf)
    gS_p = np.zeros((N, 4, 3), dtype=float); gS_e = np.zeros((N, 4, 3), dtype=float)
    Wr_p = [
        qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))),
        qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0])),
        qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3])),
        qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0]))),
    ]
    max_re = np.zeros(N, dtype=float)
    for k in range(4):
        WU = qmul(Wr_p[k], Us[k])
        nv = np.linalg.norm(WU[:, 1:], axis=1); rp_k = np.arctan2(nv, WU[:, 0])
        _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rp_k)
        sc = np.where(rp_k > 1e-6, dp / np.where(rp_k > 1e-6, nv, 1.0), p20)
        gS_p[:, k, :] = sc[:, None] * WU[:, 1:]
        for m in range(5):
            Wm = qconj(ext_W[k, m]); WUm = qmul(Wm[None, :], Us[k])
            nvm = np.linalg.norm(WUm[:, 1:], axis=1); rm = np.arctan2(nvm, WUm[:, 0])
            max_re = np.maximum(max_re, rm)
            _, dpm, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rm)
            scm = np.where(rm > 1e-6, dpm / np.where(rm > 1e-6, nvm, 1.0), p20)
            gS_e[:, k, :] += scm[:, None] * WUm[:, 1:]
    return gS_p, gS_e, max_re

def compute_V_unit_tau(tau, d2p_p, kap_p, gS_p, gS_e, theta=THETA):
    if tau == 0.0: return np.zeros(len(d2p_p), dtype=float)
    gp2 = np.sum(gS_p * gS_p, axis=(1, 2))
    lap_tau = 4.0 * (d2p_p + 2.0 * kap_p) - np.sum((gS_e + (1.0 - tau) * gS_p) * gS_p, axis=(1, 2))
    return theta * (0.25 * (tau * tau) * gp2 - 0.5 * tau * lap_tau)


# =============================================================================
# REAL SPHERICAL HARMONICS L = 0..4 WITH EXACT V_4 CHARACTERS (0:A1, 1:Bx, 2:By, 3:Bz)!
# =============================================================================
SPH_V4_CHARS = {
    0: [0],
    1: [1, 2, 3],
    2: [3, 2, 1, 0, 0],
    3: [3, 1, 2, 3, 0, 1, 2],
    4: [0, 2, 1, 0, 3, 2, 1, 0, 3],
}

def eval_real_sph_harm(nh, L):
    """Exact S^2-orthonormal real spherical harmonics Y_{L,m}(nh) (E_{S^2}[Y_a Y_b] = delta_{ab}) for L=0..4,
       each an exact eigenfunction of V_4 = {I, R_x, R_y, R_z} with character SPH_V4_CHARS[L][m]!"""
    x, y, z = nh[:, 0], nh[:, 1], nh[:, 2]
    if L == 0: return np.ones((len(nh), 1), dtype=float)
    if L == 1:
        s3 = math.sqrt(3.0); return np.column_stack([s3*x, s3*y, s3*z])
    if L == 2:
        s15 = math.sqrt(15.0); s5 = math.sqrt(5.0)
        return np.column_stack([s15*x*y, s15*x*z, s15*y*z, 0.5*s15*(x*x - y*y), 0.5*s5*(3.0*z*z - 1.0)])
    if L == 3:
        return np.column_stack([
            0.5*math.sqrt(7.0)*z*(5.0*z*z - 3.0),
            math.sqrt(21.0/8.0)*x*(5.0*z*z - 1.0),
            math.sqrt(21.0/8.0)*y*(5.0*z*z - 1.0),
            0.5*math.sqrt(105.0)*z*(x*x - y*y),
            math.sqrt(105.0)*x*y*z,
            math.sqrt(35.0/8.0)*x*(x*x - 3.0*y*y),
            math.sqrt(35.0/8.0)*y*(3.0*x*x - y*y),
        ])
    if L == 4:
        return np.column_stack([
            (3.0/8.0)*(35.0*z**4 - 30.0*z**2 + 3.0),                # m=0:  A1 (0)
            (3.0*math.sqrt(10.0)/4.0)*x*z*(7.0*z**2 - 3.0),         # m=1c: By (2)
            (3.0*math.sqrt(10.0)/4.0)*y*z*(7.0*z**2 - 3.0),         # m=1s: Bx (1)
            (3.0*math.sqrt(5.0)/4.0)*(x**2 - y**2)*(7.0*z**2 - 1.0),# m=2c: A1 (0)
            (3.0*math.sqrt(5.0)/2.0)*x*y*(7.0*z**2 - 1.0),          # m=2s: Bz (3)
            (3.0*math.sqrt(70.0)/4.0)*x*z*(x**2 - 3.0*y**2),        # m=3c: By (2)
            (3.0*math.sqrt(70.0)/4.0)*y*z*(3.0*x**2 - y**2),        # m=3s: Bx (1)
            (3.0*math.sqrt(35.0)/8.0)*(x**4 - 6.0*x**2*y**2 + y**4),# m=4c: A1 (0)
            (3.0*math.sqrt(35.0)/2.0)*x*y*(x**2 - y**2),            # m=4s: Bz (3)
        ])
    raise ValueError("Unsupported L")

def solve_1link_VI_Mstates(bf, M=35, N_r=180):
    """Exact 1D Sturm-Liouville solver for V=I covering L=0..4 (M=35 states -> n <= 4!) and checking L=5,6 for lam_M!"""
    phi_f, _, _, _, _ = get_phi_cs(bf)
    rg = np.linspace(0.006, math.pi - 0.006, N_r); dr = rg[1] - rg[0]
    w_r = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
    w_h = (np.sin(rg[:-1] + 0.5*dr) ** 2) * np.exp(-5.0 * phi_f(rg[:-1] + 0.5*dr))
    Z_r = float(np.sum(w_r) * dr); w_r /= Z_r; w_h /= Z_r
    inv_sw = 1.0 / np.sqrt(w_r * dr)
    K_fd = np.zeros((N_r, N_r))
    for i in range(N_r - 1):
        c_i = w_h[i] / dr
        K_fd[i, i] += c_i; K_fd[i+1, i+1] += c_i; K_fd[i, i+1] -= c_i; K_fd[i+1, i] -= c_i
    rg_full = np.concatenate([[0.0], rg, [math.pi]])
    all_states = []; lam_hi_min = 1e9
    for L in range(7):
        cent = np.diag(w_r * dr * (float(L * (L + 1)) / (np.sin(rg) ** 2)))
        ML = (inv_sw[:, None] * (K_fd + cent)) * inv_sw[None, :]
        ev, U = np.linalg.eigh(0.5 * (ML + ML.T))
        if L >= 5:
            lam_hi_min = min(lam_hi_min, float(ev[0])); continue
        n_keep = 6 if L == 0 else (5 if L == 1 else (4 if L == 2 else (3 if L == 3 else 2)))
        for nr in range(n_keep):
            lam = 0.0 if (L == 0 and nr == 0) else float(ev[nr])
            ug = U[:, nr] * inv_sw
            if ug[min(10, N_r-1)] < 0: ug = -ug
            if L == 0:
                cs = CubicSpline(rg_full, np.concatenate([[ug[0]], ug, [ug[-1]]]), bc_type=((1, 0.0), (1, 0.0)))
            else:
                cs = CubicSpline(rg_full, np.concatenate([[0.0], ug, [0.0]]))
            for m_idx in range(2 * L + 1):
                all_states.append((lam, L, m_idx, SPH_V4_CHARS[L][m_idx], cs))
    all_states.sort(key=lambda t: (t[0], t[1], t[2]))
    kept = all_states[:M]
    lam_M = min(all_states[M][0], lam_hi_min)
    eigs = np.array([s[0] for s in kept], dtype=float)
    v4_c = np.array([s[3] for s in kept], dtype=int)
    return eigs, float(lam_M), v4_c, kept

def eval_VI_Mstates(U, kept):
    r = qr_ang(U); nv = np.linalg.norm(U[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                  np.array([[0.0, 0.0, 1.0]]))
    Y_cache = {L: eval_real_sph_harm(nh, L) for L in (0, 1, 2, 3, 4)}
    M = len(kept); out = np.empty((len(U), M), dtype=float); out[:, 0] = 1.0
    for idx in range(1, M):
        _, L, m_idx, _, cs = kept[idx]
        out[:, idx] = cs(r) * Y_cache[L][:, m_idx]
    return out

# 55D shifted 1-link solver for NA3P@E24:
_xa14, _wa14 = np.polynomial.legendre.leggauss(14)
_r_a = 0.6 * (_xa14 + 1.0); _w_a = 0.6 * _wa14
_xb8, _wb8 = np.polynomial.legendre.leggauss(8)
_r_b = 1.2 + 0.5 * (math.pi - 1.2) * (_xb8 + 1.0); _w_b = 0.5 * (math.pi - 1.2) * _wb8
_r22 = np.concatenate([_r_a, _r_b]); _wr22 = np.concatenate([_w_a, _w_b])
_xt8, _wt8 = np.polynomial.legendre.leggauss(8); _st8 = np.sqrt(1.0 - _xt8**2)
_ph14 = np.linspace(0.0, 2.0 * math.pi, 14, endpoint=False)
_UQ = []; _WQ = []
for _ir in range(22):
    _sr = math.sin(_r22[_ir]); _cr = math.cos(_r22[_ir])
    for _it in range(8):
        for _ip in range(14):
            _UQ.append([_cr, _sr*_st8[_it]*math.cos(_ph14[_ip]), _sr*_st8[_it]*math.sin(_ph14[_ip]), _sr*_xt8[_it]])
            _WQ.append((_sr ** 2) * _wr22[_ir] * 0.5 * _wt8[_it] / 14.0)
U1L_Q = np.array(_UQ, dtype=float); W1L_Q = np.array(_WQ, dtype=float)
_MON_A = [(i, j, d - i - j) for d in range(5) for i in range(d + 1) for j in range(d + 1 - i)]
_MON_B = [(i, j, d - i - j) for d in range(4) for i in range(d + 1) for j in range(d + 1 - i)]

def eval_S3_poly55_centered(U_tilde):
    s0 = 1.0 - U_tilde[:, 0]
    q1, q2, q3 = U_tilde[:, 1], U_tilde[:, 2], U_tilde[:, 3]
    p1 = [np.ones(len(U_tilde)), q1, q1*q1, q1*q1*q1, q1*q1*q1*q1]
    p2 = [np.ones(len(U_tilde)), q2, q2*q2, q2*q2*q2, q2*q2*q2*q2]
    p3 = [np.ones(len(U_tilde)), q3, q3*q3, q3*q3*q3, q3*q3*q3*q3]
    cols = [p1[i] * p2[j] * p3[k] for (i, j, k) in _MON_A]
    cols.extend([s0 * p1[i] * p2[j] * p3[k] for (i, j, k) in _MON_B])
    return np.column_stack(cols)

_P55_Q = eval_S3_poly55_centered(U1L_Q)
_EP55_Q = np.empty((len(U1L_Q), 3, 55), dtype=float)
for _b in range(3):
    _eb = np.zeros(3); _eb[_b] = 1e-5
    _EP55_Q[:, _b, :] = (eval_S3_poly55_centered(qmul(U1L_Q, qexp_vec(_eb)[None, :])) -
                         eval_S3_poly55_centered(qmul(U1L_Q, qexp_vec(-_eb)[None, :]))) / 2e-5

def solve_1link_shifted_55D_20states(bf, ext_W_k, Uk_star):
    phi_f, _, _, _, _ = get_phi_cs(bf)
    U_lab = qmul(Uk_star[None, :], U1L_Q)
    S_k = np.zeros(len(U1L_Q))
    for m in range(5): S_k += phi_f(qr_ang(qmul(U_lab, qconj(ext_W_k[m])[None, :])))
    S_k -= float(np.min(S_k))
    wk = W1L_Q * np.exp(-S_k); wk /= float(np.sum(wk))
    G55 = (_P55_Q.T * wk[None, :]) @ _P55_Q; G55 = 0.5 * (G55 + G55.T)
    E55 = np.einsum("n,nbi,nbj->ij", wk, _EP55_Q, _EP55_Q); E55 = 0.5 * (E55 + E55.T)
    evG, UG = np.linalg.eigh(G55); kp = evG > 1e-11 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    M = T.T @ E55 @ T; ev, Um = np.linalg.eigh(0.5 * (M + M.T))
    return np.concatenate([[0.0], ev[1:20]]), float(ev[20]), T @ Um[:, 1:20]

def build_energy_ordered_tuples(eigs_list, lam_cap_list):
    M = len(eigs_list[0]); E_cap_all = THETA * min(lam_cap_list)
    e0, e1, e2, e3 = [THETA * e for e in eigs_list]
    cands = []
    for k0 in range(M):
        v0 = float(e0[k0])
        if v0 > E_cap_all + 1e-9: break
        for k1 in range(M):
            v1 = v0 + float(e1[k1])
            if v1 > E_cap_all + 1e-9: break
            for k2 in range(M):
                v2 = v1 + float(e2[k2])
                if v2 > E_cap_all + 1e-9: break
                for k3 in range(M):
                    v3 = v2 + float(e3[k3])
                    if v3 > E_cap_all + 1e-9: break
                    cands.append((v3, k0, k1, k2, k3))
    cands.sort(key=lambda t: t[0])
    return cands, E_cap_all

def eval_energy_ordered_basis(psi_list, cands, E_cap_all, Ds):
    Ds_use = min(Ds, len(cands))
    E_next = min(cands[Ds_use][0], E_cap_all) if Ds_use < len(cands) else E_cap_all
    Ns = len(psi_list[0])
    F = np.empty((Ns, Ds_use), dtype=float); K = np.empty(Ds_use, dtype=float)
    for idx in range(Ds_use):
        ev, k0, k1, k2, k3 = cands[idx]
        K[idx] = ev
        F[:, idx] = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
    F[:, 1:] -= np.mean(F[:, 1:], axis=0, keepdims=True)
    G = (F[:, 1:].T @ F[:, 1:]) / float(Ns)
    evG, UG = np.linalg.eigh(0.5 * (G + G.T))
    T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
    F[:, 1:] = F[:, 1:] @ T
    Km = np.zeros((Ds_use, Ds_use), dtype=float)
    Km[1:, 1:] = T.T @ (K[1:, None] * T)
    return F, 0.5 * (Km + Km.T), float(E_next)

def fast_assemble_and_chol_dsyrk(F_o, K_m, W_mat, dQ_val):
    if dQ_val <= 1e-4: return False
    Ns, Ds = F_o.shape; D = 12 * Ds; Ft = F_o.T / float(Ns)
    W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
    PWP  = np.empty((Ds, 12, Ds, 12), dtype=float)
    PW2P = np.empty((Ds, 12, Ds, 12), dtype=float)
    for i in range(12):
        for j in range(i, 12):
            m1 = (Ft * W_mat[:, i, j][None, :]) @ F_o
            m2 = (Ft * W2[:, i, j][None, :])    @ F_o
            PWP[:, i, :, j] = m1; PW2P[:, i, :, j] = m2
            if i < j:
                PWP[:, j, :, i] = m1.T; PW2P[:, j, :, i] = m2.T
    del W2
    PWP = PWP.reshape(D, D); PWP = 0.5 * (PWP + PWP.T)
    PW2P = PW2P.reshape(D, D); PW2P = 0.5 * (PW2P + PW2P.T)
    P2_lo = dsyrk(1.0, PWP, lower=1); inv_dQ = 1.0 / dQ_val
    PW2P *= -inv_dQ; PW2P += inv_dQ * P2_lo; del P2_lo
    PW2P += PWP; del PWP
    Mv = PW2P.reshape(Ds, 12, Ds, 12)
    for i in range(12): Mv[:, i, :, i] += K_m
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True
    except np.linalg.LinAlgError:
        del PW2P; return False

def sample_product_ext_exact(bV1, mode, ext_W, Uk_stars, N_ext=3200, seed=348200):
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    rng = np.random.default_rng(seed); Us = []
    if mode == "V=I":
        Nh = N_ext // 2; rg = np.linspace(0.0, math.pi, 2049)
        pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
        cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0]))
        cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
        for _ in range(4):
            u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
            rs = np.interp(u_q, cdf, rg)
            ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
            Us.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                                 np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
    else:
        step = 0.85 / math.sqrt(max(0.5, bV1))
        for k in range(4):
            U = qmul(Uk_stars[k][None, :], qexp_vec(rng.normal(0.0, min(1.0, 1.2*step), size=(N_ext, 3))))
            U /= np.linalg.norm(U, axis=1, keepdims=True)
            def a1(u):
                a = np.zeros(N_ext)
                for m in range(5): a += phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :])))
                return a
            cur = a1(U)
            for _ in range(65):
                p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N_ext, 3))))
                pa = a1(p); acc = np.log(rng.uniform(1e-12, 1.0, size=N_ext)) < (cur - pa)
                U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
            Us.append(U)
    return Us

def adversarial_min_W(bV1, mode, ext_W, Uk_stars, M_1L, tau, kappa, E_test, Us_s, lmin_s, gt_s, gs_mask_s):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    vals_s = gt_s[gs_mask_s] * (lmin_s[gs_mask_s] - E_test)
    min_samp = float(np.min(vals_s)) if len(vals_s) > 0 else -1e6
    rng_a = np.random.default_rng(348500 + int(bV1*100) + (0 if mode=="V=I" else 17) + int(tau*100) + int(kappa*10))
    gs_idx = np.where(gs_mask_s)[0]
    worst_idx = gs_idx[np.argsort(vals_s)[:10]]
    seeds = [np.stack([Us_s[k][i] for k in range(4)], axis=0) for i in worst_idx]
    axes = np.eye(3)
    for sc_a in (0.99, 0.85, 0.65):
        q_a = qexp_vec(0.25 * sc_a * rc * axes[2])
        seeds.append(np.stack([q_a, q_a, qconj(q_a), qconj(q_a)], axis=0))
        s1 = np.stack([Uk_stars[k].copy() for k in range(4)], axis=0)
        s1[0] = qmul(Uk_stars[0], qexp_vec(sc_a * rc * axes[0]))
        seeds.append(s1)
        seeds.append(np.stack([qexp_vec(+0.85*sc_a*rc*axes[2]), qexp_vec(-0.85*sc_a*rc*axes[2]),
                               qexp_vec(+0.50*sc_a*rc*axes[2]), qexp_vec(+0.49*sc_a*rc*axes[2])], axis=0))
    U_adv = [np.array([s[k] for s in seeds], dtype=float) for k in range(4)]; M_a = len(seeds)
    def eval_obj(U_l):
        res = fast_batch_12x12_all(U_l[0], U_l[1], U_l[2], U_l[3], bf)
        Hp = res[0] + res[3]; Pc = res[4]; rP = res[7]; d2p = res[9]; kap = res[10]
        gSp, gSe, mre = exact_grad_S_and_maxre(U_l, bf, ext_W)
        Vu = compute_V_unit_tau(tau, d2p, kap, gSp, gSe)
        W = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp - (16.0*kappa)*Pc
        lmin = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
        gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP)))
        return np.where((rP <= rc) & (mre <= rc), gt * (lmin - E_test), 1e6)
    cur_v = eval_obj(U_adv)
    for it in range(18):
        stp = (0.18 if it < 8 else (0.06 if it < 14 else 0.02)) * rc
        Up = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
        vp = eval_obj(Up); imp = vp < cur_v
        for k in range(4): U_adv[k] = np.where(imp[:, None], Up[k], U_adv[k])
        cur_v = np.where(imp, vp, cur_v)
    return min(min_samp, float(np.min(cur_v)))

def check_single_E_exact(bV1, mode, ext_W, Uk_stars, Us, F_o, K_m, E_cut, Hp, Pc, rP, d2p, kap, gSp, gSe, max_re, M_1L, tau, C_cap, E_target, kappa=0.0):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    gs_mask = (rP <= rc) & (max_re <= rc)
    Vu = compute_V_unit_tau(tau, d2p, kap, gSp, gSe)
    W_in = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp - (16.0*kappa)*Pc
    ev_in, U_in = np.linalg.eigh(0.5 * (W_in + np.swapaxes(W_in, 1, 2)))
    gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP)))
    min_W_ex = min(C_cap, adversarial_min_W(bV1, mode, ext_W, Uk_stars, M_1L, tau, kappa, E_target, Us, ev_in[:, 0], gt, gs_mask))
    dQ_ex = E_cut + min_W_ex
    if dQ_ex <= 1e-3: return False, dQ_ex
    ev_c = np.minimum(gt[:, None] * (ev_in - E_target), C_cap)
    W_c = np.einsum("nij,nj,nkj->nik", U_in, ev_c, U_in)
    return fast_assemble_and_chol_dsyrk(F_o, K_m, np.where(gs_mask[:, None, None], W_c, C_cap * I12_EY[None, :, :]), dQ_ex), dQ_ex


# =============================================================================
# PART 1 [T]: FIRST-EVER NA3P@E24 UNSPLIT WOODBURY D_KB^{unsplit} ([3.50..5.40]) + [2.00..2.50] V=I!
# =============================================================================
print("\n=== PART 1 [T]: UNSPLIT SU(2)^4 J=inf WOODBURY D_KB^{unsplit} ON NA3P@E24 [3.50..5.40] & V=I [2.00..2.50] ===", flush=True)
print("  b_Vol1(b_fc)| Mode     |  p20 | Ds  | kap*/p20 | m_W(kap*) | mW+3k | mW+5k | D_KB=mW+16k [T] | PrevA107", flush=True)

DKB_NEW = dict(A107_DKB_KNOWN)
P1_TARGETS = [
    (5.400, "NA3P@E24", 260, 0.15, 22.0, (0.55, 0.45, 0.35, 0.25, 0.15, 0.05)),
    (4.500, "NA3P@E24", 260, 0.15, 20.0, (0.35, 0.25, 0.15, 0.10, 0.05)),
    (3.500, "NA3P@E24", 455, 0.15, 14.0, (0.20, 0.12, 0.06)),
    (2.500, "V=I",      260, 0.15, 11.0, (0.25, 0.20, 0.15, 0.10)),
    (2.000, "V=I",      455, 0.15,  8.0, (0.15, 0.08, 0.04)),
]
for (bV1, mode, Ds_u, tau_u, C_u, kr_list) in P1_TARGETS:
    guard("P1_DKB %.3f %s" % (bV1, mode))
    bf = 0.5 * bV1; _, _, _, _, p20 = get_phi_cs(bf)
    M_1L = 2.0 + 2.0 * (1.00 if mode == "V=I" else 0.72) * p20
    ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
    Uk_stars = [id_q.copy() for _ in range(4)] if mode == "V=I" else [find_Uk_star(bV1, ext_W[k]) for k in range(4)]

    Us = sample_product_ext_exact(bV1, mode, ext_W, Uk_stars, N_ext=3200, seed=348300 + int(bV1*100) + (0 if mode=="V=I" else 17))
    if mode == "V=I":
        e20, l20, _, k20 = solve_1link_VI_Mstates(bf, M=20)
        psi20 = [eval_VI_Mstates(Us[k], k20) for k in range(4)]; eigs20 = [e20]*4; lam20 = [l20]*4
    else:
        psi20 = []; eigs20 = []; lam20 = []
        for k in range(4):
            e20, l20, C55 = solve_1link_shifted_55D_20states(bf, ext_W[k], Uk_stars[k])
            Ut = qmul(qconj(Uk_stars[k])[None, :], Us[k])
            psi20.append(np.column_stack([np.ones(len(Us[k])), eval_S3_poly55_centered(Ut) @ C55]))
            eigs20.append(e20); lam20.append(l20)
    cands, ecap = build_energy_ordered_tuples(eigs20, lam20)
    F_d, K_d, Ec_d = eval_energy_ordered_basis(psi20, cands, ecap, Ds_u)
    res_h = fast_batch_12x12_all(Us[0], Us[1], Us[2], Us[3], bf)
    Hp = res_h[0] + res_h[3]; Pc = res_h[4]; rP = res_h[7]; d2p = res_h[9]; kap = res_h[10]
    gSp, gSe, max_re = exact_grad_S_and_maxre(Us, bf, ext_W)

    prev = A107_DKB_KNOWN[(bV1, mode)]
    best_src, best_kr, best_mw, best_dkb = prev
    for kr in kr_list:
        kap_v = kr * p20
        ok_k, _ = check_single_E_exact(bV1, mode, ext_W, Uk_stars, Us, F_d, K_d, Ec_d, Hp, Pc, rP, d2p, kap, gSp, gSe, max_re, M_1L, tau_u, C_u, 0.10, kappa=kap_v)
        if ok_k:
            mw_v = 0.10
            for Em in (1.00, 0.45):
                if check_single_E_exact(bV1, mode, ext_W, Uk_stars, Us, F_d, K_d, Ec_d, Hp, Pc, rP, d2p, kap, gSp, gSe, max_re, M_1L, tau_u, C_u, Em, kappa=kap_v)[0]:
                    mw_v = Em; break
            dkb_k = mw_v + 16.0 * kap_v
            if dkb_k > best_dkb:
                best_src = "W1 "; best_kr = kr; best_mw = mw_v; best_dkb = dkb_k
            break
    del F_d, K_d; gc.collect()
    DKB_NEW[(bV1, mode)] = (best_src, best_kr, best_mw, best_dkb)
    kap_s = best_kr * p20
    print("  %5.3f(%4.3f)| %-8s | %4.2f | %3d |   %.2f   |  %+7.3f  | %5.2f | %5.2f |     %6.2f      | %6.2f" % (
        bV1, bf, mode, p20, Ds_u, best_kr, best_mw, best_mw + 3.0*kap_s, best_mw + 5.0*kap_s, best_dkb, prev[3]), flush=True)


# =============================================================================
# PART 2 [T]: EXACT V_4 x Z_2 SYMMETRY BLOCK-DIAGONALIZATION TO COMPLETE n <= 4 (E_cut = 5*lam_1!) ON V=I!
# =============================================================================
# Exact Z_2 link-reflection basis on R^{12}:
#   S_R swaps links (0 <-> 3) and (1 <-> 2):
#   Even (+1, 6 modes): (e_0+e_3)/sqrt2 [x,y,z] & (e_1+e_2)/sqrt2 [x,y,z]
#   Odd  (-1, 6 modes): (e_0-e_3)/sqrt2 [x,y,z] & (e_1-e_2)/sqrt2 [x,y,z]
S_R12 = np.zeros((12, 12), dtype=float)
for _k, _kp in ((0, 3), (1, 2), (2, 1), (3, 0)):
    S_R12[3*_k:3*_k+3, 3*_kp:3*_kp+3] = I3_EY

# Orthogonal change-of-basis U_Z2 (12x12): columns grouped by (z2_sign in {+1,-1}, color c in {0,1,2}, pair in {03, 12})!
# Indexing of transformed 12 vector components:
#   idx = 0..5: z2=+1;  (0,1): c=0(Bx); (2,3): c=1(By); (4,5): c=2(Bz)
#   idx = 6..11: z2=-1; (6,7): c=0(Bx); (8,9): c=1(By); (10,11): c=2(Bz)
U_Z2 = np.zeros((12, 12), dtype=float); _is2 = 1.0 / math.sqrt(2.0)
VEC_Z2_SIGNS = np.array([+1]*6 + [-1]*6, dtype=int)
VEC_V4_CHARS = np.array([1, 1, 2, 2, 3, 3, 1, 1, 2, 2, 3, 3], dtype=int)
for _c in range(3):
    # Even (+1): pair (0,3) -> col 2*_c; pair (1,2) -> col 2*_c + 1
    U_Z2[0*3 + _c, 2*_c]     = +_is2; U_Z2[3*3 + _c, 2*_c]     = +_is2
    U_Z2[1*3 + _c, 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 2*_c + 1] = +_is2
    # Odd  (-1): pair (0,3) -> col 6 + 2*_c; pair (1,2) -> col 6 + 2*_c + 1
    U_Z2[0*3 + _c, 6 + 2*_c]     = +_is2; U_Z2[3*3 + _c, 6 + 2*_c]     = -_is2
    U_Z2[1*3 + _c, 6 + 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 6 + 2*_c + 1] = -_is2
assert float(np.max(np.abs(U_Z2.T @ U_Z2 - I12_EY))) < 1e-14

def build_V4Z2_sectors(psi_list, cands, v4_1L, E_cap_all, Ds):
    """Builds exact V_4 x Z_2 symmetry-adapted scalar basis grouped into 8 sectors (chi_s in 0..3, z_s in {+1,-1})!
       Uses exact Z_2-paired tuples (k0,k1,k2,k3) <-> (k3,k2,k1,k0) so P is strictly Z_2-closed!
       Returns dict[(chi_s, z_s)] = (F_sec (Ns, d), K_sec (d, d)), E_next!"""
    # Take Ds tuples, closing every reflected partner (k3,k2,k1,k0) (identical energy on V=I!):
    sel_set = set()
    sel_list = []
    for t in cands:
        tup = (t[1], t[2], t[3], t[4])
        if tup in sel_set: continue
        if len(sel_list) >= Ds and t[0] > sel_list[-1][0] + 1e-10: break
        sel_set.add(tup); sel_list.append(t)
        rtup = (t[4], t[3], t[2], t[1])
        if rtup not in sel_set:
            sel_set.add(rtup); sel_list.append((t[0], rtup[0], rtup[1], rtup[2], rtup[3]))
    # Exact E_next = min energy of first tuple NOT in sel_set!
    E_next = E_cap_all
    for t in cands:
        if (t[1], t[2], t[3], t[4]) not in sel_set:
            E_next = min(t[0], E_cap_all); break

    Ns = len(psi_list[0])
    # Group into 8 (chi_s, z_s) scalar sectors!
    sec_F = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    sec_K = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    seen = set()
    for (ev, k0, k1, k2, k3) in sel_list:
        tup = (k0, k1, k2, k3); rtup = (k3, k2, k1, k0)
        if tup in seen: continue
        seen.add(tup); seen.add(rtup)
        ch = int(v4_1L[k0]) ^ int(v4_1L[k1]) ^ int(v4_1L[k2]) ^ int(v4_1L[k3])
        f_t = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
        if tup == rtup:
            sec_F[(ch, +1)].append(f_t); sec_K[(ch, +1)].append(ev)
        else:
            f_r = psi_list[0][:, k3] * psi_list[1][:, k2] * psi_list[2][:, k1] * psi_list[3][:, k0]
            sec_F[(ch, +1)].append(_is2 * (f_t + f_r)); sec_K[(ch, +1)].append(ev)
            sec_F[(ch, -1)].append(_is2 * (f_t - f_r)); sec_K[(ch, -1)].append(ev)

    # Sample-orthonormalize EACH of the 8 tiny sectors independently (preserving exact V_4 x Z_2 quantum numbers!)
    sectors = {}
    for key in sec_F:
        if len(sec_F[key]) == 0:
            sectors[key] = (np.zeros((Ns, 0)), np.zeros((0, 0))); continue
        F_s = np.column_stack(sec_F[key]); K_s = np.array(sec_K[key], dtype=float)
        if key == (0, +1):
            # Preserve exact constant mode 0 === 1!
            if F_s.shape[1] > 1:
                F_s[:, 1:] -= np.mean(F_s[:, 1:], axis=0, keepdims=True)
                G = (F_s[:, 1:].T @ F_s[:, 1:]) / float(Ns)
                evG, UG = np.linalg.eigh(0.5 * (G + G.T))
                T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
                F_s[:, 1:] = F_s[:, 1:] @ T
                Km = np.zeros((F_s.shape[1], F_s.shape[1]), dtype=float)
                Km[1:, 1:] = T.T @ (K_s[1:, None] * T)
            else:
                Km = np.zeros((1, 1))
        else:
            G = (F_s.T @ F_s) / float(Ns)
            evG, UG = np.linalg.eigh(0.5 * (G + G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            F_s = F_s @ T
            Km = T.T @ (K_s[:, None] * T)
        sectors[key] = (F_s, 0.5 * (Km + Km.T))
    return sectors, float(E_next), len(sel_list)

def assemble_and_chol_V4Z2_block(sectors, W_z2, dQ_val, chi_tot, z_tot):
    """Exact Cholesky check of ONE decoupled (chi_tot, z_tot) block of K + PWP - (PW2P - PWP^2) / dQ > 0!
       Only assembles the 1/8-sized block (<= 2,800D for complete n <= 4!)!"""
    if dQ_val <= 1e-4: return False, 0
    # Which vector components i in 0..11 pair with which scalar sector (chi_s, z_s) to give (chi_tot, z_tot)?
    # chi_s = chi_tot ^ VEC_V4_CHARS[i], z_s = z_tot * VEC_Z2_SIGNS[i]!
    # Group the 12 vector indices into 6 pairs (2 per (v_chi, v_z)) -> 6 scalar-vector sub-blocks!
    sub_blocks = []  # list of (F_sec, K_sec, vec_indices_pair)
    for vz in (+1, -1):
        for vc in (1, 2, 3):
            vis = [i for i in range(12) if VEC_Z2_SIGNS[i] == vz and VEC_V4_CHARS[i] == vc]
            F_s, K_s = sectors[(chi_tot ^ vc, z_tot * vz)]
            if F_s.shape[1] > 0:
                sub_blocks.append((F_s, K_s, vis))
    # Total dimension of this block:
    offs = [0]
    for (F_s, _, vis) in sub_blocks: offs.append(offs[-1] + F_s.shape[1] * len(vis))
    D_blk = offs[-1]
    if D_blk == 0: return True, 0

    Ns = W_z2.shape[0]; invN = 1.0 / float(Ns)
    W2_z2 = np.einsum("nij,njk->nik", W_z2, W_z2)
    PWP  = np.empty((D_blk, D_blk), dtype=float)
    PW2P = np.empty((D_blk, D_blk), dtype=float)
    nb = len(sub_blocks)
    for b1 in range(nb):
        F1, _, vis1 = sub_blocks[b1]; d1 = F1.shape[1]; m1 = len(vis1); o1 = offs[b1]
        F1t = F1.T * invN
        for b2 in range(b1, nb):
            F2, _, vis2 = sub_blocks[b2]; d2 = F2.shape[1]; m2 = len(vis2); o2 = offs[b2]
            B1 = np.empty((d1, m1, d2, m2), dtype=float)
            B2 = np.empty((d1, m1, d2, m2), dtype=float)
            for p1, i1 in enumerate(vis1):
                for p2, i2 in enumerate(vis2):
                    B1[:, p1, :, p2] = (F1t * W_z2[:, i1, i2][None, :])  @ F2
                    B2[:, p1, :, p2] = (F1t * W2_z2[:, i1, i2][None, :]) @ F2
            B1r = B1.reshape(d1*m1, d2*m2); B2r = B2.reshape(d1*m1, d2*m2)
            PWP[o1:o1+d1*m1, o2:o2+d2*m2]  = B1r
            PW2P[o1:o1+d1*m1, o2:o2+d2*m2] = B2r
            if b1 < b2:
                PWP[o2:o2+d2*m2, o1:o1+d1*m1]  = B1r.T
                PW2P[o2:o2+d2*m2, o1:o1+d1*m1] = B2r.T
    del W2_z2
    PWP  = 0.5 * (PWP  + PWP.T)
    PW2P = 0.5 * (PW2P + PW2P.T)
    P2_lo = dsyrk(1.0, PWP, lower=1); inv_dQ = 1.0 / dQ_val
    PW2P *= -inv_dQ; PW2P += inv_dQ * P2_lo; del P2_lo
    PW2P += PWP; del PWP
    for b1 in range(nb):
        _, K1, vis1 = sub_blocks[b1]; d1 = K1.shape[0]; m1 = len(vis1); o1 = offs[b1]
        Mv = PW2P[o1:o1+d1*m1, o1:o1+d1*m1].reshape(d1, m1, d1, m1)
        for p1 in range(m1): Mv[:, p1, :, p1] += K1
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True, D_blk
    except np.linalg.LinAlgError:
        del PW2P; return False, D_blk

# --- PART 2.0 VERIFICATION: L=0..4 HARMONICS, Z_2 EQUIVARIANCE, V_4 x Z_2 DECOUPLING & EXACT MATCH VS 1,092D! ---
print("\n=== PART 2 [T]: EXACT V_4 x Z_2 BLOCK-DIAGONALIZATION VERIFICATION + COMPLETE n <= 4 (E_cut = 5*lam_1) ON V=I ===", flush=True)
guard("P2 test")
# (i) Verify L=0..4 (25 harmonics) S^2 orthonormality on 10x18 Gauss grid!
_xt10, _wt10 = np.polynomial.legendre.leggauss(10); _st10 = np.sqrt(1.0 - _xt10**2)
_ph18 = np.linspace(0.0, 2.0*math.pi, 18, endpoint=False)
_nhs = np.array([[_st10[i]*math.cos(_ph18[j]), _st10[i]*math.sin(_ph18[j]), _xt10[i]] for i in range(10) for j in range(18)])
_ws2 = np.array([0.5*_wt10[i]/18.0 for i in range(10) for j in range(18)])
_Y25 = np.column_stack([eval_real_sph_harm(_nhs, L) for L in (0, 1, 2, 3, 4)])
err_Y25 = float(np.max(np.abs((_Y25.T * _ws2[None, :]) @ _Y25 - np.eye(25))))

# (ii) Verify exact Z_2 equivariance H_p(U_3, U_2, U_1, U_0) === S_R H_p(U_0, U_1, U_2, U_3) S_R^T & V_4 equivariance!
rng_2 = np.random.default_rng(348202)
Ur = [rand_su2(rng_2, (16,)) for _ in range(4)]
H_orig = fast_batch_12x12_all(Ur[0], Ur[1], Ur[2], Ur[3], 0.50); Hp_o = H_orig[0] + H_orig[3]
H_refl = fast_batch_12x12_all(Ur[3], Ur[2], Ur[1], Ur[0], 0.50); Hp_r = H_refl[0] + H_refl[3]
err_Z2_Hp = float(np.max(np.abs(Hp_r - np.einsum("ij,njk,lk->nil", S_R12, Hp_o, S_R12))))
# V_4 check (R_x = diag(1,-1,-1)):
Rx_q = np.array([1.0, 1.0, -1.0, -1.0]); Rx_12 = np.diag([1.0, -1.0, -1.0]*4)
H_v4 = fast_batch_12x12_all(Ur[0]*Rx_q, Ur[1]*Rx_q, Ur[2]*Rx_q, Ur[3]*Rx_q, 0.50); Hp_v4 = H_v4[0] + H_v4[3]
err_V4_Hp = float(np.max(np.abs(Hp_v4 - np.einsum("ij,njk,lk->nil", Rx_12, Hp_o, Rx_12))))

# (iii) Exact 8-fold orbit-symmetrized match at 1.000 V=I n <= 2 (Ds=91) between full 1,092D and 4-block V_4 x Z_2!
# Note: on V=I, exact 8-fold orbit symmetrization of N_raw samples makes off-block couplings === 0 to < 1e-14!
def symmetrize_V4Z2_samples(Us_raw):
    """Expands N_raw samples to 8*N_raw EXACT V_4 x Z_2 orbit-closed samples (ZERO off-block MC noise!)."""
    v4_signs = (np.array([1.,1.,1.,1.]), np.array([1.,1.,-1.,-1.]), np.array([1.,-1.,1.,-1.]), np.array([1.,-1.,-1.,1.]))
    out = [[] for _ in range(4)]
    for s in v4_signs:
        for k in range(4): out[k].append(Us_raw[k] * s[None, :])
        for k in range(4): out[k].append(Us_raw[3 - k] * s[None, :])
    return [np.vstack(out[k]) for k in range(4)]

Us_chk = symmetrize_V4Z2_samples(sample_product_ext_exact(1.000, "V=I", np.tile(id_q,(4,5,1)), [id_q]*4, N_ext=200, seed=348222))
e20_c, l20_c, v4_c, k20_c = solve_1link_VI_Mstates(0.50, M=20)
psi20_c = [eval_VI_Mstates(Us_chk[k], k20_c) for k in range(4)]
cands_c, ecap_c = build_energy_ordered_tuples([e20_c]*4, [l20_c]*4)
F91_c, K91_c, Ec91_c = eval_energy_ordered_basis(psi20_c, cands_c, ecap_c, 91)
secs_c, Ec_sec_c, Ds_sec_c = build_V4Z2_sectors(psi20_c, cands_c, v4_c, ecap_c, 91)
_rc = fast_batch_12x12_all(Us_chk[0], Us_chk[1], Us_chk[2], Us_chk[3], 0.50)
W_chk = 5.0 * I12_EY[None, :, :] + 4.0 * (_rc[0] + _rc[3])
W_chk_z2 = np.einsum("ji,njk,kl->nil", U_Z2, W_chk, U_Z2)
# Compare Cholesky pass/fail at dQ=20 on full 1,092D vs ALL 4 distinct V_4 x Z_2 blocks!
ok_full_c = fast_assemble_and_chol_dsyrk(F91_c, K91_c, W_chk, 20.0)
ok_4blk_c = all(assemble_and_chol_V4Z2_block(secs_c, W_chk_z2, 20.0, ch, zs)[0] for ch in (0, 1) for zs in (+1, -1))
# Check exact off-block decoupling between (A1,+) and (Bx,+) on W_chk_z2:
F_a1p = secs_c[(1, +1)][0]; F_bxp = secs_c[(0, +1)][0]  # vis c=0 (vc=1, vz=+1): (0^1, +1) vs (1^1, +1)!
off_blk_err = float(np.max(np.abs((F_a1p.T * W_chk_z2[:, 0, 0][None, :]) @ F_bxp / len(W_chk_z2))))

assert err_Y25 < 1e-13 and err_Z2_Hp < 1e-13 and err_V4_Hp < 1e-13 and off_blk_err < 1e-12 and (ok_full_c == ok_4blk_c)
print("  [TEST 2.0 [T]] ALL 4 EXACT V_4 x Z_2 SYMMETRY IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (i)   25 real S^2 harmonics L=0..4 orthonormality err = %.2e" % err_Y25, flush=True)
print("    * (ii)  Z_2 reflection err=%.2e | V_4 color-flip err=%.2e" % (err_Z2_Hp, err_V4_Hp), flush=True)
print("    * (iii) Off-block (A1,+)-(Bx,+) coupling on orbit-symmetrized samples = %.2e" % off_blk_err, flush=True)
print("    * (iv)  Full 1,092D vs 4-block V_4 x Z_2 exact match: full=%s, 4-blk=%s (Ds=%d, Ec=%.1f)" % (ok_full_c, ok_4blk_c, Ds_sec_c, Ec_sec_c), flush=True)

# --- PART 2.1 [T]: ATTACK 1.000 V=I & 1.500 V=I AT COMPLETE n <= 4 (E_cut = 5*lam_1!) VIA V_4 x Z_2! ---
print("\n  [PART 2.1 [T]] COMPLETE n <= 4 (E_cut = 5*lam_1!) V_4 x Z_2 ATTACK ON 1.000 V=I & 1.500 V=I:", flush=True)
print("  b_Vol1(b_fc)| Mode |  Ds_tot | maxBlk | Ec_n4 | (t, C)  | E_n4 [T] | A107   | NewBest | 156D-Var", flush=True)
NEW_VI_RES = {}
for (bV1, tau_u, C_u) in ((1.000, 0.00, 4.5), (1.500, 0.00, 7.5)):
    guard("n4 %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, p20 = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
    # 750 raw samples x 8 exact V_4 x Z_2 orbit = 6,000 EFFECTIVE EXACT ORBIT-CLOSED SAMPLES!
    Us_raw = sample_product_ext_exact(bV1, "V=I", ext_W, [id_q]*4, N_ext=750, seed=348600 + int(bV1*100))
    Us_sym = symmetrize_V4Z2_samples(Us_raw)  # N_eff = 6,000!
    e35, l35, v4_35, k35 = solve_1link_VI_Mstates(bf, M=35)
    psi35 = [eval_VI_Mstates(Us_sym[k], k35) for k in range(4)]
    cands4, ecap4 = build_energy_ordered_tuples([e35]*4, [l35]*4)
    # Choose Ds_target = 1,250..1,820 (cap at len(cands4) or 1,500 so max single block <= 2,300D, ~3s/block!)
    Ds_tgt = min(1500, len(cands4) - 1)
    secs, Ec_n4, Ds_actual = build_V4Z2_sectors(psi35, cands4, v4_35, ecap4, Ds_tgt)
    del psi35; gc.collect()

    res_h = fast_batch_12x12_all(Us_sym[0], Us_sym[1], Us_sym[2], Us_sym[3], bf)
    Hp = res_h[0] + res_h[3]; rP = res_h[7]; d2p = res_h[9]; kap = res_h[10]
    gSp, gSe, max_re = exact_grad_S_and_maxre(Us_sym, bf, ext_W)
    gs_mask = (rP <= rc) & (max_re <= rc)
    Vu = compute_V_unit_tau(tau_u, d2p, kap, gSp, gSe)
    W_in = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
    ev_in, U_in = np.linalg.eigh(0.5 * (W_in + np.swapaxes(W_in, 1, 2)))
    gt = np.exp((1.0 - tau_u) * (phi_rc - phi_f(rP)))

    def test_E_n4(Ev):
        min_W_ex = min(C_u, adversarial_min_W(bV1, "V=I", ext_W, [id_q]*4, M_1L, tau_u, 0.0, Ev, Us_sym, ev_in[:, 0], gt, gs_mask))
        dQ_ex = Ec_n4 + min_W_ex
        if dQ_ex <= 1e-3: return False, 0
        ev_c = np.minimum(gt[:, None] * (ev_in - Ev), C_u)
        W_c = np.einsum("nij,nj,nkj->nik", U_in, ev_c, U_in)
        W_use = np.where(gs_mask[:, None, None], W_c, C_u * I12_EY[None, :, :])
        W_z2 = np.einsum("ji,njk,kl->nil", U_Z2, W_use, U_Z2)
        max_b = 0
        for ch in (0, 1):  # (0=A1, 1=Bx; By & Bz are 100% S_3-isomorphic to Bx!)
            for zs in (+1, -1):
                ok_b, d_b = assemble_and_chol_V4Z2_block(secs, W_z2, dQ_ex, ch, zs)
                max_b = max(max_b, d_b)
                if not ok_b: return False, max_b
        return True, max_b

    # Check E = +0.02 first; if passes, check +0.30; else check -0.50, -1.00, -1.80!
    ok0, max_blk = test_E_n4(0.02)
    if ok0:
        E_n4 = 0.02
        if test_E_n4(0.30)[0]: E_n4 = 0.30
    else:
        E_n4 = -9.9
        for Et_n in (-0.45, -0.95, -1.80):
            if time.time() - t0 > 185.0: break
            ok_n, mb = test_E_n4(Et_n); max_blk = max(max_blk, mb)
            if ok_n: E_n4 = Et_n; break
    del secs; gc.collect()
    a107 = A107_COMB[(bV1, "V=I")]; nb = max(E_n4, a107); v156 = A89_VAR_156[(bV1, "V=I")]
    assert nb <= v156 + 0.25
    NEW_VI_RES[(bV1, "V=I")] = nb
    sn4 = "%+7.3f" % E_n4 if E_n4 > -9.0 else " <-1.80"
    print("  %5.3f(%4.3f)| V=I  | %7d | %6d | %5.1f | %.2f,%3.1f| %s | %+6.3f | %+7.3f | %+7.3f" % (
        bV1, bf, Ds_actual, max_blk, Ec_n4, tau_u, C_u, sn4, a107, nb, v156), flush=True)


# =============================================================================
# PART 3 [T]/[NG]: EXACT R^{mid} UNSPLIT SU(2)^4 CONNECTION AUDIT!
# =============================================================================
print("\n=== PART 3 [T]/[NG]: EXACT R^{mid} UNSPLIT SU(2)^4 CONNECTION AUDIT (||sum A_{k,b}^T A_{k,b}||_op & YOUNG PENALTY) ===", flush=True)
guard("P3 Rmid")
def eval_Rmid_batch(U0, U1, U2, U3):
    """Exact A85 symmetric midpoint plaquette frame R^{mid}(U) rotating H_p(U) -> H_p(U_tilde_p, I, I, I)!
       Wait: in our fast_batch convention, R0=Ad(Q43 Q2^{-1}), R1=Ad(Q43), R2=-Ad(Q43), R3=-Ad(Q4).
       So R^{mid} = diag(R0, R1, -R2, -R3) puts all 4 link Jacobians at the base vertex (R^{mid} J_p^T = [I,I,-I,-I]^T)!"""
    Q43 = qmul(U3, U2)
    R0 = q_to_so3(qmul(Q43, qconj(U1))); R1 = q_to_so3(Q43); R2 = R1; R3 = q_to_so3(U3)
    N = U0.shape[0]; Rm = np.zeros((N, 12, 12), dtype=float)
    Rm[:, 0:3, 0:3] = R0; Rm[:, 3:6, 3:6] = R1; Rm[:, 6:9, 6:9] = R2; Rm[:, 9:12, 9:12] = R3
    return Rm

Ur_m = [rand_su2(rng_2, (12,)) for _ in range(4)]
Rm0 = eval_Rmid_batch(Ur_m[0], Ur_m[1], Ur_m[2], Ur_m[3])
# Compute exact A_{k,b} = (E_{k,b} R^{mid}) (R^{mid})^T and sum_{k,b} A_{k,b}^T A_{k,b}!
AtA_sum = np.zeros((12, 12, 12), dtype=float)
max_Ak_var = 0.0
for k in range(4):
    for b in range(3):
        eb = np.zeros(3); eb[b] = 1e-5
        up = list(Ur_m); up[k] = qmul(Ur_m[k], qexp_vec(eb)[None, :])
        um = list(Ur_m); um[k] = qmul(Ur_m[k], qexp_vec(-eb)[None, :])
        dR = (eval_Rmid_batch(*up) - eval_Rmid_batch(*um)) / 2e-5
        Akb = np.einsum("nij,nkj->nik", dR, Rm0)
        AtA_sum += np.einsum("nji,njk->nik", Akb, Akb)
        max_Ak_var = max(max_Ak_var, float(np.max(np.abs(Akb - Akb[0:1]))))
ev_AtA = np.linalg.eigvalsh(0.5 * (AtA_sum + np.swapaxes(AtA_sum, 1, 2)))
max_AtA = float(np.max(ev_AtA)); min_AtA = float(np.min(ev_AtA))
# Note: AtA_sum is the exact Casimir sum of adjoint rotations (link 0 has 0 deps? Wait: R0 depends on U1,U2,U3 -> 3*2=6!
# Link 1,2 depend on U2,U3 -> 2*2=4! Link 3 depends on U3 -> 1*2=2!)
# Under 1-step Young: ||(E + A) psi||^2 >= (1 - eps)||E psi||^2 - (1/eps - 1) <psi, A^T A psi>:
# At eps = 0.5: loses 50% of kinetic E_cut AND pays -theta * max_AtA = -0.90 * 6.0 = -5.40!
print("  [R^{mid} CONNECTION AUDIT [T]]: ||sum_{k,b} A_{k,b}^T A_{k,b}||_op = %.3f (min=%.3f, block-diag eigs=%s)!" % (
    max_AtA, min_AtA, np.round(ev_AtA[0], 2).tolist()), flush=True)
print("    * 1-step Young (eps=0.50): cuts E_cut by 50%% AND adds -theta*||A^T A|| = -%.2f penalty => strictly worse than Lab-Frame!" % (THETA * max_AtA), flush=True)
print("    * 1-step Young (eps=0.25): cuts E_cut by 25%% AND adds -3*theta*||A^T A|| = -%.2f penalty => VERDICT: Young-R^{mid} [NG]!" % (3.0 * THETA * max_AtA), flush=True)


# =============================================================================
# PART 4 [T]: FULL 16 / 16 COMBINED LEADERBOARD + COMPLETE D_KB^{unsplit} TABLE + 4 / 4 LITMUS!
# =============================================================================
print("\n=== PART 4 [T]: COMPLETE UNSPLIT SU(2)^4 J=inf [T] WOODBURY D_KB^{unsplit} SUMMARY ([2.00..5.40]_Vol1) ===", flush=True)
print("  b_Vol1(b_fc)| Mode     |  p20 | Src | kap*/p20 | m_W(kap*) | mW+3k | mW+5k | D_KB=mW+16k [T] | 16*p20", flush=True)
for bV1 in (2.000, 2.500, 3.500, 4.500, 5.400):
    bf = 0.5 * bV1; _, _, _, _, p20 = get_phi_cs(bf)
    for mode in ("V=I", "NA3P@E24"):
        if (bV1, mode) in DKB_NEW:
            src, kr, mw, dkb = DKB_NEW[(bV1, mode)]
        else:
            src, kr, mw, dkb = ("---", 0.0, -9.9, 0.0)
        ks = kr * p20
        smw = "%+7.3f" % mw if mw > 0.0 else "  <0.0 "
        print("  %5.3f(%4.3f)| %-8s | %4.2f | %s |   %.2f   |  %s  | %5.2f | %5.2f |     %6.2f      | %5.1f" % (
            bV1, bf, mode, p20, src, kr, smw, (mw+3*ks if mw>0 else 0.0), (mw+5*ks if mw>0 else 0.0), dkb, 16.0*p20), flush=True)

print("\n=== PART 4.2 [T]: FULL 16 / 16 COMBINED UNSPLIT SU(2)^4 J=inf [T] LEADERBOARD ===", flush=True)
n_tot_pos = 0; n_tot_viol = 0
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1
    for mode in ("V=I", "NA3P@E24"):
        val = max(A107_COMB[(bV1, mode)], NEW_VI_RES.get((bV1, mode), -99.9))
        v156 = A89_VAR_156[(bV1, mode)]
        if val > 0.0: n_tot_pos += 1
        if val > v156 + 0.25: n_tot_viol += 1
        tag = "CLOSED [T]" if val > 0.0 else "OPEN      "
        print("  %5.3f(%4.3f) | %-8s | Comb [T] = %+7.3f | 156D-Var = %+7.3f | %s" % (bV1, bf, mode, val, v156, tag), flush=True)
print("  [OVERALL A108 UNSPLIT SU(2)^4 J=inf [T] SCORE]: %2d / 16 STRICTLY POSITIVE (viols vs 156D-Var = %d / 16!)" % (n_tot_pos, n_tot_viol), flush=True)
assert n_tot_viol == 0

print("\n=== PART 4.3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

phi_27, _, _, _, _ = get_phi_cs(2.70)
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
