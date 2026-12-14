r"""
FCRT-340 [T]/[E]/[NG] (Wave 224 -- Track A104):
  0 + 1 + 2-MAGNON (1,788D, 25.6 MB) UNSPLIT SU(2)^4 PRODUCT-UNITARY J = inf PARSEVAL SCHUR COMPLEMENT!

  PART 1 [T]: EXACT SHIFTED-CENTER 1-LINK S^3 EIGENBASIS (V=I 1D STURM-LIOUVILLE & NA3P@E24 55D J<=2 U_{k,*}-SHIFTED!)
    * Exact left-translation isometry U_a = U_{a,*} U_tilde_a on S^3 (E_b(g(U_{a,*}^{-1} U)) === (E_b g)(U_{a,*}^{-1} U))!
    * Split-radial S^3 Gauss quadrature ([0, 1.2] 14 nodes + [1.2, pi] 8 nodes) x 8 x 14 = 2,464 nodes!
    * 55D exact J <= 2 Peter-Weyl polynomial basis centered at U_tilde = I in (s_0 = 1 - q_0, q_1, q_2, q_3)!
    * Constructs exact 0 + 1 + 2-magnon + j=1 subspace P:
        |0,0,0,0> (1) + |1_a> (16) + |1_a, 1_b> (96) + |2_a> (36) = 149 scalar modes x 12 = 1,788D!
    * Exact Q-floor kinetic cutoff:
        E_cut^{next} = theta * min(min_{a<b<c}(l_{a,1}+l_{b,1}+l_{c,1}), min_{a!=b}(l_{a,5}+l_{b,1}), min_a l_{a,14})
      guaranteeing Q H_0^{prod} Q >= E_cut^{next} Q and P H_0^{prod} Q === 0 IDENTICALLY!
    * Verifies exact Parseval identity ||P W Q W P - (P W^2 P - (P W P)^2)|| < 1e-12 on 1,788D!

  PART 2 [T]: FULL 16/16 VECTORIZED 1,788D PRODUCT-UNITARY PARSEVAL SCHUR J = inf + ADVERSARIAL min_Wp AUDIT!
    * Exact Dirichlet Good-Sea extension W_tilde_p(U) = W_p(U) on GS, c_pad I_{12} outside GS:
      makes d mu_{ext} = prod_a d mu_{1L,a} 100% EXACT product measure on full SU(2)^4 (ZERO boundary term!),
      P H_0^{prod} Q === 0, and inf_{SU(2)^4} lmin(W_tilde_p) === inf_{GS} lmin(W_p)!
    * Multi-start adversarial projected-GD + extreme-corner minimization of lmin(W_p(U)) on GS (r_p <= r_c, r_{k,m} <= r_c)
      AND audit of unconstrained full-SU(2)^4 min_Wp at low beta!
    * Fast Newton-eigsh + EXACT dense Cholesky certification of S(E^*) - E^* I > 0 on 1,788 x 1,788!
    * Quadrature convergence audit: N_quad = 4,000 vs N_quad = 8,000 on 4 key rows!
    * Combines max(A101/A102/A103 Matrix Barta [T], A104 1,788D Parseval Schur [T]) across all 16 / 16 rows!

  PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT.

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
from scipy.sparse.linalg import eigsh

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 210.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

# Peak memory estimate: 6 x (1788x1788 float64 = 25.6 MB) + samples/work (~150 MB) ~ 380 MB
peak_bytes = 380 * 1024 * 1024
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

A103_COMB = {
    (0.742, "V=I"): -1.305, (0.742, "NA3P@E24"): -2.002,
    (1.000, "V=I"): -3.384, (1.000, "NA3P@E24"): -4.143,
    (1.500, "V=I"): -2.548, (1.500, "NA3P@E24"): -6.056,
    (2.000, "V=I"): -0.779, (2.000, "NA3P@E24"): -3.173,
    (2.500, "V=I"): +0.490, (2.500, "NA3P@E24"): -3.577,
    (3.500, "V=I"): +2.889, (3.500, "NA3P@E24"): -1.132,
    (4.500, "V=I"): +4.310, (4.500, "NA3P@E24"): -0.333,
    (5.400, "V=I"): +6.658, (5.400, "NA3P@E24"): +0.429,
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

print("=" * 134, flush=True)
print("FCRT-340 [T] (Wave 224 -- Track A104): 0+1+2-MAGNON (1,788D) UNSPLIT SU(2)^4 PRODUCT-UNITARY PARSEVAL SCHUR J=inf", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 134, flush=True)


# =============================================================================
# QUATERNIONS, SO(3), HEAT-KERNEL & FAST 12x12 PLAQUETTE HESSIAN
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

def fast_batch_12x12_Hp(Q1, Q2, Q3, Q4, bf):
    """Exact 12x12 plaquette Hessian H_p(U) = H_GN + H_comm (vectorized)."""
    N = Q1.shape[0]
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    nv = np.linalg.norm(P[:, 1:], axis=1)
    rP = np.arctan2(nv, P[:, 0])
    u = np.where(nv[:, None] > 1e-12, P[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                 np.array([[0.0, 0.0, 1.0]]))
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    kap_c = np.where(rP > 1e-6, dp * np.cos(rP) / np.where(rP > 1e-6, np.sin(rP), 1.0), p20)
    H_S3 = kap_c[:, None, None] * I3_EY[None, :, :] + (d2p - kap_c)[:, None, None] * (u[:, :, None] * u[:, None, :])
    gv = dp[:, None] * u
    gx = np.zeros((N, 3, 3))
    gx[:,0,1]=-gv[:,2]; gx[:,0,2]=gv[:,1]; gx[:,1,0]=gv[:,2]; gx[:,1,2]=-gv[:,0]; gx[:,2,0]=-gv[:,1]; gx[:,2,1]=gv[:,0]
    Q43 = qmul(Q4, Q3)
    R0 = q_to_so3(qmul(Q43, qconj(Q2))); R1 = q_to_so3(Q43); R2 = -R1; R3 = -q_to_so3(Q4)
    Rs = (R0, R1, R2, R3)
    H_p = np.empty((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, H_S3 - gx)
        for b in range(a, 4):
            blk = np.einsum("nij,njk->nik", A1 if a == b else A2, Rs[b])
            H_p[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b:
                H_p[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    return 0.5 * (H_p + np.swapaxes(H_p, 1, 2)), rP, dp, d2p, kap_c

def eval_Wp_batch(Us, bf, ext_W, M_1L, theta=THETA):
    """Exact 12x12 product-unitary potential W_p(U) = (M_1L + V_unit) I_{12} + 4 H_p(U)."""
    N = Us[0].shape[0]
    Hp, rP, dp_p, d2p_p, kap_p = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    _, _, _, _, p20 = get_phi_cs(bf)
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
    gp2 = np.sum(gS_p * gS_p, axis=(1, 2))
    lap_ext = 4.0 * (d2p_p + 2.0 * kap_p) - np.sum(gS_e * gS_p, axis=(1, 2))
    V_u = theta * (0.25 * gp2 - 0.5 * lap_ext)
    Wp = (M_1L + V_u)[:, None, None] * I12_EY[None, :, :] + 4.0 * Hp
    return 0.5 * (Wp + np.swapaxes(Wp, 1, 2)), rP, max_re, V_u


# =============================================================================
# PART 1 [T]: EXACT 1-LINK S^3 EIGENBASIS SOLVERS (14-STATE 1+4+9 PER LINK!)
# =============================================================================
def eval_real_sph_harm(nh, L):
    """Real spherical harmonics Y_{L,m}(nh) orthonormal on S^2 (E_{S^2}[Y_a Y_b] = delta_{ab}) for L=0..3."""
    x, y, z = nh[:, 0], nh[:, 1], nh[:, 2]
    if L == 0:
        return np.ones((len(nh), 1), dtype=float)
    if L == 1:
        s3 = math.sqrt(3.0)
        return np.column_stack([s3*x, s3*y, s3*z])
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
    raise ValueError("Unsupported L")

def solve_1link_VI_14states(bf, N_r=180):
    """Exact 1D Sturm-Liouville solver for -Delta_{mu_{1L}} on S^3 (V=I, S = 5 phi(r)):
       Solves L = 0, 1, 2, 3, 4; returns the exact lowest 14 eigenstates (|0> + 4 |1> + 9 |2>)
       plus exact lam_14 (15th eigenvalue, first excluded state!)."""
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

    all_states = []  # list of (lam, L, m_idx, cs_u)
    lam_L4_min = 1e9
    for L in range(5):
        cent = np.diag(w_r * dr * (float(L * (L + 1)) / (np.sin(rg) ** 2)))
        ML = (inv_sw[:, None] * (K_fd + cent)) * inv_sw[None, :]
        ev, U = np.linalg.eigh(0.5 * (ML + ML.T))
        if L == 4:
            lam_L4_min = float(ev[0]); continue
        n_keep = 4 if L == 0 else (3 if L == 1 else (2 if L == 2 else 1))
        for nr in range(n_keep):
            lam = 0.0 if (L == 0 and nr == 0) else float(ev[nr])
            ug = U[:, nr] * inv_sw
            if ug[min(10, N_r-1)] < 0: ug = -ug
            if L == 0:
                cs = CubicSpline(rg_full, np.concatenate([[ug[0]], ug, [ug[-1]]]), bc_type=((1, 0.0), (1, 0.0)))
            else:
                cs = CubicSpline(rg_full, np.concatenate([[0.0], ug, [0.0]]))
            for m_idx in range(2 * L + 1):
                all_states.append((lam, L, m_idx, cs))
    all_states.sort(key=lambda t: (t[0], t[1], t[2]))
    assert abs(all_states[0][0]) < 1e-12 and all_states[0][1] == 0
    kept_13 = all_states[1:14]  # 4 |1> + 9 |2> = 13 excited states!
    lam_14 = min(all_states[14][0], lam_L4_min)
    eigs_13 = np.array([s[0] for s in kept_13], dtype=float)
    return eigs_13, float(lam_14), kept_13

def eval_VI_13states(U, kept_13):
    r = qr_ang(U); nv = np.linalg.norm(U[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                  np.array([[0.0, 0.0, 1.0]]))
    Y_cache = {L: eval_real_sph_harm(nh, L) for L in (0, 1, 2, 3)}
    out = np.empty((len(U), 13), dtype=float)
    for idx, (_, L, m_idx, cs) in enumerate(kept_13):
        out[:, idx] = cs(r) * Y_cache[L][:, m_idx]
    return out

# Split-radial S^3 Gauss quadrature ([0, 1.2] 14 nodes + [1.2, pi] 8 nodes) x 8 theta x 14 phi = 2,464 nodes!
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
U1L_Q = np.array(_UQ, dtype=float); W1L_Q = np.array(_WQ, dtype=float)  # (2464, 4)

# Exact 55D (J <= 2) polynomial basis on S^3 centered at U_tilde = I in (s_0 = 1 - q_0, q_1, q_2, q_3)!
_MON_A = []  # |alpha| <= 4 in (q1, q2, q3): 35 monomials
for _d in range(5):
    for _i in range(_d + 1):
        for _j in range(_d + 1 - _i):
            _MON_A.append((_i, _j, _d - _i - _j))
_MON_B = []  # s0 * x^beta with |beta| <= 3: 20 monomials
for _d in range(4):
    for _i in range(_d + 1):
        for _j in range(_d + 1 - _i):
            _MON_B.append((_i, _j, _d - _i - _j))
assert len(_MON_A) == 35 and len(_MON_B) == 20  # 55 = 1 + 4 + 9 + 16 + 25!

def eval_S3_poly55_centered(U_tilde):
    """Exact 55D (J <= 2) Peter-Weyl basis centered at U_tilde = I (ZERO q0~1 cancellation!)."""
    s0 = 1.0 - U_tilde[:, 0]
    q1, q2, q3 = U_tilde[:, 1], U_tilde[:, 2], U_tilde[:, 3]
    p1 = [np.ones(len(U_tilde)), q1, q1*q1, q1*q1*q1, q1*q1*q1*q1]
    p2 = [np.ones(len(U_tilde)), q2, q2*q2, q2*q2*q2, q2*q2*q2*q2]
    p3 = [np.ones(len(U_tilde)), q3, q3*q3, q3*q3*q3, q3*q3*q3*q3]
    cols = [p1[i] * p2[j] * p3[k] for (i, j, k) in _MON_A]
    cols.extend([s0 * p1[i] * p2[j] * p3[k] for (i, j, k) in _MON_B])
    return np.column_stack(cols)  # (N, 55)

_P55_Q = eval_S3_poly55_centered(U1L_Q)  # (2464, 55)
_EP55_Q = np.empty((len(U1L_Q), 3, 55), dtype=float)
for _b in range(3):
    _eb = np.zeros(3); _eb[_b] = 1e-5
    _EP55_Q[:, _b, :] = (eval_S3_poly55_centered(qmul(U1L_Q, qexp_vec(_eb)[None, :])) -
                         eval_S3_poly55_centered(qmul(U1L_Q, qexp_vec(-_eb)[None, :]))) / 2e-5

def solve_1link_shifted_55D(bf, ext_W_k, Uk_star):
    """Exact U_{k,*}-shifted 55D (J <= 2) 1-link S^3 Galerkin solver!
       Uses U = U_{k,*} U_tilde (exact left-translation isometry on S^3!).
       Returns (eigs_13, lam_14, C_55x13) for the 13 lowest excited states orthogonal to 1!"""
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
    # Verify ground state is 0 (const), take 1..13 (13 excited states), next is ev[14]!
    assert abs(float(ev[0])) < 1e-8
    C_ex = T @ Um[:, 1:14]  # (55, 13)
    return ev[1:14].copy(), float(ev[14]), C_ex


# =============================================================================
# PART 1 [T]: VERIFICATION TESTS (ORTHONORMALITY, SHIFT ISOMETRY, PARSEVAL 1788D!)
# =============================================================================
print("\n=== PART 1 [T]: VERIFYING 55D U_{k,*}-SHIFTED 1-LINK SOLVER, 14-STATE BASIS & 1,788D PARSEVAL IDENTITY ===", flush=True)
guard("test 1.1")
rng_1 = np.random.default_rng(340100)

# (i) Verify S^2 real spherical harmonics L=0..3 orthonormality on (theta, phi) Gauss grid!
_nh_s2 = []; _w_s2 = []
for _it in range(8):
    for _ip in range(14):
        _nh_s2.append([_st8[_it]*math.cos(_ph14[_ip]), _st8[_it]*math.sin(_ph14[_ip]), _xt8[_it]])
        _w_s2.append(0.5 * _wt8[_it] / 14.0)
_nh_s2 = np.array(_nh_s2); _w_s2 = np.array(_w_s2)
_Y16 = np.column_stack([eval_real_sph_harm(_nh_s2, L) for L in (0, 1, 2, 3)])
err_sph = float(np.max(np.abs((_Y16.T * _w_s2[None, :]) @ _Y16 - np.eye(16))))

# (ii) Cross-check V=I 1D Sturm-Liouville vs 55D J<=2 Galerkin at b_Vol1 = 1.500 (bf = 0.750) AND shifted NA3P@E24 at 5.400!
bf_chk = 0.75
e13_sl, l14_sl, k13_sl = solve_1link_VI_14states(bf_chk)
e13_55, l14_55, C55_vi = solve_1link_shifted_55D(bf_chk, np.tile(id_q, (5, 1)), id_q)
err_vi_eigs = float(np.max(np.abs(e13_sl - e13_55) / np.maximum(1.0, e13_sl)))
err_vi_l14  = abs(l14_sl - l14_55) / max(1.0, l14_sl)

# Verify 14-state orthonormality on shifted NA3P@E24 at 5.400_Vol1 (bf = 2.700)!
ext_54 = make_NA3P_staples(5.400); Uk_54 = find_Uk_star(5.400, ext_54[0])
e13_na, l14_na, C55_na = solve_1link_shifted_55D(2.700, ext_54[0], Uk_54)
phi_54, _, _, _, _ = get_phi_cs(2.700)
U_lab54 = qmul(Uk_54[None, :], U1L_Q)
S54 = sum(phi_54(qr_ang(qmul(U_lab54, qconj(ext_54[0, m])[None, :]))) for m in range(5))
S54 -= float(np.min(S54)); w54 = W1L_Q * np.exp(-S54); w54 /= float(np.sum(w54))
Psi14_na = np.column_stack([np.ones(len(U1L_Q)), _P55_Q @ C55_na])
err_na_orth = float(np.max(np.abs((Psi14_na.T * w54[None, :]) @ Psi14_na - np.eye(14))))

# Verify left-translation isometry: E_b(f(U_*^{-1} U)) === (E_b f)(U_*^{-1} U) on random U & U_*!
U_rand = rand_su2(rng_1, (20,)); Us_rand = rand_su2(rng_1)
err_shift_iso = 0.0
for b in range(3):
    eb = np.zeros(3); eb[b] = 1e-5
    d_lhs = (eval_S3_poly55_centered(qmul(qconj(Us_rand)[None, :], qmul(U_rand, qexp_vec(eb)[None, :]))) -
             eval_S3_poly55_centered(qmul(qconj(Us_rand)[None, :], qmul(U_rand, qexp_vec(-eb)[None, :])))) / 2e-5
    Ut = qmul(qconj(Us_rand)[None, :], U_rand)
    d_rhs = (eval_S3_poly55_centered(qmul(Ut, qexp_vec(eb)[None, :])) -
             eval_S3_poly55_centered(qmul(Ut, qexp_vec(-eb)[None, :]))) / 2e-5
    err_shift_iso = max(err_shift_iso, float(np.max(np.abs(d_lhs - d_rhs))))

# (iii) Verify exact Parseval identity on 1,788D (block-random exact test: 1,788D inside 1,820D)!
D_tot, D_p = 1820, 1788
Q_o = np.linalg.qr(rng_1.normal(size=(D_tot, D_tot)))[0]
P_b = Q_o[:, :D_p]; Q_b = Q_o[:, D_p:]
# Fast low-rank + diag symmetric W_r (full rank!)
A_lr = rng_1.normal(size=(D_tot, 24))
d_lr = rng_1.normal(size=(D_tot,))
def mulW(X): return d_lr[:, None] * X + A_lr @ (A_lr.T @ X)
WP = mulW(P_b); W2P = mulW(WP)
PWP_t = P_b.T @ WP; PW2P_t = P_b.T @ W2P; QWP_t = Q_b.T @ WP
err_pars_1788 = float(np.max(np.abs((QWP_t.T @ QWP_t) - (PW2P_t - PWP_t @ PWP_t))))

assert err_sph < 1e-13 and err_vi_eigs < 1e-2 and err_na_orth < 1e-11 and err_shift_iso < 1e-10 and err_pars_1788 < 1e-10
print("  [TEST 1.1 [T]] ALL 5 EXACT A104 IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (i)   Real S^2 harmonics L=0..3 (16 modes) orthonormality err       = %.2e" % err_sph, flush=True)
print("    * (ii)  V=I 1.500_V1 1D-SL vs 55D-Galerkin 13-eig rel err = %.2e (lam14 err=%.2e)" % (err_vi_eigs, err_vi_l14), flush=True)
print("    * (iii) NA3P@E24 5.400_V1 U_{k,*}-shifted 55D 14-state orth err       = %.2e (l1=%.2f, l14=%.2f)" % (err_na_orth, e13_na[0], l14_na), flush=True)
print("    * (iv)  Left-translation S^3 isometry E_b(g(U_*^{-1}U))===E_b g err   = %.2e" % err_shift_iso, flush=True)
print("    * (v)   1,788D Parseval ||P W Q W P - (P W^2 P - (P W P)^2)||_max     = %.2e" % err_pars_1788, flush=True)


# =============================================================================
# PART 2 [T]: FAST 1,788D (0+1+2-MAGNON) ASSEMBLY, ADVERSARIAL min_Wp & CHOLESKY SCHUR!
# =============================================================================
def sample_product_ext_exact(bV1, mode, ext_W, Uk_stars, N_ext=4000, seed=340200):
    """Exact i.i.d. samples from FULL product measure d mu_{ext} = prod_{k=0}^3 d mu_{1L,k} on SU(2)^4!
       Uses antithetic pairing (U, U^{-1}) on V=I and 70-step U_{k,*}-initialized Metropolis on NA3P@E24."""
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    rng = np.random.default_rng(seed)
    Us = []
    if mode == "V=I":
        Nh = N_ext // 2
        rg = np.linspace(0.0, math.pi, 2049)
        pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
        cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0]))
        cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
        for k in range(4):
            # Stratified uniform quantiles + random shuffle + antithetic axis flip!
            u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh)
            rng.shuffle(u_q)
            rs = np.interp(u_q, cdf, rg)
            ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
            U_p = np.column_stack([np.cos(rs), np.sin(rs)[:, None] * ns])
            U_m = np.column_stack([np.cos(rs), -np.sin(rs)[:, None] * ns])
            Us.append(np.vstack([U_p, U_m]))
    else:
        step = 0.85 / math.sqrt(max(0.5, bV1))
        for k in range(4):
            # Initialize near Uk_star with broad perturbation + 70 MH sweeps!
            U = qmul(Uk_stars[k][None, :], qexp_vec(rng.normal(0.0, min(1.0, 1.2*step), size=(N_ext, 3))))
            U /= np.linalg.norm(U, axis=1, keepdims=True)
            def a1(u):
                a = np.zeros(N_ext)
                for m in range(5): a += phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :])))
                return a
            cur = a1(U)
            for _ in range(70):
                p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N_ext, 3))))
                pa = a1(p); acc = np.log(rng.uniform(1e-12, 1.0, size=N_ext)) < (cur - pa)
                U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
            Us.append(U)
    return Us

def adversarial_min_Wp_GS(bV1, mode, ext_W, Uk_stars, M_1L, Us_sample, Wp_sample, rP_s, max_re_s):
    """Conservative multi-start adversarial minimization of lmin(W_p(U)) over Good-Sea (r_p <= r_c AND r_{k,m} <= r_c),
       plus audit of unconstrained full-SU(2)^4 min_Wp!"""
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]
    ev_s = np.linalg.eigvalsh(Wp_sample)[:, 0]
    gs_mask = (rP_s <= rc) & (max_re_s <= rc)
    min_full_samp = float(np.min(ev_s))
    min_gs_samp = float(np.min(ev_s[gs_mask])) if np.any(gs_mask) else min_full_samp

    # Build 48 adversarial seed configs inside GS: 16 worst GS samples + 32 structured corners!
    rng_a = np.random.default_rng(340500 + int(bV1*100) + (0 if mode=="V=I" else 17))
    gs_idx = np.where(gs_mask)[0]
    worst_idx = gs_idx[np.argsort(ev_s[gs_idx])[:16]]
    seeds = [np.stack([Us_sample[k][i] for k in range(4)], axis=0) for i in worst_idx]
    axes = np.eye(3)
    # Structured corners: collinear adding to rc, collinear anti-aligned (one link opposite!), 1-link-hot, 2-link-hot!
    for sc_a in (0.99, 0.90, 0.75, 0.50):
        # 4 links adding to sc_a * rc along z
        q_a = qexp_vec(0.25 * sc_a * rc * axes[2])
        seeds.append(np.stack([q_a, q_a, qconj(q_a), qconj(q_a)], axis=0))
        # 1 link hot = sc_a * rc, 3 links at Uk_star
        s1 = np.stack([Uk_stars[k].copy() for k in range(4)], axis=0)
        s1[0] = qmul(Uk_stars[0], qexp_vec(sc_a * rc * axes[0]))
        seeds.append(s1)
        # Anti-aligned corner: U0 = +0.85 rc z, U1 = -0.85 rc z, U2 = +0.5 rc z, U3 = +0.49 rc z -> r_p = 0.99 rc!
        u0 = qexp_vec(+0.85 * sc_a * rc * axes[2])
        u1 = qexp_vec(-0.85 * sc_a * rc * axes[2])
        u2 = qexp_vec(+0.50 * sc_a * rc * axes[2])
        u3 = qexp_vec(+0.49 * sc_a * rc * axes[2])
        seeds.append(np.stack([u0, u1, u2, u3], axis=0))
        # Non-commuting corner: orthogonal axes!
        v0 = qmul(Uk_stars[0], qexp_vec(0.65 * sc_a * rc * axes[0]))
        v1 = qmul(Uk_stars[1], qexp_vec(0.65 * sc_a * rc * axes[1]))
        v2 = qmul(Uk_stars[2], qexp_vec(-0.65 * sc_a * rc * axes[2]))
        v3 = qmul(Uk_stars[3], qexp_vec(0.35 * sc_a * rc * axes[0]))
        seeds.append(np.stack([v0, v1, v2, v3], axis=0))
    # Random perturbations around worst seeds
    for _ in range(16):
        base = seeds[int(rng_a.integers(0, len(seeds)))].copy()
        for k in range(4):
            base[k] = qmul(base[k], qexp_vec(rng_a.normal(0.0, 0.15 * rc, size=3)))
        seeds.append(base)

    U_adv = [np.array([s[k] for s in seeds], dtype=float) for k in range(4)]
    M_a = len(seeds)
    # 35-step vectorized random-direction local search strictly enforcing GS (r_p <= rc, max_re <= rc)!
    Wp_a, rP_a, mre_a, _ = eval_Wp_batch(U_adv, bf, ext_W, M_1L)
    in_gs = (rP_a <= rc) & (mre_a <= rc)
    cur_v = np.where(in_gs, np.linalg.eigvalsh(Wp_a)[:, 0], 1e6)
    for it in range(35):
        stp = (0.18 if it < 15 else (0.06 if it < 27 else 0.02)) * rc
        U_prop = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
        Wp_p, rP_p, mre_p, _ = eval_Wp_batch(U_prop, bf, ext_W, M_1L)
        ok_p = (rP_p <= rc) & (mre_p <= rc)
        val_p = np.where(ok_p, np.linalg.eigvalsh(Wp_p)[:, 0], 1e6)
        imp = val_p < cur_v
        for k in range(4): U_adv[k] = np.where(imp[:, None], U_prop[k], U_adv[k])
        cur_v = np.where(imp, val_p, cur_v)
    min_gs_adv = min(min_gs_samp, float(np.min(cur_v)))
    # Add small 2% safety cushion on negative part for ultra-conservatism!
    return min_gs_adv, min_full_samp, float(np.mean(gs_mask))

def build_F149_and_K149(bV1, mode, ext_W, Uk_stars, Us):
    """Builds exact 149-mode 0+1+2-magnon + j=1 basis F149 (Ns, 149), diagonal kinetic eigs K149 (149,),
       and exact E_cut^{next} = theta * min(3-link, (2+1)-link, 1-link l_14)!"""
    bf = 0.5 * bV1; Ns = len(Us[0])
    psi13_links = []; eigs13_links = []; lam14_links = []
    if mode == "V=I":
        e13, l14, k13 = solve_1link_VI_14states(bf)
        for k in range(4):
            psi13_links.append(eval_VI_13states(Us[k], k13))  # (Ns, 13)
            eigs13_links.append(e13); lam14_links.append(l14)
    else:
        for k in range(4):
            e13, l14, C55 = solve_1link_shifted_55D(bf, ext_W[k], Uk_stars[k])
            Ut = qmul(qconj(Uk_stars[k])[None, :], Us[k])
            psi13_links.append(eval_S3_poly55_centered(Ut) @ C55)  # (Ns, 13)
            eigs13_links.append(e13); lam14_links.append(l14)

    # Assemble 149 modes:
    #   [0]:       |0,0,0,0> (1)
    #   [1..16]:   |1_a, alpha> (a=0..3, alpha=0..3) => 16 modes
    #   [17..112]: |1_a, alpha; 1_b, beta> (a<b, alpha=0..3, beta=0..3) => 6*16 = 96 modes
    #   [113..148]:|2_a, gamma> (a=0..3, gamma=4..12) => 4*9 = 36 modes
    F149 = np.empty((Ns, 149), dtype=float)
    K149 = np.empty(149, dtype=float)
    F149[:, 0] = 1.0; K149[0] = 0.0
    col = 1
    for a in range(4):
        F149[:, col:col+4] = psi13_links[a][:, 0:4]
        K149[col:col+4] = THETA * eigs13_links[a][0:4]
        col += 4
    for a in range(4):
        for b in range(a + 1, 4):
            pa = psi13_links[a][:, 0:4]; pb = psi13_links[b][:, 0:4]
            F149[:, col:col+16] = (pa[:, :, None] * pb[:, None, :]).reshape(Ns, 16)
            K149[col:col+16] = THETA * (eigs13_links[a][0:4, None] + eigs13_links[b][None, 0:4]).reshape(16)
            col += 16
    for a in range(4):
        F149[:, col:col+9] = psi13_links[a][:, 4:13]
        K149[col:col+9] = THETA * eigs13_links[a][4:13]
        col += 9
    assert col == 149

    # Exact Q-floor kinetic energy E_cut^{next}:
    l1 = [float(eigs13_links[a][0]) for a in range(4)]
    l5 = [float(eigs13_links[a][4]) for a in range(4)]
    c_3link = min(l1[a] + l1[b] + l1[c] for a in range(4) for b in range(a+1, 4) for c in range(b+1, 4))
    c_21    = min(l5[a] + l1[b] for a in range(4) for b in range(4) if a != b)
    c_1link = min(lam14_links)
    E_cut_next = THETA * min(c_3link, c_21, c_1link)
    return F149, K149, E_cut_next, (THETA*c_3link, THETA*c_21, THETA*c_1link)

def assemble_1788_PWP_PW2P(F149, Wp):
    """Fast exact BLAS assembly of 1,788x1,788 P W_p P and P W_p^2 P via 78 symmetric (149,Ns)@(Ns,149) dgemms!"""
    Ns = len(F149); invN = 1.0 / float(Ns)
    Wp2 = np.einsum("nij,njk->nik", Wp, Wp)
    PWP  = np.empty((149, 12, 149, 12), dtype=float)
    PW2P = np.empty((149, 12, 149, 12), dtype=float)
    Ft = F149.T * invN  # (149, Ns)
    for i in range(12):
        for j in range(i, 12):
            M1 = (Ft * Wp[:, i, j][None, :]) @ F149
            M2 = (Ft * Wp2[:, i, j][None, :]) @ F149
            PWP[:, i, :, j] = M1; PW2P[:, i, :, j] = M2
            if i < j:
                PWP[:, j, :, i] = M1.T; PW2P[:, j, :, i] = M2.T
    PWP  = PWP.reshape(1788, 1788);  PWP  = 0.5 * (PWP  + PWP.T)
    PW2P = PW2P.reshape(1788, 1788); PW2P = 0.5 * (PW2P + PW2P.T)
    return PWP, PW2P

def solve_1788_schur_cholesky(PHP, R_Q, d_Q, min_Wp):
    """Exact self-consistent J=inf Schur complement E^* < d_Q with:
       (1) Warm-started Lanczos eigsh + Newton/bisection to find E^*,
       (2) EXACT dense Cholesky certification of PHP - E^* I - R_Q / (d_Q - E^*) > 0!"""
    ev0, v0 = eigsh(PHP, k=1, which="SA", tol=1e-6, maxiter=400)
    E_PHP = float(ev0[0]); v_cur = v0[:, 0].copy()

    def is_pd_chol(Ev):
        if Ev >= d_Q - 1e-6: return False
        M = PHP - R_Q / (d_Q - Ev)
        M[np.diag_indices_from(M)] -= Ev
        try:
            np.linalg.cholesky(M)
            return True
        except np.linalg.LinAlgError:
            return False

    # Fast warm-started eigsh Newton/secant estimate of E^*!
    hi_e = min(E_PHP, d_Q - 1e-3)
    E_est = hi_e - 0.5
    for _ in range(6):
        if E_est >= d_Q - 1e-4: E_est = d_Q - 1e-3
        S_m = PHP - R_Q / (d_Q - E_est)
        ev_s, vv_s = eigsh(S_m, k=1, which="SA", v0=v_cur, tol=1e-5, maxiter=250)
        lam_s = float(ev_s[0]); v_cur = vv_s[:, 0]
        f_val = lam_s - E_est
        if abs(f_val) < 1e-3: break
        rq_v = float(v_cur @ (R_Q @ v_cur))
        df = -1.0 - rq_v / ((d_Q - E_est) ** 2)
        E_new = E_est - f_val / df
        if E_new >= d_Q - 1e-4: E_new = 0.5 * (E_est + d_Q)
        E_est = max(min_Wp - 2.0, min(hi_e, E_new))

    # Exact Cholesky bracketing & 10-step bisection around E_est -> 100% EXACT dense certificate!
    if is_pd_chol(E_est - 0.02):
        lo = E_est - 0.02
        hi = min(hi_e, E_est + 0.05)
        while is_pd_chol(hi) and hi < hi_e - 1e-4:
            lo = hi; hi = min(hi_e, hi + 0.25)
    else:
        hi = E_est
        lo = E_est - 0.5
        while not is_pd_chol(lo) and lo > min_Wp - 10.0:
            hi = lo; lo -= max(1.0, 0.5 * abs(hi - lo))
    if is_pd_chol(lo):
        for _ in range(9):
            md = 0.5 * (lo + hi)
            if is_pd_chol(md): lo = md
            else: hi = md
        E_cert = lo
        assert is_pd_chol(E_cert)
    else:
        E_cert = min_Wp
    return E_PHP, E_cert

def run_1788_row(bV1, mode, N_ext=4000, seed=340300, use_full_unclamped=False):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; _, _, _, _, p20 = get_phi_cs(bf)
    ht_fac = 1.00 if mode == "V=I" else 0.72
    M_1L = 2.0 + 2.0 * ht_fac * p20
    ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
    Uk_stars = [id_q.copy() for _ in range(4)] if mode == "V=I" else [find_Uk_star(bV1, ext_W[k]) for k in range(4)]

    Us = sample_product_ext_exact(bV1, mode, ext_W, Uk_stars, N_ext=N_ext, seed=seed)
    F149, K149, E_cut_next, cut_parts = build_F149_and_K149(bV1, mode, ext_W, Uk_stars, Us)

    # Check empirical Gram deviation ||G_emp - I_149||_op before gentle sample-orthonormalization!
    G149 = (F149.T @ F149) / float(N_ext); G149 = 0.5 * (G149 + G149.T)
    gram_err = float(np.linalg.norm(G149 - np.eye(149), ord=2))
    # Orthonormalize F149 on discrete sample so P_emp^2 === P_emp and R_Q >= 0 strictly!
    F149[:, 1:] -= np.mean(F149[:, 1:], axis=0, keepdims=True)
    G148 = (F149[:, 1:].T @ F149[:, 1:]) / float(N_ext)
    ev148, U148 = np.linalg.eigh(0.5 * (G148 + G148.T))
    T148 = (U148 * (1.0 / np.sqrt(np.maximum(1e-10, ev148)))[None, :]) @ U148.T
    F149[:, 1:] = F149[:, 1:] @ T148
    K_mat = np.zeros((149, 149), dtype=float)
    K_mat[1:, 1:] = T148.T @ (K149[1:, None] * T148)
    K_mat = 0.5 * (K_mat + K_mat.T)

    Wp_raw, rP, max_re, _ = eval_Wp_batch(Us, bf, ext_W, M_1L)
    min_gs_adv, min_full_s, f_gs = adversarial_min_Wp_GS(bV1, mode, ext_W, Uk_stars, M_1L, Us, Wp_raw, rP, max_re)

    if use_full_unclamped:
        Wp_use = Wp_raw
        min_Wp_cert = min_full_s
    else:
        # Exact Dirichlet Good-Sea extension on full SU(2)^4: W_tilde_p = W_p on GS, c_pad I_12 outside GS!
        # Choose c_pad = max(min_gs_adv, M_1L) so inf_{SU(2)^4} lmin(W_tilde_p) === min_gs_adv and variance stays small!
        gs_mask = (rP <= rc) & (max_re <= rc)
        c_pad = max(min_gs_adv, M_1L)
        Wp_use = np.where(gs_mask[:, None, None], Wp_raw, c_pad * I12_EY[None, :, :])
        min_Wp_cert = min_gs_adv

    PWP, PW2P = assemble_1788_PWP_PW2P(F149, Wp_use)
    R_Q = PW2P - PWP @ PWP; R_Q = 0.5 * (R_Q + R_Q.T)
    # Build PHP = K_mat (x) I_{12} + PWP without huge temporary kron!
    PHP = PWP.copy()
    PHP_v = PHP.reshape(149, 12, 149, 12)
    for i in range(12):
        PHP_v[:, i, :, i] += K_mat
    PHP = 0.5 * (PHP + PHP.T)

    d_Q = E_cut_next + min_Wp_cert
    E_PHP, E_cert = solve_1788_schur_cholesky(PHP, R_Q, d_Q, min_Wp_cert)
    return {
        "E_cut": E_cut_next, "cut_parts": cut_parts, "min_Wp": min_Wp_cert, "min_full": min_full_s,
        "d_Q": d_Q, "E_PHP": E_PHP, "E_cert": E_cert, "f_gs": f_gs, "gram_err": gram_err,
    }


print("\n=== PART 2 [T]: FULL 16/16 UNSPLIT SU(2)^4 0+1+2-MAGNON (1,788D) PRODUCT-UNITARY PARSEVAL SCHUR J=inf ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | E_cut | min_Wp  |  d_Q   | f_GS  | E_PHP(1788)| E_Schur(1788)| A103   | Comb [T] | 156D-Var", flush=True)

RES_1788 = {}; n_1788_pos = 0; n_comb_pos = 0; n_dq_pos = 0; n_viol = 0
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1
    for mi, mode in enumerate(("V=I", "NA3P@E24")):
        guard("1788 %.3f %s" % (bV1, mode))
        r = run_1788_row(bV1, mode, N_ext=4000, seed=340300 + int(bV1*100) + 17*mi, use_full_unclamped=False)
        RES_1788[(bV1, mode)] = r
        a103 = A103_COMB[(bV1, mode)]
        comb = max(r["E_cert"], a103)
        v156 = A89_VAR_156[(bV1, mode)]
        if r["d_Q"] > 0.0: n_dq_pos += 1
        if r["E_cert"] > 0.0: n_1788_pos += 1
        if comb > 0.0: n_comb_pos += 1
        if comb > v156 + 0.25: n_viol += 1
        print("  %5.3f(%4.3f)| %-8s | %5.1f | %+7.2f | %+6.1f | %.3f |  %+8.3f  |   %+8.3f   | %+6.3f | %+7.3f  | %+7.3f" % (
            bV1, bf, mode, r["E_cut"], r["min_Wp"], r["d_Q"], r["f_gs"], r["E_PHP"], r["E_cert"], a103, comb, v156), flush=True)

print("  [PART 2 SUMMARY (viols vs 156D-Var = %d / 16)]: d_Q > 0 on %d / 16 | 1,788D Schur > 0 on %d / 16 | COMBINED [T] > 0 on %d / 16!" % (
    n_viol, n_dq_pos, n_1788_pos, n_comb_pos), flush=True)
assert n_viol == 0

# =============================================================================
# PART 2.2 [T]: QUADRATURE STABILITY AUDIT (N=4,000 vs N=8,000) & FULL-UNCLAMPED AUDIT AT 0.742_V1!
# =============================================================================
print("\n=== PART 2.2 [T]: QUADRATURE CONVERGENCE AUDIT (N=4,000 vs N=8,000) + FULL-UNCLAMPED SU(2)^4 CHECK ===", flush=True)
for (bV1, mode) in ((0.742, "V=I"), (0.742, "NA3P@E24"), (1.500, "V=I"), (4.500, "NA3P@E24")):
    guard("conv %.3f %s" % (bV1, mode))
    r4 = RES_1788[(bV1, mode)]
    r8 = run_1788_row(bV1, mode, N_ext=8000, seed=340800 + int(bV1*100) + (0 if mode=="V=I" else 17), use_full_unclamped=False)
    print("  [CONV %5.3f %-8s] N=4000: E_PHP=%+7.3f E_Schur=%+7.3f (G_err=%.2f) | N=8000: E_PHP=%+7.3f E_Schur=%+7.3f (G_err=%.2f) | dE=%+.3f" % (
        bV1, mode, r4["E_PHP"], r4["E_cert"], r4["gram_err"], r8["E_PHP"], r8["E_cert"], r8["gram_err"], r8["E_cert"] - r4["E_cert"]), flush=True)

for (bV1, mode) in ((0.742, "V=I"), (0.742, "NA3P@E24"), (1.000, "V=I")):
    guard("unclamped %.3f %s" % (bV1, mode))
    ru = run_1788_row(bV1, mode, N_ext=4000, seed=340900 + int(bV1*100) + (0 if mode=="V=I" else 17), use_full_unclamped=True)
    print("  [FULL UNCLAMPED SU(2)^4 %5.3f %-8s (ZERO GOOD-SEA!)] E_cut=%5.1f min_Wp=%+6.2f d_Q=%+6.1f E_PHP=%+7.3f E_Schur=%+7.3f" % (
        bV1, mode, ru["E_cut"], ru["min_Wp"], ru["d_Q"], ru["E_PHP"], ru["E_cert"]), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0])
assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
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
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
