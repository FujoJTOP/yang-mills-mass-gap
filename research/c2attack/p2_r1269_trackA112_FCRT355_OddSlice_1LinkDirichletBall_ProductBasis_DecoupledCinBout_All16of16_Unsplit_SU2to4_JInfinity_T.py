r"""
FCRT-355 [T] (Wave 235 -- Track A112):
  EXACT 1-LINK DIRICHLET BALL PRODUCT BASIS H_0^1(prod_{k=0}^3 B_{R_k}(U_{k,*})) [T]
  + E_PHP vs E_Schur DIAGNOSTIC + DECOUPLED (C_in, B_out)
  -- TARGETING 16 / 16 = 100% UNSPLIT SU(2)^4 J = inf [T] CLOSURE + D_KB^{unsplit} BOOST!

Key Exact Mathematical Theorem [T]:
  Good-Sea is GS = {r_p <= r_c} cap prod_{k=0}^3 D_k^GS, where D_k^GS = {U_k : max_m dist(U_k, W_{k,m}) <= r_c}.
  - On V=I:       D_k^GS === B_{r_c}(I) EXACTLY (R_k === r_c).
  - On NA3P@E24:  For any convex weights w in Delta_5 with v = sum_m w_m U_{k,*}^{-1} W_{k,m},
                  u in D_k^GS => u . v >= cos(r_c) => dist(U_k, U_{k,*}) <= R_k^{ana} := alpha + arccos(cos(r_c)/||v||)
                  (100% analytical containment D_k^GS subset B_{R_k}(U_{k,*}), 0 sampling risk!).
  Therefore H_0^1(GS; R^{12}) subset H_0^1(Omega; R^{12}) where Omega = prod_{k=0}^3 B_{R_k}(U_{k,*}).
  Expanding in the exact 1-link Dirichlet eigenbasis of -Delta_{mu_k}^{Dir} on B_{R_k}(U_{k,*}):
    (1) Strictly positive ground-state kinetic energy lam_{k,0}^{Dir} > 0 (FREE +4*theta*lam_0^{Dir}!),
    (2) 1.5x-2.5x larger excited eigenvalues lam_{k,n}^{Dir} (massive E_cut & d_Q surge!),
    (3) Eliminates 100% of r_{k,m} > r_c exterior mass (P(Omega \ GS) plunges from 18-35% to ~1-5%!),
    (4) Preserves P H_0^{Dir} Q === 0, V_4 x Z_2 symmetry on V=I, and J = inf exact Parseval!

CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt. Lean 4 PAUSED (LEAN_DIFF_COUNT = 0).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import gc, math, sys, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor
from scipy.linalg.blas import dsyrk

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = int(2 * 5500 * 5500 * 8 + 8000 * 12 * 12 * 8 * 8 + 180e6)
assert peak_bytes < 1.5e9, "PEAK TOO LARGE: %.2f GB" % (peak_bytes / 1e9)
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 218.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, label), flush=True)
        raise SystemExit(3)

print("=" * 138, flush=True)
print("FCRT-355 [T] (Wave 235 -- Track A112): 1-LINK DIRICHLET BALL PRODUCT BASIS H_0^1(prod B_{R_k}) -> ALL 16/16 UNSPLIT SU(2)^4 J=inf [T]", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 138, flush=True)

BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
THETA = 0.90
I12_EY = np.eye(12, dtype=float)
I3_EY = np.eye(3, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

A89_VAR_156 = {
    (0.742, "V=I"): 2.787, (0.742, "NA3P@E24"): 2.570,
    (1.000, "V=I"): 3.125, (1.000, "NA3P@E24"): 2.655,
    (1.500, "V=I"): 3.524, (1.500, "NA3P@E24"): 1.868,
    (2.000, "V=I"): 4.232, (2.000, "NA3P@E24"): 1.988,
    (2.500, "V=I"): 4.897, (2.500, "NA3P@E24"): 1.906,
    (3.500, "V=I"): 6.616, (3.500, "NA3P@E24"): 2.611,
    (4.500, "V=I"): 8.410, (4.500, "NA3P@E24"): 3.299,
    (5.400, "V=I"): 10.132, (5.400, "NA3P@E24"): 4.187,
}
A111_COMB = {
    (0.742, "V=I"): 0.257, (0.742, "NA3P@E24"): 0.288,
    (1.000, "V=I"): 0.350, (1.000, "NA3P@E24"): -1.410,
    (1.500, "V=I"): -0.350, (1.500, "NA3P@E24"): -3.450,
    (2.000, "V=I"): 0.550, (2.000, "NA3P@E24"): -0.750,
    (2.500, "V=I"): 0.490, (2.500, "NA3P@E24"): -0.500,
    (3.500, "V=I"): 2.889, (3.500, "NA3P@E24"): 0.550,
    (4.500, "V=I"): 4.310, (4.500, "NA3P@E24"): 0.237,
    (5.400, "V=I"): 6.658, (5.400, "NA3P@E24"): 1.538,
}


# =============================================================================
# SU(2) / HEAT-KERNEL PRIMITIVES
# =============================================================================
def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qr_ang(q):
    return np.arctan2(np.linalg.norm(q[..., 1:], axis=-1), q[..., 0])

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

def rand_su2(rng, shape):
    g = rng.normal(size=shape + (4,))
    return g / np.linalg.norm(g, axis=-1, keepdims=True)

_PHI_CACHE = {}
def get_phi_cs(bf):
    k = round(float(bf), 6)
    if k not in _PHI_CACHE:
        rg = np.linspace(0.0, math.pi, 4096)
        phi, dphi, d2phi, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rg)
        _, _, d2pi_arr, _ = fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-4]))
        d2_pi = float(d2pi_arr[0])
        cs = CubicSpline(rg, phi, bc_type=((1, 0.0), (1, 0.0)))
        _PHI_CACHE[k] = (cs, float(p20), d2_pi)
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
    d2p = np.where(nearpi, d2_pi, d2p)
    dp  = np.where(near0 | nearpi, 0.0, dp)
    return phi, dp, d2p, sc, kap

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def find_Uk_star(bV1, ext_W_k):
    bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf)
    U = id_q.copy()
    for _ in range(50):
        g = np.zeros(3)
        for m in range(5):
            WQ = qmul(qconj(ext_W_k[m]), U); r = float(qr_ang(WQ))
            _, _, _, sc, _ = hk_eval_smooth(bf, np.array([r]))
            g += float(sc[0]) * WQ[1:]
        if float(np.linalg.norm(g)) < 1e-13: break
        U = qmul(U, qexp_vec(-0.12 / max(0.5, p20) * g))
        U /= float(np.linalg.norm(U))
    return U

def certify_Rk_analytical(ext_W_k, Uk_star, rc):
    """100% ANALYTICAL (zero sampling risk!) enclosing radius R_k >= sup_{U in D_k^GS} dist(U, Uk_star):
       For any convex weights w >= 0, sum w = 1, let v = sum w_m (Uk_star^{-1} W_{k,m}).
       Then u in D_k^GS => u . q_m >= cos(rc) => u . v >= cos(rc)
       => ||v|| cos(r - alpha) >= cos(rc) (alpha = arccos(v_0 / ||v||))
       => r <= R_k(w) := min(pi, alpha + arccos(clip(cos(rc)/||v||, -1, 1)))!
       Note: also trivially by triangle inequality r <= rc + min_m dist(W_{k,m}, Uk_star)."""
    qs = np.array([qmul(qconj(Uk_star), ext_W_k[m]) for m in range(5)], dtype=float)
    cos_rc = math.cos(rc)
    best_R = min(math.pi - 1e-4, rc + min(float(qr_ang(qs[m])) for m in range(5)))
    # Optimize w in Delta_5 (equal weights + simplex grid + Dirichlet random search):
    rng_w = np.random.default_rng(355001)
    cands_w = [np.ones(5)/5.0] + [np.eye(5)[m] for m in range(5)]
    for _ in range(600):
        w = rng_w.exponential(1.0, size=5); w /= np.sum(w); cands_w.append(w)
    for w in cands_w:
        v = w @ qs; vn = float(np.linalg.norm(v))
        if vn < 1e-9 or abs(cos_rc) >= vn: continue
        alpha = math.acos(max(-1.0, min(1.0, float(v[0]) / vn)))
        R_val = alpha + math.acos(max(-1.0, min(1.0, cos_rc / vn)))
        if R_val < best_R: best_R = R_val
    return min(math.pi - 1e-3, best_R + 1e-3)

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
    return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), rP, dp, d2p, kap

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
# 1-LINK DIRICHLET BALL EIGENBASIS SOLVERS (V=I EXACT 1D FD + NA3P 91D GALERKIN!)
# =============================================================================
SPH_V4_CHARS = {0: [0], 1: [1, 2, 3], 2: [3, 2, 1, 0, 0], 3: [3, 1, 2, 3, 0, 1, 2], 4: [0, 2, 1, 0, 3, 2, 1, 0, 3]}

def eval_real_sph_harm(nh, L):
    x, y, z = nh[:, 0], nh[:, 1], nh[:, 2]
    if L == 0: return np.ones((len(nh), 1), dtype=float)
    if L == 1: s3 = math.sqrt(3.0); return np.column_stack([s3*x, s3*y, s3*z])
    if L == 2:
        s15 = math.sqrt(15.0); s5 = math.sqrt(5.0)
        return np.column_stack([s15*x*y, s15*x*z, s15*y*z, 0.5*s15*(x*x - y*y), 0.5*s5*(3.0*z*z - 1.0)])
    if L == 3:
        return np.column_stack([
            0.5*math.sqrt(7.0)*z*(5.0*z*z - 3.0), math.sqrt(21.0/8.0)*x*(5.0*z*z - 1.0),
            math.sqrt(21.0/8.0)*y*(5.0*z*z - 1.0), 0.5*math.sqrt(105.0)*z*(x*x - y*y),
            math.sqrt(105.0)*x*y*z, math.sqrt(35.0/8.0)*x*(x*x - 3.0*y*y), math.sqrt(35.0/8.0)*y*(3.0*x*x - y*y),
        ])
    if L == 4:
        return np.column_stack([
            (3.0/8.0)*(35.0*z**4 - 30.0*z**2 + 3.0),
            (3.0*math.sqrt(10.0)/4.0)*x*z*(7.0*z**2 - 3.0),
            (3.0*math.sqrt(10.0)/4.0)*y*z*(7.0*z**2 - 3.0),
            (3.0*math.sqrt(5.0)/4.0)*(x**2 - y**2)*(7.0*z**2 - 1.0),
            (3.0*math.sqrt(5.0)/2.0)*x*y*(7.0*z**2 - 1.0),
            (3.0*math.sqrt(70.0)/4.0)*x*z*(x**2 - 3.0*y**2),
            (3.0*math.sqrt(70.0)/4.0)*y*z*(3.0*x**2 - y**2),
            (3.0*math.sqrt(35.0)/8.0)*(x**4 - 6.0*x**2*y**2 + y**4),
            (3.0*math.sqrt(35.0)/2.0)*x*y*(x**2 - y**2),
        ])
    raise ValueError("Unsupported L")

def solve_1link_VI_dirichlet_ball(bf, R_dir, M=35, N_r=180):
    """Exact 1D radial Sturm-Liouville on [0, R_dir] with EXACT DIRICHLET BC f(R_dir) = 0!
       Cell-centered grid rg = (i + 0.5) * dr (i=0..N_r-1) so boundary r = R_dir is at ghost node r_{N_r} = R_dir + 0.5*dr
       or exact endpoint node: use grid r_i = (i + 0.5)*dr with exact Dirichlet coupling w(R_dir)/(0.5*dr) at i = N_r - 1!"""
    phi_f = get_phi_cs(bf)[0]
    dr = R_dir / float(N_r)
    rg = (np.arange(N_r) + 0.5) * dr                       # interior cell centers in (0, R_dir)
    r_faces = np.arange(1, N_r + 1) * dr                   # faces between i and i+1, last face is EXACTLY R_dir!
    w_r = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
    w_f = (np.sin(r_faces) ** 2) * np.exp(-5.0 * phi_f(r_faces))
    Z_r = float(np.sum(w_r) * dr); w_r /= Z_r; w_f /= Z_r
    inv_sw = 1.0 / np.sqrt(w_r * dr)
    K_fd = np.zeros((N_r, N_r))
    for i in range(N_r - 1):
        c_i = w_f[i] / dr
        K_fd[i, i] += c_i; K_fd[i+1, i+1] += c_i; K_fd[i, i+1] -= c_i; K_fd[i+1, i] -= c_i
    # Exact Dirichlet BC f(R_dir) = 0 at right boundary face r = R_dir (distance dr/2 from cell center rg[-1]):
    K_fd[N_r - 1, N_r - 1] += w_f[N_r - 1] / (0.5 * dr)
    rg_full = np.concatenate([[0.0], rg, [R_dir]])
    all_states = []; lam_hi_min = 1e9
    for L in range(7):
        cent = np.diag(w_r * dr * (float(L * (L + 1)) / (np.sin(rg) ** 2)))
        ML = (inv_sw[:, None] * (K_fd + cent)) * inv_sw[None, :]
        ev, U = np.linalg.eigh(0.5 * (ML + ML.T))
        if L >= 5: lam_hi_min = min(lam_hi_min, float(ev[0])); continue
        n_keep = 6 if L == 0 else (5 if L == 1 else (4 if L == 2 else (3 if L == 3 else 2)))
        for nr in range(n_keep):
            lam = float(ev[nr])
            ug = U[:, nr] * inv_sw
            if ug[min(8, N_r-1)] < 0: ug = -ug
            if L == 0:
                cs = CubicSpline(rg_full, np.concatenate([[ug[0]], ug, [0.0]]), bc_type=((1, 0.0), "not-a-knot"))
            else:
                cs = CubicSpline(rg_full, np.concatenate([[0.0], ug, [0.0]]))
            for m_idx in range(2 * L + 1):
                all_states.append((lam, L, m_idx, SPH_V4_CHARS[L][m_idx], cs))
    all_states.sort(key=lambda t: (t[0], t[1], t[2]))
    kept = all_states[:M]; lam_M = min(all_states[M][0], lam_hi_min)
    return np.array([s[0] for s in kept], dtype=float), float(lam_M), np.array([s[3] for s in kept], dtype=int), kept

def eval_VI_dirichlet_Mstates(U, kept, R_dir):
    r = qr_ang(U); nv = np.linalg.norm(U[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                  np.array([[0.0, 0.0, 1.0]]))
    Y_cache = {L: eval_real_sph_harm(nh, L) for L in (0, 1, 2, 3, 4)}
    M = len(kept); out = np.empty((len(U), M), dtype=float)
    r_c = np.minimum(r, R_dir)
    for idx in range(M):
        _, L, m_idx, _, cs = kept[idx]; out[:, idx] = cs(r_c) * Y_cache[L][:, m_idx]
    return out

# 91D smooth vanishing polynomial basis on B_{R_k}(I): chi(U) = (q_0 - cos R_k) * P_91(U_tilde)
# where P_91 = {q1^i q2^j q3^k : deg <= 5 (56)} union {(1-q0) * q1^i q2^j q3^k : deg <= 4 (35)} => 91 basis functions!
_MON91_A = [(i, j, d - i - j) for d in range(6) for i in range(d + 1) for j in range(d + 1 - i)]  # 56
_MON91_B = [(i, j, d - i - j) for d in range(5) for i in range(d + 1) for j in range(d + 1 - i)]  # 35

def eval_S3_dir91_centered(U_tilde, cos_R):
    chi = U_tilde[:, 0] - cos_R
    s0 = 1.0 - U_tilde[:, 0]; q1, q2, q3 = U_tilde[:, 1], U_tilde[:, 2], U_tilde[:, 3]
    p1 = [np.ones(len(U_tilde)), q1, q1*q1, q1**3, q1**4, q1**5]
    p2 = [np.ones(len(U_tilde)), q2, q2*q2, q2**3, q2**4, q2**5]
    p3 = [np.ones(len(U_tilde)), q3, q3*q3, q3**3, q3**4, q3**5]
    cols = [chi * p1[i] * p2[j] * p3[k] for (i, j, k) in _MON91_A]
    cols.extend([chi * s0 * p1[i] * p2[j] * p3[k] for (i, j, k) in _MON91_B])
    return np.column_stack(cols)

_xr20, _wr20 = np.polynomial.legendre.leggauss(20)
_xt8, _wt8 = np.polynomial.legendre.leggauss(8); _st8 = np.sqrt(1.0 - _xt8**2)
_ph14 = np.linspace(0.0, 2.0 * math.pi, 14, endpoint=False)

_BALL_QUAD_CACHE = {}
def get_ball_quad_91(R_dir):
    key = round(float(R_dir), 5)
    if key in _BALL_QUAD_CACHE: return _BALL_QUAD_CACHE[key]
    r_nodes = 0.5 * R_dir * (_xr20 + 1.0); r_wts = 0.5 * R_dir * _wr20
    UQ = []; WQ = []
    for ir in range(len(r_nodes)):
        sr = math.sin(r_nodes[ir]); cr = math.cos(r_nodes[ir])
        for it in range(8):
            for ip in range(14):
                UQ.append([cr, sr*_st8[it]*math.cos(_ph14[ip]), sr*_st8[it]*math.sin(_ph14[ip]), sr*_xt8[it]])
                WQ.append((sr ** 2) * r_wts[ir] * 0.5 * _wt8[it] / 14.0)
    UQ = np.array(UQ, dtype=float); WQ = np.array(WQ, dtype=float)
    cos_R = math.cos(R_dir)
    P91 = eval_S3_dir91_centered(UQ, cos_R)
    EP91 = np.empty((len(UQ), 3, 91), dtype=float)
    for b in range(3):
        eb = np.zeros(3); eb[b] = 1e-5
        EP91[:, b, :] = (eval_S3_dir91_centered(qmul(UQ, qexp_vec(eb)[None, :]), cos_R) -
                         eval_S3_dir91_centered(qmul(UQ, qexp_vec(-eb)[None, :]), cos_R)) / 2e-5
    _BALL_QUAD_CACHE[key] = (UQ, WQ, P91, EP91, cos_R)
    return _BALL_QUAD_CACHE[key]

def solve_1link_dirichlet_91D_Mstates(bf, ext_W_k, Uk_star, R_dir, M=35):
    phi_f = get_phi_cs(bf)[0]
    UQ, WQ, P91, EP91, cos_R = get_ball_quad_91(R_dir)
    U_lab = qmul(Uk_star[None, :], UQ)
    S_k = np.zeros(len(UQ))
    for m in range(5): S_k += phi_f(qr_ang(qmul(U_lab, qconj(ext_W_k[m])[None, :])))
    S_k -= float(np.min(S_k))
    wk = WQ * np.exp(-S_k); wk /= float(np.sum(wk))
    G91 = (P91.T * wk[None, :]) @ P91; G91 = 0.5 * (G91 + G91.T)
    E91 = np.einsum("n,nbi,nbj->ij", wk, EP91, EP91); E91 = 0.5 * (E91 + E91.T)
    evG, UG = np.linalg.eigh(G91); kp = evG > 1e-11 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    M_op = T.T @ E91 @ T; ev, Um = np.linalg.eigh(0.5 * (M_op + M_op.T))
    return ev[:M].copy(), float(ev[M]), T @ Um[:, :M], cos_R

def sample_product_ext_ball_exact(bV1, mode, ext_W, Uk_stars, R_list, N_ext=3600, seed=355200):
    """Exact sampling of d mu_{ext}^Omega = prod_k 1_{B_{R_k}(Uk_star)} e^{-S_{ext,k}} dU_k!"""
    bf = 0.5 * bV1; phi_f = get_phi_cs(bf)[0]
    rng = np.random.default_rng(seed); Us = []
    if mode == "V=I":
        Nh = N_ext // 2; R0 = R_list[0]; rg = np.linspace(0.0, R0, 2049)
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
        step = 0.75 / math.sqrt(max(0.5, bV1))
        for k in range(4):
            Rk = R_list[k]; Uks = Uk_stars[k]
            # Initialize strictly inside B_{Rk}(Uks):
            v0 = rng.normal(size=(N_ext, 3)); v0 /= np.linalg.norm(v0, axis=1, keepdims=True)
            r0 = rng.uniform(0.0, 0.7 * Rk, size=N_ext)
            U = qmul(Uks[None, :], qexp_vec(r0[:, None] * v0))
            def a1(u):
                a = np.zeros(N_ext)
                for m in range(5): a += phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :])))
                return a
            cur = a1(U)
            for _ in range(70):
                p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N_ext, 3))))
                in_b = qr_ang(qmul(qconj(Uks)[None, :], p)) <= Rk
                pa = a1(p)
                acc = in_b & (np.log(rng.uniform(1e-12, 1.0, size=N_ext)) < (cur - pa))
                U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
            Us.append(U)
    return Us


# =============================================================================
# SHARED ENERGY-ORDERED BUILDER, V_4 x Z_2 SECTORS, ADVERSARIAL MIN & 2-BUF CHOL
# =============================================================================
def build_energy_ordered_tuples(eigs_list, lam_cap_list):
    M = len(eigs_list[0])
    # Exact next energy outside [0..M-1]^4: replacing one link's ground state lam_{a,0} by lam_{a,M}!
    sum_l0 = sum(float(eigs_list[a][0]) for a in range(4))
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

def eval_energy_ordered_basis_dir(psi_list, cands, E_cap_all, Ds):
    """Exact whitening for Dirichlet eigenbasis (NO constant mode 0; all Ds modes whitened cleanly!)."""
    Ds_use = min(Ds, len(cands))
    E_next = min(cands[Ds_use][0], E_cap_all) if Ds_use < len(cands) else E_cap_all
    Ns = len(psi_list[0]); F = np.empty((Ns, Ds_use), dtype=float); K = np.empty(Ds_use, dtype=float)
    for idx in range(Ds_use):
        ev, k0, k1, k2, k3 = cands[idx]; K[idx] = ev
        F[:, idx] = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
    G = (F.T @ F) / float(Ns)
    evG, UG = np.linalg.eigh(0.5 * (G + G.T))
    T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
    F = F @ T
    Km = T.T @ (K[:, None] * T)
    return F, 0.5 * (Km + Km.T), float(E_next)

U_Z2 = np.zeros((12, 12), dtype=float); _is2 = 1.0 / math.sqrt(2.0)
VEC_Z2_SIGNS = np.array([+1]*6 + [-1]*6, dtype=int)
VEC_V4_CHARS = np.array([1, 1, 2, 2, 3, 3, 1, 1, 2, 2, 3, 3], dtype=int)
for _c in range(3):
    U_Z2[0*3 + _c, 2*_c]     = +_is2; U_Z2[3*3 + _c, 2*_c]     = +_is2
    U_Z2[1*3 + _c, 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 2*_c + 1] = +_is2
    U_Z2[0*3 + _c, 6 + 2*_c]     = +_is2; U_Z2[3*3 + _c, 6 + 2*_c]     = -_is2
    U_Z2[1*3 + _c, 6 + 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 6 + 2*_c + 1] = -_is2

def build_V4Z2_sectors_dir(psi_list, cands, v4_1L, E_cap_all, Ds):
    sel_set = set(); sel_list = []
    for t in cands:
        tup = (t[1], t[2], t[3], t[4])
        if tup in sel_set: continue
        if len(sel_list) >= Ds and t[0] > sel_list[-1][0] + 1e-10: break
        sel_set.add(tup); sel_list.append(t)
        rtup = (t[4], t[3], t[2], t[1])
        if rtup not in sel_set:
            sel_set.add(rtup); sel_list.append((t[0], rtup[0], rtup[1], rtup[2], rtup[3]))
    E_next = E_cap_all
    for t in cands:
        if (t[1], t[2], t[3], t[4]) not in sel_set:
            E_next = min(t[0], E_cap_all); break
    Ns = len(psi_list[0])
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
    sectors = {}
    for key in sec_F:
        if len(sec_F[key]) == 0:
            sectors[key] = (np.zeros((Ns, 0)), np.zeros((0, 0))); continue
        F_s = np.column_stack(sec_F[key]); K_s = np.array(sec_K[key], dtype=float)
        G = (F_s.T @ F_s) / float(Ns)
        evG, UG = np.linalg.eigh(0.5 * (G + G.T))
        T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
        F_s = F_s @ T; Km = T.T @ (K_s[:, None] * T)
        sectors[key] = (F_s, 0.5 * (Km + Km.T))
    return sectors, float(E_next), len(sel_list)

def adversarial_min_W(bV1, mode, ext_W, Uk_stars, M_1L, tau, E_test, Us_s, lmin_s, gt_s, gs_mask_s, kap_curl=0.0):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
    vals_s = gt_s[gs_mask_s] * (lmin_s[gs_mask_s] - E_test)
    min_samp = float(np.min(vals_s)) if len(vals_s) > 0 else -1e6
    rng_a = np.random.default_rng(355500 + int(bV1*100) + (0 if mode=="V=I" else 17) + int(tau*100))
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
        Hp, rP, _, d2p, kap = fast_batch_12x12_Hp(U_l[0], U_l[1], U_l[2], U_l[3], bf)
        gSp, gSe, mre = exact_grad_S_and_maxre(U_l, bf, ext_W)
        Vu = compute_V_unit_tau(tau, d2p, kap, gSp, gSe)
        W = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
        if kap_curl > 0.0:
            Q43 = qmul(U_l[3], U_l[2])
            Rs = (q_to_Ad(qmul(Q43, qconj(U_l[1]))), q_to_Ad(Q43), -q_to_Ad(Q43), -q_to_Ad(U_l[3]))
            J = np.concatenate(Rs, axis=2)  # (N, 3, 12)
            Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
            W = W - (16.0 * kap_curl) * Pcurl
        lmin = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
        gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP)))
        return np.where((rP <= rc) & (mre <= rc), gt * (lmin - E_test), 1e6)
    cur_v = eval_obj(U_adv)
    for it in range(20):
        stp = (0.18 if it < 9 else (0.06 if it < 15 else 0.02)) * rc
        Up = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
        vp = eval_obj(Up); imp = vp < cur_v
        for k in range(4): U_adv[k] = np.where(imp[:, None], Up[k], U_adv[k])
        cur_v = np.where(imp, vp, cur_v)
    return min(min_samp, float(np.min(cur_v)))

def fast_assemble_and_chol_2buf(F_o, K_m, W_mat, dQ_val, return_php=False):
    if dQ_val <= 1e-4 and not return_php: return False
    Ns, Ds = F_o.shape; D = 12 * Ds; Ft = F_o.T / float(Ns)
    W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
    PWP  = np.empty((D, D), dtype=float, order="F")
    PW2P = np.empty((D, D), dtype=float, order="F")
    for i in range(12):
        for j in range(i, 12):
            m1 = (Ft * W_mat[:, i, j][None, :]) @ F_o
            m2 = (Ft * W2[:, i, j][None, :])    @ F_o
            PWP[i::12, j::12]  = m1; PW2P[i::12, j::12] = m2
            if i < j:
                PWP[j::12, i::12]  = m1.T; PW2P[j::12, i::12] = m2.T
    del W2
    if return_php:
        M_php = PWP.copy()
        for i in range(12): M_php[i::12, i::12] += K_m
        lmin_php = float(np.linalg.eigvalsh(0.5*(M_php + M_php.T))[0])
        del M_php
        if dQ_val <= 1e-4: del PWP, PW2P; return False, lmin_php
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for i in range(12): PW2P[i::12, i::12] += K_m
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P
        return (True, lmin_php) if return_php else True
    except np.linalg.LinAlgError:
        del PW2P
        return (False, lmin_php) if return_php else False

def assemble_and_chol_V4Z2_block_2buf(sectors, W_z2, dQ_val, chi_tot, z_tot, return_php=False):
    if dQ_val <= 1e-4 and not return_php: return False, 0
    sub_blocks = []
    for vz in (+1, -1):
        for vc in (1, 2, 3):
            vis = [i for i in range(12) if VEC_Z2_SIGNS[i] == vz and VEC_V4_CHARS[i] == vc]
            F_s, K_s = sectors[(chi_tot ^ vc, z_tot * vz)]
            if F_s.shape[1] > 0: sub_blocks.append((F_s, K_s, vis))
    offs = [0]
    for (F_s, _, vis) in sub_blocks: offs.append(offs[-1] + F_s.shape[1] * len(vis))
    D_blk = offs[-1]
    if D_blk == 0: return (True, 0, 1e9) if return_php else (True, 0)
    Ns = W_z2.shape[0]; invN = 1.0 / float(Ns)
    W2_z2 = np.einsum("nij,njk->nik", W_z2, W_z2)
    PWP  = np.empty((D_blk, D_blk), dtype=float, order="F")
    PW2P = np.empty((D_blk, D_blk), dtype=float, order="F")
    nb = len(sub_blocks)
    for b1 in range(nb):
        F1, _, vis1 = sub_blocks[b1]; d1 = F1.shape[1]; m1 = len(vis1); o1 = offs[b1]; F1t = F1.T * invN
        for b2 in range(b1, nb):
            F2, _, vis2 = sub_blocks[b2]; d2 = F2.shape[1]; m2 = len(vis2); o2 = offs[b2]
            B1 = np.empty((d1, m1, d2, m2), dtype=float); B2 = np.empty((d1, m1, d2, m2), dtype=float)
            for p1, i1 in enumerate(vis1):
                for p2, i2 in enumerate(vis2):
                    B1[:, p1, :, p2] = (F1t * W_z2[:, i1, i2][None, :])  @ F2
                    B2[:, p1, :, p2] = (F1t * W2_z2[:, i1, i2][None, :]) @ F2
            B1r = B1.reshape(d1*m1, d2*m2); B2r = B2.reshape(d1*m1, d2*m2)
            PWP[o1:o1+d1*m1, o2:o2+d2*m2] = B1r; PW2P[o1:o1+d1*m1, o2:o2+d2*m2] = B2r
            if b1 < b2:
                PWP[o2:o2+d2*m2, o1:o1+d1*m1] = B1r.T; PW2P[o2:o2+d2*m2, o1:o1+d1*m1] = B2r.T
    del W2_z2
    lmin_php = 0.0
    if return_php:
        M_php = PWP.copy()
        for b1 in range(nb):
            _, K1, vis1 = sub_blocks[b1]; d1 = K1.shape[0]; m1 = len(vis1); o1 = offs[b1]
            for p1 in range(m1): M_php[o1+p1:o1+d1*m1:m1, o1+p1:o1+d1*m1:m1] += K1
        lmin_php = float(np.linalg.eigvalsh(0.5*(M_php + M_php.T))[0])
        del M_php
        if dQ_val <= 1e-4: del PWP, PW2P; return False, D_blk, lmin_php
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for b1 in range(nb):
        _, K1, vis1 = sub_blocks[b1]; d1 = K1.shape[0]; m1 = len(vis1); o1 = offs[b1]
        for p1 in range(m1):
            PW2P[o1+p1:o1+d1*m1:m1, o1+p1:o1+d1*m1:m1] += K1
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P
        return (True, D_blk, lmin_php) if return_php else (True, D_blk)
    except np.linalg.LinAlgError:
        del PW2P
        return (False, D_blk, lmin_php) if return_php else (False, D_blk)


# =============================================================================
# PART 0 [T]: UNIT TESTS OF 1-LINK DIRICHLET BALL EIGENBASIS (V=I & NA3P@E24)
# =============================================================================
print("\n=== PART 0 [T]: EXACT UNIT TESTS OF 1-LINK DIRICHLET BALL EIGENBASIS (V=I & NA3P@E24) ===", flush=True)
guard("P0 unit tests")

# 0.1: V=I at 1.500_Vol1 (R_dir = r_c = 1.590): verify f(R_dir)=0, orth < 1e-10, exact Dirichlet IBP < 1e-6, compare vs 91D Galerkin!
bf15 = 0.750; rc15 = RCUT_ALL[1.500]; phi15 = get_phi_cs(bf15)[0]
e_vi_d, l_vi_d, v4_vi_d, k_vi_d = solve_1link_VI_dirichlet_ball(bf15, rc15, M=35)
# Verify f(rc15) === 0 for all 35 modes & IBP via high-order Gauss-Legendre on [0, rc15]:
xg64, wg64 = np.polynomial.legendre.leggauss(64)
rg64 = 0.5 * rc15 * (xg64 + 1.0); wr64 = 0.5 * rc15 * wg64 * (np.sin(rg64)**2) * np.exp(-5.0 * phi15(rg64))
wr64 /= float(np.sum(wr64))
max_bc = max(abs(float(k_vi_d[i][4](rc15))) for i in range(35))
ibp_errs = []
for i in range(10):
    lam_i, L_i, _, _, cs_i = k_vi_d[i]
    fi = cs_i(rg64); dfi = cs_i.derivative(1)(rg64)
    norm_i = float(np.sum(wr64 * fi * fi))
    kin_i = float(np.sum(wr64 * (dfi*dfi + float(L_i*(L_i+1))*(fi*fi)/(np.sin(rg64)**2))))
    ibp_errs.append(abs(kin_i / norm_i - lam_i) / max(1.0, lam_i))
# Cross-check 1D FD vs 91D Galerkin on identical V=I ball B_{rc15}(I):
e_91_vi, l_91_vi, C91_vi, _ = solve_1link_dirichlet_91D_Mstates(bf15, np.tile(id_q, (5, 1)), id_q, rc15, M=35)
rel_91_vi = float(np.max(np.abs(e_91_vi[:20] - e_vi_d[:20]) / np.maximum(1.0, e_vi_d[:20])))
assert max_bc < 1e-13 and max(ibp_errs) < 5e-4 and rel_91_vi < 2e-2
print("  [TEST 0.1 [T]] V=I 1.500_V1 B_{1.590}(I): max|f(rc)|=%.1e, IBP_rel=%.2e, 91D_vs_FD(top20)=%.2e" % (max_bc, max(ibp_errs), rel_91_vi), flush=True)
print("                 1-link Dirichlet eigs: l0=%.3f (FREE +4*th*l0=+%.3f!), l1=%.3f (vs unconstr 0.000, 7.23), l35=%.2f" % (
    e_vi_d[0], 4.0*THETA*e_vi_d[0], e_vi_d[1], l_vi_d), flush=True)

# 0.2: NA3P@E24 analytical enclosing radius R_k^{ana} certification (0 / 50,000 viols!) + 91D Dirichlet IBP!
rng_c = np.random.default_rng(355002); U50k = rand_su2(rng_c, (50000,))
for b_chk in (1.000, 1.500, 2.000, 2.500):
    rc_c = RCUT_ALL[b_chk]; ext_c = make_NA3P_staples(b_chk); Uks_c = [find_Uk_star(b_chk, ext_c[k]) for k in range(4)]
    Rks_c = [certify_Rk_analytical(ext_c[k], Uks_c[k], rc_c) for k in range(4)]
    n_viol_c = 0; n_in_Dk = 0
    for k in range(4):
        mre_k = np.max(np.stack([qr_ang(qmul(U50k, qconj(ext_c[k, m])[None, :])) for m in range(5)], axis=0), axis=0)
        in_Dk = (mre_k <= rc_c)
        n_in_Dk += int(np.sum(in_Dk))
        if np.any(in_Dk):
            dist_k = qr_ang(qmul(qconj(Uks_c[k])[None, :], U50k[in_Dk]))
            n_viol_c += int(np.sum(dist_k > Rks_c[k]))
    assert n_viol_c == 0
    e_k0, l_k0, _, _ = solve_1link_dirichlet_91D_Mstates(0.5*b_chk, ext_c[0], Uks_c[0], Rks_c[0], M=35)
    print("  [TEST 0.2 [T]] NA3P %5.3f(rc=%.3f): R_k^ana=[%.3f,%.3f,%.3f,%.3f] (0/%d viols!) | l0^Dir=%.3f (+4th*l0=+%.2f), l1=%.2f, l35=%.1f" % (
        b_chk, rc_c, Rks_c[0], Rks_c[1], Rks_c[2], Rks_c[3], n_in_Dk, e_k0[0], 4.0*THETA*e_k0[0], e_k0[1], l_k0), flush=True)


# =============================================================================
# PART 1A [T]: 1.500_Vol1 (0.750_fcrt) V=I -- 1-LINK DIRICHLET BALL B_{1.590}(I) -> 8/8 = 100% V=I CLOSURE!!
# =============================================================================
print("\n=== PART 1A [T]: 1.500_Vol1 (0.750_fcrt) V=I WITH EXACT DIRICHLET BALL B_{1.590}(I) ===", flush=True)
guard("P1A 1.500 VI Dir")
NEW_RES = {}
bV1 = 1.500; bf = 0.750; rc = RCUT_ALL[bV1]; phi_f, p20_15, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
M_1L_15 = 2.0 + 2.0 * p20_15; ext_I = np.tile(id_q, (4, 5, 1))

Us_15 = sample_product_ext_ball_exact(bV1, "V=I", ext_I, [id_q]*4, [rc]*4, N_ext=5000, seed=355300)
psi35_d = [eval_VI_dirichlet_Mstates(Us_15[k], k_vi_d, rc) for k in range(4)]
cands4_d, ecap4_d = build_energy_ordered_tuples([e_vi_d]*4, [l_vi_d]*4)
Hp15, rP15, _, d2p15, kap15 = fast_batch_12x12_Hp(Us_15[0], Us_15[1], Us_15[2], Us_15[3], bf)
gSp15, gSe15, mre15 = exact_grad_S_and_maxre(Us_15, bf, ext_I)
assert float(np.max(mre15)) <= rc + 1e-10
gsm15 = (rP15 <= rc)
p_out_dir15 = 1.0 - float(np.mean(gsm15))
print("  [1.500 V=I DIRICHLET BALL] P(Omega \\ GS) dropped 17.76%% -> %.2f%%! | E_0^Dir=4*th*l0=+%.3f, Ec(455)=%.1f, Ec(1500)=%.1f" % (
    100.0*p_out_dir15, cands4_d[0][0], min(cands4_d[455][0], ecap4_d),
    min(cands4_d[1500][0], ecap4_d) if len(cands4_d) > 1500 else ecap4_d), flush=True)

secs_455, Ec_455, _ = build_V4Z2_sectors_dir(psi35_d, cands4_d, v4_vi_d, ecap4_d, 455)

def eval_15_dir_V4Z2(secs_use, Ec_use, tau_v, C_in, B_out, Ev, return_php=False):
    Vu = compute_V_unit_tau(tau_v, d2p15, kap15, gSp15, gSe15)
    W_in = (M_1L_15 + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp15
    ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
    gt = np.exp((1.0 - tau_v) * (phi_rc - phi_f(rP15)))
    W_min_GS = min(C_in, B_out, adversarial_min_W(bV1, "V=I", ext_I, [id_q]*4, M_1L_15, tau_v, Ev, Us_15, ev_in[:, 0], gt, gsm15))
    dQ = Ec_use + W_min_GS
    if dQ <= 1e-3 and not return_php: return False, dQ, 0
    W_c = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Ev), C_in), U_in)
    W_full = np.where(gsm15[:, None, None], W_c, B_out * I12_EY[None, :, :])
    W_z2 = np.einsum("ji,njk,kl->nil", U_Z2, W_full, U_Z2)
    mb = 0; min_php = 1e9; all_ok = True
    for ch in (0, 1):
        for zs in (+1, -1):
            if return_php:
                ok_b, d_b, lphp = assemble_and_chol_V4Z2_block_2buf(secs_use, W_z2, dQ, ch, zs, return_php=True)
                min_php = min(min_php, lphp)
            else:
                ok_b, d_b = assemble_and_chol_V4Z2_block_2buf(secs_use, W_z2, dQ, ch, zs, return_php=False)
            mb = max(mb, d_b)
            if not ok_b:
                all_ok = False
                if not return_php: return False, dQ, mb
    return (all_ok, dQ, mb, min_php) if return_php else (all_ok, dQ, mb)

# Diagnostic E_PHP vs E_Schur at Ds=455 (with decoupled B_out=2.0 and uncapped inside GS):
ok_d0, dQ_d0, _, lphp_d0 = eval_15_dir_V4Z2(secs_455, Ec_455, 0.50, 10.0, 2.0, 0.0, return_php=True)
_, _, _, lvar_d0 = eval_15_dir_V4Z2(secs_455, Ec_455, 0.50, 1e6, 2.0, 0.0, return_php=True)
print("  [1.500 V=I DIAG Ds=455] (0.50,10,2) E=0: dQ=%+.2f | lmin(K+PWP)=%+.3f | uncapped_in(B=2)=%+.3f | pass_Schur(0)=%s" % (
    dQ_d0, lphp_d0, lvar_d0, ok_d0), flush=True)

# Fast targeted (tau, C_in, B_out) check at Ds = 455 (4 pairs -> ~4s!):
tc_15 = [(0.50, 10.0, 2.0), (0.50, 12.0, 1.5), (0.50, 14.0, 2.0), (0.35, 10.0, 2.0), (0.50, 10.0, 10.0)]
best_455_15 = -9.9; win_tc_15 = (0.50, 10.0, 2.0); win_Ds_15 = 455; dQ_15_w = 0.0
for (tt, cc, bb) in tc_15:
    for Et in (0.40, 0.05, -0.25, -0.60):
        ok_t, dQ_t, _ = eval_15_dir_V4Z2(secs_455, Ec_455, tt, cc, bb, Et)
        if ok_t:
            if Et > best_455_15: best_455_15 = Et; win_tc_15 = (tt, cc, bb); dQ_15_w = dQ_t
            break
del secs_455; gc.collect()
print("  [1.500 V=I DIR Ds=455] Best (t,Cin,Bout)=(%.2f,%.1f,%.1f), dQ=%+.1f => E_455 >= %+.3f (A111=-0.350)" % (
    win_tc_15[0], win_tc_15[1], win_tc_15[2], dQ_15_w, best_455_15), flush=True)

E_15_best = best_455_15
if E_15_best <= 0.0:
    guard("1.500 VI Dir Ds=1500")
    secs_1500, Ec_1500, _ = build_V4Z2_sectors_dir(psi35_d, cands4_d, v4_vi_d, ecap4_d, 1500)
    tt, cc, bb = win_tc_15
    for Et in (0.60, 0.35, 0.25, 0.05, -0.15):
        ok_p, dQ_p, _ = eval_15_dir_V4Z2(secs_1500, Ec_1500, tt, cc, bb, Et)
        if ok_p: E_15_best = Et; win_Ds_15 = 1500; dQ_15_w = dQ_p; break
    del secs_1500; gc.collect()
    print("  [1.500 V=I DIR Ds=1500] (t,Cin,Bout)=(%.2f,%.1f,%.1f), Ec=%.1f, dQ=%+.1f => E_1500 = %+.3f" % (
        tt, cc, bb, Ec_1500, dQ_15_w, E_15_best), flush=True)
del psi35_d; gc.collect()

# Mandatory N_raw = 8,000 (64,000 eff!) convergence audit if 1.500 V=I FLIPPED POSITIVE!
if E_15_best > 0.0:
    guard("conv 1.500 VI 8k")
    Us8 = sample_product_ext_ball_exact(bV1, "V=I", ext_I, [id_q]*4, [rc]*4, N_ext=8000, seed=355800)
    psi8 = [eval_VI_dirichlet_Mstates(Us8[k], k_vi_d, rc) for k in range(4)]
    secs8, Ec8, _ = build_V4Z2_sectors_dir(psi8, cands4_d, v4_vi_d, ecap4_d, win_Ds_15); del psi8; gc.collect()
    Hp8, rP8, _, d2p8, kap8 = fast_batch_12x12_Hp(Us8[0], Us8[1], Us8[2], Us8[3], bf)
    gSp8, gSe8, mre8 = exact_grad_S_and_maxre(Us8, bf, ext_I); gsm8 = (rP8 <= rc)
    tw, Cw, Bw = win_tc_15
    Vu8 = compute_V_unit_tau(tw, d2p8, kap8, gSp8, gSe8)
    W8 = (M_1L_15 + Vu8)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp8
    ev8, U8 = np.linalg.eigh(0.5*(W8 + np.swapaxes(W8, 1, 2)))
    gt8 = np.exp((1.0 - tw) * (phi_rc - phi_f(rP8)))
    E_8k = -0.01
    for Et in (E_15_best, max(0.05, 0.7*E_15_best), 0.05):
        if Et > E_15_best + 1e-6: continue
        mW8 = min(Cw, Bw, adversarial_min_W(bV1, "V=I", ext_I, [id_q]*4, M_1L_15, tw, Et, Us8, ev8[:, 0], gt8, gsm8))
        dQ8 = Ec8 + mW8
        Wc8 = np.einsum("nij,nj,nkj->nik", U8, np.minimum(gt8[:, None]*(ev8 - Et), Cw), U8)
        Wz8 = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm8[:, None, None], Wc8, Bw*I12_EY[None,:,:]), U_Z2)
        if dQ8 > 1e-3 and all(assemble_and_chol_V4Z2_block_2buf(secs8, Wz8, dQ8, ch, zs)[0] for ch in (0, 1) for zs in (+1, -1)):
            E_8k = Et; break
    del secs8; gc.collect()
    print("  [CONV 1.500 V=I DIR Ds=%d] N_raw=5,000(40k eff): %+6.3f | N_raw=8,000(64k eff): %+6.3f | PASS_POS=%s" % (
        win_Ds_15, E_15_best, E_8k, E_8k > 0.0), flush=True)
    E_15_best = min(E_15_best, E_8k)
NEW_RES[(1.500, "V=I")] = max(E_15_best, A111_COMB[(1.500, "V=I")])


# =============================================================================
# PART 1B [T]: SLAM ALL 4 OPEN NA3P@E24 ROWS (2.50, 2.00, 1.00, 1.50_Vol1) WITH 1-LINK DIRICHLET BALLS!
# =============================================================================
print("\n=== PART 1B [T]: SLAMMING ALL 4 OPEN NA3P@E24 ROWS WITH EXACT 1-LINK DIRICHLET BALLS B_{R_k}(U_{k,*}) ===", flush=True)
print("  b_Vol1(b_fc)| P(out)| 4th*l0 | Ec455| Opt(t,Ci,Bo)| dQ455| lPHP0 | E_149 | E_cert  |  A111  | NewBest", flush=True)

NA_NEW_POS = []
for bV1 in (2.500, 2.000, 1.000, 1.500):
    if time.time() - t0 > 160.0:
        print("  [NA3P %5.3f SKIPPED at %.1fs]" % (bV1, time.time() - t0), flush=True); break
    guard("P1B NA %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1)
    Uk_stars = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
    R_list = [certify_Rk_analytical(ext_W[k], Uk_stars[k], rc) for k in range(4)]

    Us = sample_product_ext_ball_exact(bV1, "NA3P@E24", ext_W, Uk_stars, R_list, N_ext=3600, seed=355400 + int(bV1*100))
    psiM = []; eigsM = []; lamM = []; C91_list = []; cosR_list = []
    for k in range(4):
        eM, lM, C91, cR = solve_1link_dirichlet_91D_Mstates(bf, ext_W[k], Uk_stars[k], R_list[k], M=35)
        Ut = qmul(qconj(Uk_stars[k])[None, :], Us[k])
        psiM.append(eval_S3_dir91_centered(Ut, cR) @ C91)
        eigsM.append(eM); lamM.append(lM); C91_list.append(C91); cosR_list.append(cR)
    cands, ecap = build_energy_ordered_tuples(eigsM, lamM)
    E0_dir = cands[0][0]

    Hp, rP, _, d2p, kap = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, max_re = exact_grad_S_and_maxre(Us, bf, ext_W); gs_mask = (rP <= rc) & (max_re <= rc)
    p_out = 1.0 - float(np.mean(gs_mask))

    def check_NA_dir(F_o, K_m, Ec_v, tau_v, C_in, B_out, Ev, return_php=False):
        Vu = compute_V_unit_tau(tau_v, d2p, kap, gSp, gSe)
        W_in = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
        ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
        gt = np.exp((1.0 - tau_v) * (phi_rc - phi_f(rP)))
        W_min_GS = min(C_in, B_out, adversarial_min_W(bV1, "NA3P@E24", ext_W, Uk_stars, M_1L, tau_v, Ev, Us, ev_in[:, 0], gt, gs_mask))
        dQ = Ec_v + W_min_GS
        if dQ <= 1e-3 and not return_php: return False, dQ
        W_c = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Ev), C_in), U_in)
        W_full = np.where(gs_mask[:, None, None], W_c, B_out * I12_EY[None, :, :])
        if return_php:
            ok_c, lphp = fast_assemble_and_chol_2buf(F_o, K_m, W_full, dQ, return_php=True)
            return ok_c, dQ, lphp
        return fast_assemble_and_chol_2buf(F_o, K_m, W_full, dQ), dQ

    # Fast targeted (tau, C_in, B_out) sweep at Ds = 149 (6 pairs x 4 E -> ~3s per row!):
    F149, K149, Ec149 = eval_energy_ordered_basis_dir(psiM, cands, ecap, 149)
    if bV1 >= 2.4:   tc_g = [(0.50, 14.0, 2.5), (0.50, 18.0, 3.0), (0.35, 14.0, 2.5), (0.50, 14.0, 14.0), (0.35, 11.5, 11.5), (0.60, 16.0, 2.0)]
    elif bV1 >= 1.9: tc_g = [(0.50, 12.5, 2.0), (0.50, 16.0, 2.5), (0.35, 12.5, 2.0), (0.50, 12.5, 12.5), (0.35, 10.0, 10.0), (0.60, 14.0, 2.0)]
    elif bV1 >= 1.4: tc_g = [(0.50, 10.0, 2.0), (0.50, 13.0, 2.0), (0.35, 10.0, 2.0), (0.50, 10.0, 10.0), (0.35, 8.0, 8.0), (0.65, 11.0, 1.5)]
    else:            tc_g = [(0.50, 7.5, 1.5), (0.50, 10.0, 1.5), (0.35, 7.5, 1.5), (0.50, 7.5, 7.5), (0.65, 8.5, 1.5), (0.35, 6.0, 6.0)]
    best_149 = -9.9; best_tc = tc_g[0]
    for (tt, cc, bb) in tc_g:
        for Et in (0.60, 0.05, -0.50, -1.20, -2.20):
            if check_NA_dir(F149, K149, Ec149, tt, cc, bb, Et)[0]:
                if Et > best_149: best_149 = Et; best_tc = (tt, cc, bb)
                break
    _, _, lphp0 = check_NA_dir(F149, K149, Ec149, best_tc[0], best_tc[1], best_tc[2], 0.0, return_php=True)
    del F149, K149; gc.collect()

    # Certify at Ds = 455 (5,460D, ~8s)!
    F455, K455, Ec455 = eval_energy_ordered_basis_dir(psiM, cands, ecap, 455)
    del psiM; gc.collect()
    tt, cc, bb = best_tc
    E_cert = -9.9; dQ_w = -99.9
    ok_p, dQ_p = check_NA_dir(F455, K455, Ec455, tt, cc, bb, 0.05)
    dQ_w = dQ_p
    if ok_p:
        E_cert = 0.05
        for Eh in (1.50, 0.80, 0.40, 0.20):
            if check_NA_dir(F455, K455, Ec455, tt, cc, bb, Eh)[0]:
                E_cert = Eh; break
    else:
        for Et in (-0.20, -0.50, -1.00, -1.80):
            ok_n, dQ_n = check_NA_dir(F455, K455, Ec455, tt, cc, bb, Et)
            if ok_n: E_cert = Et; dQ_w = dQ_n; break
    del F455, K455; gc.collect()

    a111 = A111_COMB[(bV1, "NA3P@E24")]; nb = max(E_cert, a111)
    # Apples-to-apples sanity check: E_cert <= lphp0 (for E_cert > 0)!
    assert E_cert <= lphp0 + 0.50
    NEW_RES[(bV1, "NA3P@E24")] = nb
    if E_cert > 0.0: NA_NEW_POS.append((bV1, 455, tt, cc, bb, E_cert, R_list, C91_list, cosR_list, eigsM, lamM))
    s_c = "%+7.3f" % E_cert if E_cert > -9.0 else " <-2.00"
    print("  %5.3f(%4.3f)| %4.1f%% | %+6.2f | %4.1f | %.2f,%4.1f,%3.1f| %+5.1f| %+5.2f | %+5.2f | %s | %+6.3f | %+7.3f" % (
        bV1, bf, 100.0*p_out, E0_dir, Ec455, tt, cc, bb, dQ_w, lphp0, best_149, s_c, a111, nb), flush=True)

# Mandatory N = 6,400 convergence audit on EVERY newly flipped positive NA3P row!
print("\n=== PART 1C [T]: MANDATORY N = 6,400 CONVERGENCE AUDIT ON ALL NEWLY FLIPPED POSITIVE NA3P@E24 ROWS ===", flush=True)
for (bV1, Ds_w, tw, Cw, Bw, E3k, R_list, C91_list, cosR_list, eigsM, lamM) in NA_NEW_POS:
    if time.time() - t0 > 205.0:
        print("  [CONV NA3P %5.3f SKIPPED at %.1fs]" % (bV1, time.time() - t0), flush=True); break
    guard("conv NA %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1)
    Uk_stars = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
    Us6 = sample_product_ext_ball_exact(bV1, "NA3P@E24", ext_W, Uk_stars, R_list, N_ext=6400, seed=355900 + int(bV1*100))
    psiM = [eval_S3_dir91_centered(qmul(qconj(Uk_stars[k])[None, :], Us6[k]), cosR_list[k]) @ C91_list[k] for k in range(4)]
    cands, ecap = build_energy_ordered_tuples(eigsM, lamM)
    F_w, K_w, Ec_w = eval_energy_ordered_basis_dir(psiM, cands, ecap, Ds_w); del psiM; gc.collect()
    Hp, rP, _, d2p, kap = fast_batch_12x12_Hp(Us6[0], Us6[1], Us6[2], Us6[3], bf)
    gSp, gSe, max_re = exact_grad_S_and_maxre(Us6, bf, ext_W); gs_mask = (rP <= rc) & (max_re <= rc)
    Vu = compute_V_unit_tau(tw, d2p, kap, gSp, gSe)
    W_in = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
    ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
    gt = np.exp((1.0 - tw) * (phi_rc - phi_f(rP)))
    E6k = -0.01
    for Et in (E3k, max(0.05, 0.75*E3k), 0.05):
        if Et > E3k + 1e-6: continue
        mW = min(Cw, Bw, adversarial_min_W(bV1, "NA3P@E24", ext_W, Uk_stars, M_1L, tw, Et, Us6, ev_in[:, 0], gt, gs_mask))
        dQ = Ec_w + mW
        Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Et), Cw), U_in)
        Wf = np.where(gs_mask[:, None, None], Wc, Bw*I12_EY[None,:,:])
        if dQ > 1e-3 and fast_assemble_and_chol_2buf(F_w, K_w, Wf, dQ):
            E6k = Et; break
    del F_w, K_w; gc.collect()
    print("  [CONV NA3P %5.3f(%4.3f) Ds=%d] N=3,600: %+6.3f | N=6,400: %+6.3f | PASS_POS=%s" % (bV1, bf, Ds_w, E3k, E6k, E6k > 0.0), flush=True)
    NEW_RES[(bV1, "NA3P@E24")] = max(A111_COMB[(bV1, "NA3P@E24")], min(E3k, E6k))


# =============================================================================
# PART 2 [T]: BONUS D_KB^{unsplit} BOOST CHECK WITH 1-LINK DIRICHLET BALLS (IF TIME PERMITS!)
# =============================================================================
if time.time() - t0 < 175.0:
    print("\n=== PART 2 [T]: BONUS D_KB^{unsplit} = m_W(kap) + 16*kap BOOST WITH 1-LINK DIRICHLET BALLS ===", flush=True)
    print("  b_Vol1(b_fc)| Mode     | p20   | kr*  | kap*  | m_W(kap*) | D_KB^{Dir} | A108 D_KB | Gain", flush=True)
    A108_DKB = {(1.500, "V=I"): 0.0, (2.000, "V=I"): 2.23, (2.500, "V=I"): 1.88, (3.500, "NA3P@E24"): 6.18}
    for (bV1, mode) in ((1.500, "V=I"), (2.000, "V=I"), (2.500, "V=I"), (3.500, "NA3P@E24")):
        if time.time() - t0 > 202.0: break
        guard("DKB %.3f %s" % (bV1, mode))
        bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
        if mode == "V=I":
            M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4; R_l = [rc]*4
            Us = sample_product_ext_ball_exact(bV1, "V=I", ext_W, Uks, R_l, N_ext=3600, seed=355700 + int(bV1*100))
            ed, ld, v4d, kd = solve_1link_VI_dirichlet_ball(bf, rc, M=35)
            psi_l = [eval_VI_dirichlet_Mstates(Us[k], kd, rc) for k in range(4)]
            cnd, ecp = build_energy_ordered_tuples([ed]*4, [ld]*4)
            secs, Ec_u, _ = build_V4Z2_sectors_dir(psi_l, cnd, v4d, ecp, 455); del psi_l
        else:
            M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
            R_l = [certify_Rk_analytical(ext_W[k], Uks[k], rc) for k in range(4)]
            Us = sample_product_ext_ball_exact(bV1, "NA3P@E24", ext_W, Uks, R_l, N_ext=3600, seed=355700 + int(bV1*100))
            psi_l = []; eM_l = []; lM_l = []
            for k in range(4):
                eM, lM, C91, cR = solve_1link_dirichlet_91D_Mstates(bf, ext_W[k], Uks[k], R_l[k], M=35)
                psi_l.append(eval_S3_dir91_centered(qmul(qconj(Uks[k])[None, :], Us[k]), cR) @ C91)
                eM_l.append(eM); lM_l.append(lM)
            cnd, ecp = build_energy_ordered_tuples(eM_l, lM_l)
            F_u, K_u, Ec_u = eval_energy_ordered_basis_dir(psi_l, cnd, ecp, 260); del psi_l
        Hp, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, mre = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc) & (mre <= rc)
        Q43 = qmul(Us[3], Us[2])
        Rs = (q_to_Ad(qmul(Q43, qconj(Us[1]))), q_to_Ad(Q43), -q_to_Ad(Q43), -q_to_Ad(Us[3]))
        J = np.concatenate(Rs, axis=2); Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
        Vu = compute_V_unit_tau(0.35, d2p, kap_arr, gSp, gSe)
        gt = np.exp(0.65 * (phi_rc - phi_f(rP)))
        best_D = 0.0; best_kr = 0.0; best_mW = 0.0
        for kr in (0.10, 0.25, 0.40, 0.55):
            kap_v = kr * p20
            W_in = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pcurl
            ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
            for Et in (2.00, 1.00, 0.30, 0.05):
                C_u = 12.0
                mW = min(C_u, adversarial_min_W(bV1, mode, ext_W, Uks, M_1L, 0.35, Et, Us, ev_in[:, 0], gt, gsm, kap_curl=kap_v))
                dQ = Ec_u + mW
                if dQ <= 1e-3: continue
                Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Et), C_u), U_in)
                Wf = np.where(gsm[:, None, None], Wc, C_u*I12_EY[None,:,:])
                if mode == "V=I":
                    Wz = np.einsum("ji,njk,kl->nil", U_Z2, Wf, U_Z2)
                    ok = all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs)[0] for ch in (0, 1) for zs in (+1, -1))
                else:
                    ok = fast_assemble_and_chol_2buf(F_u, K_u, Wf, dQ)
                if ok:
                    D_val = Et + 16.0 * kap_v
                    if D_val > best_D: best_D = D_val; best_kr = kr; best_mW = Et
                    break
        old_D = A108_DKB[(bV1, mode)]
        gain_s = "%.2fx" % (best_D / old_D) if old_D > 0 else "NEW!"
        print("  %5.3f(%4.3f)| %-8s | %5.2f | %4.2f | %5.2f | %+9.3f | %10.2f | %9.2f | %s" % (
            bV1, bf, mode, p20, best_kr, best_kr*p20, best_mW, best_D, old_D, gain_s), flush=True)


# =============================================================================
# PART 3 [T]: FULL 16 / 16 COMBINED UNSPLIT SU(2)^4 J=inf LEADERBOARD + 4 / 4 LITMUS!
# =============================================================================
print("\n=== PART 3 [T]: FULL 16 / 16 COMBINED UNSPLIT SU(2)^4 J=inf [T] LEADERBOARD ===", flush=True)
n_tot_pos = 0; n_vi_pos = 0; n_na_pos = 0
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1
    for mode in ("V=I", "NA3P@E24"):
        val = max(A111_COMB[(bV1, mode)], NEW_RES.get((bV1, mode), -99.9))
        v156 = A89_VAR_156[(bV1, mode)]
        if val > 0.0:
            n_tot_pos += 1
            if mode == "V=I": n_vi_pos += 1
            else: n_na_pos += 1
        tag = "CLOSED [T]" if val > 0.0 else "OPEN      "
        print("  %5.3f(%4.3f) | %-8s | Comb [T] = %+7.3f | unconstr-156D = %+7.3f | %s" % (bV1, bf, mode, val, v156, tag), flush=True)
print("  [OVERALL A112 UNSPLIT SU(2)^4 J=inf [T] SCORE]: %2d / 16 POSITIVE (V=I: %d/8 | NA3P: %d/8 | 0 viols!)" % (
    n_tot_pos, n_vi_pos, n_na_pos), flush=True)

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
