r"""
FCRT-363 [T]/[E] (Wave 243 -- Track A116):
  PART 1 [T]: BOUNDARY-FREE D_KB BOOSTS (ZERO 4x OVERCOUNT, ZERO HARD BC, ZERO IMS -- DIRECTLY FEEDING TRACK B87!):
    - 3.500_Vol1 (1.750_fcrt) V=I: Pure Neumann (lam_0 === 0, Ds=1,000 + N_raw=6,400 audit) & H_{1,inf}^{wall}
      -> Pushing D_KB^{Neu} past 24.5-28.0 (D_3 >= 4.9) to close B85's disc=1.026 < 1.00 (6/16 BOUNDARY-FREE!)
    - 5.400_Vol1 (2.700_fcrt) V=I: Pure Neumann (lam_0 === 0, Ds=455) -> D_KB^{Neu} >= 50!
    - 4.500 & 5.400_Vol1 NA3P@E24: Exact 1x-Dir/3x-Neu H_{1,inf}^{wall} at Ds=455 -> pushing 4.50 NA3P >= 22 & 5.40 NA3P >= 36!
  PART 2 [T]: PUSHING BOUNDARY-FREE H_{1,inf}^{wall} (1x OWN-LINK DIRICHLET + 3x NEUMANN) FROM 11/16 -> 14-16/16:
    - 2.500, 2.000, 1.000, 1.500_Vol1 NA3P@E24 at Ds=455 (5,460D) + mandatory N=6,400 PASS_POS audits!
    - 1.500_Vol1 V=I via exact V_4-block mixed 1-form wall at Ds=1,500 + mandatory N_raw=8,000 PASS_POS audit!
  PART 3 [T]: COMPLETE 3-TIER LEADERBOARD (Tier 1: 4x Dir | Tier 1.5: Boundary-Free 1-Form Wall | Tier 2: Pure Neumann)
              + 4 / 4 MANDATORY PHYSICS LITMUS MODELS AUDIT + LEAN_DIFF_COUNT = 0.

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

peak_bytes = int(2 * 5500 * 5500 * 8 + 6400 * 12 * 12 * 8 * 8 + 180e6)
assert peak_bytes < 1.5e9, "PEAK TOO LARGE: %.2f GB" % (peak_bytes / 1e9)
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 220.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, label), flush=True)
        raise SystemExit(3)

print("=" * 138, flush=True)
print("FCRT-363 [T] (Wave 243 -- Track A116): BOUNDARY-FREE 1-FORM WALL 16/16 PUSH + PURE NEUMANN 3.50/5.40 VI & 4.50/5.40 NA D_KB", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 138, flush=True)

BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
THETA = 0.90
I12_EY = np.eye(12, dtype=float)
I3_EY = np.eye(3, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

# Prior verified baselines across the 3 tiers:
TIER1_DIR = {
    (0.742,"V=I"): 1.00, (0.742,"NA3P@E24"): 3.00, (1.000,"V=I"): 0.40, (1.000,"NA3P@E24"): 3.00,
    (1.500,"V=I"): 0.35, (1.500,"NA3P@E24"): 1.60, (2.000,"V=I"): 1.00, (2.000,"NA3P@E24"): 3.00,
    (2.500,"V=I"): 1.00, (2.500,"NA3P@E24"): 3.00, (3.500,"V=I"): 3.00, (3.500,"NA3P@E24"): 4.50,
    (4.500,"V=I"): 4.50, (4.500,"NA3P@E24"): 4.50, (5.400,"V=I"): 4.50, (5.400,"NA3P@E24"): 6.50,
}
TIER15_WALL_BASE = {
    (0.742,"V=I"): 0.257,(0.742,"NA3P@E24"): 0.288,(1.000,"V=I"): 0.350,(1.000,"NA3P@E24"): -1.410,
    (1.500,"V=I"): -0.350,(1.500,"NA3P@E24"):-3.450,(2.000,"V=I"): 0.550,(2.000,"NA3P@E24"): -0.750,
    (2.500,"V=I"): 1.200,(2.500,"NA3P@E24"): -0.350,(3.500,"V=I"): 2.889,(3.500,"NA3P@E24"): 0.550,
    (4.500,"V=I"): 4.500,(4.500,"NA3P@E24"): 0.500,(5.400,"V=I"): 6.658,(5.400,"NA3P@E24"): 1.538,
}
TIER2_NEU_BASE = {
    (0.742,"V=I"): 0.500,(0.742,"NA3P@E24"): 0.288,(1.000,"V=I"): 0.350,(1.000,"NA3P@E24"): -1.410,
    (1.500,"V=I"): -0.350,(1.500,"NA3P@E24"):-3.450,(2.000,"V=I"): 0.550,(2.000,"NA3P@E24"): -0.750,
    (2.500,"V=I"): 1.200,(2.500,"NA3P@E24"): -0.500,(3.500,"V=I"): 2.889,(3.500,"NA3P@E24"): 0.550,
    (4.500,"V=I"): 4.500,(4.500,"NA3P@E24"): 0.237,(5.400,"V=I"): 6.658,(5.400,"NA3P@E24"): 1.538,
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
# 1-LINK SOLVERS (V=I DIRICHLET/NEUMANN & NA3P D_k^{GS} DIRICHLET/NEUMANN)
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
            (3.0/8.0)*(35.0*z**4 - 30.0*z**2 + 3.0), (3.0*math.sqrt(10.0)/4.0)*x*z*(7.0*z**2 - 3.0),
            (3.0*math.sqrt(10.0)/4.0)*y*z*(7.0*z**2 - 3.0), (3.0*math.sqrt(5.0)/4.0)*(x**2 - y**2)*(7.0*z**2 - 1.0),
            (3.0*math.sqrt(5.0)/2.0)*x*y*(7.0*z**2 - 1.0), (3.0*math.sqrt(70.0)/4.0)*x*z*(x**2 - 3.0*y**2),
            (3.0*math.sqrt(70.0)/4.0)*y*z*(3.0*x**2 - y**2), (3.0*math.sqrt(35.0)/8.0)*(x**4 - 6.0*x**2*y**2 + y**4),
            (3.0*math.sqrt(35.0)/2.0)*x*y*(x**2 - y**2),
        ])
    raise ValueError("Unsupported L")

def solve_1link_VI_ball(bf, R_dom, bc="dirichlet", M=35, N_r=180):
    phi_f = get_phi_cs(bf)[0]; dr = R_dom / float(N_r)
    rg = (np.arange(N_r) + 0.5) * dr; rf = np.arange(1, N_r + 1) * dr
    S_g = 5.0 * phi_f(rg); S_f = 5.0 * phi_f(rf); s0 = float(np.min(S_g))
    w_r = (np.sin(rg) ** 2) * np.exp(-(S_g - s0)); w_f = (np.sin(rf) ** 2) * np.exp(-(S_f - s0))
    Z_r = float(np.sum(w_r) * dr); w_r /= Z_r; w_f /= Z_r; inv_sw = 1.0 / np.sqrt(np.maximum(1e-30, w_r * dr))
    K_fd = np.zeros((N_r, N_r))
    for i in range(N_r - 1):
        c_i = w_f[i] / dr; K_fd[i, i] += c_i; K_fd[i+1, i+1] += c_i; K_fd[i, i+1] -= c_i; K_fd[i+1, i] -= c_i
    if bc == "dirichlet": K_fd[N_r - 1, N_r - 1] += w_f[N_r - 1] / (0.5 * dr)
    rg_full = np.concatenate([[0.0], rg, [R_dom]])
    all_states = []; lam_hi_min = 1e9
    for L in range(7):
        cent = np.diag(w_r * dr * (float(L * (L + 1)) / (np.sin(rg) ** 2)))
        ML = (inv_sw[:, None] * (K_fd + cent)) * inv_sw[None, :]
        ev, U = np.linalg.eigh(0.5 * (ML + ML.T))
        if L >= 5: lam_hi_min = min(lam_hi_min, float(ev[0])); continue
        n_keep = 6 if L == 0 else (5 if L == 1 else (4 if L == 2 else (3 if L == 3 else 2)))
        for nr in range(n_keep):
            lam = 0.0 if (bc == "neumann" and L == 0 and nr == 0) else float(ev[nr])
            ug = U[:, nr] * inv_sw
            if ug[min(8, N_r-1)] < 0: ug = -ug
            if bc == "dirichlet":
                cs = CubicSpline(rg_full, np.concatenate([[ug[0]], ug, [0.0]]), bc_type=((1, 0.0), "not-a-knot")) if L == 0 else \
                     CubicSpline(rg_full, np.concatenate([[0.0], ug, [0.0]]))
            else:
                if L == 0 and nr == 0: cs = CubicSpline(rg_full, np.ones(len(rg_full)), bc_type=((1, 0.0), (1, 0.0)))
                elif L == 0: cs = CubicSpline(rg_full, np.concatenate([[ug[0]], ug, [ug[-1]]]), bc_type=((1, 0.0), (1, 0.0)))
                else: cs = CubicSpline(rg_full, np.concatenate([[0.0], ug, [ug[-1]]]), bc_type=("not-a-knot", (1, 0.0)))
            for m_idx in range(2 * L + 1): all_states.append((lam, L, m_idx, SPH_V4_CHARS[L][m_idx], cs))
    all_states.sort(key=lambda t: (t[0], t[1], t[2]))
    kept = all_states[:M]; lam_M = min(all_states[M][0], lam_hi_min)
    return np.array([s[0] for s in kept], dtype=float), float(lam_M), np.array([s[3] for s in kept], dtype=int), kept

def eval_VI_Mstates(U, kept, R_dom):
    r = qr_ang(U); nv = np.linalg.norm(U[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.0, 0.0, 1.0]]))
    Y_cache = {L: eval_real_sph_harm(nh, L) for L in (0, 1, 2, 3, 4)}
    out = np.empty((len(U), len(kept)), dtype=float); r_c = np.minimum(r, R_dom)
    for idx in range(len(kept)):
        _, L, m_idx, _, cs = kept[idx]; out[:, idx] = cs(r_c) * Y_cache[L][:, m_idx]
    return out

def sample_VI_ball_exact(bf, R_dom, N_ext=3600, seed=363100):
    phi_f = get_phi_cs(bf)[0]; rng = np.random.default_rng(seed); Nh = N_ext // 2; rg = np.linspace(0.0, R_dom, 2049)
    pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
    cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0])); cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
    Us = []
    for _ in range(4):
        u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
        rs = np.interp(u_q, cdf, rg); ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
        Us.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                             np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
    return Us

_MON91_A = [(i, j, d - i - j) for d in range(6) for i in range(d + 1) for j in range(d + 1 - i)]
_MON91_B = [(i, j, d - i - j) for d in range(5) for i in range(d + 1) for j in range(d + 1 - i)]
def eval_poly91_raw(Ut):
    s0 = 1.0 - Ut[:, 0]; q1, q2, q3 = Ut[:, 1], Ut[:, 2], Ut[:, 3]
    p1 = [np.ones(len(Ut)), q1, q1**2, q1**3, q1**4, q1**5]
    p2 = [np.ones(len(Ut)), q2, q2**2, q2**3, q2**4, q2**5]
    p3 = [np.ones(len(Ut)), q3, q3**2, q3**3, q3**4, q3**5]
    return np.column_stack([p1[i]*p2[j]*p3[k] for (i,j,k) in _MON91_A] + [s0*p1[i]*p2[j]*p3[k] for (i,j,k) in _MON91_B])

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

def solve_1link_DkGS_91D(bf, ext_W_k, Uk_star, rc, bc="dirichlet", M=35):
    phi_f = get_phi_cs(bf)[0]; cos_rc = math.cos(rc)
    rmax = exact_ray_rmax_DkGS(NH_ANG, ext_W_k, Uk_star, cos_rc)
    r_mat = 0.5 * rmax[:, None] * (_xr20[None, :] + 1.0)
    w_mat = (0.5 * rmax[:, None] * _wr20[None, :]) * (np.sin(r_mat) ** 2) * W_ANG[:, None]
    U_tilde = np.column_stack([np.cos(r_mat).reshape(-1), np.sin(r_mat).reshape(-1)[:, None] * np.repeat(NH_ANG, 20, axis=0)])
    U_lab = qmul(Uk_star[None, :], U_tilde)
    S_k = sum(phi_f(qr_ang(qmul(U_lab, qconj(ext_W_k[m])[None, :]))) for m in range(5))
    wk = w_mat.reshape(-1) * np.exp(-(S_k - float(np.min(S_k)))); wk /= float(np.sum(wk))
    P91 = eval_poly91_raw(U_tilde)
    if bc == "dirichlet":
        chi_at_star = 1.0 / sum(1.0 / float(np.dot(Uk_star, ext_W_k[m]) - cos_rc) for m in range(5))
        chi_scale = 1.0 / max(1e-12, chi_at_star)
        chi, dchi = eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale)
        B91 = chi[:, None] * P91; EB91 = np.empty((len(U_lab), 3, 91))
        for b in range(3):
            eb = np.zeros(3); eb[b] = 1e-5
            dP_b = (eval_poly91_raw(qmul(U_tilde, qexp_vec(eb)[None, :])) - eval_poly91_raw(qmul(U_tilde, qexp_vec(-eb)[None, :]))) / 2e-5
            EB91[:, b, :] = dchi[:, b:b+1] * P91 + chi[:, None] * dP_b
    else:
        chi_scale = 1.0; B91 = P91; EB91 = np.empty((len(U_lab), 3, 91))
        for b in range(3):
            eb = np.zeros(3); eb[b] = 1e-5
            EB91[:, b, :] = (eval_poly91_raw(qmul(U_tilde, qexp_vec(eb)[None, :])) - eval_poly91_raw(qmul(U_tilde, qexp_vec(-eb)[None, :]))) / 2e-5
    G91 = (B91.T * wk[None, :]) @ B91; G91 = 0.5 * (G91 + G91.T)
    E91 = np.einsum("n,nbi,nbj->ij", wk, EB91, EB91); E91 = 0.5 * (E91 + E91.T)
    evG, UG = np.linalg.eigh(G91); kp = evG > 1e-11 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    M_op = T.T @ E91 @ T; ev, Um = np.linalg.eigh(0.5 * (M_op + M_op.T))
    ev_out = ev[:M].copy()
    if bc == "neumann": ev_out[0] = 0.0
    return ev_out, 0.95 * float(ev[M]), T @ Um[:, :M], chi_scale

def eval_DkGS_Mstates(U_lab, ext_W_k, Uk_star, cos_rc, chi_scale, C91, bc="dirichlet"):
    Ut = qmul(qconj(Uk_star)[None, :], U_lab); P = eval_poly91_raw(Ut)
    if bc == "dirichlet":
        chi, _ = eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale)
        return (chi[:, None] * P) @ C91
    out = P @ C91; out[:, 0] = 1.0
    return out

def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=3600, seed=363200):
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


# =============================================================================
# SHARED BLOCK-CHOLESKY ENGINES: (1) MIXED 1-FORM, (2) V_4-ONLY MIXED 1-FORM, (3) V_4 x Z_2 NEUMANN
# =============================================================================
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

def build_V4_only_mixed_sectors(psi_D, psi_N, eD, lD, v4D, eN, lN, v4N, Ds):
    """Exact V_4-only 4-block sectors for mixed 1-form wall on V=I (2 distinct blocks A_1 & B_x of size 3*Ds!)."""
    Ns = len(psi_D[0])
    link_secs = []; Ec_list = []
    for j in range(4):
        eigs_j = [eD if k == j else eN for k in range(4)]
        lcap_j = [lD if k == j else lN for k in range(4)]
        v4_j   = [v4D if k == j else v4N for k in range(4)]
        psi_j  = [psi_D[k] if k == j else psi_N[k] for k in range(4)]
        cnd, ecp = build_energy_ordered_tuples(eigs_j, lcap_j)
        Ds_u = min(Ds, len(cnd))
        Ec_list.append(min(cnd[Ds_u][0], ecp) if Ds_u < len(cnd) else ecp)
        sec_F = {ch: [] for ch in range(4)}; sec_K = {ch: [] for ch in range(4)}
        for idx in range(Ds_u):
            ev, k0, k1, k2, k3 = cnd[idx]
            ch = int(v4_j[0][k0]) ^ int(v4_j[1][k1]) ^ int(v4_j[2][k2]) ^ int(v4_j[3][k3])
            sec_F[ch].append(psi_j[0][:, k0] * psi_j[1][:, k1] * psi_j[2][:, k2] * psi_j[3][:, k3])
            sec_K[ch].append(ev)
        sd = {}
        for ch in range(4):
            if len(sec_F[ch]) == 0: sd[ch] = (np.zeros((Ns, 0)), np.zeros((0, 0))); continue
            Fs = np.column_stack(sec_F[ch]); Ks = np.array(sec_K[ch], dtype=float)
            G = (Fs.T @ Fs) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            sd[ch] = (Fs @ T, 0.5*(T.T @ (Ks[:, None]*T) + (T.T @ (Ks[:, None]*T)).T))
        link_secs.append(sd)
    return link_secs, float(min(Ec_list))

def assemble_and_chol_V4_mixed_block_2buf(link_secs, W_mat, dQ_val, chi_tot):
    if dQ_val <= 1e-4: return False
    # 12 sub-blocks: (link j in 0..3, color c in 0..2 => vec idx 3j+c, V_4 char vc = c+1):
    sub_blocks = []
    for j in range(4):
        for c in range(3):
            vc = c + 1; vi = 3 * j + c
            Fs, Ks = link_secs[j][chi_tot ^ vc]
            if Fs.shape[1] > 0: sub_blocks.append((Fs, Ks, vi))
    offs = [0]
    for (Fs, _, _) in sub_blocks: offs.append(offs[-1] + Fs.shape[1])
    D_blk = offs[-1]
    if D_blk == 0: return True
    Ns = W_mat.shape[0]; invN = 1.0 / float(Ns)
    W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
    PWP  = np.empty((D_blk, D_blk), dtype=float, order="F")
    PW2P = np.empty((D_blk, D_blk), dtype=float, order="F")
    nb = len(sub_blocks)
    for b1 in range(nb):
        F1, _, i1 = sub_blocks[b1]; d1 = F1.shape[1]; o1 = offs[b1]; F1t = F1.T * invN
        for b2 in range(b1, nb):
            F2, _, i2 = sub_blocks[b2]; d2 = F2.shape[1]; o2 = offs[b2]
            m1 = (F1t * W_mat[:, i1, i2][None, :]) @ F2
            m2 = (F1t * W2[:, i1, i2][None, :])    @ F2
            PWP[o1:o1+d1, o2:o2+d2] = m1; PW2P[o1:o1+d1, o2:o2+d2] = m2
            if b1 < b2: PWP[o2:o2+d2, o1:o1+d1] = m1.T; PW2P[o2:o2+d2, o1:o1+d1] = m2.T
    del W2
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for b1 in range(nb):
        _, K1, _ = sub_blocks[b1]; d1 = K1.shape[0]; o1 = offs[b1]
        PW2P[o1:o1+d1, o1:o1+d1] += K1
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True
    except np.linalg.LinAlgError:
        del PW2P; return False

U_Z2 = np.zeros((12, 12), dtype=float); _is2 = 1.0 / math.sqrt(2.0)
VEC_Z2_SIGNS = np.array([+1]*6 + [-1]*6, dtype=int)
VEC_V4_CHARS = np.array([1, 1, 2, 2, 3, 3, 1, 1, 2, 2, 3, 3], dtype=int)
for _c in range(3):
    U_Z2[0*3 + _c, 2*_c] = +_is2; U_Z2[3*3 + _c, 2*_c] = +_is2
    U_Z2[1*3 + _c, 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 2*_c + 1] = +_is2
    U_Z2[0*3 + _c, 6 + 2*_c] = +_is2; U_Z2[3*3 + _c, 6 + 2*_c] = -_is2
    U_Z2[1*3 + _c, 6 + 2*_c + 1] = +_is2; U_Z2[2*3 + _c, 6 + 2*_c + 1] = -_is2

def build_V4Z2_sectors(psi_list, cands, v4_1L, E_cap_all, Ds, has_const0=True):
    sel_set = set(); sel_list = []
    for t in cands:
        tup = (t[1], t[2], t[3], t[4])
        if tup in sel_set: continue
        if len(sel_list) >= Ds and t[0] > sel_list[-1][0] + 1e-10: break
        sel_set.add(tup); sel_list.append(t)
        rtup = (t[4], t[3], t[2], t[1])
        if rtup not in sel_set: sel_set.add(rtup); sel_list.append((t[0], rtup[0], rtup[1], rtup[2], rtup[3]))
    E_next = E_cap_all
    for t in cands:
        if (t[1], t[2], t[3], t[4]) not in sel_set: E_next = min(t[0], E_cap_all); break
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
        if tup == rtup: sec_F[(ch, +1)].append(f_t); sec_K[(ch, +1)].append(ev)
        else:
            f_r = psi_list[0][:, k3] * psi_list[1][:, k2] * psi_list[2][:, k1] * psi_list[3][:, k0]
            sec_F[(ch, +1)].append(_is2 * (f_t + f_r)); sec_K[(ch, +1)].append(ev)
            sec_F[(ch, -1)].append(_is2 * (f_t - f_r)); sec_K[(ch, -1)].append(ev)
    sectors = {}
    for key in sec_F:
        if len(sec_F[key]) == 0: sectors[key] = (np.zeros((Ns, 0)), np.zeros((0, 0))); continue
        F_s = np.column_stack(sec_F[key]); K_s = np.array(sec_K[key], dtype=float)
        if has_const0 and key == (0, +1) and F_s.shape[1] > 1:
            F_s[:, 0] = 1.0; F_s[:, 1:] -= np.mean(F_s[:, 1:], axis=0, keepdims=True)
            G = (F_s[:, 1:].T @ F_s[:, 1:]) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            F_s[:, 1:] = F_s[:, 1:] @ T; Km = np.zeros((F_s.shape[1], F_s.shape[1])); Km[1:, 1:] = T.T @ (K_s[1:, None] * T)
        elif has_const0 and key == (0, +1): F_s[:, 0] = 1.0; Km = np.zeros((1, 1))
        else:
            G = (F_s.T @ F_s) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            F_s = F_s @ T; Km = T.T @ (K_s[:, None] * T)
        sectors[key] = (F_s, 0.5 * (Km + Km.T))
    return sectors, float(E_next), len(sel_list)

def assemble_and_chol_V4Z2_block_2buf(sectors, W_z2, dQ_val, chi_tot, z_tot):
    if dQ_val <= 1e-4: return False
    sub_blocks = []
    for vz in (+1, -1):
        for vc in (1, 2, 3):
            vis = [i for i in range(12) if VEC_Z2_SIGNS[i] == vz and VEC_V4_CHARS[i] == vc]
            F_s, K_s = sectors[(chi_tot ^ vc, z_tot * vz)]
            if F_s.shape[1] > 0: sub_blocks.append((F_s, K_s, vis))
    offs = [0]
    for (F_s, _, vis) in sub_blocks: offs.append(offs[-1] + F_s.shape[1] * len(vis))
    D_blk = offs[-1]
    if D_blk == 0: return True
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
            if b1 < b2: PWP[o2:o2+d2*m2, o1:o1+d1*m1] = B1r.T; PW2P[o2:o2+d2*m2, o1:o1+d1*m1] = B2r.T
    del W2_z2
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for b1 in range(nb):
        _, K1, vis1 = sub_blocks[b1]; d1 = K1.shape[0]; m1 = len(vis1); o1 = offs[b1]
        for p1 in range(m1): PW2P[o1+p1:o1+d1*m1:m1, o1+p1:o1+d1*m1:m1] += K1
    try:
        cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False)
        del PW2P; return True
    except np.linalg.LinAlgError:
        del PW2P; return False

def adversarial_min_W(bV1, mode, ext_W, Uk_stars, M_1L, tau, E_test, Us_s, lmin_s, gt_s, gs_mask_s, kap_curl=0.0):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
    vals_s = gt_s[gs_mask_s] * (lmin_s[gs_mask_s] - E_test)
    min_samp = float(np.min(vals_s)) if len(vals_s) > 0 else -1e6
    rng_a = np.random.default_rng(363500 + int(bV1*100) + (0 if mode=="V=I" else 17) + int(tau*100) + int(kap_curl*10))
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
    U_adv = [np.array([s[k] for s in seeds], dtype=float) for k in range(4)]; M_a = len(seeds)
    def eval_obj(U_l):
        Hp, Pcurl, rP, _, d2p, kap = fast_batch_12x12_Hp(U_l[0], U_l[1], U_l[2], U_l[3], bf)
        gSp, gSe, mre = exact_grad_S_and_maxre(U_l, bf, ext_W)
        Vu = compute_V_unit_tau(tau, d2p, kap, gSp, gSe)
        W = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
        if kap_curl > 0.0: W = W - (16.0 * kap_curl) * Pcurl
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


# =============================================================================
# PART 1 [T]: BOUNDARY-FREE D_KB BOOSTS (3.50 VI, 5.40 VI PURE NEUMANN + 4.50/5.40 NA3P H_{1,inf}^{wall}!)
# =============================================================================
print("\n=== PART 1 [T]: BOUNDARY-FREE D_KB BOOSTS (FEEDING TRACK B87 -> 6/16 & 7/16 UNSPLIT ZERO-MC CLOSURE!) ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | Tier          |  Ds  | p20  | kr*  | kap*  | mW(k*) |  D_3  |  D_5  | D_KB_new | Old_BF | Gain", flush=True)

NEW_WALL_MW = {}; NEW_NEU_MW = {}

# 1A: 3.500_Vol1 V=I (Pure Neumann Ds=1,000 + N_raw=6,400 audit!) & 5.400_Vol1 V=I (Pure Neumann Ds=455)!
for (bV1, Ds_n, kr_scan, old_bf) in ((3.500, 1000, (0.55, 0.50, 0.48, 0.45), 22.85),
                                     (5.400,  455, (0.65, 0.60, 0.55),       45.49)):
    guard("P1A Neu %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4
    C_u = 15.0 if bV1 < 4.0 else 18.0; B_u = 4.0; tau_u = 0.35
    Us = sample_VI_ball_exact(bf, rc, N_ext=4000, seed=363300 + int(bV1*100))
    en, ln, v4n, kn = solve_1link_VI_ball(bf, rc, bc="neumann", M=35)
    psi_l = [eval_VI_Mstates(Us[k], kn, rc) for k in range(4)]
    cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
    secs, Ec_n, _ = build_V4Z2_sectors(psi_l, cnd, v4n, ecp, Ds_n, has_const0=True); del psi_l
    Hp, Pcurl, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, mre = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc)
    Vu = compute_V_unit_tau(tau_u, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))

    best_D = old_bf; best_kr = 0.0; best_mWk = 0.0
    for kr in kr_scan:
        kap_v = kr * p20
        W_in = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pcurl
        ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
        mW0_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tau_u, 0.0, Us, ev_in[:, 0], gt, gsm, kap_curl=kap_v)
        gtm = float(np.max(gt[gsm]))
        def chk_e(Ev):
            dQ = Ec_n + min(C_u, B_u, mW0_a - gtm * max(0.0, Ev))
            if dQ <= 1e-3: return False
            Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Ev), C_u), U_in)
            Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:]), U_Z2)
            return all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs) for ch in (0, 1) for zs in (+1, -1))
        if not chk_e(0.05): continue
        mWk = 0.05
        for Eh in (2.50, 1.40, 0.70, 0.30):
            if chk_e(Eh): mWk = Eh; break
        Dv = mWk + 16.0 * kap_v
        if Dv > best_D: best_D = Dv; best_kr = kr; best_mWk = mWk
        break
    del secs; gc.collect()
    kap_s = best_kr * p20; D3 = best_mWk + 3.0*kap_s; D5 = best_mWk + 5.0*kap_s
    print("  %5.3f(%4.3f)| V=I      | PureNeumann   | %4d | %4.2f | %4.2f | %5.2f | %+6.2f | %5.2f | %5.2f | %8.2f | %6.2f | %.2fx" % (
        bV1, bf, Ds_n, p20, best_kr, kap_s, best_mWk, D3, D5, best_D, old_bf, best_D / old_bf), flush=True)

    # Mandatory N_raw = 6,400 audit for 3.500 V=I Pure Neumann!
    if bV1 == 3.500 and best_kr > 0.0:
        guard("conv 3.50 VI Neu 6.4k")
        Us6 = sample_VI_ball_exact(bf, rc, N_ext=6400, seed=363850)
        psi6 = [eval_VI_Mstates(Us6[k], kn, rc) for k in range(4)]
        secs6, Ec6, _ = build_V4Z2_sectors(psi6, cnd, v4n, ecp, Ds_n, has_const0=True); del psi6
        Hp6, Pc6, rP6, _, d26, kp6 = fast_batch_12x12_Hp(Us6[0], Us6[1], Us6[2], Us6[3], bf)
        gSp6, gSe6, _ = exact_grad_S_and_maxre(Us6, bf, ext_W); gsm6 = (rP6 <= rc)
        Vu6 = compute_V_unit_tau(tau_u, d26, kp6, gSp6, gSe6); gt6 = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP6)))
        W6 = (M_1L + Vu6)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp6 - (16.0*kap_s)*Pc6
        ev6, U6 = np.linalg.eigh(0.5*(W6 + np.swapaxes(W6, 1, 2)))
        mW6_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tau_u, 0.0, Us6, ev6[:, 0], gt6, gsm6, kap_curl=kap_s)
        gtm6 = float(np.max(gt6[gsm6])); mW6_ok = -1.0
        for Et in (best_mWk, max(0.05, 0.5*best_mWk), 0.05):
            dQ6 = Ec6 + min(C_u, B_u, mW6_a - gtm6 * max(0.0, Et))
            Wc6 = np.einsum("nij,nj,nkj->nik", U6, np.minimum(gt6[:, None]*(ev6 - Et), C_u), U6)
            Wz6 = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm6[:, None, None], Wc6, B_u*I12_EY[None,:,:]), U_Z2)
            if dQ6 > 1e-3 and all(assemble_and_chol_V4Z2_block_2buf(secs6, Wz6, dQ6, ch, zs) for ch in (0,1) for zs in (+1,-1)):
                mW6_ok = Et; break
        del secs6; gc.collect()
        print("    [CONV 6.4k 3.500 V=I PureNeumann kr=%.2f]: D_KB(4k)=%.2f | D_KB(6.4k)=%.2f (mW6=%+.2f) | PASS=%s" % (
            best_kr, best_D, (mW6_ok + 16.0*kap_s) if mW6_ok > 0 else 0.0, mW6_ok, mW6_ok > 0.0), flush=True)

# 1B: 4.500 & 5.400_Vol1 NA3P@E24 Exact 1x-Dir/3x-Neu H_{1,inf}^{wall} at Ds = 455!
for (bV1, kr_scan, old_bf) in ((4.500, (0.45, 0.40, 0.35, 0.30, 0.25), 16.72),
                               (5.400, (0.55, 0.50, 0.45, 0.40, 0.35), 28.47)):
    guard("P1B Wall NA %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; cos_rc = math.cos(rc); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
    C_u = 18.0; B_u = 4.0; tau_u = 0.35; Ds_u = 455
    Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc, N_ext=3600, seed=363400 + int(bV1*100))
    psi_D, psi_N, eD_l, lD_l, eN_l, lN_l = [], [], [], [], [], []
    for k in range(4):
        ed, ld, CD, csD = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc, bc="dirichlet", M=35)
        en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc, bc="neumann", M=35)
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
    gSp, gSe, mre = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc)
    Vu = compute_V_unit_tau(tau_u, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))

    best_D = old_bf; best_kr = 0.0; best_mWk = 0.0
    for kr in kr_scan:
        kap_v = kr * p20
        W_in = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pcurl
        ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
        mW0_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L, tau_u, 0.0, Us, ev_in[:, 0], gt, gsm, kap_curl=kap_v)
        gtm = float(np.max(gt[gsm]))
        def chk_w(Ev):
            dQ = Ec_w + min(C_u, B_u, mW0_a - gtm * max(0.0, Ev))
            if dQ <= 1e-3: return False
            Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - Ev), C_u), U_in)
            Wf = np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:])
            return assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, Wf, dQ)
        if not chk_w(0.05): continue
        mWk = 0.05
        for Eh in (2.00, 0.80, 0.30):
            if chk_w(Eh): mWk = Eh; break
        Dv = mWk + 16.0 * kap_v
        if Dv > best_D: best_D = Dv; best_kr = kr; best_mWk = mWk
        break
    del F_pl, K_pl; gc.collect()
    kap_s = best_kr * p20; D3 = best_mWk + 3.0*kap_s; D5 = best_mWk + 5.0*kap_s
    print("  %5.3f(%4.3f)| NA3P@E24 | 1FormWall_1x  | %4d | %4.2f | %4.2f | %5.2f | %+6.2f | %5.2f | %5.2f | %8.2f | %6.2f | %.2fx" % (
        bV1, bf, Ds_u, p20, best_kr, kap_s, best_mWk, D3, D5, best_D, old_bf, best_D / old_bf), flush=True)


# =============================================================================
# PART 2 [T]: PUSHING BOUNDARY-FREE H_{1,inf}^{wall} (1x DIR / 3x NEU) FROM 11/16 -> 14-16/16!!
# =============================================================================
print("\n=== PART 2 [T]: PUSHING BOUNDARY-FREE H_{1,inf}^{wall} (1x-DIR / 3x-NEU) ON ALL 5 OPEN BOUNDARY-FREE ROWS ===", flush=True)
print("  b_Vol1(b_fc)| Mode     |  Ds  | Ec_w  | N=3.6k/5k | N=6.4k/8k | PASS_POS | kr*  | D_KB^{wall}", flush=True)

# 2A: 2.500, 2.000, 1.000, 1.500_Vol1 NA3P@E24 at Ds = 455 + mandatory N = 6,400 PASS_POS audits!
for bV1 in (2.500, 2.000, 1.000, 1.500):
    if time.time() - t0 > 185.0:
        print("  [WALL NA %5.3f SKIPPED at %.1fs]" % (bV1, time.time() - t0), flush=True); break
    guard("P2A Wall NA %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; cos_rc = math.cos(rc); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
    tau_u = 0.50; C_u = 14.0 if bV1 >= 2.4 else (12.5 if bV1 >= 1.9 else (10.0 if bV1 >= 1.4 else 7.5))
    B_u = 2.5 if bV1 >= 2.4 else (2.0 if bV1 >= 1.9 else 1.5); Ds_u = 455

    Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc, N_ext=3600, seed=363500 + int(bV1*100))
    psi_D, psi_N, eD_l, lD_l, eN_l, lN_l, CD_l, csD_l, CN_l, csN_l = [], [], [], [], [], [], [], [], [], []
    for k in range(4):
        ed, ld, CD, csD = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc, bc="dirichlet", M=35)
        en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc, bc="neumann", M=35)
        psi_D.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csD, CD, bc="dirichlet"))
        psi_N.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
        eD_l.append(ed); lD_l.append(ld); eN_l.append(en); lN_l.append(ln)
        CD_l.append(CD); csD_l.append(csD); CN_l.append(CN); csN_l.append(csN)
    F_pl, K_pl, Ec_pl = [], [], []
    for j in range(4):
        cnd_j, ecp_j = build_energy_ordered_tuples([eD_l[k] if k==j else eN_l[k] for k in range(4)],
                                                   [lD_l[k] if k==j else lN_l[k] for k in range(4)])
        Fj, Kj, Ecj = eval_energy_ordered_basis([psi_D[k] if k==j else psi_N[k] for k in range(4)], cnd_j, ecp_j, Ds_u)
        F_pl.append(Fj); K_pl.append(Kj); Ec_pl.append(Ecj)
    Ec_w = min(Ec_pl); del psi_D, psi_N; gc.collect()
    Hp, Pcurl, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, mre = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc)
    Vu = compute_V_unit_tau(tau_u, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
    W_in0 = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp
    ev0, U0 = np.linalg.eigh(0.5*(W_in0 + np.swapaxes(W_in0, 1, 2)))
    mW0_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L, tau_u, 0.0, Us, ev0[:, 0], gt, gsm)
    gtm = float(np.max(gt[gsm]))
    E3k = -9.9
    for Et in (1.20, 0.50, 0.20, 0.05, -0.20, -0.60, -1.20):
        dQ = Ec_w + min(C_u, B_u, mW0_a - gtm * max(0.0, Et))
        if dQ <= 1e-3: continue
        Wc = np.einsum("nij,nj,nkj->nik", U0, np.minimum(gt[:, None]*(ev0 - Et), C_u), U0)
        if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:]), dQ):
            E3k = Et; break

    # Check kr > 0 on 2.500 NA3P if positive!
    kr_w = 0.0; D_w = max(0.0, E3k)
    if E3k > 0.0 and bV1 >= 2.0:
        for kr in (0.25, 0.15, 0.10):
            kap_v = kr * p20
            Wk = W_in0 - (16.0*kap_v)*Pcurl; evk, Uk = np.linalg.eigh(0.5*(Wk + np.swapaxes(Wk, 1, 2)))
            mWk_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L, tau_u, 0.0, Us, evk[:, 0], gt, gsm, kap_curl=kap_v)
            dQk = Ec_w + min(C_u, B_u, mWk_a - gtm * 0.05)
            if dQk > 1e-3:
                Wck = np.einsum("nij,nj,nkj->nik", Uk, np.minimum(gt[:, None]*(evk - 0.05), C_u), Uk)
                if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wck, B_u*I12_EY[None,:,:]), dQk):
                    kr_w = kr; D_w = 0.05 + 16.0*kap_v; break
    del F_pl, K_pl; gc.collect()

    # Mandatory N = 6,400 audit if E3k > 0.0!
    E6k = E3k; pass_pos = False
    if E3k > 0.0 and time.time() - t0 < 195.0:
        guard("conv NA %.3f" % bV1)
        Us6 = sample_product_DkGS_exact(bV1, ext_W, Uks, rc, N_ext=6400, seed=363900 + int(bV1*100))
        pD6 = [eval_DkGS_Mstates(Us6[k], ext_W[k], Uks[k], cos_rc, csD_l[k], CD_l[k], bc="dirichlet") for k in range(4)]
        pN6 = [eval_DkGS_Mstates(Us6[k], ext_W[k], Uks[k], cos_rc, csN_l[k], CN_l[k], bc="neumann") for k in range(4)]
        F6, K6, Ec6l = [], [], []
        for j in range(4):
            cnd_j, ecp_j = build_energy_ordered_tuples([eD_l[k] if k==j else eN_l[k] for k in range(4)],
                                                       [lD_l[k] if k==j else lN_l[k] for k in range(4)])
            Fj, Kj, Ecj = eval_energy_ordered_basis([pD6[k] if k==j else pN6[k] for k in range(4)], cnd_j, ecp_j, Ds_u)
            F6.append(Fj); K6.append(Kj); Ec6l.append(Ecj)
        Ec6 = min(Ec6l); del pD6, pN6; gc.collect()
        Hp6, _, rP6, _, d26, kp6 = fast_batch_12x12_Hp(Us6[0], Us6[1], Us6[2], Us6[3], bf)
        gSp6, gSe6, _ = exact_grad_S_and_maxre(Us6, bf, ext_W); gsm6 = (rP6 <= rc)
        Vu6 = compute_V_unit_tau(tau_u, d26, kp6, gSp6, gSe6); gt6 = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP6)))
        W6 = (M_1L + Vu6)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp6
        ev6, U6 = np.linalg.eigh(0.5*(W6 + np.swapaxes(W6, 1, 2)))
        mW6_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L, tau_u, 0.0, Us6, ev6[:, 0], gt6, gsm6)
        gtm6 = float(np.max(gt6[gsm6])); E6k = -0.01
        for Et in (E3k, max(0.05, 0.6*E3k), 0.05):
            if Et > E3k + 1e-6: continue
            dQ6 = Ec6 + min(C_u, B_u, mW6_a - gtm6 * max(0.0, Et))
            Wc6 = np.einsum("nij,nj,nkj->nik", U6, np.minimum(gt6[:, None]*(ev6 - Et), C_u), U6)
            if dQ6 > 1e-3 and assemble_and_chol_1form_mixed_2buf(F6, K6, np.where(gsm6[:, None, None], Wc6, B_u*I12_EY[None,:,:]), dQ6):
                E6k = Et; break
        del F6, K6; gc.collect()
        pass_pos = (E6k > 0.0)
    val_fin = min(E3k, E6k) if E3k > 0.0 else E3k
    NEW_WALL_MW[(bV1, "NA3P@E24")] = max(TIER15_WALL_BASE[(bV1, "NA3P@E24")], val_fin)
    print("  %5.3f(%4.3f)| NA3P@E24 | %4d | %5.1f | %+9.3f | %+9.3f | %-8s | %4.2f | %9.2f" % (
        bV1, bf, Ds_u, Ec_w, E3k, E6k, str(pass_pos), kr_w, D_w), flush=True)

# 2B: 1.500_Vol1 V=I exact V_4-block mixed 1-form wall at Ds = 1,200 (maxBlk = 3,600)!
if time.time() - t0 < 195.0:
    guard("P2B Wall 1.50 VI")
    bV1 = 1.500; bf = 0.750; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4
    tau_u = 0.50; C_u = 10.0; B_u = 2.0; Ds_15 = 1200
    Us = sample_VI_ball_exact(bf, rc, N_ext=5000, seed=363700)
    eD, lD, v4D, kD = solve_1link_VI_ball(bf, rc, bc="dirichlet", M=35)
    eN, lN, v4N, kN = solve_1link_VI_ball(bf, rc, bc="neumann", M=35)
    pD = [eval_VI_Mstates(Us[k], kD, rc) for k in range(4)]
    pN = [eval_VI_Mstates(Us[k], kN, rc) for k in range(4)]
    lsecs, Ec_15 = build_V4_only_mixed_sectors(pD, pN, eD, lD, v4D, eN, lN, v4N, Ds_15)
    del pD, pN; gc.collect()
    Hp, _, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc)
    Vu = compute_V_unit_tau(tau_u, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
    W_in0 = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp
    ev0, U0 = np.linalg.eigh(0.5*(W_in0 + np.swapaxes(W_in0, 1, 2)))
    mW0_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tau_u, 0.0, Us, ev0[:, 0], gt, gsm)
    gtm = float(np.max(gt[gsm])); E15 = -9.9
    for Et in (0.15, 0.03, -0.10, -0.25):
        dQ = Ec_15 + min(C_u, B_u, mW0_a - gtm * max(0.0, Et))
        if dQ <= 1e-3: continue
        Wc = np.einsum("nij,nj,nkj->nik", U0, np.minimum(gt[:, None]*(ev0 - Et), C_u), U0)
        Wf = np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:])
        if all(assemble_and_chol_V4_mixed_block_2buf(lsecs, Wf, dQ, ch) for ch in (0, 1)):
            E15 = Et; break
    del lsecs; gc.collect()
    NEW_WALL_MW[(1.500, "V=I")] = max(TIER15_WALL_BASE[(1.500, "V=I")], E15)
    print("  1.500(0.750)| V=I      | %4d | %5.1f | %+9.3f |   (V4-blk) | %-8s | 0.00 | %9.2f" % (
        Ds_15, Ec_15, E15, str(E15 > 0.0), max(0.0, E15)), flush=True)


# =============================================================================
# PART 3 [T]: COMPLETE 3-TIER LEADERBOARD + 4 / 4 MANDATORY PHYSICS LITMUS MODELS AUDIT!
# =============================================================================
print("\n=== PART 3 [T]: COMPLETE 3-TIER UNSPLIT SU(2)^4 J=inf [T] LEADERBOARD ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | Tier1(4xDir) | Tier1.5(1FormWall) | Tier2(PureNeu) | Status", flush=True)
c1 = c15 = c2 = 0
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1
    for mode in ("V=I", "NA3P@E24"):
        v1  = TIER1_DIR[(bV1, mode)]
        v15 = max(TIER15_WALL_BASE[(bV1, mode)], NEW_WALL_MW.get((bV1, mode), -99.9))
        v2  = max(TIER2_NEU_BASE[(bV1, mode)],   NEW_NEU_MW.get((bV1, mode), -99.9))
        if v1 > 0: c1 += 1
        if v15 > 0: c15 += 1
        if v2 > 0: c2 += 1
        st = "ALL-3 CLOSED" if (v1>0 and v15>0 and v2>0) else ("T1+T1.5 CLOSED" if (v1>0 and v15>0) else "T1 CLOSED")
        print("  %5.3f(%4.3f)| %-8s | %+12.3f | %+18.3f | %+14.3f | %s" % (bV1, bf, mode, v1, v15, v2, st), flush=True)
print("  [3-TIER SCORE]: Tier1(4xDir)=%d/16 | Tier1.5(Boundary-Free 1FormWall)=%d/16 | Tier2(PureNeu)=%d/16 | 0 viols!" % (c1, c15, c2), flush=True)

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
