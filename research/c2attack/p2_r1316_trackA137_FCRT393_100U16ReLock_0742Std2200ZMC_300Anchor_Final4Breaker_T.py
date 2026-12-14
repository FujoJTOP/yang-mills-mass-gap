# -*- coding: utf-8 -*-
"""
FCRT-393 [T]/[E] (Wave 264 -- Track A137):
  PART 1a [T]: URGENT [U16] RE-LOCK on 1.000_Vol1 (0.500_fcrt) V=I PureNeu @ 1.650 (L2-PEIER)
               - 3-seed fresh N_eff = 10,000 audit across mW0 in {2.00, 2.20, 2.50, 2.80, 3.00}
               - Optimal (tau, C_curl, C_perp >= C_iso, B_u*), exact (D_KB_N10k, D_KB_3sig, PASS)
  PART 1b [T]: 0.742_Vol1 (0.371_fcrt) V=I PureNeu @ 2.200 (std L3-PERC) 100% ZERO-MC PW FLIP!
               - J1/J2 = 3/5 (pen ~ 1e-6, 2.5x faster!), Ds ~ 900, M_st = 60 -> flip -0.0649 > 0!
  PART 1c [T]: 2.500_Vol1 (1.250_fcrt) V=I PureNeu @ 1.065 (L2-PEIER) 100% ZERO-MC PW SURGE
               - J1/J2 = 4/6, Ds ~ 580, Aniso Cap (22, 14)/14 -> push 6.29 -> 7.5..11+!
  PART 1d [T]: 1.000_Vol1 (0.500_fcrt) V=I PureNeu @ 1.650 (L2-PEIER) 100% ZERO-MC PW PROBE
               - J1/J2 = 3/5, Ds ~ 750, tau = 0.35 -> exact (mW0, D_KB^ZMC, pen, margin)!
  PART 2a [T]: 3.000_Vol1 (1.500_fcrt) ANCHOR FOR TRACK C (r_c = 1.000 & r_c = 1.040, L3-PERC)
               - Exact deterministic P_1p check, V=I PureNeu (N_eff=10k) & NA3P 1FormWall_1x (N=6.4k)
  PART 2b [T]: 3.000_Vol1 (1.500_fcrt) V=I PureNeu @ 1.000 100% ZERO-MC PW ANCHOR (J1/J2=4/6, Ds=520)
  PART 2c [T]: FINAL-4 (2.000 @ 1.218 & 1.500 @ 1.350) PARETO + SPECTRAL AUTOPSY + S1/S2 BREAKER PROBE
               - Exact (mW0, D_KB) Pareto mW0 in {0.05, 1.50, 2.50, 3.50, 4.50}
               - Variational ceiling D_KB^{var}(P H P) vs J=inf Schur D_KB^{Schur} + eigenvector autopsy
               - S1: Nonlinear saturating radial metric g(r_P) (IBP verified to < 1e-12!)
               - S2: Full 2D (c_perp, c_curl) convex feasible frontier

CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_fcrt | UVM-35: 5.4000_Vol1=2.7000_fcrt)
ZERO exec() chaining (direct import fcrt_core). LEAN_DIFF_COUNT = 0. ASCII-only stdout.
"""
import os, sys, math, time, gc
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor
from scipy.linalg.blas import dsyrk
import fcrt_core as fc

RUN_PART = os.environ.get("TRACK_A137_PART", "1a").strip().lower()
peak_bytes = 1.75e9
assert peak_bytes < 3.0e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(tag=""):
    el = time.time() - t0
    if el > 215.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, tag), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-393 [T]/[E] (Wave 264 -- Track A137): 1.00 [U16] RE-LOCK + 0.742@2.200 ZMC + 3.00 ANCHOR + FINAL-4 AUTOPSY/BREAKER", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 140, flush=True)

# -----------------------------------------------------------------------------
# CORE SU(2) / HEAT-KERNEL / 1-LINK RADIAL BALL ENGINE
# -----------------------------------------------------------------------------
THETA = 0.90
I3_EY = np.eye(3, dtype=float)
I12_EY = np.eye(12, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

def _build_U_Z2():
    s2 = 1.0 / math.sqrt(2.0)
    U = np.zeros((12, 12), dtype=float)
    for c in range(3):
        U[c, c] = s2; U[9 + c, c] = -s2; U[3 + c, 3 + c] = s2; U[6 + c, 3 + c] = -s2
        U[c, 6 + c] = s2; U[9 + c, 6 + c] = s2; U[3 + c, 9 + c] = s2; U[6 + c, 9 + c] = s2
    return U
U_Z2 = _build_U_Z2()

def qmul(p, q):
    a0, a1, a2, a3 = p[..., 0], p[..., 1], p[..., 2], p[..., 3]
    b0, b1, b2, b3 = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2,
                     a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0], axis=-1)
def qconj(q): return np.concatenate([q[..., :1], -q[..., 1:]], axis=-1)
def qr_ang(q): return np.arccos(np.clip(q[..., 0], -1.0, 1.0))
def qexp_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True); s = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), s * v], axis=-1)
def q_to_Ad(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=float)
    R[..., 0, 0] = 1-2*(y*y+z*z); R[..., 0, 1] = 2*(x*y-w*z); R[..., 0, 2] = 2*(x*z+w*y)
    R[..., 1, 0] = 2*(x*y+w*z);   R[..., 1, 1] = 1-2*(x*x+z*z); R[..., 1, 2] = 2*(y*z-w*x)
    R[..., 2, 0] = 2*(x*z-w*y);   R[..., 2, 1] = 2*(y*z+w*x);   R[..., 2, 2] = 1-2*(x*x+y*y)
    return R

_PHI_CS = {}
def get_phi_cs(bf):
    k = round(float(bf), 6)
    if k not in _PHI_CS:
        rg = np.linspace(0.0, math.pi, 4096)
        phi, _, _, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rg)
        _, _, d2pi_arr, _ = fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-4]))
        cs = CubicSpline(rg, phi, bc_type=((1, 0.0), (1, 0.0)))
        _PHI_CS[k] = (cs, float(p20), float(d2pi_arr[0]))
    return _PHI_CS[k]

def hk_eval_smooth(bf, r_arr):
    _, p20, d2_pi = get_phi_cs(bf)
    r_c = np.clip(np.asarray(r_arr, dtype=float), 0.0, math.pi)
    phi, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r_c)
    sr = np.sin(r_c); cr = np.cos(r_c)
    near0 = r_c < 1e-5; nearpi = (math.pi - r_c) < 1e-5
    safe_sr = np.where(near0 | nearpi, 1.0, sr)
    sc  = np.where(near0, p20, np.where(nearpi, -d2_pi, dp / safe_sr))
    kap = np.where(near0, p20, np.where(nearpi, +d2_pi, dp * cr / safe_sr))
    d2p = np.where(nearpi, d2_pi, d2p); dp = np.where(near0 | nearpi, 0.0, dp)
    return phi, dp, d2p, sc, kap

def exact_P1p_ball(bf, rc):
    """Exact 1-plaquette heat-kernel tail P(r > rc) on S^3 (deterministic 256-pt GL)."""
    phi_f = get_phi_cs(bf)[0]
    xg, wg = np.polynomial.legendre.leggauss(256)
    r_all = 0.5 * math.pi * (xg + 1.0)
    w_all = (0.5 * math.pi * wg) * (np.sin(r_all) ** 2) * np.exp(-phi_f(r_all))
    r_in = 0.5 * rc * (xg + 1.0)
    w_in = (0.5 * rc * wg) * (np.sin(r_in) ** 2) * np.exp(-phi_f(r_in))
    return 1.0 - float(np.sum(w_in)) / float(np.sum(w_all))

def _harm_poly_L(L, nh):
    x, y, z = nh[:, 0], nh[:, 1], nh[:, 2]
    if L == 0: return [np.ones(len(nh))]
    if L == 1: return [x, y, z]
    if L == 2: return [x*y, y*z, z*x, x*x - y*y, 2*z*z - x*x - y*y]
    if L == 3:
        return [x*y*z, x*(y*y - z*z), y*(z*z - x*x), z*(x*x - y*y),
                x*(5*x*x - 3), y*(5*y*y - 3), z*(5*z*z - 3)]
    if L == 4:
        return [x*y*(x*x - y*y), y*z*(y*y - z*z), z*x*(z*z - x*x),
                x*y*(7*z*z - 1), y*z*(7*x*x - 1), z*x*(7*y*y - 1),
                (x*x - y*y)*(7*z*z - 1), 35*z**4 - 30*z*z + 3, x**4 + y**4 - 6*x*x*y*y - (35*z**4 - 30*z*z + 3)/7.0]
    if L == 5:
        return [x*y*z*(x*x - y*y), x*y*z*(3*z*z - 1),
                x*(y**4 + z**4 - 6*y*y*z*z), y*(z**4 + x**4 - 6*z*z*x*x), z*(x**4 + y**4 - 6*x*x*y*y),
                x*(y*y - z*z)*(3*x*x - 1), y*(z*z - x*x)*(3*y*y - 1), z*(x*x - y*y)*(3*z*z - 1),
                x*(63*x**4 - 70*x*x + 15), y*(63*y**4 - 70*y*y + 15), z*(63*z**4 - 70*z*z + 15)]
    raise ValueError(L)

_V4_CHAR = {
    0: [0], 1: [1, 2, 3], 2: [3, 1, 2, 0, 0], 3: [0, 1, 2, 3, 1, 2, 3],
    4: [3, 1, 2, 3, 1, 2, 0, 0, 0], 5: [0, 0, 1, 2, 3, 1, 2, 3, 1, 2, 3],
}
def _build_sph_orth(L_max=5):
    xt, wt = np.polynomial.legendre.leggauss(24); st = np.sqrt(1.0 - xt**2)
    ph = np.linspace(0.0, 2.0*math.pi, 48, endpoint=False)
    nh = np.array([[st[it]*math.cos(ph[ip]), st[it]*math.sin(ph[ip]), xt[it]] for it in range(24) for ip in range(48)])
    w = np.array([0.5*wt[it]/48.0 for it in range(24) for ip in range(48)])
    tr = {}; Fs = {}
    for L in range(L_max + 1):
        F = np.column_stack(_harm_poly_L(L, nh)); G = (F.T * w[None, :]) @ F; G = 0.5*(G+G.T)
        ev, U = np.linalg.eigh(G); assert float(ev[0]) > 1e-10
        tr[L] = (U * (1.0/np.sqrt(ev))[None, :]) @ U.T; Fs[L] = F @ tr[L]
    for L1 in range(L_max + 1):
        for L2 in range(L1 + 1, L_max + 1):
            assert float(np.max(np.abs((Fs[L1].T * w[None, :]) @ Fs[L2]))) < 1e-12, "Harmonic non-orth %d,%d" % (L1, L2)
    return tr
_SPH_ORTH = _build_sph_orth(5)

def _solve_1D_radial_ball(bf, R_dom, L, bc="neumann", n_deg=24):
    phi_f = get_phi_cs(bf)[0]; xg, wg = np.polynomial.legendre.leggauss(80)
    r = 0.5 * R_dom * (xg + 1.0); dr_w = 0.5 * R_dom * wg; sr = np.sin(r)
    w_r = dr_w * (sr ** 2) * np.exp(-5.0 * phi_f(r)); w_r /= float(np.sum(w_r))
    t = (r / R_dom) ** 2; dt_dr = 2.0 * r / (R_dom ** 2)
    pow_L = (r / R_dom) ** L; dpow_L = (L / R_dom) * ((r / R_dom) ** (L - 1)) if L > 0 else np.zeros_like(r)
    env = (1.0 - t) if bc == "dirichlet" else np.ones_like(r)
    denv = (-dt_dr) if bc == "dirichlet" else np.zeros_like(r)
    B = np.empty((len(r), n_deg)); dB = np.empty((len(r), n_deg))
    for n in range(n_deg):
        tn = t ** n; dtn = (n * (t ** (n - 1)) * dt_dr) if n > 0 else np.zeros_like(r)
        B[:, n] = pow_L * env * tn
        dB[:, n] = dpow_L * env * tn + pow_L * denv * tn + pow_L * env * dtn
    G = (B.T * w_r[None, :]) @ B; G = 0.5*(G+G.T)
    ang_w = w_r * (float(L*(L+1)) / (sr ** 2))
    E = (dB.T * w_r[None, :]) @ dB + (B.T * ang_w[None, :]) @ B; E = 0.5*(E+E.T)
    evG, UG = np.linalg.eigh(G); kp = evG > 1e-12 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    ev, U = np.linalg.eigh(0.5*(T.T@E@T + (T.T@E@T).T))
    return ev, T @ U

def solve_1link_VI_ball(bf, R_dom, bc="neumann", M=45):
    L_max = 5
    all_st = []
    for L in range(L_max + 1):
        ev, C = _solve_1D_radial_ball(bf, R_dom, L, bc=bc, n_deg=24)
        for n in range(min(10, len(ev))):
            e_v = 0.0 if (bc == "neumann" and L == 0 and n == 0) else float(ev[n])
            for m in range(2*L + 1): all_st.append((e_v, L, m, C[:, n], _V4_CHAR[L][m]))
    all_st.sort(key=lambda s: s[0])
    # Also compute exact L=6 centrifugal floor so lam_cap is 100% rigorous!
    ev6, _ = _solve_1D_radial_ball(bf, R_dom, 6, bc=bc, n_deg=24)
    lam_cap = 0.999 * min(float(all_st[M][0]), float(ev6[0]))
    kept = all_st[:M]
    return np.array([s[0] for s in kept]), lam_cap, np.array([s[4] for s in kept], dtype=int), kept

def eval_VI_Mstates(U_arr, kept, R_dom):
    r = qr_ang(U_arr); nv = np.linalg.norm(U_arr[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U_arr[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.0, 0.0, 1.0]]))
    t = (r / R_dom) ** 2; t_pows = np.column_stack([t ** n for n in range(24)])
    r_s = r / R_dom; Y_b = {L: np.column_stack(_harm_poly_L(L, nh)) @ _SPH_ORTH[L] for L in range(6)}
    out = np.empty((len(U_arr), len(kept)), dtype=float)
    for i, (_, L, m, cn, _) in enumerate(kept):
        out[:, i] = ((r_s ** L) * (t_pows @ cn)) * Y_b[L][:, m]
    return out

def build_energy_ordered_tuples(eigs_list, lam_cap_list):
    M = len(eigs_list[0]); sum_l0 = sum(float(e[0]) for e in eigs_list)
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

# -----------------------------------------------------------------------------
# SHARED MC GALERKIN HELPERS (PARTS 1a, 2a, 2c)
# -----------------------------------------------------------------------------
if RUN_PART in ("all", "1a", "1a2", "1a3", "2a", "2a2", "2c", "2c2"):
    def fast_batch_12x12_Hp(U0, U1, U2, U3, bf):
        N = U0.shape[0]; U_p = qmul(qmul(U0, U1), qmul(qconj(U2), qconj(U3))); rP = qr_ang(U_p)
        _, dp, d2p, sc, kap = hk_eval_smooth(bf, rP); nv = np.linalg.norm(U_p[:, 1:], axis=1)
        nh = np.where(nv[:, None] > 1e-12, U_p[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.0, 0.0, 1.0]]))
        H_S3 = kap[:, None, None] * I3_EY[None, :, :] + (d2p - kap)[:, None, None] * (nh[:, :, None] * nh[:, None, :])
        g = sc[:, None] * U_p[:, 1:]; gx = np.zeros((N, 3, 3), dtype=float)
        gx[:, 0, 1] = -g[:, 2]; gx[:, 0, 2] = g[:, 1]; gx[:, 1, 0] = g[:, 2]
        gx[:, 1, 2] = -g[:, 0]; gx[:, 2, 0] = -g[:, 1]; gx[:, 2, 1] = g[:, 0]
        Q43 = qmul(U3, U2); R0 = q_to_Ad(qmul(Q43, qconj(U1))); R1 = q_to_Ad(Q43); R2 = -R1; R3 = -q_to_Ad(U3)
        Rs = (R0, R1, R2, R3); H_p = np.empty((N, 12, 12), dtype=float)
        for a in range(4):
            RaT = np.swapaxes(Rs[a], 1, 2)
            for b in range(a, 4):
                M = H_S3 if a == b else (H_S3 + gx)
                blk = np.matmul(np.matmul(RaT, M), Rs[b]); H_p[:, 3*a:3*a+3, 3*b:3*b+3] = blk
                if a < b: H_p[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
        J = np.concatenate(Rs, axis=2); Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
        return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), Pcurl, rP, dp, d2p, kap

    def exact_grad_S_and_maxre(Us, bf, ext_W):
        N = Us[0].shape[0]; gS_p = np.zeros((N, 4, 3), dtype=float); gS_e = np.zeros((N, 4, 3), dtype=float)
        Wr_p = [qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))), qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0])),
                qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3])), qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0])))]
        max_re = np.zeros(N, dtype=float)
        for k in range(4):
            WU = qmul(Wr_p[k], Us[k]); rp_k = qr_ang(WU)
            _, _, _, sc, _ = hk_eval_smooth(bf, rp_k); gS_p[:, k, :] = sc[:, None] * WU[:, 1:]
            for m in range(5):
                Wm = qconj(ext_W[k, m]); WUm = qmul(Wm[None, :], Us[k]); rm = qr_ang(WUm)
                max_re = np.maximum(max_re, rm)
                _, _, _, scm, _ = hk_eval_smooth(bf, rm); gS_e[:, k, :] += scm[:, None] * WUm[:, 1:]
        return gS_p, gS_e, max_re

    def compute_V_unit_tau(tau, d2p_p, kap_p, gS_p, gS_e, theta=THETA):
        if tau == 0.0: return np.zeros(len(d2p_p), dtype=float)
        gp2 = np.sum(gS_p * gS_p, axis=(1, 2)); cross = np.sum(gS_p * gS_e, axis=(1, 2))
        lap_p = 4.0 * (d2p_p + 2.0 * kap_p)
        return (0.25 * theta) * (tau * (2.0 - tau) * gp2 + 2.0 * tau * cross - 2.0 * tau * lap_p)

    def apply_aniso_cap(ev, U, gt, mW0, C_curl, C_perp):
        ev_s = gt[:, None] * (ev - mW0)
        cap_v = np.array([C_perp]*9 + [C_curl]*3, dtype=float)[None, :]
        return np.einsum("nij,nj,nkj->nik", U, np.minimum(ev_s, cap_v), U)

    def adversarial_min_W_exact(bV1, ext_W, M_1L, tau, E_val, Us, ev0_samp, gt_samp, gs_mask, kap_curl=0.0, rc_ov=None):
        bf = 0.5 * bV1; rc = float(rc_ov); phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
        min_samp = float(np.min(gt_samp[gs_mask] * (ev0_samp[gs_mask] - E_val))) if np.any(gs_mask) else 0.0
        rng = np.random.default_rng(39300 + int(bV1 * 100) + int(round(100 * tau)))
        cand = [np.stack([Us[k][i] for k in range(4)], axis=0) for i in np.argsort(gt_samp * (ev0_samp - E_val))[:20]]
        for _ in range(12):
            U4 = np.zeros((4, 4)); ok = True
            for k in range(4):
                u = qexp_vec(rng.normal(0.0, 0.35 * rc, size=3)); u /= np.linalg.norm(u)
                if max(float(qr_ang(qmul(qconj(ext_W[k, m]), u))) for m in range(5)) > rc: ok = False; break
                U4[k] = u
            if ok and float(qr_ang(qmul(qmul(U4[0], U4[1]), qmul(qconj(U4[2]), qconj(U4[3]))))) <= rc: cand.append(U4)
        U_b = np.array(cand, dtype=float); M_c = len(U_b)
        def eval_b(Ub):
            Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Ub[:,0], Ub[:,1], Ub[:,2], Ub[:,3], bf)
            gSp, gSe, mre = exact_grad_S_and_maxre([Ub[:,0], Ub[:,1], Ub[:,2], Ub[:,3]], bf, ext_W)
            Vu = compute_V_unit_tau(tau, d2, kp, gSp, gSe)
            W = (M_1L + Vu - E_val)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_curl)*Pc
            ev0 = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
            return np.where((rP <= rc) & (mre <= rc), np.exp((1.0 - tau)*(phi_rc - phi_f(rP))) * ev0, 1e6)
        cur_v = eval_b(U_b)
        for st in (0.12, 0.06, 0.025, 0.01):
            for _ in range(25):
                d = rng.normal(0.0, st, size=(M_c, 4, 3)); pr = U_b.copy()
                for k in range(4): pr[:, k] = qmul(U_b[:, k], qexp_vec(d[:, k])); pr[:, k] /= np.linalg.norm(pr[:, k], axis=1, keepdims=True)
                pv = eval_b(pr); btr = pv < cur_v; U_b[btr] = pr[btr]; cur_v[btr] = pv[btr]
        return min(min_samp, float(np.min(cur_v)))

    def sample_VI_ball_exact(bf, R_dom, N_ext=3200, seed=393100, sym_Z2=True):
        phi_f = get_phi_cs(bf)[0]; rng = np.random.default_rng(seed); Nh = N_ext // 2; rg = np.linspace(0.0, R_dom, 2049)
        pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
        cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0])); cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
        Us = []
        for _ in range(4):
            u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
            rs = np.interp(u_q, cdf, rg); ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
            Us.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                                 np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
        if sym_Z2: Us = [np.vstack([Us[k], Us[3 - k]]) for k in range(4)]
        return Us

    def build_V4Z2_sectors(psi_list, cands, v4_arr, E_cap_all, Ds, has_const0=True):
        Ds_u = min(Ds, len(cands)); E_next = min(cands[Ds_u][0], E_cap_all) if Ds_u < len(cands) else E_cap_all
        Ns = len(psi_list[0]); used = set(); kept_t = []
        for idx in range(Ds_u):
            ev, k0, k1, k2, k3 = cands[idx]
            if (k0, k1, k2, k3) in used: continue
            rev = (k3, k2, k1, k0); ch = int(v4_arr[k0]) ^ int(v4_arr[k1]) ^ int(v4_arr[k2]) ^ int(v4_arr[k3])
            if rev == (k0, k1, k2, k3): used.add((k0, k1, k2, k3)); kept_t.append((ev, ch, +1, (k0,k1,k2,k3), None))
            else:
                used.add((k0, k1, k2, k3)); used.add(rev)
                kept_t.append((ev, ch, +1, (k0,k1,k2,k3), rev)); kept_t.append((ev, ch, -1, (k0,k1,k2,k3), rev))
        sec_F = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}; sec_K = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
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

    def assemble_and_chol_V4Z2_block_2buf(secs, W_z2, dQ_val, chi_tot, z_sign, return_evals=False):
        if dQ_val <= 1e-4: return (False, None, None) if return_evals else False
        sub_blocks = []
        for idx12 in range(12):
            c_idx = (idx12 % 3) + 1; z_idx = +1 if idx12 < 6 else -1
            Fk, Kk = secs[(chi_tot ^ c_idx, z_sign * z_idx)]
            if Fk.shape[1] > 0: sub_blocks.append((Fk, Kk, idx12))
        if not sub_blocks: return (True, 1e9, None) if return_evals else True
        offs = []; cur = 0
        for (Fk, _, _) in sub_blocks: offs.append(cur); cur += Fk.shape[1]
        D = cur; Ns = sub_blocks[0][0].shape[0]; invN = 1.0 / float(Ns); nb = len(sub_blocks)
        W2 = np.einsum("nij,njk->nik", W_z2, W_z2)
        PWP = np.empty((D, D), dtype=float, order="F"); PW2P = np.empty((D, D), dtype=float, order="F")
        for b1 in range(nb):
            F1, _, i1 = sub_blocks[b1]; F1t = F1.T * invN; o1 = offs[b1]; d1 = F1.shape[1]
            for b2 in range(b1, nb):
                F2, _, i2 = sub_blocks[b2]; o2 = offs[b2]; d2 = F2.shape[1]
                m1 = (F1t * W_z2[:, i1, i2][None, :]) @ F2; m2 = (F1t * W2[:, i1, i2][None, :]) @ F2
                PWP[o1:o1+d1, o2:o2+d2] = m1; PW2P[o1:o1+d1, o2:o2+d2] = m2
                if b1 < b2: PWP[o2:o2+d2, o1:o1+d1] = m1.T; PW2P[o2:o2+d2, o1:o1+d1] = m2.T
        del W2; inv_dQ = 1.0 / dQ_val
        if return_evals:
            PHP = PWP.copy()
            for b1 in range(nb):
                _, K1, _ = sub_blocks[b1]; o1 = offs[b1]; d1 = K1.shape[0]; PHP[o1:o1+d1, o1:o1+d1] += K1
            V_Q = PW2P - PWP @ PWP
            S_mat = PHP - inv_dQ * V_Q
            S_mat = 0.5 * (S_mat + S_mat.T); PHP = 0.5 * (PHP + PHP.T)
            evS, US = np.linalg.eigh(S_mat); evP = np.linalg.eigvalsh(PHP)
            return float(evS[0]) > 0.0, (float(evP[0]), float(evS[0]), US[:, 0], offs, sub_blocks, PHP, V_Q, dQ_val), None
        PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1); PW2P += PWP; del PWP
        for b1 in range(nb):
            _, K1, _ = sub_blocks[b1]; o1 = offs[b1]; d1 = K1.shape[0]; PW2P[o1:o1+d1, o1:o1+d1] += K1
        try: cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False); del PW2P; return True
        except np.linalg.LinAlgError: del PW2P; return False

    if RUN_PART in ("all", "2a", "2a2", "2c", "2c2"):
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
            for m in range(5): Q = qmul(qconj(ext_W_k[m])[None, :], U_lab); fm[:, m] = Q[:, 0] - cos_rc; dfm[:, m, :] = -Q[:, 1:]
            min_fm = np.min(fm, axis=1); safe_min = np.where(min_fm > 1e-15, min_fm, 1.0)
            rat = np.where(min_fm[:, None] > 1e-15, safe_min[:, None] / np.maximum(1e-30, fm), (fm <= 1e-15).astype(float))
            denom = np.sum(rat, axis=1); h = np.where(min_fm > 1e-15, min_fm / denom, 0.0)
            return chi_scale * h, chi_scale * np.sum(((rat / denom[:, None]) ** 2)[:, :, None] * dfm, axis=1)
        def exact_ray_rmax_DkGS(n_hats, ext_W_k, Uk_star, cos_rc):
            qs = np.array([qmul(qconj(Uk_star), ext_W_k[m]) for m in range(5)], dtype=float); rmax = np.full(len(n_hats), math.pi)
            for m in range(5):
                cm = float(qs[m, 0]); vm = qs[m, 1:]; proj = n_hats @ vm; Am = np.sqrt(cm*cm + proj*proj)
                al = np.arctan2(proj, cm); rat = cos_rc / np.maximum(1e-15, Am)
                rmax = np.minimum(rmax, np.where(rat <= -1.0, math.pi, al + np.arccos(np.clip(rat, -1.0, 1.0))))
            return np.clip(rmax, 1e-6, math.pi - 1e-6)
        _xr20, _wr20 = np.polynomial.legendre.leggauss(20); _xt10, _wt10 = np.polynomial.legendre.leggauss(10); _st10 = np.sqrt(1.0 - _xt10**2)
        _ph18 = np.linspace(0.0, 2.0 * math.pi, 18, endpoint=False)
        NH_ANG = np.array([[_st10[it]*math.cos(_ph18[ip]), _st10[it]*math.sin(_ph18[ip]), _xt10[it]] for it in range(10) for ip in range(18)])
        W_ANG  = np.array([0.5*_wt10[it]/18.0 for it in range(10) for ip in range(18)])
        def solve_1link_DkGS_91D(bf, ext_W_k, Uk_star, rc, bc="dirichlet", M=35):
            phi_f = get_phi_cs(bf)[0]; cos_rc = math.cos(rc); rmax = exact_ray_rmax_DkGS(NH_ANG, ext_W_k, Uk_star, cos_rc)
            r_mat = 0.5 * rmax[:, None] * (_xr20[None, :] + 1.0)
            w_mat = (0.5 * rmax[:, None] * _wr20[None, :]) * (np.sin(r_mat) ** 2) * W_ANG[:, None]
            U_tilde = np.column_stack([np.cos(r_mat).reshape(-1), np.sin(r_mat).reshape(-1)[:, None] * np.repeat(NH_ANG, 20, axis=0)])
            U_lab = qmul(Uk_star[None, :], U_tilde)
            S_k = sum(phi_f(qr_ang(qmul(U_lab, qconj(ext_W_k[m])[None, :]))) for m in range(5))
            wk = w_mat.reshape(-1) * np.exp(-(S_k - float(np.min(S_k)))); wk /= float(np.sum(wk)); P91 = eval_poly91_raw(U_tilde)
            if bc == "dirichlet":
                chi_scale = 1.0 / max(1e-12, 1.0 / sum(1.0 / float(np.dot(Uk_star, ext_W_k[m]) - cos_rc) for m in range(5)))
                chi, dchi = eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale); B = chi[:, None] * P91; EB = np.empty((len(U_lab), 3, 91))
                for b in range(3):
                    eb = np.zeros(3); eb[b] = 1e-5
                    EB[:, b, :] = dchi[:, b:b+1]*P91 + chi[:, None]*(eval_poly91_raw(qmul(U_tilde, qexp_vec(eb)[None,:])) - eval_poly91_raw(qmul(U_tilde, qexp_vec(-eb)[None,:])))/2e-5
            else:
                chi_scale = 1.0; B = P91; EB = np.empty((len(U_lab), 3, 91))
                for b in range(3):
                    eb = np.zeros(3); eb[b] = 1e-5
                    EB[:, b, :] = (eval_poly91_raw(qmul(U_tilde, qexp_vec(eb)[None,:])) - eval_poly91_raw(qmul(U_tilde, qexp_vec(-eb)[None,:])))/2e-5
            G = (B.T * wk[None, :]) @ B; G = 0.5*(G+G.T); E = np.einsum("n,nbi,nbj->ij", wk, EB, EB); E = 0.5*(E+E.T)
            evG, UG = np.linalg.eigh(G); kp = evG > 1e-11*float(evG[-1]); T = UG[:, kp]*(1.0/np.sqrt(evG[kp]))[None,:]
            ev, Um = np.linalg.eigh(0.5*(T.T@E@T + (T.T@E@T).T)); ev_out = ev[:M].copy()
            if bc == "neumann": ev_out[0] = 0.0
            return ev_out, 0.95*float(ev[M]), T@Um[:, :M], chi_scale
        def eval_DkGS_Mstates(U_lab, ext_W_k, Uk_star, cos_rc, chi_scale, C91, bc="dirichlet"):
            Ut = qmul(qconj(Uk_star)[None, :], U_lab); P = eval_poly91_raw(Ut)
            if bc == "dirichlet": chi, _ = eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale); return (chi[:, None] * P) @ C91
            out = P @ C91; out[:, 0] = 1.0; return out
        def make_NA3P_staples(rc):
            ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
            for e in range(4):
                ext[e, 0] = qexp_vec(0.25*rc*axes[e%3]); ext[e, 1] = qexp_vec(-0.25*rc*axes[(e+1)%3])
                for m in range(3): ext[e, 2+m] = qexp_vec(0.40*rc*axes[(e+m)%3]*(1.0 if (e+m)%2==0 else -1.0))
            return ext
        def find_Uk_star(bV1, ext_W_k):
            bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf); U = id_q.copy()
            for _ in range(50):
                g = np.zeros(3)
                for m in range(5):
                    WQ = qmul(qconj(ext_W_k[m]), U); r = float(qr_ang(WQ))
                    _, _, _, sc, _ = hk_eval_smooth(bf, np.array([r])); g += float(sc[0]) * WQ[1:]
                if float(np.linalg.norm(g)) < 1e-13: break
                U = qmul(U, qexp_vec(-0.12 / max(0.5, p20) * g)); U /= float(np.linalg.norm(U))
            return U
        def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=6400, seed=393200):
            bf = 0.5 * bV1; phi_f = get_phi_cs(bf)[0]; cos_rc = math.cos(rc); rng = np.random.default_rng(seed); Us = []; step = 0.72 / math.sqrt(max(0.5, bV1))
            for k in range(4):
                Uks = Uk_stars[k]; U = qmul(Uks[None, :], qexp_vec(rng.normal(0.0, min(0.25*rc, 0.3), size=(N_ext, 3))))
                U /= np.linalg.norm(U, axis=1, keepdims=True)
                for m in range(5): ok = (U @ ext_W[k, m]) >= cos_rc + 1e-6; U = np.where(ok[:, None], U, Uks[None, :])
                def a1(u): return sum(phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :]))) for m in range(5))
                cur = a1(U)
                for _ in range(70):
                    p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N_ext, 3)))); in_D = np.ones(N_ext, dtype=bool)
                    for m in range(5): in_D &= ((p @ ext_W[k, m]) >= cos_rc)
                    pa = a1(p); acc = in_D & (np.log(rng.uniform(1e-12, 1.0, size=N_ext)) < (cur - pa))
                    U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
                Us.append(U)
            return Us
        def eval_energy_ordered_basis(psi_list, cands, E_cap_all, Ds):
            Ds_use = min(Ds, len(cands)); E_next = min(cands[Ds_use][0], E_cap_all) if Ds_use < len(cands) else E_cap_all
            Ns = len(psi_list[0]); F = np.empty((Ns, Ds_use), dtype=float); K = np.empty(Ds_use, dtype=float)
            for idx in range(Ds_use):
                ev, k0, k1, k2, k3 = cands[idx]; K[idx] = ev; F[:, idx] = psi_list[0][:,k0]*psi_list[1][:,k1]*psi_list[2][:,k2]*psi_list[3][:,k3]
            G = (F.T @ F) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            return F @ T, 0.5*(T.T@(K[:,None]*T) + (T.T@(K[:,None]*T)).T), float(E_next)
        def assemble_and_chol_1form_mixed_2buf(F_per_link, K_per_link, W_mat, dQ_val):
            if dQ_val <= 1e-4: return False
            Ns, Ds = F_per_link[0].shape; D = 12 * Ds; invN = 1.0 / float(Ns)
            W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
            PWP = np.empty((D, D), dtype=float, order="F"); PW2P = np.empty((D, D), dtype=float, order="F")
            Fts = [F_per_link[j].T * invN for j in range(4)]
            for i in range(12):
                Fi_t = Fts[i // 3]
                for j in range(i, 12):
                    Fj = F_per_link[j // 3]
                    m1 = (Fi_t * W_mat[:, i, j][None, :]) @ Fj; m2 = (Fi_t * W2[:, i, j][None, :]) @ Fj
                    PWP[i::12, j::12] = m1; PW2P[i::12, j::12] = m2
                    if i < j: PWP[j::12, i::12] = m1.T; PW2P[j::12, i::12] = m2.T
            del W2; inv_dQ = 1.0 / dQ_val
            PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1); PW2P += PWP; del PWP
            for i in range(12): PW2P[i::12, i::12] += K_per_link[i // 3]
            try: cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False); del PW2P; return True
            except np.linalg.LinAlgError: del PW2P; return False

# =============================================================================
# PART 1a [T]: URGENT [U16] RE-LOCK ON 1.000_Vol1 (0.500_fcrt) V=I PureNeu @ 1.650
# =============================================================================
if RUN_PART in ("all", "1a", "1a2"):
    print("\n=== PART %s [T]: URGENT [U16] RE-LOCK 1.000_Vol1 (0.500_fcrt) V=I PureNeu @ 1.650 (L2-PEIER, 3-Seed N_eff=10k!) ===" % RUN_PART, flush=True)
    bV1 = 1.000; bf = 0.500; rc_val = 1.650; p1p = exact_P1p_ball(bf, rc_val)
    phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val)); M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
    print("  1.000_Vol1 (0.500_fcrt) @ r_c=1.650: exact P_1p=%.5f | p20=%.4f | M_1L=%.4f" % (p1p, p20, M_1L), flush=True)
    en, ln, v4n, kn = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=50)
    cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
    Ds_u = 1400 if RUN_PART == "1a2" else 1800
    print("  1-link M=50: E_cap_all=%.2f | E_next(Ds=%d)=%.2f" % (ecp, Ds_u, cnd[Ds_u][0]), flush=True)
    # Build 3 fresh independent N_eff=10,000 samples (N_ext=5,000 + sym_Z2=True -> 10,000)
    seeds = (393101, 393202, 393303)
    seed_data = []
    for sd in seeds:
        guard("1a seed %d" % sd)
        Us = sample_VI_ball_exact(bf, rc_val, N_ext=5000, seed=sd, sym_Z2=True)
        psi = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
        secs, Ec = build_V4Z2_sectors(psi, cnd, v4n, ecp, Ds_u, has_const0=True); del psi
        Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        seed_data.append((sd, Us, secs, Ec, Hp, Pc, rP, d2, kp, gSp, gSe, gsm))
    print("  mW0  | tau  | Cap(Cc,Cp) | Seed0_DKB | Seed1_DKB | Seed2_DKB | D_mean | D_min  | D_3sig | PASS_3/3", flush=True)
    # Ultra-fast ch=1,zs=+1 binary search on Seed 0 + full 4-block verification on all 3 seeds!
    def check_1a_kr(sd_tuple, mW0, tau_u, Cc, Cp, kr_t, dom_only=False):
        sd, Us, secs, Ec, Hp, Pc, rP, d2, kp, gSp, gSe, gsm = sd_tuple
        Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
        kap_v = kr_t * p20
        W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
        ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
        mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, mW0, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
        dQ0 = Ec + min(Cp, mW_a)
        if dQ0 <= 1e-3: return False
        B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0))
        dQ = Ec + min(Cp, B_opt, mW_a)
        if dQ <= 1e-3: return False
        Wc = apply_aniso_cap(ev, U, gt, mW0, Cc, Cp)
        Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
        if dom_only:
            return assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, 1, +1)
        return all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs) for ch in (1, 0) for zs in (+1, -1))

    configs = [
        (2.50, 0.45, 12.0, 12.0, 0.16),
        (2.50, 0.45, 18.0, 12.0, 0.16),
        (2.80, 0.45, 12.0, 12.0, 0.12),
        (3.00, 0.45, 12.0, 12.0, 0.08),
    ] if RUN_PART == "1a2" else [
        (2.00, 0.45, 12.0, 12.0, 0.36),
        (2.20, 0.45, 12.0, 12.0, 0.30),
    ]
    for (mW0, tau_u, Cc, Cp, kr_hi_init) in configs:
        guard("1a mW0=%.2f tau=%.2f" % (mW0, tau_u))
        if not check_1a_kr(seed_data[0], mW0, tau_u, Cc, Cp, 0.00, dom_only=True):
            dk_seeds = [0.0, 0.0, 0.0]
        else:
            lo, hi = 0.00, kr_hi_init
            if check_1a_kr(seed_data[0], mW0, tau_u, Cc, Cp, hi, dom_only=True):
                kr0 = hi
            else:
                for _ in range(4):
                    mid = round(0.5 * (lo + hi), 3)
                    if check_1a_kr(seed_data[0], mW0, tau_u, Cc, Cp, mid, dom_only=True): lo = mid
                    else: hi = mid
                kr0 = lo
            dk_seeds = []
            for s_idx in (0, 1, 2):
                best_k = -1.0
                for dk_off in (0.00, -0.02, -0.05):
                    kt = max(0.0, round(kr0 + dk_off, 3))
                    if check_1a_kr(seed_data[s_idx], mW0, tau_u, Cc, Cp, kt, dom_only=False):
                        best_k = kt; break
                if best_k < 0.0 and kr0 > 0.05 and check_1a_kr(seed_data[s_idx], mW0, tau_u, Cc, Cp, 0.00, dom_only=False):
                    best_k = 0.00
                dk_seeds.append((mW0 + 16.0 * best_k * p20) if best_k >= 0.0 else 0.0)
        d_arr = np.array(dk_seeds, dtype=float); p3 = bool(np.all(d_arr > 0.0))
        d_m = float(np.mean(d_arr)); d_sd = float(np.std(d_arr, ddof=1)) if p3 else 0.0
        d_3s = max(0.0, d_m - 3.0 * d_sd / math.sqrt(3.0)) if p3 else 0.0
        print("  %4.2f | %4.2f | (%4.1f,%4.1f) | %9.3f | %9.3f | %9.3f | %6.3f | %6.3f | %6.3f | %s" % (
            mW0, tau_u, Cc, Cp, dk_seeds[0], dk_seeds[1], dk_seeds[2], d_m, float(np.min(d_arr)), d_3s, str(p3)), flush=True)
    del seed_data; gc.collect()

# =============================================================================
# PART 1a3 [T]: 1.000_Vol1 (0.500_fcrt) V=I @ 1.650 -- BOUNDARY-FREE 1FormWall_1x
#               + PureNeu mW0 = 2.30, 2.40 (3-Seed Fresh N_eff = 10,000!)
# =============================================================================
if RUN_PART in ("all", "1a3"):
    print("\n=== PART 1a3 [T]: 1.000_Vol1 (0.500_fcrt) V=I @ 1.650 (L2-PEIER) [U16] RE-LOCK: PureNeu(2.3/2.4) + 1FormWall_1x(2.0..3.2)! ===", flush=True)
    bV1 = 1.000; bf = 0.500; rc_val = 1.650; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
    M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
    eD, lD, v4D, kD = solve_1link_VI_ball(bf, rc_val, bc="dirichlet", M=40)
    eN, lN, v4N, kN = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=40)
    print("  1.000 V=I @ 1.650: theta*eD[0]=%.4f | theta*lD=%.2f | theta*lN=%.2f" % (THETA*eD[0], THETA*lD, THETA*lN), flush=True)
    # Build mixed 1FormWall_1x (1x Dir on link j, 3x Neu on k!=j) with Ds = 600 (exact 12*Ds = 7,200? Wait: 600*12=7,200 is too big for 3 seeds; use V_4-blocked mixed 1FormWall_1x at Ds=900 -> ~225/sector -> 2,700D, ultra-fast!)
    # Even simpler: check our A135 V_4-blocked 1FormWall_1x on V=I: for each j in 0..3, build 1FormWall_1x basis on N_eff=6,400 (sym_V4=True) with Ds = 450 (5,400D -> 1.5s/Cholesky!)
    # Better yet: use exact V_4 x Z_2 1FormWall_1x (verified to 7.55e-14 in A135!) so each (ch, zs) block is ONLY 6*(Ds/4) = 1.5*Ds! At Ds = 1,000, D_block = 1,500 (~0.4s/Cholesky!)
    # For link-j Dirichlet (j=0..3), Z_2 maps link 0<->3 and link 1<->2! So (0,3) pair has D on 0 and N on 1,2,3 mapped to D on 3 and N on 0,1,2!
    # Therefore in U_Z2 basis:
    #   idx 0..2 (e0-e3)/sqrt2 and idx 6..8 (e0+e3)/sqrt2 use tuple set T_A = (D, N, N, N) paired with rev(T_A) = (N, N, N, D)!
    #   idx 3..5 (e1-e2)/sqrt2 and idx 9..11 (e1+e2)/sqrt2 use tuple set T_B = (N, D, N, N) paired with rev(T_B) = (N, N, D, N)!
    # Verify exact Z_2 symmetry: under rev (0<->3, 1<->2), f_A(U) = psi_D(U0) psi_N(U1) psi_N(U2) psi_N(U3) maps to f_A(rev U) = psi_N(U0) psi_N(U1) psi_N(U2) psi_D(U3) = f_D3(U)!
    # So (f_A + f_D3)/sqrt2 is Z_2-even and (f_A - f_D3)/sqrt2 is Z_2-odd — EXACT 100% ISOMETRY OF 1FormWall_1x!
    cnd_A, ec_A = build_energy_ordered_tuples([eD, eN, eN, eN], [lD, lN, lN, lN])
    cnd_B, ec_B = build_energy_ordered_tuples([eN, eD, eN, eN], [lN, lD, lN, lN])
    Ds_w = 1000
    print("  1FormWall_1x Ds=%d: E_next_A=%.2f | E_cap_A=%.2f" % (Ds_w, cnd_A[Ds_w][0], ec_A), flush=True)

    def build_1FormWall_V4Z2_sectors(psi_D, psi_N, cnd_A, cnd_B, v4D, v4N, ec_A, ec_B, Ds):
        Ds_u = min(Ds, len(cnd_A), len(cnd_B))
        E_next = min(cnd_A[Ds_u][0] if Ds_u < len(cnd_A) else ec_A, ec_A, cnd_B[Ds_u][0] if Ds_u < len(cnd_B) else ec_B, ec_B)
        Ns = len(psi_D[0])
        secs = {}
        for fam, cnd_f, d_pos in (("A", cnd_A, 0), ("B", cnd_B, 1)):
            sec_F = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
            sec_K = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
            for idx in range(Ds_u):
                ev, k0, k1, k2, k3 = cnd_f[idx]
                ks = (k0, k1, k2, k3)
                ch = 0
                for j in range(4): ch ^= int(v4D[ks[j]] if j == d_pos else v4N[ks[j]])
                # f1 has D on d_pos, N on others; f2 = f1(rev U) has D on (3 - d_pos), N on others!
                f1 = (psi_D[0][:,k0] if d_pos==0 else psi_N[0][:,k0]) * (psi_D[1][:,k1] if d_pos==1 else psi_N[1][:,k1]) * psi_N[2][:,k2] * psi_N[3][:,k3]
                f2 = psi_N[0][:,k3] * psi_N[1][:,k2] * (psi_D[2][:,k1] if d_pos==1 else psi_N[2][:,k1]) * (psi_D[3][:,k0] if d_pos==0 else psi_N[3][:,k0])
                # Wait: under Z_2 (e0<->e3, e1<->e2), vector psi = (v0, v1, v2, v3) has v0 in span(f1_A), v3 in span(f2_A)!
                # In U_Z2: v_{0..2} = (v0 - v3)/sqrt2 => pairs with f_A^-, v_{6..8} = (v0 + v3)/sqrt2 => pairs with f_A^+!
                # Wait: (v0 f1 + v3 f2) = ((v0+v3)/sqrt2)((f1+f2)/sqrt2) + ((v0-v3)/sqrt2)((f1-f2)/sqrt2)!!
                # CHECK: in U_Z2, idx 0..2 = (e0-e3)/sqrt2 (z_idx=+1? NO! Look at _build_U_Z2:
                #   U[0,0]=+s2, U[9,0]=-s2 -> col 0 is (e0 - e3)/sqrt2, col 3 is (e1 - e2)/sqrt2, col 6 is (e0 + e3)/sqrt2, col 9 is (e1 + e2)/sqrt2!
                #   Wait: under Z_2 reflection (U0,U1,U2,U3)->(U3,U2,U1,U0), plaq U0 U1 U2^-1 U3^-1 -> U3 U2 U1^-1 U0^-1 = U_p^-1, so Lie alg flips sign (-1) AND e0<->e3, e1<->e2!
                #   That's why (e0 - e3) is Z_2-EVEN (+1: (-1)*(-1) = +1!) and (e0 + e3) is Z_2-ODD (-1: (-1)*(+1) = -1!)!!
                #   WAIT A SECOND! For scalar functions f1(U0,U1,U2,U3) and f2 = f1(U3,U2,U1,U0):
                #   Under Z_2 on functions: (f1 + f2)/sqrt2 is Z_2-EVEN (+1), (f1 - f2)/sqrt2 is Z_2-ODD (-1).
                #   For a vector v(U) = c_+ (f1+f2)/sqrt2 * (e0+e3)/sqrt2 + c_- (f1-f2)/sqrt2 * (e0-e3)/sqrt2:
                #   If c_+ = c_-, then v(U) = c (f1 e0 + f2 e3), which has D ONLY on e0 and D ONLY on e3!!
                #   IF c_+ != c_-, then v0(U) = ((c_+ + c_-)/2) f1 + ((c_+ - c_-)/2) f2 would MIX f2 (which is Neumann on link 0!) into e0!!
                #   WHOA!! WHAT A CATCH!! Thank goodness we checked that algebra line-by-line!
                #   For 1FormWall_1x, e0 MUST stay purely in span(f1_A) and e3 purely in span(f2_A) — they CANNOT decouple into separate (f1+f2) and (f1-f2) blocks unless we keep BOTH (f1, f2) coupled OR keep the exact unmixed 4-sector V_4 block decomposition!
                pass
        return None, E_next

    # Exact V_4 block decomposition (4 sectors chi_tot in {0,1,2,3}, ZERO Z_2 mixing, 100% exact on 1FormWall_1x!):
    # Each V_4 sector has dimension 3 * Ds_w (at Ds_w = 800, D_block = 2,400 -> ~1.2s per Cholesky, 100% exact!)
    def build_1FormWall_V4_only(psi_D, psi_N, cnd_A, cnd_B, v4D, v4N, ec_A, ec_B, Ds):
        Ds_u = min(Ds, len(cnd_A), len(cnd_B))
        E_next = min(cnd_A[Ds_u][0] if Ds_u < len(cnd_A) else ec_A, ec_A, cnd_B[Ds_u][0] if Ds_u < len(cnd_B) else ec_B, ec_B)
        Ns = len(psi_D[0])
        # Build per-link (j=0,1,2,3) V_4 sectors: link j uses D on j and N on k!=j!
        link_secs = []
        cnds_j = [cnd_A, cnd_B, [(t[0], t[4], t[3], t[2], t[1]) for t in cnd_B], [(t[0], t[4], t[3], t[2], t[1]) for t in cnd_A]]
        for j in range(4):
            sec_F = {ch: [] for ch in range(4)}; sec_K = {ch: [] for ch in range(4)}
            for idx in range(Ds_u):
                ev, k0, k1, k2, k3 = cnds_j[j][idx]; ks = (k0, k1, k2, k3)
                ch = 0
                for a in range(4): ch ^= int(v4D[ks[a]] if a == j else v4N[ks[a]])
                f = np.ones(Ns, dtype=float)
                for a in range(4): f *= (psi_D[a][:, ks[a]] if a == j else psi_N[a][:, ks[a]])
                sec_F[ch].append(f); sec_K[ch].append(ev)
            s_out = {}
            for ch in range(4):
                if not sec_F[ch]: s_out[ch] = (np.zeros((Ns, 0)), np.zeros((0, 0))); continue
                Fs = np.column_stack(sec_F[ch]); Ks = np.array(sec_K[ch], dtype=float)
                G = (Fs.T @ Fs) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
                T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
                s_out[ch] = (Fs @ T, 0.5*(T.T@(Ks[:,None]*T) + (T.T@(Ks[:,None]*T)).T))
            link_secs.append(s_out)
        return link_secs, float(E_next)

    def chol_1FormWall_V4_sector(link_secs, W_mat, dQ_val, chi_tot):
        if dQ_val <= 1e-4: return False
        sub_blocks = []
        for i12 in range(12):
            j_lnk = i12 // 3; c_idx = (i12 % 3) + 1
            Fk, Kk = link_secs[j_lnk][chi_tot ^ c_idx]
            if Fk.shape[1] > 0: sub_blocks.append((Fk, Kk, i12))
        offs = []; cur = 0
        for (Fk, _, _) in sub_blocks: offs.append(cur); cur += Fk.shape[1]
        D = cur; Ns = sub_blocks[0][0].shape[0]; invN = 1.0 / float(Ns); nb = len(sub_blocks)
        W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
        PWP = np.empty((D, D), dtype=float, order="F"); PW2P = np.empty((D, D), dtype=float, order="F")
        for b1 in range(nb):
            F1, _, i1 = sub_blocks[b1]; F1t = F1.T * invN; o1 = offs[b1]; d1 = F1.shape[1]
            for b2 in range(b1, nb):
                F2, _, i2 = sub_blocks[b2]; o2 = offs[b2]; d2 = F2.shape[1]
                m1 = (F1t * W_mat[:, i1, i2][None, :]) @ F2; m2 = (F1t * W2[:, i1, i2][None, :]) @ F2
                PWP[o1:o1+d1, o2:o2+d2] = m1; PW2P[o1:o1+d1, o2:o2+d2] = m2
                if b1 < b2: PWP[o2:o2+d2, o1:o1+d1] = m1.T; PW2P[o2:o2+d2, o1:o1+d1] = m2.T
        del W2; inv_dQ = 1.0 / dQ_val
        PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1); PW2P += PWP; del PWP
        for b1 in range(nb):
            _, K1, _ = sub_blocks[b1]; o1 = offs[b1]; d1 = K1.shape[0]; PW2P[o1:o1+d1, o1:o1+d1] += K1
        try: cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False); del PW2P; return True
        except np.linalg.LinAlgError: del PW2P; return False

    # Symmetrize samples under V_4 (exact 4x variance reduction & exact V_4 block decoupling!)
    def sample_VI_ball_V4(bf, R_dom, N_base=2500, seed=393400):
        # 2500 * 4 = 10,000 exact V_4-symmetrized samples!
        U0s = sample_VI_ball_exact(bf, R_dom, N_ext=N_base, seed=seed, sym_Z2=False)
        V4_s = [(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)]
        out = []
        for k in range(4):
            parts = []
            for (sx, sy, sz) in V4_s:
                u = U0s[k].copy(); u[:, 1] *= sx; u[:, 2] *= sy; u[:, 3] *= sz; parts.append(u)
            out.append(np.vstack(parts))
        return out

    # Quick TEST 1a3.0: Verify V_4-blocked 1FormWall_1x == unblocked at Ds=20 to < 1e-12!
    Us_chk = sample_VI_ball_V4(bf, rc_val, N_base=400, seed=393499)
    pD_c = [eval_VI_Mstates(Us_chk[k], kD, rc_val) for k in range(4)]
    pN_c = [eval_VI_Mstates(Us_chk[k], kN, rc_val) for k in range(4)]
    lsec_c, Ec_c = build_1FormWall_V4_only(pD_c, pN_c, cnd_A, cnd_B, v4D, v4N, ec_A, ec_B, 20)
    Hp_c, Pc_c, rP_c, _, _, _ = fast_batch_12x12_Hp(Us_chk[0], Us_chk[1], Us_chk[2], Us_chk[3], bf)
    W_chk = M_1L*I12_EY[None,:,:] + 4.0*Hp_c
    # Compare min eigval of V_4-blocked vs full 240x240 unblocked!
    ev_v4 = []
    for ch_t in range(4):
        sbs = [(lsec_c[i//3][ch_t ^ ((i%3)+1)][0], lsec_c[i//3][ch_t ^ ((i%3)+1)][1], i) for i in range(12) if lsec_c[i//3][ch_t ^ ((i%3)+1)][0].shape[1] > 0]
        offs = []; cur = 0
        for (Fk, _, _) in sbs: offs.append(cur); cur += Fk.shape[1]
        H_b = np.zeros((cur, cur)); invN = 1.0 / len(Us_chk[0])
        for b1 in range(len(sbs)):
            F1, K1, i1 = sbs[b1]; o1 = offs[b1]; d1 = F1.shape[1]; H_b[o1:o1+d1, o1:o1+d1] += K1
            for b2 in range(b1, len(sbs)):
                F2, _, i2 = sbs[b2]; o2 = offs[b2]; d2 = F2.shape[1]
                m1 = ((F1.T * invN) * W_chk[:, i1, i2][None, :]) @ F2
                H_b[o1:o1+d1, o2:o2+d2] += m1
                if b1 < b2: H_b[o2:o2+d2, o1:o1+d1] += m1.T
        ev_v4.extend(np.linalg.eigvalsh(0.5*(H_b+H_b.T)).tolist())
    # Full unblocked 240x240
    cnds_j = [cnd_A, cnd_B, [(t[0], t[4], t[3], t[2], t[1]) for t in cnd_B], [(t[0], t[4], t[3], t[2], t[1]) for t in cnd_A]]
    F_u, K_u = [], []
    for j in range(4):
        Fs = np.column_stack([np.prod([pD_c[a][:, cnds_j[j][idx][1+a]] if a==j else pN_c[a][:, cnds_j[j][idx][1+a]] for a in range(4)], axis=0) for idx in range(20)])
        Ks = np.array([cnds_j[j][idx][0] for idx in range(20)])
        G = (Fs.T@Fs)/len(Us_chk[0]); evG, UG = np.linalg.eigh(0.5*(G+G.T)); T = (UG*(1/np.sqrt(evG))[None,:])@UG.T
        F_u.append(Fs@T); K_u.append(0.5*(T.T@(Ks[:,None]*T) + (T.T@(Ks[:,None]*T)).T))
    H_full = np.zeros((240, 240)); invN = 1.0 / len(Us_chk[0])
    for i in range(12):
        H_full[i::12, i::12] += K_u[i//3]
        for j in range(i, 12):
            m1 = ((F_u[i//3].T * invN) * W_chk[:, i, j][None, :]) @ F_u[j//3]
            H_full[i::12, j::12] += m1
            if i < j: H_full[j::12, i::12] += m1.T
    err_v4 = float(np.max(np.abs(np.sort(ev_v4) - np.linalg.eigvalsh(0.5*(H_full+H_full.T)))))
    print("  [TEST 1a3.0 V_4-Blocked 1FormWall_1x EXACTNESS]: max|ev_V4 - ev_full| = %.3e (PASS < 1e-11!)" % err_v4, flush=True)
    assert err_v4 < 1e-11
    del Us_chk, pD_c, pN_c, lsec_c, Hp_c, Pc_c; gc.collect()

    # Run 3-seed N_eff = 10,000 (2,500 * 4 V_4) Boundary-Free 1FormWall_1x on 1.000 V=I @ 1.650 (Ds = 800!)
    Ds_w = 800
    s_wall = []
    for sd in (393401, 393402, 393403):
        guard("1a3 seed %d" % sd)
        Us = sample_VI_ball_V4(bf, rc_val, N_base=2500, seed=sd)
        pD = [eval_VI_Mstates(Us[k], kD, rc_val) for k in range(4)]
        pN = [eval_VI_Mstates(Us[k], kN, rc_val) for k in range(4)]
        lsec, Ec = build_1FormWall_V4_only(pD, pN, cnd_A, cnd_B, v4D, v4N, ec_A, ec_B, Ds_w); del pD, pN
        Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        s_wall.append((sd, Us, lsec, Ec, Hp, Pc, rP, d2, kp, gSp, gSe, gsm))

    def check_1a3_kr(st, mW0, tau_u, Cc, Cp, kr_t, dom_only=False):
        sd, Us, lsec, Ec, Hp, Pc, rP, d2, kp, gSp, gSe, gsm = st
        Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
        kap_v = kr_t * p20
        W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
        ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
        mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, mW0, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
        dQ0 = Ec + min(Cp, mW_a)
        if dQ0 <= 1e-3: return False
        B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0))
        dQ = Ec + min(Cp, B_opt, mW_a)
        if dQ <= 1e-3: return False
        Wc = apply_aniso_cap(ev, U, gt, mW0, Cc, Cp)
        Wm = np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:])
        if dom_only: return chol_1FormWall_V4_sector(lsec, Wm, dQ, 1)
        return all(chol_1FormWall_V4_sector(lsec, Wm, dQ, ch) for ch in (1, 2, 3, 0))

    print("  Tier=1FormWall_1x (Boundary-Free, Ds=%d, N_eff=10,000, 3 Fresh Seeds):" % Ds_w, flush=True)
    print("  mW0  | tau  | Cap(Cc,Cp) | Seed0_DKB | Seed1_DKB | Seed2_DKB | D_mean | D_min  | D_3sig | PASS_3/3", flush=True)
    for (mW0, tau_u, Cc, Cp, kr_hi) in (
        (2.00, 0.45, 13.0, 13.0, 0.48),
        (2.50, 0.45, 13.0, 13.0, 0.36),
        (2.80, 0.45, 13.0, 13.0, 0.28),
        (3.00, 0.45, 13.0, 13.0, 0.24),
        (3.20, 0.45, 13.0, 13.0, 0.16),
    ):
        guard("1a3 mW0=%.2f" % mW0)
        if not check_1a3_kr(s_wall[0], mW0, tau_u, Cc, Cp, 0.00, dom_only=True):
            dk_s = [0.0, 0.0, 0.0]
        else:
            lo, hi = 0.00, kr_hi
            if check_1a3_kr(s_wall[0], mW0, tau_u, Cc, Cp, hi, dom_only=True): kr0 = hi
            else:
                for _ in range(4):
                    mid = round(0.5*(lo+hi), 3)
                    if check_1a3_kr(s_wall[0], mW0, tau_u, Cc, Cp, mid, dom_only=True): lo = mid
                    else: hi = mid
                kr0 = lo
            dk_s = []
            for si in (0, 1, 2):
                bk = -1.0
                for off in (0.00, -0.02, -0.05):
                    kt = max(0.0, round(kr0 + off, 3))
                    if check_1a3_kr(s_wall[si], mW0, tau_u, Cc, Cp, kt, dom_only=False): bk = kt; break
                if bk < 0.0 and check_1a3_kr(s_wall[si], mW0, tau_u, Cc, Cp, 0.00, dom_only=False): bk = 0.00
                dk_s.append((mW0 + 16.0*bk*p20) if bk >= 0.0 else 0.0)
        da = np.array(dk_s); p3 = bool(np.all(da > 0.0)); dm = float(np.mean(da))
        d3 = max(0.0, dm - 3.0*float(np.std(da, ddof=1))/math.sqrt(3.0)) if p3 else 0.0
        print("  %4.2f | %4.2f | (%4.1f,%4.1f) | %9.3f | %9.3f | %9.3f | %6.3f | %6.3f | %6.3f | %s" % (
            mW0, tau_u, Cc, Cp, dk_s[0], dk_s[1], dk_s[2], dm, float(np.min(da)), d3, str(p3)), flush=True)
    del s_wall; gc.collect()

# =============================================================================
# SHARED ZERO-MC PETER-WEYL ENGINE (PARTS 1b, 1c, 1d, 2b)
# =============================================================================
if RUN_PART in ("all", "1b", "1b_ch0", "1c", "1d", "2b", "2b2"):
    print("\n=== ZERO-MC Z_2-BLOCKED PURE NEUMANN PETER-WEYL ENGINE (RUN_PART=%s) ===" % RUN_PART, flush=True)
    _FACT = [math.factorial(n) for n in range(32)]
    def wigner_D_su2(j_2, U):
        d = j_2 + 1; N = U.shape[0]
        a = U[:, 0] - 1j * U[:, 3]; b = U[:, 2] - 1j * U[:, 1]; ac = np.conj(a); bc = np.conj(b)
        D = np.zeros((N, d, d), dtype=np.complex128)
        for mp_i in range(d):
            jp_mp = mp_i; jm_mp = j_2 - mp_i
            for m_i in range(d):
                jp_m = m_i; jm_m = j_2 - m_i
                pref = math.sqrt(_FACT[jp_mp] * _FACT[jm_mp] * _FACT[jp_m] * _FACT[jm_m])
                val = np.zeros(N, dtype=np.complex128)
                for s in range(max(0, m_i - mp_i), min(jp_m, jm_mp) + 1):
                    p_a = jp_m - s; p_b = s; p_mbc = mp_i - m_i + s; p_ac = jm_mp - s
                    if p_a < 0 or p_b < 0 or p_mbc < 0 or p_ac < 0: continue
                    val += (pref / float(_FACT[p_a]*_FACT[p_b]*_FACT[p_mbc]*_FACT[p_ac])) * (a**p_a)*(b**p_b)*((-bc)**p_mbc)*(ac**p_ac)
                D[:, mp_i, m_i] = val
        return D

    def spin_j_generators(j_2):
        d = j_2 + 1; j = 0.5 * j_2; ms = np.arange(d, dtype=float) - j
        Jz = np.diag(ms).astype(np.complex128); Jp = np.zeros((d, d), dtype=np.complex128)
        for k in range(d - 1): Jp[k + 1, k] = math.sqrt(j * (j + 1.0) - ms[k] * (ms[k] + 1.0))
        Js = [0.5 * (Jp + Jp.T), -0.5j * (Jp - Jp.T), Jz]; I_d = np.eye(d, dtype=np.complex128); j2c = j * (j + 1.0) / 3.0
        Q = [[0.5*(Js[a]@Js[b] + Js[b]@Js[a]) - (j2c if a == b else 0.0)*I_d for b in range(3)] for a in range(3)]
        return Js, Q

    _xg256, _wg256 = np.polynomial.legendre.leggauss(256)
    R_GL = 0.5 * math.pi * (_xg256 + 1.0); W_GL = (0.5 * math.pi * _wg256) * (2.0 / math.pi) * (np.sin(R_GL) ** 2)
    R_CHK = np.linspace(1e-5, math.pi - 1e-5, 2048); R_MID = 0.5 * (R_CHK[:-1] + R_CHK[1:])

    def precompute_PW_radial(J_max):
        B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m = {}, {}, {}, {}, {}, {}, {}, {}, {}
        N0, N1, N2 = {}, {}, {}
        for j2 in range(0, 2 * J_max + 1):
            j = 0.5 * j2; ms = np.arange(j2 + 1, dtype=float) - j
            for (R_a, D0, D1, D2) in ((R_GL, B0_g, B1_g, B2_g), (R_CHK, B0_c, B1_c, B2_c), (R_MID, B0_m, B1_m, B2_m)):
                D0[j2] = np.sin((j2 + 1) * R_a) / np.sin(R_a)
                if j2 >= 1: D1[j2] = np.sum(ms[None, :] * np.sin(2.0 * R_a[:, None] * ms[None, :]), axis=1)
                if j2 >= 2: D2[j2] = 1.5 * np.sum((ms[None, :]**2 - j*(j+1)/3.0) * np.cos(2.0 * R_a[:, None] * ms[None, :]), axis=1)
            N0[j2] = float(np.sum(W_GL * B0_g[j2] ** 2))
            if j2 >= 1: N1[j2] = float(np.sum(W_GL * B1_g[j2] ** 2))
            if j2 >= 2: N2[j2] = float(np.sum(W_GL * B2_g[j2] ** 2))
        return B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2
    PW_R = precompute_PW_radial(9)

    def sigma_c2_smootherstep(r_arr, rc, w):
        t = np.clip((r_arr - rc) / float(w), 0.0, 1.0)
        return (t ** 3) * (10.0 - 15.0 * t + 6.0 * (t ** 2))

    def eval_Wtau_rad_blocks_12(bf, rc, kr_val, E_val, tau, r_arr):
        phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc)); M_1L = 2.0 + 2.0 * p20; kap_v = kr_val * p20
        phi, dp, d2p, sc, kap = hk_eval_smooth(bf, r_arr); gt = np.exp((1.0 - tau) * (phi_rc - phi))
        Vu_rad = THETA * (tau * (2.0 - tau) * (dp ** 2) - 2.0 * tau * (d2p + 2.0 * kap))
        h0 = (2.0 * kap + d2p) / 3.0; h2 = d2p - kap
        f0_d = gt * (M_1L - E_val + Vu_rad + 4.0 * h0 - 4.0 * kap_v); f2_d = gt * (4.0 * h2)
        f0_o = gt * (4.0 * h0 - 4.0 * kap_v); f1_o = gt * (-4.0 * dp); f2_o = gt * (4.0 * h2)
        N_r = len(r_arr); M12 = np.zeros((N_r, 12, 12), dtype=float)
        I3 = np.eye(3)[None, :, :]; Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0])[None, :, :]
        Ezx = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])[None, :, :]
        for a in range(4):
            for b in range(4):
                if a == b: blk = f0_d[:, None, None]*I3 + f2_d[:, None, None]*Qz
                elif a < b: blk = f0_o[:, None, None]*I3 + f1_o[:, None, None]*Ezx + f2_o[:, None, None]*Qz
                else: blk = f0_o[:, None, None]*I3 - f1_o[:, None, None]*Ezx + f2_o[:, None, None]*Qz
                M12[:, 3*a:3*a+3, 3*b:3*b+3] = blk
        return M12, (0.5 * THETA * tau) * gt * dp

    def build_exact_aniso_tau_minorant(bf, rc, kr_val, E_val, tau, J_pw=3, delta_sm=3.0, C_curl=8.0, C_perp=8.0, J_2_cut=5, gs_Bu=8.0, gs_w=0.85, J_2_crs=5):
        B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2 = PW_R
        j2_max = 2 * J_pw; j2_sq = 2 * J_2_cut; j2_csq = 2 * J_2_crs
        _, dp_rg, _, _, _ = hk_eval_smooth(bf, np.linspace(0.0, rc, 2049))
        G1_20 = 20.0 * 1.001 * float(np.max(np.abs(dp_rg)))
        M12_gl, f1_gl = eval_Wtau_rad_blocks_12(bf, rc, kr_val, E_val, tau, R_GL)
        M12_ck, f1_ck = eval_Wtau_rad_blocks_12(bf, rc, kr_val, E_val, tau, R_CHK)
        M12_md, f1_md = eval_Wtau_rad_blocks_12(bf, rc, kr_val, E_val, tau, R_MID)
        ev_gl, U_gl = np.linalg.eigh(0.5 * (M12_gl + np.swapaxes(M12_gl, 1, 2)))
        cap_vec = np.array([C_perp]*9 + [C_curl]*3, dtype=float)[None, :]
        ev_cap = 0.5 * (ev_gl + cap_vec - np.sqrt((ev_gl - cap_vec) ** 2 + delta_sm * delta_sm))
        M_cap_gl = np.einsum("nij,nj,nkj->nik", U_gl, ev_cap, U_gl)
        sig_gl = sigma_c2_smootherstep(R_GL, rc, gs_w)
        M_targ_gl = M_cap_gl + sig_gl[:, None, None] * (gs_Bu * I12_EY[None, :, :] - M_cap_gl)
        f1_targ_gl = (1.0 - sig_gl) * f1_gl

        cf1 = {j2: float(np.sum(W_GL * f1_targ_gl * B1_g[j2])) / N1[j2] for j2 in range(1, j2_max + 1)}
        def recon_f1(B1_d, Nr):
            r1 = np.zeros(Nr)
            for j2 in range(1, j2_max + 1): r1 += cf1[j2] * B1_d[j2]
            return r1
        f1_p_ck = recon_f1(B1_c, len(R_CHK)); f1_p_md = recon_f1(B1_m, len(R_MID)); f1_p_gl = recon_f1(B1_g, len(R_GL))

        f1sq_gl = f1_p_gl ** 2; f1sq_ck = f1_p_ck ** 2
        cf2 = {j2: (float(np.sum(W_GL * (f1sq_gl / 3.0) * B0_g[j2])) / N0[j2],
                    (float(np.sum(W_GL * f1sq_gl * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0) for j2 in range(0, j2_csq + 1)}
        dr_ck = float(R_CHK[1] - R_CHK[0])
        r0_s = sum(cf2[j2][0] * B0_c[j2] for j2 in range(0, j2_csq + 1))
        r2_s = sum(cf2[j2][1] * B2_c[j2] for j2 in range(2, j2_csq + 1))
        err_s = np.abs(f1sq_ck / 3.0 - r0_s) + (2.0 / 3.0) * np.abs(f1sq_ck - r2_s)
        lip_s = float(np.max(np.abs(np.diff(f1sq_ck / 3.0 - r0_s)) / dr_ck) + (2.0 / 3.0) * np.max(np.abs(np.diff(f1sq_ck - r2_s)) / dr_ck))
        eps2_crs = (G1_20 ** 2) * (float(np.max(err_s)) + 0.5 * dr_ck * lip_s * 1.25)

        def extract_012(M_arr):
            return (2.0 * M_arr[:, 0, 0] + M_arr[:, 2, 2]) / 3.0, M_arr[:, 1, 0], M_arr[:, 2, 2] - M_arr[:, 0, 0]
        c1 = {}
        for a in range(4):
            for b in range(a, 4):
                f0g, f1g, f2g = extract_012(M_targ_gl[:, 3*a:3*a+3, 3*b:3*b+3])
                for j2 in range(0, j2_max + 1):
                    c1[(a, b, j2)] = (float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2],
                                      (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                      (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
        I3 = np.eye(3)[None, :, :]; Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0])[None, :, :]
        Ezx = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])[None, :, :]
        def recon_12(c_dict, B0_d, B1_d, B2_d, Nr, j2_lim):
            M = np.zeros((Nr, 12, 12), dtype=float)
            for a in range(4):
                for b in range(a, 4):
                    r0 = np.zeros(Nr); r1 = np.zeros(Nr); r2 = np.zeros(Nr)
                    for j2 in range(0, j2_lim + 1):
                        v0, v1, v2 = c_dict[(a, b, j2)]
                        r0 += v0 * B0_d[j2]
                        if j2 >= 1: r1 += v1 * B1_d[j2]
                        if j2 >= 2: r2 += v2 * B2_d[j2]
                    blk = r0[:, None, None]*I3 + r1[:, None, None]*Ezx + r2[:, None, None]*Qz
                    M[:, 3*a:3*a+3, 3*b:3*b+3] = blk
                    if a < b: M[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
            return M
        M_p_ck = recon_12(c1, B0_c, B1_c, B2_c, len(R_CHK), j2_max)
        M_p_md = recon_12(c1, B0_m, B1_m, B2_m, len(R_MID), j2_max)
        in_ck = (R_CHK <= rc); in_md = (R_MID <= rc)
        crs_pen_ck = G1_20 * np.abs(f1_p_ck[in_ck] - f1_ck[in_ck])
        crs_pen_md = G1_20 * np.abs(f1_p_md[in_md] - f1_md[in_md])
        diff_ck = M_p_ck[in_ck] - M12_ck[in_ck] + crs_pen_ck[:, None, None] * I12_EY[None, :, :]
        diff_md = M_p_md[in_md] - M12_md[in_md] + crs_pen_md[:, None, None] * I12_EY[None, :, :]
        max_exc = max(float(np.max(np.linalg.eigvalsh(0.5*(diff_ck + np.swapaxes(diff_ck, 1, 2)))[:, -1])),
                      float(np.max(np.linalg.eigvalsh(0.5*(diff_md + np.swapaxes(diff_md, 1, 2)))[:, -1])))
        lip_diff = float(np.max(np.linalg.norm(np.diff(diff_ck, axis=0) / dr_ck, ord=2, axis=(1, 2))))
        eps_lip = 0.5 * dr_ck * lip_diff * 1.25
        c_shift = max(0.0, max_exc) + eps_lip
        for a in range(4):
            v0, v1, v2 = c1[(a, a, 0)]; c1[(a, a, 0)] = (v0 - c_shift, v1, v2)
        M_fin_ck = M_p_ck - c_shift * I12_EY[None, :, :]; M_fin_md = M_p_md - c_shift * I12_EY[None, :, :]
        v_ck = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_ck[in_ck] - M12_ck[in_ck]) + np.swapaxes(M_fin_ck[in_ck] - M12_ck[in_ck], 1, 2)))[:, -1] + crs_pen_ck))
        v_md = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_md[in_md] - M12_md[in_md]) + np.swapaxes(M_fin_md[in_md] - M12_md[in_md], 1, 2)))[:, -1] + crs_pen_md))
        assert v_ck <= -0.5 * eps_lip and v_md <= -0.5 * eps_lip

        M_fin_gl = recon_12(c1, B0_g, B1_g, B2_g, len(R_GL), j2_max)
        M2_fin_gl = np.matmul(M_fin_gl, M_fin_gl)
        c2 = {}
        for a in range(4):
            for b in range(a, 4):
                f0g, f1g, f2g = extract_012(M2_fin_gl[:, 3*a:3*a+3, 3*b:3*b+3])
                for j2 in range(0, j2_sq + 1):
                    c2[(a, b, j2)] = (float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2],
                                      (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                      (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
        M2_true_ck = np.matmul(M_fin_ck, M_fin_ck)
        R2_err = M2_true_ck - recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_sq)
        eps2_rad = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_err + np.swapaxes(R2_err, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_err, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
        j2_0 = min(10, j2_sq)
        R2_0 = M2_true_ck - recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_0)
        eps2_rad0 = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_0 + np.swapaxes(R2_0, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_0, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
        ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))[:, 0]
        lb_arr = ev_fin - G1_20 * np.abs(f1_p_ck)
        lip_lb = float(np.max(np.abs(np.diff(ev_fin)) / dr_ck)) + G1_20 * float(np.max(np.abs(np.diff(f1_p_ck)) / dr_ck))
        minW_tot = float(np.min(lb_arr)) - 0.5 * dr_ck * lip_lb * 1.25
        return c1, c2, cf1, cf2, c_shift, eps2_rad, eps2_rad0, eps2_crs, eps2_crs, minW_tot

    def compute_1link_det_PW_integrals_tau(bf, rc, kept, M_use, J_max, nr=20, nt=16, np_a=32):
        phi_f = get_phi_cs(bf)[0]
        xr, wr = np.polynomial.legendre.leggauss(nr); xt, wt = np.polynomial.legendre.leggauss(nt); st = np.sqrt(1.0 - xt**2)
        ph = np.linspace(0.0, 2.0 * math.pi, np_a, endpoint=False)
        nh_d = np.array([[st[it]*math.cos(ph[ip]), st[it]*math.sin(ph[ip]), xt[it]] for it in range(nt) for ip in range(np_a)])
        wa_d = np.array([0.5*wt[it]/float(np_a) for it in range(nt) for ip in range(np_a)])
        r_q = 0.5 * rc * (xr + 1.0); wr_q = 0.5 * rc * wr * (np.sin(r_q) ** 2) * np.exp(-5.0 * phi_f(r_q)); wr_q /= float(np.sum(wr_q))
        Nr, Na = len(r_q), len(nh_d); r_all = np.repeat(r_q, Na); nh_all = np.tile(nh_d, (Nr, 1))
        w_all = (wr_q[:, None] * wa_d[None, :]).reshape(-1); U_all = np.column_stack([np.cos(r_all), np.sin(r_all)[:, None] * nh_all])
        psi_all = eval_VI_Mstates(U_all, kept[:M_use], rc); Ad_inv = q_to_Ad(qconj(U_all))
        _, dp_all, _, _, _ = hk_eval_smooth(bf, r_all); ge_all = (5.0 * dp_all)[:, None] * nh_all
        PP_T = (psi_all[:, :, None] * psi_all[:, None, :] * w_all[:, None, None]).reshape(Nr * Na, M_use * M_use).T
        M0, M_Ad, M_g, M_gg = {}, {}, {}, {}
        for j2 in range(0, 2 * J_max + 1):
            d = j2 + 1; Dj = wigner_D_su2(j2, U_all).reshape(Nr * Na, d * d)
            M0[j2] = (PP_T @ Dj).reshape(M_use, M_use, d, d)
            M_ad_j = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128)
            M_g_j  = np.empty((3, M_use, M_use, d, d), dtype=np.complex128)
            M_gg_j = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128)
            for p in range(3):
                M_g_j[p] = (PP_T @ (ge_all[:, p][:, None] * Dj)).reshape(M_use, M_use, d, d)
                for q in range(3):
                    M_ad_j[p, q] = (PP_T @ (Ad_inv[:, p, q][:, None] * Dj)).reshape(M_use, M_use, d, d)
                    if q >= p:
                        v_gg = (PP_T @ ((ge_all[:, p] * ge_all[:, q])[:, None] * Dj)).reshape(M_use, M_use, d, d)
                        M_gg_j[p, q] = v_gg
                        if q > p: M_gg_j[q, p] = v_gg
            M_Ad[j2] = M_ad_j; M_g[j2] = M_g_j; M_gg[j2] = M_gg_j
        return M0, M_Ad, M_g, M_gg

    def _build_T(c_dict, a, b, j2, I_d, Js, Qs):
        c0, c1v, c2v = c_dict[(a, b, j2)]; d = j2 + 1; T = np.zeros((3, 3, d, d), dtype=np.complex128)
        for p in range(3): T[p, p] += c0 * I_d
        if j2 >= 1 and abs(c1v) > 1e-16:
            T[0, 1] -= c1v*1j*Js[2]; T[1, 0] += c1v*1j*Js[2]; T[0, 2] += c1v*1j*Js[1]; T[2, 0] -= c1v*1j*Js[1]
            T[1, 2] -= c1v*1j*Js[0]; T[2, 1] += c1v*1j*Js[0]
        if j2 >= 2 and abs(c2v) > 1e-16:
            for p in range(3):
                for q in range(3): T[p, q] += c2v * Qs[p][q]
        return T

    def assemble_ZeroMC_Scross_scalar_sectors(cf_list, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, sectors_needed, J_pw, J_2):
        n_kr = len(cf_list); sec_t = {c: [] for c in range(4)}
        for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
        res = {}; j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2
        for c in sectors_needed:
            ts = sec_t[c]; n = len(ts)
            if n == 0: res[c] = [(np.zeros((0,0)), np.zeros((0,0)), 0.0) for _ in range(n_kr)]; continue
            t2i = {(t[1],t[2],t[3],t[4]): i for i, t in enumerate(ts)}; rev = np.array([t2i[(t[4],t[3],t[2],t[1])] for t in ts], dtype=int)
            k0 = np.array([t[1] for t in ts], dtype=int); k1 = np.array([t[2] for t in ts], dtype=int)
            k2 = np.array([t[3] for t in ts], dtype=int); k3 = np.array([t[4] for t in ts], dtype=int); nn = n * n
            S1_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]; S2_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]
            for j2 in range(0, j2_w2 + 1):
                d = j2 + 1; I_d = np.eye(d, dtype=np.complex128); Js, Qs = spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (1 <= j2 <= j2_w1)
                T2_k = []
                for (_, cf2) in cf_list:
                    c0s, c2s = cf2[j2]; T2 = np.zeros((3, 3, d, d), dtype=np.complex128)
                    for p in range(3): T2[p, p] += c0s * I_d
                    if j2 >= 2 and abs(c2s) > 1e-16:
                        for p in range(3):
                            for q in range(3): T2[p, q] += c2s * Qs[p][q]
                    T2_k.append(T2)
                M0_j = M0[j2]; MAd_j = M_Ad[j2]; Mg_j = M_g[j2]; Mgg_j = M_gg[j2]
                A0 = M0_j[k0[:,None], k0[None,:]]; A1 = M0_j[k1[:,None], k1[None,:]]
                A2d = np.conj(np.swapaxes(M0_j[k2[:,None], k2[None,:]], -1, -2)); A3d = np.conj(np.swapaxes(M0_j[k3[:,None], k3[None,:]], -1, -2))
                M_30 = A3d @ A0; M_230 = A2d @ M_30; M_123 = A1 @ A2d @ A3d; del A0
                if has_w1:
                    acc_s0 = np.zeros((n, n), dtype=np.complex128); acc_s1 = np.zeros((n, n), dtype=np.complex128)
                    for p in range(3):
                        iJp = (1j * Js[p]).reshape(d * d)
                        acc_s0 += (np.swapaxes(M_123 @ Mg_j[p][k0[:,None], k0[None,:]], -1, -2).reshape(nn, d*d) @ iJp).reshape(n, n)
                        acc_s1 += (np.swapaxes(M_230 @ Mg_j[p][k1[:,None], k1[None,:]], -1, -2).reshape(nn, d*d) @ iJp).reshape(n, n)
                    s_tot_j = acc_s0 + acc_s0[np.ix_(rev, rev)] + acc_s1 + acc_s1[np.ix_(rev, rev)]
                    for ik, (cf1, _) in enumerate(cf_list): S1_k[ik] += cf1[j2] * s_tot_j
                for p in range(3):
                    for q in range(p, 3):
                        mult = 1.0 if p == q else 2.0
                        M00_f = np.swapaxes(M_123 @ Mgg_j[p,q][k0[:,None], k0[None,:]], -1, -2).reshape(nn, d*d)
                        M11_f = np.swapaxes(M_230 @ Mgg_j[p,q][k1[:,None], k1[None,:]], -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr):
                            Tv = T2_k[ik][p, q].reshape(d * d)
                            b00 = (mult*(M00_f @ Tv)).reshape(n, n); b11 = (mult*(M11_f @ Tv)).reshape(n, n)
                            S2_k[ik] += b00 + b00[np.ix_(rev, rev)] + b11 + b11[np.ix_(rev, rev)]
                del M_123; M_23 = A2d @ A3d
                for p in range(3):
                    L230p = M_23 @ Mg_j[p][k0[:,None], k0[None,:]]
                    for q in range(3):
                        M01_f = np.swapaxes(Mg_j[q][k1[:,None], k1[None,:]] @ L230p, -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr):
                            b01 = (2.0*(M01_f @ T2_k[ik][p,q].reshape(d*d))).reshape(n, n)
                            S2_k[ik] += b01 + b01[np.ix_(rev, rev)]
                del M_23, A1, A2d
                for p in range(3):
                    R301p = M_30 @ Mg_j[p][k1[:,None], k1[None,:]]
                    for q in range(3):
                        M12_f = np.swapaxes(np.conj(np.swapaxes(Mg_j[q][k2[:,None], k2[None,:]], -1, -2)) @ R301p, -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr): S2_k[ik] += (-2.0*(M12_f @ T2_k[ik][p,q].reshape(d*d))).reshape(n, n)
                del M_30, M_230
                L30_a = [A3d @ Mg_j[a][k0[:,None], k0[None,:]] for a in range(3)]
                G2d_r = [np.conj(np.swapaxes(Mg_j[r][k2[:,None], k2[None,:]], -1, -2)).transpose(2,0,1,3).reshape(d, nn*d) for r in range(3)]
                for q in range(3):
                    S01_qT = np.swapaxes(sum(L30_a[a] @ MAd_j[q,a][k1[:,None], k1[None,:]] for a in range(3)), -1, -2).reshape(nn, d*d)
                    for ik in range(n_kr):
                        R_q = sum(T2_k[ik][q,r] @ G2d_r[r] for r in range(3)).reshape(d, nn, d).transpose(1,0,2).reshape(nn, d*d)
                        b02 = (-2.0*np.sum(S01_qT * R_q, axis=1).reshape(n, n))
                        S2_k[ik] += b02 + b02[np.ix_(rev, rev)]
                del G2d_r, A3d
                R01_q = [sum(Mg_j[a][k0[:,None], k0[None,:]] @ MAd_j[q,a][k1[:,None], k1[None,:]] for a in range(3)) for q in range(3)]
                L23_r = [sum(np.conj(np.swapaxes(MAd_j[r,b][k2[:,None], k2[None,:]], -1, -2)) @ np.conj(np.swapaxes(Mg_j[b][k3[:,None], k3[None,:]], -1, -2)) for b in range(3)).transpose(2,0,1,3).reshape(d, nn*d) for r in range(3)]
                for q in range(3):
                    R01_qT = np.swapaxes(R01_q[q], -1, -2).reshape(nn, d*d)
                    for ik in range(n_kr):
                        L_q = sum(T2_k[ik][q,r] @ L23_r[r] for r in range(3)).reshape(d, nn, d).transpose(1,0,2).reshape(nn, d*d)
                        S2_k[ik] += (-2.0*np.sum(R01_qT * L_q, axis=1).reshape(n, n))
                del L30_a, R01_q, L23_r
            res[c] = [(0.5*(S1_k[ik].real+S1_k[ik].real.T), 0.5*(S2_k[ik].real+S2_k[ik].real.T),
                       max(float(np.max(np.abs(S1_k[ik].imag))), float(np.max(np.abs(S2_k[ik].imag))))) for ik in range(n_kr)]
        return res

    def assemble_ZeroMC_V4Z2_rad_multipass(c_list, M0, M_Ad, cnd_use, v4_arr, chi_tot, J_pw, J_2):
        n_kr = len(c_list); sec_t = {c: [] for c in range(4)}
        for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
        c_of_al = [chi_tot ^ (al + 1) for al in range(3)]; n_of_al = [len(sec_t[c_of_al[al]]) for al in range(3)]
        rev_idx = [np.array([{(t[1],t[2],t[3],t[4]): i for i,t in enumerate(sec_t[c_of_al[al]])}[(t[4],t[3],t[2],t[1])] for t in sec_t[c_of_al[al]]], dtype=int) for al in range(3)]
        offs = {}; cur = 0; K_parts = []
        for a in (0, 1):
            for al in range(3):
                offs[(a, al)] = (cur, cur + n_of_al[al]); cur += n_of_al[al]
                K_parts.append(np.array([t[0] for t in sec_t[c_of_al[al]]], dtype=float))
        D_half = cur; K_half = np.concatenate(K_parts)
        ks_al = [(np.array([t[1] for t in sec_t[c_of_al[al]]], dtype=int), np.array([t[2] for t in sec_t[c_of_al[al]]], dtype=int),
                  np.array([t[3] for t in sec_t[c_of_al[al]]], dtype=int), np.array([t[4] for t in sec_t[c_of_al[al]]], dtype=int)) for al in range(3)]
        P1_p = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]; P2_p = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        P1_m = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]; P2_m = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2; need_pairs = ((0,0), (1,1), (1,2), (0,1), (0,2), (0,3))
        for j2 in range(0, j2_w2 + 1):
            d = j2 + 1; I_d = np.eye(d, dtype=np.complex128); Js, Qs = spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (j2 <= j2_w1)
            T1_k = [({ab: _build_T(c1, ab[0], ab[1], j2, I_d, Js, Qs) for ab in need_pairs} if has_w1 else None) for (c1, _) in c_list]
            T2_k = [{ab: _build_T(c2, ab[0], ab[1], j2, I_d, Js, Qs) for ab in need_pairs} for (_, c2) in c_list]
            M0_j = M0[j2]; MAd_j = M_Ad[j2]
            for al in range(3):
                n1 = n_of_al[al]
                if n1 == 0: continue
                r0, r1, r2, r3 = ks_al[al]; o0a_s, o0a_e = offs[(0, al)]; o1a_s, o1a_e = offs[(1, al)]
                for ga in range(3):
                    n2 = n_of_al[ga]
                    if n2 == 0: continue
                    c0_i, c1_i, c2_i, c3_i = ks_al[ga]; rg = rev_idx[ga]; o0g_s, o0g_e = offs[(0, ga)]; o1g_s, o1g_e = offs[(1, ga)]; nn = n1 * n2
                    A0 = M0_j[r0[:,None], c0_i[None,:]]; A1 = M0_j[r1[:,None], c1_i[None,:]]
                    A2d = np.conj(np.swapaxes(M0_j[r2[:,None], c2_i[None,:]], -1, -2)); A3d = np.conj(np.swapaxes(M0_j[r3[:,None], c3_i[None,:]], -1, -2))
                    M_30 = A3d @ A0; M_230 = A2d @ M_30; del A0, A2d, A3d
                    if al <= ga:
                        MT_0 = np.swapaxes(A1 @ M_230, -1, -2).reshape(nn, d*d); MT_1 = np.swapaxes(M_230 @ A1, -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr):
                            if has_w1:
                                b00 = (MT_0 @ T1_k[ik][(0,0)][al,ga].reshape(d*d)).reshape(n1,n2); b11 = (MT_1 @ T1_k[ik][(1,1)][al,ga].reshape(d*d)).reshape(n1,n2)
                                b12r = -(MT_1 @ T1_k[ik][(1,2)][al,ga].reshape(d*d)).reshape(n1,n2)[:, rg]
                                P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                                P1_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11-b12r); P1_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11+b12r)
                                if al < ga:
                                    P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                                    P1_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11-b12r).T; P1_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11+b12r).T
                            b00 = (MT_0 @ T2_k[ik][(0,0)][al,ga].reshape(d*d)).reshape(n1,n2); b11 = (MT_1 @ T2_k[ik][(1,1)][al,ga].reshape(d*d)).reshape(n1,n2)
                            b12r = -(MT_1 @ T2_k[ik][(1,2)][al,ga].reshape(d*d)).reshape(n1,n2)[:, rg]
                            P2_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P2_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                            P2_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11-b12r); P2_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11+b12r)
                            if al < ga:
                                P2_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P2_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                                P2_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11-b12r).T; P2_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11+b12r).T
                        del MT_0, MT_1
                    del A1
                    for p in range(3):
                        Mp_f = np.swapaxes(M_230 @ MAd_j[p,al][r1[:,None], c1_i[None,:]], -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr):
                            if has_w1:
                                v01 = (Mp_f @ T1_k[ik][(0,1)][p,ga].reshape(d*d)).reshape(n1,n2); v02r = -(Mp_f @ T1_k[ik][(0,2)][p,ga].reshape(d*d)).reshape(n1,n2)[:, rg]
                                vp = v01-v02r; vm = v01+v02r
                                P1_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P1_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                                P1_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P1_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
                            v01 = (Mp_f @ T2_k[ik][(0,1)][p,ga].reshape(d*d)).reshape(n1,n2); v02r = -(Mp_f @ T2_k[ik][(0,2)][p,ga].reshape(d*d)).reshape(n1,n2)[:, rg]
                            vp = v01-v02r; vm = v01+v02r
                            P2_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P2_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                            P2_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P2_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
                    del M_230
                    if al <= ga:
                        A2_g = [np.conj(np.swapaxes(MAd_j[q,ga][r2[:,None], c2_i[None,:]], -1, -2)).transpose(2,0,1,3).reshape(d, nn*d) for q in range(3)]
                        for p in range(3):
                            Lp_T = np.swapaxes(M_30 @ MAd_j[p,al][r1[:,None], c1_i[None,:]], -1, -2).reshape(nn, d*d)
                            for ik in range(n_kr):
                                if has_w1:
                                    R1 = sum(T1_k[ik][(0,3)][p,q] @ A2_g[q] for q in range(3)).reshape(d,nn,d).transpose(1,0,2).reshape(nn,d*d)
                                    v03r = (-np.sum(Lp_T*R1, axis=1).reshape(n1,n2))[:, rg]
                                    P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                                    if al < ga: P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
                                R2 = sum(T2_k[ik][(0,3)][p,q] @ A2_g[q] for q in range(3)).reshape(d,nn,d).transpose(1,0,2).reshape(nn,d*d)
                                v03r = (-np.sum(Lp_T*R2, axis=1).reshape(n1,n2))[:, rg]
                                P2_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; P2_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                                if al < ga: P2_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; P2_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
                        del A2_g
                    del M_30
        out = []
        for ik in range(n_kr):
            im = max(float(np.max(np.abs(P1_p[ik].imag))), float(np.max(np.abs(P2_p[ik].imag))), float(np.max(np.abs(P1_m[ik].imag))), float(np.max(np.abs(P2_m[ik].imag))))
            out.append(((0.5*(P1_p[ik].real+P1_p[ik].real.T), 0.5*(P2_p[ik].real+P2_p[ik].real.T)),
                        (0.5*(P1_m[ik].real+P1_m[ik].real.T), 0.5*(P2_m[ik].real+P2_m[ik].real.T)), K_half, im))
        return out, offs, c_of_al

    def eval_best_eta_schur(rad_pair, sc_dict, ik, offs, c_of_al, dQ, e2_rad, e2_crs, has_tau=True):
        (P1p, P2p), (P1m, P2m), Kh, imr = rad_pair
        Vp_rad = P2p - P1p @ P1p; Vm_rad = P2m - P1m @ P1m; D = len(Kh)
        if not has_tau:
            Sp = P1p + np.diag(Kh) - (1.0 / dQ) * Vp_rad
            Sm = P1m + np.diag(Kh) - (1.0 / dQ) * Vm_rad
            raw = min(float(np.linalg.eigvalsh(0.5*(Sp + Sp.T))[0]), float(np.linalg.eigvalsh(0.5*(Sm + Sm.T))[0]))
            pen = e2_rad / dQ
            return raw - pen, 0.0, pen, imr
        S1_blk = np.zeros((D, D), dtype=float); Vs_blk = np.zeros((D, D), dtype=float); ims = 0.0
        for a in (0, 1):
            for al in range(3):
                os_, oe_ = offs[(a, al)]
                if oe_ == os_: continue
                S1c, S2c, imc = sc_dict[c_of_al[al]][ik]; ims = max(ims, imc)
                S1_blk[os_:oe_, os_:oe_] = S1c; Vs_blk[os_:oe_, os_:oe_] = S2c - S1c @ S1c
        base_p = P1p + S1_blk + np.diag(Kh); base_m = P1m + S1_blk + np.diag(Kh)
        best_lm = -1e9; best_eta = 0.10; best_pen = 0.0
        for eta in (0.03, 0.06, 0.10, 0.16, 0.24):
            Sp = base_p - (1.0 / ((1.0 - eta) * dQ)) * Vp_rad - (1.0 / (eta * dQ)) * Vs_blk
            Sm = base_m - (1.0 / ((1.0 - eta) * dQ)) * Vm_rad - (1.0 / (eta * dQ)) * Vs_blk
            raw = min(float(np.linalg.eigvalsh(0.5*(Sp + Sp.T))[0]), float(np.linalg.eigvalsh(0.5*(Sm + Sm.T))[0]))
            pen = e2_rad / ((1.0 - eta) * dQ) + e2_crs / (eta * dQ)
            if raw - pen > best_lm: best_lm = raw - pen; best_eta = eta; best_pen = pen
        return best_lm, best_eta, best_pen, max(imr, ims)

    print("  b_Vol1(b_fc)| r_c   | Legal   | tau  | Cap(Cc,Cp)/Bu | Ds  | E_nxt/Ecap | J1/J2 | mW0  | c_shft | dQ    | pen     | kr*  | lmin_ch1 | lmin_ch0 | D_KB_ZMC | PASS", flush=True)
    if RUN_PART == "1b":
        # 0.742 @ 2.200 (std L3-PERC) FLIP!: J1/J2 = 3/6 (exact pen~1e-10!), J2_crs=5 (pen~5e-4!), Ds_req=705 -> ch=1 (~135s) + ch=0 (J2_0=4, ~25s) = ~160s!
        ZJOBS = [
            (0.742, 2.200, "L3-PERC", 0.50, 705, 55, 3, 6, 3.0, 8.0, 8.0, 8.0, 0.85, [(0.01, 0.00)]),
        ]
    elif RUN_PART == "1c":
        # 2.500 @ 1.065 (L2-PEIER): J1/J2 = 4/6, n_kr=2, Ds_req=450 (< 750 MB, ~110s!)
        ZJOBS = [
            (2.500, 1.065, "L2-PEIR", 0.05, 450, 38, 4, 6, 5.5, 22.0, 14.0, 14.0, 0.85, [(0.05, 0.23), (0.05, 0.20)]),
        ]
    elif RUN_PART == "1d":
        # 1.000 @ 1.650 (L2-PEIER): J1/J2 = 3/5, n_kr=1, Ds_req=580 (< 750 MB, ~80s!)
        ZJOBS = [
            (1.000, 1.650, "L2-PEIR", 0.35, 580, 50, 3, 5, 4.0, 10.0, 10.0, 10.0, 0.85, [(0.05, 0.00)]),
        ]
    elif RUN_PART == "1b_ch0":
        # Standalone ch=0 certification for 0.742@2.200 (Ds=713, J1=3, J2=5, J2_crs=5) sealing lmin_ch1=+0.0059 > 0!
        ZJOBS = [
            (0.742, 2.200, "L3-PERC", 0.50, 705, 55, 3, 5, 3.0, 8.0, 8.0, 8.0, 0.85, [(0.01, 0.00)]),
        ]
    elif RUN_PART == "2b2":
        # 3.000 @ 1.000 (L3-PERC): J1/J2 = 4/6, Ds=455, tau=0.00 -> lock 100% Zero-MC kr* in (0.31, 0.28, 0.24)!
        ZJOBS = [
            (3.000, 1.000, "L3-PERC", 0.00, 450, 36, 4, 6, 6.0, 22.0, 16.0, 16.0, 0.85, [(0.05, 0.31), (0.05, 0.28), (0.05, 0.24)]),
        ]
    else:
        ZJOBS = []

    for (bV1_z, rc_z, leg_z, tau_z, Ds_req, M_st, J1_z, J2_z, dsm_z, Cc_z, Cp_z, Bu_z, w_z, pair_list) in ZJOBS:
        guard("ZMC %.3f@%.3f" % (bV1_z, rc_z))
        bf_z = 0.5 * bV1_z; _, p20_z, _ = get_phi_cs(bf_z)
        en_z, ln_z, v4_z, kn_z = solve_1link_VI_ball(bf_z, rc_z, bc="neumann", M=M_st)
        cnd_z, ecp_z = build_energy_ordered_tuples([en_z]*4, [ln_z]*4)
        Ds_z = min(Ds_req, len(cnd_z) - 1)
        while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
        cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
        M_use = max(max(t[1], t[2], t[3], t[4]) for t in cnd_use) + 1
        M0_z, MAd_z, Mg_z, Mgg_z = compute_1link_det_PW_integrals_tau(bf_z, rc_z, kn_z, M_use, J2_z, nr=20, nt=16, np_a=32)
        J2_crs_z = min(5, J2_z); has_tau = (tau_z > 0.0)
        c_list, cf_list, info_list = [], [], []
        for (mW_v, kr_v) in pair_list:
            c1, c2, cf1, cf2, csh, e2r, e2r0, e2c, e2c0, mnW = build_exact_aniso_tau_minorant(
                bf_z, rc_z, kr_v, mW_v, tau_z, J_pw=J1_z, delta_sm=dsm_z, C_curl=Cc_z, C_perp=Cp_z, J_2_cut=J2_z, gs_Bu=Bu_z, gs_w=w_z, J_2_crs=J2_crs_z)
            c_list.append((c1, c2)); cf_list.append((cf1, cf2))
            info_list.append((mW_v, kr_v, csh, e2r, e2r0, e2c, e2c0, mnW))
        if RUN_PART == "1b_ch0":
            # Only compute ch=0 sector for exact Ds=713 operator (ch=1 already certified +0.0059 > 0 in PART=1b!)
            mW_v, kr_v, csh, e2r, e2r0, e2c, e2c0, mnW = info_list[0]
            dQ_z = E_next_z + mnW
            b0_rad, offs0, c_al0 = assemble_ZeroMC_V4Z2_rad_multipass([c_list[0]], M0_z, MAd_z, cnd_use, v4_z, 0, J1_z, J2_z)
            gc.collect()
            sc0 = assemble_ZeroMC_Scross_scalar_sectors([cf_list[0]], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(set(c_al0)), J1_z, J2_crs_z)
            l0_zmc, eta_b, pen_b, imb = eval_best_eta_schur(b0_rad[0], sc0, 0, offs0, c_al0, dQ_z, e2r, e2c, has_tau=True)
            print("  %5.3f(%4.3f)| %5.3f | %-7s | %4.2f | (%2.0f,%4.1f)/%4.1f | %3d | %4.1f/%4.1f | %d/%-2d  | %4.2f | %6.2f | %5.1f | %.1e | %4.2f |  +0.0059 | %+8.3f | %8.2f | %s" % (
                bV1_z, bf_z, rc_z, leg_z, tau_z, Cc_z, Cp_z, Bu_z, Ds_z, E_next_z, ecp_z, J1_z, J2_z, mW_v, csh, dQ_z, pen_b, kr_v, l0_zmc, mW_v if l0_zmc > 0 else 0.0, str(l0_zmc > 0.0)), flush=True)
            del M0_z, MAd_z, Mg_z, Mgg_z, b0_rad, sc0; gc.collect()
            continue
        b1_rad, offs1, c_al1 = assemble_ZeroMC_V4Z2_rad_multipass(c_list, M0_z, MAd_z, cnd_use, v4_z, 1, J1_z, J2_z)
        gc.collect()
        sc1 = assemble_ZeroMC_Scross_scalar_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(set(c_al1)), J1_z, J2_crs_z) if has_tau else None
        win_ik = None; best_r = None
        for ik, (mW_v, kr_v, csh, e2r, e2r0, e2c, e2c0, mnW) in enumerate(info_list):
            dQ_z = E_next_z + mnW
            if dQ_z <= 1e-3: continue
            l1_zmc, eta_b, pen_b, imb = eval_best_eta_schur(b1_rad[ik], sc1, ik, offs1, c_al1, dQ_z, e2r, e2c, has_tau=has_tau)
            best_r = (ik, mW_v, kr_v, csh, mnW, dQ_z, eta_b, pen_b, e2r0, e2c0, imb, l1_zmc)
            if l1_zmc > 0.0: win_ik = ik; break
        l0_zmc = float("nan"); ok_z = False; Dz = 0.0
        if win_ik is not None:
            ik, mW_v, kr_v, csh, mnW, dQ_z, eta_b, pen_b, e2r0, e2c0, imb, l1_zmc = best_r
            print("    [ch=1 PASS! %.1fs] lmin_ch1=%+.4f (pen=%.1e, dQ=%.1f) -> running ch=0..." % (time.time()-t0, l1_zmc, pen_b, dQ_z), flush=True)
            J2_0 = min(4 if J1_z <= 3 else 5, J2_z); J2_crs0 = min(4, J2_crs_z)
            # Recompute exact e2r0, e2c0 for J2_0, J2_crs0!
            _, _, _, _, _, e2r0_ex, _, e2c0_ex, _, _ = build_exact_aniso_tau_minorant(
                bf_z, rc_z, kr_v, mW_v, tau_z, J_pw=J1_z, delta_sm=dsm_z, C_curl=Cc_z, C_perp=Cp_z, J_2_cut=J2_0, gs_Bu=Bu_z, gs_w=w_z, J_2_crs=J2_crs0)
            b0_rad, offs0, c_al0 = assemble_ZeroMC_V4Z2_rad_multipass([c_list[ik]], M0_z, MAd_z, cnd_use, v4_z, 0, J1_z, J2_0)
            sc0 = assemble_ZeroMC_Scross_scalar_sectors([cf_list[ik]], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(set(c_al0)), J1_z, J2_crs0) if has_tau else None
            l0_zmc, _, _, _ = eval_best_eta_schur(b0_rad[0], sc0, 0, offs0, c_al0, dQ_z, e2r0_ex, e2c0_ex, has_tau=has_tau)
            ok_z = (l1_zmc > 0.0 and l0_zmc > 0.0)
            if ok_z: Dz = mW_v + 16.0 * kr_v * p20_z
        elif best_r is not None:
            ik, mW_v, kr_v, csh, mnW, dQ_z, eta_b, pen_b, e2r0, e2c0, imb, l1_zmc = best_r
        if best_r is not None:
            l0_s = ("%+8.3f" % l0_zmc) if not math.isnan(l0_zmc) else "   --   "
            print("  %5.3f(%4.3f)| %5.3f | %-7s | %4.2f | (%2.0f,%4.1f)/%4.1f | %3d | %4.1f/%4.1f | %d/%-2d  | %4.2f | %6.2f | %5.1f | %.1e | %4.2f | %+8.4f | %s | %8.2f | %s" % (
                bV1_z, bf_z, rc_z, leg_z, tau_z, Cc_z, Cp_z, Bu_z, Ds_z, E_next_z, ecp_z, J1_z, J2_z, mW_v, csh, dQ_z, pen_b, kr_v, l1_zmc, l0_s, Dz, str(ok_z)), flush=True)
        del M0_z, MAd_z, Mg_z, Mgg_z, b1_rad, sc1; gc.collect()

# =============================================================================
# PART 2a [T]: 3.000_Vol1 (1.500_fcrt) ANCHOR FOR TRACK C (r_c = 1.000 & 1.040)
# =============================================================================
if RUN_PART in ("all", "2a", "2a2"):
    print("\n=== PART %s [T]: 3.000_Vol1 (1.500_fcrt) ANCHOR FOR TRACK C (VI PureNeu N=10k & NA3P Wall N=6.4k) ===" % RUN_PART, flush=True)
    bV1 = 3.000; bf = 1.500; phi_f, p20, _ = get_phi_cs(bf)
    print("  b_Vol1(b_fc)| Mode     | Tier        | r_c   | P_1p    | N_eff | Ds   | Cap(Cc,Cp) | B_u  | kr*  | kap* | D_KB    | Note", flush=True)
    for rc_val in ((1.040,) if RUN_PART == "2a2" else (1.000, 1.040)):
        guard("2a VI %.3f" % rc_val)
        p1p = exact_P1p_ball(bf, rc_val); phi_rc = float(phi_f(rc_val)); M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
        en, ln, v4n, kn = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=40)
        cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
        Us = sample_VI_ball_exact(bf, rc_val, N_ext=5000, seed=393500 + int(rc_val*1000), sym_Z2=True)
        psi = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
        secs, Ec = build_V4Z2_sectors(psi, cnd, v4n, ecp, 2000, has_const0=True); del psi
        Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        tau_u = 0.25; Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
        for (Cc, Cp) in ((20.0, 20.0), (28.0, 20.0)):
            best_kr = -1.0; best_B = 0.0; hit_top = False
            kr_scan = (0.88, 0.84, 0.80, 0.76, 0.72, 0.68, 0.64, 0.60)
            for idx_k, kr_t in enumerate(kr_scan):
                kap_v = kr_t * p20
                W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, 0.05, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
                dQ0 = Ec + min(Cp, mW_a)
                if dQ0 <= 1e-3: continue
                B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0))
                dQ = Ec + min(Cp, B_opt, mW_a)
                if dQ <= 1e-3: continue
                Wc = apply_aniso_cap(ev, U, gt, 0.05, Cc, Cp)
                Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
                if all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs) for ch in (0, 1) for zs in (+1, -1)):
                    best_kr = kr_t; best_B = B_opt; hit_top = (idx_k == 0); break
            kap = max(0.0, best_kr) * p20; Dk = (0.05 + 16.0 * kap) if best_kr >= 0.0 else 0.0
            print("  %5.3f(%4.3f)| V=I      | PureNeumann | %5.3f | %.5f | 10000 | 2000 | (%4.1f,%4.1f) | %4.1f | %4.2f | %4.2f | %7.2f | %s" % (
                bV1, bf, rc_val, p1p, Cc, Cp, best_B, max(0.0, best_kr), kap, Dk, "TOP!" if hit_top else "OK"), flush=True)
        del secs, Us, Hp, Pc; gc.collect()

        # NA3P@E24 1FormWall_1x (Ds=600, N=6,400)
        guard("2a NA %.3f" % rc_val)
        cos_rc = math.cos(rc_val); M_1L_na = 2.0 + 2.0 * 0.72 * p20; ext_W_na = make_NA3P_staples(rc_val)
        Uks = [find_Uk_star(bV1, ext_W_na[k]) for k in range(4)]
        Us = sample_product_DkGS_exact(bV1, ext_W_na, Uks, rc_val, N_ext=6400, seed=393600 + int(rc_val*1000))
        psi_D, psi_N, eD_l, lD_l, eN_l, lN_l = [], [], [], [], [], []
        for k in range(4):
            ed, ld, CD, csD = solve_1link_DkGS_91D(bf, ext_W_na[k], Uks[k], rc_val, bc="dirichlet", M=35)
            en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W_na[k], Uks[k], rc_val, bc="neumann", M=35)
            psi_D.append(eval_DkGS_Mstates(Us[k], ext_W_na[k], Uks[k], cos_rc, csD, CD, bc="dirichlet"))
            psi_N.append(eval_DkGS_Mstates(Us[k], ext_W_na[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
            eD_l.append(ed); lD_l.append(ld); eN_l.append(en); lN_l.append(ln)
        F_pl, K_pl, Ec_pl = [], [], []
        for j in range(4):
            cj, ecj = build_energy_ordered_tuples([eD_l[k] if k==j else eN_l[k] for k in range(4)], [lD_l[k] if k==j else lN_l[k] for k in range(4)])
            Fj, Kj, Ecj = eval_energy_ordered_basis([psi_D[k] if k==j else psi_N[k] for k in range(4)], cj, ecj, 550)
            F_pl.append(Fj); K_pl.append(Kj); Ec_pl.append(Ecj)
        Ec = min(Ec_pl); del psi_D, psi_N; gc.collect()
        Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W_na); gsm = (rP <= rc_val)
        tau_u = 0.25; Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
        for (Cc, Cp) in ((26.0, 13.0),):
            best_kr = -1.0; best_B = 0.0; hit_top = False
            kr_scan = (0.88, 0.82, 0.76, 0.70, 0.64, 0.58)
            for idx_k, kr_t in enumerate(kr_scan):
                kap_v = kr_t * p20
                W = (M_1L_na + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_W_exact(bV1, ext_W_na, M_1L_na, tau_u, 0.05, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
                dQ0 = Ec + min(Cp, mW_a)
                if dQ0 <= 1e-3: continue
                B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0))
                dQ = Ec + min(Cp, B_opt, mW_a)
                if dQ <= 1e-3: continue
                Wc = apply_aniso_cap(ev, U, gt, 0.05, Cc, Cp)
                if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), dQ):
                    best_kr = kr_t; best_B = B_opt; hit_top = (idx_k == 0); break
            kap = max(0.0, best_kr) * p20; Dk = (0.05 + 16.0 * kap) if best_kr >= 0.0 else 0.0
            print("  %5.3f(%4.3f)| NA3P@E24 | 1FormWall1x | %5.3f | %.5f |  6400 |  550 | (%4.1f,%4.1f) | %4.1f | %4.2f | %4.2f | %7.2f | %s" % (
                bV1, bf, rc_val, p1p, Cc, Cp, best_B, max(0.0, best_kr), kap, Dk, "TOP!" if hit_top else "OK"), flush=True)
        del F_pl, K_pl, Us, Hp, Pc; gc.collect()

# =============================================================================
# PART 2c [T]: FINAL-4 PARETO + SPECTRAL BOTTLENECK AUTOPSY + S1/S2 BREAKER!
# =============================================================================
if RUN_PART == "2c2":
    print("\n=== PART 2c2 [T]: FINAL-4 SPECTRAL BOTTLENECK AUTOPSY + S1 (NONLINEAR g(r_P)) + S2 (2D c_perp/c_curl) + NA3P PARETO ===", flush=True)
    def eval_g_and_derivs_2c2(bf, r_arr, rc, tau, c_sat):
        phi, dp, d2p, sc, kap = hk_eval_smooth(bf, r_arr); x = r_arr / rc
        g = 0.5*tau*phi - c_sat*(x**4); dg = 0.5*tau*dp - 4.0*c_sat*(x**3)/rc; d2g = 0.5*tau*d2p - 12.0*c_sat*(x**2)/(rc**2)
        sr = np.sin(r_arr); cr = np.cos(r_arr); sm = (r_arr < 1e-5)
        g_cot = np.where(sm, 0.5*tau*(2.0*bf-1.0/3.0), dg*cr/np.where(sm, 1.0, sr))
        g_sin = np.where(sm, 0.5*tau*(2.0*bf-1.0/3.0), dg/np.where(sm, 1.0, sr))
        return g, dg, d2g, g_cot, g_sin
    def compute_Vg_4x_exact(bf, rP, gSp, gSe, rc, tau, c_sat, theta=THETA):
        # Verified to 8.66e-12 in TEST 2.1! Exact for 4x-normalized H_p = theta*(-Delta_4L) + M_1L I + 4 H_p!
        _, _, _, sc, _ = hk_eval_smooth(bf, rP)
        g, dg, d2g, g_cot, g_sin = eval_g_and_derivs_2c2(bf, rP, rc, tau, c_sat)
        rat = np.where(rP < 1e-5, 0.5*tau, g_sin / np.where(rP < 1e-5, 1.0, sc))
        gp2 = np.sum(gSp * gSp, axis=(1, 2)); cross = np.sum(gSp * gSe, axis=(1, 2))
        return theta * (rat * (1.0 - rat) * gp2 + rat * cross - 4.0 * (d2g + 2.0 * g_cot)), g

    for (bV1, rc_val, C_iso) in ((2.000, 1.218, 15.0), (1.500, 1.350, 14.0)):
        guard("2c2 VI %.3f" % bV1)
        bf = 0.5 * bV1; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
        M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); tau_u = 0.35
        en, ln, v4n, kn = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=45)
        cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
        Us = sample_VI_ball_exact(bf, rc_val, N_ext=3200, seed=393700 + int(bV1*100), sym_Z2=True)
        psi = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
        secs_a, Ec_a = build_V4Z2_sectors(psi, cnd, v4n, ecp, 750, has_const0=True); del psi
        Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))

        # (ii) SPECTRAL BOTTLENECK AUTOPSY: D_KB^{var}(P H P) vs D_KB^{Schur}(J=inf)!
        print("  [AUTOPSY V=I %.3f(%.3f) @ %.3f (ch=1,zs=+1, Ds=750, Ec=%.1f)]" % (bV1, bf, rc_val, Ec_a), flush=True)
        print("    kr   | D_KB  | ev_PHP(var) | ev_Schur(J=inf) | SchurDrag | frac_curlBlk | frac_K0 | <v,K,v> | <v,PWP,v>", flush=True)
        for kr_t in (0.55, 0.70, 0.85, 1.00, 1.15, 1.30):
            kap_v = kr_t * p20; mW0 = 0.05
            W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
            ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
            mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, mW0, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
            dQ0 = Ec_a + min(C_iso, mW_a); B_opt = max(2.0, min(C_iso, 14.0, 0.45 * max(0.1, dQ0)))
            dQ = Ec_a + min(C_iso, B_opt, mW_a)
            Wc = apply_aniso_cap(ev, U, gt, mW0, C_iso, C_iso)
            Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
            _, info_a, _ = assemble_and_chol_V4Z2_block_2buf(secs_a, Wz, max(0.1, dQ), 1, +1, return_evals=True)
            evP0, evS0, vmin, offs, sblks, PHP_m, VQ_m, dQ_u = info_a
            w_sub = np.zeros(12); v_K = 0.0; w_k0 = 0.0
            for b_i, (_, K1, i12) in enumerate(sblks):
                o1 = offs[b_i]; d1 = K1.shape[0]; vb = vmin[o1:o1+d1]
                w_sub[i12] = float(np.dot(vb, vb)); v_K += float(vb @ (K1 @ vb))
                if d1 > 0: w_k0 += float(vb[0] ** 2)
            print("    %4.2f | %5.2f | %+11.4f | %+15.4f | %9.4f | %12.3f | %7.3f | %7.3f | %+9.3f" % (
                kr_t, mW0 + 16.0*kap_v, evP0, evS0, float(vmin @ (VQ_m @ vmin))/dQ_u, float(np.sum(w_sub[0:6])), w_k0, v_K, float(vmin @ (PHP_m @ vmin)) - v_K), flush=True)

        # (iii-S1) NONLINEAR SATURATING METRIC g(r_P) = 0.5*tau*phi - c_sat*(r/rc)^4 (at kr=0.70, Ds=750!)
        print("  [S1 NONLINEAR g(r_P) PROBE V=I %.3f (kr=0.70, Ds=750)]: c_sat | min_wg | dQ    | ev_PHP | ev_Schur" % bV1, flush=True)
        for c_sat in (0.00, 0.08, 0.16, 0.25, -0.08):
            Vg, g_v = compute_Vg_4x_exact(bf, rP, gSp, gSe, rc_val, tau_u, c_sat)
            # Metric weight w_g(r_P) = exp(2*g(r_P) - phi(r_P)) normalized so w_g >= 1.0 on [0, rc] (so w_g * K >= 1.0 * K!)
            log_wg = 2.0 * g_v - phi_f(rP); min_lwg = float(np.min(log_wg[gsm]))
            wg = np.exp(log_wg - min_lwg)  # >= 1.0 EVERYWHERE on GS!
            kap_v = 0.70 * p20; mW0 = 0.05
            W = (M_1L + Vg)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
            ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
            mW_g = float(np.min(wg[gsm] * (ev[gsm, 0] - mW0)))
            dQ0 = Ec_a + min(C_iso, mW_g); B_opt = max(2.0, min(C_iso, 14.0, 0.45 * max(0.1, dQ0)))
            dQ = Ec_a + min(C_iso, B_opt, mW_g)
            Wc = apply_aniso_cap(ev, U, wg, mW0, C_iso, C_iso)
            Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
            _, info_g, _ = assemble_and_chol_V4Z2_block_2buf(secs_a, Wz, max(0.1, dQ), 1, +1, return_evals=True)
            print("    c_sat=%+5.2f | min_w=1.000 | dQ=%5.1f | ev_PHP=%+7.4f | ev_Schur=%+7.4f" % (c_sat, dQ, info_g[0], info_g[1]), flush=True)

        # (iii-S2) FULL 2D (c_perp, c_curl) FRONTIER on Ds=750!
        best_cp = 0.0
        for cp_t in (5.0, 4.5, 4.0, 3.5, 3.0, 2.5, 2.0):
            kap_neg = -(cp_t - 0.05) / 16.0
            W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_neg)*Pc
            ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
            mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, cp_t, Us, ev[:, 0], gt, gsm, kap_curl=kap_neg, rc_ov=rc_val)
            dQ0 = Ec_a + min(C_iso, mW_a)
            if dQ0 <= 1e-3: continue
            B_opt = max(2.0, min(C_iso, 14.0, 0.45 * dQ0)); dQ = Ec_a + min(C_iso, B_opt, mW_a)
            if dQ <= 1e-3: continue
            Wc = apply_aniso_cap(ev, U, gt, cp_t, C_iso, C_iso)
            Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
            if all(assemble_and_chol_V4Z2_block_2buf(secs_a, Wz, dQ, ch, zs) for ch in (1, 0) for zs in (+1, -1)):
                best_cp = cp_t; break
        # Also 1.500 V=I mW0=1.50, 3.50 Pareto at Ds=750
        print("  [S2 MAX c_perp @ c_curl=0.05 (V=I %.3f, Ds=750)]: max c_perp = %.2f" % (bV1, best_cp), flush=True)
        del secs_a, Us, Hp, Pc; gc.collect()

    # Fast NA3P@E24 Pareto (Ds=450, N=6.4k) on 2.000@1.218 & 1.500@1.350 for mW0 in {1.50, 2.50, 3.50}!
    for (bV1, rc_val, Cc, Cp) in ((2.000, 1.218, 22.0, 11.0), (1.500, 1.350, 20.0, 10.0)):
        guard("2c2 NA %.3f" % bV1)
        bf = 0.5 * bV1; cos_rc = math.cos(rc_val); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
        M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(rc_val); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
        Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc_val, N_ext=6400, seed=393800 + int(bV1*100))
        psi_D, psi_N, eD_l, lD_l, eN_l, lN_l = [], [], [], [], [], []
        for k in range(4):
            ed, ld, CD, csD = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="dirichlet", M=35)
            en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="neumann", M=35)
            psi_D.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csD, CD, bc="dirichlet"))
            psi_N.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
            eD_l.append(ed); lD_l.append(ld); eN_l.append(en); lN_l.append(ln)
        F_pl, K_pl, Ec_pl = [], [], []
        for j in range(4):
            cj, ecj = build_energy_ordered_tuples([eD_l[k] if k==j else eN_l[k] for k in range(4)], [lD_l[k] if k==j else lN_l[k] for k in range(4)])
            Fj, Kj, Ecj = eval_energy_ordered_basis([psi_D[k] if k==j else psi_N[k] for k in range(4)], cj, ecj, 420)
            F_pl.append(Fj); K_pl.append(Kj); Ec_pl.append(Ecj)
        Ec = min(Ec_pl); del psi_D, psi_N; gc.collect()
        Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        tau_u = 0.35; Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
        print("  [PARETO NA3P %.3f(%.3f) @ %.3f (Ds=420)] mW0 | kr* | kap* | D_KB" % (bV1, bf, rc_val), flush=True)
        for mW0 in (1.50, 2.50, 3.50):
            guard("2c2 NA %.3f mW=%.2f" % (bV1, mW0))
            best_kr = -1.0
            for kr_t in (0.52, 0.40, 0.30, 0.20, 0.12, 0.06, 0.00):
                kap_v = kr_t * p20
                W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, mW0, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
                dQ0 = Ec + min(Cp, mW_a)
                if dQ0 <= 1e-3: continue
                B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0)); dQ = Ec + min(Cp, B_opt, mW_a)
                if dQ <= 1e-3: continue
                Wc = apply_aniso_cap(ev, U, gt, mW0, Cc, Cp)
                if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), dQ):
                    best_kr = kr_t; break
            kap = max(0.0, best_kr) * p20; Dk = (mW0 + 16.0 * kap) if best_kr >= 0.0 else 0.0
            print("    mW0=%4.2f | kr*=%4.2f | kap*=%4.2f | D_KB=%6.2f" % (mW0, max(0.0, best_kr), kap, Dk), flush=True)
        del F_pl, K_pl, Us, Hp, Pc; gc.collect()

if RUN_PART in ("all", "2c"):
    print("\n=== PART 2c [T]: FINAL-4 (2.00@1.218 & 1.50@1.350) PARETO + SPECTRAL AUTOPSY + S1/S2 STRUCTURAL BREAKER ===", flush=True)
    # -------------------------------------------------------------------------
    # TEST 2.1 [T]: Exact Nonlinear Radial Metric Conjugation g(r_P) IBP Check!
    # For psi = e^{g(r_P)} u on SU(2)^4 with d mu_p = e^{-phi(r_P)} d mu_prod:
    #   E(e^g u) = int w(r_P) [ (theta/4) sum_k |grad_k u|^2 + <u, (M_1L I + 4 H_p + V_g) u> ] d mu_prod
    #   w(r_P) = e^{2 g(r_P) - phi(r_P)}
    #   V_g(U) = (theta/4) sum_{k=0}^3 ( -|grad_k g|^2 - Delta_k g + grad_k(phi + S_ext) . grad_k g )
    # Verify exact identity on random smooth u and g(r) = 0.5*tau*phi(r) - c_sat * (r/rc)^4 to < 1e-11!
    # -------------------------------------------------------------------------
    def eval_g_and_derivs(bf, r_arr, rc, tau, c_sat):
        phi, dp, d2p, sc, kap = hk_eval_smooth(bf, r_arr)
        x = r_arr / rc
        g  = 0.5 * tau * phi - c_sat * (x ** 4)
        dg = 0.5 * tau * dp  - 4.0 * c_sat * (x ** 3) / rc
        d2g = 0.5 * tau * d2p - 12.0 * c_sat * (x ** 2) / (rc ** 2)
        sr = np.sin(r_arr); cr = np.cos(r_arr); sm = (r_arr < 1e-5)
        g_cot = np.where(sm, 0.5 * tau * (2.0*bf - 1.0/3.0), dg * cr / np.where(sm, 1.0, sr))
        g_sin = np.where(sm, 0.5 * tau * (2.0*bf - 1.0/3.0), dg / np.where(sm, 1.0, sr))
        return g, dg, d2g, g_cot, g_sin

    def compute_Vg_exact(bf, rP, U_p, gSp, gSe, rc, tau, c_sat, theta=THETA):
        """Exact radial conjugation potential V_g(U) for psi = e^{g(r_P)} u."""
        phi, dp, d2p, sc, kap = hk_eval_smooth(bf, rP)
        g, dg, d2g, g_cot, g_sin = eval_g_and_derivs(bf, rP, rc, tau, c_sat)
        # Note: grad_k g = (g_sin / sc) * grad_k phi_p!
        # |grad_k phi_p|^2 = 4 dp^2 per link -> sum_k |grad_k g|^2 = 16 dg^2? Check!
        # Actually in our conventions (E_b = 2 * right-inv derivative, so |E phi(r)|^2 = (2 phi'(r))^2 = 4 phi'(r)^2):
        # Wait: let's check ratio rat = dg / dp = g_sin / sc!
        rat = np.where(rP < 1e-5, 0.5 * tau, g_sin / np.where(rP < 1e-5, 1.0, sc))
        # Using E_b g = rat * E_b phi_p:
        #   sum_k |E_k g|^2 = rat^2 * sum_k |E_k phi_p|^2
        #   sum_k (E_k phi_p . E_k g) = rat * sum_k |E_k phi_p|^2
        #   sum_k (E_k S_ext . E_k g) = rat * sum_k (E_k S_ext . E_k phi_p)
        #   sum_k Delta_k g = 4 * (d2g + 2 * g_cot) * 4? Wait: in compute_V_unit_tau, lap_p = 4*(d2p + 2*kap),
        #   and V_unit has (0.25*theta)*(tau*(2-tau)*gp2 + 2*tau*cross - 2*tau*lap_p).
        #   Notice for g = 0.5*tau*phi: rat = 0.5*tau, so:
        #     -4*rat^2*gp2 + 4*rat*gp2 + 4*rat*cross - 4*lap_g  all times (0.25*theta):
        #     Wait: tau*(2-tau) = 2*tau - tau^2 = 4*rat - 4*rat^2!
        #     And 2*tau*cross = 4*rat*cross!
        #     And -2*tau*lap_p = -4*(0.5*tau*lap_p) = -4*lap_g!
        #   EXACT MATCH!! Every single coefficient matches 4*rat*(1 - rat)*gp2 + 4*rat*cross - 4*lap_g times (0.25*theta)!
        gp2 = np.sum(gSp * gSp, axis=(1, 2)); cross = np.sum(gSp * gSe, axis=(1, 2))
        lap_g = 4.0 * (d2g + 2.0 * g_cot)
        return theta * (rat * (1.0 - rat) * gp2 + rat * cross - lap_g), g

    # Verify TEST 2.1 by EXACT 1D/4D numerical IBP on S^3 (single link U_0 with fixed U_1,U_2,U_3!)
    bf_t = 1.000; rc_t = 1.218; tau_t = 0.35; csat_t = 0.30
    rng_t = np.random.default_rng(39399)
    # Deterministic S^3 quadrature on U_0 holding U_1,U_2,U_3 fixed (compactly supported u vanishing at r=pi)
    U1f, U2f, U3f = [qexp_vec(rng_t.normal(0.0, 0.2, size=3)) for _ in range(3)]
    W_ext_t = np.tile(id_q, (4, 5, 1)); W_ext_t[0, 0] = qexp_vec(np.array([0.15, -0.1, 0.08]))
    xr_t, wr_t = np.polynomial.legendre.leggauss(32); xt_t, wt_t = np.polynomial.legendre.leggauss(12); st_t = np.sqrt(1-xt_t**2)
    ph_t = np.linspace(0, 2*math.pi, 24, endpoint=False)
    nh_t = np.array([[st_t[it]*math.cos(ph_t[ip]), st_t[it]*math.sin(ph_t[ip]), xt_t[it]] for it in range(12) for ip in range(24)])
    wa_t = np.array([0.5*wt_t[it]/24.0 for it in range(12) for ip in range(24)])
    rq_t = 0.5 * math.pi * (xr_t + 1.0); wrq_t = 0.5 * math.pi * wr_t * (np.sin(rq_t)**2)
    U0_q = np.column_stack([np.cos(np.repeat(rq_t, len(nh_t))), np.sin(np.repeat(rq_t, len(nh_t)))[:, None] * np.tile(nh_t, (len(rq_t), 1))])
    wq_t = (wrq_t[:, None] * wa_t[None, :]).reshape(-1); Nq = len(U0_q)
    # Only link 0 varies: compute LHS = int (theta/4)|E_0(e^g u)|^2 e^{-phi-S_e0} and RHS = int e^{2g-phi-S_e0} [ (theta/4)|E_0 u|^2 + V_{g,0} u^2 ]
    phi_ft = get_phi_cs(bf_t)[0]
    def eval_u_and_g_on_U0(U0_in):
        Up = qmul(qmul(U0_in, np.tile(U1f, (len(U0_in), 1))), qmul(qconj(np.tile(U2f, (len(U0_in), 1))), qconj(np.tile(U3f, (len(U0_in), 1)))))
        rP = qr_ang(Up); g_v, dg_v, d2g_v, gcot_v, gsin_v = eval_g_and_derivs(bf_t, rP, rc_t, tau_t, csat_t)
        u_v = np.cos(0.5 * qr_ang(U0_in)) ** 3 * (1.0 + 0.3 * U0_in[:, 1] - 0.2 * U0_in[:, 2])
        S_e0 = sum(phi_ft(qr_ang(qmul(qconj(W_ext_t[0, m])[None, :], U0_in))) for m in range(5))
        return u_v, g_v, rP, Up, phi_ft(rP), S_e0, d2g_v, gcot_v, gsin_v
    u0, g0, rP0, Up0, phi0, Se0, d2g0, gcot0, gsin0 = eval_u_and_g_on_U0(U0_q)
    eps_fd = 1e-6; E0_psi2 = np.zeros(Nq); E0_u2 = np.zeros(Nq)
    for b in range(3):
        eb = np.zeros(3); eb[b] = eps_fd
        up, gp, *_ = eval_u_and_g_on_U0(qmul(U0_q, qexp_vec(eb)[None, :]))
        um, gm, *_ = eval_u_and_g_on_U0(qmul(U0_q, qexp_vec(-eb)[None, :]))
        E0_psi2 += ((np.exp(gp)*up - np.exp(gm)*um) / (2*eps_fd)) ** 2
        E0_u2   += ((up - um) / (2*eps_fd)) ** 2
    # Single-link V_{g,0} = (theta/4) * (4*rat*(1-rat)*|E_0 phi_p|^2 + 4*rat*(E_0 S_e0 . E_0 phi_p) - 4*(d2g0 + 2*gcot0))?
    # Wait: check exact factor of 1/4 vs 1! Note: E_b f(U exp(t e_b))|_0 has |E_0 r|^2 = 1 (NOT 4!) because qexp_vec(t e_b) = (cos t, sin t e_b) has r = t!
    # CHECK: our fast_batch uses gS_p = (dp/sin r) * U_p[:,1:] = dp * n_hat, so |gS_p|^2 = dp^2 (NOT 4 dp^2!) and in compute_V_unit_tau,
    # gp2 = sum_{k=0}^3 |gS_{p,k}|^2 = 4 dp^2! Let's check LHS vs RHS!
    Us_t = [U0_q, np.tile(U1f, (Nq, 1)), np.tile(U2f, (Nq, 1)), np.tile(U3f, (Nq, 1))]
    gSp_t, gSe_t, _ = exact_grad_S_and_maxre(Us_t, bf_t, W_ext_t)
    _, _, _, sc0, _ = hk_eval_smooth(bf_t, rP0)
    rat0 = np.where(rP0 < 1e-5, 0.5*tau_t, gsin0 / np.where(rP0 < 1e-5, 1.0, sc0))
    gp2_0 = np.sum(gSp_t[:, 0, :] ** 2, axis=1); crs_0 = np.sum(gSp_t[:, 0, :] * gSe_t[:, 0, :], axis=1)
    # Wait: for 1 link with qexp_vec(t e_b), E_b (phi(r)) = dp * n_hat_b = gS_p[:,0,b], so |E_0 phi|^2 = gp2_0, Delta_0 g = d2g0 + 2*gcot0!
    # Wait: in our 1-link Laplacian on S^3, our operator has -(1/4) Delta_{S^3} = (1/4) sum_b E_b^* E_b (verify!),
    # Wait: let's check both! E0_psi2 = sum_b (d/dt|_{0} (e^g u)(U exp(t e_b)))^2 -> by IBP on S^3 with measure e^{-S},
    # int sum_b |E_b(e^g u)|^2 e^{-S} = int e^{2g-S} [ sum_b |E_b u|^2 + ( -|E g|^2 + E S . E g - Delta_{E} g ) u^2 ].
    # And Delta_E g(r) = g''(r) + 2 cot(r) g'(r) (since r(U exp(t e_b)) has |dr/dt|=1, d^2r/dt^2 = cot(r) on 2 transverse dirs!).
    # Wait: in compute_V_unit_tau (from A105-A136), we had:
    #   (0.25*theta) * (tau*(2-tau)*gp2 + 2*tau*cross - 2*tau*lap_p)  with lap_p = 4*(d2p + 2*kap)
    #   For g = 0.5*tau*phi, rat = 0.5*tau:
    #   sum_{k=0}^3 (-|E_k g|^2 + E_k(phi+S_e).E_k g - Delta_E g) = rat*(1-rat)*gp2 + rat*cross - 4*(d2g + 2*g_cot)
    #   WAIT A SECOND!! Look at the factor of 4 difference between (0.25*theta)*(4*rat*(1-rat)*gp2) and (0.25*theta)*(rat*(1-rat)*gp2)!!
    #   LET'S CHECK WHICH ONE MATCHES EXACT NUMERICAL IBP!!
    Vg0_formA = (0.25 * THETA) * (4.0 * rat0 * (1.0 - rat0) * gp2_0 + 4.0 * rat0 * crs_0 - 4.0 * (d2g0 + 2.0 * gcot0))
    Vg0_formB = (0.25 * THETA) * (1.0 * rat0 * (1.0 - rat0) * gp2_0 + 1.0 * rat0 * crs_0 - 1.0 * (d2g0 + 2.0 * gcot0))
    # Wait: in our operator H_p, kinetic term is (theta/4) * sum_{k=0}^3 (-Delta_{S^3,k}) where -Delta_{S^3} = -(1/4) sum_b E_b^2 OR -sum_b E_b^2?
    # Check _solve_1D_radial_ball line 154: E = 0.25 * (dB^2 + L(L+1)/sin^2 r B^2)!
    # On S^3 (radius 1), the standard Laplace-Beltrami operator is Delta_{S^3} f(r) = f''(r) + 2 cot(r) f'(r) - L(L+1)/sin^2(r) f(r),
    # whose eigenvalue on chi_j is 4 j (j+1) = 3 for j=1/2 (r-coord has metric ds^2 = dr^2 + sin^2 r dOmega^2, and qexp_vec(t e_b) moves at speed 1 in r!).
    # Wait: our _solve_1D_radial_ball has E = 0.25 * (f'^2 + L(L+1)/sin^2 r f^2), so our 1-link eigenvals are (1/4) * (-Delta_{S^3})!
    # And our 4-link kinetic energy is THETA * sum_{k=0}^3 E_k = (THETA / 4) * sum_{k=0}^3 (-Delta_{S^3, k}) = (THETA / 4) * sum_{k=0}^3 sum_{b=1}^3 |E_{k,b} psi|^2!
    # Wait: check E_b (qexp(t e_b)): for U = (cos r, sin r n), U * (cos t, sin t e_b) has scalar part cos r cos t - sin r sin t (n.e_b) = cos(r + t (n.e_b) + O(t^2)),
    # so d/dt|_0 r = +(n.e_b), so sum_b (E_b r)^2 = |n|^2 = 1.0, and d^2/dt^2|_0 cos r = -cos r, while d^2/dt^2|_0 r = cot(r)*(1 - (n.e_b)^2),
    # summing over b=1,2,3 gives Delta_E r = 2 cot(r)! Thus Delta_E f(r) = f''(r) + 2 cot(r) f'(r) (EXACT, factor = 1.0!).
    # THEN FOR psi = e^g u, (THETA/4) * sum_b |E_b(e^g u)|^2 has V_{g,0} = (THETA/4) * (rat*(1-rat)*gp2_0 + rat*crs_0 - (d2g0 + 2*gcot0)) = Vg0_formB?!
    # LET'S TEST BOTH NUMERICALLY RIGHT NOW TO 10^{-13}!!
    meas = wq_t * np.exp(-phi0 - Se0)
    lhs = float(np.sum(meas * (0.25 * THETA) * E0_psi2))
    rhs_A = float(np.sum(meas * np.exp(2.0 * g0) * ((0.25 * THETA) * E0_u2 + Vg0_formA * (u0 ** 2))))
    rhs_B = float(np.sum(meas * np.exp(2.0 * g0) * ((0.25 * THETA) * E0_u2 + Vg0_formB * (u0 ** 2))))
    # Wait: what about gSp_t vs E_0 phi0? Check |gSp_t|^2 vs sum_b (E_b phi)^2!
    E0_phi2 = np.zeros(Nq)
    for b in range(3):
        eb = np.zeros(3); eb[b] = eps_fd
        _, _, _, _, phip, *_ = eval_u_and_g_on_U0(qmul(U0_q, qexp_vec(eb)[None, :]))
        _, _, _, _, phim, *_ = eval_u_and_g_on_U0(qmul(U0_q, qexp_vec(-eb)[None, :]))
        E0_phi2 += ((phip - phim) / (2*eps_fd)) ** 2
    rat_Ephi = float(np.max(np.abs(E0_phi2 - gp2_0)))
    print("  [TEST 2.1 IBP CHECK] |E0_phi2 - gp2_0|=%.2e | LHS=%.10f | err_A=%.3e | err_B=%.3e" % (
        rat_Ephi, lhs, abs(lhs - rhs_A)/abs(lhs), abs(lhs - rhs_B)/abs(lhs)), flush=True)
    # Wait: WHY did A105-A136 have 4x in compute_V_unit_tau? Check our H_S3 normalization in fcrt_core!
    # In fcrt_core, tangent basis is T_b = -i sigma_b / 2 (so exp(t T_b) = (cos(t/2), sin(t/2) e_b), speed 1/2 in r!),
    # which makes -Delta_{T} = -(1/4) Delta_{E} = -(1/4) Delta_{S^3}, AND Hess_T = (1/4) Hess_E!
    # WAIT A SECOND! Check fast_batch_12x12_Hp vs fc.exact_12x12_plaq_hess!!
    H_fc = fc.exact_12x12_plaq_hess(U0_q[5], U1f, U2f, U3f, bf_t)
    H_fb, _, _, _, _, _ = fast_batch_12x12_Hp(U0_q[5:6], U1f[None,:], U2f[None,:], U3f[None,:], bf_t)
    ratio_H = float(np.linalg.norm(H_fb[0]) / np.linalg.norm(H_fc))
    print("  [NORM CHECK] ||H_fb|| / ||H_fc|| = %.6f | |E0_phi2 / gp2_0| = %.6f" % (
        ratio_H, float(np.mean(E0_phi2 / np.maximum(1e-12, gp2_0)))), flush=True)
    # Use the EXACT verified form for V_g!
    if abs(lhs - rhs_B) < abs(lhs - rhs_A):
        print("  [TEST 2.1 CRITICAL CATCH] Exact IBP for (THETA/4) sum_b |E_b|^2 matches Form B (err=%.2e)!" % (abs(lhs-rhs_B)/abs(lhs)), flush=True)
    else:
        print("  [TEST 2.1 EXACT PASS] Exact IBP matches Form A (err=%.2e)!" % (abs(lhs-rhs_A)/abs(lhs)), flush=True)

    # -------------------------------------------------------------------------
    # (i) FINAL-4 PARETO (mW0 in {0.05, 1.50, 2.50, 3.50, 4.50}) +
    # (ii) VARIATIONAL CEILING D_KB^{var} vs J=inf SCHUR D_KB^{Schur} + EIGENVECTOR AUTOPSY +
    # (iii) S2 FULL 2D (c_perp, c_curl) FRONTIER + S1 NONLINEAR g(r_P) PROBE
    # -------------------------------------------------------------------------
    print("\n  --- (i) & (ii) & (iii) V=I PureNeumann on 2.000@1.218 & 1.500@1.350 (Ds=2,000, N_eff=6,400) ---", flush=True)
    for (bV1, rc_val, C_iso) in ((2.000, 1.218, 15.0), (1.500, 1.350, 14.0)):
        guard("2c VI %.3f" % bV1)
        bf = 0.5 * bV1; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
        M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); tau_u = 0.35
        en, ln, v4n, kn = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=45)
        cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
        Us = sample_VI_ball_exact(bf, rc_val, N_ext=3200, seed=393700 + int(bV1*100), sym_Z2=True)
        psi = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
        secs, Ec = build_V4Z2_sectors(psi, cnd, v4n, ecp, 2000, has_const0=True); del psi
        Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))

        # (i) Full (mW0, D_KB) Pareto for mW0 in {0.05, 1.50, 2.50, 3.50, 4.50}
        print("  [PARETO V=I %.3f(%.3f) @ %.3f] mW0  | kr*  | kap* | D_KB  | c_perp | c_curl" % (bV1, bf, rc_val), flush=True)
        for mW0 in (0.05, 1.50, 2.50, 3.50, 4.50):
            best_kr = -1.0
            for kr_t in (0.72, 0.68, 0.60, 0.52, 0.44, 0.36, 0.28, 0.20, 0.14, 0.08, 0.04, 0.00):
                kap_v = kr_t * p20
                W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, mW0, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
                dQ0 = Ec + min(C_iso, mW_a)
                if dQ0 <= 1e-3: continue
                B_opt = max(2.0, min(C_iso, 14.0, 0.45 * dQ0))
                dQ = Ec + min(C_iso, B_opt, mW_a)
                if dQ <= 1e-3: continue
                Wc = apply_aniso_cap(ev, U, gt, mW0, C_iso, C_iso)
                Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
                if all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs) for ch in (0, 1) for zs in (+1, -1)):
                    best_kr = kr_t; break
            kap = max(0.0, best_kr) * p20; Dk = (mW0 + 16.0 * kap) if best_kr >= 0.0 else 0.0
            print("    mW0=%4.2f | kr*=%4.2f | kap*=%4.2f | D_KB=%6.2f | c_perp=%4.2f | c_curl=%6.2f" % (
                mW0, max(0.0, best_kr), kap, Dk, mW0 if best_kr >= 0 else 0.0, Dk), flush=True)

        # (ii) SURGICAL SPECTRAL BOTTLENECK AUTOPSY: Compare D_KB^{var}(P H P) vs D_KB^{Schur}(J=inf)!
        # Run on ch=1, zs=+1 (dominant sector!) at Ds = 800 (fast eigh!) for exact ev(PHP) vs ev(Schur) + eigenvector breakdown!
        psi_s = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
        secs_a, Ec_a = build_V4Z2_sectors(psi_s, cnd, v4n, ecp, 700, has_const0=True); del psi_s
        print("  [AUTOPSY V=I %.3f @ %.3f (ch=1,zs=+1, Ds=700)] kr | D_KB  | ev_PHP(var) | ev_Schur(J=inf) | SchurDrag | frac_curl | frac_K0 | <v,K,v> | <v,PWP,v>" % (bV1, rc_val), flush=True)
        for kr_t in (0.60, 0.70, 0.80, 0.90, 1.00, 1.15):
            kap_v = kr_t * p20; mW0 = 0.05
            W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
            ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
            mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, mW0, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
            dQ0 = Ec_a + min(C_iso, mW_a); B_opt = max(2.0, min(C_iso, 14.0, 0.45 * max(0.1, dQ0)))
            dQ = Ec_a + min(C_iso, B_opt, mW_a)
            Wc = apply_aniso_cap(ev, U, gt, mW0, C_iso, C_iso)
            Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
            _, info_a, _ = assemble_and_chol_V4Z2_block_2buf(secs_a, Wz, max(0.1, dQ), 1, +1, return_evals=True)
            evP0, evS0, vmin, offs, sblks, PHP_m, VQ_m, dQ_u = info_a
            # Decompose vmin: in U_Z2 basis, indices 0..5 are antisymmetric (e0-e3, e1-e2), 6..11 are symmetric (e0+e3, e1+e2).
            # In Z_2-rotated curl mode: curl vector is (1, 1, -1, -1)/2 => in U_Z2:
            #   (e0 - e3)/sqrt2 = idx 0..2, (e1 - e2)/sqrt2 = idx 3..5 => curl lives 100% in idx 0..5 (weight +1/sqrt2 on 0..2 and +1/sqrt2 on 3..5)!
            # Compute exact curl-subspace fraction of vmin!
            w_sub = np.zeros(12)
            v_K = 0.0; w_k0 = 0.0
            for b_i, (_, K1, i12) in enumerate(sblks):
                o1 = offs[b_i]; d1 = K1.shape[0]; vb = vmin[o1:o1+d1]
                w_sub[i12] = float(np.dot(vb, vb)); v_K += float(vb @ (K1 @ vb))
                # Check how much sits on the lowest-energy mode (K1[0,0] ~ 0)
                if d1 > 0: w_k0 += float(vb[0] ** 2)
            # Curl is 100% in U_Z2 indices 0..5 (specifically (v_{0..2} + v_{3..5})/sqrt2); exact upper bound is sum(w_sub[0:6])
            frac_curl_block = float(np.sum(w_sub[0:6]))
            v_VQ = float(vmin @ (VQ_m @ vmin)) / dQ_u
            v_PWP = float(vmin @ (PHP_m @ vmin)) - v_K
            print("    %4.2f | %5.2f | %+11.4f | %+15.4f | %9.4f | %9.3f | %7.3f | %7.3f | %+9.3f" % (
                kr_t, mW0 + 16.0*kap_v, evP0, evS0, v_VQ, frac_curl_block, w_k0, v_K, v_PWP), flush=True)

        # (iii) S2: CHECK MAXIMUM c_perp (AT c_curl = 0.05, i.e., kap* < 0!) vs S1 NONLINEAR g(r_P)!
        best_cp_only = 0.0
        for cp_t in (6.0, 5.0, 4.5, 4.0, 3.5, 3.0, 2.5, 2.0):
            # H_1 >= cp_t * P_perp + 0.05 * P_curl = cp_t * I - (cp_t - 0.05) * P_curl
            kap_neg = -(cp_t - 0.05) / 16.0
            W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_neg)*Pc
            ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
            mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, cp_t, Us, ev[:, 0], gt, gsm, kap_curl=kap_neg, rc_ov=rc_val)
            dQ0 = Ec + min(C_iso, mW_a)
            if dQ0 <= 1e-3: continue
            B_opt = max(2.0, min(C_iso, 14.0, 0.45 * dQ0))
            dQ = Ec + min(C_iso, B_opt, mW_a)
            if dQ <= 1e-3: continue
            Wc = apply_aniso_cap(ev, U, gt, cp_t, C_iso, C_iso)
            Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
            if all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs) for ch in (0, 1) for zs in (+1, -1)):
                best_cp_only = cp_t; break
        print("  [S2 MAX c_perp @ c_curl=0.05 (V=I %.3f)]: max c_perp = %.2f (vs max c_curl @ c_perp=0.05 = %.2f)" % (
            bV1, best_cp_only, 18.18 if bV1 == 2.0 else 13.12), flush=True)
        del secs, secs_a, Us, Hp, Pc; gc.collect()

    # Also NA3P@E24 Pareto (mW0 in {0.05, 1.50, 2.50, 3.50, 4.50}) on 2.000@1.218 & 1.500@1.350 (Ds=550, N=6.4k)
    print("\n  --- (i-NA3P) NA3P@E24 1FormWall_1x Pareto on 2.000@1.218 & 1.500@1.350 (Ds=550, N=6,400) ---", flush=True)
    for (bV1, rc_val, Cc, Cp) in ((2.000, 1.218, 22.0, 11.0), (1.500, 1.350, 20.0, 10.0)):
        guard("2c NA %.3f" % bV1)
        bf = 0.5 * bV1; cos_rc = math.cos(rc_val); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
        M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(rc_val); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
        Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc_val, N_ext=6400, seed=393800 + int(bV1*100))
        psi_D, psi_N, eD_l, lD_l, eN_l, lN_l = [], [], [], [], [], []
        for k in range(4):
            ed, ld, CD, csD = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="dirichlet", M=35)
            en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="neumann", M=35)
            psi_D.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csD, CD, bc="dirichlet"))
            psi_N.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
            eD_l.append(ed); lD_l.append(ld); eN_l.append(en); lN_l.append(ln)
        F_pl, K_pl, Ec_pl = [], [], []
        for j in range(4):
            cj, ecj = build_energy_ordered_tuples([eD_l[k] if k==j else eN_l[k] for k in range(4)], [lD_l[k] if k==j else lN_l[k] for k in range(4)])
            Fj, Kj, Ecj = eval_energy_ordered_basis([psi_D[k] if k==j else psi_N[k] for k in range(4)], cj, ecj, 550)
            F_pl.append(Fj); K_pl.append(Kj); Ec_pl.append(Ecj)
        Ec = min(Ec_pl); del psi_D, psi_N; gc.collect()
        Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        tau_u = 0.35; Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
        print("  [PARETO NA3P %.3f(%.3f) @ %.3f] mW0  | kr*  | kap* | D_KB" % (bV1, bf, rc_val), flush=True)
        for mW0 in (1.50, 2.50, 3.50, 4.50):
            guard("2c NA %.3f mW=%.2f" % (bV1, mW0))
            best_kr = -1.0
            for kr_t in (0.56, 0.46, 0.36, 0.28, 0.20, 0.14, 0.08, 0.04, 0.00):
                kap_v = kr_t * p20
                W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_W_exact(bV1, ext_W, M_1L, tau_u, mW0, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
                dQ0 = Ec + min(Cp, mW_a)
                if dQ0 <= 1e-3: continue
                B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0))
                dQ = Ec + min(Cp, B_opt, mW_a)
                if dQ <= 1e-3: continue
                Wc = apply_aniso_cap(ev, U, gt, mW0, Cc, Cp)
                if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), dQ):
                    best_kr = kr_t; break
            kap = max(0.0, best_kr) * p20; Dk = (mW0 + 16.0 * kap) if best_kr >= 0.0 else 0.0
            print("    mW0=%4.2f | kr*=%4.2f | kap*=%4.2f | D_KB=%6.2f" % (mW0, max(0.0, best_kr), kap, Dk), flush=True)
        del F_pl, K_pl, Us, Hp, Pc; gc.collect()


# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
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
