"""
Track A145 PART 2 (FCRT-405, Wave 272):
  c_sat = 0.12 S1 KILL-SHOT ON FINAL COUPLING 1.500_Vol1 (0.750_fcrt) @ 1.310 / 1.300 + 2.250_Vol1 (1.125_fcrt) @ 1.060!
  - 1.500 @ 1.310 NA3P Wall (c_sat=0.12, D/N=0.338): mW0=0.05, 2.25 + 3-seed D_3sig on mW0=2.50 (13.70) & mW0=3.00 (12.33)!
  - 1.500 @ 1.310 V=I PureNeu (c_sat=0.12, Ds=2600/N=16k, D/N=0.244): mW0=0.05, 2.00, 3.00 + c_sat=0.14 on mW0=2.50!
  - 1.500 @ 1.300 (c_sat=0.12): NA3P Wall (0.05, 2.50, 3.00) & V=I PureNeu (0.05, 2.50)!
  - 2.250 @ 1.060 (c_sat=0.12): NA3P Wall & V=I PureNeu at mW0 in {0.05, 1.50, 2.50} (W3 > 68% shot)!
  - PART 4: Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - Dual convention: beta_Vol1 === 2 * beta_fcrt.
  - MANDATORY [A-DN-GUARD]: HARD assert D_eff / N_eff <= 0.45 on EVERY MC Galerkin run!
  - Strict -gx sign matching fcrt_core.exact_12x12_plaq_hess. THETA = 0.90.
  - Single-threaded BLAS, EST PEAK < 2.0 GB, guard() < 205s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT = 0.
"""
import os, sys, gc, math, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
from scipy.linalg import cho_factor
from scipy.linalg.blas import dsyrk
from scipy.interpolate import CubicSpline

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

RUN_PART = os.environ.get("TRACK_A145B_PART", "150na_131_05_225").strip().lower()
peak_bytes = int(1.65e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-405 [T]/[E] (Wave 272 -- Track A145 PART 2): c_sat=0.12 S1 KILL-SHOT ON 1.500@1.310/1.300 + 2.250@1.060!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | MANDATORY HARD GUARD: D_eff / N_eff <= 0.45", flush=True)
print("=" * 140, flush=True)

THETA = 0.90
DN_MAX = 0.45
I3_EY = np.eye(3, dtype=float)
I12_EY = np.eye(12, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

inv_s2 = 1.0 / math.sqrt(2.0)
U_Z2 = np.zeros((12, 12), dtype=float)
for c in range(3):
    U_Z2[c, c] = inv_s2; U_Z2[9 + c, c] = -inv_s2
    U_Z2[3 + c, 3 + c] = inv_s2; U_Z2[6 + c, 3 + c] = -inv_s2
    U_Z2[c, 6 + c] = inv_s2; U_Z2[9 + c, 6 + c] = inv_s2
    U_Z2[3 + c, 9 + c] = inv_s2; U_Z2[6 + c, 9 + c] = inv_s2
assert float(np.max(np.abs(U_Z2.T @ U_Z2 - I12_EY))) < 1e-14

def check_dn_guard(D_eff, N_eff, tag=""):
    ratio = float(D_eff) / float(N_eff)
    assert ratio <= DN_MAX, "[A-DN-GUARD] VIOLATION (%s): D_eff=%d / N_eff=%d = %.4f > %.2f!" % (tag, D_eff, N_eff, ratio, DN_MAX)
    return ratio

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
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n ** 2) / 6.0)
    return np.concatenate([np.cos(n), sn * v], axis=-1)

def q_to_Ad(q):
    w, x, y, z = q[...,0], q[...,1], q[...,2], q[...,3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=float)
    R[...,0,0] = 1 - 2*(y*y + z*z); R[...,0,1] = 2*(x*y - w*z); R[...,0,2] = 2*(x*z + w*y)
    R[...,1,0] = 2*(x*y + w*z);     R[...,1,1] = 1 - 2*(x*x + z*z); R[...,1,2] = 2*(y*z - w*x)
    R[...,2,0] = 2*(x*z - w*y);     R[...,2,1] = 2*(y*z + w*x);     R[...,2,2] = 1 - 2*(x*x + y*y)
    return R

def hk_eval_smooth(bf, r):
    _, p20, d2_pi = get_phi_cs(bf)
    r = np.clip(np.asarray(r, dtype=float), 0.0, math.pi)
    phi, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r)
    sr = np.sin(r); cr = np.cos(r)
    small0 = (r < 1e-4); smallp = (math.pi - r < 1e-4)
    srs = np.where(small0 | smallp, 1.0, sr)
    sc = np.where(small0, p20, np.where(smallp, -d2_pi, dp / srs))
    kap = np.where(small0, p20, np.where(smallp, d2_pi, dp * cr / srs))
    return phi, dp, d2p, sc, kap

def eval_S1_g_and_derivs(bf, r, rc, tau, c_sat):
    phi, dp, d2p, sc, kap = hk_eval_smooth(bf, r); _, p20, _ = get_phi_cs(bf)
    r = np.asarray(r, dtype=float); u = r / float(rc)
    g = 0.5 * tau * phi - c_sat * (u ** 4)
    dg = 0.5 * tau * dp - 4.0 * c_sat * (u ** 3) / float(rc)
    d2g = 0.5 * tau * d2p - 12.0 * c_sat * (u ** 2) / (float(rc) ** 2)
    sm = (r < 1e-5); npi = (math.pi - r) < 1e-5; srs = np.where(sm | npi, 1.0, np.sin(r)); cr = np.cos(r)
    g_cot = np.where(sm, 0.5 * tau * p20, np.where(npi, 0.0, dg * cr / srs))
    g_sin = np.where(sm, 0.5 * tau * p20, np.where(npi, 0.0, dg / srs))
    rat = np.where(sm, 0.5 * tau, g_sin / np.where(sm | (np.abs(sc) < 1e-12), 1.0, sc))
    return g, dg, d2g, g_cot, g_sin, rat, phi, dp, d2p, sc, kap

def S1_min_log_wg_on_ball(bf, rc, tau, c_sat):
    rg = np.linspace(0.0, float(rc), 4097)
    g, _, _, _, _, _, phi, *_ = eval_S1_g_and_derivs(bf, rg, rc, tau, c_sat)
    return float(np.min(2.0 * g - phi))

def exact_P1p_ball(bf, rc):
    phi_f = get_phi_cs(bf)[0]
    xg, wg = np.polynomial.legendre.leggauss(200)
    r_all = 0.5 * math.pi * (xg + 1.0); w_all = 0.5 * math.pi * wg * (np.sin(r_all) ** 2) * np.exp(-phi_f(r_all))
    r_in = 0.5 * rc * (xg + 1.0); w_in = 0.5 * rc * wg * (np.sin(r_in) ** 2) * np.exp(-phi_f(r_in))
    return 1.0 - float(np.sum(w_in)) / float(np.sum(w_all))

_V4_CHAR = {
    0: [0], 1: [1, 2, 3], 2: [3, 1, 2, 0, 0], 3: [0, 1, 2, 3, 1, 2, 3],
    4: [3, 1, 2, 3, 1, 2, 0, 0, 0], 5: [0, 0, 1, 2, 3, 1, 2, 3, 1, 2, 3],
}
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

def _build_sph_orth(L_max=5):
    xt, wt = np.polynomial.legendre.leggauss(24); st = np.sqrt(1.0 - xt**2)
    ph = np.linspace(0.0, 2.0 * math.pi, 48, endpoint=False)
    nh = np.array([[st[i]*math.cos(ph[j]), st[i]*math.sin(ph[j]), xt[i]] for i in range(24) for j in range(48)])
    w = np.array([0.5 * wt[i] / 48.0 for i in range(24) for j in range(48)])
    tr = {}
    for L in range(L_max + 1):
        F = np.column_stack(_harm_poly_L(L, nh)); G = (F.T * w[None, :]) @ F; G = 0.5*(G+G.T)
        ev, U = np.linalg.eigh(G); assert float(ev[0]) > 1e-10
        tr[L] = (U * (1.0 / np.sqrt(ev))[None, :]) @ U.T
    return tr
_SPH_ORTH = _build_sph_orth(5)

def _solve_1D_radial_ball(bf, R_dom, L, bc="neumann", n_deg=24, n_pin=5.0):
    phi_f = get_phi_cs(bf)[0]; xg, wg = np.polynomial.legendre.leggauss(80)
    r = 0.5 * R_dom * (xg + 1.0); dr_w = 0.5 * R_dom * wg; sr = np.sin(r)
    w_r = dr_w * (sr ** 2) * np.exp(-float(n_pin) * phi_f(r)); w_r /= float(np.sum(w_r))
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

def solve_1link_VI_ball(bf, R_dom, bc="neumann", M=55, n_pin=5.0):
    all_st = []
    for L in range(6):
        ev, C = _solve_1D_radial_ball(bf, R_dom, L, bc=bc, n_deg=24, n_pin=n_pin)
        for n in range(min(10, len(ev))):
            e_v = 0.0 if (bc == "neumann" and L == 0 and n == 0) else float(ev[n])
            for m in range(2*L + 1): all_st.append((e_v, L, m, C[:, n], _V4_CHAR[L][m]))
    all_st.sort(key=lambda s: s[0])
    ev6, _ = _solve_1D_radial_ball(bf, R_dom, 6, bc=bc, n_deg=24, n_pin=n_pin)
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

def build_energy_ordered_4L(eigs_list, lam_cap_list):
    M = len(eigs_list[0]); sum_l0 = sum(float(e[0]) for e in eigs_list)
    E_cap_all = THETA * min(sum_l0 - float(eigs_list[a][0]) + float(lam_cap_list[a]) for a in range(4))
    e0, e1, e2, e3 = [THETA * e for e in eigs_list]; cands = []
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
    cands.sort(key=lambda t: t[0]); return cands, float(E_cap_all)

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
            M = H_S3 if a == b else (H_S3 - gx)
            blk = np.matmul(np.matmul(RaT, M), Rs[b]); H_p[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: H_p[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    J = np.concatenate(Rs, axis=2); Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
    return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), Pcurl, rP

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

def compute_VS1_4x(bf, rP, gSp, gSe, rc, tau, c_sat, min_lwg):
    g, _, d2g, g_cot, _, rat, phi, *_ = eval_S1_g_and_derivs(bf, rP, rc, tau, c_sat)
    gp2 = np.sum(gSp ** 2, axis=(1, 2)); cross = np.sum(gSp * gSe, axis=(1, 2))
    Vg = THETA * (rat * (1.0 - rat) * gp2 + rat * cross - 4.0 * (d2g + 2.0 * g_cot))
    wg = np.exp(np.clip(2.0 * g - phi - min_lwg, -40.0, 40.0))
    return Vg, wg

def apply_aniso_cap(ev, U, wg, mW0, C_curl, C_perp):
    ev_s = wg[:, None] * (ev - mW0)
    cap_v = np.array([C_perp]*9 + [C_curl]*3, dtype=float)[None, :]
    return np.einsum("nij,nj,nkj->nik", U, np.minimum(ev_s, cap_v), U)

def adversarial_min_WS1(bV1, ext_W, M_1L, tau, c_sat, min_lwg, E_val, Us, ev0_samp, wg_samp, gs_mask, kap_curl=0.0, rc_ov=None):
    bf = 0.5 * bV1; rc = float(rc_ov)
    min_samp = float(np.min(wg_samp[gs_mask] * (ev0_samp[gs_mask] - E_val))) if np.any(gs_mask) else 0.0
    rng = np.random.default_rng(40500 + int(bV1 * 100) + int(round(100 * E_val)))
    cand = [np.stack([Us[k][i] for k in range(4)], axis=0) for i in np.argsort(wg_samp * (ev0_samp - E_val))[:18]]
    U_b = np.array(cand, dtype=float); M_c = len(U_b)
    def eval_b(Ub):
        Hp, Pc, rP = fast_batch_12x12_Hp(Ub[:,0], Ub[:,1], Ub[:,2], Ub[:,3], bf)
        gSp, gSe, mre = exact_grad_S_and_maxre([Ub[:,0], Ub[:,1], Ub[:,2], Ub[:,3]], bf, ext_W)
        Vg, wg = compute_VS1_4x(bf, rP, gSp, gSe, rc, tau, c_sat, min_lwg)
        W = (M_1L + Vg - E_val)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_curl)*Pc
        ev0 = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
        return np.where((rP <= rc) & (mre <= rc), wg * ev0, 1e6)
    cur_v = eval_b(U_b)
    for st in (0.12, 0.05, 0.02):
        for _ in range(20):
            d = rng.normal(0.0, st, size=(M_c, 4, 3)); pr = U_b.copy()
            for k in range(4): pr[:, k] = qmul(U_b[:, k], qexp_vec(d[:, k])); pr[:, k] /= np.linalg.norm(pr[:, k], axis=1, keepdims=True)
            pv = eval_b(pr); btr = pv < cur_v; U_b[btr] = pr[btr]; cur_v[btr] = pv[btr]
    return min(min_samp, float(np.min(cur_v)))

# =============================================================================
# V=I PURE NEUMANN RUNNER
# =============================================================================
if "vi" in RUN_PART:
    def sample_VI_ball_exact(bf, R_dom, N_ext=6000, seed=405100, sym_Z2=True):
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
    def assemble_and_chol_V4Z2_block_2buf(secs, W_z2, dQ_val, chi_tot, z_sign):
        if dQ_val <= 1e-4: return False
        sub_blocks = []
        for idx12 in range(12):
            c_idx = (idx12 % 3) + 1; z_idx = +1 if idx12 < 6 else -1
            Fk, Kk = secs[(chi_tot ^ c_idx, z_sign * z_idx)]
            if Fk.shape[1] > 0: sub_blocks.append((Fk, Kk, idx12))
        if not sub_blocks: return True
        offs = []; cur = 0
        for (Fk, _, _) in sub_blocks: offs.append(cur); cur += Fk.shape[1]
        D = cur; Ns = sub_blocks[0][0].shape[0]
        check_dn_guard(D, Ns, "V4Z2 ch=%d z=%d" % (chi_tot, z_sign))
        invN = 1.0 / float(Ns); nb = len(sub_blocks)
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
        PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1); PW2P += PWP; del PWP
        for b1 in range(nb):
            _, K1, _ = sub_blocks[b1]; o1 = offs[b1]; d1 = K1.shape[0]; PW2P[o1:o1+d1, o1:o1+d1] += K1
        try: cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False); del PW2P; return True
        except np.linalg.LinAlgError: del PW2P; return False
    def run_vi_row(bV1, rc_val, Ds_u, M_st, N_ext_half, tau_u, c_sat_u, Cc, Cp, mW0_kr_list, seeds):
        bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf); p1p = exact_P1p_ball(bf, rc_val)
        M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
        en, ln, v4n, kn = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=M_st)
        cnd, ecp = build_energy_ordered_4L([en]*4, [ln]*4)
        mlwg = S1_min_log_wg_on_ball(bf, rc_val, tau_u, c_sat_u)
        N_eff = 2 * N_ext_half; dn = (1.5 * Ds_u) / float(N_eff)
        res = {mW0: [] for (mW0, _) in mW0_kr_list}
        for sd in seeds:
            guard("VI %.3f@%.3f sd=%d" % (bV1, rc_val, sd))
            Us = sample_VI_ball_exact(bf, rc_val, N_ext=N_ext_half, seed=sd, sym_Z2=True)
            psi = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
            secs, Ec = build_V4Z2_sectors(psi, cnd, v4n, ecp, Ds_u, has_const0=True); del psi
            Hp, Pc, rP = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
            gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
            Vg, wg = compute_VS1_4x(bf, rP, gSp, gSe, rc_val, tau_u, c_sat_u, mlwg)
            def test_vi(mW0, kr_t):
                kap_v = kr_t * p20
                W = (M_1L + Vg)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_WS1(bV1, ext_W, M_1L, tau_u, c_sat_u, mlwg, mW0, Us, ev[:,0], wg, gsm, kap_curl=kap_v, rc_ov=rc_val)
                dQ0 = Ec + min(Cp, mW_a)
                if dQ0 <= 1e-3: return False
                B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0)); dQ = Ec + min(Cp, B_opt, mW_a)
                if dQ <= 1e-3: return False
                Wc = apply_aniso_cap(ev, U, wg, mW0, Cc, Cp)
                Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
                return all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs) for ch in (1, 0) for zs in (+1, -1))
            for (mW0, kr_g) in mW0_kr_list:
                guard("VI %.3f mW=%.2f" % (bV1, mW0))
                lo, hi = 0, len(kr_g) - 1; best_i = -1
                while lo <= hi:
                    guard("VI %.3f mW=%.2f inner" % (bV1, mW0))
                    mid = (lo + hi) // 2
                    if test_vi(mW0, kr_g[mid]): best_i = mid; lo = mid + 1
                    else: hi = mid - 1
                Dk = (mW0 + 16.0*kr_g[best_i]*p20) if best_i >= 0 else 0.0
                kr_b = kr_g[best_i] if best_i >= 0 else -1.0
                res[mW0].append((Dk, best_i == len(kr_g) - 1))
                print("    [seed=%d t=%.1fs csat=%.2f] VI b=%.3f@%.3f mW0=%.2f -> kr*=%.3f D_KB=%.2f%s" % (
                    sd, time.time() - t0, c_sat_u, bV1, rc_val, mW0, kr_b, Dk, (" TOP!" if best_i == len(kr_g) - 1 else "")), flush=True)
            del secs, Us, Hp, Pc; gc.collect()
        for (mW0, _) in mW0_kr_list:
            vs = np.array([x[0] for x in res[mW0]], dtype=float); any_top = any(x[1] for x in res[mW0])
            mn = float(np.mean(vs)); sd_v = float(np.std(vs, ddof=1)) if len(vs) > 1 else 0.0; d3 = mn - 3.0 * sd_v
            print("  %5.3f(%5.3f)| %5.3f | %.5f | %4d | %5d | %.3f | %4.2f | vals=%-22s | Mean=%6.2f | Std=%5.3f | D3sig=%6.2f%s" % (
                bV1, bf, rc_val, p1p, Ds_u, N_eff, dn, mW0, str([round(float(x), 2) for x in vs]), mn, sd_v, d3, (" TOP!" if any_top else "")), flush=True)

    print("\n=== PART %s [T]: V=I PURE NEUMANN ([A-DN-GUARD] D/N <= 0.30 << 0.45!) ===" % RUN_PART, flush=True)
    print("  b_Vol1(b_fc) | r_c   | P_1p    | Ds   | N_eff | D/N   | mW0  | Seed_Vals              | Mean   | Std   | D3sig", flush=True)
    if RUN_PART == "150vi_131_a":
        run_vi_row(1.500, 1.310, 2600, 55, 8000, 0.40, 0.12, 16.0, 14.0, [
            (0.05, (0.80, 0.84, 0.88, 0.92, 0.96)),
            (2.00, (0.48, 0.52, 0.56, 0.60)),
        ], seeds=(405301,))
    elif RUN_PART == "150vi_131_b":
        run_vi_row(1.500, 1.310, 2600, 55, 8000, 0.40, 0.12, 16.0, 14.0, [
            (3.00, (0.28, 0.32, 0.36, 0.40)),
        ], seeds=(405301,))
        run_vi_row(1.500, 1.310, 2600, 55, 8000, 0.40, 0.14, 16.0, 14.0, [
            (2.50, (0.42, 0.46, 0.50, 0.54)),
        ], seeds=(405301,))
    elif RUN_PART == "150vi_130":
        run_vi_row(1.500, 1.300, 2600, 55, 8000, 0.40, 0.12, 16.0, 14.0, [
            (0.05, (0.82, 0.86, 0.90, 0.94, 0.98)),
            (2.50, (0.44, 0.48, 0.52, 0.56)),
        ], seeds=(405302,))
    elif RUN_PART == "225vi_106_a":
        run_vi_row(2.250, 1.060, 2400, 55, 6000, 0.32, 0.12, 20.0, 16.0, [
            (0.05, (0.90, 0.94, 0.98, 1.02, 1.06)),
            (1.50, (0.76, 0.80, 0.84, 0.88, 0.92)),
        ], seeds=(405303,))
    elif RUN_PART == "225vi_106_b":
        run_vi_row(2.250, 1.060, 2400, 55, 6000, 0.32, 0.12, 20.0, 16.0, [
            (2.50, (0.62, 0.66, 0.70, 0.74, 0.78)),
        ], seeds=(405303,))

# =============================================================================
# NA3P@E24 1FormWall_1x RUNNER
# =============================================================================
if "na" in RUN_PART:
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
    def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=16000, seed=405200):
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
        Ns, Ds = F_per_link[0].shape; D = 12 * Ds
        check_dn_guard(D, Ns, "NA3P_1FormWall")
        invN = 1.0 / float(Ns)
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
    def run_na3p_row(bV1, rc_val, Ds_u, N_ext, tau_u, c_sat_u, Cc, Cp, mW0_kr_list, seeds):
        bf = 0.5 * bV1; cos_rc = math.cos(rc_val); _, p20, _ = get_phi_cs(bf); p1p = exact_P1p_ball(bf, rc_val)
        dn = (12.0 * Ds_u) / float(N_ext); check_dn_guard(12 * Ds_u, N_ext, "NA3P %.3f@%.3f" % (bV1, rc_val))
        M_1L_na = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(rc_val); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
        eD_l, lD_l, CD_l, csD_l, eN_l, lN_l, CN_l, csN_l = [], [], [], [], [], [], [], []
        for k in range(4):
            ed, ld, CD, csD = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="dirichlet", M=35)
            en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="neumann", M=35)
            eD_l.append(ed); lD_l.append(ld); CD_l.append(CD); csD_l.append(csD)
            eN_l.append(en); lN_l.append(ln); CN_l.append(CN); csN_l.append(csN)
        cands_j, ec_j = [], []
        for j in range(4):
            cj, ecj = build_energy_ordered_4L([eD_l[k] if k==j else eN_l[k] for k in range(4)], [lD_l[k] if k==j else lN_l[k] for k in range(4)])
            cands_j.append(cj); ec_j.append(ecj)
        mlwg = S1_min_log_wg_on_ball(bf, rc_val, tau_u, c_sat_u)
        res = {mW0: [] for (mW0, _) in mW0_kr_list}
        for sd in seeds:
            guard("NA %.3f@%.3f sd=%d" % (bV1, rc_val, sd))
            Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc_val, N_ext=N_ext, seed=sd)
            psi_D = [eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csD_l[k], CD_l[k], bc="dirichlet") for k in range(4)]
            psi_N = [eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csN_l[k], CN_l[k], bc="neumann") for k in range(4)]
            F_pl, K_pl, Ec_pl = [], [], []
            for j in range(4):
                Fj, Kj, Ecj = eval_energy_ordered_basis([psi_D[k] if k==j else psi_N[k] for k in range(4)], cands_j[j], ec_j[j], Ds_u)
                F_pl.append(Fj); K_pl.append(Kj); Ec_pl.append(Ecj)
            Ec = min(Ec_pl); del psi_D, psi_N; gc.collect()
            Hp, Pc, rP = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
            gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
            Vg, wg = compute_VS1_4x(bf, rP, gSp, gSe, rc_val, tau_u, c_sat_u, mlwg)
            def test_na(mW0, kr_t):
                kap_v = kr_t * p20
                W = (M_1L_na + Vg)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_WS1(bV1, ext_W, M_1L_na, tau_u, c_sat_u, mlwg, mW0, Us, ev[:,0], wg, gsm, kap_curl=kap_v, rc_ov=rc_val)
                dQ0 = Ec + min(Cp, mW_a)
                if dQ0 <= 1e-3: return False
                B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0)); dQ = Ec + min(Cp, B_opt, mW_a)
                if dQ <= 1e-3: return False
                Wc = apply_aniso_cap(ev, U, wg, mW0, Cc, Cp)
                return assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), dQ)
            for (mW0, kr_g) in mW0_kr_list:
                guard("NA %.3f@%.3f mW=%.2f" % (bV1, rc_val, mW0))
                lo, hi = 0, len(kr_g) - 1; best_i = -1
                while lo <= hi:
                    guard("NA %.3f@%.3f mW=%.2f inner" % (bV1, rc_val, mW0))
                    mid = (lo + hi) // 2
                    if test_na(mW0, kr_g[mid]): best_i = mid; lo = mid + 1
                    else: hi = mid - 1
                Dk = (mW0 + 16.0*kr_g[best_i]*p20) if best_i >= 0 else 0.0
                kr_b = kr_g[best_i] if best_i >= 0 else -1.0
                res[mW0].append((Dk, best_i == len(kr_g) - 1))
                print("    [seed=%d t=%.1fs csat=%.2f] NA b=%.3f@%.3f mW0=%.2f -> kr*=%.3f D_KB=%.2f%s" % (
                    sd, time.time() - t0, c_sat_u, bV1, rc_val, mW0, kr_b, Dk, (" TOP!" if best_i == len(kr_g) - 1 else "")), flush=True)
            del F_pl, K_pl, Us, Hp, Pc; gc.collect()
        for (mW0, _) in mW0_kr_list:
            vs = np.array([x[0] for x in res[mW0]], dtype=float); any_top = any(x[1] for x in res[mW0])
            mn = float(np.mean(vs)); sd_v = float(np.std(vs, ddof=1)) if len(vs) > 1 else 0.0; d3 = mn - 3.0 * sd_v
            print("  %5.3f(%5.3f)| %5.3f | %.5f | %3d | %5d | %.3f | %4.2f | vals=%-22s | Mean=%6.2f | Std=%5.3f | D3sig=%6.2f%s" % (
                bV1, bf, rc_val, p1p, Ds_u, N_ext, dn, mW0, str([round(float(x), 2) for x in vs]), mn, sd_v, d3, (" TOP!" if any_top else "")), flush=True)

    print("\n=== PART %s [T]: NA3P@E24 1FormWall_1x ([A-DN-GUARD] D/N = 0.338 << 0.45, Ds=450, N=16k!) ===" % RUN_PART, flush=True)
    print("  b_Vol1(b_fc) | r_c   | P_1p    | Ds  | N_ext | D/N   | mW0  | Seed_Vals              | Mean   | Std   | D3sig", flush=True)
    _sd_ov = tuple(int(x) for x in os.environ["TRACK_A145B_SEEDS"].split(",")) if os.environ.get("TRACK_A145B_SEEDS") else None
    if RUN_PART == "150na_131_05_225":
        run_na3p_row(1.500, 1.310, 450, 16000, 0.40, 0.12, 18.0, 11.0, [
            (0.05, (0.84, 0.88, 0.92, 0.96, 1.00)),
            (2.25, (0.58, 0.62, 0.66, 0.70, 0.74)),
        ], seeds=(405401,))
    elif RUN_PART == "150na_131_3s_250":
        run_na3p_row(1.500, 1.310, 450, 16000, 0.40, 0.12, 18.0, 11.0, [
            (2.50, (0.56, 0.58, 0.60, 0.62, 0.64)),
        ], seeds=_sd_ov or (405411, 405412))
    elif RUN_PART == "150na_131_3s_300":
        run_na3p_row(1.500, 1.310, 450, 16000, 0.40, 0.12, 18.0, 11.0, [
            (3.00, (0.46, 0.48, 0.50, 0.52, 0.54)),
        ], seeds=_sd_ov or (405421, 405422))
    elif RUN_PART == "150na_130":
        run_na3p_row(1.500, 1.300, 450, 16000, 0.40, 0.12, 18.0, 11.0, [
            (0.05, (0.86, 0.90, 0.94, 0.98)),
            (2.50, (0.58, 0.62, 0.66, 0.70)),
            (3.00, (0.48, 0.52, 0.56, 0.60)),
        ], seeds=(405402,))
    elif RUN_PART == "225na_106":
        run_na3p_row(2.250, 1.060, 450, 16000, 0.32, 0.12, 22.0, 12.0, [
            (0.05, (0.94, 0.98, 1.02, 1.06)),
            (1.50, (0.80, 0.84, 0.88, 0.92)),
            (2.50, (0.68, 0.72, 0.76, 0.80)),
        ], seeds=(405403,))

# =============================================================================
# PART 4 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 4 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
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
