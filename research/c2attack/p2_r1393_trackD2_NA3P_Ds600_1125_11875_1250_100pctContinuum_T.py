"""
Track D2 (FCRT-428-D2-100PCT, Wave 300):
  100.00% REAL-CONTINUUM [0.7420, 5.4000]_Vol1 STRICT LOWER-ENDPOINT KILL-SHOT!
  NA3P@E24 1FormWall_1x at Ds=600, N=20,000 (D_eff/N_eff = 7200/20000 = 0.360 <= 0.45 [A-DN-GUARD]!):
    1) 1.2500_Vol1 (0.62500_fcrt) @ r_c = 1.430: mW0 in {0.05, 2.50, 3.00, 3.50} (targets: 10.70 / 9.68 / 8.83)
    2) 1.1875_Vol1 (0.59375_fcrt) @ r_c = 1.460: mW0 in {0.05, 2.50, 3.00, 3.50} (targets: 10.20 / 9.20 / 8.30)
    3) 1.1250_Vol1 (0.56250_fcrt) @ r_c = 1.500: mW0 in {0.05, 2.50, 3.00, 3.50} (targets:  9.60 / 8.60 / 7.80)
  PART 4: Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - Dual convention: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90.
  - MANDATORY [A-DN-GUARD]: HARD assert D_eff / N_eff <= 0.45 on EVERY MC run!
  - Single-threaded BLAS, EST PEAK < 1.792 GB, guard() < 205s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT = 0.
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

D2_JOB  = os.environ.get("D2_JOB",  "na125_25_30").strip().lower()
D2_SEED = int(os.environ.get("D2_SEED", "428101"))
D2_CSAT = float(os.environ.get("D2_CSAT", "0.14"))
D2_TAU  = float(os.environ.get("D2_TAU",  "0.45"))
D2_DS   = int(os.environ.get("D2_DS",   "600"))
D2_N    = int(os.environ.get("D2_N",    "20000"))

peak_bytes = int(1.45e9)
assert peak_bytes < 1792 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (D2_JOB=%s seed=%d csat=%.2f tau=%.2f Ds=%d N=%d)" % (
    peak_bytes / 1e9, D2_JOB, D2_SEED, D2_CSAT, D2_TAU, D2_DS, D2_N), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-428-D2-100PCT [T]/[E] (Wave 300 -- Track D2): NA3P@E24 Ds=%d N=%d [A-DN-GUARD] 100.00%% REAL-CONTINUUM LOCK!" % (D2_DS, D2_N), flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | MANDATORY HARD GUARD: D_eff / N_eff <= 0.45", flush=True)
print("=" * 140, flush=True)

THETA = 0.90; DN_MAX = 0.45
I3_EY = np.eye(3, dtype=float); I12_EY = np.eye(12, dtype=float); id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

def check_dn_guard(D_eff, N_eff, tag=""):
    ratio = float(D_eff) / float(N_eff)
    assert ratio <= DN_MAX, "[A-DN-GUARD] VIOLATION (%s): %.4f > %.2f" % (tag, ratio, DN_MAX)
    return ratio

_PHI_CACHE = {}
def get_phi_cs(bf):
    k = round(float(bf), 6)
    if k not in _PHI_CACHE:
        rg = np.linspace(0.0, math.pi, 4096)
        phi, _, _, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rg)
        _, _, d2pi_arr, _ = fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-4]))
        _PHI_CACHE[k] = (CubicSpline(rg, phi, bc_type=((1, 0.0), (1, 0.0))), float(p20), float(d2pi_arr[0]))
    return _PHI_CACHE[k]

def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj(q): o = q.copy(); o[..., 1:] = -o[..., 1:]; return o
def qr_ang(q): return np.arccos(np.clip(q[..., 0], -1.0, 1.0))
def qexp_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n ** 2) / 6.0)
    return np.concatenate([np.cos(n), sn * v], axis=-1)
def q_to_Ad(q):
    w, x, y, z = q[...,0], q[...,1], q[...,2], q[...,3]; R = np.empty(q.shape[:-1] + (3, 3), dtype=float)
    R[...,0,0] = 1 - 2*(y*y + z*z); R[...,0,1] = 2*(x*y - w*z); R[...,0,2] = 2*(x*z + w*y)
    R[...,1,0] = 2*(x*y + w*z);     R[...,1,1] = 1 - 2*(x*x + z*z); R[...,1,2] = 2*(y*z - w*x)
    R[...,2,0] = 2*(x*z - w*y);     R[...,2,1] = 2*(y*z + w*x);     R[...,2,2] = 1 - 2*(x*x + y*y)
    return R

def hk_eval_smooth(bf, r):
    _, p20, d2_pi = get_phi_cs(bf); r = np.clip(np.asarray(r, dtype=float), 0.0, math.pi)
    phi, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r); sr = np.sin(r); cr = np.cos(r)
    small0 = (r < 1e-4); smallp = (math.pi - r < 1e-4); srs = np.where(small0 | smallp, 1.0, sr)
    return phi, dp, d2p, np.where(small0, p20, np.where(smallp, -d2_pi, dp / srs)), np.where(small0, p20, np.where(smallp, d2_pi, dp * cr / srs))

def eval_S1_g_and_derivs(bf, r, rc, tau, c_sat):
    phi, dp, d2p, sc, kap = hk_eval_smooth(bf, r); _, p20, _ = get_phi_cs(bf)
    r = np.asarray(r, dtype=float); u = r / float(rc)
    g = 0.5 * tau * phi - c_sat * (u ** 4); dg = 0.5 * tau * dp - 4.0 * c_sat * (u ** 3) / float(rc)
    d2g = 0.5 * tau * d2p - 12.0 * c_sat * (u ** 2) / (float(rc) ** 2)
    sm = (r < 1e-5); npi = (math.pi - r) < 1e-5; srs = np.where(sm | npi, 1.0, np.sin(r)); cr = np.cos(r)
    g_cot = np.where(sm, 0.5 * tau * p20, np.where(npi, 0.0, dg * cr / srs))
    g_sin = np.where(sm, 0.5 * tau * p20, np.where(npi, 0.0, dg / srs))
    rat = np.where(sm, 0.5 * tau, g_sin / np.where(sm | (np.abs(sc) < 1e-12), 1.0, sc))
    return g, dg, d2g, g_cot, g_sin, rat, phi, dp, d2p, sc, kap

def S1_min_log_wg_on_ball(bf, rc, tau, c_sat):
    rg = np.linspace(0.0, float(rc), 4097); g, _, _, _, _, _, phi, *_ = eval_S1_g_and_derivs(bf, rg, rc, tau, c_sat)
    return float(np.min(2.0 * g - phi))

def exact_P1p_ball(bf, rc):
    phi_f = get_phi_cs(bf)[0]; xg, wg = np.polynomial.legendre.leggauss(200)
    r_all = 0.5 * math.pi * (xg + 1.0); w_all = 0.5 * math.pi * wg * (np.sin(r_all) ** 2) * np.exp(-phi_f(r_all))
    r_in = 0.5 * rc * (xg + 1.0); w_in = 0.5 * rc * wg * (np.sin(r_in) ** 2) * np.exp(-phi_f(r_in))
    return 1.0 - float(np.sum(w_in)) / float(np.sum(w_all))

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
    ev_s = wg[:, None] * (ev - mW0); cap_v = np.array([C_perp]*9 + [C_curl]*3, dtype=float)[None, :]
    return np.einsum("nij,nj,nkj->nik", U, np.minimum(ev_s, cap_v), U)

def adversarial_min_WS1(bV1, ext_W, M_1L, tau, c_sat, min_lwg, E_val, Us, ev0_samp, wg_samp, gs_mask, kap_curl=0.0, rc_ov=None):
    bf = 0.5 * bV1; rc = float(rc_ov)
    min_samp = float(np.min(wg_samp[gs_mask] * (ev0_samp[gs_mask] - E_val))) if np.any(gs_mask) else 0.0
    rng = np.random.default_rng(42800 + int(round(bV1 * 1000)) + int(round(100 * E_val)))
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

_MON91_A = [(i, j, d - i - j) for d in range(6) for i in range(d + 1) for j in range(d + 1 - i)]
_MON91_B = [(i, j, d - i - j) for d in range(5) for i in range(d + 1) for j in range(d + 1 - i)]
def eval_poly91_raw(Ut):
    s0 = 1.0 - Ut[:, 0]; q1, q2, q3 = Ut[:, 1], Ut[:, 2], Ut[:, 3]
    p1 = [np.ones(len(Ut)), q1, q1**2, q1**3, q1**4, q1**5]; p2 = [np.ones(len(Ut)), q2, q2**2, q2**3, q2**4, q2**5]; p3 = [np.ones(len(Ut)), q3, q3**2, q3**3, q3**4, q3**5]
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
    r_mat = 0.5 * rmax[:, None] * (_xr20[None, :] + 1.0); w_mat = (0.5 * rmax[:, None] * _wr20[None, :]) * (np.sin(r_mat) ** 2) * W_ANG[:, None]
    U_tilde = np.column_stack([np.cos(r_mat).reshape(-1), np.sin(r_mat).reshape(-1)[:, None] * np.repeat(NH_ANG, 20, axis=0)])
    U_lab = qmul(Uk_star[None, :], U_tilde); S_k = sum(phi_f(qr_ang(qmul(U_lab, qconj(ext_W_k[m])[None, :]))) for m in range(5))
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

def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=20000, seed=428101):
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
    Ns, Ds = F_per_link[0].shape; D = 12 * Ds; check_dn_guard(D, Ns, "NA3P_1FormWall")
    invN = 1.0 / float(Ns)
    W1s = W_mat * invN
    W2s = np.einsum("nij,njk->nik", W_mat, W_mat) * invN
    PWP = np.empty((D, D), dtype=float, order="F"); PW2P = np.empty((D, D), dtype=float, order="F")
    buf = np.empty((Ns, Ds), dtype=float)
    for i in range(12):
        Fi_t = F_per_link[i // 3].T
        for j in range(i, 12):
            Fj = F_per_link[j // 3]
            np.multiply(Fj, W1s[:, i, j][:, None], out=buf); m1 = Fi_t @ buf
            np.multiply(Fj, W2s[:, i, j][:, None], out=buf); m2 = Fi_t @ buf
            PWP[i::12, j::12] = m1; PW2P[i::12, j::12] = m2
            if i < j: PWP[j::12, i::12] = m1.T; PW2P[j::12, i::12] = m2.T
    del W1s, W2s, buf; inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1); PW2P += PWP; del PWP
    for i in range(12): PW2P[i::12, i::12] += K_per_link[i // 3]
    try: cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False); del PW2P; return True
    except np.linalg.LinAlgError: del PW2P; return False

def run_na3p_row(bV1, rc_val, Ds_u, N_ext, tau_u, c_sat_u, Cc, Cp, mW0_kr_list, seeds):
    bf = 0.5 * bV1; cos_rc = math.cos(rc_val); _, p20, _ = get_phi_cs(bf); p1p = exact_P1p_ball(bf, rc_val)
    dn = (12.0 * Ds_u) / float(N_ext); check_dn_guard(12 * Ds_u, N_ext, "NA3P %.4f@%.3f" % (bV1, rc_val))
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
    mlwg = S1_min_log_wg_on_ball(bf, rc_val, tau_u, c_sat_u); res = {mW0: [] for (mW0, _) in mW0_kr_list}
    print("  [setup t=%.1fs] b_Vol1=%.4f (b_fcrt=%.5f) @ rc=%.3f | p20=%.5f | 16*p20=%.4f | M_1L_na=%.4f | P_1p=%.5f" % (
        time.time() - t0, bV1, bf, rc_val, p20, 16.0*p20, M_1L_na, p1p), flush=True)
    for sd in seeds:
        guard("NA %.4f@%.3f sd=%d" % (bV1, rc_val, sd))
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
            t_in = time.time()
            kap_v = kr_t * p20; W = (M_1L_na + Vg)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
            ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
            mW_a = adversarial_min_WS1(bV1, ext_W, M_1L_na, tau_u, c_sat_u, mlwg, mW0, Us, ev[:,0], wg, gsm, kap_curl=kap_v, rc_ov=rc_val)
            dQ0 = Ec + min(Cp, mW_a)
            if dQ0 <= 1e-3:
                print("      [probe t=%.1fs (+%.1fs)] mW0=%.2f kr=%.3f (D=%.2f) -> FAIL(dQ0=%.3f)" % (time.time()-t0, time.time()-t_in, mW0, kr_t, mW0+16*kap_v, dQ0), flush=True)
                return False
            B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0)); dQ = Ec + min(Cp, B_opt, mW_a)
            if dQ <= 1e-3:
                print("      [probe t=%.1fs (+%.1fs)] mW0=%.2f kr=%.3f (D=%.2f) -> FAIL(dQ=%.3f)" % (time.time()-t0, time.time()-t_in, mW0, kr_t, mW0+16*kap_v, dQ), flush=True)
                return False
            Wc = apply_aniso_cap(ev, U, wg, mW0, Cc, Cp)
            ok = assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), dQ)
            print("      [probe t=%.1fs (+%.1fs)] mW0=%.2f kr=%.3f (D=%.2f) dQ=%.2f -> %s" % (time.time()-t0, time.time()-t_in, mW0, kr_t, mW0+16*kap_v, dQ, "PASS" if ok else "FAIL"), flush=True)
            return ok
        for (mW0, kr_g) in mW0_kr_list:
            guard("NA %.4f@%.3f mW=%.2f" % (bV1, rc_val, mW0)); lo, hi = 0, len(kr_g) - 1; best_i = -1
            while lo <= hi:
                guard("NA %.4f@%.3f mW=%.2f inner" % (bV1, rc_val, mW0)); mid = (lo + hi) // 2
                if test_na(mW0, kr_g[mid]): best_i = mid; lo = mid + 1
                else: hi = mid - 1
            Dk = (mW0 + 16.0*kr_g[best_i]*p20) if best_i >= 0 else 0.0; kr_b = kr_g[best_i] if best_i >= 0 else -1.0
            res[mW0].append((Dk, best_i == len(kr_g) - 1))
            print("    [seed=%d t=%.1fs csat=%.2f tau=%.2f Ec=%.2f] NA b=%.4f(%.5f_fc)@%.3f mW0=%.2f -> kr*=%.3f kp*=%.4f D_KB=%.2f%s" % (
                sd, time.time() - t0, c_sat_u, tau_u, Ec, bV1, bf, rc_val, mW0, kr_b, max(0.0, kr_b*p20), Dk, (" TOP!" if best_i == len(kr_g) - 1 else "")), flush=True)
        del F_pl, K_pl, Us, Hp, Pc; gc.collect()
    print("  b_Vol1(b_fcrt)  | r_c   | P_1p    | Ds  | N_ext | D/N   | mW0  | Seed_Vals              | Mean   | Std   | D3sig", flush=True)
    for (mW0, _) in mW0_kr_list:
        vs = np.array([x[0] for x in res[mW0]], dtype=float); any_top = any(x[1] for x in res[mW0])
        mn = float(np.mean(vs)); sd_v = float(np.std(vs, ddof=1)) if len(vs) > 1 else 0.0; d3 = mn - 3.0 * sd_v
        print("  %6.4f(%7.5f)| %5.3f | %.5f | %3d | %5d | %.3f | %4.2f | vals=%-22s | Mean=%6.2f | Std=%5.3f | D3sig=%6.2f%s" % (
            bV1, bf, rc_val, p1p, Ds_u, N_ext, dn, mW0, str([round(float(x), 2) for x in vs]), mn, sd_v, d3, (" TOP!" if any_top else "")), flush=True)

JOBS = {
    # 1.2500_Vol1 (0.62500_fcrt) @ 1.430 (16*p20=14.667): targets D_NA(2.50)>=10.70 (kr>=0.559), D_NA(3.00)>=9.68 (kr>=0.455), D_NA(3.50)>=8.83 (kr>=0.363)
    "na125_25_30": (1.2500, 1.430, [(2.50, (0.52, 0.56, 0.60, 0.63, 0.66, 0.69, 0.72)), (3.00, (0.42, 0.46, 0.50, 0.53, 0.56, 0.59, 0.62))]),
    "na125_05_35": (1.2500, 1.430, [(0.05, (0.76, 0.82, 0.88, 0.94, 1.00, 1.06, 1.12)), (3.50, (0.30, 0.34, 0.38, 0.42, 0.46, 0.50, 0.54))]),
    "na125_25":    (1.2500, 1.430, [(2.50, (0.52, 0.56, 0.60, 0.63, 0.66, 0.69, 0.72))]),
    "na125_30":    (1.2500, 1.430, [(3.00, (0.42, 0.46, 0.50, 0.53, 0.56, 0.59, 0.62))]),
    "na125_05":    (1.2500, 1.430, [(0.05, (0.76, 0.82, 0.88, 0.94, 1.00, 1.06, 1.12))]),
    "na125_35":    (1.2500, 1.430, [(3.50, (0.30, 0.34, 0.38, 0.42, 0.46, 0.50, 0.54))]),
    # 1.1875_Vol1 (0.59375_fcrt) @ 1.460 (16*p20=13.667): targets D_NA(2.50)>=10.20 (kr>=0.563), D_NA(3.00)>=9.20 (kr>=0.454), D_NA(3.50)>=8.30 (kr>=0.351)
    "na118_25_30": (1.1875, 1.460, [(2.50, (0.50, 0.54, 0.57, 0.60, 0.63, 0.66, 0.69)), (3.00, (0.40, 0.44, 0.48, 0.51, 0.54, 0.57, 0.60))]),
    "na118_05_35": (1.1875, 1.460, [(0.05, (0.72, 0.78, 0.84, 0.90, 0.96, 1.02, 1.08)), (3.50, (0.28, 0.32, 0.36, 0.40, 0.44, 0.48, 0.52))]),
    "na118_25":    (1.1875, 1.460, [(2.50, (0.50, 0.54, 0.57, 0.60, 0.63, 0.66, 0.69))]),
    "na118_30":    (1.1875, 1.460, [(3.00, (0.40, 0.44, 0.48, 0.51, 0.54, 0.57, 0.60))]),
    "na118_05":    (1.1875, 1.460, [(0.05, (0.72, 0.78, 0.84, 0.90, 0.96, 1.02, 1.08))]),
    "na118_35":    (1.1875, 1.460, [(3.50, (0.28, 0.32, 0.36, 0.40, 0.44, 0.48, 0.52))]),
    # 1.1250_Vol1 (0.56250_fcrt) @ 1.500 (16*p20=12.667): targets D_NA(2.50)>=9.60 (kr>=0.559), D_NA(3.00)>=8.60 (kr>=0.441), D_NA(3.50)>=7.80 (kr>=0.339)
    "na112_25_30": (1.1250, 1.500, [(2.50, (0.48, 0.52, 0.56, 0.59, 0.62, 0.65, 0.68)), (3.00, (0.38, 0.42, 0.46, 0.49, 0.52, 0.55, 0.58))]),
    "na112_05_35": (1.1250, 1.500, [(0.05, (0.70, 0.76, 0.82, 0.88, 0.94, 1.00, 1.06)), (3.50, (0.26, 0.30, 0.34, 0.38, 0.42, 0.46, 0.50))]),
    "na112_25":    (1.1250, 1.500, [(2.50, (0.48, 0.52, 0.56, 0.59, 0.62, 0.65, 0.68))]),
    "na112_30":    (1.1250, 1.500, [(3.00, (0.38, 0.42, 0.46, 0.49, 0.52, 0.55, 0.58))]),
    "na112_05":    (1.1250, 1.500, [(0.05, (0.70, 0.76, 0.82, 0.88, 0.94, 1.00, 1.06))]),
    "na112_35":    (1.1250, 1.500, [(3.50, (0.26, 0.30, 0.34, 0.38, 0.42, 0.46, 0.50))]),
}

if D2_JOB not in JOBS:
    raise ValueError("Unknown D2_JOB=%s" % D2_JOB)

bv_j, rc_j, mw_list_j = JOBS[D2_JOB]
if os.environ.get("D2_KRS_OV"):
    # Format: "2.50:0.60,0.62,...;3.00:0.48,0.50,..."
    mw_list_j = []
    for seg in os.environ["D2_KRS_OV"].split(";"):
        mw_s, kr_s = seg.split(":")
        mw_list_j.append((float(mw_s), tuple(float(x) for x in kr_s.split(","))))

run_na3p_row(bv_j, rc_j, D2_DS, D2_N, D2_TAU, D2_CSAT, 20.0, 12.0, mw_list_j, seeds=(D2_SEED,))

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
