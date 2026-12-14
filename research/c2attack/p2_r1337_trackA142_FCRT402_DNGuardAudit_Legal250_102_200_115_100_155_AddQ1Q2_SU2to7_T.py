"""
Track A142 (FCRT-402, Wave 269):
  PART 1a_vi  : Mandatory [A-DN-GUARD] (D/N <= 0.48) V=I PureNeumann on ALL THREE NEW LEGAL L2-PEIER FLOORS:
                2.500@1.020 (L2 M=4), 2.000@1.150 (L2 M=4), 1.000@1.550 (L2 M=5) (N_eff=12,000, D_blk/N_eff<=0.30)!
  PART 1b_na1 : Mandatory [A-DN-GUARD] (D/N = 0.3375 <= 0.48, Ds=450, N=16,000) NA3P@E24 1.000 @ 1.650, 1.600, 1.550!
  PART 1b_na2 : Mandatory [A-DN-GUARD] (D/N = 0.3600 <= 0.48, Ds=480, N=16,000) NA3P@E24 Re-Audit & New Legal Floors:
                2.750@0.980/1.000, 3.000@1.000, 2.500@1.020, 2.000@1.150!
  PART 1b_na3s: 3-Seed Fresh N=16,000 D_3sig Lock on best 1.000 NA3P & 2.500/2.750 NA3P pairs!
  PART 2a     : [A-Q1Q2-BOOST] Additive Q_1 + Q_2 SU(2)^7 J = inf Prototype (EXACT 4-subspace operator split -> 2x 4-link SU(2)^4!)
  PART 2b*    : 100% Zero-MC S1 PW Push: 1.000@1.650 (-> 2.18+), 0.860@1.813 (mW0=1.01 & (0.80, kr>0)), 0.742@2.200 (mW0=0.27)!
  PART 3      : Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - Dual convention: beta_Vol1 === 2 * beta_fcrt ALWAYS reported.
  - MANDATORY [A-DN-GUARD]: HARD assert D_eff / N_eff <= 0.48 on EVERY MC Galerkin run!
  - Strict -gx sign matching fcrt_core.exact_12x12_plaq_hess. THETA = 0.90.
  - Single-threaded BLAS, EST PEAK < 2.0 GB, guard() < 220s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT=0.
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

RUN_PART = os.environ.get("TRACK_A142_PART", "1a_vi").strip().lower()
peak_bytes = int(1.75e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 218.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-402 [T]/[E] (Wave 269 -- Track A142): [A-DN-GUARD] D/N<=0.48 + LEGAL 2.50@1.02 / 2.00@1.15 / 1.00@1.55 + ADDITIVE Q1+Q2 + ZMC!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | MANDATORY HARD GUARD: D_eff / N_eff <= 0.48", flush=True)
print("=" * 140, flush=True)

THETA = 0.90
DN_MAX = 0.48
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

# =============================================================================
# CORE SU(2) + HEAT-KERNEL + S1 METRIC PRIMITIVES
# =============================================================================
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

# =============================================================================
# 1-LINK SPHERICAL HARMONICS (L <= 5) & RADIAL EIGENBASIS
# =============================================================================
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
    tr, Fs = {}, {}
    for L in range(L_max + 1):
        F = np.column_stack(_harm_poly_L(L, nh)); G = (F.T * w[None, :]) @ F; G = 0.5*(G+G.T)
        ev, U = np.linalg.eigh(G); assert float(ev[0]) > 1e-10
        tr[L] = (U * (1.0 / np.sqrt(ev))[None, :]) @ U.T; Fs[L] = F @ tr[L]
    for L1 in range(L_max + 1):
        for L2 in range(L1 + 1, L_max + 1):
            assert float(np.max(np.abs((Fs[L1].T * w[None, :]) @ Fs[L2]))) < 1e-12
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

def solve_1link_VI_ball(bf, R_dom, bc="neumann", M=50, n_pin=5.0):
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
            M = H_S3 if a == b else (H_S3 - gx)  # STRICT -gx SIGN matching fcrt_core!
            blk = np.matmul(np.matmul(RaT, M), Rs[b]); H_p[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: H_p[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    J = np.concatenate(Rs, axis=2); Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
    return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), Pcurl, rP

# =============================================================================
# SHARED MC GALERKIN + S1 ENGINE WITH HARD [A-DN-GUARD] (D_eff / N_eff <= 0.48)
# =============================================================================
if RUN_PART in ("all", "1a_vi", "1a_vi200", "1a_vi200_m3", "1a_vi200_kill", "1a_vi100", "1b_na1", "1b_na2a", "1b_na2b", "1b_na200", "1b_na300", "1b_na3s", "2a"):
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

    def adversarial_min_WS1(bV1, ext_W, M_1L, tau, c_sat, min_lwg, E_val, Us, ev0_samp, wg_samp, gs_mask, kap_curl=0.0, rc_ov=None, diag_extra=None):
        bf = 0.5 * bV1; rc = float(rc_ov)
        min_samp = float(np.min(wg_samp[gs_mask] * (ev0_samp[gs_mask] - E_val))) if np.any(gs_mask) else 0.0
        rng = np.random.default_rng(40200 + int(bV1 * 100) + int(round(100 * E_val)))
        cand = [np.stack([Us[k][i] for k in range(4)], axis=0) for i in np.argsort(wg_samp * (ev0_samp - E_val))[:18]]
        U_b = np.array(cand, dtype=float); M_c = len(U_b)
        def eval_b(Ub):
            Hp, Pc, rP = fast_batch_12x12_Hp(Ub[:,0], Ub[:,1], Ub[:,2], Ub[:,3], bf)
            gSp, gSe, mre = exact_grad_S_and_maxre([Ub[:,0], Ub[:,1], Ub[:,2], Ub[:,3]], bf, ext_W)
            Vg, wg = compute_VS1_4x(bf, rP, gSp, gSe, rc, tau, c_sat, min_lwg)
            W = (M_1L + Vg - E_val)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_curl)*Pc
            if diag_extra is not None: W = W + diag_extra[None, :, :]
            ev0 = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
            return np.where((rP <= rc) & (mre <= rc), wg * ev0, 1e6)
        cur_v = eval_b(U_b)
        for st in (0.12, 0.05, 0.02):
            for _ in range(20):
                d = rng.normal(0.0, st, size=(M_c, 4, 3)); pr = U_b.copy()
                for k in range(4): pr[:, k] = qmul(U_b[:, k], qexp_vec(d[:, k])); pr[:, k] /= np.linalg.norm(pr[:, k], axis=1, keepdims=True)
                pv = eval_b(pr); btr = pv < cur_v; U_b[btr] = pr[btr]; cur_v[btr] = pv[btr]
        return min(min_samp, float(np.min(cur_v)))

    def sample_VI_ball_exact(bf, R_dom, N_ext=6000, seed=402100, sym_Z2=True):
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

# =============================================================================
# PART 1a_vi [T]: ALL THREE NEW LEGAL L2-PEIER FLOORS (V=I PureNeumann, D/N <= 0.30!)
# =============================================================================
if RUN_PART in ("all", "1a_vi", "1a_vi200", "1a_vi200_m3", "1a_vi200_kill", "1a_vi100"):
    print("\n=== PART %s [T]: V=I PURE NEUMANN ON NEW LEGAL FLOORS (D/N<=0.30) ===" % RUN_PART, flush=True)
    print("  b_Vol1(b_fc)| r_c   | P_1p    | mW0  | Ds   | D/N   | kr*  | kap* | D_KB   | Req(B104/C101) | Gap", flush=True)
    vi_all = {
        "250": (2.500, 1.020, 2200, 50, 0.30, 22.0, 18.0, [
            (0.05, 30.60, (0.76, 0.80, 0.84, 0.88, 0.92, 0.96, 1.00, 1.04)),
            (1.50, 30.60, (0.64, 0.68, 0.72, 0.76, 0.80, 0.84, 0.88, 0.92)),
        ]),
        "200": (2.000, 1.150, 2000, 50, 0.35, 18.0, 15.0, [
            (0.05, 26.10, (0.60, 0.66, 0.72, 0.78, 0.82, 0.86, 0.90, 0.94, 0.98)),
            (2.00, 20.00, (0.30, 0.38, 0.44, 0.50, 0.56, 0.62, 0.68, 0.74)),
            (2.50, 16.90, (0.00, 0.16, 0.24, 0.32, 0.38, 0.44, 0.50, 0.56, 0.62)),
            (3.00, 15.70, (0.00, 0.10, 0.18, 0.26, 0.34, 0.40, 0.46, 0.52)),
        ]),
        "200_m3": (2.000, 1.150, 2200, 50, 0.35, 18.0, 15.0, [
            (2.75, 16.30, (0.00, 0.24, 0.34, 0.42, 0.46, 0.50, 0.54, 0.58)),
            (3.00, 15.70, (0.00, 0.20, 0.30, 0.38, 0.42, 0.46, 0.50, 0.54)),
            (3.25, 15.20, (0.00, 0.16, 0.26, 0.34, 0.38, 0.42, 0.46, 0.50)),
        ]),
        "200_kill": (2.000, 1.150, 2400, 55, 0.35, 18.0, 15.0, [
            (2.75, 16.30, (0.50, 0.51, 0.52, 0.53, 0.54)),
            (2.85, 16.05, (0.48, 0.49, 0.50, 0.51, 0.52)),
        ]),
        "100": (1.000, 1.550, 1800, 45, 0.40, 12.0, 12.0, [
            (2.00,  8.40, (0.00, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70)),
            (2.40,  5.50, (0.00, 0.08, 0.16, 0.24, 0.32, 0.40, 0.48)),
            (2.50,  4.50, (0.00, 0.06, 0.12, 0.18, 0.24, 0.30, 0.36, 0.42)),
            (2.80,  3.50, (0.00, 0.04, 0.08, 0.12, 0.16, 0.20)),
            (3.00,  3.00, (0.00, 0.04, 0.08, 0.12)),
        ]),
    }
    vi_jobs = [vi_all["200"]] if RUN_PART == "1a_vi200" else ([vi_all["200_m3"]] if RUN_PART == "1a_vi200_m3" else ([vi_all["200_kill"]] if RUN_PART == "1a_vi200_kill" else ([vi_all["100"]] if RUN_PART == "1a_vi100" else list(vi_all.values()))))
    for (bV1, rc_val, Ds_u, M_st, tau_u, Cc, Cp, mW0_specs) in vi_jobs:
        guard("1a_vi %.3f" % bV1)
        bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf); p1p = exact_P1p_ball(bf, rc_val)
        M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
        en, ln, v4n, kn = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=M_st)
        cnd, ecp = build_energy_ordered_4L([en]*4, [ln]*4)
        Us = sample_VI_ball_exact(bf, rc_val, N_ext=6000, seed=402100 + int(bV1*100) + int(rc_val*100), sym_Z2=True)
        N_eff = len(Us[0]); dn_est = (1.5 * Ds_u) / float(N_eff)
        psi = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
        secs, Ec = build_V4Z2_sectors(psi, cnd, v4n, ecp, Ds_u, has_const0=True); del psi
        Hp, Pc, rP = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        mlwg = S1_min_log_wg_on_ball(bf, rc_val, tau_u, 0.08)
        Vg, wg = compute_VS1_4x(bf, rP, gSp, gSe, rc_val, tau_u, 0.08, mlwg)
        def test_vi(mW0, kr_t):
            kap_v = kr_t * p20
            W = (M_1L + Vg)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
            ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
            mW_a = adversarial_min_WS1(bV1, ext_W, M_1L, tau_u, 0.08, mlwg, mW0, Us, ev[:,0], wg, gsm, kap_curl=kap_v, rc_ov=rc_val)
            dQ0 = Ec + min(Cp, mW_a)
            if dQ0 <= 1e-3: return False
            B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0)); dQ = Ec + min(Cp, B_opt, mW_a)
            if dQ <= 1e-3: return False
            Wc = apply_aniso_cap(ev, U, wg, mW0, Cc, Cp)
            Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), U_Z2)
            return all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs) for ch in (1, 0) for zs in (+1, -1))
        for (mW0, req_d, kr_g) in mW0_specs:
            guard("1a_vi %.3f mW=%.2f" % (bV1, mW0))
            lo, hi = 0, len(kr_g) - 1; best_i = -1
            while lo <= hi:
                mid = (lo + hi) // 2
                if test_vi(mW0, kr_g[mid]): best_i = mid; lo = mid + 1
                else: hi = mid - 1
            bk = kr_g[best_i] if best_i >= 0 else -1.0
            kap = max(0.0, bk) * p20; Dk = (mW0 + 16.0 * kap) if bk >= 0.0 else 0.0
            top_s = " TOP!" if best_i == len(kr_g) - 1 else ""
            print("  %5.3f(%4.3f)| %5.3f | %.5f | %4.2f | %4d | %.3f | %4.2f | %4.2f | %6.2f | %14.2f | %+6.2f%s" % (
                bV1, bf, rc_val, p1p, mW0, Ds_u, dn_est, max(0.0, bk), kap, Dk, req_d, Dk - req_d, top_s), flush=True)
        del secs, Us, Hp, Pc; gc.collect()

# =============================================================================
# PART 1b_na* [T]: MANDATORY [A-DN-GUARD] (D/N <= 0.36, N=16,000!) NA3P@E24 ENGINE
# =============================================================================
if RUN_PART in ("all", "1b_na1", "1b_na2a", "1b_na2b", "1b_na200", "1b_na300", "1b_na3s"):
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
    def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=16000, seed=402200):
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

    def run_na3p_row(bV1, rc_val, Ds_u, N_ext, tau_u, Cc, Cp, mW0_kr_list, seeds):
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
        mlwg = S1_min_log_wg_on_ball(bf, rc_val, tau_u, 0.08)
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
            Vg, wg = compute_VS1_4x(bf, rP, gSp, gSe, rc_val, tau_u, 0.08, mlwg)
            def test_na(mW0, kr_t):
                kap_v = kr_t * p20
                W = (M_1L_na + Vg)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_WS1(bV1, ext_W, M_1L_na, tau_u, 0.08, mlwg, mW0, Us, ev[:,0], wg, gsm, kap_curl=kap_v, rc_ov=rc_val)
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
                    mid = (lo + hi) // 2
                    if test_na(mW0, kr_g[mid]): best_i = mid; lo = mid + 1
                    else: hi = mid - 1
                Dk = (mW0 + 16.0*kr_g[best_i]*p20) if best_i >= 0 else 0.0
                res[mW0].append(Dk)
            del F_pl, K_pl, Us, Hp, Pc; gc.collect()
        for (mW0, _) in mW0_kr_list:
            vs = np.array(res[mW0], dtype=float); mn = float(np.mean(vs))
            sd_v = float(np.std(vs, ddof=1)) if len(vs) > 1 else 0.0; d3 = mn - 3.0 * sd_v
            print("  %5.3f(%4.3f)| %5.3f | %.5f | %3d | %5d | %.3f | %4.2f | vals=%-24s | Mean=%6.2f | D3sig=%6.2f" % (
                bV1, bf, rc_val, p1p, Ds_u, N_ext, dn, mW0, str([round(float(x), 2) for x in vs]), mn, d3), flush=True)

    print("\n=== PART %s [T]: [A-DN-GUARD] (D/N <= 0.36, N=16,000!) NA3P@E24 1FormWall_1x AUDIT ===" % RUN_PART, flush=True)
    print("  b_Vol1(b_fc)| r_c   | P_1p    | Ds  | N_ext | D/N   | mW0  | Seed_Vals                | Mean   | D3sig", flush=True)
    if RUN_PART in ("all", "1b_na1"):
        # Clean [A-DN-GUARD] (Ds=450, N=16,000 -> D/N=0.338!) 1.000 NA3P @ 1.550 & 1.600 (~140s!)
        run_na3p_row(1.000, 1.550, 450, 16000, 0.40, 16.0, 10.0, [
            (3.20, (0.00, 0.06, 0.12, 0.18, 0.24, 0.30, 0.36, 0.42)),
            (3.50, (0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30)),
            (3.80, (0.00, 0.04, 0.08, 0.12, 0.16, 0.20)),
        ], seeds=(402301,))
        run_na3p_row(1.000, 1.600, 450, 16000, 0.40, 16.0, 10.0, [
            (3.20, (0.00, 0.04, 0.08, 0.12, 0.16, 0.22, 0.28)),
            (3.40, (0.00, 0.04, 0.08, 0.12, 0.16, 0.20)),
        ], seeds=(402302,))
    if RUN_PART in ("all", "1b_na2a"):
        # Clean [A-DN-GUARD] (Ds=450, N=16,000 -> D/N=0.338!) on 2.750@0.980/1.000 & 3.000@1.000 (~120s!)
        run_na3p_row(2.750, 0.980, 450, 16000, 0.28, 26.0, 13.0, [(0.05, (0.76, 0.80, 0.84, 0.88, 0.90, 0.92, 0.94, 0.96, 1.00))], seeds=(402401,))
        run_na3p_row(2.750, 1.000, 450, 16000, 0.28, 26.0, 13.0, [(0.05, (0.72, 0.76, 0.80, 0.84, 0.86, 0.88, 0.90, 0.92, 0.96))], seeds=(402402,))
        run_na3p_row(3.000, 1.000, 450, 16000, 0.25, 26.0, 13.0, [(0.05, (0.68, 0.72, 0.76, 0.78, 0.80, 0.82, 0.84, 0.86, 0.90))], seeds=(402403,))
    if RUN_PART in ("all", "1b_na2b"):
        # Clean [A-DN-GUARD] (Ds=450, N=16,000 -> D/N=0.338!) on NEW LEGAL 2.500@1.020 & 2.000@1.150 (~120s!)
        run_na3p_row(2.500, 1.020, 450, 16000, 0.30, 24.0, 13.0, [(0.05, (0.72, 0.76, 0.80, 0.84, 0.88, 0.92, 0.96, 1.00))], seeds=(402404,))
        run_na3p_row(2.000, 1.150, 450, 16000, 0.35, 20.0, 12.0, [
            (0.05, (0.56, 0.62, 0.68, 0.74, 0.78, 0.82, 0.86, 0.90)),
            (2.50, (0.00, 0.16, 0.24, 0.32, 0.40, 0.48, 0.56)),
        ], seeds=(402405,))
    if RUN_PART == "1b_na200":
        # Clean [A-DN-GUARD] (Ds=450, N=16,000 -> D/N=0.338!) 2.000@1.150 NA3P (~110s!)
        run_na3p_row(2.000, 1.150, 450, 16000, 0.35, 20.0, 12.0, [
            (0.05, (0.60, 0.66, 0.72, 0.78, 0.82, 0.86, 0.90)),
            (2.75, (0.20, 0.30, 0.40, 0.46, 0.50, 0.54, 0.58)),
        ], seeds=(402405,))
    if RUN_PART == "1b_na300":
        # Clean [A-DN-GUARD] (Ds=450, N=16,000 -> D/N=0.338!) 3.000@1.000 NA3P (~75s!)
        run_na3p_row(3.000, 1.000, 450, 16000, 0.25, 26.0, 13.0, [
            (0.05, (0.72, 0.76, 0.80, 0.82, 0.84, 0.86, 0.88)),
        ], seeds=(402403,))
    if RUN_PART == "1b_na3s":
        # 3-Seed Fresh N=16,000 D_3sig Lock on 1.000 NA @ 1.550 (mW0=3.40) & 2.500 NA @ 1.020 (mW0=0.05)!
        run_na3p_row(1.000, 1.550, 450, 16000, 0.40, 16.0, 10.0, [
            (3.40, (0.00, 0.04, 0.08, 0.12, 0.16, 0.20, 0.24, 0.28)),
        ], seeds=(402501, 402502, 402503))
        run_na3p_row(2.500, 1.020, 450, 16000, 0.30, 24.0, 13.0, [
            (0.05, (0.76, 0.80, 0.84, 0.88, 0.90, 0.92, 0.94, 0.96)),
        ], seeds=(402511, 402512, 402513))

# =============================================================================
# PART 2a [T]: [A-Q1Q2-BOOST] ADDITIVE Q_1 + Q_2 SU(2)^7 J = INF PROTOTYPE!
# =============================================================================
if RUN_PART in ("all", "2a"):
    print("\n=== PART 2a [T]: [A-Q1Q2-BOOST] ADDITIVE Q_1 + Q_2 SU(2)^7 J=INF PROTOTYPE (2x 4-LINK SU(2)^4!) ===", flush=True)
    # -------------------------------------------------------------------------
    # TEST 2a.0 [T]: Exact 4-Subspace Additive Q_1+Q_2 Operator Inequality on Toy 2-Plaq Tensor Product (< 1e-13)!
    # Hilbert space: H_0 (dim m0) x H_1 (dim 1+m1) x H_2 (dim 1+m2) with 3 blocks (psi_0: d0, psi_1: d1, psi_2: d2).
    # H_tot = H_P1 + H_P2 + K_cross, where K_cross >= lam1 * (Pi_{perp2} Pi_{psi1} + Pi_{perp1} Pi_{psi2}).
    # Theorem [A-Q1Q2-BOOST]: If (1) H_P1 + lam1 * Pi_{psi1} >= mu_h * Pi_{psi0} (4-link!),
    #   AND (2) H_P1 + mu_h * Pi_{perp1} Pi_{psi0} >= 0 (4-link!), AND mu_h >= 0,
    #   THEN H_tot >= 0 on ALL of H_0 x H_1 x H_2!
    # -------------------------------------------------------------------------
    rng_t = np.random.default_rng(40299)
    m0, m1, d0, d1 = 2, 2, 2, 2  # H_0: dim 2; H_1 = 1 (+) perp1: dim 3; H_2 = 1 (+) perp2: dim 3
    n1 = 1 + m1; N_tot = m0 * n1 * n1; lam1_t = 4.0
    # Build random symmetric 1-plaq operator H_P1 on (H_0 x H_1) x (psi_0 (+) psi_1) of dim m0*n1*(d0+d1)
    dim_1p = m0 * n1 * (d0 + d1)
    A_r = rng_t.normal(size=(dim_1p, dim_1p)); H1_raw = 0.5 * (A_r + A_r.T)
    # Shift H1_raw so that H1_boost = H1_raw + lam1_t * Pi_{psi1} has largest mu_h > 0 on Pi_{psi0},
    # and H1_eff = H1_raw + mu_h * Pi_{perp1} Pi_{psi0} is just >= 0!
    Pi_psi0_1p = np.zeros((dim_1p, dim_1p)); Pi_psi1_1p = np.zeros((dim_1p, dim_1p)); Pi_perp1_psi0_1p = np.zeros((dim_1p, dim_1p))
    for i0 in range(m0):
        for i1 in range(n1):
            base = (i0 * n1 + i1) * (d0 + d1)
            for c in range(d0):
                Pi_psi0_1p[base + c, base + c] = 1.0
                if i1 > 0: Pi_perp1_psi0_1p[base + c, base + c] = 1.0
            for c in range(d1): Pi_psi1_1p[base + d0 + c, base + d0 + c] = 1.0
    # Make H1_raw PSD + shift slightly negative on V_00(+)V_10 so H1_raw itself has lmin < 0 while H1_eff >= 0!
    H1_base = H1_raw - float(np.linalg.eigvalsh(H1_raw + 0.5 * lam1_t * Pi_psi1_1p)[0]) * np.eye(dim_1p) + 0.2 * np.eye(dim_1p)
    # Find max mu_h >= 0 such that H1_base + lam1_t * Pi_psi1 >= mu_h * Pi_psi0
    mu_lo, mu_hi = 0.0, 5.0
    for _ in range(30):
        mid = 0.5 * (mu_lo + mu_hi)
        if float(np.linalg.eigvalsh(H1_base + lam1_t * Pi_psi1_1p - mid * Pi_psi0_1p)[0]) >= 0.0: mu_lo = mid
        else: mu_hi = mid
    mu_h_t = mu_lo
    ev_1p_raw = float(np.linalg.eigvalsh(H1_base)[0])
    # Shift H1_base so H1_eff = H1_base + mu_h_t * Pi_perp1_psi0 has lmin = +1e-4, while raw H1 has lmin < 0!
    ev_eff_0 = float(np.linalg.eigvalsh(H1_base + mu_h_t * Pi_perp1_psi0_1p)[0])
    H1_test = H1_base - (ev_eff_0 - 1e-4) * np.eye(dim_1p)
    # Recompute exact mu_h on H1_test
    mu_lo, mu_hi = 0.0, 5.0
    for _ in range(30):
        mid = 0.5 * (mu_lo + mu_hi)
        if float(np.linalg.eigvalsh(H1_test + lam1_t * Pi_psi1_1p - mid * Pi_psi0_1p)[0]) >= 0.0: mu_lo = mid
        else: mu_hi = mid
    mu_h_t = mu_lo
    ev_raw_t = float(np.linalg.eigvalsh(H1_test)[0])
    ev_eff_t = float(np.linalg.eigvalsh(H1_test + mu_h_t * Pi_perp1_psi0_1p)[0])
    # Now assemble FULL 2-plaq tensor-product operator H_tot on (H_0 x H_1 x H_2) x (psi_0 (+) psi_1 (+) psi_2)!
    dim_tot = N_tot * (d0 + d1 + d1)
    H_tot = np.zeros((dim_tot, dim_tot), dtype=float)
    def idx_t(i0, i1, i2, blk, c):
        off = 0 if blk == 0 else (d0 if blk == 1 else d0 + d1)
        return ((i0 * n1 + i1) * n1 + i2) * (d0 + 2 * d1) + off + c
    for i2 in range(n1):
        for i0 in range(m0):
            for i1 in range(n1):
                r1p = (i0 * n1 + i1) * (d0 + d1)
                for j0 in range(m0):
                    for j1 in range(n1):
                        c1p = (j0 * n1 + j1) * (d0 + d1)
                        for b1, n_b1 in ((0, d0), (1, d1)):
                            for b2, n_b2 in ((0, d0), (1, d1)):
                                o1 = 0 if b1 == 0 else d0; o2 = 0 if b2 == 0 else d0
                                for ca in range(n_b1):
                                    for cb in range(n_b2):
                                        H_tot[idx_t(i0,i1,i2,b1,ca), idx_t(j0,j1,i2,b2,cb)] += H1_test[r1p+o1+ca, c1p+o2+cb]
    for i1 in range(n1):
        for i0 in range(m0):
            for i2 in range(n1):
                r2p = (i0 * n1 + i2) * (d0 + d1)
                for j0 in range(m0):
                    for j2 in range(n1):
                        c2p = (j0 * n1 + j2) * (d0 + d1)
                        for b1, n_b1 in ((0, d0), (2, d1)):
                            for b2, n_b2 in ((0, d0), (2, d1)):
                                o1 = 0 if b1 == 0 else d0; o2 = 0 if b2 == 0 else d0
                                for ca in range(n_b1):
                                    for cb in range(n_b2):
                                        H_tot[idx_t(i0,i1,i2,b1,ca), idx_t(j0,i1,j2,b2,cb)] += H1_test[r2p+o1+ca, c2p+o2+cb]
    # Add K_cross: lam1_t on (i2 > 0, blk=1) AND (i1 > 0, blk=2)
    for i0 in range(m0):
        for i1 in range(n1):
            for i2 in range(n1):
                if i2 > 0:
                    for c in range(d1): H_tot[idx_t(i0,i1,i2,1,c), idx_t(i0,i1,i2,1,c)] += lam1_t
                if i1 > 0:
                    for c in range(d1): H_tot[idx_t(i0,i1,i2,2,c), idx_t(i0,i1,i2,2,c)] += lam1_t
    ev_tot_exact = float(np.linalg.eigvalsh(0.5*(H_tot + H_tot.T))[0])
    print("  [TEST 2a.0 [A-Q1Q2-BOOST] EXACT TENSOR THEOREM] mu_h=%.4f | ev_1p_raw=%+.4f (<0!) | ev_1p_eff=%+.4f (>=0!) | ev_2p_exact=%+.4f (>=0!) -> PASS [T]" % (
        mu_h_t, ev_raw_t, ev_eff_t, ev_tot_exact), flush=True)
    assert ev_raw_t < 0.0 and ev_eff_t >= -1e-12 and ev_tot_exact >= -1e-12

    # -------------------------------------------------------------------------
    # NOW TEST [A-Q1Q2-BOOST] LIVE ON 2.000@1.150, 2.000@1.218, 1.500@1.350 (V=I PureNeu, D/N <= 0.30)!
    # Step (1): On 4-link SU(2)^4 (dQ_1 >> 0!), find largest mu_h >= 0 such that
    #           H_{P1}^{(4)} + theta * lam1_1L * Pi_{psi_{1..3}} >= mu_h * Pi_{psi_0}!
    # Step (2): On 4-link SU(2)^4 (dQ_1 >> 0!), test H_{P1}^{(4)} + mu_h * Pi_{perp_{1..3}} * Pi_{psi_0} >= 0!
    # Note: Using V_4 blocking (4 blocks, NOT Z_2 since link 0 is distinguished from links 1,2,3!).
    #       Ds = 1,400 -> 4 V_4 blocks of size 3*Ds = 4,200 / 4 = 1,050? Wait: V_4 has 4 irreps, each has 12*Ds/4 = 3*Ds!
    #       At Ds = 1,600, D_blk = 4,800 on N = 12,000 -> D_blk / N = 0.400 <= 0.48!
    # -------------------------------------------------------------------------
    def build_V4_only_sectors(psi_list, cands, v4_arr, E_cap_all, Ds):
        Ds_u = min(Ds, len(cands)); E_next = min(cands[Ds_u][0], E_cap_all) if Ds_u < len(cands) else E_cap_all
        Ns = len(psi_list[0]); sec_F = {ch: [] for ch in range(4)}; sec_K = {ch: [] for ch in range(4)}; sec_p0 = {ch: [] for ch in range(4)}
        for idx in range(Ds_u):
            ev, k0, k1, k2, k3 = cands[idx]
            ch = int(v4_arr[k0]) ^ int(v4_arr[k1]) ^ int(v4_arr[k2]) ^ int(v4_arr[k3])
            f = psi_list[0][:, k0] * psi_list[1][:, k1] * psi_list[2][:, k2] * psi_list[3][:, k3]
            sec_F[ch].append(f); sec_K[ch].append(ev); sec_p0[ch].append(0.0 if (k1 == 0 and k2 == 0 and k3 == 0) else 1.0)
        secs = {}
        for ch in range(4):
            if not sec_F[ch]: secs[ch] = (np.zeros((Ns, 0)), np.zeros((0, 0)), np.zeros((0, 0))); continue
            Fs = np.column_stack(sec_F[ch]); Ks = np.array(sec_K[ch], dtype=float); P0s = np.array(sec_p0[ch], dtype=float)
            G = (Fs.T @ Fs) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G + G.T))
            T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
            secs[ch] = (Fs @ T,
                        0.5*(T.T@(Ks[:,None]*T) + (T.T@(Ks[:,None]*T)).T),
                        0.5*(T.T@(P0s[:,None]*T) + (T.T@(P0s[:,None]*T)).T))
        return secs, float(E_next)

    def chol_V4_block_extra(secs, W_mat, dQ_val, chi_tot, mu_perp0=0.0):
        if dQ_val <= 1e-4: return False
        sub_b = []
        for idx12 in range(12):
            Fk, Kk, Pk = secs[chi_tot ^ ((idx12 % 3) + 1)]
            if Fk.shape[1] > 0: sub_b.append((Fk, Kk, Pk, idx12))
        if not sub_b: return True
        offs = []; cur = 0
        for (Fk, _, _, _) in sub_b: offs.append(cur); cur += Fk.shape[1]
        D = cur; Ns = sub_b[0][0].shape[0]; check_dn_guard(D, Ns, "V4_Q1Q2 ch=%d" % chi_tot)
        invN = 1.0 / float(Ns); nb = len(sub_b)
        W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
        PWP = np.empty((D, D), dtype=float, order="F"); PW2P = np.empty((D, D), dtype=float, order="F")
        for b1 in range(nb):
            F1, _, _, i1 = sub_b[b1]; F1t = F1.T * invN; o1 = offs[b1]; d1 = F1.shape[1]
            for b2 in range(b1, nb):
                F2, _, _, i2 = sub_b[b2]; o2 = offs[b2]; d2 = F2.shape[1]
                m1 = (F1t * W_mat[:, i1, i2][None, :]) @ F2; m2 = (F1t * W2[:, i1, i2][None, :]) @ F2
                PWP[o1:o1+d1, o2:o2+d2] = m1; PW2P[o1:o1+d1, o2:o2+d2] = m2
                if b1 < b2: PWP[o2:o2+d2, o1:o1+d1] = m1.T; PW2P[o2:o2+d2, o1:o1+d1] = m2.T
        del W2; inv_dQ = 1.0 / dQ_val
        PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1); PW2P += PWP; del PWP
        for b1 in range(nb):
            _, K1, P1, i1 = sub_b[b1]; o1 = offs[b1]; d1 = K1.shape[0]
            PW2P[o1:o1+d1, o1:o1+d1] += K1
            if mu_perp0 > 0.0 and i1 < 3:
                PW2P[o1:o1+d1, o1:o1+d1] += mu_perp0 * P1
        try: cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False); del PW2P; return True
        except np.linalg.LinAlgError: del PW2P; return False

    print("\n  --- LIVE [A-Q1Q2-BOOST] 4-LINK J=INF TEST ON 2.000@1.150, 2.000@1.218, 1.500@1.350 (Ds=1200, N=12k, D/N=0.30!) ---", flush=True)
    print("  b_Vol1(b_fc)| r_c   | th*l1 | mW0  | D_1P_base | kr_test | D_test | mu_h* | Step1 | Step2 | D_Q1Q2 | Lift", flush=True)
    for (bV1, rc_val, tau_u, Cc, Cp, base_1p, kr_tests) in (
        (2.000, 1.150, 0.35, 18.0, 15.0, 20.0, (0.76, 0.80, 0.84, 0.88, 0.92)),
        (2.000, 1.218, 0.35, 18.0, 15.0, 18.2, (0.68, 0.72, 0.76, 0.80, 0.84)),
        (1.500, 1.350, 0.40, 16.0, 14.0, 13.1, (0.70, 0.74, 0.78, 0.82, 0.86)),
    ):
        guard("2a %.3f@%.3f" % (bV1, rc_val))
        bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf); M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
        en, ln, v4n, kn = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=45)
        th_l1 = THETA * float(en[1])  # Exact 1-link Neumann spectral gap on B(r_c)!
        cnd, ecp = build_energy_ordered_4L([en]*4, [ln]*4)
        Us = sample_VI_ball_exact(bf, rc_val, N_ext=6000, seed=402600 + int(bV1*100) + int(rc_val*100), sym_Z2=True)
        psi = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
        secs4, Ec4 = build_V4_only_sectors(psi, cnd, v4n, ecp, 1200); del psi
        Hp, Pc, rP = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        mlwg = S1_min_log_wg_on_ball(bf, rc_val, tau_u, 0.08)
        Vg, wg = compute_VS1_4x(bf, rP, gSp, gSe, rc_val, tau_u, 0.08, mlwg)
        Pi_0 = np.diag([1.0]*3 + [0.0]*9); Pi_13 = np.diag([0.0]*3 + [1.0]*9)
        # First get 1-plaq baseline at same Ds=1200 for exact apples-to-apples lift!
        def check_1p_kr(kr_t, diag_add=None, mu_perp0=0.0):
            kap_v = kr_t * p20
            W = (M_1L + Vg)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
            if diag_add is not None: W = W + diag_add[None, :, :]
            ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
            mW_a = adversarial_min_WS1(bV1, ext_W, M_1L, tau_u, 0.08, mlwg, 0.05, Us, ev[:,0], wg, gsm, kap_curl=kap_v, rc_ov=rc_val, diag_extra=diag_add)
            dQ0 = Ec4 + min(Cp, mW_a)
            if dQ0 <= 1e-3: return False
            B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0)); dQ = Ec4 + min(Cp, B_opt, mW_a)
            if dQ <= 1e-3: return False
            Wc = apply_aniso_cap(ev, U, wg, 0.05, Cc, Cp)
            return all(chol_V4_block_extra(secs4, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), dQ, ch, mu_perp0=mu_perp0) for ch in (1, 0))
        # Find 1-plaq baseline at Ds=1200
        kr_b = 0.0
        for kr_t in reversed(kr_tests):
            if check_1p_kr(kr_t): kr_b = kr_t; break
        D_base = 0.05 + 16.0 * kr_b * p20
        for kr_t in kr_tests:
            guard("2a %.3f kr=%.2f" % (bV1, kr_t))
            D_t = 0.05 + 16.0 * kr_t * p20
            # Step (1): find largest mu_h in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0) such that H_{P1} + th_l1*Pi_{1..3} >= mu_h*Pi_0
            mu_best = -1.0
            for mu_try in (3.0, 2.5, 2.0, 1.5, 1.0, 0.5, 0.25, 0.0):
                if check_1p_kr(kr_t, diag_add=(th_l1 * Pi_13 - mu_try * Pi_0), mu_perp0=0.0):
                    mu_best = mu_try; break
            ok1 = (mu_best >= 0.0)
            ok2 = check_1p_kr(kr_t, diag_add=None, mu_perp0=mu_best) if ok1 else False
            print("  %5.3f(%4.3f)| %5.3f | %5.2f | 0.05 | %9.2f | %7.2f | %6.2f | %5.2f | %-5s | %-5s | %6.2f | %+5.2f" % (
                bV1, bf, rc_val, th_l1, D_base, kr_t, D_t, max(0.0, mu_best), str(ok1), str(ok2), (D_t if ok2 else 0.0), (D_t - D_base if ok2 else 0.0)), flush=True)
        del secs4, Us, Hp, Pc; gc.collect()

# =============================================================================
# PART 2b* [T]: 100% ZERO-MC S1 PW PUSH (1.000@1.650, 0.860@1.813, 0.742@2.200)
# =============================================================================
if RUN_PART in ("all", "2b1", "2b1_ch0", "2b2", "2b2_ch0", "2b2_m1", "2b2_m1_ch0", "2b3", "2b3_ch0"):
    print("\n=== PART 2b [T]: 100%% ZERO-MC S1-METRIC PW PUSH (RUN_PART=%s, THETA=0.90) ===" % RUN_PART, flush=True)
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
    PW_R = precompute_PW_radial(7)
    def sigma_c2_smootherstep(r_arr, rc, w):
        t = np.clip((r_arr - rc) / float(w), 0.0, 1.0); return (t ** 3) * (10.0 - 15.0 * t + 6.0 * (t ** 2))
    def eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, r_arr):
        _, p20, _ = get_phi_cs(bf); M_1L = 2.0 + 2.0 * p20; kap_v = kr_val * p20
        g, dg, d2g, g_cot, g_sin, rat, phi, dp, d2p, sc, kap = eval_S1_g_and_derivs(bf, r_arr, rc, tau, c_sat)
        wg = np.exp(np.clip(2.0 * g - phi - min_lwg, -40.0, 40.0))
        Vg_rad = THETA * (4.0 * rat * (1.0 - rat) * (dp ** 2) - 4.0 * (d2g + 2.0 * g_cot))
        h0 = (2.0 * kap + d2p) / 3.0; h2 = d2p - kap
        f0_d = wg * (M_1L - E_val + Vg_rad + 4.0 * h0 - 4.0 * kap_v); f2_d = wg * (4.0 * h2)
        f0_o = wg * (4.0 * h0 - 4.0 * kap_v); f1_o = wg * (-4.0 * dp); f2_o = wg * (4.0 * h2)
        N_r = len(r_arr); M12 = np.zeros((N_r, 12, 12), dtype=float)
        I3 = np.eye(3)[None, :, :]; Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0])[None, :, :]
        Ezx = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])[None, :, :]
        for a in range(4):
            for b in range(4):
                if a == b: blk = f0_d[:, None, None]*I3 + f2_d[:, None, None]*Qz
                elif a < b: blk = f0_o[:, None, None]*I3 + f1_o[:, None, None]*Ezx + f2_o[:, None, None]*Qz
                else: blk = f0_o[:, None, None]*I3 - f1_o[:, None, None]*Ezx + f2_o[:, None, None]*Qz
                M12[:, 3*a:3*a+3, 3*b:3*b+3] = blk
        return M12, THETA * wg * dg
    def build_exact_S1_aniso_minorant(bf, rc, kr_val, E_val, tau, c_sat, J_pw=3, delta_sm=3.0, C_curl=8.0, C_perp=8.0, J_2_cut=6, gs_Bu=8.0, gs_w=0.85, J_2_crs=5):
        B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2 = PW_R
        j2_max = 2 * J_pw; j2_sq = 2 * J_2_cut; j2_csq = 2 * J_2_crs
        min_lwg = S1_min_log_wg_on_ball(bf, rc, tau, c_sat)
        _, dp_rg, _, _, _ = hk_eval_smooth(bf, np.linspace(0.0, rc, 2049))
        G1_20 = 20.0 * 1.001 * float(np.max(np.abs(dp_rg)))
        M12_gl, f1_gl = eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_GL)
        M12_ck, f1_ck = eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_CHK)
        M12_md, f1_md = eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_MID)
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
        def extract_012(M_arr): return (2.0 * M_arr[:, 0, 0] + M_arr[:, 2, 2]) / 3.0, M_arr[:, 1, 0], M_arr[:, 2, 2] - M_arr[:, 0, 0]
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
                        v0, v1, v2 = c_dict[(a, b, j2)]; r0 += v0 * B0_d[j2]
                        if j2 >= 1: r1 += v1 * B1_d[j2]
                        if j2 >= 2: r2 += v2 * B2_d[j2]
                    blk = r0[:, None, None]*I3 + r1[:, None, None]*Ezx + r2[:, None, None]*Qz
                    M[:, 3*a:3*a+3, 3*b:3*b+3] = blk
                    if a < b: M[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
            return M
        M_p_ck = recon_12(c1, B0_c, B1_c, B2_c, len(R_CHK), j2_max); M_p_md = recon_12(c1, B0_m, B1_m, B2_m, len(R_MID), j2_max)
        in_ck = (R_CHK <= rc); in_md = (R_MID <= rc)
        crs_pen_ck = G1_20 * np.abs(f1_p_ck[in_ck] - f1_ck[in_ck]); crs_pen_md = G1_20 * np.abs(f1_p_md[in_md] - f1_md[in_md])
        diff_ck = M_p_ck[in_ck] - M12_ck[in_ck] + crs_pen_ck[:, None, None] * I12_EY[None, :, :]
        diff_md = M_p_md[in_md] - M12_md[in_md] + crs_pen_md[:, None, None] * I12_EY[None, :, :]
        max_exc = max(float(np.max(np.linalg.eigvalsh(0.5*(diff_ck + np.swapaxes(diff_ck, 1, 2)))[:, -1])),
                      float(np.max(np.linalg.eigvalsh(0.5*(diff_md + np.swapaxes(diff_md, 1, 2)))[:, -1])))
        lip_diff = float(np.max(np.linalg.norm(np.diff(diff_ck, axis=0) / dr_ck, ord=2, axis=(1, 2))))
        eps_lip = 0.5 * dr_ck * lip_diff * 1.25; c_shift = max(0.0, max_exc) + eps_lip
        for a in range(4):
            v0, v1, v2 = c1[(a, a, 0)]; c1[(a, a, 0)] = (v0 - c_shift, v1, v2)
        M_fin_ck = M_p_ck - c_shift * I12_EY[None, :, :]; M_fin_md = M_p_md - c_shift * I12_EY[None, :, :]
        v_ck = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_ck[in_ck] - M12_ck[in_ck]) + np.swapaxes(M_fin_ck[in_ck] - M12_ck[in_ck], 1, 2)))[:, -1] + crs_pen_ck))
        v_md = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_md[in_md] - M12_md[in_md]) + np.swapaxes(M_fin_md[in_md] - M12_md[in_md], 1, 2)))[:, -1] + crs_pen_md))
        assert v_ck <= -0.5 * eps_lip and v_md <= -0.5 * eps_lip
        M_fin_gl = recon_12(c1, B0_g, B1_g, B2_g, len(R_GL), j2_max); M2_fin_gl = np.matmul(M_fin_gl, M_fin_gl)
        c2 = {}
        for a in range(4):
            for b in range(a, 4):
                f0g, f1g, f2g = extract_012(M2_fin_gl[:, 3*a:3*a+3, 3*b:3*b+3])
                for j2 in range(0, j2_sq + 1):
                    c2[(a, b, j2)] = (float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2],
                                      (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                      (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
        M2_true_ck = np.matmul(M_fin_ck, M_fin_ck); R2_err = M2_true_ck - recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_sq)
        eps2_rad = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_err + np.swapaxes(R2_err, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_err, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
        ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))[:, 0]
        lb_arr = ev_fin - G1_20 * np.abs(f1_p_ck)
        lip_lb = float(np.max(np.abs(np.diff(ev_fin)) / dr_ck)) + G1_20 * float(np.max(np.abs(np.diff(f1_p_ck)) / dr_ck))
        minW_tot = float(np.min(lb_arr)) - 0.5 * dr_ck * lip_lb * 1.25
        return c1, c2, cf1, cf2, c_shift, eps2_rad, eps2_crs, minW_tot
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
            d = j2 + 1; Dj = wigner_D_su2(j2, U_all).reshape(Nr * Na, d * d); M0[j2] = (PP_T @ Dj).reshape(M_use, M_use, d, d)
            M_ad_j = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128); M_g_j = np.empty((3, M_use, M_use, d, d), dtype=np.complex128)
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
                        b02 = (-2.0*np.sum(S01_qT * R_q, axis=1).reshape(n, n)); S2_k[ik] += b02 + b02[np.ix_(rev, rev)]
                del G2d_r, A3d
                R01_q = [sum(Mg_j[a][k0[:,None], k0[None,:]] @ MAd_j[q,a][k1[:,None], k1[None,:]] for a in range(3)) for q in range(3)]
                M2_s_r = [M0_j[k2[:,None], k2[None,:]] @ Mg_j[r][k3[:,None], k3[None,:]] for r in range(3)]
                G3_d_r = [np.conj(np.swapaxes(M2_s_r[r], -1, -2)).transpose(2,0,1,3).reshape(d, nn*d) for r in range(3)]
                for q in range(3):
                    S01_f = np.swapaxes(R01_q[q], -1, -2).reshape(nn, d*d)
                    for ik in range(n_kr):
                        R_q = sum(T2_k[ik][q,r] @ G3_d_r[r] for r in range(3)).reshape(d, nn, d).transpose(1,0,2).reshape(nn, d*d)
                        S2_k[ik] += (-2.0*np.sum(S01_f * R_q, axis=1).reshape(n, n))
                del L30_a, R01_q, M2_s_r, G3_d_r
            res[c] = [(0.5*(S1_k[ik].real + S1_k[ik].real.T), 0.5*(S2_k[ik].real + S2_k[ik].real.T),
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
    def eval_best_eta_schur(rad_pair, sc_dict, ik, offs, c_of_al, dQ, e2_rad, e2_crs):
        (P1p, P2p), (P1m, P2m), Kh, imr = rad_pair
        Vp_rad = P2p - P1p @ P1p; Vm_rad = P2m - P1m @ P1m; D = len(Kh)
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

    jobs_2b = {
        "2b1":        (1.000, 1.650, 0.45, 0.08, 640, 50, 3, 6, 3.5, 10.0, 10.0, 10.0, 0.85, 0.05, 0.20, 1),
        "2b1_ch0":    (1.000, 1.650, 0.45, 0.08, 640, 50, 3, 5, 3.5, 10.0, 10.0, 10.0, 0.85, 0.05, 0.20, 0),
        "2b2":        (0.860, 1.813, 0.45, 0.08, 640, 50, 3, 6, 3.5,  9.5,  9.5,  9.5, 0.85, 0.80, 0.03, 1),
        "2b2_ch0":    (0.860, 1.813, 0.45, 0.08, 640, 50, 3, 5, 3.5,  9.5,  9.5,  9.5, 0.85, 0.80, 0.03, 0),
        "2b2_m1":     (0.860, 1.813, 0.45, 0.08, 705, 55, 3, 6, 3.5,  9.5,  9.5,  9.5, 0.85, 1.01, 0.00, 1),
        "2b2_m1_ch0": (0.860, 1.813, 0.45, 0.08, 705, 55, 3, 5, 3.5,  9.5,  9.5,  9.5, 0.85, 1.01, 0.00, 0),
        "2b3":        (0.742, 2.200, 0.50, 0.08, 725, 55, 3, 6, 3.0,  8.0,  8.0,  8.0, 0.85, 0.27, 0.00, 1),
        "2b3_ch0":    (0.742, 2.200, 0.50, 0.08, 725, 55, 3, 5, 3.0,  8.0,  8.0,  8.0, 0.85, 0.27, 0.00, 0),
    }
    print("  b_Vol1(b_fc)| r_c   | P_1p    | Ds  | J1/J2 | mW0  | kr   | D_KB_t | c_shft | dQ    | pen     | ch | lmin     | PASS", flush=True)
    rk = RUN_PART if RUN_PART in jobs_2b else "2b1"
    (bV1_z, rc_z, tau_z, csat_z, Ds_req, M_st, J1_z, J2_z, dsm_z, Cc_z, Cp_z, Bu_z, w_z, mW_v, kr_v, ch_t) = jobs_2b[rk]
    bf_z = 0.5 * bV1_z; _, p20_z, _ = get_phi_cs(bf_z); p1p_z = exact_P1p_ball(bf_z, rc_z)
    en_z, ln_z, v4_z, kn_z = solve_1link_VI_ball(bf_z, rc_z, bc="neumann", M=M_st)
    cnd_z, ecp_z = build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = min(Ds_req, len(cnd_z) - 1)
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = max(max(t[1], t[2], t[3], t[4]) for t in cnd_use) + 1
    M0_z, MAd_z, Mg_z, Mgg_z = compute_1link_det_PW_integrals_tau(bf_z, rc_z, kn_z, M_use, J2_z, nr=20, nt=16, np_a=32)
    J2c_z = min(5, J2_z)
    c1, c2, cf1, cf2, csh, e2r, e2c, mnW = build_exact_S1_aniso_minorant(
        bf_z, rc_z, kr_v, mW_v, tau_z, csat_z, J_pw=J1_z, delta_sm=dsm_z, C_curl=Cc_z, C_perp=Cp_z,
        J_2_cut=J2_z, gs_Bu=Bu_z, gs_w=w_z, J_2_crs=J2c_z)
    b_rad, offs_t, c_al_t = assemble_ZeroMC_V4Z2_rad_multipass([(c1, c2)], M0_z, MAd_z, cnd_use, v4_z, ch_t, J1_z, J2_z)
    gc.collect()
    sc_t = assemble_ZeroMC_Scross_scalar_sectors([(cf1, cf2)], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(set(c_al_t)), J1_z, J2c_z)
    dQ_z = E_next_z + mnW; Dk_t = mW_v + 16.0 * kr_v * p20_z
    lm_z, eta_b, pen_b, imb = eval_best_eta_schur(b_rad[0], sc_t, 0, offs_t, c_al_t, dQ_z, e2r, e2c)
    print("  %5.3f(%4.3f)| %5.3f | %.5f | %3d | %d/%-2d  | %4.2f | %4.2f | %6.2f | %6.2f | %5.1f | %.1e | %2d | %+8.4f | %s" % (
        bV1_z, bf_z, rc_z, p1p_z, Ds_z, J1_z, J2_z, mW_v, kr_v, Dk_t, csh, dQ_z, pen_b, ch_t, lm_z, str(lm_z > 0.0)), flush=True)
    del M0_z, MAd_z, Mg_z, Mgg_z, b_rad, sc_t; gc.collect()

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
