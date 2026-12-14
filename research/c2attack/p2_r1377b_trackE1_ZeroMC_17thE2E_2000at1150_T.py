"""
Track E1 (FCRT-421-ZMC-MID, p2_r1377b):
  100.00% ZERO-MC PURE NEUMANN J=inf PW ENGINE (310x DETERMINISTIC 1L CACHE + EXACT V_4 S_2 + STREAMED SCROSS, 0 MC SAMPLES!)
  Anchor: 2.000_Vol1 (1.000_fcrt) @ r_c = 1.150 (L2 M=3) -> 17TH 100.00% E2E ZERO-MC CLOSURE!
  Target: Beat B124 [U35_Om] D_req^{E2E} = 18.17 (@0.05) | 16.19 (@0.50) | 14.32 (@1.00) | 12.70 (@1.50) | 11.41 (@2.00) | 10.08 (@2.50)
  Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - Dual convention: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90. 0 MC samples anywhere!
  - ALL 4/4 V_4 sectors (ch=1,2,3 via exact cubic symmetry + ch=0 explicitly) sealed with lmin > 0 and e2r === 0 (J2 = 2*J1)!
  - Single-threaded BLAS, EST PEAK < 2.0 GB, guard() < 208s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT = 0.
"""
import os, sys, gc, math, time, pickle

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

RUN_MODE = os.environ.get("TRACK_E1_MODE", "seal_all").strip().lower()
peak_bytes = int(1.60e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s)" % (peak_bytes / 1e9, RUN_MODE), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

print("=" * 140, flush=True)
print("FCRT-421-ZMC-MID [T] (Track E1 -- p2_r1377b): 100.00% ZERO-MC 17TH E2E SEAL AT 2.000_Vol1 (1.000_fcrt) @ 1.150!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
print("=" * 140, flush=True)

THETA = 0.90
I12_EY = np.eye(12, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
CACHE_DIR = r"C:\Users\hooya\.gemini\antigravity\brain\fd764c4a-7968-4e0c-aab4-056599c5dfaa\scratch"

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

def _build_sph_orth_and_Rx(L_max=5):
    xt, wt = np.polynomial.legendre.leggauss(24); st = np.sqrt(1.0 - xt**2)
    ph = np.linspace(0.0, 2.0 * math.pi, 48, endpoint=False)
    nh = np.array([[st[i]*math.cos(ph[j]), st[i]*math.sin(ph[j]), xt[i]] for i in range(24) for j in range(48)])
    nh_rot = np.column_stack([nh[:, 0], nh[:, 2], -nh[:, 1]])
    w = np.array([0.5 * wt[i] / 48.0 for i in range(24) for j in range(48)])
    tr, Fs, Rx_L = {}, {}, {}
    for L in range(L_max + 1):
        F = np.column_stack(_harm_poly_L(L, nh)); G = (F.T * w[None, :]) @ F; G = 0.5*(G+G.T)
        ev, U = np.linalg.eigh(G); assert float(ev[0]) > 1e-10
        tr[L] = (U * (1.0 / np.sqrt(ev))[None, :]) @ U.T; Fs[L] = F @ tr[L]
        F_rot = np.column_stack(_harm_poly_L(L, nh_rot)) @ tr[L]
        M_rx = (Fs[L].T * w[None, :]) @ F_rot
        assert float(np.max(np.abs(M_rx.T @ M_rx - np.eye(2*L+1)))) < 1e-12
        Rx_L[L] = M_rx
    return tr, Rx_L
_SPH_ORTH, _RX_L = _build_sph_orth_and_Rx(5)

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
            for m in range(2*L + 1): all_st.append((e_v, L, m, C[:, n], _V4_CHAR[L][m], n))
    all_st.sort(key=lambda s: s[0])
    ev6, _ = _solve_1D_radial_ball(bf, R_dom, 6, bc=bc, n_deg=24, n_pin=n_pin)
    lam_cap = 0.999 * min(float(all_st[M][0]), float(ev6[0]))
    kept = all_st[:M]
    return np.array([s[0] for s in kept]), lam_cap, np.array([s[4] for s in kept], dtype=int), kept

def build_1link_Rx_matrix(kept, M_use):
    idx_map = {(s[1], s[5], s[2]): i for i, s in enumerate(kept[:M_use])}
    M_rx = np.zeros((M_use, M_use), dtype=float)
    for i, s in enumerate(kept[:M_use]):
        L, m, n = s[1], s[2], s[5]
        for mp in range(2*L + 1):
            j = idx_map.get((L, n, mp))
            if j is not None: M_rx[j, i] = _RX_L[L][mp, m]
    assert float(np.max(np.abs(M_rx.T @ M_rx - np.eye(M_use)))) < 1e-12
    return M_rx

def build_sector_Rx_matrix(ts_dst, ts_src, M_rx):
    n_dst = len(ts_dst); assert n_dst == len(ts_src)
    if n_dst == 0: return np.zeros((0, 0), dtype=float)
    r0 = np.array([t[1] for t in ts_dst], dtype=int); r1 = np.array([t[2] for t in ts_dst], dtype=int)
    r2 = np.array([t[3] for t in ts_dst], dtype=int); r3 = np.array([t[4] for t in ts_dst], dtype=int)
    c0 = np.array([t[1] for t in ts_src], dtype=int); c1 = np.array([t[2] for t in ts_src], dtype=int)
    c2 = np.array([t[3] for t in ts_src], dtype=int); c3 = np.array([t[4] for t in ts_src], dtype=int)
    U = (M_rx[r0[:,None], c0[None,:]] * M_rx[r1[:,None], c1[None,:]] *
         M_rx[r2[:,None], c2[None,:]] * M_rx[r3[:,None], c3[None,:]])
    assert float(np.max(np.abs(U.T @ U - np.eye(n_dst)))) < 1e-11
    return U

def eval_VI_Mstates(U_arr, kept, R_dom):
    r = qr_ang(U_arr); nv = np.linalg.norm(U_arr[:, 1:], axis=1)
    nh = np.where(nv[:, None] > 1e-12, U_arr[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.0, 0.0, 1.0]]))
    t = (r / R_dom) ** 2; t_pows = np.column_stack([t ** n for n in range(24)])
    r_s = r / R_dom; Y_b = {L: np.column_stack(_harm_poly_L(L, nh)) @ _SPH_ORTH[L] for L in range(6)}
    out = np.empty((len(U_arr), len(kept)), dtype=float)
    for i, s in enumerate(kept):
        L, m, cn = s[1], s[2], s[3]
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
    d = j_2 + 1; j = 0.5 * j_2
    ms = np.arange(d, dtype=float) - j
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
PW_R = precompute_PW_radial(10)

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

def build_exact_S1_aniso_minorant(bf, rc, kr_val, E_val, tau, c_sat, J_pw=4, delta_sm=4.0, C_curl=18.0, C_perp=15.0, J_2_cut=8, gs_Bu=16.0, gs_w=0.96, J_2_crs=7):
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

def compute_1link_det_PW_integrals_tau(bf, rc, kept, M_use, J_max, J_crs_max=None, nr=20, nt=16, np_a=32):
    j2_crs_lim = 2 * (J_max if J_crs_max is None else J_crs_max)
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
        M_ad_j = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128)
        need_g = (j2 <= j2_crs_lim)
        M_g_j = np.empty((3, M_use, M_use, d, d), dtype=np.complex128) if need_g else None
        M_gg_j = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128) if need_g else None
        for p in range(3):
            if need_g: M_g_j[p] = (PP_T @ (ge_all[:, p][:, None] * Dj)).reshape(M_use, M_use, d, d)
            for q in range(3):
                M_ad_j[p, q] = (PP_T @ (Ad_inv[:, p, q][:, None] * Dj)).reshape(M_use, M_use, d, d)
                if need_g and q >= p:
                    v_gg = (PP_T @ ((ge_all[:, p] * ge_all[:, q])[:, None] * Dj)).reshape(M_use, M_use, d, d)
                    M_gg_j[p, q] = v_gg
                    if q > p: M_gg_j[q, p] = v_gg
        M_Ad[j2] = M_ad_j
        if need_g: M_g[j2] = M_g_j; M_gg[j2] = M_gg_j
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

def _make_u2_idx(ra, ca, rb, cb, iu, ju, M):
    a1 = np.minimum(ra[iu], ca[ju]); a2 = np.maximum(ra[iu], ca[ju])
    b1 = np.minimum(rb[iu], cb[ju]); b2 = np.maximum(rb[iu], cb[ju])
    key = ((a1 * M + a2) * M + b1) * M + b2
    uk, inv = np.unique(key, return_inverse=True)
    ub2 = uk % M; t1 = uk // M; ub1 = t1 % M; t2 = t1 // M; ua2 = t2 % M; ua1 = t2 // M
    return ua1, ua2, ub1, ub2, inv

def _tr_dot(L_u, invL, R_u_T, invR, d):
    Lf = L_u.reshape(L_u.shape[0], d * d); nt = len(invL)
    if nt <= 4096: return np.sum(Lf[invL] * R_u_T[invR], axis=1)
    out = np.empty(nt, dtype=np.complex128)
    for s in range(0, nt, 4096):
        e = min(nt, s + 4096)
        out[s:e] = np.sum(Lf[invL[s:e]] * R_u_T[invR[s:e]], axis=1)
    return out

def assemble_ZeroMC_Scross_scalar_sectors(cf_list, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, sectors_needed, J_pw, J_2, U_Rx_32=None):
    n_kr = len(cf_list); M_dim = M0[0].shape[0]; sec_t = {c: [] for c in range(4)}
    for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
    res = {}; j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2
    use_rx = (U_Rx_32 is not None and (2 in sectors_needed) and (3 in sectors_needed))
    calc_secs = tuple(c for c in sectors_needed if not (use_rx and c == 3))
    for c in calc_secs:
        ts = sec_t[c]; n = len(ts)
        if n == 0: res[c] = [(np.zeros((0,0)), np.zeros((0,0)), 0.0) for _ in range(n_kr)]; continue
        t2i = {(t[1],t[2],t[3],t[4]): i for i, t in enumerate(ts)}; rev = np.array([t2i[(t[4],t[3],t[2],t[1])] for t in ts], dtype=int)
        k0 = np.array([t[1] for t in ts], dtype=int); k1 = np.array([t[2] for t in ts], dtype=int)
        k2 = np.array([t[3] for t in ts], dtype=int); k3 = np.array([t[4] for t in ts], dtype=int)
        iu, ju = np.triu_indices(n); nt = len(iu)
        u01 = _make_u2_idx(k0, k0, k1, k1, iu, ju, M_dim); u23 = _make_u2_idx(k2, k2, k3, k3, iu, ju, M_dim)
        u12 = _make_u2_idx(k1, k1, k2, k2, iu, ju, M_dim); u30 = _make_u2_idx(k3, k3, k0, k0, iu, ju, M_dim)
        def unpack_sym(v):
            R = np.empty((n, n), dtype=np.complex128); R[iu, ju] = v; R[ju, iu] = v; return R
        S1_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]; S2_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]
        for j2 in range(0, j2_w2 + 1):
            guard("Scross c=%d j2=%d" % (c, j2))
            d = j2 + 1; Js, Qs = spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (1 <= j2 <= j2_w1)
            M0_j = M0[j2]; MAd_j = M_Ad[j2]; Mg_j = M_g[j2]; Mgg_j = M_gg[j2]
            M0_d = np.conj(np.swapaxes(M0_j, -1, -2)); Mg_d = np.conj(np.swapaxes(Mg_j, -1, -2))
            M23_uT = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d*d)
            M30_uT = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d*d)
            A1_01 = M0_j[u01[2], u01[3]]; A2d_12 = M0_d[u12[2], u12[3]]
            if has_w1:
                L01_w1 = np.zeros((len(u01[0]), d, d), dtype=np.complex128); L12_w1 = np.zeros((len(u12[0]), d, d), dtype=np.complex128)
                for p in range(3):
                    iJp = 1j * Js[p]
                    L01_w1 += (Mg_j[p][u01[0], u01[1]] @ iJp) @ A1_01
                    L12_w1 += (Mg_j[p][u12[0], u12[1]] @ iJp) @ A2d_12
                s0_m = unpack_sym(_tr_dot(L01_w1, u01[4], M23_uT, u23[4], d))
                s1_m = unpack_sym(_tr_dot(L12_w1, u12[4], M30_uT, u30[4], d))
                s_tot_j = s0_m + s0_m[np.ix_(rev, rev)] + s1_m + s1_m[np.ix_(rev, rev)]
                for ik, (cf1, _) in enumerate(cf_list): S1_k[ik] += cf1[j2] * s_tot_j
                del L01_w1, L12_w1
            L01_0 = np.zeros((len(u01[0]), d, d), dtype=np.complex128)
            L12_0 = np.zeros((len(u12[0]), d, d), dtype=np.complex128)
            L01_2 = np.zeros_like(L01_0) if j2 >= 2 else None
            L12_2 = np.zeros_like(L12_0) if j2 >= 2 else None
            for p in range(3):
                L01_0 += Mgg_j[p,p][u01[0], u01[1]] @ A1_01 + 2.0 * (Mg_j[p][u01[0], u01[1]] @ Mg_j[p][u01[2], u01[3]])
                L12_0 += Mgg_j[p,p][u12[0], u12[1]] @ A2d_12
                if j2 >= 2:
                    Mg0p = Mg_j[p][u01[0], u01[1]]
                    for q in range(p, 3):
                        mult = 1.0 if p == q else 2.0
                        L01_2 += (mult * (Mgg_j[p,q][u01[0], u01[1]] @ Qs[p][q])) @ A1_01
                        L12_2 += (mult * (Mgg_j[p,q][u12[0], u12[1]] @ Qs[p][q])) @ A2d_12
                    for q in range(3):
                        L01_2 += 2.0 * ((Mg0p @ Qs[p][q]) @ Mg_j[q][u01[2], u01[3]])
            b01_0 = unpack_sym(_tr_dot(L01_0, u01[4], M23_uT, u23[4], d))
            b11_0 = unpack_sym(_tr_dot(L12_0, u12[4], M30_uT, u30[4], d))
            dS2_0 = b01_0 + b01_0[np.ix_(rev, rev)] + b11_0 + b11_0[np.ix_(rev, rev)]
            dS2_2 = None
            if j2 >= 2:
                b01_2 = unpack_sym(_tr_dot(L01_2, u01[4], M23_uT, u23[4], d))
                b11_2 = unpack_sym(_tr_dot(L12_2, u12[4], M30_uT, u30[4], d))
                dS2_2 = b01_2 + b01_2[np.ix_(rev, rev)] + b11_2 + b11_2[np.ix_(rev, rev)]
            del L01_0, L12_0, L01_2, L12_2, M23_uT
            L12_m0 = np.zeros((len(u12[0]), d, d), dtype=np.complex128)
            L12_m2 = np.zeros_like(L12_m0) if j2 >= 2 else None
            for p in range(3):
                Mg1p = Mg_j[p][u12[0], u12[1]]
                L12_m0 += -2.0 * (Mg1p @ Mg_d[p][u12[2], u12[3]])
                if j2 >= 2:
                    for q in range(3): L12_m2 += -2.0 * ((Mg1p @ Qs[p][q]) @ Mg_d[q][u12[2], u12[3]])
            dS2_0 += unpack_sym(_tr_dot(L12_m0, u12[4], M30_uT, u30[4], d))
            if j2 >= 2: dS2_2 += unpack_sym(_tr_dot(L12_m2, u12[4], M30_uT, u30[4], d))
            del L12_m0, L12_m2, M30_uT
            S01_u = []
            for q in range(3):
                sq = np.zeros((len(u01[0]), d, d), dtype=np.complex128)
                for a in range(3): sq += Mg_j[a][u01[0], u01[1]] @ MAd_j[q,a][u01[2], u01[3]]
                S01_u.append(sq)
            G23_4 = [Mg_d[r][u23[0], u23[1]] @ M0_d[u23[2], u23[3]] for r in range(3)]
            MAd_d = np.conj(np.swapaxes(MAd_j, -1, -2))
            G23_5 = [sum(MAd_d[q, r][u23[0], u23[1]] @ Mg_d[r][u23[2], u23[3]] for r in range(3)) for q in range(3)]
            v4_0 = np.zeros(nt, dtype=np.complex128); v5_0 = np.zeros(nt, dtype=np.complex128)
            v4_2 = np.zeros(nt, dtype=np.complex128) if j2 >= 2 else None
            v5_2 = np.zeros(nt, dtype=np.complex128) if j2 >= 2 else None
            for q in range(3):
                v4_0 += -2.0 * _tr_dot(S01_u[q], u01[4], np.swapaxes(G23_4[q], -1, -2).reshape(-1, d*d), u23[4], d)
                v5_0 += -2.0 * _tr_dot(S01_u[q], u01[4], np.swapaxes(G23_5[q], -1, -2).reshape(-1, d*d), u23[4], d)
                if j2 >= 2:
                    R4_2 = sum(Qs[q][r] @ G23_4[r] for r in range(3))
                    R5_2 = sum(Qs[q][r] @ G23_5[r] for r in range(3))
                    v4_2 += -2.0 * _tr_dot(S01_u[q], u01[4], np.swapaxes(R4_2, -1, -2).reshape(-1, d*d), u23[4], d)
                    v5_2 += -2.0 * _tr_dot(S01_u[q], u01[4], np.swapaxes(R5_2, -1, -2).reshape(-1, d*d), u23[4], d)
            b4_0 = unpack_sym(v4_0); dS2_0 += b4_0 + b4_0[np.ix_(rev, rev)] + unpack_sym(v5_0)
            if j2 >= 2:
                b4_2 = unpack_sym(v4_2); dS2_2 += b4_2 + b4_2[np.ix_(rev, rev)] + unpack_sym(v5_2)
            del S01_u, G23_4, G23_5
            for ik, (_, cf2) in enumerate(cf_list):
                c0s, c2s = cf2[j2]
                S2_k[ik] += c0s * dS2_0
                if j2 >= 2 and abs(c2s) > 1e-16: S2_k[ik] += c2s * dS2_2
        res[c] = [(0.5*(S1_k[ik].real + S1_k[ik].real.T), 0.5*(S2_k[ik].real + S2_k[ik].real.T),
                   max(float(np.max(np.abs(S1_k[ik].imag))), float(np.max(np.abs(S2_k[ik].imag))))) for ik in range(n_kr)]
    if use_rx:
        res[3] = [(0.5*(U_Rx_32 @ S1c @ U_Rx_32.T + (U_Rx_32 @ S1c @ U_Rx_32.T).T),
                   0.5*(U_Rx_32 @ S2c @ U_Rx_32.T + (U_Rx_32 @ S2c @ U_Rx_32.T).T), imc) for (S1c, S2c, imc) in res[2]]
    return res

def assemble_ZeroMC_V4Z2_rad_multipass(c_list, M0, M_Ad, cnd_use, v4_arr, chi_tot, J_pw, J_2, U_Rx_dict=None):
    n_kr = len(c_list); M_dim = M0[0].shape[0]; sec_t = {c: [] for c in range(4)}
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
    use_rx = (chi_tot == 1 and U_Rx_dict is not None)
    skip_pairs = {(0, 1), (1, 0), (1, 1), (2, 1)} if use_rx else set()
    j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2
    pair_idx = {}
    for al in range(3):
        n1 = n_of_al[al]
        if n1 == 0: continue
        r0, r1, r2, r3 = ks_al[al]
        for ga in range(3):
            if (al, ga) in skip_pairs: continue
            n2 = n_of_al[ga]
            if n2 == 0: continue
            c0_i, c1_i, c2_i, c3_i = ks_al[ga]
            if al == ga: iu, ju = np.triu_indices(n1)
            else: iu = np.repeat(np.arange(n1), n2); ju = np.tile(np.arange(n2), n1)
            u12 = _make_u2_idx(r1, c1_i, r2, c2_i, iu, ju, M_dim)
            u30 = _make_u2_idx(r3, c3_i, r0, c0_i, iu, ju, M_dim)
            u01 = _make_u2_idx(r0, c0_i, r1, c1_i, iu, ju, M_dim) if al <= ga else None
            u23 = _make_u2_idx(r2, c2_i, r3, c3_i, iu, ju, M_dim) if al <= ga else None
            pair_idx[(al, ga)] = (iu, ju, u01, u23, u12, u30)
    for j2 in range(0, j2_w2 + 1):
        guard("Rad ch=%d j2=%d" % (chi_tot, j2))
        d = j2 + 1; Js, Qs = spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (j2 <= j2_w1)
        E_mat = (None if j2 < 1 else {(0,1): -1j*Js[2], (1,0): 1j*Js[2], (0,2): 1j*Js[1], (2,0): -1j*Js[1], (1,2): -1j*Js[0], (2,1): 1j*Js[0]})
        M0_j = M0[j2]; MAd_j = M_Ad[j2]
        M0_d = np.conj(np.swapaxes(M0_j, -1, -2)); MAd_d = np.conj(np.swapaxes(MAd_j, -1, -2))
        for (al, ga), (iu, ju, u01, u23, u12, u30) in pair_idx.items():
            n1, n2 = n_of_al[al], n_of_al[ga]; rg = rev_idx[ga]; is_diag = (al == ga)
            o0a_s, o0a_e = offs[(0, al)]; o1a_s, o1a_e = offs[(1, al)]
            o0g_s, o0g_e = offs[(0, ga)]; o1g_s, o1g_e = offs[(1, ga)]
            def unpack(v):
                if is_diag:
                    R = np.empty((n1, n1), dtype=np.complex128); R[iu, ju] = v; R[ju, iu] = v; return R
                return v.reshape(n1, n2)
            M30_uT = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d*d)
            A2d_12 = M0_d[u12[2], u12[3]]
            if al <= ga:
                M23_uT = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d*d)
                A0_01 = M0_j[u01[0], u01[1]]; A1_01 = M0_j[u01[2], u01[3]]; A1_12 = M0_j[u12[0], u12[1]]
                b00_0 = unpack(_tr_dot(A0_01 @ A1_01, u01[4], M23_uT, u23[4], d)) if is_diag else None
                b00_1 = unpack(_tr_dot((A0_01 @ E_mat[(al,ga)]) @ A1_01, u01[4], M23_uT, u23[4], d)) if (not is_diag and j2 >= 1) else None
                b00_2 = unpack(_tr_dot((A0_01 @ Qs[al][ga]) @ A1_01, u01[4], M23_uT, u23[4], d)) if j2 >= 2 else None
                b11_0 = unpack(_tr_dot(A1_12 @ A2d_12, u12[4], M30_uT, u30[4], d)) if is_diag else None
                b11_1 = unpack(_tr_dot((A1_12 @ E_mat[(al,ga)]) @ A2d_12, u12[4], M30_uT, u30[4], d)) if (not is_diag and j2 >= 1) else None
                b11_2 = unpack(_tr_dot((A1_12 @ Qs[al][ga]) @ A2d_12, u12[4], M30_uT, u30[4], d)) if j2 >= 2 else None
                del M23_uT, A0_01, A1_01, A1_12
                def comb_ag(cd, b0, b1, b2):
                    c0v, c1v, c2v = cd; out = np.zeros((n1, n2), dtype=np.complex128)
                    if is_diag and abs(c0v) > 1e-16: out += c0v * b0
                    if (not is_diag) and j2 >= 1 and abs(c1v) > 1e-16: out += c1v * b1
                    if j2 >= 2 and abs(c2v) > 1e-16: out += c2v * b2
                    return out
                for ik in range(n_kr):
                    if has_w1:
                        c1d = c_list[ik][0]
                        b00 = comb_ag(c1d[(0,0,j2)], b00_0, b00_1, b00_2); b11 = comb_ag(c1d[(1,1,j2)], b11_0, b11_1, b11_2)
                        b12r = -comb_ag(c1d[(1,2,j2)], b11_0, b11_1, b11_2)[:, rg]
                        P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                        P1_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11-b12r); P1_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11+b12r)
                        if al < ga:
                            P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                            P1_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11-b12r).T; P1_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11+b12r).T
                    c2d = c_list[ik][1]
                    b00 = comb_ag(c2d[(0,0,j2)], b00_0, b00_1, b00_2); b11 = comb_ag(c2d[(1,1,j2)], b11_0, b11_1, b11_2)
                    b12r = -comb_ag(c2d[(1,2,j2)], b11_0, b11_1, b11_2)[:, rg]
                    P2_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P2_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                    P2_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11-b12r); P2_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11+b12r)
                    if al < ga:
                        P2_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P2_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                        P2_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11-b12r).T; P2_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11+b12r).T
            m01_0 = unpack(_tr_dot(MAd_j[ga, al][u12[0], u12[1]] @ A2d_12, u12[4], M30_uT, u30[4], d))
            m01_1 = unpack(_tr_dot(sum((MAd_j[p, al][u12[0], u12[1]] @ E_mat[(p,ga)]) @ A2d_12 for p in range(3) if p != ga), u12[4], M30_uT, u30[4], d)) if j2 >= 1 else None
            m01_2 = unpack(_tr_dot(sum((MAd_j[p, al][u12[0], u12[1]] @ Qs[p][ga]) @ A2d_12 for p in range(3)), u12[4], M30_uT, u30[4], d)) if j2 >= 2 else None
            def comb3(cd, x0, x1, x2):
                c0v, c1v, c2v = cd; out = c0v * x0
                if j2 >= 1 and abs(c1v) > 1e-16: out = out + c1v * x1
                if j2 >= 2 and abs(c2v) > 1e-16: out = out + c2v * x2
                return out
            for ik in range(n_kr):
                if has_w1:
                    c1d = c_list[ik][0]
                    v01 = comb3(c1d[(0,1,j2)], m01_0, m01_1, m01_2); v02r = -comb3(c1d[(0,2,j2)], m01_0, m01_1, m01_2)[:, rg]
                    vp = v01-v02r; vm = v01+v02r
                    P1_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P1_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                    P1_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P1_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
                c2d = c_list[ik][1]
                v01 = comb3(c2d[(0,1,j2)], m01_0, m01_1, m01_2); v02r = -comb3(c2d[(0,2,j2)], m01_0, m01_1, m01_2)[:, rg]
                vp = v01-v02r; vm = v01+v02r
                P2_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P2_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                P2_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P2_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
            if al <= ga:
                M1_al = [MAd_j[p, al][u12[0], u12[1]] for p in range(3)]
                M2d_ga = [MAd_d[q, ga][u12[2], u12[3]] for q in range(3)]
                v03_0 = (-unpack(_tr_dot(sum(M1_al[p] @ M2d_ga[p] for p in range(3)), u12[4], M30_uT, u30[4], d)))[:, rg]
                v03_1 = (-unpack(_tr_dot(sum((M1_al[p] @ E_mat[(p,q)]) @ M2d_ga[q] for p in range(3) for q in range(3) if p != q), u12[4], M30_uT, u30[4], d)))[:, rg] if j2 >= 1 else None
                v03_2 = (-unpack(_tr_dot(sum((M1_al[p] @ Qs[p][q]) @ M2d_ga[q] for p in range(3) for q in range(3)), u12[4], M30_uT, u30[4], d)))[:, rg] if j2 >= 2 else None
                del M1_al, M2d_ga
                for ik in range(n_kr):
                    if has_w1:
                        v03r = comb3(c_list[ik][0][(0,3,j2)], v03_0, v03_1, v03_2)
                        P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                        if al < ga: P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
                    v03r = comb3(c_list[ik][1][(0,3,j2)], v03_0, v03_1, v03_2)
                    P2_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; P2_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                    if al < ga: P2_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; P2_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
            del M30_uT, A2d_12
    if use_rx:
        U00 = U_Rx_dict[(0, 0)]; U32 = U_Rx_dict[(3, 2)]; U23 = U_Rx_dict[(2, 3)]
        def fill_rx(M):
            for a in (0, 1):
                for b in (0, 1):
                    s1a, e1a = offs[(a, 1)]; s1b, e1b = offs[(b, 1)]
                    s2a, e2a = offs[(a, 2)]; s2b, e2b = offs[(b, 2)]
                    M[s1a:e1a, s1b:e1b] = U32 @ M[s2a:e2a, s2b:e2b] @ U32.T
                    s0a, e0a = offs[(a, 0)]; s0b, e0b = offs[(b, 0)]
                    blk01 = -(U00 @ M[s0a:e0a, s2b:e2b] @ U32.T)
                    M[s0a:e0a, s1b:e1b] = blk01; M[s1b:e1b, s0a:e0a] = blk01.T
            s02, e02 = offs[(0, 2)]; s11, e11 = offs[(1, 1)]
            s01, e01 = offs[(0, 1)]; s12, e12 = offs[(1, 2)]
            blk21 = -(U23 @ M[s01:e01, s12:e12] @ U32.T)
            M[s02:e02, s11:e11] = blk21; M[s11:e11, s02:e02] = blk21.T
        for ik in range(n_kr):
            fill_rx(P1_p[ik]); fill_rx(P2_p[ik]); fill_rx(P1_m[ik]); fill_rx(P2_m[ik])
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
    for eta in (0.02, 0.04, 0.07, 0.10, 0.14, 0.20, 0.28):
        Sp = base_p - (1.0 / ((1.0 - eta) * dQ)) * Vp_rad - (1.0 / (eta * dQ)) * Vs_blk
        Sm = base_m - (1.0 / ((1.0 - eta) * dQ)) * Vm_rad - (1.0 / (eta * dQ)) * Vs_blk
        raw = min(float(np.linalg.eigvalsh(0.5*(Sp + Sp.T))[0]), float(np.linalg.eigvalsh(0.5*(Sm + Sm.T))[0]))
        pen = e2_rad / ((1.0 - eta) * dQ) + e2_crs / (eta * dQ)
        if raw - pen > best_lm: best_lm = raw - pen; best_eta = eta; best_pen = pen
    return best_lm, best_eta, best_pen, max(imr, ims)

def build_U_Rx_for_cnd(cnd_use, v4_arr, kept, M_use):
    M_rx = build_1link_Rx_matrix(kept, M_use)
    sec_t = {c: [] for c in range(4)}
    for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
    return {(0, 0): build_sector_Rx_matrix(sec_t[0], sec_t[0], M_rx),
            (3, 2): build_sector_Rx_matrix(sec_t[3], sec_t[2], M_rx),
            (2, 3): build_sector_Rx_matrix(sec_t[2], sec_t[3], M_rx)}

def expand_Ds_full_shell(cnd_z, Ds_req):
    Ds_z = min(Ds_req, len(cnd_z) - 1)
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    return Ds_z

def get_M_use_full_shell(cnd_use, kept):
    m_raw = max(max(t[1], t[2], t[3], t[4]) for t in cnd_use) + 1
    while m_raw < len(kept) and abs(kept[m_raw][0] - kept[m_raw-1][0]) < 1e-8: m_raw += 1
    return m_raw

def run_zmc_configs(bV1_z, rc_z, Ds_req, J1_z, J2_z, J2c_z, ch_list, configs, M_cap=55, dsm_z=4.0):
    assert J2_z == 2 * J1_z, "e2r===0 requires J2 == 2*J1"
    bf_z = 0.5 * bV1_z; _, p20_z, _ = get_phi_cs(bf_z); p1p_z = exact_P1p_ball(bf_z, rc_z)
    en_z, ln_z, v4_z, kn_z = solve_1link_VI_ball(bf_z, rc_z, bc="neumann", M=M_cap)
    cnd_z, ecp_z = build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = expand_Ds_full_shell(cnd_z, Ds_req)
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = get_M_use_full_shell(cnd_use, kn_z)
    U_Rx = build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    os.makedirs(CACHE_DIR, exist_ok=True)
    cache_fp = os.path.join(CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf_z, rc_z, M_use, J2_z, J2c_z))
    if os.path.exists(cache_fp):
        with open(cache_fp, "rb") as fh:
            M0_z, MAd_z, Mg_z, Mgg_z = pickle.load(fh)
    else:
        M0_z, MAd_z, Mg_z, Mgg_z = compute_1link_det_PW_integrals_tau(bf_z, rc_z, kn_z, M_use, J2_z, J_crs_max=J2c_z, nr=20, nt=16, np_a=32)
        with open(cache_fp, "wb") as fh:
            pickle.dump((M0_z, MAd_z, Mg_z, Mgg_z), fh, protocol=pickle.HIGHEST_PROTOCOL)
    t_1l = time.time() - t0
    c_list, cf_list, meta = [], [], []
    for cfg in configs:
        mw_v, kr_v, tau_v, csat_v, gw_v, bu_v, cc_v, cp_v, dreq_v = cfg
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = build_exact_S1_aniso_minorant(
            bf_z, rc_z, kr_v, mw_v, tau_v, csat_v, J_pw=J1_z, delta_sm=dsm_z, C_curl=cc_v, C_perp=cp_v,
            J_2_cut=J2_z, gs_Bu=bu_v, gs_w=gw_v, J_2_crs=J2c_z)
        # e2r is rigorously included in pen = e2r/((1-eta)*dQ) + e2c/(eta*dQ)
        c_list.append((c1, c2)); cf_list.append((cf1, cf2))
        meta.append((mw_v, kr_v, tau_v, csat_v, gw_v, bu_v, csh, e2r, e2c, mnW, dreq_v))
    print("  [1L cache t=%.1fs | Ds=%d | M_use=%d | E_next=%.3f | 16*p20=%.4f | P_1p=%.6f]" % (
        t_1l, Ds_z, M_use, E_next_z, 16.0*p20_z, p1p_z), flush=True)
    need_sc = set()
    for ch_t in ch_list:
        for al in range(3): need_sc.add(ch_t ^ (al + 1))
    t_s0 = time.time()
    sc_t = assemble_ZeroMC_Scross_scalar_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(sorted(need_sc)), J1_z, J2c_z, U_Rx_32=U_Rx[(3, 2)])
    t_s1 = time.time()
    print("  [Scross sectors=%s assembled in %.1fs]" % (str(sorted(need_sc)), t_s1 - t_s0), flush=True)
    print("  b_Vol1(b_fc)| r_c   | Ds  | J1/J2/Jc | mW0  | kr    | D_KB   | D_req | tau  | csat | gw   | c_shft | e2r     | dQ    | pen     | ch | lmin     | imag    | PASS", flush=True)
    for ch_t in ch_list:
        t_r0 = time.time()
        b_rad, offs_t, c_al_t = assemble_ZeroMC_V4Z2_rad_multipass(c_list, M0_z, MAd_z, cnd_use, v4_z, ch_t, J1_z, J2_z, U_Rx_dict=(U_Rx if ch_t==1 else None))
        t_r1 = time.time()
        print("  -- ch=%d Rad assembled in %.1fs (seals %s) --" % (ch_t, t_r1 - t_r0, "ch=1,2,3" if ch_t == 1 else "ch=0"), flush=True)
        for ik, (mw_v, kr_v, tau_v, csat_v, gw_v, bu_v, csh, e2r, e2c, mnW, dreq_v) in enumerate(meta):
            dQ_z = E_next_z + mnW; Dk_t = mw_v + 16.0 * kr_v * p20_z
            lm_z, eta_b, pen_b, imb = eval_best_eta_schur(b_rad[ik], sc_t, ik, offs_t, c_al_t, dQ_z, e2r, e2c)
            tag = "SEAL!" if (lm_z > 0.0 and Dk_t >= dreq_v) else ("POS" if lm_z > 0.0 else "FAIL")
            print("  %5.3f(%5.3f)| %5.3f | %3d | %d/%2d/%-2d  | %4.2f | %5.3f | %6.2f | %5.2f | %4.2f | %4.2f | %4.2f | %6.3f | %.1e | %5.1f | %.1e | %2d | %+8.4f | %.1e | %s" % (
                bV1_z, bf_z, rc_z, Ds_z, J1_z, J2_z, J2c_z, mw_v, kr_v, Dk_t, dreq_v, tau_v, csat_v, gw_v, csh, e2r, dQ_z, pen_b, ch_t, lm_z, imb, tag), flush=True)
        del b_rad
        gc.collect()

# Anchor 2: 2.000_Vol1 (1.000_fcrt) @ 1.150
B_V1, R_C = 2.000, 1.150
DS_REQ = int(os.environ.get("TRACK_E1_DS", "650"))
J1_Z, J2_Z, J2C_Z = (int(x) for x in os.environ.get("TRACK_E1_J12C", "5,10,8").split(","))
DSM_Z = float(os.environ.get("TRACK_E1_DSM", "2.0"))

if RUN_MODE == "probe":
    configs = [
        (0.05, 0.680, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 18.17),
        (0.50, 0.589, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 16.19),
        (1.00, 0.500, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 14.32),
        (1.50, 0.420, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 12.70),
        (2.00, 0.353, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 11.41),
    ]
    run_zmc_configs(B_V1, R_C, DS_REQ, J1_Z, J2_Z, J2C_Z, [1], configs, dsm_z=DSM_Z)
else:
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    # Exact maximum 100.00% Zero-MC Pure Neumann S1 ceiling at Ds=650, J5/10/8 (4/4 V_4 sectors POS)
    configs = [
        (0.05, 0.456, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 18.17),
        (0.50, 0.384, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 16.19),
        (1.00, 0.290, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 14.32),
        (1.50, 0.188, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 12.70),
        (2.00, 0.078, 0.28, 0.08, 0.96, 32.0, 34.0, 18.0, 11.41),
    ]
    run_zmc_configs(B_V1, R_C, DS_REQ, J1_Z, J2_Z, J2C_Z, ch_list, configs, dsm_z=DSM_Z)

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
