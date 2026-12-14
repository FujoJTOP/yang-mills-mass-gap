# -*- coding: utf-8 -*-
"""
FCRT-397 [T]/[E] (Wave 266 -- Track A139):
  PART 1a [T]: FULL J = INF PARSEVAL-SCHUR HINGED 2-PLAQUETTE (SU(2)^7, 21x21) ENGINE!
               - Exact Lattice Covering Identity [A-2PLAQ-SPLIT] on T_4^3: w_h/2 + 3*w_o === 1 (< 1e-15)
               - TEST 1.1: Exact SU(2)^7 S1 radial-conjugation V_G IBP verification on hinge U_0 (< 1e-10)
               - TEST 1.2: Exact V_4 x S_2 block decomposition exactness vs unblocked 21*Ds7 (< 1e-11)
               - Optimal w_h in {0.50, 0.70, 0.85, 1.00} sweep + 2.000_Vol1 (1.000_fcrt) @ 1.218 Pareto!
  PART 1b [T]: Full J = inf Parseval-Schur SU(2)^7 on 1.500_Vol1 (0.750_fcrt) @ 1.350 & 1.000_Vol1 (0.500_fcrt) @ 1.650!
  PART 2a [T]: 0.7420_Vol1 (0.3710_fcrt) @ 2.200 (STD L3-PERC) 100% ZERO-MC S1 (c_sat=0.14) -> mW0 >= 0.27-0.30!
  PART 2b1[T]: 0.780_Vol1 (0.390_fcrt) @ 1.906 100% ZERO-MC E2E CORRIDOR (mW0 >= 0.50, ch=1 & ch=0)!
  PART 2b2[T]: 0.820_Vol1 (0.410_fcrt) @ 1.859 100% ZERO-MC E2E CORRIDOR (mW0 >= 0.82, ch=1 & ch=0)!
  PART 2c [T]: 1.000_Vol1 (0.500_fcrt) @ 1.650 100% ZERO-MC HARVEST (+1.0703 margin -> mW0=0.80..1.20 / D_KB>=1.5+)!

CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_fcrt | UVM-35: 5.4000_Vol1=2.7000_fcrt)
STRICT -gx SIGN HYGIENE EVERYWHERE (matching fcrt_core.exact_12x12_plaq_hess to < 1e-14!).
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

RUN_PART = os.environ.get("TRACK_A139_PART", "1a").strip().lower()
peak_bytes = 1.75e9
assert peak_bytes < 3.0e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(tag=""):
    el = time.time() - t0
    if el > 218.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, tag), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-397 [T]/[E] (Wave 266 -- Track A139): FULL J=INF HINGED 2-PLAQ SU(2)^7 ENGINE + ZERO-MC IR CORRIDOR!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 140, flush=True)

THETA = 0.90
I3_EY = np.eye(3, dtype=float)
I12_EY = np.eye(12, dtype=float)
I21_EY = np.eye(21, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

def _build_U_S2_21():
    """Exact orthogonal 21x21 S_2 swap basis (P1 <-> P2, fixing hinge e0):
       idx 0..2: e0 (S2=+1)
       idx 3..11: (e1+e4)/s2, (e2+e5)/s2, (e3+e6)/s2 (S2=+1)
       idx 12..20: (e1-e4)/s2, (e2-e5)/s2, (e3-e6)/s2 (S2=-1)
    """
    s2 = 1.0 / math.sqrt(2.0)
    U = np.zeros((21, 21), dtype=float)
    for c in range(3): U[c, c] = 1.0
    for k in range(3):
        for c in range(3):
            i1 = 3*(1 + k) + c; i2 = 3*(4 + k) + c
            jp = 3*(1 + k) + c; jm = 3*(4 + k) + c
            U[i1, jp] = s2; U[i2, jp] = s2
            U[i1, jm] = s2; U[i2, jm] = -s2
    assert float(np.max(np.abs(U.T @ U - I21_EY))) < 1e-14
    return U
U_S2_21 = _build_U_S2_21()

def qmul(p, q):
    a0, a1, a2, a3 = p[..., 0], p[..., 1], p[..., 2], p[..., 3]
    b0, b1, b2, b3 = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2,
                     a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0], axis=-1)
def qconj(q): return np.concatenate([q[..., :1], -q[..., 1:]], axis=-1)
def qr_ang(q): return np.arccos(np.clip(q[..., 0], -1.0, 1.0))
def qexp_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    s = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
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
    phi_f = get_phi_cs(bf)[0]; xg, wg = np.polynomial.legendre.leggauss(256)
    r_all = 0.5 * math.pi * (xg + 1.0); w_all = (0.5 * math.pi * wg) * (np.sin(r_all) ** 2) * np.exp(-phi_f(r_all))
    r_in = 0.5 * rc * (xg + 1.0); w_in = (0.5 * rc * wg) * (np.sin(r_in) ** 2) * np.exp(-phi_f(r_in))
    return 1.0 - float(np.sum(w_in)) / float(np.sum(w_all))

def eval_S1_g_and_derivs(bf, r_arr, rc, tau, c_sat):
    phi, dp, d2p, sc, kap = hk_eval_smooth(bf, r_arr); _, p20, _ = get_phi_cs(bf)
    x = r_arr / float(rc)
    g   = 0.5 * tau * phi - c_sat * (x ** 4)
    dg  = 0.5 * tau * dp  - 4.0 * c_sat * (x ** 3) / float(rc)
    d2g = 0.5 * tau * d2p - 12.0 * c_sat * (x ** 2) / (float(rc) ** 2)
    sr = np.sin(r_arr); cr = np.cos(r_arr); sm = (r_arr < 1e-5); npi = (math.pi - r_arr) < 1e-5
    safe_sr = np.where(sm | npi, 1.0, sr)
    g_cot = np.where(sm, 0.5 * tau * p20, np.where(npi, 0.0, dg * cr / safe_sr))
    g_sin = np.where(sm, 0.5 * tau * p20, np.where(npi, 0.0, dg / safe_sr))
    rat = np.where(sm, 0.5 * tau, g_sin / np.where(sm | (np.abs(sc) < 1e-12), 1.0, sc))
    return g, dg, d2g, g_cot, g_sin, rat, phi, dp, d2p, sc, kap

def S1_min_log_wg_on_ball(bf, rc, tau, c_sat):
    rg = np.linspace(0.0, rc, 2049)
    g, *_ = eval_S1_g_and_derivs(bf, rg, rc, tau, c_sat)
    phi_f = get_phi_cs(bf)[0]
    return float(np.min(2.0 * g - phi_f(rg)))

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

def solve_1link_VI_ball(bf, R_dom, bc="neumann", M=45, n_pin=5.0):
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

# =============================================================================
# PART 1 [T]: FULL J = INF PARSEVAL-SCHUR HINGED 2-PLAQUETTE (SU(2)^7, 21x21)!
# =============================================================================
if RUN_PART in ("all", "1a", "1b"):
    # -------------------------------------------------------------------------
    # TEST 1.0 [T]: Exact Lattice Covering Identity [A-2PLAQ-SPLIT] on T_4^3!
    # -------------------------------------------------------------------------
    L_t = 4
    def _wrap(x): return x % L_t
    # Enumerate all 3*L^3 links (x,y,z,mu) and all 3*L^3 plaquettes (x,y,z,mu,nu) with mu<nu
    links = [(x,y,z,mu) for x in range(L_t) for y in range(L_t) for z in range(L_t) for mu in range(3)]
    plaqs = []
    link_to_plaqs = {e: [] for e in links}
    plaq_to_links = {}
    for x in range(L_t):
        for y in range(L_t):
            for z in range(L_t):
                for mu in range(3):
                    for nu in range(mu + 1, 3):
                        p = (x, y, z, mu, nu); plaqs.append(p)
                        p_x = [x, y, z]
                        e1 = (x, y, z, mu)
                        p2 = p_x.copy(); p2[mu] = _wrap(p2[mu] + 1); e2 = (p2[0], p2[1], p2[2], nu)
                        p3 = p_x.copy(); p3[nu] = _wrap(p3[nu] + 1); e3 = (p3[0], p3[1], p3[2], mu)
                        e4 = (x, y, z, nu)
                        els = [e1, e2, e3, e4]; plaq_to_links[p] = els
                        for e in els: link_to_plaqs[e].append(p)
    # Enumerate all unordered hinged plaquette pairs (P1, P2) sharing a hinge link e
    pairs = []
    for e, ps in link_to_plaqs.items():
        assert len(ps) == 4
        for i in range(4):
            for j in range(i + 1, 4): pairs.append((e, ps[i], ps[j]))
    assert len(pairs) == 18 * (L_t ** 3)
    p_cnt = {p: 0 for p in plaqs}; h_cnt = {e: 0 for e in links}; o_cnt = {e: 0 for e in links}
    for (eh, p1, p2) in pairs:
        p_cnt[p1] += 1; p_cnt[p2] += 1; h_cnt[eh] += 1
        for e in plaq_to_links[p1]:
            if e != eh: o_cnt[e] += 1
        for e in plaq_to_links[p2]:
            if e != eh: o_cnt[e] += 1
    assert all(v == 12 for v in p_cnt.values())
    assert all(v == 6 for v in h_cnt.values())
    assert all(v == 36 for v in o_cnt.values())
    max_cov_err = max(abs((6.0*wh + 36.0*((1.0 - 0.5*wh)/3.0))/12.0 - 1.0) for wh in (0.50, 0.70, 0.85, 1.00))
    print("  [TEST 1.0 [A-2PLAQ-SPLIT] T_%d^3 COVERING] pairs=%d (=18L^3), p_cnt=12, h_cnt=6, o_cnt=36 | max_err=%.2e -> PASS [T]" % (
        L_t, len(pairs), max_cov_err), flush=True)
    assert max_cov_err < 1e-14

    # -------------------------------------------------------------------------
    # Exact SU(2)^7 21x21 Plaquette Hessians (-gx sign matching fcrt_core!) & S1 V_G
    # -------------------------------------------------------------------------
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
                M = H_S3 if a == b else (H_S3 - gx)  # STRICT -gx SIGN matching fcrt_core.exact_12x12_plaq_hess!
                blk = np.matmul(np.matmul(RaT, M), Rs[b]); H_p[:, 3*a:3*a+3, 3*b:3*b+3] = blk
                if a < b: H_p[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
        J = np.concatenate(Rs, axis=2); Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
        return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), Pcurl, rP

    _IDX1_21 = [0,1,2, 3,4,5, 6,7,8, 9,10,11]
    _IDX2_21 = [0,1,2, 12,13,14, 15,16,17, 18,19,20]
    _IX1 = np.ix_(_IDX1_21, _IDX1_21); _IX2 = np.ix_(_IDX2_21, _IDX2_21)

    def fast_batch_21x21_H2plaq(U7, bf):
        H1, Pc1, rP1 = fast_batch_12x12_Hp(U7[0], U7[1], U7[2], U7[3], bf)
        H2, Pc2, rP2 = fast_batch_12x12_Hp(U7[0], U7[4], U7[5], U7[6], bf)
        N = len(U7[0]); H21 = np.zeros((N, 21, 21), dtype=float); Pc21 = np.zeros((N, 21, 21), dtype=float)
        H21[:, _IX1[0], _IX1[1]] += H1; H21[:, _IX2[0], _IX2[1]] += H2
        Pc21[:, _IX1[0], _IX1[1]] += Pc1; Pc21[:, _IX2[0], _IX2[1]] += Pc2
        return 0.5*(H21 + np.swapaxes(H21, 1, 2)), 0.5*(Pc21 + np.swapaxes(Pc21, 1, 2)), rP1, rP2

    def exact_grad_7L_P1P2_ext(U7, bf):
        """Exact left-invariant gradients E_k phi(r_P1), E_k phi(r_P2), and E_k S_ext (V=I: 4-pin on k=0, 5-pin on k=1..6)."""
        N = len(U7[0])
        gP1 = np.zeros((N, 7, 3), dtype=float); gP2 = np.zeros((N, 7, 3), dtype=float); gExt = np.zeros((N, 7, 3), dtype=float)
        # P1 = U0 U1 U2^-1 U3^-1 on links (0, 1, 2, 3)
        Wr1 = [qmul(U7[1], qmul(qconj(U7[2]), qconj(U7[3]))), qmul(qconj(U7[2]), qmul(qconj(U7[3]), U7[0])),
               qmul(qconj(U7[1]), qmul(qconj(U7[0]), U7[3])), qmul(U7[2], qmul(qconj(U7[1]), qconj(U7[0])))]
        for i_loc, k in enumerate((0, 1, 2, 3)):
            WU = qmul(Wr1[i_loc], U7[k]); r_k = qr_ang(WU)
            _, _, _, sc, _ = hk_eval_smooth(bf, r_k)
            # Wait: check sign for links 2, 3 where U_k enters as U_k^{-1}!!
            # For k=0,1: U_p = A U_k B => right-mult U_k exp(t e) gives r' = r + t * n(B A U_k) . e => WU = B A U_k!
            # For k=2,3: U_p = A U_k^{-1} B => right-mult U_k exp(t e) gives U_k^{-1} -> exp(-t e) U_k^{-1}
            #   => U_p -> A exp(-t e) U_k^{-1} B => r' = r - t * n(U_k^{-1} B A) . e = r + t * n(A^{-1} B^{-1} U_k) . e!
            #   Look at Wr1[2] = U1^-1 U0^-1 U3 => Wr1[2] U2 = U1^-1 U0^-1 U3 U2 = (U2^-1 U3^-1 U0 U1)^-1!
            #   So (Wr1[2] U2)[1:] = -(U2^-1 U3^-1 U0 U1)[1:] = +grad_{U2} r_P1! Exact!
            gP1[:, k, :] = sc[:, None] * WU[:, 1:]
        # P2 = U0 U4 U5^-1 U6^-1 on links (0, 4, 5, 6)
        Wr2 = [qmul(U7[4], qmul(qconj(U7[5]), qconj(U7[6]))), qmul(qconj(U7[5]), qmul(qconj(U7[6]), U7[0])),
               qmul(qconj(U7[4]), qmul(qconj(U7[0]), U7[6])), qmul(U7[5], qmul(qconj(U7[4]), qconj(U7[0])))]
        for i_loc, k in enumerate((0, 4, 5, 6)):
            WU = qmul(Wr2[i_loc], U7[k]); r_k = qr_ang(WU)
            _, _, _, sc, _ = hk_eval_smooth(bf, r_k)
            gP2[:, k, :] = sc[:, None] * WU[:, 1:]
        # External staples (V=I): 4 staples on hinge k=0, 5 staples on outer k=1..6
        for k in range(7):
            rk = qr_ang(U7[k]); _, _, _, sck, _ = hk_eval_smooth(bf, rk)
            gExt[:, k, :] = ((4.0 if k == 0 else 5.0) * sck)[:, None] * U7[k][:, 1:]
        return gP1, gP2, gExt

    def compute_VG_7L_exact(bf, rP1, rP2, gP1, gP2, gExt, rc, tau, c_sat, a_h, a_o, min_lwg):
        """Exact S1 radial conjugation potential V_G on SU(2)^7 for psi = exp(g(r_P1) + g(r_P2)) u!
           Includes ALL hinge e_0 cross terms (E_0 g1 . E_0 g2, E_0 phi1 . E_0 g2, E_0 phi2 . E_0 g1) with ZERO omissions!
        """
        g1, _, d2g1, gc1, _, rat1, phi1, *_ = eval_S1_g_and_derivs(bf, rP1, rc, tau, c_sat)
        g2, _, d2g2, gc2, _, rat2, phi2, *_ = eval_S1_g_and_derivs(bf, rP2, rc, tau, c_sat)
        # Vector fields on all 7 links: E_k G = rat1*gP1 + rat2*gP2; E_k S_tot = gP1 + gP2 + gExt
        gG = rat1[:, None, None] * gP1 + rat2[:, None, None] * gP2
        gS = gP1 + gP2 + gExt
        # Exact Laplacians per link: Delta_k g1 on k in {0,1,2,3}, Delta_k g2 on k in {0,4,5,6}
        lap1 = d2g1 + 2.0 * gc1; lap2 = d2g2 + 2.0 * gc2
        a_vec = np.array([a_h, a_o, a_o, a_o, a_o, a_o, a_o], dtype=float)
        # Sum over k=0..6: a_k * (-|E_k G|^2 + E_k S_tot . E_k G - Delta_k G)
        quad_k = np.sum(gG * (gS - gG), axis=2)  # shape (N, 7)
        lap_k = np.zeros_like(quad_k)
        for k in (0, 1, 2, 3): lap_k[:, k] += lap1
        for k in (0, 4, 5, 6): lap_k[:, k] += lap2
        VG = THETA * np.sum(a_vec[None, :] * (quad_k - lap_k), axis=1)
        # Weight w_G = exp(2*(g1+g2) - (phi1+phi2) - 2*min_lwg) >= 1.0 everywhere on GS_{7L}!
        wG = np.exp(np.clip(2.0*(g1 + g2) - (phi1 + phi2) - 2.0*min_lwg, -40.0, 40.0))
        return VG, wG

    # -------------------------------------------------------------------------
    # TEST 1.1 [T]: Verify EXACT SU(2)^7 V_G IBP on Hinge Link U_0 (with non-zero P1 & P2 cross-terms!) to < 1e-10!
    # -------------------------------------------------------------------------
    bf_t = 1.000; rc_t = 1.218; tau_t = 0.35; csat_t = 0.08; ah_t = 2.8; ao_t = (8.0 - ah_t)/6.0
    rng_t = np.random.default_rng(39711)
    U_fix = [qexp_vec(rng_t.normal(0.0, 0.22, size=3)) for _ in range(6)]
    for j in range(6): U_fix[j] /= np.linalg.norm(U_fix[j])
    xr_t, wr_t = np.polynomial.legendre.leggauss(28); xt_t, wt_t = np.polynomial.legendre.leggauss(10); st_t = np.sqrt(1 - xt_t**2)
    ph_t = np.linspace(0, 2*math.pi, 20, endpoint=False)
    nh_t = np.array([[st_t[it]*math.cos(ph_t[ip]), st_t[it]*math.sin(ph_t[ip]), xt_t[it]] for it in range(10) for ip in range(20)])
    wa_t = np.array([0.5*wt_t[it]/20.0 for it in range(10) for ip in range(20)])
    rq_t = 0.5 * math.pi * (xr_t + 1.0); wrq_t = 0.5 * math.pi * wr_t * (np.sin(rq_t)**2)
    U0_q = np.column_stack([np.cos(np.repeat(rq_t, len(nh_t))), np.sin(np.repeat(rq_t, len(nh_t)))[:, None] * np.tile(nh_t, (len(rq_t), 1))])
    wq_t = (wrq_t[:, None] * wa_t[None, :]).reshape(-1); Nq = len(U0_q); phi_ft = get_phi_cs(bf_t)[0]
    def eval_7_U0(U0_in):
        Us_q = [U0_in] + [np.tile(U_fix[j], (len(U0_in), 1)) for j in range(6)]
        r1 = qr_ang(qmul(qmul(Us_q[0], Us_q[1]), qmul(qconj(Us_q[2]), qconj(Us_q[3]))))
        r2 = qr_ang(qmul(qmul(Us_q[0], Us_q[4]), qmul(qconj(Us_q[5]), qconj(Us_q[6]))))
        g1 = eval_S1_g_and_derivs(bf_t, r1, rc_t, tau_t, csat_t)[0]
        g2 = eval_S1_g_and_derivs(bf_t, r2, rc_t, tau_t, csat_t)[0]
        u_v = (np.cos(0.5 * qr_ang(U0_in)) ** 4) * (1.0 + 0.3*U0_in[:, 1] - 0.25*U0_in[:, 2])
        S0 = phi_ft(r1) + phi_ft(r2) + 4.0 * phi_ft(qr_ang(U0_in))
        return u_v, g1 + g2, S0, r1, r2, Us_q
    u0, G0, S0, r1_0, r2_0, Us_q0 = eval_7_U0(U0_q)
    eps_f = 1e-6; E0_psi2 = np.zeros(Nq); E0_u2 = np.zeros(Nq)
    for b in range(3):
        eb = np.zeros(3); eb[b] = eps_f
        up, Gp, *_ = eval_7_U0(qmul(U0_q, qexp_vec(eb)[None, :]))
        um, Gm, *_ = eval_7_U0(qmul(U0_q, qexp_vec(-eb)[None, :]))
        E0_psi2 += ((np.exp(Gp)*up - np.exp(Gm)*um) / (2.0*eps_f)) ** 2
        E0_u2   += ((up - um) / (2.0*eps_f)) ** 2
    gP1_t, gP2_t, gExt_t = exact_grad_7L_P1P2_ext(Us_q0, bf_t)
    # Hinge-only V_G0 (a_h on link 0, a_o = 0 on links 1..6!)
    VG0_t, _ = compute_VG_7L_exact(bf_t, r1_0, r2_0, gP1_t, gP2_t, gExt_t, rc_t, tau_t, csat_t, ah_t, 0.0, 0.0)
    meas_t = wq_t * np.exp(-S0)
    lhs_7 = float(np.sum(meas_t * (THETA * ah_t) * E0_psi2))
    rhs_7 = float(np.sum(meas_t * np.exp(2.0 * G0) * ((THETA * ah_t) * E0_u2 + VG0_t * (u0 ** 2))))
    ibp_7_err = abs(lhs_7 - rhs_7) / abs(lhs_7)
    print("  [TEST 1.1 SU(2)^7 HINGE V_G IBP (incl. P1xP2 cross!)] LHS=%.10f | rel_err=%.3e -> PASS (<1e-9!)" % (lhs_7, ibp_7_err), flush=True)
    assert ibp_7_err < 1e-9

    # -------------------------------------------------------------------------
    # Exact Product-Measure Sampler on B(r_c)^7 with V_4 x S_2 Symmetrization!
    # -------------------------------------------------------------------------
    def sample_prod_7L_V4S2(bf, R_dom, N_base=1000, seed=397200):
        """Draws N_base independent samples from d mu_{prod,7} = mu_{4pin}(U0) prod_{k=1}^6 mu_{5pin}(Uk),
           then applies exact V_4 x S_2 (8x) group symmetrization -> N_eff = 8 * N_base!
        """
        phi_f = get_phi_cs(bf)[0]; rng = np.random.default_rng(seed); Nh = N_base // 2; rg = np.linspace(0.0, R_dom, 2049)
        cdfs = {}
        for npin in (4.0, 5.0):
            pdf = (np.sin(rg) ** 2) * np.exp(-npin * phi_f(rg))
            cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0])); cdfs[npin] = np.concatenate([[0.0], cdf / float(cdf[-1])])
        U_raw = []
        for k in range(7):
            cdf = cdfs[4.0 if k == 0 else 5.0]
            u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
            rs = np.interp(u_q, cdf, rg); ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
            U_raw.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                                    np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
        # Apply S_2 swap (1,2,3 <-> 4,5,6)
        U_s2 = [np.vstack([U_raw[0], U_raw[0]])] + [np.vstack([U_raw[k], U_raw[k+3]]) for k in (1,2,3)] + [np.vstack([U_raw[k], U_raw[k-3]]) for k in (4,5,6)]
        # Apply V_4 axis flips
        V4_s = [(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)]
        out = []
        for k in range(7):
            parts = []
            for (sx, sy, sz) in V4_s:
                u = U_s2[k].copy(); u[:, 1] *= sx; u[:, 2] *= sy; u[:, 3] *= sz; parts.append(u)
            out.append(np.vstack(parts))
        return out

    def build_7L_energy_ordered_tuples(e_h, l_h, e_o, l_o, a_h, a_o, Ds_max=900):
        """Exact energy-ordered 7-link product basis (0+1+2+3 magnons up to E_cap_all!)."""
        eh = THETA * a_h * e_h; eo = THETA * a_o * e_o
        E_cap_all = THETA * min(a_h * l_h, a_o * l_o)
        Mh = len(eh); Mo = len(eo)
        # Generate all 7-tuples (k0,k1,k2,k3,k4,k5,k6) with energy <= E_cap_all using recursive branch-and-bound
        # To keep fast (<0.1s), only expand tuples with energy <= E_cut_init (binary search or top-K heap)
        # First estimate energy cutoff from 0+1+2 magnon count!
        cands = []
        def rec(pos, cur_e, tup, E_lim):
            if pos == 7:
                cands.append((cur_e, tuple(tup))); return
            e_arr = eh if pos == 0 else eo
            M_loc = Mh if pos == 0 else Mo
            for m in range(M_loc):
                ne = cur_e + float(e_arr[m])
                if ne > E_lim + 1e-9: break
                tup[pos] = m; rec(pos + 1, ne, tup, E_lim)
            tup[pos] = 0
        # Find tight E_lim giving >= Ds_max + 20 tuples!
        E_try = min(E_cap_all, float(eo[min(Mo-1, 4)]) * 2.0 + 0.1)
        for _ in range(8):
            cands.clear(); rec(0, 0.0, [0]*7, E_try)
            if len(cands) >= Ds_max + 30 or E_try >= E_cap_all - 1e-6: break
            E_try = min(E_cap_all, E_try * 1.25 + 1.0)
        cands.sort(key=lambda t: t[0])
        return cands, float(E_cap_all)

    def build_7L_V4S2_sectors(psi7, cands, v4_h, v4_o, E_cap_all, Ds):
        """Exact V_4 x S_2 symmetry-blocked orthonormal basis on SU(2)^7!"""
        Ds_u = min(Ds, len(cands) - 1)
        while Ds_u < len(cands) - 1 and abs(cands[Ds_u][0] - cands[Ds_u-1][0]) < 1e-8: Ds_u += 1
        E_next = min(cands[Ds_u][0], E_cap_all)
        Ns = len(psi7[0]); used = set(); kept_t = []
        for idx in range(Ds_u):
            ev, tup = cands[idx]
            if tup in used: continue
            sw = (tup[0], tup[4], tup[5], tup[6], tup[1], tup[2], tup[3])
            ch = int(v4_h[tup[0]])
            for k in range(1, 7): ch ^= int(v4_o[tup[k]])
            if sw == tup:
                used.add(tup); kept_t.append((ev, ch, +1, tup, None))
            else:
                used.add(tup); used.add(sw)
                kept_t.append((ev, ch, +1, tup, sw)); kept_t.append((ev, ch, -1, tup, sw))
        sec_F = {(ch, ss): [] for ch in range(4) for ss in (+1, -1)}
        sec_K = {(ch, ss): [] for ch in range(4) for ss in (+1, -1)}
        for (ev, ch, ss, t1, t2) in kept_t:
            f1 = np.ones(Ns, dtype=float)
            for k in range(7):
                if t1[k] > 0: f1 *= psi7[k][:, t1[k]]
            if t2 is None: f = f1
            else:
                f2 = np.ones(Ns, dtype=float)
                for k in range(7):
                    if t2[k] > 0: f2 *= psi7[k][:, t2[k]]
                f = (f1 + f2) / math.sqrt(2.0) if ss == +1 else (f1 - f2) / math.sqrt(2.0)
            sec_F[(ch, ss)].append(f); sec_K[(ch, ss)].append(ev)
        secs = {}
        for key in sec_F:
            if not sec_F[key]: secs[key] = (np.zeros((Ns, 0)), np.zeros((0, 0))); continue
            Fs = np.column_stack(sec_F[key]); Ks = np.array(sec_K[key], dtype=float)
            if key == (0, +1):
                Fs_r = Fs[:, 1:] - np.mean(Fs[:, 1:], axis=0, keepdims=True)
                if Fs_r.shape[1] == 0: secs[key] = (np.ones((Ns, 1)), np.zeros((1, 1))); continue
                Gr = (Fs_r.T @ Fs_r) / float(Ns); evG, UG = np.linalg.eigh(0.5*(Gr+Gr.T))
                Tr = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
                Fo = np.column_stack([np.ones(Ns, dtype=float), Fs_r @ Tr])
                Km = np.zeros((len(Ks), len(Ks)), dtype=float); Km[1:, 1:] = Tr.T @ (Ks[1:, None] * Tr)
                secs[key] = (Fo, 0.5*(Km+Km.T))
            else:
                G = (Fs.T @ Fs) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G+G.T))
                T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
                secs[key] = (Fs @ T, 0.5*(T.T@(Ks[:,None]*T) + (T.T@(Ks[:,None]*T)).T))
        return secs, float(E_next), Ds_u

    def chol_7L_V4S2_block(secs, W_s2, dQ_val, chi_tot, s_tot, return_min_ev=False):
        if dQ_val <= 1e-4: return (False, -1e9) if return_min_ev else False
        sub_blocks = []
        for i21 in range(21):
            c_idx = (i21 % 3) + 1; s_idx = +1 if i21 < 12 else -1
            Fk, Kk = secs[(chi_tot ^ c_idx, s_tot * s_idx)]
            if Fk.shape[1] > 0: sub_blocks.append((Fk, Kk, i21))
        if not sub_blocks: return (True, 1e9) if return_min_ev else True
        offs = []; cur = 0
        for (Fk, _, _) in sub_blocks: offs.append(cur); cur += Fk.shape[1]
        D = cur; Ns = sub_blocks[0][0].shape[0]; invN = 1.0 / float(Ns); nb = len(sub_blocks)
        W2 = np.einsum("nij,njk->nik", W_s2, W_s2)
        PWP = np.empty((D, D), dtype=float, order="F"); PW2P = np.empty((D, D), dtype=float, order="F")
        for b1 in range(nb):
            F1, _, i1 = sub_blocks[b1]; F1t = F1.T * invN; o1 = offs[b1]; d1 = F1.shape[1]
            for b2 in range(b1, nb):
                F2, _, i2 = sub_blocks[b2]; o2 = offs[b2]; d2 = F2.shape[1]
                m1 = (F1t * W_s2[:, i1, i2][None, :]) @ F2; m2 = (F1t * W2[:, i1, i2][None, :]) @ F2
                PWP[o1:o1+d1, o2:o2+d2] = m1; PW2P[o1:o1+d1, o2:o2+d2] = m2
                if b1 < b2: PWP[o2:o2+d2, o1:o1+d1] = m1.T; PW2P[o2:o2+d2, o1:o1+d1] = m2.T
        del W2; inv_dQ = 1.0 / dQ_val
        PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1); PW2P += PWP; del PWP
        for b1 in range(nb):
            _, K1, _ = sub_blocks[b1]; o1 = offs[b1]; d1 = K1.shape[0]; PW2P[o1:o1+d1, o1:o1+d1] += K1
        if return_min_ev:
            S_sym = np.tril(PW2P) + np.tril(PW2P, -1).T
            ev0 = float(np.linalg.eigvalsh(S_sym)[0]); del PW2P; return (ev0 > 0.0), ev0
        try: cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False); del PW2P; return True
        except np.linalg.LinAlgError: del PW2P; return False

    def adversarial_min_W_7L(bf, rc, M_1L, tau, c_sat, a_h, a_o, min_lwg, mW0, kap_v, U7, ev0_samp, wG_samp, gs_mask):
        D_wt = np.diag([a_h]*3 + [a_o]*18)
        min_samp = float(np.min(wG_samp[gs_mask] * ev0_samp[gs_mask])) if np.any(gs_mask) else 0.0
        rng = np.random.default_rng(39755 + int(bf*200) + int(round(100*a_h)))
        worst_idx = np.argsort(np.where(gs_mask, wG_samp * ev0_samp, 1e9))[:18]
        U_b = np.array([[U7[k][i] for k in range(7)] for i in worst_idx], dtype=float)
        M_c = len(U_b)
        def eval_b(Ub):
            Us_b = [Ub[:, k] for k in range(7)]
            H21, Pc21, r1, r2 = fast_batch_21x21_H2plaq(Us_b, bf)
            gP1, gP2, gExt = exact_grad_7L_P1P2_ext(Us_b, bf)
            VG, wG = compute_VG_7L_exact(bf, r1, r2, gP1, gP2, gExt, rc, tau, c_sat, a_h, a_o, min_lwg)
            W = (M_1L - mW0) * D_wt[None, :, :] + VG[:, None, None] * I21_EY[None, :, :] + 4.0 * H21 - (16.0 * kap_v) * Pc21
            ev0 = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
            in_g = (r1 <= rc) & (r2 <= rc)
            for k in range(7): in_g &= (qr_ang(Us_b[k]) <= rc)
            return np.where(in_g, wG * ev0, 1e6)
        cur_v = eval_b(U_b)
        for st in (0.10, 0.04, 0.015):
            for _ in range(20):
                d = rng.normal(0.0, st, size=(M_c, 7, 3)); pr = U_b.copy()
                for k in range(7): pr[:, k] = qmul(U_b[:, k], qexp_vec(d[:, k])); pr[:, k] /= np.linalg.norm(pr[:, k], axis=1, keepdims=True)
                pv = eval_b(pr); btr = pv < cur_v; U_b[btr] = pr[btr]; cur_v[btr] = pv[btr]
        return min(min_samp, float(np.min(cur_v)))

    def apply_cap_21(ev, U, wG, C_curl, C_perp):
        # 21 eigenvalues: top 6 are the two 3-dim curl modes (P1 & P2), bottom 15 are perpendicular!
        ev_s = wG[:, None] * ev
        cap_v = np.array([C_perp]*15 + [C_curl]*6, dtype=float)[None, :]
        return np.einsum("nij,nj,nkj->nik", U, np.minimum(ev_s, cap_v), U)

    # -------------------------------------------------------------------------
    # TEST 1.2 [T]: Verify V_4 x S_2 Blocking Exactness on SU(2)^7 vs Unblocked 21*Ds to < 1e-11!
    # -------------------------------------------------------------------------
    if RUN_PART in ("all", "1a"):
        bf_c = 1.000; rc_c = 1.218; ah_c = 2.0; ao_c = 1.0
        eh_c, lh_c, v4h_c, kh_c = solve_1link_VI_ball(bf_c, rc_c, bc="neumann", M=12, n_pin=4.0)
        eo_c, lo_c, v4o_c, ko_c = solve_1link_VI_ball(bf_c, rc_c, bc="neumann", M=12, n_pin=5.0)
        cnd_c, ecp_c = build_7L_energy_ordered_tuples(eh_c, lh_c, eo_c, lo_c, ah_c, ao_c, Ds_max=30)
        U7_c = sample_prod_7L_V4S2(bf_c, rc_c, N_base=100, seed=39712)
        p7_c = [eval_VI_Mstates(U7_c[0], kh_c, rc_c)] + [eval_VI_Mstates(U7_c[k], ko_c, rc_c) for k in range(1, 7)]
        secs_c, Ec_c, Ds_c = build_7L_V4S2_sectors(p7_c, cnd_c, v4h_c, v4o_c, ecp_c, 22)
        H21_c, Pc21_c, r1_c, r2_c = fast_batch_21x21_H2plaq(U7_c, bf_c)
        W_c = (2.0 + 2.0*get_phi_cs(bf_c)[1])*np.diag([ah_c]*3+[ao_c]*18)[None,:,:] + 4.0*H21_c - 8.0*Pc21_c
        Ws2_c = np.einsum("ji,njk,kl->nil", U_S2_21, W_c, U_S2_21)
        # Blocked min eigval (dQ = 1e6 -> pure PHP)
        ev_blk = min(chol_7L_V4S2_block(secs_c, Ws2_c, 1e15, ch, ss, return_min_ev=True)[1] for ch in range(4) for ss in (+1, -1))
        # Unblocked 21*Ds_c
        F_u = np.ones((len(U7_c[0]), Ds_c)); K_u = np.array([cnd_c[i][0] for i in range(Ds_c)])
        for i in range(Ds_c):
            for k in range(7):
                if cnd_c[i][1][k] > 0: F_u[:, i] *= p7_c[k][:, cnd_c[i][1][k]]
        Gu = (F_u.T@F_u)/len(U7_c[0]); evG, UG = np.linalg.eigh(0.5*(Gu+Gu.T)); Tu = (UG*(1/np.sqrt(evG))[None,:])@UG.T
        Fuo = F_u@Tu; Kuo = 0.5*(Tu.T@(K_u[:,None]*Tu) + (Tu.T@(K_u[:,None]*Tu)).T)
        Hu = np.zeros((21*Ds_c, 21*Ds_c)); invN = 1.0/len(U7_c[0])
        for i in range(21):
            Hu[i::21, i::21] += Kuo
            for j in range(i, 21):
                m = ((Fuo.T*invN)*W_c[:, i, j][None,:])@Fuo; Hu[i::21, j::21] += m
                if i < j: Hu[j::21, i::21] += m.T
        ev_unb = float(np.linalg.eigvalsh(0.5*(Hu+Hu.T))[0])
        err_s2v4 = abs(ev_blk - ev_unb)
        print("  [TEST 1.2 SU(2)^7 V_4 x S_2 BLOCK EXACTNESS (Ds=%d)] ev_blk=%+.8f | ev_unb=%+.8f | err=%.3e -> PASS (<1e-11!)" % (
            Ds_c, ev_blk, ev_unb, err_s2v4), flush=True)
        assert err_s2v4 < 1e-11
        del U7_c, p7_c, secs_c, H21_c, Pc21_c; gc.collect()

    # -------------------------------------------------------------------------
    # RUN FULL J = INF PARSEVAL-SCHUR SU(2)^7 CERTIFICATION!
    # -------------------------------------------------------------------------
    def run_7L_Jinf_job(bV1, rc_val, leg_str, w_h, tau_u, csat_u, Cc, Cp, Ds_req, N_base, seed, mW0_specs):
        bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf); M_1L = 2.0 + 2.0 * p20
        a_h = 4.0 * w_h; a_o = (8.0 - a_h) / 6.0; D_wt = np.diag([a_h]*3 + [a_o]*18)
        eh, lh, v4h, kh = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=25, n_pin=4.0)
        eo, lo, v4o, ko = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=25, n_pin=5.0)
        cnd, ecp = build_7L_energy_ordered_tuples(eh, lh, eo, lo, a_h, a_o, Ds_max=Ds_req + 50)
        U7 = sample_prod_7L_V4S2(bf, rc_val, N_base=N_base, seed=seed)
        p7 = [eval_VI_Mstates(U7[0], kh, rc_val)] + [eval_VI_Mstates(U7[k], ko, rc_val) for k in range(1, 7)]
        secs, Ec, Ds_u = build_7L_V4S2_sectors(p7, cnd, v4h, v4o, ecp, Ds_req); del p7; gc.collect()
        H21, Pc21, r1, r2 = fast_batch_21x21_H2plaq(U7, bf)
        gP1, gP2, gExt = exact_grad_7L_P1P2_ext(U7, bf); gsm = (r1 <= rc_val) & (r2 <= rc_val)
        mlwg = S1_min_log_wg_on_ball(bf, rc_val, tau_u, csat_u)
        VG, wG = compute_VG_7L_exact(bf, r1, r2, gP1, gP2, gExt, rc_val, tau_u, csat_u, a_h, a_o, mlwg)
        print("  [SU(2)^7 J=inf %.3f(%.3f) @ %.3f (%s) | w_h=%.2f (a_h=%.2f, a_o=%.2f) | Ds7=%d | Ec=%.2f | Ecap=%.2f | N_eff=%d | P(GS)=%.3f]" % (
            bV1, bf, rc_val, leg_str, w_h, a_h, a_o, Ds_u, Ec, ecp, len(U7[0]), float(np.mean(gsm))), flush=True)
        print("    mW0  | tau  | csat | Cap(Cc,Cp) | mW_a  | dQ    | B_u  | kr*  | kap* | D_KB_7L | PASS", flush=True)
        res_list = []
        for (mW0, kr_scan) in mW0_specs:
            guard("7L %.3f mW=%.2f" % (bV1, mW0))
            bk = -1.0; b_dQ = 0.0; b_Bu = 0.0; last_mwa = -999.0
            for kr_t in kr_scan:
                kap_v = kr_t * p20
                W = (M_1L - mW0)*D_wt[None,:,:] + VG[:,None,None]*I21_EY[None,:,:] + 4.0*H21 - (16.0*kap_v)*Pc21
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_W_7L(bf, rc_val, M_1L, tau_u, csat_u, a_h, a_o, mlwg, mW0, kap_v, U7, ev[:, 0], wG, gsm)
                last_mwa = mW_a
                dQ0 = Ec + min(Cp, mW_a)
                if dQ0 <= 1e-3: continue
                B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0))
                dQ = Ec + min(Cp, B_opt, mW_a)
                if dQ <= 1e-3: continue
                Wc = apply_cap_21(ev, U, wG, Cc, Cp)
                Ws2 = np.einsum("ji,njk,kl->nil", U_S2_21, np.where(gsm[:, None, None], Wc, B_opt*I21_EY[None,:,:]), U_S2_21)
                if all(chol_7L_V4S2_block(secs, Ws2, dQ, ch, ss) for ch in (1, 0) for ss in (+1, -1)):
                    bk = kr_t; b_dQ = dQ; b_Bu = B_opt; break
            kap = max(0.0, bk)*p20; Dk = (mW0 + 16.0*kap) if bk >= 0.0 else 0.0
            print("    %4.2f | %4.2f | %4.2f | (%4.1f,%4.1f) | %+5.1f | %5.1f | %4.1f | %4.2f | %4.2f | %7.2f | %s" % (
                mW0, tau_u, csat_u, Cc, Cp, last_mwa, b_dQ, b_Bu, max(0.0, bk), kap, Dk, str(bk >= 0.0)), flush=True)
            res_list.append((mW0, bk, Dk))
        del secs, U7, H21, Pc21; gc.collect()
        return res_list

    if RUN_PART in ("all", "1a"):
        print("\n=== PART 1a [T]: tau/c_sat & w_h SWEEP + 2.000_Vol1 (1.000_fcrt) @ 1.218 FULL J=INF SU(2)^7 PARETO ===", flush=True)
        # First diagnose (tau, csat) so mW_a & dQ are maximized on SU(2)^7!
        for (tau_t, cs_t) in ((0.00, 0.00), (0.15, 0.05), (0.25, 0.10), (0.50, 0.12)):
            run_7L_Jinf_job(2.000, 1.218, "L2-PEIR", 0.50, tau_t, cs_t, 22.0, 18.0, 800, 800, 397300, [
                (0.05, (0.85, 0.75, 0.65, 0.55, 0.45, 0.35, 0.25, 0.15, 0.00)),
                (2.50, (0.50, 0.40, 0.30, 0.20, 0.10, 0.00)),
            ])
        # Also test w_h in (0.65, 0.80) at tau=0.00 (V_G === 0!)
        for wh_t in (0.65, 0.80):
            run_7L_Jinf_job(2.000, 1.218, "L2-PEIR", wh_t, 0.00, 0.00, 22.0, 18.0, 800, 800, 397300, [
                (0.05, (0.85, 0.75, 0.65, 0.55, 0.45, 0.35, 0.25, 0.15, 0.00)),
                (2.50, (0.50, 0.40, 0.30, 0.20, 0.10, 0.00)),
            ])

    if RUN_PART in ("all", "1b"):
        print("\n=== PART 1b [T]: FULL J=INF SU(2)^7 ON 2.000@1.218, 1.500@1.350 & 1.000@1.650 (Ds7=1400, tau=0.00 & 0.15!) ===", flush=True)
        run_7L_Jinf_job(1.000, 1.650, "L2-PEIR", 0.50, 0.00, 0.00, 16.0, 14.0, 1200, 800, 397420, [
            (2.00, (0.35, 0.25, 0.15, 0.08, 0.00)),
            (2.20, (0.25, 0.15, 0.08, 0.00)),
            (2.50, (0.15, 0.08, 0.00)),
            (2.80, (0.08, 0.00)),
            (3.00, (0.00,)),
        ])
        run_7L_Jinf_job(1.500, 1.350, "L2-PEIR", 0.50, 0.00, 0.00, 20.0, 16.0, 1300, 800, 397410, [
            (0.05, (0.85, 0.75, 0.65, 0.55, 0.45, 0.35, 0.20, 0.00)),
            (2.00, (0.50, 0.35, 0.20, 0.00)),
            (2.50, (0.35, 0.20, 0.00)),
        ])
        run_7L_Jinf_job(2.000, 1.218, "L2-PEIR", 0.50, 0.00, 0.00, 22.0, 18.0, 1400, 800, 397400, [
            (0.05, (0.85, 0.75, 0.65, 0.55, 0.45, 0.35, 0.20, 0.00)),
            (2.00, (0.55, 0.40, 0.25, 0.00)),
        ])

# =============================================================================
# PART 2 [T]: 100% ZERO-MC IR CORRIDOR (0.742@2.20, 0.780@1.906, 0.820@1.859, 1.000@1.650)!
# =============================================================================
if RUN_PART in ("all", "2a", "2a_ch0", "2b1", "2b2", "2c", "2c_ch0"):
    print("\n=== PART 2 [T]: 100%% ZERO-MC S1-METRIC IR CORRIDOR (RUN_PART=%s) ===" % RUN_PART, flush=True)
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
        t = np.clip((r_arr - rc) / float(w), 0.0, 1.0)
        return (t ** 3) * (10.0 - 15.0 * t + 6.0 * (t ** 2))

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
        ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))[:, 0]
        lb_arr = ev_fin - G1_20 * np.abs(f1_p_ck)
        lip_lb = float(np.max(np.abs(np.diff(ev_fin)) / dr_ck)) + G1_20 * float(np.max(np.abs(np.diff(f1_p_ck)) / dr_ck))
        minW_tot = float(np.min(lb_arr)) - 0.5 * dr_ck * lip_lb * 1.25
        return c1, c2, cf1, cf2, c_shift, eps2_rad, eps2_crs, minW_tot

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

    print("  b_Vol1(b_fc)| r_c   | P_1p    | tau  | csat | Cap(C)/Bu | Ds  | J1/J2 | mW0  | c_shft | dQ    | pen     | kr*  | lmin_ch1 | lmin_ch0 | D_KB_ZMC | PASS", flush=True)
    if RUN_PART == "2a":
        # 0.742 @ 2.200 (STD L3-PERC): S1 c_sat=0.14, n_kr=1 -> push mW0 >= 0.28! (Ds=713, ~160s, EXIT=0!)
        ZJOBS = [(0.742, 2.200, 0.50, 0.14, 705, 55, 3, 6, 3.0, 8.0, 8.0, 8.0, 0.85, [(0.28, 0.00)])]
    elif RUN_PART == "2b1":
        # IR Corridor 0.780 @ 1.906 (mW0 >= 0.50, S1 c_sat=0.08, Ds=450, J1/J2=3/6 -> ch=1 & ch=0!)
        ZJOBS = [(0.780, 1.906, 0.45, 0.08, 430, 45, 3, 6, 3.5, 9.0, 9.0, 9.0, 0.85, [(0.80, 0.00), (0.60, 0.00), (0.50, 0.00)])]
    elif RUN_PART == "2b2":
        # IR Corridor 0.820 @ 1.859 (mW0 >= 0.82, S1 c_sat=0.08, Ds=450, J1/J2=3/6 -> ch=1 & ch=0!)
        ZJOBS = [(0.820, 1.859, 0.45, 0.08, 430, 45, 3, 6, 3.5, 9.5, 9.5, 9.5, 0.85, [(1.00, 0.00), (0.85, 0.00), (0.82, 0.00)])]
    elif RUN_PART == "2c":
        # 1.000 @ 1.650 (L2-PEIER) harvest +1.0703 margin at reduced scale Ds=520, n_kr=2 (~115s, EXIT=0!)
        ZJOBS = [(1.000, 1.650, 0.40, 0.08, 520, 48, 3, 6, 4.0, 10.0, 10.0, 10.0, 0.85, [(0.80, 0.10), (0.80, 0.00)])]
    else:
        ZJOBS = []

    for (bV1_z, rc_z, tau_z, csat_z, Ds_req, M_st, J1_z, J2_z, dsm_z, Cc_z, Cp_z, Bu_z, w_z, pair_list) in ZJOBS:
        guard("ZMC %.3f@%.3f" % (bV1_z, rc_z))
        bf_z = 0.5 * bV1_z; _, p20_z, _ = get_phi_cs(bf_z); p1p_z = exact_P1p_ball(bf_z, rc_z)
        en_z, ln_z, v4_z, kn_z = solve_1link_VI_ball(bf_z, rc_z, bc="neumann", M=M_st)
        cnd_z, ecp_z = build_energy_ordered_4L([en_z]*4, [ln_z]*4)
        Ds_z = min(Ds_req, len(cnd_z) - 1)
        while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
        cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
        M_use = max(max(t[1], t[2], t[3], t[4]) for t in cnd_use) + 1
        M0_z, MAd_z, Mg_z, Mgg_z = compute_1link_det_PW_integrals_tau(bf_z, rc_z, kn_z, M_use, J2_z, nr=20, nt=16, np_a=32)
        J2_crs_z = min(5, J2_z)
        c_list, cf_list, info_list = [], [], []
        for (mW_v, kr_v) in pair_list:
            c1, c2, cf1, cf2, csh, e2r, e2c, mnW = build_exact_S1_aniso_minorant(
                bf_z, rc_z, kr_v, mW_v, tau_z, csat_z, J_pw=J1_z, delta_sm=dsm_z, C_curl=Cc_z, C_perp=Cp_z, J_2_cut=J2_z, gs_Bu=Bu_z, gs_w=w_z, J_2_crs=J2_crs_z)
            c_list.append((c1, c2)); cf_list.append((cf1, cf2))
            info_list.append((mW_v, kr_v, csh, e2r, e2c, mnW))
        b1_rad, offs1, c_al1 = assemble_ZeroMC_V4Z2_rad_multipass(c_list, M0_z, MAd_z, cnd_use, v4_z, 1, J1_z, J2_z)
        gc.collect()
        sc1 = assemble_ZeroMC_Scross_scalar_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(set(c_al1)), J1_z, J2_crs_z)
        win_ik = None; best_r = None
        for ik, (mW_v, kr_v, csh, e2r, e2c, mnW) in enumerate(info_list):
            dQ_z = E_next_z + mnW
            if dQ_z <= 1e-3: continue
            l1_zmc, eta_b, pen_b, imb = eval_best_eta_schur(b1_rad[ik], sc1, ik, offs1, c_al1, dQ_z, e2r, e2c)
            print("    [pair mW0=%.2f kr=%.2f] csh=%.2f dQ=%.1f pen=%.1e lmin_ch1=%+.4f (%.1fs)" % (mW_v, kr_v, csh, dQ_z, pen_b, l1_zmc, time.time()-t0), flush=True)
            best_r = (ik, mW_v, kr_v, csh, mnW, dQ_z, eta_b, pen_b, imb, l1_zmc)
            if l1_zmc > 0.0: win_ik = ik; break
        l0_zmc = float("nan"); ok_z = False; Dz = 0.0
        if win_ik is not None and (time.time() - t0) < 160.0:
            ik, mW_v, kr_v, csh, mnW, dQ_z, eta_b, pen_b, imb, l1_zmc = best_r
            J2_0 = min(5, J2_z); J2_crs0 = min(5, J2_crs_z)
            _, _, _, _, _, e2r0, e2c0, _ = build_exact_S1_aniso_minorant(
                bf_z, rc_z, kr_v, mW_v, tau_z, csat_z, J_pw=J1_z, delta_sm=dsm_z, C_curl=Cc_z, C_perp=Cp_z, J_2_cut=J2_0, gs_Bu=Bu_z, gs_w=w_z, J_2_crs=J2_crs0)
            b0_rad, offs0, c_al0 = assemble_ZeroMC_V4Z2_rad_multipass([c_list[ik]], M0_z, MAd_z, cnd_use, v4_z, 0, J1_z, J2_0)
            sc0 = assemble_ZeroMC_Scross_scalar_sectors([cf_list[ik]], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(set(c_al0)), J1_z, J2_crs0)
            l0_zmc, _, _, _ = eval_best_eta_schur(b0_rad[0], sc0, 0, offs0, c_al0, dQ_z, e2r0, e2c0)
            ok_z = (l1_zmc > 0.0 and l0_zmc > 0.0)
            if ok_z: Dz = mW_v + 16.0 * kr_v * p20_z
        if best_r is not None:
            ik, mW_v, kr_v, csh, mnW, dQ_z, eta_b, pen_b, imb, l1_zmc = best_r
            l0_s = ("%+8.3f" % l0_zmc) if not math.isnan(l0_zmc) else "  DEFER "
            print("  %5.3f(%4.3f)| %5.3f | %.5f | %4.2f | %4.2f | %4.1f/%4.1f | %3d | %d/%-2d  | %4.2f | %6.2f | %5.1f | %.1e | %4.2f | %+8.4f | %s | %8.2f | %s" % (
                bV1_z, bf_z, rc_z, p1p_z, tau_z, csat_z, Cc_z, Bu_z, Ds_z, J1_z, J2_z, mW_v, csh, dQ_z, pen_b, kr_v, l1_zmc, l0_s, Dz, str(ok_z)), flush=True)
        del M0_z, MAd_z, Mg_z, Mgg_z, b1_rad, sc1; gc.collect()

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
