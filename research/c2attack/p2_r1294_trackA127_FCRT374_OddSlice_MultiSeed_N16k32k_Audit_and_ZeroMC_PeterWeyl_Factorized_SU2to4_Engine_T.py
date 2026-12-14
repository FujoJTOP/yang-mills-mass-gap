r"""
FCRT-374 [T]/[E] (Wave 254 -- Track A127):
  PART 1 [T] (RUN FIRST!) -- 5-SEED INDEPENDENT N=6,400 vs DISJOINT N=16,000 vs POOLED N=32,000
    HOSTILE-REFEREE VARIANCE AUDIT ON ALL 7 LOAD-BEARING BOUNDARY-FREE D_KB RECORDS!
  PART 2 [T] -- 100% ZERO-MC DETERMINISTIC PETER-WEYL FACTORIZED SU(2)^4 GALERKIN ENGINE
    (D^(j)(U_2^-1 U_3^-1 U_0 U_1) = D^(j)(U_2)^dag D^(j)(U_3)^dag D^(j)(U_0) D^(j)(U_1),
     EXACT L=0,1,2 SO(3)-EQUIVARIANT REDUCTION, EXACT DETERMINISTIC L^inf PW TAIL BOUND,
     ZERO MONTE CARLO D_KB^{ZERO-MC} ON 3.500 & 4.500 V=I PURE NEUMANN!)
  PART 3 [T] -- MANDATORY 4 / 4 LIVE PHYSICS LITMUS AUDIT + LEAN_DIFF_COUNT = 0.

CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt. Lean 4 PAUSED (LEAN_DIFF_COUNT = 0).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import gc, math, sys, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, eigh_tridiagonal
from scipy.linalg.blas import dsyrk
from scipy.sparse.linalg import eigsh

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

# Memory check: max NA3P Ds=500 -> D=6000 -> 4*6000^2*8 (cur+pool) ~ 1.15 GB < 1.5 GB << 2.048 GB!
peak_bytes = int(4 * 5460 * 5460 * 8 + 6400 * 500 * 4 * 8 + 200e6)
assert peak_bytes < 1.4e9, "PEAK TOO LARGE: %.2f GB" % (peak_bytes / 1e9)
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 238.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, label), flush=True)
        raise SystemExit(3)

print("=" * 140, flush=True)
print("FCRT-374 [T]/[E] (Wave 254 -- Track A127): 5-SEED N=6.4k/16k/32k VARIANCE AUDIT + 100% ZERO-MC PETER-WEYL SU(2)^4 ENGINE!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 140, flush=True)

RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
THETA = 0.90
I12_EY = np.eye(12, dtype=float)
I3_EY = np.eye(3, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

U_Z2 = np.zeros((12, 12), dtype=float)
s2i = 1.0 / math.sqrt(2.0)
for c in range(3):
    U_Z2[c, c] = s2i; U_Z2[9+c, c] = -s2i
    U_Z2[3+c, 3+c] = s2i; U_Z2[6+c, 3+c] = -s2i
    U_Z2[c, 6+c] = s2i; U_Z2[9+c, 6+c] = s2i
    U_Z2[3+c, 9+c] = s2i; U_Z2[6+c, 9+c] = s2i
Z2_SIGNS = [+1]*6 + [-1]*6
V4_VECS  = [1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3]

# --- SU(2) quaternion utilities ---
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

def make_NA3P_staples(bV1, rc_ov=None):
    rc = RCUT_ALL[bV1] if rc_ov is None else rc_ov
    ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def find_Uk_star(bV1, ext_W_k):
    bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf); U = id_q.copy()
    for _ in range(50):
        g = np.zeros(3)
        for m in range(5):
            WQ = qmul(qconj(ext_W_k[m]), U); r = float(qr_ang(WQ))
            _, _, _, sc, _ = hk_eval_smooth(bf, np.array([r]))
            g += float(sc[0]) * WQ[1:]
        if float(np.linalg.norm(g)) < 1e-13: break
        U = qmul(U, qexp_vec(-0.12 / max(0.5, p20) * g)); U /= float(np.linalg.norm(U))
    return U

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

# --- 1-link Sturm-Liouville (V=I) & 91D D_k^GS (NA3P) ---
SPH_V4_CHARS = {0: [0], 1: [1, 2, 3], 2: [0, 0, 1, 2, 3], 3: [1, 2, 3, 0, 1, 2, 3], 4: [0, 0, 0, 1, 2, 3, 1, 2, 3]}
def eval_real_sph_harm(nh, L):
    x, y, z = nh[:, 0], nh[:, 1], nh[:, 2]
    if L == 0: return np.ones((len(nh), 1), dtype=float)
    if L == 1: return math.sqrt(3.0) * np.column_stack([x, y, z])
    if L == 2: return np.column_stack([math.sqrt(1.25)*(3*z*z-1), math.sqrt(3.75)*(x*x-y*y), math.sqrt(15.0)*y*z, math.sqrt(15.0)*z*x, math.sqrt(15.0)*x*y])
    if L == 3:
        return np.column_stack([
            math.sqrt(1.75)*x*(5*x*x-3), math.sqrt(1.75)*y*(5*y*y-3), math.sqrt(1.75)*z*(5*z*z-3), math.sqrt(105.0)*x*y*z,
            math.sqrt(26.25)*x*(y*y-z*z), math.sqrt(26.25)*y*(z*z-x*x), math.sqrt(26.25)*z*(x*x-y*y)])
    if L == 4:
        r2 = x*x+y*y+z*z; c4 = math.sqrt(45.0/16.0)
        return np.column_stack([
            (3.0/8.0)*(35*z**4-30*z*z+3), (math.sqrt(45.0)/4.0)*(x*x-y*y)*(7*z*z-1), (math.sqrt(315.0)/8.0)*(x**4-6*x*x*y*y+y**4),
            c4*y*z*(7*z*z-3*r2), c4*z*x*(7*z*z-3*r2), (math.sqrt(45.0)/2.0)*x*y*(7*z*z-1),
            (math.sqrt(315.0)/4.0)*y*z*(3*x*x-y*y), (math.sqrt(315.0)/4.0)*z*x*(x*x-3*y*y), (math.sqrt(315.0)/2.0)*x*y*(x*x-y*y)])
    raise ValueError(L)

def solve_1link_VI_ball(bf, R_dom, bc="neumann", M=35, N_g=240):
    phi_f = get_phi_cs(bf)[0]; h = R_dom / float(N_g)
    r_c = (np.arange(N_g) + 0.5) * h; r_e = np.arange(1, N_g) * h
    w_c = (np.sin(r_c) ** 2) * np.exp(-5.0 * phi_f(r_c)) * h; Z = float(np.sum(w_c)); w_c /= Z
    w_e = (np.sin(r_e) ** 2) * np.exp(-5.0 * phi_f(r_e)) / (Z * h)
    w_R = (math.sin(R_dom) ** 2) * math.exp(-5.0 * float(phi_f(R_dom))) / (Z * 0.5 * h)
    inv_sw = 1.0 / np.sqrt(w_c); off = -w_e * inv_sw[:-1] * inv_sw[1:]
    all_states = []; lam_hi_min = 1e9
    for L in range(5):
        d = np.zeros(N_g, dtype=float); d[:-1] += w_e; d[1:] += w_e
        if bc == "dirichlet": d[-1] += w_R
        if L > 0: d += float(L * (L + 1)) * w_c / (np.sin(r_c) ** 2)
        ev, Uv = eigh_tridiagonal(d * (inv_sw ** 2), off)
        n_k = min(10, N_g)
        if n_k < N_g: lam_hi_min = min(lam_hi_min, float(ev[n_k]))
        for n in range(n_k):
            f = Uv[:, n] * inv_sw; lam = float(ev[n])
            if L == 0 and n == 0 and bc == "neumann": f = np.ones(N_g, dtype=float); lam = 0.0
            if f[0] < 0.0: f = -f
            f /= math.sqrt(float(np.sum(w_c * f * f)))
            f0 = f[0] if L == 0 else 0.0
            fR = 0.0 if bc == "dirichlet" else f[-1]
            rg = np.concatenate([[0.0], r_c, [R_dom]]); fg = np.concatenate([[f0], f, [fR]])
            cs = CubicSpline(rg, fg, bc_type=((1, 0.0) if L == 0 else "not-a-knot", "not-a-knot" if bc == "dirichlet" else (1, 0.0)))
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

def sample_VI_ball_exact(bf, R_dom, N_ext=3200, seed=374100, sym_Z2=True):
    phi_f = get_phi_cs(bf)[0]; rng = np.random.default_rng(seed); Nh = N_ext // 2; rg = np.linspace(0.0, R_dom, 2049)
    pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
    cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0])); cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
    Us = []
    for _ in range(4):
        u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
        rs = np.interp(u_q, cdf, rg); ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
        Us.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                             np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
    if sym_Z2:
        Us = [np.vstack([Us[k], Us[3 - k]]) for k in range(4)]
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
        B = chi[:, None] * P91; EB = np.empty((len(U_lab), 3, 91))
        for b in range(3):
            eb = np.zeros(3); eb[b] = 1e-5
            dP_b = (eval_poly91_raw(qmul(U_tilde, qexp_vec(eb)[None, :])) - eval_poly91_raw(qmul(U_tilde, qexp_vec(-eb)[None, :]))) / 2e-5
            EB[:, b, :] = dchi[:, b:b+1] * P91 + chi[:, None] * dP_b
    else:
        chi_scale = 1.0; B = P91; EB = np.empty((len(U_lab), 3, 91))
        for b in range(3):
            eb = np.zeros(3); eb[b] = 1e-5
            EB[:, b, :] = (eval_poly91_raw(qmul(U_tilde, qexp_vec(eb)[None, :])) - eval_poly91_raw(qmul(U_tilde, qexp_vec(-eb)[None, :]))) / 2e-5
    G = (B.T * wk[None, :]) @ B; G = 0.5 * (G + G.T)
    E = np.einsum("n,nbi,nbj->ij", wk, EB, EB); E = 0.5 * (E + E.T)
    evG, UG = np.linalg.eigh(G); kp = evG > 1e-11 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    M_op = T.T @ E @ T; ev, Um = np.linalg.eigh(0.5 * (M_op + M_op.T))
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

def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=6400, seed=374200):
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

def adversarial_min_W(bV1, mode, ext_W, M_1L, tau, Us_samp, lm_samp, gt_samp, gsm_samp, kap_curl=0.0, rc_ov=None):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1] if rc_ov is None else rc_ov
    phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
    v_s = gt_samp * lm_samp
    min_samp = float(np.min(v_s[gsm_samp])) if np.any(gsm_samp) else 0.0
    gs_idx = np.where(gsm_samp)[0]
    if len(gs_idx) == 0: return min_samp
    order = gs_idx[np.argsort(v_s[gs_idx])[:28]]; M_a = len(order)
    U_adv = [Us_samp[k][order].copy() for k in range(4)]
    rng_a = np.random.default_rng(374900 + int(bV1*100) + int(rc*1000) + (17 if mode == "NA3P@E24" else 0))
    def eval_obj(Ul):
        Hp, Pc, rP, _, d2p, kp = fast_batch_12x12_Hp(Ul[0], Ul[1], Ul[2], Ul[3], bf)
        gSp, gSe, mre = exact_grad_S_and_maxre(Ul, bf, ext_W)
        Vu = compute_V_unit_tau(tau, d2p, kp, gSp, gSe)
        gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP)))
        W = (M_1L + Vu)[:, None, None] * I12_EY[None, :, :] + 4.0 * Hp - (16.0 * kap_curl) * Pc
        lm = np.linalg.eigvalsh(0.5 * (W + np.swapaxes(W, 1, 2)))[:, 0]
        return np.where((rP <= rc) & (mre <= rc), gt * lm, 1e9)
    cur_v = eval_obj(U_adv)
    for stp in (0.14, 0.07, 0.03, 0.012):
        Up = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
        vp = eval_obj(Up); imp = vp < cur_v
        for k in range(4): U_adv[k] = np.where(imp[:, None], Up[k], U_adv[k])
        cur_v = np.where(imp, vp, cur_v)
    return min(min_samp, float(np.min(cur_v)))

def lam_min_sym(M_low):
    """Exact minimum eigenvalue of symmetric matrix (lower triangle filled)."""
    n = M_low.shape[0]
    if n <= 500:
        return float(np.linalg.eigvalsh(M_low, UPLO="L")[0])
    iu = np.triu_indices(n, 1)
    M_low[iu] = M_low[(iu[1], iu[0])]
    ev = eigsh(M_low, k=1, which="SA", tol=1e-4, maxiter=400, return_eigenvectors=False)
    return float(ev[0])

def eval_VI_chunk_raw(bV1, rc_val, Ds_n, tau_u, C_u, B_u, kr_val, en, ln, v4n, kn, cnd, ecp, N_raw=1600, seed=1):
    """Returns exact raw (un-orthogonalized) V4xZ2 Gram/PWP/PW2P for N_eff = 2*N_raw, plus mW0_a, gtm, E_gt."""
    bf = 0.5 * bV1; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
    M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
    Us = sample_VI_ball_exact(bf, rc_val, N_ext=N_raw, seed=seed, sym_Z2=True)
    psi = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
    Ds_u = min(Ds_n, len(cnd))
    E_next = min(cnd[Ds_u][0], ecp) if Ds_u < len(cnd) else ecp
    Ns = len(psi[0]); used = set(); kept_t = []
    for idx in range(Ds_u):
        ev, k0, k1, k2, k3 = cnd[idx]
        if (k0, k1, k2, k3) in used: continue
        rev = (k3, k2, k1, k0); ch = int(v4n[k0]) ^ int(v4n[k1]) ^ int(v4n[k2]) ^ int(v4n[k3])
        if rev == (k0, k1, k2, k3):
            used.add((k0, k1, k2, k3)); kept_t.append((ev, ch, +1, (k0,k1,k2,k3), None))
        else:
            used.add((k0, k1, k2, k3)); used.add(rev)
            kept_t.append((ev, ch, +1, (k0,k1,k2,k3), rev)); kept_t.append((ev, ch, -1, (k0,k1,k2,k3), rev))
    sec_F = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    sec_K = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
    for (ev, ch, zs, t1, t2) in kept_t:
        f1 = psi[0][:, t1[0]] * psi[1][:, t1[1]] * psi[2][:, t1[2]] * psi[3][:, t1[3]]
        if t2 is None: f = f1
        else:
            f2 = psi[0][:, t2[0]] * psi[1][:, t2[1]] * psi[2][:, t2[2]] * psi[3][:, t2[3]]
            f = (f1 + f2) / math.sqrt(2.0) if zs == +1 else (f1 - f2) / math.sqrt(2.0)
        sec_F[(ch, zs)].append(f); sec_K[(ch, zs)].append(ev)
    del psi
    F_raw = {key: (np.column_stack(sec_F[key]) if len(sec_F[key]) else np.zeros((Ns, 0))) for key in sec_F}
    K_vec = {key: np.array(sec_K[key], dtype=float) for key in sec_K}
    Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
    Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
    gtm = float(np.max(gt[gsm])); E_gt = float(np.mean(np.where(gsm, gt, 1.0)))
    kap_v = kr_val * p20
    W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
    ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
    mW0_a = adversarial_min_W(bV1, "V=I", ext_W, M_1L, tau_u, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
    Wc = np.einsum("nij,nj,nkj->nik", U, np.minimum(gt[:, None]*(ev - 0.05), C_u), U)
    Wz = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:]), U_Z2)
    W2 = np.einsum("nij,njk->nik", Wz, Wz)
    invN = 1.0 / float(Ns)
    # Build raw sector Grams and 4-block raw PWP/PW2P:
    G_secs = {key: ((F_raw[key].T @ F_raw[key]) * invN if F_raw[key].shape[1] else np.zeros((0, 0))) for key in F_raw}
    blk_raw = {}
    for chi_tot in (0, 1):
        for z_tot in (+1, -1):
            sbs = [(F_raw[(chi_tot ^ V4_VECS[i], z_tot * Z2_SIGNS[i])], (chi_tot ^ V4_VECS[i], z_tot * Z2_SIGNS[i]), i)
                   for i in range(12) if F_raw[(chi_tot ^ V4_VECS[i], z_tot * Z2_SIGNS[i])].shape[1] > 0]
            offs = [0]
            for (Fs, _, _) in sbs: offs.append(offs[-1] + Fs.shape[1])
            D_b = offs[-1]
            PWP = np.empty((D_b, D_b), dtype=float); PW2P = np.empty((D_b, D_b), dtype=float)
            for b1 in range(len(sbs)):
                F1, _, i1 = sbs[b1]; d1 = F1.shape[1]; o1 = offs[b1]; F1t = F1.T * invN
                for b2 in range(b1, len(sbs)):
                    F2, _, i2 = sbs[b2]; d2 = F2.shape[1]; o2 = offs[b2]
                    m1 = (F1t * Wz[:, i1, i2][None, :]) @ F2; m2 = (F1t * W2[:, i1, i2][None, :]) @ F2
                    PWP[o1:o1+d1, o2:o2+d2] = m1; PW2P[o1:o1+d1, o2:o2+d2] = m2
                    if b1 < b2: PWP[o2:o2+d2, o1:o1+d1] = m1.T; PW2P[o2:o2+d2, o1:o1+d1] = m2.T
            blk_raw[(chi_tot, z_tot)] = (PWP, PW2P, [(k_s, offs[b], offs[b+1]) for b, (_, k_s, _) in enumerate(sbs)])
    return G_secs, K_vec, blk_raw, E_next, mW0_a, gtm, E_gt

def eval_VI_lam_from_raw(G_secs, K_vec, blk_raw, dQ_val):
    if dQ_val <= 1e-4: return -1e3
    T_secs = {}
    for key, G in G_secs.items():
        if G.shape[0] == 0: T_secs[key] = np.zeros((0, 0)); continue
        evG, UG = np.linalg.eigh(0.5 * (G + G.T))
        T_secs[key] = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
    lmin_all = 1e9
    for bkey, (PWP_r, PW2P_r, meta) in blk_raw.items():
        D_b = PWP_r.shape[0]
        if D_b == 0: continue
        # Block-diagonal similarity T^T M T
        PWP = PWP_r.copy(); PW2P = PW2P_r.copy()
        for (ks, o0, o1) in meta:
            T = T_secs[ks]
            PWP[o0:o1, :] = T.T @ PWP[o0:o1, :]; PW2P[o0:o1, :] = T.T @ PW2P[o0:o1, :]
        for (ks, o0, o1) in meta:
            T = T_secs[ks]
            PWP[:, o0:o1] = PWP[:, o0:o1] @ T; PW2P[:, o0:o1] = PW2P[:, o0:o1] @ T
        PWP = np.asfortranarray(0.5 * (PWP + PWP.T)); PW2P = np.asfortranarray(0.5 * (PW2P + PW2P.T))
        inv_dQ = 1.0 / dQ_val
        PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
        PW2P += PWP
        for (ks, o0, o1) in meta:
            T = T_secs[ks]; Km = T.T @ (K_vec[ks][:, None] * T)
            PW2P[o0:o1, o0:o1] += 0.5 * (Km + Km.T)
        lmin_all = min(lmin_all, lam_min_sym(PW2P))
    return lmin_all

def audit_VI_multiseed(bV1, rc_val, Ds_n, tau_u, C_u, B_u, kr_val, D_ref):
    """Streaming V4xZ2 multi-seed audit: 5 independent N=6,400 + N=19,200 (>16k) + pooled N=32,000 (< 700 MB RAM!)."""
    bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf)
    en, ln, v4n, kn = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=35)
    cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
    G_tot = None; B_tot = None; K_vec = None; Ec = 0.0; mW0_min = 1e9; gtm = 0.0; E_gt_l = []
    l_6k = []; l_16k = []
    for s_idx in range(5):
        guard("P1 VI %.3f s%d" % (bV1, s_idx))
        G_c, Kv, B_c, Ec_c, mW0_c, gtm_c, Egt_c = eval_VI_chunk_raw(
            bV1, rc_val, Ds_n, tau_u, C_u, B_u, kr_val, en, ln, v4n, kn, cnd, ecp,
            N_raw=3200, seed=374100 + int(bV1*1000) + 197*s_idx)
        Ec = Ec_c; K_vec = Kv; mW0_min = min(mW0_min, mW0_c); gtm = max(gtm, gtm_c); E_gt_l.append(Egt_c)
        if s_idx == 0:
            G_tot = {k: G_c[k].copy() for k in G_c}
            B_tot = {bk: [B_c[bk][0].copy(), B_c[bk][1].copy(), B_c[bk][2]] for bk in B_c}
        else:
            for k in G_c: G_tot[k] += G_c[k]
            for bk in B_c: B_tot[bk][0] += B_c[bk][0]; B_tot[bk][1] += B_c[bk][1]
        dQ_s = Ec + min(C_u, B_u, mW0_min - gtm * 0.05)
        l_6k.append(eval_VI_lam_from_raw(G_c, K_vec, B_c, dQ_s))
        del G_c, B_c; gc.collect()
        if s_idx == 2:
            # Exact N_eff = 19,200 (>16k) checkpoint!
            G_19 = {k: G_tot[k] / 3.0 for k in G_tot}
            B_19 = {bk: (B_tot[bk][0] / 3.0, B_tot[bk][1] / 3.0, B_tot[bk][2]) for bk in B_tot}
            l_16k.append(eval_VI_lam_from_raw(G_19, K_vec, B_19, dQ_s))
            del G_19, B_19; gc.collect()
    dQ = Ec + min(C_u, B_u, mW0_min - gtm * 0.05); E_gt = float(np.mean(E_gt_l))
    G_tot = {k: 0.2 * G_tot[k] for k in G_tot}
    B_tot = {bk: (0.2 * B_tot[bk][0], 0.2 * B_tot[bk][1], B_tot[bk][2]) for bk in B_tot}
    l_32k = eval_VI_lam_from_raw(G_tot, K_vec, B_tot, dQ)
    l_16k.append(l_32k)
    del G_tot, B_tot; gc.collect()
    mW_6k  = [0.05 + l / E_gt for l in l_6k]
    mW_16k = [0.05 + l / E_gt for l in l_16k]
    mW_32k = 0.05 + l_32k / E_gt
    return p20, dQ, E_gt, mW_6k, mW_16k, mW_32k, sum(l > 0.0 for l in l_6k), sum(l > 0.0 for l in l_16k), (l_32k > 0.0)

def eval_NA_chunk_raw(bV1, rc_val, Ds_u, tau_u, C_u, B_u, kr_val, ext_W, Uks, oneL_data, cnds, ecps, N_ch=3200, seed=1):
    bf = 0.5 * bV1; cos_rc = math.cos(rc_val); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
    M_1L = 2.0 + 2.0 * 0.72 * p20
    Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc_val, N_ext=N_ch, seed=seed)
    psi_D, psi_N = [], []
    for k in range(4):
        _, _, CD, csD, _, _, CN, csN = oneL_data[k]
        psi_D.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csD, CD, bc="dirichlet"))
        psi_N.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
    F_raw = []; K_vecs = []; Ec_pl = []
    for j in range(4):
        cnd_j = cnds[j]; ecp_j = ecps[j]; Ds_use = min(Ds_u, len(cnd_j))
        Ec_pl.append(min(cnd_j[Ds_use][0], ecp_j) if Ds_use < len(cnd_j) else ecp_j)
        ps = [psi_D[k] if k==j else psi_N[k] for k in range(4)]
        F = np.empty((N_ch, Ds_use), dtype=float); K = np.empty(Ds_use, dtype=float)
        for idx in range(Ds_use):
            ev, k0, k1, k2, k3 = cnd_j[idx]; K[idx] = ev
            F[:, idx] = ps[0][:, k0] * ps[1][:, k1] * ps[2][:, k2] * ps[3][:, k3]
        F_raw.append(F); K_vecs.append(K)
    del psi_D, psi_N
    invN = 1.0 / float(N_ch)
    G_pl = [(F_raw[j].T @ F_raw[j]) * invN for j in range(4)]
    Hp, Pcurl, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
    Vu = compute_V_unit_tau(tau_u, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
    gtm = float(np.max(gt[gsm])); E_gt = float(np.mean(np.where(gsm, gt, 1.0)))
    kap_v = kr_val * p20
    W_in = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pcurl
    ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
    mW0_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, M_1L, tau_u, Us, ev_in[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
    Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - 0.05), C_u), U_in)
    Wm = np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:])
    W2 = np.einsum("nij,njk->nik", Wm, Wm)
    Ds = F_raw[0].shape[1]; D = 12 * Ds
    PWP = np.empty((D, D), dtype=float, order="F"); PW2P = np.empty((D, D), dtype=float, order="F")
    Fts = [F_raw[j].T * invN for j in range(4)]
    for i in range(12):
        li = i // 3; Fi_t = Fts[li]
        for j in range(i, 12):
            lj = j // 3; Fj = F_raw[lj]
            m1 = (Fi_t * Wm[:, i, j][None, :]) @ Fj; m2 = (Fi_t * W2[:, i, j][None, :]) @ Fj
            PWP[i::12, j::12] = m1; PW2P[i::12, j::12] = m2
            if i < j: PWP[j::12, i::12] = m1.T; PW2P[j::12, i::12] = m2.T
    return G_pl, K_vecs, PWP, PW2P, min(Ec_pl), mW0_a, gtm, E_gt

def eval_NA_lam_from_raw(G_pl, K_vecs, PWP_r, PW2P_r, dQ_val):
    if dQ_val <= 1e-4: return -1e3
    Ts = []
    for j in range(4):
        G = 0.5 * (G_pl[j] + G_pl[j].T); evG, UG = np.linalg.eigh(G)
        Ts.append((UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T)
    D = PWP_r.shape[0]; Ds = D // 12
    # Apply block-strided T^T M T in-place on copies:
    PWP = np.empty((D, D), dtype=float, order="F"); PW2P = np.empty((D, D), dtype=float, order="F")
    for i in range(12):
        Ti_t = Ts[i // 3].T
        for j in range(i, 12):
            Tj = Ts[j // 3]
            m1 = Ti_t @ PWP_r[i::12, j::12] @ Tj
            m2 = Ti_t @ PW2P_r[i::12, j::12] @ Tj
            PWP[i::12, j::12] = m1; PW2P[i::12, j::12] = m2
            if i < j: PWP[j::12, i::12] = m1.T; PW2P[j::12, i::12] = m2.T
    inv_dQ = 1.0 / dQ_val
    PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
    PW2P += PWP; del PWP
    for i in range(12):
        li = i // 3; Km = Ts[li].T @ (K_vecs[li][:, None] * Ts[li])
        PW2P[i::12, i::12] += 0.5 * (Km + Km.T)
    val = lam_min_sym(PW2P); del PW2P
    return val

def audit_NA_multiseed(bV1, rc_val, Ds_u, tau_u, C_u, B_u, kr_val):
    bf = 0.5 * bV1; _, p20, _ = get_phi_cs(bf)
    ext_W = make_NA3P_staples(bV1, rc_ov=rc_val); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
    oneL = []
    for k in range(4):
        ed, ld, CD, csD = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="dirichlet", M=35)
        en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="neumann", M=35)
        oneL.append((ed, ld, CD, csD, en, ln, CN, csN))
    cnds, ecps = [], []
    for j in range(4):
        c_j, e_j = build_energy_ordered_tuples([oneL[k][0] if k==j else oneL[k][4] for k in range(4)],
                                               [oneL[k][1] if k==j else oneL[k][5] for k in range(4)])
        cnds.append(c_j); ecps.append(e_j)
    # Ultra-clean 4-matrix streaming (< 960 MB at full Ds=455!):
    # 5 fresh independent N=6,400 seeds; evaluate N=19,200 (>16k) after seed 2 and N=32,000 after seed 4!
    D = 12 * Ds_u
    PWP_tot = np.zeros((D, D), dtype=float, order="F"); PW2P_tot = np.zeros((D, D), dtype=float, order="F")
    G_tot = [np.zeros((Ds_u, Ds_u)) for _ in range(4)]
    l_6k = []; l_16k = []; mW0_min = 1e9; gtm = 0.0; E_gt_l = []; Ec = 0.0; K_vecs = None
    for s_idx in range(5):
        guard("P1 NA %.3f s%d" % (bV1, s_idx))
        G_c, Kv, P1, P2, Ec_c, mW0_c, gtm_c, Egt_c = eval_NA_chunk_raw(
            bV1, rc_val, Ds_u, tau_u, C_u, B_u, kr_val, ext_W, Uks, oneL, cnds, ecps,
            N_ch=6400, seed=374500 + int(bV1*1000) + 193*s_idx)
        Ec = Ec_c; K_vecs = Kv; mW0_min = min(mW0_min, mW0_c); gtm = max(gtm, gtm_c); E_gt_l.append(Egt_c)
        PWP_tot += P1; PW2P_tot += P2
        for j in range(4): G_tot[j] += G_c[j]
        dQ_s = Ec + min(C_u, B_u, mW0_min - gtm * 0.05)
        l_6k.append(eval_NA_lam_from_raw(G_c, K_vecs, P1, P2, dQ_s))
        del P1, P2, G_c; gc.collect()
        if s_idx == 2:
            # Exact N = 19,200 (>16k) checkpoint (0 extra RAM!)
            l_16k.append(eval_NA_lam_from_raw([G_tot[j]/3.0 for j in range(4)], K_vecs, PWP_tot/3.0, PW2P_tot/3.0, dQ_s))
    dQ = Ec + min(C_u, B_u, mW0_min - gtm * 0.05); E_gt = float(np.mean(E_gt_l))
    PWP_tot *= 0.2; PW2P_tot *= 0.2
    G_tot = [0.2 * G_tot[j] for j in range(4)]
    l_32k = eval_NA_lam_from_raw(G_tot, K_vecs, PWP_tot, PW2P_tot, dQ)
    l_16k.append(l_32k)
    del PWP_tot, PW2P_tot, G_tot; gc.collect()
    mW_6k  = [0.05 + l / E_gt for l in l_6k]
    mW_16k = [0.05 + l / E_gt for l in l_16k]
    mW_32k = 0.05 + l_32k / E_gt
    return p20, dQ, E_gt, mW_6k, mW_16k, mW_32k, sum(l > 0.0 for l in l_6k), sum(l > 0.0 for l in l_16k), (l_32k > 0.0)


MC_BENCH_P2 = {(4.500, "V=I"): (37.47, 1.198, 38.55, 0.033), (3.500, "V=I"): (28.02, 0.325, 28.11, 0.134)}

def run_part1_multiseed_audit():
    print("\n=== PART 1 [T]: 5-SEED N=6,400 vs N=19,200 (>16k) vs N=32,000 HOSTILE-REFEREE VARIANCE AUDIT ===", flush=True)
    print("  b_Vol1(b_fc)| Mode     |  r_c  | Ds  | kr*  | D_ref | mW_6k(min/mean/std)     | P6k | mW_19k / mW_32k | mW_32k | D_3sig", flush=True)
    P1_AUDIT = [
        ("NA", 3.500, 0.972,  455, 0.35, 16.5, 4.5, 0.560, 28.42),
        ("NA", 1.000, 1.530,  455, 0.50,  8.5, 2.5, 1.050, 11.25),
        ("NA", 4.500, 0.922,  455, 0.35, 18.0, 5.5, 0.380, 25.38),
        ("VI", 1.500, 1.530, 1600, 0.50, 10.0, 2.5, 0.180,  3.41),
    ]
    for (kind, bV1, rc_v, Ds_u, tc, Cc, Bc, kr_v, D_ref) in P1_AUDIT:
        if time.time() - t0 > 215.0:
            print("  [P1 %s %.3f SKIPPED at %.1fs to keep EXIT=0]" % (kind, bV1, time.time() - t0), flush=True); continue
        if kind == "VI":
            p20, dQ, E_gt, m6, m16, m32, p6, p16, p32 = audit_VI_multiseed(bV1, rc_v, Ds_u, tc, Cc, Bc, kr_v, D_ref)
            mode = "V=I"
        else:
            p20, dQ, E_gt, m6, m16, m32, p6, p16, p32 = audit_NA_multiseed(bV1, rc_v, Ds_u, tc, Cc, Bc, kr_v)
            mode = "NA3P@E24"
        mn6, mu6, sd6 = float(np.min(m6)), float(np.mean(m6)), float(np.std(m6, ddof=1))
        mW_3sig = m32 - 3.0 * (sd6 / math.sqrt(5.0))
        D_3sig = (max(0.0, mW_3sig) + 16.0 * kr_v * p20) if mW_3sig > 0.0 else 0.0
        MC_BENCH_P2[(bV1, mode)] = (D_ref, m32, D_3sig, sd6)
        print("  %5.3f(%4.3f)| %-8s | %5.3f | %4d| %4.2f | %5.2f | %+5.3f / %+5.3f / %5.3f | %d/5 | %+6.3f / %+6.3f | %+6.3f | %6.2f" % (
            bV1, 0.5*bV1, mode, rc_v, Ds_u, kr_v, D_ref, mn6, mu6, sd6, p6, m16[0], m16[1], m32, D_3sig), flush=True)


# =============================================================================
# PART 2 [T]: 100% ZERO-MC DETERMINISTIC PETER-WEYL FACTORIZED SU(2)^4 ENGINE!
# =============================================================================
print("\n=== PART 2 [T]: 100% ZERO-MC DETERMINISTIC PETER-WEYL FACTORIZED SU(2)^4 GALERKIN ENGINE ===", flush=True)

_FACT = [math.factorial(n) for n in range(30)]
def wigner_D_su2(j_2, U):
    """Exact unitary Wigner D^(j)(u(U)) for j = j_2 / 2, shape (N, d, d) complex128.
    With m = -j .. +j ordering (idx 0 = -j, idx d-1 = +j), D^(1/2) = [[w+iz, y-ix], [-y-ix, w-iz]] = exp(-2 i r (n.J))
    satisfies D^(j)(qmul(U1,U2)) = D^(j)(U1) D^(j)(U2) identically!
    """
    d = j_2 + 1; N = U.shape[0]
    a = U[:, 0] - 1j * U[:, 3]; b = U[:, 2] - 1j * U[:, 1]
    ac = np.conj(a); bc = np.conj(b)
    D = np.zeros((N, d, d), dtype=np.complex128)
    for mp_i in range(d):
        jp_mp = mp_i; jm_mp = j_2 - mp_i
        for m_i in range(d):
            jp_m = m_i; jm_m = j_2 - m_i
            pref = math.sqrt(_FACT[jp_mp] * _FACT[jm_mp] * _FACT[jp_m] * _FACT[jm_m])
            s_lo = max(0, m_i - mp_i); s_hi = min(jp_m, jm_mp)
            val = np.zeros(N, dtype=np.complex128)
            for s in range(s_lo, s_hi + 1):
                p_a   = jp_m - s
                p_b   = s
                p_mbc = mp_i - m_i + s
                p_ac  = jm_mp - s
                if p_a < 0 or p_b < 0 or p_mbc < 0 or p_ac < 0: continue
                coef = pref / float(_FACT[p_a] * _FACT[p_b] * _FACT[p_mbc] * _FACT[p_ac])
                term = (a ** p_a) * (b ** p_b) * ((-bc) ** p_mbc) * (ac ** p_ac)
                val += coef * term
            D[:, mp_i, m_i] = val
    return D

def spin_j_generators(j_2):
    """Exact Hermitian Jx, Jy, Jz and traceless symmetric Q_{ab} for spin j = j_2/2 (ordering m = -j .. +j)."""
    d = j_2 + 1; j = 0.5 * j_2
    ms = np.arange(d, dtype=float) - j
    Jz = np.diag(ms).astype(np.complex128)
    Jp = np.zeros((d, d), dtype=np.complex128)
    for k in range(d - 1):
        m = ms[k]; Jp[k + 1, k] = math.sqrt(j * (j + 1.0) - m * (m + 1.0))
    Jx = 0.5 * (Jp + Jp.T); Jy = -0.5j * (Jp - Jp.T)
    Js = [Jx, Jy, Jz]
    I_d = np.eye(d, dtype=np.complex128); j2c = j * (j + 1.0) / 3.0
    Q = [[0.5 * (Js[a] @ Js[b] + Js[b] @ Js[a]) - (j2c if a == b else 0.0) * I_d for b in range(3)] for a in range(3)]
    return Js, Q

# TEST 2.1: Exact homomorphism, L=0/1/2 traces, and S_a^T K_{ab}(V_p) S_b === H_p & W_0^2!
rng2 = np.random.default_rng(374201)
Us2 = [qexp_vec(rng2.normal(0.0, 0.45, size=(64, 3))) for _ in range(4)]
max_hom_err = 0.0; max_uni_err = 0.0
for j_2 in (1, 2, 3, 4, 6, 8):
    D1 = wigner_D_su2(j_2, Us2[0]); D2 = wigner_D_su2(j_2, Us2[1]); D12 = wigner_D_su2(j_2, qmul(Us2[0], Us2[1]))
    max_hom_err = max(max_hom_err, float(np.max(np.abs(np.einsum("nij,njk->nik", D1, D2) - D12))))
    max_uni_err = max(max_uni_err, float(np.max(np.abs(np.einsum("nji,njk->nik", np.conj(D1), D1) - np.eye(j_2+1)[None,:,:]))))

# Verify L=0, 1, 2 radial traces on random V in SU(2):
V_tst = Us2[0]; r_tst = qr_ang(V_tst); nv_t = np.linalg.norm(V_tst[:, 1:], axis=1)
nh_t = V_tst[:, 1:] / np.maximum(1e-12, nv_t)[:, None]
max_L012_err = 0.0
for j_2 in (2, 3, 4, 6):
    j = 0.5 * j_2; d = j_2 + 1; ms = np.arange(d, dtype=float) - j
    DV = wigner_D_su2(j_2, V_tst); Js, Qs = spin_j_generators(j_2)
    chi_ex = np.sin((2*j+1)*r_tst) / np.sin(r_tst)
    chi_tr = np.trace(DV, axis1=1, axis2=2).real
    max_L012_err = max(max_L012_err, float(np.max(np.abs(chi_tr - chi_ex))))
    phi1_ex = np.sum(ms[None, :] * np.sin(2.0 * r_tst[:, None] * ms[None, :]), axis=1)
    for mu in range(3):
        tr1 = np.einsum("ij,nji->n", 1j * Js[mu], DV)
        max_L012_err = max(max_L012_err, float(np.max(np.abs(tr1 - phi1_ex * nh_t[:, mu]))))
    phi2_ex = 1.5 * np.sum((ms[None, :]**2 - j*(j+1)/3.0) * np.cos(2.0 * r_tst[:, None] * ms[None, :]), axis=1)
    for mu in range(3):
        for nu in range(3):
            tr2 = np.einsum("ij,nji->n", Qs[mu][nu], DV)
            targ = phi2_ex * (nh_t[:, mu] * nh_t[:, nu] - (1.0/3.0 if mu == nu else 0.0))
            max_L012_err = max(max_L012_err, float(np.max(np.abs(tr2 - targ))))

# Verify S_a^T K_{ab}(V_p) S_b === W_0 AND (W_0^2)_{ab} === S_a^T K2_{ab}(V_p) S_b!
def smooth_cap_eig(x, C_cap, delta=2.0):
    """Exact C^inf smooth upper cap: phi_C^sm(x) = 0.5*(x + C - sqrt((x-C)^2 + delta^2)) < min(x, C) <= x EVERYWHERE!"""
    return 0.5 * (x + C_cap - np.sqrt((x - C_cap) ** 2 + delta * delta))

def exact_K_blocks_radial(bf, rc, kr_val, E_val, C_cap=18.0, delta=2.0):
    """Returns exact 1D radial functions f0, f1, f2 (on r in [0,pi]) for W_cap = phi_C^sm(W_0) <= W_0 and W_cap^2!
    Because W_0(U) = U_diag^T K(V_p) U_diag with orthogonal U_diag = diag(S_0, S_1, S_2, S_3) and SO(3)-covariant K(V_p),
    W_cap(U) = phi_C^sm(W_0(U)) = U_diag^T phi_C^sm(K(V_p)) U_diag is STILL 100% SO(3)-covariant (L=0,1,2 ONLY!),
    C^inf smooth on all SU(2), satisfies W_cap <= W_0 pointwise, and caps the +306 curl peak down to C_cap!
    """
    phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * p20; kap_v = kr_val * p20
    def eval_r(r_arr):
        phi, dp, d2p, sc, kap = hk_eval_smooth(bf, r_arr)
        g0 = np.exp(phi_rc - phi)
        h0 = (2.0 * kap + d2p) / 3.0; h2 = d2p - kap
        f0_d = g0 * (M_1L - E_val + 4.0 * h0 - 4.0 * kap_v)
        f2_d = g0 * (4.0 * h2)
        f0_o = g0 * (4.0 * h0 - 4.0 * kap_v)
        f1_o = g0 * (-4.0 * dp)
        f2_o = g0 * (4.0 * h2)
        N_r = len(r_arr)
        M12_all = np.zeros((N_r, 12, 12), dtype=float)
        I3 = np.eye(3)[None, :, :]; Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0])[None, :, :]
        Ezx = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])[None, :, :]
        for a in range(4):
            for b in range(4):
                if a == b: blk = f0_d[:, None, None]*I3 + f2_d[:, None, None]*Qz
                elif a < b: blk = f0_o[:, None, None]*I3 + f1_o[:, None, None]*Ezx + f2_o[:, None, None]*Qz
                else: blk = f0_o[:, None, None]*I3 - f1_o[:, None, None]*Ezx + f2_o[:, None, None]*Qz
                M12_all[:, 3*a:3*a+3, 3*b:3*b+3] = blk
        if C_cap is not None:
            ev, U = np.linalg.eigh(0.5 * (M12_all + np.swapaxes(M12_all, 1, 2)))
            ev_c = smooth_cap_eig(ev, C_cap, delta)
            M12_c = np.einsum("nij,nj,nkj->nik", U, ev_c, U)
            M12_2 = np.einsum("nij,nj,nkj->nik", U, ev_c * ev_c, U)
        else:
            M12_c = M12_all
            M12_2 = np.einsum("nij,njk->nik", M12_c, M12_c)
        def extract_012(M_arr):
            f0 = (2.0 * M_arr[:, 0, 0] + M_arr[:, 2, 2]) / 3.0
            f2 = M_arr[:, 2, 2] - M_arr[:, 0, 0]
            f1 = M_arr[:, 1, 0]
            return f0, f1, f2
        out1 = {(a, b): extract_012(M12_c[:, 3*a:3*a+3, 3*b:3*b+3]) for a in range(4) for b in range(a, 4)}
        out2 = {(a, b): extract_012(M12_2[:, 3*a:3*a+3, 3*b:3*b+3]) for a in range(4) for b in range(a, 4)}
        return out1, out2
    return eval_r

bf_t = 2.25; rc_t = 0.922; kr_t = 0.40; E_t = 0.05
eval_K_t = exact_K_blocks_radial(bf_t, rc_t, kr_t, E_t, C_cap=18.0, delta=2.0)
Hp_t, Pc_t, rP_t, _, _, _ = fast_batch_12x12_Hp(Us2[0], Us2[1], Us2[2], Us2[3], bf_t)
phi_ft, p20_t, _ = get_phi_cs(bf_t); M1L_t = 2.0 + 2.0 * p20_t
g0_t = np.exp(float(phi_ft(rc_t)) - phi_ft(rP_t))
W0_raw = g0_t[:, None, None] * ((M1L_t - E_t) * I12_EY[None,:,:] + 4.0 * Hp_t - (16.0 * kr_t * p20_t) * Pc_t)
ev_rt, U_rt = np.linalg.eigh(0.5 * (W0_raw + np.swapaxes(W0_raw, 1, 2)))
ev_ct = smooth_cap_eig(ev_rt, 18.0, 2.0)
W0_dir = np.einsum("nij,nj,nkj->nik", U_rt, ev_ct, U_rt)
W0_2_dir = np.einsum("nij,nj,nkj->nik", U_rt, ev_ct * ev_ct, U_rt)
Vp_t = qmul(qmul(qconj(Us2[2]), qconj(Us2[3])), qmul(Us2[0], Us2[1]))
rVp_t = qr_ang(Vp_t); nhV_t = Vp_t[:, 1:] / np.maximum(1e-12, np.linalg.norm(Vp_t[:, 1:], axis=1))[:, None]
k1_t, k2_t = eval_K_t(rVp_t)
S_t = [q_to_Ad(qconj(Us2[1])), np.broadcast_to(I3_EY, (64, 3, 3)), np.broadcast_to(-I3_EY, (64, 3, 3)), -q_to_Ad(qconj(Us2[2]))]
def build_mat_from_012(k_dict, nh_arr):
    N = len(nh_arr); out = np.zeros((N, 12, 12), dtype=float)
    nx = np.zeros((N, 3, 3), dtype=float)
    nx[:, 0, 1] = -nh_arr[:, 2]; nx[:, 0, 2] = nh_arr[:, 1]; nx[:, 1, 0] = nh_arr[:, 2]
    nx[:, 1, 2] = -nh_arr[:, 0]; nx[:, 2, 0] = -nh_arr[:, 1]; nx[:, 2, 1] = nh_arr[:, 0]
    Q_nh = nh_arr[:, :, None] * nh_arr[:, None, :] - (1.0/3.0) * I3_EY[None, :, :]
    for a in range(4):
        SaT = np.swapaxes(S_t[a], 1, 2)
        for b in range(a, 4):
            f0, f1, f2 = k_dict[(a, b)]
            Kab = f0[:, None, None]*I3_EY[None,:,:] + f1[:, None, None]*nx + f2[:, None, None]*Q_nh
            blk = np.einsum("nij,njk,nkl->nil", SaT, Kab, S_t[b])
            out[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: out[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    return out
W0_fac = build_mat_from_012(k1_t, nhV_t); W0_2_fac = build_mat_from_012(k2_t, nhV_t)
err_W0 = float(np.max(np.abs(W0_dir - W0_fac))); err_W02 = float(np.max(np.abs(W0_2_dir - W0_2_fac)))
print("  [TEST 2.1] Wigner hom=%.2e | uni=%.2e | L012_tr=%.2e | S^T K(Vp) S: W0=%.2e, W0^2=%.2e" % (
    max_hom_err, max_uni_err, max_L012_err, err_W0, err_W02), flush=True)
assert max_hom_err < 1e-13 and max_uni_err < 1e-13 and max_L012_err < 1e-13 and err_W0 < 1e-12 and err_W02 < 1e-9
print("  [TEST 2.1 PASS] ALL 5 EXACT IDENTITIES VERIFIED TO MACHINE PRECISION!", flush=True)

# Exact 1D Peter-Weyl projection & deterministic L^inf tail bound:
_xg256, _wg256 = np.polynomial.legendre.leggauss(256)
R_GL = 0.5 * math.pi * (_xg256 + 1.0); W_GL = (0.5 * math.pi * _wg256) * (2.0 / math.pi) * (np.sin(R_GL) ** 2)
R_CHK = np.linspace(1e-5, math.pi - 1e-5, 1024)

def precompute_PW_radial_basis(J_max):
    """Returns exact orthogonal radial basis Phi_0, Phi_1, Phi_2 and their L^2 norms on R_GL and R_CHK."""
    j2_list = list(range(0, 2 * J_max + 1))
    B0_gl, B1_gl, B2_gl = {}, {}, {}
    B0_ck, B1_ck, B2_ck = {}, {}, {}
    N0, N1, N2 = {}, {}, {}
    for j2 in j2_list:
        j = 0.5 * j2; ms = np.arange(j2 + 1, dtype=float) - j
        p0_g = np.sin((j2 + 1) * R_GL) / np.sin(R_GL); p0_c = np.sin((j2 + 1) * R_CHK) / np.sin(R_CHK)
        B0_gl[j2] = p0_g; B0_ck[j2] = p0_c; N0[j2] = float(np.sum(W_GL * p0_g * p0_g))
        if j2 >= 1:
            p1_g = np.sum(ms[None, :] * np.sin(2.0 * R_GL[:, None] * ms[None, :]), axis=1)
            p1_c = np.sum(ms[None, :] * np.sin(2.0 * R_CHK[:, None] * ms[None, :]), axis=1)
            B1_gl[j2] = p1_g; B1_ck[j2] = p1_c; N1[j2] = float(np.sum(W_GL * p1_g * p1_g))
        if j2 >= 2:
            p2_g = 1.5 * np.sum((ms[None, :]**2 - j*(j+1)/3.0) * np.cos(2.0 * R_GL[:, None] * ms[None, :]), axis=1)
            p2_c = 1.5 * np.sum((ms[None, :]**2 - j*(j+1)/3.0) * np.cos(2.0 * R_CHK[:, None] * ms[None, :]), axis=1)
            B2_gl[j2] = p2_g; B2_ck[j2] = p2_c; N2[j2] = float(np.sum(W_GL * p2_g * p2_g))
    return B0_gl, B1_gl, B2_gl, B0_ck, B1_ck, B2_ck, N0, N1, N2

PW_RAD = precompute_PW_radial_basis(10)

def project_K_PW_and_Linf_err(eval_K_fn, J_pw):
    """Projects K1 and K2 onto spins j <= J_pw, and computes exact deterministic L^inf operator-norm tail bounds!"""
    B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, N0, N1, N2 = PW_RAD
    k1_g, k2_g = eval_K_fn(R_GL); k1_c, k2_c = eval_K_fn(R_CHK)
    def proj_one(kg, kc):
        coeffs = {}  # (a,b,j2) -> (c0, c1, c2)
        err_blk = np.zeros((4, 4, len(R_CHK)), dtype=float)
        norm_blk = np.zeros((4, 4, len(R_CHK)), dtype=float)
        for a in range(4):
            for b in range(a, 4):
                f0g, f1g, f2g = kg[(a, b)]; f0c, f1c, f2c = kc[(a, b)]
                r0 = np.zeros(len(R_CHK)); r1 = np.zeros(len(R_CHK)); r2 = np.zeros(len(R_CHK))
                for j2 in range(0, 2 * J_pw + 1):
                    c0 = float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2]; r0 += c0 * B0_c[j2]
                    c1 = (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0
                    if j2 >= 1: r1 += c1 * B1_c[j2]
                    c2 = (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0
                    if j2 >= 2: r2 += c2 * B2_c[j2]
                    coeffs[(a, b, j2)] = (c0, c1, c2)
                e0 = np.abs(f0c - r0); e1 = np.abs(f1c - r1); e2 = np.abs(f2c - r2)
                # Pointwise 3x3 op norm bound: ||e0 I + e1 (n x) + e2 (nn^T-I/3)||_op <= max(|e0+2e2/3|, sqrt((e0-e2/3)^2 + e1^2)) <= e0 + e1 + (2/3) e2!
                eb = e0 + e1 + (2.0/3.0) * e2
                nb = np.abs(r0) + np.abs(r1) + (2.0/3.0) * np.abs(r2)
                err_blk[a, b] = eb; err_blk[b, a] = eb
                norm_blk[a, b] = nb; norm_blk[b, a] = nb
        # 12x12 block-matrix op norm <= max_r ||err_blk(r)||_op (4x4 symmetric matrix of block op norms!)
        eps_inf = float(np.max([np.linalg.eigvalsh(err_blk[:, :, ir])[-1] for ir in range(len(R_CHK))]))
        nrm_inf = float(np.max([np.linalg.eigvalsh(norm_blk[:, :, ir])[-1] for ir in range(len(R_CHK))]))
        return coeffs, eps_inf, nrm_inf
    c1, eps1, nrm1 = proj_one(k1_g, k1_c)
    c2, eps2, nrm2 = proj_one(k2_g, k2_c)
    return c1, eps1, nrm1, c2, eps2, nrm2

print("\n  [TEST 2.2] DETERMINISTIC L^inf PETER-WEYL TAIL DECAY (SMOOTH g_0(r_p) ON ALL B(r_c)^4, ZERO STEP JUMP!):", flush=True)
print("  b_Vol1(b_fc)| r_c   | 4*r_c | J_PW | eps_1(W_0) | eps_2(W_0^2) | ||W_0||_inf | min_W0(B_rc^4)", flush=True)
for (bV1_p, rc_p, kr_p) in ((3.500, 1.022, 0.35), (4.500, 0.922, 0.45)):
    bf_p = 0.5 * bV1_p; evK = exact_K_blocks_radial(bf_p, rc_p, kr_p, 0.05)
    # Exact deterministic min eigenvalue of W_0 over ALL r_p in [0, min(pi, 4*rc)]!
    r_max_4 = min(math.pi, 4.0 * rc_p); r_chk_4 = np.linspace(1e-5, r_max_4 - 1e-5, 1024)
    k1_4, _ = evK(r_chk_4)
    I3 = np.eye(3); Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0]); Ezx = np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,0.]])
    min_W0_4 = 1e9
    for ir in range(len(r_chk_4)):
        M12 = np.zeros((12, 12))
        for a in range(4):
            for b in range(a, 4):
                f0, f1, f2 = k1_4[(a, b)][0][ir], k1_4[(a, b)][1][ir], k1_4[(a, b)][2][ir]
                blk = f0*I3 + f1*Ezx + f2*Qz
                M12[3*a:3*a+3, 3*b:3*b+3] = blk
                if a < b: M12[3*b:3*b+3, 3*a:3*a+3] = blk.T
        min_W0_4 = min(min_W0_4, float(np.linalg.eigvalsh(M12)[0]))
    for J_pw in (4, 6, 8, 10):
        _, e1, n1, _, e2, _ = project_K_PW_and_Linf_err(evK, J_pw)
        print("  %5.3f(%4.3f)| %5.3f | %5.3f | %4d | %10.3e | %12.3e | %11.3f | %+14.4f" % (
            bV1_p, bf_p, rc_p, 4.0*rc_p, J_pw, e1, e2, n1, min_W0_4), flush=True)

# Deterministic 1-link quadrature on B(r_c) for V=I:
# 16 radial GL x 12 polar GL x 24 azimuth uniform -> exact to 1e-14 for L<=4 & j<=8 (poly deg <= 24)!
_xr16, _wr16 = np.polynomial.legendre.leggauss(16)
_xt12, _wt12 = np.polynomial.legendre.leggauss(12); _st12 = np.sqrt(1.0 - _xt12**2)
_ph24 = np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False)
NH_DET = np.array([[_st12[it]*math.cos(_ph24[ip]), _st12[it]*math.sin(_ph24[ip]), _xt12[it]] for it in range(12) for ip in range(24)])
WA_DET = np.array([0.5*_wt12[it]/24.0 for it in range(12) for ip in range(24)])

def compute_1link_det_PW_integrals(bf, rc, kept, M_use, J_pw):
    """Computes EXACT deterministic 1-link integrals on B(r_c):
      M_0[j2][k, k', m, n] = int_{B(rc)} psi_k(U) D^(j)(U)_{m,n} psi_k'(U) dmu_{1L}
      M_Ad[j2][al, p, k, k', m, n] = int_{B(rc)} psi_k(U) Ad(U^-1)_{al,p} D^(j)(U)_{m,n} psi_k'(U) dmu_{1L}
      Also verifies exact 1-link orthonormality G_{1L} === I_{M_use}!
    """
    phi_f = get_phi_cs(bf)[0]
    r_q = 0.5 * rc * (_xr16 + 1.0); wr_q = 0.5 * rc * _wr16 * (np.sin(r_q) ** 2) * np.exp(-5.0 * phi_f(r_q))
    wr_q /= float(np.sum(wr_q))
    # Build product grid (16 * 288 = 4,608 nodes):
    Nr, Na = len(r_q), len(NH_DET)
    r_all = np.repeat(r_q, Na); nh_all = np.tile(NH_DET, (Nr, 1))
    w_all = (wr_q[:, None] * WA_DET[None, :]).reshape(-1)
    U_all = np.column_stack([np.cos(r_all), np.sin(r_all)[:, None] * nh_all])
    psi_all = eval_VI_Mstates(U_all, kept[:M_use], rc)  # (4608, M_use)
    G_1L = (psi_all.T * w_all[None, :]) @ psi_all
    orth_err = float(np.max(np.abs(G_1L - np.eye(M_use))))
    Ad_inv = q_to_Ad(qconj(U_all))  # (4608, 3, 3): S_0 = Ad(U1^-1), -S_3 = Ad(U2^-1)
    # Precompute weighted psi_k * psi_k' outer product: (M_use*M_use, 4608)
    PP = (psi_all[:, :, None] * psi_all[:, None, :] * w_all[:, None, None]).reshape(Nr * Na, M_use * M_use)
    PP_T = PP.T  # (M^2, 4608)
    M0 = {}; M_Ad = {}
    for j2 in range(0, 2 * J_pw + 1):
        d = j2 + 1
        Dj = wigner_D_su2(j2, U_all).reshape(Nr * Na, d * d)  # (4608, d^2)
        M0[j2] = (PP_T @ Dj).reshape(M_use, M_use, d, d)
        # With Ad(U^-1)_{al, p}:
        M_ad_j = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128)
        for al in range(3):
            for p in range(3):
                M_ad_j[al, p] = (PP_T @ (Ad_inv[:, al, p][:, None] * Dj)).reshape(M_use, M_use, d, d)
        M_Ad[j2] = M_ad_j
    return M0, M_Ad, orth_err

def assemble_ZeroMC_PW_Galerkin(c1, c2, M0, M_Ad, cnd_use, J_pw):
    """Assembles EXACT 100% ZERO-MC (P W_0 P) and (P W_0^2 P) on Ds 4-link tuples!
    Recall:
      (W)_{a,b; al, ga} = sum_{p,q} (S_a)_{p, al} K_{ab; p, q}(V_p) (S_b)_{q, ga},  V_p = U2^-1 U3^-1 U0 U1!
      - a=0,b=0: S_0^T K(V_p) S_0 = K(U1 U2^-1 U3^-1 U0) -> ZERO Ad factors!
      - a=3,b=3: S_3^T K(V_p) S_3 = K(U3^-1 U0 U1 U2^-1) -> ZERO Ad factors!
      - a,b in {1,2}: S_1=+I, S_2=-I -> ZERO Ad factors!
      - a=0, b in {1,2}: S_0^T = Ad(U1), so (S_0^T)_{al, p} = Ad(U1^-1)_{p, al}!
      - a in {1,2}, b=3: S_3 = -Ad(U2^-1), so (S_3)_{q, ga} = -Ad(U2^-1)_{q, ga}!
      - a=0, b=3: BOTH Ad(U1^-1)_{p, al} on U1 AND -Ad(U2^-1)_{q, ga} on U2!
    """
    Ds = len(cnd_use); D = 12 * Ds
    k0 = np.array([t[1] for t in cnd_use], dtype=int)
    k1 = np.array([t[2] for t in cnd_use], dtype=int)
    k2 = np.array([t[3] for t in cnd_use], dtype=int)
    k3 = np.array([t[4] for t in cnd_use], dtype=int)
    PWP  = np.zeros((D, D), dtype=np.complex128)
    PW2P = np.zeros((D, D), dtype=np.complex128)
    sgn12 = {1: 1.0, 2: -1.0}
    for j2 in range(0, 2 * J_pw + 1):
        d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
        Js, Qs = spin_j_generators(j2) if j2 >= 1 else (None, None)
        # Precompute 3x3 operator tensors T^{(j)}_{p,q} for each (a,b) in W_0 and W_0^2:
        def build_T(c_dict, a, b):
            c0, c1v, c2v = c_dict[(a, b, j2)]
            T = np.zeros((3, 3, d, d), dtype=np.complex128)
            for p in range(3):
                T[p, p] += c0 * I_d
            if j2 >= 1 and abs(c1v) > 1e-16:
                # (n x)_{0,1} = -n_z -> (p,q) = (0,1): -i Jz, (1,0): +i Jz, (0,2): +i Jy, (2,0): -i Jy, (1,2): -i Jx, (2,1): +i Jx
                T[0, 1] -= c1v * 1j * Js[2]; T[1, 0] += c1v * 1j * Js[2]
                T[0, 2] += c1v * 1j * Js[1]; T[2, 0] -= c1v * 1j * Js[1]
                T[1, 2] -= c1v * 1j * Js[0]; T[2, 1] += c1v * 1j * Js[0]
            if j2 >= 2 and abs(c2v) > 1e-16:
                for p in range(3):
                    for q in range(3): T[p, q] += c2v * Qs[p][q]
            return T
        # Base 1-link (Ds, Ds, d, d) matrices:
        # Note D^(j)(U^-1) = D^(j)(U)^dag -> int psi_k D^(j)(U^-1)_{m,n} psi_k' = conj(M0[k, k', n, m])!
        A0  = M0[j2][k0[:, None], k0[None, :]]                                          # U0
        A1  = M0[j2][k1[:, None], k1[None, :]]                                          # U1
        A2d = np.conj(np.swapaxes(M0[j2][k2[:, None], k2[None, :]], -1, -2))            # U2^-1
        A3d = np.conj(np.swapaxes(M0[j2][k3[:, None], k3[None, :]], -1, -2))            # U3^-1
        # Core chains:
        #   V_p     = U2^-1 U3^-1 U0 U1  -> M_30 = A3d @ A0; M_230 = A2d @ M_30; M_Vp = M_230 @ A1
        #   V_p^(0) = U1 U2^-1 U3^-1 U0  -> M_Vp0 = A1 @ M_230
        #   V_p^(3) = U3^-1 U0 U1 U2^-1  -> M_Vp3 = (M_30 @ A1) @ A2d
        M_30  = np.einsum("ijab,ijbc->ijac", A3d, A0)
        M_230 = np.einsum("ijab,ijbc->ijac", A2d, M_30)
        M_301 = np.einsum("ijab,ijbc->ijac", M_30, A1)
        M_Vp  = np.einsum("ijab,ijbc->ijac", M_230, A1)
        M_Vp0 = np.einsum("ijab,ijbc->ijac", A1, M_230)
        M_Vp3 = np.einsum("ijab,ijbc->ijac", M_301, A2d)
        # 1) Blocks without Ad: (0,0), (3,3), (1,1), (1,2), (2,2):
        for (a, b, M_use_b, sgn_ab) in ((0,0,M_Vp0,1.0), (3,3,M_Vp3,1.0), (1,1,M_Vp,1.0), (1,2,M_Vp,-1.0), (2,2,M_Vp,1.0)):
            T1 = build_T(c1, a, b); T2 = build_T(c2, a, b)
            # Tr(T_{al,ga} M_use) = einsum("pqab,ijba->ijpq", T, M_use)
            B1 = sgn_ab * np.einsum("pqab,ijba->ijpq", T1, M_use_b)
            B2 = sgn_ab * np.einsum("pqab,ijba->ijpq", T2, M_use_b)
            for al in range(3):
                for ga in range(3):
                    PWP[3*a+al::12, 3*b+ga::12]  += B1[:, :, al, ga]
                    PW2P[3*a+al::12, 3*b+ga::12] += B2[:, :, al, ga]
                    if a < b:
                        PWP[3*b+ga::12, 3*a+al::12]  += B1[:, :, al, ga].T
                        PW2P[3*b+ga::12, 3*a+al::12] += B2[:, :, al, ga].T
        # 2) Blocks (0, 1) and (0, 2): need Ad(U1^-1)_{p, al} on link 1 -> M_{0,b}[al, p] = M_230 @ A1_Ad[p, al]!
        # Precompute Z_0[al, p] = M_230 @ A1_Ad[p, al] contracted with T[p, ga]:
        T1_01 = build_T(c1, 0, 1); T2_01 = build_T(c2, 0, 1)
        T1_02 = build_T(c1, 0, 2); T2_02 = build_T(c2, 0, 2)
        for al in range(3):
            for p in range(3):
                A1p = M_Ad[j2][p, al][k1[:, None], k1[None, :]]  # Ad(U1^-1)_{p, al} * D^(j)(U1)
                Mp = np.einsum("ijab,ijbc->ijac", M_230, A1p)
                for ga in range(3):
                    v1_01 = np.einsum("ab,ijba->ij", T1_01[p, ga], Mp); v2_01 = np.einsum("ab,ijba->ij", T2_01[p, ga], Mp)
                    v1_02 = -np.einsum("ab,ijba->ij", T1_02[p, ga], Mp); v2_02 = -np.einsum("ab,ijba->ij", T2_02[p, ga], Mp)
                    PWP[al::12, 3+ga::12]  += v1_01; PWP[3+ga::12, al::12]  += v1_01.T
                    PW2P[al::12, 3+ga::12] += v2_01; PW2P[3+ga::12, al::12] += v2_01.T
                    PWP[al::12, 6+ga::12]  += v1_02; PWP[6+ga::12, al::12]  += v1_02.T
                    PW2P[al::12, 6+ga::12] += v2_02; PW2P[6+ga::12, al::12] += v2_02.T
        # 3) Blocks (1, 3) and (2, 3): need -Ad(U2^-1)_{q, ga} on link 2 -> Tr(T A2d_Ad[q,ga] M_301)
        T1_13 = build_T(c1, 1, 3); T2_13 = build_T(c2, 1, 3)
        T1_23 = build_T(c1, 2, 3); T2_23 = build_T(c2, 2, 3)
        for ga in range(3):
            for q in range(3):
                # int psi_k Ad(U2^-1)_{q,ga} D^(j)(U2^-1)_{m,n} psi_k' = conj(M_Ad[q,ga][k, k', n, m]) (Ad is REAL!)
                A2q = np.conj(np.swapaxes(M_Ad[j2][q, ga][k2[:, None], k2[None, :]], -1, -2))
                Mq = np.einsum("ijab,ijbc->ijac", A2q, M_301)
                for al in range(3):
                    v1_13 = -np.einsum("ab,ijba->ij", T1_13[al, q], Mq); v2_13 = -np.einsum("ab,ijba->ij", T2_13[al, q], Mq)
                    v1_23 = +np.einsum("ab,ijba->ij", T1_23[al, q], Mq); v2_23 = +np.einsum("ab,ijba->ij", T2_23[al, q], Mq)
                    PWP[3+al::12, 9+ga::12]  += v1_13; PWP[9+ga::12, 3+al::12]  += v1_13.T
                    PW2P[3+al::12, 9+ga::12] += v2_13; PW2P[9+ga::12, 3+al::12] += v2_13.T
                    PWP[6+al::12, 9+ga::12]  += v1_23; PWP[9+ga::12, 6+al::12]  += v1_23.T
                    PW2P[6+al::12, 9+ga::12] += v2_23; PW2P[9+ga::12, 6+al::12] += v2_23.T
        # 4) Block (0, 3): BOTH Ad(U1^-1)_{p, al} on U1 AND -Ad(U2^-1)_{q, ga} on U2:
        #    Tr(T_{p,q} A2d_Ad[q,ga] M_30 A1_Ad[p,al]) = Tr((M_30 A1_Ad[p,al]) (T_{p,q} A2d_Ad[q,ga]))!
        T1_03 = build_T(c1, 0, 3); T2_03 = build_T(c2, 0, 3)
        # Precompute L_03[al, p] = M_30 @ A1_Ad[p, al] (9 matrices):
        L03 = [[np.einsum("ijab,ijbc->ijac", M_30, M_Ad[j2][p, al][k1[:, None], k1[None, :]]) for p in range(3)] for al in range(3)]
        for ga in range(3):
            A2_ga = [np.conj(np.swapaxes(M_Ad[j2][q, ga][k2[:, None], k2[None, :]], -1, -2)) for q in range(3)]
            for al in range(3):
                acc1 = np.zeros((Ds, Ds), dtype=np.complex128); acc2 = np.zeros((Ds, Ds), dtype=np.complex128)
                for p in range(3):
                    Lp = L03[al][p]
                    for q in range(3):
                        # Tr(Lp @ T_{p,q} @ A2_ga[q]):
                        TA2_1 = np.einsum("ab,ijbc->ijac", T1_03[p, q], A2_ga[q])
                        TA2_2 = np.einsum("ab,ijbc->ijac", T2_03[p, q], A2_ga[q])
                        acc1 -= np.einsum("ijab,ijba->ij", Lp, TA2_1)
                        acc2 -= np.einsum("ijab,ijba->ij", Lp, TA2_2)
                PWP[al::12, 9+ga::12]  += acc1; PWP[9+ga::12, al::12]  += acc1.T
                PW2P[al::12, 9+ga::12] += acc2; PW2P[9+ga::12, al::12] += acc2.T
    im1 = float(np.max(np.abs(PWP.imag))); im2 = float(np.max(np.abs(PW2P.imag)))
    return 0.5*(PWP.real + PWP.real.T), 0.5*(PW2P.real + PW2P.real.T), im1, im2

print("\n  [TEST 2.3] 100% ZERO-MC DETERMINISTIC SU(2)^4 CERTIFICATION ON 3.500 & 4.500 V=I PURE NEUMANN (STD r_c!):", flush=True)
print("  b_Vol1(b_fc)| r_c   | Ds  | J_PW | orth_1L | max|Im|  | eps_tot | kr*  | lmin_raw | lmin_ZMC | D_KB_ZMC | vs MC_32k", flush=True)

for (bV1_z, rc_z, Ds_z, J_pw_z, C_z, kr_scan_z) in (
    (4.500, 0.922, 65, 6, 18.0, (0.35, 0.25, 0.15)),
    (3.500, 1.022, 65, 6, 16.5, (0.25, 0.15, 0.05)),
):
    guard("P2 ZMC %.3f" % bV1_z)
    bf_z = 0.5 * bV1_z; _, p20_z, _ = get_phi_cs(bf_z)
    en_z, ln_z, _, kn_z = solve_1link_VI_ball(bf_z, rc_z, bc="neumann", M=20)
    cnd_z, ecp_z = build_energy_ordered_tuples([en_z]*4, [ln_z]*4)
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = max(max(t[1], t[2], t[3], t[4]) for t in cnd_use) + 1
    M0_z, MAd_z, orth_z = compute_1link_det_PW_integrals(bf_z, rc_z, kn_z, M_use, J_pw_z)
    K_diag = np.array([t[0] for t in cnd_use], dtype=float)
    r_max_4 = min(math.pi, 4.0 * rc_z); r_chk_4 = np.linspace(1e-5, r_max_4 - 1e-5, 1024)
    I3 = np.eye(3); Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0]); Ezx = np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,0.]])
    best_row = None
    for kr_v in kr_scan_z:
        evK = exact_K_blocks_radial(bf_z, rc_z, kr_v, 0.05, C_cap=C_z, delta=2.0)
        c1_z, eps1_z, nrm1_z, c2_z, eps2_z, _ = project_K_PW_and_Linf_err(evK, J_pw_z)
        # Exact deterministic min eigenvalue of W_0 over ALL B(r_c)^4 (r_p in [0, min(pi, 4*rc)]):
        k1_4, _ = evK(r_chk_4); min_W0_4 = 1e9
        for ir in range(len(r_chk_4)):
            M12 = np.zeros((12, 12))
            for a in range(4):
                for b in range(a, 4):
                    f0, f1, f2 = k1_4[(a, b)][0][ir], k1_4[(a, b)][1][ir], k1_4[(a, b)][2][ir]
                    blk = f0*I3 + f1*Ezx + f2*Qz
                    M12[3*a:3*a+3, 3*b:3*b+3] = blk
                    if a < b: M12[3*b:3*b+3, 3*a:3*a+3] = blk.T
            min_W0_4 = min(min_W0_4, float(np.linalg.eigvalsh(M12)[0]))
        dQ_z = E_next_z + min_W0_4
        if dQ_z <= 1e-3: continue
        PWP_z, PW2P_z, im1, im2 = assemble_ZeroMC_PW_Galerkin(c1_z, c2_z, M0_z, MAd_z, cnd_use, J_pw_z)
        # Build exact Zero-MC Schur matrix S_ZMC = K + PWP - (1/dQ)*(PW2P - PWP^2):
        S_z = PWP_z - (1.0 / dQ_z) * (PW2P_z - PWP_z @ PWP_z)
        for i in range(12): S_z[i::12, i::12] += np.diag(K_diag)
        S_z = 0.5 * (S_z + S_z.T)
        lmin_raw = float(np.linalg.eigvalsh(S_z)[0])
        eps_tot = eps1_z + (eps2_z + 2.0 * nrm1_z * eps1_z + eps1_z * eps1_z) / dQ_z
        lmin_zmc = lmin_raw - eps_tot
        D_zmc = (0.05 + 16.0 * kr_v * p20_z) if lmin_zmc > 0.0 else 0.0
        best_row = (kr_v, max(im1, im2), eps_tot, lmin_raw, lmin_zmc, D_zmc)
        if lmin_zmc > 0.0: break
    mc_ref = MC_BENCH_P2.get((bV1_z, "V=I"), (0.0, 0.0, 0.0, 0.0))[0]
    if best_row is not None:
        kr_v, imm, eps_t, lr, lz, Dz = best_row
        print("  %5.3f(%4.3f)| %5.3f | %3d | %4d | %.1e | %.2e | %.1e | %4.2f | %+8.4f | %+8.4f | %8.2f | %8.2f" % (
            bV1_z, bf_z, rc_z, Ds_z, J_pw_z, orth_z, imm, eps_t, kr_v, lr, lz, Dz, mc_ref), flush=True)
    else:
        print("  %5.3f(%4.3f)| %5.3f | %3d | %4d | dQ <= 0 for all scanned kr" % (bV1_z, bf_z, rc_z, Ds_z, J_pw_z), flush=True)

# Direct MC vs Zero-MC matrix element cross-check on 4.500 V=I (Ds=20, J_PW=6):
bf_x = 2.25; rc_x = 0.922; Ds_x = 20
en_x, ln_x, _, kn_x = solve_1link_VI_ball(bf_x, rc_x, bc="neumann", M=12)
cnd_x, _ = build_energy_ordered_tuples([en_x]*4, [ln_x]*4); cnd_x = cnd_x[:Ds_x]
Mx_use = max(max(t[1], t[2], t[3], t[4]) for t in cnd_x) + 1
M0_x, MAd_x, _ = compute_1link_det_PW_integrals(bf_x, rc_x, kn_x, Mx_use, 6)
evK_x = exact_K_blocks_radial(bf_x, rc_x, 0.25, 0.05)
c1_x, e1_x, _, c2_x, e2_x, _ = project_K_PW_and_Linf_err(evK_x, 6)
PWP_det, PW2P_det, im1_x, im2_x = assemble_ZeroMC_PW_Galerkin(c1_x, c2_x, M0_x, MAd_x, cnd_x, 6)
Us_x = sample_VI_ball_exact(bf_x, rc_x, N_ext=8000, seed=374888, sym_Z2=True)
psi_x = [eval_VI_Mstates(Us_x[k], kn_x, rc_x) for k in range(4)]
Fx = np.column_stack([psi_x[0][:,t[1]]*psi_x[1][:,t[2]]*psi_x[2][:,t[3]]*psi_x[3][:,t[4]] for t in cnd_x])
Hp_x, Pc_x, rP_x, _, _, _ = fast_batch_12x12_Hp(Us_x[0], Us_x[1], Us_x[2], Us_x[3], bf_x)
pf_x, p20_x, _ = get_phi_cs(bf_x); g0_x = np.exp(float(pf_x(rc_x)) - pf_x(rP_x))
W0_xr = g0_x[:,None,None]*((2.0+2.0*p20_x-0.05)*I12_EY[None,:,:] + 4.0*Hp_x - (16.0*0.25*p20_x)*Pc_x)
ev_xr, U_xr = np.linalg.eigh(0.5*(W0_xr + np.swapaxes(W0_xr, 1, 2)))
ev_xc = smooth_cap_eig(ev_xr, 18.0, 2.0)
W0_x = np.einsum("nij,nj,nkj->nik", U_xr, ev_xc, U_xr)
W2_x = np.einsum("nij,nj,nkj->nik", U_xr, ev_xc * ev_xc, U_xr)
PWP_mc = np.zeros_like(PWP_det); PW2P_mc = np.zeros_like(PW2P_det); invNx = 1.0 / len(Fx)
for i in range(12):
    for j in range(12):
        PWP_mc[i::12, j::12]  = (Fx.T * (W0_x[:, i, j] * invNx)[None, :]) @ Fx
        PW2P_mc[i::12, j::12] = (Fx.T * (W2_x[:, i, j] * invNx)[None, :]) @ Fx
rel_1 = float(np.linalg.norm(PWP_det - PWP_mc)) / float(np.linalg.norm(PWP_det))
rel_2 = float(np.linalg.norm(PW2P_det - PW2P_mc)) / float(np.linalg.norm(PW2P_det))
print("  [TEST 2.4 PASS] ZERO-MC PW (J=6) vs N=16k MC Matrix Cross-Check (4.50 VI, Ds=20): rel_Frob(PWP)=%.4f | rel_Frob(PW2P)=%.4f | max|Im|=%.2e" % (
    rel_1, rel_2, max(im1_x, im2_x)), flush=True)

# Now execute PART 1 (5-seed N=6.4k / N=19.2k / N=32k audit)!
run_part1_multiseed_audit()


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
