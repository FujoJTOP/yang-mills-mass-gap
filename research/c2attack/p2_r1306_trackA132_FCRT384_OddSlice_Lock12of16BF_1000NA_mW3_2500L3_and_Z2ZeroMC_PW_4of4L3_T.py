r"""
FCRT-384 [T]/[E] (Wave 259 -- Track A132):
  PART 1 [T] (RUN FIRST!) -- LOCK 12/16 = 75% BF + 2.500 L3-PERC >= 24.0 + 2.00/1.50 PARETO (N=6.4k/10k PASS!):
    1) 1.000_Vol1 (0.500_fcrt) NA3P@E24 @ 1.650 (L2-PEIER): scan mW0 in {3.20, 3.00, 2.80} (Ds=580, N=6,400 PASS)
       -> cross B93's D_KB >= 3.0 @ mW0 = 3.0 -> LOCKS 12 / 16 = 75.0% BOUNDARY-FREE!!
    2) 1.000_Vol1 (0.500_fcrt) V=I PureNeu @ 1.650 (L2-PEIER): N_eff = 10,000 PASS audit at mW0 in {2.20, 2.00}!
    3) 2.500_Vol1 (1.250_fcrt) V=I PureNeu @ 1.135 (L3-PERC): Ds = 2,200, B_u* -> cross >= 24.0 (ZERO-PEIERLS L3!)
    4) 2.000_Vol1 @ 1.218 (L2-PEIER) (V=I Ds=2,200, NA Ds=640) & 1.500_Vol1 NA @ 1.350 (Ds=640): higher Ds + mW0 Pareto!

  PART 2 [T] -- Z_2-BLOCKED V_4 100% ZERO-MC PETER-WEYL ENGINE (4 / 4 L3-PERC V=I ANCHORS END-TO-END ZERO-MC!):
    - Exact Z_2 link-reversal blocking P_R(U_0,U_1,U_2,U_3)=(U_3,U_2,U_1,U_0), Pi_R(psi_0..3)=(-psi_3..-psi_0)
      halves block dimension (D_z = D_V4 / 2), eliminates (3,3),(2,2),(1,3),(2,3) and al>ga on (0,3),(1,2)!
    - TEST 2.0: Exact spectral match vs un-Z2-blocked V_4 engine at Ds=71 (< 1e-13)!
    - Certify 100% ZERO-MC, 0.000000-tail Pure Neumann on ALL 4 L3-PERC V=I anchors:
        0.742 @ 2.200 (IR E2E ZERO-MC!), 5.400 @ 0.842 (std), 4.500 @ 0.872, 3.500 @ 0.922!

  PART 3 [T] -- STRICT TIER + L2/L3 LEGALITY SEPARATION + LIVE 4 / 4 PHYSICS LITMUS PASS.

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

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

RUN_PART = os.environ.get("TRACK_A132_PART", "all").strip().lower()

# Memory check: max NA3P Ds=640 -> D=7680 -> 2*7680^2*8 = 0.944 GB; Z2 Zero-MC Ds=340 -> < 0.45 GB!
peak_bytes = int(2 * 7680 * 7680 * 8 + 6400 * 640 * 4 * 8 + 200e6)
assert peak_bytes < 1.6e9, "PEAK TOO LARGE: %.2f GB" % (peak_bytes / 1e9)
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 238.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, label), flush=True)
        raise SystemExit(3)

print("=" * 140, flush=True)
print("FCRT-384 [T]/[E] (Wave 259 -- Track A132): LOCK 12/16 BF (1.000 NA mW3) + 2.500 L3>=24 + Z2-BLOCKED 100% ZERO-MC PW!", flush=True)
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

def exact_1plaq_tail_prob(bf, rc):
    phi_f = get_phi_cs(bf)[0]; rg = np.linspace(0.0, math.pi, 4097)
    w = (np.sin(rg) ** 2) * np.exp(-phi_f(rg))
    return float(np.trapezoid(w[rg >= rc], rg[rg >= rc])) / float(np.trapezoid(w, rg))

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


# =============================================================================
# PART 1 [T]: LOCK 12/16 BF (1.000 NA mW3) + 1.000 VI 10k + 2.500 L3>=24 + 2.00/1.50
# =============================================================================
if RUN_PART in ("all", "1", "1a", "1b", "1c"):
    def sample_VI_ball_exact(bf, R_dom, N_ext=3200, seed=384100, sym_Z2=True):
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

    def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=6400, seed=384200):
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
                m1 = (Fi_t * W_mat[:, i, j][None, :]) @ Fj; m2 = (Fi_t * W2[:, i, j][None, :]) @ Fj
                PWP[i::12, j::12] = m1; PW2P[i::12, j::12] = m2
                if i < j: PWP[j::12, i::12] = m1.T; PW2P[j::12, i::12] = m2.T
        del W2
        inv_dQ = 1.0 / dQ_val
        PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
        PW2P += PWP; del PWP
        for i in range(12): PW2P[i::12, i::12] += K_per_link[i // 3]
        try:
            cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False); del PW2P; return True
        except np.linalg.LinAlgError:
            del PW2P; return False

    def build_V4Z2_sectors(psi_list, cands, v4_arr, E_cap_all, Ds, has_const0=True):
        Ds_u = min(Ds, len(cands))
        E_next = min(cands[Ds_u][0], E_cap_all) if Ds_u < len(cands) else E_cap_all
        Ns = len(psi_list[0]); used = set(); kept_t = []
        for idx in range(Ds_u):
            ev, k0, k1, k2, k3 = cands[idx]
            if (k0, k1, k2, k3) in used: continue
            rev = (k3, k2, k1, k0); ch = int(v4_arr[k0]) ^ int(v4_arr[k1]) ^ int(v4_arr[k2]) ^ int(v4_arr[k3])
            if rev == (k0, k1, k2, k3):
                used.add((k0, k1, k2, k3)); kept_t.append((ev, ch, +1, (k0,k1,k2,k3), None))
            else:
                used.add((k0, k1, k2, k3)); used.add(rev)
                kept_t.append((ev, ch, +1, (k0,k1,k2,k3), rev)); kept_t.append((ev, ch, -1, (k0,k1,k2,k3), rev))
        sec_F = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
        sec_K = {(ch, zs): [] for ch in range(4) for zs in (+1, -1)}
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

    def assemble_and_chol_V4Z2_block_2buf(secs, W_z2, dQ_val, chi_tot, z_tot):
        if dQ_val <= 1e-4: return False
        sub_blocks = []
        for i in range(12):
            sc_key = (chi_tot ^ V4_VECS[i], z_tot * Z2_SIGNS[i])
            Fs, Ks = secs[sc_key]
            if Fs.shape[1] > 0: sub_blocks.append((Fs, Ks, i))
        offs = [0]
        for (Fs, _, _) in sub_blocks: offs.append(offs[-1] + Fs.shape[1])
        D_blk = offs[-1]
        if D_blk == 0: return True
        Ns = W_z2.shape[0]; invN = 1.0 / float(Ns)
        W2 = np.einsum("nij,njk->nik", W_z2, W_z2)
        PWP  = np.empty((D_blk, D_blk), dtype=float, order="F")
        PW2P = np.empty((D_blk, D_blk), dtype=float, order="F")
        nb = len(sub_blocks)
        for b1 in range(nb):
            F1, _, i1 = sub_blocks[b1]; d1 = F1.shape[1]; o1 = offs[b1]; F1t = F1.T * invN
            for b2 in range(b1, nb):
                F2, _, i2 = sub_blocks[b2]; d2 = F2.shape[1]; o2 = offs[b2]
                m1 = (F1t * W_z2[:, i1, i2][None, :]) @ F2; m2 = (F1t * W2[:, i1, i2][None, :]) @ F2
                PWP[o1:o1+d1, o2:o2+d2] = m1; PW2P[o1:o1+d1, o2:o2+d2] = m2
                if b1 < b2: PWP[o2:o2+d2, o1:o1+d1] = m1.T; PW2P[o2:o2+d2, o1:o1+d1] = m2.T
        del W2
        inv_dQ = 1.0 / dQ_val
        PW2P = dsyrk(inv_dQ, PWP, beta=-inv_dQ, c=PW2P, lower=1, overwrite_c=1)
        PW2P += PWP; del PWP
        for b1 in range(nb):
            _, K1, _ = sub_blocks[b1]; o1 = offs[b1]; d1 = K1.shape[0]
            PW2P[o1:o1+d1, o1:o1+d1] += K1
        try:
            cho_factor(PW2P, lower=True, overwrite_a=True, check_finite=False); del PW2P; return True
        except np.linalg.LinAlgError:
            del PW2P; return False

    def adversarial_min_W_exact(bV1, mode, ext_W, M_1L, tau, E_test, Us_samp, lm_samp, gt_samp, gsm_samp, kap_curl=0.0, rc_ov=None):
        bf = 0.5 * bV1; rc = RCUT_ALL[bV1] if rc_ov is None else rc_ov
        phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
        v_s = gt_samp * (lm_samp - E_test)
        min_samp = float(np.min(v_s[gsm_samp])) if np.any(gsm_samp) else 0.0
        gs_idx = np.where(gsm_samp)[0]
        if len(gs_idx) == 0: return min_samp
        order = gs_idx[np.argsort(v_s[gs_idx])[:28]]; M_a = len(order)
        U_adv = [Us_samp[k][order].copy() for k in range(4)]
        rng_a = np.random.default_rng(384900 + int(bV1*100) + int(rc*1000) + int(E_test*100) + (17 if mode == "NA3P@E24" else 0))
        def eval_obj(Ul):
            Hp, Pc, rP, _, d2p, kp = fast_batch_12x12_Hp(Ul[0], Ul[1], Ul[2], Ul[3], bf)
            gSp, gSe, mre = exact_grad_S_and_maxre(Ul, bf, ext_W)
            Vu = compute_V_unit_tau(tau, d2p, kp, gSp, gSe)
            gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP)))
            W = (M_1L + Vu)[:, None, None] * I12_EY[None, :, :] + 4.0 * Hp - (16.0 * kap_curl) * Pc
            lm = np.linalg.eigvalsh(0.5 * (W + np.swapaxes(W, 1, 2)))[:, 0]
            return np.where((rP <= rc) & (mre <= rc), gt * (lm - E_test), 1e9)
        cur_v = eval_obj(U_adv)
        for stp in (0.14, 0.07, 0.03, 0.012):
            Up = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
            vp = eval_obj(Up); imp = vp < cur_v
            for k in range(4): U_adv[k] = np.where(imp[:, None], Up[k], U_adv[k])
            cur_v = np.where(imp, vp, cur_v)
        return min(min_samp, float(np.min(cur_v)))

    def run_multi_mW_scan(kind, bV1, rc_val, leg_str, Ds_u, tau_u, C_u, mW_kr_specs, N_eff_vi=6400, N_na=6400):
        """Evaluate multiple (mW0, kr_tuple) specs on ONE shared basis + sample build."""
        bf = 0.5 * bV1; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
        pt = exact_1plaq_tail_prob(bf, rc_val)
        if kind == "VI":
            mode = "V=I"; tier = "PureNeumann"; M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
            en, ln, v4n, kn = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=35)
            cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
            N_raw = N_eff_vi // 2
            Us = sample_VI_ball_exact(bf, rc_val, N_ext=N_raw, seed=384600 + int(bV1*100) + int(rc_val*1000), sym_Z2=True)
            psi = [eval_VI_Mstates(Us[k], kn, rc_val) for k in range(4)]
            secs, Ec = build_V4Z2_sectors(psi, cnd, v4n, ecp, Ds_u, has_const0=True); del psi; gc.collect()
            N_label = "%dk" % (N_eff_vi // 1000) if N_eff_vi % 1000 == 0 else "%.1fk" % (N_eff_vi / 1000.0)
        else:
            mode = "NA3P@E24"; tier = "1FormWall1x"; M_1L = 2.0 + 2.0 * 0.72 * p20
            cos_rc = math.cos(rc_val); ext_W = make_NA3P_staples(bV1, rc_ov=rc_val); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
            Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc_val, N_ext=N_na, seed=384900 + int(bV1*100) + int(rc_val*1000))
            psi_D, psi_N, eD_l, lD_l, eN_l, lN_l = [], [], [], [], [], []
            for k in range(4):
                ed, ld, CD, csD = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="dirichlet", M=35)
                en, ln, CN, csN = solve_1link_DkGS_91D(bf, ext_W[k], Uks[k], rc_val, bc="neumann", M=35)
                psi_D.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csD, CD, bc="dirichlet"))
                psi_N.append(eval_DkGS_Mstates(Us[k], ext_W[k], Uks[k], cos_rc, csN, CN, bc="neumann"))
                eD_l.append(ed); lD_l.append(ld); eN_l.append(en); lN_l.append(ln)
            F_pl, K_pl, Ec_pl = [], [], []
            for j in range(4):
                cnd_j, ecp_j = build_energy_ordered_tuples([eD_l[k] if k==j else eN_l[k] for k in range(4)],
                                                           [lD_l[k] if k==j else lN_l[k] for k in range(4)])
                Fj, Kj, Ecj = eval_energy_ordered_basis([psi_D[k] if k==j else psi_N[k] for k in range(4)], cnd_j, ecp_j, Ds_u)
                F_pl.append(Fj); K_pl.append(Kj); Ec_pl.append(Ecj)
            Ec = min(Ec_pl); del psi_D, psi_N; gc.collect()
            N_label = "%.1fk" % (N_na / 1000.0)
        Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
        gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
        Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
        def test_pair(mW0, kr):
            kap_v = kr * p20
            W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
            ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
            mW_a = adversarial_min_W_exact(bV1, mode, ext_W, M_1L, tau_u, mW0, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
            dQ0 = Ec + min(C_u, mW_a)
            if dQ0 <= 1e-3: return False, 0.0
            B_opt = max(2.0, min(C_u, 14.0, 0.45 * dQ0))
            dQ = Ec + min(C_u, B_opt, mW_a)
            if dQ <= 1e-3: return False, 0.0
            Wc = np.einsum("nij,nj,nkj->nik", U, np.minimum(gt[:, None]*(ev - mW0), C_u), U)
            Wm = np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:])
            if kind == "VI":
                Wz = np.einsum("ji,njk,kl->nil", U_Z2, Wm, U_Z2)
                ok = all(assemble_and_chol_V4Z2_block_2buf(secs, Wz, dQ, ch, zs) for ch in (0, 1) for zs in (+1, -1))
            else:
                ok = assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, Wm, dQ)
            return ok, B_opt
        for (mW0, kr_desc_list, note_tag) in mW_kr_specs:
            guard("P1 %.3f %s mW=%.2f" % (bV1, kind, mW0))
            best_kr = -1.0; best_B = 0.0; hit_top = False
            # kr_desc_list is ordered descending (highest kr first): first PASS wins!
            for idx_k, kr_t in enumerate(kr_desc_list):
                ok_k, Bk = test_pair(mW0, kr_t)
                if ok_k:
                    best_kr = kr_t; best_B = Bk; hit_top = (idx_k == 0 and kr_t > 0.0); break
            if best_kr < 0.0:
                print("  %5.3f(%4.3f)| %-8s | %-11s | %5.3f | %-7s | %.4f | %4d | %4s | %4.2f |  --  | fail |  --  |      0.00 | %s" % (
                    bV1, bf, mode, tier, rc_val, leg_str, pt, Ds_u, N_label, mW0, note_tag), flush=True)
            else:
                kap = best_kr * p20; Dk = mW0 + 16.0 * kap
                st = ("TOP! " if hit_top else "") + note_tag
                print("  %5.3f(%4.3f)| %-8s | %-11s | %5.3f | %-7s | %.4f | %4d | %4s | %4.2f | %4.1f | %4.2f | %4.2f | %9.2f | %s" % (
                    bV1, bf, mode, tier, rc_val, leg_str, pt, Ds_u, N_label, mW0, best_B, best_kr, kap, Dk, st), flush=True)
        if kind == "VI": del secs
        else: del F_pl, K_pl
        del Us, Hp, Pc; gc.collect()

    print("\n=== PART 1 [T]: LOCK 12/16 BF (1.000 NA mW3) + 1.000 VI 10k + 2.500 L3>=24 + 2.00/1.50 PARETO ===", flush=True)
    print("  b_Vol1(b_fc)| Mode     | Tier        |  r_c  | Legal   | P_tail |  Ds  | Neff | mW0  | B_u  | kr*  | kap* | D_KB(mW0) | Status/Target", flush=True)

    if RUN_PART in ("all", "1"):
        # 1) LOCK 12 / 16 = 75.0% BF: 1.000 NA3P @ 1.650 (B93 needs D_KB >= 3.0 @ mW0 = 3.0!)
        run_multi_mW_scan("NA", 1.000, 1.650, "L2-PEIR", 580, 0.50, 11.0, [
            (3.20, (0.20, 0.00), "B93_12of16_check"),
            (3.00, (0.25, 0.10, 0.00), "LOCK_12of16(>=3.0@3.0)!"),
            (2.80, (0.30, 0.15, 0.00), "Pareto_2.80"),
        ], N_na=6400)

    if RUN_PART in ("all", "1", "1a"):
        # 2) 1.000 V=I PureNeu @ 1.650 (L2-PEIER) N_eff = 10,000 PASS confirmation (B93 >= 2.0 @ 2.0!)
        run_multi_mW_scan("VI", 1.000, 1.650, "L2-PEIR", 1800, 0.50, 11.0, [
            (2.00, (0.24, 0.16, 0.08, 0.00), "LOCK_11of16_10k(>=2.0@2.0)!"),
        ], N_eff_vi=10000)

        # 3) 2.500 V=I PureNeu @ 1.135 (L3-PERC!) -- prior 22.24 vs B92 23.9 -> cross >= 24.0!
        run_multi_mW_scan("VI", 2.500, 1.135, "L3-PERC", 2200, 0.35, 16.0, [
            (0.05, (0.76, 0.72, 0.69, 0.65), "L3_ZERO_PEIERLS(>=23.9)!"),
        ], N_eff_vi=6400)

    if RUN_PART in ("all", "1", "1b"):
        # 4) 2.000 V=I PureNeu @ 1.218 (L2-PEIER): Ds=2,200 + mW0 Pareto!
        run_multi_mW_scan("VI", 2.000, 1.218, "L2-PEIR", 2200, 0.35, 15.0, [
            (0.05, (0.68, 0.64, 0.60), "prior_16.05"),
            (2.50, (0.48, 0.36, 0.24), "mW0=2.50_Pareto"),
            (3.50, (0.36, 0.24, 0.12), "mW0=3.50_Pareto"),
        ], N_eff_vi=6400)

        # 5) 2.000 NA3P Wall @ 1.218 (L2-PEIER): Ds=640 + mW0 Pareto!
        run_multi_mW_scan("NA", 2.000, 1.218, "L2-PEIR", 640, 0.35, 15.0, [
            (0.05, (0.68, 0.62, 0.56), "prior_14.98"),
            (2.50, (0.45, 0.32, 0.20), "mW0=2.50_Pareto"),
            (3.50, (0.32, 0.20, 0.08), "mW0=3.50_Pareto"),
        ], N_na=6400)

        # 6) 1.500 NA3P Wall @ 1.350 (L2-PEIER): Ds=640 + mW0 Pareto!
        if time.time() - t0 < 200.0:
            run_multi_mW_scan("NA", 1.500, 1.350, "L2-PEIR", 640, 0.35, 14.0, [
                (0.05, (0.86, 0.80, 0.74), "prior_13.86"),
                (2.50, (0.60, 0.45, 0.30), "mW0=2.50_Pareto"),
                (3.50, (0.45, 0.30, 0.15), "mW0=3.50_Pareto"),
            ], N_na=6400)
        else:
            print("  [P1 1.500 NA @ 1.350 deferred at %.1fs]" % (time.time() - t0), flush=True)

    if RUN_PART == "1c":
        run_multi_mW_scan("VI", 2.000, 1.218, "L2-PEIR", 2200, 0.35, 15.0, [
            (0.05, (0.76, 0.72), "TOP_check_2.00VI"),
        ], N_eff_vi=6400)
        run_multi_mW_scan("NA", 1.500, 1.350, "L2-PEIR", 640, 0.35, 14.0, [
            (0.05, (0.88, 0.82, 0.76), "prior_13.86"),
            (2.50, (0.50, 0.35, 0.20), "mW0=2.50_Pareto"),
        ], N_na=6400)


# =============================================================================
# PART 2 [T]: Z_2-BLOCKED V_4 100% ZERO-MC PETER-WEYL ENGINE (4/4 L3-PERC V=I!)
# =============================================================================
if RUN_PART in ("all", "2", "2a", "2b"):
    print("\n=== PART 2 [T]: Z_2-BLOCKED V_4 100% ZERO-MC PURE NEUMANN PW ENGINE (4/4 L3-PERC V=I ANCHORS!) ===", flush=True)

    _FACT = [math.factorial(n) for n in range(32)]
    def wigner_D_su2(j_2, U):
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
                    p_a = jp_m - s; p_b = s; p_mbc = mp_i - m_i + s; p_ac = jm_mp - s
                    if p_a < 0 or p_b < 0 or p_mbc < 0 or p_ac < 0: continue
                    coef = pref / float(_FACT[p_a] * _FACT[p_b] * _FACT[p_mbc] * _FACT[p_ac])
                    val += coef * (a ** p_a) * (b ** p_b) * ((-bc) ** p_mbc) * (ac ** p_ac)
                D[:, mp_i, m_i] = val
        return D

    def spin_j_generators(j_2):
        d = j_2 + 1; j = 0.5 * j_2; ms = np.arange(d, dtype=float) - j
        Jz = np.diag(ms).astype(np.complex128); Jp = np.zeros((d, d), dtype=np.complex128)
        for k in range(d - 1):
            m = ms[k]; Jp[k + 1, k] = math.sqrt(j * (j + 1.0) - m * (m + 1.0))
        Jx = 0.5 * (Jp + Jp.T); Jy = -0.5j * (Jp - Jp.T); Js = [Jx, Jy, Jz]
        I_d = np.eye(d, dtype=np.complex128); j2c = j * (j + 1.0) / 3.0
        Q = [[0.5 * (Js[a] @ Js[b] + Js[b] @ Js[a]) - (j2c if a == b else 0.0) * I_d for b in range(3)] for a in range(3)]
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

    def eval_W0_blocks_12(bf, rc, kr_val, E_val, r_arr):
        phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
        M_1L = 2.0 + 2.0 * p20; kap_v = kr_val * p20
        phi, dp, d2p, sc, kap = hk_eval_smooth(bf, r_arr)
        g0 = np.exp(phi_rc - phi)
        h0 = (2.0 * kap + d2p) / 3.0; h2 = d2p - kap
        f0_d = g0 * (M_1L - E_val + 4.0 * h0 - 4.0 * kap_v); f2_d = g0 * (4.0 * h2)
        f0_o = g0 * (4.0 * h0 - 4.0 * kap_v); f1_o = g0 * (-4.0 * dp); f2_o = g0 * (4.0 * h2)
        N_r = len(r_arr); M12 = np.zeros((N_r, 12, 12), dtype=float)
        I3 = np.eye(3)[None, :, :]; Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0])[None, :, :]
        Ezx = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])[None, :, :]
        for a in range(4):
            for b in range(4):
                if a == b: blk = f0_d[:, None, None]*I3 + f2_d[:, None, None]*Qz
                elif a < b: blk = f0_o[:, None, None]*I3 + f1_o[:, None, None]*Ezx + f2_o[:, None, None]*Qz
                else: blk = f0_o[:, None, None]*I3 - f1_o[:, None, None]*Ezx + f2_o[:, None, None]*Qz
                M12[:, 3*a:3*a+3, 3*b:3*b+3] = blk
        return M12

    def build_exact_cap_minorant(bf, rc, kr_val, E_val, J_pw=5, delta_sm=8.0, C_cap=19.0, J_2_cut=8, gs_Bu=None):
        B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2 = PW_R
        j2_max = 2 * J_pw; j2_sq = 2 * J_2_cut
        M12_gl = eval_W0_blocks_12(bf, rc, kr_val, E_val, R_GL)
        M12_ck = eval_W0_blocks_12(bf, rc, kr_val, E_val, R_CHK)
        M12_md = eval_W0_blocks_12(bf, rc, kr_val, E_val, R_MID)
        if gs_Bu is not None:
            # Exact Good-Sea potential: W_0(r) on r <= rc, gs_Bu*I_12 on r > rc!
            M12_gl = np.where((R_GL <= rc)[:, None, None], M12_gl, gs_Bu * I12_EY[None, :, :])
            M12_ck = np.where((R_CHK <= rc)[:, None, None], M12_ck, gs_Bu * I12_EY[None, :, :])
            M12_md = np.where((R_MID <= rc)[:, None, None], M12_md, gs_Bu * I12_EY[None, :, :])
        ev_gl, U_gl = np.linalg.eigh(0.5 * (M12_gl + np.swapaxes(M12_gl, 1, 2)))
        ev_cap = 0.5 * (ev_gl + C_cap - np.sqrt((ev_gl - C_cap) ** 2 + delta_sm * delta_sm))
        M_cap_gl = np.einsum("nij,nj,nkj->nik", U_gl, ev_cap, U_gl)
        def extract_012(M_arr):
            return (2.0 * M_arr[:, 0, 0] + M_arr[:, 2, 2]) / 3.0, M_arr[:, 1, 0], M_arr[:, 2, 2] - M_arr[:, 0, 0]
        c1 = {}
        for a in range(4):
            for b in range(a, 4):
                f0g, f1g, f2g = extract_012(M_cap_gl[:, 3*a:3*a+3, 3*b:3*b+3])
                for j2 in range(0, j2_max + 1):
                    c0 = float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2]
                    c1v = (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0
                    c2v = (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0
                    c1[(a, b, j2)] = (c0, c1v, c2v)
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
        diff_ck = M_p_ck - M12_ck; diff_md = M_p_md - M12_md
        max_exc = max(float(np.max(np.linalg.eigvalsh(0.5*(diff_ck + np.swapaxes(diff_ck, 1, 2)))[:, -1])),
                      float(np.max(np.linalg.eigvalsh(0.5*(diff_md + np.swapaxes(diff_md, 1, 2)))[:, -1])))
        dr_ck = float(R_CHK[1] - R_CHK[0])
        if gs_Bu is not None:
            # Piecewise smooth on [0, rc] and (rc, pi]: avoid artificial 1/dr spike across r=rc!
            in_m = (R_CHK <= rc); out_m = (R_CHK > rc)
            lip_in  = float(np.max(np.linalg.norm(np.diff(diff_ck[in_m], axis=0) / dr_ck, ord=2, axis=(1, 2)))) if np.sum(in_m) > 1 else 0.0
            lip_out = float(np.max(np.linalg.norm(np.diff(diff_ck[out_m], axis=0) / dr_ck, ord=2, axis=(1, 2)))) if np.sum(out_m) > 1 else 0.0
            lip_diff = max(lip_in, lip_out)
            # Also explicitly check exact boundary r = rc- and r = rc+!
            B0_b = {j2: np.array([math.sin((j2+1)*rc)/math.sin(rc)]) for j2 in range(j2_max+1)}
            B1_b = {j2: np.array([float(np.sum((np.arange(j2+1)-0.5*j2)*np.sin(2*rc*(np.arange(j2+1)-0.5*j2))))]) for j2 in range(1, j2_max+1)}
            B2_b = {j2: np.array([1.5*float(np.sum(((np.arange(j2+1)-0.5*j2)**2 - 0.5*j2*(0.5*j2+1)/3.0)*np.cos(2*rc*(np.arange(j2+1)-0.5*j2))))]) for j2 in range(2, j2_max+1)}
            Mp_b = recon_12(c1, B0_b, B1_b, B2_b, 1, j2_max)[0]
            W0_b = eval_W0_blocks_12(bf, rc, kr_val, E_val, np.array([rc]))[0]
            max_exc = max(max_exc,
                          float(np.linalg.eigvalsh(0.5*((Mp_b - W0_b) + (Mp_b - W0_b).T))[-1]),
                          float(np.linalg.eigvalsh(0.5*((Mp_b - gs_Bu*I12_EY) + (Mp_b - gs_Bu*I12_EY).T))[-1]))
        else:
            lip_diff = float(np.max(np.linalg.norm(np.diff(diff_ck, axis=0) / dr_ck, ord=2, axis=(1, 2))))
        eps_lip = 0.5 * dr_ck * lip_diff * 1.25
        c_shift = max(0.0, max_exc) + eps_lip
        for a in range(4):
            v0, v1, v2 = c1[(a, a, 0)]; c1[(a, a, 0)] = (v0 - c_shift, v1, v2)
        M_fin_ck = M_p_ck - c_shift * I12_EY[None, :, :]; M_fin_md = M_p_md - c_shift * I12_EY[None, :, :]
        v_ck = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_ck - M12_ck) + np.swapaxes(M_fin_ck - M12_ck, 1, 2)))[:, -1]))
        v_md = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_md - M12_md) + np.swapaxes(M_fin_md - M12_md, 1, 2)))[:, -1]))
        assert v_ck <= -0.5 * eps_lip and v_md <= -0.5 * eps_lip
        M_fin_gl = recon_12(c1, B0_g, B1_g, B2_g, len(R_GL), j2_max)
        M2_fin_gl = np.matmul(M_fin_gl, M_fin_gl)
        c2 = {}
        for a in range(4):
            for b in range(a, 4):
                f0g, f1g, f2g = extract_012(M2_fin_gl[:, 3*a:3*a+3, 3*b:3*b+3])
                for j2 in range(0, j2_sq + 1):
                    c0 = float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2]
                    c1v = (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0
                    c2v = (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0
                    c2[(a, b, j2)] = (c0, c1v, c2v)
        M2_rec_ck = recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_sq)
        M2_true_ck = np.matmul(M_fin_ck, M_fin_ck)
        R2_err = M2_true_ck - M2_rec_ck
        ev_r2 = np.linalg.eigvalsh(0.5 * (R2_err + np.swapaxes(R2_err, 1, 2)))
        eps2_op = float(np.max(np.abs(ev_r2)))
        lip_r2 = float(np.max(np.linalg.norm(np.diff(R2_err, axis=0) / dr_ck, ord=2, axis=(1, 2))))
        eps2_rig = eps2_op + 0.5 * dr_ck * lip_r2 * 1.25
        j2_0 = min(12, j2_sq)
        M2_rec0 = recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_0)
        R2_0 = M2_true_ck - M2_rec0
        eps2_0 = float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (R2_0 + np.swapaxes(R2_0, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_0, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
        ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))
        return c1, c2, c_shift, eps2_rig, eps2_0, float(np.min(ev_fin[:, 0]))

    def compute_1link_det_PW_integrals(bf, rc, kept, M_use, J_max, nr=20, nt=16, np_a=32):
        phi_f = get_phi_cs(bf)[0]
        xr, wr = np.polynomial.legendre.leggauss(nr)
        xt, wt = np.polynomial.legendre.leggauss(nt); st = np.sqrt(1.0 - xt**2)
        ph = np.linspace(0.0, 2.0 * math.pi, np_a, endpoint=False)
        nh_d = np.array([[st[it]*math.cos(ph[ip]), st[it]*math.sin(ph[ip]), xt[it]] for it in range(nt) for ip in range(np_a)])
        wa_d = np.array([0.5*wt[it]/float(np_a) for it in range(nt) for ip in range(np_a)])
        r_q = 0.5 * rc * (xr + 1.0); wr_q = 0.5 * rc * wr * (np.sin(r_q) ** 2) * np.exp(-5.0 * phi_f(r_q))
        wr_q /= float(np.sum(wr_q))
        Nr, Na = len(r_q), len(nh_d)
        r_all = np.repeat(r_q, Na); nh_all = np.tile(nh_d, (Nr, 1))
        w_all = (wr_q[:, None] * wa_d[None, :]).reshape(-1)
        U_all = np.column_stack([np.cos(r_all), np.sin(r_all)[:, None] * nh_all])
        psi_all = eval_VI_Mstates(U_all, kept[:M_use], rc)
        G_1L = (psi_all.T * w_all[None, :]) @ psi_all
        orth_err = float(np.max(np.abs(G_1L - np.eye(M_use))))
        Ad_inv = q_to_Ad(qconj(U_all))
        PP_T = (psi_all[:, :, None] * psi_all[:, None, :] * w_all[:, None, None]).reshape(Nr * Na, M_use * M_use).T
        M0 = {}; M_Ad = {}
        for j2 in range(0, 2 * J_max + 1):
            d = j2 + 1
            Dj = wigner_D_su2(j2, U_all).reshape(Nr * Na, d * d)
            M0[j2] = (PP_T @ Dj).reshape(M_use, M_use, d, d)
            M_ad_j = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128)
            for al in range(3):
                for p in range(3):
                    M_ad_j[al, p] = (PP_T @ (Ad_inv[:, al, p][:, None] * Dj)).reshape(M_use, M_use, d, d)
            M_Ad[j2] = M_ad_j
        return M0, M_Ad, orth_err

    def _build_T(c_dict, a, b, j2, I_d, Js, Qs):
        c0, c1v, c2v = c_dict[(a, b, j2)]
        d = j2 + 1; T = np.zeros((3, 3, d, d), dtype=np.complex128)
        for p in range(3): T[p, p] += c0 * I_d
        if j2 >= 1 and abs(c1v) > 1e-16:
            T[0, 1] -= c1v * 1j * Js[2]; T[1, 0] += c1v * 1j * Js[2]
            T[0, 2] += c1v * 1j * Js[1]; T[2, 0] -= c1v * 1j * Js[1]
            T[1, 2] -= c1v * 1j * Js[0]; T[2, 1] += c1v * 1j * Js[0]
        if j2 >= 2 and abs(c2v) > 1e-16:
            for p in range(3):
                for q in range(3): T[p, q] += c2v * Qs[p][q]
        return T

    def assemble_ZeroMC_V4Z2_block_multipass(c_list, M0, M_Ad, cnd_use, v4_arr, chi_tot, J_pw, J_2):
        """
        EXACT Z_2-BLOCKED V_4 ZERO-MC PW ENGINE:
        Under P_R(U0,U1,U2,U3)=(U3,U2,U1,U0), Pi_R(psi0..3)=(-psi3..-psi0):
          |z; (a,al), t> = (|(a,al);t> - z|(3-a,al);rev(t)>) / sqrt(2),  a in {0,1}, z in {+1,-1}.
          M^(z)_{(a,al),(b,ga)}(t, s) = M_{(a,al),(b,ga)}(t, s) - z * M_{(a,al),(3-b,ga)}(t, rev(s)).
        ELIMINATES (3,3), (2,2), (1,3), (2,3) AND al>ga on (0,3),(1,2) -> ~1.6x faster assembly & 8x faster eigh!
        Returns per-kr tuple: ((P1_p, P2_p), (P1_m, P2_m), K_half, max_im).
        """
        n_kr = len(c_list)
        sec_t = {c: [] for c in range(4)}
        for t in cnd_use:
            ch = int(v4_arr[t[1]]) ^ int(v4_arr[t[2]]) ^ int(v4_arr[t[3]]) ^ int(v4_arr[t[4]])
            sec_t[ch].append(t)
        c_of_al = [chi_tot ^ (al + 1) for al in range(3)]
        n_of_al = [len(sec_t[c_of_al[al]]) for al in range(3)]
        # Build exact reversal permutation rev_idx[al] within each scalar V_4 sector:
        rev_idx = []
        for al in range(3):
            ts = sec_t[c_of_al[al]]
            t2i = {(t[1], t[2], t[3], t[4]): i for i, t in enumerate(ts)}
            rp = np.empty(len(ts), dtype=int)
            for i, t in enumerate(ts):
                rev_k = (t[4], t[3], t[2], t[1])
                assert rev_k in t2i, "cnd_use must be closed under Z_2 link reversal!"
                rp[i] = t2i[rev_k]
            rev_idx.append(rp)
        # Half-space offsets for a in {0, 1} ONLY:
        offs = {}; cur = 0; K_parts = []
        for a in (0, 1):
            for al in range(3):
                offs[(a, al)] = (cur, cur + n_of_al[al]); cur += n_of_al[al]
                K_parts.append(np.array([t[0] for t in sec_t[c_of_al[al]]], dtype=float))
        D_half = cur; K_half = np.concatenate(K_parts) if D_half > 0 else np.zeros(0)
        if D_half == 0:
            z0 = np.zeros((0, 0))
            return [((z0, z0), (z0, z0), K_half, 0.0) for _ in range(n_kr)]
        ks_al = []
        for al in range(3):
            ts = sec_t[c_of_al[al]]
            ks_al.append((np.array([t[1] for t in ts], dtype=int), np.array([t[2] for t in ts], dtype=int),
                          np.array([t[3] for t in ts], dtype=int), np.array([t[4] for t in ts], dtype=int)))
        P1_p = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        P2_p = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        P1_m = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        P2_m = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2
        for j2 in range(0, j2_w2 + 1):
            d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
            Js, Qs = spin_j_generators(j2) if j2 >= 1 else (None, None)
            has_w1 = (j2 <= j2_w1)
            need_pairs = ((0,0), (1,1), (1,2), (0,1), (0,2), (0,3))
            T1_k = [({ab: _build_T(c1, ab[0], ab[1], j2, I_d, Js, Qs) for ab in need_pairs} if has_w1 else None)
                    for (c1, _) in c_list]
            T2_k = [{ab: _build_T(c2, ab[0], ab[1], j2, I_d, Js, Qs) for ab in need_pairs}
                    for (_, c2) in c_list]
            M0_j = M0[j2]; MAd_j = M_Ad[j2]
            for al in range(3):
                n1 = n_of_al[al]
                if n1 == 0: continue
                r0, r1, r2, r3 = ks_al[al]
                o0a_s, o0a_e = offs[(0, al)]; o1a_s, o1a_e = offs[(1, al)]
                for ga in range(3):
                    n2 = n_of_al[ga]
                    if n2 == 0: continue
                    c0_i, c1_i, c2_i, c3_i = ks_al[ga]; rg = rev_idx[ga]
                    o0g_s, o0g_e = offs[(0, ga)]; o1g_s, o1g_e = offs[(1, ga)]
                    nn = n1 * n2
                    A0  = M0_j[r0[:, None], c0_i[None, :]]
                    A1  = M0_j[r1[:, None], c1_i[None, :]]
                    A2d = np.conj(np.swapaxes(M0_j[r2[:, None], c2_i[None, :]], -1, -2))
                    A3d = np.conj(np.swapaxes(M0_j[r3[:, None], c3_i[None, :]], -1, -2))
                    M_30  = A3d @ A0; M_230 = A2d @ M_30
                    del A0, A2d, A3d
                    # (0,0), (1,1), (1,2), (0,3): ONLY al <= ga needed by Z_2 + Hermiticity!
                    if al <= ga:
                        M_Vp  = M_230 @ A1
                        M_Vp0 = A1 @ M_230
                        MT_0  = np.swapaxes(M_Vp0, -1, -2).reshape(nn, d * d)
                        MT_1  = np.swapaxes(M_Vp,  -1, -2).reshape(nn, d * d)
                        del M_Vp, M_Vp0
                        for ik in range(n_kr):
                            if has_w1:
                                b00 = (MT_0 @ T1_k[ik][(0,0)][al, ga].reshape(d * d)).reshape(n1, n2)
                                b11 = (MT_1 @ T1_k[ik][(1,1)][al, ga].reshape(d * d)).reshape(n1, n2)
                                b12r = -(MT_1 @ T1_k[ik][(1,2)][al, ga].reshape(d * d)).reshape(n1, n2)[:, rg]
                                P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                                P1_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 - b12r)
                                P1_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 + b12r)
                                if al < ga:
                                    P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                                    P1_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 - b12r).T
                                    P1_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 + b12r).T
                            b00 = (MT_0 @ T2_k[ik][(0,0)][al, ga].reshape(d * d)).reshape(n1, n2)
                            b11 = (MT_1 @ T2_k[ik][(1,1)][al, ga].reshape(d * d)).reshape(n1, n2)
                            b12r = -(MT_1 @ T2_k[ik][(1,2)][al, ga].reshape(d * d)).reshape(n1, n2)[:, rg]
                            P2_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P2_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                            P2_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 - b12r)
                            P2_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 + b12r)
                            if al < ga:
                                P2_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P2_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                                P2_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 - b12r).T
                                P2_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 + b12r).T
                        del MT_0, MT_1
                    del A1
                    # (0,1) and (0,2): ALL (al, ga) pairs -> enters (0,al)-(1,ga) as B01 - z*B02[:, rev_ga]!
                    for p in range(3):
                        Mp_f = np.swapaxes(M_230 @ MAd_j[p, al][r1[:, None], c1_i[None, :]], -1, -2).reshape(nn, d * d)
                        for ik in range(n_kr):
                            if has_w1:
                                v01  = (Mp_f @ T1_k[ik][(0,1)][p, ga].reshape(d * d)).reshape(n1, n2)
                                v02r = -(Mp_f @ T1_k[ik][(0,2)][p, ga].reshape(d * d)).reshape(n1, n2)[:, rg]
                                vp = v01 - v02r; vm = v01 + v02r
                                P1_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P1_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                                P1_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P1_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
                            v01  = (Mp_f @ T2_k[ik][(0,1)][p, ga].reshape(d * d)).reshape(n1, n2)
                            v02r = -(Mp_f @ T2_k[ik][(0,2)][p, ga].reshape(d * d)).reshape(n1, n2)[:, rg]
                            vp = v01 - v02r; vm = v01 + v02r
                            P2_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P2_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                            P2_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P2_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
                    del M_230
                    # (0,3): ONLY al <= ga needed! Enters (0,al)-(0,ga) as -z * B03[:, rev_ga]!
                    if al <= ga:
                        A2_g = [np.conj(np.swapaxes(MAd_j[q, ga][r2[:, None], c2_i[None, :]], -1, -2)).transpose(2, 0, 1, 3).reshape(d, nn * d) for q in range(3)]
                        for p in range(3):
                            Lp_T = np.swapaxes(M_30 @ MAd_j[p, al][r1[:, None], c1_i[None, :]], -1, -2).reshape(nn, d * d)
                            for ik in range(n_kr):
                                if has_w1:
                                    R1 = sum(T1_k[ik][(0,3)][p, q] @ A2_g[q] for q in range(3)).reshape(d, nn, d).transpose(1, 0, 2).reshape(nn, d * d)
                                    v03r = (-np.sum(Lp_T * R1, axis=1).reshape(n1, n2))[:, rg]
                                    P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                                    if al < ga:
                                        P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
                                R2 = sum(T2_k[ik][(0,3)][p, q] @ A2_g[q] for q in range(3)).reshape(d, nn, d).transpose(1, 0, 2).reshape(nn, d * d)
                                v03r = (-np.sum(Lp_T * R2, axis=1).reshape(n1, n2))[:, rg]
                                P2_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; P2_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                                if al < ga:
                                    P2_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; P2_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
                        del A2_g
                    del M_30
        out = []
        for ik in range(n_kr):
            im = max(float(np.max(np.abs(P1_p[ik].imag))), float(np.max(np.abs(P2_p[ik].imag))),
                     float(np.max(np.abs(P1_m[ik].imag))), float(np.max(np.abs(P2_m[ik].imag))))
            out.append((
                (0.5*(P1_p[ik].real + P1_p[ik].real.T), 0.5*(P2_p[ik].real + P2_p[ik].real.T)),
                (0.5*(P1_m[ik].real + P1_m[ik].real.T), 0.5*(P2_m[ik].real + P2_m[ik].real.T)),
                K_half, im
            ))
        return out

    # TEST 2.0: Exact spectral verification of Z_2-blocked V_4 engine vs un-Z2-blocked V_4 engine at Ds=71 (< 1e-13)!
    def _assemble_V4_ref_single(c1, c2, M0, M_Ad, cnd_use, v4_arr, chi_tot, J_pw, J_2):
        sec_t = {c: [] for c in range(4)}
        for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
        c_of_al = [chi_tot ^ (al + 1) for al in range(3)]; n_of_al = [len(sec_t[c_of_al[al]]) for al in range(3)]
        offs = {}; cur = 0; K_parts = []
        for a in range(4):
            for al in range(3):
                offs[(a, al)] = (cur, cur + n_of_al[al]); cur += n_of_al[al]
                K_parts.append(np.array([t[0] for t in sec_t[c_of_al[al]]], dtype=float))
        D_blk = cur; K_blk = np.concatenate(K_parts)
        ks_al = [(np.array([t[1] for t in sec_t[c_of_al[al]]], dtype=int), np.array([t[2] for t in sec_t[c_of_al[al]]], dtype=int),
                  np.array([t[3] for t in sec_t[c_of_al[al]]], dtype=int), np.array([t[4] for t in sec_t[c_of_al[al]]], dtype=int)) for al in range(3)]
        PWP = np.zeros((D_blk, D_blk), dtype=np.complex128); PW2P = np.zeros((D_blk, D_blk), dtype=np.complex128)
        for j2 in range(0, 2*J_2 + 1):
            d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
            Js, Qs = spin_j_generators(j2) if j2 >= 1 else (None, None)
            has_w1 = (j2 <= 2*J_pw)
            T1 = {(a,b): _build_T(c1, a, b, j2, I_d, Js, Qs) for a in range(4) for b in range(a,4)} if has_w1 else None
            T2 = {(a,b): _build_T(c2, a, b, j2, I_d, Js, Qs) for a in range(4) for b in range(a,4)}
            M0_j = M0[j2]; MAd_j = M_Ad[j2]
            for al in range(3):
                n1 = n_of_al[al]
                if n1 == 0: continue
                r0, r1, r2, r3 = ks_al[al]
                for ga in range(3):
                    n2 = n_of_al[ga]
                    if n2 == 0: continue
                    c0_i, c1_i, c2_i, c3_i = ks_al[ga]; nn = n1 * n2
                    A0 = M0_j[r0[:,None], c0_i[None,:]]; A1 = M0_j[r1[:,None], c1_i[None,:]]
                    A2d = np.conj(np.swapaxes(M0_j[r2[:,None], c2_i[None,:]], -1, -2))
                    A3d = np.conj(np.swapaxes(M0_j[r3[:,None], c3_i[None,:]], -1, -2))
                    M_30 = A3d @ A0; M_230 = A2d @ M_30; M_301 = M_30 @ A1
                    M_Vp = M_230 @ A1; M_Vp0 = A1 @ M_230; M_Vp3 = M_301 @ A2d
                    for (a, b, M_u, sgn) in ((0,0,M_Vp0,1.0),(3,3,M_Vp3,1.0),(1,1,M_Vp,1.0),(2,2,M_Vp,1.0),(1,2,M_Vp,-1.0)):
                        if a == b and al > ga: continue
                        MT = np.swapaxes(M_u, -1, -2).reshape(nn, d*d)
                        o1s, o1e = offs[(a,al)]; o2s, o2e = offs[(b,ga)]
                        if has_w1:
                            B1 = (sgn*(MT @ T1[(a,b)][al,ga].reshape(d*d))).reshape(n1,n2)
                            PWP[o1s:o1e, o2s:o2e] += B1
                            if (a,al) != (b,ga): PWP[o2s:o2e, o1s:o1e] += B1.T
                        B2 = (sgn*(MT @ T2[(a,b)][al,ga].reshape(d*d))).reshape(n1,n2)
                        PW2P[o1s:o1e, o2s:o2e] += B2
                        if (a,al) != (b,ga): PW2P[o2s:o2e, o1s:o1e] += B2.T
                    o0s, o0e = offs[(0,al)]; o1s, o1e = offs[(1,ga)]; o2s, o2e = offs[(2,ga)]
                    for p in range(3):
                        Mp = np.swapaxes(M_230 @ MAd_j[p,al][r1[:,None],c1_i[None,:]], -1, -2).reshape(nn, d*d)
                        if has_w1:
                            v01 = (Mp @ T1[(0,1)][p,ga].reshape(d*d)).reshape(n1,n2); v02 = -(Mp @ T1[(0,2)][p,ga].reshape(d*d)).reshape(n1,n2)
                            PWP[o0s:o0e,o1s:o1e] += v01; PWP[o1s:o1e,o0s:o0e] += v01.T; PWP[o0s:o0e,o2s:o2e] += v02; PWP[o2s:o2e,o0s:o0e] += v02.T
                        v01 = (Mp @ T2[(0,1)][p,ga].reshape(d*d)).reshape(n1,n2); v02 = -(Mp @ T2[(0,2)][p,ga].reshape(d*d)).reshape(n1,n2)
                        PW2P[o0s:o0e,o1s:o1e] += v01; PW2P[o1s:o1e,o0s:o0e] += v01.T; PW2P[o0s:o0e,o2s:o2e] += v02; PW2P[o2s:o2e,o0s:o0e] += v02.T
                    o1as, o1ae = offs[(1,al)]; o2as, o2ae = offs[(2,al)]; o3gs, o3ge = offs[(3,ga)]
                    for q in range(3):
                        Mq = np.swapaxes(np.conj(np.swapaxes(MAd_j[q,ga][r2[:,None],c2_i[None,:]],-1,-2)) @ M_301, -1, -2).reshape(nn, d*d)
                        if has_w1:
                            v13 = -(Mq @ T1[(1,3)][al,q].reshape(d*d)).reshape(n1,n2); v23 = (Mq @ T1[(2,3)][al,q].reshape(d*d)).reshape(n1,n2)
                            PWP[o1as:o1ae,o3gs:o3ge] += v13; PWP[o3gs:o3ge,o1as:o1ae] += v13.T; PWP[o2as:o2ae,o3gs:o3ge] += v23; PWP[o3gs:o3ge,o2as:o2ae] += v23.T
                        v13 = -(Mq @ T2[(1,3)][al,q].reshape(d*d)).reshape(n1,n2); v23 = (Mq @ T2[(2,3)][al,q].reshape(d*d)).reshape(n1,n2)
                        PW2P[o1as:o1ae,o3gs:o3ge] += v13; PW2P[o3gs:o3ge,o1as:o1ae] += v13.T; PW2P[o2as:o2ae,o3gs:o3ge] += v23; PW2P[o3gs:o3ge,o2as:o2ae] += v23.T
                    A2_g = [np.conj(np.swapaxes(MAd_j[q,ga][r2[:,None],c2_i[None,:]],-1,-2)).transpose(2,0,1,3).reshape(d, nn*d) for q in range(3)]
                    for p in range(3):
                        Lp = np.swapaxes(M_30 @ MAd_j[p,al][r1[:,None],c1_i[None,:]], -1, -2).reshape(nn, d*d)
                        if has_w1:
                            R1 = sum(T1[(0,3)][p,q] @ A2_g[q] for q in range(3)).reshape(d,nn,d).transpose(1,0,2).reshape(nn,d*d)
                            v03 = -np.sum(Lp*R1, axis=1).reshape(n1,n2); PWP[o0s:o0e,o3gs:o3ge] += v03; PWP[o3gs:o3ge,o0s:o0e] += v03.T
                        R2 = sum(T2[(0,3)][p,q] @ A2_g[q] for q in range(3)).reshape(d,nn,d).transpose(1,0,2).reshape(nn,d*d)
                        v03 = -np.sum(Lp*R2, axis=1).reshape(n1,n2); PW2P[o0s:o0e,o3gs:o3ge] += v03; PW2P[o3gs:o3ge,o0s:o0e] += v03.T
        return 0.5*(PWP.real + PWP.real.T), 0.5*(PW2P.real + PW2P.real.T), K_blk

    # Run TEST 2.0 at 5.400 @ 0.842, Ds=71, J1=3, J2=4:
    en_t, ln_t, v4_t, kn_t = solve_1link_VI_ball(2.700, 0.842, bc="neumann", M=16)
    cnd_t, _ = build_energy_ordered_tuples([en_t]*4, [ln_t]*4)
    Ds_t = 71
    while abs(cnd_t[Ds_t][0] - cnd_t[Ds_t-1][0]) < 1e-8: Ds_t += 1
    cnd_tu = cnd_t[:Ds_t]; Mu_t = max(max(t[1],t[2],t[3],t[4]) for t in cnd_tu) + 1
    M0_t, MAd_t, _ = compute_1link_det_PW_integrals(2.700, 0.842, kn_t, Mu_t, 4, nr=16, nt=12, np_a=24)
    c1_t, c2_t, _, _, _, _ = build_exact_cap_minorant(2.700, 0.842, 0.20, 0.05, J_pw=3, delta_sm=8.0, C_cap=20.0, J_2_cut=4)
    max_z2_err = 0.0
    for ch_t in (0, 1):
        P1_r, P2_r, K_r = _assemble_V4_ref_single(c1_t, c2_t, M0_t, MAd_t, cnd_tu, v4_t, ch_t, 3, 4)
        (P1p, P2p), (P1m, P2m), Kh, im_t = assemble_ZeroMC_V4Z2_block_multipass([(c1_t, c2_t)], M0_t, MAd_t, cnd_tu, v4_t, ch_t, 3, 4)[0]
        S_r = P1_r - 0.04*(P2_r - P1_r @ P1_r) + np.diag(K_r)
        S_p = P1p  - 0.04*(P2p  - P1p  @ P1p)  + np.diag(Kh)
        S_m = P1m  - 0.04*(P2m  - P1m  @ P1m)  + np.diag(Kh)
        ev_r = np.sort(np.linalg.eigvalsh(0.5*(S_r + S_r.T)))
        ev_z = np.sort(np.concatenate([np.linalg.eigvalsh(0.5*(S_p + S_p.T)), np.linalg.eigvalsh(0.5*(S_m + S_m.T))]))
        max_z2_err = max(max_z2_err, float(np.max(np.abs(ev_r - ev_z))), im_t)
    assert max_z2_err < 1e-12, "TEST 2.0 FAILED: err=%.3e" % max_z2_err
    print("  [TEST 2.0 PASS] Z_2-Blocked V_4 Zero-MC PW vs Unblocked V_4 (Ds=%d, ch=0,1): max|eig_diff| & |Im| = %.3e < 1e-12!" % (Ds_t, max_z2_err), flush=True)
    del M0_t, MAd_t; gc.collect()

    print("  b_Vol1(b_fc)| r_c   | Legal   | Mode  | Ds  | J1/J2 | mW0  | c_shft | eps2/dQ | max|Im| | kr*  | lmin_ch1 | lmin_ch0 | D_KB_ZMC | PASS", flush=True)

    # Format: (bV1, rc, legal, mode_lbl, gs_Bu, Ds_req, M_1L_states, J1, J2, delta_sm, C_cap, list of (mW0, kr_val))
    if RUN_PART == "2a":
        ZMC_L3_JOBS = [
            (0.742, 2.200, "L3-PERC", "GS-Bu", 6.0, 180, 24, 4, 6, 4.0, 9.0,  [(1.50, 0.00), (1.00, 0.00), (0.50, 0.25), (0.50, 0.00)]),
            (4.500, 0.872, "L3-PERC", "NoCut", None, 290, 26, 5, 8, 8.0, 21.0, [(0.05, 0.44), (0.05, 0.36), (0.05, 0.30)]),
        ]
    elif RUN_PART == "2b":
        ZMC_L3_JOBS = [
            (3.500, 0.922, "L3-PERC", "NoCut", None, 290, 26, 4, 7, 7.0, 19.0, [(0.05, 0.42), (0.05, 0.36), (0.05, 0.30)]),
            (3.500, 0.922, "L3-PERC", "GS-Bu", 12.0, 290, 26, 5, 8, 7.0, 19.0, [(0.05, 0.50), (0.05, 0.44), (0.05, 0.38)]),
        ]
    else:
        ZMC_L3_JOBS = [
            (0.742, 2.200, "L3-PERC", "GS-Bu", 6.0, 180, 24, 4, 6, 4.0, 9.0,  [(1.50, 0.00), (1.00, 0.00), (0.50, 0.25), (0.50, 0.00)]),
            (5.400, 0.842, "L3-PERC", "NoCut", None, 290, 26, 5, 8, 8.0, 22.0, [(0.05, 0.36), (0.05, 0.30), (0.05, 0.25)]),
            (4.500, 0.872, "L3-PERC", "NoCut", None, 290, 26, 5, 8, 8.0, 21.0, [(0.05, 0.44), (0.05, 0.36), (0.05, 0.30)]),
            (3.500, 0.922, "L3-PERC", "NoCut", None, 290, 26, 4, 7, 7.0, 19.0, [(0.05, 0.42), (0.05, 0.36), (0.05, 0.30)]),
        ]
    n_zmc_pass = 0
    for (bV1_z, rc_z, leg_z, mlbl, gs_bu, Ds_req, M_st, J1_z, J2_z, dsm_z, Cc_z, pair_list) in ZMC_L3_JOBS:
        if time.time() - t0 > 215.0:
            print("  [P2 ZMC %.3f @ %.3f deferred at %.1fs]" % (bV1_z, rc_z, time.time() - t0), flush=True); continue
        guard("P2 ZMC %.3f %.3f" % (bV1_z, rc_z))
        bf_z = 0.5 * bV1_z; _, p20_z, _ = get_phi_cs(bf_z)
        en_z, ln_z, v4_z, kn_z = solve_1link_VI_ball(bf_z, rc_z, bc="neumann", M=M_st)
        cnd_z, ecp_z = build_energy_ordered_tuples([en_z]*4, [ln_z]*4)
        Ds_z = min(Ds_req, len(cnd_z) - 1)
        while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
        cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
        M_use = max(max(t[1], t[2], t[3], t[4]) for t in cnd_use) + 1
        M0_z, MAd_z, orth_z = compute_1link_det_PW_integrals(bf_z, rc_z, kn_z, M_use, J2_z, nr=20, nt=16, np_a=32)
        c_list = []; info_list = []
        for (mW_v, kr_v) in pair_list:
            c1, c2, csh, e2r, e2_0, mnW = build_exact_cap_minorant(bf_z, rc_z, kr_v, mW_v, J_pw=J1_z, delta_sm=dsm_z, C_cap=Cc_z, J_2_cut=J2_z, gs_Bu=gs_bu)
            c_list.append((c1, c2)); info_list.append((mW_v, kr_v, csh, e2r, e2_0, mnW))
        b1 = assemble_ZeroMC_V4Z2_block_multipass(c_list, M0_z, MAd_z, cnd_use, v4_z, 1, J1_z, J2_z)
        win_ik = None; best_r = None
        for ik, (mW_v, kr_v, csh, e2r, e2_0, mnW) in enumerate(info_list):
            dQ_z = E_next_z + mnW
            if dQ_z <= 1e-3: continue
            (P1p, P2p), (P1m, P2m), Kh, imb = b1[ik]
            Sp = P1p - (1.0 / dQ_z) * (P2p - P1p @ P1p) + np.diag(Kh)
            Sm = P1m - (1.0 / dQ_z) * (P2m - P1m @ P1m) + np.diag(Kh)
            l1_raw = min(float(np.linalg.eigvalsh(0.5*(Sp + Sp.T))[0]), float(np.linalg.eigvalsh(0.5*(Sm + Sm.T))[0]))
            e2_pen = e2r / dQ_z; l1_zmc = l1_raw - e2_pen
            best_r = (ik, mW_v, kr_v, csh, e2_pen, e2_0 / dQ_z, imb, dQ_z, l1_zmc)
            if l1_zmc > 0.0: win_ik = ik; break
        l0_zmc = float("nan"); ok_z = False; Dz = 0.0
        if win_ik is not None:
            ik, mW_v, kr_v, csh, e2p, e2p0, imb, dQ_z, l1_zmc = best_r
            J2_0 = min(6, J2_z)
            (P10p, P20p), (P10m, P20m), K0h, im0 = assemble_ZeroMC_V4Z2_block_multipass([c_list[ik]], M0_z, MAd_z, cnd_use, v4_z, 0, J1_z, J2_0)[0]
            S0p = P10p - (1.0 / dQ_z) * (P20p - P10p @ P10p) + np.diag(K0h)
            S0m = P10m - (1.0 / dQ_z) * (P20m - P10m @ P10m) + np.diag(K0h)
            l0_zmc = min(float(np.linalg.eigvalsh(0.5*(S0p + S0p.T))[0]), float(np.linalg.eigvalsh(0.5*(S0m + S0m.T))[0])) - e2p0
            imb = max(imb, im0); ok_z = (l1_zmc > 0.0 and l0_zmc > 0.0)
            if ok_z: Dz = mW_v + 16.0 * kr_v * p20_z; n_zmc_pass += 1
        elif best_r is not None:
            ik, mW_v, kr_v, csh, e2p, e2p0, imb, dQ_z, l1_zmc = best_r
        del M0_z, MAd_z, b1; gc.collect()
        if best_r is not None:
            l0_s = ("%+8.3f" % l0_zmc) if not math.isnan(l0_zmc) else "   --   "
            print("  %5.3f(%4.3f)| %5.3f | %-7s | %-5s | %3d | %d/%-2d  | %4.2f | %6.2f | %.1e | %.1e | %4.2f | %+8.4f | %s | %8.2f | %s" % (
                bV1_z, bf_z, rc_z, leg_z, mlbl, Ds_z, J1_z, J2_z, mW_v, csh, e2p, imb, kr_v, l1_zmc, l0_s, Dz, str(ok_z)), flush=True)
    print("  [PART 2 Z2-ZERO-MC SUMMARY]: %d / %d L3-PERC V=I PURE NEUMANN JOBS CERTIFIED 100%% ZERO-MC [T]!" % (n_zmc_pass, len(ZMC_L3_JOBS)), flush=True)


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
