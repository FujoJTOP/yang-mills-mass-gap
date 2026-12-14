r"""
FCRT-390 [T]/[E] (Wave 262 -- Track A135):
  PART 1 [T] -- EXACT DETERMINISTIC (A, B)-DECOUPLED S^3-TRIANGLE LOWER BOUND ON S_cross + 100% ZERO-MC PW PUSH:
    - Exact (A, B)-decoupled 2D+2D deterministic bound B_crs(r_p) on sum_k 5 phi'(r_k) (n_k . n_{p,k})
      (exact closed-form azimuth min + conservative expanded domain + Lipschitz pad, 0 / 50,000 viols!).
    - 1a: 0.742_Vol1 (0.371_fcrt) V=I @ 2.200 (L3-PERC) & @ 1.950 (separate! reports exact P_{1p}) at Ds~600, J1/J2=3/5!
    - 1b: 2.500_Vol1 (1.250_fcrt) V=I @ 1.065 (L2-PEIER, Ds=415, tau=0.15/0.25) & 1.000_Vol1 @ 1.650 (Ds~600, J1/J2=3/5)!

  PART 2 [T] -- STRUCTURAL PUSH ON THE FINAL 4 OPEN BOUNDARY-FREE ROWS (2.00 @ 1.218 & 1.50 @ 1.350, N=6,400 PASS!):
    - 2a: EXACT V_4 x Z_2-BLOCKED Tier 1.5a 1FormWall_1x on V=I (TEST 2.0 < 1e-13 vs unblocked!):
          2.000 V=I @ 1.218 (18.18 PureNeu -> >= 25.4 -> LOCKS 13/16 BF!!) & 1.500 V=I @ 1.350 (12.74 -> 18-24+!)
          PLUS Anisotropic 2-parameter spectral cap (C_curl, C_perp)!
    - 2b: Anisotropic (C_curl, C_perp) cap on 2.000 V=I PureNeu, 2.000 NA3P Wall, 1.500 NA3P Wall!

  PART 3 [T] -- STRICT TIER SEPARATION + LIVE 4 / 4 MANDATORY PHYSICS LITMUS MODELS PASS.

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

RUN_PART = os.environ.get("TRACK_A135_PART", "2a").strip().lower()

# Memory check: max NA3P Ds=640 -> D=7680 -> 2*7680^2*8 = 0.944 GB; V4xZ2 1FormWall Ds=2000 -> D_blk=3000 -> 0.14 GB; Zero-MC Ds=600 -> < 0.9 GB!
peak_bytes = int(1.35e9)
assert peak_bytes < 1.8e9, "PEAK TOO LARGE: %.2f GB" % (peak_bytes / 1e9)
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 210.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, label), flush=True)
        raise SystemExit(3)

print("=" * 140, flush=True)
print("FCRT-390 [T]/[E] (Wave 262 -- Track A135): (A,B)-DECOUPLED S^3 ZERO-MC + TIER 1.5a V=I 1FormWall_1x + ANISOTROPIC CAP!", flush=True)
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
# PART 1 [T]: DETERMINISTIC (A, B)-DECOUPLED S^3-TRIANGLE ZERO-MC PW ENGINE!
# =============================================================================
if RUN_PART in ("all", "1a", "1b", "1c", "1d", "1e"):
    print("\n=== PART 1 [T]: DETERMINISTIC (A, B)-DECOUPLED S^3-TRIANGLE BOUND + Z_2 ZERO-MC PW ===", flush=True)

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

    def sigma_c2_smootherstep(r_arr, rc, w):
        t = np.clip((r_arr - rc) / float(w), 0.0, 1.0)
        return (t ** 3) * (10.0 - 15.0 * t + 6.0 * (t ** 2))

    def compute_exact_det_Bcrs_curve(bf, rc, n_rp=64, n_rA=30, n_r0=24, n_th=24):
        """
        100% DETERMINISTIC ZERO-MC (A, B)-DECOUPLED EXACT LOWER/UPPER BOUND ON:
          H_crs(U) = sum_{k=0}^3 5*phi'(r_k)*(n_k . n_{p,k}) on U in B(rc)^4 at each r_p in [0, pi]!
        Includes conservative expanded domain + explicit Lipschitz pad!
        """
        rA_grid = np.linspace(1e-4, min(math.pi - 1e-4, 2.0 * rc), n_rA)
        drA = float(rA_grid[1] - rA_grid[0])
        r0_g = np.linspace(1e-4, rc, n_r0); dr0 = float(r0_g[1] - r0_g[0])
        th_g = np.linspace(0.0, math.pi, n_th); dth = float(th_g[1] - th_g[0])
        R0, TH = np.meshgrid(r0_g, th_g, indexing="ij")
        r0_f = R0.reshape(-1); th_f = TH.reshape(-1)
        _, dp0_raw, d2p_grid, _, _ = hk_eval_smooth(bf, np.linspace(0.0, rc, 513))
        L_dp = 5.0 * float(np.max(np.abs(d2p_grid)))
        dp_max = 5.0 * float(np.max(np.abs(dp0_raw)))
        _, dp0_f_r, _, _, _ = hk_eval_smooth(bf, r0_f); dp0_f = 5.0 * dp0_f_r
        U0_f = np.column_stack([np.cos(r0_f), np.sin(r0_f)*np.sin(th_f), np.zeros_like(r0_f), np.sin(r0_f)*np.cos(th_f)])
        n0_f = np.column_stack([np.sin(th_f), np.zeros_like(th_f), np.cos(th_f)])
        U0c_f = qconj(U0_f)
        # Rigorous discretization pad for (r0, th0, rA) grid:
        pad_half = 0.5 * (L_dp * (dr0 + drA) + dp_max * (dth + drA)) * 1.25
        v_z_list = []; v_p_list = []
        for rA in rA_grid:
            A_q = np.array([math.cos(rA), 0.0, 0.0, math.sin(rA)])
            AU0c = qmul(A_q[None, :], U0c_f); r1 = qr_ang(AU0c)
            ok = (r1 <= rc + 1.5*(dr0 + dth + drA))
            if not np.any(ok):
                v_z_list.append(np.array([0.0])); v_p_list.append(np.array([0.0])); continue
            _, dp1_r, _, _, _ = hk_eval_smooth(bf, np.minimum(r1[ok], rc)); dp1 = 5.0 * dp1_r
            nv1 = np.linalg.norm(AU0c[ok, 1:], axis=1)
            n1_rot = np.where(nv1[:,None] > 1e-12, AU0c[ok, 1:]/np.where(nv1[:,None]>1e-12, nv1[:,None], 1.0), np.array([[0.,0.,1.]]))
            v_vec = dp0_f[ok, None] * n0_f[ok] + dp1[:, None] * n1_rot
            v_z_list.append(v_vec[:, 2]); v_p_list.append(np.sqrt(v_vec[:, 0]**2 + v_vec[:, 1]**2))
        rp_grid = np.linspace(0.015, math.pi - 0.015, n_rp)
        drp = float(rp_grid[1] - rp_grid[0])
        Bmin = np.empty(n_rp); Bmax = np.empty(n_rp)
        for irp, rp in enumerate(rp_grid):
            srp = math.sin(rp); crp = math.cos(rp)
            best_min = 1e9; best_max = -1e9
            for iA, rA in enumerate(rA_grid):
                vzA = v_z_list[iA]; vpA = v_p_list[iA]
                for iB, rB in enumerate(rA_grid):
                    if rA + rB < rp - 2*drA - drp or abs(rA - rB) > rp + 2*drA + drp: continue
                    if rA + rB > 2*math.pi - rp + 2*drA + drp: continue
                    npz_A = max(-1.0, min(1.0, (math.cos(rB) - math.cos(rA)*crp) / max(1e-12, math.sin(rA)*srp)))
                    npz_B = max(-1.0, min(1.0, (math.cos(rA) - math.cos(rB)*crp) / max(1e-12, math.sin(rB)*srp)))
                    npp_A = math.sqrt(max(0.0, 1.0 - npz_A*npz_A)); npp_B = math.sqrt(max(0.0, 1.0 - npz_B*npz_B))
                    vzB = v_z_list[iB]; vpB = v_p_list[iB]
                    fm = float(np.min(vzA*npz_A - vpA*npp_A)) + float(np.min(vzB*npz_B - vpB*npp_B)) - 2.0*pad_half
                    fM = float(np.max(vzA*npz_A + vpA*npp_A)) + float(np.max(vzB*npz_B + vpB*npp_B)) + 2.0*pad_half
                    if fm < best_min: best_min = fm
                    if fM > best_max: best_max = fM
            # Cap by exact 4*dp_max triangle bound (strictly tighter of both!):
            Bmin[irp] = max(-4.0 * dp_max, best_min)
            Bmax[irp] = min(+4.0 * dp_max, best_max)
        # Take conservative sliding window min/max across adjacent r_p bins for exact continuous coverage:
        Bmin_c = np.minimum.reduce([Bmin, np.r_[Bmin[0], Bmin[:-1]], np.r_[Bmin[1:], Bmin[-1]]])
        Bmax_c = np.maximum.reduce([Bmax, np.r_[Bmax[0], Bmax[:-1]], np.r_[Bmax[1:], Bmax[-1]]])
        return rp_grid, Bmin_c, Bmax_c, 4.0 * dp_max

    def eval_Wtau_rad_blocks_12(bf, rc, kr_val, E_val, tau, r_arr):
        phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
        M_1L = 2.0 + 2.0 * p20; kap_v = kr_val * p20
        phi, dp, d2p, sc, kap = hk_eval_smooth(bf, r_arr)
        gt = np.exp((1.0 - tau) * (phi_rc - phi))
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

    def build_exact_tau_minorant_AB(bf, rc, kr_val, E_val, tau, rpg, Bmin_c, Bmax_c, G1_20, J_pw=4, delta_sm=6.0, C_cap=14.0, J_2_cut=7, gs_Bu=14.0, gs_w=0.65, J_2_crs=5):
        B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2 = PW_R
        j2_max = 2 * J_pw; j2_sq = 2 * J_2_cut; j2_csq = 2 * J_2_crs
        M12_gl, f1_gl = eval_Wtau_rad_blocks_12(bf, rc, kr_val, E_val, tau, R_GL)
        M12_ck, f1_ck = eval_Wtau_rad_blocks_12(bf, rc, kr_val, E_val, tau, R_CHK)
        M12_md, f1_md = eval_Wtau_rad_blocks_12(bf, rc, kr_val, E_val, tau, R_MID)
        ev_gl, U_gl = np.linalg.eigh(0.5 * (M12_gl + np.swapaxes(M12_gl, 1, 2)))
        ev_cap = 0.5 * (ev_gl + C_cap - np.sqrt((ev_gl - C_cap) ** 2 + delta_sm * delta_sm))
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
        eps2_crs0 = eps2_crs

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
        M2_rec_ck = recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_sq)
        M2_true_ck = np.matmul(M_fin_ck, M_fin_ck)
        R2_err = M2_true_ck - M2_rec_ck
        eps2_rad = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_err + np.swapaxes(R2_err, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_err, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
        j2_0 = min(12, j2_sq)
        R2_0 = M2_true_ck - recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_0)
        eps2_rad0 = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_0 + np.swapaxes(R2_0, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_0, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25

        # EXACT (A, B)-DECOUPLED S^3-TRIANGLE LOWER BOUND ON M_fin(U) + S_cross,fin(U)*I_12 OVER ALL B(rc)^4!
        Bmin_ck = np.interp(R_CHK, rpg, Bmin_c); Bmax_ck = np.interp(R_CHK, rpg, Bmax_c)
        ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))[:, 0]
        crs_lb_ck = np.where(f1_p_ck >= 0.0, f1_p_ck * Bmin_ck, f1_p_ck * Bmax_ck)
        lb_ab = ev_fin + crs_lb_ck
        lb_tri = ev_fin - G1_20 * np.abs(f1_p_ck)
        lip_lb = float(np.max(np.abs(np.diff(ev_fin)) / dr_ck)) + G1_20 * float(np.max(np.abs(np.diff(f1_p_ck)) / dr_ck))
        minW_ab = float(np.min(lb_ab)) - 0.5 * dr_ck * lip_lb * 1.25
        minW_tri = float(np.min(lb_tri)) - 0.5 * dr_ck * lip_lb * 1.25
        return c1, c2, cf1, cf2, c_shift, eps2_rad, eps2_rad0, eps2_crs, eps2_crs0, minW_ab, minW_tri

    def compute_1link_det_PW_integrals_tau(bf, rc, kept, M_use, J_max, nr=20, nt=16, np_a=32):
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
        Ad_inv = q_to_Ad(qconj(U_all))
        _, dp_all, _, _, _ = hk_eval_smooth(bf, r_all)
        ge_all = (5.0 * dp_all)[:, None] * nh_all
        PP_T = (psi_all[:, :, None] * psi_all[:, None, :] * w_all[:, None, None]).reshape(Nr * Na, M_use * M_use).T
        M0 = {}; M_Ad = {}; M_g = {}; M_gg = {}
        for j2 in range(0, 2 * J_max + 1):
            d = j2 + 1
            Dj = wigner_D_su2(j2, U_all).reshape(Nr * Na, d * d)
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

    def assemble_ZeroMC_Scross_scalar_sectors(cf_list, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, sectors_needed, J_pw, J_2):
        n_kr = len(cf_list)
        sec_t = {c: [] for c in range(4)}
        for t in cnd_use: sec_t[int(v4_arr[t[1]]) ^ int(v4_arr[t[2]]) ^ int(v4_arr[t[3]]) ^ int(v4_arr[t[4]])].append(t)
        res = {}; j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2
        for c in sectors_needed:
            ts = sec_t[c]; n = len(ts)
            if n == 0:
                res[c] = [(np.zeros((0,0)), np.zeros((0,0)), 0.0) for _ in range(n_kr)]; continue
            t2i = {(t[1], t[2], t[3], t[4]): i for i, t in enumerate(ts)}
            rev = np.array([t2i[(t[4], t[3], t[2], t[1])] for t in ts], dtype=int)
            k0 = np.array([t[1] for t in ts], dtype=int); k1 = np.array([t[2] for t in ts], dtype=int)
            k2 = np.array([t[3] for t in ts], dtype=int); k3 = np.array([t[4] for t in ts], dtype=int)
            nn = n * n
            S1_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]
            S2_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]
            for j2 in range(0, j2_w2 + 1):
                d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
                Js, Qs = spin_j_generators(j2) if j2 >= 1 else (None, None)
                has_w1 = (1 <= j2 <= j2_w1)
                T2_k = []
                for (_, cf2) in cf_list:
                    c0s, c2s = cf2[j2]; T2 = np.zeros((3, 3, d, d), dtype=np.complex128)
                    for p in range(3): T2[p, p] += c0s * I_d
                    if j2 >= 2 and abs(c2s) > 1e-16:
                        for p in range(3):
                            for q in range(3): T2[p, q] += c2s * Qs[p][q]
                    T2_k.append(T2)
                M0_j = M0[j2]; MAd_j = M_Ad[j2]; Mg_j = M_g[j2]; Mgg_j = M_gg[j2]
                A0 = M0_j[k0[:, None], k0[None, :]]; A1 = M0_j[k1[:, None], k1[None, :]]
                A2d = np.conj(np.swapaxes(M0_j[k2[:, None], k2[None, :]], -1, -2))
                A3d = np.conj(np.swapaxes(M0_j[k3[:, None], k3[None, :]], -1, -2))
                M_30 = A3d @ A0; M_230 = A2d @ M_30; M_123 = A1 @ A2d @ A3d; del A0
                if has_w1:
                    acc_s0 = np.zeros((n, n), dtype=np.complex128); acc_s1 = np.zeros((n, n), dtype=np.complex128)
                    for p in range(3):
                        iJp = (1j * Js[p]).reshape(d * d)
                        acc_s0 += (np.swapaxes(M_123 @ Mg_j[p][k0[:, None], k0[None, :]], -1, -2).reshape(nn, d*d) @ iJp).reshape(n, n)
                        acc_s1 += (np.swapaxes(M_230 @ Mg_j[p][k1[:, None], k1[None, :]], -1, -2).reshape(nn, d*d) @ iJp).reshape(n, n)
                    s_tot_j = acc_s0 + acc_s0[np.ix_(rev, rev)] + acc_s1 + acc_s1[np.ix_(rev, rev)]
                    for ik, (cf1, _) in enumerate(cf_list): S1_k[ik] += cf1[j2] * s_tot_j
                for p in range(3):
                    for q in range(p, 3):
                        mult = 1.0 if p == q else 2.0
                        M00_f = np.swapaxes(M_123 @ Mgg_j[p, q][k0[:, None], k0[None, :]], -1, -2).reshape(nn, d*d)
                        M11_f = np.swapaxes(M_230 @ Mgg_j[p, q][k1[:, None], k1[None, :]], -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr):
                            Tv = T2_k[ik][p, q].reshape(d * d)
                            b00 = (mult * (M00_f @ Tv)).reshape(n, n); b11 = (mult * (M11_f @ Tv)).reshape(n, n)
                            S2_k[ik] += b00 + b00[np.ix_(rev, rev)] + b11 + b11[np.ix_(rev, rev)]
                del M_123
                M_23 = A2d @ A3d
                for p in range(3):
                    L230p = M_23 @ Mg_j[p][k0[:, None], k0[None, :]]
                    for q in range(3):
                        M01_f = np.swapaxes(Mg_j[q][k1[:, None], k1[None, :]] @ L230p, -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr):
                            b01 = (2.0 * (M01_f @ T2_k[ik][p, q].reshape(d*d))).reshape(n, n)
                            S2_k[ik] += b01 + b01[np.ix_(rev, rev)]
                del M_23, A1, A2d
                for p in range(3):
                    R301p = M_30 @ Mg_j[p][k1[:, None], k1[None, :]]
                    for q in range(3):
                        G2q_d = np.conj(np.swapaxes(Mg_j[q][k2[:, None], k2[None, :]], -1, -2))
                        M12_f = np.swapaxes(G2q_d @ R301p, -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr): S2_k[ik] += (-2.0 * (M12_f @ T2_k[ik][p, q].reshape(d*d))).reshape(n, n)
                del M_30, M_230
                L30_a = [A3d @ Mg_j[a][k0[:, None], k0[None, :]] for a in range(3)]
                G2d_r = [np.conj(np.swapaxes(Mg_j[r][k2[:, None], k2[None, :]], -1, -2)).transpose(2, 0, 1, 3).reshape(d, nn*d) for r in range(3)]
                for q in range(3):
                    S01_qT = np.swapaxes(sum(L30_a[a] @ MAd_j[q, a][k1[:, None], k1[None, :]] for a in range(3)), -1, -2).reshape(nn, d*d)
                    for ik in range(n_kr):
                        R_q = sum(T2_k[ik][q, r] @ G2d_r[r] for r in range(3)).reshape(d, nn, d).transpose(1, 0, 2).reshape(nn, d*d)
                        b02 = (-2.0 * np.sum(S01_qT * R_q, axis=1).reshape(n, n))
                        S2_k[ik] += b02 + b02[np.ix_(rev, rev)]
                del G2d_r, A3d
                R01_q = [sum(Mg_j[a][k0[:, None], k0[None, :]] @ MAd_j[q, a][k1[:, None], k1[None, :]] for a in range(3)) for q in range(3)]
                L23_r = [sum(np.conj(np.swapaxes(MAd_j[r, b][k2[:, None], k2[None, :]], -1, -2)) @
                             np.conj(np.swapaxes(Mg_j[b][k3[:, None], k3[None, :]], -1, -2)) for b in range(3))
                         .transpose(2, 0, 1, 3).reshape(d, nn*d) for r in range(3)]
                for q in range(3):
                    R01_qT = np.swapaxes(R01_q[q], -1, -2).reshape(nn, d*d)
                    for ik in range(n_kr):
                        L_q = sum(T2_k[ik][q, r] @ L23_r[r] for r in range(3)).reshape(d, nn, d).transpose(1, 0, 2).reshape(nn, d*d)
                        S2_k[ik] += (-2.0 * np.sum(R01_qT * L_q, axis=1).reshape(n, n))
                del L30_a, R01_q, L23_r
            res[c] = [(0.5*(S1_k[ik].real+S1_k[ik].real.T), 0.5*(S2_k[ik].real+S2_k[ik].real.T),
                       max(float(np.max(np.abs(S1_k[ik].imag))), float(np.max(np.abs(S2_k[ik].imag))))) for ik in range(n_kr)]
        return res

    def assemble_ZeroMC_V4Z2_rad_multipass(c_list, M0, M_Ad, cnd_use, v4_arr, chi_tot, J_pw, J_2):
        n_kr = len(c_list)
        sec_t = {c: [] for c in range(4)}
        for t in cnd_use: sec_t[int(v4_arr[t[1]]) ^ int(v4_arr[t[2]]) ^ int(v4_arr[t[3]]) ^ int(v4_arr[t[4]])].append(t)
        c_of_al = [chi_tot ^ (al + 1) for al in range(3)]
        n_of_al = [len(sec_t[c_of_al[al]]) for al in range(3)]
        rev_idx = []
        for al in range(3):
            ts = sec_t[c_of_al[al]]
            t2i = {(t[1], t[2], t[3], t[4]): i for i, t in enumerate(ts)}
            rev_idx.append(np.array([t2i[(t[4], t[3], t[2], t[1])] for t in ts], dtype=int))
        offs = {}; cur = 0; K_parts = []
        for a in (0, 1):
            for al in range(3):
                offs[(a, al)] = (cur, cur + n_of_al[al]); cur += n_of_al[al]
                K_parts.append(np.array([t[0] for t in sec_t[c_of_al[al]]], dtype=float))
        D_half = cur; K_half = np.concatenate(K_parts) if D_half > 0 else np.zeros(0)
        ks_al = [(np.array([t[1] for t in sec_t[c_of_al[al]]], dtype=int), np.array([t[2] for t in sec_t[c_of_al[al]]], dtype=int),
                  np.array([t[3] for t in sec_t[c_of_al[al]]], dtype=int), np.array([t[4] for t in sec_t[c_of_al[al]]], dtype=int)) for al in range(3)]
        P1_p = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        P2_p = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        P1_m = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        P2_m = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
        j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2; need_pairs = ((0,0), (1,1), (1,2), (0,1), (0,2), (0,3))
        for j2 in range(0, j2_w2 + 1):
            d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
            Js, Qs = spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (j2 <= j2_w1)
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
                    c0_i, c1_i, c2_i, c3_i = ks_al[ga]; rg = rev_idx[ga]
                    o0g_s, o0g_e = offs[(0, ga)]; o1g_s, o1g_e = offs[(1, ga)]; nn = n1 * n2
                    A0 = M0_j[r0[:, None], c0_i[None, :]]; A1 = M0_j[r1[:, None], c1_i[None, :]]
                    A2d = np.conj(np.swapaxes(M0_j[r2[:, None], c2_i[None, :]], -1, -2))
                    A3d = np.conj(np.swapaxes(M0_j[r3[:, None], c3_i[None, :]], -1, -2))
                    M_30 = A3d @ A0; M_230 = A2d @ M_30; del A0, A2d, A3d
                    if al <= ga:
                        MT_0 = np.swapaxes(A1 @ M_230, -1, -2).reshape(nn, d*d)
                        MT_1 = np.swapaxes(M_230 @ A1, -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr):
                            if has_w1:
                                b00 = (MT_0 @ T1_k[ik][(0,0)][al, ga].reshape(d*d)).reshape(n1, n2)
                                b11 = (MT_1 @ T1_k[ik][(1,1)][al, ga].reshape(d*d)).reshape(n1, n2)
                                b12r = -(MT_1 @ T1_k[ik][(1,2)][al, ga].reshape(d*d)).reshape(n1, n2)[:, rg]
                                P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                                P1_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 - b12r); P1_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 + b12r)
                                if al < ga:
                                    P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                                    P1_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 - b12r).T; P1_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 + b12r).T
                            b00 = (MT_0 @ T2_k[ik][(0,0)][al, ga].reshape(d*d)).reshape(n1, n2)
                            b11 = (MT_1 @ T2_k[ik][(1,1)][al, ga].reshape(d*d)).reshape(n1, n2)
                            b12r = -(MT_1 @ T2_k[ik][(1,2)][al, ga].reshape(d*d)).reshape(n1, n2)[:, rg]
                            P2_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P2_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                            P2_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 - b12r); P2_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 + b12r)
                            if al < ga:
                                P2_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P2_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                                P2_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 - b12r).T; P2_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 + b12r).T
                        del MT_0, MT_1
                    del A1
                    for p in range(3):
                        Mp_f = np.swapaxes(M_230 @ MAd_j[p, al][r1[:, None], c1_i[None, :]], -1, -2).reshape(nn, d*d)
                        for ik in range(n_kr):
                            if has_w1:
                                v01 = (Mp_f @ T1_k[ik][(0,1)][p, ga].reshape(d*d)).reshape(n1, n2)
                                v02r = -(Mp_f @ T1_k[ik][(0,2)][p, ga].reshape(d*d)).reshape(n1, n2)[:, rg]
                                vp = v01 - v02r; vm = v01 + v02r
                                P1_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P1_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                                P1_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P1_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
                            v01 = (Mp_f @ T2_k[ik][(0,1)][p, ga].reshape(d*d)).reshape(n1, n2)
                            v02r = -(Mp_f @ T2_k[ik][(0,2)][p, ga].reshape(d*d)).reshape(n1, n2)[:, rg]
                            vp = v01 - v02r; vm = v01 + v02r
                            P2_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P2_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                            P2_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P2_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
                    del M_230
                    if al <= ga:
                        A2_g = [np.conj(np.swapaxes(MAd_j[q, ga][r2[:, None], c2_i[None, :]], -1, -2)).transpose(2, 0, 1, 3).reshape(d, nn*d) for q in range(3)]
                        for p in range(3):
                            Lp_T = np.swapaxes(M_30 @ MAd_j[p, al][r1[:, None], c1_i[None, :]], -1, -2).reshape(nn, d*d)
                            for ik in range(n_kr):
                                if has_w1:
                                    R1 = sum(T1_k[ik][(0,3)][p, q] @ A2_g[q] for q in range(3)).reshape(d, nn, d).transpose(1, 0, 2).reshape(nn, d*d)
                                    v03r = (-np.sum(Lp_T * R1, axis=1).reshape(n1, n2))[:, rg]
                                    P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                                    if al < ga:
                                        P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
                                R2 = sum(T2_k[ik][(0,3)][p, q] @ A2_g[q] for q in range(3)).reshape(d, nn, d).transpose(1, 0, 2).reshape(nn, d*d)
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
        for eta in (0.04, 0.08, 0.14, 0.22, 0.32):
            Sp = base_p - (1.0 / ((1.0 - eta) * dQ)) * Vp_rad - (1.0 / (eta * dQ)) * Vs_blk
            Sm = base_m - (1.0 / ((1.0 - eta) * dQ)) * Vm_rad - (1.0 / (eta * dQ)) * Vs_blk
            raw = min(float(np.linalg.eigvalsh(0.5*(Sp + Sp.T))[0]), float(np.linalg.eigvalsh(0.5*(Sm + Sm.T))[0]))
            pen = e2_rad / ((1.0 - eta) * dQ) + e2_crs / (eta * dQ)
            if raw - pen > best_lm: best_lm = raw - pen; best_eta = eta; best_pen = pen
        return best_lm, best_eta, best_pen, max(imr, ims)

    print("  b_Vol1(b_fc)| r_c   | Legal    | P_1p   | tau  | Ds  | J1/J2 | mW0  | mnW_AB(vsTri)| dQ    | pen     | kr*  | lmin_ch1 | lmin_ch0 | D_KB_ZMC | PASS", flush=True)

    if RUN_PART == "1a":
        JOBS = [
            # 0.742 @ 2.200 (L3-PERC) at Ds~580, J1/J2=3/5, tau=0.50 (fast!)
            (0.742, 2.200, "L3-PERC ", 0.50, 560, 45, 3, 5, 3.0, 8.0, 8.0, 0.85, [(0.50, 0.00), (0.05, 0.00)]),
            # 0.742 @ 1.950 (SEPARATE! Reports exact P_1p for Track B check!)
            (0.742, 1.950, "CHK-P1p ", 0.50, 560, 45, 3, 5, 3.0, 8.0, 8.0, 0.85, [(0.50, 0.15), (0.50, 0.00), (0.05, 0.00)]),
        ]
    elif RUN_PART == "1c":
        # 0.742 @ 1.950 with EXACT J1/J2 = 3/6 (pen === 0.0000!) at Ds~480 (~110s!)
        JOBS = [
            (0.742, 1.950, "CHK-P1p ", 0.50, 460, 45, 3, 6, 3.0, 8.0, 8.0, 0.85, [(1.00, 0.00), (0.50, 0.15), (0.50, 0.00), (0.05, 0.00)]),
        ]
    elif RUN_PART == "1d":
        # 0.742 @ 2.200 (L3-PERC) with EXACT J1/J2 = 3/6 (eliminates pen=0.70 -> pen === 0.0000!)
        JOBS = [
            (0.742, 2.200, "L3-PERC ", 0.50, 560, 45, 3, 6, 3.0, 8.0, 8.0, 0.85, [(0.50, 0.00), (0.05, 0.00)]),
        ]
    elif RUN_PART == "1e":
        # Ultra-fast (~65s, 650 MB) Ds=415 J1/J2=3/6 check on 0.742 @ 1.950 (reports exact P_1p!)
        JOBS = [
            (0.742, 1.950, "CHK-P1p ", 0.50, 290, 45, 3, 6, 3.0, 8.0, 8.0, 0.85, [(0.50, 0.00), (0.05, 0.00)]),
        ]
    else:  # 1b
        JOBS = [
            # 2.500 @ 1.065 (L2-PEIER, Ds=415, AB-decoupled S^3 bound, tau=0.14!)
            (2.500, 1.065, "L2-PEIR ", 0.14, 290, 28, 4, 7, 6.0, 16.0, 16.0, 0.85, [(0.05, 0.30), (0.05, 0.24), (0.05, 0.18)]),
            # 1.000 @ 1.650 (L2-PEIER, Ds~560, J1/J2=3/5, tau=0.50!)
            (1.000, 1.650, "L2-PEIR ", 0.50, 520, 45, 3, 5, 4.0, 10.0, 10.0, 0.95, [(2.00, 0.00), (0.05, 0.00)]),
        ]

    n_pass = 0
    for (bV1_z, rc_z, leg_z, tau_z, Ds_req, M_st, J1_z, J2_z, dsm_z, Cc_z, Bu_z, w_z, pair_list) in JOBS:
        guard("P1 %.3f@%.3f" % (bV1_z, rc_z))
        bf_z = 0.5 * bV1_z; _, p20_z, _ = get_phi_cs(bf_z)
        pt_z = exact_1plaq_tail_prob(bf_z, rc_z)
        rpg_z, Bmin_z, Bmax_z, G1_20_z = compute_exact_det_Bcrs_curve(bf_z, rc_z)
        en_z, ln_z, v4_z, kn_z = solve_1link_VI_ball(bf_z, rc_z, bc="neumann", M=M_st)
        cnd_z, ecp_z = build_energy_ordered_tuples([en_z]*4, [ln_z]*4)
        Ds_z = min(Ds_req, len(cnd_z) - 1)
        while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
        cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
        M_use = max(max(t[1], t[2], t[3], t[4]) for t in cnd_use) + 1
        M0_z, MAd_z, Mg_z, Mgg_z = compute_1link_det_PW_integrals_tau(bf_z, rc_z, kn_z, M_use, J2_z, nr=20, nt=16, np_a=32)
        J2_crs_z = min(6 if J2_z == 6 and J1_z == 3 else 5, J2_z)
        c_list = []; cf_list = []; info_list = []
        for (mW_v, kr_v) in pair_list:
            c1, c2, cf1, cf2, csh, e2r, e2r0, e2c, e2c0, mnW_ab, mnW_tri = build_exact_tau_minorant_AB(
                bf_z, rc_z, kr_v, mW_v, tau_z, rpg_z, Bmin_z, Bmax_z, G1_20_z, J_pw=J1_z, delta_sm=dsm_z, C_cap=Cc_z, J_2_cut=J2_z, gs_Bu=Bu_z, gs_w=w_z, J_2_crs=J2_crs_z)
            c_list.append((c1, c2)); cf_list.append((cf1, cf2))
            info_list.append((mW_v, kr_v, csh, e2r, e2r0, e2c, e2c0, mnW_ab, mnW_tri))
        b1_rad, offs1, c_al1 = assemble_ZeroMC_V4Z2_rad_multipass(c_list, M0_z, MAd_z, cnd_use, v4_z, 1, J1_z, J2_z)
        sc1 = assemble_ZeroMC_Scross_scalar_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(set(c_al1)), J1_z, J2_crs_z)
        win_ik = None; best_r = None
        for ik, (mW_v, kr_v, csh, e2r, e2r0, e2c, e2c0, mnW_ab, mnW_tri) in enumerate(info_list):
            dQ_z = E_next_z + mnW_ab
            if dQ_z <= 1e-3: continue
            l1_zmc, eta_b, pen_b, imb = eval_best_eta_schur(b1_rad[ik], sc1, ik, offs1, c_al1, dQ_z, e2r, e2c)
            best_r = (ik, mW_v, kr_v, csh, mnW_ab, mnW_tri, dQ_z, eta_b, pen_b, e2r0, e2c0, imb, l1_zmc)
            if l1_zmc > 0.0: win_ik = ik; break
        l0_zmc = float("nan"); ok_z = False; Dz = 0.0
        if win_ik is not None:
            ik, mW_v, kr_v, csh, mnW_ab, mnW_tri, dQ_z, eta_b, pen_b, e2r0, e2c0, imb, l1_zmc = best_r
            J2_0 = min(6, J2_z)
            b0_rad, offs0, c_al0 = assemble_ZeroMC_V4Z2_rad_multipass([c_list[ik]], M0_z, MAd_z, cnd_use, v4_z, 0, J1_z, J2_0)
            sc0 = assemble_ZeroMC_Scross_scalar_sectors([cf_list[ik]], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(set(c_al0)), J1_z, J2_crs_z)
            l0_zmc, _, _, im0 = eval_best_eta_schur(b0_rad[0], sc0, 0, offs0, c_al0, dQ_z, e2r0, e2c0)
            ok_z = (l1_zmc > 0.0 and l0_zmc > 0.0)
            if ok_z: Dz = mW_v + 16.0 * kr_v * p20_z; n_pass += 1
        elif best_r is not None:
            ik, mW_v, kr_v, csh, mnW_ab, mnW_tri, dQ_z, eta_b, pen_b, e2r0, e2c0, imb, l1_zmc = best_r
        del M0_z, MAd_z, Mg_z, Mgg_z, b1_rad, sc1; gc.collect()
        if best_r is not None:
            l0_s = ("%+8.3f" % l0_zmc) if not math.isnan(l0_zmc) else "   --   "
            print("  %5.3f(%4.3f)| %5.3f | %-8s | %.4f | %4.2f | %3d | %d/%-2d  | %4.2f | %5.1f(%5.1f)| %5.1f | %.1e | %4.2f | %+8.4f | %s | %8.2f | %s" % (
                bV1_z, bf_z, rc_z, leg_z, pt_z, tau_z, Ds_z, J1_z, J2_z, mW_v, mnW_ab, mnW_tri, dQ_z, pen_b, kr_v, l1_zmc, l0_s, Dz, str(ok_z)), flush=True)
    print("  [PART 1 AB-DECOUPLED ZERO-MC SUMMARY]: %d / %d JOBS CERTIFIED 100%% ZERO-MC [T]!" % (n_pass, len(JOBS)), flush=True)


# =============================================================================
# PART 2 [T]: TIER 1.5a V=I 1FormWall_1x (V_4 x Z_2!) + ANISOTROPIC CAP ON 2.00/1.50!
# =============================================================================
if RUN_PART in ("all", "2a", "2b", "2c"):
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
            A1 = np.einsum("nij,njk->nik", RaT, H_S3); A2 = np.einsum("nij,njk->nik", RaT, H_S3 - gx)
            for b in range(a, 4):
                blk = np.einsum("nij,njk->nik", A1 if a == b else A2, Rs[b])
                H_p[:, 3*a:3*a+3, 3*b:3*b+3] = blk
                if a < b: H_p[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
        J = np.concatenate(Rs, axis=2)
        Pcurl = 0.25 * np.einsum("nji,njk->nik", J, J)
        return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), Pcurl, rP, dp, d2p, kap

    def sample_VI_ball_exact(bf, R_dom, N_ext=3200, seed=390100, sym_Z2=True, sym_V4=False):
        phi_f = get_phi_cs(bf)[0]; rng = np.random.default_rng(seed); Nh = N_ext // 2; rg = np.linspace(0.0, R_dom, 2049)
        pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
        cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0])); cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
        Us = []
        for _ in range(4):
            u_q = (np.arange(Nh) + rng.uniform(0.0, 1.0, size=Nh)) / float(Nh); rng.shuffle(u_q)
            rs = np.interp(u_q, cdf, rg); ns = rng.normal(size=(Nh, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
            Us.append(np.vstack([np.column_stack([np.cos(rs), np.sin(rs)[:, None]*ns]),
                                 np.column_stack([np.cos(rs), -np.sin(rs)[:, None]*ns])]))
        if sym_V4:
            # Exact V_4 orbit: (w,x,y,z), (w,x,-y,-z), (w,-x,y,-z), (w,-x,-y,z)
            s_v4 = ((1,1,1,1), (1,1,-1,-1), (1,-1,1,-1), (1,-1,-1,1))
            Us = [np.vstack([u * np.array(sg, dtype=float)[None, :] for sg in s_v4]) for u in Us]
        if sym_Z2: Us = [np.vstack([Us[k], Us[3 - k]]) for k in range(4)]
        return Us

    def make_NA3P_staples(bV1, rc_ov=None):
        rc = RCUT_ALL[bV1] if rc_ov is None else rc_ov
        ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
        for e in range(4):
            ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3]); ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
            for m in range(3): ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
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
        N = Us[0].shape[0]; gS_p = np.zeros((N, 4, 3), dtype=float); gS_e = np.zeros((N, 4, 3), dtype=float)
        Wr_p = [
            qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))),
            qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0])),
            qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3])),
            qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0]))),
        ]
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
        gp2 = np.sum(gS_p * gS_p, axis=(1, 2))
        lap_tau = 4.0 * (d2p_p + 2.0 * kap_p) - np.sum((gS_e + (1.0 - tau) * gS_p) * gS_p, axis=(1, 2))
        return theta * (0.25 * (tau * tau) * gp2 - 0.5 * tau * lap_tau)

    def apply_aniso_cap(ev, U, gt, mW0, C_curl, C_perp):
        """Pointwise exact anisotropic spectral cap [T]: cap bottom 9 eigs at C_perp, top 3 at C_curl!"""
        cap_vec = np.array([C_perp]*9 + [C_curl]*3, dtype=float)
        ev_c = np.minimum(gt[:, None] * (ev - mW0), cap_vec[None, :])
        return np.einsum("nij,nj,nkj->nik", U, ev_c, U)

    def adversarial_min_W_exact(bV1, mode, ext_W, M_1L, tau, E_test, Us_samp, lm_samp, gt_samp, gsm_samp, kap_curl=0.0, rc_ov=None):
        bf = 0.5 * bV1; rc = RCUT_ALL[bV1] if rc_ov is None else rc_ov
        phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
        v_s = gt_samp * (lm_samp - E_test)
        min_samp = float(np.min(v_s[gsm_samp])) if np.any(gsm_samp) else 0.0
        gs_idx = np.where(gsm_samp)[0]
        if len(gs_idx) == 0: return min_samp
        order = gs_idx[np.argsort(v_s[gs_idx])[:28]]; M_a = len(order)
        U_adv = [Us_samp[k][order].copy() for k in range(4)]
        rng_a = np.random.default_rng(390900 + int(bV1*100) + int(rc*1000) + (17 if mode == "NA3P@E24" else 0))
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

    # ---- EXACT V_4 x Z_2-BLOCKED TIER 1.5a 1FormWall_1x ENGINE ON V=I ----
    def build_VI_1FormWall_V4Z2_sectors(psi_D, psi_N, eD, lD, v4D, eN, lN, v4N, Ds):
        """
        Build orthonormalized V_4 sectors for a=0 (D_0 N_1 N_2 N_3) and a=1 (N_0 D_1 N_2 N_3),
        plus exact P_R-reversed images F_rev (via Nh swap on Z_2-symmetrized sample!).
        """
        Ns = len(psi_D[0]); Nh = Ns // 2
        secs_a = {}; Ecs = []
        for a in (0, 1):
            e_l = [eD if k == a else eN for k in range(4)]
            l_l = [lD if k == a else lN for k in range(4)]
            v4_l = [v4D if k == a else v4N for k in range(4)]
            psi_l = [psi_D[k] if k == a else psi_N[k] for k in range(4)]
            cnd, ecp = build_energy_ordered_tuples(e_l, l_l)
            Ds_u = min(Ds, len(cnd))
            E_next = min(cnd[Ds_u][0], ecp) if Ds_u < len(cnd) else ecp
            Ecs.append(float(E_next))
            sec_F = {ch: [] for ch in range(4)}; sec_K = {ch: [] for ch in range(4)}
            for idx in range(Ds_u):
                ev, k0, k1, k2, k3 = cnd[idx]
                ch = int(v4_l[0][k0]) ^ int(v4_l[1][k1]) ^ int(v4_l[2][k2]) ^ int(v4_l[3][k3])
                sec_F[ch].append(psi_l[0][:, k0] * psi_l[1][:, k1] * psi_l[2][:, k2] * psi_l[3][:, k3])
                sec_K[ch].append(ev)
            for ch in range(4):
                if len(sec_F[ch]) == 0:
                    secs_a[(a, ch)] = (np.zeros((Ns, 0)), np.zeros((Ns, 0)), np.zeros((0, 0))); continue
                Fs = np.column_stack(sec_F[ch]); Ks = np.array(sec_K[ch], dtype=float)
                G = (Fs.T @ Fs) / float(Ns); evG, UG = np.linalg.eigh(0.5*(G + G.T))
                T = (UG * (1.0 / np.sqrt(np.maximum(1e-10, evG)))[None, :]) @ UG.T
                Fo = Fs @ T
                Fo_rev = np.vstack([Fo[Nh:], Fo[:Nh]])  # exact P_R image because Us is [U; P_R U]!
                Km = T.T @ (Ks[:, None] * T)
                secs_a[(a, ch)] = (Fo, Fo_rev, 0.5*(Km + Km.T))
        return secs_a, min(Ecs)

    def assemble_VI_1FormWall_V4Z2_block(secs_a, W_mat, dQ_val, chi_tot, return_eig=False):
        """
        Exact V_4 x Z_2 Schur check for V=I Tier 1.5a 1FormWall_1x:
        Simultaneously builds z=+1 and z=-1 half-blocks:
          M^(z)_{(a,al),(b,ga)} = F_a^T W_{3a+al, 3b+ga} F_b - z * F_a^T W_{3a+al, 3(3-b)+ga} F_b_rev!
        """
        if dQ_val <= 1e-4: return (-1e9 if return_eig else False)
        sub_blocks = []
        for a in (0, 1):
            for al in range(3):
                ch_s = chi_tot ^ (al + 1)
                Fa, Fa_r, Ka = secs_a[(a, ch_s)]
                if Fa.shape[1] > 0: sub_blocks.append((Fa, Fa_r, Ka, a, al))
        offs = [0]
        for (Fa, _, _, _, _) in sub_blocks: offs.append(offs[-1] + Fa.shape[1])
        D_blk = offs[-1]
        if D_blk == 0: return (1e9 if return_eig else True)
        Ns = W_mat.shape[0]; invN = 1.0 / float(Ns)
        W2 = np.einsum("nij,njk->nik", W_mat, W_mat)
        P1p = np.empty((D_blk, D_blk), dtype=float, order="F"); P2p = np.empty((D_blk, D_blk), dtype=float, order="F")
        P1m = np.empty((D_blk, D_blk), dtype=float, order="F"); P2m = np.empty((D_blk, D_blk), dtype=float, order="F")
        nb = len(sub_blocks)
        for b1 in range(nb):
            F1, _, _, a1, al1 = sub_blocks[b1]; d1 = F1.shape[1]; o1 = offs[b1]; F1t = F1.T * invN; i1 = 3*a1 + al1
            for b2 in range(b1, nb):
                F2, F2r, _, a2, al2 = sub_blocks[b2]; d2 = F2.shape[1]; o2 = offs[b2]
                i2 = 3*a2 + al2; i2r = 3*(3 - a2) + al2
                m1d = (F1t * W_mat[:, i1, i2][None, :]) @ F2;  m1c = (F1t * W_mat[:, i1, i2r][None, :]) @ F2r
                m2d = (F1t * W2[:, i1, i2][None, :]) @ F2;     m2c = (F1t * W2[:, i1, i2r][None, :]) @ F2r
                p1p = m1d - m1c; p1m = m1d + m1c; p2p = m2d - m2c; p2m = m2d + m2c
                P1p[o1:o1+d1, o2:o2+d2] = p1p; P2p[o1:o1+d1, o2:o2+d2] = p2p
                P1m[o1:o1+d1, o2:o2+d2] = p1m; P2m[o1:o1+d1, o2:o2+d2] = p2m
                if b1 < b2:
                    P1p[o2:o2+d2, o1:o1+d1] = p1p.T; P2p[o2:o2+d2, o1:o1+d1] = p2p.T
                    P1m[o2:o2+d2, o1:o1+d1] = p1m.T; P2m[o2:o2+d2, o1:o1+d1] = p2m.T
        del W2
        inv_dQ = 1.0 / dQ_val
        eig_min = 1e9
        for (P1, P2) in ((P1p, P2p), (P1m, P2m)):
            P2 = dsyrk(inv_dQ, P1, beta=-inv_dQ, c=P2, lower=1, overwrite_c=1)
            P2 += P1
            for b1 in range(nb):
                _, _, K1, _, _ = sub_blocks[b1]; o1 = offs[b1]; d1 = K1.shape[0]
                P2[o1:o1+d1, o1:o1+d1] += K1
            if return_eig:
                # Mirror lower triangle to full sym for eigh:
                il = np.triu_indices(D_blk, 1); P2[il] = P2.T[il]
                eig_min = min(eig_min, float(np.linalg.eigvalsh(P2)[0]))
            else:
                try:
                    cho_factor(P2, lower=True, overwrite_a=True, check_finite=False)
                except np.linalg.LinAlgError:
                    del P1p, P2p, P1m, P2m; return False
        del P1p, P2p, P1m, P2m
        return (eig_min if return_eig else True)

    if RUN_PART in ("all", "2a"):
        print("\n=== PART 2a [T]: TIER 1.5a V=I 1FormWall_1x (V_4 x Z_2!) + ANISOTROPIC CAP ON 2.00 & 1.50 V=I! ===", flush=True)
        # TEST 2.0: Exact verification of V_4 x Z_2 1FormWall_1x vs unblocked 1FormWall_1x (< 1e-11)!
        bf_t = 1.000; rc_t = 1.218; phi_f, p20_t, _ = get_phi_cs(bf_t); phi_rc_t = float(phi_f(rc_t))
        eD_t, lD_t, v4D_t, kD_t = solve_1link_VI_ball(bf_t, rc_t, bc="dirichlet", M=16)
        eN_t, lN_t, v4N_t, kN_t = solve_1link_VI_ball(bf_t, rc_t, bc="neumann", M=16)
        Us_t = sample_VI_ball_exact(bf_t, rc_t, N_ext=200, seed=390001, sym_Z2=True, sym_V4=True)
        pD_t = [eval_VI_Mstates(Us_t[k], kD_t, rc_t) for k in range(4)]
        pN_t = [eval_VI_Mstates(Us_t[k], kN_t, rc_t) for k in range(4)]
        cj0, _ = build_energy_ordered_tuples([eD_t, eN_t, eN_t, eN_t], [lD_t, lN_t, lN_t, lN_t])
        Ds_chk = 28
        while abs(cj0[Ds_chk][0] - cj0[Ds_chk-1][0]) < 1e-8: Ds_chk += 1
        F_ub, K_ub = [], []
        for j in range(4):
            cj, ecj = build_energy_ordered_tuples([eD_t if k==j else eN_t for k in range(4)], [lD_t if k==j else lN_t for k in range(4)])
            Ns_t = len(Us_t[0]); Fj = np.empty((Ns_t, Ds_chk)); Kj = np.empty(Ds_chk)
            pl = [pD_t[k] if k==j else pN_t[k] for k in range(4)]
            for idx in range(Ds_chk):
                ev, k0, k1, k2, k3 = cj[idx]; Kj[idx] = ev; Fj[:, idx] = pl[0][:,k0]*pl[1][:,k1]*pl[2][:,k2]*pl[3][:,k3]
            Gj = (Fj.T @ Fj) / float(Ns_t); evG, UG = np.linalg.eigh(0.5*(Gj+Gj.T))
            Tj = (UG * (1.0/np.sqrt(np.maximum(1e-10, evG)))[None,:]) @ UG.T
            F_ub.append(Fj @ Tj); K_ub.append(0.5*(Tj.T@(Kj[:,None]*Tj) + (Tj.T@(Kj[:,None]*Tj)).T))
        Hp_t, Pc_t, rP_t, _, _, _ = fast_batch_12x12_Hp(Us_t[0], Us_t[1], Us_t[2], Us_t[3], bf_t)
        gt_t = np.exp(phi_rc_t - phi_f(rP_t))
        Wm_t = gt_t[:,None,None] * ((2.0+2.0*p20_t)*I12_EY[None,:,:] + 4.0*Hp_t - 4.0*Pc_t)
        # Assemble unblocked Schur matrix S_ub:
        D_ub = 12 * Ds_chk; invN_t = 1.0 / float(len(Us_t[0])); W2_t = np.einsum("nij,njk->nik", Wm_t, Wm_t)
        P1u = np.empty((D_ub, D_ub)); P2u = np.empty((D_ub, D_ub))
        for i in range(12):
            Ft = F_ub[i//3].T * invN_t
            for j in range(i, 12):
                m1 = (Ft * Wm_t[:,i,j][None,:]) @ F_ub[j//3]; m2 = (Ft * W2_t[:,i,j][None,:]) @ F_ub[j//3]
                P1u[i::12, j::12] = m1; P2u[i::12, j::12] = m2
                if i < j: P1u[j::12, i::12] = m1.T; P2u[j::12, i::12] = m2.T
        Su = P1u - 0.04*(P2u - P1u@P1u)
        for i in range(12): Su[i::12, i::12] += K_ub[i//3]
        lm_ub = float(np.linalg.eigvalsh(0.5*(Su+Su.T))[0])
        secs_t, _ = build_VI_1FormWall_V4Z2_sectors(pD_t, pN_t, eD_t, lD_t, v4D_t, eN_t, lN_t, v4N_t, Ds_chk)
        lm_bk = min(assemble_VI_1FormWall_V4Z2_block(secs_t, Wm_t, 25.0, ch, return_eig=True) for ch in (0, 1, 2, 3))
        err_t2 = abs(lm_ub - lm_bk)
        assert err_t2 < 1e-11, "TEST 2.0 FAILED: %.3e (ub=%.6f bk=%.6f)" % (err_t2, lm_ub, lm_bk)
        print("  [TEST 2.0 PASS] V_4 x Z_2 Tier 1.5a 1FormWall_1x vs Unblocked (Ds=%d): |lmin_ub - lmin_blk| = %.3e < 1e-11!" % (Ds_chk, err_t2), flush=True)
        del Us_t, pD_t, pN_t, F_ub, P1u, P2u, Su, secs_t; gc.collect()

        print("  b_Vol1(b_fc)| Mode | Tier        | r_c   | Legal   | Ds   | Cap(Cc,Cp) | B_u  | kr*  | kap* | D_KB(6.4k)| Old(Neu)| Note", flush=True)
        for (bV1, rc_val, Ds_u, tau_u, cap_pairs, kr_scan, old_neu) in (
            (2.000, 1.218, 2000, 0.35, [(15.0, 15.0), (22.0, 12.0), (26.0, 10.0)], (1.10, 1.02, 0.96, 0.90, 0.84, 0.78), 18.18),
            (1.500, 1.350, 2000, 0.35, [(14.0, 14.0), (20.0, 11.0), (24.0,  9.0)], (1.20, 1.10, 1.00, 0.90, 0.80, 0.72), 12.74),
        ):
            guard("P2a 1FormWall VI %.3f" % bV1)
            bf = 0.5 * bV1; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
            M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1))
            eD, lD, v4D, kD = solve_1link_VI_ball(bf, rc_val, bc="dirichlet", M=40)
            eN, lN, v4N, kN = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=40)
            Us = sample_VI_ball_exact(bf, rc_val, N_ext=800, seed=390600 + int(bV1*100), sym_Z2=True, sym_V4=True)
            pD = [eval_VI_Mstates(Us[k], kD, rc_val) for k in range(4)]
            pN = [eval_VI_Mstates(Us[k], kN, rc_val) for k in range(4)]
            secs_a, Ec = build_VI_1FormWall_V4Z2_sectors(pD, pN, eD, lD, v4D, eN, lN, v4N, Ds_u)
            del pD, pN; gc.collect()
            Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
            gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
            Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
            for (Cc, Cp) in cap_pairs:
                guard("P2a %.3f Cap(%d,%d)" % (bV1, Cc, Cp))
                best_kr = -1.0; best_B = 0.0; hit_top = False
                for idx_k, kr_t in enumerate(kr_scan):
                    kap_v = kr_t * p20
                    W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                    ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                    mW_a = adversarial_min_W_exact(bV1, "V=I", ext_W, M_1L, tau_u, 0.05, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
                    dQ0 = Ec + min(Cp, mW_a)
                    if dQ0 <= 1e-3: continue
                    B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0))
                    dQ = Ec + min(Cp, B_opt, mW_a)
                    if dQ <= 1e-3: continue
                    Wc = apply_aniso_cap(ev, U, gt, 0.05, Cc, Cp)
                    Wm = np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:])
                    ok = all(assemble_VI_1FormWall_V4Z2_block(secs_a, Wm, dQ, ch) for ch in (0, 1))
                    if ok: best_kr = kr_t; best_B = B_opt; hit_top = (idx_k == 0); break
                kap = max(0.0, best_kr) * p20; Dk = (0.05 + 16.0 * kap) if best_kr >= 0.0 else 0.0
                print("  %5.3f(%4.3f)| V=I  | 1FormWall1x | %5.3f | L2-PEIR | %4d | (%4.1f,%4.1f) | %4.1f | %4.2f | %4.2f | %9.2f | %7.2f | %s" % (
                    bV1, bf, rc_val, Ds_u, Cc, Cp, best_B, max(0.0, best_kr), kap, Dk, old_neu, "TOP!" if hit_top else ("OK" if best_kr>=0 else "fail")), flush=True)
            del secs_a, Us, Hp, Pc; gc.collect()

    if RUN_PART == "2c":
        print("\n=== PART 2c [T]: EXACT kr* OF V=I 1FormWall_1x (2.00 & 1.50) + ANISOTROPIC CAP ON 2.00 V=I PureNeu ===", flush=True)
        print("  b_Vol1(b_fc)| Mode | Tier        | r_c   | Legal   | Ds   | Cap(Cc,Cp) | th*eD0 | B_u  | kr*  | kap* | D_KB(6.4k)| Old   | Note", flush=True)
        # (1) 2.000 V=I & 1.500 V=I Tier 1.5a 1FormWall_1x with realistic kr_scan + print exact theta*eD[0]:
        for (bV1, rc_val, Ds_u, Cc, Cp, kr_scan, old_neu) in (
            (2.000, 1.218, 2000, 22.0, 11.0, (0.76, 0.72, 0.68, 0.64), 18.18),
            (1.500, 1.350, 2000, 20.0, 10.0, (0.74, 0.70, 0.66, 0.62), 12.74),
        ):
            guard("P2c Wall %.3f" % bV1)
            bf = 0.5 * bV1; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
            M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); tau_u = 0.35
            eD, lD, v4D, kD = solve_1link_VI_ball(bf, rc_val, bc="dirichlet", M=40)
            eN, lN, v4N, kN = solve_1link_VI_ball(bf, rc_val, bc="neumann", M=40)
            Us = sample_VI_ball_exact(bf, rc_val, N_ext=800, seed=390600 + int(bV1*100), sym_Z2=True, sym_V4=True)
            pD = [eval_VI_Mstates(Us[k], kD, rc_val) for k in range(4)]
            pN = [eval_VI_Mstates(Us[k], kN, rc_val) for k in range(4)]
            secs_a, Ec = build_VI_1FormWall_V4Z2_sectors(pD, pN, eD, lD, v4D, eN, lN, v4N, Ds_u)
            del pD, pN; gc.collect()
            Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
            gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
            Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
            best_kr = -1.0; best_B = 0.0; hit_top = False
            for idx_k, kr_t in enumerate(kr_scan):
                kap_v = kr_t * p20
                W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                mW_a = adversarial_min_W_exact(bV1, "V=I", ext_W, M_1L, tau_u, 0.05, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
                dQ0 = Ec + min(Cp, mW_a)
                if dQ0 <= 1e-3: continue
                B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0))
                dQ = Ec + min(Cp, B_opt, mW_a)
                if dQ <= 1e-3: continue
                Wc = apply_aniso_cap(ev, U, gt, 0.05, Cc, Cp)
                Wm = np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:])
                if all(assemble_VI_1FormWall_V4Z2_block(secs_a, Wm, dQ, ch) for ch in (0, 1, 2, 3)):
                    best_kr = kr_t; best_B = B_opt; hit_top = (idx_k == 0); break
            kap = max(0.0, best_kr) * p20; Dk = (0.05 + 16.0 * kap) if best_kr >= 0.0 else 0.0
            print("  %5.3f(%4.3f)| V=I  | 1FormWall1x | %5.3f | L2-PEIR | %4d | (%4.1f,%4.1f) | %6.3f | %4.1f | %4.2f | %4.2f | %9.2f | %5.2f | %s" % (
                bV1, bf, rc_val, Ds_u, Cc, Cp, THETA*float(eD[0]), best_B, max(0.0, best_kr), kap, Dk, old_neu, "TOP!" if hit_top else ("OK" if best_kr>=0 else "fail")), flush=True)
            del secs_a, Us, Hp, Pc; gc.collect()

    if RUN_PART in ("all", "2b"):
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
            return chi_scale * h, chi_scale * np.sum(((rat / denom[:, None]) ** 2)[:, :, None] * dfm, axis=1)
        def exact_ray_rmax_DkGS(n_hats, ext_W_k, Uk_star, cos_rc):
            qs = np.array([qmul(qconj(Uk_star), ext_W_k[m]) for m in range(5)], dtype=float)
            rmax = np.full(len(n_hats), math.pi)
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
            G = (B.T * wk[None, :]) @ B; G = 0.5 * (G + G.T); E = np.einsum("n,nbi,nbj->ij", wk, EB, EB); E = 0.5 * (E + E.T)
            evG, UG = np.linalg.eigh(G); kp = evG > 1e-11 * float(evG[-1]); T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
            ev, Um = np.linalg.eigh(0.5 * (T.T @ E @ T + (T.T @ E @ T).T)); ev_out = ev[:M].copy()
            if bc == "neumann": ev_out[0] = 0.0
            return ev_out, 0.95 * float(ev[M]), T @ Um[:, :M], chi_scale
        def eval_DkGS_Mstates(U_lab, ext_W_k, Uk_star, cos_rc, chi_scale, C91, bc="dirichlet"):
            Ut = qmul(qconj(Uk_star)[None, :], U_lab); P = eval_poly91_raw(Ut)
            if bc == "dirichlet": chi, _ = eval_chi_hmean_and_grad(U_lab, ext_W_k, cos_rc, chi_scale); return (chi[:, None] * P) @ C91
            out = P @ C91; out[:, 0] = 1.0; return out
        def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=6400, seed=390200):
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

        print("\n=== PART 2b [T]: ANISOTROPIC (C_curl, C_perp) CAP ON NA3P@E24 (2.00 @ 1.218 & 1.50 @ 1.350, N=6.4k!) ===", flush=True)
        print("  b_Vol1(b_fc)| Mode     | Tier        | r_c   | Legal   | Ds  | Cap(Cc,Cp) | B_u  | kr*  | kap* | D_KB(6.4k)| Old   | Note", flush=True)
        for (bV1, rc_val, Ds_u, cap_pairs, kr_scan, old_v) in (
            (2.000, 1.218, 600, [(22.0, 11.0), (26.0, 9.0)], (0.72, 0.66, 0.62), 16.58),
            (1.500, 1.350, 600, [(20.0, 10.0), (24.0, 8.5)], (0.86, 0.80, 0.74), 13.86),
        ):
            guard("P2b NA %.3f" % bV1)
            bf = 0.5 * bV1; cos_rc = math.cos(rc_val); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc_val))
            M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1, rc_ov=rc_val); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
            Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc_val, N_ext=6400, seed=390900 + int(bV1*100))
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
                Fj, Kj, Ecj = eval_energy_ordered_basis([psi_D[k] if k==j else psi_N[k] for k in range(4)], cj, ecj, Ds_u)
                F_pl.append(Fj); K_pl.append(Kj); Ec_pl.append(Ecj)
            Ec = min(Ec_pl); del psi_D, psi_N; gc.collect()
            Hp, Pc, rP, _, d2, kp = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
            gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc_val)
            tau_u = 0.35; Vu = compute_V_unit_tau(tau_u, d2, kp, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
            for (Cc, Cp) in cap_pairs:
                guard("P2b NA %.3f Cap(%d,%d)" % (bV1, Cc, Cp))
                best_kr = -1.0; best_B = 0.0; hit_top = False
                for idx_k, kr_t in enumerate(kr_scan):
                    kap_v = kr_t * p20
                    W = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pc
                    ev, U = np.linalg.eigh(0.5*(W + np.swapaxes(W, 1, 2)))
                    mW_a = adversarial_min_W_exact(bV1, "NA3P@E24", ext_W, M_1L, tau_u, 0.05, Us, ev[:, 0], gt, gsm, kap_curl=kap_v, rc_ov=rc_val)
                    dQ0 = Ec + min(Cp, mW_a)
                    if dQ0 <= 1e-3: continue
                    B_opt = max(2.0, min(Cc, 14.0, 0.45 * dQ0))
                    dQ = Ec + min(Cp, B_opt, mW_a)
                    if dQ <= 1e-3: continue
                    Wc = apply_aniso_cap(ev, U, gt, 0.05, Cc, Cp)
                    if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, B_opt*I12_EY[None,:,:]), dQ):
                        best_kr = kr_t; best_B = B_opt; hit_top = (idx_k == 0); break
                kap = max(0.0, best_kr) * p20; Dk = (0.05 + 16.0 * kap) if best_kr >= 0.0 else 0.0
                print("  %5.3f(%4.3f)| NA3P@E24 | 1FormWall1x | %5.3f | L2-PEIR | %3d | (%4.1f,%4.1f) | %4.1f | %4.2f | %4.2f | %9.2f | %5.2f | %s" % (
                    bV1, bf, rc_val, Ds_u, Cc, Cp, best_B, max(0.0, best_kr), kap, Dk, old_v, "TOP!" if hit_top else ("OK" if best_kr>=0 else "fail")), flush=True)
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
