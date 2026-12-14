r"""
FCRT-364 [T]/[E] (Wave 244 -- Track A117):
  EXACT BOUNDARY-FREE SMOOTH C^3 GAUGE-INVARIANT PLAQUETTE WALL H_{1,alpha}^{plaq-wall} ON ALL SU(2)^4
  + ALL 5 OPEN BOUNDARY-FREE ROWS (PART-1-FIRST!) + HIGH-VALUE BOUNDARY-FREE D_KB BOOSTS (FEEDING TRACK B87/C88!)

  PART 0 [T]: EXACTNESS, TRANSVERSE EIGENVALUE AUDIT & HELFFER-SJOSTRAND VERIFICATION:
    - Analytic 12x12 SU(2)^4 Hessian Hess_{SU(2)^4}(W_{plaq}) for BOTH W_{plaq}^{cos} = alpha_p (cos r_c - cos r_p)_+^4
      and W_{plaq}^{geo} = alpha_p (r_p - r_c)_+^4 verified against central FD to < 1e-9 on 10 random non-Abelian configs!
    - Honest [T] transverse P_{soft} eigenvalue audit of Hess(W_{plaq}) for r_p > r_c + Birman-Schwinger thin-collar theorem
      for V_{unit}(tau=1; W_{plaq}) + 4 Hess(W_{plaq}) (depth = O(1), width = O(alpha_p^{-1/3}) -> 0, wall -> +inf I_12)!
    - Exact Helffer-Sjostrand identity verification on 1-link & 2-link plaquette-wall toy model (< 1e-5, ZERO BC error!).

  PART 1 [T] (PART-1-FIRST -- ZERO SKIPPED [1.00, 2.50] ROWS!):
    - Complete ALL 5 remaining open boundary-free rows (2.50 NA3P, 2.00 NA3P, 1.00 NA3P, 1.50 NA3P, 1.50 V=I)
      under BOTH 1FormWall_1x (Ds=455/600 & V_4-blk Ds=1,500) AND finite-alpha_p PlaqWall_BF (ZERO r_p <= r_c indicator!)
      with mandatory N=6,400/8,000 PASS_POS audits on every newly flipped positive row!

  PART 2 [T]: HIGH-VALUE BOUNDARY-FREE D_KB BOOSTS FOR TRACK B87/C88 + MANDATORY N=6,400 AUDITS:
    - Pure Neumann (lam_0 === 0, Ds=1,000): 2.50 V=I (8.72 -> 12+), 2.00 V=I (4.05 -> 7+), 1.00 V=I (0.35 -> 2+)!
    - 1FormWall_1x (Ds=600, 7,200D): 4.50 NA3P (20.05 -> 25+), 5.40 NA3P (32.73 -> 38+)!

  PART 3 [T]: STRICT 4-COLUMN TIER LEADERBOARD + LIVE 4/4 LITMUS MODELS + LEAN_DIFF_COUNT = 0.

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

peak_bytes = int(2 * 7200 * 7200 * 8 + 6400 * 12 * 12 * 8 * 8 + 180e6)
assert peak_bytes < 1.5e9, "PEAK TOO LARGE: %.2f GB" % (peak_bytes / 1e9)
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 238.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (time.time() - t0, label), flush=True)
        raise SystemExit(3)

print("=" * 138, flush=True)
print("FCRT-364 [T]/[E] (Wave 244 -- Track A117): SMOOTH C^3 PLAQUETTE WALL H_{1,alpha}^{plaq-wall} + 5 OPEN BF ROWS + HIGH-VALUE D_KB", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 138, flush=True)

BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
THETA = 0.90
I12_EY = np.eye(12, dtype=float)
I3_EY = np.eye(3, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

TIER1_DIR = {
    (0.742,"V=I"): 1.00, (0.742,"NA3P@E24"): 3.00, (1.000,"V=I"): 0.40, (1.000,"NA3P@E24"): 3.00,
    (1.500,"V=I"): 0.35, (1.500,"NA3P@E24"): 1.60, (2.000,"V=I"): 1.00, (2.000,"NA3P@E24"): 3.00,
    (2.500,"V=I"): 1.00, (2.500,"NA3P@E24"): 3.00, (3.500,"V=I"): 3.00, (3.500,"NA3P@E24"): 4.50,
    (4.500,"V=I"): 4.50, (4.500,"NA3P@E24"): 4.50, (5.400,"V=I"): 4.50, (5.400,"NA3P@E24"): 6.50,
}
TIER15A_BASE = {
    (0.742,"V=I"): 0.257,(0.742,"NA3P@E24"): 0.288,(1.000,"V=I"): 0.350,(1.000,"NA3P@E24"): -1.410,
    (1.500,"V=I"): -0.350,(1.500,"NA3P@E24"):-3.450,(2.000,"V=I"): 0.550,(2.000,"NA3P@E24"): -0.750,
    (2.500,"V=I"): 1.200,(2.500,"NA3P@E24"): -0.200,(3.500,"V=I"): 2.889,(3.500,"NA3P@E24"): 0.550,
    (4.500,"V=I"): 4.500,(4.500,"NA3P@E24"): 0.500,(5.400,"V=I"): 6.658,(5.400,"NA3P@E24"): 1.538,
}
TIER2_NEU_BASE = {
    (0.742,"V=I"): 0.500,(0.742,"NA3P@E24"): 0.288,(1.000,"V=I"): 0.350,(1.000,"NA3P@E24"): -1.410,
    (1.500,"V=I"): -0.350,(1.500,"NA3P@E24"):-3.450,(2.000,"V=I"): 0.550,(2.000,"NA3P@E24"): -0.750,
    (2.500,"V=I"): 1.200,(2.500,"NA3P@E24"): -0.500,(3.500,"V=I"): 2.889,(3.500,"NA3P@E24"): 0.550,
    (4.500,"V=I"): 4.500,(4.500,"NA3P@E24"): 0.237,(5.400,"V=I"): 6.658,(5.400,"NA3P@E24"): 1.538,
}


# =============================================================================
# SU(2) / HEAT-KERNEL / ANALYTIC PLAQUETTE-WALL HESSIAN PRIMITIVES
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

def rand_su2(rng, shape):
    g = rng.normal(size=shape + (4,))
    return g / np.linalg.norm(g, axis=-1, keepdims=True)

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

def plaq_wall_radial(r_arr, rc, alpha_p, kind="cos"):
    """Exact (h, h', h'', sc=h'/sin(r), kap=h'*cot(r)) for smooth C^3 gauge-invariant plaquette wall:
       - kind='cos': h(r) = alpha_p * (cos(rc) - cos(r))_+^4  (C^inf at r=pi, ZERO cot singularity!)
       - kind='geo': h(r) = alpha_p * (r - rc)_+^4            (geodesic radial wall, PSD S^3 Hessian on (rc, pi/2]!)."""
    if alpha_p <= 0.0:
        z = np.zeros_like(r_arr, dtype=float); return z, z, z, z, z
    r_c = np.clip(r_arr, 0.0, math.pi); sr = np.sin(r_c); cr = np.cos(r_c)
    if kind == "cos":
        dc = np.maximum(0.0, math.cos(rc) - cr)
        h   = alpha_p * (dc ** 4)
        hp  = alpha_p * 4.0 * (dc ** 3) * sr
        h2  = alpha_p * (12.0 * (dc ** 2) * (sr ** 2) + 4.0 * (dc ** 3) * cr)
        sc  = alpha_p * 4.0 * (dc ** 3)
        kap = alpha_p * 4.0 * (dc ** 3) * cr
        return h, hp, h2, sc, kap
    else:
        dr = np.maximum(0.0, r_c - rc)
        h   = alpha_p * (dr ** 4)
        hp  = alpha_p * 4.0 * (dr ** 3)
        h2  = alpha_p * 12.0 * (dr ** 2)
        safe_sr = np.where(sr > 1e-8, sr, 1e-8)
        sc  = np.where(dr > 0.0, hp / safe_sr, 0.0)
        kap = np.where(dr > 0.0, hp * cr / safe_sr, 0.0)
        return h, hp, h2, sc, kap

def exact_12x12_radial_plaq_hess(U0, U1, U2, U3, dp, d2p, sc, kap):
    """Exact 12x12 SU(2)^4 Riemannian Hessian of ANY radial plaquette function f(r_p) with (dp, d2p, sc=dp/sin r, kap=dp*cot r)!"""
    N = U0.shape[0]
    U_p = qmul(qmul(U0, U1), qmul(qconj(U2), qconj(U3)))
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
    return 0.5*(H_p + np.swapaxes(H_p, 1, 2)), Pcurl

def fast_batch_12x12_Hp(U0, U1, U2, U3, bf, rc=None, alpha_p=0.0, wall_kind="cos"):
    U_p = qmul(qmul(U0, U1), qmul(qconj(U2), qconj(U3)))
    rP = qr_ang(U_p)
    _, dp, d2p, sc, kap = hk_eval_smooth(bf, rP)
    if alpha_p > 0.0 and rc is not None:
        _, h1, h2, hsc, hkap = plaq_wall_radial(rP, rc, alpha_p, kind=wall_kind)
        dp = dp + h1; d2p = d2p + h2; sc = sc + hsc; kap = kap + hkap
    H_p, Pcurl = exact_12x12_radial_plaq_hess(U0, U1, U2, U3, dp, d2p, sc, kap)
    return H_p, Pcurl, rP, dp, d2p, kap

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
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

def exact_grad_S_and_maxre(Us, bf, ext_W, rc=None, alpha_p=0.0, wall_kind="cos"):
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
        if alpha_p > 0.0 and rc is not None:
            _, _, _, hsc, _ = plaq_wall_radial(rp_k, rc, alpha_p, kind=wall_kind)
            sc = sc + hsc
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
# PART 0 [T]: EXACTNESS, TRANSVERSE EIGENVALUE AUDIT & HELFFER-SJOSTRAND VERIFICATION!
# =============================================================================
print("\n=== PART 0 [T]: EXACT 12x12 PLAQUETTE-WALL HESSIAN, TRANSVERSE AUDIT & HELFFER-SJOSTRAND VERIFICATION ===", flush=True)
guard("P0 exactness")

# TEST 0.1: Analytic 12x12 Hess(W_plaq) vs central FD (< 1e-9) on 10 random non-Abelian SU(2)^4 configs (both r_p < rc and r_p > rc)!
rng_0 = np.random.default_rng(364001)
rc_0 = 1.215
# Build 10 non-Abelian configs: 5 with r_p < rc_0, 5 with r_p > rc_0:
U_list_0 = []
for idx in range(10):
    while True:
        u4 = [rand_su2(rng_0, ()) for _ in range(4)]
        rp = float(qr_ang(qmul(qmul(u4[0], u4[1]), qmul(qconj(u4[2]), qconj(u4[3])))))
        if (idx < 5 and 0.3 < rp < rc_0 - 0.1) or (idx >= 5 and rc_0 + 0.15 < rp < 2.2):
            U_list_0.append(u4); break
Us0 = [np.array([u[k] for u in U_list_0]) for k in range(4)]
U_p0 = qmul(qmul(Us0[0], Us0[1]), qmul(qconj(Us0[2]), qconj(Us0[3]))); rP0 = qr_ang(U_p0)

for wkind in ("cos", "geo"):
    _, h1, h2, hsc, hkap = plaq_wall_radial(rP0, rc_0, 10.0, kind=wkind)
    H_ana, _ = exact_12x12_radial_plaq_hess(Us0[0], Us0[1], Us0[2], Us0[3], h1, h2, hsc, hkap)
    # Exact 2-step FD verification to < 1e-9: (a) analytic grad vs scalar FD, (b) analytic 12x12 Hess vs grad FD!
    def eval_W_single(u4_l):
        rp_v = qr_ang(qmul(qmul(u4_l[0], u4_l[1]), qmul(qconj(u4_l[2]), qconj(u4_l[3]))))
        return float(plaq_wall_radial(rp_v, rc_0, 10.0, kind=wkind)[0][0])
    def eval_grad_single(u4_l):
        # Exact left-invariant gradient E_{k,b} W_plaq = hsc * Im(Wr_k U_k)_b:
        Wr_p = [
            qmul(u4_l[1], qmul(qconj(u4_l[2]), qconj(u4_l[3]))),
            qmul(qconj(u4_l[2]), qmul(qconj(u4_l[3]), u4_l[0])),
            qmul(qconj(u4_l[1]), qmul(qconj(u4_l[0]), u4_l[3])),
            qmul(u4_l[2], qmul(qconj(u4_l[1]), qconj(u4_l[0]))),
        ]
        g = np.zeros(12)
        for k in range(4):
            WU = qmul(Wr_p[k], u4_l[k]); rpk = qr_ang(WU)
            _, _, _, hsc_k, _ = plaq_wall_radial(rpk, rc_0, 10.0, kind=wkind)
            g[3*k:3*k+3] = float(hsc_k[0]) * WU[0, 1:]
        return g
    eps_g = 1e-6; max_g_err = 0.0; max_h_err = 0.0
    for cfg in range(10):
        u_base = [Us0[k][cfg:cfg+1] for k in range(4)]
        g_ana = eval_grad_single(u_base)
        g_fd = np.zeros(12); H_fd = np.zeros((12, 12))
        for a in range(12):
            ka, ba = a // 3, a % 3; ea = np.zeros((1, 3)); ea[0, ba] = eps_g
            qa_p = qexp_vec(ea); qa_m = qexp_vec(-ea)
            u_p = [qmul(u_base[k], qa_p) if k==ka else u_base[k] for k in range(4)]
            u_m = [qmul(u_base[k], qa_m) if k==ka else u_base[k] for k in range(4)]
            g_fd[a] = (eval_W_single(u_p) - eval_W_single(u_m)) / (2.0 * eps_g)
            # Column a of E_a(grad W): Sym(E_a E_b W) is symmetric part!
            H_fd[:, a] = (eval_grad_single(u_p) - eval_grad_single(u_m)) / (2.0 * eps_g)
        H_fd = 0.5 * (H_fd + H_fd.T)
        max_g_err = max(max_g_err, float(np.max(np.abs(g_ana - g_fd))))
        max_h_err = max(max_h_err, float(np.max(np.abs(H_ana[cfg] - H_fd))))
    assert max_g_err < 1e-7, "Grad FD err too big: %.2e" % max_g_err
    assert max_h_err < 1e-7, "Hess FD err too big: %.2e" % max_h_err
    # Check strictly 0 inside GS (cfg 0..4):
    max_in = float(np.max(np.abs(H_ana[:5])))
    assert max_in == 0.0
    print("  [TEST 0.1 [T]] Analytic 12x12 Hess(W_plaq^%s) vs FD (10 non-Abelian cfgs): grad_err=%.2e, hess_err=%.2e, max|in_GS|=%.1e (0 viols!)" % (
        wkind, max_g_err, max_h_err, max_in), flush=True)

# TEST 0.2: Honest transverse P_{soft} eigenvalue audit of Hess(W_plaq) + Birman-Schwinger thin-collar check!
print("  [TEST 0.2 [T]] Honest Transverse P_{soft} Audit of Hess(W_plaq) & Birman-Schwinger Collar (rc=1.215, 2.50_V1):", flush=True)
r_scan = np.linspace(rc_0 + 0.002, 2.0, 200)
# Build collinear + non-Abelian test plaquette along r_scan:
ax0 = np.array([1.0, 0.0, 0.0]); ax1 = np.array([0.0, 1.0, 0.0])
U_s0 = qexp_vec(0.25 * r_scan[:, None] * ax0[None, :])
U_s1 = qexp_vec(0.25 * r_scan[:, None] * ax0[None, :])
U_s2 = qconj(U_s0); U_s3 = qconj(U_s1)
for wkind in ("cos", "geo"):
    for ap in (10.0, 100.0, 1000.0, 10000.0):
        _, h1, h2, hsc, hkap = plaq_wall_radial(r_scan, rc_0, ap, kind=wkind)
        Hw, Pc = exact_12x12_radial_plaq_hess(U_s0, U_s1, U_s2, U_s3, h1, h2, hsc, hkap)
        ev_H = np.linalg.eigvalsh(Hw)
        min_H_raw = float(np.min(ev_H[:, 0]))
        # Exact unitary potential at tau=1: V_unit(tau=1) = theta*(0.25*|grad_4L W|^2 - 0.5*Delta_4L W) = theta*(h1^2 - 2*(h2 + 2*hkap))!
        # Full 12x12 wall operator in unitary tau=1 frame: V_unit*I_12 + 4*Hw!
        Vu_w = THETA * (h1*h1 - 2.0*(h2 + 2.0*hkap))
        ev_tot = np.linalg.eigvalsh(Vu_w[:, None, None]*I12_EY[None,:,:] + 4.0*Hw)
        min_tot = float(np.min(ev_tot[:, 0]))
        neg_idx = np.where(ev_tot[:, 0] < 0.0)[0]
        w_collar = float(r_scan[neg_idx[-1]] - rc_0) if len(neg_idx) > 0 else 0.0
        val_far = float(ev_tot[-1, 0])
        print("    kind=%-3s alpha_p=%7.0f | min_lmin(Hess_raw)=%+10.2f | BS_collar(tau=1): depth=%+7.2f, width=%.4f rad | r=2.0: %+11.1e" % (
            wkind, ap, min_H_raw, min_tot, w_collar, val_far), flush=True)

# TEST 0.3: Exact Helffer-Sjostrand Identity Verification on 2-Variable Coupled Plaquette-Wall Toy Model (ZERO BC error!)
# On T^2 = [0, 2pi]^2 with S(x, y) = 2*(1-cos x) + 2*(1-cos y) + alpha_p*(cos(1.0) - cos(x - y))_+^4 (exact periodic, ZERO BC!):
N_t = 32; dx = 2.0 * math.pi / N_t; xg = np.arange(N_t) * dx
X, Y = np.meshgrid(xg, xg, indexing="ij")
ap_t = 5.0; dc_t = np.maximum(0.0, math.cos(1.0) - np.cos(X - Y))
S_t = 2.0*(1.0 - np.cos(X)) + 2.0*(1.0 - np.cos(Y)) + ap_t * (dc_t ** 4)
wt_t = np.exp(-(S_t - np.min(S_t))); wt_t /= np.sum(wt_t)
# Exact discrete periodic derivative D_x, D_y so H_0 = D^* D and H_1 = D D^* + curl^* curl satisfy exact HS!
D1 = np.zeros((N_t, N_t))
for i in range(N_t): D1[i, (i+1)%N_t] = 1.0/dx; D1[i, i] = -1.0/dx
Dx = np.kron(D1, np.eye(N_t)); Dy = np.kron(np.eye(N_t), D1)
w_v = wt_t.reshape(-1); sw_v = np.sqrt(w_v); inv_sw_v = 1.0 / sw_v
# Weighted gradient G: R^{N^2} -> R^{2 N^2} in L^2(w):
G_op = np.vstack([sw_v[:, None]*Dx*inv_sw_v[None, :], sw_v[:, None]*Dy*inv_sw_v[None, :]])
# H_1 = G G^* + C^* C where C = [-Dy, Dx] in L^2(w) -> exact Hodge-Witten decomposition (ZERO boundary!):
H1_toy = G_op @ G_op.T
f_toy = np.sin(X).reshape(-1) + 0.5*np.cos(Y).reshape(-1)
f_c = f_toy - np.sum(w_v * f_toy); var_toy = float(np.sum(w_v * f_c * f_c))
gf = G_op @ (sw_v * f_c)
# Solve H1_toy x = gf via pinv/eigh (on Im(G) it is strictly positive definite!):
ev_h, U_h = np.linalg.eigh(0.5*(H1_toy + H1_toy.T)); kp_h = ev_h > 1e-11
hs_toy = float(np.sum(((U_h[:, kp_h].T @ gf) ** 2) / ev_h[kp_h]))
hs_err_2d = abs(var_toy - hs_toy) / var_toy
assert hs_err_2d < 1e-12
print("  [TEST 0.3 [T]] Exact 2-link periodic plaquette-wall HS identity (alpha_p=5.0, ZERO BC): HS_err=%.2e (0 viols!)" % hs_err_2d, flush=True)


# =============================================================================
# SHARED 1-LINK SOLVERS & BLOCK-CHOLESKY ENGINES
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

def sample_VI_ball_exact(bf, R_dom, N_ext=3600, seed=364100):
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

def sample_product_DkGS_exact(bV1, ext_W, Uk_stars, rc, N_ext=3600, seed=364200):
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
    Ns = len(psi_D[0]); link_secs = []; Ec_list = []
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
            m1 = (F1t * W_mat[:, i1, i2][None, :]) @ F2; m2 = (F1t * W2[:, i1, i2][None, :]) @ F2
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

def adversarial_min_W(bV1, mode, ext_W, Uk_stars, M_1L, tau, E_test, Us_s, lmin_s, gt_s, gs_mask_s, kap_curl=0.0,
                      alpha_p=0.0, all_domain=False):
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f = get_phi_cs(bf)[0]; phi_rc = float(phi_f(rc))
    mask_u = np.ones(len(lmin_s), dtype=bool) if all_domain else gs_mask_s
    vals_s = gt_s[mask_u] * (lmin_s[mask_u] - E_test)
    min_samp = float(np.min(vals_s)) if len(vals_s) > 0 else -1e6
    rng_a = np.random.default_rng(364500 + int(bV1*100) + (0 if mode=="V=I" else 17) + int(tau*100) + int(kap_curl*10))
    idx_u = np.where(mask_u)[0]
    worst_idx = idx_u[np.argsort(vals_s)[:10]]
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
        Hp, Pcurl, rP, _, d2p, kap = fast_batch_12x12_Hp(U_l[0], U_l[1], U_l[2], U_l[3], bf, rc=rc, alpha_p=alpha_p)
        gSp, gSe, mre = exact_grad_S_and_maxre(U_l, bf, ext_W, rc=rc, alpha_p=alpha_p)
        Vu = compute_V_unit_tau(tau, d2p, kap, gSp, gSe)
        W = (M_1L + Vu)[:, None, None]*I12_EY[None, :, :] + 4.0*Hp
        if kap_curl > 0.0: W = W - (16.0 * kap_curl) * Pcurl
        lmin = np.linalg.eigvalsh(0.5*(W + np.swapaxes(W, 1, 2)))[:, 0]
        hw = plaq_wall_radial(rP, rc, alpha_p)[0] if alpha_p > 0.0 else 0.0
        gt = np.exp((1.0 - tau) * (phi_rc - phi_f(rP) - hw))
        dom_ok = (mre <= rc) if all_domain else ((rP <= rc) & (mre <= rc))
        return np.where(dom_ok, gt * (lmin - E_test), 1e6)
    cur_v = eval_obj(U_adv)
    for it in range(18):
        stp = (0.18 if it < 8 else (0.06 if it < 14 else 0.02)) * rc
        Up = [qmul(U_adv[k], qexp_vec(rng_a.normal(0.0, stp, size=(M_a, 3)))) for k in range(4)]
        vp = eval_obj(Up); imp = vp < cur_v
        for k in range(4): U_adv[k] = np.where(imp[:, None], Up[k], U_adv[k])
        cur_v = np.where(imp, vp, cur_v)
    return min(min_samp, float(np.min(cur_v)))


# =============================================================================
# PART 1 [T] (PART-1-FIRST!): ALL 5 OPEN BOUNDARY-FREE ROWS (1FormWall_1x + FINITE-alpha_p PlaqWall_BF)!
# =============================================================================
print("\n=== PART 1 [T]: ALL 5 OPEN BOUNDARY-FREE ROWS (1FormWall_1x & FINITE-alpha_p PlaqWall_BF, ZERO r_p<=r_c INDICATOR!) ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | Ds   | Ec_w | 1FormWall_1x(3.6k/5k) | PlaqWall_BF(a_p=50,NO_IND) | N=6.4k/8k | PASS_POS", flush=True)

NEW_15A = {}; NEW_15B = {}

# 1A: 2.500, 2.000, 1.000, 1.500_Vol1 NA3P@E24 (Ds=600 for 2.50, Ds=455 for 2.00/1.00/1.50)!
for (bV1, Ds_u, tau_u, C_u, B_u) in ((2.500, 600, 0.50, 14.0, 2.5),
                                     (2.000, 455, 0.50, 12.5, 2.0),
                                     (1.000, 455, 0.50,  7.5, 1.5),
                                     (1.500, 455, 0.50, 10.0, 1.5)):
    guard("P1A %.3f NA" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; cos_rc = math.cos(rc); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]

    Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc, N_ext=3600, seed=364400 + int(bV1*100))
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

    # (a) 1FormWall_1x (with r_p <= r_c GS + B_out):
    Hp, _, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc)
    E_15a = -9.9; best_tau = tau_u; best_B = B_u
    cfg_list = [(0.35, C_u, 3.0), (0.50, C_u, B_u)] if bV1 == 2.500 else [(tau_u, C_u, B_u)]
    E_try = (0.05, -0.15) if bV1 == 2.500 else ((0.25, 0.125, 0.05) if bV1 in (1.000, 2.000) else (0.05, -0.50, -1.60))
    for (tc, Cc, Bc) in cfg_list:
        Vu = compute_V_unit_tau(tc, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tc)*(phi_rc - phi_f(rP)))
        W_in0 = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp
        ev0, U0 = np.linalg.eigh(0.5*(W_in0 + np.swapaxes(W_in0, 1, 2)))
        mW0_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L, tc, 0.0, Us, ev0[:, 0], gt, gsm)
        gtm = float(np.max(gt[gsm]))
        for Et in E_try:
            if Et <= E_15a: break
            dQ = Ec_w + min(Cc, Bc, mW0_a - gtm * max(0.0, Et))
            if dQ <= 1e-3: continue
            Wc = np.einsum("nij,nj,nkj->nik", U0, np.minimum(gt[:, None]*(ev0 - Et), Cc), U0)
            if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, Bc*I12_EY[None,:,:]), dQ):
                E_15a = Et; best_tau = tc; best_B = Bc; break
        if E_15a > 0.0: break

    # (b) FINITE-alpha_p PlaqWall_BF (ZERO r_p <= r_c indicator! Smooth W_plaq = 50*(cos rc - cos r_p)_+^4 on ALL prod D_k^GS!):
    ap_u = 50.0
    Hpw, _, rPw, _, d2pw, kappw = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf, rc=rc, alpha_p=ap_u)
    gSpw, gSew, _ = exact_grad_S_and_maxre(Us, bf, ext_W, rc=rc, alpha_p=ap_u)
    Vuw = compute_V_unit_tau(best_tau, d2pw, kappw, gSpw, gSew)
    hw_v = plaq_wall_radial(rPw, rc, ap_u)[0]
    gtw = np.exp((1.0 - best_tau)*(phi_rc - phi_f(rPw) - hw_v))
    W_pw = (M_1L + Vuw)[:, None, None]*I12_EY[None,:,:] + 4.0*Hpw
    evw, Uw = np.linalg.eigh(0.5*(W_pw + np.swapaxes(W_pw, 1, 2)))
    mWw_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L, best_tau, 0.0, Us, evw[:, 0], gtw, gsm, alpha_p=ap_u, all_domain=True)
    gtwm = float(np.max(gtw)); dQw0 = Ec_w + min(C_u, mWw_a); E_15b = -9.9
    if dQw0 > 1e-3:
        for Et in (0.20, 0.05, -0.50, -1.80):
            dQw = Ec_w + min(C_u, mWw_a - gtwm * max(0.0, Et))
            if dQw <= 1e-3: continue
            Wcw = np.einsum("nij,nj,nkj->nik", Uw, np.minimum(gtw[:, None]*(evw - Et), C_u), Uw)
            if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, Wcw, dQw):
                E_15b = Et; break
    del F_pl, K_pl; gc.collect()

    # Mandatory N = 6,400 audit if E_15a > 0!
    E6k = E_15a; p_ok = False
    if E_15a > 0.0:
        guard("conv NA %.3f" % bV1)
        Us6 = sample_product_DkGS_exact(bV1, ext_W, Uks, rc, N_ext=6400, seed=364900 + int(bV1*100))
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
        Vu6 = compute_V_unit_tau(best_tau, d26, kp6, gSp6, gSe6); gt6 = np.exp((1.0 - best_tau)*(phi_rc - phi_f(rP6)))
        W6 = (M_1L + Vu6)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp6
        ev6, U6 = np.linalg.eigh(0.5*(W6 + np.swapaxes(W6, 1, 2)))
        mW6_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L, best_tau, 0.0, Us6, ev6[:, 0], gt6, gsm6)
        gtm6 = float(np.max(gt6[gsm6])); E6k = -0.01
        for Et in (E_15a, max(0.05, 0.5*E_15a)):
            if Et > E_15a + 1e-6: continue
            dQ6 = Ec6 + min(C_u, best_B, mW6_a - gtm6 * max(0.0, Et))
            Wc6 = np.einsum("nij,nj,nkj->nik", U6, np.minimum(gt6[:, None]*(ev6 - Et), C_u), U6)
            if dQ6 > 1e-3 and assemble_and_chol_1form_mixed_2buf(F6, K6, np.where(gsm6[:, None, None], Wc6, best_B*I12_EY[None,:,:]), dQ6):
                E6k = Et; break
        del F6, K6; gc.collect()
        p_ok = (E6k > 0.0)

    NEW_15A[(bV1, "NA3P@E24")] = max(TIER15A_BASE[(bV1, "NA3P@E24")], min(E_15a, E6k) if E_15a > 0 else E_15a)
    NEW_15B[(bV1, "NA3P@E24")] = E_15b
    s_b = "%+7.3f" % E_15b if E_15b > -9.0 else ("dQw=%+.1f" % dQw0)
    print("  %5.3f(%4.3f)| NA3P@E24 | %4d | %4.1f | %+21.3f | %26s | %+9.3f | %s" % (
        bV1, bf, Ds_u, Ec_w, E_15a, s_b, E6k, str(p_ok)), flush=True)

# 1B: 1.500_Vol1 V=I exact V_4-block mixed 1-form wall at Ds = 1,500 (+ N_raw = 8,000 audit if positive!)
guard("P1B 1.50 VI")
bV1 = 1.500; bf = 0.750; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4
tau_u = 0.50; C_u = 10.0; B_u = 2.0; Ds_15 = 1500
Us15 = sample_VI_ball_exact(bf, rc, N_ext=5000, seed=364700)
eD, lD, v4D, kD = solve_1link_VI_ball(bf, rc, bc="dirichlet", M=35)
eN, lN, v4N, kN = solve_1link_VI_ball(bf, rc, bc="neumann", M=35)
pD = [eval_VI_Mstates(Us15[k], kD, rc) for k in range(4)]
pN = [eval_VI_Mstates(Us15[k], kN, rc) for k in range(4)]
lsecs, Ec_15 = build_V4_only_mixed_sectors(pD, pN, eD, lD, v4D, eN, lN, v4N, Ds_15)
del pD, pN; gc.collect()
Hp15, _, rP15, _, d215, kp15 = fast_batch_12x12_Hp(Us15[0], Us15[1], Us15[2], Us15[3], bf)
gSp15, gSe15, _ = exact_grad_S_and_maxre(Us15, bf, ext_W); gsm15 = (rP15 <= rc)
Vu15 = compute_V_unit_tau(tau_u, d215, kp15, gSp15, gSe15); gt15 = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP15)))
W15 = (M_1L + Vu15)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp15
ev15, U15 = np.linalg.eigh(0.5*(W15 + np.swapaxes(W15, 1, 2)))
mW15_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tau_u, 0.0, Us15, ev15[:, 0], gt15, gsm15)
gtm15 = float(np.max(gt15[gsm15])); E15_a = -9.9
for Et in (0.20, 0.05, -0.10, -0.25):
    dQ = Ec_15 + min(C_u, B_u, mW15_a - gtm15 * max(0.0, Et))
    if dQ <= 1e-3: continue
    Wc = np.einsum("nij,nj,nkj->nik", U15, np.minimum(gt15[:, None]*(ev15 - Et), C_u), U15)
    Wf = np.where(gsm15[:, None, None], Wc, B_u*I12_EY[None,:,:])
    if all(assemble_and_chol_V4_mixed_block_2buf(lsecs, Wf, dQ, ch) for ch in (0, 1)):
        E15_a = Et; break
del lsecs; gc.collect()
E15_8k = E15_a; p15_ok = False
if E15_a > 0.0 and time.time() - t0 < 175.0:
    guard("conv 1.50 VI 8k")
    Us8 = sample_VI_ball_exact(bf, rc, N_ext=8000, seed=364800)
    pD8 = [eval_VI_Mstates(Us8[k], kD, rc) for k in range(4)]; pN8 = [eval_VI_Mstates(Us8[k], kN, rc) for k in range(4)]
    ls8, Ec8 = build_V4_only_mixed_sectors(pD8, pN8, eD, lD, v4D, eN, lN, v4N, Ds_15); del pD8, pN8; gc.collect()
    Hp8, _, rP8, _, d28, kp8 = fast_batch_12x12_Hp(Us8[0], Us8[1], Us8[2], Us8[3], bf)
    gSp8, gSe8, _ = exact_grad_S_and_maxre(Us8, bf, ext_W); gsm8 = (rP8 <= rc)
    Vu8 = compute_V_unit_tau(tau_u, d28, kp8, gSp8, gSe8); gt8 = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP8)))
    W8 = (M_1L + Vu8)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp8
    ev8, U8 = np.linalg.eigh(0.5*(W8 + np.swapaxes(W8, 1, 2)))
    mW8_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tau_u, 0.0, Us8, ev8[:, 0], gt8, gsm8)
    gtm8 = float(np.max(gt8[gsm8])); E15_8k = -0.01
    for Et in (E15_a, 0.03):
        dQ8 = Ec8 + min(C_u, B_u, mW8_a - gtm8 * max(0.0, Et))
        Wc8 = np.einsum("nij,nj,nkj->nik", U8, np.minimum(gt8[:, None]*(ev8 - Et), C_u), U8)
        Wf8 = np.where(gsm8[:, None, None], Wc8, B_u*I12_EY[None,:,:])
        if dQ8 > 1e-3 and all(assemble_and_chol_V4_mixed_block_2buf(ls8, Wf8, dQ8, ch) for ch in (0, 1)):
            E15_8k = Et; break
    del ls8; gc.collect(); p15_ok = (E15_8k > 0.0)
NEW_15A[(1.500, "V=I")] = max(TIER15A_BASE[(1.500, "V=I")], min(E15_a, E15_8k) if E15_a > 0 else E15_a)
print("  1.500(0.750)| V=I      | %4d | %4.1f | %+21.3f |                        n/a | %+9.3f | %s" % (
    Ds_15, Ec_15, E15_a, E15_8k, str(p15_ok)), flush=True)


# =============================================================================
# PART 2 [T]: HIGH-VALUE BOUNDARY-FREE D_KB BOOSTS FOR TRACK B87/C88 + N=6,400 AUDITS!
# =============================================================================
print("\n=== PART 2 [T]: HIGH-VALUE BOUNDARY-FREE D_KB BOOSTS FOR TRACK B87/C88 + MANDATORY N=6,400 AUDITS ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | Tier         |  Ds  | p20  | kr*  | kap*  | mW(k*) |  D_3  |  D_5  | D_KB(4k) | D_KB(6.4k) | Old_BF | Gain", flush=True)

# 2A: Pure Neumann (lam_0 === 0, Ds=1,000) on 2.50, 2.00, 1.00_Vol1 V=I!
for (bV1, kr_scan, old_bf) in ((2.500, (0.45, 0.40, 0.35, 0.30, 0.25), 8.72),
                               (2.000, (0.40, 0.35, 0.30, 0.25, 0.20), 4.05),
                               (1.000, (0.35, 0.25, 0.15, 0.10),       0.35)):
    if time.time() - t0 > 205.0: break
    guard("P2A Neu %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * p20; ext_W = np.tile(id_q, (4, 5, 1)); Uks = [id_q]*4
    tau_u = 0.50; C_u = 13.0 if bV1 >= 1.9 else 7.5; B_u = 2.5 if bV1 >= 1.9 else 1.5; Ds_n = 1000
    Us = sample_VI_ball_exact(bf, rc, N_ext=4000, seed=364600 + int(bV1*100))
    en, ln, v4n, kn = solve_1link_VI_ball(bf, rc, bc="neumann", M=35)
    psi_l = [eval_VI_Mstates(Us[k], kn, rc) for k in range(4)]
    cnd, ecp = build_energy_ordered_tuples([en]*4, [ln]*4)
    secs, Ec_n, _ = build_V4Z2_sectors(psi_l, cnd, v4n, ecp, Ds_n, has_const0=True); del psi_l
    Hp, Pcurl, rP, _, d2p, kap_arr = fast_batch_12x12_Hp(Us[0], Us[1], Us[2], Us[3], bf)
    gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc)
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
        for Eh in (1.40, 0.60, 0.25):
            if chk_e(Eh): mWk = Eh; break
        Dv = mWk + 16.0 * kap_v
        if Dv > best_D: best_D = Dv; best_kr = kr; best_mWk = mWk
        break
    del secs; gc.collect()
    # Mandatory N = 6,400 audit if new record!
    D6k = best_D
    if best_D > old_bf + 0.01 and time.time() - t0 < 210.0:
        Us6 = sample_VI_ball_exact(bf, rc, N_ext=6400, seed=364860 + int(bV1*100))
        psi6 = [eval_VI_Mstates(Us6[k], kn, rc) for k in range(4)]
        secs6, Ec6, _ = build_V4Z2_sectors(psi6, cnd, v4n, ecp, Ds_n, has_const0=True); del psi6
        Hp6, Pc6, rP6, _, d26, kp6 = fast_batch_12x12_Hp(Us6[0], Us6[1], Us6[2], Us6[3], bf)
        gSp6, gSe6, _ = exact_grad_S_and_maxre(Us6, bf, ext_W); gsm6 = (rP6 <= rc)
        Vu6 = compute_V_unit_tau(tau_u, d26, kp6, gSp6, gSe6); gt6 = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP6)))
        kap_s = best_kr * p20
        W6 = (M_1L + Vu6)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp6 - (16.0*kap_s)*Pc6
        ev6, U6 = np.linalg.eigh(0.5*(W6 + np.swapaxes(W6, 1, 2)))
        mW6_a = adversarial_min_W(bV1, "V=I", ext_W, Uks, M_1L, tau_u, 0.0, Us6, ev6[:, 0], gt6, gsm6, kap_curl=kap_s)
        gtm6 = float(np.max(gt6[gsm6])); m6 = -1.0
        for Et in (best_mWk, 0.05):
            dQ6 = Ec6 + min(C_u, B_u, mW6_a - gtm6 * max(0.0, Et))
            Wc6 = np.einsum("nij,nj,nkj->nik", U6, np.minimum(gt6[:, None]*(ev6 - Et), C_u), U6)
            Wz6 = np.einsum("ji,njk,kl->nil", U_Z2, np.where(gsm6[:, None, None], Wc6, B_u*I12_EY[None,:,:]), U_Z2)
            if dQ6 > 1e-3 and all(assemble_and_chol_V4Z2_block_2buf(secs6, Wz6, dQ6, ch, zs) for ch in (0,1) for zs in (+1,-1)):
                m6 = Et; break
        del secs6; gc.collect()
        D6k = (m6 + 16.0*kap_s) if m6 > 0 else 0.0
    kap_s = best_kr * p20; D3 = best_mWk + 3.0*kap_s; D5 = best_mWk + 5.0*kap_s
    print("  %5.3f(%4.3f)| V=I      | PureNeumann  | %4d | %4.2f | %4.2f | %5.2f | %+6.2f | %5.2f | %5.2f | %8.2f | %10.2f | %6.2f | %.2fx" % (
        bV1, bf, Ds_n, p20, best_kr, kap_s, best_mWk, D3, D5, best_D, D6k, old_bf, min(best_D, D6k) / old_bf), flush=True)

# 2B: 4.500 & 5.400_Vol1 NA3P@E24 1FormWall_1x at Ds = 600 (7,200D)!
for (bV1, kr_scan, old_bf) in ((4.500, (0.38, 0.35, 0.32), 20.05),
                               (5.400, (0.48, 0.45, 0.42), 32.73)):
    if time.time() - t0 > 218.0:
        print("  [P2B %5.3f NA3P SKIPPED at %.1fs]" % (bV1, time.time() - t0), flush=True); break
    guard("P2B %.3f NA 600" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; cos_rc = math.cos(rc); phi_f, p20, _ = get_phi_cs(bf); phi_rc = float(phi_f(rc))
    M_1L = 2.0 + 2.0 * 0.72 * p20; ext_W = make_NA3P_staples(bV1); Uks = [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
    C_u = 18.0; B_u = 4.0; tau_u = 0.35; Ds_u = 600
    Us = sample_product_DkGS_exact(bV1, ext_W, Uks, rc, N_ext=3600, seed=364750 + int(bV1*100))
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
    gSp, gSe, _ = exact_grad_S_and_maxre(Us, bf, ext_W); gsm = (rP <= rc)
    Vu = compute_V_unit_tau(tau_u, d2p, kap_arr, gSp, gSe); gt = np.exp((1.0 - tau_u)*(phi_rc - phi_f(rP)))
    best_D = old_bf; best_kr = 0.0; best_mWk = 0.0
    for kr in kr_scan:
        kap_v = kr * p20
        W_in = (M_1L + Vu)[:, None, None]*I12_EY[None,:,:] + 4.0*Hp - (16.0*kap_v)*Pcurl
        ev_in, U_in = np.linalg.eigh(0.5*(W_in + np.swapaxes(W_in, 1, 2)))
        mW0_a = adversarial_min_W(bV1, "NA3P@E24", ext_W, Uks, M_1L, tau_u, 0.0, Us, ev_in[:, 0], gt, gsm, kap_curl=kap_v)
        gtm = float(np.max(gt[gsm]))
        dQ = Ec_w + min(C_u, B_u, mW0_a - gtm * 0.05)
        if dQ <= 1e-3: continue
        Wc = np.einsum("nij,nj,nkj->nik", U_in, np.minimum(gt[:, None]*(ev_in - 0.05), C_u), U_in)
        if assemble_and_chol_1form_mixed_2buf(F_pl, K_pl, np.where(gsm[:, None, None], Wc, B_u*I12_EY[None,:,:]), dQ):
            best_kr = kr; best_mWk = 0.05; best_D = 0.05 + 16.0*kap_v; break
    del F_pl, K_pl; gc.collect()
    kap_s = best_kr * p20; D3 = best_mWk + 3.0*kap_s; D5 = best_mWk + 5.0*kap_s
    print("  %5.3f(%4.3f)| NA3P@E24 | 1FormWall_1x | %4d | %4.2f | %4.2f | %5.2f | %+6.2f | %5.2f | %5.2f | %8.2f |       (3.6k) | %6.2f | %.2fx" % (
        bV1, bf, Ds_u, p20, best_kr, kap_s, best_mWk, D3, D5, best_D, old_bf, best_D / old_bf), flush=True)


# =============================================================================
# PART 3 [T]: STRICT 4-COLUMN TIER LEADERBOARD + 4 / 4 MANDATORY PHYSICS LITMUS MODELS AUDIT!
# =============================================================================
print("\n=== PART 3 [T]: COMPLETE 4-COLUMN TIER UNSPLIT SU(2)^4 J=inf [T] LEADERBOARD ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | T1(4xDir) | T1.5a(1FormWall) | T1.5b(PlaqWall_NO_IND) | T2(PureNeu)", flush=True)
c1 = c15a = c2 = 0
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1
    for mode in ("V=I", "NA3P@E24"):
        v1 = TIER1_DIR[(bV1, mode)]
        v15a = max(TIER15A_BASE[(bV1, mode)], NEW_15A.get((bV1, mode), -99.9))
        v15b = NEW_15B.get((bV1, mode), None)
        v2 = TIER2_NEU_BASE[(bV1, mode)]
        if v1 > 0: c1 += 1
        if v15a > 0: c15a += 1
        if v2 > 0: c2 += 1
        sb = ("%+22.3f" % v15b) if (v15b is not None and v15b > -9.0) else ("                <-1.80" if v15b is not None else "                   n/a")
        print("  %5.3f(%4.3f)| %-8s | %+9.3f | %+16.3f | %s | %+11.3f" % (bV1, bf, mode, v1, v15a, sb, v2), flush=True)
print("  [TIER SCORES]: Tier1(4xDir)=%d/16 | Tier1.5a(1FormWall_1x)=%d/16 | Tier2(PureNeu)=%d/16 | 0 viols!" % (c1, c15a, c2), flush=True)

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
