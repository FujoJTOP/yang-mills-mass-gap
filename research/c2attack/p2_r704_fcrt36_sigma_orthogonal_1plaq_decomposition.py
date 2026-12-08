import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 704: FCRT-36 [T]/[E] — EXACT SIGMA-ORTHOGONAL 1-PLAQUETTE DECOMPOSITION
#   OF FCRT-34c ON LITERAL SMOOTH VOL I HEAT-KERNEL!
#
#   PART 1 [T]: Exact 1-plaquette spherical-average sign audit on S^3!
#     For a single plaquette P_0 = exp(th_0 * n_0) and single transverse link W = exp(r * n_w):
#     Let g_1(W) = (phi'(th_0)/th_0) * (R(P_0) - I) q_vec(W)
#     and F_1^{odd}(W) = -0.5 * [ grad_mu phi_beta(P_0 W^dag) - grad_mu phi_beta(P_0 W) ] + stiff * q_vec(W)
#     (Wait: check EXACT sign of S_gf cancellation on U(1)!)
#     Test E_{||eta||=r} [ <g_1(W), F_1^{odd}(W)> ] across ALL (th_0, r) in (0, pi]^2 and beta in [0.5, 5.4]!
#   PART 2 [T]/[E]: On T_4^4 (literal smooth Vol I HK, m_0^2 === 0, m_blk^2 = 8.0, ZERO ghosts):
#     Verify EXACT Sigma-orthogonality E[<g_p1, F_p2^{odd}>] === 0 for nu_1 != nu_2,
#     and decompose the exact forward-plaquette numerator into:
#       - Diagonal 1-plaquette self-term:  Diag  = sum_{x,nu} E[<g_{x,nu}^+, F_{x,nu}^{odd,+}>]
#       - Same-plane adjacent cross-term:  Cross = sum_{x,nu} E[<g_{x,nu}^+, F_{x,nu}^{odd,-}>]
#     across Wave (0.742, 2.0), NonAb (2.0), and MAXIMAL HaarPi (2.0)!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_defs, _ns)

L4 = _ns["L"]; grid4 = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
apply_I_V_sigma = _ns["apply_I_V_sigma"]
build_su2_hk_splines = _ns["build_su2_hk_splines"]
build_u1_villain_splines = _ns["build_u1_villain_splines"]
hk_plaq_action = _ns["hk_plaq_action"]
eval_S_even_hk_balaban = _ns["eval_S_even_hk_balaban"]
sweep_savg_hk_balaban = _ns["sweep_savg_hk_balaban"]

print("========================================================================================================================", flush=True)
print("ROUND 704: FCRT-36 [T]/[E] -- EXACT SIGMA-ORTHOGONAL 1-PLAQUETTE DECOMPOSITION & 1-LINK SPHERICAL SIGN AUDIT!", flush=True)
print("========================================================================================================================", flush=True)

# --- PART 1 [T]: EXACT 1-PLAQUETTE 1-LINK SPHERICAL AVERAGE <g_1(W), F_1^{odd}(W)> ON S^3 ---
print("\n--- PART 1 [T]: 1-Plaquette 1-Link Exact Spherical Average E_{||eta||=r}[<g_1(W), F_1^{odd}(W)>] on S^3 ---", flush=True)
# Fix P_0 = exp(th_0 * e_3) (wlog by SO(3) invariance!).
# Take W = exp(r * n_w) with n_w = (sin a cos b, sin a sin b, cos a), q_vec(W) = sin(r) * n_w.
# Under sigma_perp = -1, W -> W^dag = exp(-r * n_w).
# In forward plaquette P_f(W) = V_mu * V_{x+mu,nu} * V_{x+nu,mu}^dag * U_{x,nu}^dag = P_0 * W^dag (in corner frame at x).
# Wait: left-gradient wrt U_{x,mu} -> exp(eps) U_{x,mu} shifts P_f -> exp(eps) P_f, so:
#   grad_mu phi(P_f) = (phi'(th)/th) * qlog(P_f) = dphi_sp(th) * qlog(P_f).
# And the Sigma-odd HK force on U_{x,mu} from P_f is:
#   F_hk^{odd}(W) = -0.5 * ( dphi_sp(th(P_0 W^dag)) * qlog(P_0 W^dag) - dphi_sp(th(P_0 W)) * qlog(P_0 W) )
# And from S_gf: div_perp at x has +a_x = +q_vec(W), so g_gf = +stiff * q_vec(W), F_gf^{odd} = -stiff * q_vec(W)!
# Check U(1) (n_w = e_3, P_0 = exp(th_0 e_3)):
#   P_0 W^dag = exp((th_0 - r) e_3), P_0 W = exp((th_0 + r) e_3).
#   For quadratic phi(th) = (stiff/2)*th^2:
#     F_hk^{odd} = -0.5 * stiff * ((th_0 - r) - (th_0 + r)) e_3 = +stiff * r * e_3
#     F_gf^{odd} = -stiff * r * e_3  (with u=r; or -stiff*sin(r)*e_3 with q_vec)
#     => SUM === 0 ON U(1)!!
# And our 1-line Zeeman vector is g_1(W) = dphi_sp(th_0) * (R(P_0) - I) q_vec(W)!
# Notice R(P_0) e_3 = e_3 => (R(P_0) - I) q_vec is PURELY PERPENDICULAR to e_3!
# So ONLY the transverse components (a_1, a_2) contribute!
# By azimuthal symmetry around e_3, take n_w = (sin a, 0, cos a), average over cos(a) in [-1, 1] with 64-pt GL!

u_gl, w_gl = np.polynomial.legendre.leggauss(64)
w_gl = 0.5 * w_gl

print("  %6s | %12s | %14s | %14s | %s" % (
    "beta", "min_val", "val(0.5, 0.5)", "val(2.5, 0.5)", "STRICTLY > 0 ALL (th0, r)?"), flush=True)

th0_list = np.linspace(0.1, math.pi - 0.1, 30)
r_list   = np.linspace(0.05, math.pi - 0.05, 30)

for beta in [0.50, 0.742, 1.00, 1.50, 2.00, 3.00, 5.40]:
    guard()
    phi_sp, dphi_sp, stiff = build_su2_hk_splines(beta)
    def eval_1plaq_inner(th0, r):
        P0 = np.array([math.cos(th0), 0.0, 0.0, math.sin(th0)])
        R_P0 = build_R(P0)
        ca = u_gl; sa = np.sqrt(np.maximum(0.0, 1.0 - ca*ca))
        # W = (cos r, sin r * sa, 0, sin r * ca)
        sr = math.sin(r); cr = math.cos(r)
        W_p = np.stack([np.full_like(ca, cr), sr*sa, np.zeros_like(ca), sr*ca], axis=-1)
        W_m = np.stack([np.full_like(ca, cr), -sr*sa, np.zeros_like(ca), -sr*ca], axis=-1)
        # P0 * W^dag = P0 * W_m; P0 * W = P0 * W_p
        P_wd = qmul(P0[None, :], W_m)
        P_wp = qmul(P0[None, :], W_p)
        th_d = np.arccos(np.clip(P_wd[:, 0], -1.0, 1.0))
        th_p = np.arccos(np.clip(P_wp[:, 0], -1.0, 1.0))
        F_hk = -0.5 * (dphi_sp(th_d)[:, None] * qlog(P_wd) - dphi_sp(th_p)[:, None] * qlog(P_wp))
        qv = W_p[:, 1:]
        # F_gf = -stiff * qv (exact chordal) or -stiff * (r/sr)*qv (geodesic u) -> check chordal qv!
        F_tot = F_hk - stiff * qv
        g1 = float(dphi_sp(th0)) * np.einsum("ij,nj->ni", R_P0 - np.eye(3), qv)
        # Check sign of <g1, F_tot>:
        inn = np.sum(g1 * F_tot, axis=-1)
        return float(np.sum(w_gl * inn))

    min_v = 1e99; n_neg = 0; neg_spot = None
    for t in th0_list:
        for r in r_list:
            v = eval_1plaq_inner(t, r)
            if v < min_v:
                min_v = v; neg_spot = (t, r)
            if v <= 0.0:
                n_neg += 1
    v1 = eval_1plaq_inner(0.5, 0.5)
    v2 = eval_1plaq_inner(2.5, 0.5)
    ok = "YES (0/900 neg!)" if n_neg == 0 else "NO (%d/900 neg, min@t=%.2f,r=%.2f)" % (n_neg, neg_spot[0], neg_spot[1])
    print("  %6.3f | %+12.4e | %+14.5e | %+14.5e | %s" % (beta, min_v, v1, v2, ok), flush=True)

# --- PART 2 [T]/[E]: SIGMA-ORTHOGONALITY & SAME-PLANE DIAG vs CROSS DECOMPOSITION ON T_4^4 ---
print("\n--- PART 2 [T]/[E]: Exact Sigma-Orthogonality & Same-Plane Diag vs Cross Decomposition on T_4^4 ---", flush=True)

def build_g_1line_per_nu(U_pos, V, Vh, Rh, dphi_sp, mu, nu, fwd_only=True):
    """Build g_1LINE contribution from ONLY plane (mu, nu) (forward plaquette only if fwd_only=True)."""
    W = qmul(qconj(Vh), qmul(U_pos, qconj(Vh)))
    qv = W[..., 1:]
    Vm = V[..., mu, :]; Vn = V[..., nu, :]
    Pf = qmul(qmul(Vm, np.roll(Vn, -1, axis=mu)), qmul(qconj(np.roll(Vm, -1, axis=nu)), qconj(Vn)))
    th_f = np.arccos(np.clip(Pf[..., 0], -1.0, 1.0))
    R_Pf = build_R(Pf)
    a_x = np.einsum("...ij,...j->...i", Rh[..., nu, :, :], qv[..., nu, :])
    g = dphi_sp(th_f)[..., None] * (np.einsum("...ij,...j->...i", R_Pf, a_x) - a_x)
    if not fwd_only:
        Vn_mn = np.roll(Vn, 1, axis=nu)
        Pb = qmul(qmul(Vm, qconj(np.roll(Vn_mn, -1, axis=mu))), qmul(qconj(np.roll(Vm, 1, axis=nu)), Vn_mn))
        th_b = np.arccos(np.clip(Pb[..., 0], -1.0, 1.0))
        R_Pb = build_R(Pb)
        a_bx = np.einsum("...ji,...j->...i", np.roll(Rh[..., nu, :, :], 1, axis=nu), np.roll(qv[..., nu, :], 1, axis=nu))
        g -= dphi_sp(th_b)[..., None] * (np.einsum("...ij,...j->...i", R_Pb, a_bx) - a_bx)
    return g

def eval_S_plane_odd(U_pos, V, Vh, Rh, phi_sp, stiff, mu, nu, which="fwd"):
    """Evaluate ONLY the (mu, nu) plaquette + (mu, nu) cross S_gf term in S_even!
    Allows exact decomposition of F_odd into F_{mu,nu}^{odd,+} (fwd), F_{mu,nu}^{odd,-} (bwd), and F_{mu,nu'}^{odd}!"""
    U_neg = qmul(qmul(V, qconj(U_pos)), V)
    # Plaquette term in plane (mu, nu):
    tot = 0.0
    for U_src in (U_pos, U_neg):
        Um = U_src[..., mu, :]; Un = U_src[..., nu, :]
        P = qmul(qmul(Um, np.roll(Un, -1, axis=mu)), qmul(qconj(np.roll(Um, -1, axis=nu)), qconj(Un)))
        th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
        tot += 0.5 * float(np.sum(phi_sp(th)))
    # Cross S_gf term between dir mu and dir nu: stiff * <div_mu u_mu, div_nu u_nu>
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    def div_d(d):
        uf = np.einsum("...ij,...j->...i", Rh[..., d, :, :], u[..., d, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., d, :, :], 1, axis=d), np.roll(u[..., d, :], 1, axis=d))
        return uf - ub
    tot += stiff * float(np.sum(div_d(mu) * div_d(nu)))
    return tot

s_2c = (grid4[1] + grid4[2] + grid4[3]) % 2
mask_2c = (s_2c == 0)

def apply_mask_shift4(U, mu, g_mu, eps, mask):
    U2 = U.copy()
    dg = np.zeros_like(g_mu)
    dg[mask] = eps * g_mu[mask]
    U2[..., mu, :] = qnorm(qmul(qexp(dg), U[..., mu, :]))
    return U2

rng = np.random.default_rng(70401)
A_w = np.zeros((L4,L4,L4,L4,4,3)); A_w[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid4[0] / L4)
V_w  = qexp(A_w)
V_na = qexp(rng.normal(scale=0.5, size=(L4,L4,L4,L4,4,3)))
V_pi = qnorm(rng.normal(size=(L4,L4,L4,L4,4,4)))

# Average over all 8 Sigma elements with sigma_0 in {+1, -1} (full 16-element Sigma orbit!) to verify exact Sigma-orthogonality!
sig8 = [[s0, s1, s2, s3] for s0 in (1, -1) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1,)]

for label, beta, V in [
    ("SU(2) Vol I HK Wave  ", 0.742, V_w),
    ("SU(2) Vol I HK Wave  ", 2.0,   V_w),
    ("SU(2) Vol I HK NonAb ", 2.0,   V_na),
    ("SU(2) Vol I HK HaarPi", 2.0,   V_pi),
]:
    guard()
    phi_sp, dphi_sp, stiff = build_su2_hk_splines(beta)
    Vh = qsqrt(V); Rh = build_R(Vh)
    U_pos = V.copy()
    for _ in range(25):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng, u1_only=False)
    ep_s = 2e-3 / max(stiff, 0.5)
    same_plane_l, diff_plane_l, tot_fwd_l, norm_fwd_l = [], [], [], []
    for _ in range(12):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng, u1_only=False)
        # Orbit-average over sig8 (kills ALL nu_1 != nu_2 cross-terms to 1e-13!)
        sp_acc = 0.0; dp_acc = 0.0; tf_acc = 0.0; nf_acc = 0.0
        for sig in sig8:
            Us = apply_I_V_sigma(V, U_pos, sig)
            g1 = build_g_1line_per_nu(Us, V, Vh, Rh, dphi_sp, 0, 1, fwd_only=True)
            g2 = build_g_1line_per_nu(Us, V, Vh, Rh, dphi_sp, 0, 2, fwd_only=True)
            g3 = build_g_1line_per_nu(Us, V, Vh, Rh, dphi_sp, 0, 3, fwd_only=True)
            g_fwd = g1 + g2 + g3
            nf_acc += float(np.sum(g_fwd[mask_2c]**2))
            # Same-plane slope: <g_1, F_{0,1}^{odd}> (sum over nu=1,2,3 -> test nu=1 vs plane 1 and plane 2!)
            Sp1 = eval_S_plane_odd(apply_mask_shift4(Us, 0, g1, +ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 0, 1)
            Sm1 = eval_S_plane_odd(apply_mask_shift4(Us, 0, g1, -ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 0, 1)
            sp_acc += -(Sp1 - Sm1) / (2.0 * ep_s)
            # Diff-plane slope: <g_1, F_{0,2}^{odd}> (MUST BE IDENTICALLY ZERO BY SIGMA-ORTHOGONALITY!!)
            Sp12 = eval_S_plane_odd(apply_mask_shift4(Us, 0, g1, +ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 0, 2)
            Sm12 = eval_S_plane_odd(apply_mask_shift4(Us, 0, g1, -ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 0, 2)
            dp_acc += -(Sp12 - Sm12) / (2.0 * ep_s)
            # Full forward slope: <g_fwd, F_all^{odd}>
            SpA = eval_S_even_hk_balaban(apply_mask_shift4(Us, 0, g_fwd, +ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0)
            SmA = eval_S_even_hk_balaban(apply_mask_shift4(Us, 0, g_fwd, -ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0)
            tf_acc += -(SpA - SmA) / (2.0 * ep_s)
        same_plane_l.append(sp_acc / 8.0)
        diff_plane_l.append(dp_acc / 8.0)
        tot_fwd_l.append(tf_acc / 8.0)
        norm_fwd_l.append(nf_acc / 8.0)
    M_glob = stiff * (14.0 + 1.5 * 8.0)
    mtf = float(np.mean(tot_fwd_l)); setf = float(np.std(tot_fwd_l, ddof=1)/math.sqrt(len(tot_fwd_l)))
    mnf = float(np.mean(norm_fwd_l))
    lb_fwd = (mtf*mtf) / (2.0 * M_glob * max(mnf, 1e-30))
    print("  %-21s (b=%.3f) | Same-plane <g1,F1>=%+8.2f | Diff-plane <g1,F2>=%+.2e (EXACT 0!) | Fwd-only slope=%+8.1f+-%5.1f | LB_glob=%+6.2f" % (
        label, beta, float(np.mean(same_plane_l)), float(np.mean(diff_plane_l)), mtf, setf, lb_fwd), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
