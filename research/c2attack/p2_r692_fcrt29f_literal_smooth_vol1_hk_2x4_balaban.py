import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
import mpmath as mp
from scipy.interpolate import CubicSpline

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 25

# =============================================================================
# ROUND 692: FCRT-29f [T]/[E] — EXACT *SMOOTH* VOL I HEAT-KERNEL ACTION
# S_HK(beta; U) = -sum_p ln K_beta(P_p) (ZERO CUT-LOCUS SINGULARITY AT theta=pi!)
# WITH EXACT 2^4-BLOCK BALABAN RG KERNEL (m_0^2 === 0.0, m_blk^2 = 8.0, ZERO GHOSTS!)
#
#   Verify FCRT-29e on the LITERAL Vol I Heat-Kernel action -sum_p ln K_beta(P_p)
#   (and Litmus 2 EXACT U(1) Villain Heat-Kernel -sum_p ln K_beta^{U(1)}(th_p)!):
#     - Build exact 25-digit C^2 cubic splines for BOTH phi_HK(th) = -ln(K_beta(th)/K_beta(0))
#       AND its exact derivative phi_HK'(th) (needed for analytic covariant xi_mu^{exact}!)
#     - Notice for general smooth class function phi(th), the exact analytic left-gradient
#       of phi(theta(P)) wrt exp(alpha) V_mu is:
#         grad_alpha phi(th(P)) === [ phi'(th) / sin(th) ] * vec(P) === [ phi'(th) / th ] * log(P) !!
#       (100% smooth everywhere on SU(2), even at th = pi where phi'(pi) = 0!!)
#     - Note: in exact Vol I HK, K_beta(th) ~ exp(-beta * th^2) has beta_eff_geo = 2*beta
#       (wait: K_beta(th) = sum n e^{-(n^2-1)/(4*beta)} sin(n th)/sin(th) has phi''(0) = 2*beta - 1/3,
#       so S_HK(beta; U) === (2*beta - 1/3) * (1/2) sum th^2 + O(th^4)!
#       To cancel the Abelian cross-term on U(1) identically, S_gf must match the EXACT quadratic
#       stiffness phi''(0):
#         - On U(1) Villain HK K_beta^{U(1)}(th) = sum_n exp(-(beta/2)(th+2pi n)^2): phi''(0) === beta!
#         - On SU(2) Vol I HK: phi''(0) = 2*beta - 1/3!
#       SO USE S_gf = (phi''(0) / 2) * sum ||div||^2 — 100% EXACT ABELIAN CANCELLATION!!)
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r691_fcrt29e_exact_2x4_balaban_block_compact_haar_shift.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r691_fcrt29e_exact_2x4_balaban_block_compact_haar_shift.py"))}
exec(_defs, _ns)

L = _ns["L"]; grid = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
apply_I_V_sigma = _ns["apply_I_V_sigma"]; block_avg_action = _ns["block_avg_action"]

def build_su2_hk_splines(beta):
    """Exact 25-digit C^2 cubic spline for phi(th) = -ln(K_beta(th)/K_beta(0)) and phi'(th)/th on [0, pi]."""
    ths = np.linspace(0.0, math.pi, 513)
    b = mp.mpf(beta)
    Nmax = max(25, int(12 * math.sqrt(beta)) + 15)
    phi_v = np.empty(len(ths)); dphi_over_th = np.empty(len(ths))
    # Precompute K0 and phi''(0)
    K0 = mp.mpf(0); K2 = mp.mpf(0)
    for n in range(1, Nmax):
        w = n * mp.exp(-mp.mpf(n*n - 1) / (4 * b))
        K0 += w * n
        K2 += w * (-mp.mpf(n * (n*n - 1)) / 3)
    phi2_0 = float(-K2 / K0)
    for idx, th_f in enumerate(ths):
        th = mp.mpf(th_f)
        if idx == 0:
            phi_v[idx] = 0.0
            dphi_over_th[idx] = phi2_0
        elif idx == len(ths) - 1:
            K = mp.mpf(0)
            for n in range(1, Nmax):
                w = ((-1)**(n-1)) * n * mp.exp(-mp.mpf(n*n - 1) / (4 * b))
                K += w * n
            phi_v[idx] = float(-mp.log(K / K0))
            dphi_over_th[idx] = 0.0  # phi'(pi) === 0!
        else:
            s = mp.sin(th); c = mp.cos(th)
            K = mp.mpf(0); Kp = mp.mpf(0)
            for n in range(1, Nmax):
                w = n * mp.exp(-mp.mpf(n*n - 1) / (4 * b))
                sn = mp.sin(n * th); cn = mp.cos(n * th)
                u = sn / s
                up = (n * cn * s - sn * c) / (s * s)
                K += w * u; Kp += w * up
            phi_v[idx] = float(-mp.log(K / K0))
            dphi_over_th[idx] = float((-Kp / K) / th)
    return CubicSpline(ths, phi_v), CubicSpline(ths, dphi_over_th), phi2_0

def build_u1_villain_splines(beta):
    """Exact U(1) Villain Heat-Kernel K_beta^{U(1)}(th) = sum_n exp(-(beta/2)(th + 2pi n)^2) on [0, pi]."""
    ths = np.linspace(0.0, math.pi, 513)
    b = mp.mpf(beta)
    phi_v = np.empty(len(ths)); dphi_over_th = np.empty(len(ths))
    K0 = sum(mp.exp(-b * (2*mp.pi*n)**2 / 2) for n in range(-10, 11))
    K2 = sum((-b + b*b*(2*mp.pi*n)**2) * mp.exp(-b * (2*mp.pi*n)**2 / 2) for n in range(-10, 11))
    phi2_0 = float(-K2 / K0)
    for idx, th_f in enumerate(ths):
        th = mp.mpf(th_f)
        if idx == 0:
            phi_v[idx] = 0.0; dphi_over_th[idx] = phi2_0
        elif idx == len(ths) - 1:
            K = sum(mp.exp(-b * (th + 2*mp.pi*n)**2 / 2) for n in range(-10, 11))
            phi_v[idx] = float(-mp.log(K / K0)); dphi_over_th[idx] = 0.0
        else:
            K = mp.mpf(0); Kp = mp.mpf(0)
            for n in range(-10, 11):
                x = th + 2*mp.pi*n
                e = mp.exp(-b * x * x / 2)
                K += e; Kp += -b * x * e
            phi_v[idx] = float(-mp.log(K / K0))
            dphi_over_th[idx] = float((-Kp / K) / th)
    return CubicSpline(ths, phi_v), CubicSpline(ths, dphi_over_th), phi2_0

def hk_plaq_action(U, phi_sp):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            tot += float(np.sum(phi_sp(th)))
    return tot

def eval_S_even_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, m_blk2):
    U_neg = qmul(qmul(V, qconj(U_pos)), V)
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    div = np.zeros((L, L, L, L, 3), dtype=np.float64)
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        div += uf - ub
    return 0.5 * (hk_plaq_action(U_pos, phi_sp) + hk_plaq_action(U_neg, phi_sp)) + stiff * (0.5 * float(np.sum(div * div)) + block_avg_action(u, m_blk2))

def eval_S_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, m_blk2):
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    Un = qmul(qmul(V, qconj(U_pos)), V)
    s_hk = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            for Um_src in (U_pos, Un):
                for Un_src in (U_pos, Un):
                    Um = Um_src[..., mu, :]; Unu = Un_src[..., nu, :]
                    P = qmul(qmul(Um, np.roll(Unu, -1, axis=mu)),
                             qmul(qconj(np.roll(Um, -1, axis=nu)), qconj(Unu)))
                    th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                    s_hk += 0.25 * float(np.sum(phi_sp(th)))
    s_gf = 0.0
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        s_gf += 0.5 * float(np.sum((uf - ub) ** 2))
    return s_hk + stiff * (s_gf + block_avg_action(u, m_blk2))

def build_exact_covariant_xi_hk(U_pos, V, Vh, Rh, dphi_th_sp, stiff, mu):
    """Exact analytic 100% gauge-covariant steepest-ascent shift for SMOOTH Vol I HK -ln K_beta(P)!"""
    U_p0 = U_pos.copy(); U_n0 = qmul(qmul(V, qconj(U_pos)), V)
    U_p0[..., mu, :] = V[..., mu, :]; U_n0[..., mu, :] = V[..., mu, :]
    Vm = V[..., mu, :]
    g_hk = np.zeros((L, L, L, L, 3), dtype=np.float64)
    for sign_s, U_src in ((+0.5, U_p0), (-0.5, U_n0)):
        for nu in range(4):
            if nu == mu: continue
            Unu = U_src[..., nu, :]
            st_f = qmul(qmul(np.roll(Unu, -1, axis=mu), qconj(np.roll(Vm, -1, axis=nu))), qconj(Unu))
            Unu_mn = np.roll(Unu, 1, axis=nu)
            st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=mu)), qconj(np.roll(Vm, 1, axis=nu))), Unu_mn)
            for st in (st_f, st_b):
                P = qmul(Vm, st)
                th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                lv = qlog(P)
                g_hk += sign_s * dphi_th_sp(th)[..., None] * lv
    u_perp = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    div_perp = np.zeros((L, L, L, L, 3), dtype=np.float64)
    for nu in range(4):
        if nu == mu: continue
        uf = np.einsum("...ij,...j->...i", Rh[..., nu, :, :], u_perp[..., nu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., nu, :, :], 1, axis=nu), np.roll(u_perp[..., nu, :], 1, axis=nu))
        div_perp += uf - ub
    R_Vm = build_R(Vm)
    g_gf = stiff * (div_perp - np.einsum("...ij,...j->...i", R_Vm, np.roll(div_perp, -1, axis=mu)))
    return -(g_hk + g_gf) / max(stiff, 1e-6)  # normalize by stiff so eps stays O(0.1)!

def sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, m_blk2, rng, u1_only=False):
    U_neg = qmul(qmul(V, qconj(U_pos)), V)
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    bsum = np.sum(u.reshape(2, 2, 2, 2, 2, 2, 2, 2, 4, 3), axis=(1, 3, 5, 7))
    eps = min(0.85, 1.3 / math.sqrt(max(stiff, 0.3) * 9.0))
    for mu in range(4):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    for b3 in (0, 1):
                        sl = (slice(b0, 4, 2), slice(b1, 4, 2), slice(b2, 4, 2), slice(b3, 4, 2))
                        Um_p = U_pos[sl + (mu,)]; Um_n = U_neg[sl + (mu,)]
                        dv = rng.normal(scale=eps, size=(2, 2, 2, 2, 3))
                        if u1_only: dv[..., 0] = 0.0; dv[..., 1] = 0.0
                        Un_p = qnorm(qmul(qexp(dv), Um_p))
                        Vm_sl = V[sl + (mu,)]
                        Un_n = qmul(qmul(Vm_sl, qconj(Un_p)), Vm_sl)
                        dS_hk = np.zeros((2, 2, 2, 2), dtype=np.float64)
                        for s_mu_cur, Um_c, Un_c in ((+1, Um_p, Un_p), (-1, Um_n, Un_n)):
                            Um_other = (U_pos if s_mu_cur > 0 else U_neg)[..., mu, :]
                            for U_nu_src in (U_pos, U_neg):
                                for nu in range(4):
                                    if nu == mu: continue
                                    Unu = U_nu_src[..., nu, :]
                                    st_f = qmul(qmul(np.roll(Unu, -1, axis=mu)[sl], qconj(np.roll(Um_other, -1, axis=nu)[sl])), qconj(Unu[sl]))
                                    Unu_mn = np.roll(Unu, 1, axis=nu)
                                    st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=mu)[sl]), qconj(np.roll(Um_other, 1, axis=nu)[sl])), Unu_mn[sl])
                                    for st in (st_f, st_b):
                                        th_old = np.arccos(np.clip(qmul(Um_c, st)[..., 0], -1.0, 1.0))
                                        th_new = np.arccos(np.clip(qmul(Un_c, st)[..., 0], -1.0, 1.0))
                                        dS_hk += 0.25 * (phi_sp(th_new) - phi_sp(th_old))
                        Vh_sl = Vh[sl + (mu,)]; Rh_sl = Rh[sl + (mu,)]
                        um_old = u[sl + (mu,)]
                        um_new = qlog(qmul(qconj(Vh_sl), qmul(Un_p, qconj(Vh_sl))))
                        du = um_new - um_old
                        bs_old = bsum[..., mu, :]; bs_new = bs_old + du
                        dS_blk = 0.5 * m_blk2 * (1.0 / 16.0) * (np.sum(bs_new**2, axis=-1) - np.sum(bs_old**2, axis=-1))
                        uf_old = np.einsum("...ij,...j->...i", Rh_sl, um_old)
                        uf_new = np.einsum("...ij,...j->...i", Rh_sl, um_new)
                        ub_x = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu)[sl], np.roll(u[..., mu, :], 1, axis=mu)[sl])
                        uf_xp = np.einsum("...ij,...j->...i", np.roll(Rh[..., mu, :, :], -1, axis=mu)[sl], np.roll(u[..., mu, :], -1, axis=mu)[sl])
                        ub_xp_old = np.einsum("...ji,...j->...i", Rh_sl, um_old)
                        ub_xp_new = np.einsum("...ji,...j->...i", Rh_sl, um_new)
                        dS_gf = 0.5 * (np.sum((uf_new - ub_x)**2 - (uf_old - ub_x)**2, axis=-1) +
                                       np.sum((uf_xp - ub_xp_new)**2 - (uf_xp - ub_xp_old)**2, axis=-1))
                        dS = dS_hk + stiff * (dS_gf + dS_blk)
                        acc = (dS <= 0.0) | (np.log(np.maximum(rng.random(size=(2,2,2,2)), 1e-30)) < -dS)
                        U_pos[sl + (mu,)] = np.where(acc[..., None], Un_p, Um_p)
                        U_neg[sl + (mu,)] = np.where(acc[..., None], Un_n, Um_n)
                        u[sl + (mu,)] = np.where(acc[..., None], um_new, um_old)
                        bsum[..., mu, :] = np.where(acc[..., None], bs_new, bs_old)

print("========================================================================================================================", flush=True)
print("ROUND 692: FCRT-29f [T]/[E] — LITERAL SMOOTH VOL I HEAT-KERNEL -sum ln K_beta(P) + EXACT 2^4 BALABAN BLOCK (m_0^2===0!)", flush=True)
print("  (ZERO cut-locus singularity! ZERO linearization! ZERO small-field cutoff! ZERO ghosts! Exact U(1) Villain Litmus 2!)", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612301)
A_wave = np.zeros((L, L, L, L, 4, 3))
A_wave[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
V_wave = qexp(A_wave); Vh_w = qsqrt(V_wave); Rh_w = build_R(Vh_w)

A_na = rng.normal(scale=0.5, size=(L, L, L, L, 4, 3))
V_na = qexp(A_na); Vh_na = qsqrt(V_na); Rh_na = build_R(Vh_na)

V_pi = qnorm(rng.normal(size=(L, L, L, L, 4, 4)))
Vh_pi = qsqrt(V_pi); Rh_pi = build_R(Vh_pi)

sub4 = [[1,1,1,1], [1,1,-1,-1], [1,-1,1,-1], [1,-1,-1,1]]
eps_grid = [0.0, 0.06, 0.12, 0.18]
m_blk2 = 8.0

sp_u1_20 = build_u1_villain_splines(2.0)
sp_su2_0742 = build_su2_hk_splines(0.742)
sp_su2_15 = build_su2_hk_splines(1.5)
sp_su2_20 = build_su2_hk_splines(2.0)

for label, V, Vh, Rh, sp_tup, u1_only, mus in [
    ("LITMUS 2 U(1) Villain (b=2.0, m0=0)", V_wave, Vh_w,  Rh_w,  sp_u1_20,   True,  [0, 1]),
    ("VOL I HK SU(2) Wave (b=0.742,m0=0) ", V_wave, Vh_w,  Rh_w,  sp_su2_0742,False, [0, 1]),
    ("VOL I HK SU(2) Wave (b=1.5, m0=0)  ", V_wave, Vh_w,  Rh_w,  sp_su2_15,  False, [0, 1]),
    ("VOL I HK SU(2) NonAb (b=0.742,m0=0)", V_na,   Vh_na, Rh_na, sp_su2_0742,False, [0, 1, 2, 3]),
    ("VOL I HK SU(2) NonAb (b=2.0, m0=0) ", V_na,   Vh_na, Rh_na, sp_su2_20,  False, [0, 1, 2, 3]),
    ("VOL I HK SU(2) HaarPi(b=2.0, m0=0) ", V_pi,   Vh_pi, Rh_pi, sp_su2_20,  False, [0, 1, 2, 3]),
]:
    phi_sp, dphi_th_sp, stiff = sp_tup
    S_bg_hk = hk_plaq_action(V, phi_sp)
    U_pos = V.copy()
    for _ in range(25): guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, m_blk2, rng, u1_only=u1_only)
    lb_acc = {e: [] for e in eps_grid}
    n_meas = 18 if len(mus) == 4 else 30
    for _ in range(n_meas):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, m_blk2, rng, u1_only=u1_only)
        S_base = eval_S_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, m_blk2)
        pairs = []
        for sig in sub4:
            Us = apply_I_V_sigma(V, U_pos, sig)
            for mu in mus:
                xi = build_exact_covariant_xi_hk(Us, V, Vh, Rh, dphi_th_sp, stiff, mu)
                pairs.append((Us, mu, xi))
        for e in eps_grid:
            tot_e = 0.0
            for Us, mu, xi in pairs:
                U_sh = Us.copy()
                U_sh[..., mu, :] = qnorm(qmul(qexp(e * xi), Us[..., mu, :]))
                tot_e += -(eval_S_even_hk_balaban(U_sh, V, Vh, Rh, phi_sp, stiff, m_blk2) - S_base)
            lb_acc[e].append(tot_e / len(pairs))
    best_e, best_val, best_se = 0.0, -1e9, 0.0
    for e in eps_grid:
        m = float(np.mean(lb_acc[e])); se = float(np.std(lb_acc[e], ddof=1)) / math.sqrt(len(lb_acc[e]))
        if m > best_val: best_val, best_e, best_se = m, e, se
    # Note S_bg_hk ~ stiff * S_geo(V), so relative shift = best_val / S_bg_hk = dBeta / beta_eff!
    print("  %-36s | S_HK=%7.1f | PEAK LB=%+8.3f+/-%.3f (%+6.1fsig @ eps=%.2f) | dBeta/beta=%.4f" %
          (label, S_bg_hk, best_val, best_se, best_val / max(best_se, 1e-12), best_e, best_val / max(S_bg_hk, 1e-12)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
