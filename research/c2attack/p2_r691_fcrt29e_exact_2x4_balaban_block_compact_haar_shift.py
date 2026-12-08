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

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 691: FCRT-29e [T] — FIRST-EVER *EXACT 2^4-BLOCK BALABAN RG KERNEL*
# COMPACT SU(2)^E HAAR-SHIFT VARIATIONAL ANTI-SCREENING (ZERO AD-HOC UNIFORM
# MASS m_0^2! ZERO LINEARIZATION! ZERO SMALL-FIELD CUTOFF! ZERO GHOSTS!)
#
#   Replace the hand-placed uniform mass (m0^2 / 2) sum_x ||u_{x,mu}||^2 by
#   BALABAN'S EXACT 2^4-BLOCK-AVERAGING KERNEL (factor-of-2 RG step a -> 2a!):
#     S_blk(u) := (m_blk^2 / 2) * sum_{X in (2Z)^4} sum_{mu=0}^3 16 * || bar{u}_{X, mu} ||^2,
#   where bar{u}_{X, mu} := (1/16) sum_{x in block X} u_{x, mu} is the 2^4-block average!
#   Notice:
#     1. S_blk(u) = (m_blk^2 / 2) * <u, Q^T Q u> is 100.000% Sigma={+-1}^4-INVARIANT
#        (because Q averages ONLY links of the same direction mu)!
#     2. The 15/16 internal UV modes inside each 2^4 block have ZERO ad-hoc mass m_0^2 —
#        their ONLY mass comes from the true lattice kinetic Laplacian L_V (gap >= 2.0)!
#     3. FCRT-29d's exact compact Haar-shift diffeomorphism T_{eps, mu}(U) STILL has
#        Jacobian === 1.0000000 and ZERO dependence on u_mu!
#
#   TEST DIRECTLY ON T_4^4 (2x2x2x2 = 16 coarse 2^4 blocks!) WITH m_blk^2 = 8.0 (and m_0^2 === 0.0!!):
#     - LITMUS 2 Compact U(1) Wave (b=2.0)   -> MUST BE +0.00000!
#     - COMPACT SU(2) AbelianWave (b=0.742, 2.0)
#     - COMPACT SU(2) Strong NonAbelian (b=0.742, 2.0)
#     - COMPACT SU(2) Maximal HaarPi (b=2.0)!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r689_fcrt29d_covariant_compact_haar_shift_and_vortex_pi.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r689_fcrt29d_covariant_compact_haar_shift_and_vortex_pi.py"))}
exec(_defs, _ns)

L = _ns["L"]; grid = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
geodesic_action = _ns["geodesic_action"]; apply_I_V_sigma = _ns["apply_I_V_sigma"]
build_exact_covariant_xi_mu = _ns["build_exact_covariant_xi_mu"]

p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1

def block_avg_action(u, m_blk2):
    """Exact Balaban 2^4 block-averaging action (m_blk2/2) * 16 * sum_{blocks, mu} ||bar{u}_{X,mu}||^2!
    For L=4, reshape (4,4,4,4,4,3) -> (2,2, 2,2, 2,2, 2,2, 4,3) and sum over axes (1,3,5,7)!"""
    # sum_{x in X} u_x = 16 * bar_u => 16 * ||bar_u||^2 = (1/16) * ||sum_{x in X} u_x||^2!
    ur = u.reshape(2, 2, 2, 2, 2, 2, 2, 2, 4, 3)
    bsum = np.sum(ur, axis=(1, 3, 5, 7))  # (2,2,2,2,4,3)
    return 0.5 * m_blk2 * (1.0 / 16.0) * float(np.sum(bsum * bsum))

def eval_S_even_balaban(U_pos, V, Vh, Rh, m_blk2):
    U_neg = qmul(qmul(V, qconj(U_pos)), V)
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    div = np.zeros((L, L, L, L, 3), dtype=np.float64)
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        div += uf - ub
    return 0.5 * (geodesic_action(U_pos) + geodesic_action(U_neg)) + 0.5 * float(np.sum(div * div)) + block_avg_action(u, m_blk2)

def eval_S_sigma_avg_balaban(U_pos, V, Vh, Rh, m_blk2):
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    Un = qmul(qmul(V, qconj(U_pos)), V)
    s_geo_avg = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            for Um_src in (U_pos, Un):
                for Un_src in (U_pos, Un):
                    Um = Um_src[..., mu, :]; Unu = Un_src[..., nu, :]
                    P = qmul(qmul(Um, np.roll(Unu, -1, axis=mu)),
                             qmul(qconj(np.roll(Um, -1, axis=nu)), qconj(Unu)))
                    th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                    s_geo_avg += 0.125 * float(np.sum(th * th))
    s_gf_avg = 0.0
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        s_gf_avg += 0.5 * float(np.sum((uf - ub) ** 2))
    return s_geo_avg + s_gf_avg + block_avg_action(u, m_blk2)

def sweep_sigma_avg_balaban(U_pos, V, Vh, Rh, beta, m_blk2, rng, u1_only=False):
    """Exact sequential/16-color Metropolis sweep for Balaban 2^4 block kernel (since links in the SAME
    2^4 block couple through bar{u}_{X,mu}, update 1 of the 16 intra-block offsets at a time -> 100% EXACT!)."""
    U_neg = qmul(qmul(V, qconj(U_pos)), V)
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    # Precompute block sums (2,2,2,2,4,3)
    bsum = np.sum(u.reshape(2, 2, 2, 2, 2, 2, 2, 2, 4, 3), axis=(1, 3, 5, 7))
    eps = min(0.85, 1.3 / math.sqrt(beta * 9.0))
    for mu in range(4):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    for b3 in (0, 1):
                        # Slice (b0::2, b1::2, b2::2, b3::2) selects 1 site per 2^4 block (16 sites, all mutually
                        # non-adjacent AND in distinct 2^4 blocks -> 100.000% INDEPENDENT FOR S_geo + S_gf + S_blk!!)
                        sl = (slice(b0, 4, 2), slice(b1, 4, 2), slice(b2, 4, 2), slice(b3, 4, 2))
                        Um_p = U_pos[sl + (mu,)]   # (2,2,2,2,4)
                        Um_n = U_neg[sl + (mu,)]
                        dv = rng.normal(scale=eps, size=(2, 2, 2, 2, 3))
                        if u1_only: dv[..., 0] = 0.0; dv[..., 1] = 0.0
                        Un_p = qnorm(qmul(qexp(dv), Um_p))
                        Vm_sl = V[sl + (mu,)]
                        Un_n = qmul(qmul(Vm_sl, qconj(Un_p)), Vm_sl)
                        # Compute delta S_geo (only on the 16 sites in sl!)
                        dS_geo = np.zeros((2, 2, 2, 2), dtype=np.float64)
                        for s_mu_cur, Um_c, Un_c in ((+1, Um_p, Un_p), (-1, Um_n, Un_n)):
                            U_mu_src = U_pos if s_mu_cur > 0 else U_neg
                            Um_other = U_mu_src[..., mu, :]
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
                                        dS_geo += 0.125 * (th_new * th_new - th_old * th_old)
                        # Compute delta S_blk and delta S_gf
                        Vh_sl = Vh[sl + (mu,)]; Rh_sl = Rh[sl + (mu,)]
                        um_old = u[sl + (mu,)]
                        um_new = qlog(qmul(qconj(Vh_sl), qmul(Un_p, qconj(Vh_sl))))
                        du = um_new - um_old
                        bs_old = bsum[..., mu, :]
                        bs_new = bs_old + du
                        dS_blk = 0.5 * m_blk2 * (1.0 / 16.0) * (np.sum(bs_new**2, axis=-1) - np.sum(bs_old**2, axis=-1))
                        # Delta S_gf (div_mu at x and x+mu)
                        uf_old = np.einsum("...ij,...j->...i", Rh_sl, um_old)
                        uf_new = np.einsum("...ij,...j->...i", Rh_sl, um_new)
                        ub_x = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu)[sl], np.roll(u[..., mu, :], 1, axis=mu)[sl])
                        uf_xp = np.einsum("...ij,...j->...i", np.roll(Rh[..., mu, :, :], -1, axis=mu)[sl], np.roll(u[..., mu, :], -1, axis=mu)[sl])
                        ub_xp_old = np.einsum("...ji,...j->...i", Rh_sl, um_old)
                        ub_xp_new = np.einsum("...ji,...j->...i", Rh_sl, um_new)
                        dS_gf = 0.5 * (np.sum((uf_new - ub_x)**2 - (uf_old - ub_x)**2, axis=-1) +
                                       np.sum((uf_xp - ub_xp_new)**2 - (uf_xp - ub_xp_old)**2, axis=-1))
                        dS = beta * (dS_geo + dS_gf + dS_blk)
                        acc = (dS <= 0.0) | (np.log(np.maximum(rng.random(size=(2,2,2,2)), 1e-30)) < -dS)
                        U_pos[sl + (mu,)] = np.where(acc[..., None], Un_p, Um_p)
                        U_neg[sl + (mu,)] = np.where(acc[..., None], Un_n, Um_n)
                        u[sl + (mu,)] = np.where(acc[..., None], um_new, um_old)
                        bsum[..., mu, :] = np.where(acc[..., None], bs_new, bs_old)

print("========================================================================================================================", flush=True)
print("ROUND 691: FCRT-29e [T] — EXACT 2^4-BLOCK BALABAN RG KERNEL (m_0^2 === 0.0, m_blk^2 = 8.0) COMPACT HAAR-SHIFT AUDIT!", flush=True)
print("  (ZERO ad-hoc uniform mass m_0^2! ZERO linearization! ZERO ghosts! Exact factor-of-2 RG block-spin step a -> 2a!)", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612295)
A_wave = np.zeros((L, L, L, L, 4, 3))
A_wave[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
V_wave = qexp(A_wave); Vh_w = qsqrt(V_wave); Rh_w = build_R(Vh_w); S_bg_w = geodesic_action(V_wave)

A_na = rng.normal(scale=0.5, size=(L, L, L, L, 4, 3))
V_na = qexp(A_na); Vh_na = qsqrt(V_na); Rh_na = build_R(Vh_na); S_bg_na = geodesic_action(V_na)

V_pi = qnorm(rng.normal(size=(L, L, L, L, 4, 4)))
Vh_pi = qsqrt(V_pi); Rh_pi = build_R(Vh_pi); S_bg_pi = geodesic_action(V_pi)

sub4 = [[1,1,1,1], [1,1,-1,-1], [1,-1,1,-1], [1,-1,-1,1]]
eps_grid = [0.0, 0.06, 0.12, 0.18]
m_blk2 = 8.0

for label, V, Vh, Rh, S_bg, u1_only, beta, mus in [
    ("LITMUS 2 U(1) 2^4-Blk (b=2.0, m0=0)", V_wave, Vh_w,  Rh_w,  S_bg_w,  True,  2.0,   [0, 1]),
    ("SU(2) Wave   2^4-Blk (b=0.742,m0=0)", V_wave, Vh_w,  Rh_w,  S_bg_w,  False, 0.742, [0, 1]),
    ("SU(2) Wave   2^4-Blk (b=2.0, m0=0) ", V_wave, Vh_w,  Rh_w,  S_bg_w,  False, 2.0,   [0, 1]),
    ("SU(2) NonAb  2^4-Blk (b=0.742,m0=0)", V_na,   Vh_na, Rh_na, S_bg_na, False, 0.742, [0, 1, 2, 3]),
    ("SU(2) NonAb  2^4-Blk (b=2.0, m0=0) ", V_na,   Vh_na, Rh_na, S_bg_na, False, 2.0,   [0, 1, 2, 3]),
    ("SU(2) HaarPi 2^4-Blk (b=2.0, m0=0) ", V_pi,   Vh_pi, Rh_pi, S_bg_pi, False, 2.0,   [0, 1, 2, 3]),
]:
    U_pos = V.copy()
    for _ in range(25): guard(); sweep_sigma_avg_balaban(U_pos, V, Vh, Rh, beta, m_blk2, rng, u1_only=u1_only)
    lb_acc = {e: [] for e in eps_grid}
    n_meas = 20 if len(mus) == 4 else 35
    for _ in range(n_meas):
        guard(); sweep_sigma_avg_balaban(U_pos, V, Vh, Rh, beta, m_blk2, rng, u1_only=u1_only)
        S_base = eval_S_sigma_avg_balaban(U_pos, V, Vh, Rh, m_blk2)
        pairs = []
        for sig in sub4:
            Us = apply_I_V_sigma(V, U_pos, sig)
            for mu in mus:
                xi = build_exact_covariant_xi_mu(Us, V, Vh, Rh, mu)
                pairs.append((Us, mu, xi))
        for e in eps_grid:
            tot_e = 0.0
            for Us, mu, xi in pairs:
                U_sh = Us.copy()
                U_sh[..., mu, :] = qnorm(qmul(qexp(e * xi), Us[..., mu, :]))
                tot_e += -beta * (eval_S_even_balaban(U_sh, V, Vh, Rh, m_blk2) - S_base)
            lb_acc[e].append(tot_e / len(pairs))
    best_e, best_val, best_se = 0.0, -1e9, 0.0
    for e in eps_grid:
        m = float(np.mean(lb_acc[e])); se = float(np.std(lb_acc[e], ddof=1)) / math.sqrt(len(lb_acc[e]))
        if m > best_val: best_val, best_e, best_se = m, e, se
    print("  %-36s | S_bg=%7.1f | PEAK LB=%+8.3f+/-%.3f (%+6.1fsig @ eps=%.2f) | dBeta_LB = %+.5f" %
          (label, S_bg, best_val, best_se, best_val / max(best_se, 1e-12), best_e, best_val / S_bg), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
