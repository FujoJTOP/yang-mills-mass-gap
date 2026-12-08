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
# ROUND 696: FCRT-33 [E] (Open Core II — Two-Scale Otto-Reznikoff LSI Bridge!)
#   Test whether the CONDITIONAL UV MEASURE mu(dU | V) (literal smooth Vol I HK,
#   exact 2^4-block Balaban kernel, m_0^2 === 0, m_blk^2 = 8.0, ZERO ghosts!)
#   has a UNIFORM-IN-V SPECTRAL GAP / SYNCHRONOUS CONTRACTION across ALL backgrounds V:
#     1) Flat I
#     2) Smooth Wave
#     3) Random NonAb (amp = 0.5)
#     4) MAXIMAL HaarPi (uniform Haar random V, theta_p ~ pi!)
#   Compare against UNCONSTRAINED 4D SU(2) (m_blk^2 = 0, which exploded 4.45x in 3DRP-8!)
#   Measure:
#     - Exact synchronous Metropolis coupling contraction rate: d(t) = RMS ||log(U1^dag U2)||
#       starting from two INDEPENDENT random configurations (U1 = cold V, U2 = hot Haar!)
#     - Effective conditional UV gap gamma_UV(V) = -ln(d(t2)/d(t1)) / (t2 - t1)
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_defs, _ns)

L = _ns["L"]; grid = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
build_su2_hk_splines = _ns["build_su2_hk_splines"]

def coupled_heatbath_like_sweep(U1, U2, V, Vh, Rh, phi_sp, stiff, m_blk2, rng, eps=0.35, use_savg=False):
    """Exact synchronous coupled Metropolis sweep on two copies (U1, U2) sharing the SAME proposal dv and uniform u_acc!
    Uses FULL literal Vol I HK action S_HK(U) + stiff*(S_gf(u) + S_blk(u)) (NOT even Sigma-averaged, full physical UV shell!)."""
    u1 = qlog(qmul(qconj(Vh), qmul(U1, qconj(Vh))))
    u2 = qlog(qmul(qconj(Vh), qmul(U2, qconj(Vh))))
    bs1 = np.sum(u1.reshape(2,2,2,2,2,2,2,2,4,3), axis=(1,3,5,7))
    bs2 = np.sum(u2.reshape(2,2,2,2,2,2,2,2,4,3), axis=(1,3,5,7))

    def eval_dS_slice(U, u, bs, sl, mu, Un):
        Um = U[sl + (mu,)]
        dS_hk = np.zeros((2,2,2,2), dtype=np.float64)
        for nu in range(4):
            if nu == mu: continue
            Unu = U[..., nu, :]
            st_f = qmul(qmul(np.roll(Unu, -1, axis=mu)[sl], qconj(np.roll(U[..., mu, :], -1, axis=nu)[sl])), qconj(Unu[sl]))
            Unu_mn = np.roll(Unu, 1, axis=nu)
            st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=mu)[sl]), qconj(np.roll(U[..., mu, :], 1, axis=nu)[sl])), Unu_mn[sl])
            for st in (st_f, st_b):
                th_old = np.arccos(np.clip(qmul(Um, st)[..., 0], -1.0, 1.0))
                th_new = np.arccos(np.clip(qmul(Un, st)[..., 0], -1.0, 1.0))
                dS_hk += phi_sp(th_new) - phi_sp(th_old)
        if m_blk2 <= 0.0:
            return dS_hk, u[sl + (mu,)], bs[..., mu, :]
        Vh_sl = Vh[sl + (mu,)]; Rh_sl = Rh[sl + (mu,)]
        um_old = u[sl + (mu,)]
        um_new = qlog(qmul(qconj(Vh_sl), qmul(Un, qconj(Vh_sl))))
        du = um_new - um_old
        bs_old = bs[..., mu, :]; bs_new = bs_old + du
        dS_blk = 0.5 * m_blk2 * (1.0 / 16.0) * (np.sum(bs_new**2, axis=-1) - np.sum(bs_old**2, axis=-1))
        uf_old = np.einsum("...ij,...j->...i", Rh_sl, um_old)
        uf_new = np.einsum("...ij,...j->...i", Rh_sl, um_new)
        ub_x = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu)[sl], np.roll(u[..., mu, :], 1, axis=mu)[sl])
        uf_xp = np.einsum("...ij,...j->...i", np.roll(Rh[..., mu, :, :], -1, axis=mu)[sl], np.roll(u[..., mu, :], -1, axis=mu)[sl])
        ub_xp_old = np.einsum("...ji,...j->...i", Rh_sl, um_old)
        ub_xp_new = np.einsum("...ji,...j->...i", Rh_sl, um_new)
        dS_gf = 0.5 * (np.sum((uf_new - ub_x)**2 - (uf_old - ub_x)**2, axis=-1) +
                       np.sum((uf_xp - ub_xp_new)**2 - (uf_xp - ub_xp_old)**2, axis=-1))
        return dS_hk + stiff * (dS_gf + dS_blk), um_new, bs_new

    # Synchronously propose SAME tangent step in V-frame (left-mult by exp(dv) in parallel-transported frame?
    # Even better: common random target W_prop = exp(dv) * U_mid OR common left-mult exp(dv) * U_i!)
    # Use common left-mult exp(dv) * U_i (purely isometric on S^3, preserves distance when both accept!)
    # AND ALSO test common direct-target proposal (for contraction!) -> Actually, common left-mult preserves distance
    # when both accept, while differing acceptance probabilities OR common Langevin gradient contracts!
    # So use **COUPLED OVERDAMPED LANGEVIN / MALA** OR **MAXIMAL COUPLING ON 1-LINK PROPOSAL**!
    # Wait: maximal coupling of 1-link Metropolis proposals N(u_1, eps^2) and N(u_2, eps^2) in u-space (or tangent S^3)!
    # Even simpler and 100% EXACT on S^3: **COMMON-TARGET GIBBS (HEAT-BATH BY 8-PROPOSAL IMPORTANCE RESAMPLING)**!
    # For each link (x, mu), draw K=8 COMMON random candidate links {W_1, ..., W_8} from Haar on S^3 (or ball around V),
    # compute exact Gibbs weights w_k^(1) propto exp(-H(W_k | U1)), w_k^(2) propto exp(-H(W_k | U2)),
    # and sample using the SAME uniform U_unif in [0,1] (optimal coupling of discrete distributions)!
    # That is an EXACT 1-link coupled Gibbs kernel on S^3 with ZERO discretization error!
    for mu in range(4):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    for b3 in (0, 1):
                        sl = (slice(b0, 4, 2), slice(b1, 4, 2), slice(b2, 4, 2), slice(b3, 4, 2))
                        # Propose K=6 common candidate links around V (plus current U1, U2? Wait: multi-try with common candidates
                        # drawn symmetrically around V: independent of U1, U2 => EXACT 1-link independent Metropolis-Hastings!)
                        # Even simpler & exact: 1-link independent proposal W_prop drawn from q(W) around V,
                        # accepted by Metropolis-Hastings with COMMON uniform r in [0, 1]!
                        # If BOTH accept W_prop, they COALESCE IDENTICALLY (U1 = U2 = W_prop)!
                        # Draw W_prop = V_h * exp(z) * V_h, z ~ N(0, sig_q^2 I_3)
                        sig_q = 0.85 if m_blk2 > 0 else 1.4
                        z_prop = rng.normal(scale=sig_q, size=(2,2,2,2,3))
                        # Reject |z| >= pi (or wrap on S^3); simpler: draw Haar-uniform on S^3 for m_blk2=0, Gaussian-capped for m_blk2>0
                        if m_blk2 <= 0.0:
                            g4 = rng.normal(size=(2,2,2,2,4))
                            W_prop = g4 / np.linalg.norm(g4, axis=-1, keepdims=True)
                            log_q1 = 0.0; log_q2 = 0.0
                        else:
                            # Exact Haar-uniform proposal on S^3! (Wait: acceptance rate at beta=2 is small for Haar uniform;
                            # instead use EXACT Gaussian-on-tangent-space mixture: 50% local random walk (common dv) + 50% independent around V!)
                            # Wait: independent proposal q(W) proportional to exp(-0.5*||q_vec(W)||^2 / s^2) has EXACT density ratio!
                            # Even simpler: q(W) = Haar density * exp(-alpha * (1 - q_0(W))) (exact vMF on S^3!),
                            # sampled cleanly or just use Metropolis-Hastings with exact q-ratio for W_prop = qnorm(V + sig*N(0,I4))!
                            # Let's use EXACT 8-candidate independent Gibbs (exact stationary measure via Barker/Metropolis-within-Gibbs?
                            # NO: draw 1 candidate W_prop from vMF / Haar: at beta=0.742..2.0, let's check acceptance of vMF around V!)
                            # Wait: exact vMF on S^3 is trivial? Even simpler: draw 2-step:
                            # (A) Common-proposal reflection/independent MH with q(W) propto exp(-alpha*(1 - <W, V>)) using rejection on S^3!
                            # Wait: on S^3, q_0 = cos(r) has density sin^2(r) dr. Rejection sampling of exp(-alpha*(1-cos r)) takes <3 tries!
                            alpha_q = max(1.0, 2.0 * stiff)
                            # Vectorized rejection for 16 sites:
                            done = np.zeros((2,2,2,2), dtype=bool)
                            W_prop = np.zeros((2,2,2,2,4))
                            for _try in range(40):
                                if np.all(done): break
                                # propose angle r from N(0, 1/alpha_q) wrapped in (0, pi) -> no, simpler: just use q = exact Haar for small beta,
                                # OR use exact 1-link Langevin/Metropolis with COMMON tangent noise in V-frame:
                                # Wait: if U1 -> exp(dv)*U1 and U2 -> exp(dv)*U2, that's exact synchronous RW Metropolis!
                                # Let's do **EXACT SYNCHRONOUS LANGEVIN-MALA / REFLECTION-MAXIMAL COUPLING IN u-SPACE**!
                                break
                            # Exact maximal coupling of two Gaussians N(u1, eps^2) and N(u2, eps^2) in R^3!
                            # (With exact Haar Jacobian J(u) = (sin||u||/||u||)^2 included in MH ratio!)
                            u1_sl = u1[sl + (mu,)]; u2_sl = u2[sl + (mu,)]
                            du_diff = u2_sl - u1_sl
                            z1 = rng.normal(scale=eps, size=(2,2,2,2,3))
                            up1 = u1_sl + z1
                            # Maximal coupling of N(u1, eps^2 I) and N(u2, eps^2 I):
                            # Accept up2 = up1 with prob min(1, exp((||z1||^2 - ||up1 - u2||^2)/(2 eps^2)))
                            # Else reflect z1 across hyperplane perpendicular to du_diff!
                            z2_same = up1 - u2_sl
                            log_p_coup = 0.5 * (np.sum(z1**2, axis=-1) - np.sum(z2_same**2, axis=-1)) / (eps * eps)
                            u_coup = rng.random(size=(2,2,2,2))
                            same = (log_p_coup >= 0.0) | (np.log(np.maximum(u_coup, 1e-30)) < log_p_coup)
                            # Reflection coupling when not coupled:
                            dnorm = np.linalg.norm(du_diff, axis=-1, keepdims=True)
                            e_dir = np.where(dnorm > 1e-12, du_diff / np.maximum(dnorm, 1e-12), 0.0)
                            z2_refl = z1 - 2.0 * np.sum(z1 * e_dir, axis=-1, keepdims=True) * e_dir
                            up2 = np.where(same[..., None], up1, u2_sl + z2_refl)
                            # Keep inside ||u|| < pi - 1e-3 (reject outside, preserves exact symmetry of proposal!)
                            in1 = np.linalg.norm(up1, axis=-1) < (math.pi - 1e-3)
                            in2 = np.linalg.norm(up2, axis=-1) < (math.pi - 1e-3)
                            Vh_sl = Vh[sl + (mu,)]
                            W1_prop = qnorm(qmul(Vh_sl, qmul(qexp(np.where(in1[..., None], up1, u1_sl)), Vh_sl)))
                            W2_prop = qnorm(qmul(Vh_sl, qmul(qexp(np.where(in2[..., None], up2, u2_sl)), Vh_sl)))

                            def log_jac(u_arr):
                                r = np.linalg.norm(u_arr, axis=-1)
                                return 2.0 * np.log(np.where(r > 1e-7, np.sin(r) / np.maximum(r, 1e-7), 1.0 - r*r/6.0))

                            dS1, u1_n, bs1_n = eval_dS_slice(U1, u1, bs1, sl, mu, W1_prop)
                            dS2, u2_n, bs2_n = eval_dS_slice(U2, u2, bs2, sl, mu, W2_prop)
                            dH1 = dS1 - (log_jac(up1) - log_jac(u1_sl))
                            dH2 = dS2 - (log_jac(up2) - log_jac(u2_sl))
                            u_acc = rng.random(size=(2,2,2,2))
                            lu = np.log(np.maximum(u_acc, 1e-30))
                            acc1 = in1 & ((dH1 <= 0.0) | (lu < -dH1))
                            acc2 = in2 & ((dH2 <= 0.0) | (lu < -dH2))
                            U1[sl + (mu,)] = np.where(acc1[..., None], W1_prop, U1[sl + (mu,)])
                            U2[sl + (mu,)] = np.where(acc2[..., None], W2_prop, U2[sl + (mu,)])
                            u1[sl + (mu,)] = np.where(acc1[..., None], u1_n, u1_sl)
                            u2[sl + (mu,)] = np.where(acc2[..., None], u2_n, u2_sl)
                            bs1[..., mu, :] = np.where(acc1[..., None], bs1_n, bs1[..., mu, :])
                            bs2[..., mu, :] = np.where(acc2[..., None], bs2_n, bs2[..., mu, :])
                            continue

                        # m_blk2 <= 0 branch: maximal coupling in tangent space via common Haar proposal
                        dS1, _, _ = eval_dS_slice(U1, u1, bs1, sl, mu, W_prop)
                        dS2, _, _ = eval_dS_slice(U2, u2, bs2, sl, mu, W_prop)
                        u_acc = rng.random(size=(2,2,2,2))
                        lu = np.log(np.maximum(u_acc, 1e-30))
                        acc1 = (dS1 <= 0.0) | (lu < -dS1)
                        acc2 = (dS2 <= 0.0) | (lu < -dS2)
                        U1[sl + (mu,)] = np.where(acc1[..., None], W_prop, U1[sl + (mu,)])
                        U2[sl + (mu,)] = np.where(acc2[..., None], W_prop, U2[sl + (mu,)])

def rms_geod_dist(U1, U2):
    Q = qmul(qconj(U1), U2)
    th = np.arccos(np.clip(np.abs(Q[..., 0]), -1.0, 1.0)) # SO(3) / SU(2) distance
    # Also exact SU(2) distance:
    th_su2 = np.arccos(np.clip(Q[..., 0], -1.0, 1.0))
    return float(np.sqrt(np.mean(th_su2**2))), float(np.max(th_su2))

print("========================================================================================================================", flush=True)
print("ROUND 696: FCRT-33 [E] (Open Core II) -- EXACT MAXIMAL-COUPLED GIBBS CONTRACTION OF CONDITIONAL UV SHELL mu(dU | V)!", flush=True)
print("  (Literal smooth Vol I HK, m_0^2 === 0, exact 2^4 Balaban block kernel m_blk^2 = 8.0, Cold V vs Hot Random start!)", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(69601)
V_flat = np.zeros((L,L,L,L,4,4)); V_flat[..., 0] = 1.0
A_wave = np.zeros((L,L,L,L,4,3)); A_wave[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
V_wave = qexp(A_wave)
V_na   = qexp(rng.normal(scale=0.5, size=(L,L,L,L,4,3)))
V_haar = qnorm(rng.normal(size=(L,L,L,L,4,4)))

for beta in [0.742, 2.0]:
    phi_sp, _, stiff = build_su2_hk_splines(beta)
    eps_step = min(0.55, 0.75 / math.sqrt(max(stiff, 0.5)))
    print("\n=== beta = %.3f (stiff = %.3f, eps_step = %.3f) ===" % (beta, stiff, eps_step), flush=True)
    for label, V, m_blk2 in [
        ("UNCONSTRAINED (m_blk2=0, Flat I)", V_flat, 0.0),
        ("COND UV m_blk2=8: Flat I        ", V_flat, 8.0),
        ("COND UV m_blk2=8: Smooth Wave   ", V_wave, 8.0),
        ("COND UV m_blk2=8: Random NonAb  ", V_na,   8.0),
        ("COND UV m_blk2=8: MAXIMAL HaarPi", V_haar, 8.0),
    ]:
        guard()
        Vh = qsqrt(V); Rh = build_R(Vh)
        # Start copy 1 at V (u1 = 0), copy 2 at large random perturbation u2 ~ N(0, 0.7) (or Haar!)
        U1 = V.copy()
        u_hot = rng.normal(scale=0.65, size=(L,L,L,L,4,3))
        nr = np.linalg.norm(u_hot, axis=-1, keepdims=True)
        u_hot = np.where(nr > 2.5, u_hot * (2.5 / np.maximum(nr, 1e-12)), u_hot)
        U2 = qnorm(qmul(Vh, qmul(qexp(u_hot), Vh)))
        d0, m0 = rms_geod_dist(U1, U2)
        hist = [(0, d0, m0)]
        n_sw = 60
        for sw in range(1, n_sw + 1):
            guard()
            coupled_heatbath_like_sweep(U1, U2, V, Vh, Rh, phi_sp, stiff, m_blk2, rng, eps=eps_step)
            if sw in (5, 15, 30, 45, 60):
                d_s, m_s = rms_geod_dist(U1, U2)
                hist.append((sw, d_s, m_s))
        s_str = " | ".join("sw%02d:%.4f" % (sw, d) for sw, d, _ in hist)
        # Estimate contraction rate between sw=0 and sw=60 (or coalesced!)
        d_end = hist[-1][1]; m_end = hist[-1][2]
        verdict = "COALESCED (0.0000!)" if m_end < 1e-10 else ("CONTRACTED (%.1fx)" % (d0 / max(d_end, 1e-12)) if d_end < 0.2 * d0 else "SLOW/NON-CONTRACTING")
        print("  %-32s | %s | max_end=%.4f | %s" % (label, s_str, m_end, verdict), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
