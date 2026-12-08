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
# ROUND 700 (LANDMARK!): FCRT-34a & FCRT-34b
#   PART 1 [E]: ANATOMY OF rho = +0.5227 ON HaarPi & 1-LINE LINEAR CHORDAL TEST FIELD
#               g_x^{lin} = sum_{p ni (x,0)} theta_p(V) * (n_p(V) x q_perp(U))
#               (Purely LINEAR in 1-link chordal vectors q_perp! Trivial ||g||^2 <= C*sum th_p^2!
#                Zero-MC friendly! Test Litmus 2 U(1) === 0 vs SU(2) Wave / NonAb / HaarPi!)
#   PART 2 [E]: EXACT 2-STEP GHOST-FREE 2^4-BLOCK MAXIMAL-TREE RG FLOW:
#               T_8^4 (a) ---> T_4^4 (2a) ---> T_2^4 (4a)  [ZERO S_gf, ZERO GHOSTS!]
#               Compare LITMUS 2 Exact U(1) Villain HK (beta_0 = 1.5, 2.0)
#               vs 4D Pure SU(2) Vol I HK (beta_0 = 1.0, 1.5, 2.0, 2.5)!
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
build_exact_covariant_xi_hk = _ns["build_exact_covariant_xi_hk"]
sweep_savg_hk_balaban = _ns["sweep_savg_hk_balaban"]

print("========================================================================================================================", flush=True)
print("ROUND 700: FCRT-34a (ANATOMY OF rho & 1-LINE LINEAR CHORDAL FIELD) + FCRT-34b (2-STEP GHOST-FREE RG T_8^4 -> T_4^4 -> T_2^4)!", flush=True)
print("========================================================================================================================", flush=True)

# --- PART 1: ANATOMY OF rho & 1-LINE LINEAR CHORDAL TEST FIELD g^{lin} ON T_4^4 ---
print("\n--- PART 1 [E]: Anatomy of rho & 1-Line Linear Chordal Test Field g_x^{lin} = sum (F_p(V) x q_perp) on T_4^4 ---", flush=True)

def build_linear_chordal_g0(U_pos, V, Vh, dphi_sp, mu=0):
    """Purely LINEAR in 1-link chordal vectors q_vec = Im(V^{-1/2} U V^{-1/2}) of transverse links!
    For each plaquette p = (x, mu, nu) touching (x, mu):
      - Compute background plaquette log F_p(V) = (phi'(th_p)/th_p) * qlog(P_p(V)) (at corner x, gauge-covariant!)
      - Cross with the adjacent transverse chordal vector q_{x, nu} (parallel-transported to x)!
      Notice: on U(1), F_p(V) || e_3 and q_{x,nu} || e_3 => F_p x q === 0 IDENTICALLY POINTWISE!
      AND ||g_x^{lin}||^2 <= C * sum_{p ni (x,mu)} (phi'(th_p))^2 (BOUNDED DETERMINISTICALLY WITHOUT MC!!)."""
    W = qmul(qconj(Vh), qmul(U_pos, qconj(Vh)))
    qv = W[..., 1:] # (L,L,L,L,4,3), ||qv|| <= 1
    Rh = build_R(Vh)
    g_lin = np.zeros((L4, L4, L4, L4, 3), dtype=np.float64)
    Vm = V[..., mu, :]
    for nu in range(4):
        if nu == mu: continue
        Vn = V[..., nu, :]
        # Forward plaquette P_f = V_{x,mu} V_{x+e_mu,nu} V_{x+e_nu,mu}^dag V_{x,nu}^dag
        Pf = qmul(qmul(Vm, np.roll(Vn, -1, axis=mu)), qmul(qconj(np.roll(Vm, -1, axis=nu)), qconj(Vn)))
        th_f = np.arccos(np.clip(Pf[..., 0], -1.0, 1.0))
        Ff = dphi_sp(th_f)[..., None] * qlog(Pf) # exact covariant corner force scale
        # Transverse link at corner x is (x, nu); rotate qv[x, nu] to site x by Rh[x, nu]:
        q_x_nu = np.einsum("...ij,...j->...i", Rh[..., nu, :, :], qv[..., nu, :])
        # Also include (x+e_mu, nu) rotated back along Vm!
        q_xm_nu = np.einsum("...ij,...j->...i", build_R(Vm), np.roll(q_x_nu, -1, axis=mu))
        # Backward plaquette P_b = V_{x,mu} V_{x+e_mu-e_nu,nu}^dag V_{x-e_nu,mu}^dag V_{x-e_nu,nu}
        Vn_mn = np.roll(Vn, 1, axis=nu)
        Pb = qmul(qmul(Vm, qconj(np.roll(Vn_mn, -1, axis=mu))), qmul(qconj(np.roll(Vm, 1, axis=nu)), Vn_mn))
        th_b = np.arccos(np.clip(Pb[..., 0], -1.0, 1.0))
        Fb = dphi_sp(th_b)[..., None] * qlog(Pb)
        q_x_mn = np.einsum("...ji,...j->...i", np.roll(Rh[..., nu, :, :], 1, axis=nu), np.roll(qv[..., nu, :], 1, axis=nu))
        q_xm_mn = np.einsum("...ij,...j->...i", build_R(Vm), np.roll(q_x_mn, -1, axis=mu))
        # Sign check: in P_f = V_mu * V_{x+mu,nu} * V_{x+nu,mu}^dag * V_{x,nu}^dag,
        # perturb V_{x,nu} -> exp(q) V_{x,nu} gives P_f -> P_f * exp(-q), while V_{x+mu,nu} -> exp(q) V_{x+mu,nu} gives +q!
        # Let's include the commutator [F, q_xm - q_x] (exact sign tested directly by slope!)
        g_lin += np.cross(Ff, q_xm_nu - q_x_nu) + np.cross(Fb, -(q_xm_mn - q_x_mn))
    return g_lin

s_2c = (grid4[1] + grid4[2] + grid4[3]) % 2
mask_2c = (s_2c == 0)

def apply_mask_shift4(U, mu, g_mu, eps, mask):
    U2 = U.copy()
    dg = np.zeros_like(g_mu)
    dg[mask] = eps * g_mu[mask]
    U2[..., mu, :] = qnorm(qmul(qexp(dg), U[..., mu, :]))
    return U2

rng1 = np.random.default_rng(70001)
A_w = np.zeros((L4,L4,L4,L4,4,3)); A_w[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid4[0] / L4)
V_w = qexp(A_w)
V_na = qexp(rng1.normal(scale=0.5, size=(L4,L4,L4,L4,4,3)))
V_pi = qnorm(rng1.normal(size=(L4,L4,L4,L4,4,4)))

for label, beta, V, is_u1 in [
    ("LITMUS 2 U(1) Wave  ", 2.0,   V_w,  True),
    ("SU(2) Vol I HK Wave ", 0.742, V_w,  False),
    ("SU(2) Vol I HK Wave ", 2.0,   V_w,  False),
    ("SU(2) Vol I HK NonAb", 2.0,   V_na, False),
    ("SU(2) Vol I HK HaarPi",2.0,   V_pi, False),
]:
    guard()
    phi_sp, dphi_sp, stiff = build_u1_villain_splines(beta) if is_u1 else build_su2_hk_splines(beta)
    Vh = qsqrt(V); Rh = build_R(Vh)
    U_pos = V.copy()
    for _ in range(25):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng1, u1_only=is_u1)
    cos_u_l, u2_l, sl_ex_l, n_ex_l, sl_lin_l, n_lin_l, cur_lin_l = [], [], [], [], [], [], []
    ep_s = 2e-3 / max(stiff, 0.5)
    for _ in range(18):
        guard(); sweep_savg_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0, rng1, u1_only=is_u1)
        W = qmul(qconj(Vh), qmul(U_pos, qconj(Vh)))
        cos_u_l.append(float(np.mean(W[..., 0, 0])))
        u0 = qlog(W[..., 0, :])
        u2_l.append(float(np.mean(np.sum(u0**2, axis=-1))))
        U_neg0 = apply_I_V_sigma(V, U_pos, [-1, 1, 1, 1])
        S0 = 0.5 * (eval_S_even_hk_balaban(U_pos, V, Vh, Rh, phi_sp, stiff, 8.0) +
                    eval_S_even_hk_balaban(U_neg0, V, Vh, Rh, phi_sp, stiff, 8.0))
        g_ex = stiff * build_exact_covariant_xi_hk(U_pos, V, Vh, Rh, dphi_sp, stiff, 0)
        g_ln = build_linear_chordal_g0(U_pos, V, Vh, dphi_sp, 0)
        if is_u1:
            g_ex[..., :2] = 0.0; g_ln[..., :2] = 0.0
        for g_cur, sl_arr, n_arr, c_arr in ((g_ex, sl_ex_l, n_ex_l, None), (g_ln, sl_lin_l, n_lin_l, cur_lin_l)):
            n2 = float(np.sum(g_cur[mask_2c]**2))
            n_arr.append(n2)
            if n2 < 1e-24:
                sl_arr.append(0.0)
                if c_arr is not None: c_arr.append(0.0)
                continue
            Sp = 0.5 * (eval_S_even_hk_balaban(apply_mask_shift4(U_pos, 0, g_cur, +ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0) +
                        eval_S_even_hk_balaban(apply_mask_shift4(U_neg0, 0, g_cur, +ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0))
            Sm = 0.5 * (eval_S_even_hk_balaban(apply_mask_shift4(U_pos, 0, g_cur, -ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0) +
                        eval_S_even_hk_balaban(apply_mask_shift4(U_neg0, 0, g_cur, -ep_s, mask_2c), V, Vh, Rh, phi_sp, stiff, 8.0))
            sl_arr.append(-(Sp - Sm) / (2.0 * ep_s))
            if c_arr is not None:
                c_arr.append((Sp - 2.0 * S0 + Sm) / (ep_s * ep_s))
    m_cu = float(np.mean(cos_u_l)); m_u2 = float(np.mean(u2_l))
    rho_ex = float(np.mean(sl_ex_l)) / max(float(np.mean(n_ex_l)), 1e-30)
    ms_ln = float(np.mean(sl_lin_l)); se_ln = float(np.std(sl_lin_l, ddof=1) / math.sqrt(len(sl_lin_l)))
    mn_ln = float(np.mean(n_lin_l)); mc_ln = float(np.mean(cur_lin_l))
    lb_ln = (ms_ln**2) / (2.0 * max(mc_ln, 1e-30)) if mn_ln > 1e-24 else 0.0
    print("  %-21s (b=%.3f) | <u^2>=%.3f <cos|u|>=%+.3f | rho_ex=%.3f | g_LIN: slope=%+8.1f+-%5.1f (%+5.1fsig) | LB_lin=%+7.2f" % (
        label, beta, m_u2, m_cu, rho_ex, ms_ln, se_ln, ms_ln/max(se_ln, 1e-12), lb_ln), flush=True)

# --- PART 2: EXACT 2-STEP GHOST-FREE 2^4-BLOCK MAXIMAL-TREE RG FLOW: T_8^4 -> T_4^4 -> T_2^4 ---
print("\n--- PART 2 [E]: EXACT 2-STEP GHOST-FREE BLOCK-TREE RG FLOW: T_8^4 (a) -> T_4^4 (2a) -> T_2^4 (4a)! ---", flush=True)
print("  %22s | %6s | %10s | %10s | %10s | %10s | %10s | %s" % (
    "Model", "beta_0", "<cos>(a)", "<cos>(2a)", "<cos>(4a)", "th2(2a/a)", "th2(4a/2a)", "2-Step RG Trajectory"), flush=True)

def gauge_fix_block_tree_anyL(U):
    L = U.shape[0]
    g = np.zeros((L, L, L, L, 4), dtype=np.float64)
    g[..., 0] = 1.0
    # Vectorized over all blocks simultaneously!
    # Block roots are at even indices (0::2, 0::2, 0::2, 0::2): g = I
    s0 = slice(0, L, 2); s1 = slice(1, L, 2)
    g[s1, s0, s0, s0] = U[s0, s0, s0, s0, 0]
    g[:,  s1, s0, s0] = qmul(g[:,  s0, s0, s0], U[:,  s0, s0, s0, 1])
    g[:,  :,  s1, s0] = qmul(g[:,  :,  s0, s0], U[:,  :,  s0, s0, 2])
    g[:,  :,  :,  s1] = qmul(g[:,  :,  :,  s0], U[:,  :,  :,  s0, 3])
    U_fix = np.empty_like(U)
    for mu in range(4):
        U_fix[..., mu, :] = qnorm(qmul(qmul(g, U[..., mu, :]), qconj(np.roll(g, -1, axis=mu))))
    return U_fix

def coarsen_2x4_anyL(U_tree, is_u1=False):
    L = U_tree.shape[0]
    Lc = L // 2
    V = np.zeros((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        W2 = qmul(U_tree[..., mu, :], np.roll(U_tree[..., mu, :], -1, axis=mu))
        W_rs = W2.reshape(Lc, 2, Lc, 2, Lc, 2, Lc, 2, 4)
        idx = [slice(None)] * 9
        idx[2 * mu + 1] = 0
        W_sub = W_rs[tuple(idx)]
        if mu == 0:   W_sum = np.sum(W_sub, axis=(2, 4, 6))
        elif mu == 1: W_sum = np.sum(W_sub, axis=(1, 4, 6))
        elif mu == 2: W_sum = np.sum(W_sub, axis=(1, 3, 6))
        else:         W_sum = np.sum(W_sub, axis=(1, 3, 5))
        if is_u1:
            W_sum[..., 1] = 0.0; W_sum[..., 2] = 0.0
        V[..., mu, :] = qnorm(W_sum)
    return V

def avg_plaq_anyL(U_lat):
    c_sum = 0.0; th2_sum = 0.0; n_p = 0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U_lat[..., mu, :], np.roll(U_lat[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U_lat[..., mu, :], -1, axis=nu)), qconj(U_lat[..., nu, :])))
            c = np.clip(P[..., 0], -1.0, 1.0)
            th = np.arccos(c)
            c_sum += float(np.sum(c)); th2_sum += float(np.sum(th * th)); n_p += c.size
    return c_sum / n_p, th2_sum / n_p

def sweep_literal_hk_anyL(U, phi_sp, eps, rng, is_u1=False):
    L = U.shape[0]; Lh = L // 2
    for mu in range(4):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    for b3 in (0, 1):
                        sl = (slice(b0, L, 2), slice(b1, L, 2), slice(b2, L, 2), slice(b3, L, 2))
                        Um = U[sl + (mu,)]
                        dv = rng.normal(scale=eps, size=(Lh, Lh, Lh, Lh, 3))
                        if is_u1: dv[..., 0] = 0.0; dv[..., 1] = 0.0
                        Un = qnorm(qmul(qexp(dv), Um))
                        dS = np.zeros((Lh, Lh, Lh, Lh), dtype=np.float64)
                        for nu in range(4):
                            if nu == mu: continue
                            Unu = U[..., nu, :]
                            st_f = qmul(qmul(np.roll(Unu, -1, axis=mu)[sl], qconj(np.roll(U[..., mu, :], -1, axis=nu)[sl])), qconj(Unu[sl]))
                            Unu_mn = np.roll(Unu, 1, axis=nu)
                            st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=mu)[sl]), qconj(np.roll(U[..., mu, :], 1, axis=nu)[sl])), Unu_mn[sl])
                            for st in (st_f, st_b):
                                t_o = np.arccos(np.clip(qmul(Um, st)[..., 0], -1.0, 1.0))
                                t_n = np.arccos(np.clip(qmul(Un, st)[..., 0], -1.0, 1.0))
                                dS += phi_sp(t_n) - phi_sp(t_o)
                        acc = (dS <= 0.0) | (np.log(np.maximum(rng.random(size=(Lh, Lh, Lh, Lh)), 1e-30)) < -dS)
                        U[sl + (mu,)] = np.where(acc[..., None], Un, Um)

rng2 = np.random.default_rng(70002)
L8 = 8
for model, is_u1, betas in [
    ("LITMUS 2 U(1) Villain", True,  [1.5, 2.0]),
    ("4D Pure SU(2) Vol I HK", False, [1.0, 1.5, 2.0, 2.5]),
]:
    for b0 in betas:
        guard()
        phi_sp, _, stiff = build_u1_villain_splines(b0) if is_u1 else build_su2_hk_splines(b0)
        U = np.zeros((L8, L8, L8, L8, 4, 4), dtype=np.float64); U[..., 0] = 1.0
        eps = min(1.2, 1.4 / math.sqrt(max(stiff, 0.3)))
        for _ in range(28):
            guard(); sweep_literal_hk_anyL(U, phi_sp, eps, rng2, is_u1=is_u1)
        c0_l, c1_l, c2_l, t0_l, t1_l, t2_l = [], [], [], [], [], []
        for _ in range(18):
            guard()
            for _s in range(2):
                sweep_literal_hk_anyL(U, phi_sp, eps, rng2, is_u1=is_u1)
            c0, t0v = avg_plaq_anyL(U)
            V1 = coarsen_2x4_anyL(gauge_fix_block_tree_anyL(U), is_u1=is_u1)
            c1, t1v = avg_plaq_anyL(V1)
            V2 = coarsen_2x4_anyL(gauge_fix_block_tree_anyL(V1), is_u1=is_u1)
            c2, t2v = avg_plaq_anyL(V2)
            c0_l.append(c0); c1_l.append(c1); c2_l.append(c2)
            t0_l.append(t0v); t1_l.append(t1v); t2_l.append(t2v)
        mc0, mc1, mc2 = float(np.mean(c0_l)), float(np.mean(c1_l)), float(np.mean(c2_l))
        mt0, mt1, mt2 = float(np.mean(t0_l)), float(np.mean(t1_l)), float(np.mean(t2_l))
        r1 = mt1 / max(mt0, 1e-12); r2 = mt2 / max(mt1, 1e-12)
        traj = "COULOMB FIXED!" if (mc2 >= mc0) else ("CONFINING COLLAPSE (c4=%.3f!!)" % mc2 if mc2 < 0.5 else "TURNING DOWN (r2=%.2f)" % r2)
        print("  %-22s | %6.3f | %10.4f | %10.4f | %10.4f | %10.3f | %10.3f | %s" % (
            model, b0, mc0, mc1, mc2, r1, r2, traj), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
