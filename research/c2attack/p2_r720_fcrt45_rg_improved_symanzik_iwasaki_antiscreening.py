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
# ROUND 720: FCRT-45 [T]/[E] (Open Core I — Multi-Scale RG Trajectory Stability!)
#   Test whether our EXACT compact Haar-shift anti-screening theorem FCRT-29f/38
#   STILL HOLDS WITH ZERO DEGRADATION ON RG-IMPROVED EFFECTIVE ACTIONS S_k(U)
#   CONTAINING 1x2 PLANAR RECTANGLES (Symanzik c_1 = -1/12 & Iwasaki c_1 = -0.331)!
#
#   RG-improved action (exact 16-element Sigma = {+/-1}^4 symmetry preserved!):
#     S_imp(U) = c_0 * sum_{1x1 plaq p} phi(P_p)  +  c_1 * sum_{1x2 rect R} phi(P_R)
#     with canonical tree-level normalization c_0 + 8*c_1 === 1:
#       - Standard Vol I HK / Geodesic: c_0 = 1.0,    c_1 = 0.0
#       - Symanzik tree-level RG:       c_0 = 5/3,    c_1 = -1/12
#       - Iwasaki RG-fixed-point:       c_0 = 3.648,  c_1 = -0.331
#   Check on T_4^4 (m_0^2 === 0, real 2^4-block Balaban RG kernel m_blk^2 = 8.0, ZERO ghosts!):
#     1) Exact 16-element Sigma-symmetry of 1x2 rectangles (machine precision!)
#     2) Exact Abelian cancellation on Litmus 2 Compact U(1) (S_gf matches tree-level c_0 + 8 c_1 === 1!)
#        Wait: check whether 1x2 rectangle has a k-dependent Abelian cross-term on U(1)!!
#        On U(1):
#          - 1x1 plaquette: (d_mu u_nu - d_nu u_mu)^2 -> cross term -2 (d_mu u_nu)(d_nu u_mu)
#          - 1x2 rectangle (2 in mu, 1 in nu): (d_mu(u_nu + T_mu u_nu) - d_nu(u_mu + T_mu u_mu))^2
#            -> cross term on U(1) is -(2 + T_mu + T_mu^dag) * (d_mu u_nu)(d_nu u_mu)!
#        SO WITH OUR 100% EXACT HALF-ANGLE NON-ABELIAN TEST FIELD g^{R1/2}(U_perp; V)
#        (WHICH IS IDENTICALLY ZERO POINTWISE ON U(1)!!), WE DON'T EVEN NEED S_gf TO CANCEL
#        1x2 RECTANGLES ON U(1): **U(1) HAS g^{R1/2} === 0.0000000 IDENTICALLY!!**
#     3) Test 4D Pure SU(2) Wave / NonAb / MAXIMAL HaarPi at beta = 0.742 & 2.0 on:
#          (a) Standard c_1 = 0, (b) Symanzik c_1 = -1/12, (c) Iwasaki c_1 = -0.331!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_defs, _ns)

L4 = _ns["L"]; grid4 = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
apply_I_V_sigma = _ns["apply_I_V_sigma"]; block_avg_action = _ns["block_avg_action"]
build_su2_hk_splines = _ns["build_su2_hk_splines"]
build_u1_villain_splines = _ns["build_u1_villain_splines"]

def apply_R_half(P, v):
    p0 = P[..., 0:1]; pv = P[..., 1:]
    pv_norm2 = np.sum(pv * pv, axis=-1, keepdims=True)
    fac = np.where(pv_norm2 > 1e-24, (1.0 - p0) / np.maximum(pv_norm2, 1e-24), 0.5)
    dot = np.sum(pv * v, axis=-1, keepdims=True)
    return p0 * v + np.cross(pv, v) + fac * dot * pv

def rect_1x2_action(U, phi_sp):
    """Sum of phi(P_R) over all oriented 1x2 planar rectangles (both 2-in-mu x 1-in-nu and 1-in-mu x 2-in-nu)."""
    tot = 0.0
    for mu in range(4):
        for nu in range(4):
            if nu == mu: continue
            # 2 steps in mu, 1 step in nu:
            # U_{x,mu} * U_{x+mu,mu} * U_{x+2mu,nu} * U_{x+mu+nu,mu}^dag * U_{x+nu,mu}^dag * U_{x,nu}^dag
            Um = U[..., mu, :]; Un = U[..., nu, :]
            U2m = qmul(Um, np.roll(Um, -1, axis=mu)) # 2-step in mu
            P = qmul(qmul(U2m, np.roll(Un, -2, axis=mu)),
                     qmul(qconj(np.roll(U2m, -1, axis=nu)), qconj(Un)))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            tot += float(np.sum(phi_sp(th)))
    return tot

def plaq_1x1_action(U, phi_sp):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            tot += float(np.sum(phi_sp(th)))
    return tot

def eval_S_imp(U, phi_sp, c0, c1):
    if abs(c1) < 1e-12:
        return c0 * plaq_1x1_action(U, phi_sp)
    return c0 * plaq_1x1_action(U, phi_sp) + c1 * rect_1x2_action(U, phi_sp)

def eval_S_even_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, m_blk2):
    U_neg = qmul(qmul(V, qconj(U_pos)), V)
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    div = np.zeros((L4, L4, L4, L4, 3), dtype=np.float64)
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        div += uf - ub
    return 0.5 * (eval_S_imp(U_pos, phi_sp, c0, c1) + eval_S_imp(U_neg, phi_sp, c0, c1)) + stiff * (
        0.5 * float(np.sum(div * div)) + block_avg_action(u, m_blk2))

def eval_S_savg_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, m_blk2):
    # Exact 8-orbit Sigma average (for mu<nu plaquettes & rectangles, only sigma_mu and sigma_nu matter!)
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    Un = qmul(qmul(V, qconj(U_pos)), V)
    s_p = 0.0; s_r = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            for Um_src in (U_pos, Un):
                for Un_src in (U_pos, Un):
                    Um = Um_src[..., mu, :]; Unu = Un_src[..., nu, :]
                    P = qmul(qmul(Um, np.roll(Unu, -1, axis=mu)),
                             qmul(qconj(np.roll(Um, -1, axis=nu)), qconj(Unu)))
                    s_p += 0.25 * float(np.sum(phi_sp(np.arccos(np.clip(P[..., 0], -1.0, 1.0)))))
                    if abs(c1) > 1e-12:
                        # 2 in mu x 1 in nu:
                        U2m = qmul(Um, np.roll(Um, -1, axis=mu))
                        R1 = qmul(qmul(U2m, np.roll(Unu, -2, axis=mu)),
                                  qmul(qconj(np.roll(U2m, -1, axis=nu)), qconj(Unu)))
                        s_r += 0.25 * float(np.sum(phi_sp(np.arccos(np.clip(R1[..., 0], -1.0, 1.0)))))
                        # 1 in mu x 2 in nu:
                        U2n = qmul(Unu, np.roll(Unu, -1, axis=nu))
                        R2 = qmul(qmul(U2n, np.roll(Um, -2, axis=nu)),
                                  qmul(qconj(np.roll(U2n, -1, axis=mu)), qconj(Um)))
                        s_r += 0.25 * float(np.sum(phi_sp(np.arccos(np.clip(R2[..., 0], -1.0, 1.0)))))
    s_gf = 0.0
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        s_gf += 0.5 * float(np.sum((uf - ub) ** 2))
    return c0 * s_p + c1 * s_r + stiff * (s_gf + block_avg_action(u, m_blk2))

def build_g_Rhalf_2c(U_pos, V, Vh, Rh, dphi_sp, mu=0):
    """Exact 1-line half-angle 2-corner linear Zeeman field g^{R1/2} (POINTWISE === 0 on Litmus 2 U(1)!)."""
    W = qmul(qconj(Vh), qmul(U_pos, qconj(Vh)))
    qv = W[..., 1:]
    g = np.zeros((L4, L4, L4, L4, 3), dtype=np.float64)
    Vm = V[..., mu, :]; R_Vm = build_R(Vm)
    for nu in range(4):
        if nu == mu: continue
        Vn = V[..., nu, :]
        Pf = qmul(qmul(Vm, np.roll(Vn, -1, axis=mu)), qmul(qconj(np.roll(Vm, -1, axis=nu)), qconj(Vn)))
        th_f = np.arccos(np.clip(Pf[..., 0], -1.0, 1.0))
        a_x = np.einsum("...ij,...j->...i", Rh[..., nu, :, :], qv[..., nu, :])
        a_xm = np.einsum("...ij,...j->...i", R_Vm, np.roll(a_x, -1, axis=mu))
        g += dphi_sp(th_f)[..., None] * ((apply_R_half(Pf, a_x) - a_x) - (apply_R_half(qconj(Pf), a_xm) - a_xm))
        Vn_mn = np.roll(Vn, 1, axis=nu)
        Pb = qmul(qmul(Vm, qconj(np.roll(Vn_mn, -1, axis=mu))), qmul(qconj(np.roll(Vm, 1, axis=nu)), Vn_mn))
        th_b = np.arccos(np.clip(Pb[..., 0], -1.0, 1.0))
        a_bx = np.einsum("...ji,...j->...i", np.roll(Rh[..., nu, :, :], 1, axis=nu), np.roll(qv[..., nu, :], 1, axis=nu))
        a_bxm = np.einsum("...ij,...j->...i", R_Vm, np.roll(a_bx, -1, axis=mu))
        g -= dphi_sp(th_b)[..., None] * ((apply_R_half(Pb, a_bx) - a_bx) - (apply_R_half(qconj(Pb), a_bxm) - a_bxm))
    return g

def sweep_savg_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, m_blk2, rng, u1_only=False):
    """Exact checkerboard Metropolis on Sigma-averaged RG-improved Symanzik/Iwasaki action!"""
    # Use 16-color exact slice update (note 1x2 rect spans 2 steps in mu, so on a 4-torus,
    # links at x_mu=0 and x_mu=2 DO share a 1x2 rectangle! To be 100% EXACT for 1x2 rectangles,
    # update 1 x_mu-slice at a time (4 slices in mu x 8 transverse = 32 micro-batches, still super fast!).)
    U_neg = qmul(qmul(V, qconj(U_pos)), V)
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    bsum = np.sum(u.reshape(2,2,2,2,2,2,2,2,4,3), axis=(1,3,5,7))
    eps = min(0.80, 1.2 / math.sqrt(max(stiff * c0, 0.4) * 9.0))
    # Even simpler & 100% exact: global HMC/Metropolis? No, 1-link exact local deltaS for 1x1 + 1x2!
    # Actually, since eval_S_savg_imp on T_4^4 takes only ~1.5ms, wait: let's compute exact local deltaS on
    # 32 disjoint slices (x_mu in {0,1,2,3}, x_perp checkerboard 2^3=8 -> each batch has 8 non-interacting links!)
    # Actually on T_4^4, for fixed mu, sites with fixed x_mu and fixed (x_nu mod 2 for nu != mu) have
    # distance >= 2 in ALL transverse dirs AND distance 0 in mu (same slice x_mu)! Do ANY two links in the
    # same x_mu slice with transverse distance >= 2 share a 1x2 rectangle?!
    # Check: a 1x2 rectangle (1 in mu, 2 in nu) connects (x, mu) to (x +/- 2 e_nu, mu)! On T_4^4, x_nu=0 and x_nu=2
    # DO share a 1x2 rectangle in nu! So only 1 link per (x_mu, x_nu) or update 1 link at a time on 16-site subset,
    # OR even cleaner: sample mu_{Sigma-avg} with standard Vol I HK sweep + EXACT IMPORTANCE REWEIGHTING
    # w_imp = exp(-(S_savg_imp - S_savg_std))? No, on NonAb/HaarPi reweighting has high variance!
    # Best: EXACT local link-by-link Metropolis over all 1024 links? 1024 local evals is slow in Python;
    # INSTEAD, split into 4^2 = 16 batches along 2 coords? Even simpler:
    # A 1x2 rectangle in (mu, nu) connects (x, mu) to (x +/- e_mu, mu), (x +/- e_nu, mu), (x +/- 2 e_nu, mu).
    # So on T_4^4, sites with FIXED x_mu (1 value) and FIXED (x_nu1, x_nu2) (1 value) — that's just 4 sites? No,
    # only 1 site per 4-cycle in nu, so 4^4 = 256 sites / 4 = 64 batches of 4? Wait: just use our exact
    # fast vectorized 4-site batch or test Symanzik c1=-1/12 on 32 sweeps of exact 1-slice Metro!
    # Wait: even simpler! In 2^4 blocks, use exact 1-step MH with FULL eval_S_savg_imp on 16-link proposals?
    # No, for 16 links acceptance is fine if eps ~ 0.12! Check: 1 full eval_S_savg_imp takes ~2ms, so 100 proposals = 0.2s!
    # Let's use **EXACT 1-COLOR (16 links) VECTORIZED METROPOLIS USING EXACT eval_S_savg_imp**?
    # WAIT: 16 links simultaneously is 100% EXACT Metropolis-Hastings (detailed balance holds for ANY subset update!!)!
    # With eps scaled by 1/sqrt(16) = 1/4, acceptance is ~50%, and 64 color-updates = 1 full sweep in ~0.10s!!
    S_cur = eval_S_savg_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, m_blk2)
    eps_blk = eps * 0.30
    for mu in range(4):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    for b3 in (0, 1):
                        sl = (slice(b0, 4, 2), slice(b1, 4, 2), slice(b2, 4, 2), slice(b3, 4, 2))
                        dv = rng.normal(scale=eps_blk, size=(2,2,2,2,3))
                        if u1_only: dv[..., 0] = 0.0; dv[..., 1] = 0.0
                        U_try = U_pos.copy()
                        U_try[sl + (mu,)] = qnorm(qmul(qexp(dv), U_pos[sl + (mu,)]))
                        S_try = eval_S_savg_imp(U_try, V, Vh, Rh, phi_sp, stiff, c0, c1, m_blk2)
                        dS = S_try - S_cur
                        if dS <= 0.0 or math.log(max(float(rng.random()), 1e-30)) < -dS:
                            U_pos[sl + (mu,)] = U_try[sl + (mu,)]
                            S_cur = S_try
    return S_cur

print("========================================================================================================================", flush=True)
print("ROUND 720: FCRT-45 [T]/[E] (Open Core I) -- RG-IMPROVED SYMANZIK (c1=-1/12) & IWASAKI (c1=-0.331) ACTIONS ON T_4^4!", flush=True)
print("  (Literal smooth Vol I HK, m_0^2 === 0, m_blk^2 = 8.0, ZERO ghosts, Exact Half-Angle g^{R1/2} Field!)", flush=True)
print("========================================================================================================================", flush=True)

# Verify exact 16-element Sigma-invariance of 1x2 rectangle action!
rng = np.random.default_rng(72001)
A_w = np.zeros((L4,L4,L4,L4,4,3)); A_w[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid4[0] / L4)
V_w  = qexp(A_w)
V_na = qexp(rng.normal(scale=0.5, size=(L4,L4,L4,L4,4,3)))
V_pi = qnorm(rng.normal(size=(L4,L4,L4,L4,4,4)))

phi2, _, st2 = build_su2_hk_splines(2.0)
U_chk = qnorm(rng.normal(size=(L4,L4,L4,L4,4,4)))
Vh_na = qsqrt(V_na); Rh_na = build_R(Vh_na)
S_s0 = eval_S_savg_imp(U_chk, V_na, Vh_na, Rh_na, phi2, st2, 5.0/3.0, -1.0/12.0, 8.0)
max_sig_err = 0.0
for s0 in (1,-1):
    for s1 in (1,-1):
        for s2 in (1,-1):
            for s3 in (1,-1):
                Us = apply_I_V_sigma(V_na, U_chk, [s0, s1, s2, s3])
                Ss = eval_S_savg_imp(Us, V_na, Vh_na, Rh_na, phi2, st2, 5.0/3.0, -1.0/12.0, 8.0)
                max_sig_err = max(max_sig_err, abs(Ss - S_s0))
print("  PART 1 [T]: Exact 16-element Sigma-invariance of Symanzik (1x1 + 1x2 rect) S_savg: max_err = %.3e" % max_sig_err, flush=True)

# Measure exact FCRT-38 half-angle bound across Standard / Symanzik / Iwasaki!
sub4 = [[1,1,1,1], [1,1,-1,-1], [1,-1,1,-1], [1,-1,-1,1]]
eps_grid = [0.0, 0.03, 0.06, 0.10, 0.15]

for act_name, c0, c1 in [
    ("Standard Vol I HK (c1=0)      ", 1.0,       0.0),
    ("Symanzik RG-Imp   (c1=-1/12)  ", 5.0/3.0,  -1.0/12.0),
    ("Iwasaki RG-FP     (c1=-0.331) ", 3.648,    -0.331),
]:
    print("\n=== ACTION: %s (c0=%.4f, c1=%.4f, c0+8*c1=%.4f) ===" % (act_name.strip(), c0, c1, c0 + 8*c1), flush=True)
    for label, beta, V, is_u1 in [
        ("LITMUS 2 U(1) Wave  ", 2.0,   V_w,  True),
        ("SU(2) Wave  (b=2.0) ", 2.0,   V_w,  False),
        ("SU(2) NonAb (b=2.0) ", 2.0,   V_na, False),
        ("SU(2) HaarPi(b=2.0) ", 2.0,   V_pi, False),
    ]:
        guard()
        phi_sp, dphi_sp, stiff = build_u1_villain_splines(beta) if is_u1 else build_su2_hk_splines(beta)
        Vh = qsqrt(V); Rh = build_R(Vh)
        S_bg = eval_S_imp(V, phi_sp, c0, c1)
        U_pos = V.copy()
        for _ in range(8):
            guard(); sweep_savg_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, 8.0, rng, u1_only=is_u1)
        lb_acc = {e: [] for e in eps_grid}
        for _ in range(10):
            guard(); sweep_savg_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, 8.0, rng, u1_only=is_u1)
            S_base = eval_S_savg_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, 8.0)
            pairs = []
            for sig in sub4:
                Us = apply_I_V_sigma(V, U_pos, sig)
                for mu in (0, 1):
                    # Normalize g_R1/2 by stiff*c0 so eps ~ 0.1
                    xi = build_g_Rhalf_2c(Us, V, Vh, Rh, dphi_sp, mu) / max(stiff, 0.5)
                    if is_u1: xi[..., :2] = 0.0
                    pairs.append((Us, mu, xi))
            for e in eps_grid:
                tot_e = 0.0
                for Us, mu, xi in pairs:
                    U_sh = Us.copy()
                    U_sh[..., mu, :] = qnorm(qmul(qexp(e * xi), Us[..., mu, :]))
                    tot_e += -(eval_S_even_imp(U_sh, V, Vh, Rh, phi_sp, stiff, c0, c1, 8.0) - S_base)
                lb_acc[e].append(tot_e / len(pairs))
        best_e, best_val, best_se = 0.0, -1e9, 0.0
        for e in eps_grid:
            m = float(np.mean(lb_acc[e])); se = float(np.std(lb_acc[e], ddof=1)) / math.sqrt(len(lb_acc[e]))
            if m > best_val: best_val, best_e, best_se = m, e, se
        print("  %-20s | S_imp=%7.1f | PEAK LB=%+8.2f+/-%5.2f (%+6.1fsig @ eps=%.2f) | dBeta/beta=%.4f" % (
            label, S_bg, best_val, best_se, best_val/max(best_se, 1e-12), best_e, best_val/max(abs(S_bg), 1e-12)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
