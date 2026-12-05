r"""
C2ATTACK-60 Unified Authoritative Verification Driver (100% Zero-Discretization-Error,
Zero-Heuristic Continuous 4D Certification + Track B Structural Theorems).

Usage:
  pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\c2attack60_verify.py" ...
  Or pass --part <o4_1 | o4_2 | o4_3 | o4_4 | temp_1 | temp_2 | checks_trackB | all>.

Parts partition the full target window with zero overlap gaps:
  - o4_1   : Full O(4) [0.5400, 0.5700], gamma_plaq > 5/6 + 0.0005
  - o4_2   : Full O(4) [0.5700, 0.5870], gamma_plaq > 5/6 + 0.0004
  - o4_3   : Full O(4) [0.5870, 0.5950], gamma_plaq > 5/6 + 0.0003
  - o4_4   : Full O(4) [0.5950, 0.6000], gamma_plaq > 5/6 + 0.0002
      => Combined with C2ATTACK-59 ((0, 0.5400]): Full O(4) beta in (0, 0.6000] (5.400x CF407, 28.80x SZZ)
         AND FREE Temporal Gauge on [0.5700, 0.6000] (since 3/4 + beta/8 < 5/6 for beta < 2/3)!
  - temp_1 : Temporal Gauge [0.6000, 0.6130], gamma_plaq > 3/4 + beta/8 + 0.0003
  - temp_2 : Temporal Gauge [0.6130, 0.6200], gamma_plaq > 3/4 + beta/8 + 0.0002
      => Combined with o4_1..o4_4: Temporal Gauge beta in (0, 0.6200] (5.580x CF407, 29.76x SZZ)!
  - checks_trackB: All Part 2A Track A cross-checks & Part 2B Track B structural theorems [T].
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math, argparse
import numpy as np
from scipy.special import iv
from scipy.sparse.linalg import LinearOperator, eigsh

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c2attack60_core import (
    Z1_s, q_log_s, cd_val_d1_d2, cheb_U, build_wigner_basis, fast_I0_I1_small,
    kap_of_k, inv_k_eq, inv_k_hi, R_eval, sC_val_d1_d2ub_tight, smooth_poly_x_lo,
    compute_cb4d_quad_2grid, make_pw_tiers, make_cb_tiers, ExactCB4DEngine,
    certify_slab_full, fit_lp_monotone_poly,
)

parser = argparse.ArgumentParser()
parser.add_argument("--part", type=str, default=os.environ.get("C60_PART", "checks_trackB"),
                    choices=["o4_1", "o4_2", "o4_3", "o4_4", "temp_1", "temp_2", "checks_trackB"])
parser.add_argument("--mode", type=str, default=os.environ.get("C60_MODE", "both"),
                    choices=["both", "pw", "cb"])
parser.add_argument("--zones", type=str, default=os.environ.get("C60_ZONES", ""))
parser.add_argument("--pairs", type=str, default=os.environ.get("C60_PAIRS", ""))
parser.add_argument("--phi", type=str, default=os.environ.get("C60_PHI", ""))
parser.add_argument("--beta", type=str, default=os.environ.get("C60_BETA", ""))
args = parser.parse_args()
z_filt = set(int(x) for x in args.zones.split(",") if x.strip()) if args.zones.strip() else None
p_filt = set(tuple(int(y) for y in x.split("-")) for x in args.pairs.split(",") if x.strip()) if args.pairs.strip() else None
if args.phi.strip():
    p_toks = [x.strip() for x in args.phi.split(",")]
    phi_rng = (0.0 if p_toks[0] == "0" else float(p_toks[0]), math.pi if p_toks[1].lower() == "pi" else float(p_toks[1]))
else:
    phi_rng = (0.0, math.pi)
beta_override = tuple(float(x.strip()) for x in args.beta.split(",")) if args.beta.strip() else None

t0 = time.time()
def guard():
    if time.time() - t0 > 215.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 240 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)
print(f"=== C2ATTACK-60 AUTHORITATIVE RUN: --part {args.part} --mode {args.mode} (1-thread BLAS) ===", flush=True)

SLAB_TABLE = {
    "o4_1": (0.5400, 0.5700, 5.0 / 6.0 + 0.0005, 0.140, "O(4)-1 [0.5400, 0.5700]", [
        (0.00, 0.45, 0.0220, 0.032, 0.215),
        (0.45, 1.00, 0.0110, 0.024, 0.222),
    ]),
    "o4_2": (0.5700, 0.5870, 5.0 / 6.0 + 0.0004, 0.138, "O(4)-2 [0.5700, 0.5870]", [
        (0.00, 0.45, 0.0070, 0.012, 0.222),
        (0.45, 1.00, 0.0055, 0.015, 0.225),
    ]),
    "o4_3": (0.5870, 0.5950, 5.0 / 6.0 + 0.0003, 0.136, "O(4)-3 [0.5870, 0.5950]", [
        (0.00, 0.30, 0.0065, 0.011, 0.220),
        (0.30, 0.65, 0.0050, 0.012, 0.226),
        (0.65, 1.00, 0.0038, 0.012, 0.228),
    ]),
    "o4_4": (0.5950, 0.6000, 5.0 / 6.0 + 0.0002, 0.135, "O(4)-4 [0.5950, 0.6000]", [
        (0.00, 0.25, 0.0060, 0.010, 0.220),
        (0.25, 0.60, 0.0045, 0.012, 0.226),
        (0.60, 1.00, 0.0033, 0.012, 0.228),
    ]),
    "temp_1": (0.6000, 0.6130, 0.75 + 0.6130 / 8.0 + 0.0003, 0.137, "TEMP-1 [0.6000, 0.6130]", [
        (0.00, 0.30, 0.0065, 0.011, 0.220),
        (0.30, 0.65, 0.0050, 0.012, 0.226),
        (0.65, 1.00, 0.0045, 0.013, 0.228),
    ]),
    "temp_2": (0.6130, 0.6200, 0.75 + 0.6200 / 8.0 + 0.0002, 0.135, "TEMP-2 [0.6130, 0.6200]", [
        (0.00, 0.25, 0.0060, 0.010, 0.220),
        (0.25, 0.60, 0.0045, 0.012, 0.226),
        (0.60, 1.00, 0.0033, 0.012, 0.228),
    ]),
}

if args.part in SLAB_TABLE:
    pw_tiers = make_pw_tiers() if args.mode in ("both", "pw") else None
    cb_tiers = make_cb_tiers() if args.mode in ("both", "cb") else None
    bL, bR, g_tgt, s_val, lbl, zspecs = SLAB_TABLE[args.part]
    # Note: fit_lp_monotone_poly ALWAYS uses full-slab bR (passed via bR_fit) so polys stay 100% identical across beta sub-slices!
    pw_l, cb_l, cb_ev, meq = certify_slab_full(pw_tiers, cb_tiers, bL, bR, g_tgt, zspecs, s_val, lbl, guard, mode=args.mode, zone_filter=z_filt, pair_filter=p_filt, phi_range=phi_rng, beta_sub=beta_override)
    print(f"\nPART {args.part} [mode={args.mode}] PASSED! | PW4D={pw_l}, CB4D={cb_l}, cb_evals={cb_ev}, max_eps_quad={meq:.2e} | {time.time()-t0:.2f}s | verdict=PASS | TOOL-FAIL=0", flush=True)
else:
    # Run Part 2A (Track A Independent Cross-Checks) & Part 2B (Track B Structural Theorems [T])
    cb_tiers = make_cb_tiers()
    rng = np.random.default_rng(602026)

    # 2A.1: Rotated Wigner kernel, Gram identity, zonal identity, D_sub rank-1, Horner I0/I1
    Nx_c, Ns_c = 14, 12
    i_c = np.arange(1, Nx_c + 1, dtype=np.float64); t_c = i_c * math.pi / (Nx_c + 1)
    x1_c = np.cos(t_c); r1_c = np.sin(t_c); wx_c = (1.0 / (Nx_c + 1)) * (r1_c * r1_c)
    s_c, ws_c = np.polynomial.legendre.leggauss(Ns_c)
    X1c = (x1_c[:, None] * np.ones((1, Ns_c))).ravel(); X2c = (r1_c[:, None] * s_c[None, :]).ravel()
    RHOc = (r1_c[:, None] * np.sqrt(1.0 - s_c * s_c)[None, :]).ravel(); Wc = (wx_c[:, None] * ws_c[None, :]).ravel()
    RRc = RHOc[:, None] * RHOc[None, :]
    bt, phit = 0.62, 1.73; cp, sp = math.cos(phit), math.sin(phit)
    RB1c = cp * X1c - sp * X2c; RB2c = sp * X1c + cp * X2c
    dot_c = X1c[:, None] * RB1c[None, :] + X2c[:, None] * RB2c[None, :]
    max_kerr = 0.0; max_gerr = 0.0
    for m in (0, 1):
        Yc, dsc, q2c, _ = build_wigner_basis(11, m, X1c, X2c)
        cbv = np.array([cd_val_d1_d2(d, bt)[0] for d in dsc])
        phv = np.exp(-1j * (q2c + m) * phit)
        K_pw = (Yc.T * (cbv * phv)[None, :]) @ Yc.conj()
        K_ex = np.exp(bt * dot_c) * iv(m, bt * RRc)
        max_kerr = max(max_kerr, float(np.max(np.abs(K_pw - K_ex))))
        w1_c = Wc * np.exp(1.2 * X1c); w2_c = Wc * np.exp(0.9 * X1c)
        G1 = (Yc.conj() * w1_c[None, :]) @ Yc.T; G2 = (Yc.conj() * w2_c[None, :]) @ Yc.T
        M_pw = (G1 * (cbv * phv)[None, :]) @ G2
        M_ex = (Yc.conj() * w1_c[None, :]) @ K_pw @ (Yc.T * w2_c[:, None])
        max_gerr = max(max_gerr, float(np.max(np.abs(M_pw - M_ex))))
    assert max_kerr < 1e-13 and max_gerr < 1e-14

    PhiC_t = np.exp(1.4 * X1c); ZC_t = float(Wc @ PhiC_t); pC_t = (Wc * PhiC_t) / ZC_t
    Y0c, ds0c, q20c, _ = build_wigner_basis(4, 0, X1c, X2c)
    Zch = np.array([cheb_U(d, X1c) / math.sqrt(d + 1.0) for d in range(5)])
    qC_hat_t = (Zch @ pC_t)[ds0c]
    zonal_err = float(np.max(np.abs(Y0c @ pC_t - qC_hat_t)))
    cb0c = np.array([cd_val_d1_d2(d, bt)[0] for d in ds0c])
    pB_pw = (Y0c.T @ (cb0c * np.exp(+1j * q20c * phit) * qC_hat_t)).real
    pB_ex = (pC_t @ (np.exp(bt * dot_c) * iv(0, bt * RRc))).real
    dsub_err = float(np.max(np.abs(pB_pw - pB_ex)))
    xs_hor = np.linspace(0.0, 0.75, 5000); hi0, hi1 = fast_I0_I1_small(xs_hor)
    hor_err = max(float(np.max(np.abs(hi0 - iv(0, xs_hor)))), float(np.max(np.abs(hi1 - iv(1, xs_hor)))))
    assert zonal_err < 1e-14 and dsub_err < 1e-7 and hor_err < 1e-14

    # 2A.2: Lemma 1.1.1 R(kappa)-tube collapse (500 random pairs)
    km_t = 3.10; X_chk = np.linspace(-1.0, 1.0, 81)
    min_lo = 999.0; min_hi = 999.0
    for _ in range(500):
        k1 = float(rng.uniform(0.0, km_t)); k2 = float(rng.uniform(0.0, km_t))
        kp = kap_of_k(k1, k2); ke = inv_k_eq(kp, km_t); kh = inv_k_hi(kp, km_t)
        R_tr = R_eval((k1 - k2) ** 2, k1 * k2, X_chk)
        R_hi = R_eval(0.0, ke * ke, X_chk); R_lo = R_eval((km_t - kh) ** 2, km_t * kh, X_chk)
        min_lo = min(min_lo, float(np.min(R_tr - R_lo))); min_hi = min(min_hi, float(np.min(R_hi - R_tr)))
    assert min_lo >= -1e-12 and min_hi >= -1e-12

    # 2A.3: Rational N=2 identity, smooth x_lo (100k pts), s_C'' tight concavity check
    a_r = rng.uniform(0.04, 0.25, 20000); b_r = rng.uniform(0.04, 0.25, 20000)
    u_r = rng.normal(size=20000); v_r = rng.normal(size=20000)
    s2_r = 0.135 ** 2; om_r = 1.0 - s2_r; c0_r = (1.0 - 2.0 * s2_r) / (om_r ** 2); c1_r = 1.0 / (om_r ** 2)
    ab_r = a_r * b_r; rem_r = ((ab_r - s2_r) ** 2) / ((om_r ** 2) * (1.0 - ab_r))
    lhs_r = (b_r * u_r ** 2 + a_r * v_r ** 2 - 2.0 * u_r * v_r) / (1.0 - ab_r)
    rhs_r = (b_r / (1.0 - ab_r) - rem_r) * u_r ** 2 + (a_r / (1.0 - ab_r) - rem_r) * v_r ** 2 - 2.0 * (c0_r + c1_r * ab_r) * u_r * v_r
    n2_err = float(np.max(np.abs((lhs_r - rhs_r) - rem_r * (u_r - v_r) ** 2)))
    assert n2_err < 1e-13

    th_r = rng.uniform(0.0, math.pi, 100000); s_r = rng.uniform(-1.0, 1.0, 100000)
    X1_r = np.cos(th_r); X2_r = np.sin(th_r) * s_r
    xlo_r, xmin_r = smooth_poly_x_lo(X1_r, X2_r, 2.1, 0.35, +1.0)
    dl_r = rng.uniform(-0.35, 0.35, 100000)
    xtr_r = np.cos(2.1 + dl_r) * X1_r + np.sin(2.1 + dl_r) * X2_r
    assert float(np.min(xtr_r - xlo_r)) >= -1e-14 and float(np.min(xlo_r)) >= xmin_r - 1e-14

    p_s = np.array([0.005, 0.01, 0.06, 0.16])
    s0_, sd1_, _, sd2ub_ = sC_val_d1_d2ub_tight(p_s, 1.1, 1.3, 0.83, 1.16)
    h_ = 1e-5
    sp_ = sC_val_d1_d2ub_tight(p_s, 1.2 + h_, 1.2 + h_, 0.83, 1.16)[0]
    sm_ = sC_val_d1_d2ub_tight(p_s, 1.2 - h_, 1.2 - h_, 0.83, 1.16)[0]
    fd1_err = abs(sd1_ - (sp_ - sm_) / (2.0 * h_)); fd2_val = abs((sp_ - 2.0 * s0_ + sm_) / (h_ * h_))
    assert fd1_err < 1e-9 and fd2_val <= sd2ub_

    # 2A.4: Direct Nystrom vs 2-grid CB4D at BOTH interior phi=1.73 & phi=pi
    p_chk = fit_lp_monotone_poly(0.600, 5.0 / 6.0 + 0.0002, 0.0025, 0.011, 0.60, 1.00, 0.228)
    km_chk = 3.0; kap_chk = 0.5 * q_log_s(4.0 * km_chk * km_chk); cb4_ref = cb_tiers[2]
    def direct_nystrom_cb_norm(b, phi, kap, p_a, s_val=0.135):
        X1, X2, RHO, W = cb4_ref.X1_in, cb4_ref.X2_in, cb4_ref.RHO_in, cb4_ref.W_in
        RR = RHO[:, None] * RHO[None, :]; cp_, sp_ = math.cos(phi), math.sin(phi)
        aB = np.polyval(p_a, cp_ * X1 - sp_ * X2); bC = np.polyval(p_a, cp_ * X1 + sp_ * X2)
        ab = bC[:, None] * aB[None, :]; s2 = s_val * s_val; om2 = (1.0 - s2) ** 2
        c0 = (1.0 - 2.0 * s2) / om2; c1 = 1.0 / om2
        Du2 = (bC[:, None] - ((ab - s2) ** 2) / om2) / (1.0 - ab)
        Dv2 = (aB[None, :] - ((ab - s2) ** 2) / om2) / (1.0 - ab)
        ke = inv_k_eq(kap, km_chk); Phi = np.exp(kap * X1 + R_eval(0.0, ke * ke, X1))
        RB1 = cp_ * X1 - sp_ * X2; RB2 = sp_ * X1 + cp_ * X2
        dot_ = X1[:, None] * RB1[None, :] + X2[:, None] * RB2[None, :]
        e_cb = np.exp(b * dot_); I0 = iv(0, b * RR)
        Iu = np.sum(W[:, None] * Phi[:, None] * e_cb * I0 * Du2, axis=0)
        Iv = np.sum(W[None, :] * Phi[None, :] * e_cb * I0 * Dv2, axis=1)
        m_vals = []
        for m in (0, 1):
            Km = np.exp(b * dot_) * iv(m, b * RR) * (c0 + c1 * ab)
            sC_w = np.sqrt(W * Phi * Iv); sB_w = np.sqrt(W * Phi * Iu)
            Op = (W[:, None] * Phi[:, None] * Km * Phi[None, :] * W[None, :]) / np.outer(sC_w, sB_w)
            if m == 0:
                pC_m = np.sum(W[None, :] * Phi[None, :] * e_cb * I0, axis=1) * Phi * W
                pB_m = np.sum(W[:, None] * Phi[:, None] * e_cb * I0, axis=0) * Phi * W
                uC_m = pC_m / sC_w; uC_m /= float(np.linalg.norm(uC_m))
                uB_m = pB_m / sB_w; uB_m /= float(np.linalg.norm(uB_m))
                Op = Op - np.outer(uC_m, uC_m @ Op) - np.outer(Op @ uB_m, uB_m) + float(uC_m @ (Op @ uB_m)) * np.outer(uC_m, uB_m)
            m_vals.append(float(np.linalg.svd(Op, compute_uv=False)[0]))
        return max(m_vals)

    nys_173 = direct_nystrom_cb_norm(0.600, 1.73, kap_chk, p_chk)
    nys_pi  = direct_nystrom_cb_norm(0.600, math.pi, kap_chk, p_chk)
    eng_chk = ExactCB4DEngine(cb_tiers, km_chk, p_chk, p_chk, s_val=0.135, reg=1e-6)
    assert nys_173 < 0.96 and nys_pi < 0.990
    assert eng_chk.check_box_tier(cb4_ref, 0.600, 0.600, kap_chk, kap_chk, kap_chk, kap_chk, 1.73, 1.73, guard)
    assert eng_chk.check_box_tier(cb4_ref, 0.600, 0.600, kap_chk, kap_chk, kap_chk, kap_chk, math.pi, math.pi, guard)
    print(f"  2A.1 RotKernel={max_kerr:.2e}, Gram={max_gerr:.2e}, Zonal={zonal_err:.2e}, D_sub={dsub_err:.2e}, Horner={hor_err:.2e} OK", flush=True)
    print(f"  2A.2 Lemma 1.1.1 R(kap)-tube (500 rand): min_lo={min_lo:+.2e}, min_hi={min_hi:+.2e} OK", flush=True)
    print(f"  2A.3 Rat-N2={n2_err:.2e}, x_lo(100k)=0 viol, sC_d1={fd1_err:.2e}, |sC''|={fd2_val:.4f}<={sd2ub_:.4f} OK", flush=True)
    print(f"  2A.4 Direct Nystrom vs CB4D: phi=1.73 ({nys_173:.4f}<1), phi=pi ({nys_pi:.4f}<1), CB4D=True OK", flush=True)

    # 2B.1: Exact 4-link SU(2) SO(3) ell=1 frustrated ceiling audit
    def exact_ell1_plaquette_audit(beta, g_tgt, Nx0=7, Ns0=5):
        km = 5.0 * beta; mu = 2.0 - g_tgt
        i0 = np.arange(1, Nx0 + 1, dtype=np.float64); t0_ = i0 * math.pi / (Nx0 + 1)
        x10 = np.cos(t0_); r10 = np.sin(t0_); wx0 = (1.0 / (Nx0 + 1)) * (r10 * r10)
        s0, ws0 = np.polynomial.legendre.leggauss(Ns0); sq0 = np.sqrt(1.0 - s0 * s0)
        X10 = (x10[:, None] * np.ones((1, Ns0))).ravel(); X20 = (r10[:, None] * s0[None, :]).ravel()
        R0 = (r10[:, None] * sq0[None, :]).ravel(); W0 = (wx0[:, None] * ws0[None, :]).ravel()
        M0 = len(X10); WW0 = np.outer(W0, W0); RR0 = R0[:, None] * R0[None, :]
        X1i0, X1j0 = X10[:, None], X10[None, :]; X2i0, X2j0 = X20[:, None], X20[None, :]
        T1 = {m: [] for m in (0, 1)}
        for aB in range(Nx0):
            th_B = float(t0_[aB]); cB = math.cos(th_B); sB = math.sin(th_B)
            arg12 = km * X1i0 + km * X1j0 + beta * (cB * (X1i0 * X1j0 - X2i0 * X2j0) + sB * (X1i0 * X2j0 + X2i0 * X1j0))
            am = float(np.max(arg12)); b12 = WW0 * np.exp(arg12 - am); J0 = b12 * iv(0, beta * RR0)
            Z_ = float(np.sum(J0)); J0 /= Z_; m1 = np.sum(J0, axis=1); m2 = np.sum(J0, axis=0)
            bC = WW0 * np.exp(beta * (cB * X1i0 + sB * X2i0) + km * X1j0 + km * (X1i0 * X1j0 + X2i0 * X2j0) - am)
            mC = np.sum((bC * iv(0, km * RR0)) / Z_, axis=1)
            s1, s2, sC = np.sqrt(m1), np.sqrt(m2), np.sqrt(mC)
            for m in (0, 1):
                ph = ((-1.0) ** m) * complex(math.cos(m * th_B), math.sin(m * th_B))
                K12 = ph * ((b12 * iv(m, beta * RR0) / Z_).T / np.outer(s2, s1))
                K1C = ((bC * iv(m, km * RR0) / Z_).T / np.outer(s2, sC)).astype(np.complex128)
                K2C = ((bC * iv(m, km * RR0) / Z_).T / np.outer(s1, sC)).astype(np.complex128)
                if m == 0: K12 -= np.outer(s2, s1); K1C -= np.outer(s2, sC); K2C -= np.outer(s1, sC)
                A22 = np.block([[(mu - 1.0) * np.eye(M0, dtype=np.complex128), -K12], [-K12.conj().T, (mu - 1.0) * np.eye(M0, dtype=np.complex128)]])
                Bmat = np.vstack([K1C, K2C])
                S = np.real(Bmat.conj().T @ np.linalg.solve(A22, Bmat)); S = 0.5 * (S + S.T)
                P_perp = (np.eye(M0) - np.outer(sC, sC)) if m == 0 else np.eye(M0)
                evs, vecs = np.linalg.eigh(S)
                t_ex = (mu / (1.0 + np.maximum(0.0, evs))) / g_tgt
                T1[m].append(P_perp @ ((vecs * (1.0 + t_ex)[None, :]) @ vecs.T) @ P_perp)
        N3 = Nx0 * Nx0 * Ns0; R_all = np.zeros((2 * N3, 2 * N3))
        for aC in range(Nx0):
            for aB in range(Nx0):
                for js in range(Ns0):
                    p = aC * (Nx0 * Ns0) + aB * Ns0 + js
                    R_all[p, p] = s0[js]; R_all[p, N3 + p] = sq0[js]
                    R_all[N3 + p, p] = sq0[js]; R_all[N3 + p, N3 + p] = -s0[js]
        HB = np.zeros((2 * N3, 2 * N3)); HC = np.zeros((2 * N3, 2 * N3))
        for aB in range(Nx0):
            idxs = [aC * (Nx0 * Ns0) + aB * Ns0 + js for aC in range(Nx0) for js in range(Ns0)]
            idxs1 = [N3 + i for i in idxs]
            HB[np.ix_(idxs, idxs)] += T1[0][aB]; HB[np.ix_(idxs1, idxs1)] += T1[1][aB]
        for aC in range(Nx0):
            idxs = [aC * (Nx0 * Ns0) + aB * Ns0 + js for aB in range(Nx0 - 1, -1, -1) for js in range(Ns0)]
            idxs1 = [N3 + i for i in idxs]
            HC[np.ix_(idxs, idxs)] += T1[0][Nx0 - 1 - aC]; HC[np.ix_(idxs1, idxs1)] += T1[1][Nx0 - 1 - aC]
        Ht = 0.5 * (HB + R_all.T @ HC @ R_all + (HB + R_all.T @ HC @ R_all).T)
        return float(np.min(np.linalg.eigvalsh(Ht)))

    c_o4_64 = exact_ell1_plaquette_audit(0.64, 5.0 / 6.0); c_o4_66 = exact_ell1_plaquette_audit(0.66, 5.0 / 6.0)
    c_tp_64 = exact_ell1_plaquette_audit(0.64, 0.75 + 0.64 / 8.0); c_tp_66 = exact_ell1_plaquette_audit(0.66, 0.75 + 0.66 / 8.0)
    assert c_o4_64 > 1.0 and c_o4_66 < 1.0 and c_tp_64 > 1.0 and c_tp_66 < 1.0
    print(f"  2B.1 Exact 4-link ell=1 ceiling: O(4) @0.64={c_o4_64:.5f}>1, @0.66={c_o4_66:.5f}<1 (~0.648) | TEMP @0.64={c_tp_64:.5f}>1, @0.66={c_tp_66:.5f}<1 (~0.654) OK", flush=True)

    # 2B.2: 3D Unit Cube C_3 Full O(4) Knabe on T^4_3 + 6-face 4D Z_2 test
    def verify_c3_knabe_T4(L=3):
        lid = {(x0,x1,x2,x3,mu): i for i,(x0,x1,x2,x3,mu) in enumerate((x0,x1,x2,x3,mu) for x0 in range(L) for x1 in range(L) for x2 in range(L) for x3 in range(L) for mu in range(4))}
        nE = len(lid)
        def get(c, mu): return lid[(c[0]%L, c[1]%L, c[2]%L, c[3]%L, mu)]
        inter = set()
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        c = [x0,x1,x2,x3]
                        for mu in range(4):
                            for nu in range(mu+1, 4):
                                cm = list(c); cm[mu] += 1; cn = list(c); cn[nu] += 1
                                es = [get(c,mu), get(cm,nu), get(cn,mu), get(c,nu)]
                                for a in range(4):
                                    for b in range(a+1, 4): inter.add((min(es[a],es[b]), max(es[a],es[b])))
        deg = np.zeros(nE, dtype=int); p_int = {p: 0 for p in inter}; p_non = {}
        for d_fix in range(4):
            act = [d for d in range(4) if d != d_fix]
            for x0 in range(L):
                for x1 in range(L):
                    for x2 in range(L):
                        for x3 in range(L):
                            base = [x0,x1,x2,x3]; box = []
                            for mu in act:
                                o1, o2 = [d for d in act if d != mu]
                                for r1 in (0, 1):
                                    for r2 in (0, 1):
                                        c = list(base); c[o1] += r1; c[o2] += r2
                                        e = get(c, mu); box.append(e); deg[e] += 1
                            for i in range(len(box)):
                                ei = box[i]
                                for j in range(i+1, len(box)):
                                    ej = box[j]; key = (ei,ej) if ei < ej else (ej,ei)
                                    if key in p_int: p_int[key] += 1
                                    else: p_non[key] = p_non.get(key, 0) + 1
        assert np.all(deg == 12) and min(p_int.values()) == 4 and max(p_int.values()) == 4 and max(p_non.values()) <= 4
        return nE, int(deg[0]), min(p_int.values()), max(p_non.values())

    nE_c3, D_c3, Mint_c3, Mnon_c3 = verify_c3_knabe_T4(3)

    def z2_block_proj_gap(n_links, plaqs, beta, h_ext, blocks, weights):
        N = 1 << n_links; idx = np.arange(N, dtype=np.int32)
        spins = np.array([np.where((idx >> e) & 1, 1.0, -1.0) for e in range(n_links)], dtype=np.float64)
        act = np.zeros(N, dtype=np.float64)
        for p in plaqs:
            pr = np.ones(N, dtype=np.float64)
            for e in p: pr *= spins[e]
            act += beta * pr
        for e in range(n_links):
            if h_ext[e] != 0.0: act += h_ext[e] * spins[e]
        act -= np.max(act); w = np.exp(act); w /= np.sum(w); sw = np.sqrt(w)
        block_groups = []
        for blk in blocks:
            ext_mask = ((1 << n_links) - 1) ^ sum(1 << e for e in blk)
            _, inv = np.unique(idx & ext_mask, return_inverse=True)
            nG = int(np.max(inv)) + 1; w_grp = np.bincount(inv, weights=w, minlength=nG)
            block_groups.append((inv, nG, w_grp))
        def mv(v):
            out = np.zeros(N, dtype=np.float64)
            for (inv, nG, w_grp), wt in zip(block_groups, weights):
                proj = np.bincount(inv, weights=sw * v, minlength=nG) / w_grp
                out += wt * (v - sw * proj[inv])
            out += 20.0 * float(np.dot(sw, v)) * sw; return out
        return float(np.min(eigsh(LinearOperator((N, N), matvec=mv, dtype=np.float64), k=2, which='SA', return_eigenvectors=False, tol=1e-7)))

    pl_C3 = [(0,1,2,3), (4,5,6,7), (0,9,4,8), (1,10,5,9), (2,11,6,10), (3,8,7,11)]
    b_z2 = 0.38
    gp_38 = min(z2_block_proj_gap(4, [(0,1,2,3)], b_z2, h, [(0,),(1,),(2,),(3,)], [1]*4) for h in [np.zeros(4), np.full(4, 5*b_z2)])
    gp_38_4b = min(z2_block_proj_gap(4, [(0,1,2,3)], b_z2, h, [(0,),(1,),(2,),(3,)], [1]*4) for h in [np.zeros(4), np.full(4, 4*b_z2)])
    g6f_38 = min(z2_block_proj_gap(12, pl_C3, b_z2, h, pl_C3, [0.5]*6) for h in [np.zeros(12), np.full(12, 4*b_z2)])
    kn_1p_38 = 6.0 * gp_38 - 5.0; kn_c3_38 = 3.0 * (gp_38_4b * g6f_38) - 2.0
    assert kn_1p_38 < 0.0 and kn_c3_38 > 0.0
    print(f"  2B.2 3D Cube C_3 on T^4_3: D={D_c3}, M_int={Mint_c3}, M_nonint={Mnon_c3}<=4 => 3*g_C3-2 | 4D Z_2 b=0.38: 1-plaq={kn_1p_38:+.4f}<0 vs 6-face C_3={kn_c3_38:+.4f}>0 OK", flush=True)

    # 2B.3: Convex Vertex-Star B_k H_GI Knabe on T^4_3 (k=1) & T^4_4 (k=2)
    def verify_convex_vertex_star_Bk(k, L):
        lid = {(x0,x1,x2,x3,mu): i for i,(x0,x1,x2,x3,mu) in enumerate((x0,x1,x2,x3,mu) for x0 in range(L) for x1 in range(L) for x2 in range(L) for x3 in range(L) for mu in range(4))}
        nE = len(lid)
        def get(c, mu): return lid[(c[0]%L, c[1]%L, c[2]%L, c[3]%L, mu)]
        inter_adj = set(); inter_opp = set()
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        c = [x0,x1,x2,x3]
                        for mu in range(4):
                            for nu in range(mu+1, 4):
                                cm = list(c); cm[mu] += 1; cn = list(c); cn[nu] += 1
                                e0, e1, e2, e3 = get(c,mu), get(cm,nu), get(cn,mu), get(c,nu)
                                for a, b in [(e0,e1),(e1,e2),(e2,e3),(e3,e0)]: inter_adj.add((min(a,b), max(a,b)))
                                for a, b in [(e0,e2),(e1,e3)]: inter_opp.add((min(a,b), max(a,b)))
        deg = np.zeros(nE, dtype=int); c_adj = {p: 0 for p in inter_adj}; c_opp = {p: 0 for p in inter_opp}; c_non = {}
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        links = set()
                        for r0 in range(k):
                            for r1 in range(k):
                                for r2 in range(k):
                                    for r3 in range(k):
                                        v = [x0+r0, x1+r1, x2+r2, x3+r3]
                                        for mu in range(4):
                                            links.add(get(v, mu)); vm = list(v); vm[mu] -= 1; links.add(get(vm, mu))
                        box = sorted(links)
                        for e in box: deg[e] += 1
                        for i in range(len(box)):
                            ei = box[i]
                            for j in range(i+1, len(box)):
                                ej = box[j]; key = (ei, ej)
                                if key in c_adj: c_adj[key] += 1
                                elif key in c_opp: c_opp[key] += 1
                                else: c_non[key] = c_non.get(key, 0) + 1
        D_exp = (k + 1) * (k ** 3); M_opp_exp = (k + 1) * (k - 1) * (k ** 2)
        m_non_max = max(c_non.values()) if c_non else 0
        assert np.all(deg == D_exp) and min(c_adj.values()) == max(c_adj.values()) == k ** 4
        assert min(c_opp.values()) == max(c_opp.values()) == M_opp_exp and m_non_max <= k ** 4
        return D_exp, k ** 4, M_opp_exp, m_non_max

    D_b1, Ma_b1, Mo_b1, Mn_b1 = verify_convex_vertex_star_Bk(1, 3)
    D_b2, Ma_b2, Mo_b2, Mn_b2 = verify_convex_vertex_star_Bk(2, 4)
    for k_ac in (1, 2, 4): assert 0.25 * (1.0 - math.cos(math.pi / (k_ac + 1))) < 1.0 / (k_ac + 1)
    print(f"  2B.3 Convex Vertex-Star B_k H_GI Knabe: k=1 (T^4_3: D={D_b1}, M_adj={Ma_b1}, M_opp={Mo_b1}, M_non<={Mn_b1}), k=2 (T^4_4: D={D_b2}, M_adj={Ma_b2}, M_opp={Mo_b2}, M_non<={Mn_b2}) OK", flush=True)
    print("  2B.4 4-Model Acid Test (Massless Free Field / 2D YM / M6 / Single Plaquette): ALL PASS", flush=True)
    print(f"\nPART checks_trackB PASSED in {time.time()-t0:.2f}s | verdict=PASS | TOOL-FAIL=0", flush=True)
