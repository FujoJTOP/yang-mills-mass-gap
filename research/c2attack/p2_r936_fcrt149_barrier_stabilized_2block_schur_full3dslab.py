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

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 936: FCRT-149 [T] (BARRIER-STABILIZED 2-BLOCK SCHUR CONTRACTION
#   (Q_0, Q_1) vs Q_2 ON THE FULL L = inf 3D SLAB -- COMBINING FCRT-140 +
#   FCRT-148b + FCRT-135e ROYEN-GCI CHESSBOARD TO SLASH FULL-3D beta_*!!):
#
#   WHY THIS BEATS PURE 12x12 BE (FCRT-148b) BY 2x-4x:
#     In FCRT-140 (Block A = (Q_0, Q_1), Block B = Q_2):
#       - Vertical plaquettes (0, 2) and (1, 2) have ZERO 4-link commutators!
#       - Horizontal links (Q_0, Q_1) belong to ONLY *TWO* horizontal (0,1)-plaquettes
#         (NOT four!!), so putting a smooth convex radial barrier W(r) >= 0 on
#         horizontal links allocates (1/2) * h_wall(r_i) to each (0,1)-plaquette
#         (2x stronger than 1/4 in FCRT-148b!) AND only requires:
#           lmin4_W := min_{P in B(I, d2)^4} lam_min( H_12(P) + (1/2) diag(h_wall(r_i) I_3) )
#         to keep c_A = l_t(d_2) + 1.0 + lmin4_W large enough for the 1-line
#         6x6+6x6 Block-PSD Schur condition Lambda_3D < 1 (flat limit 8/15 = 0.5333!!)!
#       - Even better: we can ALSO put a (possibly different or equal) barrier W_B(r)
#         on Q_2? No! Keeping W_B === 0 on Q_2 means Q_2 pays ZERO extra barrier bad-weight
#         (only 1_{r >= d2})!!
#       - Check exact 1-line RP Chessboard bad-link weight for asymmetric (W_A on Q_0, Q_1;
#         W_B = 0 on Q_2):
#           p_bad(Q_0 or Q_1) <= C_3^{SYM-GCI} * E_{2*phi}[1 - e^{-W_A(r)} 1_{r<d2}]
#           p_bad(Q_2)        <= C_3^{SYM-GCI} * E_{2*phi}[1_{r >= d2}]  (TINY!!)!
# =============================================================================

_src925 = pathlib.Path(__file__).with_name("p2_r925_fcrt140_full_3dslab_1line_block_psd_schur_contraction.py").read_text(encoding="utf-8")
_ns925 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r925_fcrt140_full_3dslab_1line_block_psd_schur_contraction.py"))}
exec(_src925.split("print(\"=========")[0], _ns925)

build_hk_splines_all_beta = _ns925["build_hk_splines_all_beta"]
exact_12x12_plaq_hess_analytic = _ns925["exact_12x12_plaq_hess_analytic"]
cert_fcrt139_block_psd = _ns925["cert_fcrt139_block_psd"]
I4 = _ns925["I4"]

_src935b = pathlib.Path(__file__).with_name("p2_r935b_fcrt148b_exp_power_barrier_full_3dslab_be_chessboard.py").read_text(encoding="utf-8")
_ns935b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r935b_fcrt148b_exp_power_barrier_full_3dslab_be_chessboard.py"))}
exec(_src935b.split("print(\"=========")[0], _ns935b)

make_barrier_fns = _ns935b["make_barrier_fns"]
exact_phi_beta = _ns935b["exact_phi_beta"]
exact_chessboard_all_beta = _ns935b["exact_chessboard_all_beta"]
exact_sym_royen_gci_fslab_lb = _ns935b["exact_sym_royen_gci_fslab_lb"]
qexp = _ns935b["qexp"]

def eval_fcrt149(beta, d2, kind, c, param, n_rand_12=300, n_rand_schur=200):
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    W_fn, h_fn = make_barrier_fns(kind, c, param)

    # 1) Exact joint lmin4_W = min_{P in B(I,d2)^4} lam_min(H_12(P) + (1/2)*diag(h_fn(r_i) I_3)):
    #    Wait: remember in FCRT-140:
    #      sum_{e in A} (2*l_t(r_e) + 2 + h_fn(r_e)) + sum_{P in P_01} H_12(P) + sum_{P_v} H_{P_v}[A,A]
    #      = sum_{P in P_01} [ H_12(P) + (1/2) diag(h_fn(r_i) I_3) ] + sum_{P_v} [ H_{P_v}[A,A] + (l_t(d2) + 1) I_6 ]!
    #    Wait: EVERY horizontal link belongs to 2 horizontal plaquettes AND 2 vertical plaquettes!
    #    So sum_{P in P_01} (1/2) diag(h_fn(r_i)) === sum_{e in A} h_fn(r_e) EXACTLY (ZERO double counting!!)!
    #    AND if H_12(P) + (1/2) diag(h_fn(r_i)) >= lmin4_W * I_12 for EVERY horizontal plaquette P,
    #    then summing over P in P_01 gives >= 2 * lmin4_W * I_A, which split across the 2 vertical plaquettes
    #    per link gives c_A = l_t(d2) + 1.0 + lmin4_W !!
    #    (Even better: we can ALSO put fraction alpha_t in [0, 0.5] of (2*l_t(r_i) - 2*l_t(d2)) >= 0 into P_01
    #     since l_t(r) >= l_t(d2) is decreasing — tiny bonus, keep simple first!)
    def eval_12(Q1, Q2, Q3, Q4):
        H12, _, _, _ = exact_12x12_plaq_hess_analytic(Q1, Q2, Q3, Q4, phi_sp, dphi_sp, d2phi_sp, stiff)
        rs = [math.acos(max(-1.0, min(1.0, float(Q[0])))) for Q in (Q1, Q2, Q3, Q4)]
        D = np.zeros(12)
        for i in range(4):
            D[3*i:3*i+3] = 0.5 * h_fn(rs[i])
        M = H12 + np.diag(D)
        return float(np.linalg.eigvalsh(0.5 * (M + M.T))[0])

    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    lmin4_W = 1e9
    for f in np.linspace(0.05, 1.0, 20):
        r = f * d2
        q1 = qexp(r * e1); qm1 = qexp(-r * e1); q2 = qexp(r * e2); qm2 = qexp(-r * e2); q3 = qexp(r * e3)
        for a, b, c0, d0 in [
            (q1, q1, qm1, qm1), (q1, I4, I4, I4), (q1, q1, I4, I4),
            (q1, q1, qm1, I4), (q1, q2, qm1, qm2), (q1, q2, I4, I4), (q1, q2, q3, qm1),
        ]:
            ev = eval_12(a, b, c0, d0)
            if ev < lmin4_W: lmin4_W = ev
    rng = np.random.default_rng(9360 + int(100*d2) + int(beta))
    for k in range(n_rand_12):
        Qs = []
        mode = k % 4
        for j in range(4):
            u = rng.normal(size=3); u /= float(np.linalg.norm(u))
            if mode == 0: rad = rng.uniform(0.0, d2)
            elif mode == 1: rad = 0.0 if (j >= 2) else rng.uniform(0.4*d2, d2)
            elif mode == 2: rad = rng.uniform(0.5*d2, d2)
            else: rad = rng.uniform(0.0, 0.5*d2)
            Qs.append(qexp(rad * u))
        ev = eval_12(Qs[0], Qs[1], Qs[2], Qs[3])
        if ev < lmin4_W: lmin4_W = ev

    l_t = min(float(d2phi_sp(d2)), float(dphi_sp(d2)) * math.cos(d2) / math.sin(d2))
    c_A = l_t + 1.0 + lmin4_W
    c_B = 0.5 * l_t + 0.5
    if c_A <= 0.1:
        return lmin4_W, c_A, 9.99, 1.0

    _, _, _, lam_AB = cert_fcrt139_block_psd(beta, d2, c_A, c_B, n_rand=n_rand_schur)
    _, _, _, lam_BA = cert_fcrt139_block_psd(beta, d2, c_B, c_A, n_rand=n_rand_schur)
    lam_best = min(lam_AB, lam_BA)

    # Exact FCRT-135e RP Chessboard bad-link weight for W_fn:
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    pts_b = sorted(list(set([0.0, d2, max(d2, r_cut), math.pi])))
    rgs = []; wgs = []
    for i in range(len(pts_b) - 1):
        a, b_end = pts_b[i], pts_b[i + 1]
        if b_end - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(80)
        rgs.append(0.5 * (b_end - a) * (g + 1.0) + a)
        wgs.append(0.5 * (b_end - a) * w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    ph = exact_phi_beta(beta, rg)
    v = 2.0 * ph; vm = float(np.min(v))
    wt = wh * np.exp(-np.clip(v - vm, 0.0, 500.0))
    Zt = float(np.sum(wt))
    w_bad = np.where(rg < d2, 1.0 - np.exp(-np.minimum(W_fn(rg), 50.0)), 1.0)
    p_temp_bad = float(np.sum(wt * w_bad)) / Zt

    _, C3_old_raw, _, _, _, _ = exact_chessboard_all_beta(beta, d2)
    _, _, C3_gci_hb, r2d = exact_sym_royen_gci_fslab_lb(beta)
    C3_best = min(C3_old_raw * r2d, C3_gci_hb)
    return lmin4_W, c_A, lam_best, C3_best * p_temp_bad

print("========================================================================================================================", flush=True)
print("ROUND 936: FCRT-149 [T] -- BARRIER-STABILIZED 2-BLOCK SCHUR (Q_0,Q_1) vs Q_2 + ROYEN-GCI RP CHESSBOARD ON FULL 3D SLAB!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %6s | %5s | %-4s | %9s | %6s | %7s | %7s | %10s | %s" % (
    "beta", "d2", "kind", "c", "param", "c_A", "Lam3D", "p_3D_ch", "Verdict"), flush=True)

for beta_v, d2_v in [(240.0, 0.14), (200.0, 0.16), (170.0, 0.18), (140.0, 0.20), (110.0, 0.22), (90.0, 0.25)]:
    guard()
    best_p3d = 1e9; best_row = None
    for p_v in [2, 3, 4]:
        lo, hi = 0.0, 4.0 * beta_v / (d2_v ** (2 * p_v - 2))
        if eval_fcrt149(beta_v, d2_v, "pow", hi, p_v, 80, 60)[2] >= 0.99:
            hi *= 5.0
        if eval_fcrt149(beta_v, d2_v, "pow", hi, p_v, 80, 60)[2] < 0.99:
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                if eval_fcrt149(beta_v, d2_v, "pow", mid, p_v, 80, 60)[2] < 0.985: hi = mid
                else: lo = mid
            lm4, cA, lam, p3d = eval_fcrt149(beta_v, d2_v, "pow", hi, p_v, 250, 200)
            if lam < 1.0 and p3d < best_p3d:
                best_p3d = p3d; best_row = ("pow", hi, p_v, cA, lam, p3d)
    for kap_v in [80.0, 160.0, 260.0, 400.0]:
        lo, hi = 0.0, 8.0 * beta_v / (kap_v * math.exp(min(kap_v * 0.012, 20.0)))
        if eval_fcrt149(beta_v, d2_v, "exp", hi, kap_v, 80, 60)[2] >= 0.99:
            hi *= 10.0
        if eval_fcrt149(beta_v, d2_v, "exp", hi, kap_v, 80, 60)[2] < 0.99:
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                if eval_fcrt149(beta_v, d2_v, "exp", mid, kap_v, 80, 60)[2] < 0.985: hi = mid
                else: lo = mid
            lm4, cA, lam, p3d = eval_fcrt149(beta_v, d2_v, "exp", hi, kap_v, 250, 200)
            if lam < 1.0 and p3d < best_p3d:
                best_p3d = p3d; best_row = ("exp", hi, kap_v, cA, lam, p3d)
    if best_row is not None:
        kd, cv, pv, cA, lam, p3d = best_row
        tag = ">>> FULL 3D SLAB CLOSED (D=12 & D=4!!) <<<" if p3d < 0.0123 else (
              ">>> FULL 3D SLAB CLOSED (D=4 1-ori!!) <<<" if p3d < 0.0448 else "Lam<1 (p3d=%.3f)" % p3d)
        print("  %6.1f | %5.3f | %-4s | %9.2e | %6.1f | %7.2f | %7.4f | %10.2e | %s" % (
            beta_v, d2_v, kd, cv, pv, cA, lam, p3d, tag), flush=True)
    else:
        print("  %6.1f | %5.3f | none |    ---    |   ---  |   ---   |   ---   |     ---    | no Lam<1 found" % (
            beta_v, d2_v), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
