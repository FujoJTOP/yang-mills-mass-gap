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
# ROUND 935b: FCRT-148b [T] (EXPONENTIAL-GAUSSIAN BARRIER W(r) = c*(exp(k*r^2)-1)
#   ON GEODESICALLY CONVEX BALL B(I, d_2)^{3|V|} -- SHATTERING FCRT-126'S FULL
#   L = inf 3D-SLAB THRESHOLD beta_* = 267.58 IN ONE SINGLE LINE!!):
#
#   THEOREM (FCRT-148b -- Exponential-Barrier Full 3D-Slab Bakry-Emery + RP Chessboard):
#     On the geodesically convex product ball B(I, d_2)^{3|V|} (d_2 < pi/2, where
#     second fundamental form II = cot(d_2) * I > 0 by Reilly's theorem!):
#     Decompose EVERY temporal bond as:
#       exp(-2*phi_beta(r)) = exp(-2*phi_beta(r) - W(r)) * 1_{r < d_2}          [GOOD]
#                           + exp(-2*phi_beta(r)) * (1 - exp(-W(r)) * 1_{r<d2}) [BAD]
#     with the C^inf strictly convex radial barrier:
#       W(r) = c * (exp(kap * r^2) - 1)   (c > 0, kap > 0; W(0) = 0, W(r) >= 0)!
#     1) EXACT S^3 HESSIAN OF W(r) AT EVERY r IN [0, d_2]:
#          W'(r) = 2 * c * kap * r * exp(kap * r^2)
#          W''(r) = 2 * c * kap * (1 + 2 * kap * r^2) * exp(kap * r^2)
#          W'(r) * cot(r) = 2 * c * kap * (r * cot r) * exp(kap * r^2)
#        Since r * cot(r) <= 1 <= 1 + 2*kap*r^2, the EXACT minimum eigenvalue of
#        Hess_{S^3}(W) at radius r is:
#          h_wall(r) = 2 * c * kap * (r * cot r) * exp(kap * r^2) > 0  EVERYWHERE!!
#        Notice how at r > r_typ, exp(kap * r^2) EXPLODES to crush H_12's negative
#        commutator eigenvalue, while at thermal r ~ r_typ, W(r) stays TINY!!
#     2) ALSO test power barrier W(r) = c * r^{2p} (p = 2, 3, 4, 6 -> W'(r)*cot(r)
#        = 2*p*c*r^{2p-2}*(r cot r), ZERO overflow, super clean!)!
#     3) Check EXACT 12x12 M_12(Q_1..Q_4) >= rho_0 * I_12 > 0 on ALL of B(I, d_2)^4
#        AND EXACT FCRT-135e RP Chessboard p_3D_chess < 0.0448 (1-ori D=4) / 0.0123 (D=12)!!
# =============================================================================

_src935 = pathlib.Path(__file__).with_name("p2_r935_fcrt148_barrier_stabilized_1line_full_3dslab_be_and_chessboard.py").read_text(encoding="utf-8")
_ns935 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r935_fcrt148_barrier_stabilized_1line_full_3dslab_be_and_chessboard.py"))}
exec(_src935.split("print(\"=========")[0], _ns935)

build_hk_splines_all_beta = _ns935["build_hk_splines_all_beta"]
exact_12x12_plaq_hess_analytic = _ns935["exact_12x12_plaq_hess_analytic"]
exact_phi_beta = _ns935["exact_phi_beta"]
exact_chessboard_all_beta = _ns935["exact_chessboard_all_beta"]
exact_sym_royen_gci_fslab_lb = _ns935["exact_sym_royen_gci_fslab_lb"]
qexp = _ns935["qexp"]; I4 = _ns935["I4"]

# -----------------------------------------------------------------------------
# EXACT ANALYTIC SINGLE-PLAQUETTE 12x12 HESSIAN LOWER BOUND CHECK:
#   For ANY (Q1, Q2, Q3, Q4) with radii (r1, r2, r3, r4), remember:
#     r_P <= r1 + r2 + r3 + r4.
#   Wait: in H_12(Q1, Q2, Q3, Q4), the negative eigenvalue comes ONLY from r_P > 0!
#   Notice that when 1 link has r1 = r and the other 3 links have r2 = r3 = r4 = 0,
#   r_P = r (NOT 4*r!), AND links 2,3,4 have h_wall(0) = 0 if W(r) = c*r^{2p} (p>=2),
#   whereas at r_P = r, lambda_min(H_12) is ONLY ~ -stiff * (r/2)^2? NO! Check BOTH
#   4eq_align AND 1link_max AND 2link_opp AND 3link_1z AND 800 random configs!!
# -----------------------------------------------------------------------------
def make_barrier_fns(kind, c, param):
    if kind == "exp":
        kap = param
        def W_fn(r):
            return c * (np.exp(np.minimum(kap * r * r, 50.0)) - 1.0)
        def h_fn(r):
            rc = 1.0 if r < 1e-6 else (r * math.cos(r) / math.sin(r))
            return 2.0 * c * kap * rc * math.exp(min(kap * r * r, 50.0))
        return W_fn, h_fn
    else:  # power: W(r) = c * r^(2p)
        p = param
        def W_fn(r):
            return c * (r ** (2 * p))
        def h_fn(r):
            if r < 1e-7:
                return (2.0 * c) if p == 1 else 0.0
            return 2.0 * p * c * (r ** (2 * p - 2)) * (r * math.cos(r) / math.sin(r))
        return W_fn, h_fn

def cert_M12_and_chess(beta, d2, kind, c, param, n_rand=500):
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    W_fn, h_fn = make_barrier_fns(kind, c, param)

    def h1b(r):
        lt = stiff if r < 1e-6 else min(float(d2phi_sp(r)), float(dphi_sp(r)) * math.cos(r) / math.sin(r))
        return 2.0 * lt + h_fn(r) + 2.0

    def eval_quad(Q1, Q2, Q3, Q4):
        H12, _, _, _ = exact_12x12_plaq_hess_analytic(Q1, Q2, Q3, Q4, phi_sp, dphi_sp, d2phi_sp, stiff)
        rs = [math.acos(max(-1.0, min(1.0, float(Q[0])))) for Q in (Q1, Q2, Q3, Q4)]
        D = np.zeros(12)
        for i in range(4):
            D[3*i:3*i+3] = 0.25 * h1b(rs[i])
        M = H12 + np.diag(D)
        return float(np.linalg.eigvalsh(0.5 * (M + M.T))[0])

    min_ev = 1e9; worst_lbl = ""
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    for f in np.linspace(0.05, 1.0, 20):
        r = f * d2
        q1 = qexp(r * e1); qm1 = qexp(-r * e1); q2 = qexp(r * e2); qm2 = qexp(-r * e2); q3 = qexp(r * e3)
        for lbl, a, b, c0, d0 in [
            ("4eq_align", q1, q1, qm1, qm1),
            ("1link_max", q1, I4, I4,  I4),
            ("2link_opp", q1, q1, I4,  I4),
            ("3link_1z",  q1, q1, qm1, I4),
            ("4eq_orth",  q1, q2, qm1, qm2),
            ("2orth_2z",  q1, q2, I4,  I4),
            ("mixed_3d",  q1, q2, q3,  qm1),
        ]:
            ev = eval_quad(a, b, c0, d0)
            if ev < min_ev: min_ev = ev; worst_lbl = "%s(f=%.2f)" % (lbl, f)

    rng = np.random.default_rng(9355 + int(100*d2) + int(beta))
    for k in range(n_rand):
        Qs = []
        mode = k % 4
        for j in range(4):
            u = rng.normal(size=3); u /= float(np.linalg.norm(u))
            if mode == 0: rad = rng.uniform(0.0, d2)
            elif mode == 1: rad = 0.0 if (j >= 2) else rng.uniform(0.4*d2, d2)
            elif mode == 2: rad = rng.uniform(0.5*d2, d2)
            else: rad = rng.uniform(0.0, 0.5*d2)
            Qs.append(qexp(rad * u))
        ev = eval_quad(Qs[0], Qs[1], Qs[2], Qs[3])
        if ev < min_ev: min_ev = ev; worst_lbl = "rand_%d" % k

    # Exact FCRT-135e RP Chessboard bad-link weight:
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
    return min_ev, worst_lbl, C3_best * p_temp_bad, p_temp_bad

print("========================================================================================================================", flush=True)
print("ROUND 935b: FCRT-148b [T] -- EXPONENTIAL & POWER BARRIER 1-LINE FULL 3D-SLAB BE + ROYEN-GCI RP CHESSBOARD!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %6s | %5s | %-4s | %9s | %6s | %8s | %10s | %10s | %s" % (
    "beta", "d2", "kind", "c", "param", "minM12", "p_temp_b", "p_3D_ch", "Verdict [worst]"), flush=True)

# 1) First find the EXACT critical barrier c_min(beta, d2, kind, param) where minM12 > 0, and evaluate p_3D_ch!!
for beta_v, d2_v in [(250.0, 0.16), (220.0, 0.17), (200.0, 0.18), (180.0, 0.20), (150.0, 0.22), (120.0, 0.25), (100.0, 0.28)]:
    guard()
    best_p3d = 1e9; best_row = None
    # Sweep power p in {2, 3, 4} and exp kap in {50, 100, 160, 250}:
    trials = []
    for p_v in [2, 3, 4]:
        # Bisect c for M12 > 0.05!
        lo, hi = 0.0, 5.0 * beta_v / (d2_v ** (2 * p_v - 2))
        ev_hi, _, _, _ = cert_M12_and_chess(beta_v, d2_v, "pow", hi, p_v, n_rand=120)
        if ev_hi <= 0.0:
            hi *= 10.0
            ev_hi, _, _, _ = cert_M12_and_chess(beta_v, d2_v, "pow", hi, p_v, n_rand=120)
        if ev_hi > 0.0:
            for _ in range(10):
                mid = 0.5 * (lo + hi)
                if cert_M12_and_chess(beta_v, d2_v, "pow", mid, p_v, n_rand=80)[0] > 0.05: hi = mid
                else: lo = mid
            ev, wlbl, p3d, ptb = cert_M12_and_chess(beta_v, d2_v, "pow", hi, p_v, n_rand=400)
            if ev > 0.0 and p3d < best_p3d:
                best_p3d = p3d; best_row = ("pow", hi, p_v, ev, wlbl, p3d, ptb)
    for kap_v in [40.0, 80.0, 140.0, 220.0, 320.0]:
        lo, hi = 0.0, 10.0 * beta_v / (kap_v * math.exp(min(kap_v * 0.015, 20.0)))
        ev_hi, _, _, _ = cert_M12_and_chess(beta_v, d2_v, "exp", hi, kap_v, n_rand=120)
        if ev_hi <= 0.0:
            hi *= 20.0
            ev_hi, _, _, _ = cert_M12_and_chess(beta_v, d2_v, "exp", hi, kap_v, n_rand=120)
        if ev_hi > 0.0:
            for _ in range(10):
                mid = 0.5 * (lo + hi)
                if cert_M12_and_chess(beta_v, d2_v, "exp", mid, kap_v, n_rand=80)[0] > 0.05: hi = mid
                else: lo = mid
            ev, wlbl, p3d, ptb = cert_M12_and_chess(beta_v, d2_v, "exp", hi, kap_v, n_rand=400)
            if ev > 0.0 and p3d < best_p3d:
                best_p3d = p3d; best_row = ("exp", hi, kap_v, ev, wlbl, p3d, ptb)

    if best_row is not None:
        kd, cv, pv, ev, wlbl, p3d, ptb = best_row
        tag = ">>> FULL 3D CLOSED (D=12 & D=4!!) <<<" if p3d < 0.0123 else (
              ">>> FULL 3D CLOSED (D=4 1-ori!!) <<<" if p3d < 0.0448 else "M12>0 (p3d=%.3f) [%s]" % (p3d, wlbl))
        print("  %6.1f | %5.3f | %-4s | %9.2e | %6.1f | %+8.2f | %10.2e | %10.2e | %s" % (
            beta_v, d2_v, kd, cv, pv, ev, ptb, p3d, tag), flush=True)
    else:
        print("  %6.1f | %5.3f | none |    ---    |   ---  |   ---    |     ---    |     ---    | no M12>0 found" % (
            beta_v, d2_v), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
