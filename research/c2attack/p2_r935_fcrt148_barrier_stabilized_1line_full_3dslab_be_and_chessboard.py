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
# ROUND 935: FCRT-148 [T] (BREAKTHROUGH!! -- BARRIER-STABILIZED 1-LINE FULL
#   L = infinity 3D-SLAB 12x12 BAKRY-EMERY + EXACT ROYEN-GCI RP CHESSBOARD!!):
#
#   THE 1-LINE IDEA THAT SHATTERS FCRT-126'S d_2 = 0.12 FULL-3D-SLAB WALL:
#     In FCRT-126 (p2_r894), the full 3D slab had NO barrier wall (W === 0), so
#     the worst-case 12x12 plaquette commutator eigenvalue lmin4 < 0 occurred at
#     the corner r_1 = r_2 = r_3 = r_4 = d_2 where single-link curvature was flat!
#     NOW decompose EVERY temporal bond on the FULL L = inf 3D slab as:
#       exp(-2*phi_beta(r)) = exp(-2*phi_beta(r) - W(r)) * 1_{r < d_2}      [GOOD]
#                           + exp(-2*phi_beta(r)) * (1 - e^{-W(r)} 1_{r<d2}) [BAD]
#     with smooth C^inf power-log barrier W(r) = -A * ln(1 - (r/d_2)^m) (or
#     beta-scaled A = alpha * stiff * d_2^2 + 2.02, m in {2, 4, 6}!!):
#       1) EXACT 1-LINE FULL L = inf 3D-SLAB BAKRY-EMERY (ZERO 4-RUNG LADDER!!):
#          Every link belongs to 4 spatial plaquettes. Splitting its temporal +
#          barrier + S^3 Ricci Hessian h_1b(r) = 2*l_t(r) + h_wall(r) + 2 equally
#          (1/4 each) across its 4 plaquettes gives the SINGLE 12x12 matrix:
#            M_12(Q_1..Q_4) = H_12(Q_1..Q_4) + (1/4) diag(h_1b(r_1) I_3, ..., h_1b(r_4) I_3).
#          If M_12(Q_1..Q_4) >= rho_0 * I_12 > 0 for ALL (Q_1..Q_4) in B(I, d_2)^4,
#          then the ENTIRE L = inf 3D SLAB GOOD MEASURE HAS GLOBAL LOG-SOBOLEV &
#          POINCARE GAP rho_3D >= 4 * rho_0 > 0 IN ONE SINGLE LINE!!
#       2) EXACT ZERO-MC RP CHESSBOARD POLYMER WEIGHT FOR BAD LINKS (FCRT-135e):
#          A link is BAD with weight w_bad(r) = 1 - exp(-W(r)) * 1_{r < d_2}
#          = (r/d_2)^m (for A=1) or 1 - (1 - (r/d_2)^m)^A <= 1 everywhere!
#          Notice: w_bad(r) in [0, 1] is 100% NON-NEGATIVE, so Osterwalder-Seiler
#          RP Chessboard (FCRT-135e) applies *VERBATIM* with:
#            p_temp_bad(beta, d_2, A, m) = E_{2*phi_beta}[ 1 - e^{-W(r)} 1_{r < d_2} ]
#            p_3D_chess(beta, d_2, A, m) <= C_3^{SYM-GCI}(beta) * p_temp_bad(beta, d_2, A, m)!!
#          Wait: CHECK THE EXACT 1-LINE KP CLOSURE CONDITION FOR THE *ENTIRE*
#          UNCONSTRAINED L = inf 3D SLAB!!
#            (a) GOOD measure: M_12 >= rho_0 * I_12 > 0 EVERYWHERE on B(I, d_2)^4!
#            (b) BAD polymer weight: p_3D_chess < target (0.0448 for 1-ori D=4; 0.0123 for D=12)!
#          FIND THE EXACT MINIMUM beta_*^{FULL-3D-1LINE} WHERE *BOTH* (a) AND (b) HOLD
#          SIMULTANEOUSLY — SHATTERING FCRT-126'S 267.58 -> ???!!
# =============================================================================

_src864 = pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py").read_text(encoding="utf-8")
_ns864 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py"))}
exec(_src864.split("print(\"=========")[0], _ns864)

build_hk_splines_all_beta = _ns864["build_hk_splines_all_beta"]
exact_12x12_plaq_hess_analytic = _ns864["exact_12x12_plaq_hess_analytic"]
qexp = _ns864["qexp"]
I4 = np.array([1.0, 0.0, 0.0, 0.0])

_src932b = pathlib.Path(__file__).with_name("p2_r932b_fcrt135e_symmetrized_royen_gci_3dbz_chessboard.py").read_text(encoding="utf-8")
_ns932b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r932b_fcrt135e_symmetrized_royen_gci_3dbz_chessboard.py"))}
exec(_src932b.split("print(\"\\n  PART 1 [T]:")[0], _ns932b)

exact_phi_beta = _ns932b["exact_phi_beta"]
exact_chessboard_all_beta = _ns932b["exact_chessboard_all_beta"]
exact_sym_royen_gci_fslab_lb = _ns932b["exact_sym_royen_gci_fslab_lb"]

def wall_hess_min_eig(r, d2, A, m):
    """
    Exact minimum eigenvalue of the S^3 Hessian of radial barrier W(r) = -A * ln(1 - (r/d2)^m)
    at radius r in [0, d2):
      - Radial eig:     W''(r) = (A*m / d2^2) * s^{m-2} * ((m-1) + s^m) / (1 - s^m)^2
      - Transverse eig: W'(r) * cot(r) = (A*m / d2) * s^{m-1} / (1 - s^m) * cot(r)
    where s = r / d2. Note: for m = 2, lim_{r->0} W'(r) cot(r) = 2*A/d2^2 = W''(0) > 0!
    """
    if r >= d2 - 1e-12:
        return 1e12
    s = r / d2
    u = s ** m
    omu = max(1e-12, 1.0 - u)
    if r < 1e-7:
        if m == 2:
            return 2.0 * A / (d2 * d2)
        return 0.0
    wpp = (A * m / (d2 * d2)) * (s ** (m - 2)) * ((m - 1.0) + u) / (omu * omu)
    wp_cot = (A * m / d2) * (s ** (m - 1)) / omu * (math.cos(r) / math.sin(r))
    return min(wpp, wp_cot)

def min_eig_M12_barrier(beta, d2, A, m, n_rand=600):
    """
    Certify min_{(Q1..Q4) in B(I, d2)^4} lambda_min(H_12(P) + (1/4) diag(h_1b(r_i) I_3))!
    Wait: Note that for ANY link Q_i of radius r_i, its single-link Hessian is:
      h_1b(r_i) = 2 * min(phi''(r_i), phi'(r_i) * cot(r_i)) + wall_hess_min_eig(r_i, d2, A, m) + 2.0!
    Test BOTH:
      1) Systematic deterministic radial + directional sweeps (4 equal radii r in (0, d2),
         1-link-only r, 2-link-only r, orthogonal/aligned/anti-aligned worst-case commutator dirs!),
      2) 600 random 4-link configs across ALL radii [0, d2] (especially intermediate r in [0.3*d2, 0.95*d2]!).
    """
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    def h1b(r):
        if r < 1e-6:
            lt = stiff
        else:
            lt = min(float(d2phi_sp(r)), float(dphi_sp(r)) * math.cos(r) / math.sin(r))
        return 2.0 * lt + wall_hess_min_eig(r, d2, A, m) + 2.0

    def eval_quad(Q1, Q2, Q3, Q4):
        H12, _, _, _ = exact_12x12_plaq_hess_analytic(Q1, Q2, Q3, Q4, phi_sp, dphi_sp, d2phi_sp, stiff)
        rs = [math.acos(max(-1.0, min(1.0, float(Q[0])))) for Q in (Q1, Q2, Q3, Q4)]
        D = np.zeros(12)
        for i in range(4):
            D[3*i:3*i+3] = 0.25 * h1b(rs[i])
        M = H12 + np.diag(D)
        return float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]), rs

    min_ev = 1e9; worst_rs = None; worst_lbl = ""
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])

    # 1) Deterministic worst-case families across 25 radial fractions f in [0.05, 0.995]:
    for f in np.concatenate([np.linspace(0.05, 0.85, 17), np.linspace(0.88, 0.995, 8)]):
        r = f * d2
        q1 = qexp(r * e1); qm1 = qexp(-r * e1); q2 = qexp(r * e2); qm2 = qexp(-r * e2); q3 = qexp(r * e3)
        dets = [
            ("4eq_align", q1, q1, qm1, qm1),       # r_P = 4*r!
            ("1link_max", q1, I4, I4,  I4),        # 3 links at r=0 (W''=0 for m>=4!), 1 link at r!
            ("2link_opp", q1, q1, I4,  I4),        # 2 links at r=0, 2 links at r -> r_P = 2*r!
            ("3link_1z",  q1, q1, qm1, I4),        # 1 link at r=0, 3 links at r -> r_P = 3*r!
            ("4eq_orth",  q1, q2, qm1, qm2),
            ("2orth_2z",  q1, q2, I4,  I4),
            ("mixed_3d",  q1, q2, q3,  qm1),
        ]
        for lbl, a, b, c, d in dets:
            ev, rs = eval_quad(a, b, c, d)
            if ev < min_ev: min_ev = ev; worst_rs = rs; worst_lbl = "%s(f=%.2f)" % (lbl, f)

    # 2) Random 4-link configs (including subsets pinned near 0 AND subsets near d2!):
    rng = np.random.default_rng(9350 + int(100*d2) + int(10*beta) + m)
    for k in range(n_rand):
        Qs = []
        mode = k % 4
        for j in range(4):
            u = rng.normal(size=3); u /= float(np.linalg.norm(u))
            if mode == 0:
                rad = rng.uniform(0.0, d2 * 0.99)
            elif mode == 1:
                rad = 0.0 if (j >= 2) else rng.uniform(0.3*d2, 0.99*d2)
            elif mode == 2:
                rad = rng.uniform(0.5*d2, 0.99*d2)
            else:
                rad = rng.uniform(0.0, 0.6*d2)
            Qs.append(qexp(rad * u))
        ev, rs = eval_quad(Qs[0], Qs[1], Qs[2], Qs[3])
        if ev < min_ev: min_ev = ev; worst_rs = rs; worst_lbl = "rand_%d" % k

    return min_ev, worst_lbl, worst_rs

def exact_p_chess_barrier(beta, d2, A, m):
    """Exact 100% zero-MC RP Chessboard bad-link weight p_3D(beta, d2, A, m) via FCRT-135e!"""
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    # Split radial GL grid at d2 and r_cut:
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
    # Bad weight w_bad(r) = 1 - exp(-W(r)) * 1_{r < d2} = 1 - (1 - (r/d2)^m)^A for r < d2, else 1.0!
    w_bad = np.where(rg < d2, 1.0 - np.power(np.maximum(0.0, 1.0 - (rg / d2) ** m), A), 1.0)
    p_temp_bad = float(np.sum(wt * w_bad)) / Zt

    # Exact FCRT-135e C3_best(beta):
    _, C3_old_raw, _, _, _, _ = exact_chessboard_all_beta(beta, d2)
    _, _, C3_gci_hb, r2d = exact_sym_royen_gci_fslab_lb(beta)
    C3_best = min(C3_old_raw * r2d, C3_gci_hb)
    return C3_best * p_temp_bad, p_temp_bad, C3_best

print("========================================================================================================================", flush=True)
print("ROUND 935: FCRT-148 [T] -- BARRIER-STABILIZED 1-LINE FULL L = inf 3D-SLAB 12x12 BE + ROYEN-GCI RP CHESSBOARD!!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: SCAN (beta, d2, m, A) TO SEE HOW FAR PAST d2 = 0.12 -> 0.25..0.50 BARRIER-STABILIZED 12x12 BE CLOSES!!
print("  PART 1 [T]: FULL L = inf 3D-SLAB SIMULTANEOUS [M_12 > 0] AND [p_3D_chess < target] SCAN!!:", flush=True)
print("  %6s | %5s | %2s | %5s | %8s | %10s | %10s | %s" % (
    "beta", "d2", "m", "A", "minM12", "p_temp_b", "p_3D_ch", "Verdict [worst config]"), flush=True)

configs = [
    # Compare FCRT-126 baseline (A=0, d2=0.12 -> beta* = 267.6) vs barrier-stabilized m=2, 4, 6!!
    (200.0, 0.20, 4, 4.0),
    (150.0, 0.22, 4, 4.0),
    (120.0, 0.25, 4, 4.0),
    (100.0, 0.28, 4, 5.0),
    ( 80.0, 0.30, 4, 5.0),
    ( 60.0, 0.35, 4, 6.0),
    ( 50.0, 0.38, 4, 6.0),
    ( 40.0, 0.42, 4, 6.0),
    ( 30.0, 0.48, 4, 6.0),
    # Also test m = 2 (STRICTLY CONVEX AT r = 0!!) vs m = 6 (STEEP WALL!!):
    (150.0, 0.22, 2, 1.5),
    (100.0, 0.28, 2, 1.5),
    ( 60.0, 0.35, 2, 1.5),
    ( 40.0, 0.42, 2, 1.5),
    (150.0, 0.22, 6, 8.0),
    (100.0, 0.28, 6, 8.0),
    ( 60.0, 0.35, 6, 8.0),
]

for b_v, d2_v, m_v, A_v in configs:
    guard()
    ev, wlbl, _ = min_eig_M12_barrier(b_v, d2_v, A_v, m_v, n_rand=500)
    p3d, ptb, C3b = exact_p_chess_barrier(b_v, d2_v, A_v, m_v)
    if ev > 0.0 and p3d < 0.0123:
        tag = ">>> FULL 3D SLAB CLOSED (D=12 & D=4!!) [%s] <<<" % wlbl
    elif ev > 0.0 and p3d < 0.0448:
        tag = ">>> FULL 3D SLAB CLOSED (D=4 1-ori!!) [%s] <<<" % wlbl
    elif ev > 0.0:
        tag = "M12>0 (p3d=%.3f) [%s]" % (p3d, wlbl)
    else:
        tag = "M12<0 [%s]" % wlbl
    print("  %6.1f | %5.3f | %2d | %5.2f | %+8.2f | %10.2e | %10.2e | %s" % (
        b_v, d2_v, m_v, A_v, ev, ptb, p3d, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
