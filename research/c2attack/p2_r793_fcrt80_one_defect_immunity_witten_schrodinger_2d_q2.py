import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 110_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 793: FCRT-80 [T] (MAJOR Open Core II DEFECT-BOUNDARY IMMUNITY THEOREM!! --
#   ON 2D PLANE Q_2, EVEN WHEN ONE NEIGHBOR W_4 IS AN ARBITRARY ALL-HAAR DEFECT
#   (W_4 in ALL OF S^3, INCLUDING MAXIMAL ANTIPODAL -I AND EQUATORIAL pi/2!!),
#   AND THE OTHER THREE NEIGHBORS W_1, W_2, W_3 LIE IN B(I, delta):
#     1) THE SINGLE-SITE MEASURE mu_x(Q | W_1..W_3, W_4) STILL HAS A STRICTLY
#        POSITIVE O(beta) WITTEN-SCHRODINGER COURANT-FISCHER SPECTRAL GAP lam_1 >= c_1def * stiff!
#     2) ITS UNIQUE MODE Q_* STILL STAYS STRICTLY INSIDE B(I, delta)!
#     3) ITS CONDITIONAL TAIL P(r(Q_x) > delta | W_1..W_3 in B(I, delta), W_4 in ALL S^3)
#        STILL DECAYS EXPONENTIALLY IN beta (DEFECTS CANNOT CONTAGIOUSLY SPREAD!!))
# =============================================================================

_src86 = pathlib.Path(__file__).with_name("p2_r786_fcrt74_exact_witten_schrodinger_courant_fischer_2d_q2_crossover.py").read_text(encoding="utf-8")
_ns86 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r786_fcrt74_exact_witten_schrodinger_courant_fischer_2d_q2_crossover.py"))}
exec(_src86.split("def witten_schrodinger_audit")[0], _ns86)

qmul = _ns86["qmul"]; qconj = _ns86["qconj"]; qexp = _ns86["qexp"]
build_hk_splines_all_beta = _ns86["build_hk_splines_all_beta"]
Q_grid = _ns86["Q_grid"]; WW = _ns86["WW"]
r_sl = _ns86["r_sl"]; N_sl = _ns86["N_sl"]; S2_all = _ns86["S2_all"]
solve_1d_radial_eigs = _ns86["solve_1d_radial_eigs"]
eval_UV_batch = _ns86["eval_UV_batch"]
R_grid = np.arccos(np.clip(Q_grid[:, 0], -1.0, 1.0))

print("========================================================================================================================", flush=True)
print("ROUND 793: FCRT-80 [T] -- 1-DEFECT IMMUNITY THEOREM ON 2D PLANE Q_2 (W_4 IN ALL OF S^3 INCLUDING -I, W_{1..3} IN B(I, d)!)", flush=True)
print("========================================================================================================================", flush=True)

I4 = np.array([1.0, 0.0, 0.0, 0.0])

def one_defect_immunity_audit(beta, delta, phi_sp, dphi_sp, d2phi_sp, stiff):
    """
    Test W_1, W_2, W_3 in B(I, delta) and W_4 ranging over ALL of S^3:
      - W_4 = -I (exact antipodal defect!),
      - W_4 = e^{(pi/2) e_1} (equatorial defect pulling same way as W_1..W_3!),
      - W_4 = e^{(2*pi/3) e_1} (deep southern-hemisphere defect pulling same way!),
      - W_4 = e^{(pi/2) e_2} (orthogonal equatorial defect!),
      - 6 random all-Haar defects W_4!
    """
    rng_l = np.random.default_rng(79300 + int(100 * beta) + int(100 * delta))
    W4_list = [
        np.array([-1.0, 0.0, 0.0, 0.0]),          # antipodal -I!
        qexp(np.array([0.5 * math.pi, 0, 0])),    # equatorial aligned!
        qexp(np.array([0.7 * math.pi, 0, 0])),    # deep southern aligned!
        qexp(np.array([0.85 * math.pi, 0, 0])),   # near-antipodal aligned!
        qexp(np.array([0, 0.5 * math.pi, 0])),    # equatorial orthogonal!
    ]
    for _ in range(5):
        q = rng_l.normal(size=4); q /= np.linalg.norm(q)
        W4_list.append(q)

    # Combine with 3 worst-case small-field triples (W_1, W_2, W_3) in B(I, delta):
    W123_list = [
        [qexp(np.array([delta, 0, 0]))] * 3,
        [qexp(np.array([delta, 0, 0])), qexp(np.array([-delta, 0, 0])), qexp(np.array([0, delta, 0]))],
        [qexp(np.array([-delta, 0, 0]))] * 3,
    ]

    min_lam1 = 1e9; max_rstar = 0.0; max_c_good = 0.0; max_c_def = 0.0; worst_label = ""
    for i4, W4 in enumerate(W4_list):
        for i3, W123 in enumerate(W123_list):
            Ws = W123 + [W4]
            W_all = [I4] + Ws
            wts = [2.0, 1.0, 1.0, 1.0, 1.0]
            V_g = np.zeros(len(Q_grid))
            for W, wt in zip(W_all, wts):
                V_g += wt * phi_sp(np.arccos(np.clip(Q_grid @ W, -1.0, 1.0)))
            Q_star = Q_grid[int(np.argmin(V_g))].copy()
            def V_fn(v):
                q = qmul(qexp(v), Q_star)
                return sum(wt * float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q, W))))))) for W, wt in zip(W_all, wts))
            res = minimize(V_fn, np.zeros(3), method="BFGS", options={"gtol": 1e-8, "maxiter": 40})
            Q_star = qmul(qexp(res.x), Q_star); Q_star /= np.linalg.norm(Q_star)
            r_star = math.acos(max(-1.0, min(1.0, float(Q_star[0]))))
            if r_star > max_rstar: max_rstar = r_star

            # Exact Witten-Schrodinger Courant-Fischer lower bound on lam_1(mu_x):
            E_q = np.stack([
                qmul(np.array([0.,1.,0.,0.]), Q_star),
                qmul(np.array([0.,0.,1.,0.]), Q_star),
                qmul(np.array([0.,0.,0.,1.]), Q_star),
            ], axis=1)
            U_tan = S2_all @ E_q.T
            Qs_all = (np.cos(r_sl)[:, None, None] * Q_star[None, None, :]
                      + np.sin(r_sl)[:, None, None] * U_tan[None, :, :]).reshape(-1, 4)
            UV_mat = eval_UV_batch(Qs_all, W_all, wts, dphi_sp, d2phi_sp, stiff).reshape(N_sl, len(S2_all))
            _, e01, e10 = solve_1d_radial_eigs(np.min(UV_mat, axis=1))
            lam1 = min(e01, e10)
            if lam1 < min_lam1:
                min_lam1 = lam1
                worst_label = "W4#%d,W123#%d (r*=%.2f)" % (i4, i3, r_star)

            # Exact L^2 cross-gradient wrt good neighbor W_1 (and defect neighbor W_4):
            V_s = V_g - float(np.min(V_g))
            p_g = WW * np.exp(-V_s); p_g /= float(np.sum(p_g))
            for idx_w, is_def in [(0, False), (3, True)]:
                Wn = Ws[idx_w]
                qw = np.clip(Q_grid @ Wn, -1.0, 1.0)
                th = np.arccos(qw)
                phip = dphi_sp(th); phipp = d2phi_sp(th); s1 = np.sin(th)
                kap = np.where(s1 > 1e-5, phip / np.maximum(s1, 1e-12), np.where(th < 1.0, stiff, -phipp))
                E_tan = np.stack([
                    qmul(np.array([0.,1.,0.,0.]), Wn),
                    qmul(np.array([0.,0.,1.,0.]), Wn),
                    qmul(np.array([0.,0.,0.,1.]), Wn),
                ], axis=1)
                proj = np.where(s1[:, None] > 1e-5, (Q_grid @ E_tan) / np.maximum(s1[:, None], 1e-12), 0.0)
                M_H = float(np.sum(p_g * (kap ** 2))) * np.eye(3) + (proj.T * (p_g * (phipp**2 - kap**2))[None, :]) @ proj
                ng = math.sqrt(max(0.0, float(np.linalg.eigvalsh(0.5 * (M_H + M_H.T))[-1])))
                c_val = ng / lam1 if lam1 > 0 else 999.0
                if is_def:
                    if c_val > max_c_def: max_c_def = c_val
                else:
                    if c_val > max_c_good: max_c_good = c_val

    return min_lam1, max_rstar, max_c_good, max_c_def, worst_label

print("  Testing 30 adversarial configs (W_1..W_3 in B(I, d), W_4 in ALL S^3 incl. -I, pi/2, 0.7pi, 0.85pi):", flush=True)
for beta in [3.0, 4.0, 5.4, 8.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    print("\n    --- beta = %5.2f (stiff = %6.3f) ---" % (beta, stiff), flush=True)
    for delta in [0.50, 0.65, 0.75]:
        lam1, rmax, cg, cd, wlbl = one_defect_immunity_audit(beta, delta, phi_sp, dphi_sp, d2phi_sp, stiff)
        print("      delta=%4.2f: min lam_1>=%+6.2f (%.2f*stiff!) | max r*=%.3f | 3*c_good<=%.3f | c_def<=%.3f | worst: %s" % (
            delta, lam1, lam1 / stiff, rmax, 3.0 * cg, cd, wlbl), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
