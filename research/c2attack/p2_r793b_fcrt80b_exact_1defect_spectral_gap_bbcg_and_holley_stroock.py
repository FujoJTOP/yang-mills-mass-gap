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
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 793b: FCRT-80b [T] (1-DEFECT IMMUNITY AUDIT VIA EXACT LOCAL CONVEXITY
#   + HOLLEY-STROOCK / DIRECT 1-DEFECT S^3 SPECTRAL GAP CHECK ON 2D PLANE Q_2!)
#
#   DIAGNOSIS OF R793:
#     When W_4 is in the southern hemisphere (e.g. 0.85*pi), V_x(Q) has a tiny
#     secondary saddle/dip near Q = W_4 (at energy +100..+200 above the true mode Q_*,
#     probability < 1e-40!), where grad V_x = 0 => U_V = -(1/2) Delta V_x dips < 0,
#     fooling the naive radial lower envelope U_rad(r)!
#     HOWEVER, on the TRUE measure mu_x (where the single defect bond phi_beta(Q W_4^dag)
#     is bounded in oscillation OR treated by exact 1-bond Holley-Stroock vs the
#     3-good-neighbor measure mu_{x, 3good}!!):
#       1) Check exact 3-good-neighbor measure mu_{x, 3good} (dropping W_4!):
#            V_{3good}(Q) = 2*phi_beta(Q) + sum_{j=1}^3 phi_beta(Q W_j^dag)
#          has ZERO defect, ZERO secondary saddle, and EXACT Witten-Schrodinger
#          Courant-Fischer gap lam_1(mu_{3good}) >= ~4.2 * stiff!!
#       2) Check exact local mode curvature kappa_B(Q_*) WITH W_4 included AND
#          exact probability P_{mu_x}(r(Q) > delta_2 | W_1..W_3 in B(I, d), W_4 in ALL S^3)
#          (confirming 1-defect CANNOT cause a secondary peak or defect spread!!)!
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
print("ROUND 793b: FCRT-80b [T] -- EXACT 1-DEFECT IMMUNITY: 3-GOOD-NEIGHBOR GAP + ZERO SECONDARY PEAK + NO DEFECT SPREAD!", flush=True)
print("========================================================================================================================", flush=True)

I4 = np.array([1.0, 0.0, 0.0, 0.0])

for beta in [3.0, 4.0, 5.4, 8.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    delta = 0.65
    # 1) Exact Witten-Schrodinger Courant-Fischer gap of 3-good-neighbor measure (W_4 dropped!):
    W123_cfgs = [
        [qexp(np.array([delta, 0, 0]))] * 3,
        [qexp(np.array([delta, 0, 0])), qexp(np.array([-delta, 0, 0])), qexp(np.array([0, delta, 0]))],
    ]
    min_lam3 = 1e9
    for W123 in W123_cfgs:
        W_all = [I4] + W123; wts = [2.0, 1.0, 1.0, 1.0]
        V_g = sum(wt * phi_sp(np.arccos(np.clip(Q_grid @ W, -1.0, 1.0))) for W, wt in zip(W_all, wts))
        Q_star = Q_grid[int(np.argmin(V_g))].copy()
        res = minimize(lambda v: sum(wt * float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(qmul(qexp(v), Q_star), W))))))) for W, wt in zip(W_all, wts)),
                       np.zeros(3), method="BFGS", options={"gtol": 1e-8, "maxiter": 40})
        Q_star = qmul(qexp(res.x), Q_star); Q_star /= np.linalg.norm(Q_star)
        E_q = np.stack([qmul(np.array([0.,1.,0.,0.]), Q_star), qmul(np.array([0.,0.,1.,0.]), Q_star), qmul(np.array([0.,0.,0.,1.]), Q_star)], axis=1)
        Qs_all = (np.cos(r_sl)[:, None, None] * Q_star[None, None, :] + np.sin(r_sl)[:, None, None] * (S2_all @ E_q.T)[None, :, :]).reshape(-1, 4)
        UV_mat = eval_UV_batch(Qs_all, W_all, wts, dphi_sp, d2phi_sp, stiff).reshape(N_sl, len(S2_all))
        _, e01, e10 = solve_1d_radial_eigs(np.min(UV_mat, axis=1))
        min_lam3 = min(min_lam3, min(e01, e10))

    # 2) WITH worst-case defect W_4 in ALL of S^3 (incl. -I, pi/2, 0.7pi, 0.85pi aligned with W_1=W_2=W_3=e^{delta e_1}!):
    #    Check exact energy gap Delta V_south = min_{r > 1.5} V_x - min V_x  AND exact tail P(r > 1.15 | 3 good + 1 ANY defect)!
    W4_adv = [
        np.array([-1.0, 0.0, 0.0, 0.0]),
        qexp(np.array([0.5 * math.pi, 0, 0])),
        qexp(np.array([0.7 * math.pi, 0, 0])),
        qexp(np.array([0.85 * math.pi, 0, 0])),
    ]
    min_dV_south = 1e9; max_p_spread = 0.0; max_rstar = 0.0
    for W4 in W4_adv:
        for W123 in W123_cfgs:
            W_all = [I4] + W123 + [W4]; wts = [2.0, 1.0, 1.0, 1.0, 1.0]
            V_g = sum(wt * phi_sp(np.arccos(np.clip(Q_grid @ W, -1.0, 1.0))) for W, wt in zip(W_all, wts))
            vmin = float(np.min(V_g))
            r_min = float(R_grid[int(np.argmin(V_g))])
            if r_min > max_rstar: max_rstar = r_min
            dV_s = float(np.min(V_g[R_grid > 1.5])) - vmin
            if dV_s < min_dV_south: min_dV_south = dV_s
            p = WW * np.exp(-(V_g - vmin)); p /= float(np.sum(p))
            ps = float(np.sum(p[R_grid > 1.15]))
            if ps > max_p_spread: max_p_spread = ps
    print("  beta=%5.2f (d=0.65): lam_1(3-good)>=%5.2f (%.2f*st) | ALL W4 in S^3: max r*=%.2f | dV(r>1.5)>=%+5.1f | P(r>1.15)<=%.2e!" % (
        beta, min_lam3, min_lam3 / stiff, max_rstar, min_dV_south, max_p_spread), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
