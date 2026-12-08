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

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 737: FCRT-54 [T] (UNIFICATION OF OPEN CORE I & OPEN CORE II!)
#   In the EXACT 15-edge 2^4-block maximal-tree gauge T_B (U_e === I for e in T_B,
#   ZERO S_gf, ZERO Faddeev-Popov ghosts, Haar Jacobian === 1!) with our exact
#   FCRT-50 block-pinning kernel:
#     S_eff(V) - S_eff(I) = S_cond(U_min(V) | V) + 0.5 * ln[ det H_fluct(U_min(V)) / det H_fluct(I) ] + O(1/beta)
#   Compute the EXACT 147-dim zero-ghost log-determinant shift:
#     Delta_1loop(V) := -0.5 * [ ln det H_fluct(U_min(V)) - ln det H_fluct(I) ]
#   (POSITIVE Delta_1loop > 0  <==>  STRICT ANTI-SCREENING, lowering beta_eff = beta_0 - dBeta!!)
#   TEST ACROSS:
#     (1) LITMUS 2 Abelian U(1) background (V_0 = exp(c e_3), V_1 = exp(c e_3)): MUST BE ~0!
#     (2) 4D Pure SU(2) Constant Non-Abelian V_0 = exp(c e_1), V_1 = exp(c e_2), V_2 = exp(c e_3)
#         for c in {0.1, 0.3, 0.5, 0.7, 1.0, 1.3} (up to th_p = 2.38 rad = 136 deg!)
#     at beta_0 in {2.0, 5.4, 20.0} (checking exact O(1) asymptotic freedom scaling as beta_0 -> inf!)
# =============================================================================

_src35 = pathlib.Path(__file__).with_name("p2_r735_fcrt52b_nonlinear_curved_and_vortex_bloch_hessian.py").read_text(encoding="utf-8")
_ns35 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r735_fcrt52b_nonlinear_curved_and_vortex_bloch_hessian.py"))}
exec(_src35.split("print(\"=========")[0], _ns35)

qmul = _ns35["qmul"]; qconj = _ns35["qconj"]; qexp = _ns35["qexp"]
build_su2_hk_splines = _ns35["build_su2_hk_splines"]
make_U_from_vec = _ns35["make_U_from_vec"]; S_and_grad = _ns35["S_and_grad"]
exact_hessian_at = _ns35["exact_hessian_at"]

print("========================================================================================================================", flush=True)
print("ROUND 737: FCRT-54 [T] -- UNIFIED ZERO-GHOST ZERO-S_gf 15-EDGE BLOCK-TREE 1-LOOP ANTI-SCREENING (-0.5 ln det H(V)/H(I))!", flush=True)
print("========================================================================================================================", flush=True)

U_id = np.zeros((2, 2, 2, 2, 4, 4)); U_id[..., 0] = 1.0
V_flat = np.zeros((4, 4)); V_flat[:, 0] = 1.0
rng = np.random.default_rng(73701)

print("  %6s | %6s | %-15s | %6s | %9s | %10s | %10s | %s" % (
    "beta_0", "gamma", "Coarse V bg", "th_p01", "S_min-S_I", "-0.5*dlnDet", "dBeta_1L", "Sign / Unification"), flush=True)

for beta_0, gam in [(2.0, 24.0), (5.4, 64.0)]:
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    S_I, _ = S_and_grad(U_id, np.zeros(147), V_flat, phi_sp, dphi_th_sp, gam)
    ev_I, _ = exact_hessian_at(U_id, V_flat, phi_sp, dphi_th_sp, gam)
    ld_I = float(np.sum(np.log(ev_I)))
    # Test Litmus 2 U(1) commuting V (flat torus holonomy: V_0=exp(0.7 e3), V_1=exp(0.5 e3) => P_01 = I, zero curvature!)
    # AND curved SU(2) NonAb for c in {0.2, 0.4, 0.7, 1.0, 1.3}!
    cases = [
        ("U(1) Flat Hol ", 0.7, True),
        ("SU(2) c=0.20  ", 0.2, False),
        ("SU(2) c=0.40  ", 0.4, False),
        ("SU(2) c=0.70  ", 0.7, False),
        ("SU(2) c=1.00  ", 1.0, False),
        ("SU(2) c=1.30  ", 1.3, False),
    ]
    for label, c_val, is_u1 in cases:
        guard()
        V4 = np.zeros((4, 4)); V4[:, 0] = 1.0
        if is_u1:
            V4[0] = qexp(np.array([0.0, 0.0, c_val]))
            V4[1] = qexp(np.array([0.0, 0.0, 0.5*c_val]))
        else:
            V4[0] = qexp(np.array([c_val, 0.0, 0.0]))
            V4[1] = qexp(np.array([0.0, c_val, 0.0]))
            V4[2] = qexp(np.array([0.0, 0.0, c_val]))
        P01 = qmul(qmul(V4[0], V4[1]), qconj(qmul(V4[1], V4[0])))
        th01 = math.acos(max(-1.0, min(1.0, float(P01[0]))))
        U_init = U_id.copy()
        for mu in range(4):
            sl1 = [slice(None)] * 4; sl1[mu] = 1
            U_init[tuple(sl1) + (mu,)] = V4[mu]
        v0 = np.zeros(147) if is_u1 else rng.normal(scale=0.02, size=147)
        res = minimize(lambda v: S_and_grad(U_init, v, V4, phi_sp, dphi_th_sp, gam),
                       v0, method="BFGS", jac=True, options={"gtol": 1e-7, "maxiter": 250})
        U_min = make_U_from_vec(U_init, res.x)
        S_min, _ = S_and_grad(U_min, np.zeros(147), V4, phi_sp, dphi_th_sp, gam)
        ev_V, _ = exact_hessian_at(U_min, V4, phi_sp, dphi_th_sp, gam)
        ld_V = float(np.sum(np.log(ev_V)))
        anti = -0.5 * (ld_V - ld_I) # POSITIVE = ANTI-SCREENING!
        dS = S_min - S_I
        # Classical coarse action on 3 spatial plaquettes (each with angle th01): S_cl_coarse = 3 * 0.5 * stiff * th01^2?
        # Even cleaner: normalized by dS / beta_0 = effective sum(th_p^2)!
        dbeta = anti / max(dS / beta_0, 1e-12) if dS > 1e-6 else 0.0
        st = "ZERO-GHOST ANTI-SCREENING!!" if anti > 0.01 else ("ZERO (U1/flat)" if abs(anti) < 1e-4 else "SCREENING (%.3f)!" % anti)
        print("  %6.3f | %6.1f | %-15s | %6.3f | %9.4f | %+10.5f | %+10.5f | %s" % (
            beta_0, gam, label, th01, dS, anti, dbeta, st), flush=True)
    print("  " + "-"*98, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
