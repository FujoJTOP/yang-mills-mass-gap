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

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src56 = pathlib.Path(__file__).with_name("p2_r756_fcrt63b_covariant_and_axial_thooft_twist_bound.py").read_text(encoding="utf-8")
_ns56 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r756_fcrt63b_covariant_and_axial_thooft_twist_bound.py"))}
exec(_src56.split("# 0) EXACT PURE-GAUGE")[0], _ns56)

qmul = _ns56["qmul"]; qconj = _ns56["qconj"]; qnorm = _ns56["qnorm"]
build_su2_hk_splines = _ns56["build_su2_hk_splines"]
sweep_hk_generic = _ns56["sweep_hk_generic"]
build_smooth_z2_twist_V = _ns56["build_smooth_z2_twist_V"]
eval_S_hk_twist = _ns56["eval_S_hk_twist"]
apply_V_tw_left = _ns56["apply_V_tw_left"]
landau_gauge_fix = _ns56["landau_gauge_fix"]
gauge_transform = _ns56["gauge_transform"]

print("========================================================================================================", flush=True)
print("ROUND 756b DIAGNOSTIC: CHECKING LANDAU GAUGE INVARIANCE & EXACT PLAQUETTE BREAKDOWN!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(75602)
for L, beta in [(4, 2.0), (6, 2.0), (6, 5.4)]:
    guard()
    phi_sp, _, stiff = build_su2_hk_splines(beta)
    eps = min(0.7, 1.2 / math.sqrt(max(stiff, 0.5)))
    U = np.zeros((L, L, L, L, 4, 4)); U[..., 0] = 1.0
    for _ in range(35):
        guard(); sweep_hk_generic(U, phi_sp, eps, rng, u1_only=False)
    S_orig = eval_S_hk_twist(U, phi_sp, twisted=False)
    Ul = landau_gauge_fix(U, n_sweeps=30, omega=1.45, is_u1=False)
    S_lan = eval_S_hk_twist(Ul, phi_sp, twisted=False)
    nrm = np.sqrt(np.sum(Ul ** 2, axis=-1))
    print("\n  L=%d beta=%.1f: S_orig=%.6f  S_lan=%.6f  |S_lan-S_orig|=%.3e  norm in [%.12f, %.12f]" % (
        L, beta, S_orig, S_lan, abs(S_lan - S_orig), float(nrm.min()), float(nrm.max())), flush=True)
    # Check mean Re(U_e) before and after Landau gauge:
    print("    mean Re(U): orig=%.4f -> landau=%.4f  (min Re(Ul)=%.4f)" % (
        float(np.mean(U[..., 0])), float(np.mean(Ul[..., 0])), float(np.min(Ul[..., 0]))), flush=True)
    V = build_smooth_z2_twist_V(L); Vm = qconj(V)
    Id = np.zeros_like(U); Id[..., 0] = 1.0
    S_cl = eval_S_hk_twist(V, phi_sp, twisted=True) - eval_S_hk_twist(Id, phi_sp, twisted=False)
    # Break down Delta S by plane (mu, nu) AND by x0 = L-1 vs x0 < L-1!!
    Up = apply_V_tw_left(Ul, V); Um = apply_V_tw_left(Ul, Vm)
    tot_d = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            def plaq_S(X, tw):
                P = qmul(qmul(X[..., mu, :], np.roll(X[..., nu, :], -1, axis=mu)),
                         qconj(qmul(X[..., nu, :], np.roll(X[..., mu, :], -1, axis=nu))))
                if tw and mu == 0 and nu == 1:
                    P[L-1, L-1, :, :, :] = -P[L-1, L-1, :, :, :]
                return phi_sp(np.arccos(np.clip(P[..., 0], -1.0, 1.0)))
            s0 = plaq_S(Ul, False)
            sp = plaq_S(Up, True)
            sm = plaq_S(Um, True)
            ds = 0.5 * (sp + sm) - s0
            d_all = float(np.sum(ds))
            d_bd = float(np.sum(ds[L-1]))
            d_in = float(np.sum(ds[:L-1]))
            tot_d += d_all
            print("    plane (%d,%d): DeltaS = %+9.4f (%.4f*S_cl) | x0=L-1: %+9.4f | x0<L-1: %+9.4f" % (
                mu, nu, d_all, d_all / S_cl, d_bd, d_in), flush=True)
    print("    TOTAL DeltaS = %+9.4f (%.4f * S_cl)" % (tot_d, tot_d / S_cl), flush=True)

    # Also test: what if we gauge-fix Ul with omega=1.0 (strict unit norm) and ALSO test random SO(3) axis averaging!
    # Wait: average over the 3 orthogonal axes e_1, e_2, e_3 for V_tw on the SAME Ul!
    ds_axes = []
    for ax in (1, 2, 3):
        Va = np.zeros_like(V); Va[..., 0] = V[..., 0]; Va[..., ax] = V[..., 3]
        Vam = qconj(Va)
        # Apply symmetric Va^{1/2} Ul Va^{1/2}:
        ang = np.arctan2(Va[..., ax], Va[..., 0])
        Vh = np.zeros_like(Va); Vh[..., 0] = np.cos(0.5*ang); Vh[..., ax] = np.sin(0.5*ang)
        Vhm = qconj(Vh)
        Sp = eval_S_hk_twist(qmul(qmul(Vh, Ul), Vh), phi_sp, twisted=True)
        Sm = eval_S_hk_twist(qmul(qmul(Vhm, Ul), Vhm), phi_sp, twisted=True)
        ds_axes.append((0.5*(Sp + Sm) - S_lan) / S_cl)
    print("    3-axis check on SAME Ul (e1, e2, e3): [%.4f, %.4f, %.4f] mean=%.4f" % (
        ds_axes[0], ds_axes[1], ds_axes[2], float(np.mean(ds_axes))), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
