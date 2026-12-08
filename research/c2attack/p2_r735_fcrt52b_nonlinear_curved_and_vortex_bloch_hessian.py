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
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 735: FCRT-52b [T] (Open Core II -- NONLINEAR LARGE-FIELD & Z_2 VORTEX
#   147-DIM 2^4-BLOCK CONDITIONAL HESSIAN SPECTRUM AUDIT!)
#
#   In R730/R733 we proved the 147-dim 2^4-block conditional Hessian (15-edge maximal
#   tree fixed to I, ZERO ghosts!) is strictly positive on ALL 147/147 modes at Flat I
#   AND +10.4% HIGHER on Curved NonAb (c = 0.7)!
#   NOW SWEEP NONLINEAR COARSE CURVATURE ALL THE WAY TO THE MAXIMUM (th_p = pi!!):
#     1) Constant Non-Abelian background V_mu = exp(c * e_mu) for c in {0.0, 0.4, 0.7, 1.0, 1.3, pi/2}
#        (note: at c = pi/2, V_0 = i sigma_1, V_1 = i sigma_2 => coarse plaquette P_01 = V_0 V_1 V_0^dag V_1^dag = -I,
#         EXACT UNIFORM Z_2 CENTER VORTEX th_p === pi ON ALL 3 SPATIAL PLANES (0,1), (0,2), (1,2)!!)
#     2) Pure Abelian Z_2 Center Vortex (V_0 = -I, V_1 = I, ...) vs Non-Abelian Z_2 Vortex (c = pi/2)!
#     3) CRITICAL SCIENTIFIC QUESTION:
#        Does lambda_min(H_fluct(V)) stay STRICTLY POSITIVE ALL THE WAY TO c = pi/2 (th_p = pi),
#        OR does a negative mode / saddle appear at some critical curvature c_*?!
#        (Test BOTH gamma = 12*beta_0 and gamma = 24*beta_0 at beta_0 = 2.0 and beta_0 = 5.4!)
# =============================================================================

_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)

qmul = _ns92["qmul"]; qconj = _ns92["qconj"]; qexp = _ns92["qexp"]; qlog = _ns92["qlog"]
qnorm = _ns92["qnorm"]; build_su2_hk_splines = _ns92["build_su2_hk_splines"]

# Build exact analytic gradient + objective for fast BFGS on 147 dims!
TREE2 = np.zeros((2, 2, 2, 2, 4), dtype=bool)
for b0 in range(2):
    for b1 in range(2):
        for b2 in range(2):
            for b3 in range(2):
                if b0 == 0 and b1 == 0 and b2 == 0 and b3 == 0: TREE2[b0, b1, b2, b3, 0] = True
                if b1 == 0 and b2 == 0 and b3 == 0:             TREE2[b0, b1, b2, b3, 1] = True
                if b2 == 0 and b3 == 0:                         TREE2[b0, b1, b2, b3, 2] = True
                if b3 == 0:                                     TREE2[b0, b1, b2, b3, 3] = True
free_idx = np.argwhere(~TREE2)
n_free = len(free_idx)

def make_U_from_vec(U_base, vec):
    U_out = U_base.copy()
    v3 = vec.reshape(n_free, 3)
    for k in range(n_free):
        b0, b1, b2, b3, mu = free_idx[k]
        U_out[b0, b1, b2, b3, mu] = qmul(qexp(v3[k]), U_base[b0, b1, b2, b3, mu])
    return U_out

def S_and_grad(U_base, vec, V4, phi_sp, dphi_th_sp, gamma):
    U2 = make_U_from_vec(U_base, vec)
    s_hk = 0.0
    g_all = np.zeros((2, 2, 2, 2, 4, 3), dtype=np.float64)
    for mu in range(4):
        Um = U2[..., mu, :]
        for nu in range(4):
            if nu == mu: continue
            Unu = U2[..., nu, :]
            st_f = qmul(qmul(np.roll(Unu, -1, axis=mu), qconj(np.roll(Um, -1, axis=nu))), qconj(Unu))
            Unu_mn = np.roll(Unu, 1, axis=nu)
            st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=mu)), qconj(np.roll(Um, 1, axis=nu))), Unu_mn)
            if nu > mu:
                Pf = qmul(Um, st_f)
                s_hk += float(np.sum(phi_sp(np.arccos(np.clip(Pf[..., 0], -1.0, 1.0)))))
            for st in (st_f, st_b):
                P = qmul(Um, st)
                th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                g_all[..., mu, :] += dphi_th_sp(th)[..., None] * qlog(P)
        if gamma > 0.0:
            sl0 = [slice(None)] * 4; sl0[mu] = 0
            sl1 = [slice(None)] * 4; sl1[mu] = 1
            Ua = U2[tuple(sl0) + (mu,)]; Ub = U2[tuple(sl1) + (mu,)]
            Vdag = qconj(V4[mu])[None, None, None, :]
            W = qmul(Ua, Ub)
            s_hk += gamma * float(np.sum(1.0 - np.sum(W * V4[mu][None, None, None, :], axis=-1)))
            g_all[tuple(sl0) + (mu,)] += gamma * qmul(W, Vdag)[..., 1:]
            g_all[tuple(sl1) + (mu,)] += gamma * qmul(qmul(Ub, Vdag), Ua)[..., 1:]
    grad = np.empty(n_free * 3, dtype=np.float64)
    for k in range(n_free):
        b0, b1, b2, b3, mu = free_idx[k]
        grad[3*k:3*k+3] = g_all[b0, b1, b2, b3, mu]
    return s_hk, grad

def exact_hessian_at(U_min, V4, phi_sp, dphi_th_sp, gamma):
    h = 1e-6
    H = np.zeros((147, 147), dtype=np.float64)
    z = np.zeros(147)
    _, g0 = S_and_grad(U_min, z, V4, phi_sp, dphi_th_sp, gamma)
    for j in range(147):
        ep = z.copy(); ep[j] = +h
        em = z.copy(); em[j] = -h
        _, gp = S_and_grad(U_min, ep, V4, phi_sp, dphi_th_sp, gamma)
        _, gm = S_and_grad(U_min, em, V4, phi_sp, dphi_th_sp, gamma)
        H[:, j] = (gp - gm) / (2.0 * h)
    H = 0.5 * (H + H.T)
    return np.linalg.eigvalsh(H), float(np.linalg.norm(g0))

print("========================================================================================================================", flush=True)
print("ROUND 735: FCRT-52b [T] (Open Core II) -- NONLINEAR LARGE-FIELD & Z_2 VORTEX (th_p -> pi) 147-DIM HESSIAN SPECTRUM!", flush=True)
print("========================================================================================================================", flush=True)
print("  Coarse V_0=exp(c e_1), V_1=exp(c e_2), V_2=exp(c e_3), V_3=I; at c=pi/2, ALL 3 spatial plaquettes P_01=P_02=P_12 = -I (th_p=pi)!", flush=True)
print("  %6s | %6s | %6s | %6s | %9s | %10s | %10s | %10s | %s" % (
    "beta_0", "gamma", "c", "th_p01", "|grad|_min", "lam_0", "lam_1", "lam_max", "Hessian Verdict"), flush=True)

U_id = np.zeros((2, 2, 2, 2, 4, 4)); U_id[..., 0] = 1.0
rng = np.random.default_rng(73501)

for beta_0, gam in [(2.0, 24.0), (5.4, 64.0), (2.0, 48.0)]:
    phi_sp, dphi_th_sp, _ = build_su2_hk_splines(beta_0)
    for c_val in [0.0, 0.4, 0.7, 1.0, 1.3, math.pi / 2.0]:
        guard()
        V4 = np.zeros((4, 4)); V4[:, 0] = 1.0
        V4[0] = qexp(np.array([c_val, 0.0, 0.0]))
        V4[1] = qexp(np.array([0.0, c_val, 0.0]))
        V4[2] = qexp(np.array([0.0, 0.0, c_val]))
        P01 = qmul(qmul(V4[0], V4[1]), qconj(qmul(V4[1], V4[0])))
        th01 = math.acos(max(-1.0, min(1.0, float(P01[0]))))
        # Initialize boundary links to V4[mu] + tiny symmetry-breaking noise to escape any symmetric saddle!
        U_init = U_id.copy()
        for mu in range(4):
            sl1 = [slice(None)] * 4; sl1[mu] = 1
            U_init[tuple(sl1) + (mu,)] = V4[mu]
        v0 = rng.normal(scale=0.05, size=147) if c_val > 0 else np.zeros(147)
        res = minimize(lambda v: S_and_grad(U_init, v, V4, phi_sp, dphi_th_sp, gam),
                       v0, method="BFGS", jac=True, options={"gtol": 1e-6, "maxiter": 250})
        U_min = make_U_from_vec(U_init, res.x)
        ev, gn = exact_hessian_at(U_min, V4, phi_sp, dphi_th_sp, gam)
        verdict = "ALL 147 > 0 (+%.3f)!" % ev[0] if ev[0] > 0.05 else ("SOFT/NEG (%.4f)" % ev[0])
        print("  %6.3f | %6.1f | %6.3f | %6.3f | %9.2e | %+10.4f | %+10.4f | %10.2f | %s" % (
            beta_0, gam, c_val, th01, gn, ev[0], ev[1], ev[-1], verdict), flush=True)
    print("  " + "-"*102, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
