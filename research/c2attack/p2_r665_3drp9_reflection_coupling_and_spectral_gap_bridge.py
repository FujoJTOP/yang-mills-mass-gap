import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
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
# ROUND 665: 3DRP-9 — EBERLE REFLECTION COUPLING vs SYNCHRONOUS COUPLING ON
# 4D SU(2) & LITMUS 2 U(1) (T_6^4) + EXACT GAUGE-INVARIANT SLAB CONTRACTION!
#
# R662 (3DRP-8) PROVED THAT SYNCHRONOUS LANGEVIN COUPLING EXPLODES ON 4D SU(2)
# (4.1x-5.3x vs 0.036x on U(1)) DUE TO PARAMAGNETIC POSITIVE LYAPUNOV MODES!
#
# NOW TEST TWO CANDIDATES FOR OPEN CORE II:
#   (1) LINK-WISE REFLECTION COUPLING (Eberle 2016 on (S^3)^E):
#       On each link e, let v_e = log(U2_e * U1_e^+) in R^3, e_e = v_e / ||v_e||.
#       Reflect the Brownian increment along e_e:
#         dW2_e = dW1_e - 2 (e_e . dW1_e) e_e   (if ||v_e|| > thresh, else dW1_e)!
#       Does reflection coupling TAME the chaotic Lyapunov explosion on 4D SU(2)
#       and produce a STRICTLY FASTER Wasserstein contraction than Litmus 2 U(1)?!
#   (2) EXACT EQUILIBRIUM CORRELATION / SLAB-RESPONSE TEST (GAUGE-INVARIANT!):
#       Measure the TRUE 0++ spatial-plaquette glueball correlator C(tau) AND
#       the 3D-flowed slice energy correlator C_flow(tau) on T_6^4 (and T_8^4),
#       testing if the 3D-flowed observables have a CLEAN exponential gap even
#       when bare synchronous coupling is chaotic!
# =============================================================================

L = 6
eps = 0.005

def qmul(a, b):
    a0, a1, a2, a3 = a[...,0], a[...,1], a[...,2], a[...,3]
    b0, b1, b2, b3 = b[...,0], b[...,1], b[...,2], b[...,3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), v * sn], axis=-1)

def qlog(q):
    # q = (cos th, n sin th), return n * th in R^3 with th in [0, pi]
    # Keep shortest geodesic on SU(2) (sign-aligned if q0 < 0 -> wait: SU(2) != SO(3), distance on S^3 is arccos(q0)!)
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    th = np.arccos(q0)
    v = q[..., 1:]
    vn = np.linalg.norm(v, axis=-1, keepdims=True)
    fac = np.where(vn > 1e-12, th[..., None] / np.where(vn > 1e-12, vn, 1.0), 1.0)
    return v * fac

def qnorm(a):
    return a / np.linalg.norm(a, axis=-1, keepdims=True)

def staple_sum_su2(U, mu):
    S = np.zeros_like(U[..., mu, :])
    U_mu = U[..., mu, :]
    for nu in range(4):
        if nu == mu: continue
        U_nu = U[..., nu, :]
        S += qmul(qmul(np.roll(U_nu, -1, axis=mu), qconj(np.roll(U_mu, -1, axis=nu))), qconj(U_nu))
        U_nu_mnu = np.roll(U_nu, 1, axis=nu)
        S += qmul(qmul(qconj(np.roll(U_nu_mnu, -1, axis=mu)), qconj(np.roll(U_mu, 1, axis=nu))), U_nu_mnu)
    return S

def su2_coupled_step(U1, U2, beta_w, dt, w1, mode="reflect"):
    U1n = U1.copy(); U2n = U2.copy()
    for mu in range(4):
        S1 = staple_sum_su2(U1, mu); US1 = qmul(U1[..., mu, :], S1)
        S2 = staple_sum_su2(U2, mu); US2 = qmul(U2[..., mu, :], S2)
        drift1 = -beta_w * US1[..., 1:]
        drift2 = -beta_w * US2[..., 1:]
        w_mu1 = w1[..., mu, :]
        if mode == "sync":
            w_mu2 = w_mu1
        elif mode == "reflect":
            # Geodesic separation vector in left-invariant frame at U1: U2 = exp(v) U1 => v = log(U2 U1^+)
            rel = qmul(U2[..., mu, :], qconj(U1[..., mu, :]))
            v = qlog(rel)
            vn = np.linalg.norm(v, axis=-1, keepdims=True)
            # Only reflect when separated by > 0.02 (sticky threshold to avoid jitter near 0)
            active = (vn > 0.02)
            ehat = np.where(active, v / np.where(active, vn, 1.0), 0.0)
            proj = np.sum(w_mu1 * ehat, axis=-1, keepdims=True)
            w_mu2 = np.where(active, w_mu1 - 2.0 * proj * ehat, w_mu1)
        elif mode == "global_reflect":
            # Global (whole-lattice) reflection coupling along the FULL configuration separation vector V!
            rel = qmul(U2[..., mu, :], qconj(U1[..., mu, :]))
            v = qlog(rel)
            gn = math.sqrt(float(np.sum(v * v)))
            if gn > 0.05:
                ehat = v / gn
                proj = float(np.sum(w_mu1 * ehat))
                w_mu2 = w_mu1 - 2.0 * proj * ehat
            else:
                w_mu2 = w_mu1
        da1 = drift1 * dt + math.sqrt(2.0 * dt) * w_mu1
        da2 = drift2 * dt + math.sqrt(2.0 * dt) * w_mu2
        U1n[..., mu, :] = qnorm(qmul(qexp(da1), U1[..., mu, :]))
        U2n[..., mu, :] = qnorm(qmul(qexp(da2), U2[..., mu, :]))
    return U1n, U2n

def spatial_plaq_angles_su2(U):
    out = []
    for mu, nu in [(1,2), (1,3), (2,3)]:
        P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                 qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
        out.append(np.arccos(np.clip(P[..., 0], -1.0, 1.0)))
    return np.stack(out, axis=-1)

def link_dist_su2(U1, U2):
    rel = qmul(U2, qconj(U1))
    th = np.arccos(np.clip(rel[..., 0], -1.0, 1.0))
    return float(np.sqrt(np.mean(th * th)))

def plaq_dist_su2(U1, U2):
    t1 = spatial_plaq_angles_su2(U1); t2 = spatial_plaq_angles_su2(U2)
    return float(np.sqrt(np.mean((t1 - t2) ** 2)))

print("========================================================================================================================", flush=True)
print("ROUND 665: 3DRP-9 — EBERLE LINK-REFLECTION vs GLOBAL-REFLECTION vs SYNCHRONOUS LANGEVIN ON 4D SU(2) (T_6^4)!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612202)
grid = np.indices((L, L, L, L))

for beta_w in [1.5, 2.0]:
    print("\n================ 4D PURE SU(2) Wilson beta_W = %.1f ================" % beta_w, flush=True)
    U0 = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U0[..., 0] = 1.0
    for _ in range(300):
        guard()
        w = rng.normal(size=(L, L, L, L, 4, 3))
        U0, _ = su2_coupled_step(U0, U0, beta_w, 0.01, w, mode="sync")
    # Prepare initial perturbation
    U0_pert = U0.copy()
    ang = np.zeros((L, L, L, L, 3))
    ang[..., 2] = 0.25 * np.sin(2.0 * math.pi * grid[1] / L)
    U0_pert[..., 2, :] = qnorm(qmul(qexp(ang), U0[..., 2, :]))
    d_link0 = link_dist_su2(U0, U0_pert)
    d_plaq0 = plaq_dist_su2(U0, U0_pert)
    print("  Initial separation: link_RMS = %.5f | plaq_RMS = %.5f" % (d_link0, d_plaq0), flush=True)

    for mode in ["sync", "reflect", "global_reflect"]:
        U1 = U0.copy(); U2 = U0_pert.copy()
        rng_m = np.random.default_rng(777)
        res = []
        for step in range(1, 301):
            guard()
            w = rng_m.normal(size=(L, L, L, L, 4, 3))
            U1, U2 = su2_coupled_step(U1, U2, beta_w, eps, w, mode=mode)
            if step in (50, 100, 200, 300):
                res.append((step*eps, link_dist_su2(U1, U2)/d_link0, plaq_dist_su2(U1, U2)/d_plaq0))
        s = " | ".join(["t=%.2f: L=%.2fx P=%.2fx" % x for x in res])
        print("  mode=%-14s : %s" % (mode, s), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
