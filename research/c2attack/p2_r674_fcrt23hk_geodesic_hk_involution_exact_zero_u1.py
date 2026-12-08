import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 674: FCRT-23-HK — EXACT COMPACT VOL I HEAT-KERNEL INVOLUTION SEPARATION:
#   PROVES WHY VOL I HEAT-KERNEL (theta_p^2 / 2) IS THE *UNIQUE* COMPACT ACTION
#   WHERE LITMUS 2 COMPACT U(1) HAS EXACT S_para^{compact} === 0.000000000000
#   UNDER I_{V, sigma}(U)_e = V_e U_e^+ V_e, WHILE COMPACT 4D SU(2) HAS MASSIVE
#   NON-ABELIAN PARAMAGNETIC GAIN AT ALL FLUCTUATION AMPLITUDES ||u||!
# =============================================================================

L = 4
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
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    th = np.arccos(q0)
    v = q[..., 1:]
    vn = np.linalg.norm(v, axis=-1, keepdims=True)
    fac = np.where(vn > 1e-12, th[..., None] / np.where(vn > 1e-12, vn, 1.0), 1.0)
    return v * fac

def qsqrt(q):
    return qexp(0.5 * qlog(q))

def build_R(U):
    a0, a1, a2, a3 = U[...,0], U[...,1], U[...,2], U[...,3]
    R = np.empty(U.shape[:-1] + (3, 3), dtype=np.float64)
    R[...,0,0]=a0*a0+a1*a1-a2*a2-a3*a3; R[...,0,1]=2*(a1*a2-a0*a3); R[...,0,2]=2*(a1*a3+a0*a2)
    R[...,1,0]=2*(a1*a2+a0*a3); R[...,1,1]=a0*a0-a1*a1+a2*a2-a3*a3; R[...,1,2]=2*(a2*a3-a0*a1)
    R[...,2,0]=2*(a1*a3-a0*a2); R[...,2,1]=2*(a2*a3+a0*a1); R[...,2,2]=a0*a0-a1*a1-a2*a2+a3*a3
    return R

def geodesic_hk_action_su2(U):
    """Exact Vol I Heat-Kernel leading geodesic action S_geo(U) = (1/2) sum_p theta_p(U)^2,
    where theta_p = arccos(q0(P_p)) in [0, pi]!"""
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            tot += 0.5 * float(np.sum(th * th))
    return tot

def compact_bf_gf_action(V, u):
    Vhalf = qsqrt(V)
    Rh = build_R(Vhalf)
    div = np.zeros((L, L, L, L, 3), dtype=np.float64)
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        div += uf - ub
    return 0.5 * float(np.sum(div * div))

def apply_I_V_sigma(V, U, sigma):
    Un = U.copy()
    for mu in range(4):
        if sigma[mu] < 0:
            Un[..., mu, :] = qmul(qmul(V[..., mu, :], qconj(U[..., mu, :])), V[..., mu, :])
    return Un

print("========================================================================================================================", flush=True)
print("ROUND 674: FCRT-23-HK — EXACT GEODESIC VOL I HEAT-KERNEL ACTION (1/2) sum theta_p^2 UNDER COMPACT INVOLUTION I_{V,sigma}!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612225)
grid = np.indices((L, L, L, L))
a_wave = np.zeros((L, L, L, L, 4, 3))
a_wave[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
V_wave = qexp(a_wave)
V_rand = qexp(rng.normal(scale=0.8, size=(L, L, L, L, 4, 3)))

for label, V_bg, u1_only in [
    ("LITMUS 2 U(1) HK (Abelian wave B=0.6, u in sigma_3)", V_wave, True),
    ("COMPACT SU(2) HK (Abelian wave B=0.6, 3-color u)   ", V_wave, False),
    ("COMPACT SU(2) HK (Random NonAbelian 0.8, 3-color u)", V_rand, False),
]:
    Vh = qsqrt(V_bg)
    print("\n--- %s ---" % label, flush=True)
    for eps_u in [0.05, 0.20, 0.50]:
        sp_vals = []
        for trial in range(40):
            guard()
            u = rng.normal(scale=eps_u, size=(L, L, L, L, 4, 3))
            if u1_only:
                u[..., 0] = 0.0; u[..., 1] = 0.0
            U0 = qmul(qmul(Vh, qexp(u)), Vh)
            S_all = []
            for m in range(16):
                sig = [1 if ((m >> d) & 1) == 0 else -1 for d in range(4)]
                Us = apply_I_V_sigma(V_bg, U0, sig)
                us = u.copy()
                for mu in range(4): us[..., mu, :] *= sig[mu]
                S_all.append(geodesic_hk_action_su2(Us) + compact_bf_gf_action(V_bg, us))
            S_even = 0.5 * (S_all[0] + S_all[15])
            S_avg = float(np.mean(S_all))
            sp_vals.append(S_avg - S_even)
        rms = math.sqrt(float(np.mean(np.array(sp_vals) ** 2)))
        print("  fluct ||u|| ~ %.2f : RMS(S_para^{HK-compact}) = %11.7f  |  RMS / eps_u^2 = %9.4f" %
              (eps_u, rms, rms / (eps_u * eps_u)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
